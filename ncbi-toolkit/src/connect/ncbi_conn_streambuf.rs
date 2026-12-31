//! connect/ncbi_conn_streambuf: CONN-based C++ stream buffer
//!
//! The stream always owns the connection and has a buffer for reading and one for writing. Left out: connections that were made elsewhere,
//! streams without buffers, initial data, positions and `Fetch()`. A failure is a short count here, as with NCBI's own
//! programs for macOS; other compilers' streams throw `CIO_Exception` inside, which the C++ library turns into the same.
use super::ncbi_connection::*;
use super::ncbi_connector::CONNECTOR;
use super::ncbi_core::*;
use super::ncbi_types::*;
use crate::STR;
use crate::corelib::ncbidiag::*;
use crate::corelib::string;

/// `NCBI_USE_ERRCODE_X`
const Connect_Stream: i32 = 315;

/// I/O buffer size per direction
const kConn_DefaultBufSize: usize = 16384;

pub struct CConn_Streambuf {
    /// underlying connection handle
    m_Conn: Option<CONN<'static>>,
    /// I/O arena: what is not sent yet
    m_WriteBuf: Vec<u8>,
    m_ReadBuf: Vec<u8>,
    /// next byte in `m_ReadBuf`
    m_GPos: usize,
    /// status of last I/O completed by CONN
    m_Status: EIO_Status,
}

impl CConn_Streambuf {
    fn x_message(&self, method: &str, message: &str, mut status: EIO_Status, timeout: TTimeout) -> string {
        let mut result = STR!("[CConn_Streambuf::", method, "(");
        if let Some(conn) = &self.m_Conn {
            result.extend(conn_get_type(conn));
            if let Some(text) = conn_description(conn) {
                result.extend(b"; ");
                result.extend(text);
            }
        }
        result.extend(STR!(")]  ", message, ": "));
        if status == eIO_Success {
            status = self.m_Status;
        }
        result.extend(io_status_str(status).as_bytes());
        if status == eIO_Timeout {
            match timeout {
                TTimeout::Infinite => {}
                TTimeout::Default => result.extend(b"(default)"),
                TTimeout::Finite(t) => result.extend(t.text().replace(']', "s]").as_bytes()),
            }
        }
        result
    }

    /// The message about an operation that failed
    fn x_failed(&self, subcode: i32, method: &str, message: &str, event: EIO_Event) {
        let timeout = match &self.m_Conn {
            Some(conn) if self.m_Status == eIO_Timeout => conn_get_timeout(conn, event),
            _ => kInfiniteTimeout,
        };
        err_post_x(Connect_Stream, subcode, eDiag_Error, &self.x_message(method, message, self.m_Status, timeout));
    }

    /// The stream owns the connector
    pub fn new(connector: Option<CONNECTOR<'static>>, timeout: TTimeout, delay_open: bool) -> Self {
        let mut sb = CConn_Streambuf { m_Conn: None, m_WriteBuf: Vec::new(), m_ReadBuf: Vec::new(), m_GPos: 0, m_Status: eIO_Success };
        let Some(connector) = connector else {
            // `CConn_IOStream::TConnector`
            sb.m_Status = eIO_Unknown;
            err_post_x(Connect_Stream, 2, eDiag_Error, &sb.x_message("CConn_Streambuf", "NULL connector", eIO_Success, kInfiniteTimeout));
            return sb;
        };
        let conn = sb.m_Conn.insert(conn_create_ex(connector, fCONN_Supplement));
        // x_Init
        if timeout != kDefaultTimeout {
            conn_set_timeout(conn, eIO_Open, timeout);
            conn_set_timeout(conn, eIO_ReadWrite, timeout);
            conn_set_timeout(conn, eIO_Close, timeout);
        }
        if !delay_open {
            // `CONN_GetSOCK()`: Prompt CONN to actually open. NB: CONN_Write(0 bytes) could have caused the same effect
            conn_open(conn);
            sb.m_Status = conn_status(conn, eIO_Open);
            if sb.m_Status != eIO_Success {
                err_post_x(Connect_Stream, 17, eDiag_Error, &sb.x_message("CConn_Streambuf", "Failed to open", sb.m_Status, timeout));
            }
        }
        sb
    }

    pub fn get_conn(&mut self) -> Option<&mut SConnection<'static>> {
        self.m_Conn.as_deref_mut()
    }

    pub fn description(&self) -> Option<string> {
        self.m_Conn.as_ref().and_then(|conn| conn_description(conn))
    }

    /// Return the specified direction status ("Close" returns last I/O status)
    pub fn status(&mut self, direction: EIO_Event) -> EIO_Status {
        if direction == eIO_Close {
            return self.m_Status;
        }
        self.m_Conn.as_mut().map_or(eIO_Closed, |conn| conn_status(conn, direction))
    }

    /// `overflow(EOF)`: sends the buffer, and flushes
    pub fn sync(&mut self) -> bool {
        let Some(conn) = &mut self.m_Conn else {
            return false;
        };
        while !self.m_WriteBuf.is_empty() {
            // send buffer
            let mut n_written = 0;
            self.m_Status = conn_write(conn, &self.m_WriteBuf, &mut n_written, eIO_WritePlain);
            // update buffer contents (get rid of the data just sent)
            self.m_WriteBuf.drain(..n_written);
            if n_written == 0 || self.m_Status != eIO_Success {
                break;
            }
        }
        if !self.m_WriteBuf.is_empty() {
            self.x_failed(4, "overflow", "CONN_Write() failed", eIO_Write);
            return false;
        }
        self.m_Status = conn_flush(conn);
        if self.m_Status != eIO_Success {
            self.x_failed(9, "overflow", "CONN_Flush() failed", eIO_Write);
            return false;
        }
        true
    }

    /// `xsputn`: returns how many bytes were written
    pub fn sputn(&mut self, mut buf: &[u8]) -> usize {
        let Some(conn) = &mut self.m_Conn else {
            return 0;
        };
        self.m_Status = eIO_Success;
        let size = buf.len();
        loop {
            if self.m_WriteBuf.len() + buf.len() < kConn_DefaultBufSize {
                // would entirely fit into the buffer not causing an overflow
                self.m_WriteBuf.extend(buf);
                return size;
            }
            let mut x_written = 0;
            if !self.m_WriteBuf.is_empty() {
                self.m_Status = conn_write(conn, &self.m_WriteBuf, &mut x_written, eIO_WritePlain);
                if x_written == 0 {
                    self.x_failed(6, "xsputn", "CONN_Write() failed", eIO_Write);
                    break;
                }
                self.m_WriteBuf.drain(..x_written);
            } else {
                self.m_Status = conn_write(conn, buf, &mut x_written, eIO_WritePlain);
                if x_written == 0 {
                    self.x_failed(7, "xsputn", "CONN_Write(direct) failed", eIO_Write);
                    break;
                }
                buf = &buf[x_written..];
                if buf.is_empty() {
                    return size;
                }
            }
            if self.m_Status != eIO_Success {
                break;
            }
        }
        let room = kConn_DefaultBufSize.saturating_sub(self.m_WriteBuf.len()).min(buf.len());
        self.m_WriteBuf.extend(&buf[..room]);
        size - (buf.len() - room)
    }

    fn x_sync(&mut self) -> bool {
        self.m_WriteBuf.is_empty() || self.sync()
    }

    /// `underflow`: whether there is something to read
    pub fn underflow(&mut self) -> bool {
        if self.m_GPos < self.m_ReadBuf.len() {
            return true;
        }
        // flush output buffer, if tied up to it
        if !self.x_sync() {
            return false;
        }
        let Some(conn) = &mut self.m_Conn else {
            return false;
        };

        // read from connection
        let mut n_read = 0;
        self.m_GPos = 0;
        self.m_ReadBuf.resize(kConn_DefaultBufSize, 0);
        self.m_Status = conn_read(conn, &mut self.m_ReadBuf, &mut n_read, eIO_ReadPlain);
        self.m_ReadBuf.truncate(n_read);
        if n_read == 0 && self.m_Status != eIO_Closed {
            self.x_failed(8, "underflow", "CONN_Read() failed", eIO_Read);
        }
        n_read != 0
    }

    /// `xsgetn`: returns how many bytes were read, which are fewer only at the end or after an error
    pub fn sgetn(&mut self, buf: &mut [u8]) -> usize {
        // flush output buffer, if tied up to it
        if self.m_Conn.is_none() || !self.x_sync() {
            return 0;
        }

        // first, read from the memory buffer
        let mut n_read = self.x_take(buf);
        while n_read < buf.len() {
            let Some(conn) = &mut self.m_Conn else {
                break;
            };
            // next, read from the connection
            let buf = &mut buf[n_read..];
            let direct = buf.len() >= kConn_DefaultBufSize;
            let mut x_read = 0;
            if direct {
                self.m_Status = conn_read(conn, buf, &mut x_read, eIO_ReadPlain);
            } else {
                self.m_GPos = 0;
                self.m_ReadBuf.resize(kConn_DefaultBufSize, 0);
                self.m_Status = conn_read(conn, &mut self.m_ReadBuf, &mut x_read, eIO_ReadPlain);
                self.m_ReadBuf.truncate(x_read);
            }
            if x_read == 0 {
                if self.m_Status != eIO_Success && self.m_Status != eIO_Closed {
                    self.x_failed(10, "xsgetn", "CONN_Read() failed", eIO_Read);
                }
                break;
            }
            n_read += if direct { x_read } else { self.x_take(buf) };
            if self.m_Status != eIO_Success {
                break;
            }
        }
        n_read
    }

    /// Moves what fits from the read buffer
    fn x_take(&mut self, buf: &mut [u8]) -> usize {
        let data = &self.m_ReadBuf[self.m_GPos..];
        let n = buf.len().min(data.len());
        buf[..n].copy_from_slice(&data[..n]);
        self.m_GPos += n;
        n
    }

    /// `in_avail()` with `showmanyc()`: how many bytes can be read without waiting, 0 if this isn't known, None at the end
    pub fn in_avail(&mut self) -> Option<usize> {
        let avail = self.m_ReadBuf.len() - self.m_GPos;
        if avail != 0 {
            return Some(avail);
        }
        // flush output buffer, if tied up to it
        self.x_sync();
        let conn = self.m_Conn.as_mut()?;

        let timeout = conn_get_timeout(conn, eIO_Read);
        let tmo = conn_get_read_timeout(conn);
        if tmo.is_none() {
            conn_set_timeout(conn, eIO_Read, STimeout { sec: 0, usec: 0 });
        }
        let mut x_read = 0;
        self.m_GPos = 0;
        self.m_ReadBuf.resize(kConn_DefaultBufSize, 0);
        self.m_Status = conn_read(conn, &mut self.m_ReadBuf, &mut x_read, eIO_ReadPlain);
        self.m_ReadBuf.truncate(x_read);
        if tmo.is_none() {
            conn_set_timeout(conn, eIO_Read, timeout);
        }
        match self.m_Status {
            _ if x_read != 0 => Some(x_read),
            eIO_Closed => None,
            eIO_Timeout if tmo.is_some() && is_zero(tmo) => None,
            _ => Some(0), // no data available immediately
        }
    }

    /// Close CONN, free all internal buffers and such
    pub fn close(&mut self) -> EIO_Status {
        if self.m_Conn.is_none() {
            return eIO_Closed;
        }
        let mut status = eIO_Success;
        self.m_ReadBuf = Vec::new();
        self.m_GPos = 0;
        // flush only if some data pending
        if !self.m_WriteBuf.is_empty() {
            let x_status = self.status(eIO_Write);
            if x_status != eIO_Success {
                self.m_Status = x_status;
                status = x_status;
            } else if !self.sync() {
                status = self.m_Status;
            }
        }
        self.m_WriteBuf = Vec::new();
        if let Some(conn) = self.m_Conn.take() {
            self.m_Status = conn_close(conn);
        }
        if status == eIO_Success {
            status = self.m_Status;
        }
        status
    }
}

impl Drop for CConn_Streambuf {
    fn drop(&mut self) {
        self.close();
    }
}
