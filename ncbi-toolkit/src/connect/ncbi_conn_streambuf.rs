//! connect/ncbi_conn_streambuf: CONN-based C++ stream buffer
//!
//! The stream always owns the connection and has a buffer for reading and one for writing. Left out: connections that were made elsewhere,
//! streams without buffers, initial data, positions, `showmanyc()` and `Fetch()`. A failure is a short count here, as with NCBI's own
//! programs for macOS; other compilers' streams throw `CIO_Exception` inside, which the C++ library turns into the same.
use super::ncbi_connection::*;
use super::ncbi_connector::CONNECTOR;
use super::ncbi_core::*;
use super::ncbi_priv::cs;
use super::ncbi_socket::SOCK;
use super::ncbi_types::*;
use crate::STR;
use crate::corelib::ncbidiag::*;
use crate::corelib::string;
use core::ptr::{null, null_mut};

/// `NCBI_USE_ERRCODE_X`
const Connect_Stream: i32 = 315;

/// I/O buffer size per direction
const kConn_DefaultBufSize: usize = 16384;

pub struct CConn_Streambuf {
    /// underlying connection handle
    m_Conn: CONN,
    /// I/O arena: what is not sent yet
    m_WriteBuf: Vec<u8>,
    m_ReadBuf: Vec<u8>,
    /// next byte in `m_ReadBuf`
    m_GPos: usize,
    /// status of last I/O completed by CONN
    m_Status: EIO_Status,
}

// Safety: nothing else has the connection, and it isn't tied to a thread
unsafe impl Send for CConn_Streambuf {}

impl CConn_Streambuf {
    fn x_message(&self, method: &str, message: &str, mut status: EIO_Status, timeout: *const STimeout) -> string {
        let mut result = STR!("[CConn_Streambuf::", method, "(");
        unsafe {
            if !self.m_Conn.is_null() {
                let type_ = conn_get_type(self.m_Conn);
                let text = conn_description(self.m_Conn);
                result.extend(cs(type_));
                if !type_.is_null() && !text.is_null() {
                    result.extend(b"; ");
                }
                result.extend(cs(text));
                libc::free(text.cast());
            }
            result.extend(STR!(")]  ", message, ": "));
            if status == eIO_Success {
                status = self.m_Status;
            }
            result.extend(io_status_str(status).as_bytes());
            if status == eIO_Timeout && !timeout.is_null() {
                if timeout != kDefaultTimeout {
                    let t = &*timeout;
                    result.extend(format!("[{}.{:06}s]", t.usec / 1000000 + t.sec, t.usec % 1000000).as_bytes());
                } else {
                    result.extend(b"(default)");
                }
            }
        }
        result
    }

    /// The message about an operation that failed
    fn x_failed(&self, subcode: i32, method: &str, message: &str, event: EIO_Event) {
        let timeout = if self.m_Status != eIO_Timeout { null() } else { unsafe { conn_get_timeout(self.m_Conn, event) } };
        err_post_x(Connect_Stream, subcode, eDiag_Error, &self.x_message(method, message, self.m_Status, timeout));
    }

    /// # Safety
    /// The connector must be valid; it is owned by the stream. The timeout must be valid, `kDefaultTimeout` or `kInfiniteTimeout`.
    pub unsafe fn new(connector: CONNECTOR, timeout: *const STimeout, delay_open: bool) -> Self {
        let mut sb = CConn_Streambuf { m_Conn: null_mut(), m_WriteBuf: Vec::new(), m_ReadBuf: Vec::new(), m_GPos: 0, m_Status: eIO_Success };
        if connector.is_null() {
            // `CConn_IOStream::TConnector`
            sb.m_Status = eIO_Unknown;
            err_post_x(Connect_Stream, 2, eDiag_Error, &sb.x_message("CConn_Streambuf", "NULL connector", eIO_Success, null()));
            return sb;
        }
        sb.m_Status = conn_create_ex(connector, fCONN_Supplement, &mut sb.m_Conn);
        if sb.m_Status != eIO_Success {
            err_post_x(Connect_Stream, 3, eDiag_Error, &sb.x_message("CConn_Streambuf", "CONN_Create() failed", eIO_Success, null()));
            sb.m_Conn = null_mut();
            if let Some(destroy) = (*connector).destroy {
                destroy(connector);
            }
            return sb;
        }
        // x_Init
        if timeout != kDefaultTimeout {
            conn_set_timeout(sb.m_Conn, eIO_Open, timeout);
            conn_set_timeout(sb.m_Conn, eIO_ReadWrite, timeout);
            conn_set_timeout(sb.m_Conn, eIO_Close, timeout);
        }
        if !delay_open {
            // NB: CONN_Write(0 bytes) could have caused the same effect
            let mut unused: SOCK = null_mut();
            conn_get_sock(sb.m_Conn, &mut unused); // Prompt CONN to actually open
            sb.m_Status = conn_status(sb.m_Conn, eIO_Open);
            if sb.m_Status != eIO_Success {
                err_post_x(Connect_Stream, 17, eDiag_Error, &sb.x_message("CConn_Streambuf", "Failed to open", sb.m_Status, timeout));
            }
        }
        sb
    }

    pub fn get_conn(&self) -> CONN {
        self.m_Conn
    }

    /// Return the specified direction status ("Close" returns last I/O status)
    pub fn status(&self, direction: EIO_Event) -> EIO_Status {
        if direction == eIO_Close {
            self.m_Status
        } else if !self.m_Conn.is_null() {
            unsafe { conn_status(self.m_Conn, direction) }
        } else {
            eIO_Closed
        }
    }

    /// `overflow(EOF)`: sends the buffer, and flushes
    pub fn sync(&mut self) -> bool {
        if self.m_Conn.is_null() {
            return false;
        }
        while !self.m_WriteBuf.is_empty() {
            // send buffer
            let mut n_written = 0;
            self.m_Status = unsafe { conn_write(self.m_Conn, self.m_WriteBuf.as_ptr().cast(), self.m_WriteBuf.len(), &mut n_written, eIO_WritePlain) };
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
        self.m_Status = unsafe { conn_flush(self.m_Conn) };
        if self.m_Status != eIO_Success {
            self.x_failed(9, "overflow", "CONN_Flush() failed", eIO_Write);
            return false;
        }
        true
    }

    /// `xsputn`: returns how many bytes were written
    pub fn sputn(&mut self, mut buf: &[u8]) -> usize {
        if self.m_Conn.is_null() {
            return 0;
        }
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
                self.m_Status = unsafe { conn_write(self.m_Conn, self.m_WriteBuf.as_ptr().cast(), self.m_WriteBuf.len(), &mut x_written, eIO_WritePlain) };
                if x_written == 0 {
                    self.x_failed(6, "xsputn", "CONN_Write() failed", eIO_Write);
                    break;
                }
                self.m_WriteBuf.drain(..x_written);
            } else {
                self.m_Status = unsafe { conn_write(self.m_Conn, buf.as_ptr().cast(), buf.len(), &mut x_written, eIO_WritePlain) };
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

    /// `underflow`: whether there is something to read
    pub fn underflow(&mut self) -> bool {
        if self.m_GPos < self.m_ReadBuf.len() {
            return true;
        }
        if self.m_Conn.is_null() {
            return false;
        }
        // flush output buffer, if tied up to it
        if !self.sync() {
            return false;
        }

        // read from connection
        let mut n_read = 0;
        self.m_GPos = 0;
        self.m_ReadBuf.resize(kConn_DefaultBufSize, 0);
        self.m_Status = unsafe { conn_read(self.m_Conn, self.m_ReadBuf.as_mut_ptr().cast(), kConn_DefaultBufSize, &mut n_read, eIO_ReadPlain) };
        self.m_ReadBuf.truncate(n_read);
        if n_read == 0 && self.m_Status != eIO_Closed {
            self.x_failed(8, "underflow", "CONN_Read() failed", eIO_Read);
        }
        n_read != 0
    }

    /// `xsgetn`: returns how many bytes were read, which are fewer only at the end or after an error
    pub fn sgetn(&mut self, buf: &mut [u8]) -> usize {
        let mut n_read = 0;
        while n_read < buf.len() && self.underflow() {
            let n = (buf.len() - n_read).min(self.m_ReadBuf.len() - self.m_GPos);
            buf[n_read..n_read + n].copy_from_slice(&self.m_ReadBuf[self.m_GPos..self.m_GPos + n]);
            self.m_GPos += n;
            n_read += n;
        }
        n_read
    }

    /// Close CONN, free all internal buffers and such
    pub fn close(&mut self) -> EIO_Status {
        if self.m_Conn.is_null() {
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
        let conn = core::mem::replace(&mut self.m_Conn, null_mut()); // NB: no re-entry
        self.m_Status = unsafe { conn_close(conn) };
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
