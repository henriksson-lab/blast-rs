//! connect/ncbi_conn_stream: CONN-based C++ streams
//!
//! `CConn_IOStream` and what makes one: `CConn_HttpStream` and `CConn_ServiceStream`. Left out: streams of sockets, pipes, FTP and memory,
//! `NcbiOpenURL()`, and the cancellation, which BLAST doesn't use.
use super::ncbi_conn_streambuf::CConn_Streambuf;
use super::ncbi_connection::*;
use super::ncbi_connector::CONNECTOR;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_core_cxx::conn_initer;
use super::ncbi_http_connector::*;
use super::ncbi_priv::*;
use super::ncbi_service::{TSERV_Type, fSERV_DelayOpen};
use super::ncbi_service_connector::*;
use super::ncbi_types::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};
use std::sync::{Arc, Mutex};

/// `CIO_Exception`; the codes are those of `EIO_Status`
pub struct CIO_Exception;
impl CIO_Exception {
    pub const eInvalidArg: i32 = eIO_InvalidArg;
    pub const eUnknown: i32 = eIO_Unknown;
}

/// Helper class to fetch HTTP status code and text
#[derive(Clone, Default)]
pub struct SHTTP_StatusData {
    pub m_Code: i32,
    pub m_Text: string,
    pub m_Header: string,
}

impl SHTTP_StatusData {
    /// The first line is `sscanf("HTTP/%*[0-9.] %u%n")` and the text
    pub fn parse(&mut self, header: &[u8]) -> EHTTP_HeaderParse {
        *self = Self::default();
        let Some(eol) = header.windows(2).position(|w| w == b"\r\n") else {
            return eHTTP_HeaderError;
        };
        let version = header.strip_prefix(b"HTTP/").map_or(0, |rest| span(rest, b"0123456789."));
        let mut n = "HTTP/".len() + version;
        let code = header.get(n..).filter(|_| version != 0).and_then(strtoul);
        let Some((c, len)) = code.filter(|&(_, len)| n + len <= eol) else {
            return eHTTP_HeaderError;
        };
        n += len;
        self.m_Header = header.to_vec();
        self.m_Code = c as i32;
        self.m_Text = trim_spaces(&header[n..eol]).to_vec();
        eHTTP_HeaderSuccess
    }
}

type TStatusData = Arc<Mutex<SHTTP_StatusData>>;

/// `sx_ParseHeader()`: reads the status, and calls the user's function
fn x_parse_header(status_data: &TStatusData, mut parse_header: Option<FHTTP_ParseHeader<'static>>) -> FHTTP_ParseHeader<'static> {
    let status_data = status_data.clone();
    Box::new(move |header, code| {
        let rv = status_data.lock().unwrap_or_else(|e| e.into_inner()).parse(header);
        if rv != eHTTP_HeaderSuccess {
            return rv;
        }
        match &mut parse_header {
            Some(parse_header) => parse_header(header, code),
            None => eHTTP_HeaderSuccess,
        }
    })
}

/// `CConn_IOStream`, for the `CConn_HttpStream` or `CConn_ServiceStream` that made it
pub struct CConn_IOStream {
    m_CSb: CConn_Streambuf,
    /// the callback of the connection writes to it
    m_StatusData: TStatusData,
    m_Eof: bool,
    m_Bad: bool,
}

impl CConn_IOStream {
    fn x_new(connector: Option<CONNECTOR<'static>>, m_StatusData: TStatusData, timeout: TTimeout, delay_open: bool) -> Self {
        let mut m_CSb = CConn_Streambuf::new(connector, timeout, delay_open);
        let m_Bad = m_CSb.status(eIO_Close) != eIO_Success;
        CConn_IOStream { m_CSb, m_StatusData, m_Eof: false, m_Bad }
    }

    /// `CConn_HttpStream`: "net_info" and "url" may be missing
    pub fn new_http(
        url: Option<&[u8]>, net_info: Option<&SConnNetInfo>, user_header: &str, parse_header: Option<FHTTP_ParseHeader<'static>>,
        adjust: Option<FHTTP_Adjust<'static>>, flags: THTTP_Flags, timeout: impl Into<TTimeout>,
    ) -> Result<Self, CException> {
        conn_initer();
        let timeout = timeout.into();
        let Some(mut x_net_info) = net_info.cloned().or_else(|| conn_net_info_create_internal(b"")) else {
            NCBI_THROW!(CIO_Exception, eUnknown = "eIO_Unknown", "CConn_HttpStream::CConn_HttpStream():  Unable to build connection parameters");
        };
        if let Some(url) = url
            && !conn_net_info_parse_url(&mut x_net_info, url)
        {
            NCBI_THROW!(CIO_Exception, eInvalidArg = "eIO_InvalidArg", STR!("CConn_HttpStream::CConn_HttpStream():  Bad URL \"", url, "\""));
        }
        conn_net_info_override_user_header(&mut x_net_info, user_header);
        if timeout != kDefaultTimeout {
            x_net_info.timeout = timeout.or(None);
        }
        let status_data = TStatusData::default();
        let parse_header = x_parse_header(&status_data, parse_header);
        /* `sx_Adjust()`, without a new URL */
        let adjust = adjust.unwrap_or_else(|| Box::new(|_net_info, _failure_count| -1));
        let connector = http_create_connector_ex(Some(&x_net_info), flags, Some(parse_header), Some(adjust));
        Ok(Self::x_new(connector, status_data, timeout, false))
    }

    /// `CConn_ServiceStream`
    pub fn new_service(
        service: &[u8], types: TSERV_Type, net_info: Option<&SConnNetInfo>, mut extra: SSERVICE_Extra, timeout: impl Into<TTimeout>,
    ) -> Result<Self, CException> {
        conn_initer();
        let timeout = timeout.into();
        let Some(mut x_net_info) = net_info.cloned().or_else(|| conn_net_info_create(service)) else {
            NCBI_THROW!(CIO_Exception, eUnknown = "eIO_Unknown", "CConn_ServiceStream::CConn_ServiceStream():  Unable to build connection parameters");
        };
        if timeout != kDefaultTimeout {
            x_net_info.timeout = timeout.or(None);
        }
        let status_data = TStatusData::default();
        extra.parse_header = Some(x_parse_header(&status_data, extra.parse_header.take()));
        let connector = service_create_connector_ex(service, types, Some(&x_net_info), extra);
        Ok(Self::x_new(connector, status_data, timeout, types & fSERV_DelayOpen != 0))
    }

    /// `good()`: neither the end nor an error was found
    pub fn good(&self) -> bool {
        !self.m_Eof && !self.m_Bad
    }

    pub fn bad(&self) -> bool {
        self.m_Bad
    }

    pub fn eof(&self) -> bool {
        self.m_Eof
    }

    /// Get CONNection handle; none if the connection is not established
    pub fn get_conn(&mut self) -> Option<&mut SConnection<'static>> {
        if self.m_Bad { None } else { self.m_CSb.get_conn() }
    }

    /// `CONN_Description()` of the connection, if it is established
    pub fn description(&self) -> Option<string> {
        if self.m_Bad { None } else { self.m_CSb.description() }
    }

    /// The status of the last I/O with `eIO_Close`
    pub fn status(&mut self, dir: EIO_Event) -> EIO_Status {
        self.m_CSb.status(dir)
    }

    /// Code and text of the last response
    pub fn get_status_data(&self) -> SHTTP_StatusData {
        self.m_StatusData.lock().unwrap_or_else(|e| e.into_inner()).clone()
    }

    pub fn write(&mut self, data: &[u8]) -> bool {
        if !self.good() {
            return false;
        }
        if self.m_CSb.sputn(data) != data.len() {
            self.m_Bad = true;
        }
        self.good()
    }

    pub fn flush(&mut self) -> bool {
        if self.good() && !self.m_CSb.sync() {
            self.m_Bad = true;
        }
        self.good()
    }

    /// `peek()`: sends what was written, and waits for the reply. Whether there is anything to read
    pub fn peek(&mut self) -> bool {
        if self.good() && !self.m_CSb.underflow() {
            self.m_Eof = true;
        }
        self.good()
    }

    /// Returns how many bytes were read, which are fewer only at the end or after an error
    pub fn read(&mut self, buf: &mut [u8]) -> usize {
        if !self.good() {
            return 0;
        }
        let n = self.m_CSb.sgetn(buf);
        if n != buf.len() {
            self.m_Eof = true;
        }
        n
    }

    /// `CStreamUtils::Readsome()`: waits only for the first byte
    pub fn readsome(&mut self, buf: &mut [u8]) -> usize {
        if !self.good() {
            return 0;
        }
        let n = self.x_readsome(buf);
        if n != 0 || !self.good() {
            return n;
        }
        // No buffered data found, try to read from the real source
        let mut count = self.read(&mut buf[..1]);
        if count != 0 && buf.len() > 1 {
            // Read more data
            count += self.x_readsome(&mut buf[1..]);
            self.m_Eof = false;
        }
        count
    }

    fn x_readsome(&mut self, buf: &mut [u8]) -> usize {
        match self.m_CSb.in_avail() {
            None => {
                self.m_Eof = true;
                0
            }
            Some(avail) => {
                let n = avail.min(buf.len());
                self.read(&mut buf[..n])
            }
        }
    }

    /// The rest of the data
    pub fn read_rest(&mut self) -> string {
        let mut data = string::new();
        let mut buf = [0; 16384];
        while self.good() {
            let n = self.read(&mut buf);
            data.extend(&buf[..n]);
        }
        data
    }

    pub fn close(&mut self) -> EIO_Status {
        self.m_CSb.close()
    }
}
