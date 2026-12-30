//! connect/ncbi_conn_stream: CONN-based C++ streams
//!
//! `CConn_IOStream` and what makes one: `CConn_HttpStream` and `CConn_ServiceStream`. Left out: streams of sockets, pipes, FTP and memory,
//! `NcbiOpenURL()`, and the cancellation, which BLAST doesn't use.
use super::ncbi_conn_streambuf::CConn_Streambuf;
use super::ncbi_connection::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_core_cxx::conn_initer;
use super::ncbi_http_connector::*;
use super::ncbi_ipv6::libc_errno;
use super::ncbi_priv::cs;
use super::ncbi_server_info::SSERV_Info;
use super::ncbi_service::{SERV_ITER, TSERV_Type, fSERV_DelayOpen};
use super::ncbi_service_connector::*;
use super::ncbi_types::*;
use super::ncbi_util::ncbi_message_plus_error;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};
use core::ffi::{CStr, c_char, c_int, c_void};
use core::ptr::{null, null_mut};

/// `CIO_Exception`; the codes are those of `EIO_Status`
pub struct CIO_Exception;
impl CIO_Exception {
    pub const eInvalidArg: i32 = eIO_InvalidArg;
    pub const eUnknown: i32 = eIO_Unknown;
}

/// Helper class to fetch HTTP status code and text
#[derive(Default)]
pub struct SHTTP_StatusData {
    pub m_Code: i32,
    pub m_Text: string,
    pub m_Header: string,
}

impl SHTTP_StatusData {
    pub unsafe fn parse(&mut self, header: *const c_char) -> EHTTP_HeaderParse {
        *self = Self::default();
        let text = cs(header);
        let Some(eol) = text.windows(2).position(|w| w == b"\r\n") else {
            return eHTTP_HeaderError;
        };
        let (mut c, mut n): (c_int, c_int) = (0, 0);
        if libc::sscanf(header, c"HTTP/%*[0-9.] %u%n".as_ptr(), &raw mut c, &raw mut n) < 1 || eol < n as usize {
            return eHTTP_HeaderError;
        }
        self.m_Header = text.to_vec();
        self.m_Code = c;
        self.m_Text = text[n as usize..eol].trim_ascii().to_vec();
        eHTTP_HeaderSuccess
    }
}

/// What the callbacks of a stream need
struct SCallback {
    m_StatusData: SHTTP_StatusData,
    m_UserParseHeader: Option<FHTTP_ParseHeader>,
    m_UserData: *mut c_void,
    /// of the user's `SSERVICE_Extra`
    m_Reset: Option<FSERVICE_Reset>,
    m_Adjust: Option<FHTTP_Adjust>,
    m_Cleanup: Option<FSERVICE_Cleanup>,
    m_GetNextInfo: Option<FSERVICE_GetNextInfo>,
}

unsafe fn sx_reset(data: *mut c_void) {
    let svc = &*data.cast::<SCallback>();
    svc.m_Reset.expect("only set with this")(svc.m_UserData)
}

unsafe fn sx_service_adjust(net_info: *mut SConnNetInfo, data: *mut c_void, count: u32) -> i32 {
    let svc = &*data.cast::<SCallback>();
    svc.m_Adjust.expect("only set with this")(net_info, svc.m_UserData, count)
}

unsafe fn sx_cleanup(data: *mut c_void) {
    let svc = &*data.cast::<SCallback>();
    svc.m_Cleanup.expect("only set with this")(svc.m_UserData)
}

unsafe fn sx_get_next_info(data: *mut c_void, iter: SERV_ITER) -> *const SSERV_Info {
    let svc = &*data.cast::<SCallback>();
    svc.m_GetNextInfo.expect("only set with this")(svc.m_UserData, iter)
}

unsafe fn sx_parse_header(header: *const c_char, data: *mut c_void, code: i32) -> EHTTP_HeaderParse {
    let http = &mut *data.cast::<SCallback>();
    let rv = http.m_StatusData.parse(header);
    if rv != eHTTP_HeaderSuccess {
        return rv;
    }
    match http.m_UserParseHeader {
        Some(parse_header) => parse_header(header, http.m_UserData, code),
        None => eHTTP_HeaderSuccess,
    }
}

/// `CConn_HttpStream::sx_Adjust()`, without a new URL
unsafe fn sx_adjust(net_info: *mut SConnNetInfo, data: *mut c_void, failure_count: u32) -> i32 {
    let http = &*data.cast::<SCallback>();
    match http.m_Adjust {
        Some(adjust) => adjust(net_info, http.m_UserData, failure_count),
        None => -1,
    }
}

/// `CConn_IOStream`, for the `CConn_HttpStream` or `CConn_ServiceStream` that made it
pub struct CConn_IOStream {
    m_CSb: CConn_Streambuf,
    /// used until the connection is closed, so it must come after it
    m_Callback: *mut SCallback,
    m_Eof: bool,
    m_Bad: bool,
}

// Safety: all pointers are to its own data, or to the user's data for the callback, for which `new_http` and `new_service` are unsafe
unsafe impl Send for CConn_IOStream {}

/// Guards an `SConnNetInfo`
pub struct CConnNetInfo(pub *mut SConnNetInfo);

impl Drop for CConnNetInfo {
    fn drop(&mut self) {
        unsafe { conn_net_info_destroy(self.0) }
    }
}

unsafe fn x_set_user_header(net_info: *mut SConnNetInfo, user_header: &CStr, class: &str) -> Result<(), CException> {
    if !user_header.is_empty() && !conn_net_info_override_user_header(net_info, user_header.as_ptr()) {
        let message = ncbi_message_plus_error(b"Cannot set user header", *libc_errno(), b"");
        NCBI_THROW!(CIO_Exception, eUnknown = "eIO_Unknown", STR!(class, "::", class, "():  ", message));
    }
    Ok(())
}

impl CConn_IOStream {
    unsafe fn x_new(connector: impl FnOnce(*mut c_void) -> super::ncbi_connector::CONNECTOR, callback: SCallback, timeout: *const STimeout, delay_open: bool) -> Self {
        let m_Callback = Box::into_raw(Box::new(callback));
        let m_CSb = CConn_Streambuf::new(connector(m_Callback.cast()), timeout, delay_open);
        let m_Bad = m_CSb.status(eIO_Close) != eIO_Success;
        CConn_IOStream { m_CSb, m_Callback, m_Eof: false, m_Bad }
    }

    /// `CConn_HttpStream`: "net_info" and "url" may be missing
    ///
    /// # Safety
    /// The pointers must be valid; `user_data` until the stream is dropped.
    pub unsafe fn new_http(
        url: Option<&CStr>, net_info: *const SConnNetInfo, user_header: &CStr, parse_header: Option<FHTTP_ParseHeader>, adjust: Option<FHTTP_Adjust>,
        user_data: *mut c_void, flags: THTTP_Flags, timeout: *const STimeout,
    ) -> Result<Self, CException> {
        conn_initer();
        let x_net_info = CConnNetInfo(if net_info.is_null() { conn_net_info_create_internal(null()) } else { conn_net_info_clone(net_info) });
        if x_net_info.0.is_null() {
            NCBI_THROW!(CIO_Exception, eUnknown = "eIO_Unknown", "CConn_HttpStream::CConn_HttpStream():  Unable to build connection parameters");
        }
        if let Some(url) = url
            && !conn_net_info_parse_url(x_net_info.0, url.as_ptr())
        {
            NCBI_THROW!(CIO_Exception, eInvalidArg = "eIO_InvalidArg", STR!("CConn_HttpStream::CConn_HttpStream():  Bad URL \"", url.to_bytes(), "\""));
        }
        x_set_user_header(x_net_info.0, user_header, "CConn_HttpStream")?;
        if timeout != kDefaultTimeout {
            (*x_net_info.0).timeout = timeout;
        }
        let callback = SCallback { m_StatusData: SHTTP_StatusData::default(), m_UserParseHeader: parse_header, m_UserData: user_data, m_Reset: None, m_Adjust: adjust, m_Cleanup: None, m_GetNextInfo: None };
        let connector = |data| http_create_connector_ex(x_net_info.0, flags, Some(sx_parse_header), data, Some(sx_adjust), None);
        Ok(Self::x_new(connector, callback, timeout, false))
    }

    /// `CConn_ServiceStream`
    ///
    /// # Safety
    /// The pointers must be valid; the data in `extra` until the stream is dropped.
    pub unsafe fn new_service(service: &CStr, types: TSERV_Type, net_info: *const SConnNetInfo, extra: &SSERVICE_Extra, timeout: *const STimeout) -> Result<Self, CException> {
        conn_initer();
        let x_net_info = CConnNetInfo(if net_info.is_null() { conn_net_info_create(service.as_ptr()) } else { conn_net_info_clone(net_info) });
        if x_net_info.0.is_null() {
            NCBI_THROW!(CIO_Exception, eUnknown = "eIO_Unknown", "CConn_ServiceStream::CConn_ServiceStream():  Unable to build connection parameters");
        }
        if timeout != kDefaultTimeout {
            (*x_net_info.0).timeout = timeout;
        }
        let callback = SCallback {
            m_StatusData: SHTTP_StatusData::default(), m_UserParseHeader: extra.parse_header, m_UserData: extra.data, m_Reset: extra.reset,
            m_Adjust: extra.adjust, m_Cleanup: extra.cleanup, m_GetNextInfo: extra.get_next_info,
        };
        let connector = |data| {
            let xx_extra = SSERVICE_Extra {
                data,
                reset: extra.reset.map(|_| sx_reset as _),
                adjust: extra.adjust.map(|_| sx_service_adjust as _),
                cleanup: extra.cleanup.map(|_| sx_cleanup as _),
                parse_header: Some(sx_parse_header),
                get_next_info: extra.get_next_info.map(|_| sx_get_next_info as _),
                flags: extra.flags,
            };
            service_create_connector_ex(service.as_ptr(), types, x_net_info.0, Some(&xx_extra))
        };
        Ok(Self::x_new(connector, callback, timeout, types & fSERV_DelayOpen != 0))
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

    /// Get CONNection handle; NULL if the connection is not established
    pub fn get_conn(&self) -> CONN {
        if self.m_Bad { null_mut() } else { self.m_CSb.get_conn() }
    }

    /// The status of the last I/O with `eIO_Close`
    pub fn status(&self, dir: EIO_Event) -> EIO_Status {
        self.m_CSb.status(dir)
    }

    /// Code and text of the last response
    pub fn get_status_data(&self) -> &SHTTP_StatusData {
        unsafe { &(*self.m_Callback).m_StatusData }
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

impl Drop for CConn_IOStream {
    fn drop(&mut self) {
        // Explicitly close so that the callbacks are not used out of context.
        self.m_CSb.close();
        drop(unsafe { Box::from_raw(self.m_Callback) });
    }
}
