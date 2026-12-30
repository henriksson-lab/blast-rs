//! connect/ncbi_http_session: `CHttpSession`, HTTP requests
//!
//! Only `CHttpSession::Get(url, timeout, retries)`, for `CUsageReport`, which looks at nothing but the status. Left out is what other
//! callers need: other methods, form data, services, proxies and credentials of a session, retry processing (off by default), and
//! cookies, which only matter for more requests of the same session or a redirect.
use super::ncbi_conn_stream::{CConn_IOStream, CConnNetInfo};
use super::ncbi_connutil::*;
use super::ncbi_http_connector::*;
use super::ncbi_types::{STimeout, kDefaultTimeout};
use crate::NCBI_THROW;
use crate::corelib::ncbi_url::CUrl;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use core::ffi::{c_char, c_int, c_void};
use core::ptr::null;
use std::ffi::CString;

pub struct CHttpSessionException;
impl CHttpSessionException {
    pub const eConnFailed: i32 = 0;
}

/// HTTP response
#[derive(Default)]
pub struct CHttpResponse {
    m_StatusCode: i32,
    m_StatusText: string,
}

impl CHttpResponse {
    /// 0 if there was no response
    pub fn get_status_code(&self) -> i32 {
        self.m_StatusCode
    }

    pub fn get_status_text(&self) -> &string {
        &self.m_StatusText
    }
}

/// `x_RetriesToMaxtry`
fn x_retries_to_maxtry(retries: u16) -> u16 {
    retries.saturating_add(1)
}

/// `CHttpRequest::sx_ParseHeader`: `user_data` is the response. The original asks the stream for the status, which reads the header the
/// same way.
unsafe fn sx_parse_header(http_header: *const c_char, user_data: *mut c_void, _server_error: i32) -> EHTTP_HeaderParse {
    let resp = &mut *user_data.cast::<CHttpResponse>();
    let mut status = super::ncbi_conn_stream::SHTTP_StatusData::default();
    status.parse(http_header);
    resp.m_StatusCode = status.m_Code;
    resp.m_StatusText = status.m_Text;
    // Always read response body - normal content or error.
    eHTTP_HeaderContinue
}

/// `CHttpRequest::sx_Adjust`
unsafe fn sx_adjust(net_info: *mut SConnNetInfo, user_data: *mut c_void, failure_count: u32) -> c_int {
    if failure_count == u32::MAX {
        return -1; // no new URL
    }
    let resp = &*user_data.cast::<CHttpResponse>();
    if failure_count != 0 {
        return match resp.m_StatusCode {
            400 | 403 | 404 | 405 | 406 | 410 => 0, // stop
            _ => 1,                                 // ok to retry
        };
    }
    // a redirect: the headers of the request, of which there are none
    conn_net_info_override_user_header(net_info, c"".as_ptr()) as c_int
}

/// `CHttpSession` of HTTP/1.0
#[derive(Default)]
pub struct CHttpSession;

impl CHttpSession {
    /// `Get`: the default timeout if it is none, and the default number of retries
    pub fn get(&self, url: &CUrl, timeout: Option<STimeout>, retries: Option<u16>) -> Result<CHttpResponse, CException> {
        if url.is_service() {
            NCBI_THROW!(CHttpSessionException, eConnFailed, "HTTP requests to services are not supported");
        }
        super::ncbi_core_cxx::conn_initer();
        let mut response = Box::new(CHttpResponse::default());
        unsafe {
            let net_info = CConnNetInfo(conn_net_info_create(null()));
            if net_info.0.is_null() {
                NCBI_THROW!(CHttpSessionException, eConnFailed, "Failed to create SConnNetInfo");
            }
            (*net_info.0).req_method = eReqMethod_Get;
            // Set scheme if given in URL (only if http(s) since this is CHttpRequest).
            if url.get_scheme().eq_ignore_ascii_case(b"https") {
                (*net_info.0).scheme = eURL_Https;
            } else if url.get_scheme().eq_ignore_ascii_case(b"http") {
                (*net_info.0).scheme = eURL_Http;
            }
            if let Some(sto) = timeout {
                conn_net_info_set_timeout(net_info.0, &sto);
            }
            if let Some(retries) = retries {
                (*net_info.0).max_try = x_retries_to_maxtry(retries) as _;
            }
            let url = CString::new(url.compose_url()).unwrap_or_default();
            // Safety: the stream is gone before the response
            let mut stream = CConn_IOStream::new_http(
                Some(&url), net_info.0, c"", Some(sx_parse_header), Some(sx_adjust), (&raw mut *response).cast(), fHTTP_AdjustOnRedirect, kDefaultTimeout,
            )?;
            // Send data to the server and close output stream.
            stream.peek();
        }
        Ok(*response)
    }
}
