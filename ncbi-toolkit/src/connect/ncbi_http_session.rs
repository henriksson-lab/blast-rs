//! connect/ncbi_http_session: `CHttpSession`, HTTP requests
//!
//! Only `CHttpSession::Get(url, timeout, retries)`, for `CUsageReport`, which looks at nothing but the status. Left out is what other
//! callers need: other methods, form data, services, proxies and credentials of a session, retry processing (off by default), and
//! cookies, which only matter for more requests of the same session or a redirect.
use super::ncbi_conn_stream::{CConn_IOStream, SHTTP_StatusData};
use super::ncbi_connutil::*;
use super::ncbi_http_connector::*;
use super::ncbi_types::{STimeout, kDefaultTimeout};
use crate::NCBI_THROW;
use crate::corelib::ncbi_url::CUrl;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use std::sync::{Arc, Mutex};

pub struct CHttpSessionException;
impl CHttpSessionException {
    pub const eConnFailed: i32 = 0;
}

/// HTTP response
#[derive(Clone, Default)]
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

/// `CHttpRequest::sx_ParseHeader`. The original asks the stream for the status, which reads the header the same way.
fn sx_parse_header(resp: &mut CHttpResponse, http_header: &[u8]) -> EHTTP_HeaderParse {
    let mut status = SHTTP_StatusData::default();
    status.parse(http_header);
    resp.m_StatusCode = status.m_Code;
    resp.m_StatusText = status.m_Text;
    // Always read response body - normal content or error.
    eHTTP_HeaderContinue
}

/// `CHttpRequest::sx_Adjust`
fn sx_adjust(resp: &CHttpResponse, failure_count: u32) -> i32 {
    match failure_count {
        u32::MAX => -1, // no new URL
        0 => 1,         // a redirect: would set the headers of the request, of which there are none
        _ => match resp.m_StatusCode {
            400 | 403 | 404 | 405 | 406 | 410 => 0, // stop
            _ => 1,                                 // ok to retry
        },
    }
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
        let response = Arc::new(Mutex::new(CHttpResponse::default()));
        let Some(mut net_info) = conn_net_info_create(b"") else {
            NCBI_THROW!(CHttpSessionException, eConnFailed, "Failed to create SConnNetInfo");
        };
        net_info.req_method = eReqMethod_Get;
        // Set scheme if given in URL (only if http(s) since this is CHttpRequest).
        if url.get_scheme().eq_ignore_ascii_case(b"https") {
            net_info.scheme = eURL_Https;
        } else if url.get_scheme().eq_ignore_ascii_case(b"http") {
            net_info.scheme = eURL_Http;
        }
        if timeout.is_some() {
            net_info.timeout = timeout;
        }
        if let Some(retries) = retries {
            net_info.max_try = x_retries_to_maxtry(retries);
        }
        let (resp1, resp2) = (response.clone(), response.clone());
        let parse_header: FHTTP_ParseHeader = Box::new(move |header, _error| sx_parse_header(&mut resp1.lock().unwrap_or_else(|e| e.into_inner()), header));
        let adjust: FHTTP_Adjust = Box::new(move |_net_info, count| sx_adjust(&resp2.lock().unwrap_or_else(|e| e.into_inner()), count));
        let url = url.compose_url();
        let mut stream =
            CConn_IOStream::new_http(Some(&url), Some(&net_info), "", Some(parse_header), Some(adjust), fHTTP_AdjustOnRedirect, kDefaultTimeout)?;
        // Send data to the server and close output stream.
        stream.peek();
        drop(stream);
        let response = response.lock().unwrap_or_else(|e| e.into_inner()).clone();
        Ok(response)
    }
}
