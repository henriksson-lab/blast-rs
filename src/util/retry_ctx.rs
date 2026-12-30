//! util/retry_ctx: what a server says about a retry of the request, in the header of its reply.
//!
//! Left out: writing such headers (`GetValues()`).
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

const kHeader_Stop: &[u8] = b"X-NCBI-Retry-Stop";
const kHeader_Delay: &[u8] = b"X-NCBI-Retry-Delay";
const kHeader_Args: &[u8] = b"X-NCBI-Retry-Args";
const kHeader_Url: &[u8] = b"X-NCBI-Retry-URL";
const kHeader_Content: &[u8] = b"X-NCBI-Retry-Content";
const kContent_None: &[u8] = b"no_content";
const kContent_FromResponse: &[u8] = b"from_response";
const kContent_Value: &[u8] = b"content:";

/// Content override flags; none: no content provided, send the original request data
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EContentOverride {
    /// Do not send any content on retry
    eNoContent,
    /// On retry send content from the response body
    eFromResponse,
    /// On retry send content from the response header
    eData,
}

/// `CRetryContext`, `CHttpRetryContext`
#[derive(Default, Clone)]
pub struct CHttpRetryContext {
    /// STOP flag with the reason
    pub m_StopReason: Option<string>,
    /// in seconds
    pub m_Delay: Option<f64>,
    pub m_Args: Option<string>,
    pub m_Url: Option<string>,
    pub m_ContentOverride: Option<EContentOverride>,
    pub m_Content: string,
    /// Another retry attempt has been requested (any new headers except STOP received in the last reply).
    pub m_NeedRetry: bool,
    /// The client should reconnect (e.g. if URL or args have changed)
    pub m_NeedReconnect: bool,
}

impl CHttpRetryContext {
    /// Clear all options.
    pub fn reset(&mut self) {
        *self = Self::default();
    }

    /// `IsSetContent()`
    pub fn is_set_content(&self) -> bool {
        matches!(self.m_ContentOverride, Some(EContentOverride::eData | EContentOverride::eFromResponse)) && !self.m_Content.is_empty()
    }

    pub fn parse_header(&mut self, http_header: &[u8]) -> Result<(), CException> {
        self.m_ContentOverride = None;
        self.m_Content.clear();
        self.m_NeedRetry = false;

        for line in http_header.split(|c| b"\r\n".contains(c)) {
            let Some(delim) = line.iter().position(|&c| c == b':').filter(|&d| d > 0) else {
                // skip lines without delimiter - can be HTTP status or something else.
                continue;
            };
            let name = &line[..delim];
            let value = NStr::truncate_spaces(&line[delim + 1..]);

            if name.eq_ignore_ascii_case(kHeader_Stop) {
                self.m_StopReason = Some(value.to_vec());
                continue; // Do not set NeedRetry flag.
            } else if name.eq_ignore_ascii_case(kHeader_Delay) {
                self.m_Delay = Some(NStr::string_to_double(value, 0)?);
            } else if name.eq_ignore_ascii_case(kHeader_Args) {
                self.m_Args = Some(value.to_vec());
            } else if name.eq_ignore_ascii_case(kHeader_Url) {
                self.m_Url = Some(value.to_vec());
            } else if name.eq_ignore_ascii_case(kHeader_Content) {
                if value.eq_ignore_ascii_case(kContent_None) {
                    self.m_ContentOverride = Some(EContentOverride::eNoContent);
                } else if value.eq_ignore_ascii_case(kContent_FromResponse) {
                    self.m_ContentOverride = Some(EContentOverride::eFromResponse);
                } else if value.len() >= kContent_Value.len() && value[..kContent_Value.len()].eq_ignore_ascii_case(kContent_Value) {
                    self.m_ContentOverride = Some(EContentOverride::eData);
                    self.m_Content = NStr::url_decode(&value[kContent_Value.len()..]);
                }
            } else {
                continue;
            }
            self.m_NeedRetry = true;
            // Any retry must force reconnecting.
            self.m_NeedReconnect = true;
        }
        Ok(())
    }
}

#[test]
fn test_parse_header() {
    let mut ctx = CHttpRetryContext::default();
    let header = STR!("HTTP/1.1 200 OK\r\nX-NCBI-Retry-Delay: 1.5\r\nx-ncbi-retry-url:  http://a/b?c \r\nX-NCBI-Retry-Content: content:a%20b+c\r\n\r\n");
    ctx.parse_header(&header).unwrap();
    assert_eq!((ctx.m_Delay, ctx.m_Url.as_deref(), &ctx.m_Content[..]), (Some(1.5), Some(&b"http://a/b?c"[..]), &b"a b c"[..]));
    assert!(ctx.m_NeedRetry && ctx.is_set_content());
    ctx.parse_header(b"HTTP/1.1 200 OK\r\nX-NCBI-Retry-Stop: no\r\n\r\n").unwrap();
    assert!(!ctx.m_NeedRetry && ctx.m_StopReason.as_deref() == Some(b"no"));
}
