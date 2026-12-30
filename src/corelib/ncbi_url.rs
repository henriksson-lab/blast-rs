//! corelib/ncbi_url: `CUrl`, parsing and composing of URLs
//!
//! With the default encoder. Left out, as nothing here needs it: changing parts of a URL (`Adjust`, `SetXxx`), looking up arguments,
//! and index queries (`CUrl::enable_parsing_as_index`, off by default).
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use super::string;
use crate::STR;

/// The scheme of a service name
const NCBI_SCHEME_SERVICE: &[u8] = b"ncbilb";

pub struct CUrlParserException;
impl CUrlParserException {
    pub const eFormat: i32 = 0;
}

fn s_format_error(msg: string, pos: usize) -> CException {
    CException::new(file!(), line!(), "CUrlParserException", CUrlParserException::eFormat, msg).code_string("Url format error").parse_pos(pos as u64)
}

/// `NStr::EUrlEncode`: the tables that keep more than `NStr::url_encode` does. All of them keep letters and digits.
#[derive(Clone, Copy, PartialEq)]
pub enum EUrlEncode {
    /// Convert all non-alphanum chars, spaces are converted to '+'
    eUrlEnc_ProcessMarkChars,
    eUrlEnc_URIUserinfo,
    eUrlEnc_URIPath,
    /// and `eUrlEnc_URIQueryName`, which is the same
    eUrlEnc_URIQueryValue,
    eUrlEnc_URIFragment,
}
pub use EUrlEncode::*;

/// `NStr::URLEncode`
pub fn url_encode(str: &[u8], flag: EUrlEncode) -> string {
    let kept: &[u8] = match flag {
        eUrlEnc_ProcessMarkChars => b"",
        eUrlEnc_URIUserinfo => b"!$&'()*+,-.;=_~",
        eUrlEnc_URIPath => b"!$&'()*+,-./:;=@_~",
        eUrlEnc_URIQueryValue => b"!$'()-./:?@_~",
        eUrlEnc_URIFragment => b"!$&'()*+,-./:;=?@_~",
    };
    let mut dst = string::with_capacity(str.len());
    for &c in str {
        if c.is_ascii_alphanumeric() || kept.contains(&c) {
            dst.push(c);
        } else if c == b' ' && flag == eUrlEnc_ProcessMarkChars {
            dst.push(b'+');
        } else {
            dst.extend_from_slice(format!("%{c:02X}").as_bytes());
        }
    }
    dst
}

/// `NStr::URLDecode` with `eUrlDec_Percent`: a '+' stays
fn s_url_decode_percent(str: &[u8]) -> string {
    str.split(|c| *c == b'+').map(NStr::url_decode).collect::<Vec<_>>().join(&b'+')
}

fn s_find_first_of(str: &[u8], chars: &[u8]) -> Option<usize> {
    str.iter().position(|c| chars.contains(c))
}

fn s_find(str: &[u8], what: &[u8]) -> Option<usize> {
    str.windows(what.len()).position(|w| w == what)
}

/// The arguments of a URL
#[derive(Default, Clone)]
pub struct CUrlArgs {
    m_Args: Vec<(string, string)>,
}

impl CUrlArgs {
    pub fn new(query: &[u8]) -> Result<Self, CException> {
        let mut r = Self::default();
        r.set_query_string(query)?;
        Ok(r)
    }

    pub fn set_query_string(&mut self, query: &[u8]) -> Result<(), CException> {
        // Parse and decode query string
        let len = query.len();
        // No spaces are allowed in the parameter string
        if let Some(err_pos) = s_find_first_of(query, b" \t\r\n") {
            return Err(s_format_error(STR!("Space character in URL arguments: \"", query, "\""), err_pos + 1));
        }
        let mut beg = 0;
        while beg < len {
            // ignore ampersand and "&amp;"
            if query[beg] == b'&' {
                beg += 1;
                if beg < len && query[beg..len.min(beg + 4)].eq_ignore_ascii_case(b"amp;") {
                    beg += 4;
                }
                continue;
            }
            let mut mid = s_find_first_of(&query[beg..], b"=&").map_or(len, |x| x + beg);
            // '=' is the first char (empty name)? Skip to the next separator.
            if mid == beg {
                match query[beg..].iter().position(|c| *c == b'&') {
                    Some(x) => beg += x,
                    None => break,
                }
                continue;
            }
            let name = NStr::url_decode(&query[beg..mid]);
            let mut value = string::new();
            if query.get(mid) == Some(&b'=') {
                // has a value
                mid += 1;
                let end = query[mid..].iter().position(|c| *c == b'&').map_or(len, |x| x + mid);
                value = NStr::url_decode(&query[mid..end]);
                beg = end;
            } else {
                // has no value
                beg = mid;
            }
            self.m_Args.push((name, value));
        }
        Ok(())
    }

    /// With '&' between the arguments
    pub fn get_query_string(&self) -> string {
        let args: Vec<string> = self.m_Args.iter().map(|(name, value)| STR!(NStr::url_encode(name), "=", NStr::url_encode(value))).collect();
        args.join(&b'&')
    }
}

/// URL parser. Uses CUrlArgs to parse arguments.
#[derive(Default, Clone)]
pub struct CUrl {
    m_Scheme: string,
    /// generic schema includes '//' prefix
    m_IsGeneric: bool,
    m_User: string,
    m_Password: string,
    m_Host: string,
    m_Service: string,
    m_Port: string,
    m_Path: string,
    m_Fragment: string,
    m_ArgsList: Option<CUrlArgs>,
}

impl CUrl {
    pub fn new(url: &[u8]) -> Result<Self, CException> {
        let mut r = Self::default();
        r.set_url(url)?;
        Ok(r)
    }

    pub fn get_scheme(&self) -> &string {
        &self.m_Scheme
    }

    pub fn is_service(&self) -> bool {
        !self.m_Service.is_empty()
    }

    fn have_args(&self) -> bool {
        self.m_ArgsList.as_ref().is_some_and(|x| !x.m_Args.is_empty())
    }

    fn x_set_service(&mut self, service: &[u8]) {
        self.m_Service = NStr::url_decode(service);
    }

    fn x_set_port(&mut self, port: &[u8]) -> Result<(), CException> {
        NStr::string_to_int(port, 0, 10)?;
        self.m_Port = port.to_vec();
        Ok(())
    }

    /// Check if the URL's first part, up to a ':', is a host and what follows is a port
    fn x_is_host_port(&mut self, scheme: &[u8], unparsed: &mut string) -> Result<bool, CException> {
        if scheme.is_empty() || [&b"http"[..], b"https", b"file", b"ftp"].contains(&&scheme.to_ascii_lowercase()[..]) {
            return Ok(false);
        }
        let port_end = s_find_first_of(unparsed, b"/?#").unwrap_or(unparsed.len());
        let port = unparsed[..port_end].to_vec();
        if port.is_empty() || port[0] == b'0' || port.len() > 5 || !port.iter().all(u8::is_ascii_digit) {
            return Ok(false);
        }
        if NStr::string_to_int(&port, 0, 10)? > 65535 {
            return Ok(false);
        }
        self.m_Host = scheme.to_vec();
        self.m_Service.clear();
        self.x_set_port(&port)?;
        unparsed.drain(..port_end);
        Ok(true)
    }

    pub fn set_url(&mut self, orig_url: &[u8]) -> Result<(), CException> {
        *self = Self::default();
        let mut unparsed: string;

        // Special case - service name does not contain any URL reserved symbols (they must be URL-encoded).
        if s_find_first_of(orig_url, b":/.?#").is_none() {
            self.x_set_service(orig_url);
            return Ok(());
        }

        // Special case: "//" in the arguments
        let pos = s_find(orig_url, b"//");
        let question_mark_pos = orig_url.iter().position(|c| *c == b'?');
        let slashes_are_in_args = matches!((question_mark_pos, pos), (Some(q), Some(p)) if q < p);
        if let Some(pos) = pos.filter(|_| !slashes_are_in_args) {
            self.m_IsGeneric = true;
            if pos > 0 && orig_url[pos - 1] == b':' {
                self.m_Scheme = orig_url[..pos - 1].to_vec();
            }
            let mut offset = pos + 2;
            unparsed = orig_url[pos + 2..].to_vec();
            let end = s_find_first_of(&unparsed, b"/?#").unwrap_or(unparsed.len());
            let authority: string = unparsed.drain(..end).collect();

            let mut host;
            if let Some(pos) = authority.iter().position(|c| *c == b'@') {
                offset += pos;
                let user_info = &authority[..pos];
                host = authority[pos + 1..].to_vec();
                if let Some(pos) = user_info.iter().position(|c| *c == b':') {
                    self.m_User = s_url_decode_percent(&user_info[..pos]);
                    self.m_Password = s_url_decode_percent(&user_info[pos + 1..]);
                } else {
                    self.m_User = s_url_decode_percent(user_info);
                }
            } else {
                host = authority;
            }

            // Find port position, if any. Take care of IPv6 literals.
            let port = if host.first() == Some(&b'[') {
                let Some(pos) = host.iter().position(|c| *c == b']') else {
                    return Err(s_format_error(STR!("Unmatched '[' in the URL: \"", orig_url, "\""), offset.wrapping_sub(1)));
                };
                (host.get(pos + 1) == Some(&b':')).then_some(pos + 1)
            } else {
                host.iter().position(|c| *c == b':')
            };
            if let Some(pos) = port {
                if let Err(e) = self.x_set_port(&host[pos + 1..]) {
                    if !e.is_a("CStringException") {
                        return Err(e);
                    }
                    return Err(s_format_error(STR!("Invalid port value: \"", orig_url, "\""), pos + 1));
                }
                host.truncate(pos);
            }

            let service_scheme = STR!("+", NCBI_SCHEME_SERVICE);
            let scheme_svc_pos = self.m_Scheme.windows(service_scheme.len()).rposition(|w| w.eq_ignore_ascii_case(&service_scheme));
            if let Some(scheme_svc_pos) = scheme_svc_pos.filter(|x| *x > 0) {
                self.m_Scheme.truncate(scheme_svc_pos);
                self.x_set_service(&host);
            } else if self.m_Scheme.eq_ignore_ascii_case(NCBI_SCHEME_SERVICE) {
                self.m_Scheme.clear();
                self.x_set_service(&host);
            } else {
                self.m_Host = host;
                self.m_Service.clear();
            }
        } else if let Some(scheme_end) = orig_url.iter().position(|c| *c == b':') {
            let scheme = &orig_url[..scheme_end];
            unparsed = orig_url[scheme_end + 1..].to_vec();
            if !self.x_is_host_port(scheme, &mut unparsed)? {
                self.m_Scheme = scheme.to_vec();
            }
        } else {
            unparsed = orig_url.to_vec();
        }

        if unparsed.is_empty() {
            return Ok(());
        }
        if unparsed[0] == b'/' {
            // Path present
            let pos = s_find_first_of(&unparsed, b"?#");
            self.m_Path = NStr::url_decode(&unparsed[..pos.unwrap_or(unparsed.len())]);
            let Some(pos) = pos else { return Ok(()) };
            unparsed.drain(..pos);
        }
        if unparsed[0] == b'?' {
            // Arguments present
            let pos = unparsed.iter().position(|c| *c == b'#');
            self.m_ArgsList = Some(CUrlArgs::new(&unparsed[1..pos.unwrap_or(unparsed.len())])?);
            let Some(pos) = pos else { return Ok(()) };
            unparsed.drain(..pos);
        }
        if unparsed[0] == b'#' {
            self.m_Fragment = s_url_decode_percent(&unparsed[1..]);
        } else {
            // Non-empty path without leading slash - probably a scheme with a path
            self.m_Path = NStr::url_decode(&unparsed);
        }
        Ok(())
    }

    /// Compose the URL, with '&' between the arguments
    pub fn compose_url(&self) -> string {
        let mut url = string::new();
        // Host-only URLs should include "//" prefix.
        let host_only = (self.is_service() || !self.m_Host.is_empty())
            && self.m_Scheme.is_empty()
            && !self.m_IsGeneric
            && self.m_User.is_empty()
            && self.m_Password.is_empty()
            && self.m_Port.is_empty()
            && self.m_Path.is_empty()
            && self.m_Fragment.is_empty()
            && !self.have_args();
        if host_only && self.is_service() {
            // Do not add scheme and leading "//" for services.
            return url_encode(&self.m_Service, eUrlEnc_ProcessMarkChars);
        }
        url.extend_from_slice(&self.m_Scheme);
        if self.is_service() && self.m_Scheme != NCBI_SCHEME_SERVICE {
            if !self.m_Scheme.is_empty() {
                url.push(b'+');
            }
            url.extend_from_slice(NCBI_SCHEME_SERVICE);
        }
        if self.is_service() || !self.m_Scheme.is_empty() {
            url.push(b':');
        }
        if host_only || self.m_IsGeneric || self.is_service() {
            url.extend_from_slice(b"//");
        }
        url.extend_from_slice(&url_encode(&self.m_User, eUrlEnc_URIUserinfo));
        if !self.m_Password.is_empty() {
            url.push(b':');
            url.extend_from_slice(&url_encode(&self.m_Password, eUrlEnc_URIUserinfo));
        }
        if !self.m_User.is_empty() || !self.m_Password.is_empty() {
            url.push(b'@');
        }
        if self.is_service() {
            url.extend_from_slice(&url_encode(&self.m_Service, eUrlEnc_ProcessMarkChars));
        } else {
            url.extend_from_slice(&self.m_Host);
        }
        if !self.m_Port.is_empty() {
            url.push(b':');
            url.extend_from_slice(&self.m_Port);
        }
        url.extend_from_slice(&url_encode(&self.m_Path, eUrlEnc_URIPath));
        if self.have_args() {
            url.push(b'?');
            url.extend_from_slice(&self.m_ArgsList.as_ref().map(CUrlArgs::get_query_string).unwrap_or_default());
        }
        if !self.m_Fragment.is_empty() {
            url.push(b'#');
            url.extend_from_slice(&url_encode(&self.m_Fragment, eUrlEnc_URIFragment));
        }
        url
    }
}
