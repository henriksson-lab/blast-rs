//! connect/ncbi_http_connector: Implement CONNECTOR for the HTTP-based network connection
//!
//! Left out: the printout of connections for debugging (`CONN_DEBUG_PRINTOUT`), `HTTP_SetNcbiMessageHook()`, and the deprecated coding of
//! URLs (`fHCC_*`), which BLAST never uses.
use super::ncbi_ansi_ext::strncpy0;
use super::ncbi_base64::*;
use super::ncbi_buffer::*;
use super::ncbi_connector::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_ipv6::libc_errno;
use super::ncbi_priv::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use super::ncbi_util::*;
use crate::corelib::string;
use crate::{CONN_SET_METHOD, CORE_LOG_ERRNO_X, CORE_LOG_X, STR};
use core::ffi::{CStr, c_char, c_int, c_void};
use core::ptr::{null, null_mut};
use libc::{strcasecmp, strcspn, strlen, strncasecmp, strspn};
use std::ffi::CString;

/* ncbi_comm.h */
pub const NCBID_WEBPATH: &CStr = c"/Service/ncbid.cgi";
pub const NCBI_DISP_VERSION: &str = "1.2";
pub const HTTP_CONNECTION_INFO: &str = "Connection-Info:";
pub const HTTP_DISP_FAILURES: &str = "Dispatcher-Failures:";
const HTTP_NCBI_MESSAGE: &str = "NCBI-Message:";
const HTTP_NCBI_SID: &str = "NCBI-SID:";
const HTTP_NCBI_PHID: &str = "NCBI-PHID:";
const HTTP_TRACESTATE: &str = "tracestate:";
const HTTP_TRACEPARENT: &str = "traceparent:";

pub type THTTP_Flags = u32;
/// See HTTP_CreateConnectorEx()
pub const fHTTP_AutoReconnect: THTTP_Flags = 0x1;
/// Connector will really flush on Flush()
pub const fHTTP_Flushable: THTTP_Flags = 0x2;
/// Keep HTTP header (see limitations)
pub const fHTTP_KeepHeader: THTTP_Flags = 0x4;
/// HTTP/1.1 pushes out auth if present
pub const fHTTP_PushAuth: THTTP_Flags = 0x10;
/// HTTP/1.1 writes through (chunked)
pub const fHTTP_WriteThru: THTTP_Flags = 0x20;
/// Do not use SOCK_SetReadOnWrite()
pub const fHTTP_NoUpread: THTTP_Flags = 0x40;
/// Do not collect incoming data in "Write" mode before switching into "Read" mode for storing yet unread data in internal buffer
pub const fHTTP_DropUnread: THTTP_Flags = 0x80;
/// No auto-retries allowed
pub const fHTTP_NoAutoRetry: THTTP_Flags = 0x100;
/// Do not add NCBI SID automagically
pub const fHTTP_NoAutomagicSID: THTTP_Flags = 0x200;
/// Any redirect will be honored
pub const fHTTP_UnsafeRedirects: THTTP_Flags = 0x400;
/// Call adjust routine for redirects, too
pub const fHTTP_AdjustOnRedirect: THTTP_Flags = 0x800;

/// The extended version HTTP_CreateConnectorEx() is able to track the HTTP response chain and also change the URL of the server
/// "on-the-fly":
pub type EHTTP_HeaderParse = i32;
/// Parse failed, treat as a server error
pub const eHTTP_HeaderError: EHTTP_HeaderParse = 0;
/// Parse succeeded, retain server status
pub const eHTTP_HeaderSuccess: EHTTP_HeaderParse = 1;
/// Parse succeeded, continue with body
pub const eHTTP_HeaderContinue: EHTTP_HeaderParse = 2;
/// Parse succeeded, no more processing
pub const eHTTP_HeaderComplete: EHTTP_HeaderParse = 3;
/// server_error: != 0 if HTTP error (NOT 2xx code)
pub type FHTTP_ParseHeader = unsafe fn(http_header: *const c_char, user_data: *mut c_void, server_error: i32) -> EHTTP_HeaderParse;
/// failure_count: how many failures since last successful open. Returns 0 if not adjusted, -1 if there was no change
pub type FHTTP_Adjust = unsafe fn(net_info: *mut SConnNetInfo, user_data: *mut c_void, failure_count: u32) -> i32;
/// disposal of user_data
pub type FHTTP_Cleanup = unsafe fn(user_data: *mut c_void);

const HTTP_SOAK_READ_SIZE: usize = 16384;

/// Connection states, see table below
type EConnState = u32;
const eCS_NotInitiated: EConnState = 0;
const eCS_WriteRequest: EConnState = 1;
const eCS_FlushRequest: EConnState = 2;
const eCS_ReadHeader: EConnState = 3;
const eCS_ReadBody: EConnState = 4;
/// NB: |eCS_ReadBody
const eCS_DoneBody: EConnState = 5;
/// NB: |eCS_DoneBody
const eCS_Discard: EConnState = 7;
/// NB: |eCS_Discard
const eCS_Eom: EConnState = 0xF;

/// Whether the connector is allowed to connect. NB:  In order to be able to connect, fCC_Once must be set.
type ECanConnect = u32;
const fCC_None: ECanConnect = 0;
const fCC_Once: ECanConnect = 1;
const fCC_Unlimited: ECanConnect = 2;

type EExtractMode = u32;
const eEM_Drop: EExtractMode = 0;
const eEM_Wait: EExtractMode = 1;
const eEM_Read: EExtractMode = 2;
const eEM_Flush: EExtractMode = 3;

type ERetry = u32;
const eRetry_None: ERetry = 0;
const eRetry_Redirect: ERetry = 2;
const eRetry_Redirect303: ERetry = 3;
const eRetry_Authenticate: ERetry = 4;
const eRetry_ProxyAuthenticate: ERetry = 5;

struct SRetry {
    mode: ERetry,
    data: Option<CString>,
}

/// All internal data necessary to perform the (re)connect and I/O.
///
/// The following connection states are defined:
/// ```text
/// --------------+--------------------------------------------------+---------
///  NotInitiated | HTTP request needs to be (re-)initiated          |
///  WriteRequest | HTTP request body is being written               | != NULL
///  FlushRequest | HTTP request is being completed and flushed out  | != NULL
///   ReadHeader  | HTTP response header is being read               | != NULL
///    ReadBody   | HTTP response body is being read                 | != NULL
///    DoneBody   | HTTP body is all read out of the connection      | != NULL
///    Discard    | HTTP data (if any) to be discarded               | != NULL
///      Eom      | HTTP message has been completed (end of message) |
/// --------------+--------------------------------------------------+---------
/// ```
struct SHttpConnector {
    /// network configuration parameters
    net_info: *mut SConnNetInfo,
    /// callback to parse HTTP reply header
    parse_header: Option<FHTTP_ParseHeader>,
    /// user data handle for callbacks (CB)
    user_data: *mut c_void,
    /// on-the-fly net_info adjustment CB
    adjust: Option<FHTTP_Adjust>,
    /// cleanup callback
    cleanup: Option<FHTTP_Cleanup>,

    /// as passed to constructor
    flags: THTTP_Flags,
    /// if unsafe redirects are allowed
    unsafe_redir: ESwitch,
    /// whether more connections permitted
    can_connect: ECanConnect,
    /// connection state per table above
    conn_state: EConnState,
    /// website authorization sent
    auth_done: bool,
    /// proxy authorization sent
    proxy_auth_done: bool,
    /// keep-alive connection
    keepalive: bool,
    /// if writing/reading chunked, HTTP/1.1
    chunked: bool,
    /// if there's entity payload (body)/1.1
    entity: bool,
    /// if connection was re-used
    reused: bool,
    /// incr each minor failure since major
    minor_fault: u8,
    /// incr each major failure since open
    major_fault: u16,
    /// last HTTP response code
    http_code: u16,

    /// VHost in the request
    vhost: Option<CString>,

    /// socket;  NULL if not connected
    sock: SOCK,
    /// None(infinite) or the open timeout
    o_timeout: Option<STimeout>,
    /// None(infinite) or the write timeout
    w_timeout: Option<STimeout>,

    /// storage for HTTP reply
    http: BUF,
    /// storage to accumulate input data
    r_buf: BUF,
    /// storage to accumulate output data
    w_buf: BUF,
    /// pending message body size
    w_len: usize,

    /// expected to receive before end/EOF
    expected: TNCBI_BigCount,
    /// actually received so far
    received: TNCBI_BigCount,
}

const kZeroTimeout: STimeout = STimeout { sec: 0, usec: 0 };
const NO_COUNT: TNCBI_BigCount = TNCBI_BigCount::MAX;

fn tmo(timeout: &Option<STimeout>) -> *const STimeout {
    timeout.as_ref().map_or(null(), |t| t)
}

unsafe fn is_zero(timeout: *const STimeout) -> bool {
    !timeout.is_null() && (*timeout).sec | (*timeout).usec == 0
}

unsafe fn to_option(timeout: *const STimeout) -> Option<STimeout> {
    if timeout.is_null() { None } else { Some(*timeout) }
}

/// The start of each message
unsafe fn x_http(uuu: &SHttpConnector) -> string {
    STR!("[HTTP; ", conn_net_info_url(uuu.net_info), "]  ")
}

unsafe fn x_unsafe_redirect_ok(uuu: &mut SHttpConnector) -> bool {
    if uuu.unsafe_redir == eDefault {
        if uuu.flags & fHTTP_UnsafeRedirects == 0 {
            let mut val = [0 as c_char; 32];
            conn_net_info_get_value_internal((*uuu.net_info).svc.as_ptr(), c"HTTP_UNSAFE_REDIRECTS".as_ptr(), val.as_mut_ptr(), val.len(), null());
            uuu.unsafe_redir = if conn_net_info_boolean(val.as_ptr()) { eOn } else { eOff };
        } else {
            uuu.unsafe_redir = eOn;
        }
    }
    uuu.unsafe_redir == eOn
}

/// Negative code: NOP;  positive: Error
type EHTTP_Auth = i32;
/// No auth info available
const eHTTP_AuthMissing: EHTTP_Auth = -3;
/// Auth would be unsafe
const eHTTP_AuthUnsafe: EHTTP_Auth = -2;
/// Auth already sent
const eHTTP_AuthDone: EHTTP_Auth = -1;
const eHTTP_AuthOK: EHTTP_Auth = 0;
/// Auth can't/doesn't work
const eHTTP_AuthError: EHTTP_Auth = 1;
/// Unknown auth parameters
const eHTTP_AuthNotSupp: EHTTP_Auth = 2;
/// Auth won't work now
const eHTTP_AuthIllegal: EHTTP_Auth = 3;
/// Auth with CONNECT
const eHTTP_AuthConnect: EHTTP_Auth = 4;

unsafe fn x_authenticate(uuu: &mut SHttpConnector, auth: ERetry, retry: bool) -> EHTTP_Auth {
    let info = &*uuu.net_info;
    let (tag, user, pass);
    if auth == eRetry_Authenticate {
        if uuu.auth_done {
            return eHTTP_AuthDone;
        }
        tag = "Authorization: Basic ";
        user = cs(info.user.as_ptr());
        pass = cs(info.pass.as_ptr());
    } else {
        if uuu.proxy_auth_done {
            return eHTTP_AuthDone;
        }
        if info.http_proxy_host[0] == 0 || info.http_proxy_port == 0 {
            return if retry { eHTTP_AuthError } else { eHTTP_AuthMissing };
        }
        tag = "Proxy-Authorization: Basic ";
        user = cs(info.http_proxy_user.as_ptr());
        pass = cs(info.http_proxy_pass.as_ptr());
    }
    if user.is_empty() {
        return eHTTP_AuthMissing;
    }
    if retry && uuu.entity {
        return eHTTP_AuthIllegal;
    }
    if auth == eRetry_Authenticate {
        if info.scheme != eURL_Https && !x_unsafe_redirect_ok(uuu) {
            return eHTTP_AuthUnsafe;
        }
        uuu.auth_done = true;
    } else {
        uuu.proxy_auth_done = true;
    }
    let mut password = pass.to_vec();
    if pass.len() > 2 && pass[0] == b'[' && pass[pass.len() - 1] == b']' {
        let coded = &pass[1..pass.len() - 1];
        if let Some((decoded, len)) = base64_decode(coded)
            && len == coded.len()
            && !decoded.is_empty()
        {
            password = decoded;
        }
    }
    let header = STR!(tag, base64_encode(&STR!(user, ":", password)));
    !conn_net_info_override_user_header(uuu.net_info, cstring(&header).as_ptr()) as EHTTP_Auth
}

fn x_same_scheme(scheme1: EURLScheme, scheme2: EURLScheme) -> bool {
    let http = |s| if s == eURL_Unspec { eURL_Http } else { s };
    http(scheme1) == http(scheme2)
}

unsafe fn x_same_proxy_host(host1: *const c_char, host2: *const c_char) -> bool {
    if strcasecmp(host1, host2) == 0 {
        return true;
    }
    let ip1 = sock_gethostbyname(host1);
    if ip1 == 0 || ip1 == u32::MAX {
        return false;
    }
    let ip2 = sock_gethostbyname(host2);
    if ip2 == 0 || ip2 == u32::MAX {
        return false;
    }
    if ip1 == ip2 {
        return true;
    }
    let mut buf1 = [0 as c_char; CONN_HOST_LEN + 1];
    let mut buf2 = [0 as c_char; CONN_HOST_LEN + 1];
    sock_gethostbyaddr(ip1, buf1.as_mut_ptr(), buf1.len());
    sock_gethostbyaddr(ip2, buf2.as_mut_ptr(), buf2.len());
    buf1[0] != 0 && strcasecmp(buf1.as_ptr(), buf2.as_ptr()) == 0
}

fn x_port_for_scheme(port: u16, scheme: EURLScheme) -> u16 {
    if port == 0 {
        match scheme {
            eURL_Http => return CONN_PORT_HTTP,
            eURL_Https => return CONN_PORT_HTTPS,
            _ => {}
        }
    }
    port
}

fn x_same_port(port1: u16, scheme1: EURLScheme, port2: u16, scheme2: EURLScheme) -> bool {
    x_port_for_scheme(port1, scheme1) == x_port_for_scheme(port2, scheme2)
}

unsafe fn s_call_adjust(uuu: &mut SHttpConnector, arg: u32) -> i32 {
    let net_info = conn_net_info_clone_internal(uuu.net_info);
    if net_info.is_null() {
        return 0;
    }
    let retval = uuu.adjust.unwrap()(uuu.net_info, uuu.user_data, arg);
    if retval != 0 {
        /*advisory of no change if < 0 but we don't trust it :-)*/
        let new = &*uuu.net_info;
        let old = &*net_info;
        let same_port = x_same_port(new.port, new.scheme, old.port, old.scheme);
        let same_host = strcasecmp(new.host.as_ptr(), old.host.as_ptr()) == 0;
        if !uuu.sock.is_null() {
            let mut close = false;
            if !x_same_proxy_host(new.http_proxy_host.as_ptr(), old.http_proxy_host.as_ptr())
                || (new.http_proxy_host[0] != 0 && new.http_proxy_port != old.http_proxy_port)
            {
                close = true;
            } else if old.http_proxy_host[0] != 0 && old.http_proxy_port != 0 {
                if old.scheme == eURL_Https && (new.scheme != eURL_Https || !same_port || !same_host) {
                    close = true;
                }
                /* connection reused with HTTP and w/CONNECT: HTTP -> HTTPS */
            } else if !x_same_scheme(new.scheme, old.scheme) || !same_port || !same_host {
                close = true;
            }
            if close {
                sock_close(uuu.sock);
                uuu.sock = null_mut();
            }
        }
        if !same_port || !same_host {
            uuu.vhost = None;
        }
    }
    conn_net_info_destroy(net_info);
    retval
}

fn x_same_or_def_port(port1: u16, scheme1: EURLScheme, port2: u16, scheme2: EURLScheme) -> bool {
    port1 == port2
        || ((port1 == 0 || port1 == x_port_for_scheme(0, scheme1)) && (port2 == 0 || port2 == x_port_for_scheme(0, scheme2)))
}

/// NB: treatment of 'host_from' and 'host_to' is not symmetrical
unsafe fn x_redirect_ok(scheme_to: EURLScheme, host_to: *const c_char, port_to: u16, scheme_from: EURLScheme, host_from: *const c_char, port_from: u16) -> bool {
    if !x_same_or_def_port(port_to, scheme_to, port_from, scheme_from) {
        return false;
    }
    if strcasecmp(host_to, host_from) == 0 {
        return true;
    }
    if !sock_isip_ex(host_from, true /*full-quad*/) {
        return false;
    }
    let mut buf1 = [0 as c_char; CONN_HOST_LEN + 1];
    let mut buf2 = [0 as c_char; CONN_HOST_LEN + 1];
    let mut ip1 = sock_gethostbyname(host_from);
    if ip1 == u32::MAX {
        ip1 = 0;
    }
    if ip1 == 0 || sock_gethostbyaddr(ip1, buf1.as_mut_ptr(), buf1.len()).is_null() {
        strncpy0(buf1.as_mut_ptr(), host_from, buf1.len() - 1);
    } else if strcasecmp(buf1.as_ptr(), host_to) == 0 {
        return true;
    }
    let mut ip2 = sock_gethostbyname(host_to);
    if ip2 == u32::MAX {
        ip2 = 0;
    }
    if ip1 != 0 && ip1 == ip2 {
        return true;
    }
    if ip2 == 0 || sock_gethostbyaddr(ip2, buf2.as_mut_ptr(), buf2.len()).is_null() {
        strncpy0(buf2.as_mut_ptr(), host_to, buf2.len() - 1);
    }
    strcasecmp(buf1.as_ptr(), buf2.as_ptr()) == 0
}

unsafe fn x_is_write_thru(uuu: &SHttpConnector) -> bool {
    (*uuu.net_info).http_version && uuu.flags & fHTTP_WriteThru != 0
}

type EHTTP_Redirect = i32;
const eHTTP_RedirectInvalid: EHTTP_Redirect = -2;
const eHTTP_RedirectUnsafe: EHTTP_Redirect = -1;
const eHTTP_RedirectOK: EHTTP_Redirect = 0;
const eHTTP_RedirectError: EHTTP_Redirect = 1;
const eHTTP_RedirectTunnel: EHTTP_Redirect = 2;

unsafe fn x_redirect(uuu: &mut SHttpConnector, retry: &SRetry) -> EHTTP_Redirect {
    let info = uuu.net_info;
    let mut req_method = (*info).req_method;
    let scheme = (*info).scheme;
    let host = (*info).host;
    let port = (*info).port;

    if req_method == eReqMethod_Any {
        req_method = if buf_size(uuu.w_buf) != 0 { eReqMethod_Post } else { eReqMethod_Get };
    }
    conn_net_info_set_args(info, c"".as_ptr()); /*arguments not inherited*/

    if !conn_net_info_parse_url(info, retry.data.as_ref().unwrap().as_ptr()) {
        return eHTTP_RedirectError;
    }

    let mut unsafe_ = scheme == eURL_Https && (*info).scheme != eURL_Https;

    if req_method == eReqMethod_Put || req_method == eReqMethod_Post || req_method == eReqMethod_Delete {
        if (*info).req_method == eReqMethod_Post && retry.mode == eRetry_Redirect303 {
            (*info).req_method = eReqMethod_Get;
            buf_erase(uuu.w_buf);
        } else {
            if x_is_write_thru(uuu) && buf_size(uuu.w_buf) != 0 {
                return eHTTP_RedirectInvalid;
            }
            if !unsafe_ && !x_redirect_ok((*info).scheme, (&raw const (*info).host).cast(), (*info).port, scheme, host.as_ptr(), port) {
                unsafe_ = true;
            }
        }
    }

    if unsafe_ && !x_unsafe_redirect_ok(uuu) {
        return eHTTP_RedirectUnsafe;
    }

    if uuu.flags & fHTTP_AdjustOnRedirect != 0 && uuu.adjust.is_some() {
        if s_call_adjust(uuu, 0) == 0 {
            return eHTTP_RedirectError;
        }
    } else if uuu.vhost.is_some()
        && (!x_same_port((*info).port, (*info).scheme, port, scheme) || strcasecmp((&raw const (*info).host).cast(), host.as_ptr()) != 0)
    {
        uuu.vhost = None;
    }

    eHTTP_RedirectOK
}

/// Try to fix connection parameters (called for an unconnected connector)
unsafe fn s_adjust(uuu: &mut SHttpConnector, retry: Option<&SRetry>, mut status: EIO_Status, extract: EExtractMode) -> EIO_Status {
    if uuu.reused {
        if uuu.entity {
            return eIO_Unknown;
        }
        return eIO_Success;
    }
    let mode = retry.map_or(eRetry_None, |r| r.mode);
    if mode == eRetry_None || uuu.minor_fault > 5 {
        uuu.minor_fault = 0;
        uuu.major_fault += 1;
    } else {
        uuu.minor_fault += 1;
    }

    let msg;
    if uuu.major_fault >= (*uuu.net_info).max_try {
        msg = ("Too many failed attempts (", "), giving up");
    } else if mode != eRetry_None {
        let retry = retry.unwrap();
        let secure = (*uuu.net_info).scheme == eURL_Https;
        let http = x_http(uuu);
        let connect = (*uuu.net_info).req_method == eReqMethod_Connect;
        let mut fail = 0;
        match mode {
            eRetry_Redirect | eRetry_Redirect303 => {
                if mode == eRetry_Redirect && uuu.entity {
                    fail = eHTTP_RedirectInvalid; /*FIXME*/
                }
                if fail == 0 {
                    fail = if connect {
                        eHTTP_RedirectTunnel
                    } else if retry.data.as_ref().is_none_or(|d| d.to_bytes().first() == Some(&b'?')) {
                        eHTTP_RedirectError
                    } else {
                        x_redirect(uuu, retry)
                    };
                }
                if fail != 0 {
                    let reason;
                    (reason, status) = match fail {
                        eHTTP_RedirectInvalid => ("Invalid", eIO_Unknown),
                        eHTTP_RedirectUnsafe => ("Prohibited", eIO_NotSupported),
                        eHTTP_RedirectTunnel => ("Spurious tunnel", eIO_InvalidArg),
                        _ => ("Cannot", eIO_Unknown),
                    };
                    let insecure = if fail == eHTTP_RedirectUnsafe && secure { "insecure " } else { "" };
                    let what = if fail > eHTTP_RedirectError || mode != eRetry_Redirect303 { "redirect" } else { "submission" };
                    let to = match &retry.data {
                        Some(data) => STR!("\"", data.to_bytes(), "\""),
                        None => b"<NULL>".to_vec(),
                    };
                    CORE_LOG_X!(Connect_HTTP, 2, eLOG_Error, http, reason, " ", insecure, what, " to ", to);
                } else {
                    status = eIO_Success;
                }
            }
            _ => {
                if mode == eRetry_Authenticate && connect {
                    fail = eHTTP_AuthConnect;
                }
                if fail == 0 {
                    let basic = retry.data.as_ref().is_some_and(|data| {
                        let word = data.to_bytes().split(|c| b" \t".contains(c)).next().unwrap();
                        /* the original compares as many characters as the word has */
                        b"basic".len() >= word.len() && b"basic"[..word.len()].eq_ignore_ascii_case(word)
                    });
                    fail = if !basic { eHTTP_AuthNotSupp } else { x_authenticate(uuu, mode, true /*retry*/) };
                }
                if fail != 0 {
                    let reason;
                    (reason, status) = match fail {
                        eHTTP_AuthConnect => ("not allowed with CONNECT", eIO_Unknown),
                        eHTTP_AuthNotSupp => ("not implemented", eIO_NotSupported),
                        eHTTP_AuthIllegal => ("cannot be done at this point", eIO_InvalidArg),
                        eHTTP_AuthDone | eHTTP_AuthError => ("failed", eIO_Unknown),
                        eHTTP_AuthUnsafe => ("prohibited", eIO_NotSupported),
                        eHTTP_AuthMissing => ("required", eIO_Unknown),
                        _ => ("unknown failure", eIO_NotSupported),
                    };
                    let what = if mode == eRetry_Authenticate { "Authorization" } else { "Proxy authorization" };
                    let how = match &retry.data {
                        Some(data) => STR!("(", data.to_bytes(), ")"),
                        None => b"[NULL]".to_vec(),
                    };
                    CORE_LOG_X!(Connect_HTTP, 3, eLOG_Error, http, what, " ", reason, " ", how);
                } else {
                    status = eHTTP_AuthOK;
                }
            }
        }
        if status != eIO_Success {
            uuu.can_connect = fCC_None;
        }
        return status;
    } else if uuu.adjust.is_some() && s_call_adjust(uuu, uuu.major_fault as u32) == 0 {
        msg = ("Retry attempts (", ") exhausted, giving up");
    } else {
        return eIO_Success;
    }

    if extract != eEM_Drop && uuu.major_fault > 1 {
        CORE_LOG_X!(Connect_HTTP, 1, eLOG_Error, x_http(uuu), msg.0, uuu.major_fault.to_string(), msg.1);
    }
    uuu.can_connect = fCC_None;
    status
}

unsafe fn x_set_http_host_tag(net_info: *mut SConnNetInfo) -> Option<CString> {
    let info = &*net_info;
    let mut port = info.port;
    if port != 0 && port == x_port_for_scheme(0, info.scheme) {
        port = 0;
    }
    let host = cs(info.host.as_ptr()).to_vec();
    let tag = STR!("Host: ", host, if port != 0 { format!(":{port}") } else { String::new() });
    if !conn_net_info_pre_override_user_header(net_info, cstring(&tag).as_ptr()) {
        return None;
    }
    Some(cstring(host.split(|&c| c == b':').next().unwrap()))
}

unsafe fn x_set_request_ids(net_info: *mut SConnNetInfo) {
    for (reqid, tag) in [
        (eNcbiRequestID_SID, HTTP_NCBI_SID),
        (eNcbiRequestID_HitID, HTTP_NCBI_PHID),
        (eNcbiTraceState, HTTP_TRACESTATE),
        (eNcbiTraceParent, HTTP_TRACEPARENT),
    ] {
        let id = core_get_ncbi_request_id(reqid);
        if !id.is_empty() {
            conn_net_info_override_user_header(net_info, cstring(&STR!(tag, " ", id)).as_ptr());
        }
    }
}

unsafe fn s_tunnel_adjust(_net_info: *mut SConnNetInfo, data: *mut c_void, _arg: u32) -> i32 {
    let uuu = data.cast::<SHttpConnector>();
    (*uuu).minor_fault = 0;
    (*uuu).major_fault += 1;
    -1 /*noop*/
}

/// Connect to the HTTP server, specified by uuu->net_info's "port:host". Return eIO_Success only if socket connection has succeeded and
/// uuu->sock is non-zero.  If unsuccessful, try to adjust uuu->net_info with s_Adjust(), and then re-try the connection attempt.
unsafe fn s_connect(uuu: &mut SHttpConnector, timeout: *const STimeout, extract: EExtractMode) -> EIO_Status {
    let mut status;
    let mut sock;

    uuu.http_code = 0;
    if uuu.can_connect & fCC_Once == 0 {
        if extract == eEM_Read && (*uuu.net_info).max_try != 0 && uuu.can_connect == fCC_None {
            CORE_LOG_X!(Connect_HTTP, 5, eLOG_Critical, x_http(uuu), "Connector is no longer usable");
        }
        return eIO_Unknown;
    }

    if uuu.conn_state == eCS_Eom {
        if uuu.adjust.is_none() {
            return eIO_Closed;
        }
        let retval = s_call_adjust(uuu, u32::MAX);
        if retval == 0 {
            return eIO_Unknown;
        }
        if retval < 0 {
            return eIO_Closed;
        }
        uuu.conn_state = eCS_NotInitiated;
    }

    uuu.entity = false;
    uuu.chunked = false;
    /* the re-try loop... */
    loop {
        let info = uuu.net_info;
        let mut flags = fSOCK_KeepAlive | fSOCK_LogDefault;
        sock = uuu.sock;
        uuu.sock = null_mut();
        uuu.reused = !sock.is_null();
        status = eIO_Success;
        if (sock.is_null() || !sock_is_secure(sock))
            && (*info).req_method != eReqMethod_Connect
            && (*info).scheme == eURL_Https
            && (*info).http_proxy_host[0] != 0
            && (*info).http_proxy_port != 0
            && (*info).http_proxy_mask != fProxy_Http
        {
            let net_info = conn_net_info_clone(info);
            uuu.reused = false;
            (*net_info).user[0] = 0;
            (*net_info).pass[0] = 0;
            if (*net_info).port == 0 {
                (*net_info).port = CONN_PORT_HTTPS;
            }
            (*net_info).firewall = eFWMode_Legacy;
            let data: *mut SHttpConnector = uuu;
            status = http_create_tunnel_ex(net_info, fHTTP_NoUpread, b"", data.cast(), Some(s_tunnel_adjust), &mut sock);
            conn_net_info_destroy(net_info);
            if status != eIO_Success && !sock.is_null() {
                break;
            }
        }
        if status == eIO_Success {
            let mut req_method = (*info).req_method;
            let len;

            /* RFC7230 now requires Host: for CONNECT just as well */
            if uuu.vhost.is_none() {
                uuu.vhost = x_set_http_host_tag(info);
                if uuu.vhost.is_none() {
                    status = eIO_Unknown;
                    break;
                }
            }
            if x_is_write_thru(uuu) {
                if req_method == eReqMethod_Any {
                    req_method = if buf_size(uuu.w_buf) != 0 { eReqMethod_Post } else { eReqMethod_Get };
                }
                if req_method != eReqMethod_Head && req_method != eReqMethod_Get {
                    if !conn_net_info_override_user_header(info, c"Transfer-Encoding: chunked".as_ptr()) {
                        status = eIO_Unknown;
                        break;
                    }
                    uuu.chunked = true;
                }
                len = usize::MAX;
            } else {
                len = buf_size(uuu.w_buf);
            }
            let (host, port);
            /* storage of path and args */
            let url;
            let mut data = Vec::<u8>::new();
            let path;
            let mut args = null();
            if req_method == eReqMethod_Connect
                || ((*info).scheme != eURL_Https && (*info).http_proxy_host[0] != 0 && (*info).http_proxy_port != 0 && (*info).http_proxy_mask != fProxy_Https)
            {
                if (*info).http_push_auth
                    && (x_authenticate(uuu, eRetry_ProxyAuthenticate, false) > 0
                        || (req_method != eReqMethod_Connect && x_authenticate(uuu, eRetry_Authenticate, false) > 0))
                {
                    status = eIO_Unknown;
                    break;
                }
                host = (&raw const (*info).http_proxy_host).cast::<c_char>();
                port = (*info).http_proxy_port;
                url = cstring(&conn_net_info_url(info));
                path = url.as_ptr();
                if req_method == eReqMethod_Connect && len != 0 {
                    /* Tunnel (RFC2817) */
                    data.resize(len, 0);
                    if buf_peek(uuu.w_buf, data.as_mut_ptr().cast(), len) != len {
                        status = eIO_Unknown;
                        break;
                    }
                    args = data.as_ptr().cast();
                }
                /* else Proxied HTTP */
            } else {
                /* Direct HTTP[S] or tunneled HTTPS */
                if (*info).http_push_auth && x_authenticate(uuu, eRetry_Authenticate, false) > 0 {
                    status = eIO_Unknown;
                    break;
                }
                host = (&raw const (*info).host).cast::<c_char>();
                port = (*info).port;
                path = (&raw const (*info).path).cast::<c_char>();
            }

            /* NCBI request IDs */
            if uuu.flags & fHTTP_NoAutomagicSID == 0 {
                x_set_request_ids(info);
            }

            /* identify the connector in the User-Agent: header tag */
            let http_user_header = if (*info).http_user_header.is_null() { null_mut() } else { libc::strdup((*info).http_user_header) };
            conn_net_info_extend_user_header(info, c"User-Agent: NCBIHttpConnector (CXX Toolkit)".as_ptr());
            if !(*info).http_version && req_method != eReqMethod_Connect {
                conn_net_info_extend_user_header(info, c"Connection: keep-alive".as_ptr());
            }

            /* connect & send HTTP header */
            let mut extra_host = None;
            if (*info).req_method != eReqMethod_Connect && (*info).scheme == eURL_Https {
                extra_host = uuu.vhost.as_deref();
                flags |= fSOCK_Secure;
            }
            if uuu.flags & fHTTP_NoUpread == 0 {
                flags |= fSOCK_ReadOnWrite;
            }

            let method = req_method | if (*info).http_version { eReqMethod_v1 } else { 0 };
            status = url_connect_ex(
                host, port, path, args, method, len, tmo(&uuu.o_timeout), timeout, (*info).http_user_header, extra_host, flags, &mut sock,
            );
            /* FIXME: remember if "sock" reused here; and not cause major fault if failed later;  but simply re-try w/o calling adjust. */

            conn_net_info_set_user_header(info, null());
            (*info).http_user_header = http_user_header;

            if !sock.is_null() {
                uuu.w_len = if req_method != eReqMethod_Connect { buf_size(uuu.w_buf) } else { 0 };
                break;
            }
        }

        /* connection failed, try another server */
        status = s_adjust(uuu, None, status, extract);
        if status != eIO_Success {
            break;
        }
    }

    if status == eIO_Success {
        uuu.conn_state = eCS_WriteRequest;
        uuu.sock = sock;
    } else {
        if !sock.is_null() {
            sock_abort(sock);
            sock_close(sock);
        }
        if status == eIO_Closed {
            status = eIO_Unknown;
        }
    }
    status
}

/// Unconditionally drop the connection w/o any wait
unsafe fn s_drop_connection(uuu: &mut SHttpConnector, state: EConnState) {
    if uuu.conn_state & eCS_ReadBody == 0 || uuu.conn_state == eCS_Discard {
        sock_abort(uuu.sock);
    } else {
        sock_set_timeout(uuu.sock, eIO_Close, &kZeroTimeout);
    }
    sock_close(uuu.sock);
    uuu.sock = null_mut();
    uuu.conn_state = state;
}

struct XBUF_PeekCBCtx {
    sock: SOCK,
    status: EIO_Status,
}

unsafe fn x_write_buf(data: *mut c_void, buf: *const c_void, size: usize) -> usize {
    let ctx = &mut *data.cast::<XBUF_PeekCBCtx>();
    let mut written = 0;
    ctx.status = sock_write(ctx.sock, buf, size, &mut written, eIO_WritePlain);
    written
}

/// Connect to the server specified by uuu->net_info, then compose and form relevant HTTP header, and flush the accumulated output
/// data(uuu->w_buf) after the HTTP header. If connection/write unsuccessful, retry to reconnect and send the data again until permitted by
/// s_Adjust().
unsafe fn s_connect_and_send(uuu: &mut SHttpConnector, timeout: *const STimeout, extract: EExtractMode) -> EIO_Status {
    let mut status = eIO_Success;

    loop {
        if uuu.conn_state == eCS_NotInitiated || uuu.conn_state == eCS_Eom {
            status = s_connect(uuu, timeout, extract);
            if status != eIO_Success {
                break;
            }
        }

        let mut off = 0;
        if uuu.w_len != 0 {
            let mut ctx = XBUF_PeekCBCtx { sock: uuu.sock, status: eIO_Success };
            off = buf_size(uuu.w_buf) - uuu.w_len;
            sock_set_timeout(ctx.sock, eIO_Write, tmo(&uuu.w_timeout));
            uuu.w_len -= buf_peek_at_cb(uuu.w_buf, off, Some(x_write_buf), (&raw mut ctx).cast(), uuu.w_len);
            status = ctx.status;
        }

        if status == eIO_Success {
            if uuu.w_len != 0 {
                continue;
            }
            if uuu.conn_state > eCS_FlushRequest {
                break;
            }
            if !uuu.chunked {
                uuu.conn_state = eCS_FlushRequest;
            }
            if uuu.conn_state == eCS_FlushRequest {
                /* "flush" */
                status = sock_write(uuu.sock, null(), 0, null_mut(), eIO_WritePlain);
                if status == eIO_Success {
                    uuu.conn_state = eCS_ReadHeader;
                    uuu.keepalive = (*uuu.net_info).http_version;
                    uuu.expected = NO_COUNT;
                    uuu.received = 0;
                    uuu.chunked = false;
                    buf_erase(uuu.http);
                    break;
                }
            } else {
                break;
            }
        }

        if status == eIO_Timeout && (extract == eEM_Wait || is_zero(timeout)) {
            break;
        }

        let error = *libc_errno();
        let what = if uuu.w_len != 0 && uuu.conn_state == eCS_WriteRequest {
            if !x_is_write_thru(uuu) { format!("write request body at offset {off}") } else { "write request body".into() }
        } else if uuu.w_len != 0 {
            "finalize request body".into()
        } else {
            "finalize request".into()
        };

        CORE_LOG_ERRNO_X!(
            Connect_HTTP, 6, if uuu.reused { eLOG_Trace } else { eLOG_Error }, error, x_http(uuu), "Cannot ", what, " (", io_status_str(status), ")"
        );

        /* write failed; close and try to use another server, if possible */
        s_drop_connection(uuu, eCS_NotInitiated);
        status = s_adjust(uuu, None, status, extract);
        if status != eIO_Success {
            break;
        }
    }

    status
}

fn span(s: &[u8], set: &[u8]) -> usize {
    s.iter().position(|c| !set.contains(c)).unwrap_or(s.len())
}

fn cspan(s: &[u8], set: &[u8]) -> usize {
    s.iter().position(|c| set.contains(c)).unwrap_or(s.len())
}

fn x_is_valid_param(param: &[u8]) -> bool {
    let Some(e) = param.iter().position(|&c| c == b'=') else {
        return false;
    };
    if e == 0 {
        return false;
    }
    let len = e + 1;
    if len >= param.len() || cspan(param, b" \t") < len {
        return false;
    }
    let mut e = len;
    if matches!(param[e], b'\'' | b'"') {
        /* a quoted string */
        match param[e + 1..].iter().position(|&c| c == param[len]) {
            Some(quote) => e += quote + 2, /*skip the quote*/
            None => return false,
        }
    } else {
        e += cspan(&param[e..], b" \t");
    }
    e + span(&param[e..], b" \t") == param.len()
}

/// Challenge must contain a scheme name token and a non-empty param list (comma-separated pairs token={token|quoted_string}), with at
/// least one parameter being named "realm=".
fn x_is_valid_challenge(text: &[u8]) -> bool {
    let word = cspan(text, b" \t");
    let mut retval = false;
    /* 1st word is always the scheme name */
    let mut param = word + span(&text[word..], b" \t");
    while param < text.len() {
        let paramlen = cspan(&text[param..], b",");
        let x_param = &text[param..param + paramlen];
        if !x_is_valid_param(x_param) {
            return false;
        }
        if paramlen > 6 && x_param[..6].eq_ignore_ascii_case(b"realm=") {
            retval = true; /*true, but keep scanning*/
        }
        param += paramlen;
        param += span(&text[param..], b", \t");
    }
    retval
}

unsafe fn x_pushback_buf(data: *mut c_void, buf: *const c_void, size: usize) -> usize {
    let ctx = &mut *data.cast::<XBUF_PeekCBCtx>();
    ctx.status = sock_pushback(ctx.sock, buf, size);
    if ctx.status != eIO_Success { 0 } else { size }
}

unsafe fn x_pushback(sock: SOCK, buf: BUF) -> bool {
    let size = buf_size(buf);
    let mut ctx = XBUF_PeekCBCtx { sock, status: eIO_Success };
    size == buf_peek_at_cb(buf, 0, Some(x_pushback_buf), (&raw mut ctx).cast(), size)
}

unsafe fn x_read_chunk_head(uuu: &mut SHttpConnector, first: bool) -> EIO_Status {
    let mut buf: BUF = null_mut();
    let mut str: Option<Vec<u8>> = None;
    let mut size = 0;
    let mut status;
    loop {
        let mut off = 0;
        status = sock_strip_to_pattern(uuu.sock, b"\r\n", &mut buf, &mut off);
        size += off;
        if status != eIO_Success || size != buf_size(buf) {
            break;
        }
        if size > 2 {
            let mut s = vec![0u8; size];
            buf_peek(buf, s.as_mut_ptr().cast(), size);
            if !first && !s.starts_with(b"\r\n") {
                status = eIO_NotSupported; /*protocol error*/
                break;
            }
            str = Some(s);
            break;
        }
    }

    let chunk = str.as_ref().and_then(|str| {
        let digits = str.trim_ascii_start();
        let n = digits.iter().position(|c| !c.is_ascii_hexdigit()).unwrap_or(digits.len());
        let chunk = u64::from_str_radix(core::str::from_utf8(&digits[..n]).ok()?, 16).ok()?;
        digits.get(n).filter(|&&c| isspace(c as c_char) || c == b';').map(|_| chunk)
    });
    let Some(chunk) = chunk else {
        let err = match &str {
            Some(str) => {
                let skip = if first { 0 } else { 2 };
                STR!("\"", &str[skip..size - 2], "\"")
            }
            None if status == eIO_Success => format!("Partial read {} out of {size}", buf_size(buf)).into_bytes(),
            None if status == eIO_NotSupported => b"Protocol error".to_vec(),
            None => io_status_str(status).into(),
        };
        CORE_LOG_X!(Connect_HTTP, 23, eLOG_Error, x_http(uuu), "Cannot read chunk size: ", err);
        if status == eIO_Closed || !x_pushback(uuu.sock, buf) {
            status = eIO_Unknown;
        }
        buf_destroy(buf);
        return if status != eIO_Success { status } else { eIO_Unknown };
    };

    buf_destroy(buf);
    uuu.received = 0;
    uuu.expected = chunk;
    eIO_Success
}

unsafe fn x_read_chunk_tail(uuu: &mut SHttpConnector) -> EIO_Status {
    let mut status;
    let mut buf: BUF = null_mut();
    loop {
        let mut n = 0;
        status = sock_strip_to_pattern(uuu.sock, b"\r\n", &mut buf, &mut n);
        if n == 2 {
            /*last trailer*/
            buf_destroy(buf);
            uuu.conn_state = eCS_Discard;
            return eIO_Closed;
        }
        if status != eIO_Success {
            break;
        }
    }
    if status == eIO_Closed {
        CORE_LOG_X!(Connect_HTTP, 25, eLOG_Error, x_http(uuu), "Cannot read chunk tail");
        status = eIO_Unknown;
    } else if !x_pushback(uuu.sock, buf) {
        status = eIO_Unknown;
    }
    buf_destroy(buf);
    status
}

/// If "size"==0, then the current body is received in uuu->http. Otherwise, "buf" is a non-NULL destination buffer.
unsafe fn s_read_data(uuu: &mut SHttpConnector, buf: *mut c_void, mut size: usize, n_read: *mut usize, how: EIO_ReadMethod) -> EIO_Status {
    if !uuu.chunked || uuu.expected > uuu.received {
        let mut status;
        if size == 0 {
            size = if uuu.expected != NO_COUNT { (uuu.expected - uuu.received).min(HTTP_SOAK_READ_SIZE as u64) as usize } else { HTTP_SOAK_READ_SIZE };
            if size == 0 {
                uuu.conn_state = eCS_DoneBody;
                return eIO_Closed;
            }
            let mut data = vec![0u8; size];
            status = sock_read(uuu.sock, data.as_mut_ptr().cast(), size, n_read, how);
            if !buf_write(&mut uuu.http, data.as_ptr().cast(), *n_read) {
                CORE_LOG_X!(Connect_HTTP, 25, eLOG_Error, x_http(uuu), "Cannot collect response body");
                status = eIO_Unknown;
            }
        } else {
            if uuu.chunked {
                size = (size as u64).min(uuu.expected - uuu.received) as usize;
            } else if uuu.expected == uuu.received {
                uuu.conn_state = eCS_DoneBody;
                return eIO_Closed;
            }
            status = sock_read(uuu.sock, buf, size, n_read, how);
        }
        if status == eIO_Closed {
            uuu.conn_state = eCS_Eom;
        }
        return status;
    }

    let status = x_read_chunk_head(uuu, uuu.expected == 0);
    if status != eIO_Success {
        return status;
    }

    if uuu.expected != 0 {
        if size as u64 > uuu.expected {
            size = uuu.expected as usize;
        }
        return s_read_data(uuu, buf, size, n_read, how);
    }

    uuu.conn_state = eCS_DoneBody;
    x_read_chunk_tail(uuu)
}

/// The value of a tag that ends at `start` of the header; `None` if the header ends there
fn x_tag_value(hdr: &[u8], mut start: usize) -> Option<&[u8]> {
    while start < hdr.len() && isspace(hdr[start] as c_char) {
        start += 1;
    }
    let rest = &hdr[start..];
    let mut e = rest.iter().position(|&c| c == b'\r').or_else(|| rest.iter().position(|&c| c == b'\n'))?;
    while e > 0 && isspace(rest[e - 1] as c_char) {
        e -= 1;
    }
    Some(&rest[..e])
}

/// Read and parse HTTP header
unsafe fn s_read_header(uuu: &mut SHttpConnector, retry: &mut SRetry, extract: EExtractMode) -> EIO_Status {
    /* Bitwise-OR of EHTTP_Tag */
    const eHTTP_NcbiMsg: u32 = 1 << 0;
    const eHTTP_NcbiSid: u32 = 1 << 1;
    const eHTTP_Location: u32 = 1 << 2;
    const eHTTP_Connection: u32 = 1 << 3;
    const eHTTP_Authenticate: u32 = 1 << 4;
    const eHTTP_ContentLength: u32 = 1 << 5;
    const eHTTP_TransferEncoding: u32 = 1 << 6;

    retry.mode = eRetry_None;
    retry.data = None;
    let info = uuu.net_info;

    /* line by line HTTP header input */
    let mut hdr;
    loop {
        /* do we have full header yet? */
        let size = buf_size(uuu.http);
        if size >= 4 {
            hdr = vec![0u8; size];
            buf_peek(uuu.http, hdr.as_mut_ptr().cast(), size);
            if hdr.ends_with(b"\r\n\r\n") {
                /* full header captured */
                break;
            }
        }

        let mut n = 0;
        let status = sock_strip_to_pattern(uuu.sock, b"\r\n", &mut uuu.http, &mut n);

        if status != eIO_Success || size + n != buf_size(uuu.http) {
            let level;
            if status == eIO_Timeout {
                match sock_get_read_timeout(uuu.sock) {
                    None => level = eLOG_Error,
                    Some(_) if extract == eEM_Wait => return status,
                    Some(tmo) if tmo.sec | tmo.usec != 0 => level = eLOG_Warning,
                    Some(_) => level = eLOG_Trace,
                }
            } else {
                level = if status != eIO_Success && uuu.reused { eLOG_Trace } else { eLOG_Error };
            }
            let failed = status != eIO_Success;
            CORE_LOG_X!(
                Connect_HTTP, 8, level, x_http(uuu), "Cannot ", if failed { "read" } else { "scan" }, " header (",
                io_status_str(if failed { status } else { eIO_Unknown }), ")"
            );
            if failed {
                return status;
            }
            uuu.reused = false;
            return eIO_Unknown;
        }
    }
    /* the entire header has been read in */
    uuu.conn_state = eCS_ReadBody;
    buf_erase(uuu.http);
    uuu.reused = false;

    /* HTTP status must come on the first line of the response */
    let mut fatal = false;
    let c_hdr = cstring(&hdr);
    let mut http_code: c_int = 0;
    if libc::sscanf(c_hdr.as_ptr(), c"HTTP/%*d.%*d %d ".as_ptr(), &raw mut http_code) != 1 || http_code == 0 {
        http_code = -1;
    }
    uuu.http_code = http_code as u16;
    if !(200..=299).contains(&http_code) {
        match http_code {
            304 => {}
            301 | 302 | 307 => retry.mode = eRetry_Redirect,
            303 => retry.mode = eRetry_Redirect303,
            401 => retry.mode = eRetry_Authenticate,
            407 => retry.mode = eRetry_ProxyAuthenticate,
            ..=0 | 400 | 403 | 404 | 405 | 406 | 410 => fatal = true,
            _ => {}
        }
    } else {
        http_code = 0; /*no server error*/
    }

    let mut header_parse = eHTTP_HeaderSuccess;
    if uuu.flags & fHTTP_KeepHeader == 0 {
        if fatal {
            if uuu.parse_header.is_none() {
                let text = if http_code > 0 { http_code.to_string() } else { "occurred".into() };
                CORE_LOG_X!(Connect_HTTP, 22, eLOG_Error, x_http(uuu), "Fatal error ", text);
            }
            if uuu.adjust.is_none() {
                (*info).max_try = 0;
            }
        }

        if let Some(parse_header) = uuu.parse_header {
            header_parse = parse_header(c_hdr.as_ptr(), uuu.user_data, http_code);
        }

        if header_parse == eHTTP_HeaderError {
            retry.mode = eRetry_None;
        } else if header_parse == eHTTP_HeaderComplete {
            /* i.e. stop processing */
            retry.mode = eRetry_None;
            http_code = 0; /*fake success*/
        }
    } else {
        retry.mode = eRetry_None;
    }

    let mut tags = eHTTP_NcbiMsg | eHTTP_Connection;
    if retry.mode & eRetry_Redirect != 0 {
        tags |= eHTTP_Location;
    } else if retry.mode & eRetry_Authenticate != 0 {
        tags |= eHTTP_Authenticate;
    }
    if uuu.flags & fHTTP_NoAutomagicSID == 0 {
        tags |= eHTTP_NcbiSid;
    }
    if uuu.http_code / 100 != 1 && uuu.http_code != 204 && uuu.http_code != 304 {
        tags |= eHTTP_ContentLength | eHTTP_TransferEncoding;
    }

    let mut s = 0;
    while tags != 0
        && let Some(pos) = hdr[s..].iter().position(|&c| c == b'\n')
    {
        s += pos + 1;
        /* the value behind this tag: Some(None) if the header ends there */
        let value = |tag: &str| {
            let line = &hdr[s..];
            (line.len() >= tag.len() && line[..tag.len()].eq_ignore_ascii_case(tag.as_bytes())).then(|| x_tag_value(&hdr, s + tag.len()))
        };
        if tags & eHTTP_NcbiMsg != 0
            && let Some(msg) = value(HTTP_NCBI_MESSAGE)
        {
            /* parse NCBI message */
            let Some(msg) = msg else { break };
            if !msg.is_empty() {
                CORE_LOG_X!(Connect_HTTP, 10, eLOG_Critical, "[NCBI-MESSAGE]  ", msg);
            }
            tags &= !eHTTP_NcbiMsg;
            continue;
        }
        if tags & eHTTP_NcbiSid != 0
            && let Some(sid) = value(HTTP_NCBI_SID)
        {
            /* parse NCBI SID */
            let Some(sid) = sid else { break };
            if !sid.is_empty() {
                conn_net_info_override_user_header(info, cstring(&STR!(&hdr[s..s + HTTP_NCBI_SID.len()], " ", sid)).as_ptr());
            }
            tags &= !eHTTP_NcbiSid;
            continue;
        }
        if tags & eHTTP_Location != 0
            && let Some(loc) = value("Location:")
        {
            /* parse "Location" pointer */
            let Some(loc) = loc else { break };
            if !loc.is_empty() {
                retry.data = Some(cstring(loc));
            }
            tags &= !eHTTP_Location;
            continue;
        }
        if tags & eHTTP_Connection != 0
            && let Some(con) = value("Connection:")
        {
            /* parse "Connection" tag */
            let Some(con) = con else { break };
            for con in con.split(|&c| c == b',') {
                let con = con.trim_ascii();
                if con.eq_ignore_ascii_case(b"close") {
                    uuu.keepalive = false;
                    break;
                }
                if con.eq_ignore_ascii_case(b"keep-alive") {
                    uuu.keepalive = true;
                    break;
                }
            }
            tags &= !eHTTP_Connection;
            continue;
        }
        if tags & eHTTP_Authenticate != 0
            && let Some(txt) = value(if retry.mode == eRetry_Authenticate { "WWW-Authenticate:" } else { "Proxy-Authenticate:" })
        {
            /* parse "Authenticate"/"Proxy-Authenticate" tags */
            let Some(txt) = txt else { break };
            if !txt.is_empty() && x_is_valid_challenge(txt) {
                retry.data = Some(cstring(txt));
            }
            tags &= !eHTTP_Authenticate;
            continue;
        }
        if tags & eHTTP_ContentLength != 0
            && let Some(len) = value("Content-Length:")
        {
            /* parse "Content-Length" for non-HEAD/CONNECT */
            if !uuu.chunked && (*info).req_method != eReqMethod_Head && (*info).req_method != eReqMethod_Connect {
                let Some(len) = len else { break };
                let len = if len.iter().all(u8::is_ascii_digit) { core::str::from_utf8(len).unwrap().parse().ok() } else { None };
                uuu.expected = len.unwrap_or(NO_COUNT /*no checks*/);
            }
            tags &= !eHTTP_ContentLength;
            continue;
        }
        if tags & eHTTP_TransferEncoding != 0
            && let Some(te) = value("Transfer-Encoding:")
        {
            let Some(te) = te else { break };
            /* as in the original, one that "chunked" is behind others of doesn't count */
            if te.eq_ignore_ascii_case(b"chunked") {
                uuu.chunked = true;
            }
            uuu.expected = 0;
            tags &= !(eHTTP_ContentLength | eHTTP_TransferEncoding);
            if !(*info).http_version {
                CORE_LOG_X!(Connect_HTTP, 26, eLOG_Warning, x_http(uuu), "Chunked transfer encoding with HTTP/1.0");
            }
            continue;
        }
    }
    if uuu.keepalive && uuu.expected == NO_COUNT {
        if (*info).http_version || (*info).req_method != eReqMethod_Head {
            uuu.keepalive = false;
        } else {
            uuu.expected = 0;
        }
    }

    if uuu.flags & fHTTP_KeepHeader != 0 {
        if !buf_write(&mut uuu.r_buf, hdr.as_ptr().cast(), hdr.len()) {
            CORE_LOG_X!(Connect_HTTP, 11, eLOG_Error, x_http(uuu), "Cannot save HTTP header");
        }
        return eIO_Success;
    }

    if http_code == 0 || http_code == 304 {
        return if header_parse == eHTTP_HeaderError { eIO_Unknown } else { eIO_Success };
    }

    if header_parse == eHTTP_HeaderContinue {
        if http_code > 0 {
            /*real error, w/only a very short body expected*/
            sock_set_timeout(uuu.sock, eIO_Read, &super::ncbi_connection::g_NcbiDefConnTimeout);
        }
        let mut status;
        loop {
            let mut n = 0;
            status = s_read_data(uuu, null_mut(), 0, &mut n, eIO_ReadPlain);
            uuu.received = uuu.received.wrapping_add(n as u64);
            if status != eIO_Success {
                break;
            }
        }
        if status == eIO_Closed {
            return if retry.mode != eRetry_None { status } else { eIO_Success };
        }
        CORE_LOG_X!(Connect_HTTP, 19, eLOG_Warning, x_http(uuu), "Server error message incomplete (", io_status_str(status), ")");
    } else {
        buf_erase(uuu.http);
    }
    eIO_Unknown
}

/// Prepare connector for reading.  Open socket if necessary and make an initial connect and send, re-trying if possible until success.
/// Return codes:
///   eIO_Success = success, connector is ready for reading (uuu->sock != NULL);
///   eIO_Timeout = maybe (check uuu->sock) connected and no data available yet;
///   other code  = error, not connected (uuu->sock == NULL).
/// NB: On error, uuu->r_buf may be updated to contain new pending data!
unsafe fn s_pre_read(uuu: &mut SHttpConnector, timeout: *const STimeout, extract: EExtractMode) -> EIO_Status {
    let mut status;

    loop {
        status = s_connect_and_send(uuu, timeout, extract);
        if status != eIO_Success {
            break;
        }

        if uuu.conn_state == eCS_WriteRequest {
            buf_erase(uuu.w_buf);
            if !buf_write(&mut uuu.w_buf, b"0\r\n\r\n".as_ptr().cast(), 5) {
                status = eIO_Unknown;
                break;
            }
            uuu.w_len = 5;
            uuu.conn_state = eCS_FlushRequest;
            status = s_connect_and_send(uuu, timeout, extract);
            if status != eIO_Success {
                break;
            }
        }

        if extract == eEM_Flush {
            return eIO_Success;
        }

        if extract == eEM_Wait && uuu.conn_state & eCS_DoneBody == eCS_DoneBody {
            return eIO_Closed;
        }

        /* set read timeout before leaving (s_Read() expects it set) */
        if !uuu.sock.is_null() {
            sock_set_timeout(uuu.sock, eIO_Read, timeout);
        }

        if uuu.conn_state & eCS_ReadBody != 0 {
            return eIO_Success;
        }

        let mut retry = SRetry { mode: eRetry_None, data: None };
        status = s_read_header(uuu, &mut retry, extract);
        if status == eIO_Success {
            /* pending output data no longer needed */
            buf_erase(uuu.w_buf);
            break;
        }

        /* if polling then bail out with eIO_Timeout */
        if status == eIO_Timeout && (extract == eEM_Wait || is_zero(timeout)) {
            return eIO_Timeout;
        }

        /* HTTP header read error; disconnect and retry */
        s_drop_connection(uuu, eCS_NotInitiated);
        let adjust = s_adjust(uuu, Some(&retry), status, extract);
        if adjust != eIO_Success {
            if adjust != eIO_Closed {
                status = adjust;
            }
            break;
        }
    }

    if buf_size(uuu.http) != 0 && !buf_splice(&mut uuu.r_buf, uuu.http) {
        buf_erase(uuu.http);
    }
    status
}

/// NB: Sets the EOM read state
unsafe fn x_close(uuu: &mut SHttpConnector) {
    /* since this is merely an acknowledgement, it will be "instant" */
    sock_set_timeout(uuu.sock, eIO_Close, &kZeroTimeout);
    sock_close(uuu.sock);
    uuu.sock = null_mut();
    uuu.conn_state = eCS_Eom;
}

/// Read non-header data from connection
unsafe fn s_read(uuu: &mut SHttpConnector, buf: *mut c_void, size: usize, n_read: *mut usize) -> EIO_Status {
    let mut status = eIO_Success;

    if uuu.conn_state & eCS_DoneBody == eCS_DoneBody {
        if uuu.conn_state == eCS_Eom {
            return eIO_Closed;
        }
        if uuu.chunked {
            if uuu.conn_state != eCS_Discard {
                status = x_read_chunk_tail(uuu);
            }
            if uuu.conn_state == eCS_Discard {
                if uuu.keepalive {
                    uuu.conn_state = eCS_Eom;
                } else {
                    x_close(uuu);
                }
            } else if status != eIO_Closed {
                x_close(uuu);
            }
        } else {
            uuu.conn_state = eCS_Eom;
        }
        return if status != eIO_Success { status } else { eIO_Closed };
    }

    if (*uuu.net_info).req_method == eReqMethod_Head || uuu.http_code / 100 == 1 || uuu.http_code == 204 || uuu.http_code == 304 {
        uuu.conn_state = eCS_Discard;
        status = eIO_Closed;
    } else {
        /* just read, with no URL-decoding */
        status = s_read_data(uuu, buf, size, n_read, eIO_ReadPlain);
        uuu.received += *n_read as u64;
    }

    if status == eIO_Closed {
        if !uuu.keepalive {
            x_close(uuu);
        } else if uuu.conn_state == eCS_Discard {
            uuu.conn_state = eCS_Eom;
        }
    }

    if uuu.expected != NO_COUNT {
        let mut how = "";
        if uuu.received < uuu.expected {
            if status == eIO_Closed {
                status = eIO_Unknown;
                how = "Premature EOM in";
            }
        } else if uuu.expected < uuu.received {
            *n_read -= (uuu.received - uuu.expected) as usize;
            uuu.conn_state = eCS_Discard;
            status = eIO_Unknown;
            how = "Got too much";
        } else if !uuu.chunked && uuu.keepalive {
            uuu.conn_state = eCS_DoneBody;
        }
        if !how.is_empty() {
            let counts = format!("{how} data (received {} vs. {} expected)", uuu.received, uuu.expected);
            CORE_LOG_X!(Connect_HTTP, 21, eLOG_Warning, x_http(uuu), counts);
        }
    }
    status
}

/// Reset/readout input data and close socket
unsafe fn s_disconnect(uuu: &mut SHttpConnector, timeout: *const STimeout, extract: EExtractMode) -> EIO_Status {
    let mut status = eIO_Success;

    buf_erase(uuu.http);
    if extract == eEM_Drop {
        buf_erase(uuu.r_buf);
    } else if uuu.conn_state != eCS_Eom {
        status = s_pre_read(uuu, timeout, extract);
        if status == eIO_Success {
            let mut x_buf = vec![0u8; HTTP_SOAK_READ_SIZE];
            loop {
                let mut x_read = 0;
                status = s_read(uuu, x_buf.as_mut_ptr().cast(), HTTP_SOAK_READ_SIZE, &mut x_read);
                if !buf_write(&mut uuu.r_buf, x_buf.as_ptr().cast(), x_read) {
                    status = eIO_Unknown;
                }
                if status != eIO_Success {
                    break;
                }
            }
            if status == eIO_Closed {
                status = eIO_Success;
            }
        }
    }

    /* s_PreRead() might have dropped the connection already */
    if !uuu.sock.is_null() && (extract == eEM_Drop || !uuu.keepalive) {
        s_drop_connection(uuu, eCS_Eom);
    }
    uuu.can_connect &= !fCC_Once;
    status
}

unsafe fn s_open_http_connector(uuu: &mut SHttpConnector, timeout: *const STimeout) {
    /* NOTE: the real connect will be performed on the first "READ", or "FLUSH/CLOSE", or on "WAIT" on read -- see in "s_ConnectAndSend" */

    /* store timeouts for later use */
    uuu.o_timeout = to_option(timeout);
    uuu.w_timeout = to_option(timeout);

    /* reset the auto-reconnect/state/re-try/auth features */
    uuu.can_connect = if uuu.flags & fHTTP_AutoReconnect != 0 { fCC_Unlimited | fCC_Once } else { fCC_Once };
    uuu.conn_state = eCS_NotInitiated;
    uuu.major_fault = 0;
    uuu.minor_fault = 0;
    uuu.auth_done = false;
    uuu.proxy_auth_done = false;
}

unsafe fn s_destroy_http_connector(uuu: *mut SHttpConnector) {
    let uuu = Box::from_raw(uuu);
    if let Some(cleanup) = uuu.cleanup {
        cleanup(uuu.user_data);
    }
    conn_net_info_destroy(uuu.net_info);
    buf_destroy(uuu.r_buf);
    buf_destroy(uuu.w_buf);
    buf_destroy(uuu.http);
}

/***********************************************************************
 *  INTERNAL -- "s_VT_*" functions for the "virt. table" of connector methods
 ***********************************************************************/

unsafe fn handle<'a>(connector: CONNECTOR) -> &'a mut SHttpConnector {
    &mut *(*connector).handle.cast()
}

unsafe fn s_vt_get_type(_connector: CONNECTOR) -> *const c_char {
    c"HTTP".as_ptr()
}

unsafe fn s_vt_descr(connector: CONNECTOR) -> *mut c_char {
    let url = conn_net_info_url(handle(connector).net_info);
    x_strndup(url.as_ptr().cast(), url.len())
}

unsafe fn s_vt_open(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    s_open_http_connector(handle(connector), timeout);
    eIO_Success
}

unsafe fn s_vt_wait(connector: CONNECTOR, event: EIO_Event, timeout: *const STimeout) -> EIO_Status {
    let uuu = handle(connector);
    match event {
        eIO_Read => {
            if buf_size(uuu.r_buf) != 0 {
                return eIO_Success;
            }
            if uuu.can_connect == fCC_None {
                return eIO_Closed;
            }
            let mut status = s_pre_read(uuu, timeout, eEM_Wait);
            if buf_size(uuu.r_buf) != 0 {
                return eIO_Success;
            }
            if status != eIO_Success {
                return status;
            }
            status = sock_status(uuu.sock, eIO_Read);
            if status != eIO_Success {
                return status;
            }
            sock_wait(uuu.sock, eIO_Read, timeout)
        }
        eIO_Write => {
            if uuu.can_connect == fCC_None {
                return eIO_Closed;
            }
            if !x_is_write_thru(uuu) {
                return if !uuu.sock.is_null() && uuu.can_connect == fCC_Once { eIO_Closed } else { eIO_Success };
            }
            if uuu.sock.is_null() && buf_size(uuu.w_buf) == 0 {
                return eIO_Success;
            }
            if uuu.sock.is_null() || uuu.conn_state < eCS_ReadHeader {
                let status = s_connect_and_send(uuu, timeout, eEM_Flush);
                if status != eIO_Success {
                    return status;
                }
            } else {
                return if uuu.can_connect == fCC_Once { eIO_Closed } else { eIO_Success };
            }
            if uuu.conn_state < eCS_FlushRequest { sock_wait(uuu.sock, eIO_Write, timeout) } else { eIO_Success }
        }
        _ => eIO_InvalidArg,
    }
}

unsafe fn s_vt_write(connector: CONNECTOR, buf: *const c_void, size: usize, n_written: *mut usize, timeout: *const STimeout) -> EIO_Status {
    let uuu = handle(connector);

    /* store the write timeout */
    uuu.w_timeout = to_option(timeout);

    /* if trying to write after a request then close the socket first */
    if uuu.conn_state > eCS_WriteRequest {
        let status = s_disconnect(uuu, timeout, if uuu.flags & fHTTP_DropUnread != 0 { eEM_Drop } else { eEM_Read });
        if status != eIO_Success {
            return status;
        }
        uuu.conn_state = eCS_NotInitiated;
    }
    if uuu.can_connect == fCC_None {
        return eIO_Closed; /* no more connects permitted */
    }
    uuu.can_connect |= fCC_Once;

    /* check if writing is at all legitimate */
    let req_method = (*uuu.net_info).req_method;
    if size != 0 && (req_method == eReqMethod_Head || req_method == eReqMethod_Get) {
        let plural = if size == 1 { "" } else { "s" };
        let method = if req_method == eReqMethod_Get { "GET" } else { "HEAD" };
        CORE_LOG_X!(Connect_HTTP, 24, eLOG_Error, x_http(uuu), format!("Illegal write ({size} byte{plural}) with {method}"));
        return eIO_Closed;
    }

    /* write-through with HTTP/1.1 */
    if x_is_write_thru(uuu) {
        if buf_size(uuu.w_buf) != 0 {
            let status = s_connect_and_send(uuu, timeout, eEM_Flush);
            if status != eIO_Success {
                return status;
            }
        }
        if size != 0 {
            let prefix = format!("{size:x}\r\n");
            buf_erase(uuu.w_buf);
            if !buf_write(&mut uuu.w_buf, prefix.as_ptr().cast(), prefix.len())
                || !buf_write(&mut uuu.w_buf, buf, size)
                || !buf_write(&mut uuu.w_buf, b"\r\n".as_ptr().cast(), 2)
            {
                buf_erase(uuu.w_buf);
                return eIO_Unknown;
            }
            *n_written = size;
            uuu.w_len = size + prefix.len() + 2;
            uuu.entity = true;
        }
        return eIO_Success;
    }

    /* accumulate all output in a memory buffer "as is" (without URL-encoding) */
    if !buf_write(&mut uuu.w_buf, buf, size) {
        return eIO_Unknown;
    }
    *n_written = size;
    eIO_Success
}

unsafe fn s_vt_flush(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    let uuu = handle(connector);

    if uuu.sock.is_null() && uuu.can_connect == fCC_None {
        return eIO_Closed;
    }

    uuu.w_timeout = to_option(timeout);

    if uuu.flags & fHTTP_Flushable == 0 {
        return eIO_Success;
    }

    if uuu.conn_state & eCS_ReadBody != 0 {
        return eIO_Success;
    }
    if !uuu.sock.is_null() && !(x_is_write_thru(uuu) && uuu.conn_state < eCS_ReadHeader) {
        return eIO_Success;
    }
    let status = if x_is_write_thru(uuu) { s_connect_and_send(uuu, timeout, eEM_Flush) } else { s_pre_read(uuu, timeout, eEM_Flush) };
    if buf_size(uuu.r_buf) != 0 { eIO_Success } else { status }
}

unsafe fn s_vt_read(connector: CONNECTOR, buf: *mut c_void, size: usize, n_read: *mut usize, timeout: *const STimeout) -> EIO_Status {
    let uuu = handle(connector);
    let extract = if buf_size(uuu.r_buf) != 0 { eEM_Flush } else { eEM_Read };
    let mut status = if uuu.can_connect & fCC_Once != 0 { s_pre_read(uuu, timeout, extract) } else { eIO_Unknown };
    let x_read = buf_read(uuu.r_buf, buf, size);

    if x_read < size && extract == eEM_Read && status == eIO_Success {
        status = s_read(uuu, buf.cast::<u8>().add(x_read).cast(), size - x_read, n_read);
        *n_read += x_read;
    } else {
        *n_read = x_read;
    }
    if extract == eEM_Read { status } else { eIO_Success }
}

unsafe fn s_vt_status(connector: CONNECTOR, dir: EIO_Event) -> EIO_Status {
    let uuu = handle(connector);
    if !uuu.sock.is_null() {
        sock_status(uuu.sock, dir)
    } else if uuu.can_connect == fCC_None {
        eIO_Closed
    } else {
        eIO_Success
    }
}

unsafe fn s_vt_close(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    let uuu = handle(connector);

    /* Send the accumulated output data(if any) to server, then close the socket.  Regardless of the flush, clear both input and output
     * buffers.
     */
    if uuu.can_connect & fCC_Once != 0 && ((uuu.sock.is_null() && buf_size(uuu.w_buf) != 0) || uuu.flags & fHTTP_Flushable != 0) {
        /* "WRITE" mode and data (or just flag) is still pending */
        s_pre_read(uuu, timeout, eEM_Drop);
    }
    s_disconnect(uuu, timeout, eEM_Drop);

    /* clear pending output data, if any */
    buf_erase(uuu.w_buf);
    eIO_Success
}

unsafe fn s_setup(connector: CONNECTOR) {
    let meta = (*connector).meta;
    /* initialize virtual table */
    CONN_SET_METHOD!(meta, get_type, c_get_type, Some(s_vt_get_type), connector);
    CONN_SET_METHOD!(meta, descr, c_descr, Some(s_vt_descr), connector);
    CONN_SET_METHOD!(meta, open, c_open, Some(s_vt_open), connector);
    CONN_SET_METHOD!(meta, wait, c_wait, Some(s_vt_wait), connector);
    CONN_SET_METHOD!(meta, write, c_write, Some(s_vt_write), connector);
    CONN_SET_METHOD!(meta, flush, c_flush, Some(s_vt_flush), connector);
    CONN_SET_METHOD!(meta, read, c_read, Some(s_vt_read), connector);
    CONN_SET_METHOD!(meta, status, c_status, Some(s_vt_status), connector);
    CONN_SET_METHOD!(meta, close, c_close, Some(s_vt_close), connector);
    conn_set_default_timeout(meta, (*handle(connector).net_info).timeout);
}

unsafe fn s_destroy(connector: CONNECTOR) {
    s_destroy_http_connector((*connector).handle.cast());
    libc::free(connector.cast());
}

/// NB: per the standard, the HTTP tag name is mis-spelled as "Referer"
unsafe fn x_fixup_user_header(net_info: *mut SConnNetInfo, mut has_ref: i32, has_sid: &mut bool) -> Option<CString> {
    let info = &mut *net_info;
    let mut vhost = None;

    let mut s: *const c_char = info.http_user_header;
    if !s.is_null() {
        /* "s" is at the first line, or at the newline before another one */
        let mut first = true;
        while *s != 0 {
            let line = if first { s } else { s.add(1) };
            let is = |tag: &CStr| strncasecmp(line, tag.as_ptr(), tag.count_bytes()) == 0;
            if has_ref < 0 /*unset*/ && is(c"Referer:") {
                has_ref = 1;
            } else if is(c"Host:") {
                if vhost.is_none() {
                    let mut v = line.add(5);
                    v = v.add(strspn(v, c"\t ".as_ptr()));
                    vhost = Some(cstring(core::slice::from_raw_parts(v.cast(), strcspn(v, c":\r\n".as_ptr()))));
                }
            } else if is(c"CAF") && matches!(*line.add(3) as u8, b'-' | b':') {
                let caftag = cstring(core::slice::from_raw_parts(line.cast(), strcspn(line, c":".as_ptr())));
                let cafoff = s.offset_from(info.http_user_header) as usize;
                conn_net_info_delete_user_header(net_info, caftag.as_ptr());
                s = info.http_user_header;
                if s.is_null() || strlen(s) <= cafoff {
                    break;
                }
                s = s.add(cafoff);
                first = cafoff == 0;
                continue;
            } else if !*has_sid && is(c"NCBI-SID:") {
                *has_sid = true;
            }
            s = libc::strchr(s.add(1), b'\n' as i32);
            if s.is_null() {
                break;
            }
            first = false;
        }
    }
    x_extend_user_agent(net_info);
    if !info.http_referer.is_null() {
        if has_ref <= 0 && *info.http_referer != 0 {
            conn_net_info_append_user_header(net_info, cstring(&STR!("Referer: ", cs(info.http_referer))).as_ptr());
        }
        libc::free(info.http_referer.cast());
        info.http_referer = null_mut();
    }
    if info.external {
        conn_net_info_override_user_header(net_info, c"NCBI-External: Y".as_ptr());
    }
    vhost
}

unsafe fn s_create_http_connector(
    net_info: *const SConnNetInfo, user_header: *const c_char, tunnel: bool, mut flags: THTTP_Flags, user_data: *mut c_void,
    adjust: Option<FHTTP_Adjust>, http: &mut *mut SHttpConnector,
) -> EIO_Status {
    *http = null_mut();
    let xxx = if !net_info.is_null() { conn_net_info_clone(net_info) } else { conn_net_info_create_internal(null()) };
    if xxx.is_null() {
        return eIO_Unknown;
    }
    let x = &mut *xxx;

    if x.req_method >= eReqMethod_v1 {
        x.req_method &= !eReqMethod_v1;
        x.http_version = true;
    }
    if x.http_version && flags & fHTTP_PushAuth != 0 {
        x.http_push_auth = true;
    }
    if !tunnel {
        if x.scheme == eURL_Unspec {
            x.scheme = eURL_Http;
        }
        if x.req_method == eReqMethod_Connect || (x.scheme != eURL_Https && x.scheme != eURL_Http) {
            conn_net_info_destroy(xxx);
            return eIO_InvalidArg;
        }
        conn_net_info_set_frag(xxx, c"".as_ptr());
    }

    if !user_header.is_null() && *user_header != 0 && !conn_net_info_override_user_header(xxx, user_header) {
        conn_net_info_destroy(xxx);
        return eIO_Unknown;
    }

    let ref_;
    if tunnel {
        if x.http_proxy_host[0] == 0 || x.http_proxy_port == 0 || x.http_proxy_mask == fProxy_Http {
            conn_net_info_destroy(xxx);
            return eIO_InvalidArg;
        }
        x.req_method = eReqMethod_Connect;
        x.http_version = false;
        x.path[0] = 0;
        libc::free(x.http_referer.cast());
        x.http_referer = null_mut();
        conn_net_info_delete_user_header(xxx, c"Referer:".as_ptr());
        ref_ = 0;
    } else {
        ref_ = -1; /*unset*/
    }

    if x.max_try < 1 || flags & fHTTP_NoAutoRetry != 0 {
        x.max_try = 1;
    }

    /* initialize internal data structure */
    let mut sid = flags & fHTTP_NoAutomagicSID != 0 || tunnel;
    let vhost = x_fixup_user_header(xxx, ref_, &mut sid);
    if sid {
        flags |= fHTTP_NoAutomagicSID;
    }
    let uuu = Box::into_raw(Box::new(SHttpConnector {
        net_info: xxx,
        parse_header: None,
        user_data,
        adjust,
        cleanup: None,
        flags,
        unsafe_redir: if flags & fHTTP_UnsafeRedirects != 0 { eOn } else { eOff },
        can_connect: fCC_None, /* will be properly set at open    */
        conn_state: eCS_NotInitiated,
        auth_done: false,
        proxy_auth_done: false,
        keepalive: false,
        chunked: false,
        entity: false,
        reused: false,
        minor_fault: 0,
        major_fault: 0,
        http_code: 0,
        vhost,
        sock: null_mut(),
        o_timeout: None,
        w_timeout: None,
        http: null_mut(),
        r_buf: null_mut(),
        w_buf: null_mut(),
        w_len: 0,
        expected: 0,
        received: 0,
    }));

    if tunnel {
        s_open_http_connector(&mut *uuu, (*xxx).timeout);
    }

    *http = uuu;
    eIO_Success
}

/// `s_CreateConnector()`
unsafe fn s_create_connector(
    net_info: *const SConnNetInfo, user_header: *const c_char, flags: THTTP_Flags, parse_header: Option<FHTTP_ParseHeader>, user_data: *mut c_void,
    adjust: Option<FHTTP_Adjust>, cleanup: Option<FHTTP_Cleanup>,
) -> CONNECTOR {
    let mut uuu = null_mut();
    if s_create_http_connector(net_info, user_header, false /*regular*/, flags, user_data, adjust, &mut uuu) != eIO_Success {
        return null_mut();
    }

    /* initialize additional internal data structure */
    (*uuu).parse_header = parse_header;
    (*uuu).cleanup = cleanup;

    /* enable an override from outside */
    if (*uuu).unsafe_redir == eOff {
        (*uuu).unsafe_redir = eDefault;
    }

    x_new_connector(s_setup, s_destroy, uuu.cast())
}

/***********************************************************************
 *  EXTERNAL -- the connector's "constructor"
 ***********************************************************************/

/// Create new CONNECTOR structure to hit the specified URL using HTTP
pub unsafe fn http_create_connector(net_info: *const SConnNetInfo, user_header: *const c_char, flags: THTTP_Flags) -> CONNECTOR {
    s_create_connector(net_info, user_header, flags, None, null_mut(), None, None)
}

pub unsafe fn http_create_connector_ex(
    net_info: *const SConnNetInfo, flags: THTTP_Flags, parse_header: Option<FHTTP_ParseHeader>, user_data: *mut c_void, adjust: Option<FHTTP_Adjust>,
    cleanup: Option<FHTTP_Cleanup>,
) -> CONNECTOR {
    s_create_connector(net_info, null() /*user_header*/, flags, parse_header, user_data, adjust, cleanup)
}

/// Create a tunnel to "net_info->host:net_info->port" via an HTTP proxy server located at
/// "net_info->http_proxy_host:net_info->http_proxy_port".  Return the tunnel as a socket via the last parameter.
pub unsafe fn http_create_tunnel_ex(
    net_info: *const SConnNetInfo, flags: THTTP_Flags, init_data: &[u8], user_data: *mut c_void, adjust: Option<FHTTP_Adjust>, sock: *mut SOCK,
) -> EIO_Status {
    if sock.is_null() {
        return eIO_InvalidArg;
    }

    let mut uuu = null_mut();
    let mut status = s_create_http_connector(net_info, null() /*user_header*/, true /*tunnel*/, flags | fHTTP_DropUnread, user_data, adjust, &mut uuu);
    if status != eIO_Success {
        return status;
    }

    let mut http_code = 0;
    let u = &mut *uuu;
    if init_data.is_empty() || buf_write(&mut u.w_buf, init_data.as_ptr().cast(), init_data.len()) {
        u.sock = *sock;
        let timeout = (*u.net_info).timeout;
        status = s_pre_read(u, timeout, eEM_Wait);
        if status == eIO_Success {
            *sock = u.sock;
            u.sock = null_mut();
        } else {
            http_code = u.http_code;
            if !u.sock.is_null() {
                s_drop_connection(u, eCS_Eom);
            }
            *sock = null_mut();
        }
    } else {
        status = eIO_Unknown;
    }

    s_destroy_http_connector(uuu);
    match http_code {
        503 => eIO_NotSupported,
        426 | 404 => eIO_InvalidArg,
        403 => eIO_Closed,
        _ => status,
    }
}

pub unsafe fn http_create_tunnel(net_info: *const SConnNetInfo, flags: THTTP_Flags, sock: *mut SOCK) -> EIO_Status {
    http_create_tunnel_ex(net_info, flags, b"", null_mut(), None, sock)
}
