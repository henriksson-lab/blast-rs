//! connect/ncbi_http_connector: Implement CONNECTOR for the HTTP-based network connection
//!
//! Left out: the printout of connections for debugging (`CONN_DEBUG_PRINTOUT`), `HTTP_SetNcbiMessageHook()`, and the deprecated coding of
//! URLs (`fHCC_*`), which BLAST never uses.
use super::ncbi_base64::*;
use super::ncbi_buffer::*;
use super::ncbi_connection::g_NcbiDefConnTimeout;
use super::ncbi_connector::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use super::ncbi_util::*;
use crate::corelib::string;
use crate::{CORE_LOG_ERRNO_X, CORE_LOG_X, STR};

/* ncbi_comm.h */
pub const NCBID_WEBPATH: &str = "/Service/ncbid.cgi";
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
/// Is called with the header of the reply, and an error of the server: != 0 if HTTP error (NOT 2xx code)
pub type FHTTP_ParseHeader<'a> = Box<dyn FnMut(&[u8], i32) -> EHTTP_HeaderParse + Send + 'a>;
/// Is called with failure_count: how many failures since last successful open. Returns 0 if not adjusted, -1 if there was no change
pub type FHTTP_Adjust<'a> = Box<dyn FnMut(&mut SConnNetInfo, u32) -> i32 + Send + 'a>;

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
    data: Option<string>,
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
struct SHttpConnector<'a> {
    /// network configuration parameters
    net_info: Box<SConnNetInfo>,
    /// callback to parse HTTP reply header
    parse_header: Option<FHTTP_ParseHeader<'a>>,
    /// on-the-fly net_info adjustment CB
    adjust: Option<FHTTP_Adjust<'a>>,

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
    vhost: Option<string>,

    /// socket;  none if not connected
    sock: Option<SOCK>,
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

/// The socket, which is there in this state
macro_rules! x_sock {
    ($uuu:expr) => {
        $uuu.sock.as_deref_mut().expect("the connector is connected")
    };
}

/// The start of each message
fn x_http(uuu: &SHttpConnector) -> string {
    STR!("[HTTP; ", conn_net_info_url(&uuu.net_info), "]  ")
}

fn x_unsafe_redirect_ok(uuu: &mut SHttpConnector) -> bool {
    if uuu.unsafe_redir == eDefault {
        if uuu.flags & fHTTP_UnsafeRedirects == 0 {
            let val = conn_net_info_get_value_internal(&uuu.net_info.svc, "HTTP_UNSAFE_REDIRECTS", 32);
            uuu.unsafe_redir = if conn_net_info_boolean(&val) { eOn } else { eOff };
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

fn x_authenticate(uuu: &mut SHttpConnector, auth: ERetry, retry: bool) -> EHTTP_Auth {
    let info = uuu.net_info.clone();
    let (tag, user, pass);
    if auth == eRetry_Authenticate {
        if uuu.auth_done {
            return eHTTP_AuthDone;
        }
        tag = "Authorization: Basic ";
        user = &info.user;
        pass = &info.pass;
    } else {
        if uuu.proxy_auth_done {
            return eHTTP_AuthDone;
        }
        if info.http_proxy_host.is_empty() || info.http_proxy_port == 0 {
            return if retry { eHTTP_AuthError } else { eHTTP_AuthMissing };
        }
        tag = "Proxy-Authorization: Basic ";
        user = &info.http_proxy_user;
        pass = &info.http_proxy_pass;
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
    conn_net_info_override_user_header(&mut uuu.net_info, header);
    eHTTP_AuthOK
}

fn x_same_scheme(scheme1: EURLScheme, scheme2: EURLScheme) -> bool {
    let http = |s| if s == eURL_Unspec { eURL_Http } else { s };
    http(scheme1) == http(scheme2)
}

/// `SOCK_gethostbyname()`, without the address that means an error
fn x_gethostbyname(host: &[u8]) -> Option<u32> {
    Some(sock_gethostbyname(host)).filter(|&ip| ip != 0 && ip != u32::MAX)
}

fn x_same_proxy_host(host1: &[u8], host2: &[u8]) -> bool {
    if host1.eq_ignore_ascii_case(host2) {
        return true;
    }
    let Some(ip1) = x_gethostbyname(host1) else {
        return false;
    };
    let Some(ip2) = x_gethostbyname(host2) else {
        return false;
    };
    if ip1 == ip2 {
        return true;
    }
    let (buf1, buf2) = (sock_gethostbyaddr(ip1), sock_gethostbyaddr(ip2));
    buf1.is_some_and(|buf1| buf1.eq_ignore_ascii_case(&buf2.unwrap_or_default()))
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

fn s_call_adjust(uuu: &mut SHttpConnector, arg: u32) -> i32 {
    let old = conn_net_info_clone_internal(&uuu.net_info);
    let Some(adjust) = &mut uuu.adjust else {
        return 0;
    };
    let retval = adjust(&mut uuu.net_info, arg);
    if retval != 0 {
        /*advisory of no change if < 0 but we don't trust it :-)*/
        let new = &uuu.net_info;
        let same_port = x_same_port(new.port, new.scheme, old.port, old.scheme);
        let same_host = new.host.eq_ignore_ascii_case(&old.host);
        if uuu.sock.is_some() {
            let mut close = false;
            if !x_same_proxy_host(&new.http_proxy_host, &old.http_proxy_host)
                || (!new.http_proxy_host.is_empty() && new.http_proxy_port != old.http_proxy_port)
            {
                close = true;
            } else if !old.http_proxy_host.is_empty() && old.http_proxy_port != 0 {
                if old.scheme == eURL_Https && (new.scheme != eURL_Https || !same_port || !same_host) {
                    close = true;
                }
                /* connection reused with HTTP and w/CONNECT: HTTP -> HTTPS */
            } else if !x_same_scheme(new.scheme, old.scheme) || !same_port || !same_host {
                close = true;
            }
            if close && let Some(sock) = uuu.sock.take() {
                sock_close(sock);
            }
        }
        if !same_port || !same_host {
            uuu.vhost = None;
        }
    }
    retval
}

fn x_same_or_def_port(port1: u16, scheme1: EURLScheme, port2: u16, scheme2: EURLScheme) -> bool {
    port1 == port2
        || ((port1 == 0 || port1 == x_port_for_scheme(0, scheme1)) && (port2 == 0 || port2 == x_port_for_scheme(0, scheme2)))
}

/// NB: treatment of 'host_from' and 'host_to' is not symmetrical
fn x_redirect_ok(scheme_to: EURLScheme, host_to: &[u8], port_to: u16, scheme_from: EURLScheme, host_from: &[u8], port_from: u16) -> bool {
    if !x_same_or_def_port(port_to, scheme_to, port_from, scheme_from) {
        return false;
    }
    if host_to.eq_ignore_ascii_case(host_from) {
        return true;
    }
    if !sock_isip_ex(host_from, true /*full-quad*/) {
        return false;
    }
    let ip1 = x_gethostbyname(host_from);
    let name1 = ip1.and_then(sock_gethostbyaddr);
    if name1.as_ref().is_some_and(|name| name.eq_ignore_ascii_case(host_to)) {
        return true;
    }
    let ip2 = x_gethostbyname(host_to);
    if ip1.is_some() && ip1 == ip2 {
        return true;
    }
    let name2 = ip2.and_then(sock_gethostbyaddr);
    name1.as_deref().unwrap_or(host_from).eq_ignore_ascii_case(name2.as_deref().unwrap_or(host_to))
}

fn x_is_write_thru(uuu: &SHttpConnector) -> bool {
    uuu.net_info.http_version && uuu.flags & fHTTP_WriteThru != 0
}

type EHTTP_Redirect = i32;
const eHTTP_RedirectInvalid: EHTTP_Redirect = -2;
const eHTTP_RedirectUnsafe: EHTTP_Redirect = -1;
const eHTTP_RedirectOK: EHTTP_Redirect = 0;
const eHTTP_RedirectError: EHTTP_Redirect = 1;
const eHTTP_RedirectTunnel: EHTTP_Redirect = 2;

fn x_redirect(uuu: &mut SHttpConnector, retry: &SRetry) -> EHTTP_Redirect {
    let mut req_method = uuu.net_info.req_method;
    let scheme = uuu.net_info.scheme;
    let host = uuu.net_info.host.clone();
    let port = uuu.net_info.port;

    if req_method == eReqMethod_Any {
        req_method = if buf_size(&uuu.w_buf) != 0 { eReqMethod_Post } else { eReqMethod_Get };
    }
    conn_net_info_set_args(&mut uuu.net_info, Some(b"")); /*arguments not inherited*/

    if !conn_net_info_parse_url(&mut uuu.net_info, retry.data.as_deref().unwrap_or_default()) {
        return eHTTP_RedirectError;
    }

    let mut unsafe_ = scheme == eURL_Https && uuu.net_info.scheme != eURL_Https;

    if req_method == eReqMethod_Put || req_method == eReqMethod_Post || req_method == eReqMethod_Delete {
        if uuu.net_info.req_method == eReqMethod_Post && retry.mode == eRetry_Redirect303 {
            uuu.net_info.req_method = eReqMethod_Get;
            buf_erase(&mut uuu.w_buf);
        } else {
            if x_is_write_thru(uuu) && buf_size(&uuu.w_buf) != 0 {
                return eHTTP_RedirectInvalid;
            }
            if !unsafe_ && !x_redirect_ok(uuu.net_info.scheme, &uuu.net_info.host, uuu.net_info.port, scheme, &host, port) {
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
        && (!x_same_port(uuu.net_info.port, uuu.net_info.scheme, port, scheme) || !uuu.net_info.host.eq_ignore_ascii_case(&host))
    {
        uuu.vhost = None;
    }

    eHTTP_RedirectOK
}

/// Try to fix connection parameters (called for an unconnected connector)
fn s_adjust(uuu: &mut SHttpConnector, retry: Option<&SRetry>, mut status: EIO_Status, extract: EExtractMode) -> EIO_Status {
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
    if uuu.major_fault >= uuu.net_info.max_try {
        msg = ("Too many failed attempts (", "), giving up");
    } else if mode != eRetry_None {
        let retry = retry.unwrap();
        let secure = uuu.net_info.scheme == eURL_Https;
        let http = x_http(uuu);
        let connect = uuu.net_info.req_method == eReqMethod_Connect;
        let mut fail = 0;
        match mode {
            eRetry_Redirect | eRetry_Redirect303 => {
                if mode == eRetry_Redirect && uuu.entity {
                    fail = eHTTP_RedirectInvalid; /*FIXME*/
                }
                if fail == 0 {
                    fail = if connect {
                        eHTTP_RedirectTunnel
                    } else if retry.data.as_ref().is_none_or(|d| d.first() == Some(&b'?')) {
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
                        Some(data) => STR!("\"", data, "\""),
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
                        let word = data.split(|c| b" \t".contains(c)).next().unwrap();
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
                        Some(data) => STR!("(", data, ")"),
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

fn x_set_http_host_tag(net_info: &mut SConnNetInfo) -> string {
    let mut port = net_info.port;
    if port != 0 && port == x_port_for_scheme(0, net_info.scheme) {
        port = 0;
    }
    let host = net_info.host.clone();
    conn_net_info_pre_override_user_header(net_info, STR!("Host: ", host, if port != 0 { format!(":{port}") } else { String::new() }));
    host[..cspan(&host, b":")].to_vec()
}

fn x_set_request_ids(net_info: &mut SConnNetInfo) {
    for (reqid, tag) in [
        (eNcbiRequestID_SID, HTTP_NCBI_SID),
        (eNcbiRequestID_HitID, HTTP_NCBI_PHID),
        (eNcbiTraceState, HTTP_TRACESTATE),
        (eNcbiTraceParent, HTTP_TRACEPARENT),
    ] {
        let id = core_get_ncbi_request_id(reqid);
        if !id.is_empty() {
            conn_net_info_override_user_header(net_info, STR!(tag, " ", id));
        }
    }
}

/// Connect to the HTTP server, specified by uuu->net_info's "port:host". Return eIO_Success only if socket connection has succeeded and
/// uuu->sock is non-zero.  If unsuccessful, try to adjust uuu->net_info with s_Adjust(), and then re-try the connection attempt.
fn s_connect(uuu: &mut SHttpConnector, timeout: Option<STimeout>, extract: EExtractMode) -> EIO_Status {
    let mut status;
    let mut sock;

    uuu.http_code = 0;
    if uuu.can_connect & fCC_Once == 0 {
        if extract == eEM_Read && uuu.net_info.max_try != 0 && uuu.can_connect == fCC_None {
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
        let mut flags = fSOCK_KeepAlive | fSOCK_LogDefault;
        sock = uuu.sock.take();
        uuu.reused = sock.is_some();
        status = eIO_Success;
        if !sock.as_ref().is_some_and(|sock| sock_is_secure(sock))
            && uuu.net_info.req_method != eReqMethod_Connect
            && uuu.net_info.scheme == eURL_Https
            && !uuu.net_info.http_proxy_host.is_empty()
            && uuu.net_info.http_proxy_port != 0
            && uuu.net_info.http_proxy_mask != fProxy_Http
        {
            let mut net_info = uuu.net_info.clone();
            uuu.reused = false;
            net_info.user.clear();
            net_info.pass.clear();
            if net_info.port == 0 {
                net_info.port = CONN_PORT_HTTPS;
            }
            net_info.firewall = eFWMode_Legacy;
            /* the attempts of the tunnel count here too */
            let mut failures = 0u16;
            let adjust: FHTTP_Adjust = Box::new(|_net_info, _count| {
                failures += 1;
                -1 /*noop*/
            });
            (status, sock) = http_create_tunnel_ex(Some(&net_info), fHTTP_NoUpread, b"", Some(adjust), sock);
            if failures != 0 {
                uuu.minor_fault = 0;
                uuu.major_fault += failures;
            }
            if status != eIO_Success && sock.is_some() {
                break;
            }
        }
        if status == eIO_Success {
            let mut req_method = uuu.net_info.req_method;
            let len;

            /* RFC7230 now requires Host: for CONNECT just as well */
            if uuu.vhost.is_none() {
                uuu.vhost = Some(x_set_http_host_tag(&mut uuu.net_info));
            }
            if x_is_write_thru(uuu) {
                if req_method == eReqMethod_Any {
                    req_method = if buf_size(&uuu.w_buf) != 0 { eReqMethod_Post } else { eReqMethod_Get };
                }
                if req_method != eReqMethod_Head && req_method != eReqMethod_Get {
                    conn_net_info_override_user_header(&mut uuu.net_info, "Transfer-Encoding: chunked");
                    uuu.chunked = true;
                }
                len = usize::MAX;
            } else {
                len = buf_size(&uuu.w_buf);
            }
            let (host, port);
            /* storage of path and args */
            let url;
            let mut data = Vec::<u8>::new();
            let path;
            let mut args = None;
            if req_method == eReqMethod_Connect
                || (uuu.net_info.scheme != eURL_Https && !uuu.net_info.http_proxy_host.is_empty() && uuu.net_info.http_proxy_port != 0 && uuu.net_info.http_proxy_mask != fProxy_Https)
            {
                if uuu.net_info.http_push_auth
                    && (x_authenticate(uuu, eRetry_ProxyAuthenticate, false) > 0
                        || (req_method != eReqMethod_Connect && x_authenticate(uuu, eRetry_Authenticate, false) > 0))
                {
                    status = eIO_Unknown;
                    break;
                }
                host = &uuu.net_info.http_proxy_host;
                port = uuu.net_info.http_proxy_port;
                url = conn_net_info_url(&uuu.net_info);
                path = &url;
                if req_method == eReqMethod_Connect && len != 0 {
                    /* Tunnel (RFC2817) */
                    data.resize(len, 0);
                    if buf_peek(&uuu.w_buf, &mut data) != len {
                        status = eIO_Unknown;
                        break;
                    }
                    args = Some(&data[..]);
                }
                /* else Proxied HTTP */
            } else {
                /* Direct HTTP[S] or tunneled HTTPS */
                if uuu.net_info.http_push_auth && x_authenticate(uuu, eRetry_Authenticate, false) > 0 {
                    status = eIO_Unknown;
                    break;
                }
                host = &uuu.net_info.host;
                port = uuu.net_info.port;
                path = &uuu.net_info.path;
            }

            /* connect & send HTTP header */
            let mut x_http_user_header = None;
            let mut extra_host = None;
            if uuu.net_info.req_method != eReqMethod_Connect && uuu.net_info.scheme == eURL_Https {
                extra_host = uuu.vhost.as_deref();
                flags |= fSOCK_Secure;
            }
            if uuu.flags & fHTTP_NoUpread == 0 {
                flags |= fSOCK_ReadOnWrite;
            }

            /* NCBI request IDs */
            let mut http_info = SConnNetInfo::clone(&uuu.net_info);
            if uuu.flags & fHTTP_NoAutomagicSID == 0 {
                x_set_request_ids(&mut http_info);
                x_http_user_header = Some(http_info.http_user_header.clone());
            }

            /* identify the connector in the User-Agent: header tag */
            conn_net_info_extend_user_header(&mut http_info, "User-Agent: NCBIHttpConnector (CXX Toolkit)");
            if !uuu.net_info.http_version && req_method != eReqMethod_Connect {
                conn_net_info_extend_user_header(&mut http_info, "Connection: keep-alive");
            }

            let method = req_method | if uuu.net_info.http_version { eReqMethod_v1 } else { 0 };
            (status, sock) = url_connect_ex(
                host, port, path, args, method, len, uuu.o_timeout, timeout, &http_info.http_user_header, extra_host, flags, sock,
            );
            /* FIXME: remember if "sock" reused here; and not cause major fault if failed later;  but simply re-try w/o calling adjust. */

            if let Some(http_user_header) = x_http_user_header {
                uuu.net_info.http_user_header = http_user_header;
            }

            if sock.is_some() {
                uuu.w_len = if req_method != eReqMethod_Connect { buf_size(&uuu.w_buf) } else { 0 };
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
        if let Some(mut sock) = sock {
            sock_abort(&mut sock);
            sock_close(sock);
        }
        if status == eIO_Closed {
            status = eIO_Unknown;
        }
    }
    status
}

/// Unconditionally drop the connection w/o any wait
fn s_drop_connection(uuu: &mut SHttpConnector, state: EConnState) {
    if let Some(mut sock) = uuu.sock.take() {
        if uuu.conn_state & eCS_ReadBody == 0 || uuu.conn_state == eCS_Discard {
            sock_abort(&mut sock);
        } else {
            sock_set_timeout(&mut sock, eIO_Close, Some(kZeroTimeout));
        }
        sock_close(sock);
    }
    uuu.conn_state = state;
}

/// Connect to the server specified by uuu->net_info, then compose and form relevant HTTP header, and flush the accumulated output
/// data(uuu->w_buf) after the HTTP header. If connection/write unsuccessful, retry to reconnect and send the data again until permitted by
/// s_Adjust().
fn s_connect_and_send(uuu: &mut SHttpConnector, timeout: Option<STimeout>, extract: EExtractMode) -> EIO_Status {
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
            let sock = x_sock!(uuu);
            off = buf_size(&uuu.w_buf) - uuu.w_len;
            sock_set_timeout(sock, eIO_Write, uuu.w_timeout);
            let mut x_write_buf = |data: &[u8]| {
                let mut written = 0;
                status = sock_write(sock, data, &mut written, eIO_WritePlain);
                written
            };
            uuu.w_len -= buf_peek_at_cb(&uuu.w_buf, off, &mut x_write_buf, uuu.w_len);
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
                status = sock_write(x_sock!(uuu), b"", &mut 0, eIO_WritePlain);
                if status == eIO_Success {
                    uuu.conn_state = eCS_ReadHeader;
                    uuu.keepalive = uuu.net_info.http_version;
                    uuu.expected = NO_COUNT;
                    uuu.received = 0;
                    uuu.chunked = false;
                    buf_erase(&mut uuu.http);
                    break;
                }
            } else {
                break;
            }
        }

        if status == eIO_Timeout && (extract == eEM_Wait || is_zero(timeout)) {
            break;
        }

        let error = errno();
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

fn x_pushback(sock: &mut SOCK_struct, buf: &BUF) -> bool {
    let size = buf_size(buf);
    let mut x_pushback_buf = |data: &[u8]| if sock_pushback(sock, data) != eIO_Success { 0 } else { data.len() };
    size == buf_peek_at_cb(buf, 0, &mut x_pushback_buf, size)
}

fn x_read_chunk_head(uuu: &mut SHttpConnector, first: bool) -> EIO_Status {
    let mut buf = BUF::default();
    let mut str: Option<Vec<u8>> = None;
    let mut size = 0;
    let mut status;
    loop {
        let mut off = 0;
        status = sock_strip_to_pattern(x_sock!(uuu), b"\r\n", &mut buf, &mut off);
        size += off;
        if status != eIO_Success || size != buf_size(&buf) {
            break;
        }
        if size > 2 {
            let mut s = vec![0u8; size];
            buf_peek(&buf, &mut s);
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
        digits.get(n).filter(|&&c| isspace(c) || c == b';').map(|_| chunk)
    });
    let Some(chunk) = chunk else {
        let err = match &str {
            Some(str) => {
                let skip = if first { 0 } else { 2 };
                STR!("\"", &str[skip..size - 2], "\"")
            }
            None if status == eIO_Success => format!("Partial read {} out of {size}", buf_size(&buf)).into_bytes(),
            None if status == eIO_NotSupported => b"Protocol error".to_vec(),
            None => io_status_str(status).into(),
        };
        CORE_LOG_X!(Connect_HTTP, 23, eLOG_Error, x_http(uuu), "Cannot read chunk size: ", err);
        if status == eIO_Closed || !x_pushback(x_sock!(uuu), &buf) {
            status = eIO_Unknown;
        }
        return if status != eIO_Success { status } else { eIO_Unknown };
    };

    uuu.received = 0;
    uuu.expected = chunk;
    eIO_Success
}

fn x_read_chunk_tail(uuu: &mut SHttpConnector) -> EIO_Status {
    let mut status;
    let mut buf = BUF::default();
    loop {
        let mut n = 0;
        status = sock_strip_to_pattern(x_sock!(uuu), b"\r\n", &mut buf, &mut n);
        if n == 2 {
            /*last trailer*/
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
    } else if !x_pushback(x_sock!(uuu), &buf) {
        status = eIO_Unknown;
    }
    status
}

/// If "buf" is empty, then the current body is received in uuu->http.
fn s_read_data(uuu: &mut SHttpConnector, buf: &mut [u8], n_read: &mut usize, how: EIO_ReadMethod) -> EIO_Status {
    let mut size = buf.len();
    if !uuu.chunked || uuu.expected > uuu.received {
        let status;
        if size == 0 {
            size = if uuu.expected != NO_COUNT { (uuu.expected - uuu.received).min(HTTP_SOAK_READ_SIZE as u64) as usize } else { HTTP_SOAK_READ_SIZE };
            if size == 0 {
                uuu.conn_state = eCS_DoneBody;
                return eIO_Closed;
            }
            let mut data = vec![0u8; size];
            status = sock_read(x_sock!(uuu), &mut data, n_read, how);
            buf_write(&mut uuu.http, &data[..*n_read]);
        } else {
            if uuu.chunked {
                size = (size as u64).min(uuu.expected - uuu.received) as usize;
            } else if uuu.expected == uuu.received {
                uuu.conn_state = eCS_DoneBody;
                return eIO_Closed;
            }
            status = sock_read(x_sock!(uuu), &mut buf[..size], n_read, how);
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
        return s_read_data(uuu, &mut buf[..size], n_read, how);
    }

    uuu.conn_state = eCS_DoneBody;
    x_read_chunk_tail(uuu)
}

/// The value of a tag that ends at `start` of the header; `None` if the header ends there
fn x_tag_value(hdr: &[u8], mut start: usize) -> Option<&[u8]> {
    while start < hdr.len() && isspace(hdr[start]) {
        start += 1;
    }
    let rest = &hdr[start..];
    let mut e = rest.iter().position(|&c| c == b'\r').or_else(|| rest.iter().position(|&c| c == b'\n'))?;
    while e > 0 && isspace(rest[e - 1]) {
        e -= 1;
    }
    Some(&rest[..e])
}

/// `sscanf(header, "HTTP/%*d.%*d %d ")`
fn x_scan_version_code(header: &[u8]) -> Option<i32> {
    let rest = header.strip_prefix(b"HTTP/")?;
    let n = strtol(rest).1;
    let rest = rest[n..].strip_prefix(b".").filter(|_| n != 0)?;
    let n = strtol(rest).1;
    match strtol(&rest[n..]) {
        (_, 0) => None,
        (code, _) if n != 0 => Some(code.unwrap_or(i64::MAX) as i32),
        _ => None,
    }
}

/// Read and parse HTTP header
fn s_read_header(uuu: &mut SHttpConnector, retry: &mut SRetry, extract: EExtractMode) -> EIO_Status {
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

    /* line by line HTTP header input */
    let mut hdr;
    loop {
        /* do we have full header yet? */
        let size = buf_size(&uuu.http);
        if size >= 4 {
            hdr = vec![0u8; size];
            buf_peek(&uuu.http, &mut hdr);
            if hdr.ends_with(b"\r\n\r\n") {
                /* full header captured */
                break;
            }
        }

        let mut n = 0;
        let status = sock_strip_to_pattern(x_sock!(uuu), b"\r\n", &mut uuu.http, &mut n);

        if status != eIO_Success || size + n != buf_size(&uuu.http) {
            let level;
            if status == eIO_Timeout {
                match sock_get_read_timeout(x_sock!(uuu)) {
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
    buf_erase(&mut uuu.http);
    uuu.reused = false;

    /* HTTP status must come on the first line of the response */
    let mut fatal = false;
    let mut http_code = x_scan_version_code(cut0(&hdr)).filter(|&code| code != 0).unwrap_or(-1);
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
                uuu.net_info.max_try = 0;
            }
        }

        if let Some(parse_header) = &mut uuu.parse_header {
            header_parse = parse_header(cut0(&hdr), http_code);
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
                conn_net_info_override_user_header(&mut uuu.net_info, STR!(&hdr[s..s + HTTP_NCBI_SID.len()], " ", cut0(sid)));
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
                retry.data = Some(cut0(loc).to_vec());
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
                retry.data = Some(cut0(txt).to_vec());
            }
            tags &= !eHTTP_Authenticate;
            continue;
        }
        if tags & eHTTP_ContentLength != 0
            && let Some(len) = value("Content-Length:")
        {
            /* parse "Content-Length" for non-HEAD/CONNECT */
            if !uuu.chunked && uuu.net_info.req_method != eReqMethod_Head && uuu.net_info.req_method != eReqMethod_Connect {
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
            if !uuu.net_info.http_version {
                CORE_LOG_X!(Connect_HTTP, 26, eLOG_Warning, x_http(uuu), "Chunked transfer encoding with HTTP/1.0");
            }
            continue;
        }
    }
    if uuu.keepalive && uuu.expected == NO_COUNT {
        if uuu.net_info.http_version || uuu.net_info.req_method != eReqMethod_Head {
            uuu.keepalive = false;
        } else {
            uuu.expected = 0;
        }
    }

    if uuu.flags & fHTTP_KeepHeader != 0 {
        buf_write(&mut uuu.r_buf, &hdr);
        return eIO_Success;
    }

    if http_code == 0 || http_code == 304 {
        return if header_parse == eHTTP_HeaderError { eIO_Unknown } else { eIO_Success };
    }

    if header_parse == eHTTP_HeaderContinue {
        if http_code > 0 {
            /*real error, w/only a very short body expected*/
            sock_set_timeout(x_sock!(uuu), eIO_Read, Some(g_NcbiDefConnTimeout));
        }
        let mut status;
        loop {
            let mut n = 0;
            status = s_read_data(uuu, &mut [], &mut n, eIO_ReadPlain);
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
        buf_erase(&mut uuu.http);
    }
    eIO_Unknown
}

/// Prepare connector for reading.  Open socket if necessary and make an initial connect and send, re-trying if possible until success.
/// Return codes:
///   eIO_Success = success, connector is ready for reading (uuu->sock is there);
///   eIO_Timeout = maybe (check uuu->sock) connected and no data available yet;
///   other code  = error, not connected (no uuu->sock).
/// NB: On error, uuu->r_buf may be updated to contain new pending data!
fn s_pre_read(uuu: &mut SHttpConnector, timeout: Option<STimeout>, extract: EExtractMode) -> EIO_Status {
    let mut status;

    loop {
        status = s_connect_and_send(uuu, timeout, extract);
        if status != eIO_Success {
            break;
        }

        if uuu.conn_state == eCS_WriteRequest {
            buf_erase(&mut uuu.w_buf);
            buf_write(&mut uuu.w_buf, b"0\r\n\r\n");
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
        if uuu.sock.is_some() {
            sock_set_timeout(x_sock!(uuu), eIO_Read, timeout);
        }

        if uuu.conn_state & eCS_ReadBody != 0 {
            return eIO_Success;
        }

        let mut retry = SRetry { mode: eRetry_None, data: None };
        status = s_read_header(uuu, &mut retry, extract);
        if status == eIO_Success {
            /* pending output data no longer needed */
            buf_erase(&mut uuu.w_buf);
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

    buf_splice(&mut uuu.r_buf, &mut uuu.http);
    status
}

/// NB: Sets the EOM read state
fn x_close(uuu: &mut SHttpConnector) {
    /* since this is merely an acknowledgement, it will be "instant" */
    if let Some(mut sock) = uuu.sock.take() {
        sock_set_timeout(&mut sock, eIO_Close, Some(kZeroTimeout));
        sock_close(sock);
    }
    uuu.conn_state = eCS_Eom;
}

/// Read non-header data from connection
fn s_read(uuu: &mut SHttpConnector, buf: &mut [u8], n_read: &mut usize) -> EIO_Status {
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

    if uuu.net_info.req_method == eReqMethod_Head || uuu.http_code / 100 == 1 || uuu.http_code == 204 || uuu.http_code == 304 {
        uuu.conn_state = eCS_Discard;
        status = eIO_Closed;
    } else {
        /* just read, with no URL-decoding */
        status = s_read_data(uuu, buf, n_read, eIO_ReadPlain);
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
fn s_disconnect(uuu: &mut SHttpConnector, timeout: Option<STimeout>, extract: EExtractMode) -> EIO_Status {
    let mut status = eIO_Success;

    buf_erase(&mut uuu.http);
    if extract == eEM_Drop {
        buf_erase(&mut uuu.r_buf);
    } else if uuu.conn_state != eCS_Eom {
        status = s_pre_read(uuu, timeout, extract);
        if status == eIO_Success {
            let mut x_buf = vec![0u8; HTTP_SOAK_READ_SIZE];
            loop {
                let mut x_read = 0;
                status = s_read(uuu, &mut x_buf, &mut x_read);
                buf_write(&mut uuu.r_buf, &x_buf[..x_read]);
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
    if uuu.sock.is_some() && (extract == eEM_Drop || !uuu.keepalive) {
        s_drop_connection(uuu, eCS_Eom);
    }
    uuu.can_connect &= !fCC_Once;
    status
}

fn s_open_http_connector(uuu: &mut SHttpConnector, timeout: Option<STimeout>) {
    /* NOTE: the real connect will be performed on the first "READ", or "FLUSH/CLOSE", or on "WAIT" on read -- see in "s_ConnectAndSend" */

    /* store timeouts for later use */
    uuu.o_timeout = timeout;
    uuu.w_timeout = timeout;

    /* reset the auto-reconnect/state/re-try/auth features */
    uuu.can_connect = if uuu.flags & fHTTP_AutoReconnect != 0 { fCC_Unlimited | fCC_Once } else { fCC_Once };
    uuu.conn_state = eCS_NotInitiated;
    uuu.major_fault = 0;
    uuu.minor_fault = 0;
    uuu.auth_done = false;
    uuu.proxy_auth_done = false;
}

/***********************************************************************
 *  INTERNAL -- connector methods
 ***********************************************************************/

impl CConnector for SHttpConnector<'_> {
    fn get_type(&self) -> string {
        b"HTTP".to_vec()
    }

    fn descr(&self) -> Option<string> {
        Some(conn_net_info_url(&self.net_info))
    }

    fn open(&mut self, timeout: Option<STimeout>) -> EIO_Status {
        s_open_http_connector(self, timeout);
        eIO_Success
    }

    fn wait(&mut self, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
        s_vt_wait(self, event, timeout)
    }

    fn write(&mut self, buf: &[u8], n_written: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        s_vt_write(self, buf, n_written, timeout)
    }

    fn flush(&mut self, timeout: Option<STimeout>) -> Option<EIO_Status> {
        Some(s_vt_flush(self, timeout))
    }

    fn read(&mut self, buf: &mut [u8], n_read: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        s_vt_read(self, buf, n_read, timeout)
    }

    fn status(&self, dir: EIO_Event) -> EIO_Status {
        if let Some(sock) = &self.sock {
            sock_status(sock, dir)
        } else if self.can_connect == fCC_None {
            eIO_Closed
        } else {
            eIO_Success
        }
    }

    fn close(&mut self, timeout: Option<STimeout>) -> EIO_Status {
        s_vt_close(self, timeout)
    }

    fn default_timeout(&self) -> Option<STimeout> {
        self.net_info.timeout
    }
}

fn s_vt_wait(uuu: &mut SHttpConnector, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
    match event {
        eIO_Read => {
            if buf_size(&uuu.r_buf) != 0 {
                return eIO_Success;
            }
            if uuu.can_connect == fCC_None {
                return eIO_Closed;
            }
            let mut status = s_pre_read(uuu, timeout, eEM_Wait);
            if buf_size(&uuu.r_buf) != 0 {
                return eIO_Success;
            }
            if status != eIO_Success {
                return status;
            }
            status = sock_status(x_sock!(uuu), eIO_Read);
            if status != eIO_Success {
                return status;
            }
            sock_wait(x_sock!(uuu), eIO_Read, timeout)
        }
        eIO_Write => {
            if uuu.can_connect == fCC_None {
                return eIO_Closed;
            }
            if !x_is_write_thru(uuu) {
                return if uuu.sock.is_some() && uuu.can_connect == fCC_Once { eIO_Closed } else { eIO_Success };
            }
            if uuu.sock.is_none() && buf_size(&uuu.w_buf) == 0 {
                return eIO_Success;
            }
            if uuu.sock.is_none() || uuu.conn_state < eCS_ReadHeader {
                let status = s_connect_and_send(uuu, timeout, eEM_Flush);
                if status != eIO_Success {
                    return status;
                }
            } else {
                return if uuu.can_connect == fCC_Once { eIO_Closed } else { eIO_Success };
            }
            if uuu.conn_state < eCS_FlushRequest { sock_wait(x_sock!(uuu), eIO_Write, timeout) } else { eIO_Success }
        }
        _ => eIO_InvalidArg,
    }
}

fn s_vt_write(uuu: &mut SHttpConnector, buf: &[u8], n_written: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
    let size = buf.len();
    /* store the write timeout */
    uuu.w_timeout = timeout;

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
    let req_method = uuu.net_info.req_method;
    if size != 0 && (req_method == eReqMethod_Head || req_method == eReqMethod_Get) {
        let plural = if size == 1 { "" } else { "s" };
        let method = if req_method == eReqMethod_Get { "GET" } else { "HEAD" };
        CORE_LOG_X!(Connect_HTTP, 24, eLOG_Error, x_http(uuu), format!("Illegal write ({size} byte{plural}) with {method}"));
        return eIO_Closed;
    }

    /* write-through with HTTP/1.1 */
    if x_is_write_thru(uuu) {
        if buf_size(&uuu.w_buf) != 0 {
            let status = s_connect_and_send(uuu, timeout, eEM_Flush);
            if status != eIO_Success {
                return status;
            }
        }
        if size != 0 {
            let prefix = format!("{size:x}\r\n");
            buf_erase(&mut uuu.w_buf);
            buf_write(&mut uuu.w_buf, prefix.as_bytes());
            buf_write(&mut uuu.w_buf, buf);
            buf_write(&mut uuu.w_buf, b"\r\n");
            *n_written = size;
            uuu.w_len = size + prefix.len() + 2;
            uuu.entity = true;
        }
        return eIO_Success;
    }

    /* accumulate all output in a memory buffer "as is" (without URL-encoding) */
    buf_write(&mut uuu.w_buf, buf);
    *n_written = size;
    eIO_Success
}

fn s_vt_flush(uuu: &mut SHttpConnector, timeout: Option<STimeout>) -> EIO_Status {
    if uuu.sock.is_none() && uuu.can_connect == fCC_None {
        return eIO_Closed;
    }

    uuu.w_timeout = timeout;

    if uuu.flags & fHTTP_Flushable == 0 {
        return eIO_Success;
    }

    if uuu.conn_state & eCS_ReadBody != 0 {
        return eIO_Success;
    }
    if uuu.sock.is_some() && !(x_is_write_thru(uuu) && uuu.conn_state < eCS_ReadHeader) {
        return eIO_Success;
    }
    let status = if x_is_write_thru(uuu) { s_connect_and_send(uuu, timeout, eEM_Flush) } else { s_pre_read(uuu, timeout, eEM_Flush) };
    if buf_size(&uuu.r_buf) != 0 { eIO_Success } else { status }
}

fn s_vt_read(uuu: &mut SHttpConnector, buf: &mut [u8], n_read: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
    let extract = if buf_size(&uuu.r_buf) != 0 { eEM_Flush } else { eEM_Read };
    let mut status = if uuu.can_connect & fCC_Once != 0 { s_pre_read(uuu, timeout, extract) } else { eIO_Unknown };
    let x_read = buf_read(&mut uuu.r_buf, buf);

    if x_read < buf.len() && extract == eEM_Read && status == eIO_Success {
        status = s_read(uuu, &mut buf[x_read..], n_read);
        *n_read += x_read;
    } else {
        *n_read = x_read;
    }
    if extract == eEM_Read { status } else { eIO_Success }
}

fn s_vt_close(uuu: &mut SHttpConnector, timeout: Option<STimeout>) -> EIO_Status {
    /* Send the accumulated output data(if any) to server, then close the socket.  Regardless of the flush, clear both input and output
     * buffers.
     */
    if uuu.can_connect & fCC_Once != 0 && ((uuu.sock.is_none() && buf_size(&uuu.w_buf) != 0) || uuu.flags & fHTTP_Flushable != 0) {
        /* "WRITE" mode and data (or just flag) is still pending */
        s_pre_read(uuu, timeout, eEM_Drop);
    }
    s_disconnect(uuu, timeout, eEM_Drop);

    /* clear pending output data, if any */
    buf_erase(&mut uuu.w_buf);
    eIO_Success
}

/// NB: per the standard, the HTTP tag name is mis-spelled as "Referer"
fn x_fixup_user_header(info: &mut SConnNetInfo, mut has_ref: i32, has_sid: &mut bool) -> Option<string> {
    let mut vhost = None;

    /* "s" is at the first line, or at the newline before another one */
    let mut s = 0;
    while s < info.http_user_header.len() {
        let line = &info.http_user_header[if s == 0 { 0 } else { s + 1 }..];
        let is = |tag: &str| starts_with_nocase(line, tag.as_bytes());
        if has_ref < 0 /*unset*/ && is("Referer:") {
            has_ref = 1;
        } else if is("Host:") {
            if vhost.is_none() {
                let v = &line[5..];
                let v = &v[span(v, b"\t ")..];
                vhost = Some(v[..cspan(v, b":\r\n")].to_vec());
            }
        } else if is("CAF") && matches!(at(line, 3), b'-' | b':') {
            let caftag = line[..cspan(line, b":")].to_vec();
            let len = info.http_user_header.len();
            conn_net_info_delete_user_header(info, caftag);
            if info.http_user_header.len() < len {
                continue;
            }
        } else if !*has_sid && is("NCBI-SID:") {
            *has_sid = true;
        }
        match info.http_user_header.get(s + 1..).and_then(|rest| find(rest, b'\n')) {
            Some(n) => s += 1 + n,
            None => break,
        }
    }
    x_extend_user_agent(info);
    let referer = core::mem::take(&mut info.http_referer);
    if has_ref <= 0 && !referer.is_empty() {
        conn_net_info_append_user_header(info, &STR!("Referer: ", referer));
    }
    if info.external {
        conn_net_info_override_user_header(info, "NCBI-External: Y");
    }
    vhost
}

fn s_create_http_connector<'a>(
    net_info: Option<&SConnNetInfo>, user_header: &[u8], tunnel: bool, mut flags: THTTP_Flags, adjust: Option<FHTTP_Adjust<'a>>,
) -> Result<Box<SHttpConnector<'a>>, EIO_Status> {
    let mut x = Box::new(match net_info {
        Some(net_info) => net_info.clone(),
        None => conn_net_info_create_internal(b"").ok_or(eIO_Unknown)?,
    });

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
            return Err(eIO_InvalidArg);
        }
        conn_net_info_set_frag(&mut x, b"");
    }

    conn_net_info_override_user_header(&mut x, user_header);

    let ref_;
    if tunnel {
        if x.http_proxy_host.is_empty() || x.http_proxy_port == 0 || x.http_proxy_mask == fProxy_Http {
            return Err(eIO_InvalidArg);
        }
        x.req_method = eReqMethod_Connect;
        x.http_version = false;
        x.path.clear();
        x.http_referer.clear();
        conn_net_info_delete_user_header(&mut x, "Referer:");
        ref_ = 0;
    } else {
        ref_ = -1; /*unset*/
    }

    if x.max_try < 1 || flags & fHTTP_NoAutoRetry != 0 {
        x.max_try = 1;
    }

    /* initialize internal data structure */
    let mut sid = flags & fHTTP_NoAutomagicSID != 0 || tunnel;
    let vhost = x_fixup_user_header(&mut x, ref_, &mut sid);
    if sid {
        flags |= fHTTP_NoAutomagicSID;
    }
    let timeout = x.timeout;
    let mut uuu = Box::new(SHttpConnector {
        net_info: x,
        parse_header: None,
        adjust,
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
        sock: None,
        o_timeout: None,
        w_timeout: None,
        http: BUF::default(),
        r_buf: BUF::default(),
        w_buf: BUF::default(),
        w_len: 0,
        expected: 0,
        received: 0,
    });

    if tunnel {
        s_open_http_connector(&mut uuu, timeout);
    }

    Ok(uuu)
}

/// `s_CreateConnector()`
fn s_create_connector<'a>(
    net_info: Option<&SConnNetInfo>, user_header: &[u8], flags: THTTP_Flags, parse_header: Option<FHTTP_ParseHeader<'a>>,
    adjust: Option<FHTTP_Adjust<'a>>,
) -> Option<CONNECTOR<'a>> {
    let mut uuu = s_create_http_connector(net_info, user_header, false /*regular*/, flags, adjust).ok()?;

    /* initialize additional internal data structure */
    uuu.parse_header = parse_header;

    /* enable an override from outside */
    if uuu.unsafe_redir == eOff {
        uuu.unsafe_redir = eDefault;
    }

    Some(uuu)
}

/***********************************************************************
 *  EXTERNAL -- the connector's "constructor"
 ***********************************************************************/

/// Create new CONNECTOR structure to hit the specified URL using HTTP. Without "net_info" it is made from the configuration.
pub fn http_create_connector(net_info: Option<&SConnNetInfo>, user_header: &[u8], flags: THTTP_Flags) -> Option<CONNECTOR<'static>> {
    s_create_connector(net_info, user_header, flags, None, None)
}

/// The data that callbacks need, and its disposal, are theirs
pub fn http_create_connector_ex<'a>(
    net_info: Option<&SConnNetInfo>, flags: THTTP_Flags, parse_header: Option<FHTTP_ParseHeader<'a>>, adjust: Option<FHTTP_Adjust<'a>>,
) -> Option<CONNECTOR<'a>> {
    s_create_connector(net_info, b"" /*user_header*/, flags, parse_header, adjust)
}

/// Create a tunnel to "net_info->host:net_info->port" via an HTTP proxy server located at
/// "net_info->http_proxy_host:net_info->http_proxy_port".  Return the tunnel as a socket; with "sock" that connection to the proxy server
/// is used.
pub fn http_create_tunnel_ex(
    net_info: Option<&SConnNetInfo>, flags: THTTP_Flags, init_data: &[u8], adjust: Option<FHTTP_Adjust>, sock: Option<SOCK>,
) -> (EIO_Status, Option<SOCK>) {
    let mut u = match s_create_http_connector(net_info, b"" /*user_header*/, true /*tunnel*/, flags | fHTTP_DropUnread, adjust) {
        Ok(u) => u,
        Err(status) => return (status, sock),
    };

    buf_write(&mut u.w_buf, init_data);
    u.sock = sock;
    let timeout = u.net_info.timeout;
    let status = s_pre_read(&mut u, timeout, eEM_Wait);
    if status == eIO_Success {
        return (status, u.sock.take());
    }
    let http_code = u.http_code;
    if u.sock.is_some() {
        s_drop_connection(&mut u, eCS_Eom);
    }

    let status = match http_code {
        503 => eIO_NotSupported,
        426 | 404 => eIO_InvalidArg,
        403 => eIO_Closed,
        _ => status,
    };
    (status, None)
}

pub fn http_create_tunnel(net_info: Option<&SConnNetInfo>, flags: THTTP_Flags) -> (EIO_Status, Option<SOCK>) {
    http_create_tunnel_ex(net_info, flags, b"", None, None)
}
