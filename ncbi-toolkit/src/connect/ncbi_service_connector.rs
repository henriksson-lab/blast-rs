//! connect/ncbi_service_connector: Implement CONNECTOR for a named service
//!
//! Left out: printouts for debugging (`CONN_DEBUG_PRINTOUT`), and what is only there for the mapper LINKERD, see `ncbi_service`.
use super::ncbi_connection::*;
use super::ncbi_connector::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_http_connector::*;
use super::ncbi_ipv6::*;
use super::ncbi_priv::*;
use super::ncbi_server_info::*;
use super::ncbi_service::*;
use super::ncbi_socket::*;
use super::ncbi_socket_connector::sock_create_connector_on_top_ex;
use super::ncbi_types::*;
use crate::corelib::string;
use crate::{CONN_SET_METHOD, CORE_LOG_X, STR};
use core::ffi::{CStr, c_char, c_int, c_void};
use core::ptr::{null, null_mut};
use libc::strcmp;
use std::ffi::CString;

pub type FSERVICE_Reset = unsafe fn(data: *mut c_void);
pub type FSERVICE_Cleanup = unsafe fn(data: *mut c_void);
/// NB: can use \[current\] `*iter` as passed
pub type FSERVICE_GetNextInfo = unsafe fn(data: *mut c_void, iter: SERV_ITER) -> *const SSERV_Info;

/// Extra parameters that affect dispatching
#[derive(Clone)]
pub struct SSERVICE_Extra {
    /// user data for the callbacks
    pub data: *mut c_void,
    /// called at close/restart
    pub reset: Option<FSERVICE_Reset>,
    /// called on every redirect
    pub adjust: Option<FHTTP_Adjust>,
    /// called at destruction
    pub cleanup: Option<FSERVICE_Cleanup>,
    /// for HTTP-based connections
    pub parse_header: Option<FHTTP_ParseHeader>,
    /// to use instead of SERV_
    pub get_next_info: Option<FSERVICE_GetNextInfo>,
    /// fHTTP_{Flushable\[|NoAutoRetry\]}
    pub flags: THTTP_Flags,
}

impl Default for SSERVICE_Extra {
    fn default() -> Self {
        SSERVICE_Extra { data: null_mut(), reset: None, adjust: None, cleanup: None, parse_header: None, get_next_info: None, flags: 0 }
    }
}

struct SServiceConnector {
    /// Lower level comm.conn. and its VT
    meta: SMetaConnector,
    /// Verbal connector type
    type_: Option<CString>,
    /// Verbal connector description
    descr: Option<CString>,
    /// R/O connection parameters
    net_info: *mut SConnNetInfo,
    /// User header currently set
    user_header: Option<CString>,

    /// Dispatcher information (when open)
    iter: SERV_ITER,

    /// Extra params as passed to ctor
    extra: SSERVICE_Extra,
    /// Status of last I/O
    status: EIO_Status,

    /// Server types w/o any specials
    types: TSERV_TypeOnly,

    /// Open retry count since last okay
    retry: u16,

    /// Network byte order (none if zero)
    ticket: u32,
    /// Parsed connection info... (n.b.o)
    host: u32,
    /// ... (h.b.o)
    port: u16,

    /// Non-zero if iter was just reset
    reset: bool,
    /// Non-zero when adjusted via HTTP
    warned: bool,
    /// Set when must start SSL on SOCK
    secure: bool,

    /// Original (unsubstituted) svc name
    name: CString,
}

const CONN_FWD_LINK: &str = "https://www.ncbi.nlm.nih.gov/IEB/ToolBox/NETWORK/dispatcher.html#Firewalling";

const kHttpHostTag: &CStr = c"Host: ";

/***********************************************************************
 *  INTERNAL -- "s_VT_*" functions for the "virt. table" of connector methods
 ***********************************************************************/

unsafe fn handle<'a>(connector: CONNECTOR) -> &'a mut SServiceConnector {
    &mut *(*connector).handle.cast()
}

unsafe fn s_open_dispatcher(uuu: &mut SServiceConnector) -> bool {
    uuu.iter = serv_open(uuu.name.as_ptr(), uuu.types as TSERV_Type, SERV_LOCALHOST, uuu.net_info);
    if uuu.iter.is_null() {
        CORE_LOG_X!(Connect_Service, 5, eLOG_Error, "[", uuu.name.to_bytes(), "]  Service not found");
        return false;
    }
    uuu.reset = true;
    true
}

unsafe fn s_close_dispatcher(uuu: &mut SServiceConnector) {
    serv_close(uuu.iter);
    uuu.iter = null_mut();
}

/// Reset functions, which are implemented only in transport connectors, but not in this connector.
unsafe fn s_reset(meta: *mut SMetaConnector, connector: CONNECTOR) {
    CONN_SET_METHOD!(meta, descr, c_descr, Some(s_vt_descr), connector);
    CONN_SET_METHOD!(meta, wait, c_wait, None, null_mut());
    CONN_SET_METHOD!(meta, write, c_write, None, null_mut());
    CONN_SET_METHOD!(meta, flush, c_flush, None, null_mut());
    CONN_SET_METHOD!(meta, read, c_read, None, null_mut());
    CONN_SET_METHOD!(meta, status, c_status, Some(s_vt_status), connector);
}

/// Reads the connection info. Returns false if it can't be used
unsafe fn x_parse_connection_info(uuu: &mut SServiceConnector, mut header: *const c_char) -> bool {
    const kStateless: &str = "TRY_STATELESS";
    header = header.add(HTTP_CONNECTION_INFO.len());
    while *header != 0 && isspace(*header) {
        header = header.add(1);
    }
    let text = cs(header);
    let len = kStateless.len();
    if text.len() >= len && text[..len].eq_ignore_ascii_case(kStateless.as_bytes()) && (text.len() == len || isspace(text[len] as c_char)) {
        /* Special keyword for switching into stateless mode */
        uuu.host = u32::MAX;
        return true;
    }

    let mut i = [0u32; 4];
    let (mut n, mut m): (c_int, c_int) = (0, 0);
    let [i1, i2, i3, i4] = &mut i;
    if libc::sscanf(header, c"%u.%u.%u.%u%n".as_ptr(), &raw mut *i1, &raw mut *i2, &raw mut *i3, &raw mut *i4, &raw mut n) < 4 {
        return false; /*failed - unreadable connection info*/
    }
    let mut tkt = 0u32;
    if libc::sscanf(header.add(n as usize), c"%hu%x%n".as_ptr(), &raw mut uuu.port, &raw mut tkt, &raw mut m) < 2 {
        return false;
    }
    let m = (m + n) as usize;
    let dollar = text.get(m) == Some(&b'$');
    if !dollar && m < text.len() && !isspace(text[m] as c_char) {
        return false;
    }
    let ipaddr = format!("{}.{}.{}.{}", i[0] as u8, i[1] as u8, i[2] as u8, i[3] as u8);
    let n = n as usize;
    if ipaddr.len() < n || text[..n] != ipaddr.as_bytes()[..n] {
        return false; /*failed - bad host:port in connection info*/
    }
    uuu.host = sock_gethostbyname(cstring(ipaddr.as_bytes()).as_ptr());
    if uuu.host == 0 || uuu.port == 0 {
        return false;
    }
    uuu.ticket = sock_host_to_net_long(tkt);
    if dollar {
        uuu.secure = true;
    }
    true
}

unsafe fn s_parse_header(mut header: *const c_char, user_data: *mut c_void, server_error: i32, user_callback_enabled: bool) -> EHTTP_HeaderParse {
    let uuu = &mut *user_data.cast::<SServiceConnector>();
    let mut header_parse;

    serv_update(uuu.iter, header, server_error);
    if user_callback_enabled && let Some(parse_header) = uuu.extra.parse_header {
        header_parse = parse_header(header, uuu.extra.data, server_error);
        if server_error != 0 || header_parse == eHTTP_HeaderError {
            return header_parse;
        }
    } else {
        if server_error != 0 {
            return eHTTP_HeaderSuccess;
        }
        header_parse = eHTTP_HeaderError;
    }
    if user_callback_enabled && !uuu.warned {
        uuu.retry = 0;
    }

    let mut failed = false;
    while !header.is_null() && *header != 0 {
        if libc::strncasecmp(header, HTTP_CONNECTION_INFO.as_ptr().cast(), HTTP_CONNECTION_INFO.len()) == 0
            && (user_callback_enabled || uuu.host != 0 /*failed - unexpected / duplicate connection info*/ || !x_parse_connection_info(uuu, header))
        {
            failed = true;
            break;
        }
        header = libc::strchr(header, b'\n' as i32);
        if !header.is_null() {
            header = header.add(1);
        }
    }

    if failed {
        uuu.host = 0;
    } else if header_parse == eHTTP_HeaderError {
        header_parse = eHTTP_HeaderSuccess;
    }
    header_parse
}

unsafe fn s_parse_header_ucb(header: *const c_char, data: *mut c_void, server_error: i32) -> EHTTP_HeaderParse {
    s_parse_header(header, data, server_error, true /*enable user CB*/)
}

unsafe fn s_parse_header_no_ucb(header: *const c_char, data: *mut c_void, server_error: i32) -> EHTTP_HeaderParse {
    s_parse_header(header, data, server_error, false /*disable user CB*/)
}

unsafe fn s_is_content_type_defined(net_info: *const SConnNetInfo) -> bool {
    const kContentType: &[u8] = b"content-type:";
    cs((*net_info).http_user_header).split(|&c| c == b'\n').any(|s| {
        s.len() > kContentType.len() && s[..kContentType.len()].eq_ignore_ascii_case(kContentType) && isspace(s[kContentType.len()] as c_char)
    })
}

/// Returns the header to add; `None` if this failed
#[allow(clippy::too_many_arguments)]
unsafe fn s_adjust_net_params(
    svcname: &CStr, net_info: *mut SConnNetInfo, req_method: TReqMethod, cgi_path: *const c_char, cgi_args: *const c_char, args: *const c_char,
    static_header: &str, info: *const SSERV_Info, extend_header: &[u8],
) -> Option<string> {
    let (mime_t, mime_s, mime_e) =
        if info.is_null() { (eMIME_T_Undefined, eMIME_Undefined, eENCOD_None) } else { ((*info).mime_t, (*info).mime_s, (*info).mime_e) };
    let mut retval = None;

    (*net_info).req_method = req_method;

    if !cgi_path.is_null() {
        conn_net_info_set_path(net_info, cgi_path);
    }
    if !args.is_null() {
        conn_net_info_set_args(net_info, args);
    }

    if conn_net_info_pre_override_arg(net_info, cgi_args, null()) {
        let mut c_t = [0 as c_char; CONN_CONTENT_TYPE_LEN + 1];
        if s_is_content_type_defined(net_info) || mime_compose_content_type_ex(mime_t, mime_s, mime_e, c_t.as_mut_ptr(), c_t.len()).is_null() {
            c_t[0] = 0;
        }
        retval = Some(STR!(static_header, extend_header, cs(c_t.as_ptr())));
    }

    if !conn_net_info_setup_standard_args(net_info, svcname.as_ptr()) {
        retval = None;
    }
    retval
}

unsafe fn s_get_next_info(uuu: &mut SServiceConnector, http: bool) -> *const SSERV_Info {
    loop {
        let info = match uuu.extra.get_next_info {
            Some(get_next_info) => get_next_info(uuu.extra.data, uuu.iter),
            None => serv_get_next_info(uuu.iter),
        };
        if !info.is_null() {
            /* Skip any 'stateful_capable' or unconnectable entries here, which might have been left behind by either
             *   a/ a failed stateful dispatching that fallen back to stateless HTTP mode, or
             *   b/ a too relaxed server type selection.
             */
            if http && ((*info).mode & fSERV_Stateful != 0 || (*info).type_ == fSERV_Dns) {
                continue;
            }
            uuu.reset = false;
            return info;
        }
        if uuu.reset {
            break;
        }
        if let Some(reset) = uuu.extra.reset {
            reset(uuu.extra.data);
        }
        serv_reset(uuu.iter);
        uuu.reset = true;
    }
    null()
}

unsafe fn x_host_port(net_info: *const SConnNetInfo) -> CString {
    cstring(&STR!(cs((&raw const (*net_info).host).cast()), ":", (*net_info).port.to_string()))
}

/// Until r294766, this code used to send a ticket along with building the tunnel, but for buggy proxies, which ignore HTTP body as
/// connection data (and thus violate the standard), that shortcut could not be utilized; so the longer multi-step sequence was introduced
/// below, instead.
unsafe fn s_socket_connector_builder(net_info: *mut SConnNetInfo, hostport: &CStr, status: &mut EIO_Status, data: &[u8], mut flags: TSOCK_Flags) -> CONNECTOR {
    let mut proxy = false;
    let mut sock: SOCK = null_mut();
    let i = &*net_info;
    let host = CStr::from_ptr(i.host.as_ptr()).to_owned();
    let on_top = |sock: &mut SOCK, data: &[u8], flags| {
        let mut s = null_mut();
        let status = sock_create_on_top_internal(*sock, &mut s, &SSOCK_Init { data, host: Some(&host) }, flags);
        sock_close(*sock);
        *sock = s;
        status
    };

    flags |= fSOCK_LogDefault;
    let mut tempf = flags;
    if !data.is_empty() {
        tempf &= !fSOCK_Secure;
    }
    if i.http_proxy_host[0] != 0 && i.http_proxy_port != 0 && i.http_proxy_mask != fProxy_Http {
        /* NB: ideally, should have pushed data:size here if proxy not buggy */
        *status = http_create_tunnel(net_info, fHTTP_NoAutoRetry, &mut sock);
        if *status == eIO_Success && (!data.is_empty() || flags & !(fSOCK_LogOn | fSOCK_LogDefault) != 0) {
            /* push initial data through the proxy, as-is (i.e. clear-text) */
            *status = on_top(&mut sock, data, tempf);
            if *status == eIO_Success && tempf != flags {
                *status = on_top(&mut sock, b"", flags);
            }
        }
        proxy = true;
    }
    if sock.is_null() && (!proxy || i.http_proxy_leak) {
        *status = sock_create_internal(host.as_ptr(), i.port, i.timeout, &mut sock, &SSOCK_Init { data, host: Some(&host) }, tempf);
        if *status == eIO_Success && tempf != flags {
            *status = on_top(&mut sock, b"", flags);
        }
    }
    sock_create_connector_on_top_ex(sock, hostport)
}

unsafe fn x_set_host_port(net_info: *mut SConnNetInfo, info: *const SSERV_Info) -> bool {
    let n = &mut *net_info;
    let mut vhost = serv_host_of_info(info);
    let len = (*info).vhost as usize;

    if !vhost.is_null() {
        let tag = STR!(kHttpHostTag.to_bytes(), core::slice::from_raw_parts(vhost.cast::<u8>(), len));
        if !conn_net_info_override_user_header(net_info, cstring(&tag).as_ptr()) {
            return false; /*failure*/
        }
        if n.http_proxy_host[0] == 0 || n.http_proxy_port == 0 {
            vhost = null();
        }
    }
    if !vhost.is_null() {
        x_set(n.host.as_mut_ptr(), core::slice::from_raw_parts(vhost.cast::<u8>(), len));
    } else if (*info).host == u32::MAX {
        let ipv6 = !ncbi_is_ipv4(&(*info).addr);
        let mut addr = [0 as c_char; 80];
        if ncbi_addr_to_string(addr.as_mut_ptr(), addr.len(), &(*info).addr).is_null() {
            n.host[0] = 0;
            return false; /*failure*/
        }
        let addr = cs(addr.as_ptr());
        x_set(n.host.as_mut_ptr(), &if ipv6 { STR!("[", addr, "]") } else { addr.to_vec() });
    } else if (*info).host != 0 {
        sock_ntoa((*info).host, n.host.as_mut_ptr(), n.host.len());
    } else {
        n.host[0] = 0;
    }

    n.port = (*info).port;
    true /*success*/
}

/* Although all additional HTTP tags that comprise the dispatching have their default values, which in most cases are fine with us, we will
 * use these tags explicitly to distinguish the calls originated within the service connector from other calls (e.g. by Web browsers), and
 * let the dispatcher decide whether to use more expensive dispatching (involving loopback connections) in the latter case.
 */

/// NB: This callback is only for services called via direct HTTP
unsafe fn s_adjust(net_info: *mut SConnNetInfo, data: *mut c_void, n: u32) -> i32 {
    let uuu = &mut *data.cast::<SServiceConnector>();
    let iter = uuu.iter;

    if n == u32::MAX {
        return -1; /*no new URL*/
    }
    if n == 0
    /*redirect*/
    {
        return uuu.extra.adjust.expect("only called for redirects with this")(net_info, uuu.extra.data, 0);
    }

    uuu.warned = true;
    if uuu.retry >= (*uuu.net_info).max_try {
        return 0; /*failure - too many errors*/
    }
    uuu.retry += 1;
    let info = s_get_next_info(uuu, true /*http*/);
    if info.is_null() {
        return 0; /*failure - not adjusted*/
    }

    let iter_header = serv_print(iter, null() /*net_info*/, false);
    let svcname = (*iter).name.clone();
    let args = conn_net_info_get_args(uuu.net_info);
    let (req_method, path, cgi_args, header);
    match (*info).type_ {
        fSERV_Ncbid => {
            req_method = eReqMethod_Post;
            path = NCBID_WEBPATH.as_ptr();
            cgi_args = SERV_NCBID_ARGS(&(*info).u.ncbid).cast_const();
            header = "Connection-Mode: STATELESS\r\n"; /*default*/
        }
        fSERV_Http | fSERV_HttpGet | fSERV_HttpPost => {
            req_method = x_req_method_of((*info).type_);
            path = SERV_HTTP_PATH(&(*info).u.http).cast_const();
            cgi_args = SERV_HTTP_ARGS(&(*info).u.http).cast_const();
            header = "Client-Mode: STATELESS_ONLY\r\n"; /*default*/
        }
        fSERV_Firewall | fSERV_Standalone => {
            req_method = eReqMethod_Any;
            path = (&raw const (*uuu.net_info).path).cast();
            cgi_args = null();
            header = "Client-Mode: STATELESS_ONLY\r\n"; /*default*/
        }
        _ => return 0,
    }
    let Some(user_header) = s_adjust_net_params(&svcname, net_info, req_method, path, cgi_args, args, header, info, &iter_header) else {
        return 0; /*false - not adjusted*/
    };

    if let Some(user_header) = uuu.user_header.take() {
        conn_net_info_delete_user_header(net_info, user_header.as_ptr());
    }
    if !user_header.is_empty() {
        let user_header = uuu.user_header.insert(cstring(&user_header));
        if !conn_net_info_override_user_header(net_info, user_header.as_ptr()) {
            return 0; /*failure - not adjusted*/
        }
    }

    if (*info).type_ != fSERV_Ncbid && (*info).type_ & fSERV_Http == 0 {
        conn_net_info_delete_user_header(net_info, kHttpHostTag.as_ptr());
        (*net_info).host = (*uuu.net_info).host;
        (*net_info).port = (*uuu.net_info).port;
    } else if !x_set_host_port(net_info, info) {
        return 0; /*failure - not adjusted*/
    }

    match uuu.extra.adjust {
        Some(adjust) if adjust(net_info, uuu.extra.data, uuu.retry as u32) == 0 => 0, /*failure - not adjusted*/
        _ => 1,                                                                       /*success - adjusted*/
    }
}

fn x_req_method_of(type_: ESERV_Type) -> TReqMethod {
    match type_ {
        fSERV_HttpGet => eReqMethod_Get,
        fSERV_HttpPost => eReqMethod_Post,
        _ => eReqMethod_Any,
    }
}

unsafe fn x_set_default_referer(net_info: *mut SConnNetInfo, iter: SERV_ITER) {
    let mapper = cs(serv_mapper_name(iter));
    let n = &mut *net_info;

    let referer;
    if mapper.eq_ignore_ascii_case(b"DISPD") {
        /* the swap is to make sure URL prints correctly */
        let scheme = n.scheme;
        let req_method = n.req_method;
        n.scheme = eURL_Https;
        n.req_method = eReqMethod_Get;
        referer = conn_net_info_url(net_info);
        n.scheme = scheme;
        n.req_method = req_method;
    } else {
        let str = mapper.to_ascii_lowercase();
        let path = cs(n.path.as_ptr());
        let args = path.iter().position(|&c| c == b'?').map_or(&b""[..], |p| &path[p..]);

        if n.client_host[0] == 0 && sock_gethostbyaddr(0, n.client_host.as_mut_ptr(), n.client_host.len()).is_null() {
            sock_gethostname(n.client_host.as_mut_ptr(), n.client_host.len());
        }
        let args = if args.len() > 1 { args.to_vec() } else { STR!("?service=", (*iter).name.to_bytes()) };
        referer = STR!(str, "://", cs(n.client_host.as_ptr()), "/", str, args);
    }
    n.http_referer = x_strndup(referer.as_ptr().cast(), referer.len());
}

unsafe fn x_destroy_connector(c: CONNECTOR) {
    if let Some(destroy) = (*c).destroy {
        destroy(c);
    }
}

unsafe fn s_open(uuu: &mut SServiceConnector, timeout: *const STimeout, info: *const SSERV_Info, net_info: *mut SConnNetInfo, status: &mut EIO_Status) -> CONNECTOR {
    let mut but_last = false;
    let iter = uuu.iter;
    let svcname = (*iter).name.clone();
    let user_header;
    let n = &mut *net_info;
    let (type_, mode) = if info.is_null() { (0, 0) } else { ((*info).type_, (*info).mode) };

    *status = eIO_Success;
    conn_net_info_delete_user_header(net_info, kHttpHostTag.as_ptr());
    if n.http_referer.is_null() {
        x_set_default_referer(net_info, iter);
    }
    let firewall = n.firewall != eFWMode_Legacy;
    if (!firewall && type_ != fSERV_Firewall) || (!info.is_null() && (type_ & fSERV_Http != 0 || (type_ == fSERV_Ncbid && n.stateless))) {
        /* Not a firewall/relay connection here:
        We know the connection point, so let's try to use it! */
        if (type_ != fSERV_Standalone || !n.stateless) && !x_set_host_port(net_info, info) {
            return null_mut();
        }

        match type_ {
            fSERV_Ncbid => {
                /* Connection directly to NCBID, add NCBID-specific tags */
                n.scheme = if mode & fSERV_Secure != 0 { eURL_Https } else { eURL_Http };
                let header = if n.stateless {
                    /* Connection request with data */
                    "Connection-Mode: STATELESS\r\n" /*default*/
                } else {
                    /* We will be waiting for conn-info back */
                    "Connection-Mode: STATEFUL\r\n"
                };
                user_header = s_adjust_net_params(
                    &svcname, net_info, eReqMethod_Any /* replaced with GET if aux HTTP */, NCBID_WEBPATH.as_ptr(),
                    SERV_NCBID_ARGS(&(*info).u.ncbid), null(), header, info, b"",
                );
            }
            fSERV_Http | fSERV_HttpGet | fSERV_HttpPost => {
                /* Connection directly to a CGI */
                n.scheme = if mode & fSERV_Secure != 0 { eURL_Https } else { eURL_Http };
                n.stateless = true;
                user_header = s_adjust_net_params(
                    &svcname, net_info, x_req_method_of(type_), SERV_HTTP_PATH(&(*info).u.http), SERV_HTTP_ARGS(&(*info).u.http), null(),
                    "Client-Mode: STATELESS_ONLY\r\n", /*default*/
                    info, b"",
                );
            }
            fSERV_Standalone => {
                if !n.stateless {
                    n.scheme = eURL_Unspec;
                    let descr = x_host_port(net_info);
                    let c = s_socket_connector_builder(net_info, &descr, status, b"", if mode & fSERV_Secure != 0 { fSOCK_Secure } else { 0 });
                    uuu.descr = Some(descr);
                    return c;
                }
                /* Otherwise, it will be a pass-thru connection via dispatcher */
                if n.scheme == eURL_Unspec {
                    n.scheme = eURL_Https;
                }
                user_header = s_adjust_net_params(
                    &svcname, net_info, eReqMethod_Any, null(), null(), null(), "Client-Mode: STATELESS_ONLY\r\n", /*default*/
                    info, b"",
                );
                but_last = true;
            }
            _ => user_header = None,
        }
    } else {
        /* Firewall/relay connection via dispatcher */
        if n.scheme == eURL_Unspec {
            n.scheme = eURL_Https;
        }
        let mut req_method = eReqMethod_Any; /* may downgrade to GET w/aux HTTP */
        if !info.is_null() {
            let type_ = if type_ == fSERV_Firewall { (*info).u.firewall.type_ } else { type_ };
            if fSERV_Http & type_ != 0 {
                req_method = x_req_method_of(type_);
                n.stateless = true;
            }
            but_last = true;
        }

        /* Firewall/relay connection thru dispatcher, special tags */
        let header = if n.stateless {
            "Client-Mode: STATELESS_ONLY\r\n" /*default*/
        } else {
            "Client-Mode: STATEFUL_CAPABLE\r\n"
        };
        user_header = s_adjust_net_params(&svcname, net_info, req_method, null(), null(), null(), header, info, b"");
    }
    let Some(user_header) = user_header else {
        return null_mut();
    };

    let user_header = cstring(&STR!(serv_print(iter, net_info, but_last), user_header));

    if let Some(user_header) = uuu.user_header.take() {
        /* delete previously set user header first */
        conn_net_info_delete_user_header(net_info, user_header.as_ptr());
    }
    /* then set a new one */
    let user_header = uuu.user_header.insert(user_header);
    if !conn_net_info_override_user_header(net_info, user_header.as_ptr()) {
        return null_mut();
    }

    let agent = STR!("User-Agent: NCBIServiceConnector/", NCBI_DISP_VERSION, " (CXX Toolkit)");
    conn_net_info_extend_user_header(net_info, cstring(&agent).as_ptr());

    if !n.stateless && (firewall || type_ == fSERV_Firewall || type_ == fSERV_Ncbid) {
        /* Auxiliary HTTP connector first */
        let mut conn: CONN = null_mut();

        /* Clear connection info */
        uuu.host = 0;
        uuu.port = 0;
        uuu.ticket = 0;
        uuu.secure = false;
        n.req_method = eReqMethod_Get;
        let user_data: *mut SServiceConnector = uuu;
        let c = http_create_connector_ex(net_info, fHTTP_Flushable | fHTTP_NoAutoRetry, Some(s_parse_header_no_ucb), user_data.cast(), None, None);
        /* Wait for connection info back from dispatcher */
        let uuu = &mut *user_data;
        if !c.is_null() && {
            *status = conn_create(c, &mut conn);
            *status == eIO_Success
        } {
            conn_set_timeout(conn, eIO_Open, timeout);
            conn_set_timeout(conn, eIO_ReadWrite, timeout);
            conn_set_timeout(conn, eIO_Close, timeout);
            /* Send all the HTTP data... */
            *status = conn_flush(conn);
            /* ...then trigger the header callback */
            let aux_status = conn_close(conn);
            if aux_status != eIO_Success && aux_status != eIO_Closed && *status < aux_status {
                *status = aux_status;
            }
        } else {
            let (what, error) = if c.is_null() { ("connector", String::new()) } else { ("connection", format!(": {}", io_status_str(*status))) };
            CORE_LOG_X!(Connect_Service, 4, eLOG_Error, "[", uuu.name.to_bytes(), "]  Unable to create auxiliary HTTP ", what, error);
            if !c.is_null() {
                x_destroy_connector(c);
            }
        }
        if uuu.host == u32::MAX {
            n.stateless = true;
            /* Fallback to try to use stateless mode instead */
            return s_open(uuu, timeout, info, net_info, status);
        }
        if uuu.host == 0 || uuu.port == 0 {
            /* no connection info found */
            conn_net_info_set_args(net_info, null());
            return null_mut();
        }
        if n.firewall == eFWMode_Fallback && !serv_is_firewall_port(uuu.port) {
            CORE_LOG_X!(
                Connect_Service, 9, eLOG_Warning, "[", uuu.name.to_bytes(), "]  Firewall port :", uuu.port.to_string(),
                " is not in the fallback set"
            );
        }
        conn_net_info_delete_user_header(net_info, uuu.user_header.as_ref().map_or(null(), |h| h.as_ptr()));
        n.scheme = eURL_Unspec;
        sock_ntoa(uuu.host, n.host.as_mut_ptr(), n.host.len());
        n.port = uuu.port;
        let descr = x_host_port(net_info);
        let ticket = uuu.ticket.to_ne_bytes();
        let data = if uuu.ticket != 0 { &ticket[..] } else { b"" };
        let c = s_socket_connector_builder(net_info, &descr, status, data, if uuu.secure { fSOCK_Secure } else { 0 });
        uuu.descr = Some(descr);
        return c;
    }
    if mode & fSERV_Secure != 0 {
        n.scheme = eURL_Https;
    } else if n.scheme == eURL_Unspec {
        n.scheme = eURL_Http;
    }
    if let Some(adjust) = uuu.extra.adjust
        && adjust(net_info, uuu.extra.data, u32::MAX) == 0
    {
        return null_mut(); /*failure*/
    }
    let redirect = if uuu.extra.adjust.is_some() { fHTTP_AdjustOnRedirect } else { 0 };
    let flags = uuu.extra.flags & (fHTTP_Flushable | fHTTP_NoAutoRetry | redirect) | fHTTP_AutoReconnect;
    let user_data: *mut SServiceConnector = uuu;
    http_create_connector_ex(net_info, flags, Some(s_parse_header_ucb), user_data.cast(), Some(s_adjust), None)
}

fn s_cleanup(uuu: &mut SServiceConnector) {
    uuu.type_ = None;
    uuu.descr = None;
    uuu.user_header = None;
}

unsafe fn s_close(connector: CONNECTOR, timeout: *const STimeout, cleanup: bool) -> EIO_Status {
    let uuu: *mut SServiceConnector = (*connector).handle.cast();
    let mut status = eIO_Success;

    if cleanup {
        if let Some(close) = (*uuu).meta.close {
            status = close((*uuu).meta.c_close, timeout);
        }
        if let Some(reset) = (*uuu).extra.reset {
            reset((*uuu).extra.data);
        }
        s_close_dispatcher(&mut *uuu);
        s_cleanup(&mut *uuu);
    }

    if !(*uuu).meta.list.is_null() {
        let meta = (*connector).meta;
        metaconn_remove(meta, (*uuu).meta.list);
        (*uuu).meta.list = null_mut();
        s_reset(meta, connector);
    }

    status
}

unsafe fn s_vt_get_type(connector: CONNECTOR) -> *const c_char {
    let uuu = handle(connector);
    uuu.type_.as_ref().unwrap_or(&uuu.name).as_ptr()
}

unsafe fn s_vt_descr(connector: CONNECTOR) -> *mut c_char {
    match &handle(connector).descr {
        Some(descr) if !descr.is_empty() => libc::strdup(descr.as_ptr()),
        _ => null_mut(),
    }
}

unsafe fn s_vt_open(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    let uuu: *mut SServiceConnector = (*connector).handle.cast();
    let meta = (*connector).meta;
    let mut status = eIO_Closed;

    (*uuu).warned = false;
    (*uuu).retry = 0;
    while (*uuu).retry < (*(*uuu).net_info).max_try {
        if (*uuu).iter.is_null() && !s_open_dispatcher(&mut *uuu) {
            break;
        }
        let firewall = (*(*uuu).net_info).firewall != eFWMode_Legacy;

        let info = s_get_next_info(&mut *uuu, false /*any*/);
        if info.is_null() && (!firewall || strcmp(serv_mapper_name((*uuu).iter), c"LOCAL".as_ptr()) == 0) {
            break;
        }
        (*uuu).type_ = None;
        (*uuu).descr = None;
        let net_info = conn_net_info_clone((*uuu).net_info);

        let c = s_open(&mut *uuu, timeout, info, net_info, &mut status);
        let url = conn_net_info_url(net_info);
        let stateless = (*net_info).stateless;

        conn_net_info_destroy(net_info);

        if c.is_null() {
            if status == eIO_Success {
                status = eIO_Unknown;
            }
            (*uuu).descr.get_or_insert_with(|| cstring(&url));
            (*uuu).retry += 1;
            continue;
        }
        /* Setup the new connector on a temporary meta-connector... */
        (*uuu).meta = SMetaConnector::default();
        let meta_status = metaconn_insert(&raw mut (*uuu).meta, c);
        if meta_status != eIO_Success {
            x_destroy_connector(c);
            status = meta_status;
            (*uuu).descr.get_or_insert_with(|| cstring(&url));
            (*uuu).retry += 1;
            continue;
        }
        /* ...then link it in using the current connection's meta */
        (*c).next = (*meta).list;
        (*meta).list = c;

        let sub = &(*uuu).meta;
        if sub.descr.is_none() {
            (*uuu).descr.get_or_insert_with(|| cstring(&url));
        } else if (*uuu).descr.is_none() {
            CONN_SET_METHOD!(meta, descr, c_descr, sub.descr, sub.c_descr);
        }
        CONN_SET_METHOD!(meta, wait, c_wait, sub.wait, sub.c_wait);
        CONN_SET_METHOD!(meta, write, c_write, sub.write, sub.c_write);
        CONN_SET_METHOD!(meta, flush, c_flush, sub.flush, sub.c_flush);
        CONN_SET_METHOD!(meta, read, c_read, sub.read, sub.c_read);
        CONN_SET_METHOD!(meta, status, c_status, sub.status, sub.c_status);

        let type_ = match sub.get_type {
            Some(get_type) => get_type(sub.c_get_type),
            None => null(),
        };
        if !type_.is_null() {
            (*uuu).type_ = Some(cstring(&STR!((*uuu).name.to_bytes(), "/", cs(type_))));
        }

        if status == eIO_Success {
            let Some(open) = (*uuu).meta.open else {
                s_close(connector, timeout, false /*retain*/);
                status = eIO_NotSupported;
                (*uuu).retry += 1;
                continue;
            };

            status = open((*uuu).meta.c_open, timeout);
            if status == eIO_Success {
                break;
            }
        }
        if !stateless && (firewall || (*info).type_ == fSERV_Firewall) && !type_.is_null() && strcmp(type_, g_kNcbiSockNameAbbr.as_ptr()) == 0 {
            CORE_LOG_X!(
                Connect_Service, 6, eLOG_Error, "[", (*uuu).name.to_bytes(), "]  ", if firewall { "Firewall" } else { "Stateful relay" },
                " connection failure (", io_status_str(status), ") usually indicates possible firewall configuration problem(s); please consult <",
                CONN_FWD_LINK, ">"
            );
        }

        s_close(connector, timeout, false /*retain*/);
        (*uuu).retry += 1;
    }
    if status != eIO_Success && !(*uuu).warned && (*uuu).retry > 1 && (*uuu).retry >= (*(*uuu).net_info).max_try {
        CORE_LOG_X!(
            Connect_Service, 10, eLOG_Error, "[", (*uuu).name.to_bytes(), "]  Too many failed attempts (", (*uuu).retry.to_string(), "), giving up"
        );
    }
    (*uuu).status = status;
    status
}

unsafe fn s_vt_status(connector: CONNECTOR, _unused: EIO_Event) -> EIO_Status {
    handle(connector).status
}

unsafe fn s_vt_close(connector: CONNECTOR, timeout: *const STimeout) -> EIO_Status {
    s_close(connector, timeout, true /*cleanup*/)
}

unsafe fn s_setup(connector: CONNECTOR) {
    let meta = (*connector).meta;
    /* initialize virtual table */
    CONN_SET_METHOD!(meta, get_type, c_get_type, Some(s_vt_get_type), connector);
    CONN_SET_METHOD!(meta, open, c_open, Some(s_vt_open), connector);
    CONN_SET_METHOD!(meta, close, c_close, Some(s_vt_close), connector);
    conn_set_default_timeout(meta, (*handle(connector).net_info).timeout);
    /* reset everything else */
    s_reset(meta, connector);
}

unsafe fn s_destroy(connector: CONNECTOR) {
    let mut uuu = Box::from_raw((*connector).handle.cast::<SServiceConnector>());
    if let Some(cleanup) = uuu.extra.cleanup {
        cleanup(uuu.extra.data);
    }
    s_close_dispatcher(&mut uuu);
    conn_net_info_destroy(uuu.net_info);
    libc::free(connector.cast());
}

/***********************************************************************
 *  EXTERNAL -- the connector's "constructor"
 ***********************************************************************/

/// Create a CONNECTOR for the specified service "name", with accepted server "types", connection parameters "net_info" (defaults are used
/// if NULL), and callbacks "extra".
pub unsafe fn service_create_connector_ex(name: *const c_char, types: TSERV_Type, net_info: *const SConnNetInfo, extra: Option<&SSERVICE_Extra>) -> CONNECTOR {
    let x_net_info = if net_info.is_null() {
        let x_name = serv_service_name(name);
        if x_name.is_null() {
            return null_mut();
        }
        let x_net_info = conn_net_info_create_internal(x_name);
        libc::free(x_name.cast());
        x_net_info
    } else {
        conn_net_info_clone(net_info)
    };
    if x_net_info.is_null() {
        return null_mut();
    }

    /* initialize connector structures */
    let xxx = Box::into_raw(Box::new(SServiceConnector {
        meta: SMetaConnector::default(),
        type_: None,
        descr: None,
        net_info: x_net_info,
        user_header: None,
        iter: null_mut(),
        extra: SSERVICE_Extra::default(),
        status: eIO_Success,
        types: types as TSERV_TypeOnly,
        retry: 0,
        ticket: 0,
        host: 0,
        port: 0,
        reset: false,
        warned: false,
        secure: false,
        name: CStr::from_ptr(name).to_owned(),
    }));
    let ccc = x_new_connector(s_setup, s_destroy, xxx.cast());

    /* now get ready for first probe dispatching */
    let x = &mut *x_net_info;
    if types & fSERV_Stateless != 0 {
        x.stateless = true;
    }
    if types & fSERV_Firewall != 0 && x.firewall == eFWMode_Legacy {
        x.firewall = eFWMode_Adaptive;
    }
    if x.max_try < 1 || extra.is_some_and(|e| e.flags & fHTTP_NoAutoRetry != 0) {
        x.max_try = 1;
    }
    if types & fSERV_DelayOpen == 0 && !s_open_dispatcher(&mut *xxx) {
        s_destroy(ccc);
        return null_mut();
    }

    /* finally, store all callback extras */
    if let Some(extra) = extra {
        (*xxx).extra = extra.clone();
    }

    /* done */
    ccc
}

