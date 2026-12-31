//! connect/ncbi_service_connector: Implement CONNECTOR for a named service
//!
//! Left out: printouts for debugging (`CONN_DEBUG_PRINTOUT`), what is only there for the mapper LINKERD, see `ncbi_service`, and the
//! callbacks `adjust` and `cleanup` of `SSERVICE_Extra`, which BLAST never sets.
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
use crate::{CORE_LOG_X, STR};
use std::sync::{Arc, Mutex, MutexGuard};

pub type FSERVICE_Reset = Box<dyn FnMut() + Send>;
/// NB: can use \[current\] `*iter` as passed
pub type FSERVICE_GetNextInfo = Box<dyn FnMut(&mut SSERV_IterTag) -> Option<Arc<SSERV_Info>> + Send>;

/// Extra parameters that affect dispatching
#[derive(Default)]
pub struct SSERVICE_Extra {
    /// called at close/restart
    pub reset: Option<FSERVICE_Reset>,
    /// for HTTP-based connections
    pub parse_header: Option<FHTTP_ParseHeader<'static>>,
    /// to use instead of SERV_
    pub get_next_info: Option<FSERVICE_GetNextInfo>,
    /// fHTTP_{Flushable\[|NoAutoRetry\]}
    pub flags: THTTP_Flags,
}

/// What the callbacks need that this connector gives to its HTTP connector
struct SServiceData {
    /// R/O connection parameters
    net_info: SConnNetInfo,
    /// User header currently set
    user_header: Option<string>,

    /// Dispatcher information (when open)
    iter: Option<SERV_ITER>,

    /// Extra params as passed to ctor
    extra: SSERVICE_Extra,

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
    name: string,
}

struct SServiceConnector {
    /// Lower level connector (when open)
    sub: Option<CONNECTOR<'static>>,
    /// Verbal connector type
    type_: Option<string>,
    /// Verbal connector description
    descr: Option<string>,
    /// Status of last I/O
    status: EIO_Status,
    /// The original name again, and the timeout of net_info
    name: string,
    timeout: Option<STimeout>,

    /// Must not be locked when calling "sub", which can call back
    data: Arc<Mutex<SServiceData>>,
}

fn lock(data: &Mutex<SServiceData>) -> MutexGuard<'_, SServiceData> {
    data.lock().unwrap_or_else(|e| e.into_inner())
}

const CONN_FWD_LINK: &str = "https://www.ncbi.nlm.nih.gov/IEB/ToolBox/NETWORK/dispatcher.html#Firewalling";

const kHttpHostTag: &str = "Host: ";

/***********************************************************************
 *  INTERNAL
 ***********************************************************************/

fn s_open_dispatcher(uuu: &mut SServiceData) -> bool {
    uuu.iter = serv_open(&uuu.name, uuu.types as TSERV_Type, SERV_LOCALHOST, Some(&uuu.net_info));
    if uuu.iter.is_none() {
        CORE_LOG_X!(Connect_Service, 5, eLOG_Error, "[", uuu.name, "]  Service not found");
        return false;
    }
    uuu.reset = true;
    true
}

/// `sscanf(s, "%x%n")`
fn x_scan_hex(s: &[u8]) -> Option<(u32, usize)> {
    let mut start = s.len() - skip_spaces(s).len();
    if at(s, start) == b'0' && matches!(at(s, start + 1), b'x' | b'X') && at(s, start + 2).is_ascii_hexdigit() {
        start += 2;
    }
    let digits = s[start..].iter().take_while(|c| c.is_ascii_hexdigit()).count();
    if digits == 0 {
        return None;
    }
    let value = u64::from_str_radix(core::str::from_utf8(&s[start..start + digits]).ok()?, 16).unwrap_or(u64::MAX);
    Some((value as u32, start + digits))
}

/// Reads the connection info. Returns false if it can't be used
fn x_parse_connection_info(uuu: &mut SServiceData, header: &[u8]) -> bool {
    const kStateless: &[u8] = b"TRY_STATELESS";
    let text = skip_spaces(&header[HTTP_CONNECTION_INFO.len()..]);
    if starts_with_nocase(text, kStateless) && (text.len() == kStateless.len() || isspace(text[kStateless.len()])) {
        /* Special keyword for switching into stateless mode */
        uuu.host = u32::MAX;
        return true;
    }

    let mut octets = [0u8; 4];
    let mut n = 0;
    for (i, octet) in octets.iter_mut().enumerate() {
        if i != 0 {
            if at(text, n) != b'.' {
                return false; /*failed - unreadable connection info*/
            }
            n += 1;
        }
        let Some((value, len)) = strtoul(&text[n..]) else {
            return false;
        };
        *octet = value as u8;
        n += len;
    }
    let Some((port, len)) = strtoul(&text[n..]) else {
        return false;
    };
    uuu.port = port as u16;
    let mut m = n + len;
    let Some((tkt, len)) = x_scan_hex(&text[m..]) else {
        return false;
    };
    m += len;
    let dollar = at(text, m) == b'$';
    if !dollar && m < text.len() && !isspace(text[m]) {
        return false;
    }
    let ipaddr = std::net::Ipv4Addr::from(octets).to_string().into_bytes();
    if ipaddr.len() < n || text[..n] != ipaddr[..n] {
        return false; /*failed - bad host:port in connection info*/
    }
    uuu.host = sock_gethostbyname(&ipaddr);
    if uuu.host == 0 || uuu.port == 0 {
        return false;
    }
    uuu.ticket = sock_host_to_net_long(tkt);
    if dollar {
        uuu.secure = true;
    }
    true
}

fn s_parse_header(uuu: &mut SServiceData, header: &[u8], server_error: i32, user_callback_enabled: bool) -> EHTTP_HeaderParse {
    let mut header_parse;

    if let Some(iter) = &mut uuu.iter {
        serv_update(iter, header, server_error);
    }
    if user_callback_enabled && let Some(parse_header) = &mut uuu.extra.parse_header {
        header_parse = parse_header(header, server_error);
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
    let mut header = header;
    while !header.is_empty() {
        if starts_with_nocase(header, HTTP_CONNECTION_INFO.as_bytes())
            && (user_callback_enabled || uuu.host != 0 /*failed - unexpected / duplicate connection info*/ || !x_parse_connection_info(uuu, header))
        {
            failed = true;
            break;
        }
        header = find(header, b'\n').map_or(b"", |eol| &header[eol + 1..]);
    }

    if failed {
        uuu.host = 0;
    } else if header_parse == eHTTP_HeaderError {
        header_parse = eHTTP_HeaderSuccess;
    }
    header_parse
}

fn s_is_content_type_defined(net_info: &SConnNetInfo) -> bool {
    const kContentType: &[u8] = b"content-type:";
    net_info.http_user_header.split(|&c| c == b'\n').any(|s| starts_with_nocase(s, kContentType) && isspace(at(s, kContentType.len())))
}

/// Returns the header to add; `None` if this failed
#[allow(clippy::too_many_arguments)]
fn s_adjust_net_params(
    svcname: &[u8], net_info: &mut SConnNetInfo, req_method: TReqMethod, cgi_path: Option<&[u8]>, cgi_args: &[u8], args: Option<&[u8]>,
    static_header: &str, info: Option<&SSERV_Info>, extend_header: &[u8],
) -> Option<string> {
    let (mime_t, mime_s, mime_e) =
        info.map_or((eMIME_T_Undefined, eMIME_Undefined, eENCOD_None), |info| (info.mime_t, info.mime_s, info.mime_e));
    let mut retval = None;

    net_info.req_method = req_method;

    if let Some(cgi_path) = cgi_path {
        conn_net_info_set_path(net_info, cgi_path);
    }
    if args.is_some() {
        conn_net_info_set_args(net_info, args);
    }

    if conn_net_info_pre_override_arg(net_info, cgi_args, None) {
        let c_t = if s_is_content_type_defined(net_info) { None } else { mime_compose_content_type_ex(mime_t, mime_s, mime_e) };
        retval = Some(STR!(static_header, extend_header, c_t.unwrap_or_default()));
    }

    if !conn_net_info_setup_standard_args(net_info, svcname) {
        retval = None;
    }
    retval
}

fn s_get_next_info(uuu: &mut SServiceData, http: bool) -> Option<Arc<SSERV_Info>> {
    let iter = uuu.iter.as_mut()?;
    loop {
        let info = match &mut uuu.extra.get_next_info {
            Some(get_next_info) => get_next_info(iter),
            None => serv_get_next_info(iter),
        };
        if let Some(info) = info {
            /* Skip any 'stateful_capable' or unconnectable entries here, which might have been left behind by either
             *   a/ a failed stateful dispatching that fallen back to stateless HTTP mode, or
             *   b/ a too relaxed server type selection.
             */
            if http && (info.mode & fSERV_Stateful != 0 || info.type_ == fSERV_Dns) {
                continue;
            }
            uuu.reset = false;
            return Some(info);
        }
        if uuu.reset {
            break;
        }
        if let Some(reset) = &mut uuu.extra.reset {
            reset();
        }
        serv_reset(iter);
        uuu.reset = true;
    }
    None
}

fn x_host_port(net_info: &SConnNetInfo) -> string {
    STR!(net_info.host, ":", net_info.port.to_string())
}

/// Until r294766, this code used to send a ticket along with building the tunnel, but for buggy proxies, which ignore HTTP body as
/// connection data (and thus violate the standard), that shortcut could not be utilized; so the longer multi-step sequence was introduced
/// below, instead.
fn s_socket_connector_builder(i: &SConnNetInfo, hostport: string, status: &mut EIO_Status, data: &[u8], mut flags: TSOCK_Flags) -> CONNECTOR<'static> {
    let mut proxy = false;
    let mut sock: Option<SOCK> = None;
    let mut on_top = |sock: &mut Option<SOCK>, data: &[u8], flags| {
        if let Some(mut old) = sock.take() {
            (*status, *sock) = sock_create_on_top_internal(&mut old, &SSOCK_Init { data, host: Some(&i.host) }, flags);
            sock_close(old);
        }
        *status
    };

    flags |= fSOCK_LogDefault;
    let mut tempf = flags;
    if !data.is_empty() {
        tempf &= !fSOCK_Secure;
    }
    let mut x_status = eIO_Success;
    if !i.http_proxy_host.is_empty() && i.http_proxy_port != 0 && i.http_proxy_mask != fProxy_Http {
        /* NB: ideally, should have pushed data:size here if proxy not buggy */
        (x_status, sock) = http_create_tunnel(Some(i), fHTTP_NoAutoRetry);
        if x_status == eIO_Success && (!data.is_empty() || flags & !(fSOCK_LogOn | fSOCK_LogDefault) != 0) {
            /* push initial data through the proxy, as-is (i.e. clear-text) */
            x_status = on_top(&mut sock, data, tempf);
            if x_status == eIO_Success && tempf != flags {
                x_status = on_top(&mut sock, b"", flags);
            }
        }
        proxy = true;
    }
    if sock.is_none() && (!proxy || i.http_proxy_leak) {
        (x_status, sock) = sock_create_internal(&i.host, i.port, i.timeout, &SSOCK_Init { data, host: Some(&i.host) }, tempf);
        if x_status == eIO_Success && tempf != flags {
            x_status = on_top(&mut sock, b"", flags);
        }
    }
    *status = x_status;
    sock_create_connector_on_top_ex(sock, hostport)
}

fn x_set_host_port(n: &mut SConnNetInfo, info: &SSERV_Info) {
    let mut vhost = &info.vhost[..];
    if !vhost.is_empty() {
        conn_net_info_override_user_header(n, STR!(kHttpHostTag, vhost));
        if n.http_proxy_host.is_empty() || n.http_proxy_port == 0 {
            vhost = b"";
        }
    }
    n.host = if !vhost.is_empty() {
        vhost.to_vec()
    } else if info.host == u32::MAX {
        let addr = ncbi_addr_to_string(&info.addr);
        if ncbi_is_ipv4(&info.addr) { addr.into_bytes() } else { STR!("[", addr, "]") }
    } else if info.host != 0 {
        sock_ntoa(info.host).into_bytes()
    } else {
        string::new()
    };

    n.port = info.port;
}

/* Although all additional HTTP tags that comprise the dispatching have their default values, which in most cases are fine with us, we will
 * use these tags explicitly to distinguish the calls originated within the service connector from other calls (e.g. by Web browsers), and
 * let the dispatcher decide whether to use more expensive dispatching (involving loopback connections) in the latter case.
 */

/// NB: This callback is only for services called via direct HTTP
fn s_adjust(uuu: &mut SServiceData, net_info: &mut SConnNetInfo, n: u32) -> i32 {
    if n == u32::MAX {
        return -1; /*no new URL*/
    }

    uuu.warned = true;
    if uuu.retry >= uuu.net_info.max_try {
        return 0; /*failure - too many errors*/
    }
    uuu.retry += 1;
    let Some(info) = s_get_next_info(uuu, true /*http*/) else {
        return 0; /*failure - not adjusted*/
    };
    let Some(iter) = &mut uuu.iter else {
        return 0;
    };

    let iter_header = serv_print(Some(iter), None /*net_info*/, false);
    let args = conn_net_info_get_args(&uuu.net_info);
    let webpath = NCBID_WEBPATH.as_bytes();
    let (req_method, path, cgi_args, header) = match &info.u {
        USERV_Info::ncbid { args } => (eReqMethod_Post, webpath, &args[..], "Connection-Mode: STATELESS\r\n" /*default*/),
        USERV_Info::http { path, args } => (x_req_method_of(info.type_), &path[..], &args[..], "Client-Mode: STATELESS_ONLY\r\n" /*default*/),
        USERV_Info::firewall { .. } | USERV_Info::standalone => {
            (eReqMethod_Any, &uuu.net_info.path[..], &b""[..], "Client-Mode: STATELESS_ONLY\r\n" /*default*/)
        }
        USERV_Info::dns { .. } => return 0,
    };
    let Some(user_header) =
        s_adjust_net_params(&iter.name, net_info, req_method, Some(path), cgi_args, Some(args), header, Some(&info), &iter_header)
    else {
        return 0; /*false - not adjusted*/
    };

    if let Some(user_header) = uuu.user_header.take() {
        conn_net_info_delete_user_header(net_info, user_header);
    }
    if !user_header.is_empty() {
        conn_net_info_override_user_header(net_info, &user_header);
        uuu.user_header = Some(user_header);
    }

    if info.type_ != fSERV_Ncbid && info.type_ & fSERV_Http == 0 {
        conn_net_info_delete_user_header(net_info, kHttpHostTag);
        net_info.host = uuu.net_info.host.clone();
        net_info.port = uuu.net_info.port;
    } else {
        x_set_host_port(net_info, &info);
    }
    1 /*success - adjusted*/
}

fn x_req_method_of(type_: ESERV_Type) -> TReqMethod {
    match type_ {
        fSERV_HttpGet => eReqMethod_Get,
        fSERV_HttpPost => eReqMethod_Post,
        _ => eReqMethod_Any,
    }
}

fn x_set_default_referer(n: &mut SConnNetInfo, iter: &SSERV_IterTag) {
    let mapper = serv_mapper_name(iter);

    n.http_referer = if mapper == "DISPD" {
        /* the swap is to make sure URL prints correctly */
        let scheme = n.scheme;
        let req_method = n.req_method;
        n.scheme = eURL_Https;
        n.req_method = eReqMethod_Get;
        let referer = conn_net_info_url(n);
        n.scheme = scheme;
        n.req_method = req_method;
        referer
    } else {
        let str = mapper.to_ascii_lowercase();
        if n.client_host.is_empty() {
            n.client_host = x_client_host();
        }
        let args = &n.path[cspan(&n.path, b"?")..];
        let args = if args.len() > 1 { args.to_vec() } else { STR!("?service=", iter.name) };
        STR!(str, "://", n.client_host, "/", str, args)
    };
}

fn s_open(
    data: &Arc<Mutex<SServiceData>>, descr: &mut Option<string>, timeout: Option<STimeout>, info: Option<&SSERV_Info>, n: &mut SConnNetInfo,
    status: &mut EIO_Status,
) -> Option<CONNECTOR<'static>> {
    let mut guard = lock(data);
    let uuu = &mut *guard;
    let iter = uuu.iter.as_mut()?;
    let mut but_last = false;
    let user_header;
    let (type_, mode) = info.map_or((0, 0), |info| (info.type_, info.mode));

    *status = eIO_Success;
    conn_net_info_delete_user_header(n, kHttpHostTag);
    if n.http_referer.is_empty() {
        x_set_default_referer(n, iter);
    }
    let firewall = n.firewall != eFWMode_Legacy;
    let direct = info.filter(|_| (!firewall && type_ != fSERV_Firewall) || type_ & fSERV_Http != 0 || (type_ == fSERV_Ncbid && n.stateless));
    if let Some(info) = direct {
        /* Not a firewall/relay connection here:
        We know the connection point, so let's try to use it! */
        if type_ != fSERV_Standalone || !n.stateless {
            x_set_host_port(n, info);
        }

        match &info.u {
            USERV_Info::ncbid { args } => {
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
                    &iter.name, n, eReqMethod_Any /* replaced with GET if aux HTTP */, Some(NCBID_WEBPATH.as_bytes()), args, None, header,
                    Some(info), b"",
                );
            }
            USERV_Info::http { path, args } => {
                /* Connection directly to a CGI */
                n.scheme = if mode & fSERV_Secure != 0 { eURL_Https } else { eURL_Http };
                n.stateless = true;
                user_header = s_adjust_net_params(
                    &iter.name, n, x_req_method_of(type_), Some(path), args, None, "Client-Mode: STATELESS_ONLY\r\n", /*default*/
                    Some(info), b"",
                );
            }
            USERV_Info::standalone => {
                if !n.stateless {
                    n.scheme = eURL_Unspec;
                    drop(guard);
                    let hostport = x_host_port(n);
                    *descr = Some(hostport.clone());
                    return Some(s_socket_connector_builder(n, hostport, status, b"", if mode & fSERV_Secure != 0 { fSOCK_Secure } else { 0 }));
                }
                /* Otherwise, it will be a pass-thru connection via dispatcher */
                if n.scheme == eURL_Unspec {
                    n.scheme = eURL_Https;
                }
                user_header = s_adjust_net_params(
                    &iter.name, n, eReqMethod_Any, None, b"", None, "Client-Mode: STATELESS_ONLY\r\n", /*default*/
                    Some(info), b"",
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
        if let Some(info) = info {
            let type_ = if let USERV_Info::firewall { type_ } = info.u { type_ } else { type_ };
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
        user_header = s_adjust_net_params(&iter.name, n, req_method, None, b"", None, header, info, b"");
    }
    let user_header = STR!(serv_print(Some(iter), Some(n), but_last), user_header?);

    if let Some(user_header) = uuu.user_header.take() {
        /* delete previously set user header first */
        conn_net_info_delete_user_header(n, user_header);
    }
    /* then set a new one */
    conn_net_info_override_user_header(n, &user_header);
    uuu.user_header = Some(user_header);

    conn_net_info_extend_user_header(n, STR!("User-Agent: NCBIServiceConnector/", NCBI_DISP_VERSION, " (CXX Toolkit)"));

    if !n.stateless && (firewall || type_ == fSERV_Firewall || type_ == fSERV_Ncbid) {
        /* Auxiliary HTTP connector first */

        /* Clear connection info */
        uuu.host = 0;
        uuu.port = 0;
        uuu.ticket = 0;
        uuu.secure = false;
        n.req_method = eReqMethod_Get;
        drop(guard);
        let parse_header: FHTTP_ParseHeader =
            Box::new(|header, server_error| s_parse_header(&mut lock(data), header, server_error, false /*disable user CB*/));
        /* Wait for connection info back from dispatcher */
        if let Some(c) = http_create_connector_ex(Some(n), fHTTP_Flushable | fHTTP_NoAutoRetry, Some(parse_header), None) {
            let mut conn = conn_create(c);
            conn_set_timeout(&mut conn, eIO_Open, timeout);
            conn_set_timeout(&mut conn, eIO_ReadWrite, timeout);
            conn_set_timeout(&mut conn, eIO_Close, timeout);
            /* Send all the HTTP data... */
            *status = conn_flush(&mut conn);
            /* ...then trigger the header callback */
            let aux_status = conn_close(conn);
            if aux_status != eIO_Success && aux_status != eIO_Closed && *status < aux_status {
                *status = aux_status;
            }
        } else {
            CORE_LOG_X!(Connect_Service, 4, eLOG_Error, "[", lock(data).name, "]  Unable to create auxiliary HTTP connector");
        }
        let mut guard = lock(data);
        let uuu = &mut *guard;
        if uuu.host == u32::MAX {
            n.stateless = true;
            /* Fallback to try to use stateless mode instead */
            drop(guard);
            return s_open(data, descr, timeout, info, n, status);
        }
        if uuu.host == 0 || uuu.port == 0 {
            /* no connection info found */
            conn_net_info_set_args(n, None);
            return None;
        }
        if n.firewall == eFWMode_Fallback && !serv_is_firewall_port(uuu.port) {
            CORE_LOG_X!(
                Connect_Service, 9, eLOG_Warning, "[", uuu.name, "]  Firewall port :", uuu.port.to_string(), " is not in the fallback set"
            );
        }
        conn_net_info_delete_user_header(n, uuu.user_header.as_deref().unwrap_or_default());
        n.scheme = eURL_Unspec;
        n.host = sock_ntoa(uuu.host).into_bytes();
        n.port = uuu.port;
        let hostport = x_host_port(n);
        *descr = Some(hostport.clone());
        let ticket = uuu.ticket.to_ne_bytes();
        let data = if uuu.ticket != 0 { &ticket[..] } else { b"" };
        let flags = if uuu.secure { fSOCK_Secure } else { 0 };
        drop(guard);
        return Some(s_socket_connector_builder(n, hostport, status, data, flags));
    }
    if mode & fSERV_Secure != 0 {
        n.scheme = eURL_Https;
    } else if n.scheme == eURL_Unspec {
        n.scheme = eURL_Http;
    }
    let flags = uuu.extra.flags & (fHTTP_Flushable | fHTTP_NoAutoRetry) | fHTTP_AutoReconnect;
    let (data1, data2) = (data.clone(), data.clone());
    let parse_header: FHTTP_ParseHeader =
        Box::new(move |header, server_error| s_parse_header(&mut lock(&data1), header, server_error, true /*enable user CB*/));
    let adjust: FHTTP_Adjust = Box::new(move |net_info, count| s_adjust(&mut lock(&data2), net_info, count));
    http_create_connector_ex(Some(n), flags, Some(parse_header), Some(adjust))
}

/***********************************************************************
 *  INTERNAL -- connector methods
 ***********************************************************************/

impl CConnector for SServiceConnector {
    fn get_type(&self) -> string {
        self.type_.as_ref().unwrap_or(&self.name).clone()
    }

    fn descr(&self) -> Option<string> {
        match (&self.descr, &self.sub) {
            (None, Some(sub)) => sub.descr(),
            (descr, _) => descr.clone().filter(|descr| !descr.is_empty()),
        }
    }

    fn open(&mut self, timeout: Option<STimeout>) -> EIO_Status {
        let mut status = eIO_Closed;
        let data = self.data.clone();
        let max_try = lock(&data).net_info.max_try;

        {
            let mut uuu = lock(&data);
            uuu.warned = false;
            uuu.retry = 0;
        }
        while lock(&data).retry < max_try {
            let mut uuu = lock(&data);
            if uuu.iter.is_none() && !s_open_dispatcher(&mut uuu) {
                break;
            }
            let firewall = uuu.net_info.firewall != eFWMode_Legacy;

            let info = s_get_next_info(&mut uuu, false /*any*/);
            if info.is_none() && (!firewall || uuu.iter.as_ref().is_some_and(|iter| serv_mapper_name(iter) == "LOCAL")) {
                break;
            }
            self.type_ = None;
            self.descr = None;
            let mut net_info = uuu.net_info.clone();
            drop(uuu);

            let c = s_open(&data, &mut self.descr, timeout, info.as_deref(), &mut net_info, &mut status);
            let Some(c) = c else {
                if status == eIO_Success {
                    status = eIO_Unknown;
                }
                self.descr.get_or_insert_with(|| conn_net_info_url(&net_info));
                lock(&data).retry += 1;
                continue;
            };
            let type_ = c.get_type();
            self.type_ = Some(STR!(self.name, "/", type_));
            let c = self.sub.insert(c);

            if status == eIO_Success {
                status = c.open(timeout);
                if status == eIO_Success {
                    break;
                }
            }
            if !net_info.stateless
                && (firewall || info.is_some_and(|info| info.type_ == fSERV_Firewall))
                && type_ == g_kNcbiSockNameAbbr.as_bytes()
            {
                CORE_LOG_X!(
                    Connect_Service, 6, eLOG_Error, "[", self.name, "]  ", if firewall { "Firewall" } else { "Stateful relay" },
                    " connection failure (", io_status_str(status), ") usually indicates possible firewall configuration problem(s); please consult <",
                    CONN_FWD_LINK, ">"
                );
            }

            self.sub = None;
            lock(&data).retry += 1;
        }
        let uuu = lock(&data);
        if status != eIO_Success && !uuu.warned && uuu.retry > 1 && uuu.retry >= max_try {
            CORE_LOG_X!(Connect_Service, 10, eLOG_Error, "[", uuu.name, "]  Too many failed attempts (", uuu.retry.to_string(), "), giving up");
        }
        self.status = status;
        status
    }

    fn wait(&mut self, event: EIO_Event, timeout: Option<STimeout>) -> EIO_Status {
        self.sub.as_mut().map_or(eIO_NotSupported, |sub| sub.wait(event, timeout))
    }

    fn write(&mut self, buf: &[u8], n_written: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        self.sub.as_mut().map_or(eIO_NotSupported, |sub| sub.write(buf, n_written, timeout))
    }

    fn flush(&mut self, timeout: Option<STimeout>) -> Option<EIO_Status> {
        self.sub.as_mut()?.flush(timeout)
    }

    fn read(&mut self, buf: &mut [u8], n_read: &mut usize, timeout: Option<STimeout>) -> EIO_Status {
        self.sub.as_mut().map_or(eIO_NotSupported, |sub| sub.read(buf, n_read, timeout))
    }

    fn status(&self, direction: EIO_Event) -> EIO_Status {
        self.sub.as_ref().map_or(self.status, |sub| sub.status(direction))
    }

    fn close(&mut self, timeout: Option<STimeout>) -> EIO_Status {
        let status = self.sub.as_mut().map_or(eIO_Success, |sub| sub.close(timeout));
        let mut uuu = lock(&self.data);
        if let Some(reset) = &mut uuu.extra.reset {
            reset();
        }
        uuu.iter = None;
        uuu.user_header = None;
        drop(uuu);
        self.type_ = None;
        self.descr = None;
        self.sub = None;
        status
    }

    fn default_timeout(&self) -> Option<STimeout> {
        self.timeout
    }
}

/***********************************************************************
 *  EXTERNAL -- the connector's "constructor"
 ***********************************************************************/

/// Create a CONNECTOR for the specified service "name", with accepted server "types", connection parameters "net_info" (defaults are used
/// if there are none), and callbacks "extra".
pub fn service_create_connector_ex(name: &[u8], types: TSERV_Type, net_info: Option<&SConnNetInfo>, extra: SSERVICE_Extra) -> Option<CONNECTOR<'static>> {
    let mut x = match net_info {
        Some(net_info) => net_info.clone(),
        None => conn_net_info_create_internal(&serv_service_name(name)?)?,
    };

    /* now get ready for first probe dispatching */
    if types & fSERV_Stateless != 0 {
        x.stateless = true;
    }
    if types & fSERV_Firewall != 0 && x.firewall == eFWMode_Legacy {
        x.firewall = eFWMode_Adaptive;
    }
    if x.max_try < 1 || extra.flags & fHTTP_NoAutoRetry != 0 {
        x.max_try = 1;
    }
    let timeout = x.timeout;

    /* initialize connector structures */
    let mut data = SServiceData {
        net_info: x,
        user_header: None,
        iter: None,
        extra,
        types: types as TSERV_TypeOnly,
        retry: 0,
        ticket: 0,
        host: 0,
        port: 0,
        reset: false,
        warned: false,
        secure: false,
        name: name.to_vec(),
    };
    if types & fSERV_DelayOpen == 0 && !s_open_dispatcher(&mut data) {
        return None;
    }

    /* done */
    Some(Box::new(SServiceConnector {
        sub: None,
        type_: None,
        descr: None,
        status: eIO_Success,
        name: name.to_vec(),
        timeout,
        data: Arc::new(Mutex::new(data)),
    }))
}
