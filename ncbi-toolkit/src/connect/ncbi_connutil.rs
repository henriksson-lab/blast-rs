//! connect/ncbi_connutil: Auxiliary API, mostly CONN-, URL-, and MIME-related (see in "ncbi_connutil.h" for more details).
//!
//! Left out: what BLAST never calls (`URL_Connect()`, `ConnNetInfo_AddPath()`, `ConnNetInfo_DeleteAllArgs()` of an own list, decoding of
//! URLs), and the printout of connections for debugging (`CONN_DEBUG_PRINTOUT`, `ConnNetInfo_Log()`).
use super::ncbi_ansi_ext::*;
use super::ncbi_buffer::*;
use super::ncbi_connection::g_NcbiDefConnTimeout;
use super::ncbi_core::*;
use super::ncbi_priv::*;
use super::ncbi_service::serv_service_name;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use super::ncbi_util::*;
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

pub const CONN_PORT_HTTP: u16 = 80;
pub const CONN_PORT_HTTPS: u16 = 443;
pub const CONN_USER_LEN: usize = 63;
pub const CONN_PASS_LEN: usize = 63;
pub const CONN_HOST_LEN: usize = 255;
pub const CONN_PATH_LEN: usize = 4095;

/// Request method
pub type TReqMethod = u32;
pub const eReqMethod_Any: TReqMethod = 0;
pub const eReqMethod_Get: TReqMethod = 1;
pub const eReqMethod_Post: TReqMethod = 2;
pub const eReqMethod_Head: TReqMethod = 3;
pub const eReqMethod_Connect: TReqMethod = 4;
/// OR'd with the above for HTTP/1.1
pub const eReqMethod_v1: TReqMethod = 8;
pub const eReqMethod_Put: TReqMethod = 16;
pub const eReqMethod_Patch: TReqMethod = 17;
pub const eReqMethod_Trace: TReqMethod = 18;
pub const eReqMethod_Delete: TReqMethod = 19;
pub const eReqMethod_Options: TReqMethod = 20;

pub type EURLScheme = u32;
pub const eURL_Unspec: EURLScheme = 0;
pub const eURL_Https: EURLScheme = 1;
pub const eURL_File: EURLScheme = 2;
pub const eURL_Http: EURLScheme = 3;
pub const eURL_Ftp: EURLScheme = 4;

/// Firewall mode
pub type EFWMode = u32;
/// Relayed connection to a high port (4444..4544)
pub const eFWMode_Legacy: EFWMode = 0;
/// Regular firewall ports first, then fallback
pub const eFWMode_Adaptive: EFWMode = 1;
/// Regular firewall ports only, no fallback
pub const eFWMode_Firewall: EFWMode = 2;
/// Fallback ports only (w/o trying any regular)
pub const eFWMode_Fallback: EFWMode = 3;

pub type EProxyType = u32;
/// $http_proxy and $https_proxy not loaded
pub const fProxy_None: EProxyType = 0;
/// $http_proxy  loaded
pub const fProxy_Http: EProxyType = 1;
/// $https_proxy loaded
pub const fProxy_Https: EProxyType = 2;

/// Network connection related configurable info struct. ATTENTION: Do NOT fill out this structure (SConnNetInfo) "from scratch"!
///
/// The original has buffers of a fixed size for most strings; what doesn't fit into them is an error here too.
#[derive(Clone)]
pub struct SConnNetInfo {
    /// client hostname (empty=default)
    pub client_host: string,
    /// method in HTTP request
    pub req_method: TReqMethod,
    /// only pre-defined types (limited)
    pub scheme: EURLScheme,
    /// mark service request as external
    pub external: bool,
    /// to use firewall (relay otherwise)
    pub firewall: EFWMode,
    /// to connect in HTTP-like fashion only
    pub stateless: bool,
    /// to disable local load-balancing
    pub lb_disable: bool,
    /// HTTP/1.v (0 for "HTTP/1.0")
    pub http_version: bool,
    /// push authorization tags
    pub http_push_auth: bool,
    /// TRUE when okay to try w/o proxy
    pub http_proxy_leak: bool,
    /// TRUE to bypass using $http_proxy
    pub http_proxy_skip: bool,
    /// bitwise-OR of the above types
    pub http_proxy_mask: EProxyType,
    /// username (if req'd by URL)
    pub user: string,
    /// password (if req'd by URL)
    pub pass: string,
    /// host name to connect to
    pub host: string,
    /// port to connect, host byte order
    pub port: u16,
    /// path (incl. args and frag)
    pub path: string,
    /// HTTP proxy server
    pub http_proxy_host: string,
    /// port # of HTTP proxy server
    pub http_proxy_port: u16,
    /// http proxy username
    pub http_proxy_user: string,
    /// http proxy password
    pub http_proxy_pass: string,
    /// max. # of attempts to connect (>= 1)
    pub max_try: u16,
    /// I/O timeout (infinite if none)
    pub timeout: Option<STimeout>,
    /// user header to add to HTTP request
    pub http_user_header: string,
    /// default referrer (when not spec'd)
    pub http_referer: string,
    /// service which this info created for
    pub svc: string,
}

pub const DEF_CONN_REG_SECTION: &str = "CONN";
const DEF_CONN_HOST: &str = "www.ncbi.nlm.nih.gov";
const DEF_CONN_PATH: &str = "/Service/dispd.cgi";
const DEF_CONN_MAX_TRY: u16 = 3;

pub const REG_CONN_LOCAL_ENABLE: &str = "LOCAL_ENABLE";
pub const REG_CONN_LBSMD_DISABLE: &str = "LBSMD_DISABLE";
pub const REG_CONN_LBDNS_ENABLE: &str = "LBDNS_ENABLE";
pub const REG_CONN_LINKERD_ENABLE: &str = "LINKERD_ENABLE";
pub const REG_CONN_NAMERD_ENABLE: &str = "NAMERD_ENABLE";
pub const REG_CONN_DISPD_DISABLE: &str = "DISPD_DISABLE";
pub const REG_CONN_SERVICE_NAME: &str = "CONN_SERVICE_NAME";
pub const REG_CONN_LOCAL_SERVICES: &str = "CONN_LOCAL_SERVICES";
pub const REG_CONN_LOCAL_SERVER: &str = "CONN_LOCAL_SERVER";

static s_FWPorts: [AtomicU64; 1024 / 8] = [const { AtomicU64::new(0) }; 1024 / 8];

/****************************************************************************
 * ConnNetInfo API
 */

/// Joins the header lines in "dst" and "src"
fn x_strcat_crlf(dst: &mut string, src: &[u8], pre: bool) {
    let mut old = &dst[..];
    if let Some(x) = old.strip_suffix(b"\n") {
        old = x.strip_suffix(b"\r").unwrap_or(x);
    }
    let src = trim_spaces(src);
    if !old.is_empty() || !src.is_empty() {
        let mut result = string::new();
        for part in if pre { [src, old] } else { [old, src] } {
            if !part.is_empty() {
                result.extend(part);
                result.extend(b"\r\n");
            }
        }
        *dst = result;
    }
}

/// Copies a string to a "value" for less than "size" characters; returns false if it had to be cut
fn x_strncpy0_(dst: &mut string, src: &[u8], dst_size: usize) -> bool {
    let len = src.len().min(dst_size - 1);
    *dst = src[..len].to_vec();
    len == src.len()
}

/// Replace any non-alpha / non-digit with '_'
fn x_mkenv(str: &mut [u8]) -> bool {
    let mut made = false;
    for c in str {
        if !c.is_ascii_alphanumeric() && *c != b'_' {
            made = true;
            *c = b'_';
        }
    }
    made
}

/// `x_GetValue()`: returns false if there was an error, which includes a value that doesn't fit; the value is empty if there is none.
///
/// The "generic" parameter:
/// \[in\] if there is no "svc": ignored; else a boolean "service_only" (if set then no fallback to generic search in the "CONN_param"
/// environment, or the "\[CONN\]param" registry entry, gets performed);
/// \[out\] false if the search ended up with a service-specific value returned (always so if the \[in\] value was set); true if the
/// search ended up looking at the "CONN_param" enviroment or the "\[CONN\]param" registry entry (always so if there is no "svc").
///
/// "nocase": "param" may not be in capitals.
fn x_get_value(svc: &[u8], param: &[u8], value: &mut string, value_size: usize, def_value: &[u8], generic: &mut bool, nocase: bool) -> bool {
    const BUF_SIZE: usize = 128;
    let mut param = param.to_vec();
    if nocase {
        param.make_ascii_uppercase();
    }
    let parlen = param.len() + 1;
    let prefix = b"CONN_";
    let has_prefix = param.starts_with(prefix);
    let s = STR!(if has_prefix { &b""[..] } else { prefix }, param); /* with the prefix */
    if !svc.is_empty() {
        /* Service-specific inquiry */
        let mut len = svc.len() + 1 + parlen;
        let end = if !has_prefix {
            len += prefix.len();
            *generic
        } else {
            true
        };
        if len > BUF_SIZE {
            return false;
        }

        /* First, search the environment for 'service_CONN_param' */
        let mut tmp = svc.to_vec();
        x_mkenv(&mut tmp);
        *generic = false;
        let upper = tmp.to_ascii_uppercase();
        let mut val = x_getenv(&STR!(upper, "_", s));
        if val.is_none() && upper != tmp {
            val = x_getenv(&STR!(tmp, "_", s));
        }
        if let Some(val) = val {
            return x_strncpy0_(value, &val, value_size);
        }

        /* Next, search for 'CONN_param' in '[service]' registry section */
        let rv = g_core_registry_get(svc, &s, value, value_size, if end { def_value } else { b"" });
        if !value.is_empty() || end {
            return rv;
        }
        *generic = true;
    } else {
        *generic = true;
        /* Common case. Form 'CONN_param' */
        if parlen + if has_prefix { 0 } else { prefix.len() } > BUF_SIZE {
            return false;
        }
    }

    /* Environment search for 'CONN_param' */
    if let Some(val) = x_getenv(&s) {
        return x_strncpy0_(value, &val, value_size);
    }

    /* Last resort: Search for 'param' in default registry section [CONN] */
    g_core_registry_get(DEF_CONN_REG_SECTION.as_bytes(), &s[prefix.len()..], value, value_size, def_value)
}

/// `getenv()`
pub(super) fn x_getenv(name: &[u8]) -> Option<string> {
    use std::os::unix::ffi::{OsStrExt, OsStringExt};
    std::env::var_os(std::ffi::OsStr::from_bytes(name)).map(|value| value.into_vec())
}

/// Trim leading and trailing spaces first, then drop enveloping quotes, if any. Do not trim any spaces within the quotes, though.
fn x_trim(str: &mut string) {
    /* surrounding whitespace first */
    let mut s = trim_spaces(str);
    /* then strip enveloping quotes, if any */
    if let [first @ (b'"' | b'\''), inner @ .., last] = s
        && first == last
    {
        s = inner;
    }
    if s.len() != str.len() {
        *str = s.to_vec();
    }
}

fn s_get_value(svc: &[u8], param: &[u8], value: &mut string, value_size: usize, def_value: &[u8], generic: &mut bool, nocase: bool) -> bool {
    value.clear();
    let retval = x_get_value(svc, param, value, value_size, def_value, generic, nocase);
    if retval {
        x_trim(value);
    }
    retval
}

/// The value may be cut: it has less than "value_size" characters
pub fn conn_net_info_get_value_internal(service: &[u8], param: &str, value_size: usize) -> string {
    let mut service_only = false;
    let mut value = string::new();
    s_get_value(service, param.as_bytes(), &mut value, value_size, b"", &mut service_only, false);
    value
}

/// Return none on an error (incl. truncation). An empty value is not an error.
pub fn conn_net_info_get_value(service: &[u8], param: &[u8], value_size: usize) -> Option<string> {
    if param.is_empty() || ncbi_has_spaces(param) {
        return None;
    }
    let svc = if x_is_service_name(service) { serv_service_name(service)? } else { string::new() };

    let mut service_only = false;
    let mut value = string::new();
    s_get_value(&svc, param, &mut value, value_size, b"", &mut service_only, true).then_some(value)
}

/// Neither empty nor a mask
fn x_is_service_name(service: &[u8]) -> bool {
    !service.is_empty() && cspan(service, b"?*[") == service.len()
}

/// Evaluate a string to a boolean: "1", "Y[es]", "T[rue]", "on" are true
pub fn conn_net_info_boolean(str: &[u8]) -> bool {
    matches!(&str.to_ascii_lowercase()[..], b"1" | b"y" | b"t" | b"on" | b"yes" | b"true")
}

fn x_parse_scheme(str: &[u8]) -> EURLScheme {
    match &str.to_ascii_lowercase()[..] {
        b"https" => eURL_Https,
        b"http" => eURL_Http,
        b"file" => eURL_File,
        b"ftp" => eURL_Ftp,
        _ => eURL_Unspec,
    }
}

fn x_parse_firewall(str: &[u8], generic: bool) -> EFWMode {
    match &str.to_ascii_lowercase()[..] {
        b"" => return eFWMode_Legacy, /*NB: not actually necessary but faster*/
        b"adaptive" => return eFWMode_Adaptive,
        b"firewall" => return eFWMode_Firewall,
        b"fallback" => return eFWMode_Fallback,
        _ => {}
    }
    let mut ptr = str;
    /* sscanf("%hu%n") */
    while let Some((port, n)) = strtoul(ptr) {
        let port = port as u16;
        if port < 2 {
            break;
        }
        if generic {
            serv_add_firewall_port(port);
        }
        ptr = &ptr[n..];
        ptr = &ptr[span(ptr, b" \t")..];
        if ptr.is_empty() {
            return eFWMode_Fallback;
        }
    }
    if conn_net_info_boolean(str) { eFWMode_Adaptive } else { eFWMode_Legacy }
}

fn x_proxy_str(proxy: EProxyType) -> &'static str {
    match proxy {
        fProxy_Http => "HTTP",
        fProxy_Https => "HTTPS",
        3 => "HTTP(S)",
        _ => "NONE",
    }
}

/// Return -1 if nothing to do; 0 if failed; 1 if succeeded. NB: This call must be service-agnostic as the result gets cached for all.
fn x_setup_http_proxy(info: &mut SConnNetInfo, env: &str, proxy: EProxyType) -> i32 {
    let mut val = x_getenv(env.as_bytes()).unwrap_or_default();
    if val.is_empty() || val == b"''" || val == b"\"\"" {
        return -1; /*noop*/
    }
    if matches!(val[0], b'"' | b'\'') && val.len() > 1 && val.last() == Some(&val[0]) {
        /* strip enveloping quotes, if any:  note that '' and ""  have already been excluded, so the resulting string is always
         * non-empty... */
        val.pop();
        val.remove(0);
    }

    let mut x = conn_net_info_clone_internal(info);
    x.req_method = eReqMethod_Any;
    x.scheme = eURL_Unspec;
    x.user.clear();
    x.pass.clear();
    x.host.clear();
    x.port = 0;
    x.path.clear();
    let mut parsed = conn_net_info_parse_url(&mut x, &val);

    if parsed && (x.host.is_empty() || x.port == 0 || !matches!(&x.path[..], b"" | b"/")) {
        parsed = false;
    }
    if parsed && (x.scheme == eURL_Unspec || x.scheme == eURL_Http) {
        if info.http_proxy_mask == 0 {
            /* first time here, just save */
            info.http_proxy_port = x.port;
            info.http_proxy_host = x.host;
            info.http_proxy_user = x.user;
            info.http_proxy_pass = x.pass;
        } else if info.http_proxy_port != x.port
            || !info.http_proxy_host.eq_ignore_ascii_case(&x.host)
            || info.http_proxy_user != x.user
            || info.http_proxy_pass != x.pass
        {
            CORE_LOG_X!(
                Connect_Util, 14, eLOG_Error, "ConnNetInfo($", env, "): Non-identical proxy setting \"", val, "\" compared to ",
                x_proxy_str(info.http_proxy_mask)
            );
            parsed = false;
        }
        if parsed {
            info.http_proxy_mask |= proxy;
        }
    } else {
        if parsed && (proxy != fProxy_Https || x.scheme != eURL_Https) {
            parsed = false;
        }
        let what = if parsed { "Unable to utilize secure HTTPS proxy" } else { "Unrecognized HTTP proxy specification" };
        CORE_LOG_X!(Connect_Util, if parsed { 15 } else { 10 }, eLOG_Error, "ConnNetInfo($", env, "): ", what, " \"", val, "\"");
        parsed = false;
    }
    parsed as i32
}

struct SProxy {
    /// !=0 when set non-empty
    mask: EProxyType,
    host: string,
    port: u16,
    user: string,
    pass: string,
}

/// -1: not set;  0: error;  1: set okay
fn x_setup_system_http_proxy(info: &mut SConnNetInfo) -> i32 {
    /// None: not yet set; an error; or what is set (incl.none)
    static s_Proxy: Mutex<Option<Result<SProxy, ()>>> = Mutex::new(None);
    if info.http_proxy_skip {
        return -1; /*noop*/
    }

    let mut proxy = s_Proxy.lock().unwrap_or_else(|e| e.into_inner());
    match &*proxy {
        Some(Err(())) => return if !info.http_proxy_leak { 0 /*error*/ } else { -1 /*noop*/ },
        Some(Ok(proxy)) if proxy.mask == 0 => return -1, /*noop*/
        Some(Ok(proxy)) => {
            info.http_proxy_mask = proxy.mask;
            info.http_proxy_port = proxy.port;
            info.http_proxy_host = proxy.host.clone();
            info.http_proxy_user = proxy.user.clone();
            info.http_proxy_pass = proxy.pass.clone();
            return 1; /*okay*/
        }
        None => {}
    }

    let mut rv = x_setup_http_proxy(info, "http_proxy", fProxy_Http);
    if rv != 0 {
        let rvs = x_setup_http_proxy(info, "https_proxy", fProxy_Https);
        if 0 <= rvs {
            rv = rvs;
        }
    }

    *proxy = Some(if rv == 0 {
        Err(())
    } else {
        let i = info.clone();
        Ok(SProxy { mask: if rv > 0 { i.http_proxy_mask } else { 0 }, host: i.http_proxy_host, port: i.http_proxy_port, user: i.http_proxy_user, pass: i.http_proxy_pass })
    });

    if rv != 0 || !info.http_proxy_leak { rv } else { -1 /*noop*/ }
}

/// Note that all PARAMS are all-CAPS here
pub fn conn_net_info_create_internal(service: &[u8]) -> Option<SConnNetInfo> {
    let mut i = SConnNetInfo {
        client_host: string::new(),
        req_method: eReqMethod_Any,
        scheme: eURL_Unspec,
        external: false,
        firewall: eFWMode_Legacy,
        stateless: false,
        lb_disable: false,
        http_version: false,
        http_push_auth: false,
        http_proxy_leak: false,
        http_proxy_skip: false,
        http_proxy_mask: fProxy_None,
        user: string::new(),
        pass: string::new(),
        host: string::new(),
        port: 0,
        path: string::new(),
        http_proxy_host: string::new(),
        http_proxy_port: 0,
        http_proxy_user: string::new(),
        http_proxy_pass: string::new(),
        max_try: DEF_CONN_MAX_TRY,
        timeout: Some(g_NcbiDefConnTimeout),
        http_user_header: string::new(),
        http_referer: string::new(),
        svc: service.to_vec(),
    };
    const STR_SIZE: usize = (CONN_PATH_LEN + 1) / 2;
    let mut generic = false;
    /* none if there was a truncation error */
    let mut REG_VALUE = |name: &str, value_size: usize, def_value: &str| {
        let mut value = string::new();
        generic = false;
        s_get_value(service, name.as_bytes(), &mut value, value_size, def_value.as_bytes(), &mut generic, false).then_some((value, generic))
    };
    let port = |str: &[u8]| match strtol(str) {
        (Some(val @ 1..=0xFFFF), n) if n == str.len() => val as u16,
        _ => 0, /*default*/
    };

    /* request method */
    let (str, _) = REG_VALUE("REQ_METHOD", STR_SIZE, "ANY")?;
    i.req_method = match &str.to_ascii_uppercase()[..] {
        b"" | b"ANY" => eReqMethod_Any,
        b"POST" => eReqMethod_Post,
        b"GET" => eReqMethod_Get,
        _ => return None, /* NB: HEAD, CONNECT, etc not allowed here */
    };

    /* external mode */
    i.external = conn_net_info_boolean(&REG_VALUE("EXTERNAL", STR_SIZE, "")?.0);

    /* firewall mode */
    let (str, x_generic) = REG_VALUE("FIREWALL", STR_SIZE, "")?;
    i.firewall = x_parse_firewall(&str, x_generic);

    /* stateless client */
    i.stateless = conn_net_info_boolean(&REG_VALUE("STATELESS", STR_SIZE, "")?.0);

    /* prohibit use of the local load balancer */
    i.lb_disable = conn_net_info_boolean(&REG_VALUE("LB_DISABLE", STR_SIZE, "")?.0);

    /* HTTP version */
    i.http_version = atoi(&REG_VALUE("HTTP_VERSION", STR_SIZE, "")?.0) == 1;

    /* push HTTP auth tags */
    i.http_push_auth = conn_net_info_boolean(&REG_VALUE("HTTP_PUSH_AUTH", STR_SIZE, "")?.0);

    /* HTTP proxy leakout */
    i.http_proxy_leak = conn_net_info_boolean(&REG_VALUE("HTTP_PROXY_LEAK", STR_SIZE, "")?.0);

    /* HTTP proxy skip */
    i.http_proxy_skip = conn_net_info_boolean(&REG_VALUE("HTTP_PROXY_SKIP", STR_SIZE, "")?.0);

    /* username */
    i.user = REG_VALUE("USER", CONN_USER_LEN + 1, "")?.0;

    /* password */
    i.pass = REG_VALUE("PASS", CONN_PASS_LEN + 1, "")?.0;

    /* hostname */
    i.host = REG_VALUE("HOST", CONN_HOST_LEN + 1, DEF_CONN_HOST)?.0;
    let x_svc = if service.is_empty() { string::new() } else { STR!("(\"", service, "\")") };
    if ncbi_has_spaces(&i.host) {
        CORE_LOG_X!(Connect_Util, 11, eLOG_Error, "[ConnNetInfo_Create", x_svc, "]  Invalid host specification \"", i.host, "\"");
        return None;
    }

    /* port # */
    i.port = port(&REG_VALUE("PORT", STR_SIZE, "")?.0);

    /* path */
    i.path = REG_VALUE("PATH", CONN_PATH_LEN + 1, DEF_CONN_PATH)?.0;

    /* max. # of attempts to establish connection */
    let val = atoi(&REG_VALUE("MAX_TRY", STR_SIZE, "")?.0);
    i.max_try = if val > 0 { val as u16 } else { DEF_CONN_MAX_TRY };

    /* connection timeout */
    let (str, _) = REG_VALUE("TIMEOUT", STR_SIZE, "")?;
    if (3..=8).contains(&str.len()) && starts_with_nocase(b"infinite", &str) {
        i.timeout = None;
    } else if !str.is_empty() {
        let (dbl, end, ok) = ncbi_simple_atof(&str);
        if dbl >= 0.0 && ok && end == str.len() {
            let mut tmo = STimeout { sec: dbl as u32, usec: 0 };
            tmo.usec = ((dbl - tmo.sec as f64) * 1.0e6) as u32;
            if dbl != 0.0 && tmo.is_zero() {
                tmo.usec = 1; /*protect from underflow*/
            }
            i.timeout = Some(tmo);
        }
    }

    /* HTTP user header */
    x_strcat_crlf(&mut i.http_user_header, &REG_VALUE("HTTP_USER_HEADER", STR_SIZE, "")?.0, false);

    /* HTTP referer: x_GetReferer() */
    s_get_value(b"", b"HTTP_REFERER", &mut i.http_referer, STR_SIZE, b"", &mut false, false);

    /* args */
    if !conn_net_info_set_args(&mut i, Some(&REG_VALUE("ARGS", STR_SIZE, "")?.0)) {
        return None;
    }

    /* HTTP proxy from process environment */
    let val = x_setup_system_http_proxy(&mut i);
    if val == 0 {
        return None;
    }
    if val < 0 {
        /* proxy wasn't defined; try loading it from the registry */
        /* HTTP proxy from legacy settings */
        i.http_proxy_host = REG_VALUE("HTTP_PROXY_HOST", CONN_HOST_LEN + 1, "")?.0;
        if ncbi_has_spaces(&i.http_proxy_host) {
            CORE_LOG_X!(
                Connect_Util, 12, if i.http_proxy_leak { eLOG_Warning } else { eLOG_Error }, "[ConnNetInfo_Create", x_svc,
                "]  Invalid HTTP proxy host specification \"", i.http_proxy_host, "\""
            );
            if !i.http_proxy_leak {
                return None;
            }
            i.http_proxy_host.clear();
        }
        if !i.http_proxy_host.is_empty() {
            i.http_proxy_port = port(&REG_VALUE("HTTP_PROXY_PORT", STR_SIZE, "")?.0);
            /* HTTP proxy username */
            i.http_proxy_user = REG_VALUE("HTTP_PROXY_USER", CONN_USER_LEN + 1, "")?.0;
            /* HTTP proxy password */
            i.http_proxy_pass = REG_VALUE("HTTP_PROXY_PASS", CONN_PASS_LEN + 1, "")?.0;
        }
    }
    Some(i)
}

/// This function to fill out the "*net_info" structure using registry entries named (see above) in macros REG_CONN_<NAME>
pub fn conn_net_info_create(service: &[u8]) -> Option<SConnNetInfo> {
    let x_service = if x_is_service_name(service) { serv_service_name(service)? } else { string::new() };
    conn_net_info_create_internal(&x_service)
}

/// Append user header
pub fn conn_net_info_append_user_header(info: &mut SConnNetInfo, user_header: &[u8]) {
    x_strcat_crlf(&mut info.http_user_header, user_header, false);
}

/// Same as ConnNetInfo_AppendUserHeader() but prepends rather than appends the specified "header"
pub fn conn_net_info_prepend_user_header(info: &mut SConnNetInfo, user_header: &[u8]) {
    x_strcat_crlf(&mut info.http_user_header, user_header, true);
}

fn x_tag_value_matches(oldval: &[u8], newval: &[u8]) -> bool {
    let mut oldval = oldval;
    while !oldval.is_empty() {
        oldval = skip_spaces(oldval);
        if oldval.len() < newval.len() {
            break;
        }
        if starts_with_nocase(oldval, newval) && (oldval.len() == newval.len() || isspace(oldval[newval.len()])) {
            return true;
        }
        oldval = &oldval[word_len(oldval)..];
    }
    false
}

#[derive(Clone, Copy, PartialEq)]
enum EUserHeaderOp {
    Delete,
    Extend,
    Override,
    PreOverride,
}

fn s_modify_user_header(info: &mut SConnNetInfo, user_header: &[u8], op: EUserHeaderOp) {
    if user_header.is_empty() || (info.http_user_header.is_empty() && op == EUserHeaderOp::Delete) {
        return;
    }
    let mut hdr = core::mem::take(&mut info.http_user_header);
    let mut newhdr = user_header.to_vec();

    let mut newline = 0;
    while newline < newhdr.len() {
        let mut new = &newhdr[newline..];
        let has_eol = find(new, b'\n');

        /* line (tag) & taglen */
        let mut newlinelen = has_eol.map_or(new.len(), |eol| eol + 1);
        new = &new[..newlinelen];
        /* the end of the line: "\r\n", "\n" or none */
        let x_eol = |line: &[u8]| if line.ends_with(b"\r\n") { 2 } else { line.ends_with(b"\n") as usize };
        let ignore = 'line: {
            let newtaglen = match find(new, b':') {
                Some(eot) => eot,
                None if op != EUserHeaderOp::Delete => break 'line true,
                None => newlinelen - x_eol(new),
            };
            if newtaglen == 0 {
                break 'line true;
            }

            /* tag value */
            let mut newtagval = newtaglen;
            let mut newlen = 0;
            if op != EUserHeaderOp::Delete {
                loop {
                    newtagval += 1;
                    if newtagval >= newlinelen || !isspace(new[newtagval]) {
                        break;
                    }
                }
                if op == EUserHeaderOp::Extend {
                    /* NB: how much _additional_ space would be required */
                    newlen = newlinelen - newtagval;
                    if newlen == 0 {
                        break 'line true;
                    }
                } else if newtagval < newlinelen {
                    newlen = newlinelen;
                }
                if newlen != 0 {
                    newlen -= x_eol(new);
                }
            }

            let mut line = 0;
            while line < hdr.len() {
                let old = &hdr[line..];
                let mut linelen = find(old, b'\n').map_or(old.len(), |eol| eol + 1);
                let old = &old[..linelen];
                let taglen = find(old, b':');
                if taglen != Some(newtaglen) || !old[..newtaglen].eq_ignore_ascii_case(&new[..newtaglen]) {
                    line += linelen;
                    continue;
                }

                let mut len = 0;
                if newlen != 0 {
                    let off = x_eol(old);
                    if op == EUserHeaderOp::Extend {
                        if x_tag_value_matches(&old[newtaglen + 1..linelen - off], &new[newtagval..newtagval + newlen]) {
                            break 'line true;
                        }
                        line += linelen - off;
                        hdr.splice(line..line, [b" ", &new[newtagval..newtagval + newlen]].concat());
                        newlen = 0;
                        break;
                    }
                    len = linelen - off;
                }

                if newlen != 0 {
                    hdr.splice(line..line + len, new[..newlen].iter().copied());
                    if len < newlen {
                        linelen += newlen - len;
                    }
                    /* if the line got shorter, the original goes on after its old length */
                    newlen = 0;
                    line += linelen;
                    continue;
                }

                hdr.drain(line..line + linelen);
            }

            newlen == 0
        };
        if ignore && op != EUserHeaderOp::Delete {
            newhdr.drain(newline..newline + newlinelen);
            newlinelen = 0;
        }
        newline += newlinelen;
    }

    info.http_user_header = hdr;
    match op {
        EUserHeaderOp::Delete => {}
        EUserHeaderOp::PreOverride => conn_net_info_prepend_user_header(info, &newhdr),
        _ => conn_net_info_append_user_header(info, &newhdr),
    }
}

/// Override user header. Tags replaced (case-insensitively), and tags with empty values effectively delete existing tags from the old user
/// header, e.g. "My-Tag:" deletes a first appearance (if any) of "My-Tag: \[<value>\]" from the user header.
pub fn conn_net_info_override_user_header(info: &mut SConnNetInfo, header: impl AsRef<[u8]>) {
    s_modify_user_header(info, header.as_ref(), EUserHeaderOp::Override)
}

/// Same as ConnNetInfo_OverrideUserHeader(), but new tags get added at the front
pub fn conn_net_info_pre_override_user_header(info: &mut SConnNetInfo, header: impl AsRef<[u8]>) {
    s_modify_user_header(info, header.as_ref(), EUserHeaderOp::PreOverride)
}

/// Extend user header. Existing tags matching (case-insensitively) those from "header" are appended with the new value (separated by a
/// space) if the added value is non-empty, otherwise, the tags are left untouched.
pub fn conn_net_info_extend_user_header(info: &mut SConnNetInfo, header: impl AsRef<[u8]>) {
    s_modify_user_header(info, header.as_ref(), EUserHeaderOp::Extend)
}

/// Delete all appearances (if any) of the tags specified in "header"
pub fn conn_net_info_delete_user_header(info: &mut SConnNetInfo, header: impl AsRef<[u8]>) {
    s_modify_user_header(info, header.as_ref(), EUserHeaderOp::Delete)
}

/// A port behind the ':' of an address: all of the string, and it may not start with a 0
fn x_port(str: &[u8]) -> Option<u16> {
    if !isdigit(at(str, 0)) || str[0] == b'0' {
        return None;
    }
    match strtol(str) {
        (Some(port @ 1..=0xFFFF), n) if n == str.len() => Some(port as u16),
        _ => None,
    }
}

/// Parse URL into "*net_info", using (service-specific, if any) defaults.
pub fn conn_net_info_parse_url(info: &mut SConnNetInfo, url: &[u8]) -> bool {
    /* URL elements as passed */
    let (mut user, mut pass, mut host, mut path) = (None, &b""[..], None, &b""[..]);
    /* whether the user (which can be empty) is part of the URL */
    let mut has_user = false;
    let mut scheme;
    let mut port = None; /*unassigned*/

    let mut url = cut0(url);
    if url.is_empty() {
        return true;
    }

    if info.req_method & !eReqMethod_v1 == eReqMethod_Connect {
        let mut len = url.len();
        if let Some(s) = find(url, b':') {
            port = x_port(&url[s + 1..]);
            if port.is_none() {
                return false;
            }
            len = s;
        }
        if len > CONN_HOST_LEN || ncbi_has_spaces(&url[..len]) {
            return false;
        }
        if let Some(port) = port {
            info.port = port;
        }
        if len != 0 {
            info.host = url[..len].to_vec();
        }
        return true;
    }

    /* "scheme://user:pass@host:port" first [any optional] */
    if let Some(s) = url.windows(2).position(|w| w == b"//") {
        /* the authority portion is present */
        if s != 0 {
            if url[s - 1] != b':' {
                return false;
            }
            scheme = x_parse_scheme(&url[..s - 1]);
            if scheme == eURL_Unspec {
                return false;
            }
        } else {
            scheme = info.scheme;
        }
        let authority = &url[s + 2..];
        let len = cspan(authority, b"/?#");
        path = &authority[len..];
        let mut x_host = &authority[..len];
        if ncbi_has_spaces(x_host) {
            return false;
        }

        /* username:password */
        if x_host.is_empty() {
            if scheme == eURL_File {
                user = Some(x_host);
                host = Some(x_host);
            }
        } else {
            let mut x_user = &b""[..];
            if let Some(s) = x_host.iter().rposition(|&c| c == b'@') {
                has_user = true;
                x_user = &x_host[..s];
                x_host = &x_host[s + 1..];
                if x_host.is_empty() {
                    return false;
                }
                if let Some(s) = find(x_user, b':') {
                    pass = &x_user[s + 1..];
                    x_user = &x_user[..s];
                }
            }

            /* port, if any */
            if let Some(s) = find(x_host, b':') {
                port = x_port(&x_host[s + 1..]);
                x_host = &x_host[..s];
                if x_host.is_empty() || port.is_none() {
                    return false;
                }
            } else {
                port = Some(0); /*default*/
            }

            if x_user.len() > CONN_USER_LEN || pass.len() > CONN_PASS_LEN || x_host.len() > CONN_HOST_LEN {
                return false;
            }
            user = Some(x_user);
            host = Some(x_host);
        }
    } else {
        /* the authority portion is not present */
        let mut s = find(url, b':').filter(|&s| s != 0);
        scheme = s.map_or(eURL_Unspec, |s| x_parse_scheme(&url[..s]));
        if scheme != eURL_Unspec {
            url = &url[s.unwrap() + 1..];
            s = None;
        } else {
            scheme = info.scheme;
        }
        path = url;
        /* Check for special case: host:port[/path[...]] (see CXX-11455) */
        if let Some(s) = s {
            let rest = &url[s + 1..];
            let portlen = span(rest, b"0123456789");
            if matches!(at(rest, portlen), 0 | b'/' | b'?' | b'#')
                && let Some(x_port) = x_port(&rest[..portlen])
                && !ncbi_has_spaces(&url[..s])
            {
                user = Some(&b""[..]);
                host = Some(&url[..s]);
                port = Some(x_port);
                path = &rest[portlen..];
            }
        }
    }
    if host.is_some_and(|host| !host.is_empty() && host.eq_ignore_ascii_case(&info.host)) {
        host = None;
    } else if host.is_some_and(|host| host.len() > CONN_HOST_LEN) {
        /* the original has no check for "host:port" */
        return false;
    }

    let http = scheme == eURL_Https || scheme == eURL_Http;
    let pathlen = if http { cspan(path, b"?#") } else { path.len() };
    let mut args = &path[pathlen..];
    path = &path[..pathlen];

    /* what stays of the old path */
    let mut start = 0;
    if (path.is_empty() && args.is_empty()) || at(path, 0) == b'/' {
        /* absolute path */
        if path.is_empty() {
            path = b"/";
        }
    } else {
        /* relative path */
        let len = if http { cspan(&info.path, b"?#") } else { info.path.len() };
        start = if path.is_empty() { len } else { info.path[..len].iter().rposition(|&c| c == b'/').map_or(0, |p| p + 1) };
    }

    /* arguments and fragment */
    let mut old_frag = &b""[..];
    let x_old_frag = find(&info.path, b'#').map_or(&b""[..], |p| &info.path[p..]);
    if !args.is_empty() {
        /*NB: args[0]=='?' or '#'*/
        let frag = if args[0] == b'#' { Some(0) } else { find(args, b'#') };
        if let Some(frag) = frag {
            /* if there is a new fragment, the entire args get overridden */
            if frag + 1 == args.len() {
                args = &args[..frag]; /* although, don't store the empty fragment # */
            }
        } else {
            /* there is no new fragment, but there was the old one: keep it */
            old_frag = x_old_frag;
        }
    } else if http {
        /* keep the old fragment, if any, but drop all args */
        old_frag = x_old_frag;
    }
    let new = STR!(&info.path[..start], path, args, old_frag);
    if new.len() > CONN_PATH_LEN {
        return false;
    }

    info.path = new;
    if let Some(user) = user
        && (has_user || host.is_some())
    {
        info.user = user.to_vec();
        info.pass = pass.to_vec();
    }
    if port.is_some() || scheme == eURL_File {
        info.port = port.unwrap_or(0);
    }
    if let Some(host) = host {
        info.host = host.to_vec();
    }
    info.scheme = scheme;
    true
}

/// How long the part of "str" is that has all of the separators, and which of them it doesn't have
fn x_sep_and_len<'a>(str: &[u8], mut sep: &'a [u8]) -> (&'a [u8], usize) {
    let mut m = 0;
    while !sep.is_empty() {
        let n = cspan(&str[m..], sep);
        if m + n == str.len() {
            return (sep, str.len());
        }
        sep = &sep[find(sep, str[m + n]).unwrap() + 1..];
        m += n + 1;
    }
    (sep, str.len())
}

/// Set path, args and frag as given; what isn't in "path" is kept
pub fn conn_net_info_set_path(info: &mut SConnNetInfo, path: &[u8]) -> bool {
    let (sep, mut plen) = x_sep_and_len(path, b"?#");
    let x_args = if sep.is_empty() { &b""[..] } else { &info.path[cspan(&info.path, sep)..] };

    if find(path, b'#').is_some_and(|frag| frag + 1 == plen) {
        plen -= 1;
    }
    let new = STR!(&path[..plen], x_args);
    if new.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    info.path = new;
    true
}

/// Set args (and frag); all are deleted if there are no "args", only the args if they are empty
pub fn conn_net_info_set_args(info: &mut SConnNetInfo, args: Option<&[u8]>) -> bool {
    let start = cspan(&info.path, b"?#");
    let Some(mut args) = args else {
        info.path.truncate(start);
        return true; /*success: all deleted*/
    };
    let old = &info.path[start..];
    let x_frag = cspan(old, b"#");
    if args.is_empty() {
        info.path.drain(start..start + x_frag);
        return true; /*success: deleted*/
    }

    let mark = if args[0] == b'#' { "" } else { "?" };
    /* preserve frag, if any */
    let mut keep = &old[x_frag..];
    if let Some(frag) = find(args, b'#') {
        keep = b"";
        if frag + 1 == args.len() {
            args = &args[..frag];
        }
    }
    let new = STR!(&info.path[..start], mark, args, keep);
    if new.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    info.path = new;
    true
}

/// Set or delete the fragment
pub fn conn_net_info_set_frag(info: &mut SConnNetInfo, frag: &[u8]) -> bool {
    let frag = frag.strip_prefix(b"#").unwrap_or(frag);
    let x_frag = cspan(&info.path, b"#");
    if !frag.is_empty() && x_frag + 1 + frag.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    info.path.truncate(x_frag);
    if !frag.is_empty() {
        info.path.push(b'#');
        info.path.extend(frag);
    }
    true
}

/// Get args (without the leading '?') along with "#frag"
pub fn conn_net_info_get_args(info: &SConnNetInfo) -> &[u8] {
    let args = &info.path[cspan(&info.path, b"?#")..];
    args.strip_prefix(b"?").unwrap_or(args)
}

/// "arg=val", both only up to a '#'
fn x_arg(arg: &[u8], val: Option<&[u8]>) -> string {
    let mut x_arg = arg[..cspan(arg, b"#")].to_vec();
    if let Some(val) = val
        && !x_arg.is_empty()
    {
        x_arg.push(b'=');
        x_arg.extend(&val[..cspan(val, b"#")]);
    }
    x_arg
}

fn x_prepend_arg(info: &mut SConnNetInfo, arg: &[u8], val: Option<&[u8]>) -> bool {
    let arg = x_arg(arg, val);
    if arg.is_empty() {
        return true;
    }
    let args = cspan(&info.path, b"?#");
    let old = &info.path[args..];
    let (sep, old) = match old.strip_prefix(b"?") {
        Some(old) if !matches!(at(old, 0), 0 | b'#') => ("&", old),
        Some(old) => ("", old),
        None => ("", old),
    };
    let new = STR!(&info.path[..args], "?", arg, sep, old);
    if new.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    info.path = new;
    true
}

/// Add an argument behind the others
pub fn conn_net_info_append_arg(info: &mut SConnNetInfo, arg: &[u8], val: Option<&[u8]>) -> bool {
    let arg = x_arg(arg, val);
    if arg.is_empty() {
        return true;
    }
    let old = &info.path[..];
    let frag = cspan(old, b"#");
    let args = cspan(&old[..frag], b"?");
    let has_args = frag > args + 1;
    let new = if has_args { STR!(&old[..frag], "&", arg, &old[frag..]) } else { STR!(&old[..args], "?", arg, &old[frag..]) };
    if new.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    info.path = new;
    true
}

/// Delete one or all (depending on "arg") arguments with this name: `arg[=...]`
pub fn conn_net_info_delete_arg(info: &mut SConnNetInfo, arg: &[u8]) -> bool {
    let arg = &arg[..cspan(arg, b"=&#")];
    if arg.is_empty() {
        return false;
    }

    let mut deleted = false;
    let path = &mut info.path;
    let x_args = cspan(path, b"?#");
    let mut x_a = x_args;
    while !matches!(at(path, x_a), 0 | b'#') {
        if x_a == x_args || path[x_a] == b'&' {
            x_a += 1;
        }
        let x_arg = &path[x_a..];
        let mut x_alen = cspan(x_arg, b"&#");
        if x_alen < arg.len() || !starts_with_nocase(x_arg, arg) || !matches!(at(x_arg, arg.len()), 0 | b'=' | b'&' | b'#') {
            x_a += x_alen;
            continue;
        }
        if at(x_arg, x_alen) != b'&' {
            x_a -= 1; /* last arg:  remove preceding '?' / '&' */
        } /* else inner arg: eat the following '&'      */
        x_alen += 1;
        path.drain(x_a..x_a + x_alen);
        deleted = true;
    }
    deleted
}

fn x_delete_all_args(info: &mut SConnNetInfo, args: &[u8]) {
    for arg in args[..cspan(args, b"#")].split(|&c| c == b'&') {
        conn_net_info_delete_arg(info, arg);
    }
}

/// Delete the args named in "arg", then put "arg" (with "val") before the others
pub fn conn_net_info_pre_override_arg(info: &mut SConnNetInfo, arg: &[u8], val: Option<&[u8]>) -> bool {
    if arg.is_empty() {
        return true;
    }
    x_delete_all_args(info, arg);
    x_prepend_arg(info, arg, val)
}

fn x_is_sufficient_address(addr: &[u8]) -> bool {
    if addr.contains(&b' ') {
        return false;
    }
    if sock_isip(addr) {
        return true;
    }
    /* two dots, neither next to the other nor at the end */
    let Some(c) = find(addr, b'.').filter(|&c| c + 1 < addr.len()) else {
        return false;
    };
    let rest = &addr[c + 2..];
    find(rest, b'.').is_some_and(|c| c + 1 < rest.len())
}

fn x_client_address(client_host: &[u8], local_host: bool) -> string {
    let mut addr = client_host[..client_host.len().min(79)].to_vec();
    let shortened = util_ncbi_local_host_name(&mut addr);
    /*NB: this usually makes client_host insufficient*/
    let name = if shortened { addr } else { client_host.to_vec() };

    if !shortened && x_is_sufficient_address(client_host) {
        return name;
    }
    let ip = if !client_host.is_empty() && !local_host { sock_gethostbyname(client_host) } else { sock_get_local_host_address(eDefault) };
    if ip == 0 {
        return name; // least we can do
    }
    let mut s = STR!(name, "(", sock_ntoa(ip), ")");
    for c in &mut s {
        if *c == b' ' {
            *c = b'+';
        }
    }
    s
}

/// The name of this computer, for `client_host`
pub(super) fn x_client_host() -> string {
    let mut name = sock_gethostbyaddr(0).unwrap_or_else(|| sock_gethostname().unwrap_or_default());
    name.truncate(CONN_HOST_LEN);
    name
}

/// Setup standard arguments:  service(as passed), address, and platform. Also, set up the "User-Agent:" HTTP header (using
/// CORE_GetAppName()) in the user header of "*net_info".
pub fn conn_net_info_setup_standard_args(info: &mut SConnNetInfo, service: &[u8]) -> bool {
    const kService: &[u8] = b"service";
    const kAddress: &[u8] = b"address";
    const kPlatform: &[u8] = b"platform";

    x_extend_user_agent(info);

    /* Dispatcher CGI args (may sacrifice some if they don't fit altogether) */
    conn_net_info_pre_override_arg(info, kPlatform, Some(&core_get_platform()));
    let local_host = info.client_host.is_empty();
    if local_host {
        info.client_host = x_client_host();
    }
    let s = x_client_address(&info.client_host, local_host);
    if s.is_empty() {
        conn_net_info_delete_arg(info, kAddress);
    } else {
        conn_net_info_pre_override_arg(info, kAddress, Some(&s));
    }
    if service.is_empty() {
        conn_net_info_delete_arg(info, kService);
    } else if !conn_net_info_pre_override_arg(info, kService, Some(service)) {
        conn_net_info_delete_arg(info, kPlatform);
        if !conn_net_info_pre_override_arg(info, kService, Some(service)) {
            conn_net_info_delete_arg(info, kAddress);
            if !conn_net_info_pre_override_arg(info, kService, Some(service)) {
                return false;
            }
        }
    }
    true
}

/// The name of the program for the header
pub(super) fn x_extend_user_agent(info: &mut SConnNetInfo) {
    let s = core_get_app_name();
    if !s.is_empty() {
        conn_net_info_extend_user_header(info, STR!("User-Agent: ", &s[..s.len().min(80)]));
    }
}

/// A copy without the user header and the referer
pub(super) fn conn_net_info_clone_internal(info: &SConnNetInfo) -> SConnNetInfo {
    SConnNetInfo { http_user_header: string::new(), http_referer: string::new(), ..info.clone() }
}

fn x_scheme(scheme: EURLScheme) -> &'static str {
    match scheme {
        eURL_Https => "https",
        eURL_Http => "http",
        eURL_File => "file",
        eURL_Ftp => "ftp",
        _ => "",
    }
}

fn x_req_method(req_method: TReqMethod) -> Option<&'static str> {
    Some(match req_method & !eReqMethod_v1 {
        eReqMethod_Any => "ANY",
        eReqMethod_Get => "GET",
        eReqMethod_Post => "POST",
        eReqMethod_Head => "HEAD",
        eReqMethod_Connect => "CONNECT",
        eReqMethod_Put => "PUT",
        eReqMethod_Patch => "PATCH",
        eReqMethod_Trace => "TRACE",
        eReqMethod_Delete => "DELETE",
        eReqMethod_Options => "OPTIONS",
        _ => return None,
    })
}

/// Reconstruct text URL out of the SConnNetInfo's components (excluding username:password for safety reasons).
pub fn conn_net_info_url(info: &SConnNetInfo) -> string {
    if info.req_method & !eReqMethod_v1 == eReqMethod_Connect {
        return STR!(info.host, ":", info.port.to_string());
    }
    let scheme = x_scheme(info.scheme);
    let port = if info.port != 0 { format!(":{}", info.port) } else { String::new() };
    STR!(scheme, if scheme.is_empty() { "//" } else { "://" }, info.host, port, if at(&info.path, 0) == b'/' { "" } else { "/" }, info.path)
}

/****************************************************************************
 * URL_Connect
 */

fn x_url_connect_error_return(sock: Option<SOCK>, status: EIO_Status) -> (EIO_Status, Option<SOCK>) {
    if let Some(mut sock) = sock {
        sock_abort(&mut sock);
        sock_close(sock);
    }
    (status, None)
}

/// Hit URL "http\[s\]://host\[:port\]/path?args" with the following request
/// (argument substitution is enclosed in angle brackets (not present in the actual request), and all optional parts shown in square brackets):
///
/// {CONNECT|GET|HEAD|POST|...} <path>\[?<args>\] HTTP/1.x\r\n
/// \[Content-Length: <content_length>\r\n\]
/// \[<user_header>\r\n\]
/// \r\n
///
/// On success, return eIO_Success and a socket. If there is a "sock", that connection is re-used. The "args" of a tunnel are the data to
/// send through it.
#[allow(clippy::too_many_arguments)]
pub fn url_connect_ex(
    host: &[u8], port: u16, path: &[u8], args: Option<&[u8]>, req_method: TReqMethod, mut content_length: usize, o_timeout: Option<STimeout>,
    rw_timeout: Option<STimeout>, user_hdr: &[u8], extra_host: Option<&[u8]>, flags: TSOCK_Flags, sock: Option<SOCK>,
) -> (EIO_Status, Option<SOCK>) {
    const NO_LENGTH: usize = usize::MAX;

    let mut x_req_meth = req_method & !eReqMethod_v1;
    let http = if req_method < eReqMethod_v1 { " HTTP/1.0\r\n" } else { " HTTP/1.1\r\n" };
    let x_len = cspan(path, b"?#");
    let path_len = if x_req_meth != eReqMethod_Connect && args.is_none() { x_len } else { path.len() };

    /* sanity checks */
    if host.is_empty() || path_len == 0 || x_len < path_len {
        CORE_LOG_X!(Connect_Util, 2, eLOG_Critical, "[URL_Connect]  Bad argument(s)");
        return x_url_connect_error_return(sock, eIO_InvalidArg);
    }
    /*NB: '?'/'#' && !args*/
    let (x_path, rest) = path.split_at(path_len);
    let args = if rest.is_empty() { args.unwrap_or_default() } else { rest.strip_prefix(b"?").unwrap_or(rest) };

    let user_hdr = trim_spaces(user_hdr);

    let url = |x_args: &[u8]| {
        STR!(
            "[URL_Connect; http", if flags & fSOCK_Secure != 0 { "s" } else { "" }, "://", host,
            if port != 0 { format!(":{port}") } else { String::new() }, if x_path[0] == b'/' { "" } else { "/" }, x_path,
            if x_args.is_empty() { "" } else { "?" }, x_args, "] "
        )
    };

    /* check C-L, select request method and its verbal representation */
    let mut x_c_l = content_length != 0 && content_length != NO_LENGTH;
    if x_req_meth == eReqMethod_Any {
        x_req_meth = if content_length != 0 { eReqMethod_Post } else { eReqMethod_Get };
    } else if x_c_l && (x_req_meth == eReqMethod_Head || x_req_meth == eReqMethod_Get) {
        let method = if x_req_meth == eReqMethod_Get { "GET" } else { "HEAD" };
        CORE_LOG_X!(
            Connect_Util, 3, eLOG_Warning, url(b""), format!(" Content-Length ({content_length}) is ignored with request method {method}")
        );
        content_length = NO_LENGTH;
    }
    if content_length != NO_LENGTH && x_req_meth != eReqMethod_Connect {
        /* RFC7230 3.3.2 */
        x_c_l = content_length != 0 || x_req_meth == eReqMethod_Put || x_req_meth == eReqMethod_Post;
    } else {
        x_c_l = false;
    }

    let Some(str) = x_req_method(x_req_meth) else {
        CORE_LOG_X!(Connect_Util, 4, eLOG_Error, url(b""), format!(" Unsupported request method (#{req_method})"));
        return x_url_connect_error_return(sock, eIO_NotSupported);
    };

    let mut x_port = port;
    let mut x_args = &b""[..];
    if x_req_meth != eReqMethod_Connect {
        if x_port == 0 {
            x_port = if flags & fSOCK_Secure != 0 { CONN_PORT_HTTPS } else { CONN_PORT_HTTP };
        }
        x_args = &args[..cspan(args, b"#")];
    }

    /* compose HTTP header */
    /* METHOD <path>[?<args>] HTTP/1.x\r\n */
    let mut hdr = STR!(str, " ", x_path, if x_args.is_empty() { "" } else { "?" }, x_args, http);
    /* Content-Length: <content_length>\r\n */
    if x_c_l {
        hdr.extend(format!("Content-Length: {content_length}\r\n").as_bytes());
    }
    /* <user_header> */
    hdr.extend(user_hdr);
    /* header separator */
    hdr.extend(if user_hdr.is_empty() { &b"\r\n"[..] } else { b"\r\n\r\n" });
    /* tunneled data */
    if x_req_meth == eReqMethod_Connect && content_length != 0 && content_length != NO_LENGTH {
        hdr.extend(&args[..content_length]);
    }

    let init = SSOCK_Init { data: &hdr, host: extra_host };
    let reuse = sock.is_some();
    let (status, mut sock) = if let Some(mut s) = sock {
        /* re-use existing connection */
        let result = sock_create_on_top_internal(&mut s, &init, flags);
        sock_close(s);
        result
    } else {
        /* connect to HTTPD */
        let mut result = sock_create_internal(host, x_port, o_timeout, &init, flags);
        if let Some(sock) = &mut result.1 {
            sock_disable_os_send_delay(sock, true /*yes,disable*/);
        }
        result
    };

    if let Some(sock) = &mut sock {
        sock_set_timeout(sock, eIO_ReadWrite, rw_timeout);
    } else {
        let timeout = o_timeout.filter(|_| status == eIO_Timeout).map(|t| t.text()).unwrap_or_default();
        let what = if !reuse { "connect" } else { "use connection" };
        CORE_LOG_X!(Connect_Util, 7, eLOG_Error, url(x_args), " Failed to ", what, ": ", io_status_str(status), timeout);
    }
    (status, sock)
}

/****************************************************************************
 * StripToPattern()
 */

/// Discard all input data before (and including) the first occurrence of "pattern", and add the stripped data to "discard".
/// "*n_discarded" will return the number of actually stripped bytes. (`s_StripToPattern()` for a socket)
pub fn sock_strip_to_pattern(sock: &mut SOCK_struct, pattern: &[u8], discard: &mut BUF, n_discarded: &mut usize) -> EIO_Status {
    let retval;
    *n_discarded = 0;

    /* allocate a temporary read buffer */
    let mut buf = vec![0u8; 4096.max(pattern.len() * 2)];
    if pattern.is_empty() {
        /* read/discard until EOF */
        loop {
            let mut n = 0;
            let status = sock_read(sock, &mut buf, &mut n, eIO_ReadPlain);
            if n == 0 {
                return status;
            }
            buf_write(discard, &buf[..n]);
            *n_discarded += n;
            if status != eIO_Success {
                return status;
            }
        }
    }

    /* pattern search case */
    let pattern_size = pattern.len() - 1;
    let mut n_read = 0;
    loop {
        /* read; search for the pattern; store/count the discarded data */
        let mut x_read = 0;
        let status = sock_read(sock, &mut buf[n_read..], &mut x_read, eIO_ReadPlain);
        if x_read == 0 {
            retval = status;
            break;
        }
        let n_stored = n_read + x_read;

        if n_stored > pattern_size {
            /* search for the pattern */
            if let Some(found) = buf[..n_stored].windows(pattern.len()).position(|w| w == pattern) {
                /* pattern found */
                let x_discarded = found + pattern.len();
                buf_write(discard, &buf[n_read..x_discarded]);
                *n_discarded += x_discarded - n_read;
                /* return the unused portion to the stream */
                retval = sock_pushback(sock, &buf[x_discarded..n_stored]);
                break;
            }
        }

        /* pattern still not found */
        *n_discarded += x_read;
        buf_write(discard, &buf[n_read..n_stored]);
        if status != eIO_Success {
            retval = status;
            break;
        }
        if n_stored > pattern_size {
            n_read = pattern_size;
            buf.copy_within(n_stored - n_read..n_stored, 0);
        } else {
            n_read = n_stored;
        }
    }
    retval
}

/****************************************************************************
 * MIME
 */

pub type EMIME_Type = i32;
pub const eMIME_T_Undefined: EMIME_Type = -1;
/// "x-ncbi-data"  (NCBI-specific data)
pub const eMIME_T_NcbiData: EMIME_Type = 0;
pub const eMIME_T_Text: EMIME_Type = 1;
pub const eMIME_T_Application: EMIME_Type = 2;
pub const eMIME_T_Unknown: EMIME_Type = 3;

pub type EMIME_SubType = i32;
pub const eMIME_Undefined: EMIME_SubType = -1;
pub const eMIME_Dispatch: EMIME_SubType = 0;
pub const eMIME_AsnText: EMIME_SubType = 1;
pub const eMIME_AsnBinary: EMIME_SubType = 2;
pub const eMIME_Fasta: EMIME_SubType = 3;
pub const eMIME_WwwForm: EMIME_SubType = 4;
pub const eMIME_Html: EMIME_SubType = 5;
pub const eMIME_Plain: EMIME_SubType = 6;
pub const eMIME_Xml: EMIME_SubType = 7;
pub const eMIME_XmlSoap: EMIME_SubType = 8;
pub const eMIME_OctetStream: EMIME_SubType = 9;
pub const eMIME_Unknown: EMIME_SubType = 10;

pub type EMIME_Encoding = i32;
pub const eENCOD_None: EMIME_Encoding = 0;
pub const eENCOD_Url: EMIME_Encoding = 1;
pub const eENCOD_Unknown: EMIME_Encoding = 2;

pub const CONN_CONTENT_TYPE_LEN: usize = 63;

const kMIME_Type: [&str; eMIME_T_Unknown as usize + 1] = ["x-ncbi-data", "text", "application", "unknown"];

const kMIME_SubType: [&str; eMIME_Unknown as usize + 1] = [
    "x-dispatch", "x-asn-text", "x-asn-binary", "x-fasta", "x-www-form", "html", "plain", "xml", "xml+soap", "octet-stream", "x-unknown",
];

const kMIME_Encoding: [&str; eENCOD_Unknown as usize + 1] = ["", "urlencoded", "encoded"];

/// "Content-Type: <type>/<subtype>\[-<encoding>\]\r\n". Return none if it is undefined, or longer than `CONN_CONTENT_TYPE_LEN`.
pub fn mime_compose_content_type_ex(type_: EMIME_Type, subtype: EMIME_SubType, encoding: EMIME_Encoding) -> Option<String> {
    if type_ == eMIME_T_Undefined || subtype == eMIME_Undefined {
        return None;
    }
    let type_ = kMIME_Type[type_.min(eMIME_T_Unknown) as usize];
    let subtype = kMIME_SubType[subtype.min(eMIME_Unknown) as usize];
    let x_encoding = kMIME_Encoding[encoding.min(eENCOD_Unknown) as usize];

    let dash = if x_encoding.is_empty() { "" } else { "-" };
    let x_buf = format!("Content-Type: {type_}/{subtype}{dash}{x_encoding}\r\n");
    (x_buf.len() <= CONN_CONTENT_TYPE_LEN).then_some(x_buf)
}

/// Parse the NCBI-specific content-type; the (case-insensitive) "str" can be in the following two formats:
///   Content-Type: <type>/x-<subtype>-<encoding>
///   <type>/x-<subtype>-<encoding>
pub fn mime_parse_content_type_ex(str: &[u8]) -> Option<(EMIME_Type, EMIME_SubType, EMIME_Encoding)> {
    let x_buf = str.to_ascii_lowercase();
    let mut x_type = skip_spaces(&x_buf);
    if let Some(rest) = x_type.strip_prefix(b"content-type:")
        && !skip_spaces(rest).is_empty()
    {
        x_type = skip_spaces(rest);
    }
    x_type = &x_type[..word_len(x_type)];
    let slash = find(x_type, b'/')?;
    let mut x_subtype = &x_type[slash + 1..];
    x_type = &x_type[..slash];

    let find = |names: &[&str], name: &[u8]| names.iter().position(|n| n.as_bytes() == name).unwrap_or(names.len() - 1) as i32;
    let type_ = find(&kMIME_Type, x_type);

    let mut encoding = eENCOD_None;
    for i in 1..=eENCOD_Unknown {
        if let Some(rest) = x_subtype.strip_suffix(kMIME_Encoding[i as usize].as_bytes())
            && let Some(rest) = rest.strip_suffix(b"-")
        {
            encoding = if i == eENCOD_Unknown { eENCOD_None } else { i };
            x_subtype = rest;
            break;
        }
    }

    Some((type_, find(&kMIME_SubType, x_subtype), encoding))
}

/****************************************************************************
 * Firewall ports
 */

pub(super) fn serv_add_firewall_port(port: u16) -> bool {
    if port == 0 {
        return false;
    }
    let n = (port - 1) as usize / 64;
    if n < s_FWPorts.len() {
        s_FWPorts[n].fetch_or(1 << ((port - 1) % 64), Relaxed);
        return true;
    }
    false
}

pub(super) fn serv_is_firewall_port(port: u16) -> bool {
    if port == 0 {
        return false;
    }
    let n = (port - 1) as usize / 64;
    n < s_FWPorts.len() && s_FWPorts[n].load(Relaxed) & 1 << ((port - 1) % 64) != 0
}

pub(super) fn serv_print_firewall_ports(bufsize: usize, mode: EFWMode) -> string {
    match mode {
        eFWMode_Legacy => return string::new(),
        eFWMode_Firewall => return b"0".to_vec(),
        _ => {}
    }
    let mut buf = string::new();
    for (n, mask) in s_FWPorts.iter().enumerate() {
        let mask = mask.load(Relaxed);
        for p in 0..64 {
            if mask & 1 << p != 0 {
                let port = format!("{}{}", if buf.is_empty() { "" } else { " " }, n * 64 + p + 1);
                if buf.len() + port.len() < bufsize {
                    buf.extend(port.as_bytes());
                }
            }
        }
    }
    buf
}
