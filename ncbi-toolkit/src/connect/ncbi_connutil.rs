//! connect/ncbi_connutil: Auxiliary API, mostly CONN-, URL-, and MIME-related (see in "ncbi_connutil.h" for more details).
//!
//! Left out: what BLAST never calls (`URL_Connect()`, `ConnNetInfo_AddPath()`, `ConnNetInfo_DeleteAllArgs()` of an own list, decoding of
//! URLs), and the printout of connections for debugging (`CONN_DEBUG_PRINTOUT`, `ConnNetInfo_Log()`).
use super::ncbi_ansi_ext::*;
use super::ncbi_buffer::*;
use super::ncbi_connection::*;
use super::ncbi_core::*;
use super::ncbi_ipv6::libc_errno;
use super::ncbi_priv::*;
use super::ncbi_service::serv_service_name;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use super::ncbi_util::*;
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use core::ffi::{CStr, c_char, c_int, c_void};
use core::ptr::{null, null_mut};
use libc::{free, memchr, memcpy, memmove, strcasecmp, strchr, strcmp, strcspn, strlen, strncasecmp, strspn, strstr, strtol, strtoul};
use std::ffi::CString;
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
pub struct SConnNetInfo {
    /// client hostname ('\0'=default)
    pub client_host: [c_char; CONN_HOST_LEN + 1],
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
    pub user: [c_char; CONN_USER_LEN + 1],
    /// password (if req'd by URL)
    pub pass: [c_char; CONN_PASS_LEN + 1],
    /// host name to connect to
    pub host: [c_char; CONN_HOST_LEN + 1],
    /// port to connect, host byte order
    pub port: u16,
    /// path (incl. args and frag)
    pub path: [c_char; CONN_PATH_LEN + 1],
    /// HTTP proxy server
    pub http_proxy_host: [c_char; CONN_HOST_LEN + 1],
    /// port # of HTTP proxy server
    pub http_proxy_port: u16,
    /// http proxy username
    pub http_proxy_user: [c_char; CONN_USER_LEN + 1],
    /// http proxy password
    pub http_proxy_pass: [c_char; CONN_PASS_LEN + 1],
    /// max. # of attempts to connect (>= 1)
    pub max_try: u16,
    /// ptr to I/O timeout(infinite if NULL)
    pub timeout: *const STimeout,
    /// user header to add to HTTP request
    pub http_user_header: *mut c_char,
    /// default referrer (when not spec'd)
    pub http_referer: *mut c_char,
    /// default storage for finite timeout
    pub tmo: STimeout,
    /// service which this info created for
    pub svc: CString,
}

pub const DEF_CONN_REG_SECTION: &CStr = c"CONN";
const DEF_CONN_HOST: &CStr = c"www.ncbi.nlm.nih.gov";
const DEF_CONN_PATH: &CStr = c"/Service/dispd.cgi";
const DEF_CONN_MAX_TRY: u16 = 3;

pub const REG_CONN_LOCAL_ENABLE: &CStr = c"LOCAL_ENABLE";
pub const REG_CONN_LBSMD_DISABLE: &CStr = c"LBSMD_DISABLE";
pub const REG_CONN_LBDNS_ENABLE: &CStr = c"LBDNS_ENABLE";
pub const REG_CONN_LINKERD_ENABLE: &CStr = c"LINKERD_ENABLE";
pub const REG_CONN_NAMERD_ENABLE: &CStr = c"NAMERD_ENABLE";
pub const REG_CONN_DISPD_DISABLE: &CStr = c"DISPD_DISABLE";
pub const REG_CONN_SERVICE_NAME: &CStr = c"CONN_SERVICE_NAME";
pub const REG_CONN_LOCAL_SERVICES: &CStr = c"CONN_LOCAL_SERVICES";
pub const REG_CONN_LOCAL_SERVER: &CStr = c"CONN_LOCAL_SERVER";

static s_FWPorts: [AtomicU64; 1024 / 8] = [const { AtomicU64::new(0) }; 1024 / 8];

/****************************************************************************
 * Strings
 */

/// `memrchr()`, which not all systems have
pub(super) unsafe fn memrchr(s: *const c_char, c: u8, n: usize) -> *mut c_char {
    let mut i = n;
    while i != 0 {
        i -= 1;
        if *s.add(i) as u8 == c {
            return s.add(i).cast_mut();
        }
    }
    null_mut()
}

/// Copies bytes into a buffer that they are known to fit in, with a 0 at the end
pub(super) unsafe fn x_set(dst: *mut c_char, src: &[u8]) {
    core::ptr::copy_nonoverlapping(src.as_ptr().cast(), dst, src.len());
    *dst.add(src.len()) = 0;
}

pub fn cstring(s: &[u8]) -> CString {
    let end = s.iter().position(|&c| c == 0).unwrap_or(s.len());
    CString::new(&s[..end]).unwrap()
}

/****************************************************************************
 * ConnNetInfo API
 */

/// Joins the header lines in "dstp" (allocated) and "src"
unsafe fn x_strcat_crlf(dstp: *mut *mut c_char, src: *const c_char, pre: bool) -> bool {
    let dst = cs(*dstp);
    let mut dst = dst.to_vec();
    if dst.last() == Some(&b'\n') {
        dst.pop();
        if dst.last() == Some(&b'\r') {
            dst.pop();
        }
    }
    let mut src = cs(src);
    while let [first, rest @ ..] = src
        && isspace(*first as c_char)
    {
        src = rest;
    }
    while let [rest @ .., last] = src
        && isspace(*last as c_char)
    {
        src = rest;
    }
    if !dst.is_empty() || !src.is_empty() {
        let mut result = string::new();
        for part in if pre { [src, &dst[..]] } else { [&dst[..], src] } {
            if !part.is_empty() {
                result.extend(part);
                result.extend(b"\r\n");
            }
        }
        free((*dstp).cast());
        *dstp = x_strndup(result.as_ptr().cast(), result.len());
    }
    true
}

unsafe fn x_strncpy0_(dst: *mut c_char, src: *const c_char, dst_size: usize) -> *const c_char {
    let mut src_len = strlen(src);
    let mut retval = dst.cast_const();
    if src_len >= dst_size {
        src_len = dst_size - 1;
        retval = null();
    }
    strncpy0(dst, src, src_len);
    retval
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

/// `x_GetValue()`
///
/// The "generic" parameter:
/// \[in\] if there is no "svc": ignored; else a boolean "service_only" (if set then no fallback to generic search in the "CONN_param"
/// environment, or the "\[CONN\]param" registry entry, gets performed);
/// \[out\] false if the search ended up with a service-specific value returned (always so if the \[in\] value was set); true if the
/// search ended up looking at the "CONN_param" enviroment or the "\[CONN\]param" registry entry (always so if there is no "svc").
///
/// "nocase": "param" may not be in capitals.
unsafe fn x_get_value(
    svc: &[u8], param: *const c_char, value: *mut c_char, value_size: usize, def_value: *const c_char, generic: &mut bool, nocase: bool,
) -> *const c_char {
    const BUF_SIZE: usize = 128;
    let mut param = cs(param).to_vec();
    if nocase {
        param.make_ascii_uppercase();
    }
    let parlen = param.len() + 1;
    let prefix = b"CONN_";
    let has_prefix = param.starts_with(prefix);
    let s; /* with the prefix */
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
            return null();
        }

        /* First, search the environment for 'service_CONN_param' */
        let mut tmp = svc.to_vec();
        x_mkenv(&mut tmp);
        let name = STR!(if has_prefix { &b""[..] } else { prefix }, param);
        *generic = false;
        let upper = tmp.to_ascii_uppercase();
        let mut val = x_getenv(&STR!(upper, "_", name));
        if val.is_null() && upper != tmp {
            val = x_getenv(&STR!(tmp, "_", name));
        }
        if !val.is_null() {
            return x_strncpy0_(value, val, value_size);
        }

        /* Next, search for 'CONN_param' in '[service]' registry section */
        let rv = g_core_registry_get(cstring(svc).as_ptr(), cstring(&name).as_ptr(), value, value_size, if end { def_value } else { null() });
        if *value != 0 || end {
            return rv;
        }
        *generic = true;
        s = name;
    } else {
        *generic = true;
        /* Common case. Form 'CONN_param' */
        if parlen + if has_prefix { 0 } else { prefix.len() } > BUF_SIZE {
            return null();
        }
        s = STR!(if has_prefix { &b""[..] } else { prefix }, param);
    }

    /* Environment search for 'CONN_param' */
    let val = x_getenv(&s);
    if !val.is_null() {
        return x_strncpy0_(value, val, value_size);
    }

    /* Last resort: Search for 'param' in default registry section [CONN] */
    g_core_registry_get(DEF_CONN_REG_SECTION.as_ptr(), cstring(&s[prefix.len()..]).as_ptr(), value, value_size, def_value)
}

pub(super) unsafe fn x_getenv(name: &[u8]) -> *const c_char {
    libc::getenv(cstring(name).as_ptr())
}

/// Trim leading and trailing spaces first, then drop enveloping quotes, if any. Do not trim any spaces within the quotes, though.
unsafe fn x_trim(str: *mut c_char) {
    let mut ptr = str;
    /* surrounding whitespace first */
    while *ptr != 0 && isspace(*ptr) {
        ptr = ptr.add(1);
    }
    let mut len = strlen(ptr);
    while len != 0 && isspace(*ptr.add(len - 1)) {
        len -= 1;
    }
    /* then strip enveloping quotes, if any */
    if len > 1 && matches!(*ptr as u8, b'"' | b'\'') && *ptr.add(len - 1) == *ptr {
        len -= 2;
        ptr = ptr.add(1);
    }
    if ptr != str && len != 0 {
        memmove(str.cast(), ptr.cast(), len);
    }
    *str.add(len) = 0;
}

unsafe fn s_get_value(
    svc: &[u8], param: *const c_char, value: *mut c_char, value_size: usize, def_value: *const c_char, generic: &mut bool, nocase: bool,
) -> *const c_char {
    let retval = x_get_value(svc, param, value, value_size, def_value, generic, nocase);
    if !retval.is_null() && *value != 0 {
        x_trim(value);
    }
    retval
}

pub unsafe fn conn_net_info_get_value_internal(
    service: *const c_char, param: *const c_char, value: *mut c_char, value_size: usize, def_value: *const c_char,
) -> *const c_char {
    let mut service_only = false;
    *value = 0;
    s_get_value(cs(service), param, value, value_size, def_value, &mut service_only, false)
}

/// Return NULL on an error (incl. truncation), and "value" otherwise. An empty value is not an error.
pub unsafe fn conn_net_info_get_value(
    service: *const c_char, param: *const c_char, value: *mut c_char, value_size: usize, def_value: *const c_char,
) -> *const c_char {
    if value.is_null() || value_size == 0 {
        return null();
    }
    *value = 0;
    if param.is_null() || *param == 0 || ncbi_has_spaces(param, strlen(param)) {
        return null();
    }

    let mut svc = null_mut();
    if !service.is_null() && !(*service == 0 || strcspn(service, c"?*[".as_ptr()) != strlen(service)) {
        svc = serv_service_name(service);
        if svc.is_null() {
            return null();
        }
    }

    let mut service_only = false;
    let retval = s_get_value(cs(svc), param, value, value_size, def_value, &mut service_only, true);
    free(svc.cast());
    retval
}

/// Evaluate a string to a boolean: "1", "Y[es]", "T[rue]", "on" are true
pub unsafe fn conn_net_info_boolean(str: *const c_char) -> bool {
    matches!(&cs(str).to_ascii_lowercase()[..], b"1" | b"y" | b"t" | b"on" | b"yes" | b"true")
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

unsafe fn x_parse_firewall(str: *const c_char, generic: bool) -> EFWMode {
    match &cs(str).to_ascii_lowercase()[..] {
        b"" => return eFWMode_Legacy, /*NB: not actually necessary but faster*/
        b"adaptive" => return eFWMode_Adaptive,
        b"firewall" => return eFWMode_Firewall,
        b"fallback" => return eFWMode_Fallback,
        _ => {}
    }
    let mut ptr = str;
    loop {
        let mut n: c_int = 0;
        let mut port: u16 = 0;
        if libc::sscanf(ptr, c"%hu%n".as_ptr(), &raw mut port, &raw mut n) < 1 || port < 2 {
            break;
        }
        if generic {
            serv_add_firewall_port(port);
        }
        ptr = ptr.add(n as usize);
        ptr = ptr.add(strspn(ptr, c" \t".as_ptr()));
        if *ptr == 0 {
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
unsafe fn x_setup_http_proxy(info: *mut SConnNetInfo, env: &str, proxy: EProxyType) -> i32 {
    let val = cs(x_getenv(env.as_bytes()));
    if val.is_empty() || val == b"''" || val == b"\"\"" {
        return -1; /*noop*/
    }
    let mut val = val.to_vec();
    let x_info = conn_net_info_clone_internal(info);
    if x_info.is_null() {
        return 0; /*failure*/
    }
    if matches!(val[0], b'"' | b'\'') && val.len() > 1 && val.last() == Some(&val[0]) {
        /* strip enveloping quotes, if any:  note that '' and ""  have already been excluded, so the resulting string is always
         * non-empty... */
        val.pop();
        val.remove(0);
    }

    let x = &mut *x_info;
    x.req_method = eReqMethod_Any;
    x.scheme = eURL_Unspec;
    x.user[0] = 0;
    x.pass[0] = 0;
    x.host[0] = 0;
    x.port = 0;
    x.path[0] = 0;
    let mut parsed = conn_net_info_parse_url(x_info, cstring(&val).as_ptr());

    if parsed && (x.host[0] == 0 || x.port == 0 || (x.path[0] != 0 && (x.path[0] as u8 != b'/' || x.path[1] != 0))) {
        parsed = false;
    }
    let i = &mut *info;
    if parsed && (x.scheme == eURL_Unspec || x.scheme == eURL_Http) {
        if i.http_proxy_mask == 0 {
            /* first time here, just save */
            i.http_proxy_port = x.port;
            i.http_proxy_host = x.host;
            i.http_proxy_user = x.user;
            i.http_proxy_pass = x.pass;
        } else if i.http_proxy_port != x.port
            || strcasecmp(i.http_proxy_host.as_ptr(), x.host.as_ptr()) != 0
            || strcmp(i.http_proxy_user.as_ptr(), x.user.as_ptr()) != 0
            || strcmp(i.http_proxy_pass.as_ptr(), x.pass.as_ptr()) != 0
        {
            CORE_LOG_X!(
                Connect_Util, 14, eLOG_Error, "ConnNetInfo($", env, "): Non-identical proxy setting \"", val, "\" compared to ",
                x_proxy_str(i.http_proxy_mask)
            );
            parsed = false;
        }
        if parsed {
            i.http_proxy_mask |= proxy;
        }
    } else {
        if parsed && (proxy != fProxy_Https || x.scheme != eURL_Https) {
            parsed = false;
        }
        let what = if parsed { "Unable to utilize secure HTTPS proxy" } else { "Unrecognized HTTP proxy specification" };
        CORE_LOG_X!(Connect_Util, if parsed { 15 } else { 10 }, eLOG_Error, "ConnNetInfo($", env, "): ", what, " \"", val, "\"");
        parsed = false;
    }
    conn_net_info_destroy(x_info);
    parsed as i32
}

struct SProxy {
    /// -1:err; 0:not yet set; 1:set
    set: i32,
    /// !=0 when set non-empty
    mask: EProxyType,
    host: [c_char; CONN_HOST_LEN + 1],
    port: u16,
    user: [c_char; CONN_USER_LEN + 1],
    pass: [c_char; CONN_PASS_LEN + 1],
}

/// -1: not set;  0: error;  1: set okay
unsafe fn x_setup_system_http_proxy(info: *mut SConnNetInfo) -> i32 {
    static s_Proxy: Mutex<SProxy> = Mutex::new(SProxy {
        set: 0,
        mask: 0,
        host: [0; CONN_HOST_LEN + 1],
        port: 0,
        user: [0; CONN_USER_LEN + 1],
        pass: [0; CONN_PASS_LEN + 1],
    });
    let i = &mut *info;
    if i.http_proxy_skip {
        return -1; /*noop*/
    }

    let mut proxy = s_Proxy.lock().unwrap_or_else(|e| e.into_inner());
    if proxy.set != 0 {
        if proxy.set < 0 {
            return if !i.http_proxy_leak { 0 /*error*/ } else { -1 /*noop*/ };
        }
        if proxy.mask == 0 {
            return -1; /*noop*/
        }
        i.http_proxy_mask = proxy.mask;
        i.http_proxy_port = proxy.port;
        i.http_proxy_host = proxy.host;
        i.http_proxy_user = proxy.user;
        i.http_proxy_pass = proxy.pass;
        return 1; /*okay*/
    }

    let mut rv = x_setup_http_proxy(info, "http_proxy", fProxy_Http);
    if rv != 0 {
        let rvs = x_setup_http_proxy(info, "https_proxy", fProxy_Https);
        if 0 <= rvs {
            rv = rvs;
        }
    }

    let i = &mut *info;
    if rv == 0 {
        proxy.set = -1; /*error*/
    } else {
        if rv > 0 {
            proxy.pass = i.http_proxy_pass;
            proxy.user = i.http_proxy_user;
            proxy.host = i.http_proxy_host;
            proxy.port = i.http_proxy_port;
            proxy.mask = i.http_proxy_mask;
        }
        proxy.set = 1; /*set (incl.none)*/
    }

    if rv != 0 || !i.http_proxy_leak { rv } else { -1 /*noop*/ }
}

/// Note that all PARAMS are all-CAPS here
pub unsafe fn conn_net_info_create_internal(service: *const c_char) -> *mut SConnNetInfo {
    let info = Box::into_raw(Box::new(SConnNetInfo {
        client_host: [0; CONN_HOST_LEN + 1],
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
        user: [0; CONN_USER_LEN + 1],
        pass: [0; CONN_PASS_LEN + 1],
        host: [0; CONN_HOST_LEN + 1],
        port: 0,
        path: [0; CONN_PATH_LEN + 1],
        http_proxy_host: [0; CONN_HOST_LEN + 1],
        http_proxy_port: 0,
        http_proxy_user: [0; CONN_USER_LEN + 1],
        http_proxy_pass: [0; CONN_PASS_LEN + 1],
        max_try: DEF_CONN_MAX_TRY,
        timeout: kInfiniteTimeout,
        http_user_header: null_mut(),
        http_referer: null_mut(),
        tmo: g_NcbiDefConnTimeout,
        svc: cstring(cs(service)),
    }));
    if x_create(info) {
        info
    } else {
        conn_net_info_destroy(info);
        null_mut()
    }
}

unsafe fn x_create(info: *mut SConnNetInfo) -> bool {
    let i = &mut *info;
    let svc = i.svc.clone();
    let mut generic;
    /* memory or truncation error */
    macro_rules! REG_VALUE {
        ($name:expr, $value:expr, $def_value:expr) => {
            generic = false;
            $value[0] = 0;
            if s_get_value(svc.to_bytes(), $name.as_ptr(), $value.as_mut_ptr(), $value.len(), $def_value, &mut generic, false).is_null() {
                return false;
            }
        };
    }
    let empty = c"".as_ptr();
    let mut str = [0 as c_char; (CONN_PATH_LEN + 1) / 2];
    let mut e: *mut c_char = null_mut();
    let port = |str: &[c_char], e: &mut *mut c_char| {
        *libc_errno() = 0;
        if str[0] == 0 {
            return 0;
        }
        let val = strtoul(str.as_ptr(), e, 10) as i64;
        if val > 0 && *libc_errno() == 0 && **e == 0 && val < 1 << 16 { val as u16 } else { 0 /*default*/ }
    };

    /* request method */
    REG_VALUE!(c"REQ_METHOD", str, c"ANY".as_ptr());
    i.req_method = match &cs(str.as_ptr()).to_ascii_uppercase()[..] {
        b"" | b"ANY" => eReqMethod_Any,
        b"POST" => eReqMethod_Post,
        b"GET" => eReqMethod_Get,
        _ => return false, /* NB: HEAD, CONNECT, etc not allowed here */
    };

    /* external mode */
    REG_VALUE!(c"EXTERNAL", str, empty);
    i.external = conn_net_info_boolean(str.as_ptr());

    /* firewall mode */
    REG_VALUE!(c"FIREWALL", str, empty);
    i.firewall = x_parse_firewall(str.as_ptr(), generic);

    /* stateless client */
    REG_VALUE!(c"STATELESS", str, empty);
    i.stateless = conn_net_info_boolean(str.as_ptr());

    /* prohibit use of the local load balancer */
    REG_VALUE!(c"LB_DISABLE", str, empty);
    i.lb_disable = conn_net_info_boolean(str.as_ptr());

    /* HTTP version: the original's default is no string */
    generic = false;
    str[0] = 0;
    if s_get_value(svc.to_bytes(), c"HTTP_VERSION".as_ptr(), str.as_mut_ptr(), str.len(), null(), &mut generic, false).is_null() {
        return false;
    }
    i.http_version = str[0] != 0 && libc::atoi(str.as_ptr()) == 1;

    /* push HTTP auth tags */
    REG_VALUE!(c"HTTP_PUSH_AUTH", str, empty);
    i.http_push_auth = conn_net_info_boolean(str.as_ptr());

    /* HTTP proxy leakout */
    REG_VALUE!(c"HTTP_PROXY_LEAK", str, empty);
    i.http_proxy_leak = conn_net_info_boolean(str.as_ptr());

    /* HTTP proxy skip */
    REG_VALUE!(c"HTTP_PROXY_SKIP", str, empty);
    i.http_proxy_skip = conn_net_info_boolean(str.as_ptr());

    /* username */
    REG_VALUE!(c"USER", i.user, empty);

    /* password */
    REG_VALUE!(c"PASS", i.pass, empty);

    /* hostname */
    REG_VALUE!(c"HOST", i.host, DEF_CONN_HOST.as_ptr());
    let x_svc = if i.svc.is_empty() { string::new() } else { STR!("(\"", i.svc.to_bytes(), "\")") };
    if ncbi_has_spaces(i.host.as_ptr(), strlen(i.host.as_ptr())) {
        CORE_LOG_X!(Connect_Util, 11, eLOG_Error, "[ConnNetInfo_Create", x_svc, "]  Invalid host specification \"", cs(i.host.as_ptr()), "\"");
        return false;
    }

    /* port # */
    REG_VALUE!(c"PORT", str, null());
    i.port = port(&str, &mut e);

    /* path */
    REG_VALUE!(c"PATH", i.path, DEF_CONN_PATH.as_ptr());

    /* max. # of attempts to establish connection */
    REG_VALUE!(c"MAX_TRY", str, null());
    let val = libc::atoi(str.as_ptr());
    i.max_try = if val > 0 { val as u16 } else { DEF_CONN_MAX_TRY };

    /* connection timeout */
    REG_VALUE!(c"TIMEOUT", str, null());
    let val = strlen(str.as_ptr());
    if !(3..=8).contains(&val) || strncasecmp(str.as_ptr(), c"infinite".as_ptr(), val) != 0 {
        if str[0] != 0 {
            let dbl = ncbi_simple_atof(str.as_ptr(), &mut e);
            if dbl >= 0.0 && *libc_errno() == 0 && *e == 0 {
                i.tmo.sec = dbl as u32;
                i.tmo.usec = ((dbl - i.tmo.sec as f64) * 1.0e6) as u32;
                if dbl != 0.0 && i.tmo.sec | i.tmo.usec == 0 {
                    i.tmo.usec = 1; /*protect from underflow*/
                }
            }
        }
        i.timeout = &raw const (*info).tmo;
    } else {
        i.timeout = kInfiniteTimeout;
    }

    /* HTTP user header */
    REG_VALUE!(c"HTTP_USER_HEADER", str, empty);
    if !x_strcat_crlf(&mut i.http_user_header, str.as_ptr(), false) {
        return false;
    }

    /* HTTP referer: x_GetReferer() */
    generic = false;
    str[0] = 0;
    s_get_value(b"", c"HTTP_REFERER".as_ptr(), str.as_mut_ptr(), str.len(), null(), &mut generic, false);
    i.http_referer = if str[0] != 0 { libc::strdup(str.as_ptr()) } else { null_mut() };

    /* args */
    REG_VALUE!(c"ARGS", str, empty);
    if !x_set_args(info, str.as_ptr()) {
        return false;
    }

    /* HTTP proxy from process environment */
    let val = x_setup_system_http_proxy(info);
    if val == 0 {
        return false;
    }
    let i = &mut *info;
    if val < 0 {
        /* proxy wasn't defined; try loading it from the registry */
        /* HTTP proxy from legacy settings */
        REG_VALUE!(c"HTTP_PROXY_HOST", i.http_proxy_host, empty);
        if ncbi_has_spaces(i.http_proxy_host.as_ptr(), strlen(i.http_proxy_host.as_ptr())) {
            CORE_LOG_X!(
                Connect_Util, 12, if i.http_proxy_leak { eLOG_Warning } else { eLOG_Error }, "[ConnNetInfo_Create", x_svc,
                "]  Invalid HTTP proxy host specification \"", cs(i.http_proxy_host.as_ptr()), "\""
            );
            if !i.http_proxy_leak {
                return false;
            }
            i.http_proxy_host[0] = 0;
        }
        if i.http_proxy_host[0] != 0 {
            REG_VALUE!(c"HTTP_PROXY_PORT", str, empty);
            i.http_proxy_port = port(&str, &mut e);
            /* HTTP proxy username */
            REG_VALUE!(c"HTTP_PROXY_USER", i.http_proxy_user, empty);
            /* HTTP proxy password */
            REG_VALUE!(c"HTTP_PROXY_PASS", i.http_proxy_pass, empty);
        }
    }
    let _ = generic;
    true
}

/// This function to fill out the "*net_info" structure using registry entries named (see above) in macros REG_CONN_<NAME>
pub unsafe fn conn_net_info_create(service: *const c_char) -> *mut SConnNetInfo {
    let mut x_service = null_mut();
    if !service.is_null() && *service != 0 && strcspn(service, c"?*[".as_ptr()) == strlen(service) {
        x_service = serv_service_name(service);
        if x_service.is_null() {
            return null_mut();
        }
    }
    let retval = conn_net_info_create_internal(x_service);
    free(x_service.cast());
    retval
}

/// Set user header (discard previously set header, if any). Reset the old header (if any) if "header" == NULL.
pub unsafe fn conn_net_info_set_user_header(info: *mut SConnNetInfo, user_header: *const c_char) -> bool {
    free((*info).http_user_header.cast());
    (*info).http_user_header = null_mut();
    x_strcat_crlf(&mut (*info).http_user_header, user_header, false)
}

/// Append user header (same as ConnNetInfo_SetUserHeader() if no previous header was set, or was empty).
pub unsafe fn conn_net_info_append_user_header(info: *mut SConnNetInfo, user_header: *const c_char) -> bool {
    x_strcat_crlf(&mut (*info).http_user_header, user_header, false)
}

/// Same as ConnNetInfo_AppendUserHeader() but prepends rather than appends the specified "header"
pub unsafe fn conn_net_info_prepend_user_header(info: *mut SConnNetInfo, user_header: *const c_char) -> bool {
    x_strcat_crlf(&mut (*info).http_user_header, user_header, true)
}

unsafe fn x_tag_value_matches(mut oldval: *const c_char, mut oldvallen: usize, newval: *const c_char, newvallen: usize) -> bool {
    while oldvallen > 0 {
        while oldvallen > 0 && isspace(*oldval) {
            oldval = oldval.add(1);
            oldvallen -= 1;
        }
        if oldvallen < newvallen {
            break;
        }
        if strncasecmp(oldval, newval, newvallen) == 0 && (oldvallen == newvallen || isspace(*oldval.add(newvallen))) {
            return true;
        }
        while oldvallen > 0 && !isspace(*oldval) {
            oldval = oldval.add(1);
            oldvallen -= 1;
        }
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

unsafe fn s_modify_user_header(info: *mut SConnNetInfo, user_header: *const c_char, op: EUserHeaderOp) -> bool {
    if user_header.is_null() || *user_header == 0 {
        return true;
    }
    let mut newhdrlen = strlen(user_header);
    let mut hdr = (*info).http_user_header;
    let mut hdrlen = if hdr.is_null() { 0 } else { strlen(hdr) };
    if hdrlen == 0 {
        if op == EUserHeaderOp::Delete {
            return true;
        }
        if hdr.is_null() {
            hdr = libc::strdup(c"".as_ptr());
        }
    }

    /* NB: "user_header" can be part of "info->user_header", so create a copy of it even for delete operations! */
    let newhdr = x_strndup(user_header, newhdrlen);

    let mut newline = newhdr;
    while *newline != 0 {
        let mut eol = strchr(newline, b'\n' as i32);
        let mut eot = strchr(newline, b':' as i32);

        /* line (tag) & taglen */
        let mut newlinelen = if !eol.is_null() { eol.offset_from(newline) + 1 } else { newhdr.add(newhdrlen).offset_from(newline) } as usize;
        let ignore = 'line: {
            if eot.is_null() || eot >= newline.add(newlinelen) {
                if op != EUserHeaderOp::Delete {
                    break 'line true;
                }
                if !eol.is_null() {
                    eot = eol;
                    if eot > newline && *eot.sub(1) as u8 == b'\r' {
                        eot = eot.sub(1);
                    }
                } else {
                    eot = newhdr.add(newhdrlen);
                }
            }
            let newtaglen = eot.offset_from(newline) as usize;
            if newtaglen == 0 {
                break 'line true;
            }

            /* tag value */
            let mut newtagval = newline.add(newtaglen);
            let mut newlen;
            if op != EUserHeaderOp::Delete {
                loop {
                    newtagval = newtagval.add(1);
                    if newtagval >= newline.add(newlinelen) || !isspace(*newtagval) {
                        break;
                    }
                }
                if op == EUserHeaderOp::Extend {
                    /* NB: how much _additional_ space would be required */
                    newlen = newlinelen - newtagval.offset_from(newline) as usize;
                    if newlen == 0 {
                        break 'line true;
                    }
                } else {
                    newlen = if newtagval < newline.add(newlinelen) { newlinelen } else { 0 };
                }
                if newlen != 0 && !eol.is_null() {
                    newlen -= if *eol.sub(1) as u8 == b'\r' { 2 } else { 1 };
                }
            } else {
                newlen = 0;
            }

            let mut line = hdr;
            while *line != 0 {
                eol = strchr(line, b'\n' as i32);
                eot = strchr(line, b':' as i32);

                let mut linelen = if !eol.is_null() { eol.offset_from(line) + 1 } else { hdr.add(hdrlen).offset_from(line) } as usize;
                if eot.is_null() || eot >= line.add(linelen) {
                    line = line.add(linelen);
                    continue;
                }
                let mut taglen = eot.offset_from(line) as usize;
                if newtaglen != taglen || strncasecmp(newline, line, taglen) != 0 {
                    line = line.add(linelen);
                    continue;
                }

                let mut len;
                if newlen != 0 {
                    let off = if eol.is_null() {
                        0
                    } else if *eol.sub(1) as u8 != b'\r' {
                        1
                    } else {
                        2
                    };
                    if op == EUserHeaderOp::Extend {
                        taglen += 1;
                        if x_tag_value_matches(line.add(taglen), linelen - off - taglen, newtagval, newlen) {
                            break 'line true;
                        }
                        line = line.add(linelen - off);
                        linelen = off;
                        newlen += 1;
                        len = 0;
                    } else {
                        len = linelen - off;
                    }
                } else {
                    len = 0;
                }

                let off = line.offset_from(hdr) as usize;
                if len < newlen {
                    len = newlen - len;
                    hdr = libc::realloc(hdr.cast(), hdrlen + len + 1).cast();
                    line = hdr.add(off);
                    memmove(line.add(len).cast(), line.cast(), hdrlen - off + 1);
                    hdrlen += len;
                    linelen += len;
                    if op == EUserHeaderOp::Extend {
                        memcpy(line.add(1).cast(), newtagval.cast(), newlen - 1);
                        *line = b' ' as c_char;
                        newlen = 0;
                        break;
                    }
                } else if len > newlen {
                    hdrlen -= len;
                    memmove(line.add(newlen).cast(), line.add(len).cast(), hdrlen - off + 1);
                    hdrlen += newlen;
                    /* the line got shorter: the original goes on after its old length */
                }
                if newlen != 0 {
                    memcpy(line.cast(), newline.cast(), newlen);
                    newlen = 0;
                    line = line.add(linelen);
                    continue;
                }

                hdrlen -= linelen;
                memmove(line.cast(), line.add(linelen).cast(), hdrlen - off + 1);
            }

            newlen == 0
        };
        if ignore && op != EUserHeaderOp::Delete {
            let off = newline.offset_from(newhdr) as usize;
            newhdrlen -= newlinelen;
            memmove(newline.cast(), newline.add(newlinelen).cast(), newhdrlen - off + 1);
            newlinelen = 0;
        }
        newline = newline.add(newlinelen);
    }

    if *hdr == 0 {
        free(hdr.cast());
        hdr = null_mut();
    }
    (*info).http_user_header = hdr;
    let mut retval = true;
    if op != EUserHeaderOp::Delete {
        retval = if op != EUserHeaderOp::PreOverride { conn_net_info_append_user_header(info, newhdr) } else { conn_net_info_prepend_user_header(info, newhdr) };
    }
    free(newhdr.cast());
    retval
}

/// Override user header. Tags replaced (case-insensitively), and tags with empty values effectively delete existing tags from the old user
/// header, e.g. "My-Tag:" deletes a first appearance (if any) of "My-Tag: \[<value>\]" from the user header.
pub unsafe fn conn_net_info_override_user_header(info: *mut SConnNetInfo, header: *const c_char) -> bool {
    s_modify_user_header(info, header, EUserHeaderOp::Override)
}

/// Same as ConnNetInfo_OverrideUserHeader(), but new tags get added at the front
pub unsafe fn conn_net_info_pre_override_user_header(info: *mut SConnNetInfo, header: *const c_char) -> bool {
    s_modify_user_header(info, header, EUserHeaderOp::PreOverride)
}

/// Extend user header. Existing tags matching (case-insensitively) those from "header" are appended with the new value (separated by a
/// space) if the added value is non-empty, otherwise, the tags are left untouched.
pub unsafe fn conn_net_info_extend_user_header(info: *mut SConnNetInfo, header: *const c_char) -> bool {
    s_modify_user_header(info, header, EUserHeaderOp::Extend)
}

/// Delete all appearances (if any) of the tags specified in "header"
pub unsafe fn conn_net_info_delete_user_header(info: *mut SConnNetInfo, header: *const c_char) {
    s_modify_user_header(info, header, EUserHeaderOp::Delete);
}

/// Parse URL into "*net_info", using (service-specific, if any) defaults.
pub unsafe fn conn_net_info_parse_url(info: *mut SConnNetInfo, mut url: *const c_char) -> bool {
    /* URL elements and their parsed lengths as passed */
    let (user, pass, mut host, mut path, mut args): (*const c_char, *const c_char, *const c_char, *const c_char, *const c_char);
    let (mut userlen, passlen, mut hostlen, mut pathlen, mut argslen);
    let mut scheme;
    let mut port: i64;
    let mut p: *mut c_char = null_mut();
    let empty = c"".as_ptr();

    if info.is_null() || url.is_null() {
        return false;
    }
    if *url == 0 {
        return true;
    }
    let i = &mut *info;
    let set_errno = |e: i32| *libc_errno() = e;
    let errno = || *libc_errno();

    if i.req_method & !eReqMethod_v1 == eReqMethod_Connect {
        let mut len = strlen(url);
        let mut s: *const c_char = memchr(url.cast(), b':' as i32, len).cast();
        if !s.is_null() {
            if !isdigit(*s.add(1)) || *s.add(1) as u8 == b'0' {
                return false;
            }
            len = s.offset_from(url) as usize;
        }
        if len >= i.host.len() || ncbi_has_spaces(url, len) {
            return false;
        }
        if !s.is_null() {
            set_errno(0);
            s = s.add(1);
            port = strtol(s, &mut p, 10) as i64;
            if errno() != 0 || s == p || *p != 0 {
                return false;
            }
            if port == 0 || port != port & 0xFFFF {
                return false;
            }
            i.port = port as u16;
        }
        if len != 0 {
            memcpy(i.host.as_mut_ptr().cast(), url.cast(), len);
            i.host[len] = 0;
        }
        return true;
    }

    /* "scheme://user:pass@host:port" first [any optional] */
    let mut s: *const c_char = strstr(url, c"//".as_ptr());
    if !s.is_null() {
        /* the authority portion is present */
        port = -1; /*unassigned*/
        if s != url {
            s = s.sub(1);
            if *s as u8 != b':' {
                return false;
            }
            let len = s.offset_from(url) as usize;
            s = s.add(1);
            scheme = x_parse_scheme(core::slice::from_raw_parts(url.cast(), len));
            if scheme == eURL_Unspec {
                return false;
            }
        } else {
            scheme = i.scheme;
        }
        host = s.add(2);
        hostlen = strcspn(host, c"/?#".as_ptr());
        if ncbi_has_spaces(host, hostlen) {
            return false;
        }
        path = host.add(hostlen);

        /* username:password */
        if hostlen == 0 {
            host = if scheme == eURL_File { empty } else { null() };
            user = host;
            pass = host;
            userlen = 0;
            passlen = 0;
        } else {
            s = memrchr(host, b'@', hostlen);
            if s.is_null() {
                user = empty;
                pass = empty;
                userlen = 0;
                passlen = 0;
            } else {
                user = host;
                userlen = s.offset_from(user) as usize;
                s = s.add(1);
                host = s;
                hostlen = path.offset_from(s) as usize;
                if hostlen == 0 {
                    return false;
                }
                s = memchr(user.cast(), b':' as i32, userlen).cast();
                if s.is_null() {
                    pass = empty;
                    passlen = 0;
                } else {
                    userlen = s.offset_from(user) as usize;
                    s = s.add(1);
                    pass = s;
                    s = s.add(1);
                    passlen = host.offset_from(s) as usize;
                }
            }

            /* port, if any */
            s = memchr(host.cast(), b':' as i32, hostlen).cast();
            if !s.is_null() {
                hostlen = s.offset_from(host) as usize;
                if hostlen == 0 || !isdigit(*s.add(1)) || *s.add(1) as u8 == b'0' {
                    return false;
                }
                set_errno(0);
                s = s.add(1);
                port = strtol(s, &mut p, 10) as i64;
                if errno() != 0 || s == p || p.cast_const() != path {
                    return false;
                }
                if port == 0 || port != port & 0xFFFF {
                    return false;
                }
            } else {
                port = 0; /*default*/
            }

            if userlen >= i.user.len() || passlen >= i.pass.len() || hostlen >= i.host.len() {
                return false;
            }
        }
    } else {
        /* the authority portion is not present */
        s = strchr(url, b':' as i32);
        scheme = eURL_Unspec;
        if !s.is_null() && s != url {
            scheme = x_parse_scheme(core::slice::from_raw_parts(url.cast(), s.offset_from(url) as usize));
        }
        if scheme != eURL_Unspec {
            url = s.add(1);
            s = null();
        } else {
            scheme = i.scheme;
        }
        /* Check for special case: host:port[/path[...]] (see CXX-11455) */
        port = -1;
        hostlen = 0;
        let special = !s.is_null() && s != url && {
            s = s.add(1);
            let portlen = strspn(s, c"0123456789".as_ptr());
            *s as u8 != b'0' && portlen != 0 && b"/?#\0".contains(&(*s.add(portlen) as u8)) && {
                set_errno(0);
                port = strtol(s, &mut p, 10) as i64;
                port != 0 && errno() == 0 && p.cast_const() == s.add(portlen) && port == port & 0xFFFF && {
                    s = s.sub(1);
                    hostlen = s.offset_from(url) as usize;
                    !ncbi_has_spaces(url, hostlen)
                }
            }
        };
        if special {
            user = empty;
            pass = empty;
            host = url;
            path = p;
        } else {
            user = null();
            pass = null();
            host = null();
            hostlen = 0;
            port = -1; /*unassigned*/
            path = url;
        }
        userlen = 0;
        passlen = 0;
    }
    if hostlen != 0 && hostlen == strlen(i.host.as_ptr()) && strncasecmp(host, i.host.as_ptr(), hostlen) == 0 {
        host = null();
    }

    let http = scheme == eURL_Https || scheme == eURL_Http;
    let info_path = i.path.as_mut_ptr();
    pathlen = if http { strcspn(path, c"?#".as_ptr()) } else { strlen(path) };
    args = path.add(pathlen);

    let mut len;
    if (pathlen == 0 && *args == 0) || (pathlen != 0 && *path as u8 == b'/') {
        /* absolute path */
        p = info_path;
        len = 0;
        if pathlen == 0 {
            path = c"/".as_ptr();
            pathlen = 1;
        }
    } else {
        /* relative path */
        len = if http { strcspn(info_path, c"?#".as_ptr()) } else { strlen(info_path) };
        if pathlen == 0 {
            p = info_path.add(len);
            path = null();
        } else {
            p = memrchr(info_path, b'/', len);
            if p.is_null() {
                p = info_path;
                len = 0;
            } else {
                p = p.add(1);
                len = p.offset_from(info_path) as usize;
            }
        }
    }
    let size = i.path.len();
    if len + pathlen >= size {
        return false;
    }

    /* arguments and fragment */
    let start = p.offset_from(info_path) as usize;
    if *args != 0 {
        argslen = strlen(args);
        let mut frag: *const c_char;
        if *args as u8 == b'#' {
            frag = args;
        } else {
            frag = strchr(args.add(1) /*NB: args[0]=='?'*/, b'#' as i32);
            if frag.is_null() {
                frag = args.add(argslen);
            }
        }

        if *frag != 0 {
            /* if there is a new fragment, the entire args get overridden */
            if *frag.add(1) == 0 {
                argslen -= 1; /* although, don't store the empty fragment # */
            }
            if start + pathlen + argslen >= size {
                return false;
            }
            len = 0;
        } else {
            frag = strchr(info_path, b'#' as i32);
            if !frag.is_null() {
                /* there is no new fragment, but there was the old one: keep it */
                len = strlen(frag);
                if start + pathlen + argslen + len >= size {
                    return false;
                }
                memmove(p.add(pathlen + argslen).cast(), frag.cast(), len);
            } else {
                if start + pathlen + argslen >= size {
                    return false;
                }
                len = 0;
            }
        }
        memcpy(p.add(pathlen).cast(), args.cast(), argslen);
        *p.add(pathlen + argslen + len) = 0;
    } else {
        args = if http { strchr(info_path, b'#' as i32) } else { null() };
        if !args.is_null() {
            /* keep the old fragment, if any, but drop all args */
            memmove(p.add(pathlen).cast(), args.cast(), strlen(args) + 1);
        } else {
            *p.add(pathlen) = 0;
        }
    }
    if !path.is_null() {
        memcpy(p.cast(), path.cast(), pathlen);
    }
    if !user.is_null() && (*user != 0 || !host.is_null()) {
        memcpy(i.user.as_mut_ptr().cast(), user.cast(), userlen);
        i.user[userlen] = 0;
        memcpy(i.pass.as_mut_ptr().cast(), pass.cast(), passlen);
        i.pass[passlen] = 0;
    }
    if port >= 0 || scheme == eURL_File {
        i.port = if port < 0 { 0 } else { port as u16 };
    }
    if !host.is_null() {
        memcpy(i.host.as_mut_ptr().cast(), host.cast(), hostlen);
        i.host[hostlen] = 0;
    }
    i.scheme = scheme;
    true
}

unsafe fn x_sep_and_len(mut str: *const c_char, mut sep: *const c_char, len: &mut usize) -> *const c_char {
    let mut m = 0;
    while *sep != 0 {
        let mut n = strcspn(str, sep);
        if *str.add(n) == 0 {
            *len = m + n;
            return sep;
        }
        sep = strchr(sep, *str.add(n) as i32).add(1);
        n += 1;
        str = str.add(n);
        m += n;
    }
    *len = m + strlen(str);
    sep /*NB:""*/
}

/// Set path, args and frag as given; what isn't in "path" is kept
pub unsafe fn conn_net_info_set_path(info: *mut SConnNetInfo, path: *const c_char) -> bool {
    let i = &mut *info;
    let info_path = i.path.as_mut_ptr();
    if path.is_null() {
        i.path[0] = 0;
        return true; /*success: all deleted*/
    }

    let mut plen = 0;
    let sep = x_sep_and_len(path, c"?#".as_ptr(), &mut plen);

    let x_args = info_path.add(strcspn(info_path, sep));

    if plen == 0 {
        if *x_args == 0 {
            i.path[0] = 0;
        } else if x_args != info_path {
            memmove(info_path.cast(), x_args.cast(), strlen(x_args) + 1);
        }
        return true; /*success: deleted*/
    }

    let x_alen = strlen(x_args);
    let frag: *const c_char = memchr(path.cast(), b'#' as i32, plen).cast();
    if !frag.is_null() && *frag.add(1) == 0 {
        plen -= 1;
    }
    if plen + x_alen >= i.path.len() {
        return false; /*failure: too long*/
    }

    memmove(info_path.add(plen).cast(), x_args.cast(), x_alen + 1);
    memcpy(info_path.cast(), path.cast(), plen);
    true
}

unsafe fn x_set_args(info: *mut SConnNetInfo, args: *const c_char) -> bool {
    let i = &mut *info;
    let info_path = i.path.as_mut_ptr();
    let mut alen = if args.is_null() { 0 } else { strlen(args) };

    let mut x_args = info_path.add(strcspn(info_path, c"?#".as_ptr()));
    if alen == 0 {
        if args.is_null() {
            *x_args = 0;
            return true; /*success: all deleted*/
        }
        if *x_args as u8 == b'?' {
            let x_frag = x_args.add(1).add(strcspn(x_args.add(1), c"#".as_ptr()));
            if *x_frag == 0 {
                *x_args = 0;
            } else {
                memmove(x_args.cast(), x_frag.cast(), strlen(x_frag) + 1);
            }
        }
        return true; /*success: deleted*/
    }

    let frag: *const c_char = memchr(args.cast(), b'#' as i32, alen).cast();
    let mut x_frag = null();
    let mut x_flen = 0;
    if frag.is_null() {
        /* preserve frag, if any */
        x_frag = x_args.add(strcspn(x_args, c"#".as_ptr())).cast_const();
        x_flen = strlen(x_frag);
    } else if *frag.add(1) == 0 {
        alen -= 1;
    }
    let is_frag = *args as u8 == b'#';
    let room = !is_frag as usize + alen;
    if x_args.offset_from(info_path) as usize + room + x_flen >= i.path.len() {
        return false; /*failure: too long*/
    }

    if x_flen != 0 {
        memmove(x_args.add(room).cast(), x_frag.cast(), x_flen + 1);
    }
    if !is_frag {
        *x_args = b'?' as c_char;
        x_args = x_args.add(1);
    }
    memcpy(x_args.cast(), args.cast(), alen);
    if x_flen == 0 {
        *x_args.add(alen) = 0;
    }
    true
}

/// Set args (and frag); all are deleted if "args" is NULL, only the args if it is empty
pub unsafe fn conn_net_info_set_args(info: *mut SConnNetInfo, args: *const c_char) -> bool {
    x_set_args(info, args)
}

/// Set or delete the fragment
pub unsafe fn conn_net_info_set_frag(info: *mut SConnNetInfo, mut frag: *const c_char) -> bool {
    let i = &mut *info;
    let info_path = i.path.as_mut_ptr();
    let mut flen = 0;
    if !frag.is_null() {
        if *frag as u8 == b'#' {
            frag = frag.add(1);
        }
        flen = strlen(frag);
    }

    let mut x_frag = info_path.add(strcspn(info_path, c"#".as_ptr()));
    if flen == 0 {
        *x_frag = 0;
        return true; /*success: deleted*/
    }
    flen += 1;
    if x_frag.offset_from(info_path) as usize + flen >= i.path.len() {
        return false; /*failure: too long*/
    }

    *x_frag = b'#' as c_char;
    x_frag = x_frag.add(1);
    memcpy(x_frag.cast(), frag.cast(), flen /*EOL incl'd*/);
    true
}

/// Get args (without the leading '?') along with "#frag"
pub unsafe fn conn_net_info_get_args(info: *const SConnNetInfo) -> *const c_char {
    let path = (&raw const (*info).path).cast::<c_char>();
    let mut args = path.add(strcspn(path, c"?#".as_ptr()));
    if *args as u8 == b'?' {
        args = args.add(1);
    }
    args
}

unsafe fn x_prepend_arg(info: *mut SConnNetInfo, arg: *const c_char, val: *const c_char) -> bool {
    let i = &mut *info;
    let info_path = i.path.as_mut_ptr();
    let alen = if arg.is_null() { 0 } else { strcspn(arg, c"#".as_ptr()) };
    if alen == 0 {
        return true;
    }
    let vlen = if val.is_null() { 0 } else { 1 /*'='*/ + strcspn(val, c"#".as_ptr()) };

    let mut x_args = info_path.add(strcspn(info_path, c"?#".as_ptr()));
    let mut x_alen = strlen(x_args);

    let mut xx_args = x_args;
    let mut room;
    if *xx_args as u8 == b'?' && matches!(*xx_args.add(1) as u8, 0 | b'#') {
        xx_args = xx_args.add(1);
        x_alen -= 1;
        room = 0;
    } else {
        room = 1; /*'?'|'&'*/
    }
    room += alen + vlen;
    if x_args.offset_from(info_path) as usize + room + x_alen >= i.path.len() {
        return false; /*failure: too long*/
    }

    if x_alen != 0 {
        if *xx_args as u8 == b'?' {
            *xx_args = b'&' as c_char;
        }
        memmove(xx_args.add(room).cast(), xx_args.cast(), x_alen + 1);
    }
    *x_args = b'?' as c_char;
    x_args = x_args.add(1);
    memcpy(x_args.cast(), arg.cast(), alen);
    x_args = x_args.add(alen);
    if vlen != 0 {
        *x_args = b'=' as c_char;
        x_args = x_args.add(1);
        memcpy(x_args.cast(), val.cast(), vlen - 1);
        x_args = x_args.add(vlen - 1);
    }
    if x_alen == 0 {
        *x_args = 0;
    }
    true
}

/// Add an argument behind the others
pub unsafe fn conn_net_info_append_arg(info: *mut SConnNetInfo, arg: *const c_char, val: *const c_char) -> bool {
    let arg = cs(arg);
    let arg = &arg[..arg.iter().position(|&c| c == b'#').unwrap_or(arg.len())];
    if arg.is_empty() {
        return true;
    }
    let path = (&raw mut (*info).path).cast::<c_char>();
    let old = cs(path);
    let frag = old.iter().position(|&c| c == b'#').unwrap_or(old.len());
    let args = old[..frag].iter().position(|&c| c == b'?').unwrap_or(frag);
    let has_args = frag > args + 1;
    let mut new = if has_args { STR!(&old[..frag], "&", arg) } else { STR!(&old[..args], "?", arg) };
    if !val.is_null() {
        let val = cs(val);
        new.push(b'=');
        new.extend(&val[..val.iter().position(|&c| c == b'#').unwrap_or(val.len())]);
    }
    new.extend(&old[frag..]);
    if new.len() > CONN_PATH_LEN {
        return false; /*failure: too long*/
    }
    x_set(path, &new);
    true
}

/// Delete one or all (depending on "arg") arguments with this name: `arg[=...]`
pub unsafe fn conn_net_info_delete_arg(info: *mut SConnNetInfo, arg: *const c_char) -> bool {
    let info_path = (&raw mut (*info).path).cast::<c_char>();
    let alen = if arg.is_null() { 0 } else { strcspn(arg, c"=&#".as_ptr()) };
    if alen == 0 {
        return false;
    }

    let mut deleted = false;
    let x_args = info_path.add(strcspn(info_path, c"?#".as_ptr()));
    let mut x_a = x_args;
    while *x_a != 0 && *x_a as u8 != b'#' {
        if x_a == x_args || *x_a as u8 == b'&' {
            x_a = x_a.add(1);
        }
        let mut x_alen = strcspn(x_a, c"&#".as_ptr());
        if x_alen < alen || strncasecmp(x_a, arg, alen) != 0 || !matches!(*x_a.add(alen) as u8, 0 | b'=' | b'&' | b'#') {
            x_a = x_a.add(x_alen);
            continue;
        }
        if *x_a.add(x_alen) as u8 == b'&' {
            x_alen += 1; /* inner arg: eat the following '&'      */
        } else {
            x_alen += 1;
            x_a = x_a.sub(1); /* last arg:  remove preceding '?' / '&' */
        }
        memmove(x_a.cast(), x_a.add(x_alen).cast(), strlen(x_a.add(x_alen)) + 1);
        deleted = true;
    }
    deleted
}

unsafe fn x_delete_all_args(info: *mut SConnNetInfo, mut args: *const c_char) {
    while *args != 0 && *args as u8 != b'#' {
        let alen = strcspn(args, c"&#".as_ptr());
        if alen != 0 {
            conn_net_info_delete_arg(info, args);
        }
        if *args.add(alen) as u8 == b'&' {
            args = args.add(1);
        }
        args = args.add(alen);
    }
}

/// Delete the args named in "arg", then put "arg" (with "val") before the others
pub unsafe fn conn_net_info_pre_override_arg(info: *mut SConnNetInfo, arg: *const c_char, val: *const c_char) -> bool {
    if arg.is_null() || *arg == 0 {
        return true;
    }
    x_delete_all_args(info, arg);
    x_prepend_arg(info, arg, val)
}

unsafe fn x_is_sufficient_address(addr: *const c_char) -> bool {
    if !strchr(addr, b' ' as i32).is_null() {
        return false;
    }
    if sock_isip(addr) {
        return true;
    }
    let c = strchr(addr, b'.' as i32);
    if c.is_null() || *c.add(1) == 0 {
        return false;
    }
    let c = strchr(c.add(2), b'.' as i32);
    !c.is_null() && *c.add(1) != 0
}

unsafe fn x_client_address(client_host: *const c_char, local_host: bool) -> string {
    let mut addr = [0 as c_char; 80];
    strncpy0(addr.as_mut_ptr(), client_host, addr.len() - 1);
    let shortened = util_ncbi_local_host_name(addr.as_mut_ptr());
    /*NB: this usually makes client_host insufficient*/
    let name = if shortened { cs(addr.as_ptr()).to_vec() } else { cs(client_host).to_vec() };

    if !shortened && x_is_sufficient_address(client_host) {
        return name;
    }
    let ip = if *client_host != 0 && !local_host { sock_gethostbyname(client_host) } else { sock_get_local_host_address(eDefault) };
    if ip == 0 || sock_ntoa(ip, addr.as_mut_ptr(), addr.len()) != 0 {
        return name; // least we can do
    }
    let mut s = STR!(name, "(", cs(addr.as_ptr()), ")");
    for c in &mut s {
        if *c == b' ' {
            *c = b'+';
        }
    }
    s
}

/// Setup standard arguments:  service(as passed), address, and platform. Also, set up the "User-Agent:" HTTP header (using
/// CORE_GetAppName()) in the user header of "*net_info".
pub unsafe fn conn_net_info_setup_standard_args(info: *mut SConnNetInfo, service: *const c_char) -> bool {
    let kService = c"service".as_ptr();
    let kAddress = c"address".as_ptr();
    let kPlatform = c"platform".as_ptr();

    x_extend_user_agent(info);

    /* Dispatcher CGI args (may sacrifice some if they don't fit altogether) */
    let s = core_get_platform();
    conn_net_info_pre_override_arg(info, kPlatform, cstring(&s).as_ptr());
    let client_host = (&raw mut (*info).client_host).cast::<c_char>();
    let size = CONN_HOST_LEN + 1;
    let local_host = *client_host == 0;
    if local_host && sock_gethostbyaddr(0, client_host, size).is_null() {
        sock_gethostname(client_host, size);
    }
    let s = x_client_address(client_host, local_host);
    if s.is_empty() {
        conn_net_info_delete_arg(info, kAddress);
    } else {
        conn_net_info_pre_override_arg(info, kAddress, cstring(&s).as_ptr());
    }
    if !service.is_null() {
        if *service == 0 {
            conn_net_info_delete_arg(info, kService);
        } else if !conn_net_info_pre_override_arg(info, kService, service) {
            conn_net_info_delete_arg(info, kPlatform);
            if !conn_net_info_pre_override_arg(info, kService, service) {
                conn_net_info_delete_arg(info, kAddress);
                if !conn_net_info_pre_override_arg(info, kService, service) {
                    return false;
                }
            }
        }
    }
    true
}

/// The name of the program for the header
pub(super) unsafe fn x_extend_user_agent(info: *mut SConnNetInfo) {
    let s = core_get_app_name();
    if !s.is_empty() {
        conn_net_info_extend_user_header(info, cstring(&STR!("User-Agent: ", &s[..s.len().min(80)])).as_ptr());
    }
}

pub(super) unsafe fn conn_net_info_clone_internal(info: *const SConnNetInfo) -> *mut SConnNetInfo {
    if info.is_null() {
        return null_mut();
    }
    let i = &*info;
    let x_info = Box::into_raw(Box::new(SConnNetInfo {
        http_user_header: null_mut(),
        http_referer: null_mut(),
        tmo: if i.timeout.is_null() { i.tmo } else { *i.timeout },
        timeout: null(),
        svc: i.svc.clone(),
        ..*i
    }));
    (*x_info).timeout = if i.timeout.is_null() { null() } else { &raw const (*x_info).tmo };
    x_info
}

/// Make an exact and independent copy of "*net_info".
pub unsafe fn conn_net_info_clone(info: *const SConnNetInfo) -> *mut SConnNetInfo {
    let x_info = conn_net_info_clone_internal(info);
    if x_info.is_null() {
        return null_mut();
    }
    if !(*info).http_user_header.is_null() && *(*info).http_user_header != 0 {
        (*x_info).http_user_header = libc::strdup((*info).http_user_header);
    }
    if !(*info).http_referer.is_null() && *(*info).http_referer != 0 {
        (*x_info).http_referer = libc::strdup((*info).http_referer);
    }
    x_info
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
pub unsafe fn conn_net_info_url(info: *const SConnNetInfo) -> string {
    let i = &*info;
    let host = cs(i.host.as_ptr());
    if i.req_method & !eReqMethod_v1 == eReqMethod_Connect {
        return STR!(host, ":", i.port.to_string());
    }
    let scheme = x_scheme(i.scheme);
    let path = cs(i.path.as_ptr());
    let port = if i.port != 0 { format!(":{}", i.port) } else { String::new() };
    STR!(scheme, if scheme.is_empty() { "//" } else { "://" }, host, port, if path.first() == Some(&b'/') { "" } else { "/" }, path)
}

/// Set the timeout. Accepted values are valid pointers (to finite timeouts) or kInfiniteTimeout (or 0) to denote the infinite timeout.
pub unsafe fn conn_net_info_set_timeout(info: *mut SConnNetInfo, timeout: *const STimeout) -> bool {
    if info.is_null() || timeout == kDefaultTimeout {
        return false;
    }
    if !timeout.is_null() {
        (*info).tmo = *timeout;
        (*info).timeout = &raw const (*info).tmo;
    } else {
        (*info).timeout = kInfiniteTimeout;
    }
    true
}

/// Destroy and deallocate "info" (if not NULL).
pub unsafe fn conn_net_info_destroy(info: *mut SConnNetInfo) {
    if !info.is_null() {
        free((*info).http_user_header.cast());
        free((*info).http_referer.cast());
        drop(Box::from_raw(info));
    }
}

/****************************************************************************
 * URL_Connect
 */

unsafe fn x_url_connect_error_return(sock: SOCK, status: EIO_Status) -> EIO_Status {
    if !sock.is_null() {
        sock_abort(sock);
        sock_close(sock);
    }
    status
}

/// Hit URL "http\[s\]://host\[:port\]/path?args" with the following request
/// (argument substitution is enclosed in angle brackets (not present in the actual request), and all optional parts shown in square brackets):
///
/// {CONNECT|GET|HEAD|POST|...} <path>\[?<args>\] HTTP/1.x\r\n
/// \[Content-Length: <content_length>\r\n\]
/// \[<user_header>\r\n\]
/// \r\n
///
/// On success, return eIO_Success and non-NULL handle of a socket via the last parameter. If "*sock" is not NULL, that connection is
/// re-used.
#[allow(clippy::too_many_arguments)]
pub unsafe fn url_connect_ex(
    host: *const c_char, port: u16, path: *const c_char, mut args: *const c_char, req_method: TReqMethod, mut content_length: usize,
    o_timeout: *const STimeout, rw_timeout: *const STimeout, user_hdr: *const c_char, extra_host: Option<&CStr>, flags: TSOCK_Flags,
    sock: *mut SOCK,
) -> EIO_Status {
    const NO_LENGTH: usize = usize::MAX;

    let mut x_req_meth = req_method & !eReqMethod_v1;
    let http = if req_method < eReqMethod_v1 { " HTTP/1.0\r\n" } else { " HTTP/1.1\r\n" };
    let mut args_len = if path.is_null() { 0 } else { strcspn(path, c"?#".as_ptr()) }; /*temp!*/
    let path_len = if path.is_null() {
        0
    } else if x_req_meth != eReqMethod_Connect && args.is_null() {
        args_len
    } else {
        strlen(path)
    };

    /* sanity checks */
    if host.is_null() || *host == 0 || path_len == 0 || args_len < path_len {
        CORE_LOG_X!(Connect_Util, 2, eLOG_Critical, "[URL_Connect]  Bad argument(s)");
        let s = *sock;
        *sock = null_mut();
        return x_url_connect_error_return(s, eIO_InvalidArg);
    }
    let s = *sock;
    *sock = null_mut();

    if *path.add(path_len) != 0 {
        /*NB: '?'/'#' && !args*/
        args = path.add(path_len + (*path.add(path_len) as u8 == b'?') as usize);
    }

    /* trim user_hdr */
    let mut user_hdr = cs(user_hdr);
    while let [first, rest @ ..] = user_hdr
        && isspace(*first as c_char)
    {
        user_hdr = rest;
    }
    while let [rest @ .., last] = user_hdr
        && isspace(*last as c_char)
    {
        user_hdr = rest;
    }

    let x_path = core::slice::from_raw_parts(path.cast::<u8>(), path_len);
    let url = |x_args: &[u8]| {
        STR!(
            "[URL_Connect; http", if flags & fSOCK_Secure != 0 { "s" } else { "" }, "://", cs(host),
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
        return x_url_connect_error_return(s, eIO_NotSupported);
    };

    let mut x_port = port;
    if x_req_meth != eReqMethod_Connect {
        if x_port == 0 {
            x_port = if flags & fSOCK_Secure != 0 { CONN_PORT_HTTPS } else { CONN_PORT_HTTP };
        }
        args_len = if args.is_null() { 0 } else { strcspn(args, c"#".as_ptr()) };
    } else {
        args_len = 0;
    }
    let x_args = if args_len != 0 { core::slice::from_raw_parts(args.cast::<u8>(), args_len) } else { b"" };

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
        hdr.extend(core::slice::from_raw_parts(args.cast::<u8>(), content_length));
    }

    let init = SSOCK_Init { data: &hdr, host: extra_host };
    let status;
    if !s.is_null() {
        /* re-use existing connection */
        status = sock_create_on_top_internal(s, sock, &init, flags);
        sock_close(s);
    } else {
        /* connect to HTTPD */
        status = sock_create_internal(host, x_port, o_timeout, sock, &init, flags);
        if !(*sock).is_null() {
            sock_disable_os_send_delay(*sock, true /*yes,disable*/);
        }
    }

    if status != eIO_Success {
        let timeout = if status == eIO_Timeout && !o_timeout.is_null() {
            format!("[{}.{:06}]", (*o_timeout).usec / 1000000 + (*o_timeout).sec, (*o_timeout).usec % 1000000)
        } else {
            String::new()
        };
        let what = if s.is_null() { "connect" } else { "use connection" };
        CORE_LOG_X!(Connect_Util, 7, eLOG_Error, url(x_args), " Failed to ", what, ": ", io_status_str(status), timeout);
    } else {
        sock_set_timeout(*sock, eIO_ReadWrite, rw_timeout);
    }
    status
}

/****************************************************************************
 * StripToPattern()
 */

/// what: eIO_Read | eIO_Write (to pushback)
type FDoIO = unsafe fn(stream: *mut c_void, buf: *mut c_void, size: usize, n_read: *mut usize, what: EIO_Event) -> EIO_Status;

unsafe fn s_strip_to_pattern(stream: *mut c_void, io_func: FDoIO, pattern: &[u8], discard: *mut BUF, n_discarded: *mut usize) -> EIO_Status {
    let mut n = 0;
    let mut retval = eIO_Success;
    if !n_discarded.is_null() {
        *n_discarded = 0;
    }
    if stream.is_null() {
        return eIO_InvalidArg;
    }

    /* allocate a temporary read buffer */
    let mut buf = vec![0u8; 4096.max(pattern.len() * 2)];
    if pattern.is_empty() {
        /* read/discard until EOF */
        loop {
            let mut status = io_func(stream, buf.as_mut_ptr().cast(), buf.len(), &mut n, eIO_Read);
            if n == 0 {
                retval = status;
                break;
            }
            if !discard.is_null() && !buf_write(discard, buf.as_ptr().cast(), n) {
                status = eIO_Unknown;
            }
            if !n_discarded.is_null() {
                *n_discarded += n;
            }
            if status != eIO_Success {
                retval = status;
                break;
            }
        }
        return retval;
    }

    /* pattern search case */
    let pattern_size = pattern.len() - 1;
    let mut n_read = 0;
    loop {
        /* read; search for the pattern; store/count the discarded data */
        let mut x_read = 0;
        let mut status = io_func(stream, buf.as_mut_ptr().add(n_read).cast(), buf.len() - n_read, &mut x_read, eIO_Read);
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
                if !discard.is_null() && !buf_write(discard, buf.as_ptr().add(n_read).cast(), x_discarded - n_read) {
                    retval = eIO_Unknown;
                }
                if !n_discarded.is_null() {
                    *n_discarded += x_discarded - n_read;
                }
                /* return the unused portion to the stream */
                status = io_func(stream, buf.as_mut_ptr().add(x_discarded).cast(), n_stored - x_discarded, null_mut(), eIO_Write);
                if retval == eIO_Success {
                    retval = status;
                }
                break;
            }
        }

        /* pattern still not found */
        if !n_discarded.is_null() {
            *n_discarded += x_read;
        }
        if !discard.is_null() && !buf_write(discard, buf.as_ptr().add(n_read).cast(), x_read) {
            retval = eIO_Unknown;
            break;
        }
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

unsafe fn s_sock_io(stream: *mut c_void, buf: *mut c_void, size: usize, n_read: *mut usize, what: EIO_Event) -> EIO_Status {
    match what {
        eIO_Read => sock_read(stream.cast(), buf, size, n_read, eIO_ReadPlain),
        _ => sock_pushback(stream.cast(), buf, size),
    }
}

/// Discard all input data before (and including) the first occurrence of "pattern". If "discard" is not NULL then add the stripped data to
/// it. If "n_discarded" is not NULL then "*n_discarded" will return the number of actually stripped bytes.
pub unsafe fn sock_strip_to_pattern(sock: SOCK, pattern: &[u8], discard: *mut BUF, n_discarded: *mut usize) -> EIO_Status {
    s_strip_to_pattern(sock.cast(), s_sock_io, pattern, discard, n_discarded)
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

/// Write to "buf": "Content-Type: <type>/<subtype>\[-<encoding>\]\r\n". Return NULL if it doesn't fit or is undefined.
pub unsafe fn mime_compose_content_type_ex(mut type_: EMIME_Type, mut subtype: EMIME_SubType, mut encoding: EMIME_Encoding, buf: *mut c_char, bufsize: usize) -> *mut c_char {
    *buf = 0;
    if type_ == eMIME_T_Undefined || subtype == eMIME_Undefined {
        return null_mut();
    }
    type_ = type_.min(eMIME_T_Unknown);
    subtype = subtype.min(eMIME_Unknown);
    encoding = encoding.min(eENCOD_Unknown);

    let x_encoding = kMIME_Encoding[encoding as usize];
    let dash = if x_encoding.is_empty() { "" } else { "-" };
    let x_buf = format!("Content-Type: {}/{}{dash}{x_encoding}\r\n", kMIME_Type[type_ as usize], kMIME_SubType[subtype as usize]);
    if x_buf.len() >= bufsize {
        x_set(buf, &x_buf.as_bytes()[..bufsize - 1]);
        return null_mut();
    }
    x_set(buf, x_buf.as_bytes());
    buf
}

/// Parse the NCBI-specific content-type; the (case-insensitive) "str" can be in the following two formats:
///   Content-Type: <type>/x-<subtype>-<encoding>
///   <type>/x-<subtype>-<encoding>
pub unsafe fn mime_parse_content_type_ex(str: *const c_char, type_: &mut EMIME_Type, subtype: &mut EMIME_SubType, encoding: &mut EMIME_Encoding) -> bool {
    *type_ = eMIME_T_Undefined;
    *subtype = eMIME_Undefined;
    *encoding = eENCOD_None;

    let x_buf = cs(str).to_ascii_lowercase();
    let mut x_type = x_buf.trim_ascii_start();
    if let Some(rest) = x_type.strip_prefix(b"content-type:")
        && !rest.trim_ascii_start().is_empty()
    {
        x_type = rest.trim_ascii_start();
    }
    let end = x_type.iter().position(|&c| isspace(c as c_char)).unwrap_or(x_type.len());
    x_type = &x_type[..end];
    let Some(slash) = x_type.iter().position(|&c| c == b'/') else {
        return false;
    };
    let mut x_subtype = &x_type[slash + 1..];
    x_type = &x_type[..slash];

    let find = |names: &[&str], name: &[u8]| names.iter().position(|n| n.as_bytes() == name).unwrap_or(names.len() - 1) as i32;
    *type_ = find(&kMIME_Type, x_type);

    for i in 1..=eENCOD_Unknown {
        if let Some(rest) = x_subtype.strip_suffix(kMIME_Encoding[i as usize].as_bytes())
            && let Some(rest) = rest.strip_suffix(b"-")
        {
            *encoding = if i == eENCOD_Unknown { eENCOD_None } else { i };
            x_subtype = rest;
            break;
        }
    }

    *subtype = find(&kMIME_SubType, x_subtype);
    true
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
