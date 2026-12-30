//! connect/ncbi_server_info: NCBI server meta-address info: a line such as "HTTP_POST 1.2.3.4:80 /path?args B=1.0 L=no" and back
//!
//! Server-info storage model:
//!   SSERV_Info's basic fields are stored per the structure;
//!   SSERV_Info::u is the last "fixed" field;
//!   SSERV_Info::u's string parameters are stored contiguously following the
//!                 "fixed" area (SSERV_Ops::SizeOf() returns the size of the
//!                 type-dependent "u" plus all the string parameters);
//!   SSERV_Info::vhost (if non-zero) is stored past the parameters (+'\0');
//!   SSERV_Info::extra defines the size of "extra" opaque bytes (which may be
//!                 used to keep private information) that follow vhost (or the
//!                 SSERV_Info::u's block if vhost is empty), zero means none;
//!   SERV_SizeOfInfo() returns the size that includes all of the above.
//! Service name may be stored right past the entire info, contiguously.
use super::ncbi_ansi_ext::*;
use super::ncbi_connutil::*;
use super::ncbi_ipv6::*;
use super::ncbi_priv::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use core::ffi::{c_char, c_ulong, c_void};
use core::ptr::{null, null_mut};

const MAX_IP_ADDR_LEN: usize = 80; /*IPv6 friendly*/

pub const SERV_DEFAULT_ALGO: TSERV_Algo = eSERV_Regular;
pub const SERV_MINIMAL_RATE: f64 = 0.001;
pub const SERV_MAXIMAL_RATE: f64 = 100000.0;
pub const SERV_MINIMAL_BONUS: f64 = 0.01;
pub const SERV_MAXIMAL_BONUS: f64 = 100.0;

/// Server types
pub type ESERV_Type = u32;
pub const fSERV_Any: ESERV_Type = 0;
pub const fSERV_Ncbid: ESERV_Type = 0x01;
pub const fSERV_Standalone: ESERV_Type = 0x02;
pub const fSERV_HttpGet: ESERV_Type = 0x04;
pub const fSERV_HttpPost: ESERV_Type = 0x08;
pub const fSERV_Http: ESERV_Type = fSERV_HttpGet | fSERV_HttpPost;
pub const fSERV_Firewall: ESERV_Type = 0x10;
pub const fSERV_Dns: ESERV_Type = 0x20;

const SERV_VHOSTABLE: ESERV_Type = /*fSERV_Ncbid |*/ fSERV_Http | fSERV_Standalone;

/// Algorithm to be used for service selection
pub type TSERV_Algo = u8;
pub const eSERV_Regular: TSERV_Algo = 0;
pub const eSERV_Blast: TSERV_Algo = 1;

/// Mode specification
pub type TSERV_Mode = u8;
/// allows keep-alive (dedicated)
pub const fSERV_Stateful: TSERV_Mode = 1;
/// server to use secure protocol
pub const fSERV_Secure: TSERV_Mode = 2;

/// Locality specification
pub type TSERV_Site = u8;
/// accessed only locally
pub const fSERV_Local: TSERV_Site = 1;
/// not accessible from outside
pub const fSERV_Private: TSERV_Site = 2;
/// accessible across zones
pub const fSERV_Interzone: TSERV_Site = 4;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_NcbidInfo {
    /// offset to CGI-like args
    pub args: TNCBI_Size,
}
pub unsafe fn SERV_NCBID_ARGS(ui: *const SSERV_NcbidInfo) -> *mut c_char {
    ui.cast::<c_char>().add((*ui).args as usize).cast_mut()
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_StandaloneInfo {
    /// structs may not be empty
    pub _pad: c_char,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_HttpInfo {
    /// offset to URL-style path
    pub path: TNCBI_Size,
    /// offset to query/fragment
    pub args: TNCBI_Size,
}
pub unsafe fn SERV_HTTP_PATH(ui: *const SSERV_HttpInfo) -> *mut c_char {
    ui.cast::<c_char>().add((*ui).path as usize).cast_mut()
}
pub unsafe fn SERV_HTTP_ARGS(ui: *const SSERV_HttpInfo) -> *mut c_char {
    ui.cast::<c_char>().add((*ui).args as usize).cast_mut()
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_FirewallInfo {
    /// type of original server
    pub type_: ESERV_Type,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_DnsInfo {
    /// name presence flag
    pub name: u8,
}

/// Generic NCBI server meta-address
#[repr(C)]
#[derive(Clone, Copy)]
pub union USERV_Info {
    pub ncbid: SSERV_NcbidInfo,
    pub standalone: SSERV_StandaloneInfo,
    pub http: SSERV_HttpInfo,
    pub firewall: SSERV_FirewallInfo,
    pub dns: SSERV_DnsInfo,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSERV_Info {
    /// type of server
    pub type_: ESERV_Type,
    /// host the server running on, network b.o.
    pub host: u32,
    /// port the server running on, host b.o.
    pub port: u16,
    /// mode of operation (stateful, secure)
    pub mode: TSERV_Mode,
    /// zone locality and visibility
    pub site: TSERV_Site,
    /// relaxation/expiration time (as of calling)
    pub time: TNCBI_Time,
    /// bonus coefficient for server run locally
    pub coef: f64,
    /// rate of the server
    pub rate: f64,
    /// type,
    pub mime_t: EMIME_Type,
    ///     subtype,
    pub mime_s: EMIME_SubType,
    ///         and encoding for content-type
    pub mime_e: EMIME_Encoding,
    /// algorithm for selection of server
    pub algo: TSERV_Algo,
    /// IPv6 address (if any)
    pub addr: TNCBI_IPv6Addr,
    /// size of the vhost name (if any)
    pub vhost: u8,
    /// size of the extra information (if any)
    pub extra: u16,
    /// server type-specific data/params
    pub u: USERV_Info,
}

/*****************************************************************************
 *  Attributes for the different server types::  Interface
 */

/// Table of operations: req = required; opt = optional
struct SSERV_Ops {
    Read: unsafe fn(str: *mut *const c_char, add: usize) -> *mut SSERV_Info,
    Write: unsafe fn(reserve: usize, u: *const USERV_Info) -> *mut c_char,
    Equal: Option<unsafe fn(u1: *const USERV_Info, u2: *const USERV_Info) -> bool>,
    SizeOf: unsafe fn(u: *const USERV_Info) -> usize,
}

/// Attributes
struct SSERV_Attr {
    type_: ESERV_Type,
    tag: &'static core::ffi::CStr,
    ops: SSERV_Ops,
}

/// Flags: to be removed, backward compatibility only
/// must be ordered longer-to-shorter
static kFlags: [(&core::ffi::CStr, TSERV_Algo, TSERV_Site); 4] =
    [(c"RegularInter", eSERV_Regular, fSERV_Interzone), (c"BlastInter", eSERV_Blast, fSERV_Interzone), (c"Regular", eSERV_Regular, 0), (c"Blast", eSERV_Blast, 0)];

/// Return verbal representation of the server type
pub unsafe fn serv_type_str(type_: ESERV_Type) -> *const c_char {
    match s_get_attr_by_type(type_) {
        Some(attr) => attr.tag.as_ptr(),
        None => c"".as_ptr(),
    }
}

/// Read verbal representation of the server type; return the pointer past it, or NULL
pub unsafe fn serv_read_type(str: *const c_char, type_: *mut ESERV_Type) -> *const c_char {
    let Some(attr) = s_get_attr_by_tag(str) else {
        return null();
    };
    *type_ = attr.type_;
    str.add(attr.tag.count_bytes())
}

/*****************************************************************************
 *  Generic methods based on the server info's virtual functions
 */

/// Dump server info to a string.
/// Assign `info` parameters to a string (allocated).
pub unsafe fn serv_write_info(info: *const SSERV_Info) -> *mut c_char {
    let yn = |no: bool| if no { c"no".as_ptr() } else { c"yes".as_ptr() };
    let mut c_t = [0 as c_char; CONN_CONTENT_TYPE_LEN + 1];

    let Some(attr) = s_get_attr_by_type((*info).type_) else {
        return null_mut();
    };
    if (*info).type_ != fSERV_Dns && !mime_compose_content_type_ex((*info).mime_t, (*info).mime_s, (*info).mime_e, c_t.as_mut_ptr(), c_t.len()).is_null() {
        let len = libc::strlen(c_t.as_ptr());
        c_t[len - 2] = 0;
        let p = libc::strchr(c_t.as_ptr(), b' ' as i32).add(1);
        libc::memmove(c_t.as_mut_ptr().cast(), p.cast(), libc::strlen(p) + 1);
    } else {
        c_t[0] = 0;
    }
    let len = attr.tag.count_bytes();
    let reserve = len + 1 + MAX_IP_ADDR_LEN + 1+5/*port*/ + 1+12/*algo*/
        + 1+9/*coef*/ + 3+libc::strlen(c_t.as_ptr())/*cont.type*/ + 3*(1+5)/*site*/
        + 1+14/*rate*/ + 2*(1+5)/*mode*/ + 1+12/*time*/ + 2*(1+5)/*$,X*/
        + 3+(*info).vhost as usize
        + 1/*EOL*/;
    /* write server-specific info */
    let str = (attr.ops.Write)(reserve, &(*info).u);
    if !str.is_null() {
        let mut s = str;

        core::ptr::copy_nonoverlapping(attr.tag.as_ptr(), s, len);
        s = s.add(len);
        *s = b' ' as c_char;
        s = s.add(1);
        if (*info).host == sock_host_to_net_long(u32::MAX) {
            let ipv6 = !ncbi_is_ipv4(&(*info).addr) && (*info).port != 0;
            if ipv6 {
                *s = b'[' as c_char;
                s = s.add(1);
            }
            s = ncbi_addr_to_string(s, MAX_IP_ADDR_LEN, &(*info).addr);
            if s.is_null() {
                libc::free(str.cast());
                return null_mut();
            }
            if ipv6 {
                *s = b']' as c_char;
                s = s.add(1);
            }
            if (*info).port != 0 {
                s = s.add(libc::sprintf(s, c":%hu".as_ptr(), (*info).port as u32) as usize);
            }
        } else {
            s = s.add(sock_host_port_to_string((*info).host, (*info).port, s, reserve));
        }
        let n = libc::strlen(str.add(reserve));
        if n != 0 {
            *s = b' ' as c_char;
            s = s.add(1);
            libc::memmove(s.cast(), str.add(reserve).cast(), n + 1);
            s = str.add(libc::strlen(str));
        }
        if (*info).algo != eSERV_Regular {
            libc::strcpy(s, c" A=B".as_ptr());
            s = s.add(4);
        }
        if (*info).coef != 0.0 {
            s = ncbi_simple_ftoa(libc::strcpy(s, c" B=".as_ptr()).add(3), (*info).coef, 2);
        }
        if c_t[0] != 0 {
            s = s.add(libc::sprintf(s, c" C=%s".as_ptr(), c_t.as_ptr()) as usize);
        }
        if (*info).vhost != 0 {
            let size = (attr.ops.SizeOf)(&(*info).u);
            let vhost = (&raw const (*info).u).cast::<c_char>().add(size);
            s = s.add(libc::sprintf(s, c" H=%.*s".as_ptr(), (*info).vhost as i32, vhost) as usize);
        }
        s = s.add(libc::sprintf(s, c" L=%s".as_ptr(), yn((*info).site & fSERV_Local == 0)) as usize);
        if (*info).type_ != fSERV_Dns && (*info).site & fSERV_Private != 0 {
            s = s.add(libc::sprintf(s, c" P=yes".as_ptr()) as usize);
        }
        s = ncbi_simple_ftoa(libc::strcpy(s, c" R=".as_ptr()).add(3), (*info).rate, if (*info).rate.abs() < 0.01 { 3 } else { 2 });
        if (*info).type_ & fSERV_Http == 0 && (*info).type_ != fSERV_Dns {
            s = s.add(libc::sprintf(s, c" S=%s".as_ptr(), yn((*info).mode & fSERV_Stateful == 0)) as usize);
        }
        if (*info).type_ != fSERV_Dns && (*info).mode & fSERV_Secure != 0 {
            s = s.add(libc::sprintf(s, c" $=yes".as_ptr()) as usize);
        }
        if (*info).time != 0 {
            s = s.add(libc::sprintf(s, c" T=%lu".as_ptr(), (*info).time as c_ulong) as usize);
        }
        if (*info).site & fSERV_Interzone != 0 {
            libc::sprintf(s, c" X=yes".as_ptr());
        }
    }
    str
}

/// Server specification consists of the following: TYPE [host][:port] [server-specific_parameters] [tags]
pub unsafe fn serv_read_info_ex(mut str: *const c_char, name: *const c_char, lazy: bool) -> *mut SSERV_Info {
    let mut vhost;
    let mut host = 0u32; /* network byte order       */
    let mut port = 0u16; /* host (native) byte order */
    let mut addr = TNCBI_IPv6Addr::default();
    let mut type_ = 0;
    let mut len;

    /* detect server type */
    str = serv_read_type(str, &mut type_);
    if str.is_null() || (*str != 0 && !isspace(*str)) {
        return null_mut();
    }
    /* NB: "str" guarantees there is a non-NULL attr */
    let attr = s_get_attr_by_type(type_).unwrap();
    while *str != 0 && isspace(*str) {
        str = str.add(1);
    }

    /* read optional connection point */
    vhost = null();
    len = 0;
    if *str != 0 && (*str as u8 == b':' || *str as u8 == b'[' || !(*str as u8).is_ascii_punctuation()) {
        let mut end = str;
        while *end != 0 && !isspace(*end) {
            end = end.add(1);
        }
        len = end.offset_from(str) as usize;

        if !(*str as u8 == b':' || *str as u8 == b'[') {
            if libc::strcspn(str, c"=".as_ptr()) >= len {
                for f in &kFlags {
                    if len == f.0.count_bytes() && libc::strncasecmp(str, f.0.as_ptr(), len) == 0 {
                        end = null();
                        break;
                    }
                }
            } else {
                end = null();
            }
        }
        if !end.is_null() {
            let mut ipv6 = *str as u8 == b'[' && len > 2;
            let mut tmp = ncbi_ip_to_addr(&mut addr, str.add(usize::from(ipv6)), len - usize::from(ipv6));
            if !tmp.is_null()
                && (!ipv6 || {
                    let c = *tmp as u8;
                    tmp = tmp.add(1);
                    c == b']' && *tmp as u8 == b':'
                })
            {
                if tmp != end && *tmp as u8 != b':' {
                    return null_mut();
                }
                str = tmp;
                ipv6 = true;
                vhost = null();
            } else if *str as u8 == b'[' {
                /* not a valid IP(v4/v6) address */
                return null_mut();
            } else {
                vhost = if attr.type_ & SERV_VHOSTABLE != 0 { str } else { null() };
            }
            if str == end {
                port = 0; /*NB: "ipv6" case only*/
            } else {
                str = sock_string_to_host_port_ex(str, &mut host, &mut port, lazy);
                if str.is_null() || str != end {
                    return null_mut();
                } else if !lazy && host == sock_host_to_net_long(u32::MAX) {
                    vhost = null();
                }
            }
            if !ipv6 {
                ncbi_ipv4_to_ipv6(&mut addr, host, 0);
            } else if ncbi_is_ipv4(&addr) {
                host = ncbi_ipv6_to_ipv4(&addr, 0);
            } else {
                host = sock_host_to_net_long(u32::MAX);
            }
            while *str != 0 && isspace(*str) {
                str = str.add(1);
            }
            if !vhost.is_null() {
                /*NB: NcbiIPToAddr() can parse full-quad IPv4, so !vhost*/
                let mut dot = false;
                len = 0;
                while len < end.offset_from(vhost) as usize {
                    if *vhost.add(len) as u8 == b':' {
                        break;
                    }
                    if *vhost.add(len) as u8 == b'.' {
                        dot = true;
                    }
                    len += 1;
                }
                if 1 < len && len <= CONN_HOST_LEN && dot {
                    let tmp = x_strndup(vhost, len);
                    if !tmp.is_null() {
                        if sock_isip(tmp) {
                            /*NB: very unlikely*/
                            vhost = null();
                        }
                        libc::free(tmp.cast());
                    } else {
                        vhost = null();
                    }
                } else {
                    vhost = null();
                }
            }
        } else {
            len = 0;
        }
    }
    if port == 0 && attr.type_ == fSERV_Standalone {
        return null_mut();
    }

    /* read server-specific info according to the detected type... */
    let mut info = (attr.ops.Read)(
        &mut str,
        (if attr.type_ & SERV_VHOSTABLE != 0 { CONN_HOST_LEN + 1 } else { 0 }) + if !name.is_null() { libc::strlen(name) + 1 } else { 0 },
    );
    if info.is_null() {
        return null_mut();
    }
    (*info).host = host;
    (*info).port = port;
    (*info).addr = addr;
    let (mut algo, mut coef, mut mime, mut locl, mut priv_, mut rate) = (false, false, false, false, false, false);
    let (mut sful, mut secu, mut time, mut cros, mut vh) = (false, false, false, false, false);

    /// Reads "yes" or "no", and sets or clears the bit; returns the string past it
    unsafe fn yes_no(str: *const c_char, bits: &mut u8, bit: u8) -> *const c_char {
        let mut s = [0 as c_char; 4];
        let mut n = 0i32;
        if libc::sscanf(str, c"%3s%n".as_ptr(), s.as_mut_ptr(), &mut n) >= 1 {
            if libc::strcasecmp(s.as_ptr(), c"YES".as_ptr()) == 0 {
                *bits |= bit;
                return str.add(n as usize);
            } else if libc::strcasecmp(s.as_ptr(), c"NO".as_ptr()) == 0 {
                *bits &= !bit;
                return str.add(n as usize);
            }
        }
        str
    }

    /* ...continue reading server info: optional tags */
    while *str != 0 && isspace(*str) {
        str = str.add(1);
    }
    while *str != 0 {
        if *str.add(1) as u8 == b'=' && *str.add(2) != 0 && !isspace(*str.add(2)) {
            let mut e: *mut c_char = null_mut();

            let tag = (*str as u8).to_ascii_uppercase();
            str = str.add(1);
            match tag {
                b'A' if !algo => {
                    algo = true;
                    str = str.add(1);
                    match *str as u8 {
                        b'B' => {
                            (*info).algo = eSERV_Blast;
                            str = str.add(1);
                        }
                        b'R' => {
                            (*info).algo = eSERV_Regular;
                            str = str.add(1);
                        }
                        _ => {}
                    }
                }
                b'B' if !coef => {
                    coef = true;
                    str = str.add(1);
                    let mut d = ncbi_simple_atof(str, &mut e);
                    if e.cast_const() > str {
                        if d.abs() < SERV_MINIMAL_BONUS / 2.0 {
                            d = 0.0;
                        } else if d.abs() < SERV_MINIMAL_BONUS {
                            d = if d < 0.0 { -SERV_MINIMAL_BONUS } else { SERV_MINIMAL_BONUS };
                        } else if d.abs() > SERV_MAXIMAL_BONUS {
                            d = if d < 0.0 { -SERV_MAXIMAL_BONUS } else { SERV_MAXIMAL_BONUS };
                        }
                        (*info).coef = d;
                        str = e;
                    }
                }
                b'C' if !mime && type_ != fSERV_Dns => {
                    mime = true;
                    str = str.add(1);
                    let (mut mime_t, mut mime_s, mut mime_e) = (0, 0, 0);
                    if mime_parse_content_type_ex(str, &mut mime_t, &mut mime_s, &mut mime_e) {
                        (*info).mime_t = mime_t;
                        (*info).mime_s = mime_s;
                        (*info).mime_e = mime_e;
                        /* skip the entire token */
                        while *str != 0 && !isspace(*str) {
                            str = str.add(1);
                        }
                    }
                }
                b'H' if !vh && (*info).type_ & SERV_VHOSTABLE != 0 => {
                    vh = true;
                    str = str.add(1);
                    vhost = str;
                    len = 0;
                    while *vhost.add(len) != 0 {
                        if isspace(*vhost.add(len)) || len > CONN_HOST_LEN {
                            break;
                        }
                        len += 1;
                    }
                    if len <= CONN_HOST_LEN {
                        str = vhost.add(len);
                        if len == 2 && *vhost as u8 == b'\'' && *vhost.add(1) as u8 == b'\'' {
                            vhost = null();
                        }
                    }
                }
                b'L' if !locl => {
                    locl = true;
                    str = yes_no(str.add(1), &mut (*info).site, fSERV_Local);
                }
                b'P' if !priv_ && type_ != fSERV_Dns => {
                    priv_ = true;
                    str = yes_no(str.add(1), &mut (*info).site, fSERV_Private);
                }
                b'R' if !rate => {
                    rate = true;
                    str = str.add(1);
                    let mut d = ncbi_simple_atof(str, &mut e);
                    if e.cast_const() > str {
                        if d.abs() < SERV_MINIMAL_RATE / 2.0 {
                            d = 0.0;
                        } else if d.abs() < SERV_MINIMAL_RATE {
                            d = if d < 0.0 { -SERV_MINIMAL_RATE } else { SERV_MINIMAL_RATE };
                        } else if d.abs() > SERV_MAXIMAL_RATE {
                            d = if d < 0.0 { -SERV_MAXIMAL_RATE } else { SERV_MAXIMAL_RATE };
                        }
                        (*info).rate = d;
                        str = e;
                    }
                }
                b'S' if !(sful || type_ == fSERV_Dns || type_ & fSERV_Http != 0) => {
                    sful = true;
                    str = yes_no(str.add(1), &mut (*info).mode, fSERV_Stateful);
                }
                b'$' if !secu && type_ != fSERV_Dns => {
                    secu = true;
                    str = yes_no(str.add(1), &mut (*info).mode, fSERV_Secure);
                }
                b'T' if !time => {
                    time = true;
                    str = str.add(1);
                    let mut t: c_ulong = 0;
                    let mut n = 0i32;
                    if libc::sscanf(str, c"%lu%n".as_ptr(), &mut t, &mut n) >= 1 {
                        (*info).time = t as TNCBI_Time;
                        str = str.add(n as usize);
                    }
                }
                b'X' if !cros => {
                    cros = true;
                    str = yes_no(str.add(1), &mut (*info).site, fSERV_Interzone);
                }
                _ => {}
            }
        } else if !algo {
            algo = true;
            for f in &kFlags {
                let flen = f.0.count_bytes();
                if libc::strncasecmp(str, f.0.as_ptr(), flen) == 0 {
                    if f.2 != 0 {
                        if cros {
                            break;
                        }
                        cros = true;
                        (*info).site |= f.2;
                    }
                    (*info).algo = f.1;
                    str = str.add(flen);
                    break;
                }
            }
        } else {
            break;
        }
        if *str != 0 && !isspace(*str) {
            break;
        }
        while *str != 0 && isspace(*str) {
            str = str.add(1);
        }
    }

    if *str == 0 && (!vh || (*info).mode & fSERV_Secure != 0 || (*info).type_ & fSERV_Http != 0) {
        if !vh && !((*info).mode & fSERV_Secure != 0 || (*info).type_ & fSERV_Http != 0) {
            vhost = null();
        }
        if !vhost.is_null() {
            strncpy0((&raw mut (*info).u).cast::<c_char>().add((attr.ops.SizeOf)(&(*info).u)), vhost, len);
            (*info).vhost = len as u8;
        }
        if !name.is_null() {
            libc::strcpy(info.cast::<c_char>().add(serv_size_of_info(info)), name);
            if (*info).type_ == fSERV_Dns {
                (*info).u.dns.name = 1;
            }
        } else if (*info).type_ == fSERV_Dns {
            (*info).u.dns.name = 0;
        }
        if (*info).port == 0 && ((*info).type_ == fSERV_Ncbid || (*info).type_ & fSERV_Http != 0) {
            (*info).port = if secu { CONN_PORT_HTTPS } else { CONN_PORT_HTTP };
        }
    } else {
        libc::free(info.cast());
        info = null_mut();
    }
    info
}

pub unsafe fn serv_read_info(str: *const c_char) -> *mut SSERV_Info {
    serv_read_info_ex(str, null(), false)
}

/// Make (a free()'able) copy of a server info.
pub unsafe fn serv_copy_info_ex(orig: *const SSERV_Info, name: *const c_char) -> *mut SSERV_Info {
    let size = serv_size_of_info(orig);
    if size == 0 {
        return null_mut();
    }
    let nlen = if !name.is_null() { libc::strlen(name) + 1 } else { 0 };
    let info: *mut SSERV_Info = libc::malloc(size + nlen).cast();
    if !info.is_null() {
        core::ptr::copy_nonoverlapping(orig.cast::<u8>(), info.cast(), size);
        if !name.is_null() {
            core::ptr::copy_nonoverlapping(name, info.cast::<c_char>().add(size), nlen);
            if (*orig).type_ == fSERV_Dns {
                (*info).u.dns.name = 1;
            }
        } else if (*orig).type_ == fSERV_Dns {
            (*info).u.dns.name = 0;
        }
    }
    info
}

pub unsafe fn serv_copy_info(orig: *const SSERV_Info) -> *mut SSERV_Info {
    serv_copy_info_ex(orig, null())
}

pub unsafe fn serv_name_of_info(info: *const SSERV_Info) -> *const c_char {
    if info.is_null() {
        null()
    } else if (*info).type_ != fSERV_Dns || (*info).u.dns.name != 0 {
        info.cast::<c_char>().add(serv_size_of_info(info))
    } else {
        c"".as_ptr()
    }
}

/// Return an actual size (in bytes) the server info occupies (to be used for copying info structures in whole).
pub unsafe fn serv_size_of_info(info: *const SSERV_Info) -> usize {
    if info.is_null() {
        return 0;
    }
    match s_get_attr_by_type((*info).type_) {
        Some(attr) => {
            size_of::<SSERV_Info>() - size_of::<USERV_Info>()
                + (attr.ops.SizeOf)(&(*info).u)
                + (if (*info).vhost != 0 { (*info).vhost as usize + 1 } else { 0 })
                + (*info).extra as usize
        }
        None => 0,
    }
}

/// Return true if two server infos are equal.
pub unsafe fn serv_equal_info(i1: *const SSERV_Info, i2: *const SSERV_Info) -> bool {
    /* NB: IPv6 address causes the "host" field to be INADDR_NONE(-1) */
    if (*i1).type_ != (*i2).type_ || (*i1).host != (*i2).host || (*i1).port != (*i2).port {
        return false;
    }
    if !ncbi_is_empty_ipv6(&(*i1).addr) && !ncbi_is_empty_ipv6(&(*i2).addr) && (*i1).addr != (*i2).addr {
        return false;
    }
    let Some(attr) = s_get_attr_by_type((*i1).type_ /*==i2->type*/) else {
        return false;
    };
    match attr.ops.Equal {
        Some(equal) => equal(&(*i1).u, &(*i2).u),
        None => true,
    }
}

/// Virtual host name, or NULL
pub unsafe fn serv_host_of_info(info: *const SSERV_Info) -> *const c_char {
    if (*info).vhost == 0 {
        return null();
    }
    match s_get_attr_by_type((*info).type_) {
        Some(attr) => (&raw const (*info).u).cast::<c_char>().add((attr.ops.SizeOf)(&(*info).u)),
        None => null(),
    }
}

/// Constructor's common part: all fields but `u`
unsafe fn x_create_info(type_: ESERV_Type, host: u32, port: u16, add: usize) -> *mut SSERV_Info {
    let info: *mut SSERV_Info = libc::malloc(size_of::<SSERV_Info>() + add).cast();
    if !info.is_null() {
        info.cast::<c_void>().write_bytes(0, size_of::<SSERV_Info>());
        (*info).type_ = type_;
        (*info).host = host;
        (*info).port = port;
        (*info).mode = 0;
        (*info).site = fSERV_Local;
        (*info).time = 0;
        (*info).coef = 0.0;
        (*info).rate = 0.0;
        (*info).mime_t = eMIME_T_Undefined;
        (*info).mime_s = eMIME_Undefined;
        (*info).mime_e = eENCOD_None;
        (*info).algo = SERV_DEFAULT_ALGO;
        (*info).vhost = 0;
        (*info).extra = 0;
    }
    info
}

/*****************************************************************************
 *  NCBID::   constructor and virtual functions
 */

unsafe fn s_ncbid_write(reserve: usize, u: *const USERV_Info) -> *mut c_char {
    let args = SERV_NCBID_ARGS(&(*u).ncbid);
    let str: *mut c_char = libc::malloc(reserve + libc::strlen(args) + 3).cast();

    if !str.is_null() {
        libc::strcpy(str.add(reserve), if *args != 0 { args } else { c"''".as_ptr() });
    }
    str
}

unsafe fn s_ncbid_read(str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    let mut args = null_mut();
    let mut c = *str;
    while *c != 0 {
        if isspace(*c) {
            args = x_strndup(*str, c.offset_from(*str) as usize);
            if args.is_null() {
                return null_mut();
            }
            while *c != 0 && isspace(*c) {
                c = c.add(1);
            }
            break;
        }
        c = c.add(1);
    }
    let info = serv_create_ncbid_info_ex(0, 0, args, add);
    if !info.is_null() {
        *str = c;
    }
    libc::free(args.cast());
    info
}

unsafe fn s_ncbid_size_of(u: *const USERV_Info) -> usize {
    size_of::<SSERV_NcbidInfo>() + libc::strlen(SERV_NCBID_ARGS(&(*u).ncbid)) + 1
}

unsafe fn s_ncbid_equal(u1: *const USERV_Info, u2: *const USERV_Info) -> bool {
    libc::strcmp(SERV_NCBID_ARGS(&(*u1).ncbid), SERV_NCBID_ARGS(&(*u2).ncbid)) == 0
}

pub unsafe fn serv_create_ncbid_info_ex(host: u32, port: u16, mut args: *const c_char, mut add: usize) -> *mut SSERV_Info {
    let args_len;
    if args.is_null() {
        args_len = 1;
    } else if libc::strcmp(args, c"''".as_ptr() /*special case*/) == 0 {
        args_len = 1;
        args = null();
    } else {
        args_len = libc::strlen(args) + 1;
    }
    add += args_len;
    let info = x_create_info(fSERV_Ncbid, host, port, add);
    if !info.is_null() {
        (*info).u.ncbid.args = size_of::<SSERV_NcbidInfo>() as TNCBI_Size;
        core::ptr::copy_nonoverlapping(if !args.is_null() { args } else { c"".as_ptr() }, SERV_NCBID_ARGS(&raw const (*info).u.ncbid), args_len);
    }
    info
}

/*****************************************************************************
 *  STANDALONE::   constructor and virtual functions
 */

unsafe fn s_standalone_write(reserve: usize, _u: *const USERV_Info) -> *mut c_char {
    let str: *mut c_char = libc::malloc(reserve + 1).cast();

    if !str.is_null() {
        *str.add(reserve) = 0;
    }
    str
}

unsafe fn s_standalone_read(_str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    serv_create_standalone_info_ex(0, 0, add)
}

unsafe fn s_standalone_size_of(_u: *const USERV_Info) -> usize {
    size_of::<SSERV_StandaloneInfo>()
}

pub unsafe fn serv_create_standalone_info_ex(host: u32, port: u16, add: usize) -> *mut SSERV_Info {
    x_create_info(fSERV_Standalone, host, port, add)
}

/*****************************************************************************
 *  HTTP::   constructor and virtual functions
 */

unsafe fn s_http_write(reserve: usize, u: *const USERV_Info) -> *mut c_char {
    let info = &raw const (*u).http;
    let path = SERV_HTTP_PATH(info);
    let args = SERV_HTTP_ARGS(info);
    let str: *mut c_char = libc::malloc(reserve + libc::strlen(path) + libc::strlen(args) + 2).cast();
    if !str.is_null() {
        let n = libc::sprintf(str.add(reserve), c"%s".as_ptr(), path) as usize;
        if *args != 0 {
            let mark = if *args as u8 == b'#' { c"" } else { c"?" };
            libc::sprintf(str.add(reserve + n), c"%s%s".as_ptr(), mark.as_ptr(), args);
        }
    }
    str
}

unsafe fn s_http_any_read(type_: ESERV_Type, str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    if **str == 0 {
        return null_mut();
    }
    let mut c = *str;
    while !(*c == 0 || isspace(*c)) {
        c = c.add(1);
    }
    let path = x_strndup(*str, c.offset_from(*str) as usize);
    if path.is_null() {
        return null_mut();
    }
    while *c != 0 && isspace(*c) {
        c = c.add(1);
    }
    let mut args = libc::strchr(path, b'?' as i32);
    if !args.is_null() {
        *args = 0;
        args = args.add(1);
    }
    let info = serv_create_http_info_ex(type_, 0, 0, path, args, add);
    if !info.is_null() {
        *str = c;
    }
    libc::free(path.cast());
    info
}

unsafe fn s_http_get_read(str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    s_http_any_read(fSERV_HttpGet, str, add)
}

unsafe fn s_http_post_read(str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    s_http_any_read(fSERV_HttpPost, str, add)
}

unsafe fn s_http_read(str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    s_http_any_read(fSERV_Http, str, add)
}

unsafe fn s_http_size_of(u: *const USERV_Info) -> usize {
    let path = SERV_HTTP_PATH(&(*u).http);
    let args = SERV_HTTP_ARGS(&(*u).http);
    size_of::<SSERV_HttpInfo>() + args.add(libc::strlen(args) + 1).offset_from(path) as usize
}

unsafe fn s_http_equal(u1: *const USERV_Info, u2: *const USERV_Info) -> bool {
    libc::strcmp(SERV_HTTP_PATH(&(*u1).http), SERV_HTTP_PATH(&(*u2).http)) == 0 && libc::strcmp(SERV_HTTP_ARGS(&(*u1).http), SERV_HTTP_ARGS(&(*u2).http)) == 0
}

pub unsafe fn serv_create_http_info_ex(type_: ESERV_Type, host: u32, port: u16, path: *const c_char, args: *const c_char, mut add: usize) -> *mut SSERV_Info {
    if type_ & !fSERV_Http != 0 {
        return null_mut();
    }
    if path.is_null() || *path == 0 {
        return null_mut();
    }
    let path_len = libc::strlen(path) + 1;
    /* NB: have to use this for ABI compatibility */
    let args_len = if !args.is_null() && *args != 0 { libc::strlen(args) + 1 } else { 1 };
    add += path_len + args_len;
    let info = x_create_info(type_, host, port, add);
    if !info.is_null() {
        (*info).u.http.path = size_of::<SSERV_HttpInfo>() as TNCBI_Size;
        (*info).u.http.args = (size_of::<SSERV_HttpInfo>() + path_len) as TNCBI_Size;
        core::ptr::copy_nonoverlapping(path, SERV_HTTP_PATH(&raw const (*info).u.http), path_len);
        core::ptr::copy_nonoverlapping(if !args.is_null() { args } else { c"".as_ptr() }, SERV_HTTP_ARGS(&raw const (*info).u.http), args_len);
    }
    info
}

/*****************************************************************************
 *  FIREWALL::   constructor and virtual functions
 */

unsafe fn s_firewall_write(reserve: usize, u: *const USERV_Info) -> *mut c_char {
    let name = serv_type_str((*u).firewall.type_);
    let namelen = libc::strlen(name);
    let str: *mut c_char = libc::malloc(reserve + namelen + 1).cast();

    if !str.is_null() {
        libc::strcpy(str.add(reserve), name);
    }
    str
}

unsafe fn s_firewall_read(str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    let mut type_ = 0;
    let s = serv_read_type(*str, &mut type_);
    if s.is_null() {
        type_ = fSERV_Any;
    } else {
        *str = s;
    }
    serv_create_firewall_info_ex(0, 0, type_, add)
}

unsafe fn s_firewall_size_of(_u: *const USERV_Info) -> usize {
    size_of::<SSERV_FirewallInfo>()
}

unsafe fn s_firewall_equal(u1: *const USERV_Info, u2: *const USERV_Info) -> bool {
    (*u1).firewall.type_ == (*u2).firewall.type_
}

pub unsafe fn serv_create_firewall_info_ex(host: u32, port: u16, type_: ESERV_Type, add: usize) -> *mut SSERV_Info {
    let info = x_create_info(fSERV_Firewall, host, port, add);
    if !info.is_null() {
        (*info).u.firewall.type_ = type_;
    }
    info
}

/*****************************************************************************
 *  DNS::   constructor and virtual functions
 */

unsafe fn s_dns_write(reserve: usize, _u: *const USERV_Info) -> *mut c_char {
    s_standalone_write(reserve, _u)
}

unsafe fn s_dns_read(_str: *mut *const c_char, add: usize) -> *mut SSERV_Info {
    serv_create_dns_info_ex(0, add)
}

unsafe fn s_dns_size_of(_u: *const USERV_Info) -> usize {
    size_of::<SSERV_DnsInfo>()
}

pub unsafe fn serv_create_dns_info_ex(host: u32, add: usize) -> *mut SSERV_Info {
    x_create_info(fSERV_Dns, host, 0, add)
}

/*****************************************************************************
 *  Attributes for the different server types::  Implementation
 */

static kSERV_Attr: [SSERV_Attr; 7] = [
    SSERV_Attr { type_: fSERV_Ncbid, tag: c"NCBID", ops: SSERV_Ops { Read: s_ncbid_read, Write: s_ncbid_write, Equal: Some(s_ncbid_equal), SizeOf: s_ncbid_size_of } },
    SSERV_Attr { type_: fSERV_Standalone, tag: c"STANDALONE", ops: SSERV_Ops { Read: s_standalone_read, Write: s_standalone_write, Equal: None, SizeOf: s_standalone_size_of } },
    SSERV_Attr { type_: fSERV_HttpGet, tag: c"HTTP_GET", ops: SSERV_Ops { Read: s_http_get_read, Write: s_http_write, Equal: Some(s_http_equal), SizeOf: s_http_size_of } },
    SSERV_Attr { type_: fSERV_HttpPost, tag: c"HTTP_POST", ops: SSERV_Ops { Read: s_http_post_read, Write: s_http_write, Equal: Some(s_http_equal), SizeOf: s_http_size_of } },
    SSERV_Attr { type_: fSERV_Http, tag: c"HTTP", ops: SSERV_Ops { Read: s_http_read, Write: s_http_write, Equal: Some(s_http_equal), SizeOf: s_http_size_of } },
    SSERV_Attr { type_: fSERV_Firewall, tag: c"FIREWALL", ops: SSERV_Ops { Read: s_firewall_read, Write: s_firewall_write, Equal: Some(s_firewall_equal), SizeOf: s_firewall_size_of } },
    SSERV_Attr { type_: fSERV_Dns, tag: c"DNS", ops: SSERV_Ops { Read: s_dns_read, Write: s_dns_write, Equal: None, SizeOf: s_dns_size_of } },
];

fn s_get_attr_by_type(type_: ESERV_Type) -> Option<&'static SSERV_Attr> {
    kSERV_Attr.iter().find(|a| a.type_ == type_)
}

unsafe fn s_get_attr_by_tag(tag: *const c_char) -> Option<&'static SSERV_Attr> {
    if tag.is_null() {
        return None;
    }
    for a in &kSERV_Attr {
        let len = a.tag.count_bytes();
        if libc::strncasecmp(tag, a.tag.as_ptr(), len) == 0 && (*tag.add(len) == 0 || isspace(*tag.add(len))) {
            return Some(a);
        }
    }
    None
}
