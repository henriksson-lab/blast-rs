//! connect/ncbi_service: Top-level API to resolve NCBI service name to the server meta-address.
//!
//! Of the ways to find the servers of a service ("mappers") there are the two that work outside of NCBI's network: the list in the
//! configuration (`LOCAL`), and NCBI's dispatcher (`DISPD`). The daemon LBSMD only runs on NCBI's own computers, and is taken as not
//! running. LBDNS, LINKERD and NAMERD are off by default; if the configuration turns one on, that is an error.
//!
//! Left out is what BLAST never calls: masks for the names of services (`SERV_OpenP()`), and with them an affinity to an argument;
//! `SERV_GetInfo*()`, `SERV_Penalize*()`, `SERV_Rerate()`, `SERV_ServerPort()`, `SERV_SetImplicitServerType()`, `SERV_DoFastOpens()`, and
//! the information on the servers' computers (`HOST_INFO`), which only LBSMD has.
use super::ncbi_ansi_ext::*;
use super::ncbi_connutil::*;
use super::ncbi_core::*;
use super::ncbi_dispd::serv_dispd_open;
use super::ncbi_local::serv_local_open;
use super::ncbi_priv::*;
use super::ncbi_server_info::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use core::ffi::{CStr, c_char, c_void};
use core::ptr::{null, null_mut};
use libc::strcasecmp;
use std::ffi::CString;

/// Revision 7.0
const SERV_CLIENT_REVISION_MAJOR: u32 = 7;
const SERV_CLIENT_REVISION_MINOR: u32 = 0;

/* Special values for "preferred_host" parameter. */
pub const SERV_LOCALHOST: u32 = u32::MAX;
pub const SERV_ANYHOST: u32 = 0;

/* ESERV_TypeSpecial: Special "type" bit values that may be combined with server types. */
/// Server type mask
pub const fSERV_All: TSERV_Type = 0x00007FFF;
/// Stateless servers only
pub const fSERV_Stateless: TSERV_Type = 0x00008000;
/// Don't open service until use
pub const fSERV_DelayOpen: TSERV_Type = 0x00400000;
/// LB-DNS translation
pub const fSERV_ReverseDns: TSERV_Type = 0x00800000;
pub const fSERV_IncludeDown: TSERV_Type = 0x08000000;
pub const fSERV_IncludeStandby: TSERV_Type = 0x10000000;
/// Not yet implemented
pub const fSERV_IncludeReserved: TSERV_Type = 0x20000000;
pub const fSERV_IncludeSuppressed: TSERV_Type = 0x40000000;
pub const fSERV_IncludePrivate: TSERV_Type = 0x80000000;

/// Bitwise OR of ESERV_Type\[Special\]
pub type TSERV_Type = u32;
/// Server type only, w/o specials
pub type TSERV_TypeOnly = u16;

/// Table of iterator "virtual functions"
pub struct SSERV_VTable {
    pub get_next_info: unsafe fn(iter: SERV_ITER) -> *mut SSERV_Info,
    pub update: Option<unsafe fn(iter: SERV_ITER, text: *const c_char, code: i32) -> bool>,
    pub reset: unsafe fn(iter: SERV_ITER),
    pub close: unsafe fn(iter: SERV_ITER),
    pub mapper: &'static CStr,
}

/// Iterator structure
pub struct SSERV_IterTag {
    /// requested service name, private storage
    pub name: CString,
    /// range \[0..1\] %%, <0 fixed
    pub pref: f64,
    /// time of call
    pub time: TNCBI_Time,
    /// preferred host to be on, network b.o.
    pub host: u32,
    /// preferred port to be on, host b.o.
    pub port: u16,
    /// requested server type(s) w/o specials
    pub types: TSERV_TypeOnly,
    /// whether the name is to be treated as mask
    pub ismask: bool,
    /// types had fSERV_IncludeDown set
    pub ok_down: bool,
    /// types had fSERV_IncludeStandby set
    pub ok_standby: bool,
    /// types had fSERV_IncludeReserved set
    pub ok_reserved: bool,
    /// types had fSERV_IncludeSuppressed set
    pub ok_suppressed: bool,
    /// whether LB DNS translation required
    pub reverse_dns: bool,
    /// types had fSERV_IncludePrivate set
    pub ok_private: bool,
    /// whether this is an external request
    pub external: bool,
    /// servers to skip (always w/names)
    pub skip: Vec<*const SSERV_Info>,
    /// last server info taken out
    pub last: *const SSERV_Info,
    /// private data field
    pub data: *mut c_void,
    /// table of virtual functions
    pub op: Option<&'static SSERV_VTable>,
}

pub type SERV_ITER = *mut SSERV_IterTag;

const HTTP_USED_SERVER_INFO: &str = "Used-Server-Info-";

const SERV_SERVICE_NAME_RECURSION_MAX: u32 = 10;

unsafe fn x_service_name(mut depth: u32, service: *const c_char, svc: *const c_char, isfast: &mut bool) -> *mut c_char {
    let mut buf = [0 as c_char; 128];
    let max = buf.len() - (REG_CONN_SERVICE_NAME.count_bytes() + 1);
    let name = cs(svc);

    if name.is_empty() || name.iter().any(|c| b"?*[".contains(c)) || name.len() >= max || ncbi_has_spaces(svc, name.len()) {
        let what = if svc.is_null() {
            "NULL"
        } else if name.is_empty() {
            "Empty"
        } else if name.len() < max {
            "Invalid"
        } else {
            "Too long"
        };
        let head = if name.is_empty() { string::new() } else { STR!("[", name, "]  ") };
        let mut tail = string::new();
        if !service.is_null() && strcasecmp(service, svc) != 0 && *service != 0 {
            tail = STR!(" for: ", cs(service));
        }
        CORE_LOG_X!(Connect_Service, 7, eLOG_Error, head, what, " service name", tail);
        return null_mut();
    }
    let mut svc = svc;
    if !*isfast {
        let tmp: Vec<u8> = name.iter().map(|&c| if c == b'-' { b'_' } else { c }).collect();
        let tmp = STR!(tmp, "_", REG_CONN_SERVICE_NAME.to_bytes());
        /* Looking for "SVC_CONN_SERVICE_NAME" in the environment */
        let upper = tmp.to_ascii_uppercase();
        let mut s = x_getenv(&upper);
        if s.is_null() && upper != tmp {
            s = x_getenv(&tmp);
        }
        if s.is_null() || *s == 0 {
            /* Looking for "CONN_SERVICE_NAME" in registry section "[svc]" */
            if g_core_registry_get(svc, REG_CONN_SERVICE_NAME.as_ptr(), buf.as_mut_ptr(), buf.len(), null()).is_null() {
                buf[0] = 0;
            }
            s = buf.as_ptr();
        }
        if *s != 0 {
            if strcasecmp(svc, s) != 0 {
                let recurse = depth < SERV_SERVICE_NAME_RECURSION_MAX;
                depth += 1;
                if recurse {
                    return x_service_name(depth, service, s, isfast);
                }
                CORE_LOG_X!(
                    Connect_Service, 8, eLOG_Error, "[", cs(service), "]  Maximal service name recursion depth exceeded: ", depth.to_string()
                );
                return null_mut();
            } else {
                svc = s;
                *isfast = true;
            }
        } else {
            *isfast = false;
        }
    } else {
        *isfast = false;
    }
    libc::strdup(svc)
}

/// Public API: return a non-wildcard service name; to be free()'d by the caller
pub unsafe fn serv_service_name(service: *const c_char) -> *mut c_char {
    let mut dummy = false;
    x_service_name(0, service, service, &mut dummy)
}

unsafe fn s_add_skip_info(iter: SERV_ITER, name: *const c_char, info: *const SSERV_Info) {
    let it = &mut *iter;
    for skip in &mut it.skip {
        if strcasecmp(name, serv_name_of_info(*skip)) == 0
            && (serv_equal_info(info, *skip)
                || ((**skip).type_ == fSERV_Firewall && (**skip).u.firewall.type_ == (*info).u.firewall.type_))
        {
            /* Replace older version */
            if it.last == *skip {
                it.last = info;
            }
            libc::free(skip.cast_mut().cast());
            *skip = info;
            return;
        }
    }
    it.skip.push(info);
}

unsafe fn s_is_mapper_configured(svc: *const c_char, key: &CStr) -> bool {
    let mut val = [0 as c_char; 40];
    conn_net_info_get_value_internal(svc, key.as_ptr(), val.as_mut_ptr(), val.len(), null());
    conn_net_info_boolean(val.as_ptr())
}

unsafe fn x_open(service: *const c_char, types: TSERV_Type, preferred_host: u32, net_info: *const SConnNetInfo, skip: &[*const SSERV_Info]) -> SERV_ITER {
    let mut exact = false;
    let svc = x_service_name(0, service, service, &mut exact);
    if svc.is_null() {
        return null_mut();
    }
    let iter = Box::into_raw(Box::new(SSERV_IterTag {
        name: CStr::from_ptr(svc).to_owned(),
        host: if preferred_host == SERV_LOCALHOST { sock_get_local_host_address(eDefault) } else { preferred_host },
        port: 0,
        pref: 0.0,
        types: types as TSERV_TypeOnly,
        ismask: false,
        ok_down: types & fSERV_IncludeDown != 0,
        ok_standby: types & fSERV_IncludeStandby != 0,
        ok_private: types & fSERV_IncludePrivate != 0,
        ok_reserved: types & fSERV_IncludeReserved != 0,
        ok_suppressed: types & fSERV_IncludeSuppressed != 0,
        reverse_dns: types & fSERV_ReverseDns != 0,
        external: false,
        time: libc::time(null_mut()) as TNCBI_Time,
        skip: Vec::new(),
        last: null(),
        data: null_mut(),
        op: None,
    }));
    libc::free(svc.cast());
    let it = &mut *iter;
    let name_ptr = it.name.as_ptr();
    let svc = name_ptr;

    for &s in skip {
        let name = if (*s).type_ == fSERV_Dns { serv_name_of_info(s) } else { c"".as_ptr() };
        let temp = serv_copy_info_ex(s, if it.reverse_dns && *name == 0 { name_ptr } else { name });
        if temp.is_null() {
            serv_close(iter);
            return null_mut();
        }
        (*temp).time = NCBI_TIME_INFINITE;
        s_add_skip_info(iter, name, temp);
    }

    let it = &mut *iter;
    if !net_info.is_null() {
        if (*net_info).external {
            it.external = true;
        }
        if (*net_info).firewall != 0 {
            it.types |= fSERV_Firewall as TSERV_TypeOnly;
        }
        if (*net_info).stateless {
            it.types |= fSERV_Stateless as TSERV_TypeOnly;
        }
    }

    /* Ugly optimization not to access the registry more than necessary */
    let do_local = s_is_mapper_configured(svc, REG_CONN_LOCAL_ENABLE);
    let mut op = if do_local { serv_local_open(iter) } else { None };
    if op.is_none() {
        /* LBSMD isn't there */
        let mut others = vec![(REG_CONN_LBDNS_ENABLE, "LBDNS")];
        if !net_info.is_null() {
            others.push((REG_CONN_LINKERD_ENABLE, "LINKERD"));
            others.push((REG_CONN_NAMERD_ENABLE, "NAMERD"));
        }
        for (key, mapper) in others {
            if s_is_mapper_configured(svc, key) {
                CORE_LOG_X!(Connect_Service, 1, eLOG_Error, "[", cs(service), "]  Service mapper ", mapper, " is not supported");
                serv_close(iter);
                return null_mut();
            }
        }
        let do_dispd = !net_info.is_null() && !s_is_mapper_configured(svc, REG_CONN_DISPD_DISABLE);
        if do_dispd {
            op = serv_dispd_open(iter, net_info);
        }
        if op.is_none() {
            let do_lbsmd = !(!net_info.is_null() && (*net_info).lb_disable) && !s_is_mapper_configured(svc, REG_CONN_LBSMD_DISABLE);
            if !net_info.is_null() && !do_local && !do_lbsmd && !do_dispd {
                let mut x_svc = string::new();
                if strcasecmp(service, svc) != 0 {
                    x_svc = STR!("/", cs(svc));
                }
                CORE_LOG_X!(Connect_Service, 1, eLOG_Error, "[", cs(service), x_svc, "]  No service mappers available");
            }
            serv_close(iter);
            return null_mut();
        }
    }

    (*iter).op = op;
    iter
}

unsafe fn s_skip_skip(iter: SERV_ITER) {
    let it = &mut *iter;
    if it.time != 0 && (it.ismask | it.ok_down | it.ok_suppressed) {
        return;
    }
    let (last, time) = (it.last, it.time);
    it.skip.retain(|&temp| {
        let t = &*temp;
        let expired =
            temp != last && t.time != NCBI_TIME_INFINITE && (time == 0 || ((t.type_ != fSERV_Dns || t.host != 0) && t.time < time));
        if expired {
            libc::free(temp.cast_mut().cast());
        }
        !expired
    });
}

unsafe fn s_get_next_info(iter: SERV_ITER) -> *mut SSERV_Info {
    let get_next_info = (*iter).op.expect("the iterator is open").get_next_info;
    (*iter).time = libc::time(null_mut()) as TNCBI_Time;
    s_skip_skip(iter);
    /* Obtain a fresh entry from the actual mapper */
    let mut info;
    loop {
        info = get_next_info(iter);
        if info.is_null() {
            break;
        }
        /* NB: This should never actually be used for LBSMD as all exact host matches are done in there */
        let it = &*iter;
        let go = (*info).host == 0 || it.pref >= 0.0 || it.host == 0 || (it.host == (*info).host && (it.port == 0 || it.port == (*info).port));
        s_add_skip_info(iter, serv_name_of_info(info), info);
        if go {
            break;
        }
    }
    (*iter).last = info;
    info
}

/// Create iterator for the iterative server lookup. "net_info" may be NULL to disable the dispatcher.
pub unsafe fn serv_open(service: *const c_char, types: TSERV_Type, preferred_host: u32, net_info: *const SConnNetInfo) -> SERV_ITER {
    x_open(service, types, preferred_host, net_info, &[])
}

/// Same as `serv_open`, and does not return the servers in "skip"
pub unsafe fn serv_open_ex(
    service: *const c_char, types: TSERV_Type, preferred_host: u32, net_info: *const SConnNetInfo, skip: &[*const SSERV_Info],
) -> SERV_ITER {
    x_open(service, types, preferred_host, net_info, skip)
}

/// Get the next server meta-address, NULL if no more servers were found for the service requested. Do not free() the returned pointer.
pub unsafe fn serv_get_next_info(iter: SERV_ITER) -> *const SSERV_Info {
    if iter.is_null() { null() } else { s_get_next_info(iter) }
}

/// Mapper currently in use
pub unsafe fn serv_mapper_name(iter: SERV_ITER) -> *const c_char {
    if iter.is_null() { null() } else { (*iter).op.expect("the iterator is open").mapper.as_ptr() }
}

/// Reset the iterator: it goes to the state as if it has just been opened
pub unsafe fn serv_reset(iter: SERV_ITER) {
    if iter.is_null() {
        return;
    }
    (*iter).last = null();
    (*iter).time = 0;
    s_skip_skip(iter);
    if let Some(op) = (*iter).op {
        (op.reset)(iter);
    }
}

/// Deallocate the iterator. Must be called to finish the lookup process.
pub unsafe fn serv_close(iter: SERV_ITER) {
    if iter.is_null() {
        return;
    }
    serv_reset(iter);
    for skip in core::mem::take(&mut (*iter).skip) {
        libc::free(skip.cast_mut().cast());
    }
    if let Some(op) = (*iter).op {
        (op.close)(iter);
        (*iter).op = None;
    }
    drop(Box::from_raw(iter));
}

/// `sscanf(text, "%u: %n")`: the number, and what is behind it
pub(super) unsafe fn x_scan_number(text: *const c_char) -> Option<(u32, *const c_char)> {
    let t = cs(text);
    let digits = t.iter().position(|c| !c.is_ascii_digit()).unwrap_or(t.len());
    let number = core::str::from_utf8(&t[..digits]).unwrap().parse().ok()?;
    let mut rest = text.add(digits);
    if *rest as u8 != b':' {
        return None;
    }
    rest = rest.add(1);
    while isspace(*rest) {
        rest = rest.add(1);
    }
    Some((number, rest))
}

/// Private interface: update mapper information from the given text (<CR><LF> separated lines, usually taken from HTTP header), and by
/// optionally (if provided) using HTTP error code. Return non-zero value if any of the lines caused an update.
pub unsafe fn serv_update(iter: SERV_ITER, text: *const c_char, code: i32) -> bool {
    let mut retval = false;

    (*iter).time = libc::time(null_mut()) as TNCBI_Time;
    let mut lines: Vec<&[u8]> = cs(text).split(|&c| c == b'\n').collect();
    lines.pop(); /* what no newline follows */
    for line in lines {
        let q = cstring(line.strip_suffix(b"\r").unwrap_or(line));
        let mut p = q.as_ptr();
        if let Some(update) = (*iter).op.expect("the iterator is open").update
            && update(iter, p, code)
        {
            retval = true;
        }
        let len = HTTP_USED_SERVER_INFO.len();
        if q.count_bytes() > len && q.to_bytes()[..len].eq_ignore_ascii_case(HTTP_USED_SERVER_INFO.as_bytes()) && isdigit(*p.add(len)) {
            p = p.add(len);
            if let Some((_, text)) = x_scan_number(p) {
                let info = serv_read_info_ex(text, c"".as_ptr(), false);
                if !info.is_null() {
                    s_add_skip_info(iter, c"".as_ptr(), info);
                    retval = true;
                }
            }
        }
    }
    retval
}

/// Private interface: print information contained in the iterator, for the header of a request
pub unsafe fn serv_print(iter: SERV_ITER, net_info: *const SConnNetInfo, but_last: bool) -> string {
    /* Form client version */
    let mut buf = format!("Client-Revision: {SERV_CLIENT_REVISION_MAJOR}.{SERV_CLIENT_REVISION_MINOR}\r\n").into_bytes();
    if iter.is_null() {
        return buf;
    }
    let it = &*iter;
    if it.external {
        /* External */
        buf.extend(b"NCBI-External: Y\r\n");
    }
    let types = it.types as TSERV_Type & fSERV_All;
    if types != fSERV_Any {
        /* Form accepted server types */
        let mut line = string::new();
        let mut t = 1;
        while t <= fSERV_All {
            if types & t != 0 {
                let name = cs(serv_type_str(t));
                if !name.is_empty() {
                    if line.len() + name.len() + (1 + 2) > 128 {
                        break;
                    }
                    line.push(b' ');
                    line.extend(name);
                }
            } else if types < t {
                break;
            }
            t <<= 1;
        }
        if !line.is_empty() {
            buf.extend(STR!("Accepted-Server-Types:", line, "\r\n"));
        }
    }
    if types & fSERV_Firewall != 0 {
        /* Firewall */
        let mode = if net_info.is_null() { eFWMode_Legacy } else { (*net_info).firewall };
        let ports = serv_print_firewall_ports(128, mode);
        if !ports.is_empty() {
            buf.extend(STR!("NCBI-Firewall-Ports: ", ports, "\r\n"));
        }
    }
    /* BLAST's iterators have no preference for a host: `SERV_OpenP()` */

    /* Drop any outdated skip entries */
    (*iter).time = libc::time(null_mut()) as TNCBI_Time;
    s_skip_skip(iter);
    /* Put all the rest into rejection list */
    let it = &*iter;
    for (i, &skip) in it.skip.iter().enumerate() {
        /* NB: all skip infos are now kept with names (perhaps, empty) */
        let name = cs(serv_name_of_info(skip));
        let str = serv_write_info(skip);
        if but_last && it.last == skip {
            buf.extend(b"Used-Server-Info: ");
        } else {
            buf.extend(format!("Skip-Info-{}: ", i + 1).as_bytes());
        }
        buf.extend(name);
        if !name.is_empty() {
            buf.push(b' ');
        }
        buf.extend(cs(str));
        buf.extend(b"\r\n");
        libc::free(str.cast());
    }
    /* Ok then, we have filled the entire header, <CR><LF> terminated */
    buf
}
