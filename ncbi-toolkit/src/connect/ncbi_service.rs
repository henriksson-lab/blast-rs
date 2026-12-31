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
use super::ncbi_core_cxx::x_time;
use super::ncbi_dispd::serv_dispd_open;
use super::ncbi_local::serv_local_open;
use super::ncbi_priv::*;
use super::ncbi_server_info::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::corelib::string;
use crate::{CORE_LOG_X, STR};
use std::sync::Arc;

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

/// A way to find the servers of a service: what the iterator calls. It is taken out of the iterator meanwhile.
pub trait SSERV_Mapper: Send {
    fn get_next_info(&mut self, iter: &mut SSERV_IterTag) -> Option<SSERV_Info>;
    fn update(&mut self, _iter: &mut SSERV_IterTag, _text: &[u8], _code: i32) -> bool {
        false
    }
    fn reset(&mut self, iter: &mut SSERV_IterTag);
    fn mapper(&self) -> &'static str;
}

/// Iterator structure
pub struct SSERV_IterTag {
    /// requested service name, private storage
    pub name: string,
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
    pub skip: Vec<Arc<SSERV_Info>>,
    /// last server info taken out
    pub last: Option<Arc<SSERV_Info>>,
    /// the mapper
    pub op: Option<Box<dyn SSERV_Mapper>>,
}

pub type SERV_ITER = Box<SSERV_IterTag>;

const HTTP_USED_SERVER_INFO: &str = "Used-Server-Info-";

const SERV_SERVICE_NAME_RECURSION_MAX: u32 = 10;

fn x_service_name(mut depth: u32, service: &[u8], svc: &[u8], isfast: &mut bool) -> Option<string> {
    const BUF_SIZE: usize = 128;
    let max = BUF_SIZE - (REG_CONN_SERVICE_NAME.len() + 1);

    if svc.is_empty() || cspan(svc, b"?*[") < svc.len() || svc.len() >= max || ncbi_has_spaces(svc) {
        let what = if svc.is_empty() {
            "Empty"
        } else if svc.len() < max {
            "Invalid"
        } else {
            "Too long"
        };
        let head = if svc.is_empty() { string::new() } else { STR!("[", svc, "]  ") };
        let tail = if !service.is_empty() && !service.eq_ignore_ascii_case(svc) { STR!(" for: ", service) } else { string::new() };
        CORE_LOG_X!(Connect_Service, 7, eLOG_Error, head, what, " service name", tail);
        return None;
    }
    if !*isfast {
        let tmp: Vec<u8> = svc.iter().map(|&c| if c == b'-' { b'_' } else { c }).collect();
        let tmp = STR!(tmp, "_", REG_CONN_SERVICE_NAME);
        /* Looking for "SVC_CONN_SERVICE_NAME" in the environment */
        let upper = tmp.to_ascii_uppercase();
        let mut s = x_getenv(&upper);
        if s.is_none() && upper != tmp {
            s = x_getenv(&tmp);
        }
        let mut s = s.unwrap_or_default();
        /* Looking for "CONN_SERVICE_NAME" in registry section "[svc]" */
        if s.is_empty() && !g_core_registry_get(svc, REG_CONN_SERVICE_NAME.as_bytes(), &mut s, BUF_SIZE, b"") {
            s.clear();
        }
        if !s.is_empty() {
            if !svc.eq_ignore_ascii_case(&s) {
                let recurse = depth < SERV_SERVICE_NAME_RECURSION_MAX;
                depth += 1;
                if recurse {
                    return x_service_name(depth, service, &s, isfast);
                }
                CORE_LOG_X!(Connect_Service, 8, eLOG_Error, "[", service, "]  Maximal service name recursion depth exceeded: ", depth.to_string());
                return None;
            }
            *isfast = true;
            return Some(s);
        }
    }
    *isfast = false;
    Some(svc.to_vec())
}

/// Public API: return a non-wildcard service name
pub fn serv_service_name(service: &[u8]) -> Option<string> {
    x_service_name(0, service, service, &mut false)
}

fn s_add_skip_info(it: &mut SSERV_IterTag, name: &[u8], info: Arc<SSERV_Info>) {
    for skip in &mut it.skip {
        if name.eq_ignore_ascii_case(&skip.name)
            && (serv_equal_info(&info, skip) || (skip.type_ == fSERV_Firewall && skip.firewall_type() == info.firewall_type()))
        {
            /* Replace older version */
            if it.last.as_ref().is_some_and(|last| Arc::ptr_eq(last, skip)) {
                it.last = Some(info.clone());
            }
            *skip = info;
            return;
        }
    }
    it.skip.push(info);
}

fn s_is_mapper_configured(svc: &[u8], key: &str) -> bool {
    conn_net_info_boolean(&conn_net_info_get_value_internal(svc, key, 40))
}

fn x_open(service: &[u8], types: TSERV_Type, preferred_host: u32, net_info: Option<&SConnNetInfo>, skip: &[&SSERV_Info]) -> Option<SERV_ITER> {
    let mut exact = false;
    let svc = x_service_name(0, service, service, &mut exact)?;
    let mut it = Box::new(SSERV_IterTag {
        name: svc.clone(),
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
        time: x_time(),
        skip: Vec::new(),
        last: None,
        op: None,
    });

    for &s in skip {
        let name = if s.type_ == fSERV_Dns { &s.name[..] } else { b"" };
        let mut temp = serv_copy_info_ex(s, Some(if it.reverse_dns && name.is_empty() { &svc } else { name }));
        temp.time = NCBI_TIME_INFINITE;
        s_add_skip_info(&mut it, name, Arc::new(temp));
    }

    if let Some(net_info) = net_info {
        if net_info.external {
            it.external = true;
        }
        if net_info.firewall != 0 {
            it.types |= fSERV_Firewall as TSERV_TypeOnly;
        }
        if net_info.stateless {
            it.types |= fSERV_Stateless as TSERV_TypeOnly;
        }
    }

    /* Ugly optimization not to access the registry more than necessary */
    let do_local = s_is_mapper_configured(&svc, REG_CONN_LOCAL_ENABLE);
    if do_local {
        it.op = serv_local_open(&mut it);
    }
    if it.op.is_none() {
        /* LBSMD isn't there */
        let others = [(REG_CONN_LBDNS_ENABLE, "LBDNS"), (REG_CONN_LINKERD_ENABLE, "LINKERD"), (REG_CONN_NAMERD_ENABLE, "NAMERD")];
        for (key, mapper) in &others[..if net_info.is_some() { 3 } else { 1 }] {
            if s_is_mapper_configured(&svc, key) {
                CORE_LOG_X!(Connect_Service, 1, eLOG_Error, "[", service, "]  Service mapper ", mapper, " is not supported");
                return None;
            }
        }
        let net_info = net_info?;
        let do_dispd = !s_is_mapper_configured(&svc, REG_CONN_DISPD_DISABLE);
        if do_dispd {
            it.op = serv_dispd_open(&mut it, net_info);
        }
        if it.op.is_none() {
            let do_lbsmd = !net_info.lb_disable && !s_is_mapper_configured(&svc, REG_CONN_LBSMD_DISABLE);
            if !do_local && !do_lbsmd && !do_dispd {
                let x_svc = if service.eq_ignore_ascii_case(&svc) { string::new() } else { STR!("/", svc) };
                CORE_LOG_X!(Connect_Service, 1, eLOG_Error, "[", service, x_svc, "]  No service mappers available");
            }
            return None;
        }
    }
    Some(it)
}

fn s_skip_skip(it: &mut SSERV_IterTag) {
    if it.time != 0 && (it.ismask | it.ok_down | it.ok_suppressed) {
        return;
    }
    let (last, time) = (&it.last, it.time);
    it.skip.retain(|t| {
        last.as_ref().is_some_and(|last| Arc::ptr_eq(last, t))
            || t.time == NCBI_TIME_INFINITE
            || !(time == 0 || ((t.type_ != fSERV_Dns || t.host != 0) && t.time < time))
    });
}

/// Create iterator for the iterative server lookup. Without "net_info" the dispatcher is disabled.
pub fn serv_open(service: &[u8], types: TSERV_Type, preferred_host: u32, net_info: Option<&SConnNetInfo>) -> Option<SERV_ITER> {
    x_open(service, types, preferred_host, net_info, &[])
}

/// Same as `serv_open`, and does not return the servers in "skip"
pub fn serv_open_ex(
    service: &[u8], types: TSERV_Type, preferred_host: u32, net_info: Option<&SConnNetInfo>, skip: &[&SSERV_Info],
) -> Option<SERV_ITER> {
    x_open(service, types, preferred_host, net_info, skip)
}

/// Get the next server meta-address, none if no more servers were found for the service requested.
pub fn serv_get_next_info(iter: &mut SSERV_IterTag) -> Option<Arc<SSERV_Info>> {
    let mut op = iter.op.take()?;
    iter.time = x_time();
    s_skip_skip(iter);
    /* Obtain a fresh entry from the actual mapper */
    let mut info;
    loop {
        info = op.get_next_info(iter).map(Arc::new);
        let Some(info) = &info else {
            break;
        };
        /* NB: This should never actually be used for LBSMD as all exact host matches are done in there */
        let go = info.host == 0 || iter.pref >= 0.0 || iter.host == 0 || (iter.host == info.host && (iter.port == 0 || iter.port == info.port));
        s_add_skip_info(iter, &info.name, info.clone());
        if go {
            break;
        }
    }
    iter.last = info.clone();
    iter.op = Some(op);
    info
}

/// Mapper currently in use
pub fn serv_mapper_name(iter: &SSERV_IterTag) -> &'static str {
    iter.op.as_ref().map_or("", |op| op.mapper())
}

/// Reset the iterator: it goes to the state as if it has just been opened
pub fn serv_reset(iter: &mut SSERV_IterTag) {
    iter.last = None;
    iter.time = 0;
    s_skip_skip(iter);
    if let Some(mut op) = iter.op.take() {
        op.reset(iter);
        iter.op = Some(op);
    }
}

/// `sscanf(text, "%u: %n")`: the number, and what is behind it
pub(super) fn x_scan_number(text: &[u8]) -> Option<(u32, &[u8])> {
    let digits = span(text, b"0123456789");
    let number = core::str::from_utf8(&text[..digits]).ok()?.parse().ok()?;
    Some((number, skip_spaces(text[digits..].strip_prefix(b":")?)))
}

/// Private interface: update mapper information from the given text (<CR><LF> separated lines, usually taken from HTTP header), and by
/// optionally (if provided) using HTTP error code. Return true if any of the lines caused an update.
pub fn serv_update(iter: &mut SSERV_IterTag, text: &[u8], code: i32) -> bool {
    let Some(mut op) = iter.op.take() else {
        return false;
    };
    let retval = x_update(iter, op.as_mut(), text, code);
    iter.op = Some(op);
    retval
}

/// `SERV_Update()` for a mapper that isn't in the iterator
pub(super) fn x_update(iter: &mut SSERV_IterTag, op: &mut dyn SSERV_Mapper, text: &[u8], code: i32) -> bool {
    let mut retval = false;

    iter.time = x_time();
    let mut lines: Vec<&[u8]> = cut0(text).split(|&c| c == b'\n').collect();
    lines.pop(); /* what no newline follows */
    for line in lines {
        let p = line.strip_suffix(b"\r").unwrap_or(line);
        if op.update(iter, p, code) {
            retval = true;
        }
        let len = HTTP_USED_SERVER_INFO.len();
        if starts_with_nocase(p, HTTP_USED_SERVER_INFO.as_bytes())
            && isdigit(at(p, len))
            && let Some((_, text)) = x_scan_number(&p[len..])
            && let Some(info) = serv_read_info_ex(text, Some(b""), false)
        {
            s_add_skip_info(iter, b"", Arc::new(info));
            retval = true;
        }
    }
    retval
}

/// Private interface: print information contained in the iterator, for the header of a request
pub fn serv_print(iter: Option<&mut SSERV_IterTag>, net_info: Option<&SConnNetInfo>, but_last: bool) -> string {
    /* Form client version */
    let mut buf = format!("Client-Revision: {SERV_CLIENT_REVISION_MAJOR}.{SERV_CLIENT_REVISION_MINOR}\r\n").into_bytes();
    let Some(it) = iter else {
        return buf;
    };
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
                let name = serv_type_str(t);
                if !name.is_empty() {
                    if line.len() + name.len() + (1 + 2) > 128 {
                        break;
                    }
                    line.push(b' ');
                    line.extend(name.as_bytes());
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
        let mode = net_info.map_or(eFWMode_Legacy, |net_info| net_info.firewall);
        let ports = serv_print_firewall_ports(128, mode);
        if !ports.is_empty() {
            buf.extend(STR!("NCBI-Firewall-Ports: ", ports, "\r\n"));
        }
    }
    /* BLAST's iterators have no preference for a host: `SERV_OpenP()` */

    /* Drop any outdated skip entries */
    it.time = x_time();
    s_skip_skip(it);
    /* Put all the rest into rejection list */
    for (i, skip) in it.skip.iter().enumerate() {
        /* NB: all skip infos are now kept with names (perhaps, empty) */
        if but_last && it.last.as_ref().is_some_and(|last| Arc::ptr_eq(last, skip)) {
            buf.extend(b"Used-Server-Info: ");
        } else {
            buf.extend(format!("Skip-Info-{}: ", i + 1).as_bytes());
        }
        buf.extend(&skip.name);
        if !skip.name.is_empty() {
            buf.push(b' ');
        }
        buf.extend(serv_write_info(skip).unwrap_or_default());
        buf.extend(b"\r\n");
    }
    /* Ok then, we have filled the entire header, <CR><LF> terminated */
    buf
}
