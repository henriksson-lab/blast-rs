//! connect/ncbi_server_info: NCBI server meta-address info: a line such as "HTTP_POST 1.2.3.4:80 /path?args B=1.0 L=no" and back
//!
//! The original keeps the strings behind the structure in one block of memory; here they are its members, so that sizes and "extra" bytes
//! aren't needed.
use super::ncbi_ansi_ext::*;
use super::ncbi_connutil::*;
use super::ncbi_ipv6::*;
use super::ncbi_priv::*;
use super::ncbi_socket::*;
use super::ncbi_types::*;
use crate::STR;
use crate::corelib::string;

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

/// Generic NCBI server meta-address: what depends on the type of the server
#[derive(Clone, Debug, PartialEq)]
pub enum USERV_Info {
    /// CGI-like args
    ncbid { args: string },
    standalone,
    /// URL-style path, and query/fragment
    http { path: string, args: string },
    /// type of original server
    firewall { type_: ESERV_Type },
    /// name presence flag
    dns { name: bool },
}

#[derive(Clone, Debug)]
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
    /// the vhost name (if any)
    pub vhost: string,
    /// server type-specific data/params
    pub u: USERV_Info,
    /// name of the service (if any)
    pub name: string,
}

/// Attributes
static kSERV_Attr: [(ESERV_Type, &str); 7] = [
    (fSERV_Ncbid, "NCBID"),
    (fSERV_Standalone, "STANDALONE"),
    (fSERV_HttpGet, "HTTP_GET"),
    (fSERV_HttpPost, "HTTP_POST"),
    (fSERV_Http, "HTTP"),
    (fSERV_Firewall, "FIREWALL"),
    (fSERV_Dns, "DNS"),
];

/// Flags: to be removed, backward compatibility only
/// must be ordered longer-to-shorter
static kFlags: [(&str, TSERV_Algo, TSERV_Site); 4] =
    [("RegularInter", eSERV_Regular, fSERV_Interzone), ("BlastInter", eSERV_Blast, fSERV_Interzone), ("Regular", eSERV_Regular, 0), ("Blast", eSERV_Blast, 0)];

/// Return verbal representation of the server type
pub fn serv_type_str(type_: ESERV_Type) -> &'static str {
    kSERV_Attr.iter().find(|a| a.0 == type_).map_or("", |a| a.1)
}

/// Read verbal representation of the server type; return it and what is behind it
pub fn serv_read_type(str: &[u8]) -> Option<(ESERV_Type, &[u8])> {
    let (type_, tag) = kSERV_Attr
        .iter()
        .find(|a| starts_with_nocase(str, a.1.as_bytes()) && (str.len() == a.1.len() || isspace(str[a.1.len()])))?;
    Some((*type_, &str[tag.len()..]))
}

/// Dump server info to a string.
pub fn serv_write_info(info: &SSERV_Info) -> Option<string> {
    let yn = |no: bool| if no { "no" } else { "yes" };
    let tag = serv_type_str(info.type_);
    if tag.is_empty() {
        return None;
    }
    let mut s = STR!(tag, " ");
    if info.host == sock_host_to_net_long(u32::MAX) {
        let addr = ncbi_addr_to_string(&info.addr);
        let ipv6 = !ncbi_is_ipv4(&info.addr) && info.port != 0;
        s.extend(if ipv6 { format!("[{addr}]") } else { addr }.as_bytes());
        if info.port != 0 {
            s.extend(format!(":{}", info.port).as_bytes());
        }
    } else {
        s.extend(sock_host_port_to_string(info.host, info.port).as_bytes());
    }
    /* write server-specific info */
    let specific = match &info.u {
        USERV_Info::ncbid { args } if args.is_empty() => b"''".to_vec(),
        USERV_Info::ncbid { args } => args.clone(),
        USERV_Info::http { path, args } => STR!(path, if matches!(at(args, 0), 0 | b'#') { "" } else { "?" }, args),
        USERV_Info::firewall { type_ } => serv_type_str(*type_).into(),
        USERV_Info::standalone | USERV_Info::dns { .. } => string::new(),
    };
    if !specific.is_empty() {
        s.push(b' ');
        s.extend(specific);
    }
    if info.algo != eSERV_Regular {
        s.extend(b" A=B");
    }
    if info.coef != 0.0 {
        s.extend(STR!(" B=", ncbi_simple_ftoa(info.coef, 2)));
    }
    if info.type_ != fSERV_Dns
        && let Some(c_t) = mime_compose_content_type_ex(info.mime_t, info.mime_s, info.mime_e)
    {
        s.extend(STR!(" C=", c_t["Content-Type: ".len()..].trim_end()));
    }
    if !info.vhost.is_empty() {
        s.extend(STR!(" H=", info.vhost));
    }
    s.extend(STR!(" L=", yn(info.site & fSERV_Local == 0)));
    if info.type_ != fSERV_Dns && info.site & fSERV_Private != 0 {
        s.extend(b" P=yes");
    }
    s.extend(STR!(" R=", ncbi_simple_ftoa(info.rate, if info.rate.abs() < 0.01 { 3 } else { 2 })));
    if info.type_ & fSERV_Http == 0 && info.type_ != fSERV_Dns {
        s.extend(STR!(" S=", yn(info.mode & fSERV_Stateful == 0)));
    }
    if info.type_ != fSERV_Dns && info.mode & fSERV_Secure != 0 {
        s.extend(b" $=yes");
    }
    if info.time != 0 {
        s.extend(format!(" T={}", info.time).as_bytes());
    }
    if info.site & fSERV_Interzone != 0 {
        s.extend(b" X=yes");
    }
    Some(s)
}

/// Reads "yes" or "no", and sets or clears the bit; returns the string past it
fn x_yes_no<'a>(str: &'a [u8], bits: &mut u8, bit: u8) -> &'a [u8] {
    let len = word_len(str).min(3);
    if str[..len].eq_ignore_ascii_case(b"YES") {
        *bits |= bit;
    } else if str[..len].eq_ignore_ascii_case(b"NO") {
        *bits &= !bit;
    } else {
        return str;
    }
    &str[len..]
}

/// Reads a number that is 0 or in the range from "min" to "max"; returns the string past it
fn x_ranged<'a>(str: &'a [u8], value: &mut f64, min: f64, max: f64) -> &'a [u8] {
    let (d, e, _) = ncbi_simple_atof(str);
    if e > 0 {
        *value = if d.abs() < min / 2.0 {
            0.0
        } else if d.abs() < min {
            if d < 0.0 { -min } else { min }
        } else if d.abs() > max {
            if d < 0.0 { -max } else { max }
        } else {
            d
        };
    }
    &str[e..]
}

/// Server specification consists of the following: TYPE [host][:port] [server-specific_parameters] [tags]
pub fn serv_read_info_ex(str: &[u8], name: Option<&[u8]>, lazy: bool) -> Option<SSERV_Info> {
    let mut vhost: Option<&[u8]> = None;
    let mut host = 0u32; /* network byte order       */
    let mut port = 0u16; /* host (native) byte order */
    let mut addr = TNCBI_IPv6Addr::default();

    /* detect server type */
    let (type_, str) = serv_read_type(cut0(str))?;
    let mut str = skip_spaces(str);

    /* read optional connection point */
    if !str.is_empty() && (str[0] == b':' || str[0] == b'[' || !str[0].is_ascii_punctuation()) {
        let len = word_len(str);
        let token = &str[..len];
        let is_point =
            token[0] == b':' || token[0] == b'[' || !(token.contains(&b'=') || kFlags.iter().any(|f| token.eq_ignore_ascii_case(f.0.as_bytes())));
        if is_point {
            let mut ipv6 = token[0] == b'[' && len > 2;
            let mut pos = 0;
            let parsed = ncbi_ip_to_addr(&token[usize::from(ipv6)..])
                .map(|(x_addr, end)| (x_addr, usize::from(ipv6) + end))
                .filter(|&(_, end)| !ipv6 || token[end..].starts_with(b"]:"));
            if let Some((x_addr, end)) = parsed {
                addr = x_addr;
                pos = end + usize::from(ipv6);
                if pos != len && token[pos] != b':' {
                    return None;
                }
                ipv6 = true;
            } else if token[0] == b'[' {
                /* not a valid IP(v4/v6) address */
                return None;
            } else if type_ & SERV_VHOSTABLE != 0 {
                vhost = Some(token);
            }
            if pos != len {
                /*NB: otherwise "ipv6" case only, w/o a port*/
                if sock_string_to_host_port_ex(&token[pos..], &mut host, &mut port, lazy) != Some(len - pos) {
                    return None;
                } else if !lazy && host == sock_host_to_net_long(u32::MAX) {
                    vhost = None;
                }
            }
            if !ipv6 {
                ncbi_ipv4_to_ipv6(&mut addr, host, 0);
            } else if ncbi_is_ipv4(&addr) {
                host = ncbi_ipv6_to_ipv4(&addr, 0);
            } else {
                host = sock_host_to_net_long(u32::MAX);
            }
            /*NB: NcbiIPToAddr() can parse full-quad IPv4, so !vhost*/
            vhost = vhost
                .map(|vhost| &vhost[..cspan(vhost, b":")])
                .filter(|vhost| 1 < vhost.len() && vhost.len() <= CONN_HOST_LEN && vhost.contains(&b'.') && !sock_isip(vhost) /*very unlikely*/);
            str = skip_spaces(&str[len..]);
        }
    }
    if port == 0 && type_ == fSERV_Standalone {
        return None;
    }

    /* read server-specific info according to the detected type... */
    let mut info = match type_ {
        fSERV_Ncbid => {
            let len = word_len(str);
            /* args are only read if there is space behind them */
            let args = if len < str.len() { &str[..len] } else { b"" };
            str = skip_spaces(&str[len..]);
            serv_create_ncbid_info_ex(0, 0, args)
        }
        fSERV_Standalone => serv_create_standalone_info_ex(0, 0),
        fSERV_Firewall => {
            let (x_type, rest) = serv_read_type(str).unwrap_or((fSERV_Any, str));
            str = rest;
            serv_create_firewall_info_ex(0, 0, x_type)
        }
        fSERV_Dns => serv_create_dns_info_ex(0),
        _ => {
            let path = &str[..word_len(str)];
            str = skip_spaces(&str[path.len()..]);
            let len = cspan(path, b"?");
            serv_create_http_info_ex(type_, 0, 0, &path[..len], path.get(len + 1..).unwrap_or_default())?
        }
    };
    info.host = host;
    info.port = port;
    info.addr = addr;
    let (mut algo, mut coef, mut mime, mut locl, mut priv_, mut rate) = (false, false, false, false, false, false);
    let (mut sful, mut secu, mut time, mut cros, mut vh) = (false, false, false, false, false);

    /* ...continue reading server info: optional tags */
    str = skip_spaces(str);
    while !str.is_empty() {
        if at(str, 1) == b'=' && str.len() > 2 && !isspace(str[2]) {
            let value = &str[2..];
            match str[0].to_ascii_uppercase() {
                b'A' if !algo => {
                    algo = true;
                    str = value;
                    match value[0] {
                        b'B' => {
                            info.algo = eSERV_Blast;
                            str = &value[1..];
                        }
                        b'R' => {
                            info.algo = eSERV_Regular;
                            str = &value[1..];
                        }
                        _ => {}
                    }
                }
                b'B' if !coef => {
                    coef = true;
                    str = x_ranged(value, &mut info.coef, SERV_MINIMAL_BONUS, SERV_MAXIMAL_BONUS);
                }
                b'C' if !mime && type_ != fSERV_Dns => {
                    mime = true;
                    str = value;
                    if let Some((mime_t, mime_s, mime_e)) = mime_parse_content_type_ex(value) {
                        info.mime_t = mime_t;
                        info.mime_s = mime_s;
                        info.mime_e = mime_e;
                        /* skip the entire token */
                        str = &value[word_len(value)..];
                    }
                }
                b'H' if !vh && type_ & SERV_VHOSTABLE != 0 => {
                    vh = true;
                    str = value;
                    let x_vhost = &value[..word_len(value)];
                    if x_vhost.len() <= CONN_HOST_LEN {
                        str = &value[x_vhost.len()..];
                        vhost = Some(x_vhost).filter(|&vhost| vhost != b"''");
                    }
                }
                b'L' if !locl => {
                    locl = true;
                    str = x_yes_no(value, &mut info.site, fSERV_Local);
                }
                b'P' if !priv_ && type_ != fSERV_Dns => {
                    priv_ = true;
                    str = x_yes_no(value, &mut info.site, fSERV_Private);
                }
                b'R' if !rate => {
                    rate = true;
                    str = x_ranged(value, &mut info.rate, SERV_MINIMAL_RATE, SERV_MAXIMAL_RATE);
                }
                b'S' if !(sful || type_ == fSERV_Dns || type_ & fSERV_Http != 0) => {
                    sful = true;
                    str = x_yes_no(value, &mut info.mode, fSERV_Stateful);
                }
                b'$' if !secu && type_ != fSERV_Dns => {
                    secu = true;
                    str = x_yes_no(value, &mut info.mode, fSERV_Secure);
                }
                b'T' if !time => {
                    time = true;
                    str = value;
                    if let Some((t, n)) = strtoul(value) {
                        info.time = t as TNCBI_Time;
                        str = &value[n..];
                    }
                }
                b'X' if !cros => {
                    cros = true;
                    str = x_yes_no(value, &mut info.site, fSERV_Interzone);
                }
                /* the '=' isn't a space, which ends the loop */
                _ => str = &str[1..],
            }
        } else if !algo {
            algo = true;
            if let Some(f) = kFlags.iter().find(|f| starts_with_nocase(str, f.0.as_bytes()))
                && !(f.2 != 0 && cros)
            {
                if f.2 != 0 {
                    cros = true;
                    info.site |= f.2;
                }
                info.algo = f.1;
                str = &str[f.0.len()..];
            }
        } else {
            break;
        }
        if !str.is_empty() && !isspace(str[0]) {
            break;
        }
        str = skip_spaces(str);
    }

    let vhost_ok = info.mode & fSERV_Secure != 0 || type_ & fSERV_Http != 0;
    if !str.is_empty() || (vh && !vhost_ok) {
        return None;
    }
    if let Some(vhost) = vhost.filter(|_| vh || vhost_ok) {
        info.vhost = vhost.to_vec();
    }
    info.set_name(name);
    if info.port == 0 && (type_ == fSERV_Ncbid || type_ & fSERV_Http != 0) {
        info.port = if secu { CONN_PORT_HTTPS } else { CONN_PORT_HTTP };
    }
    Some(info)
}

pub fn serv_read_info(str: &[u8]) -> Option<SSERV_Info> {
    serv_read_info_ex(str, None, false)
}

/// Make a copy of a server info with another name.
pub fn serv_copy_info_ex(orig: &SSERV_Info, name: Option<&[u8]>) -> SSERV_Info {
    let mut info = orig.clone();
    info.set_name(name);
    info
}

/// Return true if two server infos are equal.
pub fn serv_equal_info(i1: &SSERV_Info, i2: &SSERV_Info) -> bool {
    /* NB: IPv6 address causes the "host" field to be INADDR_NONE(-1) */
    if i1.type_ != i2.type_ || i1.host != i2.host || i1.port != i2.port {
        return false;
    }
    if !ncbi_is_empty_ipv6(&i1.addr) && !ncbi_is_empty_ipv6(&i2.addr) && i1.addr != i2.addr {
        return false;
    }
    /* there is nothing to compare for DNS */
    i1.type_ == fSERV_Dns || i1.u == i2.u
}

impl SSERV_Info {
    fn set_name(&mut self, x_name: Option<&[u8]>) {
        self.name = x_name.unwrap_or_default().to_vec();
        if let USERV_Info::dns { name } = &mut self.u {
            *name = x_name.is_some();
        }
    }

    /// `info->u.firewall.type`, which the original also reads if it isn't a firewall: this is then what else is there in the union, the
    /// offset of the first string for some
    pub(super) fn firewall_type(&self) -> ESERV_Type {
        match self.u {
            USERV_Info::firewall { type_ } => type_,
            USERV_Info::ncbid { .. } => 4,
            USERV_Info::http { .. } => 8,
            USERV_Info::dns { name } => name as ESERV_Type,
            USERV_Info::standalone => 0,
        }
    }
}

/// Constructor's common part
fn x_create_info(type_: ESERV_Type, host: u32, port: u16, u: USERV_Info) -> SSERV_Info {
    SSERV_Info {
        type_,
        host,
        port,
        mode: 0,
        site: fSERV_Local,
        time: 0,
        coef: 0.0,
        rate: 0.0,
        mime_t: eMIME_T_Undefined,
        mime_s: eMIME_Undefined,
        mime_e: eENCOD_None,
        algo: SERV_DEFAULT_ALGO,
        addr: TNCBI_IPv6Addr::default(),
        vhost: string::new(),
        u,
        name: string::new(),
    }
}

pub fn serv_create_ncbid_info_ex(host: u32, port: u16, args: &[u8]) -> SSERV_Info {
    let args = if args == b"''" /*special case*/ { string::new() } else { args.to_vec() };
    x_create_info(fSERV_Ncbid, host, port, USERV_Info::ncbid { args })
}

pub fn serv_create_standalone_info_ex(host: u32, port: u16) -> SSERV_Info {
    x_create_info(fSERV_Standalone, host, port, USERV_Info::standalone)
}

pub fn serv_create_http_info_ex(type_: ESERV_Type, host: u32, port: u16, path: &[u8], args: &[u8]) -> Option<SSERV_Info> {
    if type_ & !fSERV_Http != 0 || path.is_empty() {
        return None;
    }
    Some(x_create_info(type_, host, port, USERV_Info::http { path: path.to_vec(), args: args.to_vec() }))
}

pub fn serv_create_firewall_info_ex(host: u32, port: u16, type_: ESERV_Type) -> SSERV_Info {
    x_create_info(fSERV_Firewall, host, port, USERV_Info::firewall { type_ })
}

pub fn serv_create_dns_info_ex(host: u32) -> SSERV_Info {
    x_create_info(fSERV_Dns, host, 0, USERV_Info::dns { name: false })
}
