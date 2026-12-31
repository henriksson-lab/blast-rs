//! connect/ncbi_ipv6: IPv6 addressing support
//!
//! Left out: addresses in the notation of the DNS (`NcbiAddrToDNS()`, `NcbiStringToAddr()`), and networks (`NcbiIPv6Subnet()` ...), which
//! only the parts for NCBI's own hosts use.
use super::ncbi_priv::{at, skip_spaces, word_len};
use super::ncbi_socket::sock_ntoa;

/// IPv6 address, in network byte order
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TNCBI_IPv6Addr {
    pub octet: [u8; 16],
}

const kSize: usize = size_of::<u32>();

fn x_ncbi_is_ipv4(addr: &TNCBI_IPv6Addr, compat: bool) -> bool {
    /* RFC 4291 2.1, 3
    NB: 2.5.5.1 and 2.5.5.2 - both obsoleted by RFC 6052 2.1 */
    let word = |i: usize| u16::from_ne_bytes([addr.octet[2 * i], addr.octet[2 * i + 1]]);
    for i in 0..5 {
        if word(i) != 0 {
            return false;
        }
    }
    let word = word(5);
    if word == 0x0000 {
        /* IPv4-compatible IPv6 */
        if compat && addr.octet[16 - kSize] != 0 {
            return true;
        }
        return false;
    }
    /* mapped IPv4 */
    word == 0xFFFF
}

/// Return true if the address is empty (either as IPv6 or as IPv4)
pub fn ncbi_is_empty_ipv6(addr: &TNCBI_IPv6Addr) -> bool {
    addr.octet == [0; 16] || (x_ncbi_is_ipv4(addr, false) && ncbi_ipv6_to_ipv4(addr, 0) == 0)
}

/// Return true if the address is mapped IPv4
pub fn ncbi_is_ipv4(addr: &TNCBI_IPv6Addr) -> bool {
    x_ncbi_is_ipv4(addr, false)
}

/// Extract an IPv4 address (in network byte order) embedded in IPv6
pub fn ncbi_ipv6_to_ipv4(addr: &TNCBI_IPv6Addr, mut pfxlen: usize) -> u32 {
    if pfxlen == 0 {
        if !x_ncbi_is_ipv4(addr, true) {
            return 0;
        }
        pfxlen = 96;
    }
    let o = &addr.octet;
    u32::from_ne_bytes(match pfxlen {
        /*RFC 6052 2.2*/
        32 => [o[4], o[5], o[6], o[7]],
        40 => [o[5], o[6], o[7], o[9]],
        48 => [o[6], o[7], o[9], o[10]],
        56 => [o[7], o[9], o[10], o[11]],
        64 => [o[9], o[10], o[11], o[12]],
        96 => [o[12], o[13], o[14], o[15]],
        _ => return u32::MAX, /* failure */
    })
}

/// Embed an IPv4 address (in network byte order) in IPv6
pub fn ncbi_ipv4_to_ipv6(addr: &mut TNCBI_IPv6Addr, ipv4: u32, mut pfxlen: usize) -> bool {
    if pfxlen == 0 {
        /* creates IPv6 mapped */
        *addr = TNCBI_IPv6Addr::default();
        addr.octet[10] = 0xFF;
        addr.octet[11] = 0xFF;
        pfxlen = 96;
    }
    let to: [usize; 4] = match pfxlen {
        /*RFC 6052 2.2*/
        32 => [4, 5, 6, 7],
        40 => [5, 6, 7, 9],
        48 => [6, 7, 9, 10],
        56 => [7, 9, 10, 11],
        64 => [9, 10, 11, 12],
        96 => [12, 13, 14, 15],
        _ => return false, /* failure */
    };
    for (i, b) in to.into_iter().zip(ipv4.to_ne_bytes()) {
        addr.octet[i] = b;
    }
    true /* success */
}

/// Parse "str" as an IPv4 address. Returns the address in network byte order, and where the first non-parsed char is (which is neither a
/// digit nor a dot).
fn x_string_to_ipv4(str: &[u8]) -> Option<(u32, usize)> {
    let mut octets = 0;
    let mut was_digit = false;
    let mut tmp = [0u8; 5];
    let mut ptr = 0;

    let mut n = 0;
    while n < str.len() {
        let c = str[n];
        if c.is_ascii_digit() {
            if was_digit && tmp[ptr] == 0 {
                return None; /* leading "0" in octet */
            }
            let val = tmp[ptr] as u32 * 10 + (c - b'0') as u32;
            if val > 255 {
                return None;
            }
            tmp[ptr] = val as u8;
            if !was_digit {
                octets += 1;
                was_digit = true;
            }
        } else if c == b'.' {
            if !was_digit || octets >= 4 {
                return None;
            }
            was_digit = false;
            ptr += 1;
            tmp[ptr] = 0;
        } else {
            break;
        }
        n += 1;
    }
    if octets != 4 {
        return None; /* failure */
    }

    Some((u32::from_ne_bytes([tmp[0], tmp[1], tmp[2], tmp[3]]), n))
}

/// Returns the address, and where the first char past read is
fn x_string_to_ipv6(str: &[u8]) -> Option<(TNCBI_IPv6Addr, usize)> {
    /// Where it starts, and its length
    #[derive(Clone, Copy, Default)]
    struct SToken {
        ptr: usize,
        len: usize,
    }
    const kWord: usize = size_of::<u16>();
    let mut token = [SToken::default(); 16 / kWord + 1];
    let mut maxt = token.len() - 1;
    let len = str.len();

    let mut n = 0;
    if len < 2 || (str[0] == b':' && {
        n = 1;
        str[1] != b':'
    }) {
        return None; /* failure */
    }
    let mut gap = 0usize;
    let mut ipv4 = false;
    let mut ip = 0u32;
    let mut t = 0;
    token[t].ptr = n;
    while n <= len {
        debug_assert!(t <= maxt);
        if n == len || str[n] == b':' {
            token[t].len = n - token[t].ptr;
            let end = n == len;
            n += 1;
            if token[t].len != 0 {
                if end {
                    t += 1;
                    if t > maxt {
                        return None; /* failure */
                    }
                    break;
                }
            } else {
                if end {
                    break;
                }
                gap += 1;
                if gap > 1 {
                    /*RFC 4291 2.2, 2*/
                    return None; /* failure */
                }
            }
            /*str[n - 1] == ':'*/
            token[t].len += 1;
            t += 1;
            if t > maxt {
                return None; /* failure */
            }
            token[t].ptr = n;
            continue;
        }
        if !str[n].is_ascii_hexdigit() {
            token[t].len = n - token[t].ptr;
            if token[t].len != 0 {
                if str[n] == b'.' {
                    if t <= maxt - kSize / kWord
                        && let Some((x_ip, end)) = x_string_to_ipv4(&str[token[t].ptr..])
                        && at(str, token[t].ptr + end) != b':'
                    {
                        maxt -= kSize / kWord;
                        if t <= maxt {
                            token[t].len = end;
                            ip = x_ip;
                            ipv4 = true;
                            break;
                        }
                    }
                    return None; /* failure */
                }
                t += 1;
                if t > maxt {
                    return None; /* failure */
                }
            }
            break;
        }
        n += 1;
    }

    if t < maxt && gap == 0 {
        return None; /* failure */
    }

    let mut temp = TNCBI_IPv6Addr::default();
    let mut dst = 0;
    for n in 0..t {
        let word = &str[token[n].ptr..];
        if at(word, 0) != b':' {
            /* strtol() */
            let word = if matches!(word, [b'0', b'x' | b'X', c, ..] if c.is_ascii_hexdigit()) { &word[2..] } else { word };
            let end = word.iter().position(|c| !c.is_ascii_hexdigit()).unwrap_or(word.len());
            /* no digits are a 0 */
            let val = word[..end].iter().try_fold(0u16, |x, &c| x.checked_mul(16).map(|x| x + (c as char).to_digit(16).unwrap() as u16))?;
            if at(word, end) == b':' && n == t - usize::from(!ipv4) {
                return None; /* failure */
            }
            temp.octet[dst..dst + kWord].copy_from_slice(&val.to_be_bytes());
            dst += kWord;
        } else {
            gap = (maxt - t) * kWord + kWord;
            temp.octet[dst..dst + gap].fill(0);
            dst += gap;
        }
    }
    if ipv4 {
        temp.octet[dst..dst + kSize].copy_from_slice(&ip.to_ne_bytes());
        t += 1;
    }

    Some((temp, token[t - 1].ptr + token[t - 1].len))
}

fn x_ipv6_to_string(addr: &TNCBI_IPv6Addr) -> String {
    let word = |i: usize| u16::from_be_bytes([addr.octet[2 * i], addr.octet[2 * i + 1]]);
    let mut ipv4 = String::new();
    let mut n = 16 / 2;
    if x_ncbi_is_ipv4(addr, true) {
        let o = &addr.octet;
        ipv4 = sock_ntoa(u32::from_ne_bytes([o[12], o[13], o[14], o[15]]));
        n = (16 - kSize) / 2;
    }

    let (mut pos, mut i, mut zpos, mut zlen) = (0, 0, 0, 0);
    loop {
        if i < n && word(i) == 0 {
            i += 1;
            continue;
        }
        let len = i - pos;
        if len > 1 {
            /*RFC 5952 4.2.2*/
            if zlen < len {
                zlen = len; /*RFC 5952 4.2.1*/
                zpos = pos;
            }
        }
        if i == n {
            break;
        }
        i += 1;
        pos = i;
    }

    let mut ipv6 = String::new();
    i = 0;
    while i < n {
        if zlen != 0 && zpos == i {
            ipv6.push(':');
            if zlen == n - i {
                ipv6.push(':');
            }
            i += zlen;
            zlen = 0; /*RFC 5952 4.2.3*/
            continue;
        }
        if i != 0 {
            ipv6.push(':');
        }
        ipv6 += &format!("{:x}", word(i)); /*RFC 5952 4.1, 4.3*/
        i += 1;
    }

    if !ipv4.is_empty() && !ipv6.ends_with(':') {
        ipv6.push(':');
    }
    ipv6 + &ipv4
}

/// Convert an address into a string: IPv4 if it is mapped IPv4
pub fn ncbi_addr_to_string(addr: &TNCBI_IPv6Addr) -> String {
    if x_ncbi_is_ipv4(addr, false) {
        return sock_ntoa(ncbi_ipv6_to_ipv4(addr, 0));
    }
    x_ipv6_to_string(addr)
}

/// `NcbiIPToAddr()`: convert the first word of a string, either full-quad IPv4 or IPv6, into an address (IPv4 is mapped). Returns also where
/// the first char is that doesn't belong to it. This is `s_StringToAddr()` with `eNcbiIP_Dot`.
pub fn ncbi_ip_to_addr(str: &[u8]) -> Option<(TNCBI_IPv6Addr, usize)> {
    let word = skip_spaces(str);
    let start = str.len() - word.len();
    let word = &word[..word_len(word)];
    if word.is_empty() {
        return None; /* failure */
    }

    if let Some((ipv4, end)) = x_string_to_ipv4(word) {
        let mut addr = TNCBI_IPv6Addr::default();
        ncbi_ipv4_to_ipv6(&mut addr, ipv4, 0);
        return Some((addr, start + end));
    }
    x_string_to_ipv6(word).map(|(addr, end)| (addr, start + end))
}
