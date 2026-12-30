//! connect/ncbi_ipv6: IPv6 addressing support
//!
//! Left out: addresses in the notation of the DNS (`NcbiAddrToDNS()`, `NcbiStringToAddr()`), and networks (`NcbiIPv6Subnet()` ...), which
//! only the parts for NCBI's own hosts use.
use super::ncbi_ansi_ext::memcchr;
use super::ncbi_priv::isspace;
use super::ncbi_socket::sock_ntoa;
use core::ffi::{c_char, c_void};
use core::ptr::{null, null_mut};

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
    unsafe { memcchr(addr.octet.as_ptr().cast(), 0, addr.octet.len()).is_null() || (x_ncbi_is_ipv4(addr, false) && ncbi_ipv6_to_ipv4(addr, 0) == 0) }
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

/// Parse "str" as an IPv4 address, and return 0 if failed, otherwise a pointer to the first non-parsed char (which is neither a digit nor
/// a dot) and "dst" updated with the just read IPv4 address in network byte order.
unsafe fn x_string_to_ipv4(dst: *mut u32, str: *const c_char, len: usize) -> *const c_char {
    let mut octets = 0;
    let mut was_digit = false;
    let mut tmp = [0u8; 5];
    let mut ptr = 0;

    let mut n = 0;
    while n < len {
        let c = *str.add(n) as u8;
        if c.is_ascii_digit() {
            if was_digit && tmp[ptr] == 0 {
                return null(); /* leading "0" in octet */
            }
            let val = tmp[ptr] as u32 * 10 + (c - b'0') as u32;
            if val > 255 {
                return null();
            }
            tmp[ptr] = val as u8;
            if !was_digit {
                octets += 1;
                was_digit = true;
            }
        } else if c == b'.' {
            if !was_digit || octets >= 4 {
                return null();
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
        return null(); /* failure */
    }

    *dst = u32::from_ne_bytes([tmp[0], tmp[1], tmp[2], tmp[3]]);
    str.add(n)
}

unsafe fn x_ipv4_to_string(buf: *mut c_char, bufsize: usize, src: u32) -> *mut c_char {
    let ptr = src.to_ne_bytes();
    let tmp = format!("{}.{}.{}.{}", ptr[0], ptr[1], ptr[2], ptr[3]);
    let len = tmp.len();
    if len < bufsize {
        core::ptr::copy_nonoverlapping(tmp.as_ptr(), buf.cast(), len);
        *buf.add(len) = 0;
        buf.add(len)
    } else {
        null_mut()
    }
}

/// Returns ptr past read (0 on error)
unsafe fn x_string_to_ipv6(addr: *mut TNCBI_IPv6Addr, str: *const c_char, len: usize) -> *const c_char {
    #[derive(Clone, Copy)]
    struct SToken {
        ptr: *const c_char,
        len: usize,
    }
    const kWord: usize = size_of::<u16>();
    let mut token = [SToken { ptr: null(), len: 0 }; 16 / kWord + 1];
    let mut maxt = token.len() - 1;
    let at = |n: usize| *str.add(n) as u8;

    let mut n = 0;
    if len < 2 || (at(0) == b':' && {
        n = 1;
        at(1) != b':'
    }) {
        return null(); /* failure */
    }
    let mut gap = 0usize;
    let mut ipv4 = false;
    let mut ip = 0u32;
    let mut t = 0;
    token[t].ptr = str.add(n);
    while n <= len {
        debug_assert!(t <= maxt);
        if n == len || at(n) == b':' {
            token[t].len = str.add(n).offset_from(token[t].ptr) as usize;
            if token[t].len != 0 {
                let end = n == len;
                n += 1;
                if end {
                    t += 1;
                    if t > maxt {
                        return null(); /* failure */
                    }
                    break;
                }
            } else {
                let end = n == len;
                n += 1;
                if end {
                    break;
                }
                gap += 1;
                if gap > 1 {
                    /*RFC 4291 2.2, 2*/
                    return null(); /* failure */
                }
            }
            /*str[n - 1] == ':'*/
            token[t].len += 1;
            t += 1;
            if t > maxt {
                return null(); /* failure */
            }
            token[t].ptr = str.add(n);
            continue;
        }
        if !at(n).is_ascii_hexdigit() {
            token[t].len = str.add(n).offset_from(token[t].ptr) as usize;
            if token[t].len != 0 {
                if at(n) == b'.' {
                    if t <= maxt - kSize / kWord {
                        let end = x_string_to_ipv4(&mut ip, token[t].ptr, token[t].len + (len - n));
                        if !end.is_null() && *end as u8 != b':' && {
                            maxt -= kSize / kWord;
                            t <= maxt
                        } {
                            token[t].len = end.offset_from(token[t].ptr) as usize;
                            ipv4 = true;
                            break;
                        }
                    }
                    return null(); /* failure */
                }
                t += 1;
                if t > maxt {
                    return null(); /* failure */
                }
            }
            break;
        }
        n += 1;
    }

    if t < maxt && gap == 0 {
        return null(); /* failure */
    }

    let mut temp = TNCBI_IPv6Addr::default();
    let mut dst = 0;
    for n in 0..t {
        if *token[n].ptr as u8 != b':' {
            let mut end: *mut c_char = null_mut();
            *libc_errno() = 0;
            let val = libc::strtol(token[n].ptr, &mut end, 16);
            if *libc_errno() != 0 || val != (val & 0xFFFF) {
                return null(); /* failure */
            }
            if *end as u8 == b':' && n == t - usize::from(!ipv4) {
                return null(); /* failure */
            }
            temp.octet[dst..dst + kWord].copy_from_slice(&(val as u16).to_be_bytes());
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

    *addr = temp;
    token[t - 1].ptr.add(token[t - 1].len)
}

/// `errno`
pub unsafe fn libc_errno() -> *mut i32 {
    #[cfg(any(target_os = "macos", target_os = "ios", target_os = "freebsd"))]
    return libc::__error();
    #[cfg(not(any(target_os = "macos", target_os = "ios", target_os = "freebsd")))]
    return libc::__errno_location();
}

unsafe fn x_ipv6_to_string(buf: *mut c_char, bufsize: usize, addr: &TNCBI_IPv6Addr) -> *mut c_char {
    let mut ipv4 = [0 as c_char; 16];
    let word = |i: usize| u16::from_be_bytes([addr.octet[2 * i], addr.octet[2 * i + 1]]);
    let mut n;
    if x_ncbi_is_ipv4(addr, true) {
        let o = &addr.octet;
        sock_ntoa(u32::from_ne_bytes([o[12], o[13], o[14], o[15]]), ipv4.as_mut_ptr(), ipv4.len());
        n = (16 - kSize) / 2;
    } else {
        n = 16 / 2;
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

    i = libc::strlen(ipv4.as_ptr());
    if i != 0 && !ipv6.ends_with(':') {
        ipv6.push(':');
    }
    n = ipv6.len();
    let len = n + i;
    if len < bufsize {
        core::ptr::copy_nonoverlapping(ipv6.as_ptr(), buf.cast(), n);
        core::ptr::copy_nonoverlapping(ipv4.as_ptr(), buf.add(n), i);
        *buf.add(len) = 0;
        buf.add(len)
    } else {
        null_mut()
    }
}

/// Convert an address into a string: IPv4 if it is mapped IPv4. Returns ptr past written (points to '\0'); 0 on error
pub unsafe fn ncbi_addr_to_string(buf: *mut c_char, bufsize: usize, addr: *const TNCBI_IPv6Addr) -> *mut c_char {
    if buf.is_null() || bufsize == 0 {
        return null_mut();
    }
    *buf = 0;
    if addr.is_null() {
        return null_mut();
    }

    if x_ncbi_is_ipv4(&*addr, false) {
        let ipv4 = ncbi_ipv6_to_ipv4(&*addr, 0);
        return x_ipv4_to_string(buf, bufsize, ipv4);
    }
    x_ipv6_to_string(buf, bufsize, &*addr)
}

/// `NcbiIPToAddr()`: convert the first word of a string, either full-quad IPv4 or IPv6, into an address (IPv4 is mapped). This is
/// `s_StringToAddr()` with `eNcbiIP_Dot`.
pub unsafe fn ncbi_ip_to_addr(addr: *mut TNCBI_IPv6Addr, mut str: *const c_char, mut len: usize) -> *const c_char {
    if addr.is_null() {
        return null(); /* failure */
    }
    addr.cast::<c_void>().write_bytes(0, size_of::<TNCBI_IPv6Addr>());
    if str.is_null() || *str == 0 {
        return null(); /* failure */
    }

    if len == 0 {
        len = libc::strlen(str);
    }
    let mut n = 0;
    while n < len && isspace(*str.add(n)) {
        n += 1;
    }
    str = str.add(n);
    len -= n;
    n = 0;
    while n < len && !(*str.add(n) == 0 || isspace(*str.add(n))) {
        n += 1;
    }
    len = n;
    if len == 0 {
        return null(); /* failure */
    }

    let mut ipv4 = 0;
    let tmp = x_string_to_ipv4(&mut ipv4, str, len);
    if !tmp.is_null() {
        ncbi_ipv4_to_ipv6(&mut *addr, ipv4, 0);
        return tmp;
    }
    x_string_to_ipv6(addr, str, len)
}
