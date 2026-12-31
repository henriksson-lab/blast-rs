//! connect/ncbi_priv: private header of the connection library: error codes, messages and the registry.
//!
//! In the original an application can replace the log, the registry and the lock (`CORE_SetLOG` ...). BLAST's programs always have those
//! of `CConnIniter` (`ncbi_core_cxx`): the diagnostics of the toolkit and the configuration of the application. These are called directly
//! here. The lock guards the replacement and changes of the registry, which don't exist here, so it is left out. Traces (`CORE_TRACE`)
//! and what is only compiled with `_DEBUG` are left out too.
use super::ncbi_core::*;
use super::ncbi_core_cxx::s_reg_get;
use crate::corelib::string;
use core::sync::atomic::AtomicU32;

pub const Connect_Conn: i32 = 301;
pub const Connect_Socket: i32 = 302;
pub const Connect_Util: i32 = 303;
pub const Connect_LBSM: i32 = 304;
pub const Connect_HTTP: i32 = 307;
pub const Connect_Service: i32 = 308;
pub const Connect_TLS: i32 = 310;

/// `CORE_LOG[F]_X(subcode, level, (parts))`; the code is the `NCBI_USE_ERRCODE_X` of the file. The parts are joined.
#[doc(hidden)]
#[macro_export]
macro_rules! CORE_LOG_X {
    ($code:expr, $subcode:expr, $level:expr, $($part:expr),+ $(,)?) => {
        $crate::connect::ncbi_core_cxx::s_log_handler($code, $subcode, $level, &$crate::STR!($($part),+))
    };
}

/// `CORE_LOG[F]_ERRNO_X(subcode, level, error, (parts))`
#[doc(hidden)]
#[macro_export]
macro_rules! CORE_LOG_ERRNO_X {
    ($code:expr, $subcode:expr, $level:expr, $error:expr, $($part:expr),+ $(,)?) => {
        $crate::connect::ncbi_core_cxx::s_log_handler($code, $subcode, $level,
            &$crate::connect::ncbi_util::ncbi_message_plus_error(&$crate::STR!($($part),+), $error, b""))
    };
}

/// `CORE_REG_GET(section, name, value, value_size, def_value)`: `g_CORE_RegistryGET()` with `REG_Get()`
pub fn g_core_registry_get(section: &[u8], name: &[u8], value: &mut string, value_size: usize, def_value: &[u8]) -> bool {
    reg_get(s_reg_get, section, name, value, value_size, def_value)
}

pub static g_NCBI_ConnectRandomSeed: AtomicU32 = AtomicU32::new(0);

/****************************************************************************
 * What the original does with 0-terminated strings
 */

/// `isspace((unsigned char) c)`
#[inline]
pub fn isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 11 | 12 | b'\r')
}

#[inline]
pub fn isdigit(c: u8) -> bool {
    c.is_ascii_digit()
}

/// The part before the first 0, where a string of the original ends
pub fn cut0(s: &[u8]) -> &[u8] {
    &s[..find(s, 0).unwrap_or(s.len())]
}

/// `s[i]`, which is 0 at the end of the string
#[inline]
pub fn at(s: &[u8], i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

/// `strchr()`
pub fn find(s: &[u8], c: u8) -> Option<usize> {
    s.iter().position(|&x| x == c)
}

/// `strspn()`
pub fn span(s: &[u8], set: &[u8]) -> usize {
    s.iter().position(|c| !set.contains(c)).unwrap_or(s.len())
}

/// `strcspn()`
pub fn cspan(s: &[u8], set: &[u8]) -> usize {
    s.iter().position(|c| set.contains(c)).unwrap_or(s.len())
}

/// Where the first word ends
pub fn word_len(s: &[u8]) -> usize {
    s.iter().position(|&c| isspace(c)).unwrap_or(s.len())
}

/// `strncasecmp(s, start, strlen(start)) == 0`
pub fn starts_with_nocase(s: &[u8], start: &[u8]) -> bool {
    s.len() >= start.len() && s[..start.len()].eq_ignore_ascii_case(start)
}

pub fn skip_spaces(s: &[u8]) -> &[u8] {
    &s[s.iter().position(|&c| !isspace(c)).unwrap_or(s.len())..]
}

/// Without space at both ends
pub fn trim_spaces(s: &[u8]) -> &[u8] {
    let s = skip_spaces(s);
    &s[..s.iter().rposition(|&c| !isspace(c)).map_or(0, |p| p + 1)]
}

/// Sign, and where the digits start and end
fn x_number(s: &[u8]) -> (bool, usize, usize) {
    let mut start = s.len() - skip_spaces(s).len();
    let neg = at(s, start) == b'-';
    if neg || at(s, start) == b'+' {
        start += 1;
    }
    let digits = s[start..].iter().position(|&c| !isdigit(c)).unwrap_or(s.len() - start);
    (neg, start, start + digits)
}

/// `strtol(s, &e, 10)`: the number, `None` if it is too large, and its length
pub fn strtol(s: &[u8]) -> (Option<i64>, usize) {
    let (neg, start, end) = x_number(s);
    if start == end {
        return (Some(0), 0);
    }
    let value = s[start..end].iter().try_fold(0i64, |x, &c| {
        let (x, d) = (x.checked_mul(10)?, (c - b'0') as i64);
        if neg { x.checked_sub(d) } else { x.checked_add(d) }
    });
    (value, end)
}

/// `strtoul(s, &e, 10)`, `sscanf(s, "%lu%n")`: the number, which is the largest one if it is too large, and its length
pub fn strtoul(s: &[u8]) -> Option<(u64, usize)> {
    let (neg, start, end) = x_number(s);
    if start == end {
        return None;
    }
    match s[start..end].iter().try_fold(0u64, |x, &c| x.checked_mul(10)?.checked_add((c - b'0') as u64)) {
        Some(x) => Some((if neg { x.wrapping_neg() } else { x }, end)),
        None => Some((u64::MAX, end)),
    }
}

/// `atoi()`
pub fn atoi(s: &[u8]) -> i32 {
    strtol(s).0.unwrap_or(if at(skip_spaces(s), 0) == b'-' { i64::MIN } else { i64::MAX }) as i32
}
