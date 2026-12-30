//! connect/ncbi_priv: private header of the connection library: error codes, messages and the registry.
//!
//! In the original an application can replace the log, the registry and the lock (`CORE_SetLOG` ...). BLAST's programs always have those
//! of `CConnIniter` (`ncbi_core_cxx`): the diagnostics of the toolkit and the configuration of the application. These are called directly
//! here. The lock guards the replacement and changes of the registry, which don't exist here, so it is left out. Traces (`CORE_TRACE`)
//! and what is only compiled with `_DEBUG` are left out too.
use super::ncbi_core::*;
use super::ncbi_core_cxx::s_reg_get;
use core::ffi::c_char;
use core::ffi::CStr;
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

/// A C string as bytes for a message; "" for NULL
pub unsafe fn cs<'a>(s: *const c_char) -> &'a [u8] {
    if s.is_null() { b"" } else { CStr::from_ptr(s).to_bytes() }
}

/// `CORE_REG_GET(section, name, value, value_size, def_value)`: `g_CORE_RegistryGET()` with `REG_Get()`
pub unsafe fn g_core_registry_get(section: *const c_char, name: *const c_char, value: *mut c_char, value_size: usize, def_value: *const c_char) -> *const c_char {
    reg_get(s_reg_get, section, name, value, value_size, def_value)
}

pub static g_NCBI_ConnectRandomSeed: AtomicU32 = AtomicU32::new(0);

/// Allocated copy of bytes, with a 0 at the end
pub unsafe fn x_strndup(s: *const c_char, n: usize) -> *mut c_char {
    let n = libc::strnlen(s, n);
    let p = libc::malloc(n + 1).cast::<c_char>();
    if !p.is_null() {
        core::ptr::copy_nonoverlapping(s, p, n);
        *p.add(n) = 0;
    }
    p
}

/// `isspace((unsigned char) c)`
#[inline]
pub fn isspace(c: c_char) -> bool {
    matches!(c as u8, b' ' | b'\t' | b'\n' | 11 | 12 | b'\r')
}

#[inline]
pub fn isdigit(c: c_char) -> bool {
    (c as u8).is_ascii_digit()
}
