//! connect/ncbi_types: timeouts and other basic types of the connection library.

/// Timeout structure
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct STimeout {
    /// seconds
    pub sec: u32,
    /// microseconds (modulo 1,000,000)
    pub usec: u32,
}

/// Default timeout
pub const kDefaultTimeout: *const STimeout = usize::MAX as *const STimeout;
/// Infinite timeout
pub const kInfiniteTimeout: *const STimeout = core::ptr::null();

pub type TNCBI_Size = u32;
pub type TNCBI_Time = u32;
pub const NCBI_TIME_INFINITE: TNCBI_Time = TNCBI_Time::MAX;
pub type TNCBI_BigCount = u64;

/// Convert STimeout to the number of milliseconds.
pub unsafe fn ncbi_timeout_to_ms(timeout: *const STimeout) -> u64 {
    if !timeout.is_null() { (*timeout).sec.wrapping_mul(1000).wrapping_add(((*timeout).usec + 500) / 1000) as u64 } else { u64::MAX }
}

/// Convert the number of milliseconds to STimeout.
pub unsafe fn ncbi_ms_to_timeout(timeout: *mut STimeout, ms: u64) -> *mut STimeout {
    if ms == u64::MAX {
        return core::ptr::null_mut();
    }
    (*timeout).sec = (ms / 1000) as u32;
    (*timeout).usec = ((ms % 1000) * 1000) as u32;
    timeout
}
