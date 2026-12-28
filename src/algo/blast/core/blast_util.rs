//! Port of `include/algo/blast/core/blast_util.h` and `src/algo/blast/core/blast_util.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use libc::free;

// ===== include/algo/blast/core/blast_util.h =====

/// Bit mask for obtaining a single base from a byte in ncbi2na format
pub const NCBI2NA_MASK: i32 = 0x03;

/// Macro to extract base N from a byte x (N >= 0, N < 4)
#[inline(always)]
pub fn NCBI2NA_UNPACK_BASE(x: i32, n: i32) -> i32 {
    (x >> (2 * n)) & NCBI2NA_MASK
}

/// Maximal unpacked subject sequence length for which full translation is
/// performed up front.
pub const MAX_FULL_TRANSLATION: i32 = 2100;

/// This sentry value is used as a 'fence' around the valid portions
/// of partially decoded sequences.  If an alignment finds this value
/// in a subject sequence, the fence_hit flag should be used to request
/// a refetch of the whole sequence, and the alignment restarted.
/// @note this value is repeated in seqdbgeneral.hpp
pub const FENCE_SENTRY: i32 = 201;

pub unsafe extern "C" fn _sfree(x: *mut *mut c_void) {
    free(*x);
    *x = core::ptr::null_mut();
}
