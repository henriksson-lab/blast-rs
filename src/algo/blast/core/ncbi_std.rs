//! Port of `include/algo/blast/core/ncbi_std.h` and `src/algo/blast/core/ncbi_std.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{malloc, memcpy};
use core::ffi::{c_char, c_void};

// ===== include/algo/blast/core/ncbi_std.h =====

/// bool replacment for C
pub type Boolean = u8;

/// bool replacment for C indicating true.
pub const TRUE: Boolean = 1;

/// bool replacment for C indicating false.
pub const FALSE: Boolean = 0;

/// returns smaller of a and b.
#[inline(always)]
pub fn MIN<T: PartialOrd>(a: T, b: T) -> T {
    if a > b { b } else { a }
}

/// returns larger of a and b.
#[inline(always)]
pub fn MAX<T: PartialOrd>(a: T, b: T) -> T {
    if a >= b { a } else { b }
}

/// returns absolute value of a (|a|)
#[inline(always)]
pub fn ABS<T: PartialOrd + Default + core::ops::Neg<Output = T>>(a: T) -> T {
    if a >= T::default() { a } else { -a }
}

/// 1 for positive a, -1 for negative, 0 for zero.
#[inline(always)]
pub fn SIGN<T: PartialOrd + Default>(a: T) -> i32 {
    if a > T::default() { 1 } else if a < T::default() { -1 } else { 0 }
}

/// largest number represented by unsigned int.
pub const UINT4_MAX: u32 = 4294967295;

/// largest nubmer represented by signed int
pub const INT4_MAX: i32 = 2147483647;

/// Smallest (most negative) number represented by signed int
pub const INT4_MIN: i32 = -2147483647-1;

/// natural log of 2.
pub const NCBIMATH_LN2: f64 = 0.69314718055994530941723212145818;

/// largest number represented by signed (two byte) short
pub const INT2_MAX: i32 = 32767;

/// smallest (most negative) number represented by signed (two byte) short
pub const INT2_MIN: i32 = -32768;

/// largest number represented by signed short (one byte)
pub const INT1_MAX: i32 = 127;

/// smallest (most negative) number represented by signed short (one byte)
pub const INT1_MIN: i32 = -128;

/// terminating byte of a char* string.
pub const NULLB: c_char = 0;

pub unsafe extern "C-unwind" fn blast_mem_dup(orig: *const c_void, size: usize) -> *mut c_void {
    let copy: *mut c_void;

    if orig.is_null() || size == 0 {
        return null_mut();
    }

    copy = malloc(size);
    if copy.is_null() {
        return null_mut();
    }

    memcpy(copy, orig, size);
    copy
}

