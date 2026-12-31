//! What the C core gets from its compiler and system libraries.
//! This module has no counterpart in the C tree.

use core::ffi::{c_char, c_int, c_void};

pub const HUGE_VAL: f64 = f64::INFINITY;

unsafe extern "C" {
    // The system math library, so results are the same bits C gets.
    pub safe fn exp(x: f64) -> f64;
    pub safe fn log(x: f64) -> f64;
    pub safe fn sin(x: f64) -> f64;
    pub safe fn pow(x: f64, y: f64) -> f64;
    pub safe fn log10(x: f64) -> f64;
    pub safe fn acos(x: f64) -> f64;

    // stdio, with FILE as an opaque pointer.
    pub fn fprintf(stream: *mut c_void, format: *const c_char, ...) -> c_int;
    pub fn fopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    pub fn fclose(stream: *mut c_void) -> c_int;
    pub fn fgets(s: *mut c_char, n: c_int, stream: *mut c_void) -> *mut c_char;
    #[cfg_attr(not(target_vendor = "apple"), link_name = "stderr")]
    pub static mut __stderrp: *mut c_void;
    // Prefixed because boost_erf.c has functions of nearly the same name.
    #[link_name = "erf"]
    pub safe fn libm_erf(x: f64) -> f64;
    #[link_name = "erfc"]
    pub safe fn libm_erfc(x: f64) -> f64;
}

/// C's `++` and `--` inside a larger expression, for integers and pointers.
pub trait Step: Copy {
    fn step(self, n: isize) -> Self;
}
macro_rules! step_int {
    ($($t:ty)*) => { $(impl Step for $t {
        #[inline(always)]
        fn step(self, n: isize) -> Self { self.wrapping_add(n as $t) }
    })* };
}
step_int!(i8 u8 i16 u16 i32 u32 i64 u64 isize usize);
impl Step for f64 {
    #[inline(always)]
    fn step(self, n: isize) -> Self { self + n as f64 }
}
impl<T> Step for *mut T {
    #[inline(always)]
    fn step(self, n: isize) -> Self { self.wrapping_offset(n) }
}
impl<T> Step for *const T {
    #[inline(always)]
    fn step(self, n: isize) -> Self { self.wrapping_offset(n) }
}
#[doc(hidden)]
#[macro_export]
macro_rules! post_inc {
    ($x:expr) => {{ let p = &raw mut $x; let v = *p; *p = $crate::c_compat::Step::step(v, 1); v }};
}
#[doc(hidden)]
#[macro_export]
macro_rules! post_dec {
    ($x:expr) => {{ let p = &raw mut $x; let v = *p; *p = $crate::c_compat::Step::step(v, -1); v }};
}
#[doc(hidden)]
#[macro_export]
macro_rules! pre_inc {
    ($x:expr) => {{ let p = &raw mut $x; *p = $crate::c_compat::Step::step(*p, 1); *p }};
}
#[doc(hidden)]
#[macro_export]
macro_rules! pre_dec {
    ($x:expr) => {{ let p = &raw mut $x; *p = $crate::c_compat::Step::step(*p, -1); *p }};
}
pub use {post_dec, post_inc, pre_dec, pre_inc};

/// `qsort` of the C library on a slice. As it isn't stable, which of two equal elements comes first
/// is up to it, and results depend on that. `compare` is a function or a closure without captures.
pub fn qsort_slice<T, F: Fn(&T, &T) -> i32 + Copy>(elements: &mut [T], _compare: F) {
    const { assert!(size_of::<F>() == 0) };
    unsafe extern "C" fn compare_as_c<T, F: Fn(&T, &T) -> i32 + Copy>(a: *const c_void, b: *const c_void) -> i32 {
        // SAFETY: F has no size and qsort_slice was given one; qsort passes elements of the slice
        unsafe { core::mem::MaybeUninit::<F>::uninit().assume_init()(&*a.cast(), &*b.cast()) }
    }
    // SAFETY: qsort only exchanges the elements, and compare_as_c gets pointers to them
    unsafe { libc::qsort(elements.as_mut_ptr().cast(), elements.len(), size_of::<T>(), Some(compare_as_c::<T, F>)) }
}
