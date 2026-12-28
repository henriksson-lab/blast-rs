//! What the C core gets from its compiler and system libraries.
//! This is the only module without a counterpart in the C tree.

use core::ffi::{c_char, c_int, c_void};

pub const HUGE_VAL: f64 = f64::INFINITY;

unsafe extern "C" {
    // The system math library, so results are the same bits C gets.
    pub fn exp(x: f64) -> f64;
    pub fn log(x: f64) -> f64;
    pub fn sin(x: f64) -> f64;
    pub fn pow(x: f64, y: f64) -> f64;
    pub fn log10(x: f64) -> f64;
    pub fn acos(x: f64) -> f64;

    // stdio, with FILE as an opaque pointer.
    pub fn fprintf(stream: *mut c_void, format: *const c_char, ...) -> c_int;
    pub fn fopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    pub fn fclose(stream: *mut c_void) -> c_int;
    pub fn fgets(s: *mut c_char, n: c_int, stream: *mut c_void) -> *mut c_char;
    #[cfg_attr(not(target_vendor = "apple"), link_name = "stderr")]
    pub static mut __stderrp: *mut c_void;
    // Prefixed because boost_erf.c has functions of nearly the same name.
    #[link_name = "erf"]
    pub fn libm_erf(x: f64) -> f64;
    #[link_name = "erfc"]
    pub fn libm_erfc(x: f64) -> f64;
}

/// `a * b + c` where the C compiler sees both operations in one expression.
///
/// Clang may then round once instead of twice. It does on arm64, but not on
/// baseline x86-64. Use this exactly where clang emits `llvm.fmuladd`
/// (see `target/port/ir/*.ll`), and plain `*` and `+` everywhere else.
#[inline(always)]
pub fn fmuladd(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_arch = "aarch64")]
    return a.mul_add(b, c);
    #[cfg(not(target_arch = "aarch64"))]
    return a * b + c;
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
impl<T> Step for *mut T {
    #[inline(always)]
    fn step(self, n: isize) -> Self { self.wrapping_offset(n) }
}
impl<T> Step for *const T {
    #[inline(always)]
    fn step(self, n: isize) -> Self { self.wrapping_offset(n) }
}
macro_rules! post_inc {
    ($x:expr) => {{ let p = &raw mut $x; let v = *p; *p = crate::c_compat::Step::step(v, 1); v }};
}
macro_rules! post_dec {
    ($x:expr) => {{ let p = &raw mut $x; let v = *p; *p = crate::c_compat::Step::step(v, -1); v }};
}
macro_rules! pre_inc {
    ($x:expr) => {{ let p = &raw mut $x; *p = crate::c_compat::Step::step(*p, 1); *p }};
}
macro_rules! pre_dec {
    ($x:expr) => {{ let p = &raw mut $x; *p = crate::c_compat::Step::step(*p, -1); *p }};
}
pub(crate) use {post_dec, post_inc, pre_dec, pre_inc};
