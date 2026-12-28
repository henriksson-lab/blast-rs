//! What the C core gets from its compiler and system libraries.
//! This is the only module without a counterpart in the C tree.

pub const HUGE_VAL: f64 = f64::INFINITY;

unsafe extern "C" {
    // The system math library, so results are the same bits C gets.
    pub fn exp(x: f64) -> f64;
    pub fn log(x: f64) -> f64;
    pub fn sin(x: f64) -> f64;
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
