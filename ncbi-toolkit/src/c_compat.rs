//! What the C core gets from its compiler and system libraries.
//! This module has no counterpart in the C tree.


pub const HUGE_VAL: f64 = f64::INFINITY;

#[cfg(not(miri))]
unsafe extern "C" {
    // The system math library, so results are the same bits C gets.
    pub safe fn exp(x: f64) -> f64;
    pub safe fn log(x: f64) -> f64;
    pub safe fn sin(x: f64) -> f64;
    pub safe fn pow(x: f64, y: f64) -> f64;
    pub safe fn log10(x: f64) -> f64;
    pub safe fn acos(x: f64) -> f64;
    pub safe fn ldexp(x: f64, exp: i32) -> f64;

    // stdio, with FILE as an opaque pointer.
    #[link_name = "erf"]
    pub safe fn libm_erf(x: f64) -> f64;
    #[link_name = "erfc"]
    pub safe fn libm_erfc(x: f64) -> f64;
}

/// Miri doesn't know all of them under these names
#[cfg(miri)]
mod miri_math {
    macro_rules! methods {
        ($($name:ident = $method:ident($($y:ident)?);)*) => { $(pub fn $name(x: f64 $(, $y: f64)?) -> f64 { x.$method($($y)?) })* };
    }
    methods!(exp = exp(); log = ln(); sin = sin(); pow = powf(y); log10 = log10(); acos = acos(););
    unsafe extern "C" {
        pub safe fn ldexp(x: f64, exp: i32) -> f64;
        #[link_name = "erf"]
        pub safe fn libm_erf(x: f64) -> f64;
        #[link_name = "erfc"]
        pub safe fn libm_erfc(x: f64) -> f64;
    }
}
#[cfg(miri)]
pub use miri_math::*;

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

pub use crate::c_qsort::qsort_slice;

/// What the programs set for themselves. The environment of the process can't be changed safely while there are other threads.
static OWN_ENVIRONMENT: std::sync::RwLock<Vec<(&str, &str)>> = std::sync::RwLock::new(vec![]);

/// `setenv()`, for `getenv()` below
pub fn setenv(name: &'static str, value: &'static str) {
    let mut own = OWN_ENVIRONMENT.write().unwrap_or_else(|e| e.into_inner());
    own.retain(|x| x.0 != name);
    own.push((name, value));
}

/// `getenv()`
pub fn getenv(name: &str) -> Option<std::ffi::OsString> {
    let own = OWN_ENVIRONMENT.read().unwrap_or_else(|e| e.into_inner());
    own.iter().find(|x| x.0 == name).map(|x| x.1.into()).or_else(|| std::env::var_os(name))
}

/// The text of the system with these bytes
pub fn os_of_bytes(text: &[u8]) -> std::borrow::Cow<'_, std::ffi::OsStr> {
    match path_of_bytes(text) {
        std::borrow::Cow::Borrowed(path) => path.as_os_str().into(),
        std::borrow::Cow::Owned(path) => path.into_os_string().into(),
    }
}

/// The path that is written with these bytes
pub fn path_of_bytes(path: &[u8]) -> std::borrow::Cow<'_, std::path::Path> {
    #[cfg(unix)]
    {
        std::path::Path::new(<std::ffi::OsStr as std::os::unix::ffi::OsStrExt>::from_bytes(path)).into()
    }
    #[cfg(not(unix))]
    {
        std::path::PathBuf::from(String::from_utf8_lossy(path).into_owned()).into()
    }
}
