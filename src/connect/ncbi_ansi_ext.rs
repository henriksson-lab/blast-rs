//! connect/ncbi_ansi_ext: Non-ANSI, yet widely used string/memory functions
//!
//! What the C library has (`strcasecmp()`, `strdup()` ...) is taken from there.
use super::ncbi_priv::{isdigit, isspace};
use core::ffi::{c_char, c_int, c_void};
use core::ptr::{null, null_mut};

/// Similar to strncpy() but doesn't fill the remaining space with 0s, and always ends the string: `s1` needs `n + 1` bytes
pub unsafe fn strncpy0(s1: *mut c_char, s2: *const c_char, n: usize) -> *mut c_char {
    *s1 = 0;
    libc::strncat(s1, s2, n)
}

/// Find first byte that isn't `c`
pub unsafe fn memcchr(s: *const c_void, c: c_int, n: usize) -> *const c_void {
    let mut p: *const u8 = s.cast();
    for _ in 0..n {
        if *p != c as u8 {
            return p.cast();
        }
        p = p.add(1);
    }
    null()
}

pub unsafe fn strupr(s: *mut c_char) -> *mut c_char {
    let mut t = s;
    while *t != 0 {
        *t = (*t as u8).to_ascii_uppercase() as c_char;
        t = t.add(1);
    }
    s
}

pub unsafe fn strlwr(s: *mut c_char) -> *mut c_char {
    let mut t = s;
    while *t != 0 {
        *t = (*t as u8).to_ascii_lowercase() as c_char;
        t = t.add(1);
    }
    s
}

static x_pow10: [f64; 8] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7];

/// Convert a double to a string with "p" digits after the point, whatever the locale; returns the end of the string.
pub unsafe fn ncbi_simple_ftoa(s: *mut c_char, f: f64, mut p: c_int) -> *mut c_char {
    if p < 0 {
        p = 0;
    } else if p >= x_pow10.len() as c_int {
        p = x_pow10.len() as c_int - 1;
    }
    let w = x_pow10[p as usize];
    let v = if f < 0.0 { -f } else { f };
    let x = (v + 0.5 / w) as i64;
    let y = (w * (v - x as f64) + 0.5) as i64;
    let format = if f < 0.0 { c"-%ld%s%.*lu" } else { c"%ld%s%.*lu" };
    let dot = if p == 0 { c"" } else { c"." };
    s.add(libc::sprintf(s, format.as_ptr(), x, dot.as_ptr(), p, y) as usize)
}

/// Convert a string to a double, whatever the locale. `t` gets the end of the number.
pub unsafe fn ncbi_simple_atof(mut s: *const c_char, t: *mut *mut c_char) -> f64 {
    let n;
    let mut e: *mut c_char = null_mut();

    if !t.is_null() {
        *t = s.cast_mut();
    }
    while isspace(*s) {
        s = s.add(1);
    }
    if (*s as u8 == b'-' || *s as u8 == b'+') && (*s.add(1) as u8 == b'.' || isdigit(*s.add(1))) {
        n = *s as u8 == b'-';
        s = s.add(1);
    } else {
        n = false;
    }

    let x = libc::strtol(s, &mut e, 10);
    if *e as u8 == b'.' {
        if isdigit(*e.add(1)) {
            e = e.add(1);
            s = e;
            let y = libc::strtoul(s, &mut e, 10);
            let mut p = e.offset_from(s) as usize;
            let mut w;
            if p >= x_pow10.len() {
                w = 10.0;
                loop {
                    w *= x_pow10[x_pow10.len() - 1];
                    p -= x_pow10.len() - 1;
                    if p < x_pow10.len() {
                        break;
                    }
                }
                w *= x_pow10[p];
            } else {
                w = x_pow10[p];
            }
            if !t.is_null() {
                *t = e;
            }
            return if n { x.wrapping_neg() as f64 - y as f64 / w } else { x as f64 + y as f64 / w };
        } else if !t.is_null() && e.cast_const() > s {
            e = e.add(1);
            *t = e;
        }
    } else if !t.is_null() && e.cast_const() > s {
        *t = e;
    }
    (if n { x.wrapping_neg() } else { x }) as f64
}

pub unsafe fn ncbi_has_spaces(s: *const c_char, mut n: usize) -> bool {
    while n > 0 {
        n -= 1;
        if isspace(*s.add(n)) {
            return true;
        }
    }
    false
}
