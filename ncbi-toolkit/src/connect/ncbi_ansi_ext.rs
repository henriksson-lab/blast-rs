//! connect/ncbi_ansi_ext: Non-ANSI, yet widely used string/memory functions
//!
//! Only the conversion of numbers. What else is there (`strcasecmp()`, `strncpy0()` ...) are methods of slices in Rust.
use super::ncbi_priv::{at, isdigit, isspace, strtol, strtoul};

static x_pow10: [f64; 8] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7];

/// Convert a double to a string with "p" digits after the point, whatever the locale
pub fn ncbi_simple_ftoa(f: f64, p: usize) -> String {
    let p = p.min(x_pow10.len() - 1);
    let w = x_pow10[p];
    let v = if f < 0.0 { -f } else { f };
    let x = (v + 0.5 / w) as i64;
    let y = (w * (v - x as f64) + 0.5) as i64;
    let sign = if f < 0.0 { "-" } else { "" };
    if p == 0 {
        /* "%.0lu" prints nothing for 0 */
        return if y == 0 { format!("{sign}{x}") } else { format!("{sign}{x}{}", y as u64) };
    }
    format!("{sign}{x}.{:0p$}", y as u64)
}

/// Convert a string to a double, whatever the locale. Returns the end of the number too, 0 if there is none, and whether it is in the
/// range of the integers it is made of (`errno`).
pub fn ncbi_simple_atof(str: &[u8]) -> (f64, usize, bool) {
    let mut s = str.iter().position(|&c| !isspace(c)).unwrap_or(str.len());
    let mut n = false;
    if matches!(at(str, s), b'-' | b'+') && (at(str, s + 1) == b'.' || isdigit(at(str, s + 1))) {
        n = str[s] == b'-';
        s += 1;
    }

    let (x, len) = strtol(&str[s..]);
    let mut ok = x.is_some();
    /* strtol() stops at the largest number */
    let x = x.unwrap_or(if at(str, s) == b'-' { i64::MIN } else { i64::MAX });
    let mut e = s + len;
    let mut t = 0;
    if at(str, e) == b'.' {
        if isdigit(at(str, e + 1)) {
            e += 1;
            let (y, mut p) = strtoul(&str[e..]).unwrap_or_default();
            e += p;
            /* too many digits behind the point are no error */
            ok = ok || y != u64::MAX;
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
            return (if n { x.wrapping_neg() as f64 - y as f64 / w } else { x as f64 + y as f64 / w }, e, ok);
        } else if len != 0 {
            t = e + 1;
        }
    } else if len != 0 {
        t = e;
    }
    ((if n { x.wrapping_neg() } else { x }) as f64, t, ok)
}

pub fn ncbi_has_spaces(s: &[u8]) -> bool {
    s.iter().any(|&c| isspace(c))
}
