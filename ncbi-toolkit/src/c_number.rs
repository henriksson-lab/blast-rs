//! Numbers as text, as the C library writes and reads them: `snprintf` with a single conversion for a
//! double, and `strtod`, both in the "C" locale. This module has no counterpart in the C tree.

/// `snprintf(buf, n, format, value)`; the format has one conversion, for a double.
pub fn format_double(format: &[u8], value: f64) -> Vec<u8> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < format.len() {
        if format[i] != b'%' {
            out.push(format[i]);
            i += 1;
        } else if format.get(i + 1) == Some(&b'%') {
            out.push(b'%');
            i += 2;
        } else {
            i += 1;
            let (mut minus, mut plus, mut space, mut alternate, mut zero) = (false, false, false, false, false);
            loop {
                match format[i] {
                    b'-' => minus = true,
                    b'+' => plus = true,
                    b' ' => space = true,
                    b'#' => alternate = true,
                    b'0' => zero = true,
                    _ => break,
                }
                i += 1;
            }
            let mut number = || {
                let start = i;
                while format[i].is_ascii_digit() {
                    i += 1;
                }
                format[start..i].iter().fold(0, |n, d| n * 10 + (d - b'0') as usize)
            };
            let width = number();
            let mut precision = 6;
            if format[i] == b'.' {
                i += 1;
                let mut number = || {
                    let start = i;
                    while format[i].is_ascii_digit() {
                        i += 1;
                    }
                    format[start..i].iter().fold(0, |n, d| n * 10 + (d - b'0') as usize)
                };
                precision = number();
            }
            if format[i] == b'l' {
                i += 1;
            }
            let conversion = format[i];
            i += 1;

            let mut digits = if value.is_nan() {
                "nan".to_string()
            } else if value.is_infinite() {
                "inf".to_string()
            } else {
                let value = value.abs();
                match conversion {
                    b'e' => exponential(value, precision, alternate),
                    b'f' => fixed(value, precision, alternate),
                    b'g' => general(value, precision.max(1), alternate),
                    _ => panic!("no conversion for a double: {}", String::from_utf8_lossy(format)),
                }
            };
            if conversion.is_ascii_uppercase() {
                digits.make_ascii_uppercase();
            }
            let sign = if value.is_nan() {
                ""
            } else if value.is_sign_negative() {
                "-"
            } else if plus {
                "+"
            } else if space {
                " "
            } else {
                ""
            };
            let fill = width.saturating_sub(sign.len() + digits.len());
            let zeros = zero && !minus && value.is_finite();
            if !minus && !zeros {
                out.resize(out.len() + fill, b' ');
            }
            out.extend_from_slice(sign.as_bytes());
            if zeros {
                out.resize(out.len() + fill, b'0');
            }
            out.extend_from_slice(digits.as_bytes());
            if minus {
                out.resize(out.len() + fill, b' ');
            }
        }
    }
    out
}

fn fixed(value: f64, precision: usize, point: bool) -> String {
    format!("{value:.precision$}{}", if point && precision == 0 { "." } else { "" })
}

/// The digits before the exponent, and the exponent
fn split_exponential(value: f64, precision: usize) -> (String, i32) {
    let text = format!("{value:.precision$e}");
    let (digits, exponent) = text.split_once('e').unwrap();
    (digits.to_string(), exponent.parse().unwrap())
}

fn with_exponent(digits: &str, exponent: i32) -> String {
    format!("{digits}e{}{:02}", if exponent < 0 { '-' } else { '+' }, exponent.abs())
}

fn exponential(value: f64, precision: usize, point: bool) -> String {
    let (mut digits, exponent) = split_exponential(value, precision);
    if point && precision == 0 {
        digits.push('.');
    }
    with_exponent(&digits, exponent)
}

fn general(value: f64, precision: usize, alternate: bool) -> String {
    let (mut digits, exponent) = split_exponential(value, precision - 1);
    let is_fixed = exponent >= -4 && exponent < precision as i32;
    if is_fixed {
        digits = format!("{value:.*}", (precision as i32 - 1 - exponent) as usize);
    }
    if alternate {
        if !digits.contains('.') {
            digits.push('.');
        }
    } else if digits.contains('.') {
        digits.truncate(digits.trim_end_matches('0').trim_end_matches('.').len());
    }
    if is_fixed { digits } else { with_exponent(&digits, exponent) }
}

/// `strtod`: the number at the start of `s`, and how many bytes were read (0 if there is no number).
/// A zero byte ends the text, as in C.
pub fn strtod(s: &[u8]) -> (f64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = 0;
    while matches!(at(i), b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let negative = at(i) == b'-';
    if matches!(at(i), b'-' | b'+') {
        i += 1;
    }
    let signed = |x: f64| if negative { -x } else { x };
    let has = |i: usize, word: &[u8]| s.len() >= i + word.len() && s[i..i + word.len()].eq_ignore_ascii_case(word);

    if has(i, b"inf") {
        return (signed(f64::INFINITY), i + if has(i, b"infinity") { 8 } else { 3 });
    }
    if has(i, b"nan") {
        i += 3;
        if at(i) == b'(' {
            let mut end = i + 1;
            while at(end) != 0 && at(end) != b')' {
                end += 1;
            }
            if at(end) == b')' {
                i = end + 1;
            }
        }
        return (signed(f64::NAN), i);
    }
    if at(i) == b'0' && at(i + 1) | 32 == b'x' && (at(i + 2).is_ascii_hexdigit() || at(i + 2) == b'.' && at(i + 3).is_ascii_hexdigit()) {
        let (x, end) = hexadecimal(s, i + 2);
        return (signed(x), end);
    }

    let start = i;
    let mut digits = 0;
    while at(i).is_ascii_digit() {
        i += 1;
        digits += 1;
    }
    if at(i) == b'.' {
        let point = i;
        i += 1;
        while at(i).is_ascii_digit() {
            i += 1;
            digits += 1;
        }
        if digits == 0 {
            i = point;
        }
    }
    if digits == 0 {
        return (0., 0);
    }
    i = exponent(s, i, b'e').1;
    // these bytes are digits, signs, '.' and 'e'
    let x = std::str::from_utf8(&s[start..i]).unwrap().parse().unwrap();
    (signed(x), i)
}

/// `sscanf(s, "%ld", &n)`: None if there is no number. What is too large becomes the largest number, as in C.
/// A caller that reads an `int` takes the lower half, as C's library does.
pub fn sscanf_int(s: &[u8]) -> Option<i64> {
    let blanks = s.iter().take_while(|c| matches!(c, b' ' | b'\t'..=b'\r')).count();
    let s = &s[blanks..];
    let negative = s.first() == Some(&b'-');
    let s = &s[(negative || s.first() == Some(&b'+')) as usize..];
    let digits = s.iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return None;
    }
    Some(s[..digits].iter().fold(0i64, |n, d| {
        let d = (d - b'0') as i64;
        n.saturating_mul(10).saturating_add(if negative { -d } else { d })
    }))
}

/// `atoi()`
pub fn atoi(s: &[u8]) -> i32 {
    sscanf_int(s).unwrap_or(0) as i32
}

/// The exponent at `i`, if there is a complete one, and where it ends
fn exponent(s: &[u8], i: usize, letter: u8) -> (i64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    if at(i) | 32 != letter {
        return (0, i);
    }
    let mut end = i + 1;
    let negative = at(end) == b'-';
    if matches!(at(end), b'-' | b'+') {
        end += 1;
    }
    if !at(end).is_ascii_digit() {
        return (0, i);
    }
    let mut n = 0i64;
    while at(end).is_ascii_digit() {
        n = (n * 10 + (at(end) - b'0') as i64).min(1 << 40);
        end += 1;
    }
    (if negative { -n } else { n }, end)
}

fn hexadecimal(s: &[u8], mut i: usize) -> (f64, usize) {
    let mut mantissa = 0u64;
    let mut scale = 0i64;
    let mut after_point = false;
    loop {
        match s.get(i) {
            Some(b'.') if !after_point => after_point = true,
            Some(c) if c.is_ascii_hexdigit() => {
                let digit = (*c as char).to_digit(16).unwrap() as u64;
                if mantissa >> 60 == 0 {
                    mantissa = mantissa << 4 | digit;
                    scale -= 4 * after_point as i64;
                } else {
                    // only whether something follows matters for rounding
                    mantissa |= (digit != 0) as u64;
                    scale += 4 * !after_point as i64;
                }
            }
            _ => break,
        }
        i += 1;
    }
    let (power, end) = exponent(s, i, b'p');
    if mantissa == 0 {
        return (0., end);
    }
    let shift = mantissa.leading_zeros();
    mantissa <<= shift;
    // the value is mantissa * 2^scale, between 2^(scale + 63) and 2^(scale + 64)
    scale += power - shift as i64;
    let bits = if scale + 63 >= -1022 { 53 } else { 53 - (-1022 - (scale + 63)) };
    if bits < 0 {
        return (0., end);
    }
    if scale + 63 > 1023 {
        return (f64::INFINITY, end);
    }
    let drop = 64 - bits as u32;
    let (kept, half, rest) = if drop == 64 {
        (0, mantissa >> 63, mantissa << 1)
    } else {
        (mantissa >> drop, mantissa >> (drop - 1) & 1, mantissa & ((1 << (drop - 1)) - 1))
    };
    let kept = kept + (half == 1 && (rest != 0 || kept & 1 == 1)) as u64;
    // exact: `kept` has at most 53 bits that matter, and both steps are powers of two
    let power = (scale + drop as i64) as i32;
    let step = power / 2;
    (kept as f64 * 2f64.powi(step) * 2f64.powi(power - step), end)
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::{format_double, strtod};
    use std::ffi::CString;

    struct Random(u64);
    impl Random {
        fn bits(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0.wrapping_mul(0x2545F4914F6CDD1D)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.bits() >> 32) as usize % n
        }
    }

    fn check_format(format: &str, value: f64) {
        let c = CString::new(format).unwrap();
        let mut buf = [0u8; 1000];
        let n = unsafe { libc::snprintf(buf.as_mut_ptr().cast(), buf.len(), c.as_ptr(), value) };
        let ours = format_double(format.as_bytes(), value);
        let (ours, theirs) = (String::from_utf8_lossy(&ours), String::from_utf8_lossy(&buf[..n as usize]));
        // Apple's library forgets to remove zeros at the end when a whole number is halfway between two
        // results: "%.7g" of 1.0000005e13 is 1.000000e+13 there, and 1e+13 by the standard
        if ours != theirs && format.contains('g') && !format.contains('#') && value.fract() == 0. && value.abs() < 1e15 {
            let (digits, rest) = theirs.split_once('e').expect(format);
            let digits = digits.trim_start_matches(['a', ' ', '+', '-', '0']).trim_end_matches('0').trim_end_matches('.');
            assert!(ours.contains(&format!("{digits}e{}", rest.trim_end_matches("%b").trim_end())), "{format} {value:e} {ours} {theirs}");
            return;
        }
        assert_eq!(ours, theirs, "{format} {value:e}");
    }

    #[test]
    fn formats_as_c() {
        let mut r = Random(1);
        let used = ["%g", "%#8.3g ", "%2.0le", "%3.0le", "%4.3lf", "%3.2lf", "%2.1lf", "%2.0lf", "%5.3le", "%.2e", "%.3f", "%.2f", "%e", "%f", "%.3g", "%1.1f", "%.6g", "%.3e"];
        for round in 0..400_000 {
            let value = match round % 6 {
                0 => f64::from_bits(r.bits()),
                1 => r.below(2_000_000) as f64 / 1000. - 1000.,
                2 => (r.below(1 << 20) as f64 - 500_000.) / [2., 4., 8., 16., 32., 1024.][r.below(6)],
                3 => 10f64.powi(r.below(40) as i32 - 20) * [1., 0.99999, 0.9999995, 1.0000005, 9.5][r.below(5)],
                4 => [0., -0., f64::INFINITY, -f64::INFINITY, f64::NAN, f64::MIN_POSITIVE, 5e-324, f64::MAX, 0.5, 1.5, 2.5][r.below(11)],
                _ => (r.bits() >> 11) as f64 / (1u64 << 53) as f64,
            };
            check_format(used[r.below(used.len())], value);
            let mut format = "a%".to_string();
            for flag in ['-', '+', ' ', '#', '0'] {
                if r.below(4) == 0 { format.push(flag) }
            }
            if r.below(2) == 0 { format += &(1 + r.below(20)).to_string() }
            if r.below(2) == 0 { format += &format!(".{}", r.below(20)) }
            format += ["e", "f", "g", "lf"][r.below(4)];
            format += "%%b";
            check_format(&format, value);
        }
    }

    #[test]
    fn integers_as_c() {
        let mut r = Random(3);
        for _ in 0..300_000 {
            let mut s = Vec::new();
            for _ in 0..r.below(4) {
                let pieces: [&[u8]; 14] = [b" ", b"\t", b"-", b"+", b"0", b"7", b"42", b"x", b".", b"2147483648", b"9223372036854775807", b"9223372036854775808", b"\x0b", b"99999999999999999999999"];
                s.extend_from_slice(pieces[r.below(pieces.len())]);
            }
            let c = CString::new(s.clone()).unwrap();
            let (mut long, mut int, mut n) = (0i64, 0i32, None);
            unsafe {
                if libc::sscanf(c.as_ptr(), c"%ld".as_ptr(), &raw mut long) == 1 { n = Some(long) }
                assert_eq!(super::sscanf_int(&s), n, "{:?}", String::from_utf8_lossy(&s));
                assert_eq!(libc::sscanf(c.as_ptr(), c"%d".as_ptr(), &raw mut int) == 1, n.is_some());
                assert_eq!(super::sscanf_int(&s).unwrap_or(0) as i32, int, "{:?}", String::from_utf8_lossy(&s));
                assert_eq!(super::atoi(&s), libc::atoi(c.as_ptr()), "{:?}", String::from_utf8_lossy(&s));
            }
        }
    }

    #[test]
    fn reads_as_c() {
        let mut r = Random(2);
        let pieces: [&[u8]; 34] = [
            b"0", b"1", b"5", b"9", b"12", b"000", b".", b".", b"e", b"E", b"e+", b"e-", b"-", b"+", b" ", b"\t", b"x", b"0x", b"0X1", b"p", b"p-", b"a", b"F", b"inf",
            b"INFINITY", b"nan", b"nan(", b")", b"308", b"324", b"49", b"1022", b"8000000000000", b"123456789012345678",
        ];
        for round in 0..1_500_000 {
            let mut s = Vec::new();
            match round % 4 {
                0 => s = format!("{:e}", f64::from_bits(r.bits())).into_bytes(),
                1 => {
                    s.extend_from_slice(b"0x");
                    for _ in 0..1 + r.below(24) { s.push(b"0123456789abcdefABCDEF...."[r.below(26)]) }
                    s.extend_from_slice(format!("p{}", r.below(2400) as i32 - 1200).as_bytes());
                }
                _ => for _ in 0..r.below(9) { s.extend_from_slice(pieces[r.below(pieces.len())]) },
            }
            let c = CString::new(s.clone()).unwrap();
            let mut end = std::ptr::null_mut();
            let x = unsafe { libc::strtod(c.as_ptr(), &mut end) };
            let n = unsafe { end.offset_from(c.as_ptr()) } as usize;
            let (y, m) = strtod(&s);
            assert!(n == m && (x.to_bits() == y.to_bits() || x.is_nan() && y.is_nan()), "{:?}: {x:e} {n}, ours {y:e} {m}", String::from_utf8_lossy(&s));
        }
    }
}
