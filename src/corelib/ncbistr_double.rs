//! corelib/ncbistr: conversion between numbers and text.
//!
//! The original computes in `long double`. That is `f64` on Apple arm64, which this follows, but
//! 80 bits wide on x86, where the last of 15 digits can come out differently.
use super::ncbiexpt::CException;
use super::ncbistr::{CStringException, CTempString, NStr};
use super::ncbistr_num::s2n_convert_error;
use super::string;
use crate::NCBI_THROW2;

fn s_ncbi_append_int2str(buffer: &mut string, value: u32, digits: usize, zeros: bool) {
    let s = value.to_string();
    if zeros {
        buffer.extend(std::iter::repeat_n(b'0', digits.saturating_sub(s.len())));
        // With zeros, only the last `digits` digits are written.
        buffer.extend_from_slice(&s.as_bytes()[s.len().saturating_sub(digits)..]);
    } else {
        buffer.extend_from_slice(s.as_bytes());
    }
}

/// (lower limit, factor, exponent) of the original's chains of comparisons.
const POSITIVE_16: [(f64, f64, u32); 15] = [
    (1e240, 1e-240, 240), (1e224, 1e-224, 224), (1e208, 1e-208, 208), (1e192, 1e-192, 192), (1e176, 1e-176, 176),
    (1e160, 1e-160, 160), (1e144, 1e-144, 144), (1e128, 1e-128, 128), (1e112, 1e-112, 112), (1e96, 1e-96, 96),
    (1e80, 1e-80, 80), (1e64, 1e-64, 64), (1e48, 1e-48, 48), (1e32, 1e-32, 32), (1e16, 1e-16, 16),
];
/// (upper limit, multiplier, exponent)
const POSITIVE_1: [(f64, f64, i32); 17] = [
    (1., 1e9, -1), (10., 1e8, 0), (1e2, 1e7, 1), (1e3, 1e6, 2), (1e4, 1e5, 3), (1e5, 1e4, 4), (1e6, 1e3, 5), (1e7, 1e2, 6),
    (1e8, 10., 7), (1e9, 1., 8), (1e10, 0.1, 9), (1e11, 1e-2, 10), (1e12, 1e-3, 11), (1e13, 1e-4, 12), (1e14, 1e-5, 13),
    (1e15, 1e-6, 14), (1e16, 1e-7, 15),
];
const NEGATIVE_1: [(f64, f64, u32); 16] = [
    (1e-15, 1e24, 16), (1e-14, 1e23, 15), (1e-13, 1e22, 14), (1e-12, 1e21, 13), (1e-11, 1e20, 12), (1e-10, 1e19, 11),
    (1e-9, 1e18, 10), (1e-8, 1e17, 9), (1e-7, 1e16, 8), (1e-6, 1e15, 7), (1e-5, 1e14, 6), (1e-4, 1e13, 5), (1e-3, 1e12, 4),
    (1e-2, 1e11, 3), (1e-1, 1e10, 2), (1., 1e9, 1),
];

const POW_16: [f64; 16] =
    [1e0, 1e16, 1e32, 1e48, 1e64, 1e80, 1e96, 1e112, 1e128, 1e144, 1e160, 1e176, 1e192, 1e208, 1e224, 1e240];
const POW_1: [f64; 16] = [1., 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15];
const NEG_POW_16: [f64; 16] = [
    1e-0, 1e-16, 1e-32, 1e-48, 1e-64, 1e-80, 1e-96, 1e-112, 1e-128, 1e-144, 1e-160, 1e-176, 1e-192, 1e-208, 1e-224, 1e-240,
];
const NEG_POW_1: [f64; 16] =
    [1e-0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14, 1e-15];

impl NStr {
    pub const fDecimalPosix: i32 = 1 << 23;
    pub const fDecimalPosixOrLocal: i32 = 1 << 24;
    pub const fDecimalPosixFinite: i32 = 1 << 25;

    /// `DoubleToString(value)` with the default precision and flags: `%g`
    pub fn double_to_string(value: f64) -> string {
        let mut buffer = [0u8; 64];
        let n = unsafe { libc::snprintf(buffer.as_mut_ptr().cast(), buffer.len(), c"%g".as_ptr(), value) };
        buffer[..n.max(0) as usize].to_vec()
    }

    /// `StringToDouble()`, for the flags 0, fDecimalPosix and fDecimalPosixOrLocal. The locale is always "C" here.
    pub fn string_to_double(str: CTempString, flags: i32) -> Result<f64, CException> {
        debug_assert!(flags & !(Self::fDecimalPosix | Self::fDecimalPosixOrLocal) == 0);
        if flags & Self::fDecimalPosix != 0 && flags & Self::fDecimalPosixOrLocal != 0 {
            NCBI_THROW2!(CStringException, eBadArgs, "NStr::StringToDouble(): mutually exclusive flags specified", 0);
        }
        let mut buf = str.to_vec();
        buf.push(0);
        let c = buf[0];
        let is_decimal_point = c == b'.' || (c == b',' && flags & Self::fDecimalPosixOrLocal != 0);
        if !c.is_ascii_digit() && !is_decimal_point && c != b'-' && c != b'+' {
            return s2n_convert_error(str, "double", "", 0);
        }
        // conversion
        let (mut n, mut endptr);
        if flags & Self::fDecimalPosix != 0 {
            (n, endptr) = Self::string_to_double_posix(str, flags);
        } else {
            let begptr = buf.as_ptr().cast::<libc::c_char>();
            let mut end = std::ptr::null_mut();
            unsafe {
                n = libc::strtod(begptr, &mut end);
                endptr = end.offset_from(begptr) as usize;
            }
        }
        if flags & Self::fDecimalPosixOrLocal != 0 {
            let (n2, endptr2) = Self::string_to_double_posix(str, flags);
            if endptr2 > endptr {
                n = n2;
                endptr = endptr2;
            }
        }
        if endptr == 0 || buf[endptr] != 0 {
            return s2n_convert_error(str, "double", "", endptr);
        }
        Ok(n)
    }

    /// Returns (digits, dec, sign): at most 15 significant digits, without trailing zeros.
    pub fn double_to_string_ecvt(mut val: f64, mut precision: usize) -> (string, i32, i32) {
        if precision == 0 {
            return (string::new(), 0, 0);
        }
        precision = precision.min(15);
        if val == 0. {
            return if val.is_sign_negative() { (b"-0".to_vec(), 0, -1) } else { (b"0".to_vec(), 0, 0) };
        }
        let sign = if val < 0. { -1 } else { 1 };
        if sign < 0 {
            val = -val;
        }
        let high_precision = precision > 9;

        // calculate exponent
        let mut exp = 0u32;
        let mut exp_positive = val >= 1.;
        let mut second = 0u32;
        let mult;
        let mut value = val;

        if exp_positive {
            while value >= 1e256 {
                value *= 1e-256;
                exp += 256;
            }
            if let Some(x) = POSITIVE_16.iter().find(|x| value >= x.0) {
                value *= x.1;
                exp += x.2;
            }
            if let Some(x) = POSITIVE_1.iter().find(|x| value < x.0) {
                mult = x.1;
                exp = exp.wrapping_add(x.2 as u32);
            } else {
                mult = 1e-8;
                exp += 16;
            }
        } else {
            while value <= 1e-256 {
                value *= 1e256;
                exp += 256;
            }
            // The mirrored limits are written 1e-240 and so on: the factors of the other table.
            if let Some(x) = POSITIVE_16.iter().find(|x| value <= x.1) {
                value *= x.0;
                exp += x.2;
            }
            if let Some(x) = NEGATIVE_1.iter().find(|x| value < x.0) {
                mult = x.1;
                exp += x.2;
            } else {
                mult = 1e8;
            }
        }

        // get all digits
        let mut t1 = value * mult;
        let first;
        if t1 >= 1e9 {
            first = 999999999;
        } else if t1 < 1e8 {
            first = 100000000;
            t1 = first as f64;
        } else {
            first = t1 as u32;
        }
        if high_precision {
            let t2 = (t1 - first as f64) * 1e8;
            second = if t2 >= 1e8 { 99999999 } else { t2 as u32 };
        }

        // convert them into string
        let mut digits = string::with_capacity(20);
        s_ncbi_append_int2str(&mut digits, first, 9, false);
        if high_precision {
            s_ncbi_append_int2str(&mut digits, second, 8, true);
        }
        let digits_got = digits.len();
        let digits_expected = if high_precision { 17 } else { 9 };
        let mut digits_len = digits_got;

        // get significant digits according to requested precision
        let mut pos = precision;
        if digits_len > precision {
            digits_len = precision;

            // this is questionable, but in fact,
            // improves the result (on average)
            if high_precision {
                if digits[pos] == b'4' {
                    let mut pt = pos - 1;
                    while pt != 0 && {
                        pt -= 1;
                        digits[pt] == b'9'
                    } {}
                    if pt != 0 && (pos - pt) > precision / 2 {
                        digits[pos] = b'5';
                    }
                } else if digits[pos] == b'5' {
                    let mut pt = pos;
                    while pt != 0 && {
                        pt -= 1;
                        digits[pt] == b'0'
                    } {}
                    if pt != 0 && (pos - pt) > precision / 2 {
                        digits[pos] = b'4';
                    }
                }
            }

            if digits[pos] >= b'5' {
                loop {
                    pos -= 1;
                    if digits[pos] < b'9' {
                        digits[pos] += 1;
                        pos += 1;
                        break;
                    }
                    digits[pos] = b'0';
                    if pos == 0 {
                        break;
                    }
                }
                if pos == 0 {
                    if digits_expected <= digits_got {
                        if exp_positive {
                            exp += 1;
                        } else {
                            // exp cannot be 0, by design
                            exp -= 1;
                            exp_positive = exp == 0;
                        }
                    }
                    digits[0] = b'1';
                    digits_len = 1;
                }
            }
        }

        // truncate trailing zeros
        while digits_len > 0 && digits[digits_len - 1] == b'0' {
            digits_len -= 1;
        }
        digits.truncate(digits_len);

        (digits, if exp_positive { exp as i32 } else { (exp as i32).wrapping_neg() }, sign)
    }

    /// Like printf's `%.*g`.
    pub fn double_to_string_posix(val: f64, precision: u32) -> string {
        let (digits, dec, sign) = Self::double_to_string_ecvt(val, precision as usize);
        if digits.is_empty() || val == 0. || (digits.len() == 1 && dec == 0 && sign >= 0) {
            return digits;
        }
        let exp_positive = dec >= 0;
        let exp = dec.unsigned_abs();

        // assemble the result
        let mut buffer = string::new();
        if sign < 0 {
            buffer.push(b'-');
        }
        // The 'e' format is used when the exponent of the value is less than -4
        //  or greater than or equal to the precision argument
        if (exp_positive && exp >= precision) || (!exp_positive && exp > 4) {
            buffer.push(digits[0]);
            if digits.len() > 1 {
                buffer.push(b'.');
                buffer.extend_from_slice(&digits[1..]);
            }
            buffer.push(b'e');
            buffer.push(if exp_positive { b'+' } else { b'-' });
            // assuming exp < 1000
            s_ncbi_append_int2str(&mut buffer, exp, if exp < 100 { 2 } else { 3 }, exp < 10);
        } else if exp_positive {
            let exp = exp as usize;
            buffer.push(digits[0]);
            let rest = &digits[1..];
            if rest.len() > exp {
                buffer.extend_from_slice(&rest[..exp]);
                buffer.push(b'.');
                buffer.extend_from_slice(&rest[exp..]);
            } else {
                buffer.extend_from_slice(rest);
                buffer.extend(std::iter::repeat_n(b'0', exp - rest.len()));
            }
        } else {
            buffer.extend_from_slice(b"0.");
            buffer.extend(std::iter::repeat_n(b'0', exp as usize - 1));
            buffer.extend_from_slice(&digits);
        }
        buffer
    }

    /// Returns the number and how many characters it took; 0 characters if there is none.
    pub fn string_to_double_posix(s: &[u8], flags: i32) -> (f64, usize) {
        // As in the original, the text ends at the first NUL.
        let at = |i: usize| s.get(i).copied().unwrap_or(0);
        let finite = flags & Self::fDecimalPosixFinite != 0;

        // skip leading whitespace
        let mut ptr = 0;
        while matches!(at(ptr), b' ' | 9..=13) {
            ptr += 1;
        }
        let mut c = at(ptr);
        ptr += 1;

        let mut sign = 0;
        if c == b'-' || c == b'+' {
            sign = if c == b'-' { -1 } else { 1 };
            c = at(ptr);
            ptr += 1;
        }

        if c == 0 {
            return (0., 0);
        }

        // short-cut - single digit
        if at(ptr) == 0 && c.is_ascii_digit() {
            let result = (c - b'0') as f64;
            return (if sign < 0 { -result } else { result }, ptr);
        }

        let (mut dot, mut expn, mut anydigits) = (false, false, false);
        let (mut digits, mut dot_position) = (0i32, 0i32);
        let (mut first, mut second, mut first_mul) = (0u32, 0u32, 1u32);
        let (mut second_mul, mut third) = (1f64, 0f64);

        // up to exponent
        loop {
            if c.is_ascii_digit() {
                // digits: accumulate
                let d = (c - b'0') as u32;
                anydigits = true;
                digits += 1;
                if first == 0 {
                    first = d;
                    if first == 0 {
                        // omit leading zeros
                        digits -= 1;
                        if dot {
                            dot_position -= 1;
                        }
                    }
                } else if digits <= 9 {
                    // first 9 digits come to 'first'
                    first = first * 10 + d;
                } else if digits <= 18 {
                    // next 9 digits come to 'second'
                    first_mul *= 10;
                    second = second * 10 + d;
                } else {
                    // other digits come to 'third'
                    second_mul *= 10.;
                    third = third * 10. + d as f64;
                }
            } else if c == b'.' {
                // if second dot, stop
                if dot {
                    ptr -= 1;
                    break;
                }
                dot_position = digits;
                dot = true;
            } else if c == b'e' || c == b'E' {
                // if exponent, stop
                if !anydigits {
                    ptr -= 1;
                    break;
                }
                expn = true;
                break;
            } else {
                ptr -= 1;
                if !anydigits {
                    let is = |p: usize, w: &[u8]| s.get(p..p + w.len()).is_some_and(|x| x.eq_ignore_ascii_case(w));
                    if !dot && is(ptr, b"nan") {
                        return (f64::NAN, ptr + 3);
                    }
                    if is(ptr, b"inf") {
                        ptr += 3;
                        if is(ptr, b"inity") {
                            ptr += 5;
                        }
                        return (if sign < 0 { f64::NEG_INFINITY } else { f64::INFINITY }, ptr);
                    }
                }
                break;
            }
            c = at(ptr);
            ptr += 1;
        }
        // if no digits, stop now - error
        if !anydigits {
            return (0., 0);
        }
        let mut exponent = if dot { dot_position - digits } else { 0 };

        // read exponent
        if expn && at(ptr) != 0 {
            let mut expvalue = 0i32;
            let (mut expsign, mut expnegate) = (false, false);
            let mut expdigits = 0;
            loop {
                c = at(ptr);
                // sign: should be no digits at this point
                if c == b'-' || c == b'+' {
                    // if there was sign or digits, stop
                    if expsign || expdigits != 0 {
                        break;
                    }
                    expsign = true;
                    expnegate = c == b'-';
                } else if c.is_ascii_digit() {
                    // digits: accumulate
                    expdigits += 1;
                    let newexpvalue = expvalue.wrapping_mul(10).wrapping_add((c - b'0') as i32);
                    if newexpvalue > expvalue {
                        expvalue = newexpvalue;
                    }
                } else {
                    break;
                }
                ptr += 1;
            }
            // if no digits, rollback
            if expdigits == 0 {
                // rollback sign
                if expsign {
                    ptr -= 1;
                }
                // rollback exponent
                ptr -= 1;
            } else {
                exponent = if expnegate { exponent.wrapping_sub(expvalue) } else { exponent.wrapping_add(expvalue) };
            }
        }
        let mut ret = if first_mul > 1 { (first as f64 * first_mul as f64 + second as f64) * second_mul + third } else { first as f64 };
        // calculate exponent
        if first != 0 && exponent != 0 {
            // multiply by power of 10 only non-zero mantissa
            if exponent > 2 * f64::MAX_10_EXP {
                ret = if finite { f64::MAX } else { f64::INFINITY };
            } else if exponent < 2 * f64::MIN_10_EXP {
                ret = if finite { f64::MIN_POSITIVE } else { 0. };
            } else if exponent > 0 {
                ret *= POW_1[(exponent & 15) as usize];
                exponent >>= 4;
                if exponent != 0 {
                    ret *= POW_16[(exponent & 15) as usize];
                    for _ in 0..exponent >> 4 {
                        ret *= 1e256;
                    }
                }
                if !ret.is_finite() && finite {
                    ret = f64::MAX;
                }
            } else {
                exponent = -exponent;
                ret *= NEG_POW_1[(exponent & 15) as usize];
                exponent >>= 4;
                if exponent != 0 {
                    ret *= NEG_POW_16[(exponent & 15) as usize];
                    for _ in 0..exponent >> 4 {
                        ret *= 1e-256;
                    }
                }
                if ret < f64::MIN_POSITIVE && finite {
                    ret = f64::MIN_POSITIVE;
                }
            }
        }
        (if sign < 0 { -ret } else { ret }, ptr)
    }
}
