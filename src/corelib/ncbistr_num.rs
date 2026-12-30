//! corelib/ncbistr: comparison, masks and integers.
//!
//! A number parser returns a `Result`; its error stands both for the exception and, with
//! `fConvErr_NoThrow`, for `errno`.
use super::ncbiexpt::CException;
use super::ncbistr::{CStringException, CTempString, NStr};
use super::string;
use crate::{NCBI_THROW2, STR};

/// `isspace()` in the C locale.
pub fn isspace(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

#[derive(Clone, Copy, PartialEq)]
enum ESkipMode {
    /// all symbols
    eSkipAll,
    /// all symbols, except digit/+/-/.
    eSkipAllAllowed,
    /// whitespace characters only
    eSkipSpacesOnly,
}
use ESkipMode::*;

#[derive(Clone, Copy, PartialEq)]
enum EMatchesMaskResult {
    eMatch,
    eNoMatch,
    eMismatch,
}
use EMatchesMaskResult::*;

/// `CTempString::operator[]`: NUL past the end.
fn at(s: CTempString, i: usize) -> u8 {
    s.get(i).copied().unwrap_or(0)
}

fn s_is_good_char_for_radix(ch: u8, base: i32) -> Option<i32> {
    let delta = match ch {
        b'0'..=b'9' => (ch - b'0') as i32,
        b'a'..=b'z' if base > 10 => (ch - b'a') as i32 + 10,
        b'A'..=b'Z' if base > 10 => (ch - b'A') as i32 + 10,
        _ => return None,
    };
    (delta < base).then_some(delta)
}

fn s_skip_allowed_symbols(str: CTempString, pos: &mut usize, skip_mode: ESkipMode) {
    if skip_mode == eSkipAll {
        *pos = str.len();
        return;
    }
    while *pos < str.len() {
        let ch = str[*pos];
        if ch.is_ascii_digit() || ch == b'+' || ch == b'-' || ch == b'.' {
            break;
        }
        if skip_mode == eSkipSpacesOnly && !isspace(ch) {
            break;
        }
        *pos += 1;
    }
}

fn s_check_radix(str: CTempString, pos: &mut usize, base: &mut i32) -> bool {
    if *base == 10 || *base == 8 {
        // shortcut for most frequent case
        return true;
    }
    // Check base
    if *base < 0 || *base == 1 || *base > 36 {
        return false;
    }
    // Try to determine base using first chars of the string
    let (ch, next) = (at(str, *pos), at(str, *pos + 1));
    if *base == 0 {
        *base = if ch != b'0' {
            10
        } else if next == b'x' || next == b'X' {
            16
        } else {
            8
        };
    }
    // Remove leading '0x' for hex numbers
    if *base == 16 && ch == b'0' && (next == b'x' || next == b'X') {
        *pos += 2;
    }
    true
}

/// `S2N_CONVERT_ERROR`
pub(super) fn s2n_convert_error<T>(str: CTempString, to_type: &str, msg: &str, pos: usize) -> Result<T, CException> {
    let mut s = STR!("Cannot convert string '", NStr::printable_string(str, 0), "' to ", to_type);
    if !msg.is_empty() {
        s.extend_from_slice(STR!(", ", msg).as_slice());
    }
    NCBI_THROW2!(CStringException, eConvert, s, pos)
}

fn s_matches_mask(str: CTempString, mask: CTempString, ignore_case: bool) -> EMatchesMaskResult {
    let (mut str_pos, mut mask_pos) = (0usize, 0usize);

    loop {
        let mut m = at(mask, mask_pos);
        if m == 0 {
            break;
        }
        let mut s = at(str, str_pos);

        if s == 0 && m != b'*' {
            return eMismatch;
        }
        // Analyze mask symbol
        match m {
            b'?' => {}
            b'*' => {
                // Collapse multiple stars
                while {
                    m = at(mask, mask_pos);
                    m == b'*'
                } {
                    mask_pos += 1;
                }
                if m == 0 {
                    // only stars left in the mask
                    return eMatch;
                }
                // General case, use recursion
                while s != 0 {
                    let res = s_matches_mask(&str[str_pos.min(str.len())..], &mask[mask_pos..], ignore_case);
                    if res != eNoMatch {
                        // match or mismatch
                        return res;
                    }
                    // continue search
                    s = at(str, str_pos);
                    str_pos += 1;
                }
                return eMismatch;
            }
            b'[' => {
                mask_pos += 1;
                m = at(mask, mask_pos);
                if m == 0 {
                    return eMismatch; // mismatch, pattern error
                }
                let complement = m == b'!';
                if complement {
                    mask_pos += 1;
                }
                if ignore_case {
                    s = s.to_ascii_lowercase();
                }
                loop {
                    // range for [a-b]
                    let mut a = at(mask, mask_pos);
                    mask_pos += 1;
                    if a == 0 {
                        return eMismatch; // mismatch, pattern error
                    }
                    let mut b;
                    if at(mask, mask_pos) == b'-' && at(mask, mask_pos + 1) != b']' {
                        mask_pos += 1;
                        b = at(mask, mask_pos);
                        mask_pos += 1;
                        if b == 0 {
                            return eMismatch; // mismatch, pattern error
                        }
                    } else {
                        b = a;
                    }
                    if s != 0 {
                        if ignore_case {
                            a = a.to_ascii_lowercase();
                            b = b.to_ascii_lowercase();
                        }
                        // char is signed in the original
                        if (a as i8) <= s as i8 && s as i8 <= b as i8 {
                            s = 0; // mark as found
                        }
                    }
                    if at(mask, mask_pos) == b']' {
                        break;
                    }
                }
                if complement == (s == 0) {
                    return eNoMatch; // mismatch
                }
            }
            _ => {
                if m == b'\\' {
                    mask_pos += 1;
                    m = at(mask, mask_pos);
                    if m == 0 {
                        return eMismatch; // mismatch, pattern error
                    }
                }
                // Compare non pattern character in mask and name
                if s != m && !(ignore_case && s.eq_ignore_ascii_case(&m)) {
                    return eNoMatch;
                }
            }
        }
        str_pos += 1;
        mask_pos += 1;
    }
    // Matches if we reach the end of the string and mask at the same time only
    if at(str, str_pos) != 0 {
        return eNoMatch;
    }
    eMatch
}

impl NStr {
    pub const fMandatorySign: i32 = 1 << 17;
    pub const fAllowCommas: i32 = 1 << 18;
    pub const fAllowLeadingSpaces: i32 = 1 << 19;
    pub const fAllowLeadingSymbols: i32 = (1 << 20) | Self::fAllowLeadingSpaces;
    pub const fAllowTrailingSpaces: i32 = 1 << 21;
    pub const fAllowTrailingSymbols: i32 = (1 << 22) | Self::fAllowTrailingSpaces;
    /// "KB", "MB", ... are powers of 1024
    pub const fDS_ForceBinary: i32 = 1 << 26;
    pub const fDS_ProhibitFractions: i32 = 1 << 27;
    pub const fDS_ProhibitSpaceBeforeSuffix: i32 = 1 << 28;

    pub const fNewLine_Passthru: i32 = 1;
    pub const fNonAscii_Quote: i32 = 2;
    pub const fPrintable_Full: i32 = 64;

    pub fn compare_case(s1: CTempString, s2: CTempString) -> i32 {
        s1.cmp(s2) as i32
    }

    pub fn compare_nocase(s1: CTempString, s2: CTempString) -> i32 {
        for (p1, p2) in s1.iter().zip(s2) {
            let d = p1.to_ascii_lowercase() as i32 - p2.to_ascii_lowercase() as i32;
            if d != 0 {
                return d;
            }
        }
        s1.len().cmp(&s2.len()) as i32
    }

    pub fn equal_nocase(s1: CTempString, s2: CTempString) -> bool {
        s1.eq_ignore_ascii_case(s2)
    }

    /// `Sanitize(str)` with the default flags: other than printable characters become spaces, of which none are at the start or
    /// end, nor two together.
    pub fn sanitize(str: CTempString) -> string {
        let mut out = string::new();
        for &c in str {
            if (0x21..0x7f).contains(&c) {
                out.push(c);
            } else if out.last().is_some_and(|&last| last != b' ') {
                out.push(b' ');
            }
        }
        if out.last() == Some(&b' ') {
            out.pop();
        }
        out
    }

    /// `TruncateSpaces_Unsafe(str, eTrunc_Both)`
    pub fn truncate_spaces(str: CTempString) -> CTempString {
        let Some(beg) = str.iter().position(|&c| !isspace(c)) else { return b"" };
        let end = str.iter().rposition(|&c| !isspace(c)).unwrap();
        &str[beg..=end]
    }

    pub fn is_blank(str: CTempString) -> bool {
        str.iter().all(|&c| isspace(c))
    }

    pub fn matches_mask(str: CTempString, mask: CTempString, ignore_case: bool) -> bool {
        s_matches_mask(str, mask, ignore_case) == eMatch
    }

    /// `int`, or -1 if the text isn't a number or is too large.
    pub fn string_to_non_negative_int(str: CTempString) -> i32 {
        // skip leading '+' if any
        let digits = if str.len() > 1 && str[0] == b'+' { &str[1..] } else { str };
        if digits.is_empty() {
            return -1;
        }
        let mut v = 0i32;
        for &c in digits {
            if !c.is_ascii_digit() {
                return -1;
            }
            match v.checked_mul(10).and_then(|v| v.checked_add((c - b'0') as i32)) {
                Some(nv) => v = nv,
                None => return -1,
            }
        }
        v
    }

    /// The loop that the integer parsers share: digits up to `max`, commas, trailing symbols.
    fn x_parse_integer(str: CTempString, flags: i32, mut base: i32, to_type: &str, signed: bool) -> Result<(u64, bool), CException> {
        // Current position in the string
        let mut pos = 0;

        // Skip allowed leading symbols
        if flags & Self::fAllowLeadingSymbols != 0 {
            let spaces = (flags & Self::fAllowLeadingSymbols) == Self::fAllowLeadingSpaces;
            s_skip_allowed_symbols(str, &mut pos, if spaces { eSkipSpacesOnly } else { eSkipAllAllowed });
        }
        // Determine sign
        let mut sign = false;
        match at(str, pos) {
            b'-' if signed => {
                sign = true;
                pos += 1;
            }
            b'+' => pos += 1,
            _ => {
                if flags & Self::fMandatorySign != 0 {
                    return s2n_convert_error(str, to_type, "", pos);
                }
            }
        }
        let pos0 = pos;
        // Check radix base
        let given = base;
        if !s_check_radix(str, &mut pos, &mut base) {
            return s2n_convert_error(str, to_type, &format!("bad numeric base '{given}'"), pos);
        }

        // Begin conversion
        let mut n = 0u64;
        let max = if signed { i64::MAX as u64 + sign as u64 } else { u64::MAX };

        // Number of symbols between two commas. '-1' means -- no comma yet.
        let mut comma = -1;
        let numpos = pos;

        while at(str, pos) != 0 {
            let ch = str[pos];
            // Check on possible commas
            if flags & Self::fAllowCommas != 0 {
                if ch == b',' {
                    if numpos == pos || (comma >= 0 && comma != 3) {
                        // Not first comma, sitting on incorrect place
                        break;
                    }
                    // Skip it
                    comma = 0;
                    pos += 1;
                    continue;
                } else if comma >= 0 {
                    // Count symbols between commas
                    comma += 1;
                }
            }
            // Sanity check
            let Some(delta) = s_is_good_char_for_radix(ch, base) else { break };
            // Overflow check
            match n.checked_mul(base as u64).and_then(|n| n.checked_add(delta as u64)).filter(|&n| n <= max) {
                Some(v) => n = v,
                None => return s2n_convert_error(str, to_type, "overflow", pos),
            }
            pos += 1;
        }

        // Last checks
        if pos == pos0 || (comma >= 0 && comma != 3) {
            return s2n_convert_error(str, to_type, "", pos);
        }
        // Skip allowed trailing symbols
        if flags & Self::fAllowTrailingSymbols != 0 {
            let spaces = (flags & Self::fAllowTrailingSymbols) == Self::fAllowTrailingSpaces;
            s_skip_allowed_symbols(str, &mut pos, if spaces { eSkipSpacesOnly } else { eSkipAll });
        }
        // The signed version stops at an embedded NUL.
        if if signed { at(str, pos) != 0 } else { pos < str.len() } {
            return s2n_convert_error(str, to_type, "", pos);
        }
        Ok((n, sign))
    }

    pub fn string_to_int8(str: CTempString, flags: i32, base: i32) -> Result<i64, CException> {
        let (n, sign) = Self::x_parse_integer(str, flags, base, "Int8", true)?;
        Ok(if sign { (n as i64).wrapping_neg() } else { n as i64 })
    }

    pub fn string_to_uint8(str: CTempString, flags: i32, base: i32) -> Result<u64, CException> {
        // The original's fast conversion for base 10 differs only in not naming an overflow.
        let fast = base == 10 && flags & (Self::fMandatorySign | Self::fAllowCommas | Self::fAllowLeadingSymbols | Self::fAllowTrailingSymbols) == 0;
        match Self::x_parse_integer(str, flags, base, "Uint8", false) {
            Err(e) if fast => s2n_convert_error(str, "Uint8", "", e.m_pos.unwrap_or(0) as usize),
            r => Ok(r?.0),
        }
    }

    pub fn string_to_int(str: CTempString, flags: i32, base: i32) -> Result<i32, CException> {
        i32::try_from(Self::string_to_int8(str, flags, base)?).or_else(|_| s2n_convert_error(str, "int", "overflow", 0))
    }

    pub fn string_to_uint(str: CTempString, flags: i32, base: i32) -> Result<u32, CException> {
        u32::try_from(Self::string_to_uint8(str, flags, base)?).or_else(|_| s2n_convert_error(str, "unsigned int", "overflow", 0))
    }

    /// `PrintableString()`: C escapes for characters that can't be printed.
    pub fn printable_string(str: CTempString, mode: i32) -> string {
        s_printable_string(str, mode, eLanguage_C)
    }

    /// Quote a string: `"` around it, and `\` before each `"` or `\` in it. An empty string stays empty.
    pub fn quote(str: &[u8]) -> string {
        let mut out = string::new();
        if str.is_empty() {
            return out;
        }
        out.push(b'"');
        for &c in str {
            if c == b'"' || c == b'\\' {
                out.push(b'\\');
            }
            out.push(c);
        }
        out.push(b'"');
        out
    }

    /// Encode a string for JavaScript.
    pub fn java_script_encode(str: CTempString) -> string {
        s_printable_string(str, 0, eLanguage_Javascript)
    }

    /// `IntToString`, `Int8ToString` and `UInt8ToString` with `fWithCommas`
    pub fn int_to_string_with_commas(value: i64) -> string {
        let digits = value.unsigned_abs().to_string();
        let mut out = string::new();
        if value < 0 {
            out.push(b'-');
        }
        for (i, c) in digits.bytes().enumerate() {
            if i > 0 && (digits.len() - i) % 3 == 0 {
                out.push(b',');
            }
            out.push(c);
        }
        out
    }

    /// `URLDecode(str)` with `eUrlDec_All`: '+' is a space
    pub fn url_decode(str: CTempString) -> string {
        let mut dst = string::new();
        let hex = |c: Option<&u8>| c.and_then(|&c| (c as char).to_digit(16));
        let mut p = 0;
        while p < str.len() {
            match (str[p], hex(str.get(p + 1)), hex(str.get(p + 2))) {
                (b'%', Some(n1), Some(n2)) => {
                    dst.push((n1 << 4 | n2) as u8);
                    p += 2;
                }
                (b'+', ..) => dst.push(b' '),
                (c, ..) => dst.push(c),
            }
            p += 1;
        }
        dst
    }

    /// URL-encode a string, with `eUrlEnc_SkipMarkChars`: everything but letters, digits and `!$'()*,-._`; a space is `+`.
    pub fn url_encode(str: CTempString) -> string {
        let mut dst = string::with_capacity(str.len());
        for &c in str {
            match c {
                b' ' => dst.push(b'+'),
                b'0'..=b'9' | b'A'..=b'Z' | b'a'..=b'z' => dst.push(c),
                _ if b"!$'()*,-._".contains(&c) => dst.push(c),
                _ => dst.extend_from_slice(format!("%{c:02X}").as_bytes()),
            }
        }
        dst
    }
}

#[derive(Clone, Copy, PartialEq)]
enum ELanguage {
    eLanguage_C,
    eLanguage_Javascript,
}
use ELanguage::*;

fn s_printable_string(str: CTempString, mode: i32, lang: ELanguage) -> string {
    let mut out = string::with_capacity(str.len());
    for (i, &ch) in str.iter().enumerate() {
        let mut octal = false;
        let c = match ch {
            7 if lang == eLanguage_C => b'a',
            8 => b'b',
            12 => b'f',
            b'\r' => b'r',
            b'\t' => b't',
            11 => b'v',
            b'\n' if mode & NStr::fNewLine_Passthru == 0 => b'n',
            b'\n' | b'\\' | b'\'' | b'"' => ch,
            b'&' if lang == eLanguage_Javascript => ch,
            b'?' if lang == eLanguage_C && ((i > 0 && str[i - 1] == b'?') || at(str, i + 1) == b'?') => ch,
            b' '..=b'~' => {
                out.push(ch);
                continue;
            }
            _ => {
                octal = true;
                ch
            }
        };
        out.push(b'\\');
        if c == b'\n' {
            out.extend_from_slice(b"n\\\n");
        } else if octal {
            let mut reduce = mode & NStr::fPrintable_Full == 0 && !matches!(at(str, i + 1), b'0'..=b'7');
            let v = c >> 6;
            if v != 0 || !reduce {
                out.push(b'0' + v);
                reduce = false;
            }
            let v = (c >> 3) & 7;
            if v != 0 || !reduce {
                out.push(b'0' + v);
            }
            out.push(b'0' + (c & 7));
        } else {
            out.push(c);
        }
    }
    out
}

impl NStr {
    /// Convert a number with a suffix like "KB" or "MiB" to a number of bytes: `StringToUInt8_DataSize(str, flags)`.
    pub fn string_to_uint8_data_size(str: CTempString, flags: i32) -> Result<u64, CException> {
        let allowed_flags = Self::fMandatorySign
            | Self::fAllowCommas
            | Self::fAllowLeadingSymbols
            | Self::fAllowTrailingSymbols
            | Self::fDS_ForceBinary
            | Self::fDS_ProhibitFractions
            | Self::fDS_ProhibitSpaceBeforeSuffix;

        if flags & allowed_flags != flags {
            NCBI_THROW2!(CStringException, eConvert, "Wrong set of flags", 0);
        }

        let error = |pos: usize| s2n_convert_error(str, "Uint8", "", pos);
        let isdigit = |pos: usize| pos < str.len() && str[pos].is_ascii_digit();
        let is_space = |c: u8| matches!(c, b' ' | b'\t'..=b'\r');
        let upper = |pos: usize| str[pos].to_ascii_uppercase();

        let mut str_ptr = 0;
        let str_end = str.len();
        if flags & Self::fAllowLeadingSymbols != 0 {
            let allow_all = flags & Self::fAllowLeadingSymbols != Self::fAllowLeadingSpaces;
            while str_ptr < str_end {
                let c = str[str_ptr];
                if c.is_ascii_digit() {
                    break;
                }
                if is_space(c) {
                    str_ptr += 1;
                    continue;
                }
                if (c == b'+' || c == b'-') && flags & Self::fMandatorySign != 0 && isdigit(str_ptr + 1) {
                    break;
                }
                if !allow_all {
                    break;
                }
                str_ptr += 1;
            }
        }

        if str_ptr < str_end && str[str_ptr] == b'+' {
            str_ptr += 1;
        } else if (str_ptr < str_end && str[str_ptr] == b'-') || flags & Self::fMandatorySign != 0 {
            return error(str_ptr);
        }

        let num_start = str_ptr;
        let mut have_dot = false;
        let allow_commas = flags & Self::fAllowCommas != 0;
        let allow_dot = flags & Self::fDS_ProhibitFractions == 0;
        let (mut digs_pre_dot, mut digs_post_dot) = (0, 0);

        while str_ptr < str_end {
            let c = str[str_ptr];
            if c.is_ascii_digit() {
                if have_dot {
                    digs_post_dot += 1;
                } else {
                    digs_pre_dot += 1;
                }
            } else if c == b'.' && allow_dot {
                if have_dot || str_ptr == num_start {
                    break;
                }
                if str[str_ptr - 1] == b',' {
                    str_ptr -= 1;
                    break;
                }
                have_dot = true;
            } else if c == b',' && allow_commas {
                if have_dot || str_ptr == num_start {
                    break;
                }
                if str[str_ptr - 1] == b',' {
                    str_ptr -= 1;
                    break;
                }
            } else {
                break;
            }
            str_ptr += 1;
        }
        if (have_dot && digs_post_dot == 0) || (str_ptr > num_start && str[str_ptr - 1] == b',') {
            str_ptr -= 1;
        }

        let num_end = str_ptr;
        if num_start == num_end {
            return error(str_ptr);
        }
        if str_ptr < str_end && str[str_ptr] == b' ' && flags & Self::fDS_ProhibitSpaceBeforeSuffix == 0 {
            str_ptr += 1;
        }
        let suff_c = if str_ptr < str_end { upper(str_ptr) } else { 0 };

        const s_Suffixes: &[u8] = b"KMGTPE";
        const s_BinCoefs: [&[u8]; 6] = [b"1024", b"1048576", b"1073741824", b"1099511627776", b"1125899906842624", b"1152921504606846976"];

        let mut binary_suff = flags & Self::fDS_ForceBinary != 0;
        let suff_idx = s_Suffixes.iter().position(|&s| s == suff_c);
        if suff_idx.is_some() {
            str_ptr += 1;
            if str_ptr + 1 < str_end && upper(str_ptr) == b'I' && upper(str_ptr + 1) == b'B' {
                str_ptr += 2;
                binary_suff = true;
            } else if str_ptr < str_end && upper(str_ptr) == b'B' {
                str_ptr += 1;
            }
        } else if suff_c == b'B' {
            str_ptr += 1;
        } else if str[str_ptr - 1] == b' ' {
            str_ptr -= 1;
        }

        if flags & Self::fAllowTrailingSymbols != 0 {
            let allow_all = flags & Self::fAllowTrailingSymbols != Self::fAllowTrailingSpaces;
            while str_ptr < str_end && (is_space(str[str_ptr]) || allow_all) {
                str_ptr += 1;
            }
        }
        if str_ptr != str_end {
            return error(str_ptr);
        }

        let orig_digs = digs_pre_dot + digs_post_dot;
        let orig_num: Vec<u8> = str[num_start..num_end].iter().filter(|&&c| c != b',' && c != b'.').map(|c| c - b'0').collect();
        let mut digs_to_conv = digs_pre_dot;
        // The digits; the first `digs_to_conv` of them are before the dot
        let num_to_conv: Vec<u8>;

        match suff_idx {
            Some(suff_idx) if binary_suff => {
                let coef = s_BinCoefs[suff_idx];
                let coef_size = coef.len();
                let mut mul_num = vec![0u8; orig_digs + coef_size];
                for (coef_i, coef_d) in coef.iter().enumerate() {
                    let coef_d = coef_d - b'0';
                    let mut carry = 0;
                    let mut res_idx = orig_digs + coef_i;
                    for orig_d in orig_num.iter().rev() {
                        let res_d = coef_d * orig_d + carry + mul_num[res_idx];
                        carry = res_d / 10;
                        mul_num[res_idx] = res_d % 10;
                        res_idx -= 1;
                    }
                    debug_assert!(carry <= 9);
                    while carry != 0 {
                        let res_d = mul_num[res_idx] + carry;
                        carry = res_d / 10;
                        mul_num[res_idx] = res_d % 10;
                        // it can only become -1 when there is no carry left
                        res_idx = res_idx.wrapping_sub(1);
                    }
                }
                digs_to_conv = orig_digs + coef_size - digs_post_dot;
                let mut start = 0;
                while digs_to_conv > 1 && mul_num[start] == 0 {
                    digs_to_conv -= 1;
                    start += 1;
                }
                num_to_conv = mul_num.split_off(start);
            }
            Some(suff_idx) => {
                let coef_size = (suff_idx + 1) * 3;
                let mut num = orig_num;
                if coef_size <= digs_post_dot {
                    digs_to_conv += coef_size;
                    digs_post_dot -= coef_size;
                } else {
                    digs_to_conv += digs_post_dot;
                    let coef_size = coef_size - digs_post_dot;
                    digs_post_dot = 0;
                    num.truncate(digs_to_conv);
                    digs_to_conv += coef_size;
                    num.resize(digs_to_conv, 0);
                }
                num_to_conv = num;
            }
            None => num_to_conv = orig_num,
        }

        const limdiv: u64 = u64::MAX / 10;
        const limoff: u64 = u64::MAX % 10;
        let mut n = 0u64;
        for (i, d) in num_to_conv[..digs_to_conv].iter().enumerate() {
            let d = *d as u64;
            if n >= limdiv && (n > limdiv || d > limoff) {
                return error(i);
            }
            n = n * 10 + d;
        }
        if digs_post_dot != 0 && num_to_conv[digs_to_conv] >= 5 {
            if n == u64::MAX {
                return error(digs_to_conv);
            }
            n += 1;
        }
        Ok(n)
    }
}
