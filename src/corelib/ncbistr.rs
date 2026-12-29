//! corelib/ncbistr: the string functions BLAST calls.
use super::ncbiexpt::CException;
use super::{NPOS, string};
use crate::{NCBI_THROW, NCBI_THROW2, STR};

pub use super::ncbistr_num::isspace;

/// `CTempString`: a view of someone else's characters.
pub type CTempString<'a> = &'a [u8];

pub struct CStringException;
impl CStringException {
    pub const eConvert: i32 = 0;
    pub const eBadArgs: i32 = 1;
    pub const eFormat: i32 = 2;
}

pub type TSplitFlags = i32;

pub struct NStr;

impl NStr {
    pub const fSplit_MergeDelimiters: TSplitFlags = 1 << 0;
    pub const fSplit_Truncate_Begin: TSplitFlags = 1 << 1;
    pub const fSplit_Truncate_End: TSplitFlags = 1 << 2;
    pub const fSplit_Truncate: TSplitFlags = Self::fSplit_Truncate_Begin | Self::fSplit_Truncate_End;
    pub const fSplit_ByPattern: TSplitFlags = 1 << 3;
    pub const fSplit_CanEscape: TSplitFlags = 1 << 4;
    pub const fSplit_CanSingleQuote: TSplitFlags = 1 << 5;
    pub const fSplit_CanDoubleQuote: TSplitFlags = 1 << 6;
    pub const fSplit_CanQuote: TSplitFlags = Self::fSplit_CanSingleQuote | Self::fSplit_CanDoubleQuote;
    pub const fSplit_Tokenize: TSplitFlags = Self::fSplit_MergeDelimiters | Self::fSplit_Truncate;

    /// Appends the parts of `str` to `arr`, as the original does.
    pub fn split(str: CTempString, delim: CTempString, arr: &mut Vec<string>, flags: TSplitFlags) -> Result<(), CException> {
        CStrTokenizeBase::new(str, delim, flags).r#do(arr, |parts| parts.concat())
    }

    /// `Split()` into views of `str`, which rules out the flags for quotes and escapes.
    pub fn split_views<'a>(str: CTempString<'a>, delim: CTempString<'a>, flags: TSplitFlags) -> Vec<CTempString<'a>> {
        assert!(flags & (Self::fSplit_CanEscape | Self::fSplit_CanQuote) == 0);
        let mut arr = Vec::new();
        CStrTokenizeBase::new(str, delim, flags).r#do(&mut arr, |parts| parts.first().copied().unwrap_or_default()).unwrap();
        arr
    }

    /// `SplitInTwo()` with the default flags. The last value tells whether `delim` was found.
    pub fn split_in_two<'a>(str: CTempString<'a>, delim: CTempString<'a>) -> (CTempString<'a>, CTempString<'a>, bool) {
        Self::split_in_two_flags(str, delim, 0)
    }

    /// `SplitInTwo()` with flags other than those for quotes and escapes
    pub fn split_in_two_flags<'a>(str: CTempString<'a>, delim: CTempString<'a>, flags: TSplitFlags) -> (CTempString<'a>, CTempString<'a>, bool) {
        assert!(flags & (Self::fSplit_CanEscape | Self::fSplit_CanQuote) == 0);
        let mut splitter = CStrTokenizeBase::new(str, delim, flags);
        let (mut str1, mut str2) = (Vec::new(), Vec::new());
        let (mut pos, mut delim_pos, mut dummy) = (0, NPOS, 0);
        splitter.advance(&mut str1, &mut pos, &mut delim_pos).unwrap();
        // don't need further splitting, just quote and escape parsing
        splitter.set_delim(b"");
        splitter.advance(&mut str2, &mut pos, &mut dummy).unwrap();
        (str1.first().copied().unwrap_or_default(), str2.first().copied().unwrap_or_default(), delim_pos != NPOS)
    }

    pub fn bool_to_string(value: bool) -> &'static str {
        if value { "true" } else { "false" }
    }

    pub fn string_to_bool(str: CTempString) -> Result<bool, CException> {
        match &str.to_ascii_lowercase()[..] {
            b"1" | b"true" | b"t" | b"yes" | b"y" | b"on" => Ok(true),
            b"0" | b"false" | b"f" | b"no" | b"n" | b"off" => Ok(false),
            _ => NCBI_THROW2!(CStringException, eConvert, "String cannot be converted to bool", 0),
        }
    }

    /// `EndsWith(str, end, eNocase)`
    pub fn ends_with_nocase(str: CTempString, end: CTempString) -> bool {
        str.len() >= end.len() && str[str.len() - end.len()..].eq_ignore_ascii_case(end)
    }

    /// Parse C-style escape sequences in the specified string, with `eEscSeqRange_Standard`.
    pub fn parse_escapes(str: CTempString) -> Result<string, CException> {
        let mut out = string::with_capacity(str.len()); // result string can only be smaller
        let mut pos = 0;
        while pos < str.len() {
            let Some(len) = str[pos..].iter().position(|&c| c == b'\\') else {
                out.extend_from_slice(&str[pos..]);
                break;
            };
            out.extend_from_slice(&str[pos..pos + len]);
            let pos2 = pos + len + 1;
            pos = pos2 + 1;
            match str.get(pos2) {
                None => NCBI_THROW2!(CStringException, eFormat, "Unterminated escape sequence", pos2),
                Some(b'a') => out.push(7),
                Some(b'b') => out.push(8),
                Some(b'f') => out.push(12),
                Some(b'n') => out.push(b'\n'),
                Some(b'r') => out.push(b'\r'),
                Some(b't') => out.push(b'\t'),
                Some(b'v') => out.push(11),
                Some(b'x') => {
                    let digits = str[pos..].iter().take_while(|c| c.is_ascii_hexdigit()).count();
                    if digits == 0 {
                        NCBI_THROW2!(CStringException, eFormat, "\\x followed by no hexadecimal digits", pos);
                    }
                    let digits = std::str::from_utf8(&str[pos..pos + digits]).unwrap();
                    match u32::from_str_radix(digits, 16) {
                        Ok(value) => out.push(value as u8),
                        Err(_) => NCBI_THROW2!(CStringException, eConvert, STR!("Cannot convert string '", digits, "' to unsigned int, overflow"), 0),
                    }
                    pos += digits.len();
                }
                Some(c @ b'0'..=b'7') => {
                    let mut value = c - b'0';
                    while pos < pos2 + 3 && pos < str.len() && (b'0'..=b'7').contains(&str[pos]) {
                        value = (value << 3) | (str[pos] - b'0');
                        pos += 1;
                    }
                    out.push(value);
                }
                Some(b'\n') => {} // quoted EOL means no EOL
                Some(&c) => out.push(c),
            }
        }
        Ok(out)
    }


    /// `Find(str, pattern) != NPOS`
    pub fn contains(str: CTempString, pattern: CTempString) -> bool {
        pattern.is_empty() || str.windows(pattern.len()).any(|w| w == pattern)
    }

    /// `Replace(src, search, replace)`: every occurrence
    /// `XmlEncode(str, eXmlEnc_Contents)`
    pub fn xml_encode(str: CTempString) -> string {
        let mut result = string::new();
        for &c in str {
            match c {
                b'&' => result.extend_from_slice(b"&amp;"),
                b'<' => result.extend_from_slice(b"&lt;"),
                b'>' => result.extend_from_slice(b"&gt;"),
                b'\'' => result.extend_from_slice(b"&apos;"),
                b'"' => result.extend_from_slice(b"&quot;"),
                0..0x20 => result.extend_from_slice(format!("&#x{c:x};").as_bytes()),
                _ => result.push(c),
            }
        }
        result
    }

    pub fn replace(src: CTempString, search: CTempString, replace: CTempString) -> string {
        let mut dst = string::new();
        let mut start = 0;
        while !search.is_empty()
            && let Some(pos) = src[start..].windows(search.len()).position(|w| w == search)
        {
            dst.extend_from_slice(&src[start..start + pos]);
            dst.extend_from_slice(replace);
            start += pos + search.len();
        }
        dst.extend_from_slice(&src[start..]);
        dst
    }

    pub fn join<T: AsRef<[u8]>>(arr: &[T], delim: CTempString) -> string {
        arr.iter().map(|s| s.as_ref()).collect::<Vec<_>>().join(delim)
    }
}

pub fn find_first_of(s: &[u8], set: &[u8], pos: usize) -> usize {
    if pos >= s.len() {
        return NPOS;
    }
    s[pos..].iter().position(|c| set.contains(c)).map_or(NPOS, |i| i + pos)
}

pub fn find_first_not_of(s: &[u8], set: &[u8], pos: usize) -> usize {
    if pos >= s.len() {
        return NPOS;
    }
    s[pos..].iter().position(|c| !set.contains(c)).map_or(NPOS, |i| i + pos)
}

/// `string::find(const string&, pos)`
pub fn find_str(s: &[u8], what: &[u8], pos: usize) -> usize {
    if pos > s.len() {
        return NPOS;
    }
    if what.is_empty() {
        return pos;
    }
    s[pos..].windows(what.len()).position(|w| w == what).map_or(NPOS, |i| i + pos)
}

/// `CTempString::find(c, pos)`
pub fn find(s: &[u8], c: u8, pos: usize) -> usize {
    find_first_of(s, &[c], pos)
}

/// `CStrTokenizeBase` and `CStrTokenize`.
pub struct CStrTokenizeBase<'a> {
    m_str: CTempString<'a>,
    m_delim: CTempString<'a>,
    m_pos: usize,
    m_flags: TSplitFlags,
    m_internal_delim: string,
}

impl<'a> CStrTokenizeBase<'a> {
    pub fn new(str: CTempString<'a>, delim: CTempString<'a>, flags: TSplitFlags) -> Self {
        let mut t = CStrTokenizeBase { m_str: str, m_delim: delim, m_pos: 0, m_flags: flags, m_internal_delim: string::new() };
        t.set_delim(delim);
        t
    }

    pub fn set_delim(&mut self, delim: CTempString<'a>) {
        self.m_delim = delim;
        if (self.m_flags & NStr::fSplit_ByPattern) == 0 {
            self.m_internal_delim = delim.to_vec();
        } else {
            self.m_internal_delim = delim[..delim.len().min(1)].to_vec();
        }
        self.x_extend_internal_delim();
    }

    pub fn at_end(&self) -> bool {
        self.m_pos == NPOS
    }

    /// `Do`. `join` makes a target element from its parts, of which there can be several only with
    /// quotes or escapes.
    pub fn r#do<T: AsRef<[u8]>>(&mut self, target: &mut Vec<T>, join: impl Fn(&[CTempString<'a>]) -> T) -> Result<(), CException> {
        let target_initial_size = target.len();

        // Special cases
        if self.m_str.is_empty() {
            return Ok(());
        } else if self.m_delim.is_empty() {
            target.push(join(&[self.m_str]));
            return Ok(());
        }

        // Tokenization
        let mut part_collector: Vec<CTempString<'a>> = Vec::new();
        let mut prev_pos: usize = 0;
        let mut delim_pos: usize = NPOS;
        self.m_pos = 0;
        loop {
            self.advance(&mut part_collector, &mut prev_pos, &mut delim_pos)?;
            target.push(join(&part_collector));
            part_collector.clear();
            if self.at_end() {
                break;
            }
        }

        if (self.m_flags & NStr::fSplit_Truncate_End) == 0 {
            // account training delimiter
            if delim_pos != NPOS {
                // add empty token after last delimiter
                target.push(join(&[]));
            }
        } else {
            // truncate trailing delimiters
            let num_del = target[target_initial_size..].iter().rev().take_while(|i| i.as_ref().is_empty()).count();
            target.truncate(target.len() - num_del);
        }
        Ok(())
    }

    pub fn advance(&mut self, part_collector: &mut Vec<CTempString<'a>>, ptr_part_start: &mut usize, ptr_delim_pos: &mut usize) -> Result<bool, CException> {
        let m_str = self.m_str;
        let mut delim_pos: usize = 0;
        let mut found_text = false;
        let mut active_quote = 0u8;

        // Skip leading delimiters.
        if self.m_pos == 0 && (self.m_flags & NStr::fSplit_Truncate_Begin) != 0 {
            self.x_skip_delims(true);
        }
        let mut pos = self.m_pos;
        let mut part_start = pos;
        let mut done = pos == NPOS;
        // save part start position
        *ptr_part_start = part_start;

        // Checks
        if pos >= m_str.len() {
            pos = NPOS;
            done = true;
        }
        *ptr_delim_pos = NPOS;

        // Each chunk covers the half-open interval [part_start, delim_pos).
        while !done && {
            delim_pos = find_first_of(m_str, &self.m_internal_delim, pos);
            delim_pos != NPOS
        } {
            pos = delim_pos + 1;
            let mut next_start = pos;
            let mut handled = false;
            let c = m_str[delim_pos];

            if (self.m_flags & NStr::fSplit_CanEscape) != 0 && c == b'\\' {
                // treat the following character literally
                pos += 1;
                if pos > m_str.len() {
                    NCBI_THROW!(CStringException, eFormat, "Unescaped trailing \\");
                }
                handled = true;
            } else if (self.m_flags & NStr::fSplit_CanQuote) != 0 {
                if active_quote != 0 {
                    if c == active_quote {
                        if pos < m_str.len() && m_str[pos] == active_quote {
                            // count a doubled quote as one literal occurrence
                            pos += 1;
                        } else {
                            active_quote = 0;
                        }
                    } else {
                        continue; // not actually a boundary
                    }
                    handled = true;
                } else if ((self.m_flags & NStr::fSplit_CanSingleQuote) != 0 && c == b'\'')
                    || ((self.m_flags & NStr::fSplit_CanDoubleQuote) != 0 && c == b'"')
                {
                    active_quote = c;
                    handled = true;
                }
            }

            if !handled {
                if (self.m_flags & NStr::fSplit_ByPattern) != 0 {
                    if m_str[delim_pos..].starts_with(self.m_delim) {
                        done = true;
                        pos = delim_pos + self.m_delim.len();
                        next_start = pos;
                    } else {
                        continue;
                    }
                } else {
                    done = true;
                }
                // save delimiter position
                *ptr_delim_pos = delim_pos;
            }

            if delim_pos > part_start {
                found_text = true;
                part_collector.push(&m_str[part_start..delim_pos]);
            }
            part_start = next_start;
        }

        if active_quote != 0 {
            NCBI_THROW!(CStringException, eFormat, [b"Unbalanced ", &[active_quote][..]].concat());
        }

        if delim_pos == NPOS {
            found_text = true;
            part_collector.push(&m_str[part_start..]);
            self.m_pos = NPOS;
        } else {
            self.m_pos = pos;
            self.x_skip_delims(false); // MergeDelims
        }
        Ok(found_text)
    }

    fn x_skip_delims(&mut self, force_skip: bool) {
        if !force_skip && (self.m_flags & NStr::fSplit_MergeDelimiters) == 0 {
            return;
        }
        // skip all delimiters, starting from the current position
        if (self.m_flags & NStr::fSplit_ByPattern) == 0 {
            self.m_pos = find_first_not_of(self.m_str, self.m_delim, self.m_pos);
        } else {
            while self.m_pos != NPOS && self.m_pos + self.m_delim.len() <= self.m_str.len() && self.m_str[self.m_pos..].starts_with(self.m_delim) {
                self.m_pos += self.m_delim.len();
            }
        }
    }

    fn x_extend_internal_delim(&mut self) {
        if (self.m_flags & (NStr::fSplit_CanEscape | NStr::fSplit_CanQuote)) == 0 {
            return; // Nothing to do
        }
        if (self.m_flags & NStr::fSplit_CanEscape) != 0 {
            self.m_internal_delim.push(b'\\');
        }
        if (self.m_flags & NStr::fSplit_CanSingleQuote) != 0 {
            self.m_internal_delim.push(b'\'');
        }
        if (self.m_flags & NStr::fSplit_CanDoubleQuote) != 0 {
            self.m_internal_delim.push(b'"');
        }
    }
}
