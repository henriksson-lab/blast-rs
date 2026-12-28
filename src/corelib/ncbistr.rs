//! corelib/ncbistr: the string functions BLAST calls.
use super::ncbiexpt::CException;
use super::{NPOS, string};
use crate::NCBI_THROW;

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
        let mut splitter = CStrTokenizeBase::new(str, delim, 0);
        let (mut str1, mut str2) = (Vec::new(), Vec::new());
        let (mut pos, mut delim_pos, mut dummy) = (0, NPOS, 0);
        splitter.advance(&mut str1, &mut pos, &mut delim_pos).unwrap();
        // don't need further splitting, just quote and escape parsing
        splitter.set_delim(b"");
        splitter.advance(&mut str2, &mut pos, &mut dummy).unwrap();
        (str1.first().copied().unwrap_or_default(), str2.first().copied().unwrap_or_default(), delim_pos != NPOS)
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
