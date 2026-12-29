//! algo/winmask/seq_masker_istat: base class for the readers of unit counts
use crate::corelib::ncbiexpt::CException;

/// Structure for bit array optimization: a bit is set if the count of any of `divisor_` units is above t_extend.
pub struct optimization_data {
    /// How many units are represented by one bit
    pub divisor_: u32,
    /// Bit array itself
    pub cba_: Vec<u32>,
}

/// What is common to all formats. Left out: the version and meta data of the file, which only `windowmasker` shows,
/// `ambig_unit`, which is for the merge pass, and the number of lookups.
#[derive(Default)]
pub struct SIstat {
    pub threshold: u32,
    pub textend: u32,
    pub max_count: u32,
    pub use_max_count: u32,
    pub min_count: u32,
    pub use_min_count: u32,
    pub opt_data_: Option<optimization_data>,
}

impl SIstat {
    pub fn set_min_count(&mut self, arg_min_count: u32) {
        if self.min_count != 0 && self.min_count < arg_min_count {
            crate::corelib::ncbidiag::err_post(
                crate::corelib::ncbidiag::eDiag_Warning,
                format!(
                    "Requested value of t_low ({}) is less than the one stored with the N-mer counts ({arg_min_count}).The value {arg_min_count} will be used.",
                    self.min_count
                )
                .as_bytes(),
            );
            self.min_count = arg_min_count;
        } else if self.min_count == 0 {
            self.min_count = arg_min_count;
        }
    }

    /// What the constructors of all formats do with the thresholds of the file
    pub fn set_thresholds(&mut self, t_low: u32, t_extend: u32, t_thres: u32, t_high: u32) {
        self.set_min_count(t_low);
        if self.textend == 0 {
            self.textend = t_extend;
        }
        if self.threshold == 0 {
            self.threshold = t_thres;
        }
        if self.max_count == 0 {
            self.max_count = t_high;
        }
        self.set_use_counts();
    }

    pub fn set_use_counts(&mut self) {
        if self.use_min_count == 0 {
            self.use_min_count = self.min_count.wrapping_add(1) / 2;
        }
        if self.use_max_count == 0 {
            self.use_max_count = self.max_count;
        }
    }
}

/// Base class for computing and accessing unit counts
pub trait CSeqMaskerIstat {
    fn base(&self) -> &SIstat;

    /// Get the unit size
    fn unit_size(&self) -> u8;

    /// Get the true count for an n-mer.
    fn trueat(&self, unit: u32) -> Result<u32, CException>;

    /// `operator[]`: look up the count value of a given unit, within the limits
    #[inline]
    fn at(&self, unit: u32) -> Result<u32, CException> {
        let res = self.trueat(unit)?;
        let b = self.base();
        Ok(if res == 0 || res < b.min_count {
            b.use_min_count
        } else if res > b.max_count {
            b.use_max_count
        } else {
            res
        })
    }
}

/// A binary count file as the original's stream reads it: reading past the end only sets a flag.
pub struct SWords {
    data: Vec<u8>,
    pos: usize,
    pub fail: bool,
}

impl SWords {
    /// None if the file can't be opened
    pub fn open(name: &[u8], skip: usize) -> Option<Self> {
        use std::os::unix::ffi::OsStrExt;
        let data = std::fs::read(std::ffi::OsStr::from_bytes(name)).ok()?;
        let fail = skip > data.len();
        Some(SWords { pos: skip, data, fail })
    }

    fn take(&mut self, n: usize) -> &[u8] {
        if self.fail || n > self.data.len() - self.pos {
            self.fail = true;
            return &[];
        }
        self.pos += n;
        &self.data[self.pos - n..self.pos]
    }

    /// 0 if there isn't another one
    pub fn word(&mut self) -> u32 {
        self.take(4).try_into().map_or(0, u32::from_ne_bytes)
    }

    /// None if there aren't that many
    pub fn words(&mut self, n: usize) -> Option<Vec<u32>> {
        let r = self.take(n.checked_mul(4)?).chunks_exact(4).map(|x| u32::from_ne_bytes(x.try_into().unwrap())).collect();
        (!self.fail).then_some(r)
    }

    pub fn halves(&mut self, n: usize) -> Option<Vec<u16>> {
        let r = self.take(n.checked_mul(2)?).chunks_exact(2).map(|x| u16::from_ne_bytes(x.try_into().unwrap())).collect();
        (!self.fail).then_some(r)
    }
}

/// The lines of a file, as `getline` gives them. None if it can't be opened
pub fn read_lines(name: &[u8]) -> Option<Vec<Vec<u8>>> {
    use std::os::unix::ffi::OsStrExt;
    let data = std::fs::read(std::ffi::OsStr::from_bytes(name)).ok()?;
    let mut lines: Vec<Vec<u8>> = data.split(|c| *c == b'\n').map(|x| x.to_vec()).collect();
    if lines.last().is_some_and(|x| x.is_empty()) {
        lines.pop();
    }
    Some(lines)
}

/// C's `atoi`
pub fn atoi(s: &[u8]) -> i32 {
    let s = s.trim_ascii_start();
    let (neg, s) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    let v = s.iter().take_while(|c| c.is_ascii_digit()).fold(0i64, |v, c| v.saturating_mul(10).saturating_add((c - b'0') as i64));
    (if neg { -v } else { v }) as i32
}
