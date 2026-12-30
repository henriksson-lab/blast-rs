//! algo/winmask/seq_masker_istat: base class for the readers of unit counts
//!
//! Left out: `total_`, the number of lookups, and the encoding and version of the file's format. Nothing reads the first, and
//! nothing sets the others.
use super::seq_masker_ostat::stat_algo_version;
use super::seq_masker_version::CSeqMaskerVersion;
use super::seq_masker_window::TUnit;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;

/// Structure for bit array optimization: a bit is set if the count of any of `divisor_` units is above t_extend.
pub struct optimization_data {
    /// How many units are represented by one bit
    pub divisor_: u32,
    /// Bit array itself
    pub cba_: Vec<u32>,
}

impl optimization_data {
    pub fn new(divisor: u32, cba: Vec<u32>) -> Self {
        optimization_data { divisor_: divisor / 32, cba_: cba }
    }
}

/// The data members of `CSeqMaskerIstat`
pub struct SIstat {
    /// T_threshold
    threshold: u32,
    /// T_extend
    textend: u32,
    /// T_high
    max_count: u32,
    /// Count to use for units with count > T_high
    use_max_count: u32,
    /// T_low
    min_count: u32,
    /// Count to use for units with count < T_low
    use_min_count: u32,
    /// Metadata associated with the counts file
    metadata: string,
    /// Unit value to be used as ambiguous unit
    ambig_unit: TUnit,
    /// Data for optimizations; None if the original's pointer to the bit array is null
    opt_data_: Option<optimization_data>,
    /// Version of the algorithm that made the counts
    fmt_gen_algo_ver: CSeqMaskerVersion,
    /// Max count in the count map
    max_map_count: u32,
    /// Percentages of units by count
    count_map: Vec<f64>,
}

impl SIstat {
    pub fn new(arg_threshold: u32, arg_textend: u32, arg_max_count: u32, arg_use_max_count: u32, arg_min_count: u32, arg_use_min_count: u32) -> Self {
        SIstat {
            threshold: arg_threshold,
            textend: arg_textend,
            max_count: arg_max_count,
            use_max_count: arg_use_max_count,
            min_count: arg_min_count,
            use_min_count: arg_use_min_count,
            metadata: string::new(),
            ambig_unit: 0,
            opt_data_: None,
            fmt_gen_algo_ver: stat_algo_version(),
            max_map_count: 0,
            count_map: vec![],
        }
    }

    /// Get the value of the ambiguous unit
    pub fn ambig_unit(&self) -> TUnit {
        self.ambig_unit
    }

    /// Get the value of T_threshold
    pub fn get_threshold(&self) -> u32 {
        self.threshold
    }

    /// Get the value of T_extend
    pub fn get_textend(&self) -> u32 {
        self.textend
    }

    /// Get the bit array optimization parameters
    pub fn get_optimization_data(&self) -> Option<&optimization_data> {
        self.opt_data_.as_ref()
    }

    /// Get actual counts format version.
    pub fn get_stat_algo_version(&self) -> &CSeqMaskerVersion {
        &self.fmt_gen_algo_ver
    }

    /// Set actual counts format version.
    pub fn set_stat_algo_version(&mut self, v: CSeqMaskerVersion) {
        self.fmt_gen_algo_ver = v;
    }

    pub(super) fn set_threshold(&mut self, arg_threshold: u32) {
        self.threshold = arg_threshold;
    }

    pub(super) fn set_textend(&mut self, arg_textend: u32) {
        self.textend = arg_textend;
    }

    pub fn get_max_count(&self) -> u32 {
        self.max_count
    }

    pub(super) fn set_max_count(&mut self, arg_max_count: u32) {
        self.max_count = arg_max_count;
    }

    pub fn get_use_max_count(&self) -> u32 {
        self.use_max_count
    }

    pub(super) fn set_use_max_count(&mut self, arg_use_max_count: u32) {
        self.use_max_count = arg_use_max_count;
    }

    pub fn get_min_count(&self) -> u32 {
        self.min_count
    }

    pub(super) fn set_min_count(&mut self, arg_min_count: u32) {
        if self.min_count != 0 && self.min_count < arg_min_count {
            err_post(
                eDiag_Warning,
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

    pub fn get_use_min_count(&self) -> u32 {
        self.use_min_count
    }

    pub(super) fn set_use_min_count(&mut self, arg_use_min_count: u32) {
        self.use_min_count = arg_use_min_count;
    }

    /// Get metadata string.
    pub fn get_metadata(&self) -> &string {
        &self.metadata
    }

    /// Set the metadata string.
    pub fn set_metadata(&mut self, md: string) {
        self.metadata = md;
    }

    pub(super) fn set_ambig_unit(&mut self, arg_ambig_unit: TUnit) {
        self.ambig_unit = arg_ambig_unit;
    }

    pub(super) fn set_optimization_data(&mut self, opt_data: Option<optimization_data>) {
        self.opt_data_ = opt_data;
    }

    /// `SetMaxCount()`: the greatest count of the count map
    pub fn set_max_map_count(&mut self, mc: u32) {
        self.max_map_count = mc;
    }

    /// `GetMaxCount()`
    pub fn get_max_map_count(&self) -> u32 {
        self.max_map_count
    }

    pub fn set_count_map(&mut self, cm: Vec<f64>) {
        self.count_map = cm;
    }

    pub fn get_count_map(&self) -> &Vec<f64> {
        &self.count_map
    }
}

/// Base class for computing and accessing unit counts
pub trait CSeqMaskerIstat {
    fn base(&self) -> &SIstat;
    fn base_mut(&mut self) -> &mut SIstat;

    /// Get the unit size
    fn unit_size(&self) -> u8;

    /// Get the true count for an n-mer.
    fn trueat(&self, unit: u32) -> Result<u32, CException>;

    /// `operator[]`, which calls `at()`: look up the count value of a given unit, within the limits
    fn at(&self, unit: u32) -> Result<u32, CException>;
}

/// C's `atoi`
pub(super) fn atoi(s: &[u8]) -> i32 {
    let s = s.trim_ascii_start();
    let (neg, s) = match s.first() {
        Some(b'-') => (true, &s[1..]),
        Some(b'+') => (false, &s[1..]),
        _ => (false, s),
    };
    let v = s.iter().take_while(|c| c.is_ascii_digit()).fold(0i64, |v, c| v.saturating_mul(10).saturating_add((c - b'0') as i64));
    (if neg { -v } else { v }) as i32
}

/// `istringstream` with the operators `>>` for numbers: after a failure all other calls fail too. A number that can't be read
/// is 0.
pub(super) struct SIstringstream<'a> {
    s: &'a [u8],
    fail: bool,
}

impl<'a> SIstringstream<'a> {
    pub fn new(s: &'a [u8]) -> Self {
        SIstringstream { s, fail: false }
    }

    /// Takes the longest start of what is left after white space whose characters are all in `chars`.
    fn x_take(&mut self, chars: &[u8]) -> &'a [u8] {
        let s = self.s.trim_ascii_start();
        let n = s.iter().take_while(|c| chars.contains(c)).count();
        self.s = &s[n..];
        &s[..n]
    }

    /// `>>` for `Uint4`
    pub fn get_uint4(&mut self) -> Option<u32> {
        if self.fail {
            return None;
        }
        let s = self.x_take(b"0123456789+-");
        match str::from_utf8(s).unwrap().parse::<i128>() {
            Ok(v) if v.unsigned_abs() <= u32::MAX as u128 => Some(v as u32),
            Ok(_) => {
                self.fail = true;
                Some(u32::MAX)
            }
            Err(_) => {
                self.fail = true;
                Some(0)
            }
        }
    }

    /// `>>` for `double`
    pub fn get_double(&mut self) -> Option<f64> {
        if self.fail {
            return None;
        }
        let s = self.x_take(b"0123456789.eE+-");
        match str::from_utf8(s).unwrap().parse::<f64>() {
            Ok(v) => Some(v),
            Err(_) => {
                self.fail = true;
                Some(0.0)
            }
        }
    }
}
