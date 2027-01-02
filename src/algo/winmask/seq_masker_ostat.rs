//! algo/winmask/seq_masker_ostat: base class for the writers of unit counts
//!
//! `PARAMS`, the constructor and `doSetParam()` are in `seq_masker_ostat_opt.cpp` in the original. The flag `alloc`, whether the
//! stream belongs to the object, isn't needed.
use super::seq_masker_version::CSeqMaskerVersion;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::align_format::align_format_util::snprintf_double;
use ncbi_toolkit::{NCBI_THROW, STR};

const STAT_ALGO_VER_MAJOR: i32 = 1;
const STAT_ALGO_VER_MINOR: i32 = 0;
const STAT_ALGO_VER_PATCH: i32 = 0;

/// Name of the component that generates the counts
pub const STAT_ALGO_COMPONENT_NAME: &str = "windowmasker-statistics-algorithm-version";

/// `StatAlgoVersion`: version of the algorithm that generates the counts
pub fn stat_algo_version() -> CSeqMaskerVersion {
    CSeqMaskerVersion::new(STAT_ALGO_COMPONENT_NAME, STAT_ALGO_VER_MAJOR, STAT_ALGO_VER_MINOR, STAT_ALGO_VER_PATCH, "")
}

pub struct CSeqMaskerOstatException;
impl CSeqMaskerOstatException {
    /// The method can't be called in this state
    pub const eBadState: i32 = 0;
}

/// Possible object states: only some methods may be called next.
#[derive(Clone, Copy, PartialEq, Eq)]
enum EState {
    start = 0,
    ulen,
    udata,
    thres,
    r#final,
}

/// `<<` for a floating-point number
pub(super) fn double_str(v: f64) -> string {
    snprintf_double(c"%g", v)
}

pub(super) const PARAMS: [&str; 4] = ["t_low", "t_extend", "t_threshold", "t_high"];

/// The data members of `CSeqMaskerOstat`
pub struct SOstat {
    pub(super) out_stream: CNcbiOstream,
    /// Metadata string
    metadata: string,
    /// Unit size to use
    pub(super) unit_size: u8,
    /// Masking parameters
    pub(super) pvalues: [u32; 4],
    /// Units with their counts
    pub(super) counts: Vec<(u32, u32)>,
    /// Counts generation algorithm version
    fmt_gen_algo_ver: CSeqMaskerVersion,
    /// The greatest count of the count map
    max_count: u32,
    /// Percentages of units by count
    count_map: Vec<f64>,
    state: EState,
}

impl SOstat {
    pub fn new(os: CNcbiOstream, metadata: string) -> Self {
        SOstat {
            out_stream: os,
            metadata,
            unit_size: 0,
            pvalues: [0; 4],
            counts: vec![],
            fmt_gen_algo_ver: stat_algo_version(),
            max_count: 0,
            count_map: vec![],
            state: EState::start,
        }
    }

    /// `CSeqMaskerOstat::doSetParam()`
    pub(super) fn do_set_param(&mut self, name: &[u8], value: u32) {
        let real_name = name.split(|c| *c == b' ').next().unwrap_or(name);

        for ind in 0..PARAMS.len() {
            if real_name == PARAMS[ind].as_bytes() {
                self.pvalues[ind] = value;
                return;
            }
        }

        log_post(eDiag_Error, &STR!("Unknown parameter name ", real_name));
    }

    /// Create string containing the parameters.
    pub(super) fn format_parameters(&self) -> string {
        let t_low = if self.pvalues[0] == 0 { 1 } else { self.pvalues[0] };
        let t_high = self.pvalues[3];
        STR!("##parameters:unit=", self.unit_size.to_string(), " t_low=", t_low.to_string(), " t_high=", t_high.to_string())
    }
}

pub trait CSeqMaskerOstat {
    fn base(&self) -> &SOstat;
    fn base_mut(&mut self) -> &mut SOstat;

    /// Get counts format version.
    fn get_stat_fmt_version(&self) -> CSeqMaskerVersion;

    /// Set the unit size
    fn do_set_unit_size(&mut self, us: u32) {
        self.base_mut().unit_size = us as u8;
    }

    /// Set count for a unit
    fn do_set_unit_count(&mut self, unit: u32, count: u32) -> Result<(), CException>;

    /// Set a comment
    fn do_set_comment(&mut self, _msg: &string) {}

    /// Set a parameter value
    fn do_set_param(&mut self, name: &[u8], value: u32) {
        self.base_mut().do_set_param(name, value);
    }

    /// Finalize the output
    fn do_finalize(&mut self) -> Result<(), CException> {
        Ok(())
    }

    /// Write metadata in binary format to the output stream.
    fn write_bin_metadata(&self, os: &CNcbiOstream) {
        let b = self.base();
        let mut sz = 0u32;
        let s1 = STR!("##", self.get_stat_fmt_version().print());
        sz += s1.len() as u32 + 1;
        let s2 = STR!("##", b.fmt_gen_algo_ver.print());
        sz += s2.len() as u32 + 1;
        let s3 = b.format_parameters();
        let mut s4 = string::new();
        sz += s3.len() as u32 + 1;

        if !b.metadata.is_empty() {
            s4 = STR!("##note:", b.metadata);
            sz += s4.len() as u32 + 1;
        }

        let mut th_formatted = string::new();

        if !b.count_map.is_empty() {
            let mut oss = STR!("##pct: ", b.max_count.to_string());
            for pct in &b.count_map[..=b.max_count as usize] {
                oss.push(b' ');
                oss.extend(double_str(*pct));
            }
            th_formatted = oss;
            sz += th_formatted.len() as u32 + 1;
        }

        let zero = [0u8];
        os.write(sz.to_ne_bytes());
        os.write(&s1);
        os.write(zero);
        os.write(&s2);
        os.write(zero);
        os.write(&s3);
        os.write(zero);

        if !s4.is_empty() {
            os.write(&s4);
            os.write(zero);
        }

        if !th_formatted.is_empty() {
            os.write(&th_formatted);
            os.write(zero);
        }
    }

    /// Combine metadata into a single string.
    fn format_metadata(&self) -> string {
        let b = self.base();
        let mut os = STR!("##", self.get_stat_fmt_version().print(), "\n##", b.fmt_gen_algo_ver.print(), "\n", b.format_parameters(), "\n");
        if !b.metadata.is_empty() {
            os.extend(STR!("##note:", b.metadata, "\n"));
        }

        if !b.count_map.is_empty() {
            for (i, pct) in b.count_map[..=b.max_count as usize].iter().enumerate() {
                os.extend(STR!("##pct: ", i.to_string(), " ", double_str(*pct), "\n"));
            }
        }
        os
    }

    /// Set the unit size value; must be the first call.
    fn set_unit_size(&mut self, us: u8) -> Result<(), CException> {
        let state = self.base().state;
        if state != EState::start {
            NCBI_THROW!(CSeqMaskerOstatException, eBadState = "bad state", format!("can not set unit size in state {}", state as i32));
        }

        self.do_set_unit_size(us as u32);
        self.base_mut().state = EState::ulen;
        Ok(())
    }

    /// Add count value for a particular unit; the units must come in ascending order.
    fn set_unit_count(&mut self, unit: u32, count: u32) -> Result<(), CException> {
        let state = self.base().state;
        if state != EState::ulen && state != EState::udata {
            NCBI_THROW!(CSeqMaskerOstatException, eBadState = "bad state", format!("can not set unit count data in state {}", state as i32));
        }

        self.do_set_unit_count(unit, count)?;
        self.base_mut().state = EState::udata;
        Ok(())
    }

    /// Add a comment to the unit counts file.
    fn set_comment(&mut self, msg: &string) {
        self.do_set_comment(msg);
    }

    /// Set a value of a WindowMasker parameter; must be called after all counts.
    fn set_param(&mut self, name: &[u8], value: u32) -> Result<(), CException> {
        let state = self.base().state;
        if state != EState::udata && state != EState::thres && state != EState::ulen {
            NCBI_THROW!(CSeqMaskerOstatException, eBadState = "bad state", format!("can not set masking parameters in state {}", state as i32));
        }

        self.do_set_param(name, value);
        self.base_mut().state = EState::thres;
        Ok(())
    }

    /// Perform any final tasks required to generate unit counts in the particular format.
    fn finalize(&mut self) -> Result<(), CException> {
        let state = self.base().state;
        if state != EState::udata && state != EState::thres {
            NCBI_THROW!(CSeqMaskerOstatException, eBadState = "bad state", format!("can not finalize data structure in state {}", state as i32));
        }

        self.base_mut().state = EState::r#final;
        self.do_finalize()
    }

    /// Override the default counts generation algorithm version.
    fn set_stat_algo_version(&mut self, v: CSeqMaskerVersion) {
        self.base_mut().fmt_gen_algo_ver = v;
    }

    /// Set the greatest count of the count map.
    fn set_max_count(&mut self, mc: u32) {
        let b = self.base_mut();
        b.max_count = mc;
        b.count_map.resize(b.max_count.wrapping_add(1) as usize, 0.0);
    }

    fn set_count(&mut self, count: u32, pct: f64) {
        let b = self.base_mut();
        debug_assert!(count <= b.max_count);
        b.count_map[count as usize] = pct;
    }
}
