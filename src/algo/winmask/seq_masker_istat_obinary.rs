//! algo/winmask/seq_masker_istat_obinary: unit counts from the optimized binary format
use super::seq_masker_istat::*;
use super::seq_masker_uset_hash::CSeqMaskerUsetHash;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

pub struct Exception;
impl Exception {
    /// File open failure
    pub const eStreamOpenFail: i32 = 0;
    /// Bad hash parameter value
    pub const eBadHashParam: i32 = 1;
    /// Bad parameter value
    pub const eBadParam: i32 = 2;
    /// Format error
    pub const eFormat: i32 = 3;
    /// Allocation failure
    pub const eAlloc: i32 = 4;
}

pub struct CSeqMaskerIstatOBinary {
    m: SIstat,
    uset: CSeqMaskerUsetHash,
}

/// The unit size and parameters of the hash table, for both optimized formats
pub(super) fn x_check_unit_size(unit_size: u8) -> Result<(), CException> {
    if unit_size == 0 || unit_size > 16 {
        NCBI_THROW!(Exception, eBadParam = "bad parameter", "unit size must be in [1,16]");
    }
    Ok(())
}

pub(super) fn x_check_hash(unit_size: u8, k: u32, roff: u32, bc: u32) -> Result<(), CException> {
    if k == 0 || k > (2 * unit_size as i32 - 1) as u32 {
        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "hash key size must be in [1,2*unit_size - 1]");
    }
    if roff > 32 - k {
        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "offset must by in [0,32 - hash_key_size]");
    }
    if bc == 0 || bc > 32 - k {
        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "shift must be in [1, 32 - hash_key_size]");
    }
    Ok(())
}

impl CSeqMaskerIstatOBinary {
    fn read_word(is: &mut SWords) -> Result<u32, CException> {
        if is.fail {
            NCBI_THROW!(Exception, eFormat = "format error", "file too short");
        }
        Ok(is.word())
    }

    pub fn new(name: &string, m: SIstat, arg_use_ba: bool, skip: usize) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatOBinary { m, uset: CSeqMaskerUsetHash::new() };
        let Some(mut input_stream) = SWords::open(name, skip) else {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        };
        let is = &mut input_stream;

        let use_opt = Self::read_word(is)? != 1;
        let unit_size = Self::read_word(is)? as u8;
        x_check_unit_size(unit_size)?;
        r.uset.set_unit_size(unit_size);

        let M = Self::read_word(is)?;
        let k = Self::read_word(is)?;
        let roff = Self::read_word(is)?;
        let bc = Self::read_word(is)?;
        x_check_hash(unit_size, k, roff, bc)?;

        let t_low = Self::read_word(is)?;
        let t_extend = Self::read_word(is)?;
        let t_thres = Self::read_word(is)?;
        let t_high = Self::read_word(is)?;
        r.m.set_thresholds(t_low, t_extend, t_thres, t_high);

        if use_opt {
            let divisor = Self::read_word(is)?;
            if divisor > 0 {
                let total = 1u64 << (2 * unit_size);
                let cba_size = (total / 32) as u32;
                let cba = is.words(cba_size as usize);
                if cba.is_none() {
                    err_post(eDiag_Warning, b"file read failed: bit array optimizations are not used.");
                }
                // The original passes 32 here, whatever the divisor is.
                r.m.opt_data_ = cba.filter(|_| arg_use_ba).map(|cba_| optimization_data { divisor_: 1, cba_ });
            }
        }

        let Some(ht) = is.words(1 << k) else {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough data to fill the hash table");
        };
        r.uset.add_ht_info(k as u8, roff as u8, bc as u8, ht);
        let Some(vt) = is.halves(M as usize) else {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough data to fill the values table");
        };
        r.uset.add_vt_info(M, vt);
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatOBinary {
    fn base(&self) -> &SIstat {
        &self.m
    }
    fn unit_size(&self) -> u8 {
        self.uset.unit_size()
    }
    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        self.uset.get_info(unit)
    }
}
