//! algo/winmask/seq_masker_istat_bin: unit counts from the simple binary format
use super::seq_masker_istat::*;
use super::seq_masker_uset_array::CSeqMaskerUsetArray;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

const HEADER_LEN: usize = 2 * 4;
const TRAILER_LEN: usize = 4 * 4;

pub struct Exception;
impl Exception {
    /// file open failed
    pub const eStreamOpenFail: i32 = 0;
    /// file format error
    pub const eFormat: i32 = 1;
}

pub struct CSeqMaskerIstatBin {
    m: SIstat,
    uset: CSeqMaskerUsetArray,
}

impl CSeqMaskerIstatBin {
    pub fn new(name: &string, m: SIstat, skip: usize) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatBin { m, uset: CSeqMaskerUsetArray::new() };
        use std::os::unix::ffi::OsStrExt;
        let Ok(meta) = std::fs::metadata(std::ffi::OsStr::from_bytes(name)) else {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!(name, " does not exist"));
        };
        let iflen = meta.len() as usize;
        if iflen < HEADER_LEN + TRAILER_LEN {
            NCBI_THROW!(Exception, eFormat = "file format error", "wrong file size");
        }
        let Some(mut in_stream) = SWords::open(name, skip) else {
            NCBI_THROW!(Exception, eFormat = "file format error", "illegal unit size");
        };

        // The first 4 bytes of the header are the format
        in_stream.word();
        let us = in_stream.word() as u8;
        if us == 0 || us > 16 {
            NCBI_THROW!(Exception, eFormat = "file format error", "illegal unit size");
        }
        r.uset.set_unit_size(us);

        let datalen = iflen as i64 - (HEADER_LEN + TRAILER_LEN + skip) as i64;
        if datalen % 8 != 0 {
            NCBI_THROW!(Exception, eFormat = "file format error", "wrong length");
        }
        if datalen > 0 {
            let cdata = in_stream.words(datalen as usize / 4).unwrap_or_default();
            r.uset.add_info(cdata.chunks_exact(2).map(|x| [x[0], x[1]]).collect());
        }

        let (t_low, t_extend, t_thres, t_high) = (in_stream.word(), in_stream.word(), in_stream.word(), in_stream.word());
        r.m.set_thresholds(t_low, t_extend, t_thres, t_high);
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatBin {
    fn base(&self) -> &SIstat {
        &self.m
    }
    fn unit_size(&self) -> u8 {
        self.uset.get_unit_size()
    }
    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        Ok(self.uset.get_info(unit))
    }
}
