//! algo/winmask/seq_masker_istat_obinary: unit counts from the optimized binary format
use super::seq_masker_istat::{CSeqMaskerIstat, SIstat, optimization_data};
use super::seq_masker_uset_hash::CSeqMaskerUsetHash;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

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
    /// Allocation failure. Not used here
    pub const eAlloc: i32 = 4;
}

pub struct CSeqMaskerIstatOBinary {
    m: SIstat,
    /// Container of the unit counts
    uset: CSeqMaskerUsetHash,
}

impl CSeqMaskerIstatOBinary {
    /// A word that isn't there is 0; in the original it isn't set.
    fn read_word(is: &mut CNcbiIstream) -> Result<u32, CException> {
        let mut result = [0u8; 4];

        if is.fail() {
            NCBI_THROW!(Exception, eFormat = "format error", "file too short");
        }

        is.read(&mut result);
        Ok(u32::from_ne_bytes(result))
    }

    /// `skip` is 0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        name: &string,
        arg_threshold: u32,
        arg_textend: u32,
        arg_max_count: u32,
        arg_use_max_count: u32,
        arg_min_count: u32,
        arg_use_min_count: u32,
        arg_use_ba: bool,
        skip: u32,
    ) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatOBinary {
            m: SIstat::new(arg_threshold, arg_textend, arg_max_count, arg_use_max_count, arg_min_count, arg_use_min_count),
            uset: CSeqMaskerUsetHash::new(),
        };
        let m = &mut r.m;
        let mut use_opt = true;
        let mut input_stream = CNcbiIstream::ifstream(name);

        if input_stream.fail() {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        }

        input_stream.read(&mut vec![0; skip as usize]);

        let mut word = Self::read_word(&mut input_stream)?;

        if word == 1 {
            use_opt = false;
        }

        word = Self::read_word(&mut input_stream)?;
        let unit_size = word as u8;

        if unit_size == 0 || unit_size > 16 {
            NCBI_THROW!(Exception, eBadParam = "bad parameter", "unit size must be in [1,16]");
        }

        r.uset.set_unit_size(unit_size);

        let M = Self::read_word(&mut input_stream)?;
        let k = Self::read_word(&mut input_stream)?;
        let roff = Self::read_word(&mut input_stream)?;
        let bc = Self::read_word(&mut input_stream)?;

        if k == 0 || k > (2 * unit_size as i32 - 1) as u32 {
            NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "hash key size must be in [1,2*unit_size - 1]");
        }

        if roff > 32 - k {
            NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "offset must by in [0,32 - hash_key_size]");
        }

        if bc == 0 || bc > 32 - k {
            NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "shift must be in [1, 32 - hash_key_size]");
        }

        let t_low = Self::read_word(&mut input_stream)?;
        let t_extend = Self::read_word(&mut input_stream)?;
        let t_thres = Self::read_word(&mut input_stream)?;
        let t_high = Self::read_word(&mut input_stream)?;

        m.set_min_count(t_low);

        if m.get_textend() == 0 {
            m.set_textend(t_extend);
        }

        if m.get_threshold() == 0 {
            m.set_threshold(t_thres);
        }

        if m.get_max_count() == 0 {
            m.set_max_count(t_high);
        }

        if m.get_use_min_count() == 0 {
            m.set_use_min_count(m.get_min_count().wrapping_add(1) / 2);
        }

        if m.get_use_max_count() == 0 {
            m.set_use_max_count(m.get_max_count());
        }

        if use_opt {
            let divisor = Self::read_word(&mut input_stream)?;

            if divisor > 0 {
                let total = 1u64 << (2 * unit_size);
                let cba_size = (total / 32) as u32;
                let mut cba = Some(vec![0u32; cba_size as usize]);

                let data = cba.as_mut().unwrap();
                input_stream.read(unsafe { std::slice::from_raw_parts_mut(data.as_mut_ptr().cast::<u8>(), data.len() * 4) });
                if input_stream.fail() {
                    err_post(eDiag_Warning, b"file read failed: bit array optimizations are not used.");
                    cba = None;
                }

                if !arg_use_ba {
                    cba = None;
                }

                // The divisor of the file is not used.
                m.set_optimization_data(cba.map(|cba| optimization_data::new(32, cba)));
            }
        }

        let ht_size = (1u64 << k) as u32;
        let mut ht = vec![0u32; ht_size as usize];

        input_stream.read(unsafe { std::slice::from_raw_parts_mut(ht.as_mut_ptr().cast::<u8>(), ht.len() * 4) });
        if input_stream.fail() {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough data to fill the hash table");
        }

        r.uset.add_ht_info(k as u8, roff as u8, bc as u8, ht);
        let mut vt = vec![0u16; M as usize];

        input_stream.read(unsafe { std::slice::from_raw_parts_mut(vt.as_mut_ptr().cast::<u8>(), vt.len() * 2) });
        if input_stream.fail() {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough data to fill the values table");
        }

        r.uset.add_vt_info(M, vt);
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatOBinary {
    fn base(&self) -> &SIstat {
        &self.m
    }

    fn base_mut(&mut self) -> &mut SIstat {
        &mut self.m
    }

    fn unit_size(&self) -> u8 {
        self.uset.unit_size()
    }

    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        self.uset.get_info(unit)
    }

    #[inline]
    fn at(&self, unit: u32) -> Result<u32, CException> {
        let res = self.uset.get_info(unit)?;

        if res == 0 || res < self.m.get_min_count() {
            return Ok(self.m.get_use_min_count());
        }

        Ok(if res > self.m.get_max_count() { self.m.get_use_max_count() } else { res })
    }
}
