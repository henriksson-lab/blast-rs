//! algo/winmask/seq_masker_istat_oascii: unit counts from the optimized text format
use super::seq_masker_istat::{CSeqMaskerIstat, SIstat, SIstringstream, atoi};
use super::seq_masker_uset_hash::CSeqMaskerUsetHash;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, ncbi_getline};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

const HEADER_LINES: u32 = 7;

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

pub struct CSeqMaskerIstatOAscii {
    m: SIstat,
    /// Container of the unit counts
    uset: CSeqMaskerUsetHash,
}

impl CSeqMaskerIstatOAscii {
    /// `start_line` is 0 by default in the original.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        name: &string,
        arg_threshold: u32,
        arg_textend: u32,
        arg_max_count: u32,
        arg_use_max_count: u32,
        arg_min_count: u32,
        arg_use_min_count: u32,
        start_line: u32,
    ) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatOAscii {
            m: SIstat::new(arg_threshold, arg_textend, arg_max_count, arg_use_max_count, arg_min_count, arg_use_min_count),
            uset: CSeqMaskerUsetHash::new(),
        };
        let m = &mut r.m;
        let mut input_stream = CNcbiIstream::ifstream(name);

        if input_stream.fail() {
            NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!("could not open ", name));
        }

        let mut linenum = 0u32;
        let mut line = string::new();
        for _ in 0..start_line {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
        }
        let mut unit_size = 0u8;
        let (mut M, mut k, mut roff, mut bc) = (0, 0, 0, 0);
        let (mut t_low, mut t_extend, mut t_thres, mut t_high) = (0u32, 0u32, 0u32, 0u32);

        loop {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
            if input_stream.fail() {
                break;
            }
            linenum += 1;

            match linenum {
                // This line contains format identification information.
                1 => {}
                // This line contains the unit size.
                2 => {
                    unit_size = atoi(&line) as u8;

                    if unit_size == 0 || unit_size > 16 {
                        NCBI_THROW!(Exception, eBadParam = "bad parameter", "unit size must be in [1,16]");
                    }

                    r.uset.set_unit_size(unit_size);
                }
                // This line contains hash table parameters.
                3 => {
                    let mut i = SIstringstream::new(&line);
                    M = i.get_uint4().unwrap_or(0);
                    k = i.get_uint4().unwrap_or(0);
                    roff = i.get_uint4().unwrap_or(0);
                    bc = i.get_uint4().unwrap_or(0);

                    if k == 0 || k > (2 * unit_size as i32 - 1) as u32 {
                        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "hash key size must be in [1,2*unit_size - 1]");
                    }

                    if roff > 32 - k {
                        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "offset must by in [0,32 - hash_key_size]");
                    }

                    if bc == 0 || bc > 32 - k {
                        NCBI_THROW!(Exception, eBadHashParam = "bad hash parameter", "shift must be in [1, 32 - hash_key_size]");
                    }
                }
                4 => t_low = atoi(&line) as u32,
                5 => t_extend = atoi(&line) as u32,
                6 => t_thres = atoi(&line) as u32,
                7 => t_high = atoi(&line) as u32,
                _ => {}
            }

            if linenum == HEADER_LINES {
                break;
            }
        }

        if linenum < HEADER_LINES {
            NCBI_THROW!(Exception, eFormat = "format error", "file too short");
        }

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

        let ht_size = (1u64 << k) as u32;
        let mut ht = vec![0u32; ht_size as usize];

        linenum = 0;
        while linenum < ht_size {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
            if input_stream.fail() {
                break;
            }
            ht[linenum as usize] = atoi(&line) as u32;
            linenum += 1;
        }

        if linenum < ht_size {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough lines to fill the hash table");
        }

        r.uset.add_ht_info(k as u8, roff as u8, bc as u8, ht);
        let mut vt = vec![0u16; M as usize];

        linenum = 0;
        while linenum < M {
            ncbi_getline(&mut input_stream, &mut line, b'\n');
            if input_stream.fail() {
                break;
            }
            vt[linenum as usize] = atoi(&line) as u16;
            linenum += 1;
        }

        if linenum < M {
            NCBI_THROW!(Exception, eFormat = "format error", "not enough lines to fill the values table");
        }

        r.uset.add_vt_info(M, vt);
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatOAscii {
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
