//! algo/winmask/seq_masker_istat_bin: unit counts from the simple binary format
use super::seq_masker_istat::{CSeqMaskerIstat, SIstat};
use super::seq_masker_uset_array::CSeqMaskerUsetArray;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};

const HEADER_LEN: i64 = 2 * 4;
const TRAILER_LEN: i64 = 4 * 4;

pub struct Exception;
impl Exception {
    /// file open failed
    pub const eStreamOpenFail: i32 = 0;
    /// file format error
    pub const eFormat: i32 = 1;
}

pub struct CSeqMaskerIstatBin {
    m: SIstat,
    /// Container of the unit counts
    uset: CSeqMaskerUsetArray,
}

impl CSeqMaskerIstatBin {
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
        skip: u32,
    ) -> Result<Self, CException> {
        let mut r = CSeqMaskerIstatBin {
            m: SIstat::new(arg_threshold, arg_textend, arg_max_count, arg_use_max_count, arg_min_count, arg_use_min_count),
            uset: CSeqMaskerUsetArray::new(),
        };
        let m = &mut r.m;
        let iflen;

        // Check that file exists and is at least 12 bytes long.
        {
            let input_file = CFile::new(name);

            if !input_file.exists() {
                NCBI_THROW!(Exception, eStreamOpenFail = "open failed", STR!(name, " does not exist"));
            }

            iflen = input_file.get_length();

            if iflen < HEADER_LEN + TRAILER_LEN {
                NCBI_THROW!(Exception, eFormat = "file format error", "wrong file size");
            }
        }

        let mut in_stream = CNcbiIstream::ifstream(name);

        // skip over metadata, if any
        in_stream.read(&mut vec![0; skip as usize]);
        let adj = if in_stream.fail() { -1 } else { skip as i64 };

        // Read the header (first 4 bytes is format identifier, currently ignored). A word that isn't there leaves `data` as it was.
        let mut data = [0u8; 4];
        in_stream.read(&mut data);

        {
            in_stream.read(&mut data);
            let us = u32::from_ne_bytes(data) as u8;

            if us == 0 || us > 16 {
                NCBI_THROW!(Exception, eFormat = "file format error", "illegal unit size");
            }

            r.uset.set_unit_size(us);
        }

        // Read the units information.
        {
            let datalen = iflen - HEADER_LEN - TRAILER_LEN - adj;

            // in the original an unsigned division
            if datalen as u64 % 8 != 0 {
                NCBI_THROW!(Exception, eFormat = "file format error", "wrong length");
            }

            if datalen > 0 {
                let mut cdata = vec![0u32; datalen as usize / 4];
                in_stream.read(unsafe { std::slice::from_raw_parts_mut(cdata.as_mut_ptr().cast::<u8>(), datalen as usize) });
                r.uset.add_info(cdata, (datalen / 4) as u32)?;
            }
        }

        // Read the parameters.
        in_stream.read(&mut data);
        m.set_min_count(u32::from_ne_bytes(data));

        in_stream.read(&mut data);
        if m.get_textend() == 0 {
            m.set_textend(u32::from_ne_bytes(data));
        }

        in_stream.read(&mut data);
        if m.get_threshold() == 0 {
            m.set_threshold(u32::from_ne_bytes(data));
        }

        in_stream.read(&mut data);
        if m.get_max_count() == 0 {
            m.set_max_count(u32::from_ne_bytes(data));
        }

        if m.get_use_min_count() == 0 {
            m.set_use_min_count(m.get_min_count().wrapping_add(1) / 2);
        }

        if m.get_use_max_count() == 0 {
            m.set_use_max_count(m.get_max_count());
        }
        Ok(r)
    }
}

impl CSeqMaskerIstat for CSeqMaskerIstatBin {
    fn base(&self) -> &SIstat {
        &self.m
    }

    fn base_mut(&mut self) -> &mut SIstat {
        &mut self.m
    }

    fn unit_size(&self) -> u8 {
        self.uset.get_unit_size()
    }

    fn trueat(&self, unit: u32) -> Result<u32, CException> {
        Ok(self.uset.get_info(unit))
    }

    #[inline]
    fn at(&self, unit: u32) -> Result<u32, CException> {
        let res = self.uset.get_info(unit);

        if res == 0 || res < self.m.get_min_count() {
            return Ok(self.m.get_use_min_count());
        }

        Ok(if res > self.m.get_max_count() { self.m.get_use_max_count() } else { res })
    }
}
