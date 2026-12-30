//! algo/winmask/seq_masker_ostat_opt_bin: writes unit counts in the optimized binary format
use super::seq_masker_ostat::{CSeqMaskerOstat, SOstat};
use super::seq_masker_ostat_opt::{CSeqMaskerOstatOpt, SOstatOpt, params};
use super::seq_masker_version::CSeqMaskerVersion;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;

const STAT_FMT_COMPONENT_NAME: &str = "windowmasker-statistics-format-version";
const STAT_FMT_VER_MAJOR: i32 = 1;
const STAT_FMT_VER_MINOR: i32 = 1;
const STAT_FMT_VER_PATCH: i32 = 0;
const STAT_FMT_VER_PFX: &str = "obinary ";

pub struct CSeqMaskerOstatOptBin {
    o: SOstatOpt,
    /// flag to include the bit array optimization
    use_ba: bool,
}

impl CSeqMaskerOstatOptBin {
    pub fn format_version() -> CSeqMaskerVersion {
        CSeqMaskerVersion::new(STAT_FMT_COMPONENT_NAME, STAT_FMT_VER_MAJOR, STAT_FMT_VER_MINOR, STAT_FMT_VER_PATCH, STAT_FMT_VER_PFX)
    }

    pub fn new(name: &string, sz: u16, arg_use_ba: bool, metadata: &string) -> Self {
        CSeqMaskerOstatOptBin { o: SOstatOpt::new(CNcbiOstream::ofstream(name), sz, metadata.clone()), use_ba: arg_use_ba }
    }

    pub fn new_stream(os: CNcbiOstream, sz: u16, arg_use_ba: bool, metadata: &string) -> Self {
        CSeqMaskerOstatOptBin { o: SOstatOpt::new(os, sz, metadata.clone()), use_ba: arg_use_ba }
    }

    fn write_word(&self, word: u32) {
        self.o.b.out_stream.write(word.to_ne_bytes());
    }
}

impl CSeqMaskerOstat for CSeqMaskerOstatOptBin {
    fn base(&self) -> &SOstat {
        &self.o.b
    }

    fn base_mut(&mut self) -> &mut SOstat {
        &mut self.o.b
    }

    fn get_stat_fmt_version(&self) -> CSeqMaskerVersion {
        Self::format_version()
    }

    fn do_set_unit_size(&mut self, us: u32) {
        self.o.do_set_unit_size(us);
    }

    fn do_set_unit_count(&mut self, unit: u32, count: u32) -> Result<(), CException> {
        self.o.do_set_unit_count(unit, count);
        Ok(())
    }

    fn do_finalize(&mut self) -> Result<(), CException> {
        self.opt_do_finalize()
    }
}

impl CSeqMaskerOstatOpt for CSeqMaskerOstatOptBin {
    fn opt(&self) -> &SOstatOpt {
        &self.o
    }

    fn write_out(&self, p: &params) {
        let out_stream = &self.o.b.out_stream;
        self.write_word(3);
        self.write_bin_metadata(out_stream);

        if self.use_ba {
            self.write_word(2);
        } else {
            self.write_word(1);
        }

        self.write_word(self.o.unit_size() as u32);
        self.write_word(p.M);
        self.write_word(p.k as u32);
        self.write_word(p.roff as u32);
        self.write_word(p.bc as u32);

        for v in self.o.get_params() {
            self.write_word(*v);
        }

        if self.use_ba {
            let total: u64 = if self.o.unit_size() == 16 { 0x100000000 } else { 1 << (2 * self.o.unit_size()) };
            let size = (total / 32) as usize;
            self.write_word(1);
            out_stream.write(unsafe { std::slice::from_raw_parts(p.cba[..size].as_ptr().cast::<u8>(), size * 4) });
        }

        let sz = (1u64 << p.k) as usize;
        out_stream.write(unsafe { std::slice::from_raw_parts(p.ht[..sz].as_ptr().cast::<u8>(), sz * 4) });
        out_stream.write(unsafe { std::slice::from_raw_parts(p.vt[..p.M as usize].as_ptr().cast::<u8>(), p.M as usize * 2) });
        out_stream.flush();
    }
}
