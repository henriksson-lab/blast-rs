//! algo/winmask/seq_masker_ostat_opt_ascii: writes unit counts in the optimized text format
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
const STAT_FMT_VER_PFX: &str = "oascii ";

pub struct CSeqMaskerOstatOptAscii {
    o: SOstatOpt,
}

impl CSeqMaskerOstatOptAscii {
    pub fn format_version() -> CSeqMaskerVersion {
        CSeqMaskerVersion::new(STAT_FMT_COMPONENT_NAME, STAT_FMT_VER_MAJOR, STAT_FMT_VER_MINOR, STAT_FMT_VER_PATCH, STAT_FMT_VER_PFX)
    }

    pub fn new(name: &string, sz: u16, metadata: &string) -> Self {
        CSeqMaskerOstatOptAscii { o: SOstatOpt::new(CNcbiOstream::ofstream(name), sz, metadata.clone()) }
    }

    pub fn new_stream(os: CNcbiOstream, sz: u16, metadata: &string) -> Self {
        CSeqMaskerOstatOptAscii { o: SOstatOpt::new(os, sz, metadata.clone()) }
    }
}

impl CSeqMaskerOstat for CSeqMaskerOstatOptAscii {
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

impl CSeqMaskerOstatOpt for CSeqMaskerOstatOptAscii {
    fn opt(&self) -> &SOstatOpt {
        &self.o
    }

    fn write_out(&self, p: &params) {
        let out_stream = &self.o.b.out_stream;
        out_stream.write(self.format_metadata());
        out_stream.write("AAAA\n");

        out_stream.write(format!("{}\n", self.o.unit_size()));
        out_stream.write(format!("{} {} {} {}\n", p.M, p.k, p.roff, p.bc));

        for v in self.o.get_params() {
            out_stream.write(format!("{v}\n"));
        }

        let sz = (1u64 << p.k) as usize;
        for v in &p.ht[..sz] {
            out_stream.write(format!("{v}\n"));
        }

        for v in &p.vt[..p.M as usize] {
            out_stream.write(format!("{v}\n"));
        }

        out_stream.flush();
    }
}
