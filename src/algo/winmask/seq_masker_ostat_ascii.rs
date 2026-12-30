//! algo/winmask/seq_masker_ostat_ascii: writes unit counts in the simple text format
use super::seq_masker_ostat::{CSeqMaskerOstat, PARAMS, SOstat};
use super::seq_masker_version::CSeqMaskerVersion;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

const STAT_FMT_COMPONENT_NAME: &str = "windowmasker-statistics-format-version";
const STAT_FMT_VER_MAJOR: i32 = 1;
const STAT_FMT_VER_MINOR: i32 = 1;
const STAT_FMT_VER_PATCH: i32 = 0;
const STAT_FMT_VER_PFX: &str = "ascii ";

pub struct CSeqMaskerOstatAsciiException;
impl CSeqMaskerOstatAsciiException {
    /// Units don't come in the right order
    pub const eBadOrder: i32 = 0;
}

pub struct CSeqMaskerOstatAscii {
    b: SOstat,
    comments: Vec<string>,
}

impl CSeqMaskerOstatAscii {
    pub fn format_version() -> CSeqMaskerVersion {
        CSeqMaskerVersion::new(STAT_FMT_COMPONENT_NAME, STAT_FMT_VER_MAJOR, STAT_FMT_VER_MINOR, STAT_FMT_VER_PATCH, STAT_FMT_VER_PFX)
    }

    /// Writes to a file, or to standard output if the name is empty.
    pub fn new(name: &string, metadata: &string) -> Self {
        CSeqMaskerOstatAscii { b: SOstat::new(if name.is_empty() { CNcbiOstream::cout().clone() } else { CNcbiOstream::ofstream(name) }, metadata.clone()), comments: vec![] }
    }

    pub fn new_stream(os: CNcbiOstream, metadata: &string) -> Self {
        CSeqMaskerOstatAscii { b: SOstat::new(os, metadata.clone()), comments: vec![] }
    }
}

impl CSeqMaskerOstat for CSeqMaskerOstatAscii {
    fn base(&self) -> &SOstat {
        &self.b
    }

    fn base_mut(&mut self) -> &mut SOstat {
        &mut self.b
    }

    fn get_stat_fmt_version(&self) -> CSeqMaskerVersion {
        Self::format_version()
    }

    fn do_set_unit_count(&mut self, unit: u32, count: u32) -> Result<(), CException> {
        static punit: AtomicU32 = AtomicU32::new(0);

        if unit != 0 && unit <= punit.load(Relaxed) {
            NCBI_THROW!(CSeqMaskerOstatAsciiException, eBadOrder = "bad unit order", format!("current unit {unit:x}; previous unit {:x}", punit.load(Relaxed)));
        }

        self.b.counts.push((unit, count));
        punit.store(unit, Relaxed);
        Ok(())
    }

    fn do_set_comment(&mut self, msg: &string) {
        self.comments.push(msg.clone());
    }

    fn do_finalize(&mut self) -> Result<(), CException> {
        let out_stream = &self.b.out_stream;
        out_stream.write(self.format_metadata());
        out_stream.write(format!("{}\n", self.b.unit_size));
        for (unit, count) in &self.b.counts {
            out_stream.write(format!("{unit:x} {count}\n"));
        }
        out_stream.write("\n");
        for comment in &self.comments {
            out_stream.write(STR!("#", comment, "\n"));
        }
        out_stream.write("\n");
        out_stream.write(format!(">{} {}\n", PARAMS[0], self.b.pvalues[0]));
        out_stream.write(format!(">{} {}\n", PARAMS[1], self.b.pvalues[1]));
        out_stream.write(format!(">{} {}\n", PARAMS[2], self.b.pvalues[2]));
        out_stream.write(format!(">{} {}\n", PARAMS[3], self.b.pvalues[3]));
        out_stream.write("\n");
        out_stream.flush();
        Ok(())
    }
}
