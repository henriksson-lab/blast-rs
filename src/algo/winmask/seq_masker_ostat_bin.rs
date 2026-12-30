//! algo/winmask/seq_masker_ostat_bin: writes unit counts in the simple binary format
use super::seq_masker_ostat::{CSeqMaskerOstat, SOstat};
use super::seq_masker_version::CSeqMaskerVersion;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;

const STAT_FMT_COMPONENT_NAME: &str = "windowmasker-statistics-format-version";
const STAT_FMT_VER_MAJOR: i32 = 1;
const STAT_FMT_VER_MINOR: i32 = 1;
const STAT_FMT_VER_PATCH: i32 = 0;
const STAT_FMT_VER_PFX: &str = "binary ";

pub struct CSeqMaskerOstatBin {
    b: SOstat,
}

impl CSeqMaskerOstatBin {
    pub fn format_version() -> CSeqMaskerVersion {
        CSeqMaskerVersion::new(STAT_FMT_COMPONENT_NAME, STAT_FMT_VER_MAJOR, STAT_FMT_VER_MINOR, STAT_FMT_VER_PATCH, STAT_FMT_VER_PFX)
    }

    pub fn new(name: &string, metadata: &string) -> Self {
        CSeqMaskerOstatBin { b: SOstat::new(CNcbiOstream::ofstream(name), metadata.clone()) }
    }

    /// Unlike the other this writes a word with 0 first, so the counts that are written to standard output can't be read again.
    pub fn new_stream(os: CNcbiOstream, metadata: &string) -> Self {
        let r = CSeqMaskerOstatBin { b: SOstat::new(os, metadata.clone()) };
        r.write_word(0);
        r
    }

    fn write_word(&self, word: u32) {
        self.b.out_stream.write(word.to_ne_bytes());
    }
}

impl CSeqMaskerOstat for CSeqMaskerOstatBin {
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
        self.b.counts.push((unit, count));
        Ok(())
    }

    fn do_finalize(&mut self) -> Result<(), CException> {
        self.write_word(3);
        self.write_bin_metadata(&self.b.out_stream);
        self.write_word(0);
        self.write_word(self.b.unit_size as u32);
        for (unit, count) in &self.b.counts {
            self.write_word(*unit);
            self.write_word(*count);
        }
        for i in &self.b.pvalues {
            self.write_word(*i);
        }
        self.b.out_stream.flush();
        Ok(())
    }
}
