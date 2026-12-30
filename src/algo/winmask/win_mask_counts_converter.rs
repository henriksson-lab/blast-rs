//! algo/winmask/win_mask_counts_converter: converts unit counts from one format to another
use super::seq_masker_istat::CSeqMaskerIstat;
use super::seq_masker_istat_factory::CSeqMaskerIstatFactory;
use super::seq_masker_ostat_factory::CSeqMaskerOstatFactory;
use super::seq_masker_util::reverse_complement;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Error, log_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;

pub struct Exception;
impl Exception {
    /// Wrong argument
    pub const eBadOption: i32 = 0;
}

pub struct CWinMaskCountsConverter {
    /// input unit counts container
    istat: Box<dyn CSeqMaskerIstat>,
    /// output file name
    ofname: string,
    /// output format
    oformat: string,
    /// output stream; None to write to the file
    os: Option<CNcbiOstream>,
    /// metadata string for the output
    metadata: string,
}

impl CWinMaskCountsConverter {
    pub fn new(input_fname: &string, output_fname: &string, counts_oformat: &string, metadata: &string) -> Result<Self, CException> {
        if input_fname == b"-" {
            NCBI_THROW!(Exception, eBadOption = "argument error", "input file name must be non-empty");
        }

        if output_fname == b"-" {
            NCBI_THROW!(Exception, eBadOption = "argument error", "output file name must be non-empty");
        }

        log_post(eDiag_Error, b"reading counts...");
        let istat = CSeqMaskerIstatFactory::create(input_fname, 0, 0, 0, 0, 0, 0, true, -1.0, -1.0, -1.0, -1.0)?;
        Ok(CWinMaskCountsConverter { istat, ofname: output_fname.clone(), oformat: counts_oformat.clone(), os: None, metadata: metadata.clone() })
    }

    pub fn new_stream(input_fname: &string, out_stream: CNcbiOstream, counts_oformat: &string, metadata: &string) -> Result<Self, CException> {
        if input_fname == b"-" {
            NCBI_THROW!(Exception, eBadOption = "argument error", "input file name must be non-empty");
        }

        log_post(eDiag_Error, b"reading counts...");
        let istat = CSeqMaskerIstatFactory::create(input_fname, 0, 0, 0, 0, 0, 0, true, -1.0, -1.0, -1.0, -1.0)?;
        Ok(CWinMaskCountsConverter { istat, ofname: string::new(), oformat: counts_oformat.clone(), os: Some(out_stream), metadata: metadata.clone() })
    }

    /// `operator()`: do the conversion; the result is the exit code.
    pub fn convert(&self) -> Result<i32, CException> {
        let mut md = &self.metadata;

        if md.is_empty() {
            md = self.istat.base().get_metadata();
        }

        let mut ostat = match &self.os {
            None => CSeqMaskerOstatFactory::create(&self.oformat, &self.ofname, true, md)?,
            Some(os) => CSeqMaskerOstatFactory::create_stream(&self.oformat, os.clone(), true, md)?,
        };

        let unit_size = self.istat.unit_size();
        ostat.set_unit_size(unit_size)?;
        let num_units: u64 = if unit_size < 16 { 1 << (2 * unit_size) } else { 0x100000000 };
        log_post(eDiag_Error, b"converting counts...");

        for i in 0..num_units {
            let ri = reverse_complement(i as u32, unit_size);

            if i <= ri as u64 {
                let count = self.istat.trueat(i as u32)?;

                if count != 0 {
                    ostat.set_unit_count(i as u32, count)?;
                }
            }
        }

        log_post(eDiag_Error, b"converting parameters...");
        let istat = self.istat.base();
        let t_low = istat.get_min_count();
        let t_extend = istat.get_textend();
        let t_threshold = istat.get_threshold();
        let t_high = istat.get_max_count();
        ostat.set_param(b"t_low      ", t_low)?;
        ostat.set_param(b"t_extend   ", t_extend)?;
        ostat.set_param(b"t_threshold", t_threshold)?;
        ostat.set_param(b"t_high     ", t_high)?;
        log_post(eDiag_Error, b"final processing...");
        ostat.set_stat_algo_version(istat.get_stat_algo_version().clone());

        if !istat.get_count_map().is_empty() {
            let max_count = istat.get_max_map_count();
            let cm = istat.get_count_map();
            ostat.set_max_count(max_count);
            for i in 0..=max_count {
                ostat.set_count(i, cm[i as usize]);
            }
        }

        ostat.finalize()?;
        Ok(0)
    }
}
