//! algo/blast/api/tblastx_options: options of tblastx.
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use ncbi_toolkit::objects::seqloc::{ENa_strand, eNa_strand_both};

OPTIONS_HANDLE! {
    /// Handle to the translated nucleotide-translated nucleotide options to the BLAST algorithm.
    CTBlastxOptionsHandle: CBlastProteinOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_lookup_table_defaults = set_lookup_table_defaults_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
        set_scoring_options_defaults = set_scoring_options_defaults_impl,
        set_hit_saving_options_defaults = set_hit_saving_options_defaults_impl,
        set_subject_sequence_options_defaults = set_subject_sequence_options_defaults_impl,
    }
}

OPTIONS_ACCESS! { CTBlastxOptionsHandle {
    get_strand_option set_strand_option ENa_strand;
    get_db_genetic_code set_db_genetic_code i32;
    get_query_genetic_code set_query_genetic_code i32;
} }

impl CTBlastxOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eTblastx)?;
        Ok(retval)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("tblastx", "plain");
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_lookup_table_defaults_impl(self)?;
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_TBLASTX.into())
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_query_option_defaults_impl(self)?;
        self.m_Opts.set_strand_option(eNa_strand_both)?;
        self.m_Opts.set_query_genetic_code(BLAST_GENETIC_CODE)
    }

    fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_scoring_options_defaults_impl(self)?;
        self.m_Opts.set_gapped_mode(false)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_hit_saving_options_defaults_impl(self)?;
        self.m_Opts.set_sum_statistics_mode(true)
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_gapped_extension_defaults_impl(self)?;
        // Tblastx is ungapped only.
        self.m_Opts.set_gap_x_dropoff(BLAST_GAP_X_DROPOFF_TBLASTX.into())?;
        self.m_Opts.set_gap_x_dropoff_final(BLAST_GAP_X_DROPOFF_FINAL_TBLASTX.into())
    }

    fn set_subject_sequence_options_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_db_genetic_code(BLAST_GENETIC_CODE)
    }
}
