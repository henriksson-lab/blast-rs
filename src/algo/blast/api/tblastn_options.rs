//! algo/blast/api/tblastn_options: options of tblastn.
use super::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::composition_adjustment::composition_constants::*;

OPTIONS_HANDLE! {
    /// Handle to the protein-translated nucleotide options to the BLAST algorithm.
    CTBlastnOptionsHandle: CBlastAdvancedProteinOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_lookup_table_defaults = set_lookup_table_defaults_impl,
        set_scoring_options_defaults = set_scoring_options_defaults_impl,
        set_hit_saving_options_defaults = set_hit_saving_options_defaults_impl,
        set_subject_sequence_options_defaults = set_subject_sequence_options_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
    }
}

OPTIONS_ACCESS! { CTBlastnOptionsHandle {
    get_out_of_frame_mode set_out_of_frame_mode bool;
    get_frame_shift_penalty set_frame_shift_penalty i32;
    get_longest_intron_length set_longest_intron_length i32;
    get_db_genetic_code set_db_genetic_code i32;
} }

impl CTBlastnOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastAdvancedProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eTblastn)?;
        Ok(retval)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("tblastn", "plain");
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_lookup_table_defaults_impl(self)?;
        self.set_word_threshold(BLAST_WORD_THRESHOLD_TBLASTN.into())
    }

    fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_scoring_options_defaults_impl(self)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_hit_saving_options_defaults_impl(self)?;
        self.m_Opts.set_sum_statistics_mode(true)
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_gapped_extension_defaults_impl(self)?;
        self.m_Opts.set_composition_based_stats(eCompositionMatrixAdjust)?; // now enabled by default
        self.m_Opts.set_smith_waterman_mode(false)
    }

    fn set_subject_sequence_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_db_genetic_code(BLAST_GENETIC_CODE)
    }
}
