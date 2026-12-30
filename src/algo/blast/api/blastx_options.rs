//! algo/blast/api/blastx_options: options of blastx.
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::composition_adjustment::composition_constants::*;
use ncbi_toolkit::objects::seqloc::{ENa_strand, eNa_strand_both};

OPTIONS_HANDLE! {
    /// Handle to the translated nucleotide-protein options to the BLAST algorithm.
    CBlastxOptionsHandle: CBlastProteinOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_lookup_table_defaults = set_lookup_table_defaults_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_scoring_options_defaults = set_scoring_options_defaults_impl,
        set_hit_saving_options_defaults = set_hit_saving_options_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
    }
}

OPTIONS_ACCESS! { CBlastxOptionsHandle {
    get_strand_option set_strand_option ENa_strand;
    get_query_genetic_code set_query_genetic_code i32;
    get_out_of_frame_mode set_out_of_frame_mode bool;
    get_frame_shift_penalty set_frame_shift_penalty i32;
    get_longest_intron_length set_longest_intron_length i32;
    get_composition_based_stats set_composition_based_stats ECompoAdjustModes;
    get_smith_waterman_mode set_smith_waterman_mode bool;
} }

impl CBlastxOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eBlastx)?;
        Ok(retval)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastx", "plain");
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_lookup_table_defaults_impl(self)?;
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_BLASTX.into())
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_query_option_defaults_impl(self)?;
        self.m_Opts.set_strand_option(eNa_strand_both)?;
        self.m_Opts.set_query_genetic_code(BLAST_GENETIC_CODE)?;
        self.set_seg_filtering(false) // disable SEG filtering because of eCompositionMatrixAdjust mode
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_gapped_extension_defaults_impl(self)?;
        self.m_Opts.set_composition_based_stats(eCompositionMatrixAdjust)?;
        self.m_Opts.set_smith_waterman_mode(false)?;
        debug_assert!(!self.m_Opts.get_seg_filtering());
        Ok(())
    }

    fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_scoring_options_defaults_impl(self)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_hit_saving_options_defaults_impl(self)?;
        self.m_Opts.set_sum_statistics_mode(true)
    }
}
