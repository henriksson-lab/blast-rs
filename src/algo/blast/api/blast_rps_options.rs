//! algo/blast/api/blast_rps_options: options of rpsblast.
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::composition_adjustment::composition_constants::*;
use crate::algo::blast::core::ncbi_std::INT2_MAX;
use ncbi_toolkit::objects::seqloc::eNa_strand_unknown;

OPTIONS_HANDLE! {
    /// Handle to the rpsblast options to the BLAST algorithm.
    CBlastRPSOptionsHandle: CBlastOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_lookup_table_defaults = set_lookup_table_defaults_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_initial_word_options_defaults = set_initial_word_options_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
        set_scoring_options_defaults = set_scoring_options_defaults_impl,
        set_hit_saving_options_defaults = set_hit_saving_options_defaults_impl,
        set_effective_lengths_options_defaults = set_effective_lengths_options_defaults_impl,
        set_subject_sequence_options_defaults = set_subject_sequence_options_defaults_impl,
    }
}

OPTIONS_ACCESS! { CBlastRPSOptionsHandle {
    get_x_dropoff set_x_dropoff f64;
    get_seg_filtering set_seg_filtering bool;
    get_seg_filtering_window set_seg_filtering_window i32;
    get_seg_filtering_locut set_seg_filtering_locut f64;
    get_seg_filtering_hicut set_seg_filtering_hicut f64;
} }

impl CBlastRPSOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastOptionsHandle::new(locality));
        retval.set_defaults()?;
        retval.m_Opts.set_program(eRPSBlast)?;
        Ok(retval)
    }

    pub fn get_word_threshold(&self) -> f64 {
        self.m_Opts.get_word_threshold()
    }

    pub fn get_word_size(&self) -> i32 {
        self.m_Opts.get_word_size()
    }

    /// Get composition based adjustment mode
    pub fn get_composition_based_stats(&self) -> bool {
        self.m_Opts.get_composition_based_stats() != eNoCompositionBasedStats
    }

    /// Set composition based adjustment mode
    pub fn set_composition_based_stats(&self, mode: bool) -> Result<(), CException> {
        self.m_Opts.set_composition_based_stats(if mode { eCompositionBasedStats } else { eNoCompositionBasedStats })
    }

    pub fn get_gap_opening_cost(&self) -> i32 {
        self.m_Opts.get_gap_opening_cost()
    }

    pub fn get_gap_extension_cost(&self) -> i32 {
        self.m_Opts.get_gap_extension_cost()
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastp", "rpsblast");
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_lookup_table_type(eRPSLookupTable)
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.set_seg_filtering(false)?;
        self.m_Opts.set_strand_option(eNa_strand_unknown)
    }

    fn set_initial_word_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_x_dropoff(BLAST_UNGAPPED_X_DROPOFF_PROT.into())?;
        self.set_window_size(BLAST_WINDOW_SIZE_PROT)
    }

    pub(super) fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        self.set_gap_x_dropoff(BLAST_GAP_X_DROPOFF_PROT.into())?;
        self.set_gap_x_dropoff_final(BLAST_GAP_X_DROPOFF_FINAL_PROT.into())?;
        self.set_gap_trigger(BLAST_GAP_TRIGGER_PROT)?;
        self.m_Opts.set_gap_extn_algorithm(eDynProgScoreOnly)?;
        self.m_Opts.set_gap_traceback_algorithm(eDynProgTbck)?;
        self.set_composition_based_stats(true)
    }

    fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_gapped_mode(true)?;
        // set out-of-frame options to invalid? values
        self.m_Opts.set_out_of_frame_mode(false)?;
        self.m_Opts.set_frame_shift_penalty(INT2_MAX as i32)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_hitlist_size(500)?;
        self.set_evalue_threshold(BLAST_EXPECT_VALUE)?;
        self.set_min_diag_separation(0)?;
        self.set_percent_identity(0.0)?;
        self.m_Opts.set_sum_statistics_mode(false)?;
        // set some default here, allow INT4MAX to mean infinity
        self.set_max_num_hsp_per_sequence(0)?;
        self.set_max_hsps_per_subject(0)?;
        self.set_cutoff_score(0)?; // will be calculated based on evalue threshold
        self.set_query_cov_hsp_perc(0.0)
    }

    fn set_effective_lengths_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_db_length(0)?;
        self.set_db_seq_num(0)?;
        self.set_effective_search_space(0)
    }

    fn set_subject_sequence_options_defaults_impl(&self) -> Result<(), CException> {
        Ok(())
    }
}
