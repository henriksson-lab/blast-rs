//! algo/blast/api/blast_nucl_options: options of blastn and megablast.
use crate::algo::blast::core::c_array::CText;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::core::ncbi_std::INT2_MAX;
use ncbi_toolkit::objects::seqloc::{ENa_strand, eNa_strand_both};
use core::ffi::CStr;

OPTIONS_HANDLE! {
    /// Handle to the nucleotide-nucleotide options to the BLAST algorithm.
    ///
    /// Adapter class for nucleotide-nucleotide BLAST comparisons.
    /// Exposes an interface to allow manipulation the options that are relevant to
    /// this type of search.
    CBlastNucleotideOptionsHandle: CBlastOptionsHandle {
        set_defaults = set_defaults_impl,
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_lookup_table_defaults = set_lookup_table_defaults_impl,
        set_mb_lookup_table_defaults = set_mb_lookup_table_defaults_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_initial_word_options_defaults = set_initial_word_options_defaults_impl,
        set_mb_initial_word_options_defaults = set_mb_initial_word_options_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
        set_mb_gapped_extension_defaults = set_mb_gapped_extension_defaults_impl,
        set_scoring_options_defaults = set_scoring_options_defaults_impl,
        set_mb_scoring_options_defaults = set_mb_scoring_options_defaults_impl,
        set_hit_saving_options_defaults = set_hit_saving_options_defaults_impl,
        set_mb_hit_saving_options_defaults = set_mb_hit_saving_options_defaults_impl,
        set_effective_lengths_options_defaults = set_effective_lengths_options_defaults_impl,
        set_subject_sequence_options_defaults = set_subject_sequence_options_defaults_impl,
    }
}

OPTIONS_ACCESS! { CBlastNucleotideOptionsHandle {
    get_lookup_table_type set_lookup_table_type ELookupTableType;
    get_word_size set_word_size i32;
    get_strand_option set_strand_option ENa_strand;
    get_dust_filtering set_dust_filtering bool;
    get_dust_filtering_level set_dust_filtering_level i32;
    get_dust_filtering_window set_dust_filtering_window i32;
    get_dust_filtering_linker set_dust_filtering_linker i32;
    get_repeat_filtering set_repeat_filtering bool;
    get_window_masker_tax_id set_window_masker_tax_id i32;
    get_x_dropoff set_x_dropoff f64;
    get_gap_extn_algorithm set_gap_extn_algorithm EBlastPrelimGapExt;
    get_gap_traceback_algorithm set_gap_traceback_algorithm EBlastTbackExt;
    get_match_reward set_match_reward i32;
    get_mismatch_penalty set_mismatch_penalty i32;
    get_gap_opening_cost set_gap_opening_cost i32;
    get_gap_extension_cost set_gap_extension_cost i32;
} }

impl CBlastNucleotideOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastOptionsHandle::new(locality));
        retval.set_defaults()?;
        Ok(retval)
    }

    pub fn get_repeat_filtering_db(&self) -> Option<CText> {
        self.m_Opts.get_repeat_filtering_db()
    }

    pub fn set_repeat_filtering_db(&self, db: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_repeat_filtering_db(db)
    }

    pub fn get_window_masker_database(&self) -> Option<CText> {
        self.m_Opts.get_window_masker_database()
    }

    pub fn set_window_masker_database(&self, db: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_window_masker_database(db)
    }

    pub fn get_matrix_name(&self) -> Option<CText> {
        self.m_Opts.get_matrix_name()
    }

    pub fn set_matrix_name(&self, matrix: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_matrix_name(matrix)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastn", "megablast");
        Ok(())
    }

    /// Sets Defaults
    fn set_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.set_traditional_megablast_defaults()?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    /// Sets TraditionalBlastnDefaults
    pub fn set_traditional_blastn_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.m_Opts.set_remote_program_and_service_blast3("blastn", "plain");
        self.m_Opts.set_program(eBlastn)?;

        if self.m_Opts.get_locality() == EAPILocality::eRemote {
            return Ok(());
        }

        self.set_query_option_defaults()?;
        self.set_lookup_table_defaults()?;
        // NB: Initial word defaults must be set after lookup table defaults,
        // because default scanning stride depends on the lookup table type.
        self.set_initial_word_options_defaults()?;
        self.set_gapped_extension_defaults()?;
        self.set_scoring_options_defaults()?;
        self.set_hit_saving_options_defaults()?;
        self.set_effective_lengths_options_defaults()?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    /// Sets VecScreenDefaults. Like the original, it stays in the mode for setting defaults.
    pub fn set_vec_screen_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.m_Opts.set_remote_program_and_service_blast3("blastn", "vecscreen");
        self.m_Opts.set_program(eVecScreen)?;

        if self.m_Opts.get_locality() == EAPILocality::eRemote {
            return Ok(());
        }

        self.m_Opts.set_gap_opening_cost(3)?;
        self.m_Opts.set_gap_extension_cost(3)?;
        self.m_Opts.set_mask_at_hash(true)?;
        self.m_Opts.set_dust_filtering(true)?;
        self.m_Opts.set_match_reward(1)?;
        self.m_Opts.set_mismatch_penalty(-5)?;
        self.m_Opts.set_evalue_threshold(700.0)?;
        self.m_Opts.set_effective_search_space(1.75e12 as i64)
    }

    /// Sets TraditionalMegablastDefaults
    pub fn set_traditional_megablast_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.m_Opts.set_remote_program_and_service_blast3("blastn", "megablast");
        self.m_Opts.set_program(eMegablast)?;

        if self.m_Opts.get_locality() == EAPILocality::eRemote {
            return Ok(());
        }

        self.set_query_option_defaults()?;
        self.set_mb_lookup_table_defaults()?;
        // NB: Initial word defaults must be set after lookup table defaults,
        // because default scanning stride depends on the lookup table type.
        self.set_mb_initial_word_options_defaults()?;
        self.set_mb_gapped_extension_defaults()?;
        self.set_mb_scoring_options_defaults()?;
        self.set_mb_hit_saving_options_defaults()?;
        self.set_effective_lengths_options_defaults()?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        self.set_lookup_table_type(eNaLookupTable)?;
        self.set_word_size(BLAST_WORDSIZE_NUCL)?;
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_BLASTN.into())?;

        self.m_Opts.set_lookup_table_stride(0)
    }

    pub(super) fn set_mb_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        self.set_lookup_table_type(eMBLookupTable)?;
        self.set_word_size(BLAST_WORDSIZE_MEGABLAST)?;
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_MEGABLAST.into())?;

        self.m_Opts.set_lookup_table_stride(0)
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.set_dust_filtering(true)?;
        // Masking is used for tabu search only.
        self.set_mask_at_hash(true)?;
        self.set_strand_option(eNa_strand_both)
    }

    fn set_initial_word_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_x_dropoff(BLAST_UNGAPPED_X_DROPOFF_NUCL.into())?;
        self.set_window_size(BLAST_WINDOW_SIZE_NUCL)?;
        self.set_off_diagonal_range(BLAST_SCAN_RANGE_NUCL)
    }

    fn set_mb_initial_word_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_window_size(BLAST_WINDOW_SIZE_NUCL)
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        self.set_gap_x_dropoff(BLAST_GAP_X_DROPOFF_NUCL.into())?;
        self.set_gap_x_dropoff_final(BLAST_GAP_X_DROPOFF_FINAL_NUCL.into())?;
        self.set_gap_trigger(BLAST_GAP_TRIGGER_NUCL)?;
        self.set_gap_extn_algorithm(eDynProgScoreOnly)?;
        self.set_gap_traceback_algorithm(eDynProgTbck)
    }

    fn set_mb_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        self.set_gap_x_dropoff(BLAST_GAP_X_DROPOFF_GREEDY.into())?;
        self.set_gap_x_dropoff_final(BLAST_GAP_X_DROPOFF_FINAL_NUCL.into())?;
        self.set_gap_trigger(BLAST_GAP_TRIGGER_NUCL)?;
        self.set_gap_extn_algorithm(eGreedyScoreOnly)?;
        self.set_gap_traceback_algorithm(eGreedyTbck)
    }

    pub(super) fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_matrix_name(None)?;
        self.set_gap_opening_cost(BLAST_GAP_OPEN_NUCL)?;
        self.set_gap_extension_cost(BLAST_GAP_EXTN_NUCL)?;
        self.set_match_reward(2)?;
        self.set_mismatch_penalty(-3)?;
        self.set_gapped_mode(true)?;
        // Complexity adjusted scoring for RepeatMasker. -RMH-
        self.set_complexity_adj_mode(false)?;

        // set out-of-frame options to invalid? values
        self.m_Opts.set_out_of_frame_mode(false)?;
        self.m_Opts.set_frame_shift_penalty(INT2_MAX as i32)
    }

    fn set_mb_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_matrix_name(None)?;
        self.set_gap_opening_cost(BLAST_GAP_OPEN_MEGABLAST)?;
        self.set_gap_extension_cost(BLAST_GAP_EXTN_MEGABLAST)?;
        self.set_match_reward(1)?;
        self.set_mismatch_penalty(-2)?;
        self.set_gapped_mode(true)?;
        // Complexity adjusted scoring for RepeatMasker. -RMH-
        self.set_complexity_adj_mode(false)?;

        // set out-of-frame options to invalid? values
        self.m_Opts.set_out_of_frame_mode(false)?;
        self.m_Opts.set_frame_shift_penalty(INT2_MAX as i32)
    }

    /// Both variants differ only in the diagonal separation.
    fn x_set_hit_saving_options_defaults(&self, min_diag_separation: i32) -> Result<(), CException> {
        self.set_hitlist_size(500)?;
        self.set_evalue_threshold(BLAST_EXPECT_VALUE)?;
        self.set_percent_identity(0.0)?;
        // set some default here, allow INT4MAX to mean infinity
        self.set_max_num_hsp_per_sequence(0)?;
        self.set_max_hsps_per_subject(0)?;
        self.set_min_diag_separation(min_diag_separation)?;
        // Default is to turn off masklevel filtering. -RMH-
        self.set_mask_level(101)?;
        self.set_cutoff_score(0)?; // will be calculated based on evalue threshold, effective lengths and Karlin-Altschul params in BLAST_Cutoffs_simple and passed to the engine in the params structure
        self.set_low_score_perc(0.0)?;
        self.set_query_cov_hsp_perc(0.0)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        self.x_set_hit_saving_options_defaults(50)
    }

    fn set_mb_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        self.x_set_hit_saving_options_defaults(6)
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
