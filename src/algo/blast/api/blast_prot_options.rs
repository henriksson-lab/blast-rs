//! algo/blast/api/blast_prot_options: options of protein searches.
use crate::algo::blast::core::c_array::CText;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::core::ncbi_std::INT2_MAX;
use ncbi_toolkit::objects::seqloc::eNa_strand_unknown;
use core::ffi::CStr;

OPTIONS_HANDLE! {
    /// Handle to the protein-protein options to the BLAST algorithm.
    ///
    /// Adapter class for protein-protein BLAST comparisons.
    /// Exposes an interface to allow manipulation the options that are relevant to
    /// this type of search.
    CBlastProteinOptionsHandle: CBlastOptionsHandle {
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

OPTIONS_ACCESS! { CBlastProteinOptionsHandle {
    get_word_threshold set_word_threshold f64;
    get_x_dropoff set_x_dropoff f64;
    get_seg_filtering set_seg_filtering bool;
    get_seg_filtering_window set_seg_filtering_window i32;
    get_seg_filtering_locut set_seg_filtering_locut f64;
    get_seg_filtering_hicut set_seg_filtering_hicut f64;
    get_gap_opening_cost set_gap_opening_cost i32;
    get_gap_extension_cost set_gap_extension_cost i32;
    get_chaining set_chaining bool;
} }

impl CBlastProteinOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastOptionsHandle::new(locality));
        retval.set_defaults()?;
        retval.m_Opts.set_program(eBlastp)?;
        Ok(retval)
    }

    /// Returns WordSize
    pub fn get_word_size(&self) -> i32 {
        self.m_Opts.get_word_size()
    }

    /// Sets WordSize, with the word threshold and the kind of lookup table that go with it
    pub fn set_word_size(&self, ws: i32) -> Result<(), CException> {
        self.m_Opts.set_word_size(ws)?;
        self.m_Opts.set_word_threshold(match ws {
            3 => BLAST_WORD_THRESHOLD_BLASTP.into(),
            5 => BLAST_WORD_THRESHOLD_BLASTP_FAST.into(),
            6 => BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_6.into(),
            7 => BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_7,
            _ => BLAST_WORD_THRESHOLD_BLASTP.into(),
        })?;
        if ws > 4 {
            self.m_Opts.set_lookup_table_type(eCompressedAaLookupTable)
        } else {
            self.m_Opts.set_lookup_table_type(eAaLookupTable)
        }
    }

    pub fn get_matrix_name(&self) -> Option<CText> {
        self.m_Opts.get_matrix_name()
    }

    pub fn set_matrix_name(&self, matrix: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_matrix_name(matrix)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastp", "plain");
        Ok(())
    }

    pub(super) fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_lookup_table_type(eAaLookupTable)?;
        self.set_word_size(BLAST_WORDSIZE_PROT)?;
        self.set_word_threshold(BLAST_WORD_THRESHOLD_BLASTP.into())
    }

    pub(super) fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.set_seg_filtering(true)?;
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
        self.m_Opts.set_gap_traceback_algorithm(eDynProgTbck)
    }

    pub(super) fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_matrix_name(Some(BLAST_DEFAULT_MATRIX))?; // BLOSUM62
        self.set_gap_opening_cost(BLAST_GAP_OPEN_PROT)?;
        self.set_gap_extension_cost(BLAST_GAP_EXTN_PROT)?;
        self.set_gapped_mode(true)?;
        // set out-of-frame options to invalid? values
        self.m_Opts.set_out_of_frame_mode(false)?;
        self.m_Opts.set_frame_shift_penalty(INT2_MAX as i32)
    }

    pub(super) fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        self.set_hitlist_size(500)?;
        self.set_evalue_threshold(BLAST_EXPECT_VALUE)?;
        self.set_min_diag_separation(0)?;
        self.set_percent_identity(0.0)?;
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
