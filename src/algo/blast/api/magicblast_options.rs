//! algo/blast/api/magicblast_options: options of Magic-BLAST.
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::core::ncbi_std::{INT2_MAX, INT4_MAX};
use ncbi_toolkit::objects::seqloc::eNa_strand_both;

OPTIONS_HANDLE! {
    /// Handle to the options to the Magic-BLAST algorithm: mapping of reads to a genome or transcripts.
    CMagicBlastOptionsHandle: CBlastOptionsHandle {
        set_defaults = set_defaults_impl,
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

OPTIONS_ACCESS! { CMagicBlastOptionsHandle {
    get_lookup_db_filter set_lookup_db_filter bool;
    get_max_db_word_count set_max_db_word_count u8;
    get_read_quality_filtering set_read_quality_filtering bool;
    get_word_size set_word_size i32;
    get_mismatch_penalty set_mismatch_penalty i32;
    get_gap_opening_cost set_gap_opening_cost i32;
    get_gap_extension_cost set_gap_extension_cost i32;
    get_cutoff_score set_cutoff_score i32;
    get_max_edit_distance set_max_edit_distance i32;
    get_paired set_paired bool;
    get_splice_alignments set_splice_alignments bool;
    get_longest_intron_length set_longest_intron_length i32;
} }

impl CMagicBlastOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastOptionsHandle::new(locality));
        retval.set_defaults()?;
        Ok(retval)
    }

    /// Get lookup table stride
    pub fn get_lookup_table_stride(&self) -> i32 {
        self.m_Opts.get_lookup_table_stride() as i32
    }

    /// Set lookup table stride
    pub fn set_lookup_table_stride(&self, s: i32) -> Result<(), CException> {
        self.m_Opts.set_lookup_table_stride(s as u32)
    }

    /// Get max fraction of ambiguous bases
    pub fn get_max_fraction_ambiguous(&self) -> f64 {
        self.m_Opts.get_read_max_fraction_ambiguous()
    }

    /// Set max fraction of ambiguous bases
    pub fn set_max_fraction_ambiguous(&self, val: f64) -> Result<(), CException> {
        self.m_Opts.set_read_max_fraction_ambiguous(val)
    }

    /// Get min dimer entropy
    pub fn get_min_dimer_entropy(&self) -> i32 {
        self.m_Opts.get_read_min_dimer_entropy()
    }

    /// Set min dimer entropy
    pub fn set_min_dimer_entropy(&self, val: i32) -> Result<(), CException> {
        self.m_Opts.set_read_min_dimer_entropy(val)
    }

    /// Get X dropoff value for HSP
    pub fn get_gap_x_dropoff(&self) -> i32 {
        self.m_Opts.get_gap_x_dropoff() as i32
    }

    /// Set X dropoff value for HSP
    pub fn set_gap_x_dropoff(&self, d: i32) -> Result<(), CException> {
        self.m_Opts.set_gap_x_dropoff(d.into())
    }

    /// Return the coefficients of the cutoff score as a function of read length
    pub fn get_cutoff_score_coeffs(&self) -> Vec<f64> {
        self.m_Opts.get_cutoff_score_coeffs()
    }

    /// Set the coefficients of the cutoff score as a function of read length
    pub fn set_cutoff_score_coeffs(&self, c: &[f64]) -> Result<(), CException> {
        self.m_Opts.set_cutoff_score_coeffs(c)
    }

    /// There is no remote service.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        Ok(())
    }

    fn set_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.set_rna_to_genome_defaults()?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    fn x_set_all_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_defaults_mode(true);
        self.m_Opts.set_program(eMapper)?;
        self.set_lookup_table_defaults()?;
        self.set_query_option_defaults()?;
        self.set_initial_word_options_defaults()?;
        self.set_gapped_extension_defaults()?;
        self.set_scoring_options_defaults()?;
        self.set_hit_saving_options_defaults()?;
        self.set_effective_lengths_options_defaults()?;
        self.set_subject_sequence_options_defaults()
    }

    /// Set default options for mapping RNA-seq reads to a genome
    pub fn set_rna_to_genome_defaults(&self) -> Result<(), CException> {
        self.x_set_all_defaults()?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    /// Set default options for mapping RNA-seq reads to RNA sequences
    pub fn set_rna_to_rna_defaults(&self) -> Result<(), CException> {
        self.x_set_all_defaults()?;
        self.set_mismatch_penalty(-4)?;
        self.set_gap_extension_cost(4)?;
        self.set_lookup_db_filter(false)?;
        self.set_splice_alignments(false)?;
        self.set_word_size(30)?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    /// Set default options for mapping genomic reads to genomes
    pub fn set_genome_to_genome_defaults(&self) -> Result<(), CException> {
        self.x_set_all_defaults()?;
        self.set_mismatch_penalty(-4)?;
        self.set_gap_extension_cost(4)?;
        self.set_lookup_db_filter(true)?;
        self.set_splice_alignments(false)?;
        self.set_word_size(28)?;
        self.m_Opts.set_defaults_mode(false);
        Ok(())
    }

    fn set_lookup_table_defaults_impl(&self) -> Result<(), CException> {
        if std::env::var_os("MAPPER_MB_LOOKUP").is_some() {
            self.m_Opts.set_lookup_table_type(eMBLookupTable)?;
        } else {
            self.m_Opts.set_lookup_table_type(eNaHashLookupTable)?;
        }
        self.set_word_size(BLAST_WORDSIZE_MAPPER)?;
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_BLASTN.into())?;
        self.set_max_db_word_count(MAX_DB_WORD_COUNT_MAPPER as u8)?;
        self.set_lookup_table_stride(0)
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.set_read_quality_filtering(true)?;
        self.m_Opts.set_dust_filtering(false)?;
        // Masking is used for tabu search only.
        self.m_Opts.set_mask_at_hash(true)?;
        self.m_Opts.set_strand_option(eNa_strand_both)?;
        self.set_lookup_db_filter(true)?;
        self.set_paired(false)
    }

    fn set_initial_word_options_defaults_impl(&self) -> Result<(), CException> {
        Ok(())
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_gap_extn_algorithm(eJumperWithTraceback)?;
        self.m_Opts.set_max_mismatches(5)?;
        self.m_Opts.set_mismatch_window(10)?;
        self.set_splice_alignments(true)?;
        // 0 means that the value will be set to max(-penalty, gap open + gap extend)
        self.set_gap_x_dropoff(0)
    }

    fn set_scoring_options_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_matrix_name(None)?;
        self.set_gap_opening_cost(BLAST_GAP_OPEN_MAPPER)?;
        self.set_gap_extension_cost(BLAST_GAP_EXTN_MAPPER)?;
        self.m_Opts.set_match_reward(BLAST_REWARD_MAPPER)?;
        self.set_mismatch_penalty(BLAST_PENALTY_MAPPER)?;
        self.m_Opts.set_gapped_mode(true)?;
        self.m_Opts.set_complexity_adj_mode(false)?;

        // set out-of-frame options to invalid? values
        self.m_Opts.set_out_of_frame_mode(false)?;
        self.m_Opts.set_frame_shift_penalty(INT2_MAX as i32)
    }

    fn set_hit_saving_options_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_hitlist_size(500)?;
        self.m_Opts.set_evalue_threshold(BLAST_EXPECT_VALUE)?;
        self.m_Opts.set_percent_identity(0.0)?;
        self.m_Opts.set_max_num_hsp_per_sequence(0)?;
        self.m_Opts.set_max_hsps_per_subject(0)?;
        // cutoff zero means use adaptive score threshold that depends on query length
        self.set_cutoff_score(0)?;
        self.set_cutoff_score_coeffs(&[0.0, 0.0])?;
        self.set_max_edit_distance(INT4_MAX)?;
        self.set_longest_intron_length(500000)?;

        // do not compute each query's ungapped alignment score threshold to
        // trigger gapped alignment
        self.m_Opts.set_low_score_perc(0.0)?;
        self.m_Opts.set_query_cov_hsp_perc(0.0)
    }

    fn set_effective_lengths_options_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_db_length(0)?;
        self.m_Opts.set_db_seq_num(0)?;
        self.m_Opts.set_effective_search_space(0)
    }

    fn set_subject_sequence_options_defaults_impl(&self) -> Result<(), CException> {
        Ok(())
    }
}
