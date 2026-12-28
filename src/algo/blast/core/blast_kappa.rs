//! Port of `include/algo/blast/core/blast_kappa.h` and `src/algo/blast/core/blast_kappa.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_parameters::BlastScoringParameters;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, BlastSeqSrcGetSeqArg};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_KarlinBlk};

// ===== src/algo/blast/core/blast_kappa.c =====

pub const KAPPA_BLASTP_NO_SEG_SEQUENCE: i32 = 0;

pub const KAPPA_TBLASTN_NO_SEG_SEQUENCE: i32 = 0;

/// SCALING_FACTOR is a multiplicative factor used to get more bits of
/// precision in the integer matrix scores. It cannot be arbitrarily
/// large because we do not want total alignment scores to exceed
/// -(BLAST_SCORE_MIN)
pub const SCALING_FACTOR: i32 = 32;

/// BLAST-specific information that is associated with a
/// BlastCompo_MatchingSequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_SequenceInfo {
    /// identifies the type of blast
    /// search being performed. The type
    /// of search determines how sequence
    /// data should be obtained.
    pub prog_number: EBlastProgramType,
    /// BLAST sequence data source
    pub seq_src: *const BlastSeqSrc,
    /// argument to GetSequence method
    /// of the BlastSeqSrc (@todo this
    /// structure was designed to be
    /// allocated on the stack, i.e.: in
    /// Kappa_MatchingSequenceInitialize)
    pub seq_arg: BlastSeqSrcGetSeqArg,
}

/// NCBIstdaa encoding for 'X' character
pub const BLASTP_MASK_RESIDUE: i32 = 21;

/// Default instructions and mask residue for SEG filtering
pub const BLASTP_MASK_INSTRUCTIONS: &core::ffi::CStr = c"S 10 1.8 2.1";

/// Data and data-structures needed to perform a gapped alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_GappingParamsContext {
    /// scoring parameters for a
    /// gapped alignment
    pub scoring_params: *const BlastScoringParameters,
    /// additional parameters for a
    /// gapped alignment
    pub gap_align: *mut BlastGapAlignStruct,
    /// the score block for this search
    pub sbp: *mut BlastScoreBlk,
    /// the amount by which this
    /// search has been scaled
    pub local_scaling_factor: f64,
    /// the type of search being
    /// performed
    pub prog_number: EBlastProgramType,
}

/// A BlastKappa_SavedParameters holds the value of certain search
/// parameters on entry to RedoAlignmentCore.  These values are
/// restored on exit.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_SavedParameters {
    /// a penalty for the existence of a gap
    pub gap_open: i32,
    /// a penalty for each residue in the
    /// gap
    pub gap_extend: i32,
    /// the original scale factor
    pub scale_factor: f64,
    /// The original matrix values
    pub orig_matrix: *mut *mut i32,
    /// expect value on entry
    pub original_expect_value: f64,
    /// copy of the original gapped Karlin-Altschul block
    /// corresponding to the first context
    pub kbp_gap_orig: *mut *mut Blast_KarlinBlk,
    /// Number of queries in this search
    pub num_queries: i32,
}

pub static mut redo_align_callbacks: Blast_RedoAlignCallbacks = Blast_RedoAlignCallbacks {
    calc_lambda: Some(s_calc_lambda),
    get_range: Some(s_sequence_get_range),
    redo_one_alignment: Some(s_redo_one_alignment),
    new_xdrop_align: Some(s_new_alignment_using_xdrop),
    free_align_traceback: Some(s_free_edit_script),
};

/// Bit score per alignment position threshold for preliminaru near identical
/// test
pub const NEAR_IDENTICAL_BITS_PER_POSITION: f64 = 1.74;

/// Declared inside Blast_RedoAlignmentCore_MT in the original.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPListLinkedList {
    pub match_: *mut BlastHSPList,
    pub next: *mut BlastHSPListLinkedList,
}
