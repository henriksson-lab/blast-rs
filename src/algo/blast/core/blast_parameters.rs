//! Port of `include/algo/blast/core/blast_parameters.h` and `src/algo/blast/core/blast_parameters.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_options::{BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastInitialWordOptions, BlastScoringOptions};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_parameters.h =====

/// Default parameters for linking HSPs
/// Gap probability for ungapped search
pub const BLAST_GAP_PROB: f64 = 0.5;

/// Gap probability for gapped search
pub const BLAST_GAP_PROB_GAPPED: f64 = 1.0;

/// Gap decay rate for ungapped search
pub const BLAST_GAP_DECAY_RATE: f64 = 0.5;

/// Gap decay rate for gapped search
pub const BLAST_GAP_DECAY_RATE_GAPPED: f64 = 0.1;

/// Default gap size
pub const BLAST_GAP_SIZE: i32 = 40;

/// Default overlap size
pub const BLAST_OVERLAP_SIZE: i32 = 9;

/// Expect values corresponding to the default cutoff
///  scores for all ungapped and gapped blastn alignments.
/// default evalue (blastn)
pub const CUTOFF_E_BLASTN: f64 = 0.05;

/// default evalue (ungapped blastp)
pub const CUTOFF_E_BLASTP: f64 = 1e-300;

/// default evalue (ungapped blastx)
pub const CUTOFF_E_BLASTX: f64 = 1.0;

/// default evalue (ungapped tblastn)
pub const CUTOFF_E_TBLASTN: f64 = 1.0;

/// default evalue (tblastx)
pub const CUTOFF_E_TBLASTX: f64 = 1e-300;

/// specifies the data structures used for bookkeeping
///  during computation of ungapped extensions
pub type ESeedContainerType = u32;
/// use diagonal structures with array of last hits
/// and levels.
pub const eDiagArray: ESeedContainerType = 0;
/// use hash table (blastn only)
pub const eDiagHash: ESeedContainerType = eDiagArray + 1;
/// maximum value for this enumeration
pub const eMaxContainerType: ESeedContainerType = eDiagHash + 1;

/// All the ungapped cutoff values that can change
///  from context to context
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastUngappedCutoffs {
    /// Raw X-dropoff value specified by the
    /// bit score in BlastInitialWordOptions
    pub x_dropoff_init: i32,
    /// Raw X-dropoff value used in the ungapped extension
    pub x_dropoff: i32,
    /// Cutoff score for saving ungapped hits.
    pub cutoff_score: i32,
    /// for blastn, a reduced cutoff score
    /// for use with approximate ungapped
    /// alignments
    pub reduced_nucl_cutoff_score: i32,
}

/// Parameter block that contains a pointer to BlastInitialWordOptions
/// and the values derived from it.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitialWordParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastInitialWordOptions,
    /// largest X-drop cutoff across all contexts
    pub x_dropoff_max: i32,
    /// smallest cutoff score across all contexts
    pub cutoff_score_min: i32,
    /// cutoff values (one per context)
    pub cutoffs: *mut BlastUngappedCutoffs,
    /// How to store offset pairs for initial
    /// seeds?
    pub container_type: ESeedContainerType,
    /// the combined score of all match/mismatch
    /// combinations for aligning four bases
    pub nucl_score_table: [i32; 256],
    /// Use the scoring matrix ( not table )
    /// to score ungapped and gapped alignments
    /// -RMH-
    pub matrix_only_scoring: Boolean,
    /// Should an ungapped extension be
    /// performed?
    pub ungapped_extension: Boolean,
}

/// Computed values used as parameters for gapped alignments.
///  Note that currently the value of the X-dropoff parameter
///  is fixed for all search contexts
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastExtensionParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastExtensionOptions,
    /// X-dropoff value for gapped extension (raw)
    pub gap_x_dropoff: i32,
    /// X-dropoff value for the final gapped
    /// extension (raw)
    pub gap_x_dropoff_final: i32,
}

/// Parameter block for linking HSPs with sum statistics.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastLinkHSPParameters {
    /// Probability of decay for linking HSPs
    pub gap_prob: f64,
    /// Small gap size for linking HSPs
    pub gap_size: i32,
    /// Maximal overlap allowed in successive linked
    /// HSPs
    pub overlap_size: i32,
    /// Decay rate for linking HSPs and calculating
    /// cutoff scores.
    pub gap_decay_rate: f64,
    /// Cutoff sum score for linked HSPs with small
    /// gaps. Small gap calculations are ignored if
    /// this value is set to 0.
    pub cutoff_small_gap: i32,
    /// Cutoff sum score for linked HSPs with big gaps.
    pub cutoff_big_gap: i32,
    /// Length of a longest intron for uneven gap linking
    /// of HSPs.
    pub longest_intron: i32,
}

/// All the gapped cutoff values that can change
///  from context to context
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGappedCutoffs {
    /// Raw cutoff score corresponding to the e-value
    /// provided by the user if no sum stats, the lowest score
    /// to attempt linking on if sum stats are used.
    pub cutoff_score: i32,
    /// Raw cutoff score corresponding to the e-value
    /// provided by user, cutoff_score must be <= this.
    pub cutoff_score_max: i32,
}

/// Parameter block that contains a pointer to BlastHitSavingOptions
/// and the values derived from it.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHitSavingParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastHitSavingOptions,
    /// smallest cutoff score across all contexts
    pub cutoff_score_min: i32,
    /// per-context gapped cutoff information
    pub cutoffs: *mut BlastGappedCutoffs,
    /// Parameters for linking HSPs
    /// with sum statistics; linking
    /// is not done if NULL.
    pub link_hsp_params: *mut BlastLinkHSPParameters,
    /// TRUE if approximate score-only gapped
    /// alignment is used
    pub restricted_align: Boolean,
    /// TRUE if sum stats will be used.  Can override the
    /// do_sum_stats Boolean in the options if criteria for
    /// doing sum stats are not met.
    pub do_sum_stats: Boolean,
    /// Only keep the highest scoring HSP when more than
    /// one HSP overlaps the same region of the query by
    /// more than or equal to mask_level %. -RMH-
    pub mask_level: i32,
    /// lowest ungapped score that can trigger a
    /// gapped alignment if the histlist is already full.
    /// One value for each query.
    pub low_score: *mut i32,
    /// evalue for preliminary search (may be higher for CBS).
    pub prelim_evalue: f64,
}

/// Because approximate gapped alignment adds extra overhead,
///  it should be avoided if there is no performance benefit
///  to using it. To be benficial, most score-only gapped alignments
///  should be the restricted kind, and we can only assure that
///  if the e-value cutoff is not too generous
pub const RESTRICTED_ALIGNMENT_WORST_EVALUE: f64 = 10.0;

/// Scoring parameters block
///  Contains scoring-related information that is actually used
///  for the blast search
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastScoringParameters {
    /// User-provided values for these params
    pub options: *mut BlastScoringOptions,
    /// Reward for a match
    pub reward: i16,
    /// Penalty for a mismatch
    pub penalty: i16,
    /// Extra penalty for starting a gap (scaled version)
    pub gap_open: i32,
    /// Penalty for each gap residue  (scaled version)
    pub gap_extend: i32,
    /// Penalty for shifting a frame in out-of-frame
    /// gapping (scaled version)
    pub shift_pen: i32,
    /// multiplier for all cutoff scores
    pub scale_factor: f64,
}

/// Parameters for setting up effective lengths and search spaces.
/// The real database size values to be used for statistical calculations, if
/// there are no overriding values in options.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastEffectiveLengthsParameters {
    /// User provided values for these
    /// parameters
    pub options: *mut BlastEffectiveLengthsOptions,
    /// Total database length to use in search space
    /// calculations.
    pub real_db_length: i64,
    /// Number of subject sequences to use for search
    /// space calculations
    pub real_num_seqs: i32,
}
