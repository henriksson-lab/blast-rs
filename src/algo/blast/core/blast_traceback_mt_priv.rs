//! Port of `src/algo/blast/core/blast_traceback_mt_priv.c` and `src/algo/blast/core/blast_traceback_mt_priv.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_hits::BlastHSPResults;
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::BlastSeqSrc;

// ===== src/algo/blast/core/blast_traceback_mt_priv.h =====

/// Data structure to support MT traceback: this encapsulates the data that
/// each thread modifies
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SThreadLocalData {
    /// Gapped alignment structure
    pub gap_align: *mut BlastGapAlignStruct,
    /// Scoring parameters, allocated anew in BLAST_GapAlignSetUp
    pub score_params: *mut BlastScoringParameters,
    /// Gapped extension parameters, allocated anew in BLAST_GapAlignSetUp
    pub ext_params: *mut BlastExtensionParameters,
    /// Hit saving parameters
    pub hit_params: *mut BlastHitSavingParameters,
    /// Parameters for effective lengths calculations
    pub eff_len_params: *mut BlastEffectiveLengthsParameters,
    /// The effective search space is modified
    pub query_info: *mut BlastQueryInfo,
    /// BlastSeqSrc so that each thread can set its own partial fetching
    pub seqsrc: *mut BlastSeqSrc,
    /// Structure to store results from this thread
    pub results: *mut BlastHSPResults,
}

/// Array of data structures used by each thread
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SThreadLocalDataArray {
    /// Thread local data
    pub tld: *mut *mut SThreadLocalData,
    /// This is also the number of threads
    pub num_elems: u32,
}
