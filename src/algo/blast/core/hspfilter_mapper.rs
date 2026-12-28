//! Port of `include/algo/blast/core/hspfilter_mapper.h` and `src/algo/blast/core/hspfilter_mapper.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::ncbi_std::Boolean;
use crate::algo::blast::core::spliced_hits::HSPChain;

// ===== include/algo/blast/core/hspfilter_mapper.h =====

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ScoringOptions {
    pub reward: i32,
    pub penalty: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// score for lack of splice signal
    pub no_splice_signal: i32,
}

/// Keeps prelim_hitlist_size and HitSavingOptions together.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMapperParams {
    /// program type
    pub program: EBlastProgramType,
    /// scores for match, mismatch, and gap
    pub scoring_options: ScoringOptions,
    /// number of hits saved during preliminary
    /// part of search.
    pub hitlist_size: i32,
    /// mapping with paired reads
    pub paired: Boolean,
    /// mapping spliced reads (RNA-seq to a genome)
    pub splice: Boolean,
    /// max intron length
    pub longest_intron: i32,
    /// min score to accept a chain alignment
    pub cutoff_score: i32,
    /// coefficients for cutoff score as a function
    /// of query length: x[0] + x[1] * length
    pub cutoff_score_fun: [i32; 2],
    /// max edit distance to accept a chain
    /// alignment
    pub cutoff_edit_dist: i32,
}

// ===== src/algo/blast/core/hspfilter_mapper.c =====

/// Pair configurations, in the order of prefernece
pub const PAIR_CONVERGENT: i32 = 0;

pub const PAIR_DIVERGENT: i32 = 1;

pub const PAIR_PARALLEL: i32 = 2;

pub const PAIR_NONE: i32 = 3;

/// Data structure used by the writer
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMapperData {
    /// how many hits to save
    pub params: *mut BlastHSPMapperParams,
    /// query sequence
    pub query: *mut BLAST_SequenceBlk,
    /// information about queries
    pub query_info: *mut BlastQueryInfo,
    /// HSP chains are stored here
    pub saved_chains: *mut *mut HSPChain,
}

pub const NUM_ADAPTERS: i32 = 4;

pub const MAX_ADAPTER_LEN: i32 = 20;

/// A node representing an HSP for finding the best chain of HSPs for RNA-seq
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPNode {
    /// pointer to the entry in hsp_list
    pub hsp: *mut *mut BlastHSP,
    /// score for path that starts at this node
    pub best_score: i32,
    /// next node in the path
    pub path_next: *mut HSPNode,
}

/// Maximum number of top scoring HSP chains to report for a single read and
/// strand
pub const MAX_NUM_HSP_PATHS: i32 = 40;

/// A chain of HSPs aligning a spliced RNA-Seq read to a genome
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPPath {
    /// array of chain starting nodes
    pub start: *mut *mut HSPNode,
    /// number of chains
    pub num_paths: i32,
    /// all chains in start have this cumulative score
    pub score: i32,
}

pub const NUM_SIGNALS: i32 = 23;

pub const NUM_SIGNALS_CONSENSUS: i32 = 2;

pub const NUM_SINGLE_SIGNALS: i32 = 8;

/// Pair data, used for selecting optimal pairs of aligned chains
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Pairinfo {
    pub first: *mut HSPChain,
    pub second: *mut HSPChain,
    pub distance: i32,
    pub conf: i32,
    pub score: i32,
    /// when a chain overextends past beginning of the pair
    pub trim_first: i32,
    /// it needs to be trimmed
    pub trim_second: i32,
    pub valid_pair: Boolean,
}
