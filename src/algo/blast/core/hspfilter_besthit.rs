//! Port of `include/algo/blast/core/hspfilter_besthit.h` and `src/algo/blast/core/hspfilter_besthit.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::BlastHSP;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;

// ===== include/algo/blast/core/hspfilter_besthit.h =====

pub const kBestHit_OverhangDflt: f64 = 0.1;

pub const kBestHit_OverhangMin: f64 = 0.0;

pub const kBestHit_OverhangMax: f64 = 0.5;

pub const kBestHit_ScoreEdgeDflt: f64 = 0.1;

pub const kBestHit_ScoreEdgeMin: f64 = 0.0;

pub const kBestHit_ScoreEdgeMax: f64 = 0.5;

/// Keeps parameters used in best hit algorithm.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPBestHitParams {
    /// program type.
    pub program: EBlastProgramType,
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
    /// overhang used in condition 1.
    pub overhang: f64,
    /// fraction of score margin in condition 4
    pub score_edge: f64,
}

// ===== src/algo/blast/core/hspfilter_besthit.c =====

/// linked list of HSPs
///  used to keep best hits for each query.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkedHSP_BH {
    pub hsp: *mut BlastHSP,
    /// OID for hsp
    pub sid: i32,
    /// query offset in plus strand - overhang
    pub begin: i32,
    /// query end in plus strand + overhang
    pub end: i32,
    /// actual length
    pub len: i32,
    pub next: *mut LinkedHSP_BH,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPBestHitData {
    /// parameters to control overhang
    pub params: *mut BlastHSPBestHitParams,
    /// query info
    pub query_info: *mut BlastQueryInfo,
    /// buffer to store best hits
    pub best_list: *mut *mut LinkedHSP_BH,
    /// field to record the number of hsps in each list
    pub num_hsps: *mut i32,
    /// max number of hsps to hold before pruning
    pub max_hsps: *mut i32,
}
