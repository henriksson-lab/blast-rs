//! Port of `include/algo/blast/core/hspfilter_collector.h` and `src/algo/blast/core/hspfilter_collector.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::BlastHSPResults;
use crate::algo::blast::core::blast_program::EBlastProgramType;

// ===== include/algo/blast/core/hspfilter_collector.h =====

/// Keeps prelim_hitlist_size and HitSavingOptions together.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCollectorParams {
    /// program type
    pub program: EBlastProgramType,
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
}

// ===== src/algo/blast/core/hspfilter_collector.c =====

/// Data structure used by the writer
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCollectorData {
    /// how many hits to save
    pub params: *mut BlastHSPCollectorParams,
    /// place to store hits
    pub results: *mut BlastHSPResults,
}
