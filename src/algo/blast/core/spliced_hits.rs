//! Port of `include/algo/blast/core/spliced_hits.h` and `src/algo/blast/core/spliced_hits.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::BlastHSP;

// ===== include/algo/blast/core/spliced_hits.h =====

/// A container to create a list of HSPs
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPContainer {
    pub hsp: *mut BlastHSP,
    pub next: *mut HSPContainer,
}

/// A chain of HSPs: spliced alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPChain {
    /// Contex number of query sequence
    pub context: i32,
    /// Subject oid
    pub oid: i32,
    /// Alignment score for the chain
    pub score: i32,
    /// A list of HSPs that belong to this chain
    pub hsps: *mut HSPContainer,
    /// Number of placements for the read
    pub count: i32,
    /// Pointer to mapped mate alignmemt
    /// (for paired reads)
    pub pair: *mut HSPChain,
    /// Pair configuration
    pub pair_conf: u8,
    /// Position of detected adapter sequence in the query
    pub adapter: i32,
    /// Position of detected PolyA sequence in the query
    pub poly_a: i32,
    /// Pointer to the next chain in a list
    pub next: *mut HSPChain,
}

/// Structure that contains BLAST mapping results
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastMappingResults {
    pub num_queries: i32,
    pub chain_array: *mut *mut HSPChain,
}
