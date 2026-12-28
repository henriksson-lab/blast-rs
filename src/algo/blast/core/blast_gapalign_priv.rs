//! Port of `src/algo/blast/core/blast_gapalign_priv.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::ABS;
use crate::algo::blast::core::blast_extend::BlastInitHSP;

// ===== src/algo/blast/core/blast_gapalign_priv.h =====

/// Window size used to scan HSP for highest score region, where gapped
/// extension starts.
pub const HSP_MAX_WINDOW: i32 = 11;

/// A node in a path through blast unagpped alignments
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitHSPNode {
    /// Ungapped alignment
    pub init_hsp: *mut BlastInitHSP,
    /// Best score for paths that start at this node
    pub best_score: i32,
    /// Next node in the path
    pub next: *mut BlastInitHSPNode,
}

/// Workspace used for chaining
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ChainingStruct {
    pub nodes: *mut BlastInitHSPNode,
    pub num_allocated: u32,
}

/// Are the diagonals of two HSPs closer than c?
#[inline(always)]
pub fn MB_HSP_CLOSE(q1: i32, s1: i32, q2: i32, s2: i32, c: i32) -> bool {
    ABS((q1 - s1) - (q2 - s2)) < c
}
