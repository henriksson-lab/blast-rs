//! Port of `include/algo/blast/core/blast_sw.h` and `src/algo/blast/core/blast_sw.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::gapinfo::{eGapAlignDel, eGapAlignIns, eGapAlignSub};

// ===== src/algo/blast/core/blast_sw.c =====

/// Substitution
pub const EDIT_SUB: i32 = eGapAlignSub as i32;
/// Deletion
pub const EDIT_GAP_IN_A: i32 = eGapAlignDel as i32;
/// Insertion
pub const EDIT_GAP_IN_B: i32 = eGapAlignIns as i32;
/// Mask for edit script operations
pub const EDIT_OP_MASK: i32 = 0x07;
/// open a gap in A
pub const EDIT_START_GAP_A: i32 = 0x10;
/// open a gap in B
pub const EDIT_START_GAP_B: i32 = 0x20;

/// Auxiliary structures for Smith-Waterman alignment
///  with traceback
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGapSW {
    /// Score of best alignment at this position
    pub best: i32,
    /// Score of best alignment at this position that
    /// ends in a gap
    pub best_gap: i32,
    /// The highest score that the alignment at this
    /// position has previously achieved
    pub path_score: i32,
    /// Offset (plus one) on the first sequence where
    /// path_score occurs
    pub path_stop_i: i32,
    /// Offset (plus one) on the second sequence where
    /// path_score occurs
    pub path_stop_j: i32,
}
