//! Port of `include/algo/blast/core/blast_gapalign.h` and `src/algo/blast/core/blast_gapalign.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_gapalign_priv::ChainingStruct;
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::gapinfo::{GapEditScript, GapPrelimEditBlock, GapStateArrayStruct, eGapAlignDel, eGapAlignIns, eGapAlignSub};
use crate::algo::blast::core::greedy_align::SGreedyAlignMem;
use crate::algo::blast::core::jumper::JumperGapAlign;
use crate::algo::blast::core::ncbi_std::{Boolean, INT4_MIN};

// ===== include/algo/blast/core/blast_gapalign.h =====

/// Split subject sequences if longer than this
pub const MAX_DBSEQ_LEN: i32 = 5000000;

/// Auxiliary structure for dynamic programming gapped extension
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGapDP {
    /// score of best path that ends in a match
    /// at this position
    pub best: i32,
    /// score of best path that ends in a gap
    /// at this position
    pub best_gap: i32,
}

/// Structure supporting the gapped alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGapAlignStruct {
    /// Is this PSI-BLAST?
    pub position_based: Boolean,
    /// Structure to keep extension
    /// state information
    pub state_struct: *mut GapStateArrayStruct,
    /// The traceback (gap) information
    pub edit_script: *mut GapEditScript,
    /// traceback from right extensions
    pub fwd_prelim_tback: *mut GapPrelimEditBlock,
    /// traceback from left extensions
    pub rev_prelim_tback: *mut GapPrelimEditBlock,
    /// Preallocated memory for the greedy
    /// gapped extension
    pub greedy_align_mem: *mut SGreedyAlignMem,
    /// scratch structures for dynamic programming
    pub dp_mem: *mut BlastGapDP,
    /// current number of structures allocated
    pub dp_mem_alloc: i32,
    /// Pointer to the scoring information block
    pub sbp: *mut BlastScoreBlk,
    /// X-dropoff parameter to use
    pub gap_x_dropoff: i32,
    /// Max number of mismatches for jumper
    pub max_mismatches: i32,
    /// Window sie for mismatches for jumper
    pub mismatch_window: i32,
    /// query start offset of current alignment
    pub query_start: i32,
    /// query end offseet of current alignment
    pub query_stop: i32,
    /// subject start offset current alignment
    pub subject_start: i32,
    /// subject end offset of current alignment
    pub subject_stop: i32,
    /// for greedy alignments, the query
    /// offset of the gapped start point
    pub greedy_query_seed_start: i32,
    /// for greedy alignments, the subject
    /// offset of the gapped start point
    pub greedy_subject_seed_start: i32,
    /// Return value: alignment score
    pub score: i32,
    /// data for jumper alignment
    pub jumper: *mut JumperGapAlign,
    /// data for chaining
    pub chaining: *mut ChainingStruct,
}

// ===== src/algo/blast/core/blast_gapalign.c =====

/// Lower bound for scores. Divide by two to prevent underflows.
pub const MININT: i32 = INT4_MIN/2;

/// Minimal size of a chunk for state array allocation.
pub const CHUNKSIZE: i32 = 2097152;

/// Substitution
pub const SCRIPT_SUB: i32 = eGapAlignSub as i32;
/// Deletion
pub const SCRIPT_GAP_IN_A: i32 = eGapAlignDel as i32;
/// Insertion
pub const SCRIPT_GAP_IN_B: i32 = eGapAlignIns as i32;
/// Mask for edit script operations
pub const SCRIPT_OP_MASK: i32 = 0x07;
/// continue a gap in A
pub const SCRIPT_EXTEND_GAP_A: i32 = 0x10;
/// continue a gap in B
pub const SCRIPT_EXTEND_GAP_B: i32 = 0x40;

/// For restricted gapped alignment, gaps may only start once in
/// this many sequence offsets
pub const RESTRICT_SIZE: i32 = 10;

/// Shift 1 frame in sequence A
/// (gap 2 nucleotides)
pub const SCRIPT_AHEAD_ONE_FRAME: i32 = 1;
/// Shift 2 frames in sequence A
/// (gap 1 nucleotide)
pub const SCRIPT_AHEAD_TWO_FRAMES: i32 = 2;
/// Shift to next base (substitution)
pub const SCRIPT_NEXT_IN_FRAME: i32 = 3;
/// Shift to next base plus 1 frame
/// (gap 1 nucleotide in sequence B)
pub const SCRIPT_NEXT_PLUS_ONE_FRAME: i32 = 4;
/// Shift to next base plus 2 frames
/// (gap 2 nucleotides in sequence B)
pub const SCRIPT_NEXT_PLUS_TWO_FRAMES: i32 = 5;
/// Opening a gap
pub const SCRIPT_OOF_OPEN_GAP: i32 = 0x08;

/// Maximal subject length after which the offsets are adjusted to a
/// subsequence.
pub const MAX_SUBJECT_OFFSET: i32 = 90000;

/// Approximate upper bound on a number of gaps in an HSP, needed to determine
/// the length of the subject subsequence to be retrieved for alignment with
/// traceback.
pub const MAX_TOTAL_GAPS: i32 = 3000;
