//! Port of `src/algo/blast/core/jumper.c` and `src/algo/blast/core/jumper.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_util::NCBI2NA_UNPACK_BASE;
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, eGapAlignDel, eGapAlignIns, eGapAlignSub};
use crate::algo::blast::core::blast_nalookup::BlastNaLookupTable;

// ===== src/algo/blast/core/jumper.h =====

#[repr(C)]
#[derive(Clone, Copy)]
pub struct JUMP {
    pub dcp: i32,
    pub dcq: i32,
    pub lng: i32,
    pub ok: i32,
}

/// Simple edit script for jumper: represented as integer n:
/// n > 0: n matches
/// n == 0: a single mismatch
/// n < 0: a single insertion or deletion
pub const JUMPER_MISMATCH: i32 = 0;

pub const JUMPER_INSERTION: i32 = -1;

pub const JUMPER_DELETION: i32 = -2;

/// Jumper edit script operation
pub type JumperOpType = i16;

/// Internal alignment edit script
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperPrelimEditBlock {
    pub edit_ops: *mut JumperOpType,
    pub num_ops: i32,
    pub num_allocated: i32,
}

/// Gapped alignment data needed for jumper
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperGapAlign {
    pub left_prelim_block: *mut JumperPrelimEditBlock,
    pub right_prelim_block: *mut JumperPrelimEditBlock,
    /// Table used for matching 4 bases in compressed subject
    /// to 4 bases in uncompressed query
    pub table: *mut u32,
}

/// Single alignment error
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperEdit {
    /// Query position
    pub query_pos: i32,
    /// Query base at this position
    pub query_base: u8,
    /// Subject base at this position
    pub subject_base: u8,
}

/// Alignment edit script for gapped alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperEditsBlock {
    pub edits: *mut JumperEdit,
    pub num_edits: i32,
}

pub const SUBJECT_INDEX_WORD_LENGTH: i32 = 4;

/// Index for a chunk of a subject sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectIndex {
    /// Array of lookup tables
    pub lookups: *mut *mut BlastNaLookupTable,
    /// Number of bases covered by each lookup table
    pub width: i32,
    /// Number of lookup tables used
    pub num_lookups: i32,
}

/// Iterator over word locations in subject index
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectIndexIterator {
    pub subject_index: *mut SubjectIndex,
    pub word: i32,
    pub from: i32,
    pub to: i32,
    pub lookup_index: i32,
    pub lookup_pos: *mut i32,
    pub num_words: i32,
    pub word_index: i32,
}

pub const MAPPER_SPLICE_SIGNAL: i32 = 0x80;

pub const MAPPER_EXON: i32 = 0x40;

pub const MAPPER_POLY_A: i32 = 0x20;

pub const MAPPER_ADAPTER: i32 = 0x10;

pub const MAPPER_FLAGS_PAIR_CONVERGENT: i32 = 1;

pub const MAPPER_FLAGS_PAIR_DIVERGENT: i32 = 1 << 1;

pub const MAPPER_FLAGS_PAIR_REARRANGED: i32 = 1 << 2;

pub const MAPPER_FLAGS_PAIR: i32 = MAPPER_FLAGS_PAIR_CONVERGENT | MAPPER_FLAGS_PAIR_DIVERGENT | MAPPER_FLAGS_PAIR_REARRANGED;

/// Structure to save short unaligned subsequences outside an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SequenceOverhangs {
    /// Length of the left subsequence
    pub left_len: i32,
    /// Length of the right subsequence
    pub right_len: i32,
    /// Left subsequence
    pub left: *mut u8,
    /// Rught subsequence
    pub right: *mut u8,
}

// ===== src/algo/blast/core/jumper.c =====

pub static jumper_default: [JUMP; 15] = [
 JUMP {dcp: 1, dcq: 1, lng: 9, ok: 0},  /* this was added for illumina */
 JUMP {dcp: 1, dcq: 0, lng: 10, ok: 0},    /* insert in 1 */ 
 JUMP {dcp: 0, dcq: 1, lng: 10, ok: 0},    /* deletion in 1 */
 JUMP {dcp: 2, dcq: 0, lng: 10, ok: 0}, 
 JUMP {dcp: 0, dcq: 2, lng: 10, ok: 0}, 
 JUMP {dcp: 3, dcq: 0, lng: 13, ok: 0},
 JUMP {dcp: 0, dcq: 3, lng: 13, ok: 0},
 JUMP {dcp: 2, dcq: 2, lng: 12, ok: 0}, /* try double mismatch */
 JUMP {dcp: 1, dcq: 0, lng: 10, ok: 2},
 JUMP {dcp: 0, dcq: 1, lng: 10, ok: 2},
 JUMP {dcp: 2, dcq: 0, lng: 10, ok: 2}, 
 JUMP {dcp: 0, dcq: 2, lng: 10, ok: 2}, 
 JUMP {dcp: 3, dcq: 0, lng: 13, ok: 2},
 JUMP {dcp: 0, dcq: 3, lng: 13, ok: 2},
/* removed for illumina
 {4, 0, 15, 3},
 {0, 4, 15, 3},
 {5, 0, 15, 3},
 {0, 5, 15, 3},
 {6, 0, 15, 3},
 {0, 6, 15, 3},
 {7, 0, 15, 3},
 {0, 7, 15, 3},
 {8, 0, 15, 3},
 {0, 8, 15, 3},
 {9, 0, 15, 3},
 {0, 9, 15, 3},
 {10, 0, 15, 3},
 {0, 10, 15, 3},
*/
 JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}    /* default is punctual */
];

pub static jumper_edge: [JUMP; 5] = [
    JUMP {dcp: 1, dcq: 0, lng: 6, ok: 0},
    JUMP {dcp: 0, dcq: 1, lng: 6, ok: 0},
    JUMP {dcp: 1, dcq: 0, lng: 2, ok: 0},
    JUMP {dcp: 0, dcq: 1, lng: 2, ok: 0},
    JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}
];

pub static jumper_ungapped: [JUMP; 1] = [
 JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}    /* default is punctual */
];

pub const NUM_SIGNALS: i32 = 8;

pub const MAX_NUM_MATCHES: i32 = 10;

pub const NUM_DIMERS: i32 = 1 << 4;

/// Extract base pos of a compressed sequence
#[inline(always)]
pub unsafe fn UNPACK_BASE(seq: *const u8, pos: i32) -> i32 {
    NCBI2NA_UNPACK_BASE(*seq.offset((pos / 4) as isize) as i32, 3 - (pos & 3))
}

/// Add an operation to a preliminary edit block
#[inline(always)]
pub unsafe fn JUMPER_EDIT_BLOCK_ADD(block: *mut JumperPrelimEditBlock, op: JumperOpType) {
    *(*block).edit_ops.offset((*block).num_ops as isize) = op;
    (*block).num_ops += 1;
}

/// Convert Jumper's preliminary edit script operation to an EGapAlignOpType
#[inline(always)]
pub fn JOP_TO_OP(op: JumperOpType) -> EGapAlignOpType {
    if op >= 0 {
        eGapAlignSub
    } else if op as i32 == JUMPER_INSERTION {
        eGapAlignIns
    } else {
        eGapAlignDel
    }
}

/// Number of bases a Jumper operation covers
#[inline(always)]
pub fn JOP_TO_NUM(op: JumperOpType) -> i32 {
    if op > 0 { op as i32 } else { 1 }
}
