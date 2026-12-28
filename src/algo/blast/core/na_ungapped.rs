//! Port of `include/algo/blast/core/na_ungapped.h` and `src/algo/blast/core/na_ungapped.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::blast_extend::{BlastInitHitList, Blast_ExtendWord};
use crate::algo::blast::core::blast_parameters::BlastInitialWordParameters;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;

// ===== include/algo/blast/core/na_ungapped.h =====

/// Signature of function used to compute ungapped alignments
pub type TNaExtendFunction = Option<unsafe extern "C" fn(*const BlastOffsetPair, i32, *const BlastInitialWordParameters, *mut LookupTableWrap, *mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut *mut i32, *mut BlastQueryInfo, *mut Blast_ExtendWord, *mut BlastInitHitList, i32) -> i32>;

/// A structure to hold several lists of word hits for groups of queries
#[repr(C)]
#[derive(Clone, Copy)]
pub struct MapperWordHits {
    /// lists of word hits
    pub pair_arrays: *mut *mut BlastOffsetPair,
    /// number of hits in the list
    pub num: *mut i32,
    /// number of pair_arrays
    pub num_arrays: i32,
    /// size of each array
    pub array_size: i32,
    /// diagnal for the last word hit for each
    /// query context
    pub last_diag: *mut i32,
    /// subject position for the last word hit
    /// for each query context
    pub last_pos: *mut i32,
    /// divisor used to find pair_arrays index
    /// based on query offset
    pub divisor: i32,
}

// ===== src/algo/blast/core/na_ungapped.c =====

/// Entry i of this list gives the number of pairs of
/// bits that are zero in the bit pattern of i, looking
/// from right to left
pub static s_ExactMatchExtendLeft: [u8; 256] = [
4, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
];

/// Entry i of this list gives the number of pairs of
/// bits that are zero in the bit pattern of i, looking
/// from left to right
pub static s_ExactMatchExtendRight: [u8; 256] = [
4, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, /* C zero-fills the rest */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];
