//! Port of `include/algo/blast/core/blast_extend.h` and `src/algo/blast/core/blast_extend.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::BlastOffsetPair;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_extend.h =====

/// Number of hash buckets in BLAST_DiagHash
pub const DIAGHASH_NUM_BUCKETS: i32 = 512;

/// Default hash chain length
pub const DIAGHASH_CHAIN_LENGTH: i32 = 256;

/// Structure for keeping last hit information for a diagonal
#[repr(C)]
#[derive(Clone, Copy)]
pub struct DiagStruct {
    /// C bitfields: `last_hit:31`, `flag:1`.
    pub bits_last_hit_flag: u32,
}

impl DiagStruct {
    /// Offset of the last hit
    #[inline(always)]
    pub fn last_hit(&self) -> i32 {
        ((self.bits_last_hit_flag << 1) as i32) >> 1
    }
    #[inline(always)]
    pub fn set_last_hit(&mut self, v: i32) {
        self.bits_last_hit_flag = (self.bits_last_hit_flag & !0x7fffffff) | (((v as u32) << 0) & 0x7fffffff);
    }
    /// Reset the next extension?
    #[inline(always)]
    pub fn flag(&self) -> u32 {
        (self.bits_last_hit_flag >> 31) & 0x1
    }
    #[inline(always)]
    pub fn set_flag(&mut self, v: u32) {
        self.bits_last_hit_flag = (self.bits_last_hit_flag & !0x80000000) | (((v as u32) << 31) & 0x80000000);
    }
}

/// Structure for keeping last hit information for a diagonal in a hash table, when
/// eRight or eRightAndLeft methods are used for initial hit extension.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct DiagHashCell {
    /// This hit's diagonal
    pub diag: i32,
    /// C bitfields: `level:31`, `hit_saved:1`.
    pub bits_level_hit_saved: u32,
    /// The length of last hit
    pub hit_len: i32,
    /// Offset of next element in the chain
    pub next: u32,
}

impl DiagHashCell {
    /// This hit's offset in the subject sequence
    #[inline(always)]
    pub fn level(&self) -> i32 {
        ((self.bits_level_hit_saved << 1) as i32) >> 1
    }
    #[inline(always)]
    pub fn set_level(&mut self, v: i32) {
        self.bits_level_hit_saved = (self.bits_level_hit_saved & !0x7fffffff) | (((v as u32) << 0) & 0x7fffffff);
    }
    /// Whether or not this hit has been saved
    #[inline(always)]
    pub fn hit_saved(&self) -> u32 {
        (self.bits_level_hit_saved >> 31) & 0x1
    }
    #[inline(always)]
    pub fn set_hit_saved(&mut self, v: u32) {
        self.bits_level_hit_saved = (self.bits_level_hit_saved & !0x80000000) | (((v as u32) << 31) & 0x80000000);
    }
}

/// Structure containing parameters needed for initial word extension.
/// Only one copy of this structure is needed, regardless of how many
/// contexts there are.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BLAST_DiagTable {
    /// Array to hold latest hits and their
    /// lengths for all diagonals
    pub hit_level_array: *mut DiagStruct,
    /// Array to hold the lengthof the latest hit
    pub hit_len_array: *mut u8,
    /// Smallest power of 2 longer than query length
    pub diag_array_length: i32,
    /// Used to mask off everything above
    /// min_diag_length (mask = min_diag_length-1).
    pub diag_mask: i32,
    /// "offset" added to query and subject position
    /// so that "last_hit" doesn't have
    /// to be zeroed out every time.
    pub offset: i32,
    /// The "window" size, within which two (or more)
    /// hits must be found in order to be extended.
    pub window: i32,
    /// Used by BlastExtendWordNew to decide whether
    /// or not to prepare the structure for multiple-hit
    /// type searches. If TRUE, multiple hits are not
    /// neccessary, but possible.
    pub multiple_hits: Boolean,
    /// The actual window used if the multiple
    /// hits method was used and a hit was found.
    pub actual_window: i32,
}

/// Track initial word matches using hashing with chaining. Can be used in blastn.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BLAST_DiagHash {
    /// Number of buckets to be used for storing hit offsets
    pub num_buckets: u32,
    /// Number of occupied elements
    pub occupancy: u32,
    /// Total number of elements
    pub capacity: u32,
    /// Array of offsets to heads of chains.
    pub backbone: *mut u32,
    /// Array of data cells.
    pub chain: *mut DiagHashCell,
    /// "offset" added to query and subject position so that "last_hit" doesn't have to be zeroed out every time.
    pub offset: i32,
    /// The "window" size, within which two (or more) hits must be found in order to be extended.
    pub window: i32,
}

/// Structure for keeping initial word extension information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ExtendWord {
    /// Diagonal array and related parameters
    pub diag_table: *mut BLAST_DiagTable,
    /// Hash table and related parameters
    pub hash_table: *mut BLAST_DiagHash,
}

/// Minimal size of an array of initial word hits, allocated up front.
pub const MIN_INIT_HITLIST_SIZE: i32 = 100;

/// Structure to hold ungapped alignment information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastUngappedData {
    /// Start of the ungapped alignment in query
    pub q_start: i32,
    /// Start of the ungapped alignment in subject
    pub s_start: i32,
    /// Length of the ungapped alignment
    pub length: i32,
    /// Score of the ungapped alignment
    pub score: i32,
}

/// Structure to hold the initial HSP information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitHSP {
    /// Offsets in query and subject, or, in PHI
    /// BLAST, start and end of pattern in subject.
    pub offsets: BlastOffsetPair,
    /// Pointer to a structure holding
    /// ungapped alignment information
    pub ungapped_data: *mut BlastUngappedData,
}

/// Structure to hold all initial HSPs for a given subject sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitHitList {
    /// Total number of hits currently saved
    pub total: i32,
    /// Available size of the offsets array
    pub allocated: i32,
    /// Array of offset pairs, possibly with
    /// scores
    pub init_hsp_array: *mut BlastInitHSP,
    /// Can the init_hsp_array be reallocated?
    pub do_not_reallocate: Boolean,
}
