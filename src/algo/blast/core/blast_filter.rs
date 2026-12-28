//! Port of `include/algo/blast/core/blast_filter.h` and `src/algo/blast/core/blast_filter.c` (NCBI BLAST+ 2.17.0).


// ===== include/algo/blast/core/blast_filter.h =====

/// Repeats filtering default options.
/// Default e-value threshold, keep for C toolkit
pub const REPEATS_SEARCH_EVALUE: f64 = 0.1;

/// Default score cutoff
pub const REPEATS_SEARCH_MINSCORE: i32 = 26;

/// Default mismatch penalty
pub const REPEATS_SEARCH_PENALTY: i32 = -1;

/// Default match reward
pub const REPEATS_SEARCH_REWARD: i32 = 1;

/// Default gap opening cost
pub const REPEATS_SEARCH_GAP_OPEN: i32 = 2;

/// Default gap extension cost
pub const REPEATS_SEARCH_GAP_EXTEND: i32 = 1;

/// Default word size
pub const REPEATS_SEARCH_WORD_SIZE: i32 = 11;

/// Default X-dropoff for ungapped
/// extension
pub const REPEATS_SEARCH_XDROP_UNGAPPED: i32 = 40;

/// Default X-dropoff for gapped
/// extension with traceback
pub const REPEATS_SEARCH_XDROP_FINAL: i32 = 90;

/// Default filter string -
/// no filtering
pub const REPEATS_SEARCH_FILTER_STRING: &core::ffi::CStr = c"F";

/// Largest gap allowed to be filled between repeat mask intervals
pub const REPEAT_MASK_LINK_VALUE: i32 = 5;

// ===== src/algo/blast/core/blast_filter.c =====

/// Constants
pub const kNuclMask: u8 = 14;

pub const kProtMask: u8 = 21;

/// Allowed length of the filtering options string.
pub const BLASTOPTIONS_BUFFER_SIZE: i32 = 128;
