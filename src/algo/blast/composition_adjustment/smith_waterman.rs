//! Port of `include/algo/blast/composition_adjustment/smith_waterman.h` and `src/algo/blast/composition_adjustment/smith_waterman.c` (NCBI BLAST+ 2.17.0).


// ===== include/algo/blast/composition_adjustment/smith_waterman.h =====

/// An instance of Blast_ForbiddenRanges is used by the Smith-Waterman
/// algorithm to represent ranges in the database that are not to be
/// aligned.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ForbiddenRanges {
    /// True if there are no forbidden ranges
    pub is_empty: i32,
    /// how many forbidden ranges at each
    /// database position
    pub num_forbidden: *mut i32,
    /// forbidden ranges for each database
    /// position
    pub ranges: *mut *mut i32,
    /// length of the query sequence
    pub capacity: i32,
}

// ===== src/algo/blast/composition_adjustment/smith_waterman.c =====

/// A structure used internally by the Smith-Waterman algorithm to
/// represent gaps
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SwGapInfo {
    /// score if opening a gap
    pub no_gap: i32,
    /// score if continuing a gap
    pub gap_exists: i32,
}
