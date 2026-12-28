//! Port of `include/algo/blast/core/greedy_align.h` and `src/algo/blast/core/greedy_align.c` (NCBI BLAST+ 2.17.0).


// ===== include/algo/blast/core/greedy_align.h =====

/// sequence_length / (this number) is a measure of how hard the
/// alignment code will work to find the optimal alignment; in fact
/// this gives a worst case bound on the number of loop iterations
pub const GREEDY_MAX_COST_FRACTION: i32 = 2;

/// The largest distance to be examined for an optimal alignment
pub const GREEDY_MAX_COST: i32 = 1000;

/// Bookkeeping structure for greedy alignment. When aligning
/// two sequences, the members of this structure store the
/// largest offset into the second sequence that leads to a
/// high-scoring alignment for a given start point
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SGreedyOffset {
    /// Best offset for a path ending in an insertion
    pub insert_off: i32,
    /// Best offset for a path ending in a match
    pub match_off: i32,
    /// Best offset for a path ending in a deletion
    pub delete_off: i32,
}

/// Space structure for greedy alignment algorithm
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SMBSpace {
    /// array of bookkeeping structures
    pub space_array: *mut SGreedyOffset,
    /// number of structures allocated
    pub space_allocated: i32,
    /// number of structures actually in use
    pub space_used: i32,
    /// pointer to next structure in list
    pub next: *mut SMBSpace,
}

/// All auxiliary memory needed for the greedy extension algorithm.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SGreedyAlignMem {
    /// max distance to search
    pub max_dist: i32,
    /// Xdrop value
    pub xdrop: i32,
    /// 2-D array of distances
    pub last_seq2_off: *mut *mut i32,
    /// array of maximum scores
    pub max_score: *mut i32,
    /// Like last_seq2_off but for
    /// affine searches
    pub last_seq2_off_affine: *mut *mut SGreedyOffset,
    /// bounds on ranges of diagonals
    pub diag_bounds: *mut i32,
    /// local memory pool for
    /// SGreedyOffset structs
    pub space: *mut SMBSpace,
}

/// Structure for locating high-scoring seeds for greedy alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SGreedySeed {
    /// query offset of start of run of matches
    pub start_q: i32,
    /// subject offset of start of run of matches
    pub start_s: i32,
    /// length of run of matches
    pub match_length: i32,
}

// ===== src/algo/blast/core/greedy_align.c =====

/// Signal that a diagonal is invalid
pub const kInvalidOffset: i32 = -2;
