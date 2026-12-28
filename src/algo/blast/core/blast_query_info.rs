//! Port of `include/algo/blast/core/blast_query_info.h` and `src/algo/blast/core/blast_query_info.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::SPHIQueryInfo;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_query_info.h =====

/// Information about paired segments (for mapping short reads)
pub type EMagicBlastSegmentInfo = u32;
/// Sequence is not part of a pair
pub const eNoSegments: EMagicBlastSegmentInfo = 0;
/// The first sequence of a pair
pub const fFirstSegmentFlag: EMagicBlastSegmentInfo = 1;
/// The last sequence of a pair
pub const fLastSegmentFlag: EMagicBlastSegmentInfo = 1 << 1;
/// The other segment is not present (did not
/// pass quality filtering
pub const fPartialFlag: EMagicBlastSegmentInfo = 1 << 2;
/// The first sequence of a pair with
/// both sequences read and accepted
pub const eFirstSegment: EMagicBlastSegmentInfo = fFirstSegmentFlag;
/// The last sequence of a pair with
/// both sequences read and accepted
pub const eLastSegment: EMagicBlastSegmentInfo = fLastSegmentFlag;

/// The context related information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastContextInfo {
    /// Offset of this query, strand or frame in the
    /// concatenated super-query.
    pub query_offset: i32,
    /// Length of this query, strand or frame
    pub query_length: i32,
    /// Effective search space for this context.
    pub eff_searchsp: i64,
    /// Length adjustment for boundary conditions
    pub length_adjustment: i32,
    /// Index of query (same for all frames)
    pub query_index: i32,
    /// Frame number (-1, -2, -3, 0, 1, 2, or 3)
    pub frame: i8,
    /// Determine if this context is valid or not.
    /// This field should be set only by the setup code
    /// and read by subsequent stages of the BLAST search
    pub is_valid: Boolean,
    /// Flags describing segments for paired reads
    pub segment_flags: i32,
}

/// The query related information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastQueryInfo {
    /// Index of the first element of the context array
    pub first_context: i32,
    /// Index of the last element of the context array
    pub last_context: i32,
    /// Number of query sequences
    pub num_queries: i32,
    /// Information per context
    pub contexts: *mut BlastContextInfo,
    /// Length of the longest among the concatenated
    /// queries
    pub max_length: u32,
    /// Length of the shortest among the concatenated
    /// queries
    pub min_length: u32,
    /// Counts of PHI BLAST pattern
    /// occurrences, used in PHI BLAST only.
    pub pattern_info: *mut SPHIQueryInfo,
}
