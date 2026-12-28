//! Port of `include/algo/blast/core/split_query.h` and `src/algo/blast/core/split_query.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::SSeqRange;
use crate::algo::blast::core::blast_dynarray::{SDynamicInt4Array, SDynamicUint4Array};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/split_query.h =====

/// Forward declaration of dynamic array
pub type SQueriesPerChunk = SDynamicUint4Array;

/// Forward declaration of dynamic array
pub type SContextsPerChunk = SDynamicInt4Array;

/// Forward declaration of dynamic array
pub type SContextOffsetsPerChunk = SDynamicUint4Array;

/// Convenience typedef
pub type SQueryChunkBoundary = SSeqRange;

/// Structure to keep track of which query sequences are allocated to each
/// query chunk
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSplitQueryBlk {
    /// Total number of chunks
    pub num_chunks: u32,
    /// Mapping of chunk number->query
    /// indices
    pub chunk_query_map: *mut *mut SQueriesPerChunk,
    /// Mapping of chunk number->context
    /// number
    pub chunk_ctx_map: *mut *mut SContextsPerChunk,
    /// Mapping of chunk
    /// number->context offsets for
    /// each of the contexts in that
    /// chunk (used to correct HSP
    /// ranges)
    pub chunk_offset_map: *mut *mut SContextOffsetsPerChunk,
    /// This chunk's boundaries
    pub chunk_bounds: *mut SQueryChunkBoundary,
    /// Size (# of bases/residues) of
    /// overlap between query chunks
    pub chunk_overlap_sz: usize,
    /// Allows merging HSPs with gap
    pub gapped_merge: Boolean,
}

// ===== src/algo/blast/core/split_query.c =====

pub const kBadParameter: i16 = -1;

pub const kOutOfMemory: i16 = -2;

pub const kInvalidContext: i32 = -1;
