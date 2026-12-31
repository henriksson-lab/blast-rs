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
pub struct SSplitQueryBlk {
    /// Total number of chunks
    pub num_chunks: u32,
    /// Mapping of chunk number->query
    /// indices
    pub chunk_query_map: Vec<SQueriesPerChunk>,
    /// Mapping of chunk number->context
    /// number
    pub chunk_ctx_map: Vec<SContextsPerChunk>,
    /// Mapping of chunk
    /// number->context offsets for
    /// each of the contexts in that
    /// chunk (used to correct HSP
    /// ranges)
    pub chunk_offset_map: Vec<SContextOffsetsPerChunk>,
    /// This chunk's boundaries
    pub chunk_bounds: Vec<SQueryChunkBoundary>,
    /// Size (# of bases/residues) of
    /// overlap between query chunks
    pub chunk_overlap_sz: usize,
    /// Allows merging HSPs with gap
    pub gapped_merge: Boolean,
}

// ===== src/algo/blast/core/split_query.c =====

pub const kBadParameter: i16 = -1;

pub const kInvalidContext: i32 = -1;

/// Allocate a new instance of SSplitQueryBlk, which has no queries yet. There is none without chunks.
pub fn split_query_blk_new(num_chunks: u32, gapped_merge: Boolean) -> Option<SSplitQueryBlk> {
    if num_chunks == 0 {
        return None;
    }

    let n = num_chunks as usize;
    Some(SSplitQueryBlk {
        num_chunks,
        chunk_query_map: vec![vec![]; n],
        chunk_ctx_map: vec![vec![]; n],
        chunk_offset_map: vec![vec![]; n],
        chunk_bounds: vec![SSeqRange { left: 0, right: 0 }; n],
        chunk_overlap_sz: 0,
        gapped_merge,
    })
}

/// Determines whether HSPs on different diagnonals may be merged
/// @param squery_blk split query block structure [in]
/// @return TRUE if possible, FALSE otherwise
pub fn split_query_blk_allow_gap(squery_blk: &SSplitQueryBlk) -> Boolean {
    (squery_blk.gapped_merge != 0) as Boolean
}

/// Set the query chunk's bounds with respect to the full sized concatenated
/// query
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to assign bounds [in]
/// @param starting_offset starting offset of this chunk [in]
/// @param ending_offset ending offset of this chunk [in]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub fn split_query_blk_set_chunk_bounds(squery_blk: &mut SSplitQueryBlk, chunk_num: u32, starting_offset: u32, ending_offset: u32) -> i16 {
    let Some(bounds) = squery_blk.chunk_bounds.get_mut(chunk_num as usize) else {
        return kBadParameter;
    };
    *bounds = SSeqRange { left: starting_offset as i32, right: ending_offset as i32 };
    0
}

/// Get the query chunk's bounds with respect to the full sized concatenated
/// query
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to assign bounds [in]
/// @return starting and ending offset of this chunk or None if chunk_num is invalid
pub fn split_query_blk_get_chunk_bounds(squery_blk: &SSplitQueryBlk, chunk_num: u32) -> Option<(usize, usize)> {
    let bounds = squery_blk.chunk_bounds.get(chunk_num as usize)?;
    Some((bounds.left as usize, bounds.right as usize))
}

/// Retrieve the number of queries that correspond to chunk number chunk_num
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @return the number or None if chunk_num is invalid
pub fn split_query_blk_get_num_queries_for_chunk(squery_blk: &SSplitQueryBlk, chunk_num: u32) -> Option<usize> {
    Some(squery_blk.chunk_query_map.get(chunk_num as usize)?.len())
}

/// Appends to the array of a chunk
fn s_append<T>(map: &mut [Vec<T>], chunk_num: u32, value: T) -> i16 {
    let Some(per_chunk) = map.get_mut(chunk_num as usize) else {
        return kBadParameter;
    };
    per_chunk.push(value);
    0
}

/// Add a query index to a given chunk
/// @param squery_blk split query block structure [in]
/// @param query_index query index to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub fn split_query_blk_add_query_to_chunk(squery_blk: &mut SSplitQueryBlk, query_index: u32, chunk_num: u32) -> i16 {
    s_append(&mut squery_blk.chunk_query_map, chunk_num, query_index)
}

/// Add a query context index to a given chunk
/// @param squery_blk split query block structure [in]
/// @param ctx_index query context index to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub fn split_query_blk_add_context_to_chunk(squery_blk: &mut SSplitQueryBlk, ctx_index: i32, chunk_num: u32) -> i16 {
    s_append(&mut squery_blk.chunk_ctx_map, chunk_num, ctx_index)
}

/// Add a context offset to a given chunk
/// @param squery_blk split query block structure [in]
/// @param offset the context offset to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub fn split_query_blk_add_context_offset_to_chunk(squery_blk: &mut SSplitQueryBlk, offset: u32, chunk_num: u32) -> i16 {
    s_append(&mut squery_blk.chunk_offset_map, chunk_num, offset)
}

/// Retrieve an array of query indices for the requested chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @return indices for the chunk requested or None if chunk_num is invalid
pub fn split_query_blk_get_query_indices_for_chunk(squery_blk: &SSplitQueryBlk, chunk_num: u32) -> Option<&[u32]> {
    squery_blk.chunk_query_map.get(chunk_num as usize).map(|x| &x[..])
}

/// Retrieve an array of query contexts for the requested chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @return contexts for the chunk requested or None if chunk_num is invalid
pub fn split_query_blk_get_query_contexts_for_chunk(squery_blk: &SSplitQueryBlk, chunk_num: u32) -> Option<&[i32]> {
    squery_blk.chunk_ctx_map.get(chunk_num as usize).map(|x| &x[..])
}

/// Retrieve an array of context offsets for the requested chunk. Each
/// offset is the correction needed for the query range of HSPs found
/// in the specified chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @return offsets for the contexts in the requested chunk or None if chunk_num is invalid
pub fn split_query_blk_get_context_offsets_for_chunk(squery_blk: &SSplitQueryBlk, chunk_num: u32) -> Option<&[u32]> {
    squery_blk.chunk_offset_map.get(chunk_num as usize).map(|x| &x[..])
}

/// Sets the query chunk overlap size
/// @param squery_blk split query block structure [in]
/// @param size size of the chunk overlap size [in]
pub fn split_query_blk_set_chunk_overlap_size(squery_blk: &mut SSplitQueryBlk, size: usize) {
    squery_blk.chunk_overlap_sz = size;
}

/// Returns the query chunk overlap size
/// @param squery_blk split query block structure [in]
/// @return chunk overlap size, 0 if value wasn't set
pub fn split_query_blk_get_chunk_overlap_size(squery_blk: &SSplitQueryBlk) -> usize {
    squery_blk.chunk_overlap_sz
}
