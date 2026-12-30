//! Port of `include/algo/blast/core/split_query.h` and `src/algo/blast/core/split_query.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, malloc, memcpy};
use crate::algo::blast::core::blast_def::{SSeqRange, sfree};
use crate::algo::blast::core::blast_dynarray::{SDynamicInt4Array, SDynamicUint4Array, dynamic_int4_array_append, dynamic_int4_array_free, dynamic_int4_array_new, dynamic_uint4_array_append, dynamic_uint4_array_free, dynamic_uint4_array_new};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE, UINT4_MAX};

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

pub unsafe extern "C-unwind" fn split_query_blk_new(num_chunks: u32, gapped_merge: Boolean) -> *mut SSplitQueryBlk {
    let mut retval: *mut SSplitQueryBlk = null_mut();

    if num_chunks == 0 {
        return retval;
    }

    retval = calloc(1, size_of::<SSplitQueryBlk>()).cast();
    if retval.is_null() {
        return split_query_blk_free(retval);
    }
    (*retval).num_chunks = num_chunks;
    (*retval).gapped_merge = gapped_merge;

    (*retval).chunk_query_map = calloc(num_chunks as usize, size_of::<*mut SQueriesPerChunk>()).cast();
    if (*retval).chunk_query_map.is_null() {
        return split_query_blk_free(retval);
    }

    {
        {
            let mut i: u32;
            i = 0;
            while i < (*retval).num_chunks {
                *(*retval).chunk_query_map.add(i as usize) = dynamic_uint4_array_new();
                if (*(*retval).chunk_query_map.add(i as usize)).is_null() {
                    return split_query_blk_free(retval);
                }
                i += 1;
            }
        }
    }

    (*retval).chunk_ctx_map = calloc(num_chunks as usize, size_of::<*mut SContextsPerChunk>()).cast();
    if (*retval).chunk_ctx_map.is_null() {
        return split_query_blk_free(retval);
    }

    {
        {
            let mut i: u32;
            i = 0;
            while i < (*retval).num_chunks {
                *(*retval).chunk_ctx_map.add(i as usize) = dynamic_int4_array_new();
                if (*(*retval).chunk_ctx_map.add(i as usize)).is_null() {
                    return split_query_blk_free(retval);
                }
                i += 1;
            }
        }
    }

    (*retval).chunk_offset_map =
        calloc(num_chunks as usize, size_of::<*mut SContextOffsetsPerChunk>()).cast();
    if (*retval).chunk_offset_map.is_null() {
        return split_query_blk_free(retval);
    }

    {
        {
            let mut i: u32;
            i = 0;
            while i < (*retval).num_chunks {
                *(*retval).chunk_offset_map.add(i as usize) = dynamic_uint4_array_new();
                if (*(*retval).chunk_offset_map.add(i as usize)).is_null() {
                    return split_query_blk_free(retval);
                }
                i += 1;
            }
        }
    }

    (*retval).chunk_bounds = calloc(num_chunks as usize, size_of::<SQueryChunkBoundary>()).cast();
    if (*retval).chunk_bounds.is_null() {
        return split_query_blk_free(retval);
    }

    retval
}

pub unsafe extern "C-unwind" fn split_query_blk_free(mut squery_blk: *mut SSplitQueryBlk) -> *mut SSplitQueryBlk {
    if squery_blk.is_null() {
        return null_mut();
    }

    if !(*squery_blk).chunk_query_map.is_null() {
        let mut i: u32;
        i = 0;
        while i < (*squery_blk).num_chunks {
            dynamic_uint4_array_free(*(*squery_blk).chunk_query_map.add(i as usize));
            i += 1;
        }
        sfree!((*squery_blk).chunk_query_map);
    }

    if !(*squery_blk).chunk_ctx_map.is_null() {
        let mut i: u32;
        i = 0;
        while i < (*squery_blk).num_chunks {
            dynamic_int4_array_free(*(*squery_blk).chunk_ctx_map.add(i as usize));
            i += 1;
        }
        sfree!((*squery_blk).chunk_ctx_map);
    }

    if !(*squery_blk).chunk_offset_map.is_null() {
        let mut i: u32;
        i = 0;
        while i < (*squery_blk).num_chunks {
            dynamic_uint4_array_free(*(*squery_blk).chunk_offset_map.add(i as usize));
            i += 1;
        }
        sfree!((*squery_blk).chunk_offset_map);
    }

    if !(*squery_blk).chunk_bounds.is_null() {
        sfree!((*squery_blk).chunk_bounds);
    }

    sfree!(squery_blk);
    null_mut()
}

/// Determines whether HSPs on different diagnonals may be merged
/// @param squery_blk split query block structure [in]
/// @return TRUE if possible, FALSE otherwise
pub unsafe extern "C-unwind" fn split_query_blk_allow_gap(squery_blk: *mut SSplitQueryBlk) -> Boolean {
    if !squery_blk.is_null() && (*squery_blk).gapped_merge != 0 {
        return TRUE;
    }
    FALSE
}

/// Set the query chunk's bounds with respect to the full sized concatenated
/// query
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to assign bounds [in]
/// @param starting_offset starting offset of this chunk [in]
/// @param ending_offset ending offset of this chunk [in]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub unsafe extern "C-unwind" fn split_query_blk_set_chunk_bounds(
    squery_blk: *mut SSplitQueryBlk,
    chunk_num: u32,
    starting_offset: u32,
    ending_offset: u32,
) -> i16 {
    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }
    (*(*squery_blk).chunk_bounds.add(chunk_num as usize)).left = starting_offset as i32;
    (*(*squery_blk).chunk_bounds.add(chunk_num as usize)).right = ending_offset as i32;
    0
}

/// Get the query chunk's bounds with respect to the full sized concatenated
/// query
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to assign bounds [in]
/// @param starting_offset starting offset of this chunk [in|out]
/// @param ending_offset ending offset of this chunk [in|out]
/// @return 0 on success or kBadParameter if chunk_num is invalid
pub unsafe extern "C-unwind" fn split_query_blk_get_chunk_bounds(
    squery_blk: *const SSplitQueryBlk,
    chunk_num: u32,
    starting_offset: *mut usize,
    ending_offset: *mut usize,
) -> i16 {
    if squery_blk.is_null()
        || starting_offset.is_null()
        || ending_offset.is_null()
        || chunk_num >= (*squery_blk).num_chunks
    {
        return kBadParameter;
    }
    *starting_offset = (*(*squery_blk).chunk_bounds.add(chunk_num as usize)).left as usize;
    *ending_offset = (*(*squery_blk).chunk_bounds.add(chunk_num as usize)).right as usize;
    0
}

/// Retrieve the number of queries that correspond to chunk number chunk_num
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @param num_queries the return value of this function [in|out]
/// @return 0 on success or kBadParameter
pub unsafe extern "C-unwind" fn split_query_blk_get_num_queries_for_chunk(
    squery_blk: *const SSplitQueryBlk,
    chunk_num: u32,
    num_queries: *mut usize,
) -> i16 {
    if squery_blk.is_null() || num_queries.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }
    *num_queries = (**(*squery_blk).chunk_query_map.add(chunk_num as usize)).num_used as usize;
    0
}

/// Add a query index to a given chunk
/// @param squery_blk split query block structure [in]
/// @param query_index query index to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_add_query_to_chunk(
    squery_blk: *mut SSplitQueryBlk,
    query_index: u32,
    chunk_num: u32,
) -> i16 {
    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }
    dynamic_uint4_array_append(*(*squery_blk).chunk_query_map.add(chunk_num as usize), query_index)
}

/// Add a query context index to a given chunk
/// @param squery_blk split query block structure [in]
/// @param ctx_index query context index to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_add_context_to_chunk(
    squery_blk: *mut SSplitQueryBlk,
    ctx_index: i32,
    chunk_num: u32,
) -> i16 {
    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }
    dynamic_int4_array_append(*(*squery_blk).chunk_ctx_map.add(chunk_num as usize), ctx_index)
}

/// Add a context offset to a given chunk
/// @param squery_blk split query block structure [in]
/// @param offset the context offset to assign [in]
/// @param chunk_num number of chunk to assign query index [in]
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_add_context_offset_to_chunk(
    squery_blk: *mut SSplitQueryBlk,
    offset: u32,
    chunk_num: u32,
) -> i16 {
    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }
    dynamic_uint4_array_append(*(*squery_blk).chunk_offset_map.add(chunk_num as usize), offset)
}

/// Retrieve an array of query indices for the requested chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @param query_indices indices for the chunk requested, this will be allocated
/// in this function and the last element in the array will be assigned the
/// value UINT4_MAX. Caller is responsible for deallocating this.
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_get_query_indices_for_chunk(
    squery_blk: *const SSplitQueryBlk,
    chunk_num: u32,
    query_indices: *mut *mut u32,
) -> i16 {
    let mut queries_per_chunk: *mut SQueriesPerChunk = null_mut();
    let mut retval: *mut u32 = null_mut();

    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks || query_indices.is_null() {
        return kBadParameter;
    }

    *query_indices = null_mut();
    queries_per_chunk = *(*squery_blk).chunk_query_map.add(chunk_num as usize);

    /* Prepare the return value */
    retval = malloc(((*queries_per_chunk).num_used + 1) as usize * size_of::<u32>()).cast();
    if retval.is_null() {
        return kOutOfMemory;
    }
    memcpy(
        retval.cast(),
        (*queries_per_chunk).data.cast(),
        (*queries_per_chunk).num_used as usize * size_of::<u32>(),
    );
    *retval.add((*queries_per_chunk).num_used as usize) = UINT4_MAX;
    *query_indices = retval;
    0
}

/// Retrieve an array of query contexts for the requested chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @param query_contexts contexts for the chunk requested, this will be
/// allocated in this function, caller is responsible for deallocating this.
/// @param num_query_contexts size of the returned array in query_contexts
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_get_query_contexts_for_chunk(
    squery_blk: *const SSplitQueryBlk,
    chunk_num: u32,
    query_contexts: *mut *mut i32,
    num_query_contexts: *mut u32,
) -> i16 {
    let mut contexts_per_chunk: *mut SContextsPerChunk = null_mut();
    let mut retval: *mut i32 = null_mut();

    if squery_blk.is_null()
        || chunk_num >= (*squery_blk).num_chunks
        || query_contexts.is_null()
        || num_query_contexts.is_null()
    {
        return kBadParameter;
    }

    *query_contexts = null_mut();
    contexts_per_chunk = *(*squery_blk).chunk_ctx_map.add(chunk_num as usize);

    /* Prepare the return value */
    *num_query_contexts = 0;
    retval = malloc((*contexts_per_chunk).num_used as usize * size_of::<i32>()).cast();
    if retval.is_null() {
        return kOutOfMemory;
    }
    memcpy(
        retval.cast(),
        (*contexts_per_chunk).data.cast(),
        (*contexts_per_chunk).num_used as usize * size_of::<i32>(),
    );
    *num_query_contexts = (*contexts_per_chunk).num_used;
    *query_contexts = retval;
    0
}

/// Retrieve an array of context offsets for the requested chunk. Each
/// offset is the correction needed for the query range of HSPs found
/// in the specified chunk
/// @param squery_blk split query block structure [in]
/// @param chunk_num number of chunk to retrieve query indices [in]
/// @param context_offsets offsets for the contexts in the requested chunk,
///                   this will be allocated in this function and the last
///                   element in the array will be assigned the value UINT4_MAX.
///                   Caller is responsible for deallocating this.
/// @return 0 on success or kOutOfMemory
pub unsafe extern "C-unwind" fn split_query_blk_get_context_offsets_for_chunk(
    squery_blk: *const SSplitQueryBlk,
    chunk_num: u32,
    context_offsets: *mut *mut u32,
) -> i16 {
    let mut offsets_per_chunk: *mut SContextOffsetsPerChunk = null_mut();
    let mut retval: *mut u32 = null_mut();

    if squery_blk.is_null() || chunk_num >= (*squery_blk).num_chunks {
        return kBadParameter;
    }

    *context_offsets = null_mut();
    offsets_per_chunk = *(*squery_blk).chunk_offset_map.add(chunk_num as usize);

    /* Prepare the return value */
    retval = malloc(((*offsets_per_chunk).num_used + 1) as usize * size_of::<u32>()).cast();
    if retval.is_null() {
        return kOutOfMemory;
    }
    memcpy(
        retval.cast(),
        (*offsets_per_chunk).data.cast(),
        (*offsets_per_chunk).num_used as usize * size_of::<u32>(),
    );
    *retval.add((*offsets_per_chunk).num_used as usize) = UINT4_MAX;
    *context_offsets = retval;
    0
}

/// Sets the query chunk overlap size
/// @param squery_blk split query block structure [in]
/// @param size size of the chunk overlap size [in]
/// @return 0 on success or kBadParameter is squery_blk is NULL
pub unsafe extern "C-unwind" fn split_query_blk_set_chunk_overlap_size(
    squery_blk: *mut SSplitQueryBlk,
    size: usize,
) -> i16 {
    if squery_blk.is_null() {
        return kBadParameter;
    }
    (*squery_blk).chunk_overlap_sz = size;
    0
}

/// Returns the query chunk overlap size
/// @param squery_blk split query block structure [in]
/// @return chunk overlap size, 0 if value wasn't set or kBadParameter if
/// squery_blk is NULL
pub unsafe extern "C-unwind" fn split_query_blk_get_chunk_overlap_size(squery_blk: *const SSplitQueryBlk) -> usize {
    if squery_blk.is_null() {
        return kBadParameter as usize;
    }
    (*squery_blk).chunk_overlap_sz
}
