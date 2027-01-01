//! Port of `include/algo/blast/core/blast_query_info.h` and `src/algo/blast/core/blast_query_info.c` (NCBI BLAST+ 2.17.0).

use core::mem::offset_of;
use core::ptr::null_mut;
use core::slice::{from_raw_parts, from_raw_parts_mut};
use libc::{calloc, malloc, memcpy, memset};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_FRAMES, NUM_STRANDS, SPHIQueryInfo, sfree};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_mapping, blast_query_is_protein, blast_query_is_translated, eBlastTypeBlastn, eBlastTypeMapping, eBlastTypePsiTblastn};
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_number_of_contexts};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT1_MAX, MIN, TRUE, blast_mem_dup};
use crate::algo::blast::core::pattern::{sphi_query_info_copy, sphi_query_info_free};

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
///
/// It is the same in memory as the original's: the tests give both the same functions.
#[repr(C)]
pub struct BlastQueryInfo {
    /// Index of the first element of the context array
    pub first_context: i32,
    /// Index of the last element of the context array
    last_context: i32,
    /// Number of query sequences
    pub num_queries: i32,
    /// Information per context: at least last_context + 1, from `calloc`
    contexts: *mut BlastContextInfo,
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

// As in the original; tests/layout.rs can't see the fields.
const _: () = assert!(offset_of!(BlastQueryInfo, last_context) == 4 && offset_of!(BlastQueryInfo, contexts) == 2 * size_of::<usize>());

impl BlastQueryInfo {
    /// Index of the last element of the context array
    pub fn last_context(&self) -> i32 {
        self.last_context
    }

    /// Information per context
    #[inline]
    pub fn contexts(&self) -> &[BlastContextInfo] {
        if self.contexts.is_null() {
            return &[];
        }
        // SAFETY: there are as many, which only this module allocates
        unsafe { from_raw_parts(self.contexts, (self.last_context + 1) as usize) }
    }

    pub fn contexts_mut(&mut self) -> &mut [BlastContextInfo] {
        if self.contexts.is_null() {
            return &mut [];
        }
        // SAFETY: as above
        unsafe { from_raw_parts_mut(self.contexts, (self.last_context + 1) as usize) }
    }

    /// The context array without its length
    pub fn contexts_ptr(&self) -> *const BlastContextInfo {
        self.contexts
    }

    /// Leaves only the first context, of the only query.
    pub fn set_one_context(&mut self) {
        assert!(self.last_context >= 0);
        self.last_context = 0;
        self.first_context = self.last_context;
        self.num_queries = 1;
    }
}

/// Given a context from BLAST engine core, return the query index.
/// @param context Context saved in a BlastHSP structure [in]
/// @param program Type of BLAST program [in]
/// @return Query index in a set of queries or -1 on error
pub extern "C-unwind" fn blast_get_query_index_from_context(context: i32, program: EBlastProgramType) -> i32 {
    if program == eBlastTypePsiTblastn || blast_query_is_protein(program) != 0 {
        return context;
    } else if blast_query_is_translated(program) != 0 {
        return context / NUM_FRAMES;
    } else {
        return context / NUM_STRANDS;
    }
}

/// Return the query index (zero based), given the query offset
///   in the initial HSP as the program.
/// @param query_offset Offset of the query in the initial HSP [in]
/// @param program EBlastProgramType [in]
/// @param query_info information about all the queries [in]
/// @return Query Index in a set of queries
pub extern "C-unwind" fn blast_get_query_index_from_query_offset(
    query_offset: i32,
    program: EBlastProgramType,
    query_info: &BlastQueryInfo,
) -> i32 {
    let context: i32 = b_search_context_info(query_offset, query_info);

    blast_get_query_index_from_context(context, program)
}

pub unsafe extern "C-unwind" fn blast_query_info_new(
    program: EBlastProgramType,
    num_queries: i32,
) -> *mut BlastQueryInfo {
    let k_num_contexts: u32 = blast_get_number_of_contexts(program);
    let mut retval: *mut BlastQueryInfo = null_mut();

    if num_queries <= 0 {
        return retval;
    }
    debug_assert!(k_num_contexts != 0);

    retval = calloc(1, size_of::<BlastQueryInfo>()).cast();
    if retval.is_null() {
        return blast_query_info_free(retval);
    }

    (*retval).num_queries = num_queries;

    (*retval).first_context = 0;
    (*retval).last_context = ((*retval).num_queries as u32 * k_num_contexts - 1) as i32;

    (*retval).contexts = calloc(((*retval).last_context + 1) as usize, size_of::<BlastContextInfo>()).cast();

    if (*retval).contexts.is_null() {
        return blast_query_info_free(retval);
    } else {
        let mut i: i32;
        i = 0;
        while i < (*retval).last_context + 1 {
            (*(*retval).contexts.offset(i as isize)).query_index =
                blast_get_query_index_from_context(i, program);
            debug_assert!((*(*retval).contexts.offset(i as isize)).query_index != -1);

            (*(*retval).contexts.offset(i as isize)).frame = blast_context_to_frame(program, i as u32);
            debug_assert!((*(*retval).contexts.offset(i as isize)).frame as i32 != INT1_MAX);

            (*(*retval).contexts.offset(i as isize)).is_valid = TRUE;

            if blast_program_is_mapping(program) != 0 {
                (*(*retval).contexts.offset(i as isize)).segment_flags = eNoSegments as i32;
            }
            i += 1;
        }
    }

    retval
}

pub unsafe extern "C-unwind" fn blast_query_info_free(mut query_info: *mut BlastQueryInfo) -> *mut BlastQueryInfo {
    if !query_info.is_null() {
        sfree!((*query_info).contexts);
        (*query_info).pattern_info = sphi_query_info_free((*query_info).pattern_info);
        sfree!(query_info);
    }
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_query_info_dup(query_info: *const BlastQueryInfo) -> *mut BlastQueryInfo {
    let retval: *mut BlastQueryInfo = blast_mem_dup(query_info.cast(), size_of::<BlastQueryInfo>()).cast();
    let num_contexts: i32 = (*query_info).last_context + 1;

    (*retval).contexts =
        blast_mem_dup((*query_info).contexts.cast(), num_contexts as usize * size_of::<BlastContextInfo>())
            .cast();

    if !(*query_info).pattern_info.is_null() {
        (*retval).pattern_info = sphi_query_info_copy((*query_info).pattern_info);
    }

    retval
}

/// Calculates length of the DNA query from the BlastQueryInfo structure that
/// contains context information for translated frames for a set of queries.
/// @param query_info Query information containing data for all contexts [in]
/// @param query_index Which query to find DNA length for?
/// @return DNA length of the query, calculated as sum of 3 protein frame lengths,
///         plus 2, because 2 last nucleotide residues do not have a
///         corresponding codon.
pub extern "C-unwind" fn s_get_translated_query_dna_length(
    query_info: &BlastQueryInfo,
    query_index: i32,
) -> i32 {
    let mut start_context: i32 = NUM_FRAMES * query_index;
    let mut dna_length: i32 = 2;
    let mut index: i32;

    /* Make sure that query index is within appropriate range, and that this is
    really a translated search */
    debug_assert!(query_index < query_info.num_queries);
    debug_assert!(start_context < query_info.last_context);

    /* If only reverse strand is searched, then forward strand contexts don't
    have lengths information */
    if query_info.contexts()[start_context as usize].query_length == 0 {
        start_context += 3;
    }

    index = start_context;
    while index < start_context + 3 {
        dna_length += query_info.contexts()[index as usize].query_length;
        index += 1;
    }

    dna_length
}

/// Obtains the sequence length for a given query in the query, without taking
/// into consideration any applicable translations
/// @param qinfo BlastQueryInfo structure [in]
/// @param program CORE program type [in]
/// @param query_index number of the query
/// (query_index < BlastQueryInfo::num_queries) [in]
/// @return the length of the query sequence requested
pub extern "C-unwind" fn blast_query_info_get_query_length(
    qinfo: &BlastQueryInfo,
    program: EBlastProgramType,
    query_index: i32,
) -> i32 {
    let k_num_contexts: u32 = blast_get_number_of_contexts(program);
    debug_assert!(query_index < qinfo.num_queries);

    if blast_query_is_translated(program) != 0 {
        return s_get_translated_query_dna_length(qinfo, query_index);
    } else if program == eBlastTypeBlastn || program == eBlastTypeMapping {
        let mut retval: i32 =
            qinfo.contexts()[(query_index as u32 * k_num_contexts) as usize].query_length;
        if retval <= 0 {
            retval =
                qinfo.contexts()[(query_index as u32 * k_num_contexts + 1) as usize].query_length;
        }
        return retval;
    } else {
        return qinfo.contexts()[(query_index as u32 * k_num_contexts) as usize].query_length;
    }
}

/// FIXME: should the EBlastProgramType be added as a member of the
/// BlastQueryInfo structure? Without it, there's many operations that can't be
/// done, so it doesn't make sense to have them separate...
pub extern "C-unwind" fn blast_query_info_get_eff_search_space(
    qinfo: &BlastQueryInfo,
    program: EBlastProgramType,
    query_index: i32,
) -> i64 {
    let mut retval: i64 = 0;
    let mut i: i32 = 0;
    let k_num_contexts: i32 = blast_get_number_of_contexts(program) as i32;
    debug_assert!(query_index < qinfo.num_queries);

    i = query_index * k_num_contexts;
    while i < (query_index + 1) * k_num_contexts {
        retval = qinfo.contexts()[i as usize].eff_searchsp;
        if retval != 0 {
            break;
        }
        i += 1;
    }
    retval
}

/// Set a query sequence's search space
/// @param qinfo BlastQueryInfo structure [in]
/// @param program CORE program type [in]
/// @param query_index number of the query
/// (query_index < BlastQueryInfo::num_queries) [in]
/// @param eff_searchsp the effective search space to use [in]
pub extern "C-unwind" fn blast_query_info_set_eff_search_space(
    qinfo: &mut BlastQueryInfo,
    program: EBlastProgramType,
    query_index: i32,
    eff_searchsp: i64,
) {
    let mut i: i32 = 0;
    let k_num_contexts: i32 = blast_get_number_of_contexts(program) as i32;
    debug_assert!(query_index < qinfo.num_queries);

    i = query_index * k_num_contexts;
    while i < (query_index + 1) * k_num_contexts {
        qinfo.contexts_mut()[i as usize].eff_searchsp = eff_searchsp;
        i += 1;
    }
}

/// Search BlastContextInfo structures for the specified offset
pub extern "C-unwind" fn b_search_context_info(n: i32, a: &BlastQueryInfo) -> i32 {
    let mut m: i32 = 0;
    let mut b: i32 = 0;
    let mut e: i32 = 0;
    let mut size: i32 = 0;

    size = a.last_context + 1;

    if a.min_length > 0 && a.max_length > 0 && a.first_context == 0 {
        b = MIN(n as u32 / (a.max_length + 1), (size - 1) as u32) as i32;
        e = MIN(n as u32 / (a.min_length + 1) + 1, size as u32) as i32;
        debug_assert!(e <= size);
    } else {
        b = 0;
        e = size;
    }

    while b < e - 1 {
        m = (b + e) / 2;
        // SAFETY: 0 <= b <= m < e <= size, and there are `size` contexts. This runs for each word hit, so without a check
        if unsafe { (*a.contexts.add(m as usize)).query_offset } > n {
            e = m;
        } else {
            b = m;
        }
    }
    b
}

/// Get the number of bytes required for the concatenated sequence
/// buffer, given a query info structure.  The context data should
/// already be assigned.
/// @param qinfo  Query info structure. [in/out]
/// @return Number of bytes for all queries and inter-query marks.
pub extern "C-unwind" fn query_info_get_seq_buf_len(qinfo: &BlastQueryInfo) -> u32 {
    let cinfo: &BlastContextInfo = &qinfo.contexts()[qinfo.last_context as usize];
    (cinfo.query_offset + cinfo.query_length + (if cinfo.query_length != 0 { 2 } else { 1 })) as u32
}

pub unsafe extern "C-unwind" fn context_offsets_to_offset_array(info: *const BlastQueryInfo) -> *mut i32 {
    /* The Many Values of 'Length'
     *
     * 1. info->last_context: the index of the last query offset.
     *
     * 2. count: the number of query offsets.
     *
     * 3. count + 1: the size of the output array (has an 'extra'
     *    member so as to communicate the last sequence length).
     *
     * 4. sz: the size of the context object array
     */
    let count: u32 = ((*info).last_context + 1) as u32;
    let sz: u32 = (size_of::<i32>() * (count + 1) as usize) as u32;
    let mut frame: u32 = 0;
    let mut result: *mut i32 = null_mut();

    debug_assert!(!info.is_null());
    debug_assert!(!(*info).contexts.is_null());

    result = malloc(sz as usize).cast();
    memset(result.cast(), 0, sz as usize);

    frame = 0;
    while frame < count {
        *result.add(frame as usize) = (*(*info).contexts.add(frame as usize)).query_offset;
        frame += 1;
    }

    /* One more entry, provides length info for last element. */
    *result.add(count as usize) = (*(*info).contexts.add((count - 1) as usize)).query_offset;

    if (*(*info).contexts.add((count - 1) as usize)).query_length != 0 {
        *result.add(count as usize) += (*(*info).contexts.add((count - 1) as usize)).query_length + 1;
    }

    result
}

/// Copy the context query offsets from an array of Int4, allocating
/// the context array if needed.
/// @param info Destination for the values.
/// @param new_offsets Array of values to copy from.
/// @param prog        The blast program type.
pub unsafe extern "C-unwind" fn offset_array_to_context_offsets(
    info: *mut BlastQueryInfo,
    new_offsets: *mut i32,
    prog: EBlastProgramType,
) {
    let count: u32 = ((*info).last_context + 1) as u32;
    let mut i: u32 = 0;

    debug_assert!(!info.is_null());
    debug_assert!(!new_offsets.is_null());

    if (*info).contexts.is_null() {
        (*info).contexts = calloc(count as usize, size_of::<BlastContextInfo>()).cast();
    }

    i = 0;
    while i < count {
        let mut distance: i32 = 0;

        (*(*info).contexts.add(i as usize)).query_offset = *new_offsets.add(i as usize);

        distance = *new_offsets.add((i + 1) as usize) - *new_offsets.add(i as usize);
        (*(*info).contexts.add(i as usize)).query_length = if distance != 0 { distance - 1 } else { 0 };

        /* Set the frame and query index */
        (*(*info).contexts.add(i as usize)).frame = blast_context_to_frame(prog, i);

        (*(*info).contexts.add(i as usize)).query_index = blast_get_query_index_from_context(i as i32, prog);
        i += 1;
    }
}

/// Create auxiliary query structures with all data corresponding
/// to a single query sequence within a concatenated set. Allocates the
/// structures if the pointers are NULL on input; otherwise only changes the
/// contents.
/// @param one_query_info_ptr Pointer to the query information structure for a
///                           single query. Allocated and filled here, so the
///                           caller of this function will be responsible for
///                           freeing it. [out]
/// @param one_query_ptr Pointer to the query sequence block structure; allocated
///                      here, but the contents are not allocated; it is still
///                      safe to free by the caller after use. [out]
/// @param query_info Query information structure containing information about a
///                   concatenated set. [in]
/// @param query Query sequence block corresponding to a concatenated set of
///              queries. [in]
/// @param query_index Which query index to create the auxiliary structures
///                    for? [in]
/// @return -1 if memory allocation failed; 0 on success
pub unsafe extern "C-unwind" fn blast_get_one_query_structs(
    one_query_info_ptr: *mut *mut BlastQueryInfo,
    one_query_ptr: *mut *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    query: *mut BLAST_SequenceBlk,
    query_index: i32,
) -> i16 {
    let num_frames: i32;
    let mut index: i32;
    let first_context: i32;
    let query_offset: i32;
    let mut one_query_info: *mut BlastQueryInfo = null_mut();
    let mut one_query: *mut BLAST_SequenceBlk = null_mut();

    if one_query_info_ptr.is_null()
        || one_query_ptr.is_null()
        || query_info.is_null()
        || query.is_null()
        || query_index >= (*query_info).num_queries
    {
        return -1;
    }

    num_frames = (*query_info).last_context / (*query_info).num_queries + 1;
    first_context = query_index * num_frames;
    query_offset = (*(*query_info).contexts.offset(first_context as isize)).query_offset;

    one_query_info = *one_query_info_ptr;
    /* If this hasn't been already done, allocate new query information
    structure. */
    if one_query_info.is_null() {
        one_query_info = calloc(1, size_of::<BlastQueryInfo>()).cast();
        *one_query_info_ptr = one_query_info;
        (*one_query_info).contexts = calloc(num_frames as usize, size_of::<BlastContextInfo>()).cast();
    }
    one_query = *one_query_ptr;
    /* If this hasn't been already done, allocate new sequence block. */
    if one_query.is_null() {
        one_query = calloc(1, size_of::<BLAST_SequenceBlk>()).cast();
        *one_query_ptr = one_query;
    }
    if one_query_info.is_null() || one_query.is_null() {
        return -1;
    }

    (*one_query_info).num_queries = 1;
    (*one_query_info).last_context = num_frames - 1;

    memcpy(
        (*one_query_info).contexts.cast(),
        (*query_info).contexts.offset(first_context as isize).cast(),
        num_frames as usize * size_of::<BlastContextInfo>(),
    );

    /* Make context offsets relative to this query. */
    index = 0;
    while index < num_frames {
        (*(*one_query_info).contexts.offset(index as isize)).query_offset -= query_offset;
        index += 1;
    }

    /* Fill the sequence block information for this one query. */
    memset(one_query.cast(), 0, size_of::<BLAST_SequenceBlk>());
    (*one_query).sequence = (*query).sequence.offset(query_offset as isize);
    (*one_query).length = (*(*one_query_info).contexts.offset((num_frames - 1) as isize)).query_offset
        + (*(*one_query_info).contexts.offset((num_frames - 1) as isize)).query_length;
    (*one_query).sequence_allocated = FALSE;
    (*one_query).oid = query_index;

    0
}
