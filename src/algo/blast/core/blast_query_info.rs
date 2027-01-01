//! Port of `include/algo/blast/core/blast_query_info.h` and `src/algo/blast/core/blast_query_info.c` (NCBI BLAST+ 2.17.0).

use core::mem::offset_of;
use core::ptr::{null, null_mut};
use core::slice::{from_raw_parts, from_raw_parts_mut};
use libc::{calloc, memset};
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_FRAMES, NUM_STRANDS, SPHIQueryInfo};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_mapping, blast_query_is_protein, blast_query_is_translated, eBlastTypeBlastn, eBlastTypeMapping, eBlastTypePsiTblastn};
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_number_of_contexts};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT1_MAX, MIN, TRUE};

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
#[derive(Clone, Copy, Default)]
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
#[derive(Clone)]
pub struct BlastQueryInfo {
    /// Index of the first element of the context array
    pub first_context: i32,
    /// Index of the last element of the context array
    last_context: i32,
    /// Number of query sequences
    pub num_queries: i32,
    /// Information per context: at least last_context + 1
    contexts: Option<CArray<BlastContextInfo>>,
    /// Length of the longest among the concatenated
    /// queries
    pub max_length: u32,
    /// Length of the shortest among the concatenated
    /// queries
    pub min_length: u32,
    /// Counts of PHI BLAST pattern
    /// occurrences, used in PHI BLAST only.
    pub pattern_info: Option<Box<SPHIQueryInfo>>,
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
        let Some(contexts) = &self.contexts else {
            return &[];
        };
        // SAFETY: there are as many, which only this module allocates. The tests read those of the original too, whose array has no length
        unsafe { from_raw_parts(contexts.as_ptr(), (self.last_context + 1) as usize) }
    }

    pub fn contexts_mut(&mut self) -> &mut [BlastContextInfo] {
        let Some(contexts) = &mut self.contexts else {
            return &mut [];
        };
        // SAFETY: as above
        unsafe { from_raw_parts_mut(contexts.as_mut_ptr(), (self.last_context + 1) as usize) }
    }

    /// The context array without its length
    pub fn contexts_ptr(&self) -> *const BlastContextInfo {
        self.contexts.as_ref().map_or(null(), |contexts| contexts.as_ptr())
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

pub extern "C-unwind" fn blast_query_info_new(
    program: EBlastProgramType,
    num_queries: i32,
) -> Option<Box<BlastQueryInfo>> {
    let k_num_contexts: u32 = blast_get_number_of_contexts(program);

    if num_queries <= 0 {
        return None;
    }
    debug_assert!(k_num_contexts != 0);

    let last_context = (num_queries as u32 * k_num_contexts - 1) as i32;
    let mut contexts: CArray<BlastContextInfo> = CArray::with_defaults((last_context + 1) as usize);

    for (i, context) in contexts.iter_mut().enumerate() {
        context.query_index = blast_get_query_index_from_context(i as i32, program);
        debug_assert!(context.query_index != -1);

        context.frame = blast_context_to_frame(program, i as u32);
        debug_assert!(context.frame as i32 != INT1_MAX);

        context.is_valid = TRUE;

        if blast_program_is_mapping(program) != 0 {
            context.segment_flags = eNoSegments as i32;
        }
    }

    Some(Box::new(BlastQueryInfo {
        first_context: 0,
        last_context,
        num_queries,
        contexts: Some(contexts),
        max_length: 0,
        min_length: 0,
        pattern_info: None,
    }))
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
        if unsafe { (*a.contexts_ptr().add(m as usize)).query_offset } > n {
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

pub fn context_offsets_to_offset_array(info: &BlastQueryInfo) -> CArray<i32> {
    /* The Many Values of 'Length'
     *
     * 1. info->last_context: the index of the last query offset.
     *
     * 2. count: the number of query offsets.
     *
     * 3. count + 1: the size of the output array (has an 'extra'
     *    member so as to communicate the last sequence length).
     */
    let contexts = info.contexts();
    let count = contexts.len();
    let mut result: CArray<i32> = CArray::with_defaults(count + 1);

    for (offset, context) in result.iter_mut().zip(contexts) {
        *offset = context.query_offset;
    }

    /* One more entry, provides length info for last element. */
    let last = &contexts[count - 1];
    result[count] = last.query_offset;

    if last.query_length != 0 {
        result[count] += last.query_length + 1;
    }

    result
}

/// Copy the context query offsets from an array of Int4, allocating
/// the context array if needed.
/// @param info Destination for the values.
/// @param new_offsets Array of values to copy from.
/// @param prog        The blast program type.
pub fn offset_array_to_context_offsets(
    info: &mut BlastQueryInfo,
    new_offsets: &[i32],
    prog: EBlastProgramType,
) {
    let count = (info.last_context + 1) as usize;

    if info.contexts.is_none() {
        info.contexts = Some(CArray::with_defaults(count));
    }

    for (i, context) in info.contexts_mut().iter_mut().enumerate() {
        context.query_offset = new_offsets[i];

        let distance: i32 = new_offsets[i + 1] - new_offsets[i];
        context.query_length = if distance != 0 { distance - 1 } else { 0 };

        /* Set the frame and query index */
        context.frame = blast_context_to_frame(prog, i as u32);

        context.query_index = blast_get_query_index_from_context(i as i32, prog);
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
    one_query_info_ptr: &mut Option<Box<BlastQueryInfo>>,
    one_query_ptr: *mut *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    query: *mut BLAST_SequenceBlk,
    query_index: i32,
) -> i16 {
    let num_frames: i32;
    let first_context: i32;
    let query_offset: i32;
    let mut one_query: *mut BLAST_SequenceBlk = null_mut();

    if one_query_ptr.is_null()
        || query_info.is_null()
        || query.is_null()
        || query_index >= (*query_info).num_queries
    {
        return -1;
    }

    num_frames = (*query_info).last_context / (*query_info).num_queries + 1;
    first_context = query_index * num_frames;
    query_offset = (*query_info).contexts()[first_context as usize].query_offset;

    /* If this hasn't been already done, allocate new query information
    structure. */
    let one_query_info = one_query_info_ptr.get_or_insert_with(|| {
        Box::new(BlastQueryInfo {
            first_context: 0,
            last_context: num_frames - 1,
            num_queries: 1,
            contexts: Some(CArray::with_defaults(num_frames as usize)),
            max_length: 0,
            min_length: 0,
            pattern_info: None,
        })
    });
    one_query = *one_query_ptr;
    /* If this hasn't been already done, allocate new sequence block. */
    if one_query.is_null() {
        one_query = calloc(1, size_of::<BLAST_SequenceBlk>()).cast();
        *one_query_ptr = one_query;
    }
    if one_query.is_null() {
        return -1;
    }

    one_query_info.num_queries = 1;
    one_query_info.last_context = num_frames - 1;

    let contexts = one_query_info.contexts_mut();
    contexts.copy_from_slice(&(*query_info).contexts()[first_context as usize..(first_context + num_frames) as usize]);

    /* Make context offsets relative to this query. */
    for context in &mut *contexts {
        context.query_offset -= query_offset;
    }

    /* Fill the sequence block information for this one query. */
    memset(one_query.cast(), 0, size_of::<BLAST_SequenceBlk>());
    (*one_query).sequence = (*query).sequence.offset(query_offset as isize);
    let last = &contexts[(num_frames - 1) as usize];
    (*one_query).length = last.query_offset + last.query_length;
    (*one_query).sequence_allocated = FALSE;
    (*one_query).oid = query_index;

    0
}
