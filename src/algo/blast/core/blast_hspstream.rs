//! Port of `include/algo/blast/core/blast_hspstream.h` and `src/algo/blast/core/blast_hspstream.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, malloc, qsort, realloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, EBlastStage, NUM_FRAMES, ePrelimSearch, eTracebackSearch, sfree};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_merge, blast_hit_list_sort_by_evalue, blast_hsp_list_free, blast_hsp_list_sort_by_score, blast_hsp_results_free, blast_hsp_results_new, blast_hsp_results_reverse_order, blast_hsp_results_reverse_sort};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPPipeInfo, BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::BlastExtensionOptions;
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_query_is_protein, blast_query_is_pssm};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_number_of_contexts};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, TRUE};
use crate::algo::blast::core::spliced_hits::BlastMappingResults;
use crate::algo::blast::core::split_query::{SSplitQueryBlk, split_query_blk_allow_gap, split_query_blk_get_chunk_overlap_size, split_query_blk_get_context_offsets_for_chunk, split_query_blk_get_query_contexts_for_chunk, split_query_blk_get_query_indices_for_chunk};
use ncbi_toolkit::c_compat::{log10, pow, pre_dec};
use ncbi_toolkit::connect::ncbi_core::{MT_LOCK, eMT_Lock, eMT_Unlock, mt_lock_delete, mt_lock_do_internal};

// ===== include/algo/blast/core/blast_hspstream.h =====

/// Auxiliary structure to allow sorting the results by score for the
/// composition-based statistics code
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSortByScoreStruct {
    /// Should the results be sorted on the first read
    /// call?
    pub sort_on_read: Boolean,
    /// Index of the first query to try getting
    /// results from
    pub first_query_index: i32,
}

/// structure used to hold a collection of hits
/// retrieved from the HSPStream
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPStreamResultBatch {
    /// number of lists of HSPs returned
    pub num_hsplists: i32,
    /// array of HSP lists returned
    pub hsplist_array: *mut *mut BlastHSPList,
}

/// Default implementation of BlastHSPStream
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPStream {
    /// BLAST program type
    pub program: EBlastProgramType,
    /// number of HSPlists saved
    pub num_hsplists: i32,
    /// number of entries in sorted_hsplists
    pub num_hsplists_alloc: i32,
    /// list of all HSPlists from 'results'
    /// combined, sorted in order of
    /// decreasing subject OID
    pub sorted_hsplists: *mut *mut BlastHSPList,
    /// Structure for saving HSP lists
    pub results: *mut BlastHSPResults,
    /// Have the results already been sorted?
    /// Set to true after the first read call.
    pub results_sorted: Boolean,
    pub sort_by_score: *mut SSortByScoreStruct,
    /// Mutex for writing and reading results.
    pub x_lock: MT_LOCK,
    /// support for writer and pipes
    /// writer to be applied when writing
    pub writer: *mut BlastHSPWriter,
    /// Is writer already initialized?
    pub writer_initialized: Boolean,
    /// Is writer ever finalized?
    pub writer_finalized: Boolean,
    /// registered preliminary pipeline (unused
    /// for now)
    pub pre_pipe: *mut BlastHSPPipe,
    /// registered traceback pipeline
    pub tback_pipe: *mut BlastHSPPipe,
}

// ===== src/algo/blast/core/blast_hspstream.c =====

/// Free the BlastHSPStream with its HSP list collector data structure.
/// @param hsp_stream The HSP stream to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn blast_hsp_stream_free(mut hsp_stream: *mut BlastHSPStream) -> *mut BlastHSPStream {
    let mut index: i32 = 0;
    let mut p: *mut BlastHSPPipe;

    if hsp_stream.is_null() {
        return null_mut();
    }

    (*hsp_stream).x_lock = mt_lock_delete((*hsp_stream).x_lock);
    blast_hsp_results_free((*hsp_stream).results);
    index = 0;
    while index < (*hsp_stream).num_hsplists {
        *(*hsp_stream).sorted_hsplists.offset(index as isize) =
            blast_hsp_list_free(*(*hsp_stream).sorted_hsplists.offset(index as isize));
        index += 1;
    }
    sfree!((*hsp_stream).sort_by_score);
    sfree!((*hsp_stream).sorted_hsplists);

    if !(*hsp_stream).writer.is_null() {
        ((*(*hsp_stream).writer).free_fn_ptr.unwrap_unchecked())((*hsp_stream).writer);
        (*hsp_stream).writer = null_mut();
    }

    /* free un-used pipes */
    while !(*hsp_stream).pre_pipe.is_null() {
        p = (*hsp_stream).pre_pipe;
        (*hsp_stream).pre_pipe = (*p).next;
        sfree!(p);
    }
    while !(*hsp_stream).tback_pipe.is_null() {
        p = (*hsp_stream).tback_pipe;
        (*hsp_stream).tback_pipe = (*p).next;
        sfree!(p);
    }

    sfree!(hsp_stream);
    null_mut()
}

/// callback used to sort HSP lists in order of decreasing OID
/// @param x First HSP list [in]
/// @param y Second HSP list [in]
/// @return compare result
pub unsafe extern "C" fn s_sort_hsp_list_by_oid(x: *const c_void, y: *const c_void) -> i32 {
    let xx: *mut *mut BlastHSPList = x.cast_mut().cast();
    let yy: *mut *mut BlastHSPList = y.cast_mut().cast();
    (**yy).oid - (**xx).oid
}

/// certain hspstreams (such as besthit and culling) uses its own data structure
/// and therefore must be finalized before reading/merging
pub unsafe extern "C-unwind" fn s_finalize_writer(hsp_stream: *mut BlastHSPStream) {
    let mut pipe: *mut BlastHSPPipe;
    if hsp_stream.is_null() || (*hsp_stream).results.is_null() || (*hsp_stream).writer_finalized != 0 {
        return;
    }

    /* perform post-writer clean ups */
    if !(*hsp_stream).writer.is_null() {
        if (*hsp_stream).writer_initialized == 0 {
            /* some filter (e.g. hsp_queue) always needs finalization */
            ((*(*hsp_stream).writer).init_fn_ptr.unwrap_unchecked())(
                (*(*hsp_stream).writer).data,
                (*hsp_stream).results.cast(),
            );
        }
        ((*(*hsp_stream).writer).final_fn_ptr.unwrap_unchecked())(
            (*(*hsp_stream).writer).data,
            (*hsp_stream).results.cast(),
        );
    }

    /* apply preliminary stage pipes */
    while !(*hsp_stream).pre_pipe.is_null() {
        pipe = (*hsp_stream).pre_pipe;
        (*hsp_stream).pre_pipe = (*pipe).next;
        ((*pipe).run_fn_ptr.unwrap_unchecked())((*pipe).data, (*hsp_stream).results);
        ((*pipe).free_fn_ptr.unwrap_unchecked())(pipe);
    }

    (*hsp_stream).writer_finalized = TRUE;
}

/// Prohibit any future writing to the HSP stream when all results are written.
/// Also perform sorting of results here to prepare them for reading.
/// @param hsp_stream The HSP stream to close [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_stream_close(hsp_stream: *mut BlastHSPStream) {
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut num_hsplists: i32;
    let results: *mut BlastHSPResults;

    if hsp_stream.is_null() || (*hsp_stream).results.is_null() || (*hsp_stream).results_sorted != 0 {
        return;
    }

    s_finalize_writer(hsp_stream);

    if !(*hsp_stream).sort_by_score.is_null() {
        if (*(*hsp_stream).sort_by_score).sort_on_read != 0 {
            blast_hsp_results_reverse_sort((*hsp_stream).results);
        } else {
            /* Reverse the order of HSP lists, because they will be returned
            starting from end, for the sake of convenience */
            blast_hsp_results_reverse_order((*hsp_stream).results);
        }
        (*hsp_stream).results_sorted = TRUE;
        (*hsp_stream).x_lock = mt_lock_delete((*hsp_stream).x_lock);
        return;
    }

    results = (*hsp_stream).results;
    num_hsplists = (*hsp_stream).num_hsplists;

    /* concatenate all the HSPLists from 'results' */
    i = 0;
    while i < (*results).num_queries {
        let hitlist: *mut BlastHitList = *(*results).hitlist_array.offset(i as isize);
        if hitlist.is_null() {
            i += 1;
            continue;
        }

        /* grow the list if necessary */
        if num_hsplists + (*hitlist).hsplist_count > (*hsp_stream).num_hsplists_alloc {
            let alloc: i32 =
                MAX(num_hsplists + (*hitlist).hsplist_count + 100, 2 * (*hsp_stream).num_hsplists_alloc);
            (*hsp_stream).num_hsplists_alloc = alloc;
            (*hsp_stream).sorted_hsplists = realloc(
                (*hsp_stream).sorted_hsplists.cast(),
                alloc as usize * size_of::<*mut BlastHSPList>(),
            )
            .cast();
        }

        k = 0;
        j = k;
        while j < (*hitlist).hsplist_count {
            let hsplist: *mut BlastHSPList = *(*hitlist).hsplist_array.offset(j as isize);
            if hsplist.is_null() {
                j += 1;
                continue;
            }

            (*hsplist).query_index = i;
            *(*hsp_stream).sorted_hsplists.offset((num_hsplists + k) as isize) = hsplist;
            k += 1;
            j += 1;
        }

        (*hitlist).hsplist_count = 0;
        num_hsplists += k;
        i += 1;
    }

    /* sort in order of decreasing subject OID. HSPLists will be
    read out from the end of hsplist_array later */
    (*hsp_stream).num_hsplists = num_hsplists;
    if num_hsplists > 1 {
        qsort(
            (*hsp_stream).sorted_hsplists.cast(),
            num_hsplists as usize,
            size_of::<*mut BlastHSPList>(),
            Some(s_sort_hsp_list_by_oid),
        );
    }

    (*hsp_stream).results_sorted = TRUE;
    (*hsp_stream).x_lock = mt_lock_delete((*hsp_stream).x_lock);
}

/// Closes BlastHSPStream structure for mapping and produces
///  BlastMappingResults
/// @param hsp_stream The stream to close [in] [out]
/// @param results The results [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_stream_mapping_close(
    hsp_stream: *mut BlastHSPStream,
    results: *mut BlastMappingResults,
) {
    if hsp_stream.is_null() || (*hsp_stream).writer.is_null() {
        return;
    }

    if (*hsp_stream).writer_initialized == 0 {
        ((*(*hsp_stream).writer).init_fn_ptr.unwrap_unchecked())(
            (*(*hsp_stream).writer).data,
            (*hsp_stream).results.cast(),
        );
    }
    ((*(*hsp_stream).writer).final_fn_ptr.unwrap_unchecked())((*(*hsp_stream).writer).data, results.cast());

    (*hsp_stream).writer_finalized = TRUE;
    (*hsp_stream).x_lock = mt_lock_delete((*hsp_stream).x_lock);
}

/// Closes the BlastHSPStream structure for writing without any sorting as done
/// in BlastHSPStreamClose. Any subsequent attempt to write to the stream will
/// return error.
/// @param hsp_stream The stream to close [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_stream_simple_close(hsp_stream: *mut BlastHSPStream) {
    if hsp_stream.is_null() {
        return;
    }

    s_finalize_writer(hsp_stream);

    (*hsp_stream).x_lock = mt_lock_delete((*hsp_stream).x_lock);
}

/// Closing the HSP after traceback is done.
/// This is mainly to provide a chance to apply post-traceback pipes.
/// @param hsp_stream The HSP stream to close [in] [out]
/// @param results The traceback results [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_stream_t_back_close(
    hsp_stream: *mut BlastHSPStream,
    results: *mut BlastHSPResults,
) {
    let mut pipe: *mut BlastHSPPipe;

    if hsp_stream.is_null() || results.is_null() {
        return;
    }

    /* apply traceback stage pipes */
    while !(*hsp_stream).tback_pipe.is_null() {
        pipe = (*hsp_stream).tback_pipe;
        (*hsp_stream).tback_pipe = (*pipe).next;
        ((*pipe).run_fn_ptr.unwrap_unchecked())((*pipe).data, results);
        ((*pipe).free_fn_ptr.unwrap_unchecked())(pipe);
    }
}

pub const kBlastHSPStream_Error: i32 = -1;

pub const kBlastHSPStream_Success: i32 = 0;

pub const kBlastHSPStream_Eof: i32 = 1;

/// Read one HSP list from the results saved in an HSP list collector. Once an
/// HSP list is read from the stream, it relinquishes ownership and removes it
/// from the internal results data structure.
/// @param hsp_stream The HSP stream to read from [in]
/// @param hsp_list_out The read HSP list. [out]
/// @return Success, error, or end of reading, when nothing left to read.
pub unsafe extern "C-unwind" fn blast_hsp_stream_read(
    hsp_stream: *mut BlastHSPStream,
    hsp_list_out: *mut *mut BlastHSPList,
) -> i32 {
    *hsp_list_out = null_mut();

    if hsp_stream.is_null() {
        return kBlastHSPStream_Error;
    }

    if (*hsp_stream).results.is_null() {
        return kBlastHSPStream_Eof;
    }

    /* If this stream is not yet closed for writing, close it. In particular,
    this includes sorting of results.
    NB: to lift the prohibition on write after the first read, the
    following 2 lines should be removed, and stream closure for writing
    should be done outside of the read function. */
    if (*hsp_stream).results_sorted == 0 {
        blast_hsp_stream_close(hsp_stream);
    }

    if !(*hsp_stream).sort_by_score.is_null() {
        let mut last_hsplist_index: i32 = -1;
        let mut index: i32 = 0;
        let mut hit_list: *mut BlastHitList = null_mut();
        let results: *mut BlastHSPResults = (*hsp_stream).results;

        /* Find index of the first query that has results. */
        index = (*(*hsp_stream).sort_by_score).first_query_index;
        while index < (*results).num_queries {
            if !(*(*results).hitlist_array.offset(index as isize)).is_null()
                && (**(*results).hitlist_array.offset(index as isize)).hsplist_count > 0
            {
                break;
            }
            index += 1;
        }
        if index >= (*results).num_queries {
            return kBlastHSPStream_Eof;
        }

        (*(*hsp_stream).sort_by_score).first_query_index = index;

        hit_list = *(*results).hitlist_array.offset(index as isize);
        last_hsplist_index = (*hit_list).hsplist_count - 1;

        *hsp_list_out = *(*hit_list).hsplist_array.offset(last_hsplist_index as isize);
        /* Assign the query index here so the caller knows which query this HSP
        list comes from */
        (**hsp_list_out).query_index = index;
        /* Dequeue this HSP list by decrementing the HSPList count */
        (*hit_list).hsplist_count -= 1;
        if (*hit_list).hsplist_count == 0 {
            /* Advance the first query index, without checking that the next
             * query has results - that will be done on the next call. */
            (*(*hsp_stream).sort_by_score).first_query_index += 1;
        }
    } else {
        /* return the next HSPlist out of the collection stored */
        if (*hsp_stream).num_hsplists == 0 {
            return kBlastHSPStream_Eof;
        }

        *hsp_list_out = *(*hsp_stream).sorted_hsplists.offset(pre_dec!((*hsp_stream).num_hsplists) as isize);
    }
    kBlastHSPStream_Success
}

/// Write an HSP list to the collector HSP stream. The HSP stream assumes
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// @param hsp_stream Stream to write to. [in] [out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
/// @return Success or error, if stream is already closed for writing.
pub unsafe extern "C-unwind" fn blast_hsp_stream_write(
    hsp_stream: *mut BlastHSPStream,
    hsp_list: *mut *mut BlastHSPList,
) -> i32 {
    let mut status: i16 = 0;

    if hsp_stream.is_null() {
        return kBlastHSPStream_Error;
    }

    /* Lock the mutex, if necessary */
    if !(*hsp_stream).x_lock.is_null() {
        mt_lock_do_internal((*hsp_stream).x_lock, eMT_Lock);
    }

    /* Prohibit writing after reading has already started. This prohibition
     *  can be lifted later. There is no inherent problem in using read and
     *  write in any order, except that sorting would have to be done on
     *  every read after a write.
     */
    if (*hsp_stream).results_sorted != 0 {
        if !(*hsp_stream).x_lock.is_null() {
            mt_lock_do_internal((*hsp_stream).x_lock, eMT_Unlock);
        }
        return kBlastHSPStream_Error;
    }

    if !(*hsp_stream).writer.is_null() {
        /* if writer has not been initialized, initialize it first */
        if (*hsp_stream).writer_initialized == 0 {
            ((*(*hsp_stream).writer).init_fn_ptr.unwrap_unchecked())(
                (*(*hsp_stream).writer).data,
                (*hsp_stream).results.cast(),
            );
            (*hsp_stream).writer_initialized = TRUE;
        }

        /* filtering processing */
        status =
            ((*(*hsp_stream).writer).run_fn_ptr.unwrap_unchecked())((*(*hsp_stream).writer).data, *hsp_list)
                as i16;
    }

    if status != 0 {
        if !(*hsp_stream).x_lock.is_null() {
            mt_lock_do_internal((*hsp_stream).x_lock, eMT_Unlock);
        }
        return kBlastHSPStream_Error;
    }
    /* Results structure is no longer sorted, even if it was before.
    The following assignment is only necessary if the logic to prohibit
    writing after the first read is removed. */
    (*hsp_stream).results_sorted = FALSE;

    /* Free the caller from this pointer's ownership. */
    *hsp_list = null_mut();

    /* Unlock the mutex */
    if !(*hsp_stream).x_lock.is_null() {
        mt_lock_do_internal((*hsp_stream).x_lock, eMT_Unlock);
    }

    kBlastHSPStream_Success
}

/// Merge two HSPStreams. The HSPs from the first stream are
///  moved to the second stream.
/// @param squery_blk Structure controlling the merge process [in]
/// @param chunk_num Unique integer assigned to hsp_stream [in]
/// @param stream1 The stream to merge [in][out]
/// @param stream2 The stream that will contain the
///         HSPLists of the first stream [in][out]
pub unsafe extern "C-unwind" fn blast_hsp_stream_merge(
    squery_blk: *mut SSplitQueryBlk,
    chunk_num: u32,
    stream1: *mut BlastHSPStream,
    stream2: *mut BlastHSPStream,
) -> i32 {
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut results1: *mut BlastHSPResults = null_mut();
    let mut results2: *mut BlastHSPResults = null_mut();
    let mut contexts_per_query: i32 = 0;

    let mut query_list: *mut u32 = null_mut();
    let mut offset_list: *mut u32 = null_mut();
    let mut num_contexts: u32 = 0;
    let mut context_list: *mut i32 = null_mut();

    if stream1.is_null() || stream2.is_null() {
        return kBlastHSPStream_Error;
    }

    s_finalize_writer(stream1);
    s_finalize_writer(stream2);

    results1 = (*stream1).results;
    results2 = (*stream2).results;

    contexts_per_query = blast_get_number_of_contexts((*stream2).program) as i32;

    split_query_blk_get_query_indices_for_chunk(squery_blk, chunk_num, &raw mut query_list);
    split_query_blk_get_query_contexts_for_chunk(
        squery_blk,
        chunk_num,
        &raw mut context_list,
        &raw mut num_contexts,
    );
    split_query_blk_get_context_offsets_for_chunk(squery_blk, chunk_num, &raw mut offset_list);

    i = 0;
    while i < (*results1).num_queries {
        let hitlist: *mut BlastHitList = *(*results1).hitlist_array.offset(i as isize);
        let global_query: i32 = *query_list.offset(i as isize) as i32;
        let mut split_points: [i32; NUM_FRAMES as usize] = [0; NUM_FRAMES as usize];

        if hitlist.is_null() {
            i += 1;
            continue;
        }

        /* we will be mapping HSPs from the local context to
        their place on the unsplit concatenated query. Once
        that's done, overlapping HSPs need to get merged, and
        to do that we must know the offset within each context
        where the last chunk ended and the current chunk begins */
        j = 0;
        while j < contexts_per_query {
            split_points[j as usize] = -1;
            j += 1;
        }

        j = 0;
        while j < contexts_per_query {
            let local_context: i32 = i * contexts_per_query + j;
            if *context_list.offset(local_context as isize) >= 0 {
                split_points[(*context_list.offset(local_context as isize) % contexts_per_query) as usize] =
                    *offset_list.offset(local_context as isize) as i32;
            }
            j += 1;
        }

        j = 0;
        while j < (*hitlist).hsplist_count {
            let hsplist: *mut BlastHSPList = *(*hitlist).hsplist_array.offset(j as isize);

            k = 0;
            while k < (*hsplist).hspcnt {
                let hsp: *mut BlastHSP = *(*hsplist).hsp_array.offset(k as isize);
                let local_context: i32 = (*hsp).context;

                (*hsp).context = *context_list.offset(local_context as isize);
                (*hsp).query.offset =
                    ((*hsp).query.offset as u32 + *offset_list.offset(local_context as isize)) as i32;
                (*hsp).query.end =
                    ((*hsp).query.end as u32 + *offset_list.offset(local_context as isize)) as i32;
                (*hsp).query.gapped_start =
                    ((*hsp).query.gapped_start as u32 + *offset_list.offset(local_context as isize)) as i32;
                (*hsp).query.frame = blast_context_to_frame((*stream2).program, (*hsp).context as u32) as i16;
                k += 1;
            }

            (*hsplist).query_index = global_query;
            j += 1;
        }

        blast_hit_list_merge(
            (*results1).hitlist_array.offset(i as isize),
            (*results2).hitlist_array.offset(global_query as isize),
            contexts_per_query,
            split_points.as_mut_ptr(),
            split_query_blk_get_chunk_overlap_size(squery_blk) as i32,
            split_query_blk_allow_gap(squery_blk),
        );
        i += 1;
    }

    /* Sort to the canonical order, which the merge may not have done. */
    i = 0;
    while i < (*results2).num_queries {
        let hitlist: *mut BlastHitList = *(*results2).hitlist_array.offset(i as isize);
        if hitlist.is_null() {
            i += 1;
            continue;
        }

        j = 0;
        while j < (*hitlist).hsplist_count {
            blast_hsp_list_sort_by_score(*(*hitlist).hsplist_array.offset(j as isize));
            j += 1;
        }
        i += 1;
    }

    (*stream2).results_sorted = FALSE;

    sfree!(query_list);
    sfree!(context_list);
    sfree!(offset_list);

    kBlastHSPStream_Success
}

/// Batch read function for this BlastHSPStream implementation.
/// @param hsp_stream The BlastHSPStream object [in]
/// @param batch List of HSP lists for the HSPStream to return. The caller
/// acquires ownership of all HSP lists returned [out]
/// @return kBlastHSPStream_Success on success, kBlastHSPStream_Error, or
/// kBlastHSPStream_Eof on end of stream
pub unsafe extern "C-unwind" fn blast_hsp_stream_batch_read(
    hsp_stream: *mut BlastHSPStream,
    batch: *mut BlastHSPStreamResultBatch,
) -> i32 {
    let mut i: i32;
    let num_hsplists: i32;
    let target_oid: i32;
    let mut hsplist: *mut BlastHSPList;

    if hsp_stream.is_null() || batch.is_null() {
        return kBlastHSPStream_Error;
    }

    /* If this stream is not yet closed for writing, close it. In particular,
    this includes sorting of results.
    NB: to lift the prohibition on write after the first read, the
    following 2 lines should be removed, and stream closure for writing
    should be done outside of the read function. */
    if (*hsp_stream).results_sorted == 0 {
        blast_hsp_stream_close(hsp_stream);
    }

    (*batch).num_hsplists = 0;
    if (*hsp_stream).results.is_null() {
        return kBlastHSPStream_Eof;
    }

    /* return all the HSPlists with the same subject OID as the
    last HSPList in the collection stored. We assume there is
    at most one HSPList per query sequence */
    num_hsplists = (*hsp_stream).num_hsplists;
    if num_hsplists == 0 {
        return kBlastHSPStream_Eof;
    }

    hsplist = *(*hsp_stream).sorted_hsplists.offset((num_hsplists - 1) as isize);
    target_oid = (*hsplist).oid;

    i = 0;
    while i < num_hsplists {
        hsplist = *(*hsp_stream).sorted_hsplists.offset((num_hsplists - 1 - i) as isize);
        if (*hsplist).oid != target_oid {
            break;
        }

        /* There are more if each thread searched all subjects. C writes after the end of the array then. */
        if i >= (*(*hsp_stream).results).num_queries {
            (*batch).hsplist_array =
                realloc((*batch).hsplist_array.cast(), (i as usize + 1) * size_of::<*mut BlastHSPList>()).cast();
        }
        *(*batch).hsplist_array.offset(i as isize) = hsplist;
        i += 1;
    }

    (*hsp_stream).num_hsplists = num_hsplists - i;
    (*batch).num_hsplists = i;

    kBlastHSPStream_Success
}

pub unsafe extern "C-unwind" fn blast_hsp_stream_result_batch_init(
    num_hsplists: i32,
) -> *mut BlastHSPStreamResultBatch {
    let retval: *mut BlastHSPStreamResultBatch = calloc(1, size_of::<BlastHSPStreamResultBatch>()).cast();

    (*retval).hsplist_array = calloc(num_hsplists as usize, size_of::<*mut BlastHSPList>()).cast();
    retval
}

pub unsafe extern "C-unwind" fn blast_hsp_stream_result_batch_free(
    mut batch: *mut BlastHSPStreamResultBatch,
) -> *mut BlastHSPStreamResultBatch {
    if !batch.is_null() {
        if !(*batch).hsplist_array.is_null() {
            sfree!((*batch).hsplist_array);
        }
        sfree!(batch);
    }
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_hsp_stream_result_batch_reset(
    batch: *mut BlastHSPStreamResultBatch,
) -> *mut BlastHSPStreamResultBatch {
    let mut i: i32;
    if !batch.is_null() {
        i = 0;
        while i < (*batch).num_hsplists {
            *(*batch).hsplist_array.offset(i as isize) =
                blast_hsp_list_free(*(*batch).hsplist_array.offset(i as isize));
            i += 1;
        }
        (*batch).num_hsplists = 0;
    }
    batch
}

pub unsafe extern "C-unwind" fn blast_hsp_stream_new(
    program: EBlastProgramType,
    extn_opts: *const BlastExtensionOptions,
    sort_on_read: Boolean,
    num_queries: i32,
    writer: *mut BlastHSPWriter,
) -> *mut BlastHSPStream {
    let hsp_stream: *mut BlastHSPStream = malloc(size_of::<BlastHSPStream>()).cast();

    (*hsp_stream).program = program;

    (*hsp_stream).num_hsplists = 0;
    (*hsp_stream).num_hsplists_alloc = 100;
    (*hsp_stream).sorted_hsplists =
        malloc((*hsp_stream).num_hsplists_alloc as usize * size_of::<*mut BlastHSPList>()).cast();

    /* FIXME: This will not be needed for mapper when the new mapping
    results structure is implemented */
    (*hsp_stream).results = blast_hsp_results_new(num_queries);

    (*hsp_stream).results_sorted = FALSE;

    /* This is needed to meet a pre-condition of the composition-based
     * statistics code */
    if (blast_query_is_protein(program) != 0 || blast_query_is_pssm(program) != 0)
        && (*extn_opts).composition_based_stats != 0
    {
        (*hsp_stream).sort_by_score = calloc(1, size_of::<SSortByScoreStruct>()).cast();
        (*(*hsp_stream).sort_by_score).sort_on_read = sort_on_read;
        (*(*hsp_stream).sort_by_score).first_query_index = 0;
    } else {
        (*hsp_stream).sort_by_score = null_mut();
    }
    (*hsp_stream).x_lock = null_mut();
    (*hsp_stream).writer = writer;
    (*hsp_stream).writer_initialized = FALSE;
    (*hsp_stream).writer_finalized = FALSE;
    (*hsp_stream).pre_pipe = null_mut();
    (*hsp_stream).tback_pipe = null_mut();

    hsp_stream
}

/// Attach a mutex lock to a stream to protect multiple access during writing
/// @param hsp_stream  The stream to attach [in]
/// @param lock        Pointer to locking structure for writing by multiple
///                    threads. Locking will not be performed if NULL. [in]
pub unsafe extern "C-unwind" fn blast_hsp_stream_register_mt_lock(
    hsp_stream: *mut BlastHSPStream,
    lock: MT_LOCK,
) -> i32 {
    /* only one lock can be registered */
    if hsp_stream.is_null() || !(*hsp_stream).x_lock.is_null() && !lock.is_null() {
        mt_lock_delete(lock);
        return -1;
    }
    (*hsp_stream).x_lock = lock;
    0
}

/// Insert the user-specified pipe to the *end* of the pipeline.
/// @param hsp_stream The BlastHSPStream object [in]
/// @param pipe The pipe to be registered [in]
/// @param stage At what stage should this pipeline be applied [in]
pub unsafe extern "C-unwind" fn blast_hsp_stream_register_pipe(
    hsp_stream: *mut BlastHSPStream,
    pipe: *mut BlastHSPPipe,
    stage: EBlastStage,
) -> i32 {
    let mut p: *mut BlastHSPPipe;

    if hsp_stream.is_null() || pipe.is_null() {
        return -1;
    }

    (*pipe).next = null_mut();

    match stage {
        ePrelimSearch => {
            p = (*hsp_stream).pre_pipe;
            if p.is_null() {
                (*hsp_stream).pre_pipe = pipe;
                return 0;
            }
        }
        eTracebackSearch => {
            p = (*hsp_stream).tback_pipe;
            if p.is_null() {
                (*hsp_stream).tback_pipe = pipe;
                return 0;
            }
        }
        _ => {
            return -1;
        }
    }

    /* insert the pipe at the end */
    while !p.is_null() && !(*p).next.is_null() {
        p = (*p).next;
    }
    (*p).next = pipe;

    0
}

pub unsafe extern "C-unwind" fn blast_hsp_writer_new(
    writer_info: *mut *mut BlastHSPWriterInfo,
    query_info: *mut BlastQueryInfo,
    query: *mut BLAST_SequenceBlk,
) -> *mut BlastHSPWriter {
    let mut writer: *mut BlastHSPWriter = null_mut();
    if !writer_info.is_null() && !(*writer_info).is_null() {
        writer = ((**writer_info).new_fn_ptr.unwrap_unchecked())((**writer_info).params, query_info, query);
        sfree!(*writer_info);
    }
    debug_assert!(!writer_info.is_null() && (*writer_info).is_null());
    writer
}

pub unsafe extern "C-unwind" fn blast_hsp_pipe_info_add(
    head: *mut *mut BlastHSPPipeInfo,
    node: *mut BlastHSPPipeInfo,
) -> *mut BlastHSPPipeInfo {
    if !head.is_null() {
        if !(*head).is_null() {
            let mut tmp: *mut BlastHSPPipeInfo = *head;
            while !(*tmp).next.is_null() {
                tmp = (*tmp).next;
            }
            (*tmp).next = node;
        } else {
            *head = node;
        }
    }
    node
}

pub unsafe extern "C-unwind" fn blast_hsp_pipe_new(
    pipe_info: *mut *mut BlastHSPPipeInfo,
    query_info: *mut BlastQueryInfo,
) -> *mut BlastHSPPipe {
    let mut pipe: *mut BlastHSPPipe = null_mut();
    let mut p: *mut BlastHSPPipe = pipe;
    let mut info: *mut BlastHSPPipeInfo = *pipe_info;
    let mut q: *mut BlastHSPPipeInfo = info;

    while !info.is_null() {
        if !p.is_null() {
            (*p).next = ((*info).new_fn_ptr.unwrap_unchecked())((*info).params, query_info);
            p = (*p).next;
        } else {
            pipe = ((*info).new_fn_ptr.unwrap_unchecked())((*info).params, query_info);
            p = pipe;
        }
        (*p).next = null_mut();
        q = info;
        info = (*info).next;
        sfree!(q);
    }
    *pipe_info = null_mut();
    pipe
}

pub unsafe extern "C-unwind" fn s_trim_hit_list(hitlist: *mut BlastHitList, count: i32) {
    let old_count: i32 = (*hitlist).hsplist_count;
    let mut index: i32 = 0;
    index = count;
    while index < old_count {
        *(*hitlist).hsplist_array.offset(index as isize) =
            blast_hsp_list_free(*(*hitlist).hsplist_array.offset(index as isize));
        index += 1;
    }
    (*hitlist).hsplist_count = count;
}

pub unsafe extern "C-unwind" fn blast_hspcbs_stream_close(hsp_stream: *mut BlastHSPStream, hitlist_size: i32) {
    let mut hit_list: *mut BlastHitList;
    let results: *mut BlastHSPResults;
    let mut index: i32 = 0;

    if hsp_stream.is_null() || (*hsp_stream).results.is_null() || (*hsp_stream).results_sorted != 0 {
        return;
    }

    s_finalize_writer(hsp_stream);

    results = (*hsp_stream).results;

    index = 0;
    while index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(index as isize);
        if !hit_list.is_null() {
            let ref_hit_num: i32 = MAX(500, hitlist_size);
            let min_buf_sz: i32 = ref_hit_num + 600;
            if min_buf_sz + 100 < (*hit_list).hsplist_count {
                let max_index: i32 = (*hit_list).hsplist_count - 1;
                let mut best_evalue: f64 = 0.0;
                let mut evalue_limit: f64 = 0.0;
                let mut mag: i32 = -180;
                let pct: i32 = 90;
                let mut i: i32 = 0;
                blast_hit_list_sort_by_evalue(hit_list);
                best_evalue = (**(*hit_list).hsplist_array.offset(ref_hit_num as isize)).best_evalue;
                if best_evalue != 0.0 {
                    mag =
                        log10((**(*hit_list).hsplist_array.offset(ref_hit_num as isize)).best_evalue) as i32;
                }
                if mag < -20 {
                    mag = MAX(mag * pct / 100, mag + 10);
                } else {
                    mag = mag / 2;
                }
                evalue_limit = if mag >= 0 { best_evalue * 3.0 } else { 9.9 * pow(10.0, mag as f64) };

                i = min_buf_sz;
                while i < max_index {
                    if (**(*hit_list).hsplist_array.offset(i as isize)).best_evalue != 0.0
                        && evalue_limit < (**(*hit_list).hsplist_array.offset(i as isize)).best_evalue
                    {
                        s_trim_hit_list(hit_list, i);
                        break;
                    }
                    i += 100;
                }
            }
        }
        index += 1;
    }

    blast_hsp_stream_close(hsp_stream);
}
