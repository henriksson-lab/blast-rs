//! Port of `include/algo/blast/core/hspfilter_collector.h` and `src/algo/blast/core/hspfilter_collector.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use ncbi_toolkit::c_compat::qsort_array;
use crate::algo::blast::core::c_array::free_box;
use crate::algo::blast::core::blast_def::{BLAST_CMP, BLAST_SequenceBlk};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_new, blast_hit_list_update, blast_hsp_list_free, blast_hsp_list_is_sorted_by_score, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_num_max, get_prelim_hitlist_size, score_compare_hs_ps};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::BlastHitSavingOptions;
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_rps_blast};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_query_index_from_context};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/hspfilter_collector.h =====

/// Keeps prelim_hitlist_size and HitSavingOptions together.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCollectorParams {
    /// program type
    pub program: EBlastProgramType,
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
}

// ===== src/algo/blast/core/hspfilter_collector.c =====

/// Data structure used by the writer
#[repr(C)]
pub struct BlastHSPCollectorData {
    /// how many hits to save
    pub params: Option<Box<BlastHSPCollectorParams>>,
    /// place to store hits
    pub results: *mut BlastHSPResults,
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_init(data: *mut c_void, hsp_results: *mut c_void) -> i32 {
    let col_data: *mut BlastHSPCollectorData = data.cast();
    let results: *mut BlastHSPResults = hsp_results.cast();
    /* grab the results as destination to store collected hsps */
    (*col_data).results = results;
    0
}

/// Perform post-run clean-ups
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_final(data: *mut c_void, _results: *mut c_void) -> i32 {
    let col_data: *mut BlastHSPCollectorData = data.cast();
    /* results already stored during run, no action needed */
    (*col_data).results = null_mut();
    0
}

/// Perform writing task
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_run(data: *mut c_void, hsp_list: *mut BlastHSPList) -> i32 {
    let col_data = &*data.cast::<BlastHSPCollectorData>();

    if hsp_list.is_null() {
        return 0;
    }

    let (Some(results), Some(params)) = (col_data.results.as_mut(), col_data.params.as_deref()) else {
        return -1;
    };
    let program: EBlastProgramType = params.program;

    /* The HSP list should already be sorted by score coming into this function.
     * Still check that this assumption is true. Note that HSP list does not need to be
     * sorted after preliminary stage for vdb search becuase of offset adjustment.
     */
    /* Rearrange HSPs into multiple hit lists if more than one query */
    if results.num_queries > 1 {
        let mut hsp_list_array: Vec<Option<Box<BlastHSPList>>> = Vec::new();
        hsp_list_array.resize_with(results.num_queries as usize, || None);

        let oid = (*hsp_list).oid;
        for hsp in (*hsp_list).hsps_mut() {
            let hsp = hsp.take().unwrap();
            let query_index: i32 = blast_get_query_index_from_context(hsp.context, program);

            let tmp_hsp_list = hsp_list_array[query_index as usize].get_or_insert_with(|| {
                let mut tmp_hsp_list = Box::from_raw(blast_hsp_list_new(params.hsp_num_max));
                tmp_hsp_list.oid = oid;
                tmp_hsp_list
            });

            blast_hsp_list_save_hsp(&raw mut **tmp_hsp_list, Box::into_raw(hsp));
        }

        /* All HSPs from the hsp_list structure are now moved to the results
        structure, so set the HSP count back to 0 */
        (*hsp_list).hspcnt = 0;
        blast_hsp_list_free(hsp_list);

        /* Insert the hit list(s) into the appropriate places in the results
        structure */
        for (hit_list, hsp_list) in results.hit_lists_mut().iter_mut().zip(hsp_list_array) {
            if let Some(hsp_list) = hsp_list {
                let hit_list =
                    hit_list.get_or_insert_with(|| Box::from_raw(blast_hit_list_new(params.prelim_hitlist_size)));
                blast_hit_list_update(&raw mut **hit_list, Box::into_raw(hsp_list));
            }
        }
    } else if (*hsp_list).hspcnt > 0 {
        /* Single query; save the HSP list directly into the results
        structure */
        let hit_list = results.hit_lists_mut()[0]
            .get_or_insert_with(|| Box::from_raw(blast_hit_list_new(params.prelim_hitlist_size)));
        blast_hit_list_update(&raw mut **hit_list, hsp_list);
    } else {
        /* Empty HSPList - free it. */
        blast_hsp_list_free(hsp_list);
    }

    0
}

/// Callback used for sorting HSPs by score, with HSPs
///  from different contexts segregated from each other
pub unsafe extern "C" fn s_score_compare_hsp_with_context(h1: *const c_void, h2: *const c_void) -> i32 {
    let hsp1: *mut BlastHSP;
    let hsp2: *mut BlastHSP; /* the HSPs to be compared */
    let mut result: i32 = 0; /* the result of the comparison */

    hsp1 = *h1.cast_mut().cast();
    hsp2 = *h2.cast_mut().cast();

    /* Null HSPs are "greater" than any non-null ones, so they go to the end
    of a sorted list. */
    if hsp1.is_null() && hsp2.is_null() {
        return 0;
    } else if hsp1.is_null() {
        return 1;
    } else if hsp2.is_null() {
        return -1;
    }

    result = BLAST_CMP((*hsp1).context, (*hsp2).context);
    if result != 0 {
        return result;
    }
    score_compare_hs_ps(h1, h2)
}

/// Perform writing task for RPS case
/// For RPS BLAST saving procedure is different, because HSPs from different
/// subjects are bundled in one HSP list
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_run_rps(
    data: *mut c_void,
    hsplist_in: *mut BlastHSPList,
) -> i32 {
    let mut index: i32;
    let mut next_index: i32;
    let mut hit_list: *mut BlastHitList;
    let col_data: *mut BlastHSPCollectorData = data.cast();
    let results: *mut BlastHSPResults = (*col_data).results;
    let params: &BlastHSPCollectorParams = (&(*col_data).params).as_deref().unwrap();

    if hsplist_in.is_null() || (*hsplist_in).hspcnt == 0 {
        return 0;
    }

    /* Check that the query index is in the correct range. */
    debug_assert!((*hsplist_in).query_index < (*results).num_queries);

    /* Check that program is indeed RPS Blast */
    debug_assert!(blast_program_is_rps_blast((*params).program) != 0);

    /* If hit list for this query has not yet been allocated, do it here. */
    hit_list = *(*results).hit_lists_ptr().offset((*hsplist_in).query_index as isize);
    if hit_list.is_null() {
        hit_list = blast_hit_list_new((*params).prelim_hitlist_size);
        *(*results).hit_lists_ptr().offset((*hsplist_in).query_index as isize) = hit_list;
    }

    /* Sort the input HSPList with context (i.e. oid) as the first priority,
    and then score, etc. */
    qsort_array::<*mut BlastHSP>((*hsplist_in).hsps_ptr(), (*hsplist_in).hspcnt as usize, |a, b| s_score_compare_hsp_with_context(a.cast(), b.cast()));

    /* Sequentially extract HSPs corresponding to one subject into a new
    HSPList, and save these new HSPLists in a normal way, as in all other
    BLAST programs. */
    next_index = 0;

    index = 0;
    while index < (*hsplist_in).hspcnt {
        let hsp_list: *mut BlastHSPList;
        let oid: i32 = (**(*hsplist_in).hsps_ptr().offset(index as isize)).context;
        let hspcnt: i32;
        /* Find the first HSP that corresponds to a different subject.
        At the same time, set all HSP contexts to 0, since this is what
        traceback code expects. */
        next_index = index;
        while next_index < (*hsplist_in).hspcnt {
            if (**(*hsplist_in).hsps_ptr().offset(next_index as isize)).context != oid {
                break;
            }
            (**(*hsplist_in).hsps_ptr().offset(next_index as isize)).context = 0;
            next_index += 1;
        }
        hspcnt = next_index - index;
        hsp_list = blast_hsp_list_new(hspcnt);
        /* Set the oid field for this HSPList. */
        (*hsp_list).oid = oid;
        (*hsp_list).query_index = (*hsplist_in).query_index;
        /* Save all HSPs corresponding to this subject. */
        while index < next_index {
            blast_hsp_list_save_hsp(hsp_list, *(*hsplist_in).hsps_ptr().offset(index as isize));
            index += 1;
        }
        /* Check that HSPs are correctly sorted by score, as they should be. */
        debug_assert!(blast_hsp_list_is_sorted_by_score(hsp_list) != 0);
        /* Insert this HSPList into this query's hit list. */
        blast_hit_list_update(hit_list, hsp_list);
        index = next_index;
    }

    /* All HSPs have been moved from the input HSPList to new HSPLists, so
    set the input HSPList's count to 0. */
    (*hsplist_in).hspcnt = 0;
    blast_hsp_list_free(hsplist_in);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_free(writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    free_box((*writer).data.cast::<BlastHSPCollectorData>());
    free_box(writer);
    null_mut()
}

/// create the writer
/// @param params Pointer to the hit paramters [in]
/// @param query_info BlastQueryInfo (not used) [in]
/// @return writer
pub unsafe extern "C-unwind" fn s_blast_hsp_collector_new(
    params: *mut c_void,
    _query_info: *mut BlastQueryInfo,
    _sequence: *mut BLAST_SequenceBlk,
) -> *mut BlastHSPWriter {
    let params: Box<BlastHSPCollectorParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPWriter {
        /* fill up the function pointers */
        init_fn_ptr: Some(s_blast_hsp_collector_init),
        final_fn_ptr: Some(s_blast_hsp_collector_final),
        free_fn_ptr: Some(s_blast_hsp_collector_free),
        run_fn_ptr: if blast_program_is_rps_blast(params.program) != 0 {
            Some(s_blast_hsp_collector_run_rps)
        } else {
            Some(s_blast_hsp_collector_run)
        },
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPCollectorData { params: Some(params), results: null_mut() })).cast(),
    }))
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_collector_params_new(
    hit_options: *const BlastHitSavingOptions,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> Option<Box<BlastHSPCollectorParams>> {
    if hit_options.is_null() {
        return None;
    }

    Some(Box::new(BlastHSPCollectorParams {
        prelim_hitlist_size: get_prelim_hitlist_size((*hit_options).hitlist_size, composition_based_stats, gapped_calculation),
        hsp_num_max: blast_hsp_num_max(gapped_calculation, hit_options),
        program: (*hit_options).program_number,
    }))
}

/// WriterInfo to create a default writer: the collecter
/// @param params The collector parameters.
/// @return pointer to WriterInfo
pub unsafe extern "C-unwind" fn blast_hsp_collector_info_new(params: Option<Box<BlastHSPCollectorParams>>) -> *mut BlastHSPWriterInfo {
    Box::into_raw(Box::new(BlastHSPWriterInfo {
        new_fn_ptr: Some(s_blast_hsp_collector_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
    }))
}
