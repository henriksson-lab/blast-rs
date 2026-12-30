//! Port of `src/algo/blast/core/blast_traceback_mt_priv.c` and `src/algo/blast/core/blast_traceback_mt_priv.h` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, malloc};
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, blast_gap_align_struct_free};
use crate::algo::blast::core::blast_hits::{BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_new, blast_hsp_list_is_empty, blast_hsp_results_free, blast_hsp_results_new};
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_MEMORY};
use crate::algo::blast::core::blast_options::{BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters, blast_effective_lengths_parameters_free, blast_extension_parameters_free, blast_hit_saving_parameters_free, blast_scoring_parameters_free};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_dup, blast_query_info_free};
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_copy, blast_seq_src_free};
use crate::algo::blast::core::blast_setup::blast_gap_align_set_up;
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::ncbi_std::{MAX, MIN};
use ncbi_toolkit::c_compat::post_inc;

// ===== src/algo/blast/core/blast_traceback_mt_priv.h =====

/// Data structure to support MT traceback: this encapsulates the data that
/// each thread modifies
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SThreadLocalData {
    /// Gapped alignment structure
    pub gap_align: *mut BlastGapAlignStruct,
    /// Scoring parameters, allocated anew in BLAST_GapAlignSetUp
    pub score_params: *mut BlastScoringParameters,
    /// Gapped extension parameters, allocated anew in BLAST_GapAlignSetUp
    pub ext_params: *mut BlastExtensionParameters,
    /// Hit saving parameters
    pub hit_params: *mut BlastHitSavingParameters,
    /// Parameters for effective lengths calculations
    pub eff_len_params: *mut BlastEffectiveLengthsParameters,
    /// The effective search space is modified
    pub query_info: *mut BlastQueryInfo,
    /// BlastSeqSrc so that each thread can set its own partial fetching
    pub seqsrc: *mut BlastSeqSrc,
    /// Structure to store results from this thread
    pub results: *mut BlastHSPResults,
}

/// Array of data structures used by each thread
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SThreadLocalDataArray {
    /// Thread local data
    pub tld: *mut *mut SThreadLocalData,
    /// This is also the number of threads
    pub num_elems: u32,
}

pub unsafe extern "C-unwind" fn s_thread_local_data_new() -> *mut SThreadLocalData {
    calloc(1, size_of::<SThreadLocalData>()).cast()
}

pub unsafe extern "C-unwind" fn s_thread_local_data_free(mut tld: *mut SThreadLocalData) -> *mut SThreadLocalData {
    if !tld.is_null() {
        /* Do not destruct score block here, it was just assigned */
        if !(*tld).gap_align.is_null() {
            (*(*tld).gap_align).sbp = null_mut();
        }
        (*tld).gap_align = blast_gap_align_struct_free((*tld).gap_align);
        (*tld).score_params = blast_scoring_parameters_free((*tld).score_params);
        (*tld).ext_params = blast_extension_parameters_free((*tld).ext_params);
        (*tld).hit_params = blast_hit_saving_parameters_free((*tld).hit_params);
        (*tld).eff_len_params = blast_effective_lengths_parameters_free((*tld).eff_len_params);
        (*tld).query_info = blast_query_info_free((*tld).query_info);
        (*tld).seqsrc = blast_seq_src_free((*tld).seqsrc);
        (*tld).results = blast_hsp_results_free((*tld).results);
        sfree!(tld);
    }
    null_mut()
}

/// Reduce the size of the array structure passed in to match the value of the
/// actual_num_threads parameter
/// @param array structure to modify [in|out]
/// @param actual_num_threads number of threads that will be used during the MT
/// traceback [in]
pub unsafe extern "C-unwind" fn s_thread_local_data_array_trim(
    array: *mut SThreadLocalDataArray,
    actual_num_threads: u32,
) {
    let mut i: u32 = 0;

    if array.is_null() {
        return;
    }

    debug_assert!(actual_num_threads < (*array).num_elems);
    i = actual_num_threads;
    while i < (*array).num_elems {
        *(*array).tld.add(i as usize) = s_thread_local_data_free(*(*array).tld.add(i as usize));
        i += 1;
    }
    (*array).num_elems = actual_num_threads;
}

pub unsafe extern "C-unwind" fn s_thread_local_data_array_new(num_threads: u32) -> *mut SThreadLocalDataArray {
    let mut retval: *mut SThreadLocalDataArray = null_mut();
    let mut i: u32 = 0;
    retval = malloc(size_of::<SThreadLocalDataArray>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).num_elems = num_threads;
    (*retval).tld = calloc(num_threads as usize, size_of::<*mut SThreadLocalData>()).cast();
    if (*retval).tld.is_null() {
        return s_thread_local_data_array_free(retval);
    }
    i = 0;
    while i < (*retval).num_elems {
        *(*retval).tld.add(i as usize) = s_thread_local_data_new();
        if (*(*retval).tld.add(i as usize)).is_null() {
            return s_thread_local_data_array_free(retval);
        }
        i += 1;
    }
    retval
}

pub unsafe extern "C-unwind" fn s_thread_local_data_array_free(
    mut array: *mut SThreadLocalDataArray,
) -> *mut SThreadLocalDataArray {
    if !array.is_null() {
        if !(*array).tld.is_null() {
            let mut i: u32;
            i = 0;
            while i < (*array).num_elems {
                *(*array).tld.add(i as usize) = s_thread_local_data_free(*(*array).tld.add(i as usize));
                i += 1;
            }
            sfree!((*array).tld);
        }
        sfree!(array);
    }
    null_mut()
}

pub unsafe extern "C-unwind" fn s_count_hsp_lists_per_query(
    data: *const SThreadLocalDataArray,
    num_queries: *mut i32,
) -> *mut u32 {
    let mut i: u32 = 0;
    let mut retval: *mut u32 = null_mut();

    if data.is_null() || num_queries.is_null() {
        return retval;
    }
    *num_queries = (*(**(*data).tld.add(0)).results).num_queries;

    retval = calloc(*num_queries as usize, size_of::<u32>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    i = 0;
    while i < (*data).num_elems {
        let mut query_idx: i32;
        let thread_results: *const BlastHSPResults = (**(*data).tld.add(i as usize)).results;
        debug_assert!(*num_queries == (*thread_results).num_queries);
        query_idx = 0;
        while query_idx < *num_queries {
            let hitlist: *const BlastHitList = *(*thread_results).hitlist_array.offset(query_idx as isize);
            if !hitlist.is_null() {
                *retval.offset(query_idx as isize) += (*hitlist).hsplist_count as u32;
            }
            query_idx += 1;
        }
        i += 1;
    }
    retval
}

pub unsafe extern "C-unwind" fn s_thread_local_data_array_consolidate_results(
    array: *mut SThreadLocalDataArray,
) -> *mut BlastHSPResults {
    let mut retval: *mut BlastHSPResults = null_mut();
    let mut num_queries: i32 = 0;
    let mut query_idx: i32 = 0;
    let mut hitlist_size: i32 = 0;
    let mut num_hsplists_per_query: *mut u32 = null_mut();

    if array.is_null() {
        return retval;
    }

    num_hsplists_per_query = s_count_hsp_lists_per_query(array, &raw mut num_queries);
    retval = blast_hsp_results_new(num_queries);
    if retval.is_null() {
        sfree!(num_hsplists_per_query);
        return retval;
    }
    hitlist_size = (*(*(**(*array).tld.add(0)).hit_params).options).hitlist_size;

    query_idx = 0;
    while query_idx < num_queries {
        let mut tid: u32 = 0;
        *(*retval).hitlist_array.offset(query_idx as isize) = blast_hit_list_new(hitlist_size);
        let hits4query: *mut BlastHitList = *(*retval).hitlist_array.offset(query_idx as isize);
        if hits4query.is_null() {
            retval = blast_hsp_results_free(retval);
            break;
        }

        (*hits4query).hsplist_array = calloc(
            *num_hsplists_per_query.offset(query_idx as isize) as usize,
            size_of::<*mut BlastHSPList>(),
        )
        .cast();
        if (*hits4query).hsplist_array.is_null() {
            retval = blast_hsp_results_free(retval);
            break;
        }

        /* Consolidate the results for query_idx from all threads */
        tid = 0;
        while tid < (*array).num_elems {
            let thread_results: *mut BlastHSPResults = (**(*array).tld.add(tid as usize)).results;
            let thread_hitlist: *mut BlastHitList =
                *(*thread_results).hitlist_array.offset(query_idx as isize);
            let mut i: i32;

            if thread_hitlist.is_null() {
                tid += 1;
                continue;
            }
            /* transfer the BlastHSPList to the consolidated structure */
            i = 0;
            while i < (*thread_hitlist).hsplist_count {
                if blast_hsp_list_is_empty(*(*thread_hitlist).hsplist_array.offset(i as isize)) == 0 {
                    *(*hits4query).hsplist_array.offset(post_inc!((*hits4query).hsplist_count) as isize) =
                        *(*thread_hitlist).hsplist_array.offset(i as isize);
                    *(*thread_hitlist).hsplist_array.offset(i as isize) = null_mut();
                }
                i += 1;
            }
            (*hits4query).worst_evalue = if tid == 0 {
                (*thread_hitlist).worst_evalue
            } else {
                MAX((*thread_hitlist).worst_evalue, (*hits4query).worst_evalue)
            };
            (*hits4query).low_score = if tid == 0 {
                (*thread_hitlist).low_score
            } else {
                MIN((*thread_hitlist).low_score, (*hits4query).low_score)
            };
            tid += 1;
        }
        query_idx += 1;
    }

    sfree!(num_hsplists_per_query);
    retval
}

/// Set up a newly allocated SThreadLocalDataArray object so it can be used by
/// multiple threads
/// @param array structure to modify [in|out]
/// @param program BLAST program type [in]
/// @param score_options scoring options to clone [in]
/// @param eff_len_options effective length options to clone [in]
/// @param ext_options extension options to clone [in]
/// @param hit_options hit options to clone [in]
/// @param query_info query_info structure to clone [in]
/// @param sbp BlastScoreBlk structure to refer to (not cloned) [in]
/// @param seqsrc sequence source structure to clone [in]
/// @return 0 on success, otherwise an error code
pub unsafe extern "C-unwind" fn s_thread_local_data_array_setup(
    array: *mut SThreadLocalDataArray,
    program: EBlastProgramType,
    score_options: *const BlastScoringOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    query_info: *mut BlastQueryInfo,
    sbp: *mut BlastScoreBlk,
    seqsrc: *const BlastSeqSrc,
) -> i16 {
    let mut i: u32;
    let mut status: i16 = 0;

    if array.is_null() {
        return BLASTERR_INVALIDPARAM as i16;
    }

    i = 0;
    while i < (*array).num_elems {
        status = blast_gap_align_set_up(
            program,
            seqsrc,
            score_options,
            eff_len_options,
            ext_options,
            hit_options,
            query_info,
            sbp,
            &raw mut (**(*array).tld.add(i as usize)).score_params,
            &raw mut (**(*array).tld.add(i as usize)).ext_params,
            &raw mut (**(*array).tld.add(i as usize)).hit_params,
            &raw mut (**(*array).tld.add(i as usize)).eff_len_params,
            &raw mut (**(*array).tld.add(i as usize)).gap_align,
        );
        if status != 0 {
            return status;
        }
        (**(*array).tld.add(i as usize)).query_info = blast_query_info_dup(query_info);
        if (**(*array).tld.add(i as usize)).query_info.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        (**(*array).tld.add(i as usize)).seqsrc = blast_seq_src_copy(seqsrc);
        if (**(*array).tld.add(i as usize)).seqsrc.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        (**(*array).tld.add(i as usize)).results = blast_hsp_results_new((*query_info).num_queries);
        if (**(*array).tld.add(i as usize)).results.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        i += 1;
    }
    0
}
