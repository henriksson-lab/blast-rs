//! Port of `src/algo/blast/core/blast_traceback_mt_priv.c` and `src/algo/blast/core/blast_traceback_mt_priv.h` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, blast_gap_align_struct_free};
use crate::algo::blast::core::blast_hits::{BlastHSPResults, BlastHitList, blast_hit_list_new, blast_hsp_list_is_empty, blast_hsp_results_free, blast_hsp_results_new};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_options::{BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_copy};
use crate::algo::blast::core::blast_setup::blast_gap_align_set_up;
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::ncbi_std::{MAX, MIN};
use ncbi_toolkit::c_compat::post_inc;

// ===== src/algo/blast/core/blast_traceback_mt_priv.h =====

/// Data structure to support MT traceback: this encapsulates the data that
/// each thread modifies
#[repr(C)]
pub struct SThreadLocalData {
    /// Gapped alignment structure
    pub gap_align: *mut BlastGapAlignStruct,
    /// Scoring parameters, allocated anew in BLAST_GapAlignSetUp
    pub score_params: Option<Box<BlastScoringParameters>>,
    /// Gapped extension parameters, allocated anew in BLAST_GapAlignSetUp
    pub ext_params: Option<Box<BlastExtensionParameters>>,
    /// Hit saving parameters
    pub hit_params: Option<Box<BlastHitSavingParameters>>,
    /// Parameters for effective lengths calculations
    pub eff_len_params: Option<Box<BlastEffectiveLengthsParameters>>,
    /// The effective search space is modified
    pub query_info: Option<Box<BlastQueryInfo>>,
    /// BlastSeqSrc so that each thread can set its own partial fetching
    pub seqsrc: Option<Box<BlastSeqSrc>>,
    /// Structure to store results from this thread
    pub results: *mut BlastHSPResults,
}

/// Array of data structures used by each thread
#[repr(C)]
pub struct SThreadLocalDataArray {
    /// Thread local data
    pub tld: CArray<Option<Box<SThreadLocalData>>>,
    /// This is also the number of threads
    pub num_elems: u32,
}

impl SThreadLocalDataArray {
    /// What the thread of this number has
    pub fn data(&mut self, tid: usize) -> &mut SThreadLocalData {
        self.tld[tid].as_deref_mut().expect("the thread has data")
    }
}

impl Drop for SThreadLocalData {
    fn drop(&mut self) {
        // SAFETY: they are from s_thread_local_data_array_setup(), or null
        unsafe {
            /* Do not destruct score block here, it was just assigned */
            if !self.gap_align.is_null() {
                (*self.gap_align).sbp = null_mut();
            }
            blast_gap_align_struct_free(self.gap_align);
            blast_hsp_results_free(self.results);
        }
    }
}

pub extern "C-unwind" fn s_thread_local_data_new() -> Box<SThreadLocalData> {
    Box::new(SThreadLocalData {
        gap_align: null_mut(),
        score_params: None,
        ext_params: None,
        hit_params: None,
        eff_len_params: None,
        query_info: None,
        seqsrc: None,
        results: null_mut(),
    })
}

/// Reduce the size of the array structure passed in to match the value of the
/// actual_num_threads parameter
/// @param array structure to modify [in|out]
/// @param actual_num_threads number of threads that will be used during the MT
/// traceback [in]
pub extern "C-unwind" fn s_thread_local_data_array_trim(array: &mut SThreadLocalDataArray, actual_num_threads: u32) {
    debug_assert!(actual_num_threads < array.num_elems);
    array.tld[actual_num_threads as usize..array.num_elems as usize].fill_with(|| None);
    array.num_elems = actual_num_threads;
}

pub extern "C-unwind" fn s_thread_local_data_array_new(num_threads: u32) -> Box<SThreadLocalDataArray> {
    let mut retval = Box::new(SThreadLocalDataArray { tld: CArray::with_defaults(num_threads as usize), num_elems: num_threads });
    retval.tld.fill_with(|| Some(s_thread_local_data_new()));
    retval
}

pub unsafe fn s_count_hsp_lists_per_query(data: &mut SThreadLocalDataArray, num_queries: &mut i32) -> Vec<u32> {
    let mut i: u32 = 0;

    *num_queries = (*data.data(0).results).num_queries;

    let mut retval = vec![0u32; *num_queries as usize];

    i = 0;
    while i < data.num_elems {
        let mut query_idx: i32;
        let thread_results: *const BlastHSPResults = data.data(i as usize).results;
        debug_assert!(*num_queries == (*thread_results).num_queries);
        query_idx = 0;
        while query_idx < *num_queries {
            let hitlist: *const BlastHitList = *(*thread_results).hit_lists_ptr().offset(query_idx as isize);
            if !hitlist.is_null() {
                retval[query_idx as usize] += (*hitlist).hsplist_count as u32;
            }
            query_idx += 1;
        }
        i += 1;
    }
    retval
}

pub unsafe extern "C-unwind" fn s_thread_local_data_array_consolidate_results(
    array: &mut SThreadLocalDataArray,
) -> *mut BlastHSPResults {
    let mut retval: *mut BlastHSPResults = null_mut();
    let mut num_queries: i32 = 0;
    let mut query_idx: i32 = 0;
    let mut hitlist_size: i32 = 0;

    let num_hsplists_per_query = s_count_hsp_lists_per_query(array, &mut num_queries);
    retval = blast_hsp_results_new(num_queries);
    if retval.is_null() {
        return retval;
    }
    hitlist_size = (*array.data(0).hit_params.as_ref().unwrap().options).hitlist_size;

    query_idx = 0;
    while query_idx < num_queries {
        let mut tid: u32 = 0;
        *(*retval).hit_lists_ptr().offset(query_idx as isize) = blast_hit_list_new(hitlist_size);
        let hits4query: *mut BlastHitList = *(*retval).hit_lists_ptr().offset(query_idx as isize);
        if hits4query.is_null() {
            retval = blast_hsp_results_free(retval);
            break;
        }

        (*hits4query).hsplist_array =
            Some(CArray::with_defaults(num_hsplists_per_query[query_idx as usize] as usize));

        /* Consolidate the results for query_idx from all threads */
        tid = 0;
        while tid < array.num_elems {
            let thread_results: *mut BlastHSPResults = array.data(tid as usize).results;
            let thread_hitlist: *mut BlastHitList =
                *(*thread_results).hit_lists_ptr().offset(query_idx as isize);
            let mut i: i32;

            if thread_hitlist.is_null() {
                tid += 1;
                continue;
            }
            /* transfer the BlastHSPList to the consolidated structure */
            i = 0;
            while i < (*thread_hitlist).hsplist_count {
                if blast_hsp_list_is_empty(*(*thread_hitlist).lists_ptr().offset(i as isize)) == 0 {
                    *(*hits4query).lists_ptr().offset(post_inc!((*hits4query).hsplist_count) as isize) =
                        *(*thread_hitlist).lists_ptr().offset(i as isize);
                    *(*thread_hitlist).lists_ptr().offset(i as isize) = null_mut();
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
    array: &mut SThreadLocalDataArray,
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

    i = 0;
    while i < array.num_elems {
        let tld = array.data(i as usize);
        status = blast_gap_align_set_up(
            program,
            seqsrc,
            score_options,
            eff_len_options,
            ext_options,
            hit_options,
            query_info,
            sbp,
            &mut tld.score_params,
            &mut tld.ext_params,
            &mut tld.hit_params,
            &mut tld.eff_len_params,
            &raw mut tld.gap_align,
        );
        if status != 0 {
            return status;
        }
        tld.query_info = Some(Box::new((*query_info).clone()));
        tld.seqsrc = blast_seq_src_copy(seqsrc);
        if tld.seqsrc.is_none() {
            return BLASTERR_MEMORY as i16;
        }
        tld.results = blast_hsp_results_new((*query_info).num_queries);
        if tld.results.is_null() {
            return BLASTERR_MEMORY as i16;
        }
        i += 1;
    }
    0
}
