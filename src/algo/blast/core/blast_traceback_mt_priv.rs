//! Port of `src/algo/blast/core/blast_traceback_mt_priv.c` and `src/algo/blast/core/blast_traceback_mt_priv.h` (NCBI BLAST+ 2.17.0).

use std::sync::Arc;
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct};
use crate::algo::blast::core::blast_hits::{BlastHSPResults, blast_hit_list_new, blast_hsp_list_is_empty, blast_hsp_results_new};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_options::{BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_copy};
use crate::algo::blast::core::blast_setup::blast_gap_align_set_up;
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::ncbi_std::{MAX, MIN};

// ===== src/algo/blast/core/blast_traceback_mt_priv.h =====

/// Data structure to support MT traceback: this encapsulates the data that
/// each thread modifies
#[repr(C)]
pub struct SThreadLocalData<'a> {
    /// Gapped alignment structure
    pub gap_align: Option<Box<BlastGapAlignStruct>>,
    /// Scoring parameters, allocated anew in BLAST_GapAlignSetUp
    pub score_params: Option<Box<BlastScoringParameters<'a>>>,
    /// Gapped extension parameters, allocated anew in BLAST_GapAlignSetUp
    pub ext_params: Option<Box<BlastExtensionParameters<'a>>>,
    /// Hit saving parameters
    pub hit_params: Option<Box<BlastHitSavingParameters<'a>>>,
    /// Parameters for effective lengths calculations
    pub eff_len_params: Option<Box<BlastEffectiveLengthsParameters<'a>>>,
    /// The effective search space is modified
    pub query_info: Option<Box<BlastQueryInfo>>,
    /// BlastSeqSrc so that each thread can set its own partial fetching
    pub seqsrc: Option<Box<BlastSeqSrc>>,
    /// Structure to store results from this thread
    pub results: Option<Box<BlastHSPResults>>,
}

/// Array of data structures used by each thread
#[repr(C)]
pub struct SThreadLocalDataArray<'a> {
    /// Thread local data
    pub tld: CArray<Option<Box<SThreadLocalData<'a>>>>,
    /// This is also the number of threads
    pub num_elems: u32,
}

impl<'a> SThreadLocalDataArray<'a> {
    /// What the thread of this number has
    pub fn data(&mut self, tid: usize) -> &mut SThreadLocalData<'a> {
        self.tld[tid].as_deref_mut().expect("the thread has data")
    }
}

pub extern "C-unwind" fn s_thread_local_data_new<'a>() -> Box<SThreadLocalData<'a>> {
    Box::new(SThreadLocalData {
        gap_align: None,
        score_params: None,
        ext_params: None,
        hit_params: None,
        eff_len_params: None,
        query_info: None,
        seqsrc: None,
        results: None,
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

pub extern "C-unwind" fn s_thread_local_data_array_new<'a>(num_threads: u32) -> Box<SThreadLocalDataArray<'a>> {
    let mut retval = Box::new(SThreadLocalDataArray { tld: CArray::with_defaults(num_threads as usize), num_elems: num_threads });
    retval.tld.fill_with(|| Some(s_thread_local_data_new()));
    retval
}

pub fn s_count_hsp_lists_per_query(data: &mut SThreadLocalDataArray, num_queries: &mut i32) -> Vec<u32> {
    *num_queries = data.data(0).results.as_ref().unwrap().num_queries;

    let mut retval = vec![0u32; *num_queries as usize];

    for i in 0..data.num_elems {
        let thread_results = data.data(i as usize).results.as_ref().unwrap();
        debug_assert!(*num_queries == thread_results.num_queries);
        for (count, hitlist) in retval.iter_mut().zip(thread_results.hit_lists()) {
            if let Some(hitlist) = hitlist {
                *count += hitlist.hsplist_count as u32;
            }
        }
    }
    retval
}

pub fn s_thread_local_data_array_consolidate_results(array: &mut SThreadLocalDataArray) -> Box<BlastHSPResults> {
    let mut num_queries: i32 = 0;

    let num_hsplists_per_query = s_count_hsp_lists_per_query(array, &mut num_queries);
    let mut retval = blast_hsp_results_new(num_queries);
    let hitlist_size: i32 = array.data(0).hit_params.as_ref().unwrap().options.hitlist_size;

    for (query_idx, &num_hsplists) in num_hsplists_per_query.iter().enumerate().take(num_queries as usize) {
        let hits4query = retval.hit_lists_mut()[query_idx].insert(blast_hit_list_new(hitlist_size));
        let mut lists = CArray::with_defaults(num_hsplists as usize);

        /* Consolidate the results for query_idx from all threads */
        for tid in 0..array.num_elems {
            let thread_results = array.data(tid as usize).results.as_mut().unwrap();
            let Some(thread_hitlist) = &mut thread_results.hit_lists_mut()[query_idx] else {
                continue;
            };

            /* transfer the BlastHSPList to the consolidated structure */
            for list in thread_hitlist.lists_mut() {
                if blast_hsp_list_is_empty(list.as_deref()) == 0 {
                    lists[hits4query.hsplist_count as usize] = list.take();
                    hits4query.hsplist_count += 1;
                }
            }
            hits4query.worst_evalue = if tid == 0 {
                thread_hitlist.worst_evalue
            } else {
                MAX(thread_hitlist.worst_evalue, hits4query.worst_evalue)
            };
            hits4query.low_score = if tid == 0 {
                thread_hitlist.low_score
            } else {
                MIN(thread_hitlist.low_score, hits4query.low_score)
            };
        }
        hits4query.hsplist_array = Some(lists);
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
pub extern "C-unwind" fn s_thread_local_data_array_setup<'a>(
    array: &mut SThreadLocalDataArray<'a>,
    program: EBlastProgramType,
    score_options: &'a BlastScoringOptions,
    eff_len_options: &'a BlastEffectiveLengthsOptions,
    ext_options: &'a BlastExtensionOptions,
    hit_options: &'a BlastHitSavingOptions,
    query_info: &mut BlastQueryInfo,
    sbp: &mut Arc<BlastScoreBlk>,
    seqsrc: &BlastSeqSrc,
) -> i16 {
    let mut i: u32;
    let mut status: i16 = 0;

    i = 0;
    while i < array.num_elems {
        let tld = array.data(i as usize);
        status = blast_gap_align_set_up(
            program,
            Some(seqsrc),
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
            &mut tld.gap_align,
        );
        if status != 0 {
            return status;
        }
        tld.query_info = Some(Box::new(query_info.clone()));
        tld.seqsrc = blast_seq_src_copy(Some(seqsrc));
        if tld.seqsrc.is_none() {
            return BLASTERR_MEMORY as i16;
        }
        tld.results = Some(blast_hsp_results_new(query_info.num_queries));
        i += 1;
    }
    0
}
