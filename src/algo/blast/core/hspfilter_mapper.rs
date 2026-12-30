//! Port of `include/algo/blast/core/hspfilter_mapper.h` and `src/algo/blast/core/hspfilter_mapper.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, getenv, malloc, memcpy, memset, qsort, realloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_STRANDS, sfree};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, blast_gap_align_struct_free};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, blast_hsp_clone, blast_hsp_free, blast_hsp_list_free};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHitSavingOptions, BlastScoringOptions, MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED, MAGICBLAST_MAX_INSERT_SIZE_SPLICED};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, eFirstSegment};
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_edit_script_delete};
use crate::algo::blast::core::jumper::{JUMP, JUMPER_DELETION, JUMPER_INSERTION, JumperEdit, JumperEditsBlock, JumperOpType, MAPPER_ADAPTER, MAPPER_EXON, MAPPER_POLY_A, MAPPER_SPLICE_SIGNAL, SequenceOverhangs, gap_edit_script_combine, get_cutoff_score, jumper_edits_block_combine, jumper_edits_block_free, jumper_extend_right_with_traceback, jumper_find_edits, jumper_gap_align_new, jumper_prelim_edit_block_add, jumper_prelim_edit_block_to_gap_edit_script};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, SIGN, TRUE};
use crate::algo::blast::core::spliced_hits::{BlastMappingResults, HSPChain, HSPContainer, clone_chain, hsp_chain_free, hsp_chain_new, hsp_container_free, hsp_container_new};
use ncbi_toolkit::c_compat::post_inc;

// ===== include/algo/blast/core/hspfilter_mapper.h =====

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ScoringOptions {
    pub reward: i32,
    pub penalty: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// score for lack of splice signal
    pub no_splice_signal: i32,
}

/// Keeps prelim_hitlist_size and HitSavingOptions together.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMapperParams {
    /// program type
    pub program: EBlastProgramType,
    /// scores for match, mismatch, and gap
    pub scoring_options: ScoringOptions,
    /// number of hits saved during preliminary
    /// part of search.
    pub hitlist_size: i32,
    /// mapping with paired reads
    pub paired: Boolean,
    /// mapping spliced reads (RNA-seq to a genome)
    pub splice: Boolean,
    /// max intron length
    pub longest_intron: i32,
    /// min score to accept a chain alignment
    pub cutoff_score: i32,
    /// coefficients for cutoff score as a function
    /// of query length: x[0] + x[1] * length
    pub cutoff_score_fun: [i32; 2],
    /// max edit distance to accept a chain
    /// alignment
    pub cutoff_edit_dist: i32,
}

// ===== src/algo/blast/core/hspfilter_mapper.c =====

/// Pair configurations, in the order of prefernece
pub const PAIR_CONVERGENT: i32 = 0;

pub const PAIR_DIVERGENT: i32 = 1;

pub const PAIR_PARALLEL: i32 = 2;

pub const PAIR_NONE: i32 = 3;

pub unsafe extern "C-unwind" fn s_get_chain_score(chain: *const HSPChain) -> i32 {
    if chain.is_null() {
        return 0;
    }

    if !(*chain).pair.is_null() {
        return (*chain).score + (*(*chain).pair).score;
    } else {
        return (*chain).score;
    }
}

/// Insert a single chain into the list so that the list is sorted in decending
/// order of chain scores.
pub unsafe extern "C-unwind" fn s_hsp_chain_list_insert_one_old(
    list: *mut *mut HSPChain,
    mut chain: *mut HSPChain,
    check_for_duplicates: Boolean,
) -> i32 {
    let mut ch: *mut HSPChain = null_mut();

    if list.is_null() || chain.is_null() {
        return -1;
    }
    debug_assert!((*chain).next.is_null());

    if (*list).is_null() {
        *list = chain;
        return 0;
    }

    ch = *list;
    if (*ch).score < (*chain).score {
        (*chain).next = ch;
        *list = chain;
        return 0;
    }

    /* check for duplicate chain: the new chains may be the same as already
    saved; this may come from writing HSPs to HSP stream for each chunk */
    if check_for_duplicates != 0
        && (*ch).oid == (*chain).oid
        && (*ch).score == (*chain).score
        && (*(*(*ch).hsps).hsp).query.frame == (*(*(*chain).hsps).hsp).query.frame
        && (*(*(*ch).hsps).hsp).subject.offset == (*(*(*chain).hsps).hsp).subject.offset
    {
        (*chain).next = null_mut();
        chain = hsp_chain_free(chain);
        return 0;
    }

    while !(*ch).next.is_null() && (*(*ch).next).score >= (*chain).score {
        /* check for duplicate chain: the new chains may be the same as already
        saved; this may come from writing HSPs to HSP stream for each chunk */
        if check_for_duplicates != 0
            && (*(*ch).next).oid == (*chain).oid
            && (*(*ch).next).score == (*chain).score
            && (*(*(*(*ch).next).hsps).hsp).query.frame == (*(*(*chain).hsps).hsp).query.frame
            && (*(*(*(*ch).next).hsps).hsp).subject.offset == (*(*(*chain).hsps).hsp).subject.offset
        {
            (*chain).next = null_mut();
            chain = hsp_chain_free(chain);
            return 0;
        }

        ch = (*ch).next;
    }
    debug_assert!(!ch.is_null());
    (*chain).next = (*ch).next;
    (*ch).next = chain;

    0
}

pub unsafe extern "C-unwind" fn s_test_cutoffs(
    chain: *mut HSPChain,
    cutoff_score: i32,
    cutoff_edit_dist: i32,
) -> Boolean {
    if chain.is_null() {
        return FALSE;
    }

    if (*chain).score >= cutoff_score {
        let mut align_len: i32 = 0;
        let mut num_identical: i32 = 0;
        let mut h: *mut HSPContainer = (*chain).hsps;

        if cutoff_edit_dist < 0 {
            return TRUE;
        }

        while !h.is_null() {
            align_len += MAX(
                (*(*h).hsp).query.end - (*(*h).hsp).query.offset,
                (*(*h).hsp).subject.end - (*(*h).hsp).subject.offset,
            );

            num_identical += (*(*h).hsp).num_ident;

            debug_assert!(
                (*(*h).hsp).num_ident
                    <= MAX(
                        (*(*h).hsp).query.end - (*(*h).hsp).query.offset,
                        (*(*h).hsp).subject.end - (*(*h).hsp).subject.offset
                    )
            );
            h = (*h).next;
        }

        if align_len - num_identical <= cutoff_edit_dist {
            return TRUE;
        }
    }

    FALSE
}

/// Compare the best scoring chains in the list and the new chain and leave
/// only the best scoring chains in the list
pub unsafe extern "C-unwind" fn s_hsp_chain_list_insert_one(
    list: *mut *mut HSPChain,
    mut chain: *mut HSPChain,
    check_for_duplicates: Boolean,
) -> i32 {
    let list_score: i32;
    let chain_score: i32;

    if list.is_null() || chain.is_null() {
        return -1;
    }

    if (*list).is_null() {
        *list = chain;
        return 0;
    }

    list_score = s_get_chain_score(*list);
    chain_score = s_get_chain_score(chain);

    if list_score > chain_score {
        /* delete the new chain */
        hsp_chain_free(chain);
    } else if list_score < chain_score {
        /* clear list */
        hsp_chain_free(*list);
        *list = chain;
    } else {
        /* add to list */
        let mut ch: *mut HSPChain = *list;

        /* check for duplicate chain: the new chains may be the same as already
        saved; this may come from writing HSPs to HSP stream for each chunk */
        if check_for_duplicates != 0
            && (*ch).oid == (*chain).oid
            && (*ch).score == (*chain).score
            && (*(*(*ch).hsps).hsp).query.frame == (*(*(*chain).hsps).hsp).query.frame
            && (*(*(*ch).hsps).hsp).subject.offset == (*(*(*chain).hsps).hsp).subject.offset
        {
            (*chain).next = null_mut();
            chain = hsp_chain_free(chain);
            return 0;
        }

        while !(*ch).next.is_null() && (*(*ch).next).score >= (*chain).score {
            /* check for duplicate chain: the new chains may be the same as already
            saved; this may come from writing HSPs to HSP stream for each chunk */
            if check_for_duplicates != 0
                && (*(*ch).next).oid == (*chain).oid
                && (*(*ch).next).score == (*chain).score
                && (*(*(*(*ch).next).hsps).hsp).query.frame == (*(*(*chain).hsps).hsp).query.frame
                && (*(*(*(*ch).next).hsps).hsp).subject.offset == (*(*(*chain).hsps).hsp).subject.offset
            {
                (*chain).next = null_mut();
                chain = hsp_chain_free(chain);
                return 0;
            }

            ch = (*ch).next;
        }

        while !(*ch).next.is_null() {
            ch = (*ch).next;
        }
        (*ch).next = chain;
    }
    0
}

/// Insert chains into the list so that only the best scoring chains are in
/// the list,
pub unsafe extern "C-unwind" fn hsp_chain_list_insert(
    list: *mut *mut HSPChain,
    chain: *mut *mut HSPChain,
    cutoff_score: i32,
    _cutoff_edit_dist: i32,
    check_for_duplicates: Boolean,
) -> i32 {
    let mut ch: *mut HSPChain = null_mut();
    let mut status: i32 = 0;

    if list.is_null() || chain.is_null() {
        return -1;
    }

    ch = *chain;
    while !ch.is_null() {
        let next: *mut HSPChain = (*ch).next;
        (*ch).next = null_mut();
        /* for s_FindBestPairs() */
        /* FIXME: this list insertion should be handled in s_FindBestPairs */
        if cutoff_score <= 0 {
            status = s_hsp_chain_list_insert_one_old(list, ch, check_for_duplicates);
        } else if (*ch).score >= cutoff_score {
            status = s_hsp_chain_list_insert_one(list, ch, check_for_duplicates);
        } else {
            hsp_chain_free(ch);
        }
        if status != 0 {
            return status;
        }
        ch = next;
    }

    *chain = null_mut();
    0
}

/// Remove from the list chains with scores lower than the best one by at least
/// the given margin. The list must be sorted in descending order of scores.
pub unsafe extern "C-unwind" fn hsp_chain_list_trim(list: *mut HSPChain, margin: i32) -> i32 {
    let mut ch: *mut HSPChain = null_mut();
    let best_score: i32;

    if list.is_null() {
        return -1;
    }

    best_score = (*list).score;
    ch = list;
    while !(*ch).next.is_null() && best_score - (*(*ch).next).score <= margin {
        debug_assert!(best_score - (*(*ch).next).score >= 0);
        ch = (*ch).next;
    }
    debug_assert!(!ch.is_null());

    (*ch).next = hsp_chain_free((*ch).next);

    0
}

/// Test that all pointers in the chain are set
pub unsafe extern "C-unwind" fn s_test_chains(mut chain: *mut HSPChain) -> Boolean {
    let mut hc: *mut HSPContainer;

    debug_assert!(!chain.is_null());
    hc = (*chain).hsps;
    debug_assert!(!hc.is_null());
    debug_assert!(!(*hc).hsp.is_null());
    debug_assert!((*(*hc).hsp).context == (*chain).context);

    debug_assert!(
        (*(*(*hc).hsp).gap_info).size > 1
            || (*(*hc).hsp).query.end - (*(*hc).hsp).query.offset
                == (*(*hc).hsp).subject.end - (*(*hc).hsp).subject.offset
    );

    hc = (*hc).next;
    while !hc.is_null() {
        debug_assert!(!(*hc).hsp.is_null());
        debug_assert!((*(*hc).hsp).context == (*chain).context);

        debug_assert!(
            (*(*(*hc).hsp).gap_info).size > 1
                || (*(*hc).hsp).query.end - (*(*hc).hsp).query.offset
                    == (*(*hc).hsp).subject.end - (*(*hc).hsp).subject.offset
        );

        if !(*hc).next.is_null() {
            debug_assert!((*(*hc).hsp).query.offset < (*(*(*hc).next).hsp).query.offset);
            debug_assert!((*(*hc).hsp).subject.offset < (*(*(*hc).next).hsp).subject.offset);
        }
        hc = (*hc).next;
    }

    chain = (*chain).next;
    while !chain.is_null() {
        hc = (*chain).hsps;
        debug_assert!(!hc.is_null());
        debug_assert!(!(*hc).hsp.is_null());
        debug_assert!((*(*hc).hsp).context == (*chain).context);

        debug_assert!(
            (*(*(*hc).hsp).gap_info).size > 1
                || (*(*hc).hsp).query.end - (*(*hc).hsp).query.offset
                    == (*(*hc).hsp).subject.end - (*(*hc).hsp).subject.offset
        );

        hc = (*hc).next;
        while !hc.is_null() {
            debug_assert!(!hc.is_null());
            debug_assert!(!(*hc).hsp.is_null());
            debug_assert!((*(*hc).hsp).context == (*chain).context);

            debug_assert!(
                (*(*(*hc).hsp).gap_info).size > 1
                    || (*(*hc).hsp).query.end - (*(*hc).hsp).query.offset
                        == (*(*hc).hsp).subject.end - (*(*hc).hsp).subject.offset
            );

            if !(*hc).next.is_null() {
                debug_assert!((*(*hc).hsp).query.offset < (*(*(*hc).next).hsp).query.offset);
                debug_assert!((*(*hc).hsp).subject.offset < (*(*(*hc).next).hsp).subject.offset);
            }

            hc = (*hc).next;
        }
        chain = (*chain).next;
    }

    TRUE
}

/// Data structure used by the writer
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMapperData {
    /// how many hits to save
    pub params: *mut BlastHSPMapperParams,
    /// query sequence
    pub query: *mut BLAST_SequenceBlk,
    /// information about queries
    pub query_info: *mut BlastQueryInfo,
    /// HSP chains are stored here
    pub saved_chains: *mut *mut HSPChain,
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_paired_init(data: *mut c_void, results: *mut c_void) -> i32 {
    let spl_data: *mut BlastHSPMapperData = data.cast();
    let r: *mut BlastHSPResults = results.cast();
    (*spl_data).saved_chains = calloc((*r).num_queries as usize, size_of::<*mut HSPChain>()).cast();

    0
}

/// Get subject start position
pub unsafe extern "C-unwind" fn s_find_fragment_start(chain: *mut HSPChain) -> i32 {
    let frame: i16;
    let mut hc: *mut HSPContainer = null_mut();
    debug_assert!(!chain.is_null());
    debug_assert!(!(*chain).hsps.is_null());
    debug_assert!(!(*(*chain).hsps).hsp.is_null());

    frame = (*(*(*chain).hsps).hsp).query.frame;
    if frame > 0 {
        return (*(*(*chain).hsps).hsp).subject.offset;
    }

    hc = (*chain).hsps;
    while !(*hc).next.is_null() {
        hc = (*hc).next;
    }
    debug_assert!(!hc.is_null());

    (*(*hc).hsp).subject.end - 1
}

/// Not used
/// static Int4 s_FindFragmentEnd(HSPChain* chain)
/// {
/// Int2 frame;
/// HSPContainer* hc = NULL;
/// ASSERT(chain);
/// ASSERT(chain->hsps);
/// ASSERT(chain->hsps->hsp);
///
/// frame = chain->hsps->hsp->query.frame;
/// if (frame < 0) {
/// return chain->hsps->hsp->subject.offset;
/// }
///
/// hc = chain->hsps;
/// while (hc->next) {
/// hc = hc->next;
/// }
/// ASSERT(hc);
///
/// return hc->hsp->subject.end - 1;
/// }
pub unsafe extern "C-unwind" fn s_compute_gap_score(
    length: i32,
    open_score: i32,
    extend_score: i32,
    seq_error: i32,
) -> i32 {
    if length < 4 {
        return length * seq_error;
    }

    open_score + MIN(length, 4) * extend_score
}

/// Compute HSP alignment score from Jumper edit script
pub unsafe extern "C-unwind" fn s_compute_alignment_score(
    hsp: *mut BlastHSP,
    mismatch_score: i32,
    _gap_open_score: i32,
    _gap_extend_score: i32,
) -> i32 {
    let mut i: i32;
    let mut last_pos: i32 = (*hsp).query.offset;
    let mut score: i32 = 0;
    let k_gap: i32 = 15;
    let mut num_identical: i32 = 0;
    let mut query_gap: i32 = 0;
    let mut subject_gap: i32 = 0;

    i = 0;
    while i < (*(*(*hsp).map_info).edits).num_edits {
        let e: *mut JumperEdit = (*(*(*hsp).map_info).edits).edits.offset(i as isize);
        let num_matches: i32 = (*e).query_pos - last_pos;
        debug_assert!(num_matches >= 0);
        last_pos = (*e).query_pos;
        score += num_matches;
        num_identical += num_matches;

        if (*e).query_base as i32 == k_gap {
            debug_assert!((*e).subject_base as i32 != k_gap);
            query_gap += 1;

            if subject_gap > 0 {
                score += s_compute_gap_score(subject_gap, -12, -1, -4);
                subject_gap = 0;
            }
        } else if (*e).subject_base as i32 == k_gap {
            subject_gap += 1;
            last_pos += 1;

            if query_gap > 0 {
                score += s_compute_gap_score(query_gap, -12, -1, -4);
                query_gap = 0;
            }
        } else {
            score += mismatch_score;
            last_pos += 1;

            if subject_gap > 0 {
                score += s_compute_gap_score(subject_gap, -12, -1, -4);
                subject_gap = 0;
            }
            if query_gap > 0 {
                score += s_compute_gap_score(query_gap, -12, -1, -4);
                query_gap = 0;
            }
        }
        i += 1;
    }

    if subject_gap > 0 {
        score += s_compute_gap_score(subject_gap, -12, -1, -4);
        subject_gap = 0;
    }
    if query_gap > 0 {
        score += s_compute_gap_score(query_gap, -12, -1, -4);
        query_gap = 0;
    }

    score += (*hsp).query.end - last_pos;
    num_identical += (*hsp).query.end - last_pos;
    (*hsp).num_ident = num_identical;
    score
}

/// Find the cost of chain HSPs overlapping on the query, as the smaller score
/// of the overlapping region
pub unsafe extern "C-unwind" fn s_get_overlap_cost(
    a: *const BlastHSP,
    b: *const BlastHSP,
    edit_penalty: i32,
) -> i32 {
    let mut i: i32;
    let mut overlap_f: i32;
    let mut overlap_s: i32;
    let f: *const BlastHSP;
    let s: *const BlastHSP;

    /* if one HSP in contained within the other on the query, return the
    smaller score */
    if (*a).query.offset <= (*b).query.offset && (*a).query.end >= (*b).query.end
        || (*a).query.offset >= (*b).query.offset && (*a).query.end <= (*b).query.end
    {
        return MIN((*a).score, (*b).score);
    }

    /* if the two HSPs are mutually exclusive on the query, there is no cost */
    if (*a).query.end < (*b).query.offset && (*a).query.offset < (*b).query.end
        || (*b).query.end < (*a).query.offset && (*b).query.offset < (*a).query.end
    {
        return 0;
    }

    /* otherwise the HSPs partially overlap; reurn the the smaller score for
    the overlap region */
    /* find which HSP precedes which on the query */
    if (*a).query.offset <= (*b).query.offset {
        f = a;
        s = b;
    } else {
        f = b;
        s = a;
    }

    /* this is the overlap score assuming perfect matches in the overlap */
    overlap_s = (*f).query.end - (*s).query.offset;
    overlap_f = overlap_s;
    debug_assert!(overlap_f >= 0 && overlap_s >= 0);
    /* subtract penalties for mismatches and gaps in the overlap region */
    i = 0;
    while i < (*(*(*f).map_info).edits).num_edits {
        if (*(*(*(*f).map_info).edits).edits.offset(i as isize)).query_pos >= (*s).query.offset {
            overlap_f -= edit_penalty;
        }
        i += 1;
    }
    i = 0;
    while i < (*(*(*s).map_info).edits).num_edits {
        if (*(*(*(*s).map_info).edits).edits.offset(i as isize)).query_pos < (*f).query.end {
            overlap_s -= edit_penalty;
        }
        i += 1;
    }

    MIN(overlap_f, overlap_s)
}

/// Compute chain score
pub unsafe extern "C-unwind" fn s_compute_chain_score(
    chain: *mut HSPChain,
    score_options: *const ScoringOptions,
    _query_len: i32,
    comp_hsp_score: Boolean,
) -> i32 {
    let mut retval: i32;
    let mut h: *mut HSPContainer = null_mut();
    let mut prev: *mut HSPContainer = null_mut();

    if chain.is_null() || score_options.is_null() {
        return -1;
    }

    h = (*chain).hsps;
    if comp_hsp_score != 0 {
        (*(*h).hsp).score = s_compute_alignment_score(
            (*h).hsp,
            (*score_options).penalty,
            (*score_options).gap_open,
            (*score_options).gap_extend,
        );
    }
    retval = (*(*h).hsp).score;

    prev = h;
    h = (*h).next;

    while !h.is_null() {
        /* HSPs must be sorted by query positon */
        debug_assert!((*(*h).hsp).query.offset >= (*(*prev).hsp).query.offset);

        if comp_hsp_score != 0 {
            (*(*h).hsp).score = s_compute_alignment_score(
                (*h).hsp,
                (*score_options).penalty,
                (*score_options).gap_open,
                (*score_options).gap_extend,
            );
        }
        retval += (*(*h).hsp).score;

        if (*(*(*h).hsp).map_info).left_edge as i32 & MAPPER_SPLICE_SIGNAL == 0
            || (*(*(*prev).hsp).map_info).right_edge as i32 & MAPPER_SPLICE_SIGNAL == 0
        {
            let query_gap: i32 = MAX((*(*h).hsp).query.offset - (*(*prev).hsp).query.end, 0);

            let subject_gap: i32 = MAX((*(*h).hsp).subject.offset - (*(*prev).hsp).subject.end, 0);

            retval += s_compute_gap_score(query_gap, -12, -1, -4);
            retval += s_compute_gap_score(subject_gap, -12, -1, -4);
        }
        h = (*h).next;
        prev = (*prev).next;
    }

    retval
}

/// Trim HSP by a number of bases on query or subject, either from the start or
/// from the end
pub unsafe extern "C-unwind" fn s_trim_hsp(
    hsp: *mut BlastHSP,
    num: i32,
    is_query: Boolean,
    is_start: Boolean,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    query_seq: *const u8,
) -> i32 {
    let mut num_left: i32 = num;
    let mut i: i32 = if is_start != 0 { 0 } else { (*(*hsp).gap_info).size - 1 };
    let d: i32 = if is_start != 0 { 1 } else { -1 };
    let end: i32 = if is_start != 0 { (*(*hsp).gap_info).size } else { -1 };
    let mut delta_query: i32 = 0;
    let mut delta_subject: i32 = 0;
    let is_subject: Boolean = (is_query == 0) as Boolean;
    let is_end: Boolean = (is_start == 0) as Boolean;
    let mut k: i32;
    let k_gap: u8 = 15;

    debug_assert!(!hsp.is_null() && num > 0);
    /* */
    /* */
    debug_assert!(
        is_query != 0 && num <= (*hsp).query.end - (*hsp).query.offset
            || is_query == 0 && num <= (*hsp).subject.end - (*hsp).subject.offset
    );

    if num == 0 {
        return 0;
    }

    /* itereate over the edit script and remove the required number
    of subject bases */
    while i != end && num_left > 0 {
        match *(*(*hsp).gap_info).op_type.offset(i as isize) {
            eGapAlignSub => {
                if *(*(*hsp).gap_info).num.offset(i as isize) > num_left {
                    *(*(*hsp).gap_info).num.offset(i as isize) -= num_left;
                    delta_query += num_left;
                    delta_subject += num_left;
                    num_left = 0;
                } else {
                    let n: i32 = *(*(*hsp).gap_info).num.offset(i as isize);

                    delta_query += n;
                    delta_subject += n;
                    num_left -= n;
                    i += d;
                }
            }
            eGapAlignDel => {
                if is_subject != 0 {
                    if *(*(*hsp).gap_info).num.offset(i as isize) > num_left {
                        *(*(*hsp).gap_info).num.offset(i as isize) -= num_left;
                        delta_subject += num_left;
                        num_left = 0;
                    } else {
                        delta_subject += *(*(*hsp).gap_info).num.offset(i as isize);
                        num_left -= *(*(*hsp).gap_info).num.offset(i as isize);
                        i += d;
                    }
                } else {
                    delta_subject += *(*(*hsp).gap_info).num.offset(i as isize);
                    i += d;
                }
            }
            eGapAlignIns => {
                if is_query != 0 {
                    if *(*(*hsp).gap_info).num.offset(i as isize) > num_left {
                        *(*(*hsp).gap_info).num.offset(i as isize) -= num_left;
                        delta_query += num_left;
                        num_left = 0;
                    } else {
                        delta_query += *(*(*hsp).gap_info).num.offset(i as isize);
                        num_left -= *(*(*hsp).gap_info).num.offset(i as isize);
                        i += d;
                    }
                } else {
                    delta_query += *(*(*hsp).gap_info).num.offset(i as isize);
                    i += d;
                }
            }
            _ => {
                debug_assert!(false);
            }
        }
    }

    /* shift edit script elements to fill the removed ones */
    if is_start != 0 && i > 0 {
        k = 0;
        while k < (*(*hsp).gap_info).size - i {
            *(*(*hsp).gap_info).op_type.offset(k as isize) =
                *(*(*hsp).gap_info).op_type.offset((k + i) as isize);
            *(*(*hsp).gap_info).num.offset(k as isize) = *(*(*hsp).gap_info).num.offset((k + i) as isize);
            k += 1;
        }
        (*(*hsp).gap_info).size -= i;
    }

    if is_end != 0 {
        (*(*hsp).gap_info).size = i + 1;
    }

    if (*(*hsp).map_info).subject_overhangs.is_null() {
        (*(*hsp).map_info).subject_overhangs = calloc(1, size_of::<SequenceOverhangs>()).cast();
        if (*(*hsp).map_info).subject_overhangs.is_null() {
            return -1;
        }
    }

    /* update subject overhangs */
    if is_start != 0 {
        let overhangs: *mut SequenceOverhangs = (*(*hsp).map_info).subject_overhangs;
        let mut subject_bases: *mut u8 = null_mut();
        let mut offset: i32 = 0; /* query pos -> subject pos */

        debug_assert!(
            !(*overhangs).left.is_null() && (*overhangs).left_len > 0
                || (*overhangs).left.is_null() && (*overhangs).left_len == 0
        );

        (*overhangs).left = realloc(
            (*overhangs).left.cast(),
            ((*overhangs).left_len + delta_subject) as usize * size_of::<u8>(),
        )
        .cast();
        if (*overhangs).left.is_null() {
            return -1;
        }
        subject_bases = (*overhangs).left.offset((*overhangs).left_len as isize);
        (*overhangs).left_len += delta_subject;

        memcpy(
            subject_bases.cast(),
            query_seq.offset((*hsp).query.offset as isize).cast(),
            delta_subject as usize,
        );
        k = 0;
        while k < (*(*(*hsp).map_info).edits).num_edits
            && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_pos < (*hsp).query.offset
        {
            let edits: *mut JumperEdit = (*(*(*hsp).map_info).edits).edits.offset(k as isize);
            if (*edits).subject_base == k_gap {
                offset -= 1;
            } else {
                debug_assert!((*edits).query_pos + offset >= 0);
                debug_assert!((*edits).query_pos + offset < delta_subject);
                *subject_bases.offset(((*edits).query_pos + offset) as isize) = (*edits).subject_base;
            }
            k += 1;
        }
    } else {
        let overhangs: *mut SequenceOverhangs = (*(*hsp).map_info).subject_overhangs;
        let mut subject_bases: *mut u8 = null_mut();
        /*= hsp->subject.offset - hsp->query.offset*/
        let mut offset: i32;
        let mut tmp: *mut u8 = null_mut();

        debug_assert!(
            !(*overhangs).right.is_null() && (*overhangs).right_len > 0
                || (*overhangs).right.is_null() && (*overhangs).right_len == 0
        );

        tmp = malloc(((*overhangs).right_len + delta_subject) as usize * size_of::<u8>()).cast();
        if tmp.is_null() {
            return -1;
        }
        memcpy(
            tmp.offset(delta_subject as isize).cast(),
            (*overhangs).right.cast(),
            (*overhangs).right_len as usize,
        );
        free((*overhangs).right.cast());
        (*overhangs).right = tmp;
        subject_bases = (*overhangs).right;

        memcpy(
            subject_bases.cast(),
            query_seq.offset((*hsp).query.end as isize).offset(-(delta_subject as isize)).cast(),
            delta_subject as usize,
        );

        k = 0;
        while k < (*(*(*hsp).map_info).edits).num_edits
            && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_pos
                < (*hsp).query.end - delta_query
        {
            k += 1;
        }

        offset = -((*hsp).query.end - delta_query);
        while k < (*(*(*hsp).map_info).edits).num_edits {
            let edits: *mut JumperEdit = (*(*(*hsp).map_info).edits).edits.offset(k as isize);

            if (*edits).query_pos >= (*hsp).query.end {
                debug_assert!((*edits).query_base == k_gap);
                k += 1;
                continue;
            }

            if (*edits).subject_base == k_gap {
                offset -= 1;
            } else {
                debug_assert!((*edits).query_pos + offset >= 0);
                debug_assert!((*edits).query_pos + offset < delta_subject);
                *subject_bases.offset(((*edits).query_pos + offset) as isize) = (*edits).subject_base;
            }
            k += 1;
        }
    }

    /* update the Jumper edit script */
    if is_start != 0 {
        let mut k: i32 = (*(*(*hsp).map_info).edits).num_edits - 1;
        let mut p: i32 = (*hsp).query.end - 1;
        i = (*(*hsp).gap_info).size - 1;
        while i >= 0 {
            if *(*(*hsp).gap_info).op_type.offset(i as isize) != eGapAlignDel {
                p -= *(*(*hsp).gap_info).num.offset(i as isize);
                while k >= 0
                    && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_pos > p
                    && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_base != k_gap
                {
                    k -= 1;
                }
            } else {
                let mut j: i32;
                j = 0;
                while j < *(*(*hsp).gap_info).num.offset(i as isize) {
                    debug_assert!(k >= 0);
                    debug_assert!(
                        (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_base == k_gap
                    );
                    k -= 1;
                    j += 1;
                }
            }
            i -= 1;
        }
        k += 1;
        if k > 0 {
            i = 0;
            while i < (*(*(*hsp).map_info).edits).num_edits - k {
                *(*(*(*hsp).map_info).edits).edits.offset(i as isize) =
                    *(*(*(*hsp).map_info).edits).edits.offset((i + k) as isize);
                i += 1;
            }
            (*(*(*hsp).map_info).edits).num_edits -= k;
            debug_assert!((*(*(*hsp).map_info).edits).num_edits >= 0);
        }
    } else {
        let mut k: i32 = 0;
        let mut p: i32 = (*hsp).query.offset;
        let k_gap: u8 = 15;

        i = 0;
        while i < (*(*hsp).gap_info).size {
            if *(*(*hsp).gap_info).op_type.offset(i as isize) != eGapAlignDel {
                p += *(*(*hsp).gap_info).num.offset(i as isize);
                while k < (*(*(*hsp).map_info).edits).num_edits
                    && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_pos < p
                    && (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_base != k_gap
                {
                    k += 1;
                }
            } else {
                let mut j: i32;
                j = 0;
                while j < *(*(*hsp).gap_info).num.offset(i as isize) {
                    debug_assert!(
                        (*(*(*(*hsp).map_info).edits).edits.offset(k as isize)).query_base == k_gap
                    );
                    k += 1;
                    j += 1;
                }
            }
            i += 1;
        }
        (*(*(*hsp).map_info).edits).num_edits = k;
    }

    /* update HSP start positions */
    if is_start != 0 {
        (*hsp).query.offset += delta_query;
        (*hsp).subject.offset += delta_subject;
    } else {
        (*hsp).query.end -= delta_query;
        (*hsp).subject.end -= delta_subject;
    }

    /* update HSP score */
    (*hsp).score = s_compute_alignment_score(hsp, mismatch_score, gap_open_score, gap_extend_score);

    0
}

pub const NUM_ADAPTERS: i32 = 4;

pub const MAX_ADAPTER_LEN: i32 = 20;

/// Find adapeter on the 5' end in a single sequence. The search will start
/// towards the end of the last HSP (from, to)
pub unsafe extern "C-unwind" fn s_find_adapter_in_sequence(
    hsp_from: i32,
    hsp_to: i32,
    query: *mut u8,
    query_len: i32,
) -> i32 {
    /* Contaminants from FastQC config file:
    http://www.bioinformatics.babraham.ac.uk/projects/fastqc/ */
    /* Illumina universal adapter: AGATCGGAAGAG */
    /* Illumina small RNA adapter: ATGGAATTCTCG */
    /* Nextera transosase sequence: CTGTCTCTTATA */
    /* Illumina multiplexing adapter 1: GATCGGAAGAGCACACGTCT */
    let mut adapters_tab: [[u8; MAX_ADAPTER_LEN as usize]; NUM_ADAPTERS as usize] = [
        [0, 2, 0, 3, 1, 2, 2, 0, 0, 2, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 3, 2, 2, 0, 0, 3, 3, 1, 3, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0],
        [1, 3, 2, 3, 1, 3, 1, 3, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [2, 0, 3, 1, 2, 2, 0, 0, 2, 0, 2, 1, 0, 1, 0, 1, 2, 3, 1, 3],
    ];

    let lengths: [i32; NUM_ADAPTERS as usize] = [12, 12, 12, 20];
    let mut found: Boolean = FALSE;
    let mut adapter_start: i32 = -1;
    let mut adptr_idx: i32;
    let from: i32 = hsp_from;
    let to: i32 = hsp_to;
    /* max number of mismaches allowed for matching
    the adapter sequence + 1*/
    let k_max_errors: i32 = 1;

    if query.is_null() {
        return -1;
    }

    adptr_idx = 0;
    while found == 0 && adptr_idx < NUM_ADAPTERS {
        let adapter: *mut u8 = (&raw mut adapters_tab[adptr_idx as usize]).cast();
        let word: u32 = adapter.cast::<u32>().read_unaligned();
        let mut q: i32 = MAX(to - lengths[adptr_idx as usize], from);
        let mut i: i32 = 0;
        while q < query_len - 4 && q + i < query_len && i < lengths[adptr_idx as usize] {
            while q < query_len - 4 && query.offset(q as isize).cast::<u32>().read_unaligned() != word {
                q += 1;
            }
            if q < query_len - 4 {
                let mut errors: i32 = k_max_errors + 1;
                i = 0;
                while q + i < query_len && i < lengths[adptr_idx as usize] && errors != 0 {
                    if *query.offset((q + i) as isize) != *adapter.offset(i as isize) {
                        errors -= 1;
                    }
                    i += 1;
                }
                if q + i == query_len || i == lengths[adptr_idx as usize] {
                    adapter_start = q;
                    found = TRUE;
                    break;
                }

                q += 1;
            }
        }
        adptr_idx += 1;
    }

    debug_assert!(adapter_start <= query_len);
    adapter_start
}

/// Set adapter position in the chain and trim alignments that span beyond
/// adapter start position
pub unsafe extern "C-unwind" fn s_set_adapter(
    chains_ptr: *mut *mut HSPChain,
    adapter_pos: i32,
    query: *const u8,
    query_len: i32,
    scores: *const ScoringOptions,
) -> i16 {
    let mut head: *mut HSPChain = null_mut();
    let mut chain: *mut HSPChain = null_mut();
    let k_min_adapter_len: i32 = 3;

    if chains_ptr.is_null() || (*chains_ptr).is_null() || adapter_pos < 0 {
        return -1;
    }

    head = *chains_ptr;
    chain = *chains_ptr;
    /* iterate over chains */
    while !chain.is_null() {
        let mut hsp: *mut BlastHSP = (*(*chain).hsps).hsp;

        /* check the 3' alignment extent on the query and skip this chain
        if the query is covered almost to the end */
        if (*hsp).query.frame > 0 {
            /* for positive strand, check the last query position */
            let mut h: *mut HSPContainer = (*chain).hsps;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            debug_assert!(!h.is_null());
            if query_len - (*(*h).hsp).query.end < k_min_adapter_len {
                chain = (*chain).next;
                continue;
            }
        } else {
            /* for negative strand, check the first query position */
            debug_assert!(!hsp.is_null());
            if (*hsp).query.offset < k_min_adapter_len {
                chain = (*chain).next;
                continue;
            }
        }

        /* set adapter start position in the chain */
        (*chain).adapter = adapter_pos;

        /* Trim alignment that covers part of the adapter */
        /* for query on the positive strand */
        if (*hsp).query.frame > 0 {
            let mut h: *mut HSPContainer = (*chain).hsps;

            /* if all HSPs are behind the adapter, delete this chain;
            we require that HSP without adapter is at least 5 bases long */
            if (*(*h).hsp).query.offset >= adapter_pos - 5 {
                let mut prev: *mut HSPChain = head;
                let next: *mut HSPChain = (*chain).next;
                while !prev.is_null() && (*prev).next != chain {
                    prev = (*prev).next;
                }

                (*chain).next = null_mut();
                hsp_chain_free(chain);
                chain = next;
                if !prev.is_null() {
                    (*prev).next = next;
                } else {
                    head = chain;
                }

                continue;
            }

            /* find the first HSP with end position after adapter */
            while !h.is_null() && (*(*h).hsp).query.end <= adapter_pos {
                h = (*h).next;
            }

            /* if one is found */
            if !h.is_null() {
                let mut hh: *mut HSPContainer = null_mut();
                hsp = (*h).hsp;

                /* if adapter is with in the HSP trim the HSP */
                if (*hsp).query.offset < adapter_pos {
                    let old_score: i32 = (*hsp).score;
                    debug_assert!((*hsp).query.end - adapter_pos > 0);
                    s_trim_hsp(
                        hsp,
                        (*hsp).query.end - adapter_pos,
                        TRUE,
                        FALSE,
                        (*scores).penalty,
                        (*scores).gap_open,
                        (*scores).gap_extend,
                        query,
                    );
                    (*chain).score += (*hsp).score - old_score;

                    /* remove HSPs after h as they are past the adapter */
                    if !(*h).next.is_null() {
                        (*h).next = hsp_container_free((*h).next);
                    }
                } else {
                    /* otherwise delete h and everything after it */
                    hh = (*chain).hsps;
                    while !hh.is_null() && (*hh).next != h {
                        hh = (*hh).next;
                    }
                    debug_assert!(!hh.is_null());
                    (*hh).next = hsp_container_free((*hh).next);
                }

                /* compute the new chain score */
                (*chain).score = s_compute_chain_score(chain, scores, query_len, FALSE);
            }

            /* mark adapter in the HSPs */
            h = (*chain).hsps;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            (*(*(*h).hsp).map_info).right_edge |= MAPPER_ADAPTER as u8;
            (*(*(*h).hsp).map_info).right_edge |= MAPPER_EXON as u8;
        } else {
            /* negative strand: adapter is in the beginning of the chain */
            let pos_minus: i32 = query_len - adapter_pos - 1;
            let mut h: *mut HSPContainer = (*chain).hsps;

            /* find the first HSP with end position after adapter;
            we require that HSP without adapter is at least 5 bases long */
            while !h.is_null() && (*(*h).hsp).query.end <= pos_minus + 5 {
                h = (*h).next;
            }

            /* if all HSPs are before the adapter, delete this chain */
            if h.is_null() {
                /* remove chain */
                let mut prev: *mut HSPChain = head;
                let next: *mut HSPChain = (*chain).next;
                while !prev.is_null() && (*prev).next != chain {
                    prev = (*prev).next;
                }

                (*chain).next = null_mut();
                hsp_chain_free(chain);
                chain = next;
                if !prev.is_null() {
                    (*prev).next = next;
                } else {
                    head = chain;
                }

                continue;
            }

            /* if h is not the first HSP in the chain, remove all HSPs before
            h */
            if h != (*chain).hsps {
                let mut hh: *mut HSPContainer = (*chain).hsps;
                while !hh.is_null() && (*hh).next != h {
                    hh = (*hh).next;
                }
                debug_assert!(!hh.is_null());
                (*hh).next = null_mut();
                hsp_container_free((*chain).hsps);
                (*chain).hsps = h;

                /* compute new chain score */
                (*chain).score = s_compute_chain_score(chain, scores, query_len, FALSE);
            }
            debug_assert!(!h.is_null());

            /* set adapter information */
            hsp = (*(*chain).hsps).hsp;
            (*(*hsp).map_info).left_edge |= MAPPER_ADAPTER as u8;
            (*(*hsp).map_info).left_edge |= MAPPER_EXON as u8;

            /* trim HSP if necessary */
            if pos_minus >= (*hsp).query.offset {
                let old_score: i32 = (*hsp).score;
                debug_assert!(pos_minus - (*hsp).query.offset + 1 > 0);
                s_trim_hsp(
                    hsp,
                    pos_minus - (*hsp).query.offset + 1,
                    TRUE,
                    TRUE,
                    (*scores).penalty,
                    (*scores).gap_open,
                    (*scores).gap_extend,
                    query,
                );
                (*chain).score += (*hsp).score - old_score;
            }
        }

        chain = (*chain).next;
    }

    debug_assert!(head.is_null() || s_test_chains(head) != 0);
    *chains_ptr = head;

    0
}

pub unsafe extern "C-unwind" fn s_find_adapters(
    saved: *mut *mut HSPChain,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    score_opts: *const ScoringOptions,
) -> i32 {
    let mut query_idx: i32;

    query_idx = 0;
    while query_idx < (*query_info).num_queries {
        let mut chain: *mut HSPChain = null_mut();
        let mut ch: *mut HSPChain = null_mut();
        let mut query: *mut u8 = null_mut();
        let query_len: i32;
        let mut from: i32 = -1;
        let mut to: i32 = -1;
        let mut hsp: *mut BlastHSP = null_mut();
        let mut overhang: i32 = 0;
        let mut adapter_pos: i32 = -1;

        if (*saved.offset(query_idx as isize)).is_null() {
            query_idx += 1;
            continue;
        }

        /* we search for adapters and  only in the plus strand of the query */
        query = (*query_blk).sequence.offset(
            (*(*query_info).contexts.offset((query_idx * NUM_STRANDS) as isize)).query_offset as isize,
        );
        debug_assert!(!query.is_null());
        query_len = (*(*query_info).contexts.offset((query_idx * NUM_STRANDS) as isize)).query_length;

        /* find the best scoring chain */
        chain = *saved.offset(query_idx as isize);
        ch = (*chain).next;
        while !ch.is_null() {
            if (*ch).score > (*chain).score {
                chain = ch;
            }
            ch = (*ch).next;
        }
        debug_assert!(!chain.is_null());

        /* find query coverage by the whole chain */
        if (*(*(*chain).hsps).hsp).query.frame > 0 {
            let mut h: *mut HSPContainer = (*chain).hsps;
            from = (*(*h).hsp).query.offset;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            to = (*(*h).hsp).query.end;
        } else {
            let mut h: *mut HSPContainer = (*chain).hsps;
            to = query_len - (*(*h).hsp).query.offset;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            from = query_len - (*(*h).hsp).query.end;
        }
        debug_assert!(from >= 0 && to >= 0);

        /* do not search for adapters if the query is mostly covered by the
        best scoring chain */
        if from < 20 && to > query_len - 3 {
            query_idx += 1;
            continue;
        }

        /* find the chain with the longest overhang */
        chain = *saved.offset(query_idx as isize);
        ch = (*chain).next;
        while !ch.is_null() {
            let mut h: *mut HSPContainer = (*ch).hsps;
            if (*(*h).hsp).query.frame > 0 {
                while !(*h).next.is_null() {
                    h = (*h).next;
                }
                if query_len - (*(*h).hsp).query.end > overhang {
                    overhang = query_len - (*(*h).hsp).query.end;
                    chain = ch;
                }
            } else {
                if (*(*h).hsp).query.offset + 1 > overhang {
                    overhang = (*(*h).hsp).query.offset + 1;
                    chain = ch;
                }
            }
            ch = (*ch).next;
        }
        debug_assert!(!chain.is_null());

        /* find location from where to search for the adapter */
        hsp = (*(*chain).hsps).hsp;
        if (*hsp).query.frame > 0 {
            let mut h: *mut HSPContainer = (*chain).hsps;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            hsp = (*h).hsp;
        }
        debug_assert!(!hsp.is_null());

        if (*hsp).query.frame > 0 {
            from = (*hsp).query.offset;
            to = (*hsp).query.end;
        } else {
            from = query_len - (*hsp).query.end;
            to = query_len - (*hsp).query.offset;
        }

        /* do not search for adapters if the read aligns almost to the end */
        if to >= query_len - 3 {
            query_idx += 1;
            continue;
        }

        /* search for adapters */
        adapter_pos = s_find_adapter_in_sequence(from, to, query, query_len);

        /* set adapter information in all chains and trim HSPs that extend
        into the adapter */
        if adapter_pos >= 0 {
            s_set_adapter(saved.offset(query_idx as isize), adapter_pos, query, query_len, score_opts);
        }
        query_idx += 1;
    }

    0
}

/// Search for polyA tail at the end of a sequence and return the start position
pub unsafe extern "C-unwind" fn s_find_poly_a_in_sequence(sequence: *mut u8, length: i32) -> i32 {
    let mut i: i32;
    let k_base_a: u8 = 0;
    let mut num_a: i32 = 0;
    let mut err: i32 = 0;
    let k_max_errors: i32 = 3;

    if sequence.is_null() {
        return -1;
    }

    /* iterate over positions untile kMaxErrors non A bases are found */
    i = length - 1;
    while i >= 0 && err < k_max_errors {
        if *sequence.offset(i as isize) != k_base_a {
            err += 1;
        }

        i -= 1;
    }
    i += 1;

    /* find the beginnig of the string of As */
    while i < length - 1
        && (*sequence.offset(i as isize) != k_base_a || *sequence.offset((i + 1) as isize) != k_base_a)
    {
        if *sequence.offset(i as isize) != k_base_a {
            err -= 1;
        }
        i += 1;
    }

    num_a = length - i - err;

    /* short tails must have no errors */
    if num_a < 3 || num_a < 5 && err > 0 {
        return -1;
    }

    i
}

/// Set PolyA information in HSP chains
pub unsafe extern "C-unwind" fn s_set_poly_a_tail(
    chains: *mut HSPChain,
    positive_start: i32,
    negative_start: i32,
    query_len: i32,
) -> i32 {
    let mut ch: *mut HSPChain = null_mut();

    if chains.is_null() {
        return -1;
    }

    ch = chains;
    while !ch.is_null() {
        let mut h: *mut HSPContainer = (*ch).hsps;
        while !(*h).next.is_null() {
            h = (*h).next;
        }

        if query_len - (*(*h).hsp).query.end < 5 {
            ch = (*ch).next;
            continue;
        }

        if (*(*h).hsp).query.frame < 0 && negative_start >= 0
            || (*(*h).hsp).query.frame > 0 && positive_start >= 0
        {
            (*(*(*h).hsp).map_info).right_edge |= MAPPER_POLY_A as u8;
            (*(*(*h).hsp).map_info).right_edge |= MAPPER_EXON as u8;

            if (*(*h).hsp).query.frame > 0 {
                (*ch).poly_a = MAX(positive_start, (*(*h).hsp).query.end);
            } else {
                (*ch).poly_a = MAX(negative_start, (*(*h).hsp).query.end);
            }
        }
        ch = (*ch).next;
    }

    0
}

pub unsafe extern "C-unwind" fn s_find_poly_a_tails(
    saved: *mut *mut HSPChain,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut query_idx: i32;

    /* for each query */
    query_idx = 0;
    while query_idx < (*query_info).num_queries {
        let mut chain: *mut HSPChain = null_mut();
        let mut ch: *mut HSPChain = null_mut();
        let mut query: *mut u8 = null_mut();
        let query_len: i32;
        let mut from: i32 = -1;
        let mut to: i32 = -1;
        let positive_start: i32;
        let negative_start: i32;

        /* skip queries with no results and those with adapters */
        if (*saved.offset(query_idx as isize)).is_null() || (**saved.offset(query_idx as isize)).adapter >= 0
        {
            query_idx += 1;
            continue;
        }

        query_len = (*(*query_info).contexts.offset((query_idx * NUM_STRANDS) as isize)).query_length;

        /* find the best scoring chain */
        chain = *saved.offset(query_idx as isize);
        ch = (*chain).next;
        while !ch.is_null() {
            if (*ch).score > (*chain).score {
                chain = ch;
            }
            ch = (*ch).next;
        }
        debug_assert!(!chain.is_null());

        /* find query coverage by the whole chain */
        if (*(*(*chain).hsps).hsp).query.frame > 0 {
            let mut h: *mut HSPContainer = (*chain).hsps;
            from = (*(*h).hsp).query.offset;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            to = (*(*h).hsp).query.end;
        } else {
            let mut h: *mut HSPContainer = (*chain).hsps;
            to = query_len - (*(*h).hsp).query.offset;
            while !(*h).next.is_null() {
                h = (*h).next;
            }
            from = query_len - (*(*h).hsp).query.end;
        }
        debug_assert!(from >= 0 && to >= 0);

        /* do not search for polyA tails if the query is mostly covered by the
        best scoring chain */
        if from < 4 && to > query_len - 3 {
            query_idx += 1;
            continue;
        }

        /* search for polyA tail on the positive strand */
        query = (*query_blk).sequence.offset(
            (*(*query_info).contexts.offset((query_idx * NUM_STRANDS) as isize)).query_offset as isize,
        );
        positive_start = s_find_poly_a_in_sequence(query, query_len);

        /* search for the polyA tail on the negative strand */
        query = (*query_blk).sequence.offset(
            (*(*query_info).contexts.offset((query_idx * NUM_STRANDS + 1) as isize)).query_offset as isize,
        );
        negative_start = s_find_poly_a_in_sequence(query, query_len);

        /* set polyA start positions and HSP flags in the saved chains */
        if positive_start >= 0 || negative_start >= 0 {
            s_set_poly_a_tail(*saved.offset(query_idx as isize), positive_start, negative_start, query_len);
        }
        query_idx += 1;
    }

    0
}

/// Merge two HSPs into one. The two HSPs may only be separated by at most
/// one gap or mismatch. Function returns NULL is the HSPs cannon be merged
pub unsafe extern "C-unwind" fn s_merge_hs_ps(
    first: *const BlastHSP,
    second: *const BlastHSP,
    query: *const u8,
    score_opts: *const ScoringOptions,
) -> *mut BlastHSP {
    let mut merged_hsp: *mut BlastHSP = null_mut(); /* this will be the result */
    let hsp: *const BlastHSP = second;
    let mut query_gap: i32;
    let mut subject_gap: i32;
    let mut mismatches: i32 = 0;
    let gap_info_size: i32;
    let edits_size: i32;
    let mut k: i32;
    let mut offset: i32;
    let k_gap: u8 = 15;

    if first.is_null() || second.is_null() || query.is_null() || score_opts.is_null() {
        return null_mut();
    }

    merged_hsp = blast_hsp_clone(first);
    if merged_hsp.is_null() {
        return null_mut();
    }

    query_gap = (*second).subject.offset - (*first).subject.end;
    subject_gap = (*second).query.offset - (*first).query.end;

    if query_gap < 0 || subject_gap < 0 {
        return null_mut();
    }

    if MAX(query_gap, subject_gap) < 4 {
        mismatches = MIN(query_gap, subject_gap);
        query_gap -= mismatches;
        subject_gap -= mismatches;
    }

    gap_info_size = (*(*first).gap_info).size + (*(*second).gap_info).size + 3;

    edits_size = (*(*(*first).map_info).edits).num_edits
        + (*(*(*second).map_info).edits).num_edits
        + mismatches
        + query_gap
        + subject_gap;

    /* FIXME: should be done through an API */
    /* reallocate memory for edit scripts */
    (*(*merged_hsp).gap_info).op_type = realloc(
        (*(*merged_hsp).gap_info).op_type.cast(),
        gap_info_size as usize * size_of::<EGapAlignOpType>(),
    )
    .cast();

    (*(*merged_hsp).gap_info).num =
        realloc((*(*merged_hsp).gap_info).num.cast(), gap_info_size as usize * size_of::<i32>()).cast();

    (*(*(*merged_hsp).map_info).edits).edits = realloc(
        (*(*(*merged_hsp).map_info).edits).edits.cast(),
        edits_size as usize * size_of::<JumperEdit>(),
    )
    .cast();

    if (*(*merged_hsp).gap_info).op_type.is_null()
        || (*(*merged_hsp).gap_info).num.is_null()
        || (*(*(*merged_hsp).map_info).edits).edits.is_null()
    {
        blast_hsp_free(merged_hsp);
        return null_mut();
    }

    /* add mismatches to gap_info */
    if mismatches > 0 {
        if *(*(*merged_hsp).gap_info).op_type.offset(((*(*merged_hsp).gap_info).size - 1) as isize)
            == eGapAlignSub
        {
            *(*(*merged_hsp).gap_info).num.offset(((*(*merged_hsp).gap_info).size - 1) as isize) +=
                mismatches;
        } else {
            *(*(*merged_hsp).gap_info).op_type.offset((*(*merged_hsp).gap_info).size as isize) = eGapAlignSub;
            *(*(*merged_hsp).gap_info).num.offset((*(*merged_hsp).gap_info).size as isize) = mismatches;
            (*(*merged_hsp).gap_info).size += 1;
        }
        debug_assert!((*(*merged_hsp).gap_info).size <= gap_info_size);
    }

    /* add query gap to gap info */
    if query_gap > 0 {
        if *(*(*merged_hsp).gap_info).op_type.offset(((*(*merged_hsp).gap_info).size - 1) as isize)
            == eGapAlignDel
        {
            *(*(*merged_hsp).gap_info).num.offset(((*(*merged_hsp).gap_info).size - 1) as isize) += query_gap;
        } else {
            *(*(*merged_hsp).gap_info).op_type.offset((*(*merged_hsp).gap_info).size as isize) = eGapAlignDel;
            *(*(*merged_hsp).gap_info).num.offset((*(*merged_hsp).gap_info).size as isize) = query_gap;
            (*(*merged_hsp).gap_info).size += 1;
        }
        debug_assert!((*(*merged_hsp).gap_info).size <= gap_info_size);
    }

    /* add subject gap to gap info */
    if subject_gap > 0 {
        if *(*(*merged_hsp).gap_info).op_type.offset(((*(*merged_hsp).gap_info).size - 1) as isize)
            == eGapAlignIns
        {
            *(*(*merged_hsp).gap_info).num.offset(((*(*merged_hsp).gap_info).size - 1) as isize) +=
                subject_gap;
        } else {
            *(*(*merged_hsp).gap_info).op_type.offset((*(*merged_hsp).gap_info).size as isize) = eGapAlignIns;
            *(*(*merged_hsp).gap_info).num.offset((*(*merged_hsp).gap_info).size as isize) = subject_gap;
            (*(*merged_hsp).gap_info).size += 1;
        }
        debug_assert!((*(*merged_hsp).gap_info).size <= gap_info_size);
    }

    /* merge gap_info */
    k = 0;
    while k < (*(*hsp).gap_info).size {
        if *(*(*merged_hsp).gap_info).op_type.offset(((*(*merged_hsp).gap_info).size - 1) as isize)
            == *(*(*hsp).gap_info).op_type.offset(k as isize)
        {
            *(*(*merged_hsp).gap_info).num.offset(((*(*merged_hsp).gap_info).size - 1) as isize) +=
                *(*(*hsp).gap_info).num.offset(k as isize);
        } else {
            *(*(*merged_hsp).gap_info).op_type.offset((*(*merged_hsp).gap_info).size as isize) =
                *(*(*hsp).gap_info).op_type.offset(k as isize);

            *(*(*merged_hsp).gap_info).num.offset(post_inc!((*(*merged_hsp).gap_info).size) as isize) =
                *(*(*hsp).gap_info).num.offset(k as isize);
        }
        debug_assert!((*(*merged_hsp).gap_info).size <= gap_info_size);
        k += 1;
    }

    /* find translation of a query into the subject position:
    query pos + offset = subject pos */
    offset = (*merged_hsp).subject.offset - (*merged_hsp).query.offset;
    k = 0;
    while k < (*(*(*merged_hsp).map_info).edits).num_edits {
        if (*(*(*(*merged_hsp).map_info).edits).edits.offset(k as isize)).query_base == k_gap {
            offset += 1;
        } else if (*(*(*(*merged_hsp).map_info).edits).edits.offset(k as isize)).subject_base == k_gap {
            offset -= 1;
        }
        k += 1;
    }

    /* add mismatches to jumper edits */
    if mismatches > 0 {
        k = 0;
        while k < mismatches {
            let subject_pos: i32;
            let edit: *mut JumperEdit = (*(*(*merged_hsp).map_info).edits)
                .edits
                .offset(post_inc!((*(*(*merged_hsp).map_info).edits).num_edits) as isize);

            (*edit).query_pos = (*merged_hsp).query.end + k;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            (*edit).query_base = *query.offset((*edit).query_pos as isize);

            subject_pos = (*edit).query_pos + offset - (*merged_hsp).subject.end;
            if !(*(*merged_hsp).map_info).subject_overhangs.is_null()
                && !(*(*(*merged_hsp).map_info).subject_overhangs).right.is_null()
                && subject_pos < (*(*(*merged_hsp).map_info).subject_overhangs).right_len
            {
                (*edit).subject_base =
                    *(*(*(*merged_hsp).map_info).subject_overhangs).right.offset(subject_pos as isize);
            } else {
                (*edit).subject_base = (*edit).query_base;
            }

            debug_assert!((*(*(*merged_hsp).map_info).edits).num_edits <= edits_size);
            k += 1;
        }
    }

    /* add query gap to jumper edits */
    if query_gap > 0 {
        k = 0;
        while k < query_gap {
            let subject_pos: i32;
            let edit: *mut JumperEdit = (*(*(*merged_hsp).map_info).edits)
                .edits
                .offset(post_inc!((*(*(*merged_hsp).map_info).edits).num_edits) as isize);

            (*edit).query_pos = (*merged_hsp).query.end + mismatches;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            (*edit).query_base = k_gap;

            subject_pos = (*edit).query_pos + offset - (*merged_hsp).subject.end;
            if !(*(*merged_hsp).map_info).subject_overhangs.is_null()
                && !(*(*(*merged_hsp).map_info).subject_overhangs).right.is_null()
                && subject_pos < (*(*(*merged_hsp).map_info).subject_overhangs).right_len
            {
                (*edit).subject_base =
                    *(*(*(*merged_hsp).map_info).subject_overhangs).right.offset(subject_pos as isize);
            } else {
                (*edit).subject_base = 0;
            }
            offset += 1;

            debug_assert!((*(*(*merged_hsp).map_info).edits).num_edits <= edits_size);
            k += 1;
        }
    }

    /* add subject gap to jumper edits */
    if subject_gap > 0 {
        k = 0;
        while k < subject_gap {
            let edit: *mut JumperEdit = (*(*(*merged_hsp).map_info).edits)
                .edits
                .offset(post_inc!((*(*(*merged_hsp).map_info).edits).num_edits) as isize);

            (*edit).query_pos = (*merged_hsp).query.end + mismatches + k;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            (*edit).query_base = *query.offset((*edit).query_pos as isize);
            (*edit).subject_base = k_gap;

            debug_assert!((*(*(*merged_hsp).map_info).edits).num_edits <= edits_size);
            k += 1;
        }
    }

    /* merge jumper edits */
    if (*(*(*hsp).map_info).edits).num_edits != 0 {
        let edit: *mut JumperEdit = (*(*(*merged_hsp).map_info).edits)
            .edits
            .offset((*(*(*merged_hsp).map_info).edits).num_edits as isize);

        debug_assert!(
            (*(*(*merged_hsp).map_info).edits).num_edits + (*(*(*hsp).map_info).edits).num_edits
                <= edits_size
        );

        memcpy(
            edit.cast(),
            (*(*(*hsp).map_info).edits).edits.cast(),
            (*(*(*hsp).map_info).edits).num_edits as usize * size_of::<JumperEdit>(),
        );

        (*(*(*merged_hsp).map_info).edits).num_edits += (*(*(*hsp).map_info).edits).num_edits;
    }

    /* update alignment extents, scores, etc */
    (*merged_hsp).query.end = (*hsp).query.end;
    (*merged_hsp).subject.end = (*hsp).subject.end;
    (*merged_hsp).score = s_compute_alignment_score(
        merged_hsp,
        (*score_opts).penalty,
        (*score_opts).gap_open,
        (*score_opts).gap_extend,
    );

    (*(*merged_hsp).map_info).right_edge = (*(*hsp).map_info).right_edge;
    if (*(*merged_hsp).map_info).subject_overhangs.is_null() {
        return merged_hsp;
    }

    if (*(*hsp).map_info).subject_overhangs.is_null()
        || (*(*(*hsp).map_info).subject_overhangs).right_len == 0
        || (*(*(*hsp).map_info).subject_overhangs).right.is_null()
    {
        (*(*(*merged_hsp).map_info).subject_overhangs).right_len = 0;
        if !(*(*(*merged_hsp).map_info).subject_overhangs).right.is_null() {
            sfree!((*(*(*merged_hsp).map_info).subject_overhangs).right);
            (*(*(*merged_hsp).map_info).subject_overhangs).right = null_mut();
        }
    } else {
        let new_right_len: i32 = (*(*(*hsp).map_info).subject_overhangs).right_len;
        if (*(*(*merged_hsp).map_info).subject_overhangs).right_len < new_right_len {
            (*(*(*merged_hsp).map_info).subject_overhangs).right = realloc(
                (*(*(*merged_hsp).map_info).subject_overhangs).right.cast(),
                new_right_len as usize * size_of::<u8>(),
            )
            .cast();
        }
        memcpy(
            (*(*(*merged_hsp).map_info).subject_overhangs).right.cast(),
            (*(*(*hsp).map_info).subject_overhangs).right.cast(),
            new_right_len as usize * size_of::<u8>(),
        );
    }

    merged_hsp
}

/// Find paired reads mapped to different database sequences
pub unsafe extern "C-unwind" fn s_find_rearranged_pairs(
    saved: *mut *mut HSPChain,
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut query_idx: i32;

    /* iterate over single reads from each pair */
    query_idx = 0;
    while query_idx + 1 < (*query_info).num_queries {
        let chain: *mut HSPChain = *saved.offset(query_idx as isize);
        let thepair: *mut HSPChain = *saved.offset((query_idx + 1) as isize);

        /* skip queries with no results */
        if chain.is_null() || thepair.is_null() {
            query_idx += 1;
            continue;
        }

        /* skip queries that do not have pairs */
        if (*(*query_info).contexts.offset((query_idx * NUM_STRANDS) as isize)).segment_flags
            != eFirstSegment as i32
        {
            query_idx += 1;
            continue;
        }

        /* skip queries with more than one saved chain and ones that already
        have a pair */
        if !(*chain).next.is_null() || !(*chain).pair.is_null() || !(*thepair).next.is_null() {
            query_idx += 1;
            continue;
        }

        /* skip chains aligned to the same subject; these are taken care of
        elsewhere */
        if (*chain).oid == (*thepair).oid {
            query_idx += 1;
            continue;
        }

        /* skip HSP chains aligned on the same strands */
        if SIGN((*(*(*chain).hsps).hsp).query.frame as i32)
            == SIGN((*(*(*thepair).hsps).hsp).query.frame as i32)
        {
            query_idx += 1;
            continue;
        }

        /* mark the pair */
        (*chain).pair = thepair;
        (*thepair).pair = chain;

        (*chain).pair_conf = PAIR_PARALLEL as u8;
        (*thepair).pair_conf = PAIR_PARALLEL as u8;
        query_idx += 1;
    }

    0
}

/// Sort chains by score in descending order
pub unsafe extern "C" fn s_compare_chains_by_score(cha: *const c_void, chb: *const c_void) -> i32 {
    let a: *const HSPChain = *cha.cast_mut().cast();
    let b: *const HSPChain = *chb.cast_mut().cast();

    if (*a).score < (*b).score {
        return 1;
    } else if (*a).score > (*b).score {
        return -1;
    } else {
        return 0;
    }
}

/// Remove chains with scores below the these of the best ones considering
/// score bonus for pairs and count the number of chains with same of better
/// score for each chain
pub unsafe extern "C-unwind" fn s_prune_chains(saved: *mut *mut HSPChain, num_queries: i32, pair_bonus: i32) -> i32 {
    let mut query_idx: i32;
    let mut array_size: i32 = 10;
    let mut array: *mut *mut HSPChain = calloc(array_size as usize, size_of::<*mut HSPChain>()).cast();

    /* Prunning is done in two passes: first considering single chains,
    then considering pairs. The first pass breaks pairs where there is much
    better chain with no pair. The second pass selects the best scoring
    chains giving preference to pairs. Pairs are preferable, so they get
    additional score. Two passes are requires, because we compare single
    chains with single chains and pairs with pairs. This is to avoid
    breaking pairs in situations with two pairs with one high scoring
    chain. */
    /* first pass: for each query remove poor scoring chains that may split
    pairs */
    query_idx = 0;
    while query_idx < num_queries {
        let mut chain: *mut HSPChain = *saved.offset(query_idx as isize);
        let mut prev: *mut HSPChain = null_mut();
        let mut best_score: i32 = 0;

        if chain.is_null() || (*chain).next.is_null() {
            query_idx += 1;
            continue;
        }

        /* find the best single chain score */
        chain = *saved.offset(query_idx as isize);
        while !chain.is_null() {
            if (*chain).score > best_score {
                best_score = (*chain).score;
            }
            chain = (*chain).next;
        }

        /* remove chains with poor scores, considering pair bonus */
        chain = *saved.offset(query_idx as isize);
        while !chain.is_null() {
            let score: i32 =
                if !(*chain).pair.is_null() { (*chain).score + pair_bonus } else { (*chain).score };

            if score < best_score {
                let next: *mut HSPChain = (*chain).next;

                (*chain).next = null_mut();
                hsp_chain_free(chain);
                chain = next;

                if !prev.is_null() {
                    (*prev).next = next;
                } else {
                    *saved.offset(query_idx as isize) = next;
                }
            } else {
                prev = chain;
                chain = (*chain).next;
            }
        }
        query_idx += 1;
    }

    /* second pass: for each query remove chains scoring poorer than the best
    ones considering pair bonus */
    query_idx = 0;
    while query_idx < num_queries {
        let mut chain: *mut HSPChain = *saved.offset(query_idx as isize);
        let mut prev: *mut HSPChain = null_mut();
        let mut best_score: i32 = 0;
        let mut best_pair_score: i32 = 0;
        let mut i: i32;
        let mut count: i32 = 0;
        let mut num_chains: i32 = 0;

        if chain.is_null() {
            query_idx += 1;
            continue;
        }

        if (*chain).next.is_null() {
            (*chain).count = 1;
            query_idx += 1;
            continue;
        }

        /* find the best scores for single chains and pairs */
        chain = *saved.offset(query_idx as isize);
        while !chain.is_null() {
            let score: i32 =
                if !(*chain).pair.is_null() { (*chain).score + pair_bonus } else { (*chain).score };
            if score >= best_score {
                best_score = score;
            }

            if !(*chain).pair.is_null() && (*chain).score + (*(*chain).pair).score >= best_pair_score {
                best_pair_score = (*chain).score + (*(*chain).pair).score;
            }

            /* collect chains in the array */
            if num_chains >= array_size {
                array_size *= 2;
                array = realloc(array.cast(), array_size as usize * size_of::<*mut HSPChain>()).cast();
                if array.is_null() {
                    return -1;
                }
            }
            *array.offset(post_inc!(num_chains) as isize) = chain;
            chain = (*chain).next;
        }

        /* sort chains by scores in descending order */
        debug_assert!(num_chains > 1);
        qsort(array.cast(), num_chains as usize, size_of::<*mut HSPChain>(), Some(s_compare_chains_by_score));

        /* find multiplicity for each chain: number of chains with same or
        larger score */
        /* Note that multiplicity is currently not reported. Only the number
        of returned hits for each query is reported */
        i = 0;
        while i < num_chains {
            let mut k: i32;

            count += 1;
            /* check for chains with the same score */
            k = i + 1;
            while k < num_chains && (**array.offset(k as isize)).score == (**array.offset(i as isize)).score {
                k += 1;
                count += 1;
            }

            /* save multiplicity */
            while i < k {
                (**array.offset(i as isize)).count = count;
                i += 1;
            }
            i -= 1;
            i += 1;
        }

        /* remove chains with poor score and count chains with equal or better
        score to the minimum pair one */
        chain = *saved.offset(query_idx as isize);
        while !chain.is_null() {
            let score: i32 =
                if !(*chain).pair.is_null() { (*chain).score + pair_bonus } else { (*chain).score };

            /* We compare single chains with single chains and pairs with
            pairs. There may be pairs with one strong and one weak hit.
            Comparing single chain scores we can be left with single chains
            from different pairs. This comparison aviods that. The first
            pass ensures that pairs with poor scoring chains are removed,
            so we do not have to compare singles with pairs. */
            if (*chain).pair.is_null() && score < best_score
                || !(*chain).pair.is_null() && (*chain).score + (*(*chain).pair).score < best_pair_score
            {
                let next: *mut HSPChain = (*chain).next;

                (*chain).next = null_mut();
                hsp_chain_free(chain);
                chain = next;

                if !prev.is_null() {
                    (*prev).next = next;
                } else {
                    *saved.offset(query_idx as isize) = next;
                }
            } else {
                prev = chain;
                chain = (*chain).next;
            }
        }
        query_idx += 1;
    }

    if !array.is_null() {
        sfree!(array);
    }

    0
}

/// Compare chains by subject oid and offfset
pub unsafe extern "C" fn s_compare_chains_by_oid(cha: *const c_void, chb: *const c_void) -> i32 {
    let a: *const HSPChain = *cha.cast_mut().cast();
    let b: *const HSPChain = *chb.cast_mut().cast();

    if (*a).oid > (*b).oid {
        return 1;
    } else if (*a).oid < (*b).oid {
        return -1;
    } else if (*(*(*a).hsps).hsp).subject.offset > (*(*(*b).hsps).hsp).subject.offset {
        return 1;
    } else if (*(*(*a).hsps).hsp).subject.offset < (*(*(*b).hsps).hsp).subject.offset {
        return -1;
    }

    0
}

/// Sort chains by subject oid and position and HSPs in the chains by query and
/// subject positions
pub unsafe extern "C-unwind" fn s_sort_chains(
    saved: *mut *mut HSPChain,
    num_queries: i32,
    comp: Option<unsafe extern "C" fn(*const c_void, *const c_void) -> i32>,
) -> i32 {
    let mut i: i32;
    let mut array_size: i32 = 50;
    let mut chain_array: *mut *mut HSPChain = null_mut();

    if saved.is_null() || num_queries < 0 {
        return -1;
    }

    chain_array = calloc(array_size as usize, size_of::<*mut HSPChain>()).cast();
    if chain_array.is_null() {
        return -1;
    }

    /* for each query */
    i = 0;
    while i < num_queries {
        let mut chain: *mut HSPChain = *saved.offset(i as isize);
        let mut num_chains: i32 = 0;
        let mut k: i32;

        if chain.is_null() {
            i += 1;
            continue;
        }

        /* create an array of pointer to chains */
        while !chain.is_null() {
            if num_chains >= array_size {
                array_size *= 2;
                chain_array =
                    realloc(chain_array.cast(), array_size as usize * size_of::<*mut HSPChain>()).cast();

                debug_assert!(!chain_array.is_null());
                if chain_array.is_null() {
                    return -1;
                }
            }
            *chain_array.offset(post_inc!(num_chains) as isize) = chain;
            chain = (*chain).next;
        }

        if num_chains > 1 {
            /* sort chains */
            qsort(chain_array.cast(), num_chains as usize, size_of::<*mut HSPChain>(), comp);

            /* create the list of chains in the new order */
            k = 0;
            while k < num_chains - 1 {
                (**chain_array.offset(k as isize)).next = *chain_array.offset((k + 1) as isize);
                k += 1;
            }
            (**chain_array.offset((num_chains - 1) as isize)).next = null_mut();

            *saved.offset(i as isize) = *chain_array.add(0);
            debug_assert!(!(*saved.offset(i as isize)).is_null());
        }
        i += 1;
    }

    if !chain_array.is_null() {
        free(chain_array.cast());
    }

    0
}

/// Separate HSPs that overlap on the query to different chains (most output
/// formats do not support query overlaps)
pub unsafe extern "C-unwind" fn s_remove_overlaps(
    mut chain: *mut HSPChain,
    score_opts: *const ScoringOptions,
    query_len: i32,
) -> i32 {
    let mut h: *mut HSPContainer = null_mut();
    let mut prev: *mut HSPContainer = null_mut();
    let tail: *mut HSPChain = (*chain).next;
    let mut head: *mut HSPChain = chain;
    let mut rescore: Boolean = FALSE;

    if chain.is_null() {
        return -1;
    }

    /* current and previous HSP */
    h = (*(*chain).hsps).next;
    prev = (*chain).hsps;

    while !h.is_null() {
        /* if HSPs overlap on the query */
        if (*(*prev).hsp).query.end > (*(*h).hsp).query.offset {
            /* do a flat copy of the chain */
            let new_chain: *mut HSPChain = hsp_chain_new((*chain).context);
            memcpy(new_chain.cast(), chain.cast(), size_of::<HSPChain>());
            (*new_chain).pair = null_mut();
            (*new_chain).next = null_mut();

            /* new chain starts with h */
            (*new_chain).hsps = h;

            /* the original chain ends on the previous HSP */
            (*prev).next = null_mut();

            /* add new chain to the list */
            (*head).next = new_chain;
            head = new_chain;

            rescore = TRUE;
        }
        prev = h;
        h = (*h).next;
    }

    /* compute chains scores */
    if rescore != 0 {
        while !chain.is_null() {
            (*chain).score = s_compute_chain_score(chain, score_opts, query_len, FALSE);
            chain = (*chain).next;
        }
    }

    /* re-attach other chains to the list */
    (*head).next = tail;

    0
}

/// Removes chains with scores below the cutoff
pub unsafe extern "C-unwind" fn s_filter_chains(
    chains_ptr: *mut *mut HSPChain,
    cutoff_score: i32,
    cutoff_edit_distance: i32,
) -> i32 {
    let mut chain: *mut HSPChain = *chains_ptr;

    while !chain.is_null() && s_test_cutoffs(chain, cutoff_score, cutoff_edit_distance) == 0 {
        /*chain->score < cutoff_score*/
        let next: *mut HSPChain = (*chain).next;
        (*chain).next = null_mut();
        hsp_chain_free(chain);
        chain = next;
    }
    *chains_ptr = chain;

    if !chain.is_null() {
        while !chain.is_null() && !(*chain).next.is_null() {
            if s_test_cutoffs((*chain).next, cutoff_score, cutoff_edit_distance) == 0 {
                /*chain->next->score < cutoff_score*/
                let next: *mut HSPChain = (*(*chain).next).next;
                (*(*chain).next).next = null_mut();
                hsp_chain_free((*chain).next);
                (*chain).next = next;
            } else {
                chain = (*chain).next;
            }
        }
    }

    0
}

/// Populate HSP data and save final results
pub unsafe extern "C-unwind" fn s_finalize(
    saved: *mut *mut HSPChain,
    results: *mut BlastMappingResults,
    query_info: *const BlastQueryInfo,
    query_blk: *const BLAST_SequenceBlk,
    score_opts: *const ScoringOptions,
    _is_paired: Boolean,
    cutoff_score: i32,
    cutoff_edit_dist: i32,
) -> i32 {
    let mut query_idx: i32;
    let k_pair_bonus: i32 = 21;

    /* remove poor scoring chains and find chain multiplicity */
    if getenv(c"MAPPER_NO_PRUNNING".as_ptr()).is_null() {
        s_prune_chains(saved, (*query_info).num_queries, k_pair_bonus);
    }

    /* find adapters in query sequences */
    s_find_adapters(saved, query_blk, query_info, score_opts);

    /* find polyA tails in query sequences */
    s_find_poly_a_tails(saved, query_blk, query_info);

    /* find pairs of chains aligned to different subjects */
    s_find_rearranged_pairs(saved, query_info);

    /* sort chains by subject oid to ensure stable results for multithreaded
    runs; sorting must be done here so that compartment numbers are stable */
    /* FIXME: this may not be needed */
    s_sort_chains(saved, (*query_info).num_queries, Some(s_compare_chains_by_oid));

    /* separate HSPs that overlap on the query into different chains */
    if !getenv(c"MAPPER_NO_OVERLAPPED_HSP_MERGE".as_ptr()).is_null() {
        query_idx = 0;
        while query_idx < (*query_info).num_queries {
            let mut chain: *mut HSPChain = *saved.offset(query_idx as isize);
            let query_len: i32;

            if chain.is_null() {
                query_idx += 1;
                continue;
            }

            query_len = (*(*query_info).contexts.offset((*chain).context as isize)).query_length;
            while !chain.is_null() {
                s_remove_overlaps(chain, score_opts, query_len);
                chain = (*chain).next;
            }
            query_idx += 1;
        }
    }

    /* remove chains with score below cutoff */
    query_idx = 0;
    while query_idx < (*query_info).num_queries {
        s_filter_chains(saved.offset(query_idx as isize), cutoff_score, cutoff_edit_dist);
        query_idx += 1;
    }

    /* Compute number of results to store, and number of unique mappings for
    each query (some chains may be copied to create pairs) */
    /* count number of unique mappings */
    query_idx = 0;
    while query_idx < (*query_info).num_queries {
        let mut chain: *mut HSPChain = *saved.offset(query_idx as isize);
        let mut prev: *mut HSPChain = chain;
        let mut num_unique: i32 = 1;

        if chain.is_null() {
            query_idx += 1;
            continue;
        }

        chain = (*chain).next;
        while !chain.is_null() {
            if (*prev).oid != (*chain).oid || s_find_fragment_start(prev) != s_find_fragment_start(chain) {
                num_unique += 1;
            }
            chain = (*chain).next;
            prev = (*prev).next;
        }

        /* FIXME: for tabular output check count computed earlier */
        chain = *saved.offset(query_idx as isize);
        while !chain.is_null() {
            (*chain).count = num_unique;
            chain = (*chain).next;
        }
        query_idx += 1;
    }

    (*results).chain_array = saved;
    (*results).num_queries = (*query_info).num_queries;

    0
}

/// Perform post-run clean-ups
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_final(data: *mut c_void, mapping_results: *mut c_void) -> i32 {
    let spl_data: *mut BlastHSPMapperData = data.cast();
    let params: *mut BlastHSPMapperParams = (*spl_data).params;
    let results: *mut BlastMappingResults = mapping_results.cast();

    debug_assert!(!(*spl_data).saved_chains.is_null());

    if !(*spl_data).saved_chains.is_null() {
        s_finalize(
            (*spl_data).saved_chains,
            results,
            (*spl_data).query_info,
            (*spl_data).query,
            &raw mut (*params).scoring_options,
            (*params).paired,
            (*params).cutoff_score,
            (*params).cutoff_edit_dist,
        );
    }

    (*spl_data).saved_chains = null_mut();

    0
}

/// A node representing an HSP for finding the best chain of HSPs for RNA-seq
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPNode {
    /// pointer to the entry in hsp_list
    pub hsp: *mut *mut BlastHSP,
    /// score for path that starts at this node
    pub best_score: i32,
    /// next node in the path
    pub path_next: *mut HSPNode,
}

/// Copy a array of HSP nodes
pub unsafe extern "C-unwind" fn s_hsp_node_array_copy(dest: *mut HSPNode, source: *mut HSPNode, num: i32) -> i32 {
    let mut i: i32;

    if dest.is_null() || source.is_null() {
        return -1;
    }

    i = 0;
    while i < num {
        *dest.offset(i as isize) = *source.offset(i as isize);
        if !(*source.offset(i as isize)).path_next.is_null() {
            (*dest.offset(i as isize)).path_next =
                dest.offset((*source.offset(i as isize)).path_next.offset_from(source));
        }
        i += 1;
    }

    0
}

/// Maximum number of top scoring HSP chains to report for a single read and
/// strand
pub const MAX_NUM_HSP_PATHS: i32 = 40;

/// A chain of HSPs aligning a spliced RNA-Seq read to a genome
#[repr(C)]
#[derive(Clone, Copy)]
pub struct HSPPath {
    /// array of chain starting nodes
    pub start: *mut *mut HSPNode,
    /// number of chains
    pub num_paths: i32,
    /// all chains in start have this cumulative score
    pub score: i32,
}

pub unsafe extern "C-unwind" fn hsp_path_free(path: *mut HSPPath) -> *mut HSPPath {
    if !path.is_null() {
        if !(*path).start.is_null() {
            free((*path).start.cast());
        }
        free(path.cast());
    }

    null_mut()
}

pub unsafe extern "C-unwind" fn hsp_path_new() -> *mut HSPPath {
    let retval: *mut HSPPath = calloc(1, size_of::<HSPPath>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).start = calloc(MAX_NUM_HSP_PATHS as usize, size_of::<*mut HSPNode>()).cast();
    if (*retval).start.is_null() {
        free(retval.cast());
        return null_mut();
    }

    retval
}

pub const NUM_SIGNALS: i32 = 23;

pub const NUM_SIGNALS_CONSENSUS: i32 = 2;

/// Find a split for HSPs overlapping on the query by finding splice signals in
/// the subject sequence. The first HSP must have smaller query offset than the
/// second one. Subject is recreated from the query sequence and information
/// in an HSP.
/// @param first HSP with smaller query offset [in|out]
/// @param second HSP with larger query offset [in|out]
/// @param query Query sequence [in]
/// @return Status
pub unsafe extern "C-unwind" fn s_find_splice_junctions_for_overlaps(
    first: *mut BlastHSP,
    second: *mut BlastHSP,
    query: *mut u8,
    query_len: i32,
    consensus_only: Boolean,
) -> i32 {
    let mut i: i32;
    let mut k: i32;
    /* splice signal pairs from include/algo/sequence/consensus_splice.hpp */
    /* GTAG */
    /* CTAC (reverse complement) */
    /* GCAG */
    /* CTGC */
    /* ATAC */
    /* GTAT */
    /* GTTG */
    /* CAAC */
    /* GTGG */
    /* CCAC */
    /* GTAA */
    /* TTAC */
    /* GAAG */
    /* CTTC */
    /* TTAG */
    /* CTAA */
    /* ATAG */
    /* CTAT */
    /* GGAG */
    /* CTCC */
    /* ATAT (revese complemented is self) */
    /* ATAA */
    /* TTAT */
    let signals: [u8; NUM_SIGNALS as usize] = [
        0xb2, 0x71, 0x92, 0x79, 0x31, 0xb3, 0xbe, 0x41, 0xba, 0x51, 0xb0, 0xf1, 0x82, 0x7d, 0xf2, 0x70, 0x32,
        0x73, 0xa2, 0x75, 0x33, 0x30, 0xf3,
    ];

    let mut found: Boolean = FALSE;
    let mut subject: *mut u8 = null_mut();
    let overlap_len: i32;
    let k_gap: u8 = 15;
    let num_signals: i32 = if consensus_only != 0 { NUM_SIGNALS_CONSENSUS } else { NUM_SIGNALS };

    /* HSPs must be sorted and must overlap only on the query */
    debug_assert!((*first).query.offset < (*second).query.offset);
    debug_assert!((*second).query.offset <= (*first).query.end);
    debug_assert!((*first).subject.offset < (*second).subject.offset);

    /* if there are edits within the overlap region, then try to maximize
    the chain score by assigning a part of the overlap region to the
    HSP that has fewer edits in the overlap */
    if (*(*(*first).map_info).edits).num_edits > 0
        && (*(*(*(*first).map_info).edits)
            .edits
            .offset(((*(*(*first).map_info).edits).num_edits - 1) as isize))
        .query_pos
            >= (*second).query.offset
        || (*(*(*second).map_info).edits).num_edits > 0
            && (*(*(*(*second).map_info).edits).edits.add(0)).query_pos <= (*first).query.end
    {
        /* find nummer of  edits in both HSPs within the overlap and assign
        overlap to the HSP that has fewer edits */
        let mut num_first: i32 = 0;
        let mut num_second: i32 = 0;

        /* find number of edits */
        i = (*(*(*first).map_info).edits).num_edits - 1;
        while i >= 0 {
            let edits: *mut JumperEdit = (*(*(*first).map_info).edits).edits;
            if (*edits.offset(i as isize)).query_pos < (*second).query.offset {
                break;
            }
            num_first += 1;
            i -= 1;
        }

        i = 0;
        while i < (*(*(*second).map_info).edits).num_edits {
            let edits: *mut JumperEdit = (*(*(*second).map_info).edits).edits;
            if (*edits.offset(i as isize)).query_pos >= (*first).query.end {
                break;
            }
            num_second += 1;
            i += 1;
        }

        if num_first > num_second {
            while (*(*(*first).map_info).edits).num_edits > 0
                && (*(*(*(*first).map_info).edits)
                    .edits
                    .offset(((*(*(*first).map_info).edits).num_edits - 1) as isize))
                .query_pos
                    >= (*second).query.offset
            {
                let edits: *mut JumperEdit = (*(*(*first).map_info).edits).edits;
                let mut edge: u8 = (*(*first).map_info).right_edge;
                let num_edits: i32 = (*(*(*first).map_info).edits).num_edits;
                let mut trim_by: i32;

                if (*edits.offset((num_edits - 1) as isize)).query_pos >= (*first).query.end - 1 {
                    if (*edits.offset((num_edits - 1) as isize)).subject_base != k_gap {
                        edge = (edge as i32 >> 2) as u8;
                        edge |= (((*edits.offset((num_edits - 1) as isize)).subject_base as i32) << 2) as u8;
                    }
                } else if (*edits.offset((num_edits - 1) as isize)).query_pos == query_len - 2
                    && (*edits.offset((num_edits - 1) as isize)).subject_base == k_gap
                {
                    edge = ((edge as i32) << 2 | *query.offset((query_len - 1) as isize) as i32) as u8;
                } else {
                    if (*edits.offset((num_edits - 1) as isize)).subject_base != k_gap
                        && (*edits.offset((num_edits - 1) as isize)).query_base != k_gap
                    {
                        edge = (((*edits.offset((num_edits - 1) as isize)).subject_base as i32) << 2
                            | *query
                                .offset(((*edits.offset((num_edits - 1) as isize)).query_pos + 1) as isize)
                                as i32) as u8;
                    } else if (*edits.offset((num_edits - 1) as isize)).subject_base == k_gap {
                        edge = ((*query
                            .offset(((*edits.offset((num_edits - 1) as isize)).query_pos + 1) as isize)
                            as i32)
                            << 2
                            | *query
                                .offset(((*edits.offset((num_edits - 1) as isize)).query_pos + 2) as isize)
                                as i32) as u8;
                    } else {
                        edge = (((*edits.offset((num_edits - 1) as isize)).subject_base as i32) << 2
                            | *query.offset((*edits.offset((num_edits - 1) as isize)).query_pos as isize)
                                as i32) as u8;
                    }
                }

                trim_by = (*first).query.end
                    - (*edits.offset(((*(*(*first).map_info).edits).num_edits - 1) as isize)).query_pos;
                /* if the edit is an insert in the genome, count genome bases
                when trimming the HSP */
                if (*edits.offset((num_edits - 1) as isize)).query_base == k_gap {
                    trim_by += 1;
                    /* FIXME: use proper scores here */
                    s_trim_hsp(first, trim_by, FALSE, FALSE, -4, -4, -4, query);
                } else {
                    s_trim_hsp(first, trim_by, TRUE, FALSE, -4, -4, -4, query);
                }
                (*(*first).map_info).right_edge = edge;
            }
        } else if num_second > num_first {
            while (*(*(*second).map_info).edits).num_edits > 0
                && (*(*(*(*second).map_info).edits).edits.add(0)).query_pos < (*first).query.end
            {
                let edits: *mut JumperEdit = (*(*(*second).map_info).edits).edits;
                let mut edge: u8 = (*(*second).map_info).left_edge;
                #[allow(unused_variables)] // as in the original
                let mut trim_by: i32;

                if (*edits.add(0)).query_pos == 0 {
                    if (*edits.add(0)).subject_base != k_gap {
                        edge = ((edge as i32) << 2) as u8;
                        edge |= (*edits.add(0)).subject_base;
                    }
                } else if (*edits.add(0)).query_pos == 1 && (*edits.add(0)).subject_base == k_gap {
                    edge = ((edge as i32) << 2 | *query.add(0) as i32) as u8;
                } else {
                    edge = ((*query.offset(((*edits.add(0)).query_pos - 1) as isize) as i32) << 2
                        | (*edits.add(0)).subject_base as i32) as u8;

                    if (*edits.add(0)).subject_base == k_gap {
                        edge = ((*query.offset(((*edits.add(0)).query_pos - 2) as isize) as i32) << 2
                            | *query.offset(((*edits.add(0)).query_pos - 1) as isize) as i32)
                            as u8;
                    }
                }

                trim_by = (*edits.add(0)).query_pos - (*second).query.offset + 1;
                /* if the edit is an insert in the genome, count genome bases
                when trimming the HSP */
                if (*edits.add(0)).query_base == k_gap {
                    trim_by += 1;
                    /* FIXME: use proper scores here */
                    s_trim_hsp(
                        second,
                        (*edits.add(0)).query_pos - (*second).query.offset + 1,
                        FALSE,
                        TRUE,
                        -4,
                        -4,
                        -4,
                        query,
                    );
                } else {
                    s_trim_hsp(
                        second,
                        (*edits.add(0)).query_pos - (*second).query.offset + 1,
                        TRUE,
                        TRUE,
                        -4,
                        -4,
                        -4,
                        query,
                    );
                }
                (*(*second).map_info).left_edge = edge;
            }
        } else {
            /* if the number of edits is the same we do not know how to
            divide the overlap */
            (*(*first).map_info).right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
            (*(*second).map_info).left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
            return 0;
        }
    }

    /* give up if there are gaps in the alignments or mismatches still left in
    the overlapping parts */
    if (*(*(*first).map_info).edits).num_edits > 0
        && (*(*(*(*first).map_info).edits)
            .edits
            .offset(((*(*(*first).map_info).edits).num_edits - 1) as isize))
        .query_pos
            >= (*second).query.offset
        || (*(*(*second).map_info).edits).num_edits > 0
            && (*(*(*(*second).map_info).edits).edits.add(0)).query_pos <= (*first).query.end
    {
        (*(*first).map_info).right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*(*second).map_info).left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        return 0;
    }

    /* recreate the subject sequence plus two bases on each side */
    overlap_len = (*first).query.end - (*second).query.offset;
    subject = calloc((overlap_len + 4) as usize, size_of::<u8>()).cast();
    if subject.is_null() {
        return -1;
    }

    /* FIXME: lef_edge and right_edge should be changed to subject_overhangs */
    *subject.add(0) = (((*(*second).map_info).left_edge & 0xf) as i32 >> 2) as u8;
    *subject.add(1) = (*(*second).map_info).left_edge & 3;
    memcpy(
        subject.add(2).cast(),
        query.offset((*second).query.offset as isize).cast(),
        overlap_len as usize * size_of::<u8>(),
    );

    *subject.offset((2 + overlap_len) as isize) = (((*(*first).map_info).right_edge & 0xf) as i32 >> 2) as u8;
    *subject.offset((2 + overlap_len + 1) as isize) = (*(*first).map_info).right_edge & 3;

    /* search for matching splice signals in the subject sequence */
    k = 0;
    while k < num_signals {
        i = 0;
        while i <= overlap_len && found == 0 {
            let seq: u8 = ((*subject.offset(i as isize) as i32) << 2
                | *subject.offset((i + 1) as isize) as i32
                | (*subject.offset((i + 2) as isize) as i32) << 6
                | (*subject.offset((i + 3) as isize) as i32) << 4) as u8;

            /* if splice signals are found, update HSPs */
            if seq == signals[k as usize] {
                let mut d: i32 = (*first).query.end - ((*second).query.offset + i);
                (*first).query.end -= d;
                (*first).subject.end -= d;
                *(*(*first).gap_info).num.offset(((*(*first).gap_info).size - 1) as isize) -= d;
                (*first).score -= d;
                (*first).num_ident -= d;
                (*(*first).map_info).right_edge = ((seq & 0xf0) as i32 >> 4) as u8;
                (*(*first).map_info).right_edge |= MAPPER_SPLICE_SIGNAL as u8;

                d = i;
                (*second).query.offset += d;
                (*second).subject.offset += d;
                *(*(*second).gap_info).num.add(0) -= d;
                (*second).score -= d;
                (*second).num_ident -= d;
                (*(*second).map_info).left_edge = seq & 0xf;
                (*(*second).map_info).left_edge |= MAPPER_SPLICE_SIGNAL as u8;

                debug_assert!(
                    (*(*first).gap_info).size > 1
                        || (*first).query.end - (*first).query.offset
                            == (*first).subject.end - (*first).subject.offset
                );

                debug_assert!(
                    (*(*second).gap_info).size > 1
                        || (*second).query.end - (*second).query.offset
                            == (*second).subject.end - (*second).subject.offset
                );

                found = TRUE;
                break;
            }
            i += 1;
        }
        k += 1;
    }

    if found == 0 {
        (*(*first).map_info).right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*(*second).map_info).left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
    }

    if !subject.is_null() {
        sfree!(subject);
    }

    debug_assert!((*first).query.offset < (*first).query.end);
    debug_assert!((*second).query.offset < (*second).query.end);

    0
}

pub unsafe extern "C-unwind" fn s_extend_alignment_cleanup(
    subject: *mut u8,
    gap_align: *mut BlastGapAlignStruct,
    edit_script: *mut GapEditScript,
    edits: *mut JumperEditsBlock,
) {
    if !subject.is_null() {
        free(subject.cast());
    }

    blast_gap_align_struct_free(gap_align);
    gap_edit_script_delete(edit_script);
    jumper_edits_block_free(edits);
}

/// Extend alignment on one side of an HSP up to a given point (a splice site)
pub unsafe extern "C-unwind" fn s_extend_alignment(
    hsp: *mut BlastHSP,
    query: *const u8,
    query_from: i32,
    query_to: i32,
    subject_from: i32,
    subject_to: i32,
    score_options: *const ScoringOptions,
    is_left: Boolean,
) -> i32 {
    let o_len: i32;
    let mut o_seq: *mut u8 = null_mut();
    let mut subject: *mut u8 = null_mut();
    let mut gap_align: *mut BlastGapAlignStruct = null_mut();
    let mut edit_script: *mut GapEditScript = null_mut();
    let mut edits: *mut JumperEditsBlock = null_mut();
    let mut i: i32;
    let mut k: i32;
    let mut s: i32;
    /* number of query bases to align */
    let query_gap: i32 = query_to - query_from + 1;
    /* number of subject bases to align */
    let subject_gap: i32 = subject_to - subject_from + 1;
    let mut num_identical: i32 = 0;
    let mut query_ext_len: i32 = 0;
    let mut subject_ext_len: i32 = 0;
    let mut ungapped_ext_len: i32 = 0;

    let mut jumper_table: *mut JUMP = null_mut();

    let mut jumper_mismatch: [JUMP; 1] = [JUMP { dcp: 1, dcq: 1, lng: 0, ok: 0 }];

    let mut jumper_insertion: [JUMP; 3] = [
        JUMP { dcp: 1, dcq: 1, lng: 2, ok: 0 },
        JUMP { dcp: 1, dcq: 0, lng: 1, ok: 0 },
        JUMP { dcp: 1, dcq: 1, lng: 0, ok: 0 },
    ];

    let mut jumper_deletion: [JUMP; 3] = [
        JUMP { dcp: 1, dcq: 1, lng: 2, ok: 0 },
        JUMP { dcp: 0, dcq: 1, lng: 1, ok: 0 },
        JUMP { dcp: 1, dcq: 1, lng: 0, ok: 0 },
    ];

    if hsp.is_null()
        || query.is_null()
        || (*hsp).map_info.is_null()
        || (*(*hsp).map_info).subject_overhangs.is_null()
    {
        return -1;
    }

    /* length of the subject overgang sequence saved in the HSP */
    o_len = if is_left != 0 {
        (*(*(*hsp).map_info).subject_overhangs).left_len
    } else {
        (*(*(*hsp).map_info).subject_overhangs).right_len
    };
    /* subject sequence */
    o_seq = if is_left != 0 {
        (*(*(*hsp).map_info).subject_overhangs).left
    } else {
        (*(*(*hsp).map_info).subject_overhangs).right
    };
    debug_assert!(!o_seq.is_null());

    /* compressed subject sequence (needed for computig jumper edits) */
    subject = calloc((o_len / 4 + 1) as usize, size_of::<u8>()).cast();
    if subject.is_null() {
        return -1;
    }

    /* compress subject sequence  */
    k = 6;
    s = 0;
    i = 0;
    while i < o_len {
        *subject.offset(s as isize) |= ((*o_seq.offset(i as isize) as i32) << k) as u8;
        if k == 0 {
            s += 1;
            k = 8;
        }
        i += 1;
        k -= 2;
    }

    /* gap_align is needed in jumper alignment API calls, we only allocate
    fields that will be needed in these calls */
    gap_align = calloc(1, size_of::<BlastGapAlignStruct>()).cast();
    if gap_align.is_null() {
        s_extend_alignment_cleanup(subject, null_mut(), edit_script, edits);
        return -1;
    }
    (*gap_align).jumper = jumper_gap_align_new(o_len * 2);
    if (*gap_align).jumper.is_null() {
        s_extend_alignment_cleanup(subject, gap_align, edit_script, edits);
        return -1;
    }

    /* select jumper table based on the number of expected indels; we allow
    only insertions or only deletions */
    match SIGN(query_gap - subject_gap) {
        0 => {
            jumper_table = jumper_mismatch.as_mut_ptr();
        }
        -1 => {
            jumper_table = jumper_deletion.as_mut_ptr();
        }
        1 => {
            jumper_table = jumper_insertion.as_mut_ptr();
        }
        _ => {
            debug_assert!(false);
            s_extend_alignment_cleanup(subject, gap_align, edit_script, edits);
            return -1;
        }
    }

    /* Compute alignment. We always do right extension as this is typically
    a short alignment. This is global alignment, hence the large max number
    of errors and no penalties for mismatches or gaps. The jumper table
    specifies costs for alignment errors. The penalty socres specify
    required number of macthes at the ends of the alignment. */
    jumper_extend_right_with_traceback(
        query.offset(query_from as isize),
        o_seq.offset(subject_from as isize),
        query_gap,
        subject_gap,
        1,
        0,
        0,
        0,
        20,
        20,
        &raw mut query_ext_len,
        &raw mut subject_ext_len,
        (*(*gap_align).jumper).right_prelim_block,
        &raw mut num_identical,
        FALSE,
        &raw mut ungapped_ext_len,
        jumper_table,
    );

    debug_assert!(query_ext_len <= query_gap);
    debug_assert!(subject_ext_len <= subject_gap);

    /* Because this is a global alignment a gap may exist after the last query
    or subject base which causes jumper extension to stop prematurely. If
    this is the case, add the missing indel */
    while query_ext_len < query_gap {
        jumper_prelim_edit_block_add(
            (*(*gap_align).jumper).right_prelim_block,
            JUMPER_INSERTION as JumperOpType,
        );

        query_ext_len += 1;
    }

    while subject_ext_len < subject_gap {
        jumper_prelim_edit_block_add(
            (*(*gap_align).jumper).right_prelim_block,
            JUMPER_DELETION as JumperOpType,
        );

        subject_ext_len += 1;
    }
    debug_assert!(query_ext_len == query_gap);
    debug_assert!(subject_ext_len == subject_gap);

    /* update gap info in the HSP */
    edit_script = jumper_prelim_edit_block_to_gap_edit_script(
        (*(*gap_align).jumper).left_prelim_block,
        (*(*gap_align).jumper).right_prelim_block,
    );
    if edit_script.is_null() {
        s_extend_alignment_cleanup(subject, gap_align, edit_script, edits);
        return -1;
    }

    if is_left != 0 {
        (*hsp).gap_info = gap_edit_script_combine(&raw mut edit_script, &raw mut (*hsp).gap_info);
    } else {
        (*hsp).gap_info = gap_edit_script_combine(&raw mut (*hsp).gap_info, &raw mut edit_script);
        debug_assert!(edit_script.is_null());
    }
    debug_assert!(!(*hsp).gap_info.is_null());
    if (*hsp).gap_info.is_null() {
        s_extend_alignment_cleanup(subject, gap_align, edit_script, edits);
        return -1;
    }

    /* update jumper edits */
    (*gap_align).query_start = query_from;
    (*gap_align).query_stop = query_from + query_ext_len;
    (*gap_align).subject_start = subject_from;
    (*gap_align).subject_stop = subject_from + subject_ext_len;
    edits = jumper_find_edits(query, subject, gap_align);
    debug_assert!(!edits.is_null());
    if edits.is_null() {
        s_extend_alignment_cleanup(subject, gap_align, null_mut(), edits);
        return -1;
    }

    if is_left != 0 {
        (*(*hsp).map_info).edits =
            jumper_edits_block_combine(&raw mut edits, &raw mut (*(*hsp).map_info).edits);
    } else {
        (*(*hsp).map_info).edits =
            jumper_edits_block_combine(&raw mut (*(*hsp).map_info).edits, &raw mut edits);
        debug_assert!(edits.is_null());
    }
    debug_assert!(!(*(*hsp).map_info).edits.is_null());
    if (*(*hsp).map_info).edits.is_null() {
        s_extend_alignment_cleanup(subject, gap_align, null_mut(), edits);
        return -1;
    }

    if is_left != 0 {
        (*hsp).query.offset -= query_ext_len;
        (*hsp).subject.offset -= subject_ext_len;
    } else {
        (*hsp).query.end += query_ext_len;
        (*hsp).subject.end += subject_ext_len;
    }

    /* compute new HSP score */
    (*hsp).score = s_compute_alignment_score(
        hsp,
        (*score_options).penalty,
        (*score_options).gap_open,
        (*score_options).gap_extend,
    );

    debug_assert!(!(*hsp).gap_info.is_null());
    debug_assert!(!(*(*hsp).map_info).edits.is_null());

    debug_assert!(!subject.is_null());

    if !subject.is_null() {
        free(subject.cast());
    }
    blast_gap_align_struct_free(gap_align);

    0
}

/// Find splcie junctions and extend HSP alignment if there are unaligned query
/// bases in the middle of a chain.
pub unsafe extern "C-unwind" fn s_find_splice_junctions_for_gap(
    first: *mut BlastHSP,
    second: *mut BlastHSP,
    query: *mut u8,
    _query_len: i32,
    score_options: *const ScoringOptions,
) -> i32 {
    let query_gap: i32;
    let first_len: i32;
    let second_len: i32;
    let mut found: Boolean = FALSE;
    let mut k: i32;
    let mut q: i32;
    let mut signal: u8 = 0;
    /* use only cannonical splice signals here */
    /* The procedure does not maximize score for unaligned bases of the query.
    It only finds splice signals and then the best alignment it can find
    for the unaligned bases. For limited number of unaligned query bases,
    we can be sure of the splice site vs a continuous alignment, because a
    continuous alignment would score better. But we do not compare
    alignment scores between different splice sites, so we do not know
    which splice site and signal is better; and many splice signals here
    would lead to finding wrong splice sites. */
    /* GTAG */
    /* CTAC */
    let signals: [u8; NUM_SIGNALS_CONSENSUS as usize] = [0xb2, 0x71];

    if first.is_null() || second.is_null() {
        return -1;
    }

    if (*(*first).map_info).subject_overhangs.is_null()
        || (*(*(*first).map_info).subject_overhangs).right.is_null()
        || (*(*second).map_info).subject_overhangs.is_null()
        || (*(*(*second).map_info).subject_overhangs).left.is_null()
    {
        return -1;
    }

    /* number of query bases that fall between the HSPs */
    query_gap = (*second).query.offset - (*first).query.end;

    /* we do not have enough subject sequence saved (-1 because we allow up to
    one indel) */
    if query_gap > (*(*(*first).map_info).subject_overhangs).right_len - 2
        || query_gap > (*(*(*second).map_info).subject_overhangs).left_len - 2
    {
        return 0;
    }

    first_len = (*(*(*first).map_info).subject_overhangs).right_len;
    second_len = (*(*(*second).map_info).subject_overhangs).left_len;

    /* assume that the begining of intron was found, search for the splice
    signal at the end of the first HSP */
    q = 0;
    while found == 0 && q < 4 {
        if (*first).query.end - q <= (*first).query.offset {
            break;
        }

        k = 0;
        while k < NUM_SIGNALS_CONSENSUS && found == 0 {
            let mut i: i32;
            let mut status: i32 = 0;
            let start: i32;
            let mut seq: u8;

            if q == 0 {
                seq = ((*(*(*(*first).map_info).subject_overhangs).right.add(0) as i32) << 6
                    | (*(*(*(*first).map_info).subject_overhangs).right.add(1) as i32) << 4)
                    as u8;
            } else if q == 1 {
                seq = ((*query.offset(((*first).query.end - 1) as isize) as i32) << 6
                    | (*(*(*(*first).map_info).subject_overhangs).right.add(0) as i32) << 4)
                    as u8;
            } else if q > 1 {
                seq = ((*query.offset(((*first).query.end - q) as isize) as i32) << 6
                    | (*query.offset(((*first).query.end - q + 1) as isize) as i32) << 4)
                    as u8;
            } else {
                return -1;
            }

            if seq != signals[k as usize] & 0xf0 {
                k += 1;
                continue;
            }

            /* location of the splice signa in subject overhang if there are no
            indels */
            start = (*(*(*second).map_info).subject_overhangs).left_len - 1 - query_gap - 2 - q;

            /* search for the splice signal at the end of intron;
            allow for up to 1 indel */
            i = MAX(start - 1, 0);
            while i <= MIN(start + 1, second_len - 2) {
                seq &= 0xf0;
                seq |= ((*(*(*(*second).map_info).subject_overhangs).left.offset(i as isize) as i32) << 2
                    | *(*(*(*second).map_info).subject_overhangs).left.offset((i + 1) as isize) as i32)
                    as u8;

                /* if the splice signal found extend the alignment */
                if seq == signals[k as usize] {
                    let subject_gap: i32 = second_len - (i + 2) + q;
                    if query_gap - subject_gap < -1 || query_gap - subject_gap > 1 {
                        i += 1;
                        continue;
                    }

                    found = TRUE;
                    if q > 0 {
                        s_trim_hsp(
                            first,
                            q,
                            TRUE,
                            FALSE,
                            (*score_options).penalty,
                            (*score_options).gap_open,
                            (*score_options).gap_extend,
                            query,
                        );
                    }

                    status = s_extend_alignment(
                        second,
                        query,
                        (*first).query.end,
                        (*second).query.offset - 1,
                        i + 2,
                        (*(*(*second).map_info).subject_overhangs).left_len - 1,
                        score_options,
                        TRUE,
                    );

                    debug_assert!(status == 0);
                    if status != 0 {
                        return status;
                    }

                    signal = seq;
                    break;
                }
                i += 1;
            }
            k += 1;
        }
        q += 1;
    }

    /* assume that end of the intron was found, search for the splice signal
    at the beginning of the intron */
    q = 0;
    while found == 0 && q < 4 {
        if (*second).query.offset + q >= (*second).query.end {
            break;
        }

        k = 0;
        while k < NUM_SIGNALS_CONSENSUS && found == 0 {
            let mut i: i32;
            let end: i32;
            let mut seq: u8;
            if q == 0 {
                seq = ((*(*(*(*second).map_info).subject_overhangs).left.offset((second_len - 2) as isize)
                    as i32)
                    << 2
                    | *(*(*(*second).map_info).subject_overhangs).left.offset((second_len - 1) as isize)
                        as i32) as u8;
            } else if q == 1 {
                seq = ((*(*(*(*second).map_info).subject_overhangs).left.offset((second_len - 1) as isize)
                    as i32)
                    << 2
                    | *query.offset((*second).query.offset as isize) as i32) as u8;
            } else if q > 1 {
                if (*(*(*second).map_info).edits).num_edits > 0
                    && (*(*(*(*second).map_info).edits).edits.add(0)).query_pos < q - 2
                {
                    break;
                }

                seq = ((*query.offset(((*second).query.offset + q - 2) as isize) as i32) << 2
                    | *query.offset(((*second).query.offset + q + 1 - 2) as isize) as i32)
                    as u8;
            } else {
                return -1;
            }

            if seq != signals[k as usize] & 0xf {
                k += 1;
                continue;
            }

            /* location of the splice signal in the subject overhang if there are
            no indels */
            end = query_gap + q;

            /* allow for up to 1 indel */
            i = MAX(end - 1, 0);
            while i <= MIN(end + 1, first_len - 2) {
                seq &= 0xf;
                seq |= ((*(*(*(*first).map_info).subject_overhangs).right.offset(i as isize) as i32) << 6
                    | (*(*(*(*first).map_info).subject_overhangs).right.offset((i + 1) as isize) as i32) << 4)
                    as u8;

                if seq == signals[k as usize] {
                    let mut status: i32 = 0;
                    let subject_gap: i32 = i - q;
                    if query_gap - subject_gap < -1 || query_gap - subject_gap > 1 {
                        i += 1;
                        continue;
                    }

                    found = TRUE;
                    if q > 0 {
                        s_trim_hsp(
                            second,
                            q,
                            TRUE,
                            TRUE,
                            (*score_options).penalty,
                            (*score_options).gap_open,
                            (*score_options).gap_extend,
                            query,
                        );
                    }

                    status = s_extend_alignment(
                        first,
                        query,
                        (*first).query.end,
                        (*second).query.offset - 1,
                        0,
                        i - 1,
                        score_options,
                        FALSE,
                    );
                    debug_assert!(status == 0);
                    if status != 0 {
                        return status;
                    }

                    signal = seq;
                    break;
                }
                i += 1;
            }
            k += 1;
        }
        q += 1;
    }

    if found != 0 {
        (*(*first).map_info).right_edge = ((signal & 0xf0) as i32 >> 4) as u8;
        (*(*first).map_info).right_edge |= MAPPER_SPLICE_SIGNAL as u8;
        (*(*second).map_info).left_edge = signal & 0xf;
        (*(*second).map_info).left_edge |= MAPPER_SPLICE_SIGNAL as u8;

        debug_assert!(
            (*(*first).gap_info).size > 1
                || (*first).query.end - (*first).query.offset
                    == (*first).subject.end - (*first).subject.offset
        );

        debug_assert!(
            (*(*second).gap_info).size > 1
                || (*second).query.end - (*second).query.offset
                    == (*second).subject.end - (*second).subject.offset
        );
    } else {
        (*(*first).map_info).right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*(*second).map_info).left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
    }

    0
}

pub const NUM_SINGLE_SIGNALS: i32 = 8;

/// Not used
/// static Int4 s_FindSpliceSignals(BlastHSP* hsp, Uint1* query, Int4 query_len)
/// {
/// SequenceOverhangs* overhangs = NULL;
/// /--* splice signals in the order of preference *--/
/// Uint1 signals[NUM_SINGLE_SIGNALS] = {2,  /--* AG *--/
/// 11, /--* GT *--/
/// 13, /--* TC *--/
/// 7,  /--* CT *--/
/// 1,  /--* AC *--/
/// 4,  /--* CA *--/
/// 8,  /--* GA *--/
/// 14  /--* TG *--/};
///
/// if (!hsp || !query) {
/// return -1;
/// }
///
/// overhangs = hsp->map_info->subject_overhangs;
/// ASSERT(overhangs);
///
/// if (!overhangs) {
/// return -1;
/// }
///
/// /--* FIXME: check for polyA and adapters *--/
///
/// /--* search for a splice signal on the left edge, unless the query is aligned
/// from the beginning *--/
/// if (hsp->query.offset == 0) {
/// hsp->map_info->left_edge = MAPPER_EXON;
/// }
/// else {
/// int k, i;
/// Boolean found = FALSE;
///
/// if (overhangs->left_len >= 2) {
/// Uint1 signal = (overhangs->left[overhangs->left_len - 2] << 2) |
/// overhangs->left[overhangs->left_len - 1];
///
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->left_edge = signal;
/// hsp->map_info->left_edge |= MAPPER_SPLICE_SIGNAL;
///
/// found = TRUE;
/// break;
/// }
/// }
/// }
///
/// if (!found && overhangs->left_len >= 1) {
/// Uint1 signal = (overhangs->left[overhangs->left_len - 1] << 2) |
/// query[hsp->query.offset];
///
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->left_edge = signal;
/// hsp->map_info->left_edge |= MAPPER_SPLICE_SIGNAL;
///
/// /--* trim alignment *--/
/// s_TrimHSP(hsp, 1, TRUE, TRUE, -8, 0, -8);
///
/// /--* update score at some point *--/
/// found = TRUE;
/// break;
/// }
/// }
/// }
///
/// for (i = hsp->query.offset;!found && i < 4;i++) {
/// Uint1 signal = (query[i] << 2) | query[i + 1];
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->left_edge = signal;
/// hsp->map_info->left_edge |= MAPPER_SPLICE_SIGNAL;
///
/// /--* trim alignment *--/
/// s_TrimHSP(hsp, i + 2, TRUE, TRUE, -8, 0, -8);
///
/// found = TRUE;
/// break;
/// }
/// }
/// }
/// }
///
/// /--* search for the splice signal on the right edge, unless the query is
/// aligned to the end *--/
/// if (hsp->query.end == query_len) {
/// hsp->map_info->right_edge = MAPPER_EXON;
/// }
/// else {
/// int k, i;
/// Boolean found = FALSE;
///
/// if (overhangs->right_len >= 2) {
/// Uint1 signal = (overhangs->right[0] << 2) | overhangs->right[1];
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->right_edge = signal;
/// hsp->map_info->right_edge |= MAPPER_SPLICE_SIGNAL;
///
/// found = TRUE;
/// break;
/// }
/// }
///
/// }
///
/// if (!found && overhangs->right_len >= 1) {
/// Uint1 signal = (query[hsp->query.end - 1] << 2) |
/// overhangs->right[0];
///
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->right_edge = signal;
/// hsp->map_info->right_edge |= MAPPER_SPLICE_SIGNAL;
///
/// /--* update HSP *--/
/// s_TrimHSP(hsp, 1, TRUE, FALSE, -8, 0, -8);
///
/// /--* update score at some point *--/
/// found = TRUE;
/// break;
/// }
/// }
///
/// }
///
/// for (i = hsp->query.end - 2;!found && i > hsp->query.end - 2 - 4;i--) {
/// Uint1 signal = (query[i] << 2) | query[i + 1];
/// for (k = 0;k < NUM_SINGLE_SIGNALS;k++) {
/// if (signal == signals[k]) {
/// hsp->map_info->right_edge = signal;
/// hsp->map_info->right_edge |= MAPPER_SPLICE_SIGNAL;
///
/// /--* update HSP *--/
/// s_TrimHSP(hsp, hsp->query.end - i, TRUE, FALSE, -8, 0, -8);
///
/// found = TRUE;
/// break;
/// }
/// }
/// }
/// }
///
/// return 0;
/// }
pub unsafe extern "C-unwind" fn s_trim_overlap(
    first: *mut BlastHSP,
    second: *mut BlastHSP,
    query: *const u8,
) -> i32 {
    if (*second).query.offset - (*first).query.end < 0 {
        let overlap: i32 = (*first).query.end - (*second).query.offset;
        debug_assert!(overlap >= 0);

        if (*second).query.end - (*second).query.offset > overlap {
            s_trim_hsp(second, overlap, TRUE, TRUE, -4, -4, -4, query);
        } else {
            s_trim_hsp(first, overlap, TRUE, FALSE, -4, -4, -4, query);
        }

        debug_assert!((*first).query.end == (*second).query.offset);
    }

    if (*second).subject.offset - (*first).subject.end < 0 {
        let overlap: i32 = (*first).subject.end - (*second).subject.offset;
        debug_assert!(overlap >= 0);

        if (*second).subject.end - (*second).subject.offset > overlap {
            s_trim_hsp(second, overlap, FALSE, TRUE, -4, -4, -4, query);
        } else {
            s_trim_hsp(first, overlap, FALSE, FALSE, -4, -4, -4, query);
        }

        debug_assert!((*first).subject.end == (*second).subject.offset);
    }

    debug_assert!((*first).query.end <= (*second).query.offset);
    debug_assert!((*first).subject.end <= (*second).subject.offset);

    0
}

/// Relpace an intron with a gap
pub unsafe extern "C-unwind" fn s_intron_to_gap(
    mut h: *mut HSPContainer,
    next: *mut HSPContainer,
    query: *const u8,
    scoring_opts: *const ScoringOptions,
) -> i32 {
    let mut new_hsp: *mut BlastHSP = null_mut();
    let mut following: *mut HSPContainer = null_mut();

    debug_assert!(!h.is_null());
    debug_assert!(!next.is_null());
    debug_assert!(!query.is_null());
    debug_assert!(!scoring_opts.is_null());

    following = (*(*h).next).next;
    (*(*h).next).next = null_mut();

    s_trim_overlap((*h).hsp, (*next).hsp, query);

    /* merge HSPs */
    new_hsp = s_merge_hs_ps((*h).hsp, (*(*h).next).hsp, query, scoring_opts);

    if !new_hsp.is_null() {
        /* replace the two processed HSPs with the combined one */
        blast_hsp_free((*h).hsp);
        hsp_container_free((*h).next);
        (*h).hsp = new_hsp;
        (*h).next = following;
    } else {
        /* something went wrong with merging, use the initial HSPs */
        /* remove splice signal */
        (*(*(*h).hsp).map_info).right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*(*(*next).hsp).map_info).left_edge &= !MAPPER_SPLICE_SIGNAL as u8;

        (*(*h).next).next = following;
        h = (*h).next;

        debug_assert!(
            (*h).next.is_null()
                || (*(*h).hsp).query.end <= (*(*(*h).next).hsp).query.offset
                    && (*(*h).hsp).subject.end <= (*(*(*h).next).hsp).subject.offset
        );
    }

    0
}

/// Search for splice signals between two HSPs in a chain. The HSPs in the
/// chain must be sorted by query position in asceding order.
pub unsafe extern "C-unwind" fn s_find_splice_junctions(
    chains: *mut HSPChain,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    scoring_opts: *const ScoringOptions,
) -> i32 {
    let mut ch: *mut HSPChain = null_mut();

    if chains.is_null() || query_blk.is_null() || query_info.is_null() || scoring_opts.is_null() {
        return -1;
    }

    /* iterate over HSPs in the chain */
    ch = chains;
    while !ch.is_null() {
        let mut h: *mut HSPContainer = (*ch).hsps;
        let mut query: *mut u8 = null_mut();
        let context: i32;
        let query_len: i32;
        debug_assert!(!h.is_null());

        context = (*(*h).hsp).context;
        query = (*query_blk)
            .sequence
            .offset((*(*query_info).contexts.offset(context as isize)).query_offset as isize);
        query_len = (*(*query_info).contexts.offset(context as isize)).query_length;

        while !(*h).next.is_null() {
            let next: *mut HSPContainer = (*h).next;
            debug_assert!(!next.is_null());

            /* if not a spliced alignment, try merging HSPs into one */
            /* Introns are typically at least 30 bases long, and there can be
            a few unalined query bases. */
            if (*(*next).hsp).subject.offset
                - (*(*h).hsp).subject.end
                - ((*(*next).hsp).query.offset - (*(*h).hsp).query.end)
                < 30
                && (*(*next).hsp).subject.offset - (*(*h).hsp).subject.end
                    < (*(*(*(*h).hsp).map_info).subject_overhangs).right_len
            {
                /* this condition is needed to align unaligned query bases */

                /* save pointer to hsps after next */
                let following: *mut HSPContainer = (*(*h).next).next;
                let mut new_hsp: *mut BlastHSP = null_mut();

                /* duplicate HSPContainer with the two HSPs */
                (*(*h).next).next = null_mut();

                s_trim_overlap((*h).hsp, (*next).hsp, query);

                /* extend the first HSP to cover the gap between HSPs */
                if (*(*next).hsp).query.offset - (*(*h).hsp).query.end > 1 {
                    let first: *mut BlastHSP = (*h).hsp;
                    let second: *mut BlastHSP = (*(*h).next).hsp;

                    s_extend_alignment(
                        first,
                        query,
                        (*first).query.end,
                        (*second).query.offset - 1,
                        0,
                        (*second).subject.offset - 1 - (*first).subject.end,
                        scoring_opts,
                        FALSE,
                    );
                }

                /* merge HSPs */
                new_hsp = s_merge_hs_ps((*h).hsp, (*(*h).next).hsp, query, scoring_opts);

                if !new_hsp.is_null() {
                    /* replace the two processed HSPs with the combined one */
                    blast_hsp_free((*h).hsp);
                    hsp_container_free((*h).next);
                    (*h).hsp = new_hsp;
                    (*h).next = following;
                } else {
                    /* something went wrong with merging, use the initial
                    HSPs */
                    (*(*h).next).next = following;
                    h = (*h).next;

                    debug_assert!(
                        (*h).next.is_null()
                            || (*(*h).hsp).query.end <= (*(*(*h).next).hsp).query.offset
                                && (*(*h).hsp).subject.end <= (*(*(*h).next).hsp).subject.offset
                    );
                }
            } else {
                /* process overlap if found */
                if (*(*next).hsp).query.offset <= (*(*h).hsp).query.end
                    && (*(*next).hsp).query.offset > (*(*h).hsp).query.offset
                {
                    let mut consensus_only: Boolean = TRUE;
                    if (*(*h).hsp).score > 50 && (*(*next).hsp).score > 50 {
                        consensus_only = FALSE;
                    }

                    s_find_splice_junctions_for_overlaps(
                        (*h).hsp,
                        (*next).hsp,
                        query,
                        query_len,
                        consensus_only,
                    );

                    if (*(*(*h).hsp).map_info).right_edge as i32 & MAPPER_SPLICE_SIGNAL == 0 {
                        s_trim_overlap((*h).hsp, (*next).hsp, query);
                    }

                    /* if the intron is shorter than 30 bases, replace it with
                    deletion and merge HSPs */
                    if (*(*(*h).hsp).map_info).right_edge as i32 & MAPPER_SPLICE_SIGNAL != 0
                        && (*(*next).hsp).subject.offset - (*(*h).hsp).subject.end < 30
                    {
                        s_intron_to_gap(h, next, query, scoring_opts);
                    } else {
                        h = (*h).next;
                    }
                } else if (*(*next).hsp).query.offset - (*(*h).hsp).query.end > 0
                    && (*(*next).hsp).query.offset - (*(*h).hsp).query.end
                        < (*(*(*(*h).hsp).map_info).subject_overhangs).right_len
                {
                    s_find_splice_junctions_for_gap((*h).hsp, (*next).hsp, query, query_len, scoring_opts);

                    if (*(*(*h).hsp).map_info).right_edge as i32 & MAPPER_SPLICE_SIGNAL == 0 {
                        s_trim_overlap((*h).hsp, (*next).hsp, query);
                    }

                    /* if the intron is shorter than 30 bases, replace it with
                    deletion and merge HSPs */
                    if (*(*(*h).hsp).map_info).right_edge as i32 & MAPPER_SPLICE_SIGNAL != 0
                        && (*(*next).hsp).subject.offset - (*(*h).hsp).subject.end < 30
                    {
                        s_intron_to_gap(h, next, query, scoring_opts);
                    } else {
                        h = (*h).next;
                    }
                } else {
                    s_trim_overlap((*h).hsp, (*next).hsp, query);

                    h = (*h).next;
                }
            }
        }

        /* recalculated chain score */
        (*ch).score = s_compute_chain_score(ch, scoring_opts, query_len, TRUE);
        ch = (*ch).next;
    }

    s_test_chains(chains);

    0
}

/// Find the best scoring chain of HSPs for aligning a single RNA-Seq read to
/// a genome on a single strand, returns all top scoring chains
pub unsafe extern "C-unwind" fn s_find_best_path(
    nodes: *mut HSPNode,
    num: i32,
    path: *mut HSPPath,
    oid: i32,
    is_spliced: Boolean,
    longest_intron: i32,
    cutoff_score: i32,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    scoring_opts: *const ScoringOptions,
) -> *mut HSPChain {
    let mut i: i32;
    let mut k: i32;
    let mut best_score: i32 = 0;
    let k_max_intron_length: i32 = longest_intron;
    /* FIXME: use mismatch and/or gap extend penalty here */
    let mut retval: *mut HSPChain = null_mut();

    if path.is_null() || nodes.is_null() || num == 0 {
        return null_mut();
    }
    (*path).num_paths = 0;
    (*path).score = 0;

    i = num - 1;
    while i >= 0 {
        let hsp: *mut BlastHSP = *(*nodes.offset(i as isize)).hsp;
        let self_score: i32 = (*nodes.offset(i as isize)).best_score;
        /* FIXME: the is_spliced condition is a hack */
        k = i + 1;
        while k < num && is_spliced != 0 {
            let newhsp: *mut BlastHSP = *(*nodes.offset(k as isize)).hsp;
            let overlap_cost: i32 = s_get_overlap_cost(newhsp, *(*nodes.offset(i as isize)).hsp, 4);
            let mut new_score: i32 = (*nodes.offset(k as isize)).best_score + self_score - overlap_cost;

            /* FIXME: some of the conditions double others */
            let hsp_len: i32 = (*hsp).query.end - (*hsp).query.offset;
            let newhsp_len: i32 = (*newhsp).query.end - (*newhsp).query.offset;
            let overlap_len: i32 = MAX(
                MIN((*hsp).query.end, (*newhsp).query.end) - MAX((*hsp).query.offset, (*newhsp).query.offset),
                0,
            );

            let subj_overlap_len: i32 = MAX(
                MIN((*hsp).subject.end, (*newhsp).subject.end)
                    - MAX((*hsp).subject.offset, (*newhsp).subject.offset),
                0,
            );

            /* add next HSP to the chain only if hsp, newhsp aligns to the
            subject behind hsp, and score improves */
            if (*newhsp).query.offset > (*hsp).query.offset
                && (*newhsp).query.end > (*hsp).query.end
                && (*newhsp).subject.offset > (*hsp).subject.offset
                && (*newhsp).subject.end > (*hsp).subject.end
                && (*newhsp).subject.offset - (*hsp).subject.end < k_max_intron_length
                && (overlap_len as f64 / hsp_len as f64) < 0.75
                && (overlap_len as f64 / newhsp_len as f64) < 0.75
                && (subj_overlap_len as f64 / hsp_len as f64) < 0.75
                && (subj_overlap_len as f64 / newhsp_len as f64) < 0.75
            {
                /* FIXME: this condition may not be necessary */
                if (*newhsp).subject.offset - (*hsp).subject.end > 1 {
                    /* The function that finds splice signals modifies
                    HSPs, so we need to clone HSPs here. */
                    let mut hsp_copy: *mut BlastHSP = blast_hsp_clone(hsp);
                    let mut newhsp_copy: *mut BlastHSP = blast_hsp_clone(newhsp);

                    let mut chain: *mut HSPChain = hsp_chain_new((*hsp).context);
                    (*chain).hsps = hsp_container_new(&raw mut hsp_copy);
                    (*(*chain).hsps).next = hsp_container_new(&raw mut newhsp_copy);

                    s_find_splice_junctions(chain, query_blk, query_info, scoring_opts);

                    /* update score: add the difference between sum of
                    two HSP scores minus overalp and the new score
                    for the merged HSP */
                    new_score += (*chain).score + overlap_cost - ((*newhsp).score + self_score);

                    chain = hsp_chain_free(chain);
                } else if (*newhsp).query.offset - (*hsp).query.end == 1 {
                    /* FIXME: this is a temporary hack, we need to increase
                    the score of combining two HSP into one with a
                    mismatch so that it is scored the same as the one with
                    splice signal */
                    new_score += 1;
                } else {
                    new_score = 0;
                }

                if new_score > (*nodes.offset(i as isize)).best_score {
                    (*nodes.offset(i as isize)).best_score = new_score;
                    (*nodes.offset(i as isize)).path_next = nodes.offset(k as isize);
                }
            }
            k += 1;
        }

        /* we want to return all top scoring hits, so we save all paths with
        top score */
        if (*nodes.offset(i as isize)).best_score == best_score {
            if (*path).num_paths < MAX_NUM_HSP_PATHS {
                *(*path).start.offset(post_inc!((*path).num_paths) as isize) = nodes.offset(i as isize);
            }
        } else if (*nodes.offset(i as isize)).best_score > best_score {
            best_score = (*nodes.offset(i as isize)).best_score;
            *(*path).start.add(0) = nodes.offset(i as isize);
            (*path).num_paths = 1;
        }
        i -= 1;
    }
    debug_assert!((*path).num_paths != 0);
    (*path).score = (**(*path).start.add(0)).best_score;

    /* Find if any paths share an HSP and remove the one with the larger index.
    Doing this at the end ensures that we find optimal path in terms of
    score and/or HSP positions. */
    i = 0;
    while i < (*path).num_paths - 1 {
        if (*(*path).start.offset(i as isize)).is_null() {
            i += 1;
            continue;
        }
        k = i + 1;
        while k < (*path).num_paths {
            let mut node_i: *mut HSPNode = *(*path).start.offset(i as isize);
            if (*(*path).start.offset(k as isize)).is_null() {
                k += 1;
                continue;
            }

            while !node_i.is_null() {
                let mut node_k: *mut HSPNode = *(*path).start.offset(k as isize);
                while !node_k.is_null() {
                    if *(*node_i).hsp.add(0) == *(*node_k).hsp.add(0) {
                        *(*path).start.offset(k as isize) = null_mut();
                        break;
                    }
                    node_k = (*node_k).path_next;
                }
                node_i = (*node_i).path_next;
            }
            k += 1;
        }
        i += 1;
    }

    debug_assert!((*path).num_paths > 0);
    debug_assert!(!(*(*path).start.add(0)).is_null());

    /* conver from HSPPath to HSPChain structure */
    if (*path).num_paths > 0 {
        let mut ch: *mut HSPChain = null_mut();
        let mut hc: *mut HSPContainer = null_mut();
        let mut node: *mut HSPNode = *(*path).start.add(0);

        retval = hsp_chain_new((**(*node).hsp).context);
        if retval.is_null() {
            return null_mut();
        }
        (*retval).oid = oid;
        (*retval).score = (*path).score;
        hc = hsp_container_new((*node).hsp);
        (*retval).hsps = hc;
        node = (*node).path_next;
        while !node.is_null() {
            (*hc).next = hsp_container_new((*node).hsp);
            if (*hc).next.is_null() {
                hsp_chain_free(retval);
                return null_mut();
            }
            hc = (*hc).next;
            node = (*node).path_next;
        }
        debug_assert!(!(*retval).hsps.is_null());

        ch = retval;
        i = 1;
        while i < (*path).num_paths {
            node = *(*path).start.offset(i as isize);
            if node.is_null() {
                i += 1;
                continue;
            }

            if (*path).score < cutoff_score {
                i += 1;
                continue;
            }

            (*ch).next = hsp_chain_new((**(*node).hsp).context);
            debug_assert!(!(*ch).next.is_null());
            if (*ch).next.is_null() {
                hsp_chain_free(retval);
                return null_mut();
            }
            (*(*ch).next).oid = oid;
            (*(*ch).next).score = (*path).score;
            hc = hsp_container_new((*node).hsp);
            (*(*ch).next).hsps = hc;
            node = (*node).path_next;
            while !node.is_null() {
                (*hc).next = hsp_container_new((*node).hsp);
                debug_assert!(!(*hc).next.is_null());
                if (*hc).next.is_null() {
                    hsp_chain_free(retval);
                    return null_mut();
                }
                hc = (*hc).next;
                node = (*node).path_next;
            }
            ch = (*ch).next;
            debug_assert!(!(*ch).hsps.is_null());
            i += 1;
        }
    }

    debug_assert!((*path).num_paths == 0 || s_test_chains(retval) != 0);

    retval
}

/// Compare HSPs by context (accending), and score (descending).
pub unsafe extern "C" fn s_compare_hs_ps_by_context_score(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut BlastHSP;
    let hp2: *mut *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = *hp1;
    h2 = *hp2;

    if h1.is_null() && h2.is_null() {
        return 0;
    } else if h1.is_null() {
        return -1;
    } else if h2.is_null() {
        return 1;
    }

    if (*h1).context < (*h2).context {
        return -1;
    }
    if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).score < (*h2).score {
        return 1;
    }
    if (*h1).score > (*h2).score {
        return -1;
    }

    0
}

pub unsafe extern "C" fn s_compare_hs_ps_by_context_subject_offset(
    v1: *const c_void,
    v2: *const c_void,
) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut BlastHSP;
    let hp2: *mut *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = *hp1;
    h2 = *hp2;

    if h1.is_null() && h2.is_null() {
        return 0;
    } else if h1.is_null() {
        return 1;
    } else if h2.is_null() {
        return -1;
    }

    /* If these are from different contexts, don't compare offsets */
    if (*h1).context < (*h2).context {
        return -1;
    }
    if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).subject.offset < (*h2).subject.offset {
        return -1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return -1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return 1;
    }

    /* tie breakers: sort by decreasing score, then
    by increasing size of query range, then by
    increasing subject range. */
    if (*h1).score < (*h2).score {
        return 1;
    }
    if (*h1).score > (*h2).score {
        return -1;
    }

    if (*h1).query.end < (*h2).query.end {
        return 1;
    }
    if (*h1).query.end > (*h2).query.end {
        return -1;
    }

    if (*h1).subject.end < (*h2).subject.end {
        return 1;
    }
    if (*h1).subject.end > (*h2).subject.end {
        return -1;
    }

    0
}

/// Pair data, used for selecting optimal pairs of aligned chains
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Pairinfo {
    pub first: *mut HSPChain,
    pub second: *mut HSPChain,
    pub distance: i32,
    pub conf: i32,
    pub score: i32,
    /// when a chain overextends past beginning of the pair
    pub trim_first: i32,
    /// it needs to be trimmed
    pub trim_second: i32,
    pub valid_pair: Boolean,
}

pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_spliced_run_clean_up(
    path: *mut HSPPath,
    mut nodes: *mut HSPNode,
    mut pair_data: *mut Pairinfo,
) {
    hsp_path_free(path);

    if !nodes.is_null() {
        sfree!(nodes);
    }

    if !pair_data.is_null() {
        sfree!(pair_data);
    }
}

/// Compare two HSP chain pairs aligned for the same query and subject
/// by score and distance
pub unsafe extern "C" fn s_compare_pairs(v1: *const c_void, v2: *const c_void) -> i32 {
    let a: *mut Pairinfo = v1.cast_mut().cast();
    let b: *mut Pairinfo = v2.cast_mut().cast();

    if (*a).score > (*b).score {
        return -1;
    }
    if (*a).score < (*b).score {
        return 1;
    }

    if (*a).conf < (*b).conf {
        return -1;
    }
    if (*a).conf > (*b).conf {
        return 1;
    }

    if (*a).distance < (*b).distance {
        return -1;
    }
    if (*a).distance > (*b).distance {
        return 1;
    }

    0
}

/// Trim beginning of a chain alignment up to the given subject position
pub unsafe extern "C-unwind" fn s_trim_chain_start_to_subj_pos(
    chain: *mut HSPChain,
    subj_pos: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut h: *mut HSPContainer = null_mut();
    let mut hsp: *mut BlastHSP = null_mut();
    let mut next_hsp: *mut BlastHSP = null_mut();
    let num_left: i32;
    let old_score: i32;
    let mut query: *mut u8 = null_mut();

    debug_assert!(!chain.is_null());
    debug_assert!(subj_pos >= 0);
    if chain.is_null() || subj_pos < 0 {
        return 0;
    }

    query = (*query_blk)
        .sequence
        .offset((*(*query_info).contexts.offset((*chain).context as isize)).query_offset as isize);

    /* first remove HSPs that are fully below the subject position */
    h = (*chain).hsps;
    while !h.is_null() && (*(*h).hsp).subject.end < subj_pos {
        let tmp: *mut HSPContainer = h;
        debug_assert!(!tmp.is_null());
        h = (*h).next;
        (*tmp).next = null_mut();
        (*chain).score -= (*(*tmp).hsp).score;
        hsp_container_free(tmp);
    }
    debug_assert!(!h.is_null());
    (*chain).hsps = h;
    if h.is_null() {
        return -1;
    }

    /* if all remaning HSPs are above the subject position, then exit */
    if (*(*h).hsp).subject.offset >= subj_pos {
        return 0;
    }

    /* otherwise move HSP start positions */
    hsp = (*h).hsp;
    num_left = subj_pos - (*hsp).subject.offset;
    debug_assert!(num_left > 0 && num_left <= (*hsp).subject.end - (*hsp).subject.offset);

    old_score = (*hsp).score;
    s_trim_hsp(hsp, num_left, FALSE, TRUE, mismatch_score, gap_open_score, gap_extend_score, query);

    /* update chain score */
    (*chain).score -= old_score - (*hsp).score;

    /* remove splice signals and exon flags */
    (*(*hsp).map_info).left_edge &= (0xff ^ MAPPER_SPLICE_SIGNAL) as u8;
    (*(*hsp).map_info).left_edge &= (0xff ^ MAPPER_EXON) as u8;

    /* check whether the HSP is contained within the next one and remove it
    if it is */
    next_hsp = null_mut();
    if !(*(*chain).hsps).next.is_null() {
        next_hsp = (*(*(*chain).hsps).next).hsp;
    }
    if !next_hsp.is_null() && (*hsp).query.offset >= (*next_hsp).query.offset {
        (*chain).hsps = (*h).next;
        (*h).next = null_mut();
        hsp_container_free(h);
    }

    0
}

/// Trim chain alignment end up the the given subject position
pub unsafe extern "C-unwind" fn s_trim_chain_end_to_subj_pos(
    chain: *mut HSPChain,
    subj_pos: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut h: *mut HSPContainer = null_mut();
    let mut hsp: *mut BlastHSP = null_mut();
    let num_left: i32;
    let old_score: i32;
    let mut query: *mut u8 = null_mut();

    debug_assert!(!chain.is_null());
    debug_assert!(subj_pos >= 0);
    if chain.is_null() || subj_pos <= 0 || query_blk.is_null() || query_info.is_null() {
        return -1;
    }

    query = (*query_blk)
        .sequence
        .offset((*(*query_info).contexts.offset((*chain).context as isize)).query_offset as isize);

    /* first remove HSPs that are full above the subject position */
    h = (*chain).hsps;
    while !(*h).next.is_null() && (*(*(*h).next).hsp).subject.end < subj_pos {
        h = (*h).next;
    }

    if !(*h).next.is_null() {
        let mut hc: *mut HSPContainer = null_mut();
        if (*(*(*h).next).hsp).subject.offset < subj_pos {
            h = (*h).next;
        }

        /* update chain score */
        hc = (*h).next;
        while !hc.is_null() {
            (*chain).score -= (*(*hc).hsp).score;
            hc = (*hc).next;
        }

        hsp_container_free((*h).next);
        (*h).next = null_mut();
    }

    /* if all remaning HSPs are below the subject position, exit */
    if (*(*h).hsp).subject.end <= subj_pos {
        return 0;
    }

    /* otheriwse move HSP end positions */
    hsp = (*h).hsp;
    num_left = (*hsp).subject.end - subj_pos;
    debug_assert!(num_left > 0 && num_left <= (*hsp).subject.end - (*hsp).subject.offset);

    old_score = (*hsp).score;
    s_trim_hsp(hsp, num_left, FALSE, FALSE, mismatch_score, gap_open_score, gap_extend_score, query);

    /* update chain score */
    (*chain).score -= old_score - (*hsp).score;

    /* remove splice signals and exon flags */
    (*(*hsp).map_info).right_edge &= (0xff ^ MAPPER_SPLICE_SIGNAL) as u8;
    (*(*hsp).map_info).right_edge &= (0xff ^ MAPPER_EXON) as u8;

    /* check whether the HSP is contained within the next one and remove it
    if it is */
    if (*chain).hsps != h {
        let mut hc: *mut HSPContainer = (*chain).hsps;
        while !hc.is_null() && (*hc).next != h {
            hc = (*hc).next;
        }
        debug_assert!(!hc.is_null() && (*hc).next == h);
        if (*(*hc).hsp).query.end >= (*(*h).hsp).query.end {
            (*chain).score -= (*(*h).hsp).score;
            hsp_container_free(h);
            (*hc).next = null_mut();
        }
    }

    0
}

/// Find optimal pairs
pub unsafe extern "C-unwind" fn s_find_best_pairs(
    first_list: *mut *mut HSPChain,
    second_list: *mut *mut HSPChain,
    min_score: i32,
    pair_info_ptr: *mut *mut Pairinfo,
    max_num_pairs: *mut i32,
    is_spliced: Boolean,
    scoring_options: *const ScoringOptions,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> Boolean {
    let mut first: *mut HSPChain;
    let mut second: *mut HSPChain;
    let mut pair_info: *mut Pairinfo = *pair_info_ptr;
    let conv_bonus: i32 = 0;
    let mut num_pairs: i32 = 0;
    let mut found: Boolean = FALSE;
    let k_max_insert_size: i32 = if is_spliced != 0 {
        MAGICBLAST_MAX_INSERT_SIZE_SPLICED
    } else {
        MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED
    };

    /* iterate over all pairs of HSP chains for the first and second read of
    the pair and collect pair information */
    first = *first_list;
    while !first.is_null() {
        second = *second_list;
        while !second.is_null() {
            let first_frame: i16 = (*(*(*first).hsps).hsp).query.frame;
            let second_frame: i16 = (*(*(*second).hsps).hsp).query.frame;

            /* reallocate pair info array if necessary */
            if num_pairs >= *max_num_pairs {
                *max_num_pairs *= 2;
                let new_pair_info: *mut Pairinfo =
                    realloc(pair_info.cast(), *max_num_pairs as usize * size_of::<Pairinfo>()).cast();
                if new_pair_info.is_null() {
                    return -1i32 as Boolean;
                }
                pair_info = new_pair_info;
                *pair_info_ptr = new_pair_info;
            }

            /* collect pair information */
            (*pair_info.offset(num_pairs as isize)).first = first;
            (*pair_info.offset(num_pairs as isize)).second = second;
            (*pair_info.offset(num_pairs as isize)).score = (*first).score + (*second).score;
            (*pair_info.offset(num_pairs as isize)).trim_first = 0;
            (*pair_info.offset(num_pairs as isize)).trim_second = 0;
            (*pair_info.offset(num_pairs as isize)).valid_pair = 0;
            (*pair_info.offset(num_pairs as isize)).distance = 0;

            /* if the chains align on the opposite strands */
            debug_assert!(first_frame != 0 && second_frame != 0);
            if SIGN(first_frame as i32) != SIGN(second_frame as i32) {
                let mut plus: *mut HSPChain = null_mut();
                let mut minus: *mut HSPChain = null_mut();
                let plus_start: i32;
                let minus_start: i32;
                let mut hsp: *mut HSPContainer = null_mut();
                let mut distance: i32 = 0;

                /* find which query aligns to plus and which to minus strand
                on the subject */
                if first_frame > 0 {
                    plus = first;
                } else {
                    minus = first;
                }
                if second_frame > 0 {
                    plus = second;
                } else {
                    minus = second;
                }
                debug_assert!(!plus.is_null() && !minus.is_null());

                /* find start positions on the subject, for the minus strand we
                are interested subject start position on the minus strand,
                but the HSP has subject on plus and query on the minus
                strand, so we need to flip the query */
                plus_start = (*(*(*plus).hsps).hsp).subject.offset;
                hsp = (*minus).hsps;
                while !(*hsp).next.is_null() {
                    hsp = (*hsp).next;
                }
                debug_assert!(!hsp.is_null());
                minus_start = (*(*hsp).hsp).subject.end;

                /* this is also fragment length */
                distance = minus_start - plus_start;
                (*pair_info.offset(num_pairs as isize)).distance = distance;

                /* distance > 0 indicates a convergent pair (typical) */
                if distance > 0 && distance < k_max_insert_size {
                    let plus_end: i32;
                    let minus_end: i32;
                    hsp = (*plus).hsps;
                    while !(*hsp).next.is_null() {
                        hsp = (*hsp).next;
                    }
                    debug_assert!(!hsp.is_null());
                    plus_end = (*(*hsp).hsp).subject.end;
                    minus_end = (*(*(*minus).hsps).hsp).subject.offset;

                    /* HSP chain end going past the beginning of the chain
                    for the pair, indicates that the this end of the
                    query may be aligned to an adapater instead of a real
                    sequence and needs to be trimmed */
                    if plus_end > minus_start || minus_end < plus_start {
                        debug_assert!(!plus.is_null() && !minus.is_null());

                        /* check the 3' (right) side of the fragment */
                        if plus_end > minus_start {
                            debug_assert!(plus_end - minus_start > 0);

                            /* decrease the score by the trimmed portion; we
                            assume here that the trimmed part aligns
                            perfectly, which may not be the case, but this
                            score is only used for comparison with different
                            pairs */
                            (*pair_info.offset(num_pairs as isize)).score -= plus_end - minus_start;

                            /* Mark which chain and up to what subject location
                            needs to be trimmed. We cannot trim here,
                            because pair_info holds poiners to chains that
                            may be part of better pairs */
                            if plus == (*pair_info.offset(num_pairs as isize)).first {
                                (*pair_info.offset(num_pairs as isize)).trim_first = minus_start;
                            } else {
                                (*pair_info.offset(num_pairs as isize)).trim_second = minus_start;
                            }
                        }

                        /* check the 5' (left) side doe the fragment */
                        if minus_end < plus_start {
                            debug_assert!(plus_start - minus_end > 0);

                            (*pair_info.offset(num_pairs as isize)).score -= plus_start - minus_end;

                            if minus == (*pair_info.offset(num_pairs as isize)).first {
                                (*pair_info.offset(num_pairs as isize)).trim_first = plus_start;
                            } else {
                                (*pair_info.offset(num_pairs as isize)).trim_second = plus_start;
                            }
                        }
                    }

                    (*pair_info.offset(num_pairs as isize)).conf = PAIR_CONVERGENT;

                    /* add a bonus for convergent pairs; because they are more
                    common we prefer them over different configurations
                    with a sligntly better score */
                    (*pair_info.offset(num_pairs as isize)).score += conv_bonus;
                } else {
                    (*pair_info.offset(num_pairs as isize)).conf = PAIR_DIVERGENT;
                }

                /* skip pairs with a score smaller than one found for a
                different subject */
                if (*pair_info.offset(num_pairs as isize)).score < min_score {
                    second = (*second).next;
                    continue;
                }

                num_pairs += 1;
            } else {
                /* for read pairs aligned in the same direction */
                (*pair_info.offset(num_pairs as isize)).conf = PAIR_PARALLEL;
                (*pair_info.offset(num_pairs as isize)).score -= 1;
                num_pairs += 1;
            }
            second = (*second).next;
        }
        first = (*first).next;
    }

    if num_pairs > 0 {
        let mut i: i32;
        let best_score: i32 = (*pair_info.add(0)).score;
        let margin: i32 = 5;
        let mut ch: *mut HSPChain = null_mut();
        let mut convergent_found: Boolean = FALSE;

        /* sort pair information by score, configuration distance */
        qsort(pair_info.cast(), num_pairs as usize, size_of::<Pairinfo>(), Some(s_compare_pairs));

        /* iterate over pair information and collect pairs */
        i = 0;
        while i < num_pairs {
            let f: *mut HSPChain = (*pair_info.offset(i as isize)).first;
            let s: *mut HSPChain = (*pair_info.offset(i as isize)).second;

            /* skip pairs with chains already used in other pairs
            and other configurations when convergent one was found */
            if !(*(*pair_info.offset(i as isize)).first).pair.is_null()
                || !(*(*pair_info.offset(i as isize)).second).pair.is_null()
                || convergent_found != 0 && (*pair_info.offset(i as isize)).conf != PAIR_CONVERGENT
            {
                i += 1;
                continue;
            }

            if (*pair_info.offset(i as isize)).conf == PAIR_CONVERGENT {
                convergent_found = TRUE;
            }

            /* skip pairs with scores significantly smaller than the best one
            found */
            if best_score - (*pair_info.offset(i as isize)).score > margin {
                break;
            }

            /* link chains as a pair */
            (*f).pair = s;
            (*s).pair = f;
            (*s).pair_conf = (*pair_info.offset(i as isize)).conf as u8;
            (*f).pair_conf = (*s).pair_conf;
            (*pair_info.offset(i as isize)).valid_pair = TRUE;
            found = TRUE;
            i += 1;
        }

        /* for chains that pair with already paired chains, clone the paired
        chain */
        ch = *first_list;
        while !ch.is_null() {
            let mut pair: *mut HSPChain = null_mut();

            if !(*ch).pair.is_null() {
                ch = (*ch).next;
                continue;
            }

            i = 0;
            while i < num_pairs
                && ((*pair_info.offset(i as isize)).first != ch
                    || (*(*pair_info.offset(i as isize)).second).pair.is_null()
                    || (*pair_info.offset(i as isize)).conf != PAIR_CONVERGENT
                    || best_score - (*pair_info.offset(i as isize)).score > margin)
            {
                i += 1;
            }
            if i >= num_pairs {
                ch = (*ch).next;
                continue;
            }
            debug_assert!(!(*(*pair_info.offset(i as isize)).second).pair.is_null());

            pair = clone_chain((*pair_info.offset(i as isize)).second);
            debug_assert!(!pair.is_null());
            debug_assert!(s_test_chains(pair) != 0);
            (*pair_info.offset(i as isize)).second = pair;
            (*ch).pair = pair;
            (*pair).pair = ch;
            (*pair).pair_conf = (*pair_info.offset(i as isize)).conf as u8;
            (*ch).pair_conf = (*pair).pair_conf;
            (*pair_info.offset(i as isize)).valid_pair = TRUE;
            hsp_chain_list_insert(second_list, &raw mut pair, 0, -1, FALSE);
            ch = (*ch).next;
        }

        ch = *second_list;
        while !ch.is_null() {
            let mut pair: *mut HSPChain = null_mut();

            if !(*ch).pair.is_null() {
                ch = (*ch).next;
                continue;
            }

            i = 0;
            while i < num_pairs
                && ((*pair_info.offset(i as isize)).second != ch
                    || (*(*pair_info.offset(i as isize)).first).pair.is_null()
                    || (*pair_info.offset(i as isize)).conf != PAIR_CONVERGENT
                    || best_score - (*pair_info.offset(i as isize)).score > margin)
            {
                i += 1;
            }
            if i >= num_pairs {
                ch = (*ch).next;
                continue;
            }
            debug_assert!(!(*(*pair_info.offset(i as isize)).first).pair.is_null());

            pair = clone_chain((*pair_info.offset(i as isize)).first);
            debug_assert!(!pair.is_null());
            debug_assert!(s_test_chains(pair) != 0);
            (*pair_info.offset(i as isize)).first = pair;
            (*ch).pair = pair;
            (*pair).pair = ch;
            (*pair).pair_conf = (*pair_info.offset(i as isize)).conf as u8;
            (*ch).pair_conf = (*pair).pair_conf;
            (*pair_info.offset(i as isize)).valid_pair = TRUE;
            hsp_chain_list_insert(first_list, &raw mut pair, 0, -1, FALSE);
            ch = (*ch).next;
        }

        /* trim the alignments that overextend beyond the pair */
        i = 0;
        while i < num_pairs {
            if (*pair_info.offset(i as isize)).valid_pair == 0
                || (*(*pair_info.offset(i as isize)).first).pair.is_null()
                || (*(*pair_info.offset(i as isize)).second).pair.is_null()
            {
                i += 1;
                continue;
            }

            /* trim the first chain if its end goes beyond the start of
            second on the subject */
            if (*pair_info.offset(i as isize)).trim_first > 0 {
                if (*(*(*(*pair_info.offset(i as isize)).first).hsps).hsp).query.frame > 0 {
                    s_trim_chain_end_to_subj_pos(
                        (*pair_info.offset(i as isize)).first,
                        (*pair_info.offset(i as isize)).trim_first,
                        (*scoring_options).penalty,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        query_blk,
                        query_info,
                    );
                } else {
                    /* minus strand of the qurey is represented by another
                    (reverse complemented) sequence aligned like the plus
                    strand, so the end of the chain is really the beginnig
                    by query coordinates */
                    s_trim_chain_start_to_subj_pos(
                        (*pair_info.offset(i as isize)).first,
                        (*pair_info.offset(i as isize)).trim_first,
                        (*scoring_options).penalty,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        query_blk,
                        query_info,
                    );
                }
            }

            /* trim the second chain if its end goes beyond the start of the
            first on the subject */
            if (*pair_info.offset(i as isize)).trim_second > 0 {
                if (*(*(*(*pair_info.offset(i as isize)).second).hsps).hsp).query.frame > 0 {
                    s_trim_chain_end_to_subj_pos(
                        (*pair_info.offset(i as isize)).second,
                        (*pair_info.offset(i as isize)).trim_second,
                        (*scoring_options).penalty,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        query_blk,
                        query_info,
                    );
                } else {
                    s_trim_chain_start_to_subj_pos(
                        (*pair_info.offset(i as isize)).second,
                        (*pair_info.offset(i as isize)).trim_second,
                        (*scoring_options).penalty,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        query_blk,
                        query_info,
                    );
                }
            }
            i += 1;
        }
    }

    found
}

/// Find HSP chains that do not cover full extend of queries for a given
/// subject
pub unsafe extern "C-unwind" fn find_partialy_covered_queries(
    data: *mut c_void,
    oid: i32,
    word_size: i32,
) -> *mut HSPChain {
    let spl_data: *mut BlastHSPMapperData = data.cast();
    let query_info: *mut BlastQueryInfo = (*spl_data).query_info;
    let saved: *mut *mut HSPChain = (*spl_data).saved_chains;
    let mut retval: *mut HSPChain = null_mut();
    let mut last: *mut HSPChain = core::ptr::null_mut();
    let mut i: i32;

    i = 0;
    while i < (*query_info).num_queries {
        let mut chain: *mut HSPChain = *saved.offset(i as isize);

        chain = *saved.offset(i as isize);
        while !chain.is_null() {
            let mut h: *mut HSPContainer;

            if (*chain).oid != oid {
                chain = (*chain).next;
                continue;
            }

            if (*chain).score < 30 {
                chain = (*chain).next;
                continue;
            }

            h = (*chain).hsps;

            if (*(*h).hsp).query.offset > word_size {
                if retval.is_null() {
                    retval = clone_chain(chain);
                    last = retval;
                } else {
                    (*last).next = clone_chain(chain);
                    last = (*last).next;
                }

                chain = (*chain).next;
                continue;
            }

            while !(*h).next.is_null() {
                h = (*h).next;
            }
            if (*(*query_info).contexts.offset((*(*h).hsp).context as isize)).query_length
                - (*(*h).hsp).query.end
                > word_size
            {
                if retval.is_null() {
                    retval = clone_chain(chain);
                    last = retval;
                } else {
                    (*last).next = clone_chain(chain);
                    last = (*last).next;
                }
            }
            chain = (*chain).next;
        }
        i += 1;
    }

    retval
}

/// Perform writing task for paired reads
/// ownership of the HSP list and sets the dereferenced pointer to NULL.
/// @param data To store results to [in][out]
/// @param hsp_list Pointer to the HSP list to save in the collector. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_spliced_paired_run(
    data: *mut c_void,
    mut hsp_list: *mut BlastHSPList,
) -> i32 {
    let spl_data: *mut BlastHSPMapperData = data.cast();
    let params: *mut BlastHSPMapperParams = (*spl_data).params;
    let scoring_opts: *const ScoringOptions = &raw mut (*params).scoring_options;
    let is_spliced: Boolean = (*params).splice;
    let k_longest_intron: i32 = (*params).longest_intron;
    let mut cutoff_score: i32 = (*params).cutoff_score;
    let cutoff_score_fun: *mut i32 = (&raw mut (*params).cutoff_score_fun).cast();
    let cutoff_edit_dist: i32 = (*params).cutoff_edit_dist;
    let query_blk: *mut BLAST_SequenceBlk = (*spl_data).query;
    let query_info: *mut BlastQueryInfo = (*spl_data).query_info;
    let k_default_max_hsps: i32 = 1000;
    let mut max_hsps: i32 = k_default_max_hsps;
    let mut nodes: *mut HSPNode = calloc(max_hsps as usize, size_of::<HSPNode>()).cast();
    let mut path: *mut HSPPath = null_mut();
    let hsp_array: *mut *mut BlastHSP;
    let mut num_hsps: i32 = 0;
    let mut i: i32;

    let saved_chains: *mut *mut HSPChain = (*spl_data).saved_chains;
    let mut chain_array: [*mut HSPChain; 2] = core::mem::zeroed();
    let mut first: *mut HSPChain = null_mut();
    let mut second: *mut HSPChain = null_mut();
    let mut workspace_size: i32 = 40;
    let mut pair_workspace: *mut Pairinfo = calloc(workspace_size as usize, size_of::<Pairinfo>()).cast();
    /* the score bonus needs to include exon pars that were to short to be
    aligned (at either end of the chain) */
    let k_pair_bonus: i32 = if is_spliced != 0 { 21 } else { 5 };

    if hsp_list.is_null() {
        s_blast_hsp_mapper_spliced_run_clean_up(path, nodes, pair_workspace);
        return 0;
    }

    if params.is_null() || nodes.is_null() {
        s_blast_hsp_mapper_spliced_run_clean_up(path, nodes, pair_workspace);
        return -1;
    }

    hsp_array = (*hsp_list).hsp_array;

    path = hsp_path_new();

    /* sort HSPs by query context and subject position for spliced aligments */
    if is_spliced != 0 {
        qsort(
            hsp_array.cast(),
            (*hsp_list).hspcnt as usize,
            size_of::<*mut BlastHSP>(),
            Some(s_compare_hs_ps_by_context_subject_offset),
        );
    } else {
        /* for non spliced alignments, sort HSPs by query context and score */
        qsort(
            hsp_array.cast(),
            (*hsp_list).hspcnt as usize,
            size_of::<*mut BlastHSP>(),
            Some(s_compare_hs_ps_by_context_score),
        );
    }

    i = 0;
    chain_array[0] = null_mut();
    chain_array[1] = null_mut();
    while i < (*hsp_list).hspcnt {
        let mut context: i32 = (**hsp_array.offset(i as isize)).context;
        /* is this query the first segment of a pair */
        let has_pair: Boolean = ((*(*query_info).contexts.offset(context as isize)).segment_flags
            == eFirstSegment as i32) as Boolean;
        let query_idx: i32 = context / NUM_STRANDS;
        let first_context: i32 = query_idx * NUM_STRANDS;
        let context_next_fragment: i32 =
            if has_pair != 0 { (query_idx + 2) * NUM_STRANDS } else { (query_idx + 1) * NUM_STRANDS };

        let mut new_chains: *mut HSPChain = null_mut();

        /* iterate over contexts that belong to a read pair */
        while i < (*hsp_list).hspcnt && (**hsp_array.offset(i as isize)).context < context_next_fragment {
            memset(nodes.cast(), 0, num_hsps as usize * size_of::<HSPNode>());
            num_hsps = 0;
            context = (**hsp_array.offset(i as isize)).context;

            /* collect HSPs for the current context */
            while i < (*hsp_list).hspcnt && (**hsp_array.offset(i as isize)).context == context {
                /* Overlapping portions of two consecutive subject chunks
                may produce two HSPs representing the same alignment. We
                drop one of them here (assuming the HSPs for the same
                context are sorted by score or subject position). */
                let h: *mut BlastHSP =
                    if num_hsps == 0 { null_mut() } else { *(*nodes.offset((num_hsps - 1) as isize)).hsp };
                if h.is_null()
                    || (**hsp_array.offset(i as isize)).context != (*h).context
                    || (**hsp_array.offset(i as isize)).subject.offset != (*h).subject.offset
                    || (**hsp_array.offset(i as isize)).score != (*h).score
                {
                    /* reallocate node array if necessary */
                    if num_hsps >= max_hsps {
                        let mut new_nodes: *mut HSPNode = null_mut();

                        /* For non-spliced mapping we are only interested in
                        the best scoring whole HSPs. HSPs are sorted by
                        score and those that map to many places are not good
                        so the node array does not need to be extended. */
                        if is_spliced == 0 {
                            break;
                        }

                        max_hsps *= 2;
                        new_nodes = calloc(max_hsps as usize, size_of::<HSPNode>()).cast();
                        if nodes.is_null() {
                            s_blast_hsp_mapper_spliced_run_clean_up(path, nodes, pair_workspace);
                            return -1;
                        }
                        s_hsp_node_array_copy(new_nodes, nodes, num_hsps);
                        free(nodes.cast());
                        nodes = new_nodes;
                    }

                    (*nodes.offset(num_hsps as isize)).hsp = hsp_array.offset(i as isize);
                    (*nodes.offset(num_hsps as isize)).best_score = (**hsp_array.offset(i as isize)).score;

                    num_hsps += 1;
                }
                i += 1;
            }

            /* find cutoff score for the query */
            if *cutoff_score_fun.add(1) != 0 {
                let query_len: i32 = (*(*query_info).contexts.offset(context as isize)).query_length;
                cutoff_score = (*cutoff_score_fun.add(0) + *cutoff_score_fun.add(1) * query_len) / 100;
            } else if (*params).cutoff_score == 0 {
                cutoff_score =
                    get_cutoff_score((*(*query_info).contexts.offset(context as isize)).query_length);
            }

            /* find the best scoring chain of HSPs that align to exons
            parts of the query and the subject */
            new_chains = s_find_best_path(
                nodes,
                num_hsps,
                path,
                (*hsp_list).oid,
                is_spliced,
                k_longest_intron,
                cutoff_score,
                query_blk,
                query_info,
                scoring_opts,
            );

            debug_assert!(!new_chains.is_null());
            hsp_chain_list_insert(
                &raw mut chain_array[((context - first_context) / NUM_STRANDS) as usize],
                &raw mut new_chains,
                cutoff_score,
                cutoff_edit_dist,
                FALSE,
            );

            /* skip HSPs for the same context if there are more then max
            allowed per context */
            while i < (*hsp_list).hspcnt && (**hsp_array.offset(i as isize)).context == context {
                i += 1;
            }
        }

        if is_spliced != 0 && !chain_array[0].is_null() {
            s_find_splice_junctions(chain_array[0], query_blk, query_info, scoring_opts);
        }

        if is_spliced != 0 && !chain_array[1].is_null() {
            s_find_splice_junctions(chain_array[1], query_blk, query_info, scoring_opts);
        }

        first = chain_array[0];
        second = chain_array[1];

        /* If the chains provide sufficient score check for pairs.
        The score bonus is added to prefer a pair with a slightly smaller
        score to single chains with a better one. */
        if !first.is_null() && !second.is_null() {
            s_find_best_pairs(
                &raw mut first,
                &raw mut second,
                0,
                &raw mut pair_workspace,
                &raw mut workspace_size,
                is_spliced,
                scoring_opts,
                query_blk,
                query_info,
            );

            debug_assert!(s_test_chains(first) != 0);
            debug_assert!(s_test_chains(second) != 0);
        }

        /* save all chains and remove ones with scores lower than
        best score - kPairBonus */
        if !first.is_null() {
            hsp_chain_list_insert(
                saved_chains.offset(query_idx as isize),
                &raw mut first,
                cutoff_score,
                cutoff_edit_dist,
                TRUE,
            );
            hsp_chain_list_trim(*saved_chains.offset(query_idx as isize), k_pair_bonus);
        }
        if !second.is_null() {
            hsp_chain_list_insert(
                saved_chains.offset((query_idx + 1) as isize),
                &raw mut second,
                cutoff_score,
                cutoff_edit_dist,
                TRUE,
            );
            hsp_chain_list_trim(*saved_chains.offset((query_idx + 1) as isize), k_pair_bonus);
        }

        /* make temporary lists empty */
        chain_array[1] = null_mut();
        chain_array[0] = chain_array[1];
    }

    /* delete HSPs that were not saved in results */
    hsp_list = blast_hsp_list_free(hsp_list);

    s_blast_hsp_mapper_spliced_run_clean_up(path, nodes, pair_workspace);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_free(mut writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    let data: *mut BlastHSPMapperData = (*writer).data.cast();
    sfree!((*data).params);
    sfree!((*writer).data);
    sfree!(writer);
    null_mut()
}

/// create the writer
/// @param params Pointer to the hit paramters [in]
/// @param query_info BlastQueryInfo (not used) [in]
/// @return writer
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_paired_new(
    params: *mut c_void,
    query_info: *mut BlastQueryInfo,
    query: *mut BLAST_SequenceBlk,
) -> *mut BlastHSPWriter {
    let mut writer: *mut BlastHSPWriter = null_mut();
    let mut data: *mut BlastHSPMapperData = null_mut();
    /*   BlastHSPMapperParams * spl_param = params; */
    /* allocate space for writer */
    writer = malloc(size_of::<BlastHSPWriter>()).cast();

    /* fill up the function pointers */
    (*writer).init_fn_ptr = Some(s_blast_hsp_mapper_paired_init);
    (*writer).final_fn_ptr = Some(s_blast_hsp_mapper_final);
    (*writer).free_fn_ptr = Some(s_blast_hsp_mapper_free);
    (*writer).run_fn_ptr = Some(s_blast_hsp_mapper_spliced_paired_run);

    /* allocate for data structure */
    (*writer).data = calloc(1, size_of::<BlastHSPMapperData>());
    data = (*writer).data.cast();
    (*data).params = params.cast();
    (*data).query_info = query_info;
    (*data).query = query;

    writer
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_mapper_params_new(
    hit_options: *const BlastHitSavingOptions,
    scoring_options: *const BlastScoringOptions,
) -> *mut BlastHSPMapperParams {
    let mut retval: *mut BlastHSPMapperParams = null_mut();

    if hit_options.is_null() {
        return null_mut();
    }

    retval = malloc(size_of::<BlastHSPMapperParams>()).cast();
    (*retval).hitlist_size = MAX((*hit_options).hitlist_size, 10);
    (*retval).paired = (*hit_options).paired;
    (*retval).splice = (*hit_options).splice;
    (*retval).longest_intron = (*hit_options).longest_intron;
    (*retval).cutoff_score = (*hit_options).cutoff_score;
    (*retval).cutoff_score_fun[0] = (*hit_options).cutoff_score_fun[0];
    (*retval).cutoff_score_fun[1] = (*hit_options).cutoff_score_fun[1];
    (*retval).cutoff_edit_dist = (*hit_options).max_edit_distance;
    (*retval).program = (*hit_options).program_number;
    (*retval).scoring_options.reward = (*scoring_options).reward as i32;
    (*retval).scoring_options.penalty = (*scoring_options).penalty as i32;
    (*retval).scoring_options.gap_open = -(*scoring_options).gap_open;
    (*retval).scoring_options.gap_extend = -(*scoring_options).gap_extend;
    (*retval).scoring_options.no_splice_signal = -2;
    retval
}

/// Deallocates the BlastHSPMapperParams structure passed in
/// @param opts structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn blast_hsp_mapper_params_free(
    mut opts: *mut BlastHSPMapperParams,
) -> *mut BlastHSPMapperParams {
    if opts.is_null() {
        return null_mut();
    }
    sfree!(opts);
    null_mut()
}

/// WriterInfo to create a default writer: the collecter
/// @param params The collector parameters.
/// @return pointer to WriterInfo
pub unsafe extern "C-unwind" fn blast_hsp_mapper_info_new(
    params: *mut BlastHSPMapperParams,
) -> *mut BlastHSPWriterInfo {
    let writer_info: *mut BlastHSPWriterInfo = malloc(size_of::<BlastHSPWriterInfo>()).cast();

    (*writer_info).new_fn_ptr = Some(s_blast_hsp_mapper_paired_new);

    (*writer_info).params = params.cast();
    writer_info
}
