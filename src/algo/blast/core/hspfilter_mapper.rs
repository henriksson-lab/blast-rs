//! Port of `include/algo/blast/core/hspfilter_mapper.h` and `src/algo/blast/core/hspfilter_mapper.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::slice::from_raw_parts;
use core::ptr::null_mut;
use ncbi_toolkit::c_compat::qsort_array;
use ncbi_toolkit::c_compat::getenv;
use crate::algo::blast::core::c_array::{CArray, free_box};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_STRANDS};
use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, blast_hsp_clone, blast_hsp_list_free};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPWriter, BlastHSPWriterInfo};
use crate::algo::blast::core::blast_options::{BlastHitSavingOptions, BlastScoringOptions, MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED, MAGICBLAST_MAX_INSERT_SIZE_SPLICED};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, eFirstSegment};
use crate::algo::blast::core::gapinfo::{eGapAlignDel, eGapAlignIns, eGapAlignSub};
use crate::algo::blast::core::jumper::{JUMP, JUMPER_DELETION, JUMPER_INSERTION, JumperEdit, JumperOpType, MAPPER_ADAPTER, MAPPER_EXON, MAPPER_POLY_A, MAPPER_SPLICE_SIGNAL, gap_edit_script_combine, get_cutoff_score, jumper_edits_block_combine, jumper_extend_right_with_traceback, jumper_find_edits, jumper_gap_align_new, jumper_prelim_edit_block_add, jumper_prelim_edit_block_to_gap_edit_script};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, SIGN, TRUE};
use crate::algo::blast::core::spliced_hits::{BlastMappingResults, HSPChain, HSPContainer, clone_chain, hsp_chain_free, hsp_chain_new, hsp_container_new};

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
        && (*ch).first().query.frame == (*chain).first().query.frame
        && (*ch).first().subject.offset == (*chain).first().subject.offset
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
            && (*(*ch).next).first().query.frame == (*chain).first().query.frame
            && (*(*ch).next).first().subject.offset == (*chain).first().subject.offset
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

        if cutoff_edit_dist < 0 {
            return TRUE;
        }

        for hsp in (*chain).hits() {
            let len = MAX(hsp.query.end - hsp.query.offset, hsp.subject.end - hsp.subject.offset);
            align_len += len;

            num_identical += hsp.num_ident;

            debug_assert!(hsp.num_ident <= len);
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
            && (*ch).first().query.frame == (*chain).first().query.frame
            && (*ch).first().subject.offset == (*chain).first().subject.offset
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
                && (*(*ch).next).first().query.frame == (*chain).first().query.frame
                && (*(*ch).next).first().subject.offset == (*chain).first().subject.offset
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
    debug_assert!(!chain.is_null());
    while !chain.is_null() {
        debug_assert!((*chain).hsps.is_some());
        let mut prev: Option<&BlastHSP> = None;
        for (i, hsp) in (*chain).hits().enumerate() {
            debug_assert!(hsp.context == (*chain).context);

            debug_assert!(
                hsp.gaps().size() > 1
                    || hsp.query.end - hsp.query.offset == hsp.subject.end - hsp.subject.offset
            );

            /* not for the first two */
            if let Some(prev) = prev.filter(|_| i > 1) {
                debug_assert!(prev.query.offset < hsp.query.offset);
                debug_assert!(prev.subject.offset < hsp.subject.offset);
            }
            prev = Some(hsp);
        }
        chain = (*chain).next;
    }

    TRUE
}

/// Data structure used by the writer
#[repr(C)]
pub struct BlastHSPMapperData {
    /// how many hits to save
    pub params: Option<Box<BlastHSPMapperParams>>,
    /// query sequence
    pub query: *mut BLAST_SequenceBlk,
    /// information about queries
    pub query_info: *mut BlastQueryInfo,
    /// HSP chains are stored here
    pub saved_chains: Option<CArray<*mut HSPChain>>,
}

impl Drop for BlastHSPMapperData {
    fn drop(&mut self) {
        for &chain in self.saved_chains.iter().flat_map(|chains| chains.iter()) {
            // Safety: these are the chains that no results own
            unsafe { hsp_chain_free(chain) };
        }
    }
}

/// Perform pre-run stage-specific initialization
/// @param data The internal data structure [in][out]
/// @param results The HSP results to operate on  [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_paired_init(data: *mut c_void, results: *mut c_void) -> i32 {
    let spl_data: *mut BlastHSPMapperData = data.cast();
    let r: *mut BlastHSPResults = results.cast();
    (*spl_data).saved_chains = Some(CArray::new(null_mut(), (*r).num_queries as usize));

    0
}

/// Get subject start position
pub unsafe extern "C-unwind" fn s_find_fragment_start(chain: *mut HSPChain) -> i32 {
    debug_assert!(!chain.is_null());

    let first = (*chain).first();
    if first.query.frame > 0 {
        return first.subject.offset;
    }

    (*chain).last().subject.end - 1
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
pub extern "C-unwind" fn s_compute_gap_score(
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
    while i < (*hsp).num_edits() {
        let e = &(*hsp).edits()[i as usize];
        let num_matches: i32 = e.query_pos - last_pos;
        debug_assert!(num_matches >= 0);
        last_pos = e.query_pos;
        score += num_matches;
        num_identical += num_matches;

        if e.query_base as i32 == k_gap {
            debug_assert!(e.subject_base as i32 != k_gap);
            query_gap += 1;

            if subject_gap > 0 {
                score += s_compute_gap_score(subject_gap, -12, -1, -4);
                subject_gap = 0;
            }
        } else if e.subject_base as i32 == k_gap {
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
    while i < (*f).num_edits() {
        if (*f).edits()[i as usize].query_pos >= (*s).query.offset {
            overlap_f -= edit_penalty;
        }
        i += 1;
    }
    i = 0;
    while i < (*s).num_edits() {
        if (*s).edits()[i as usize].query_pos < (*f).query.end {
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
    if chain.is_null() || score_options.is_null() {
        return -1;
    }

    let mut retval: i32 = 0;
    let mut prev: Option<&BlastHSP> = None;
    let mut h = (&mut (*chain).hsps).as_deref_mut();

    while let Some(HSPContainer { hsp, next }) = h {
        let hsp = hsp.as_deref_mut().unwrap();

        if comp_hsp_score != 0 {
            hsp.score = s_compute_alignment_score(
                hsp,
                (*score_options).penalty,
                (*score_options).gap_open,
                (*score_options).gap_extend,
            );
        }
        let hsp: &BlastHSP = hsp;
        retval += hsp.score;

        if let Some(prev) = prev {
            /* HSPs must be sorted by query positon */
            debug_assert!(hsp.query.offset >= prev.query.offset);

            if hsp.mapping().left_edge as i32 & MAPPER_SPLICE_SIGNAL == 0
                || prev.mapping().right_edge as i32 & MAPPER_SPLICE_SIGNAL == 0
            {
                let query_gap: i32 = MAX(hsp.query.offset - prev.query.end, 0);

                let subject_gap: i32 = MAX(hsp.subject.offset - prev.subject.end, 0);

                retval += s_compute_gap_score(query_gap, -12, -1, -4);
                retval += s_compute_gap_score(subject_gap, -12, -1, -4);
            }
        }
        prev = Some(hsp);
        h = next.as_deref_mut();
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
    let mut i: i32 = if is_start != 0 { 0 } else { (*hsp).gaps().size() - 1 };
    let d: i32 = if is_start != 0 { 1 } else { -1 };
    let end: i32 = if is_start != 0 { (*hsp).gaps().size() } else { -1 };
    let mut delta_query: i32 = 0;
    let mut delta_subject: i32 = 0;
    let is_subject: Boolean = (is_query == 0) as Boolean;
    let is_end: Boolean = (is_start == 0) as Boolean;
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

    let esp = (*hsp).gap_info.as_deref_mut().expect("the HSP has no edit script");
    let (op_type, num) = esp.arrays();

    /* itereate over the edit script and remove the required number
    of subject bases */
    while i != end && num_left > 0 {
        match op_type[i as usize] {
            eGapAlignSub => {
                if num[i as usize] > num_left {
                    num[i as usize] -= num_left;
                    delta_query += num_left;
                    delta_subject += num_left;
                    num_left = 0;
                } else {
                    let n: i32 = num[i as usize];

                    delta_query += n;
                    delta_subject += n;
                    num_left -= n;
                    i += d;
                }
            }
            eGapAlignDel => {
                if is_subject != 0 {
                    if num[i as usize] > num_left {
                        num[i as usize] -= num_left;
                        delta_subject += num_left;
                        num_left = 0;
                    } else {
                        delta_subject += num[i as usize];
                        num_left -= num[i as usize];
                        i += d;
                    }
                } else {
                    delta_subject += num[i as usize];
                    i += d;
                }
            }
            eGapAlignIns => {
                if is_query != 0 {
                    if num[i as usize] > num_left {
                        num[i as usize] -= num_left;
                        delta_query += num_left;
                        num_left = 0;
                    } else {
                        delta_query += num[i as usize];
                        num_left -= num[i as usize];
                        i += d;
                    }
                } else {
                    delta_query += num[i as usize];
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
        esp.remove_first(i);
    }

    if is_end != 0 {
        esp.truncate(i + 1);
    }

    let info = (*hsp).mapping_mut();
    let edits = info.edits.as_deref().expect("the HSP has no edits").edits();
    let overhangs = info.subject_overhangs.get_or_insert_default();

    /* update subject overhangs */
    if is_start != 0 {
        let mut offset: i32 = 0; /* query pos -> subject pos */

        debug_assert!(overhangs.left.is_some() == (overhangs.left_len > 0));

        /* where the new bases begin */
        let subject_bases: i32 = overhangs.left_len;
        let new_bases = from_raw_parts(query_seq.offset((*hsp).query.offset as isize), delta_subject as usize);
        let mut left = CArray::from(&[&overhangs.left()[..overhangs.left_len as usize], new_bases].concat()[..]);
        overhangs.left_len += delta_subject;

        for edit in edits.iter().take_while(|edit| edit.query_pos < (*hsp).query.offset) {
            if edit.subject_base == k_gap {
                offset -= 1;
            } else {
                debug_assert!(edit.query_pos + offset >= 0);
                debug_assert!(edit.query_pos + offset < delta_subject);
                /* the original writes outside of the array if that isn't so */
                if let Some(base) = left.get_mut((subject_bases + edit.query_pos + offset) as usize) {
                    *base = edit.subject_base;
                }
            }
        }
        overhangs.left = Some(left);
    } else {
        /*= hsp->subject.offset - hsp->query.offset*/
        let mut offset: i32;

        debug_assert!(overhangs.right.is_some() == (overhangs.right_len > 0));

        let new_bases = from_raw_parts(
            query_seq.offset((*hsp).query.end as isize).offset(-(delta_subject as isize)),
            delta_subject as usize,
        );
        let mut right = CArray::from(&[new_bases, &overhangs.right()[..overhangs.right_len as usize]].concat()[..]);

        offset = -((*hsp).query.end - delta_query);
        for edit in edits.iter().skip_while(|edit| edit.query_pos < (*hsp).query.end - delta_query) {
            if edit.query_pos >= (*hsp).query.end {
                debug_assert!(edit.query_base == k_gap);
                continue;
            }

            if edit.subject_base == k_gap {
                offset -= 1;
            } else {
                debug_assert!(edit.query_pos + offset >= 0);
                debug_assert!(edit.query_pos + offset < delta_subject);
                /* as above */
                if let Some(base) = right.get_mut((edit.query_pos + offset) as usize) {
                    *base = edit.subject_base;
                }
            }
        }
        overhangs.right = Some(right);
    }

    /* update the Jumper edit script */
    if is_start != 0 {
        let mut k: i32 = (*hsp).num_edits() - 1;
        let mut p: i32 = (*hsp).query.end - 1;
        i = (*hsp).gaps().size() - 1;
        while i >= 0 {
            if (*hsp).gaps().op_type()[i as usize] != eGapAlignDel {
                p -= (*hsp).gaps().num()[i as usize];
                while k >= 0
                    && (*hsp).edits()[k as usize].query_pos > p
                    && (*hsp).edits()[k as usize].query_base != k_gap
                {
                    k -= 1;
                }
            } else {
                let mut j: i32;
                j = 0;
                while j < (*hsp).gaps().num()[i as usize] {
                    debug_assert!(k >= 0);
                    debug_assert!(
                        (*hsp).edits()[k as usize].query_base == k_gap
                    );
                    k -= 1;
                    j += 1;
                }
            }
            i -= 1;
        }
        k += 1;
        if k > 0 {
            (*hsp).edits_mut().remove_first(k);
            debug_assert!((*hsp).num_edits() >= 0);
        }
    } else {
        let mut k: i32 = 0;
        let mut p: i32 = (*hsp).query.offset;
        let k_gap: u8 = 15;

        i = 0;
        while i < (*hsp).gaps().size() {
            if (*hsp).gaps().op_type()[i as usize] != eGapAlignDel {
                p += (*hsp).gaps().num()[i as usize];
                while k < (*hsp).num_edits()
                    && (*hsp).edits()[k as usize].query_pos < p
                    && (*hsp).edits()[k as usize].query_base != k_gap
                {
                    k += 1;
                }
            } else {
                let mut j: i32;
                j = 0;
                while j < (*hsp).gaps().num()[i as usize] {
                    debug_assert!(
                        (*hsp).edits()[k as usize].query_base == k_gap
                    );
                    k += 1;
                    j += 1;
                }
            }
            i += 1;
        }
        (*hsp).edits_mut().num_edits = k;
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
        let positive = (*chain).first().query.frame > 0;

        /* check the 3' alignment extent on the query and skip this chain
        if the query is covered almost to the end */
        if if positive {
            /* for positive strand, check the last query position */
            query_len - (*chain).last().query.end < k_min_adapter_len
        } else {
            /* for negative strand, check the first query position */
            (*chain).first().query.offset < k_min_adapter_len
        } {
            chain = (*chain).next;
            continue;
        }

        /* set adapter start position in the chain */
        (*chain).adapter = adapter_pos;

        /* Trim alignment that covers part of the adapter */
        /* for query on the positive strand */
        if positive {
            /* if all HSPs are behind the adapter, delete this chain;
            we require that HSP without adapter is at least 5 bases long */
            if (*chain).first().query.offset >= adapter_pos - 5 {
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
            let mut h = &mut (*chain).hsps;
            while h.as_ref().is_some_and(|h| h.hsp().query.end <= adapter_pos) {
                h = &mut h.as_mut().unwrap().next;
            }

            /* if one is found */
            if let Some(found) = h.as_deref_mut() {
                let hsp = found.hsp_mut();

                /* if adapter is with in the HSP trim the HSP */
                if hsp.query.offset < adapter_pos {
                    let old_score: i32 = hsp.score;
                    debug_assert!(hsp.query.end - adapter_pos > 0);
                    s_trim_hsp(
                        hsp,
                        hsp.query.end - adapter_pos,
                        TRUE,
                        FALSE,
                        (*scores).penalty,
                        (*scores).gap_open,
                        (*scores).gap_extend,
                        query,
                    );
                    (*chain).score += hsp.score - old_score;

                    /* remove HSPs after h as they are past the adapter */
                    found.next = None;
                } else {
                    /* otherwise delete h and everything after it */
                    *h = None;
                }

                /* compute the new chain score */
                (*chain).score = s_compute_chain_score(chain, scores, query_len, FALSE);
            }

            /* mark adapter in the HSPs */
            let mapping = (*chain).last_mut().mapping_mut();
            mapping.right_edge |= MAPPER_ADAPTER as u8;
            mapping.right_edge |= MAPPER_EXON as u8;
        } else {
            /* negative strand: adapter is in the beginning of the chain */
            let pos_minus: i32 = query_len - adapter_pos - 1;
            /* find the first HSP with end position after adapter;
            we require that HSP without adapter is at least 5 bases long */
            let before = (*chain).hits().take_while(|hsp| hsp.query.end <= pos_minus + 5).count();

            /* if all HSPs are before the adapter, delete this chain */
            if before == (*chain).hits().count() {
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
            if before > 0 {
                for _ in 0..before {
                    (*chain).hsps = (&mut (*chain).hsps).take().unwrap().next;
                }

                /* compute new chain score */
                (*chain).score = s_compute_chain_score(chain, scores, query_len, FALSE);
            }

            /* set adapter information */
            let hsp = (*chain).first_mut();
            hsp.mapping_mut().left_edge |= MAPPER_ADAPTER as u8;
            hsp.mapping_mut().left_edge |= MAPPER_EXON as u8;

            /* trim HSP if necessary */
            if pos_minus >= hsp.query.offset {
                let old_score: i32 = hsp.score;
                debug_assert!(pos_minus - hsp.query.offset + 1 > 0);
                s_trim_hsp(
                    hsp,
                    pos_minus - hsp.query.offset + 1,
                    TRUE,
                    TRUE,
                    (*scores).penalty,
                    (*scores).gap_open,
                    (*scores).gap_extend,
                    query,
                );
                let new_score = hsp.score;
                (*chain).score += new_score - old_score;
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
        let mut overhang: i32 = 0;
        let mut adapter_pos: i32 = -1;

        if (*saved.offset(query_idx as isize)).is_null() {
            query_idx += 1;
            continue;
        }

        /* we search for adapters and  only in the plus strand of the query */
        query = (*query_blk).sequence.offset(
            (*query_info).contexts()[(query_idx * NUM_STRANDS) as usize].query_offset as isize,
        );
        debug_assert!(!query.is_null());
        query_len = (*query_info).contexts()[(query_idx * NUM_STRANDS) as usize].query_length;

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
        if (*chain).first().query.frame > 0 {
            from = (*chain).first().query.offset;
            to = (*chain).last().query.end;
        } else {
            to = query_len - (*chain).first().query.offset;
            from = query_len - (*chain).last().query.end;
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
            let new = if (*ch).first().query.frame > 0 {
                query_len - (*ch).last().query.end
            } else {
                (*ch).first().query.offset + 1
            };
            if new > overhang {
                overhang = new;
                chain = ch;
            }
            ch = (*ch).next;
        }
        debug_assert!(!chain.is_null());

        /* find location from where to search for the adapter */
        let mut hsp: &BlastHSP = (*chain).first();
        if hsp.query.frame > 0 {
            hsp = (*chain).last();
        }

        if hsp.query.frame > 0 {
            from = hsp.query.offset;
            to = hsp.query.end;
        } else {
            from = query_len - hsp.query.end;
            to = query_len - hsp.query.offset;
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
        let hsp = (*ch).last_mut();

        if query_len - hsp.query.end < 5 {
            ch = (*ch).next;
            continue;
        }

        if hsp.query.frame < 0 && negative_start >= 0 || hsp.query.frame > 0 && positive_start >= 0 {
            hsp.mapping_mut().right_edge |= MAPPER_POLY_A as u8;
            hsp.mapping_mut().right_edge |= MAPPER_EXON as u8;

            let start = if hsp.query.frame > 0 { positive_start } else { negative_start };
            let poly_a = MAX(start, hsp.query.end);
            (*ch).poly_a = poly_a;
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

        query_len = (*query_info).contexts()[(query_idx * NUM_STRANDS) as usize].query_length;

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
        if (*chain).first().query.frame > 0 {
            from = (*chain).first().query.offset;
            to = (*chain).last().query.end;
        } else {
            to = query_len - (*chain).first().query.offset;
            from = query_len - (*chain).last().query.end;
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
            (*query_info).contexts()[(query_idx * NUM_STRANDS) as usize].query_offset as isize,
        );
        positive_start = s_find_poly_a_in_sequence(query, query_len);

        /* search for the polyA tail on the negative strand */
        query = (*query_blk).sequence.offset(
            (*query_info).contexts()[(query_idx * NUM_STRANDS + 1) as usize].query_offset as isize,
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

    gap_info_size = (*first).gaps().size() + (*second).gaps().size() + 3;

    edits_size = (*first).num_edits()
        + (*second).num_edits()
        + mismatches
        + query_gap
        + subject_gap;

    /* FIXME: should be done through an API */
    /* reallocate memory for edit scripts */
    (*merged_hsp).edits_mut().reserve(edits_size);

    let gap_info = (*merged_hsp).gaps_mut();

    /* add mismatches to gap_info */
    if mismatches > 0 {
        gap_info.add(eGapAlignSub, mismatches);
    }

    /* add query gap to gap info */
    if query_gap > 0 {
        gap_info.add(eGapAlignDel, query_gap);
    }

    /* add subject gap to gap info */
    if subject_gap > 0 {
        gap_info.add(eGapAlignIns, subject_gap);
    }

    /* merge gap_info */
    for (&op_type, &num) in (*hsp).gaps().op_type().iter().zip((*hsp).gaps().num()) {
        gap_info.add(op_type, num);
    }
    debug_assert!(gap_info.size() <= gap_info_size);

    /* find translation of a query into the subject position:
    query pos + offset = subject pos */
    offset = (*merged_hsp).subject.offset - (*merged_hsp).query.offset;
    k = 0;
    while k < (*merged_hsp).num_edits() {
        if (*merged_hsp).edits()[k as usize].query_base == k_gap {
            offset += 1;
        } else if (*merged_hsp).edits()[k as usize].subject_base == k_gap {
            offset -= 1;
        }
        k += 1;
    }

    /* add mismatches to jumper edits */
    if mismatches > 0 {
        k = 0;
        while k < mismatches {
            let subject_pos: i32;
            let mut edit = JumperEdit::default();

            edit.query_pos = (*merged_hsp).query.end + k;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            edit.query_base = *query.offset(edit.query_pos as isize);

            subject_pos = edit.query_pos + offset - (*merged_hsp).subject.end;
            if let Some(overhangs) = &(*merged_hsp).mapping().subject_overhangs
                && overhangs.right.is_some()
                && subject_pos < overhangs.right_len
            {
                edit.subject_base = overhangs.right()[subject_pos as usize];
            } else {
                edit.subject_base = edit.query_base;
            }
            (*merged_hsp).edits_mut().add(edit);

            debug_assert!((*merged_hsp).num_edits() <= edits_size);
            k += 1;
        }
    }

    /* add query gap to jumper edits */
    if query_gap > 0 {
        k = 0;
        while k < query_gap {
            let subject_pos: i32;
            let mut edit = JumperEdit::default();

            edit.query_pos = (*merged_hsp).query.end + mismatches;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            edit.query_base = k_gap;

            subject_pos = edit.query_pos + offset - (*merged_hsp).subject.end;
            if let Some(overhangs) = &(*merged_hsp).mapping().subject_overhangs
                && overhangs.right.is_some()
                && subject_pos < overhangs.right_len
            {
                edit.subject_base = overhangs.right()[subject_pos as usize];
            } else {
                edit.subject_base = 0;
            }
            (*merged_hsp).edits_mut().add(edit);
            offset += 1;

            debug_assert!((*merged_hsp).num_edits() <= edits_size);
            k += 1;
        }
    }

    /* add subject gap to jumper edits */
    if subject_gap > 0 {
        k = 0;
        while k < subject_gap {
            let mut edit = JumperEdit::default();

            edit.query_pos = (*merged_hsp).query.end + mismatches + k;
            /* FIXME: Mismatch bases cannot be currently set because there is
            no access to query or subject sequence in this function. */
            edit.query_base = *query.offset(edit.query_pos as isize);
            edit.subject_base = k_gap;
            (*merged_hsp).edits_mut().add(edit);

            debug_assert!((*merged_hsp).num_edits() <= edits_size);
            k += 1;
        }
    }

    /* merge jumper edits */
    for &edit in (*hsp).edits() {
        (*merged_hsp).edits_mut().add(edit);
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

    (*merged_hsp).mapping_mut().right_edge = (*hsp).mapping().right_edge;
    let Some(overhangs) = &mut (*merged_hsp).mapping_mut().subject_overhangs else {
        return merged_hsp;
    };

    match &(*hsp).mapping().subject_overhangs {
        Some(new) if new.right_len != 0 && new.right.is_some() => {
            let new_right = &new.right()[..new.right_len as usize];
            /* `right_len` isn't updated in the original either */
            match &mut overhangs.right {
                Some(right) if overhangs.right_len >= new.right_len => right[..new_right.len()].copy_from_slice(new_right),
                right => *right = Some(CArray::from(new_right)),
            }
        }
        _ => {
            overhangs.right_len = 0;
            overhangs.right = None;
        }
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
        if (*query_info).contexts()[(query_idx * NUM_STRANDS) as usize].segment_flags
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
        if SIGN((*chain).first().query.frame as i32)
            == SIGN((*thepair).first().query.frame as i32)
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
    let mut array: Vec<*mut HSPChain> = Vec::with_capacity(10);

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
        let mut i: usize;
        let mut count: i32 = 0;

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
        array.clear();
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
            array.push(chain);
            chain = (*chain).next;
        }

        /* sort chains by scores in descending order */
        debug_assert!(array.len() > 1);
        qsort_array::<*mut HSPChain>(array.as_mut_ptr(), array.len(), |a, b| s_compare_chains_by_score(a.cast(), b.cast()));

        /* find multiplicity for each chain: number of chains with same or
        larger score */
        /* Note that multiplicity is currently not reported. Only the number
        of returned hits for each query is reported */
        i = 0;
        while i < array.len() {
            count += 1;
            /* check for chains with the same score */
            let mut k = i + 1;
            while k < array.len() && (*array[k]).score == (*array[i]).score {
                k += 1;
                count += 1;
            }

            /* save multiplicity */
            for &chain in &array[i..k] {
                (*chain).count = count;
            }
            i = k;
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
    } else if (*a).first().subject.offset > (*b).first().subject.offset {
        return 1;
    } else if (*a).first().subject.offset < (*b).first().subject.offset {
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
    if saved.is_null() || num_queries < 0 {
        return -1;
    }

    let mut chain_array: Vec<*mut HSPChain> = Vec::with_capacity(50);

    /* for each query */
    for first in core::slice::from_raw_parts_mut(saved, num_queries as usize) {
        /* create an array of pointer to chains */
        chain_array.clear();
        let mut chain: *mut HSPChain = *first;
        while !chain.is_null() {
            chain_array.push(chain);
            chain = (*chain).next;
        }

        if chain_array.len() > 1 {
            /* sort chains */
            qsort_array::<*mut HSPChain>(chain_array.as_mut_ptr(), chain_array.len(), |a, b| comp.unwrap()(a.cast(), b.cast()));

            /* create the list of chains in the new order */
            for pair in chain_array.windows(2) {
                (*pair[0]).next = pair[1];
            }
            (**chain_array.last().unwrap()).next = null_mut();

            *first = chain_array[0];
        }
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
    let tail: *mut HSPChain = (*chain).next;
    let mut head: *mut HSPChain = chain;
    let mut rescore: Boolean = FALSE;

    if chain.is_null() {
        return -1;
    }

    let mut prev = (&mut (*chain).hsps).as_mut().unwrap();

    while let Some(h) = &prev.next {
        /* if HSPs overlap on the query */
        if prev.hsp().query.end > h.hsp().query.offset {
            /* do a flat copy of the chain */
            let new_chain: *mut HSPChain = hsp_chain_new((*chain).context);
            (*new_chain).oid = (*chain).oid;
            (*new_chain).score = (*chain).score;
            (*new_chain).count = (*chain).count;
            (*new_chain).pair_conf = (*chain).pair_conf;
            (*new_chain).adapter = (*chain).adapter;
            (*new_chain).poly_a = (*chain).poly_a;

            /* new chain starts with h, the original chain ends on the previous HSP */
            (*new_chain).hsps = prev.next.take();

            /* add new chain to the list */
            (*head).next = new_chain;
            head = new_chain;

            rescore = TRUE;
            prev = (&mut (*new_chain).hsps).as_mut().unwrap();
        } else {
            prev = prev.next.as_mut().unwrap();
        }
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
pub unsafe fn s_finalize(
    mut saved_chains: CArray<*mut HSPChain>,
    results: *mut BlastMappingResults,
    query_info: *const BlastQueryInfo,
    query_blk: *const BLAST_SequenceBlk,
    score_opts: *const ScoringOptions,
    _is_paired: Boolean,
    cutoff_score: i32,
    cutoff_edit_dist: i32,
) -> i32 {
    let saved: *mut *mut HSPChain = saved_chains.as_mut_ptr();
    let mut query_idx: i32;
    let k_pair_bonus: i32 = 21;

    /* remove poor scoring chains and find chain multiplicity */
    if !getenv("MAPPER_NO_PRUNNING").is_some() {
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
    if getenv("MAPPER_NO_OVERLAPPED_HSP_MERGE").is_some() {
        query_idx = 0;
        while query_idx < (*query_info).num_queries {
            let mut chain: *mut HSPChain = *saved.offset(query_idx as isize);
            let query_len: i32;

            if chain.is_null() {
                query_idx += 1;
                continue;
            }

            query_len = (*query_info).contexts()[(*chain).context as usize].query_length;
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

    (*results).chain_array = Some(saved_chains);
    (*results).num_queries = (*query_info).num_queries;

    0
}

/// Perform post-run clean-ups
/// @param data The buffered data structure [in]
/// @param results The HSP results to propagate [in][out]
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_final(data: *mut c_void, mapping_results: *mut c_void) -> i32 {
    let spl_data = &mut *data.cast::<BlastHSPMapperData>();
    let params: &BlastHSPMapperParams = spl_data.params.as_deref().unwrap();
    let results: *mut BlastMappingResults = mapping_results.cast();

    debug_assert!(spl_data.saved_chains.is_some());

    if let Some(saved_chains) = spl_data.saved_chains.take() {
        s_finalize(
            saved_chains,
            results,
            spl_data.query_info,
            spl_data.query,
            &params.scoring_options,
            params.paired,
            params.cutoff_score,
            params.cutoff_edit_dist,
        );
    }

    0
}

/// A node representing an HSP for finding the best chain of HSPs for RNA-seq
#[derive(Clone, Copy)]
pub struct HSPNode {
    /// index of the entry in hsp_list
    pub hsp: usize,
    /// score for path that starts at this node
    pub best_score: i32,
    /// next node in the path
    pub path_next: Option<u32>,
}

/// Maximum number of top scoring HSP chains to report for a single read and
/// strand
pub const MAX_NUM_HSP_PATHS: i32 = 40;

/// A chain of HSPs aligning a spliced RNA-Seq read to a genome
#[derive(Default)]
pub struct HSPPath {
    /// array of chain starting nodes
    pub start: Vec<Option<u32>>,
    /// all chains in start have this cumulative score
    pub score: i32,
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
    if (*first).num_edits() > 0
        && (*first).edits()[((*first).num_edits() - 1) as usize].query_pos
            >= (*second).query.offset
        || (*second).num_edits() > 0
            && (*second).edits()[0].query_pos <= (*first).query.end
    {
        /* find nummer of  edits in both HSPs within the overlap and assign
        overlap to the HSP that has fewer edits */
        let mut num_first: i32 = 0;
        let mut num_second: i32 = 0;

        /* find number of edits */
        i = (*first).num_edits() - 1;
        while i >= 0 {
            let edits = (*first).edits();
            if edits[i as usize].query_pos < (*second).query.offset {
                break;
            }
            num_first += 1;
            i -= 1;
        }

        i = 0;
        while i < (*second).num_edits() {
            let edits = (*second).edits();
            if edits[i as usize].query_pos >= (*first).query.end {
                break;
            }
            num_second += 1;
            i += 1;
        }

        if num_first > num_second {
            while (*first).num_edits() > 0
                && (*first).edits()[((*first).num_edits() - 1) as usize].query_pos
                    >= (*second).query.offset
            {
                let edits = (*first).edits();
                let mut edge: u8 = (*first).mapping().right_edge;
                let num_edits: i32 = (*first).num_edits();
                let mut trim_by: i32;

                if edits[(num_edits - 1) as usize].query_pos >= (*first).query.end - 1 {
                    if edits[(num_edits - 1) as usize].subject_base != k_gap {
                        edge = (edge as i32 >> 2) as u8;
                        edge |= ((edits[(num_edits - 1) as usize].subject_base as i32) << 2) as u8;
                    }
                } else if edits[(num_edits - 1) as usize].query_pos == query_len - 2
                    && edits[(num_edits - 1) as usize].subject_base == k_gap
                {
                    edge = ((edge as i32) << 2 | *query.offset((query_len - 1) as isize) as i32) as u8;
                } else {
                    if edits[(num_edits - 1) as usize].subject_base != k_gap
                        && edits[(num_edits - 1) as usize].query_base != k_gap
                    {
                        edge = ((edits[(num_edits - 1) as usize].subject_base as i32) << 2
                            | *query
                                .offset((edits[(num_edits - 1) as usize].query_pos + 1) as isize)
                                as i32) as u8;
                    } else if edits[(num_edits - 1) as usize].subject_base == k_gap {
                        edge = ((*query
                            .offset((edits[(num_edits - 1) as usize].query_pos + 1) as isize)
                            as i32)
                            << 2
                            | *query
                                .offset((edits[(num_edits - 1) as usize].query_pos + 2) as isize)
                                as i32) as u8;
                    } else {
                        edge = ((edits[(num_edits - 1) as usize].subject_base as i32) << 2
                            | *query.offset(edits[(num_edits - 1) as usize].query_pos as isize)
                                as i32) as u8;
                    }
                }

                trim_by = (*first).query.end
                    - edits[(num_edits - 1) as usize].query_pos;
                /* if the edit is an insert in the genome, count genome bases
                when trimming the HSP */
                if edits[(num_edits - 1) as usize].query_base == k_gap {
                    trim_by += 1;
                    /* FIXME: use proper scores here */
                    s_trim_hsp(first, trim_by, FALSE, FALSE, -4, -4, -4, query);
                } else {
                    s_trim_hsp(first, trim_by, TRUE, FALSE, -4, -4, -4, query);
                }
                (*first).mapping_mut().right_edge = edge;
            }
        } else if num_second > num_first {
            while (*second).num_edits() > 0
                && (*second).edits()[0].query_pos < (*first).query.end
            {
                let edits = (*second).edits();
                let mut edge: u8 = (*second).mapping().left_edge;
                #[allow(unused_variables)] // as in the original
                let mut trim_by: i32;

                if edits[0].query_pos == 0 {
                    if edits[0].subject_base != k_gap {
                        edge = ((edge as i32) << 2) as u8;
                        edge |= edits[0].subject_base;
                    }
                } else if edits[0].query_pos == 1 && edits[0].subject_base == k_gap {
                    edge = ((edge as i32) << 2 | *query.add(0) as i32) as u8;
                } else {
                    edge = ((*query.offset((edits[0].query_pos - 1) as isize) as i32) << 2
                        | edits[0].subject_base as i32) as u8;

                    if edits[0].subject_base == k_gap {
                        edge = ((*query.offset((edits[0].query_pos - 2) as isize) as i32) << 2
                            | *query.offset((edits[0].query_pos - 1) as isize) as i32)
                            as u8;
                    }
                }

                trim_by = edits[0].query_pos - (*second).query.offset + 1;
                /* if the edit is an insert in the genome, count genome bases
                when trimming the HSP */
                if edits[0].query_base == k_gap {
                    trim_by += 1;
                    /* FIXME: use proper scores here */
                    s_trim_hsp(
                        second,
                        edits[0].query_pos - (*second).query.offset + 1,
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
                        edits[0].query_pos - (*second).query.offset + 1,
                        TRUE,
                        TRUE,
                        -4,
                        -4,
                        -4,
                        query,
                    );
                }
                (*second).mapping_mut().left_edge = edge;
            }
        } else {
            /* if the number of edits is the same we do not know how to
            divide the overlap */
            (*first).mapping_mut().right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
            (*second).mapping_mut().left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
            return 0;
        }
    }

    /* give up if there are gaps in the alignments or mismatches still left in
    the overlapping parts */
    if (*first).num_edits() > 0
        && (*first).edits()[((*first).num_edits() - 1) as usize].query_pos
            >= (*second).query.offset
        || (*second).num_edits() > 0
            && (*second).edits()[0].query_pos <= (*first).query.end
    {
        (*first).mapping_mut().right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*second).mapping_mut().left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        return 0;
    }

    /* recreate the subject sequence plus two bases on each side */
    overlap_len = (*first).query.end - (*second).query.offset;
    let mut subject: Vec<u8> = vec![0; (overlap_len + 4) as usize];

    /* FIXME: lef_edge and right_edge should be changed to subject_overhangs */
    subject[0] = (((*second).mapping().left_edge & 0xf) as i32 >> 2) as u8;
    subject[1] = (*second).mapping().left_edge & 3;
    subject[2..][..overlap_len as usize].copy_from_slice(core::slice::from_raw_parts(
        query.offset((*second).query.offset as isize),
        overlap_len as usize,
    ));

    subject[(2 + overlap_len) as usize] = (((*first).mapping().right_edge & 0xf) as i32 >> 2) as u8;
    subject[(2 + overlap_len + 1) as usize] = (*first).mapping().right_edge & 3;

    /* search for matching splice signals in the subject sequence */
    k = 0;
    while k < num_signals {
        i = 0;
        while i <= overlap_len && found == 0 {
            let seq: u8 = ((subject[i as usize] as i32) << 2
                | subject[(i + 1) as usize] as i32
                | (subject[(i + 2) as usize] as i32) << 6
                | (subject[(i + 3) as usize] as i32) << 4) as u8;

            /* if splice signals are found, update HSPs */
            if seq == signals[k as usize] {
                let mut d: i32 = (*first).query.end - ((*second).query.offset + i);
                (*first).query.end -= d;
                (*first).subject.end -= d;
                *(*first).gaps_mut().num_mut().last_mut().expect("the edit script is empty") -= d;
                (*first).score -= d;
                (*first).num_ident -= d;
                (*first).mapping_mut().right_edge = ((seq & 0xf0) as i32 >> 4) as u8;
                (*first).mapping_mut().right_edge |= MAPPER_SPLICE_SIGNAL as u8;

                d = i;
                (*second).query.offset += d;
                (*second).subject.offset += d;
                (*second).gaps_mut().num_mut()[0] -= d;
                (*second).score -= d;
                (*second).num_ident -= d;
                (*second).mapping_mut().left_edge = seq & 0xf;
                (*second).mapping_mut().left_edge |= MAPPER_SPLICE_SIGNAL as u8;

                debug_assert!(
                    (*first).gaps().size() > 1
                        || (*first).query.end - (*first).query.offset
                            == (*first).subject.end - (*first).subject.offset
                );

                debug_assert!(
                    (*second).gaps().size() > 1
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
        (*first).mapping_mut().right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*second).mapping_mut().left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
    }

    debug_assert!((*first).query.offset < (*first).query.end);
    debug_assert!((*second).query.offset < (*second).query.end);

    0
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
        || (*hsp).map_info.is_none()
        || (*hsp).mapping().subject_overhangs.is_none()
    {
        return -1;
    }

    /* length of the subject overgang sequence saved in the HSP */
    o_len = if is_left != 0 {
        (*hsp).overhangs().left_len
    } else {
        (*hsp).overhangs().right_len
    };
    /* subject sequence */
    let o_seq = if is_left != 0 { (*hsp).overhangs().left() } else { (*hsp).overhangs().right() };
    debug_assert!(!o_seq.is_empty());

    /* compressed subject sequence (needed for computig jumper edits) */
    let mut subject: Vec<u8> = vec![0; (o_len / 4 + 1) as usize];

    /* compress subject sequence  */
    k = 6;
    s = 0;
    i = 0;
    while i < o_len {
        subject[s as usize] |= ((o_seq[i as usize] as i32) << k) as u8;
        if k == 0 {
            s += 1;
            k = 8;
        }
        i += 1;
        k -= 2;
    }

    /* gap_align is needed in jumper alignment API calls, we only allocate
    fields that will be needed in these calls */
    let mut gap_align: Box<BlastGapAlignStruct> = Box::default();
    let jumper = gap_align.jumper.insert(jumper_gap_align_new(o_len * 2));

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
        o_seq.as_ptr().offset(subject_from as isize),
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
        &mut jumper.right_prelim_block,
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
        jumper_prelim_edit_block_add(&mut jumper.right_prelim_block, JUMPER_INSERTION as JumperOpType);

        query_ext_len += 1;
    }

    while subject_ext_len < subject_gap {
        jumper_prelim_edit_block_add(&mut jumper.right_prelim_block, JUMPER_DELETION as JumperOpType);

        subject_ext_len += 1;
    }
    debug_assert!(query_ext_len == query_gap);
    debug_assert!(subject_ext_len == subject_gap);

    /* update gap info in the HSP */
    let mut edit_script =
        jumper_prelim_edit_block_to_gap_edit_script(&jumper.left_prelim_block, &jumper.right_prelim_block);
    if edit_script.is_none() {
        return -1;
    }

    if is_left != 0 {
        (*hsp).gap_info = gap_edit_script_combine(&mut edit_script, &mut (*hsp).gap_info);
    } else {
        (*hsp).gap_info = gap_edit_script_combine(&mut (*hsp).gap_info, &mut edit_script);
        debug_assert!(edit_script.is_none());
    }
    debug_assert!((*hsp).gap_info.is_some());
    if (*hsp).gap_info.is_none() {
        return -1;
    }

    /* update jumper edits */
    gap_align.query_start = query_from;
    gap_align.query_stop = query_from + query_ext_len;
    gap_align.subject_start = subject_from;
    gap_align.subject_stop = subject_from + subject_ext_len;
    let mut edits = jumper_find_edits(query, subject.as_ptr(), &raw mut *gap_align);
    debug_assert!(edits.is_some());

    let info = (*hsp).mapping_mut();
    if is_left != 0 {
        info.edits = jumper_edits_block_combine(&mut edits, &mut info.edits);
    } else {
        info.edits = jumper_edits_block_combine(&mut info.edits, &mut edits);
        debug_assert!(edits.is_none());
    }
    debug_assert!(info.edits.is_some());
    if info.edits.is_none() {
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

    debug_assert!((*hsp).gap_info.is_some());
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

    if (*first).mapping().subject_overhangs.is_none()
        || (*first).overhangs().right.is_none()
        || (*second).mapping().subject_overhangs.is_none()
        || (*second).overhangs().left.is_none()
    {
        return -1;
    }

    /* number of query bases that fall between the HSPs */
    query_gap = (*second).query.offset - (*first).query.end;

    /* we do not have enough subject sequence saved (-1 because we allow up to
    one indel) */
    if query_gap > (*first).overhangs().right_len - 2
        || query_gap > (*second).overhangs().left_len - 2
    {
        return 0;
    }

    first_len = (*first).overhangs().right_len;
    second_len = (*second).overhangs().left_len;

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
                seq = (((*first).overhangs().right()[0] as i32) << 6
                    | ((*first).overhangs().right()[1] as i32) << 4)
                    as u8;
            } else if q == 1 {
                seq = ((*query.offset(((*first).query.end - 1) as isize) as i32) << 6
                    | ((*first).overhangs().right()[0] as i32) << 4)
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
            start = (*second).overhangs().left_len - 1 - query_gap - 2 - q;

            /* search for the splice signal at the end of intron;
            allow for up to 1 indel */
            i = MAX(start - 1, 0);
            while i <= MIN(start + 1, second_len - 2) {
                seq &= 0xf0;
                seq |= (((*second).overhangs().left()[i as usize] as i32) << 2
                    | (*second).overhangs().left()[(i + 1) as usize] as i32)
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
                        (*second).overhangs().left_len - 1,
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
                seq = (((*second).overhangs().left()[(second_len - 2) as usize]
                    as i32)
                    << 2
                    | (*second).overhangs().left()[(second_len - 1) as usize]
                        as i32) as u8;
            } else if q == 1 {
                seq = (((*second).overhangs().left()[(second_len - 1) as usize]
                    as i32)
                    << 2
                    | *query.offset((*second).query.offset as isize) as i32) as u8;
            } else if q > 1 {
                if (*second).num_edits() > 0
                    && (*second).edits()[0].query_pos < q - 2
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
                seq |= (((*first).overhangs().right()[i as usize] as i32) << 6
                    | ((*first).overhangs().right()[(i + 1) as usize] as i32) << 4)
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
        (*first).mapping_mut().right_edge = ((signal & 0xf0) as i32 >> 4) as u8;
        (*first).mapping_mut().right_edge |= MAPPER_SPLICE_SIGNAL as u8;
        (*second).mapping_mut().left_edge = signal & 0xf;
        (*second).mapping_mut().left_edge |= MAPPER_SPLICE_SIGNAL as u8;

        debug_assert!(
            (*first).gaps().size() > 1
                || (*first).query.end - (*first).query.offset
                    == (*first).subject.end - (*first).subject.offset
        );

        debug_assert!(
            (*second).gaps().size() > 1
                || (*second).query.end - (*second).query.offset
                    == (*second).subject.end - (*second).subject.offset
        );
    } else {
        (*first).mapping_mut().right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        (*second).mapping_mut().left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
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
pub unsafe fn s_intron_to_gap(h: &mut HSPContainer, query: *const u8, scoring_opts: *const ScoringOptions) -> i32 {
    let HSPContainer { hsp: Some(first), next: Some(next) } = h else { panic!("there is an intron between two HSPs") };
    let second = next.hsp_mut();

    s_trim_overlap(&raw mut **first, second, query);

    /* merge HSPs */
    let new_hsp: *mut BlastHSP = s_merge_hs_ps(&**first, second, query, scoring_opts);

    if !new_hsp.is_null() {
        /* replace the two processed HSPs with the combined one */
        let following = next.next.take();
        h.hsp = Some(Box::from_raw(new_hsp));
        h.next = following;
    } else {
        /* something went wrong with merging, use the initial HSPs */
        /* remove splice signal */
        first.mapping_mut().right_edge &= !MAPPER_SPLICE_SIGNAL as u8;
        second.mapping_mut().left_edge &= !MAPPER_SPLICE_SIGNAL as u8;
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
        let context: i32 = (*ch).first().context;
        let query: *mut u8 = (*query_blk)
            .sequence
            .offset((*query_info).contexts()[context as usize].query_offset as isize);
        let query_len: i32 = (*query_info).contexts()[context as usize].query_length;
        let mut h = (&mut (*ch).hsps).as_mut().unwrap();

        while let HSPContainer { hsp: Some(first), next: Some(next) } = &mut **h {
            let first: &mut BlastHSP = first;
            let second: &mut BlastHSP = next.hsp_mut();

            /* if not a spliced alignment, try merging HSPs into one */
            /* Introns are typically at least 30 bases long, and there can be
            a few unalined query bases. */
            if second.subject.offset - first.subject.end - (second.query.offset - first.query.end) < 30
                && second.subject.offset - first.subject.end < first.overhangs().right_len
            {
                /* this condition is needed to align unaligned query bases */

                s_trim_overlap(first, second, query);

                /* extend the first HSP to cover the gap between HSPs */
                if second.query.offset - first.query.end > 1 {
                    s_extend_alignment(
                        first,
                        query,
                        first.query.end,
                        second.query.offset - 1,
                        0,
                        second.subject.offset - 1 - first.subject.end,
                        scoring_opts,
                        FALSE,
                    );
                }

                /* merge HSPs */
                let new_hsp: *mut BlastHSP = s_merge_hs_ps(first, second, query, scoring_opts);

                if !new_hsp.is_null() {
                    /* replace the two processed HSPs with the combined one */
                    let following = next.next.take();
                    h.hsp = Some(Box::from_raw(new_hsp));
                    h.next = following;
                } else {
                    /* something went wrong with merging, use the initial
                    HSPs */
                    h = h.next.as_mut().unwrap();
                }
            } else {
                /* process overlap if found */
                let overlap = second.query.offset <= first.query.end && second.query.offset > first.query.offset;
                if overlap
                    || second.query.offset - first.query.end > 0
                        && second.query.offset - first.query.end < first.overhangs().right_len
                {
                    if overlap {
                        let mut consensus_only: Boolean = TRUE;
                        if first.score > 50 && second.score > 50 {
                            consensus_only = FALSE;
                        }

                        s_find_splice_junctions_for_overlaps(first, second, query, query_len, consensus_only);
                    } else {
                        s_find_splice_junctions_for_gap(first, second, query, query_len, scoring_opts);
                    }

                    if first.mapping().right_edge as i32 & MAPPER_SPLICE_SIGNAL == 0 {
                        s_trim_overlap(first, second, query);
                    }

                    /* if the intron is shorter than 30 bases, replace it with
                    deletion and merge HSPs */
                    if first.mapping().right_edge as i32 & MAPPER_SPLICE_SIGNAL != 0
                        && second.subject.offset - first.subject.end < 30
                    {
                        s_intron_to_gap(h, query, scoring_opts);
                    } else {
                        h = h.next.as_mut().unwrap();
                    }
                } else {
                    s_trim_overlap(first, second, query);

                    h = h.next.as_mut().unwrap();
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
pub unsafe fn s_find_best_path(
    nodes: &mut [HSPNode],
    hsps: &mut [Option<Box<BlastHSP>>],
    path: &mut HSPPath,
    oid: i32,
    is_spliced: Boolean,
    longest_intron: i32,
    cutoff_score: i32,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    scoring_opts: *const ScoringOptions,
) -> *mut HSPChain {
    let num = nodes.len();
    let mut best_score: i32 = 0;
    let k_max_intron_length: i32 = longest_intron;
    /* FIXME: use mismatch and/or gap extend penalty here */

    if num == 0 {
        return null_mut();
    }
    path.start.clear();
    path.score = 0;

    for i in (0..num).rev() {
        let hsp: &BlastHSP = hsps[nodes[i].hsp].as_deref().unwrap();
        let self_score: i32 = nodes[i].best_score;
        /* FIXME: the is_spliced condition is a hack */
        for k in i + 1..if is_spliced != 0 { num } else { 0 } {
            let newhsp: &BlastHSP = hsps[nodes[k].hsp].as_deref().unwrap();
            let overlap_cost: i32 = s_get_overlap_cost(newhsp, hsp, 4);
            let mut new_score: i32 = nodes[k].best_score + self_score - overlap_cost;

            /* FIXME: some of the conditions double others */
            let hsp_len: i32 = hsp.query.end - hsp.query.offset;
            let newhsp_len: i32 = newhsp.query.end - newhsp.query.offset;
            let overlap_len: i32 = MAX(
                MIN(hsp.query.end, newhsp.query.end) - MAX(hsp.query.offset, newhsp.query.offset),
                0,
            );

            let subj_overlap_len: i32 = MAX(
                MIN(hsp.subject.end, newhsp.subject.end)
                    - MAX(hsp.subject.offset, newhsp.subject.offset),
                0,
            );

            /* add next HSP to the chain only if hsp, newhsp aligns to the
            subject behind hsp, and score improves */
            if newhsp.query.offset > hsp.query.offset
                && newhsp.query.end > hsp.query.end
                && newhsp.subject.offset > hsp.subject.offset
                && newhsp.subject.end > hsp.subject.end
                && newhsp.subject.offset - hsp.subject.end < k_max_intron_length
                && (overlap_len as f64 / hsp_len as f64) < 0.75
                && (overlap_len as f64 / newhsp_len as f64) < 0.75
                && (subj_overlap_len as f64 / hsp_len as f64) < 0.75
                && (subj_overlap_len as f64 / newhsp_len as f64) < 0.75
            {
                /* FIXME: this condition may not be necessary */
                if newhsp.subject.offset - hsp.subject.end > 1 {
                    /* The function that finds splice signals modifies
                    HSPs, so we need to clone HSPs here. */
                    let mut hsp_copy = Some(Box::from_raw(blast_hsp_clone(hsp)));
                    let mut newhsp_copy = Some(Box::from_raw(blast_hsp_clone(newhsp)));

                    let chain: *mut HSPChain = hsp_chain_new(hsp.context);
                    let mut hc = hsp_container_new(&mut hsp_copy);
                    hc.next = Some(hsp_container_new(&mut newhsp_copy));
                    (*chain).hsps = Some(hc);

                    s_find_splice_junctions(chain, query_blk, query_info, scoring_opts);

                    /* update score: add the difference between sum of
                    two HSP scores minus overalp and the new score
                    for the merged HSP */
                    new_score += (*chain).score + overlap_cost - (newhsp.score + self_score);

                    hsp_chain_free(chain);
                } else if newhsp.query.offset - hsp.query.end == 1 {
                    /* FIXME: this is a temporary hack, we need to increase
                    the score of combining two HSP into one with a
                    mismatch so that it is scored the same as the one with
                    splice signal */
                    new_score += 1;
                } else {
                    new_score = 0;
                }

                if new_score > nodes[i].best_score {
                    nodes[i].best_score = new_score;
                    nodes[i].path_next = Some(k as u32);
                }
            }
        }

        /* we want to return all top scoring hits, so we save all paths with
        top score */
        if nodes[i].best_score == best_score {
            if path.start.len() < MAX_NUM_HSP_PATHS as usize {
                path.start.push(Some(i as u32));
            }
        } else if nodes[i].best_score > best_score {
            best_score = nodes[i].best_score;
            path.start.clear();
            path.start.push(Some(i as u32));
        }
    }
    debug_assert!(!path.start.is_empty());
    path.score = nodes[path.start[0].unwrap() as usize].best_score;

    /* Find if any paths share an HSP and remove the one with the larger index.
    Doing this at the end ensures that we find optimal path in terms of
    score and/or HSP positions. */
    let along = |start: Option<u32>| core::iter::successors(start, |&node| nodes[node as usize].path_next);
    for i in 0..path.start.len() - 1 {
        for k in i + 1..path.start.len() {
            if along(path.start[i]).any(|node_i| along(path.start[k]).any(|node_k| node_i == node_k)) {
                path.start[k] = None;
            }
        }
    }

    /* conver from HSPPath to HSPChain structure */
    let mut retval: *mut HSPChain = null_mut();
    let mut ch: *mut *mut HSPChain = &raw mut retval;
    for (i, &start) in path.start.iter().enumerate() {
        let Some(start) = start else {
            continue;
        };

        /* the first one is always returned */
        if i > 0 && path.score < cutoff_score {
            continue;
        }

        let new = hsp_chain_new(hsps[nodes[start as usize].hsp].as_ref().unwrap().context);
        (*new).oid = oid;
        (*new).score = path.score;
        let mut hc = &mut (*new).hsps;
        for node in along(Some(start)) {
            hc = &mut hc.insert(hsp_container_new(&mut hsps[nodes[node as usize].hsp])).next;
        }
        *ch = new;
        ch = &raw mut (*new).next;
    }

    debug_assert!(s_test_chains(retval) != 0);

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
    debug_assert!(!chain.is_null());
    debug_assert!(subj_pos >= 0);
    if chain.is_null() || subj_pos < 0 {
        return 0;
    }

    let chain = &mut *chain;
    let query: *mut u8 = (*query_blk)
        .sequence
        .offset((*query_info).contexts()[chain.context as usize].query_offset as isize);

    /* first remove HSPs that are fully below the subject position */
    while let Some(mut h) = chain.hsps.take_if(|h| h.hsp().subject.end < subj_pos) {
        chain.score -= h.hsp().score;
        chain.hsps = h.next.take();
    }
    let Some(h) = chain.hsps.as_deref_mut() else {
        return -1;
    };
    let hsp = h.hsp_mut();

    /* if all remaning HSPs are above the subject position, then exit */
    if hsp.subject.offset >= subj_pos {
        return 0;
    }

    /* otherwise move HSP start positions */
    let num_left: i32 = subj_pos - hsp.subject.offset;
    debug_assert!(num_left > 0 && num_left <= hsp.subject.end - hsp.subject.offset);

    let old_score: i32 = hsp.score;
    s_trim_hsp(hsp, num_left, FALSE, TRUE, mismatch_score, gap_open_score, gap_extend_score, query);

    /* update chain score */
    chain.score -= old_score - hsp.score;

    /* remove splice signals and exon flags */
    hsp.mapping_mut().left_edge &= (0xff ^ MAPPER_SPLICE_SIGNAL) as u8;
    hsp.mapping_mut().left_edge &= (0xff ^ MAPPER_EXON) as u8;

    /* check whether the HSP is contained within the next one and remove it
    if it is */
    let offset = hsp.query.offset;
    if h.next.as_ref().is_some_and(|next| offset >= next.hsp().query.offset) {
        let next = h.next.take();
        chain.hsps = next;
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
    debug_assert!(!chain.is_null());
    debug_assert!(subj_pos >= 0);
    if chain.is_null() || subj_pos <= 0 || query_blk.is_null() || query_info.is_null() {
        return -1;
    }

    let chain = &mut *chain;
    let query: *mut u8 = (*query_blk)
        .sequence
        .offset((*query_info).contexts()[chain.context as usize].query_offset as isize);

    /* first remove HSPs that are full above the subject position */
    let mut h = chain.hsps.as_mut().unwrap();
    while h.next.as_ref().is_some_and(|next| next.hsp().subject.end < subj_pos) {
        h = h.next.as_mut().unwrap();
    }

    if h.next.as_ref().is_some_and(|next| next.hsp().subject.offset < subj_pos) {
        h = h.next.as_mut().unwrap();
    }

    /* update chain score */
    while let Some(mut hc) = h.next.take() {
        chain.score -= hc.hsp().score;
        h.next = hc.next.take();
    }

    /* if all remaning HSPs are below the subject position, exit */
    let hsp = h.hsp_mut();
    if hsp.subject.end <= subj_pos {
        return 0;
    }

    /* otheriwse move HSP end positions */
    let num_left: i32 = hsp.subject.end - subj_pos;
    debug_assert!(num_left > 0 && num_left <= hsp.subject.end - hsp.subject.offset);

    let old_score: i32 = hsp.score;
    s_trim_hsp(hsp, num_left, FALSE, FALSE, mismatch_score, gap_open_score, gap_extend_score, query);

    /* update chain score */
    chain.score -= old_score - hsp.score;

    /* remove splice signals and exon flags */
    hsp.mapping_mut().right_edge &= (0xff ^ MAPPER_SPLICE_SIGNAL) as u8;
    hsp.mapping_mut().right_edge &= (0xff ^ MAPPER_EXON) as u8;

    /* check whether the HSP, which is the last one now, is contained within
    the one before and remove it if it is */
    let mut hc = chain.hsps.as_mut().unwrap();
    while hc.next.as_ref().is_some_and(|next| next.next.is_some()) {
        hc = hc.next.as_mut().unwrap();
    }
    let end = hc.hsp().query.end;
    if let Some(h) = hc.next.take_if(|h| end >= h.hsp().query.end) {
        chain.score -= h.hsp().score;
    }

    0
}

/// Find optimal pairs
pub unsafe fn s_find_best_pairs(
    first_list: *mut *mut HSPChain,
    second_list: *mut *mut HSPChain,
    min_score: i32,
    pair_info_ptr: &mut Vec<Pairinfo>,
    is_spliced: Boolean,
    scoring_options: *const ScoringOptions,
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> Boolean {
    let mut first: *mut HSPChain;
    let mut second: *mut HSPChain;
    let pair_info: &mut Vec<Pairinfo> = pair_info_ptr;
    let conv_bonus: i32 = 0;
    let mut found: Boolean = FALSE;
    let k_max_insert_size: i32 = if is_spliced != 0 {
        MAGICBLAST_MAX_INSERT_SIZE_SPLICED
    } else {
        MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED
    };

    /* iterate over all pairs of HSP chains for the first and second read of
    the pair and collect pair information */
    pair_info.clear();
    first = *first_list;
    while !first.is_null() {
        second = *second_list;
        while !second.is_null() {
            let first_frame: i16 = (*first).first().query.frame;
            let second_frame: i16 = (*second).first().query.frame;

            /* collect pair information */
            let mut info = Pairinfo {
                first,
                second,
                distance: 0,
                conf: PAIR_PARALLEL,
                score: (*first).score + (*second).score,
                trim_first: 0,
                trim_second: 0,
                valid_pair: FALSE,
            };

            /* if the chains align on the opposite strands */
            debug_assert!(first_frame != 0 && second_frame != 0);
            if SIGN(first_frame as i32) != SIGN(second_frame as i32) {
                let mut plus: *mut HSPChain = null_mut();
                let mut minus: *mut HSPChain = null_mut();
                let plus_start: i32;
                let minus_start: i32;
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
                plus_start = (*plus).first().subject.offset;
                minus_start = (*minus).last().subject.end;

                /* this is also fragment length */
                distance = minus_start - plus_start;
                info.distance = distance;

                /* distance > 0 indicates a convergent pair (typical) */
                if distance > 0 && distance < k_max_insert_size {
                    let plus_end: i32;
                    let minus_end: i32;
                    plus_end = (*plus).last().subject.end;
                    minus_end = (*minus).first().subject.offset;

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
                            info.score -= plus_end - minus_start;

                            /* Mark which chain and up to what subject location
                            needs to be trimmed. We cannot trim here,
                            because pair_info holds poiners to chains that
                            may be part of better pairs */
                            if plus == info.first {
                                info.trim_first = minus_start;
                            } else {
                                info.trim_second = minus_start;
                            }
                        }

                        /* check the 5' (left) side doe the fragment */
                        if minus_end < plus_start {
                            debug_assert!(plus_start - minus_end > 0);

                            info.score -= plus_start - minus_end;

                            if minus == info.first {
                                info.trim_first = plus_start;
                            } else {
                                info.trim_second = plus_start;
                            }
                        }
                    }

                    info.conf = PAIR_CONVERGENT;

                    /* add a bonus for convergent pairs; because they are more
                    common we prefer them over different configurations
                    with a sligntly better score */
                    info.score += conv_bonus;
                } else {
                    info.conf = PAIR_DIVERGENT;
                }

                /* skip pairs with a score smaller than one found for a
                different subject */
                if info.score < min_score {
                    second = (*second).next;
                    continue;
                }

                pair_info.push(info);
            } else {
                /* for read pairs aligned in the same direction */
                info.conf = PAIR_PARALLEL;
                info.score -= 1;
                pair_info.push(info);
            }
            second = (*second).next;
        }
        first = (*first).next;
    }

    if !pair_info.is_empty() {
        let num_pairs = pair_info.len();
        let mut i: usize;
        let best_score: i32 = pair_info[0].score;
        let margin: i32 = 5;
        let mut ch: *mut HSPChain = null_mut();
        let mut convergent_found: Boolean = FALSE;

        /* sort pair information by score, configuration distance */
        qsort_array::<Pairinfo>(pair_info.as_mut_ptr(), num_pairs, |a, b| s_compare_pairs(a.cast(), b.cast()));

        /* iterate over pair information and collect pairs */
        i = 0;
        while i < num_pairs {
            let f: *mut HSPChain = pair_info[i].first;
            let s: *mut HSPChain = pair_info[i].second;

            /* skip pairs with chains already used in other pairs
            and other configurations when convergent one was found */
            if !(*pair_info[i].first).pair.is_null()
                || !(*pair_info[i].second).pair.is_null()
                || convergent_found != 0 && pair_info[i].conf != PAIR_CONVERGENT
            {
                i += 1;
                continue;
            }

            if pair_info[i].conf == PAIR_CONVERGENT {
                convergent_found = TRUE;
            }

            /* skip pairs with scores significantly smaller than the best one
            found */
            if best_score - pair_info[i].score > margin {
                break;
            }

            /* link chains as a pair */
            (*f).pair = s;
            (*s).pair = f;
            (*s).pair_conf = pair_info[i].conf as u8;
            (*f).pair_conf = (*s).pair_conf;
            pair_info[i].valid_pair = TRUE;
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
                && (pair_info[i].first != ch
                    || (*pair_info[i].second).pair.is_null()
                    || pair_info[i].conf != PAIR_CONVERGENT
                    || best_score - pair_info[i].score > margin)
            {
                i += 1;
            }
            if i >= num_pairs {
                ch = (*ch).next;
                continue;
            }
            debug_assert!(!(*pair_info[i].second).pair.is_null());

            pair = clone_chain(pair_info[i].second);
            debug_assert!(!pair.is_null());
            debug_assert!(s_test_chains(pair) != 0);
            pair_info[i].second = pair;
            (*ch).pair = pair;
            (*pair).pair = ch;
            (*pair).pair_conf = pair_info[i].conf as u8;
            (*ch).pair_conf = (*pair).pair_conf;
            pair_info[i].valid_pair = TRUE;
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
                && (pair_info[i].second != ch
                    || (*pair_info[i].first).pair.is_null()
                    || pair_info[i].conf != PAIR_CONVERGENT
                    || best_score - pair_info[i].score > margin)
            {
                i += 1;
            }
            if i >= num_pairs {
                ch = (*ch).next;
                continue;
            }
            debug_assert!(!(*pair_info[i].first).pair.is_null());

            pair = clone_chain(pair_info[i].first);
            debug_assert!(!pair.is_null());
            debug_assert!(s_test_chains(pair) != 0);
            pair_info[i].first = pair;
            (*ch).pair = pair;
            (*pair).pair = ch;
            (*pair).pair_conf = pair_info[i].conf as u8;
            (*ch).pair_conf = (*pair).pair_conf;
            pair_info[i].valid_pair = TRUE;
            hsp_chain_list_insert(first_list, &raw mut pair, 0, -1, FALSE);
            ch = (*ch).next;
        }

        /* trim the alignments that overextend beyond the pair */
        i = 0;
        while i < num_pairs {
            if pair_info[i].valid_pair == 0
                || (*pair_info[i].first).pair.is_null()
                || (*pair_info[i].second).pair.is_null()
            {
                i += 1;
                continue;
            }

            /* trim the first chain if its end goes beyond the start of
            second on the subject */
            if pair_info[i].trim_first > 0 {
                if (*pair_info[i].first).first().query.frame > 0 {
                    s_trim_chain_end_to_subj_pos(
                        pair_info[i].first,
                        pair_info[i].trim_first,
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
                        pair_info[i].first,
                        pair_info[i].trim_first,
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
            if pair_info[i].trim_second > 0 {
                if (*pair_info[i].second).first().query.frame > 0 {
                    s_trim_chain_end_to_subj_pos(
                        pair_info[i].second,
                        pair_info[i].trim_second,
                        (*scoring_options).penalty,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        query_blk,
                        query_info,
                    );
                } else {
                    s_trim_chain_start_to_subj_pos(
                        pair_info[i].second,
                        pair_info[i].trim_second,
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
    let saved: &[*mut HSPChain] = (&(*spl_data).saved_chains).as_deref().unwrap();
    let mut retval: *mut HSPChain = null_mut();
    let mut last: *mut HSPChain = core::ptr::null_mut();
    let mut i: i32;

    i = 0;
    while i < (*query_info).num_queries {
        let mut chain: *mut HSPChain = saved[i as usize];
        while !chain.is_null() {
            if (*chain).oid != oid {
                chain = (*chain).next;
                continue;
            }

            if (*chain).score < 30 {
                chain = (*chain).next;
                continue;
            }

            if (*chain).first().query.offset > word_size
                || (*query_info).contexts()[(*chain).last().context as usize].query_length
                    - (*chain).last().query.end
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
    hsp_list: *mut BlastHSPList,
) -> i32 {
    let spl_data = &mut *data.cast::<BlastHSPMapperData>();
    let params: &BlastHSPMapperParams = spl_data.params.as_deref().unwrap();
    let scoring_opts: *const ScoringOptions = &params.scoring_options;
    let is_spliced: Boolean = params.splice;
    let k_longest_intron: i32 = params.longest_intron;
    let mut cutoff_score: i32 = params.cutoff_score;
    let cutoff_score_fun: [i32; 2] = params.cutoff_score_fun;
    let cutoff_edit_dist: i32 = params.cutoff_edit_dist;
    let query_blk: *mut BLAST_SequenceBlk = spl_data.query;
    let query_info: *mut BlastQueryInfo = spl_data.query_info;
    let k_default_max_hsps: usize = 1000;
    let mut i: usize;

    let mut chain_array: [*mut HSPChain; 2] = [null_mut(); 2];
    let mut first: *mut HSPChain = null_mut();
    let mut second: *mut HSPChain = null_mut();
    /* the score bonus needs to include exon pars that were to short to be
    aligned (at either end of the chain) */
    let k_pair_bonus: i32 = if is_spliced != 0 { 21 } else { 5 };

    if hsp_list.is_null() {
        return 0;
    }

    let saved_chains: *mut *mut HSPChain = spl_data.saved_chains.as_mut().unwrap().as_mut_ptr();
    let mut nodes: Vec<HSPNode> = Vec::with_capacity(k_default_max_hsps);
    let mut pair_workspace: Vec<Pairinfo> = Vec::with_capacity(40);
    let mut path = HSPPath { start: Vec::with_capacity(MAX_NUM_HSP_PATHS as usize), score: 0 };

    let oid: i32 = (*hsp_list).oid;
    let hsp_array: *mut *mut BlastHSP = (*hsp_list).hsps_ptr();
    let hspcnt: usize = (*hsp_list).hspcnt as usize;

    /* sort HSPs by query context and subject position for spliced aligments */
    if is_spliced != 0 {
        qsort_array::<*mut BlastHSP>(hsp_array, hspcnt, |a, b| s_compare_hs_ps_by_context_subject_offset(a.cast(), b.cast()));
    } else {
        /* for non spliced alignments, sort HSPs by query context and score */
        qsort_array::<*mut BlastHSP>(hsp_array, hspcnt, |a, b| s_compare_hs_ps_by_context_score(a.cast(), b.cast()));
    }

    let hsps: &mut [Option<Box<BlastHSP>>] = (*hsp_list).hsps_mut();
    i = 0;
    while i < hspcnt {
        let mut context: i32 = hsps[i].as_ref().unwrap().context;
        /* is this query the first segment of a pair */
        let has_pair: Boolean = ((*query_info).contexts()[context as usize].segment_flags
            == eFirstSegment as i32) as Boolean;
        let query_idx: i32 = context / NUM_STRANDS;
        let first_context: i32 = query_idx * NUM_STRANDS;
        let context_next_fragment: i32 =
            if has_pair != 0 { (query_idx + 2) * NUM_STRANDS } else { (query_idx + 1) * NUM_STRANDS };

        let mut new_chains: *mut HSPChain = null_mut();

        /* iterate over contexts that belong to a read pair */
        while i < hspcnt && hsps[i].as_ref().unwrap().context < context_next_fragment {
            nodes.clear();
            context = hsps[i].as_ref().unwrap().context;

            /* collect HSPs for the current context */
            while i < hspcnt && hsps[i].as_ref().unwrap().context == context {
                /* Overlapping portions of two consecutive subject chunks
                may produce two HSPs representing the same alignment. We
                drop one of them here (assuming the HSPs for the same
                context are sorted by score or subject position). */
                let hsp = hsps[i].as_ref().unwrap();
                if nodes.last().is_none_or(|last| {
                    let h = hsps[last.hsp].as_ref().unwrap();
                    hsp.context != h.context || hsp.subject.offset != h.subject.offset || hsp.score != h.score
                }) {
                    /* For non-spliced mapping we are only interested in
                    the best scoring whole HSPs. HSPs are sorted by
                    score and those that map to many places are not good
                    so the node array does not need to be extended. */
                    if nodes.len() >= k_default_max_hsps && is_spliced == 0 {
                        break;
                    }

                    nodes.push(HSPNode { hsp: i, best_score: hsp.score, path_next: None });
                }
                i += 1;
            }

            /* find cutoff score for the query */
            if cutoff_score_fun[1] != 0 {
                let query_len: i32 = (*query_info).contexts()[context as usize].query_length;
                cutoff_score = (cutoff_score_fun[0] + cutoff_score_fun[1] * query_len) / 100;
            } else if params.cutoff_score == 0 {
                cutoff_score =
                    get_cutoff_score((*query_info).contexts()[context as usize].query_length);
            }

            /* find the best scoring chain of HSPs that align to exons
            parts of the query and the subject */
            new_chains = s_find_best_path(
                &mut nodes,
                hsps,
                &mut path,
                oid,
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
            while i < hspcnt && hsps[i].as_ref().unwrap().context == context {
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
                &mut pair_workspace,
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
    blast_hsp_list_free(hsp_list);

    0
}

/// Free the writer
/// @param writer The writer to free [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_hsp_mapper_free(writer: *mut BlastHSPWriter) -> *mut BlastHSPWriter {
    free_box((*writer).data.cast::<BlastHSPMapperData>());
    free_box(writer);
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
    let params: Box<BlastHSPMapperParams> = Box::from_raw(params.cast());

    Box::into_raw(Box::new(BlastHSPWriter {
        /* fill up the function pointers */
        init_fn_ptr: Some(s_blast_hsp_mapper_paired_init),
        final_fn_ptr: Some(s_blast_hsp_mapper_final),
        free_fn_ptr: Some(s_blast_hsp_mapper_free),
        run_fn_ptr: Some(s_blast_hsp_mapper_spliced_paired_run),
        /* allocate for data structure */
        data: Box::into_raw(Box::new(BlastHSPMapperData { params: Some(params), query, query_info, saved_chains: None }))
            .cast(),
    }))
}

/// The following are exported functions to be used by APP
pub unsafe extern "C-unwind" fn blast_hsp_mapper_params_new(
    hit_options: *const BlastHitSavingOptions,
    scoring_options: *const BlastScoringOptions,
) -> Option<Box<BlastHSPMapperParams>> {
    if hit_options.is_null() {
        return None;
    }

    let mut retval: Box<BlastHSPMapperParams> = Box::new(core::mem::zeroed());
    retval.hitlist_size = MAX((*hit_options).hitlist_size, 10);
    retval.paired = (*hit_options).paired;
    retval.splice = (*hit_options).splice;
    retval.longest_intron = (*hit_options).longest_intron;
    retval.cutoff_score = (*hit_options).cutoff_score;
    retval.cutoff_score_fun[0] = (*hit_options).cutoff_score_fun[0];
    retval.cutoff_score_fun[1] = (*hit_options).cutoff_score_fun[1];
    retval.cutoff_edit_dist = (*hit_options).max_edit_distance;
    retval.program = (*hit_options).program_number;
    retval.scoring_options.reward = (*scoring_options).reward as i32;
    retval.scoring_options.penalty = (*scoring_options).penalty as i32;
    retval.scoring_options.gap_open = -(*scoring_options).gap_open;
    retval.scoring_options.gap_extend = -(*scoring_options).gap_extend;
    retval.scoring_options.no_splice_signal = -2;
    Some(retval)
}

/// WriterInfo to create a default writer: the collecter
/// @param params The collector parameters.
/// @return pointer to WriterInfo
pub unsafe extern "C-unwind" fn blast_hsp_mapper_info_new(params: Option<Box<BlastHSPMapperParams>>) -> *mut BlastHSPWriterInfo {
    Box::into_raw(Box::new(BlastHSPWriterInfo {
        new_fn_ptr: Some(s_blast_hsp_mapper_paired_new),
        params: params.map_or(null_mut(), |params| Box::into_raw(params).cast()),
    }))
}
