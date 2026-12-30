//! Port of `include/algo/blast/core/link_hsps.h` and `src/algo/blast/core/link_hsps.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, malloc, memcpy, memset, qsort};
use crate::algo::blast::core::blast_def::{CODON_LENGTH, NUM_FRAMES, NUM_STRANDS, sfree};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, blast_hsp_list_adjust_odd_blastn_scores, blast_hsp_list_get_evalues, blast_hsp_list_sort_by_score, score_compare_hs_ps};
use crate::algo::blast::core::blast_parameters::BlastLinkHSPParameters;
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_query_is_nucleotide, blast_query_is_translated, blast_subject_is_translated, eBlastTypeBlastx, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastx};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_KarlinBlk, blast_gap_decay_divisor, blast_large_gap_sum_e, blast_small_gap_sum_e, blast_uneven_gap_sum_e};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, MAX, MIN, SIGN, TRUE};
use ncbi_toolkit::c_compat::pre_inc;

// ===== src/algo/blast/core/link_hsps.c =====

/// Describes the method for ordering HSPs. Note that these values
///  are used to index an array, so their values must linearly increase
pub type ELinkOrderingMethod = u32;
/// favor small gaps when linking an HSP
pub const eLinkSmallGaps: ELinkOrderingMethod = 0;
/// favor large gaps when linking an HSP
pub const eLinkLargeGaps: ELinkOrderingMethod = 1;
/// number of methods (last in list)
pub const eOrderingMethods: ELinkOrderingMethod = 2;

/// The following structure is used in "link_hsps" to decide between
/// two different "gapping" models.  Here link is used to hook up
/// a chain of HSP's, num is the number of links, and sum is the sum score.
/// Once the best gapping model has been found, this information is
/// transferred up to the LinkHSPStruct.  This structure should not be
/// used outside of the function Blast_EvenGapLinkHSPs.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPLink {
    /// Best
    /// choice of HSP to link with
    pub link: [*mut LinkHSPStruct; eOrderingMethods as usize],
    /// number of HSP in the ordering.
    pub num: [i16; eOrderingMethods as usize],
    /// Sum-Score of HSP.
    pub sum: [i32; eOrderingMethods as usize],
    /// Sum-Score of HSP,
    /// multiplied by the appropriate Lambda.
    pub xsum: [f64; eOrderingMethods as usize],
    /// Has the link been changed since previous access?
    pub changed: i32,
}

/// Structure containing all information internal to the process of linking
/// HSPs.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkHSPStruct {
    /// Specific HSP this structure corresponds to
    pub hsp: *mut BlastHSP,
    /// Previous HSP in a set, if any
    pub prev: *mut LinkHSPStruct,
    /// Next HSP in a set, if any
    pub next: *mut LinkHSPStruct,
    /// Auxiliary structure for keeping track of sum
    /// scores, etc.
    pub hsp_link: BlastHSPLink,
    /// Is this HSp part of a linked set?
    pub linked_set: Boolean,
    /// If TRUE, this HSP starts a chain along the
    /// "link" pointer.
    pub start_of_chain: Boolean,
    /// Where this HSP is linked to?
    pub linked_to: i32,
    /// Normalized score of a set of HSPs
    pub xsum: f64,
    /// Which method (max or
    /// no max for gaps) was
    /// used for linking HSPs?
    pub ordering_method: ELinkOrderingMethod,
    /// Start of trimmed hsp in query
    pub q_offset_trim: i32,
    /// End of trimmed HSP in query
    pub q_end_trim: i32,
    /// Start of trimmed hsp in subject
    pub s_offset_trim: i32,
    /// End of trimmed HSP in subject
    pub s_end_trim: i32,
}

/// The helper array contains the info used frequently in the inner
/// for loops of the HSP linking algorithm.
/// One array of helpers will be allocated for each thread.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LinkHelpStruct {
    /// The HSP to which the info belongs
    pub ptr: *mut LinkHSPStruct,
    /// query start of trimmed HSP
    pub q_off_trim: i32,
    /// subject start of trimmed HSP
    pub s_off_trim: i32,
    /// raw score of linked set containing HSP(?)
    pub sum: [i32; eOrderingMethods as usize],
    /// threshold for stopping link attempts (?)
    pub maxsum1: i32,
    /// offset into array of HelpStructs containing
    /// HSP with higher score, used in bailout
    /// calculations
    pub next_larger: i32,
}

/// Callback used by qsort to sort a list of HSPs, encapsulated in
///  LinkHSPStruct structures, in order of increasing query start offset.
///  The subject start offset of HSPs is used as a tiebreaker, and no HSPs
///  may be NULL.
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_fwd_compare_hs_ps(v1: *const c_void, v2: *const c_void) -> i32 {
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();

    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    if (*h1).context < (*h2).context {
        return -1;
    }
    if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return -1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return 1;
    }
    /* Necessary in case both HSP's have the same query offset. */
    if (*h1).subject.offset < (*h2).subject.offset {
        return -1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return 1;
    }

    0
}

/// Like s_FwdCompareHSPs, except with additional logic to
///  distinguish HSPs that lie within different strands of
///  a single translated query sequence
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_fwd_compare_hs_ps_transl(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;
    let context1: i32;
    let context2: i32;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    context1 = (*h1).context / (NUM_FRAMES / 2);
    context2 = (*h2).context / (NUM_FRAMES / 2);

    if context1 < context2 {
        return -1;
    } else if context1 > context2 {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return -1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return 1;
    }
    /* Necessary in case both HSP's have the same query offset. */
    if (*h1).subject.offset < (*h2).subject.offset {
        return -1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return 1;
    }

    0
}

/// Callback used by qsort to sort a list of HSPs (encapsulated in
///  LinkHSPStruct structures) in order of decreasing query start offset.
///  The subject start offset of HSPs is used as a tiebreaker, and no HSPs
///  may be NULL
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_rev_compare_hs_ps(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    if (*h1).context < (*h2).context {
        return -1;
    } else if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return 1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return -1;
    }
    /* Necessary in case both HSP's have the same query offset. */
    if (*h1).subject.offset < (*h2).subject.offset {
        return 1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return -1;
    }
    0
}

/// Like s_RevCompareHSPs, except with additional logic to
///  distinguish HSPs that lie within different strands of
///  a single translated query sequence
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_rev_compare_hs_ps_transl(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;
    let context1: i32;
    let context2: i32;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    context1 = (*h1).context / (NUM_FRAMES / 2);
    context2 = (*h2).context / (NUM_FRAMES / 2);

    if context1 < context2 {
        return -1;
    } else if context1 > context2 {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return 1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return -1;
    }
    /* Necessary in case both HSP's have the same query offset. */
    if (*h1).subject.offset < (*h2).subject.offset {
        return 1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return -1;
    }
    0
}

/// Callback used by qsort to sort a list of HSPs (encapsulated in
///  LinkHSPStruct structures) in order of decreasing query start offset
///  (suitable for use with tblastn). HSPs are first separated by frame
///  of a translated subject sequence, and tiebreaking is by decreasing
///  query end offset, then subject start offset, then subject end offset.
///  HSPs may not be NULL
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_rev_compare_hs_ps_tbn(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    if (*h1).context < (*h2).context {
        return -1;
    } else if (*h1).context > (*h2).context {
        return 1;
    }

    if SIGN((*h1).subject.frame as i32) != SIGN((*h2).subject.frame as i32) {
        if (*h1).subject.frame > (*h2).subject.frame {
            return 1;
        } else {
            return -1;
        }
    }

    if (*h1).query.offset < (*h2).query.offset {
        return 1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return -1;
    }
    if (*h1).query.end < (*h2).query.end {
        return 1;
    }
    if (*h1).query.end > (*h2).query.end {
        return -1;
    }
    if (*h1).subject.offset < (*h2).subject.offset {
        return 1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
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

/// Callback used by qsort to sort a list of HSPs (encapsulated in
///  LinkHSPStruct structures) in order of decreasing query start offset
///  (suitable for use with tblastx). HSPs are first separated by frame
///  of a translated query sequence and then by frame of a translated
///  subject sequence. Tiebreaking is by decreasing query end offset,
///  then subject start offset, then subject end offset. HSPs may not be NULL
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_rev_compare_hs_ps_tbx(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut LinkHSPStruct;
    let hp2: *mut *mut LinkHSPStruct;
    let context1: i32;
    let context2: i32;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = (**hp1).hsp;
    h2 = (**hp2).hsp;

    context1 = (*h1).context / (NUM_FRAMES / 2);
    context2 = (*h2).context / (NUM_FRAMES / 2);

    if context1 < context2 {
        return -1;
    } else if context1 > context2 {
        return 1;
    }

    if SIGN((*h1).subject.frame as i32) != SIGN((*h2).subject.frame as i32) {
        if (*h1).subject.frame > (*h2).subject.frame {
            return 1;
        } else {
            return -1;
        }
    }

    if (*h1).query.offset < (*h2).query.offset {
        return 1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return -1;
    }
    if (*h1).query.end < (*h2).query.end {
        return 1;
    }
    if (*h1).query.end > (*h2).query.end {
        return -1;
    }
    if (*h1).subject.offset < (*h2).subject.offset {
        return 1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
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

/// Initialize a LinkHSPStruct
/// @param lhsp Pointer to struct to initialize. If NULL, struct gets
///              allocated and then initialized [in/modified]
/// @return Pointer to initialized struct
pub unsafe extern "C-unwind" fn s_link_hsp_struct_reset(mut lhsp: *mut LinkHSPStruct) -> *mut LinkHSPStruct {
    let hsp: *mut BlastHSP;

    if lhsp.is_null() {
        lhsp = calloc(1, size_of::<LinkHSPStruct>()).cast();
        (*lhsp).hsp = calloc(1, size_of::<BlastHSP>()).cast();
    } else {
        if (*lhsp).hsp.is_null() {
            hsp = calloc(1, size_of::<BlastHSP>()).cast();
        } else {
            hsp = (*lhsp).hsp;
            memset(hsp.cast(), 0, size_of::<BlastHSP>());
        }
        memset(lhsp.cast(), 0, size_of::<LinkHSPStruct>());
        (*lhsp).hsp = hsp;
    }
    lhsp
}

/// Perform even gap linking on a list of HSPs
/// @param program_number The blast program that generated the HSPs [in]
/// @param hsp_list List of HSPs to link [in/modified]
/// @param query_info List of structures describing all query sequences [in]
/// @param subject_length Number of letters in the subject sequence [in]
/// @param sbp Score block [in]
/// @param link_hsp_params Configuration information for the linking process [in]
/// @param gapped_calculation TRUE if the HSPs are from a gapped search [in]
/// @return 0 if linking succeeded, nonzero otherwise
pub unsafe extern "C-unwind" fn s_blast_even_gap_link_hs_ps(
    program_number: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_info: *const BlastQueryInfo,
    mut subject_length: i32,
    sbp: *const BlastScoreBlk,
    link_hsp_params: *const BlastLinkHSPParameters,
    gapped_calculation: Boolean,
) -> i16 {
    /// HSPs that are tested at once
    const BLOCK: usize = 16;
    let mut h: *mut LinkHSPStruct;
    let mut h2: *mut LinkHSPStruct;
    let mut best: [*mut LinkHSPStruct; 2] = core::mem::zeroed();
    let mut first_hsp: *mut LinkHSPStruct;
    let mut last_hsp: *mut LinkHSPStruct;
    let mut hp_frame_start: *mut *mut LinkHSPStruct;
    let mut hp_start: *mut LinkHSPStruct = null_mut();
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let mut kbp: *mut *mut Blast_KarlinBlk;
    let mut maxscore: i32;
    let mut cutoff: [i32; 2] = [0; 2];
    let mut linked_set: Boolean;
    let ignore_small_gaps: Boolean;
    let gap_decay_rate: f64;
    let gap_prob: f64;
    let mut prob: [f64; 2] = [0.0; 2];
    let mut index: i32;
    let mut index1: i32;
    let mut num_links: i32;
    let mut frame_index: i32;
    let mut ordering_method: ELinkOrderingMethod;
    let mut num_query_frames: i32;
    let num_subject_frames: i32;
    let mut hp_frame_number: *mut i32;
    let window_size: i32;
    let trim_size: i32;
    let mut number_of_hsps: i32;
    let total_number_of_hsps: i32;
    let mut query_length: i32;
    let mut length_adjustment: i32;
    let subject_length_orig: i32 = subject_length;
    let mut link: *mut LinkHSPStruct;
    let mut h2_index: i32;
    let mut h_index: i32;
    let mut i: i32;
    let mut path_changed: i32; /* will be set if an element is removed that may change an existing path */
    let mut first_pass: i32;
    let mut use_current_max: i32;
    let mut lh_helper: *mut LinkHelpStruct = null_mut();
    let lh_helper_size: i32;
    let mut query_context: i32; /* AM: to support query concatenation. */
    let k_translated_query: Boolean = blast_query_is_translated(program_number);
    let mut link_hsp_array: *mut *mut LinkHSPStruct;

    if hsp_list.is_null() {
        return -1;
    }

    hsp_array = (*hsp_list).hsp_array;

    lh_helper_size = MAX(1024, (*hsp_list).hspcnt + 5);
    lh_helper = calloc(lh_helper_size as usize, size_of::<LinkHelpStruct>()).cast();
    /* q_off_trim, s_off_trim and sum[0] of lh_helper once more, each in one piece, for the loop over H2 (not in the original) */
    let mut offs_sums: Vec<i32> = vec![0; 3 * lh_helper_size as usize];
    let q_offs: *mut i32 = offs_sums.as_mut_ptr();
    let s_offs: *mut i32 = q_offs.add(lh_helper_size as usize);
    let sums: *mut i32 = s_offs.add(lh_helper_size as usize);

    if gapped_calculation != 0 {
        kbp = (*sbp).kbp_gap;
    } else {
        kbp = (*sbp).kbp;
    }

    total_number_of_hsps = (*hsp_list).hspcnt;

    /* For RPS BLAST the contexts are those of the profiles, but the blocks those of the queries. C reads past their end. All valid ones
    are equal, so the first is used, as in Blast_HSPListGetEvalues. */
    let mut rps_kbp: Vec<*mut Blast_KarlinBlk> = Vec::new();
    if program_number == eBlastTypeRpsBlast || program_number == eBlastTypeRpsTblastn {
        let blocks = core::slice::from_raw_parts(kbp, (*sbp).number_of_contexts as usize);
        let valid = blocks.iter().copied().find(|block| !block.is_null()).unwrap_or(null_mut());
        if valid.is_null() {
            sfree!(lh_helper);
            return -1;
        }
        let contexts = (0..total_number_of_hsps).map(|i| (**hsp_array.offset(i as isize)).context).max().unwrap_or(0) + 1;
        rps_kbp.resize(contexts as usize, valid);
        kbp = rps_kbp.as_mut_ptr();
    }

    number_of_hsps = total_number_of_hsps;

    /* For convenience, include overlap size into the gap size */
    window_size = (*link_hsp_params).gap_size + (*link_hsp_params).overlap_size + 1;
    trim_size = ((*link_hsp_params).overlap_size + 1) / 2;
    gap_prob = (*link_hsp_params).gap_prob;
    gap_decay_rate = (*link_hsp_params).gap_decay_rate;

    if blast_subject_is_translated(program_number) != 0 {
        num_subject_frames = NUM_STRANDS;
    } else {
        num_subject_frames = 1;
    }

    link_hsp_array = malloc(total_number_of_hsps as usize * size_of::<*mut LinkHSPStruct>()).cast();
    index = 0;
    while index < total_number_of_hsps {
        *link_hsp_array.offset(index as isize) = calloc(1, size_of::<LinkHSPStruct>()).cast();
        (**link_hsp_array.offset(index as isize)).hsp = *hsp_array.offset(index as isize);
        index += 1;
    }

    /* Sort by (reverse) position. */
    if k_translated_query != 0 {
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_rev_compare_hs_ps_tbx),
        );
    } else {
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_rev_compare_hs_ps_tbn),
        );
    }

    cutoff[0] = (*link_hsp_params).cutoff_small_gap;
    cutoff[1] = (*link_hsp_params).cutoff_big_gap;

    ignore_small_gaps = (cutoff[0] == 0) as Boolean;

    /* If query is nucleotide, it has 2 strands that should be separated. */
    if blast_query_is_nucleotide(program_number) != 0 {
        num_query_frames = NUM_STRANDS * (*query_info).num_queries;
    } else {
        num_query_frames = (*query_info).num_queries;
    }

    hp_frame_start =
        calloc((num_subject_frames * num_query_frames) as usize, size_of::<*mut LinkHSPStruct>()).cast();
    hp_frame_number = calloc((num_subject_frames * num_query_frames) as usize, size_of::<i32>()).cast();

    /* hook up the HSP's */
    *hp_frame_start.add(0) = *link_hsp_array.add(0);

    /* Put entries from different strands into separate 'query_frame's. */
    {
        let mut cur_frame: i32 = 0;
        let strand_factor: i32 = if k_translated_query != 0 { 3 } else { 1 };
        index = 0;
        while index < number_of_hsps {
            h = *link_hsp_array.offset(index as isize);
            (*h).start_of_chain = FALSE;
            *hp_frame_number.offset(cur_frame as isize) += 1;

            (*h).prev = if index != 0 { *link_hsp_array.offset((index - 1) as isize) } else { null_mut() };
            (*h).next = if index < number_of_hsps - 1 {
                *link_hsp_array.offset((index + 1) as isize)
            } else {
                null_mut()
            };
            if !(*h).prev.is_null()
                && ((*(*h).hsp).context / strand_factor != (*(*(*h).prev).hsp).context / strand_factor
                    || SIGN((*(*h).hsp).subject.frame as i32)
                        != SIGN((*(*(*h).prev).hsp).subject.frame as i32))
            {
                /* If frame switches, then start new list. */
                *hp_frame_number.offset(cur_frame as isize) -= 1;
                *hp_frame_number.offset(pre_inc!(cur_frame) as isize) += 1;
                *hp_frame_start.offset(cur_frame as isize) = h;
                (*(*h).prev).next = null_mut();
                (*h).prev = null_mut();
            }
            index += 1;
        }
        num_query_frames = cur_frame + 1;
    }

    /* trim_size is the maximum amount q.offset can differ from
    q.offset_trim */
    /* This is used to break out of H2 loop early */
    index = 0;
    while index < number_of_hsps {
        let q_length: i32;
        let s_length: i32;
        h = *link_hsp_array.offset(index as isize);
        hsp = (*h).hsp;
        q_length = ((*hsp).query.end - (*hsp).query.offset) / 4;
        s_length = ((*hsp).subject.end - (*hsp).subject.offset) / 4;
        (*h).q_offset_trim = (*hsp).query.offset + MIN(q_length, trim_size);
        (*h).q_end_trim = (*hsp).query.end - MIN(q_length, trim_size);
        (*h).s_offset_trim = (*hsp).subject.offset + MIN(s_length, trim_size);
        (*h).s_end_trim = (*hsp).subject.end - MIN(s_length, trim_size);
        index += 1;
    }

    frame_index = 0;
    while frame_index < num_query_frames {
        hp_start = s_link_hsp_struct_reset(hp_start);
        (*hp_start).next = *hp_frame_start.offset(frame_index as isize);
        (**hp_frame_start.offset(frame_index as isize)).prev = hp_start;
        number_of_hsps = *hp_frame_number.offset(frame_index as isize);
        query_context = (*(*(*hp_start).next).hsp).context;
        length_adjustment = (*(*query_info).contexts.offset(query_context as isize)).length_adjustment;
        query_length = (*(*query_info).contexts.offset(query_context as isize)).query_length;
        query_length = MAX(query_length - length_adjustment, 1);
        subject_length = subject_length_orig; /* in nucleotides even for tblast[nx] */
        /* If subject is translated, length adjustment is given in nucleotide
        scale. */
        if blast_subject_is_translated(program_number) != 0 {
            length_adjustment /= CODON_LENGTH;
            subject_length /= CODON_LENGTH;
        }
        subject_length = MAX(subject_length - length_adjustment, 1);

        (*lh_helper.add(0)).ptr = hp_start;
        (*lh_helper.add(0)).q_off_trim = 0;
        (*lh_helper.add(0)).s_off_trim = 0;
        (*lh_helper.add(0)).maxsum1 = -10000;
        (*lh_helper.add(0)).next_larger = 0;

        /* lh_helper[0]  = empty     = additional end marker
         * lh_helper[1]  = hsp_start = empty entry used in original code
         * lh_helper[2]  = hsp_array->next = hsp_array[0]
         * lh_helper[i]  = ... = hsp_array[i-2] (for i>=2)
         */
        first_pass = 1; /* do full search */
        path_changed = 1;
        h = (*hp_start).next;
        while !h.is_null() {
            (*h).hsp_link.changed = 1;
            h = (*h).next;
        }

        while number_of_hsps > 0 {
            let mut max: [i32; 3] = [0; 3];
            max[2] = -10000;
            max[1] = max[2];
            max[0] = max[1];
            /* Initialize the 'best' parameter */
            best[1] = null_mut();
            best[0] = best[1];

            /* See if we can avoid recomputing all scores:
             *  - Find the max paths (based on old scores).
             *  - If no paths were changed by removal of nodes (ie research==0)
             *    then these max paths are still the best.
             *  - else if these max paths were unchanged, then they are still the best.
             */
            use_current_max = 0;
            if first_pass == 0 {
                let mut max0: i32;
                let mut max1: i32;
                /* Find the current max sums */
                if ignore_small_gaps == 0 {
                    max0 = -cutoff[0];
                    max1 = -cutoff[1];
                    h = (*hp_start).next;
                    while !h.is_null() {
                        let sum0: i32 = (*h).hsp_link.sum[0];
                        let sum1: i32 = (*h).hsp_link.sum[1];
                        if sum0 >= max0 {
                            max0 = sum0;
                            best[0] = h;
                        }
                        if sum1 >= max1 {
                            max1 = sum1;
                            best[1] = h;
                        }
                        h = (*h).next;
                    }
                } else {
                    maxscore = -cutoff[1];
                    h = (*hp_start).next;
                    while !h.is_null() {
                        let sum: i32 = (*h).hsp_link.sum[1];
                        if sum >= maxscore {
                            maxscore = sum;
                            best[1] = h;
                        }
                        h = (*h).next;
                    }
                }
                if path_changed == 0 {
                    /* No path was changed, use these max sums. */
                    use_current_max = 1;
                } else {
                    /* If max path hasn't chaged, we can use it */
                    /* Walk down best, give up if we find a removed item in path */
                    use_current_max = 1;
                    if ignore_small_gaps == 0 {
                        h = best[0];
                        while !h.is_null() {
                            if (*h).linked_to == -1000 {
                                use_current_max = 0;
                                break;
                            }
                            h = (*h).hsp_link.link[0];
                        }
                    }
                    if use_current_max != 0 {
                        h = best[1];
                        while !h.is_null() {
                            if (*h).linked_to == -1000 {
                                use_current_max = 0;
                                break;
                            }
                            h = (*h).hsp_link.link[1];
                        }
                    }
                }
            }

            /* reset helper_info */
            /* Inside this while loop, the linked list order never changes
             * So here we initialize an array of commonly used info,
             * and in this loop we access these arrays instead of the actual list
             */
            if use_current_max == 0 {
                h = hp_start;
                h_index = 1;
                while !h.is_null() {
                    let s_frame: i32 = (*(*h).hsp).subject.frame as i32;
                    let s_off_t: i32 = (*h).s_offset_trim;
                    let q_off_t: i32 = (*h).q_offset_trim;
                    (*lh_helper.offset(h_index as isize)).ptr = h;
                    (*lh_helper.offset(h_index as isize)).q_off_trim = q_off_t;
                    (*lh_helper.offset(h_index as isize)).s_off_trim = s_off_t;
                    *q_offs.offset(h_index as isize) = q_off_t;
                    *s_offs.offset(h_index as isize) = s_off_t;
                    i = 0;
                    while i < eOrderingMethods as i32 {
                        (*lh_helper.offset(h_index as isize)).sum[i as usize] = (*h).hsp_link.sum[i as usize];
                        i += 1;
                    }
                    max[(SIGN(s_frame) + 1) as usize] =
                        MAX(max[(SIGN(s_frame) + 1) as usize], (*h).hsp_link.sum[1]);
                    (*lh_helper.offset(h_index as isize)).maxsum1 = max[(SIGN(s_frame) + 1) as usize];

                    /* set next_larger to link back to closest entry with a sum1
                    larger than this */
                    {
                        let cur_sum: i32 = (*lh_helper.offset(h_index as isize)).sum[1];
                        let mut prev: i32 = h_index - 1;
                        let mut prev_sum: i32 = (*lh_helper.offset(prev as isize)).sum[1];
                        while cur_sum >= prev_sum && prev > 0 {
                            prev = (*lh_helper.offset(prev as isize)).next_larger;
                            prev_sum = (*lh_helper.offset(prev as isize)).sum[1];
                        }
                        (*lh_helper.offset(h_index as isize)).next_larger = prev;
                    }
                    (*h).linked_to = 0;
                    h = (*h).next;
                    h_index += 1;
                }

                (*lh_helper.add(1)).maxsum1 = -10000;

                /* loop iter for index = 0  **************************/
                if ignore_small_gaps == 0 {
                    index = 0;
                    maxscore = -cutoff[index as usize];
                    h_index = 2;
                    h = (*hp_start).next;
                    while !h.is_null() {
                        let mut h_hsp_num: i32 = 0;
                        let mut h_hsp_sum: i32 = 0;
                        let mut h_hsp_xsum: f64 = 0.0;
                        let mut h_hsp_link: *mut LinkHSPStruct = null_mut();
                        if (*(*h).hsp).score > cutoff[index as usize] {
                            let h_query_etrim: i32 = (*h).q_end_trim;
                            let h_sub_etrim: i32 = (*h).s_end_trim;
                            let h_q_et_gap: i32 = h_query_etrim + window_size;
                            let h_s_et_gap: i32 = h_sub_etrim + window_size;

                            /* We only walk down hits with the same frame sign */
                            /* for (H2=H->prev; H2!=NULL; H2=H2->prev,H2_index--) */
                            h2_index = h_index - 1;
                            while h2_index > 1 {
                                /* Pass a block of HSPs if the loop would neither stop nor take any of them. */
                                if h2_index > BLOCK as i32 {
                                    let first = (h2_index + 1 - BLOCK as i32) as usize;
                                    let q = &*q_offs.add(first).cast::<[i32; BLOCK]>();
                                    let s = &*s_offs.add(first).cast::<[i32; BLOCK]>();
                                    let sum = &*sums.add(first).cast::<[i32; BLOCK]>();
                                    let mut any: i32 = 0;
                                    let mut k = 0;
                                    while k < BLOCK {
                                        any |= -((q[k] > h_q_et_gap + trim_size) as i32)
                                            | (-((q[k] > h_query_etrim) as i32)
                                                & -((s[k] > h_sub_etrim) as i32)
                                                & -((q[k] <= h_q_et_gap) as i32)
                                                & -((s[k] <= h_s_et_gap) as i32)
                                                & -((sum[k] > h_hsp_sum) as i32));
                                        k += 1;
                                    }
                                    if any == 0 {
                                        h2_index -= BLOCK as i32;
                                        continue;
                                    }
                                }
                                let b1: i32;
                                let b2: i32;
                                let b4: i32;
                                let b5: i32;
                                let q_off_t: i32;
                                let s_off_t: i32;
                                let sum: i32;

                                /* s_frame = lh_helper[H2_index].s_frame; */
                                q_off_t = (*lh_helper.offset(h2_index as isize)).q_off_trim;
                                s_off_t = (*lh_helper.offset(h2_index as isize)).s_off_trim;

                                /* combine tests to reduce mispredicts -cfj */
                                b1 = (q_off_t <= h_query_etrim) as i32;
                                b2 = (s_off_t <= h_sub_etrim) as i32;
                                sum = (*lh_helper.offset(h2_index as isize)).sum[index as usize];

                                b4 = (q_off_t > h_q_et_gap) as i32;
                                b5 = (s_off_t > h_s_et_gap) as i32;

                                /* list is sorted by q_off, so q_off should only increase.
                                 * q_off_t can only differ from q_off by trim_size
                                 * So once q_off_t is large enough (ie it exceeds limit
                                 * by trim_size), we can stop.  -cfj
                                 */
                                if q_off_t > h_q_et_gap + trim_size {
                                    break;
                                }

                                if b1 | b2 | b5 | b4 != 0 {
                                    h2_index = h2_index - 1;
                                    continue;
                                }

                                if sum > h_hsp_sum {
                                    h2 = (*lh_helper.offset(h2_index as isize)).ptr;
                                    h_hsp_num = (*h2).hsp_link.num[index as usize] as i32;
                                    h_hsp_sum = (*h2).hsp_link.sum[index as usize];
                                    h_hsp_xsum = (*h2).hsp_link.xsum[index as usize];
                                    h_hsp_link = h2;
                                }
                                h2_index = h2_index - 1;
                            } /* end for H2... */
                        }
                        {
                            let score: i32 = (*(*h).hsp).score;
                            let new_xsum: f64 = h_hsp_xsum
                                + score as f64 * (**kbp.offset((*(*h).hsp).context as isize)).lambda
                                - (**kbp.offset((*(*h).hsp).context as isize)).log_k;
                            let new_sum: i32 = h_hsp_sum + (score - cutoff[index as usize]);

                            (*h).hsp_link.sum[index as usize] = new_sum;
                            (*h).hsp_link.num[index as usize] = (h_hsp_num + 1) as i16;
                            (*h).hsp_link.link[index as usize] = h_hsp_link;
                            (*lh_helper.offset(h_index as isize)).sum[index as usize] = new_sum;
                            *sums.offset(h_index as isize) = new_sum;
                            if new_sum >= maxscore {
                                maxscore = new_sum;
                                best[index as usize] = h;
                            }
                            (*h).hsp_link.xsum[index as usize] = new_xsum;
                            if !h_hsp_link.is_null() {
                                (*h_hsp_link).linked_to += 1;
                            }
                        }
                        h = (*h).next;
                        h_index += 1;
                    } /* end for H=... */
                }
                /* loop iter for index = 1  **************************/
                index = 1;
                maxscore = -cutoff[index as usize];
                h_index = 2;
                h = (*hp_start).next;
                while !h.is_null() {
                    let mut h_hsp_num: i32 = 0;
                    let mut h_hsp_sum: i32 = 0;
                    let mut h_hsp_xsum: f64 = 0.0;
                    let mut h_hsp_link: *mut LinkHSPStruct = null_mut();

                    (*h).hsp_link.changed = 1;
                    h2 = (*h).hsp_link.link[index as usize];
                    if first_pass == 0 && (h2.is_null() || (*h2).hsp_link.changed == 0) {
                        /* If the best choice last time has not been changed, then
                        it is still the best choice, so no need to walk down list.
                        */
                        if !h2.is_null() {
                            h_hsp_num = (*h2).hsp_link.num[index as usize] as i32;
                            h_hsp_sum = (*h2).hsp_link.sum[index as usize];
                            h_hsp_xsum = (*h2).hsp_link.xsum[index as usize];
                        }
                        h_hsp_link = h2;
                        (*h).hsp_link.changed = 0;
                    } else if (*(*h).hsp).score > cutoff[index as usize] {
                        let h_query_etrim: i32 = (*h).q_end_trim;
                        let h_sub_etrim: i32 = (*h).s_end_trim;

                        /* Here we look at what was the best choice last time, if it's
                         * still around, and set this to the initial choice. By
                         * setting the best score to a (potentially) large value
                         * initially, we can reduce the number of hsps checked.
                         */
                        /* Currently we set the best score to a value just less than
                         * the real value. This is not really necessary, but doing
                         * this ensures that in the case of a tie, we make the same
                         * selection the original code did.
                         */
                        if first_pass == 0 && !h2.is_null() && (*h2).linked_to >= 0 {
                            if true {
                                /* We set this to less than the real value to keep the
                                original ordering in case of ties. */
                                h_hsp_sum = (*h2).hsp_link.sum[index as usize] - 1;
                            } else {
                                h_hsp_num = (*h2).hsp_link.num[index as usize] as i32;
                                h_hsp_sum = (*h2).hsp_link.sum[index as usize];
                                h_hsp_xsum = (*h2).hsp_link.xsum[index as usize];
                                h_hsp_link = h2;
                            }
                        }

                        /* We now only walk down hits with the same frame sign */
                        /* for (H2=H->prev; H2!=NULL; H2=H2->prev,H2_index--) */
                        h2_index = h_index - 1;
                        while h2_index > 1 {
                            let b0: i32;
                            let b1: i32;
                            let b2: i32;
                            let q_off_t: i32;
                            let s_off_t: i32;
                            let sum: i32;
                            let next_larger: i32;
                            let h2_helper: *mut LinkHelpStruct = lh_helper.offset(h2_index as isize);
                            sum = (*h2_helper).sum[index as usize];
                            next_larger = (*h2_helper).next_larger;

                            s_off_t = (*h2_helper).s_off_trim;
                            q_off_t = (*h2_helper).q_off_trim;

                            b0 = (sum <= h_hsp_sum) as i32;

                            /* Compute the next H2_index */
                            h2_index -= 1;
                            if b0 != 0 {
                                /* If this sum is too small to beat H_hsp_sum, advance to a larger sum */
                                h2_index = next_larger;
                            }

                            /* combine tests to reduce mispredicts -cfj */
                            b1 = (q_off_t <= h_query_etrim) as i32;
                            b2 = (s_off_t <= h_sub_etrim) as i32;

                            if false {
                                if (*h2_helper).maxsum1 <= h_hsp_sum {
                                    break;
                                }
                            }

                            if b0 | b1 | b2 == 0 {
                                h2 = (*h2_helper).ptr;

                                h_hsp_num = (*h2).hsp_link.num[index as usize] as i32;
                                h_hsp_sum = (*h2).hsp_link.sum[index as usize];
                                h_hsp_xsum = (*h2).hsp_link.xsum[index as usize];
                                h_hsp_link = h2;
                            }
                        } /* end for H2_index... */
                    } /* end if(H->score>cuttof[]) */
                    {
                        let score: i32 = (*(*h).hsp).score;
                        let new_xsum: f64 = h_hsp_xsum
                            + score as f64 * (**kbp.offset((*(*h).hsp).context as isize)).lambda
                            - (**kbp.offset((*(*h).hsp).context as isize)).log_k;
                        let new_sum: i32 = h_hsp_sum + (score - cutoff[index as usize]);

                        (*h).hsp_link.sum[index as usize] = new_sum;
                        (*h).hsp_link.num[index as usize] = (h_hsp_num + 1) as i16;
                        (*h).hsp_link.link[index as usize] = h_hsp_link;
                        (*lh_helper.offset(h_index as isize)).sum[index as usize] = new_sum;
                        (*lh_helper.offset(h_index as isize)).maxsum1 =
                            MAX((*lh_helper.offset((h_index - 1) as isize)).maxsum1, new_sum);
                        /* Update this entry's 'next_larger' field */
                        {
                            let cur_sum: i32 = (*lh_helper.offset(h_index as isize)).sum[1];
                            let mut prev: i32 = h_index - 1;
                            let mut prev_sum: i32 = (*lh_helper.offset(prev as isize)).sum[1];
                            while cur_sum >= prev_sum && prev > 0 {
                                prev = (*lh_helper.offset(prev as isize)).next_larger;
                                prev_sum = (*lh_helper.offset(prev as isize)).sum[1];
                            }
                            (*lh_helper.offset(h_index as isize)).next_larger = prev;
                        }

                        if new_sum >= maxscore {
                            maxscore = new_sum;
                            best[index as usize] = h;
                        }
                        (*h).hsp_link.xsum[index as usize] = new_xsum;
                        if !h_hsp_link.is_null() {
                            (*h_hsp_link).linked_to += 1;
                        }
                    }
                    h = (*h).next;
                    h_index += 1;
                }
                path_changed = 0;
                first_pass = 0;
            }
            /**/
            if ignore_small_gaps == 0 {
                /* Select the best ordering method.
                First we add back in the value cutoff[index] * the number
                of links, as this was subtracted out for purposes of the
                comparison above. */
                (*best[0]).hsp_link.sum[0] += (*best[0]).hsp_link.num[0] as i32 * cutoff[0];

                prob[0] = blast_small_gap_sum_e(
                    window_size,
                    (*best[0]).hsp_link.num[0],
                    (*best[0]).hsp_link.xsum[0],
                    query_length,
                    subject_length,
                    (*(*query_info).contexts.offset(query_context as isize)).eff_searchsp,
                    blast_gap_decay_divisor(gap_decay_rate, (*best[0]).hsp_link.num[0] as u32),
                );

                /* Adjust the e-value because we are performing multiple tests */
                if (*best[0]).hsp_link.num[0] > 1 {
                    if gap_prob == 0.0
                        || ({
                            prob[0] /= gap_prob;
                            prob[0]
                        }) > INT4_MAX as f64
                    {
                        prob[0] = INT4_MAX as f64;
                    }
                }

                prob[1] = blast_large_gap_sum_e(
                    (*best[1]).hsp_link.num[1],
                    (*best[1]).hsp_link.xsum[1],
                    query_length,
                    subject_length,
                    (*(*query_info).contexts.offset(query_context as isize)).eff_searchsp,
                    blast_gap_decay_divisor(gap_decay_rate, (*best[1]).hsp_link.num[1] as u32),
                );

                if (*best[1]).hsp_link.num[1] > 1 {
                    if 1.0 - gap_prob == 0.0
                        || ({
                            prob[1] /= 1.0 - gap_prob;
                            prob[1]
                        }) > INT4_MAX as f64
                    {
                        prob[1] = INT4_MAX as f64;
                    }
                }
                ordering_method =
                    (if prob[0] <= prob[1] { eLinkSmallGaps as i32 } else { eLinkLargeGaps as i32 })
                        as ELinkOrderingMethod;
            } else {
                /* We only consider the case of big gaps. */
                (*best[1]).hsp_link.sum[1] += (*best[1]).hsp_link.num[1] as i32 * cutoff[1];

                prob[1] = blast_large_gap_sum_e(
                    (*best[1]).hsp_link.num[1],
                    (*best[1]).hsp_link.xsum[1],
                    query_length,
                    subject_length,
                    (*(*query_info).contexts.offset(query_context as isize)).eff_searchsp,
                    blast_gap_decay_divisor(gap_decay_rate, (*best[1]).hsp_link.num[1] as u32),
                );
                ordering_method = eLinkLargeGaps;
            }

            (*best[ordering_method as usize]).start_of_chain = TRUE;
            (*(*best[ordering_method as usize]).hsp).evalue = prob[ordering_method as usize];

            /* remove the links that have been ordered already. */
            if !(*best[ordering_method as usize]).hsp_link.link[ordering_method as usize].is_null() {
                linked_set = TRUE;
            } else {
                linked_set = FALSE;
            }

            if (*best[ordering_method as usize]).linked_to > 0 {
                path_changed = 1;
            }
            h = best[ordering_method as usize];
            while !h.is_null() {
                if (*h).linked_to > 1 {
                    path_changed = 1;
                }
                (*h).linked_to = -1000;
                (*h).hsp_link.changed = 1;
                /* record whether this is part of a linked set. */
                (*h).linked_set = linked_set;
                (*h).ordering_method = ordering_method;
                (*(*h).hsp).evalue = prob[ordering_method as usize];
                if !(*h).next.is_null() {
                    (*(*h).next).prev = (*h).prev;
                }
                if !(*h).prev.is_null() {
                    (*(*h).prev).next = (*h).next;
                }
                number_of_hsps -= 1;
                h = (*h).hsp_link.link[ordering_method as usize];
            }
        } /* end while num_hsps... */
        frame_index += 1;
    } /* end for frame_index ... */

    sfree!(hp_frame_start);
    sfree!(hp_frame_number);
    sfree!((*hp_start).hsp);
    sfree!(hp_start);

    if k_translated_query != 0 {
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_rev_compare_hs_ps_transl),
        );
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_fwd_compare_hs_ps_transl),
        );
    } else {
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_rev_compare_hs_ps),
        );
        qsort(
            link_hsp_array.cast(),
            total_number_of_hsps as usize,
            size_of::<*mut LinkHSPStruct>(),
            Some(s_fwd_compare_hs_ps),
        );
    }

    /* Sort by starting position. */
    index = 0;
    last_hsp = null_mut();
    while index < total_number_of_hsps {
        h = *link_hsp_array.offset(index as isize);
        (*h).prev = null_mut();
        (*h).next = null_mut();
        index += 1;
    }

    /* hook up the HSP's. */
    first_hsp = null_mut();
    index = 0;
    last_hsp = null_mut();
    while index < total_number_of_hsps {
        h = *link_hsp_array.offset(index as isize);

        /* If this is not a single piece or the start of a chain, then Skip it. */
        if (*h).linked_set == TRUE && (*h).start_of_chain == FALSE {
            index += 1;
            continue;
        }

        /* If the HSP has no "link" connect the "next", otherwise follow the "link"
        chain down, connecting them with "next" and "prev". */
        if last_hsp.is_null() {
            first_hsp = h;
        }
        (*h).prev = last_hsp;
        ordering_method = (*h).ordering_method;
        if (*h).hsp_link.link[ordering_method as usize].is_null() {
            /* Grab the next HSP that is not part of a chain or the start of a chain */
            /* The "next" pointers are not hooked up yet in HSP's further down array. */
            index1 = index;
            h2 = if index1 < total_number_of_hsps - 1 {
                *link_hsp_array.offset((index1 + 1) as isize)
            } else {
                null_mut()
            };
            while !h2.is_null() && (*h2).linked_set == TRUE && (*h2).start_of_chain == FALSE {
                index1 += 1;
                h2 = if index1 < total_number_of_hsps - 1 {
                    *link_hsp_array.offset((index1 + 1) as isize)
                } else {
                    null_mut()
                };
            }
            (*h).next = h2;
        } else {
            /* The first one has the number of links correct. */
            num_links = (*h).hsp_link.num[ordering_method as usize] as i32;
            link = (*h).hsp_link.link[ordering_method as usize];
            while !link.is_null() {
                (*(*h).hsp).num = num_links;
                (*h).xsum = (*h).hsp_link.xsum[ordering_method as usize];
                (*h).next = link;
                (*h).prev = last_hsp;
                last_hsp = h;
                h = (*h).next;
                if !h.is_null() {
                    link = (*h).hsp_link.link[ordering_method as usize];
                } else {
                    break;
                }
            }
            /* Set these for last link in chain. */
            (*(*h).hsp).num = num_links;
            (*h).xsum = (*h).hsp_link.xsum[ordering_method as usize];
            /* Grab the next HSP that is not part of a chain or the start of a chain */
            index1 = index;
            h2 = if index1 < total_number_of_hsps - 1 {
                *link_hsp_array.offset((index1 + 1) as isize)
            } else {
                null_mut()
            };
            while !h2.is_null() && (*h2).linked_set == TRUE && (*h2).start_of_chain == FALSE {
                index1 += 1;
                h2 = if index1 < total_number_of_hsps - 1 {
                    *link_hsp_array.offset((index1 + 1) as isize)
                } else {
                    null_mut()
                };
            }
            (*h).next = h2;
            (*h).prev = last_hsp;
        }
        last_hsp = h;
        index += 1;
    }

    /* The HSP's may be in a different order than they were before,
    but first_hsp contains the first one. */
    index = 0;
    h = first_hsp;
    while index < (*hsp_list).hspcnt {
        *(*hsp_list).hsp_array.offset(index as isize) = (*h).hsp;
        /* Free the wrapper structure */
        h2 = (*h).next;
        sfree!(h);
        h = h2;
        index += 1;
    }
    sfree!(link_hsp_array);
    sfree!(lh_helper);

    0
}

/// Simple doubly linked list of HSPs, used for calculating sum statistics.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastLinkedHSPSet {
    /// HSP for the current link in the chain.
    pub hsp: *mut BlastHSP,
    /// Used for support of OOF linking
    pub query_id: u32,
    /// Next link in the chain.
    pub next: *mut BlastLinkedHSPSet,
    /// Previous link in the chain.
    pub prev: *mut BlastLinkedHSPSet,
    /// Sum bit score for the linked set.
    pub sum_score: f64,
}

/// Calculates e-value of a set of HSPs with sum statistics.
/// @param program_number Type of BLAST program [in]
/// @param query_info Query information structure [in]
/// @param subject_length Subject sequence length [in]
/// @param link_hsp_params Parameters for linking HSPs [in]
/// @param head_hsp Set of HSPs with previously calculated sum score/evalue [in]
/// @param new_hsp New HSP candidate to join the set [in]
/// @param sum_score Normalized score for the collection if HSPs[out]
/// @return E-value of all the HSPs together
pub unsafe extern "C-unwind" fn s_sum_hsp_evalue(
    program_number: EBlastProgramType,
    query_info: *const BlastQueryInfo,
    subject_length: i32,
    link_hsp_params: *const BlastLinkHSPParameters,
    head_hsp: *mut BlastLinkedHSPSet,
    new_hsp: *mut BlastLinkedHSPSet,
    sum_score: *mut f64,
) -> f64 {
    let gap_decay_rate: f64;
    let sum_evalue: f64;
    let num: i16;
    let mut subject_eff_length: i32;
    let query_eff_length: i32;
    let len_adj: i32;
    let context: i32 = (*(*head_hsp).hsp).context;
    let query_window_size: i32;
    let subject_window_size: i32;

    debug_assert!(program_number != eBlastTypeTblastx);

    subject_eff_length =
        if blast_subject_is_translated(program_number) != 0 { subject_length / 3 } else { subject_length };

    gap_decay_rate = (*link_hsp_params).gap_decay_rate;

    num = ((*(*head_hsp).hsp).num + (*(*new_hsp).hsp).num) as i16;

    len_adj = (*(*query_info).contexts.offset(context as isize)).length_adjustment;

    query_eff_length = MAX((*(*query_info).contexts.offset(context as isize)).query_length - len_adj, 1);

    subject_eff_length = MAX(subject_eff_length - len_adj, 1);

    *sum_score = (*new_hsp).sum_score + (*head_hsp).sum_score;

    query_window_size = (*link_hsp_params).overlap_size + (*link_hsp_params).gap_size + 1;
    subject_window_size = (*link_hsp_params).overlap_size + (*link_hsp_params).longest_intron + 1;

    sum_evalue = blast_uneven_gap_sum_e(
        query_window_size,
        subject_window_size,
        num,
        *sum_score,
        query_eff_length,
        subject_eff_length,
        (*(*query_info).contexts.offset(context as isize)).eff_searchsp,
        blast_gap_decay_divisor(gap_decay_rate, num as u32),
    );

    sum_evalue
}

/// Callback for sorting an array of HSPs, encapsulated in BlastLinkedHSPSet
/// structures, in order of increasing query starting offset.
/// The subject end offset of HSPs is used as a tiebreaker, and no HSPs may be
/// NULL. The comparison is applied only to HSPs from the same context.
/// Otherwise, the sorting is in increasing order of contexts.
/// @param v1 first HSP in list [in]
/// @param v2 second HSP in list [in]
/// @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_fwd_compare_linked_hsp_sets(v1: *const c_void, v2: *const c_void) -> i32 {
    let hp1: *mut *mut BlastLinkedHSPSet;
    let hp2: *mut *mut BlastLinkedHSPSet;
    let hsp1: *mut BlastHSP;
    let hsp2: *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();

    /* check to see if hsp are within the same context */
    if (**hp1).query_id != (**hp2).query_id {
        return (**hp1).query_id.wrapping_sub((**hp2).query_id) as i32;
    }

    hsp1 = (**hp1).hsp;
    hsp2 = (**hp2).hsp;

    if (*hsp1).query.offset < (*hsp2).query.offset {
        return -1;
    }
    if (*hsp1).query.offset > (*hsp2).query.offset {
        return 1;
    }
    /* Necessary in case both HSP's have the same query offset. */
    if (*hsp1).subject.offset < (*hsp2).subject.offset {
        return -1;
    }
    if (*hsp1).subject.offset > (*hsp2).subject.offset {
        return 1;
    }

    0
}

/// Callback used by qsort to sort a list of BlastLinkedHSPSet structures
///  in order of decreasing sum score. Entries in the list may be NULL
///  @param v1 first HSP in list [in]
///  @param v2 second HSP in list [in]
///  @return -1, 0, or 1 depending on HSPs
pub unsafe extern "C" fn s_sum_score_compare_linked_hsp_sets(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastLinkedHSPSet;
    let h2: *mut BlastLinkedHSPSet;
    let hp1: *mut *mut BlastLinkedHSPSet;
    let hp2: *mut *mut BlastLinkedHSPSet;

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

    if (*h1).sum_score < (*h2).sum_score {
        return 1;
    }
    if (*h1).sum_score > (*h2).sum_score {
        return -1;
    }

    score_compare_hs_ps((&raw mut (*h1).hsp).cast(), (&raw mut (*h2).hsp).cast())
}

/// Find an HSP on the same queryId as the one given, with closest start offset
/// that is greater than a specified value. The list of HSPs to search must
/// be sorted by query offset and in increasing order of queryId.
/// @param hsp_array List of pointers to HSPs, encapsulated within
///                  BlastLinkedHSPSet structures [in]
/// @param size Number of elements in the array [in]
/// @param queryId Context of the target HSP [in]
/// @param offset The target offset to search for [in]
/// @return The index in the array of the HSP whose start/end offset
///         is closest to but >= the value 'offset'
pub unsafe extern "C-unwind" fn s_hsp_offset_binary_search(
    hsp_array: *mut *mut BlastLinkedHSPSet,
    size: i32,
    query_id: u32,
    offset: i32,
) -> i32 {
    let mut index: i32;
    let mut begin: i32;
    let mut end: i32;

    begin = 0;
    end = size;
    while begin < end {
        index = (begin + end) / 2;

        if (**hsp_array.offset(index as isize)).query_id < query_id {
            begin = index + 1;
        } else if (**hsp_array.offset(index as isize)).query_id > query_id {
            end = index;
        } else {
            if (*(**hsp_array.offset(index as isize)).hsp).query.offset >= offset {
                end = index;
            } else {
                begin = index + 1;
            }
        }
    }

    end
}

/// Find an HSP in an array sorted in increasing order of query offsets and
/// increasing order of queryId, with the smallest index such that its query end
/// is >= to a given offset.
/// @param hsp_array Array of pointers to HSPs, encapsulated within
///                  BlastLinkedHSPSet structures. Must be sorted by queryId and
///                  query offsets. [in]
/// @param size Number of elements in the array [in]
/// @param qend_index_array Array indexing query ends in the hsp_array [in]
/// @param queryId Context of the target HSP [in]
/// @param offset The target offset to search for [in]
/// @return The found index in the hsp_array.
pub unsafe extern "C-unwind" fn s_hsp_offset_end_binary_search(
    hsp_array: *mut *mut BlastLinkedHSPSet,
    size: i32,
    qend_index_array: *mut i32,
    query_id: u32,
    offset: i32,
) -> i32 {
    let mut begin: i32;
    let mut end: i32;

    begin = 0;
    end = size;
    while begin < end {
        let right_index: i32 = (begin + end) / 2;
        let left_index: i32 = *qend_index_array.offset(right_index as isize);

        if (**hsp_array.offset(right_index as isize)).query_id < query_id {
            begin = right_index + 1;
        } else if (**hsp_array.offset(right_index as isize)).query_id > query_id {
            end = left_index;
        } else {
            if (*(**hsp_array.offset(left_index as isize)).hsp).query.end >= offset {
                end = left_index;
            } else {
                begin = right_index + 1;
            }
        }
    }

    end
}

/// Merges HSPs from two linked HSP sets into an array of HSPs, sorted in
/// increasing order of contexts and increasing order of query offsets.
/// @param hsp_set1 First linked set. [in]
/// @param hsp_set2 Second linked set. [in]
/// @param merged_size The total number of HSPs in two sets. [out]
/// @return The array of pointers to HSPs representing a merged set.
pub unsafe extern "C-unwind" fn s_merge_linked_hsp_sets(
    mut hsp_set1: *mut BlastLinkedHSPSet,
    mut hsp_set2: *mut BlastLinkedHSPSet,
    merged_size: *mut i32,
) -> *mut *mut BlastLinkedHSPSet {
    let mut index: i32;
    let length: i32;
    let merged_hsps: *mut *mut BlastLinkedHSPSet;

    /* Find the first link of the old HSP chain. */
    while !(*hsp_set1).prev.is_null() {
        hsp_set1 = (*hsp_set1).prev;
    }
    /* Find first and last link in the new HSP chain. */
    while !(*hsp_set2).prev.is_null() {
        hsp_set2 = (*hsp_set2).prev;
    }

    length = (*(*hsp_set1).hsp).num + (*(*hsp_set2).hsp).num;
    *merged_size = length;

    merged_hsps = malloc(length as usize * size_of::<*mut BlastLinkedHSPSet>()).cast();

    index = 0;
    while !hsp_set1.is_null() || !hsp_set2.is_null() {
        /* NB: HSP sets for which some HSPs have identical query offsets cannot
        possibly be admissible, so it doesn't matter how to deal with equal
        offsets. */
        if hsp_set2.is_null()
            || !hsp_set1.is_null() && (*(*hsp_set1).hsp).query.offset < (*(*hsp_set2).hsp).query.offset
        {
            *merged_hsps.offset(index as isize) = hsp_set1;
            hsp_set1 = (*hsp_set1).next;
        } else {
            *merged_hsps.offset(index as isize) = hsp_set2;
            hsp_set2 = (*hsp_set2).next;
        }
        index += 1;
    }
    merged_hsps
}

/// Combines two linked sets of HSPs into a single set.
/// @param hsp_set1 First set of HSPs [in]
/// @param hsp_set2 Second set of HSPs [in]
/// @param sum_score The sum score of the combined linked set
/// @param evalue The E-value of the combined linked set
/// @return Combined linked set.
pub unsafe extern "C-unwind" fn s_combine_linked_hsp_sets(
    hsp_set1: *mut BlastLinkedHSPSet,
    hsp_set2: *mut BlastLinkedHSPSet,
    sum_score: f64,
    evalue: f64,
) -> *mut BlastLinkedHSPSet {
    let mut merged_hsps: *mut *mut BlastLinkedHSPSet;
    let head_hsp: *mut BlastLinkedHSPSet;
    let mut index: i32;
    let mut new_num: i32 = 0;

    if hsp_set2.is_null() {
        return hsp_set1;
    } else if hsp_set1.is_null() {
        return hsp_set2;
    }

    merged_hsps = s_merge_linked_hsp_sets(hsp_set1, hsp_set2, &raw mut new_num);

    head_hsp = *merged_hsps.add(0);
    (*head_hsp).prev = null_mut();
    index = 0;
    while index < new_num {
        let link: *mut BlastLinkedHSPSet = *merged_hsps.offset(index as isize);
        if index < new_num - 1 {
            let next_link: *mut BlastLinkedHSPSet = *merged_hsps.offset((index + 1) as isize);
            (*link).next = next_link;
            (*next_link).prev = link;
        } else {
            (*link).next = null_mut();
        }
        (*link).sum_score = sum_score;
        (*(*link).hsp).evalue = evalue;
        (*(*link).hsp).num = new_num;
        index += 1;
    }

    sfree!(merged_hsps);
    head_hsp
}

/// Checks if new candidate HSP is admissible to be linked to a set of HSPs on
/// the left. The new HSP must start strictly before the parent HSP in both query
/// and subject, and its end must lie within an interval from the parent HSP's
/// start, determined by the allowed gap and overlap sizes in query and subject.
/// This function also indicates whether parent is already too far to the right
/// of the candidate HSP, via a boolean pointer.
/// @param hsp_set1 First linked set of HSPs. [in]
/// @param hsp_set2 Second linked set of HSPs. [in]
/// @param link_hsp_params Parameters for linking HSPs. [in]
/// @param program Type of BLAST program (blastx or tblastn) [in]
/// @return Do the two sets satisfy the admissibility criteria to form a
///         combined set?
pub unsafe extern "C-unwind" fn s_linked_hsp_sets_admissible(
    hsp_set1: *mut BlastLinkedHSPSet,
    mut hsp_set2: *mut BlastLinkedHSPSet,
    link_hsp_params: *const BlastLinkHSPParameters,
    program: EBlastProgramType,
) -> Boolean {
    let mut gap_s: i32;
    let mut gap_q: i32;
    let overlap: i32;
    let mut merged_hsps: *mut *mut BlastLinkedHSPSet;
    let mut combined_size: i32 = 0;
    let mut index: i32;

    if hsp_set1.is_null() || hsp_set2.is_null() || link_hsp_params.is_null() {
        return FALSE;
    }

    /* The first input HSP must be the head of its set. */
    if !(*hsp_set1).prev.is_null() {
        return FALSE;
    }

    /* The second input HSP may not be the head of its set. Hence follow the
    previous pointers to get to the head. */
    while !(*hsp_set2).prev.is_null() {
        hsp_set2 = (*hsp_set2).prev;
    }

    /* If left and right HSP are the same, return inadmissible status. */
    if hsp_set1 == hsp_set2 {
        return FALSE;
    }

    /* Check if these HSPs are for the same protein sequence (same queryId) */
    if (*hsp_set1).query_id != (*hsp_set2).query_id {
        return FALSE;
    }

    /* Check if new HSP and hsp_set2 are on the same nucleotide sequence strand.
    (same sign of subject frame) */
    if SIGN((*(*hsp_set1).hsp).subject.frame as i32) != SIGN((*(*hsp_set2).hsp).subject.frame as i32) {
        return FALSE;
    }

    /* Merge the two sets into an array with increasing order of query
    offsets. */
    merged_hsps = s_merge_linked_hsp_sets(hsp_set1, hsp_set2, &raw mut combined_size);

    /* Maximal gap size in
    subject */
    gap_s = (*link_hsp_params).longest_intron;
    gap_q = (*link_hsp_params).gap_size; /* Maximal gap size in query */

    /* Maximal overlap size in
    query or subject */
    overlap = (*link_hsp_params).overlap_size;

    /* swap gap_s and gap_q if blastx */
    if program == eBlastTypeBlastx {
        gap_s = (*link_hsp_params).gap_size;
        gap_q = (*link_hsp_params).longest_intron;
    }

    index = 0;
    while index < combined_size - 1 {
        let left_hsp: *mut BlastLinkedHSPSet = *merged_hsps.offset(index as isize);
        let right_hsp: *mut BlastLinkedHSPSet = *merged_hsps.offset((index + 1) as isize);

        /* If the new HSP is too far to the left from the right_hsp, indicate this by
        setting the boolean output value to TRUE. */
        if (*(*left_hsp).hsp).query.end < (*(*right_hsp).hsp).query.offset - gap_q {
            break;
        }

        /* Check if the left HSP's query offset is to the right of the right HSP's
        offset, i.e. they came in wrong order. */
        if (*(*left_hsp).hsp).query.offset >= (*(*right_hsp).hsp).query.offset {
            break;
        }

        /* Check the remaining condition for query offsets: left HSP cannot end
        further than the maximal allowed overlap from the right HSP's offset;
        and left HSP must end before the right HSP. */
        if (*(*left_hsp).hsp).query.end > (*(*right_hsp).hsp).query.offset + overlap
            || (*(*left_hsp).hsp).query.end >= (*(*right_hsp).hsp).query.end
        {
            break;
        }

        /* Check the subject offsets conditions. */
        if (*(*left_hsp).hsp).subject.end > (*(*right_hsp).hsp).subject.offset + overlap
            || (*(*left_hsp).hsp).subject.end < (*(*right_hsp).hsp).subject.offset - gap_s
            || (*(*left_hsp).hsp).subject.offset >= (*(*right_hsp).hsp).subject.offset
            || (*(*left_hsp).hsp).subject.end >= (*(*right_hsp).hsp).subject.end
        {
            break;
        }
        index += 1;
    }

    sfree!(merged_hsps);

    if index < combined_size - 1 {
        return FALSE;
    }

    TRUE
}

/// Sets up an array of wrapper structures for an array of BlastHSP's.
/// @param hsp_array Original array of HSP structures. [in]
/// @param hspcnt Size of hsp_array. [in]
/// @param kbp_array Array of Karlin blocks - structures containing
///                  Karlin-Altschul parameters. [in]
/// @param program BLAST program (tblastn or blastx) [in]
/// @return Array of wrapper structures, used for linking HSPs.
pub unsafe extern "C-unwind" fn s_linked_hsp_set_array_set_up(
    hsp_array: *mut *mut BlastHSP,
    hspcnt: i32,
    kbp_array: *mut *mut Blast_KarlinBlk,
    program: EBlastProgramType,
) -> *mut *mut BlastLinkedHSPSet {
    let mut index: i32;
    let link_hsp_array: *mut *mut BlastLinkedHSPSet =
        malloc(hspcnt as usize * size_of::<*mut BlastLinkedHSPSet>()).cast();

    index = 0;
    while index < hspcnt {
        let hsp: *mut BlastHSP = *hsp_array.offset(index as isize);
        *link_hsp_array.offset(index as isize) = calloc(1, size_of::<BlastLinkedHSPSet>()).cast();

        (**link_hsp_array.offset(index as isize)).hsp = hsp;
        (**link_hsp_array.offset(index as isize)).sum_score =
            (**kbp_array.offset((*hsp).context as isize)).lambda * (*hsp).score as f64
                - (**kbp_array.offset((*hsp).context as isize)).log_k;
        (**link_hsp_array.offset(index as isize)).query_id =
            (if program == eBlastTypeBlastx { (*hsp).context / 3 } else { (*hsp).context }) as u32;

        (**hsp_array.offset(index as isize)).num = 1;
        index += 1;
    }

    link_hsp_array
}

/// Frees the array of special structures, used for linking HSPs and restores
/// the original contexts and subject/query order in BlastHSP structures, when
/// necessary.
/// @param link_hsp_array Array of wrapper HSP structures, used for linking. [in]
/// @param hspcnt Size of the array. [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_linked_hsp_set_array_clean_up(
    mut link_hsp_array: *mut *mut BlastLinkedHSPSet,
    hspcnt: i32,
) -> *mut *mut BlastLinkedHSPSet {
    let mut index: i32;

    /* Free the BlastLinkedHSPSet wrapper structures. */
    index = 0;
    while index < hspcnt {
        sfree!(*link_hsp_array.offset(index as isize));
        index += 1;
    }

    sfree!(link_hsp_array);
    null_mut()
}

/// Given an array of HSPs (H), sorted in increasing order of query offsets,
/// fills an array of indices into array H such that for each i, the index is the
/// smallest HSP index, for which query ending offset is >= than query ending
/// offset of H[i]. This indexing is performed before any of the HSPs in H are
/// linked.
/// @param hsp_array Array of wrapper HSP structures. [in]
/// @param hspcnt Size of the hsp_array. [in]
/// @param qend_index_ptr Pointer to an array of special structures indexing the
///                       largest query ends in an HSP array sorting by query
///                       offset.
pub unsafe extern "C-unwind" fn s_linked_hsp_set_array_index_query_ends(
    hsp_array: *mut *mut BlastLinkedHSPSet,
    hspcnt: i32,
    qend_index_ptr: *mut *mut i32,
) -> i16 {
    let mut index: i32;
    let mut qend_index_array: *mut i32 = null_mut();
    let mut link: *mut BlastLinkedHSPSet;
    let mut current_end: i32 = 0;
    let mut current_index: i32 = 0;

    /* Allocate the array. */
    qend_index_array = calloc(hspcnt as usize, size_of::<i32>()).cast();
    *qend_index_ptr = qend_index_array;
    if qend_index_array.is_null() {
        return -1;
    }

    current_end = (*(**hsp_array.add(0)).hsp).query.end;

    index = 1;
    while index < hspcnt {
        link = *hsp_array.offset(index as isize);
        if (*link).query_id > (**hsp_array.offset(current_index as isize)).query_id
            || (*(*link).hsp).query.end > current_end
        {
            current_index = index;
            current_end = (*(*link).hsp).query.end;
        }
        *qend_index_array.offset(index as isize) = current_index;
        index += 1;
    }
    0
}

/// Greedy algorithm to link HSPs with uneven gaps.
/// Sorts HSPs by score. Starting with the highest scoring HSP, finds
/// an HSP that produces the best sum e-value when added to the HSP set under
/// consideration. The neighboring HSPs in a set must have endpoints within a
/// window of each other on the protein axis, and within the longest allowed
/// intron length on the nucleotide axis. When no more HSPs can be added to the
/// highest scoring set, the next highest scoring HSP is considered that is not
/// yet part of any set.
/// @param program Type of BLAST program (blastx or tblastn) [in]
/// @param hsp_list Structure containing all HSPs for a given subject [in] [out]
/// @param query_info Query information, including effective lengths [in]
/// @param subject_length Subject sequence length [in]
/// @param sbp Scoring and statistical parameters [in]
/// @param link_hsp_params Parameters for linking HSPs [in]
/// @param gapped_calculation TRUE if input HSPs are from a gapped search [in]
pub unsafe extern "C-unwind" fn s_blast_uneven_gap_link_hs_ps(
    program: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_info: *const BlastQueryInfo,
    subject_length: i32,
    sbp: *const BlastScoreBlk,
    link_hsp_params: *const BlastLinkHSPParameters,
    gapped_calculation: Boolean,
) -> i16 {
    let hsp_array: *mut *mut BlastHSP;
    let link_hsp_array: *mut *mut BlastLinkedHSPSet;
    /* an array of HSPs sorted by decreasing
    score */
    let mut score_hsp_array: *mut *mut BlastLinkedHSPSet;
    /* an array of HSPs sorted by increasing
    query offset */
    let mut offset_hsp_array: *mut *mut BlastLinkedHSPSet;
    let mut head_hsp: *mut BlastLinkedHSPSet;
    let hspcnt: i32;
    let mut index: i32;
    let mut index1: i32;
    let gap_size: i32;
    let kbp_array: *mut *mut Blast_KarlinBlk;
    let mut qend_index_array: *mut i32 = null_mut();

    /* Check input arguments. */
    if link_hsp_params.is_null() || sbp.is_null() || query_info.is_null() {
        return -1;
    }

    /* If HSP list is not available or has <= 1 HSPs, there is nothing to do. */
    if hsp_list.is_null() || (*hsp_list).hspcnt <= 1 {
        return 0;
    }

    if gapped_calculation != 0 {
        kbp_array = (*sbp).kbp_gap;
    } else {
        kbp_array = (*sbp).kbp;
    }

    /* max gap size in query */
    gap_size = if program == eBlastTypeBlastx {
        (*link_hsp_params).longest_intron
    } else {
        (*link_hsp_params).gap_size
    };

    hspcnt = (*hsp_list).hspcnt;
    hsp_array = (*hsp_list).hsp_array;

    /* Set up an array of HSP structure wrappers. */
    link_hsp_array = s_linked_hsp_set_array_set_up(hsp_array, hspcnt, kbp_array, program);

    /* Allocate, fill and sort the auxiliary arrays. */
    score_hsp_array = malloc(hspcnt as usize * size_of::<*mut BlastLinkedHSPSet>()).cast();
    memcpy(
        score_hsp_array.cast(),
        link_hsp_array.cast(),
        hspcnt as usize * size_of::<*mut BlastLinkedHSPSet>(),
    );
    qsort(
        score_hsp_array.cast(),
        hspcnt as usize,
        size_of::<*mut BlastLinkedHSPSet>(),
        Some(s_sum_score_compare_linked_hsp_sets),
    );
    offset_hsp_array = malloc(hspcnt as usize * size_of::<*mut BlastLinkedHSPSet>()).cast();
    memcpy(
        offset_hsp_array.cast(),
        link_hsp_array.cast(),
        hspcnt as usize * size_of::<*mut BlastLinkedHSPSet>(),
    );
    qsort(
        offset_hsp_array.cast(),
        hspcnt as usize,
        size_of::<*mut BlastLinkedHSPSet>(),
        Some(s_fwd_compare_linked_hsp_sets),
    );

    s_linked_hsp_set_array_index_query_ends(offset_hsp_array, hspcnt, &raw mut qend_index_array);

    /* head_hsp is set to NULL whenever there is no current linked set that is
    being worked on. */
    head_hsp = null_mut();
    index = 0;
    while index < hspcnt && !(*score_hsp_array.offset(index as isize)).is_null() {
        let mut best_evalue: f64;
        let mut best_sum_score: f64 = 0.0;
        let mut best_hsp: *mut BlastLinkedHSPSet = null_mut();
        let mut tail_hsp: *mut BlastLinkedHSPSet = null_mut();
        let hsp_index_left: i32;
        let hsp_index_right: i32;
        let left_offset: i32;

        if head_hsp.is_null() {
            /* Find the highest scoring HSP that is not yet part of a linked set.
            An HSP is part of a linked set if and only if either prev or next
            pointer is not NULL. */
            while index < hspcnt
                && !(*score_hsp_array.offset(index as isize)).is_null()
                && (!(**score_hsp_array.offset(index as isize)).next.is_null()
                    || !(**score_hsp_array.offset(index as isize)).prev.is_null())
            {
                index += 1;
            }
            if index == hspcnt {
                break;
            }
            head_hsp = *score_hsp_array.offset(index as isize);
        }
        /* Find the last link in the current HSP set. */
        tail_hsp = head_hsp;
        while !(*tail_hsp).next.is_null() {
            tail_hsp = (*tail_hsp).next;
        }

        best_evalue = (*(*head_hsp).hsp).evalue;
        best_sum_score = (*head_hsp).sum_score;
        /* left_offset is the leftmost point where an HSP can end to be
        admissible for linking with head_hsp. */
        left_offset = (*(*head_hsp).hsp).query.offset - gap_size;

        /* Find the smallest index in the offset array, for which an HSP can
        possibly be added to the set currently being explored. */
        hsp_index_left = s_hsp_offset_end_binary_search(
            offset_hsp_array,
            hspcnt,
            qend_index_array,
            (*head_hsp).query_id,
            left_offset,
        );

        /* Find the largest index in the offset array, for which an HSP can be
        possibly added to the currently explored set. */
        hsp_index_right = s_hsp_offset_binary_search(
            offset_hsp_array,
            hspcnt,
            (*tail_hsp).query_id,
            (*(*tail_hsp).hsp).query.end + gap_size,
        );

        index1 = hsp_index_left;
        while index1 < hsp_index_right {
            let lhsp: *mut BlastLinkedHSPSet = *offset_hsp_array.offset(index1 as isize);

            /* From each previously linked HSP set consider only one
            representative - the leftmost HSP whose query end is
            >= left_offset. */
            if !(*lhsp).prev.is_null() && (*(*(*lhsp).prev).hsp).query.end >= left_offset {
                index1 += 1;
                continue;
            }

            if s_linked_hsp_sets_admissible(head_hsp, lhsp, link_hsp_params, program) != 0 {
                let evalue: f64;
                let mut sum_score: f64 = 0.0;
                /* Check if the e-value for the new combined HSP set is better
                than for the previously obtained set. */
                evalue = s_sum_hsp_evalue(
                    program,
                    query_info,
                    subject_length,
                    link_hsp_params,
                    head_hsp,
                    lhsp,
                    &raw mut sum_score,
                );
                if evalue < MIN(best_evalue, (*(*lhsp).hsp).evalue) {
                    best_hsp = lhsp;
                    best_evalue = evalue;
                    best_sum_score = sum_score;
                }
            }
            index1 += 1;
        }

        /* Link the new HSP to the set, if it qualified. */
        if !best_hsp.is_null() {
            head_hsp = s_combine_linked_hsp_sets(head_hsp, best_hsp, best_sum_score, best_evalue);
        } else {
            head_hsp = null_mut();
            index += 1;
        }
    }

    /* Free the auxiliary arrays. */
    sfree!(score_hsp_array);
    sfree!(offset_hsp_array);
    sfree!(qend_index_array);

    /* Do the final clean up. */
    s_linked_hsp_set_array_clean_up(link_hsp_array, hspcnt);

    0
}

/// see description in link_hsps.h
pub unsafe extern "C-unwind" fn blast_link_hsps(
    program_number: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_info: *const BlastQueryInfo,
    subject_length: i32,
    sbp: *const BlastScoreBlk,
    link_hsp_params: *const BlastLinkHSPParameters,
    gapped_calculation: Boolean,
) -> i16 {
    let mut index: i32;

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    debug_assert!(!link_hsp_params.is_null());

    /* Remove any information on number of linked HSPs from previous
    linking. */
    index = 0;
    while index < (*hsp_list).hspcnt {
        (**(*hsp_list).hsp_array.offset(index as isize)).num = 1;
        index += 1;
    }

    /* Link up the HSP's for this hsp_list. */
    if (*link_hsp_params).longest_intron <= 0 {
        s_blast_even_gap_link_hs_ps(
            program_number,
            hsp_list,
            query_info,
            subject_length,
            sbp,
            link_hsp_params,
            gapped_calculation,
        );
    /* The HSP's may be in a different order than they were before,
    but hsp contains the first one. */
    } else {
        blast_hsp_list_adjust_odd_blastn_scores(hsp_list, gapped_calculation, sbp);
        /* Calculate individual HSP e-values first - they'll be needed to
        compare with sum e-values. Use decay rate to compensate for
        multiple tests. */
        blast_hsp_list_get_evalues(
            program_number,
            query_info,
            if blast_subject_is_translated(program_number) != 0 {
                subject_length / CODON_LENGTH
            } else {
                subject_length
            },
            hsp_list,
            gapped_calculation,
            FALSE,
            sbp,
            (*link_hsp_params).gap_decay_rate,
            1.0,
        );

        s_blast_uneven_gap_link_hs_ps(
            program_number,
            hsp_list,
            query_info,
            subject_length,
            sbp,
            link_hsp_params,
            gapped_calculation,
        );
    }

    /* Sort the HSP array by score */
    blast_hsp_list_sort_by_score(hsp_list);

    /* Find and fill the best e-value */
    (*hsp_list).best_evalue = (**(*hsp_list).hsp_array.add(0)).evalue;
    index = 1;
    while index < (*hsp_list).hspcnt {
        if (**(*hsp_list).hsp_array.offset(index as isize)).evalue < (*hsp_list).best_evalue {
            (*hsp_list).best_evalue = (**(*hsp_list).hsp_array.offset(index as isize)).evalue;
        }
        index += 1;
    }

    0
}
