//! Port of `include/algo/blast/composition_adjustment/redo_alignment.h` and `src/algo/blast/composition_adjustment/redo_alignment.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, malloc, qsort, realloc};
use crate::algo::blast::composition_adjustment::compo_heap::{BlastCompo_Heap, blast_compo_heap_filled_to_cutoff, blast_compo_heap_would_insert};
use crate::algo::blast::composition_adjustment::composition_adjustment::{Blast_AminoAcidComposition, Blast_CompositionWorkspace, Blast_MatrixInfo, blast_adjust_scores, blast_get_composition_range, blast_matrix_info_free, blast_read_aa_composition};
use crate::algo::blast::composition_adjustment::composition_constants::{ECompoAdjustModes, EMatrixAdjustRule, eDontAdjustMatrix, eNoCompositionBasedStats};
use crate::algo::blast::composition_adjustment::smith_waterman::{Blast_ForbiddenRanges, blast_forbidden_ranges_clear, blast_forbidden_ranges_push, blast_smith_waterman_find_start, blast_smith_waterman_score_only};
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, MAX, MIN, TRUE};
use ncbi_toolkit::c_compat::exp;

// ===== include/algo/blast/composition_adjustment/redo_alignment.h =====

/// Within the composition adjustment module, an object of type
/// BlastCompo_Alignment represents a distinct alignment of the query
/// sequence to the current subject sequence.  These objects are
/// typically part of a singly linked list of distinct alignments,
/// stored in the reverse of the order in which they were computed.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_Alignment {
    /// the score of this alignment
    pub score: i32,
    /// how the score matrix was computed
    pub matrix_adjust_rule: EMatrixAdjustRule,
    /// index of the query in a concatenated query
    pub query_index: i32,
    /// the start of the alignment in the query
    pub query_start: i32,
    /// one past the end of the alignment in the query
    pub query_end: i32,
    /// the start of the alignment in the subject
    pub match_start: i32,
    /// one past the end of the alignment in the
    /// subject
    pub match_end: i32,
    /// the subject frame
    pub frame: i32,
    /// traceback info for a gapped alignment
    pub context: *mut c_void,
    /// the next alignment in the
    /// list
    pub next: *mut BlastCompo_Alignment,
}

/// Parameters used to compute gapped alignments
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_GappingParams {
    /// penalty for opening a gap
    pub gap_open: i32,
    /// penalty for extending a gapped alignment by
    /// one residue
    pub gap_extend: i32,
    /// penalty for declining to align two characters
    pub decline_align: i32,
    /// for x-drop algorithms, once a path falls below
    /// the best score by this (positive) amount, the
    /// path is no longer searched
    pub x_dropoff: i32,
    /// a pointer to any additional gapping parameters
    /// that may be needed by the calling routine.
    pub context: *mut c_void,
}

/// BlastCompo_SequenceRange - a struct whose instances represent a range
/// of data in a sequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_SequenceRange {
    /// the starting index of the range
    pub begin: i32,
    /// one beyond the last item in the range
    pub end: i32,
    /// integer identifier for this window, can
    /// indicate a translation frame or an index into a
    /// set of sequences.
    pub context: i32,
}

/// BlastCompo_SequenceData - represents a string of amino acids or nucleotides
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_SequenceData {
    /// amino acid or nucleotide data
    pub data: *mut u8,
    /// the length of data. For amino acid data
    /// &data[-1] is a valid address and
    /// data[-1] == 0.
    pub length: i32,
    /// if non-nil, points to memory that
    /// must be freed when this instance of
    /// BlastCompo_SequenceData is deleted.
    pub buffer: *mut u8,
}

/// A BlastCompo_MatchingSequence represents a subject sequence to be aligned
/// with the query.  This abstract sequence is used to hide the
/// complexity associated with actually obtaining and releasing the
/// data for a matching sequence, e.g. reading the sequence from a DB
/// or translating it from a nucleotide sequence.
///
/// We draw a distinction between a sequence itself, and strings of
/// data that may be obtained from the sequence.  The amino
/// acid/nucleotide data is represented by an object of type
/// BlastCompo_SequenceData.  There may be more than one instance of
/// BlastCompo_SequenceData per BlastCompo_MatchingSequence, each representing a
/// different range in the sequence, or a different translation frame.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_MatchingSequence {
    /// length of this matching sequence
    pub length: i32,
    /// index of this sequence in the database
    pub index: i32,
    /// holds any sort of data that is
    /// necessary for callbacks to access
    /// the sequence
    pub local_data: *mut c_void,
}

/// Collected information about a query
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_QueryInfo {
    /// origin of the query in a
    /// concatenated query
    pub origin: i32,
    /// sequence data for the query
    pub seq: BlastCompo_SequenceData,
    /// the composition of
    /// the query
    pub composition: Blast_AminoAcidComposition,
    /// effective search space of searches
    /// involving this query
    pub eff_search_space: f64,
    /// list words in the query, needed for
    /// testing whether the query and a subject
    /// are nearly identical
    pub words: *mut u64,
}

/// Function type: calculate the statistical parameter Lambda from a
/// set of score probabilities.
///
/// @param probs            an array of score probabilities
/// @param min_score        the score corresponding to probs[0]
/// @param max_score        the largest score in the probs array
/// @param lambda0          an initial guess for Lambda
/// @return Lambda
pub type calc_lambda_type = Option<unsafe extern "C-unwind" fn(*mut f64, i32, i32, f64) -> f64>;

/// Function type: Get a range of data for a sequence.
///
/// @param sequence        a sequence
/// @param range           the range to get
/// @param data            the matching sequence data obtained
/// @param queryData       the sequence data for the query
/// @param queryOffset     offset for align if there are multiple queries
/// @param align           information about the alignment between query and subject
/// @param query_words     a list of hashes of query words (used for testing
///                        for near identical sequences)
/// @param shouldTestIdentical did alignment pass a preliminary test in
///                       redo_alignment.c that indicates the sequence
///                        pieces may be near identical
/// @param subject_maybe_biased If false, subject is not biased, otherwise it is
///                             unknown [in|out]
pub type get_range_type = Option<unsafe extern "C-unwind" fn(*const BlastCompo_MatchingSequence, *const BlastCompo_SequenceRange, *mut BlastCompo_SequenceData, *const BlastCompo_SequenceData, *const BlastCompo_SequenceRange, *mut BlastCompo_SequenceData, *const u64, *const BlastCompo_Alignment, Boolean, ECompoAdjustModes, Boolean, *mut Boolean) -> i32>;

/// Function type: Calculate the traceback for one alignment by
/// performing an x-drop alignment in both directions
///
/// @param in_align         the existing alignment, without traceback
/// @param matrix_adjust_rule   rule used to compute the scoring matrix
/// @param whichMode        which mode of composition adjustment has
///                         been used to adjust the scoring matrix
/// @param query_data       query sequence data
/// @param query_range      range of this query in the concatenated
///                         query
/// @param ccat_query_length   total length of the concatenated query
/// @param subject_data     subject sequence data
/// @param subject_range    range of subject_data in the translated
///                         query, in amino acid coordinates
/// @param full_subject_length   length of the full subject sequence
/// @param gapping_params        parameters used to compute gapped
///                              alignments
pub type redo_one_alignment_type = Option<unsafe extern "C-unwind" fn(*mut BlastCompo_Alignment, EMatrixAdjustRule, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_GappingParams) -> *mut BlastCompo_Alignment>;

/// Function type: Calculate the traceback for one alignment by
/// performing an x-drop alignment in the forward direction, possibly
/// increasing the x-drop parameter until the desired score is
/// attained.
///
/// The start, end and score of the alignment should be obtained
/// using the Smith-Waterman algorithm before this routine is called.
///
/// @param *palign          the new alignment
/// @param *pqueryEnd       on entry, the end of the alignment in the
///                         query, as computed by the Smith-Waterman
///                         algorithm.  On exit, the end as computed by
///                         the x-drop algorithm
/// @param *pmatchEnd       like as *pqueryEnd, but for the subject
///                         sequence
/// @param queryStart       the starting point in the query
/// @param matchStart       the starting point in the subject
/// @param score            the score of the alignment, as computed by
///                         the Smith-Waterman algorithm
/// @param query            query sequence data
/// @param query_range      range of this query in the concatenated
///                         query
/// @param ccat_query_length   total length of the concatenated query
/// @param subject          subject sequence data
/// @param subject_range    range of subject_data in the translated
///                         query, in amino acid coordinates
/// @param full_subject_length   length of the full subject sequence
/// @param gapping_params        parameters used to compute gapped
///                              alignments
/// @param matrix_adjust_rule   rule used to compute the scoring matrix
/// @return   0 on success, -1 for out-of-memory error
pub type new_xdrop_align_type = Option<unsafe extern "C-unwind" fn(*mut *mut BlastCompo_Alignment, *mut i32, *mut i32, i32, i32, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_GappingParams, EMatrixAdjustRule) -> i32>;

/// Function type: free traceback data in a BlastCompo_Alignment.
///
///  @param traceback_data   data (of unknown type) to be freed
pub type free_align_traceback_type = Option<unsafe extern "C-unwind" fn(*mut c_void)>;

/// Callbacks used by Blast_RedoOneMatch and
/// Blast_RedoOneMatchSmithWaterman routines
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_RedoAlignCallbacks {
    /// @sa calc_lambda_type
    pub calc_lambda: calc_lambda_type,
    /// @sa get_range_type
    pub get_range: get_range_type,
    /// @sa redo_one_alignment_type
    pub redo_one_alignment: redo_one_alignment_type,
    /// @sa new_xdrop_align_type
    pub new_xdrop_align: new_xdrop_align_type,
    /// @sa free_align_traceback_type
    pub free_align_traceback: free_align_traceback_type,
}

/// A parameter block for the Blast_RedoOneMatch and
/// Blast_RedoOneMatchSmithWaterman routines
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_RedoAlignParams {
    /// information about the scoring
    /// matrix used
    pub matrix_info: *mut Blast_MatrixInfo,
    /// parameters for performing a
    /// gapped alignment
    pub gapping_params: *mut BlastCompo_GappingParams,
    /// composition adjustment mode
    pub compo_adjust_mode: ECompoAdjustModes,
    /// true if the search is position-based
    pub position_based: i32,
    /// number of pseudocounts to use in
    /// relative-entropy based composition
    /// adjustment.
    pub re_pseudocounts: i32,
    /// true if the subject is translated
    pub subject_is_translated: i32,
    /// true if the query is translated
    pub query_is_translated: i32,
    /// length of the concatenated query, or
    /// just the length of the query if not
    /// concatenated
    pub ccat_query_length: i32,
    /// cutoff score for saving alignments when
    /// HSP linking is used
    pub cutoff_s: i32,
    /// cutoff e-value for saving alignments
    pub cutoff_e: f64,
    /// if true, then HSP linking and sum
    /// statistics are used to computed e-values
    pub do_link_hsps: i32,
    /// callback functions used by
    /// the Blast_RedoAlign* functions
    pub callbacks: *const Blast_RedoAlignCallbacks,
    /// alignments with raw score per residue
    /// above this value will be tested if
    /// sequences are near identical to avoid
    /// segging
    pub near_identical_cutoff: f64,
}

// ===== src/algo/blast/composition_adjustment/redo_alignment.c =====

/// The natural log of 2, defined in newer systems as M_LN2 in math.h, but
/// missing in older systems.
pub const LOCAL_LN2: f64 = 0.69314718055994530941723212145818;

pub const COMPO_INTENSE_DEBUG: i32 = 0;

/// by what factor might initially reported E-value exceed true E-value
pub const EVALUE_STRETCH: i32 = 5;

/// For translated subject sequences, the number of amino acids to
/// include before and after the existing aligned segment when
/// generating a composition-based scoring system.
pub const kWindowBorder: i32 = 200;

/// pseudocounts for relative-entropy-based score matrix adjustment
pub const kReMatrixAdjustmentPseudocounts: i32 = 20;

/// s_WindowInfo - a struct whose instances represent a range
/// of data in a sequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct s_WindowInfo {
    /// range of the query
    /// included in this window
    pub query_range: BlastCompo_SequenceRange,
    /// range of the subject
    /// included in this window
    pub subject_range: BlastCompo_SequenceRange,
    /// list of existing alignments
    /// contained in this window
    pub align: *mut BlastCompo_Alignment,
    /// number of alignment in
    /// this window
    pub hspcnt: i32,
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_compo_alignment_new(
    score: i32,
    matrix_adjust_rule: EMatrixAdjustRule,
    query_start: i32,
    query_end: i32,
    query_index: i32,
    match_start: i32,
    match_end: i32,
    frame: i32,
    context: *mut c_void,
) -> *mut BlastCompo_Alignment {
    let align: *mut BlastCompo_Alignment = malloc(size_of::<BlastCompo_Alignment>()).cast();
    if !align.is_null() {
        (*align).score = score;
        (*align).matrix_adjust_rule = matrix_adjust_rule;
        (*align).query_index = query_index;
        (*align).query_start = query_start;
        (*align).query_end = query_end;
        (*align).match_start = match_start;
        (*align).match_end = match_end;
        (*align).frame = frame;
        (*align).context = context;
        (*align).next = null_mut();
    }
    align
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_compo_alignments_free(
    palign: *mut *mut BlastCompo_Alignment,
    free_context: Option<unsafe extern "C-unwind" fn(*mut c_void)>,
) {
    /* represents the current
    alignment in loops */
    let mut align: *mut BlastCompo_Alignment;
    align = *palign;
    *palign = null_mut();
    while !align.is_null() {
        /* Save the value of align->next, because align is to be deleted. */
        let align_next: *mut BlastCompo_Alignment = (*align).next;

        if free_context.is_some() && !(*align).context.is_null() {
            (free_context.unwrap_unchecked())((*align).context);
        }
        free(align.cast());
        align = align_next;
    }
}

/// Reverse a list of BlastCompo_Alignments.
pub unsafe extern "C-unwind" fn s_alignments_rev(plist: *mut *mut BlastCompo_Alignment) {
    let mut list: *mut BlastCompo_Alignment; /* the forward list */
    let mut new_list: *mut BlastCompo_Alignment; /* the reversed list */
    list = *plist;
    new_list = null_mut();
    while !list.is_null() {
        let list_next: *mut BlastCompo_Alignment = (*list).next;
        (*list).next = new_list;
        new_list = list;
        list = list_next;
    }
    *plist = new_list;
}

/// Compare two BlastCompo_Alignments.
pub unsafe extern "C-unwind" fn s_alignment_cmp(
    a: *const BlastCompo_Alignment,
    b: *const BlastCompo_Alignment,
) -> i32 {
    let mut result: i32;
    if 0 == ({
        result = CMP((*b).score, (*a).score);
        result
    }) && 0
        == ({
            result = CMP((*a).match_start, (*b).match_start);
            result
        })
        && 0 == ({
            result = CMP((*b).match_end, (*a).match_end);
            result
        })
        && 0 == ({
            result = CMP((*a).query_start, (*b).query_start);
            result
        })
    {
        /* if all other tests cannot distinguish the alignments, then
         * the final test is the result */
        result = CMP((*b).query_end, (*a).query_end);
    }
    result
}

/// Temporary function to determine whether alignments are sorted
pub unsafe extern "C-unwind" fn s_alignments_are_sorted(alignments: *mut BlastCompo_Alignment) -> i32 {
    let mut align: *mut BlastCompo_Alignment;
    align = alignments;
    while !align.is_null() {
        if !(*align).next.is_null() && (*(*align).next).score > (*align).score {
            return 0;
        }
        align = (*align).next;
    }
    1
}

/// Calculate the length of a list of BlastCompo_Alignment objects.
///  This is an O(n) operation
pub unsafe extern "C-unwind" fn s_distinct_alignments_length(mut list: *mut BlastCompo_Alignment) -> i32 {
    let mut length: i32 = 0;
    while !list.is_null() {
        length += 1;
        list = (*list).next;
    }
    length
}

/// Sort a list of Blast_Compo_Alignment objects, using s_AlignmentCmp
/// comparison function.  The mergesort sorting algorithm is used.
///
/// @param *plist        the list to be sorted
/// @param hspcnt        the length of the list
pub unsafe extern "C-unwind" fn s_distinct_alignments_sort(plist: *mut *mut BlastCompo_Alignment, hspcnt: i32) {
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_distinct_alignments_length(*plist) == hspcnt);
    }
    if hspcnt > 1 {
        let mut list: *mut BlastCompo_Alignment = *plist;
        let mut leftlist: *mut BlastCompo_Alignment;
        let mut rightlist: *mut BlastCompo_Alignment;
        let mut tail: *mut *mut BlastCompo_Alignment;
        let mut i: i32;
        let leftcnt: i32;
        let rightcnt: i32;

        /* Split the list in half */
        leftcnt = hspcnt / 2;
        rightcnt = hspcnt - leftcnt;

        leftlist = list;
        /* Find the point to split the list; this loop splits lists
        correctly only when list != NULL and leftcnt > 0, which is
        necessarily the case because hspcnt > 1 */
        debug_assert!(!list.is_null() && leftcnt > 0);
        i = 0;
        while i < leftcnt - 1 && !(*list).next.is_null() {
            list = (*list).next;
            i += 1;
        }
        rightlist = (*list).next;
        (*list).next = null_mut();

        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_distinct_alignments_length(rightlist) == rightcnt);
            debug_assert!(s_distinct_alignments_length(leftlist) == leftcnt);
        }
        /* Sort the two lists */
        if leftcnt > 1 {
            s_distinct_alignments_sort(&raw mut leftlist, leftcnt);
        }
        if rightcnt > 1 {
            s_distinct_alignments_sort(&raw mut rightlist, rightcnt);
        }

        /* And then merge them */
        list = null_mut();
        tail = &raw mut list;
        while !leftlist.is_null() || !rightlist.is_null() {
            if leftlist.is_null() {
                *tail = rightlist;
                rightlist = null_mut();
            } else if rightlist.is_null() {
                *tail = leftlist;
                leftlist = null_mut();
            } else {
                let elt: *mut BlastCompo_Alignment;
                if s_alignment_cmp(leftlist, rightlist) < 0 {
                    elt = leftlist;
                    leftlist = (*leftlist).next;
                } else {
                    elt = rightlist;
                    rightlist = (*rightlist).next;
                }
                *tail = elt;
                tail = &raw mut (*elt).next;
            }
        }
        *plist = list;
        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_distinct_alignments_length(list) == hspcnt);
            debug_assert!(s_alignments_are_sorted(list) != 0);
        }
    }
}

/// Copy a BlastCompo_Alignment, setting the next field to NULL
pub unsafe extern "C-unwind" fn s_alignment_copy(align: *const BlastCompo_Alignment) -> *mut BlastCompo_Alignment {
    blast_compo_alignment_new(
        (*align).score,
        (*align).matrix_adjust_rule,
        (*align).query_start,
        (*align).query_end,
        (*align).query_index,
        (*align).match_start,
        (*align).match_end,
        (*align).frame,
        (*align).context,
    )
}

/// Do given alignments have the same left or right end point
pub unsafe extern "C-unwind" fn s_is_same_end_point(
    new_align: *const BlastCompo_Alignment,
    align: *const BlastCompo_Alignment,
) -> Boolean {
    debug_assert!((*new_align).frame == (*align).frame);
    ((*align).query_start == (*new_align).query_start && (*align).match_start == (*new_align).match_start
        || (*align).query_end == (*new_align).query_end && (*align).match_end == (*new_align).match_end)
        as Boolean
}

/// Does at least one end point of newAlign is contined within align and lies
/// on the same diagnol as the same end point of align
pub unsafe extern "C-unwind" fn s_is_similar_end_point(
    new_align: *const BlastCompo_Alignment,
    align: *const BlastCompo_Alignment,
) -> Boolean {
    /* ASSERT(newAlign->frame == align->frame); */
    /* is start of newAlign contained within align */
    let start_contained: Boolean = KAPPA_CONTAINED_IN_HSP(
        (*align).query_start,
        (*align).query_end,
        (*new_align).query_start,
        (*align).match_start,
        (*align).match_end,
        (*new_align).match_start,
    ) as Boolean;
    /* is end of newAlign contained within align */
    let end_contained: Boolean = KAPPA_CONTAINED_IN_HSP(
        (*align).query_start,
        (*align).query_end,
        (*new_align).query_end,
        (*align).match_start,
        (*align).match_end,
        (*new_align).match_end,
    ) as Boolean;

    /* does either end point of newAlign lie on the same diagonal as the same
    end point of align */
    let result: Boolean = (start_contained != 0
        && (*new_align).query_start - (*new_align).match_start == (*align).query_start - (*align).match_start
        || end_contained != 0
            && (*new_align).query_end - (*new_align).match_end == (*align).query_end - (*align).match_end)
        as Boolean;

    result
}

/// Given a list of alignments and a new alignment, create a new list
/// of alignments that conditionally includes the new alignment.
///
/// If there is an equal or higher-scoring alignment in the preexisting
/// list of alignments that shares an endpoint with the new alignment,
/// then preexisting list is returned.  Otherwise, a new list is
/// returned with the new alignment as its head and the elements of
/// preexisting list that do not share an endpoint with the new
/// alignment as its tail. The order of elements is preserved.
///
/// Typically, a list of alignments is built one alignment at a time
/// through a call to s_WithDistinctEnds. All alignments in the resulting
/// list have distinct endpoints.  Which items are retained in the list
/// depends on the order in which they were added.
///
/// Note that an endpoint is a triple, specifying a frame, a location
/// in the query and a location in the subject.  In other words,
/// alignments that are not in the same frame never share endpoints.
///
/// @param p_newAlign        on input the alignment that may be added to
///                          the list; on output NULL
/// @param p_oldAlignments   on input the existing list of alignments;
///                          on output the new list
/// @param free_align_context    a routine to be used to free the context
///                              field of an alignment, if any alignment is
///                              freed; may be NULL
/// @param is_same_adjustment    were all compared HSPs computed with the same
///                              composition adjustment; Nearly identical
///                              alignments are computed with exact subjects,
///                              and others with segged subjects, hence nearly
///                              identical alignments may extend farther; this
///                              makes comparing end points more difficult
pub unsafe extern "C-unwind" fn s_with_distinct_ends(
    p_new_align: *mut *mut BlastCompo_Alignment,
    p_old_alignments: *mut *mut BlastCompo_Alignment,
    free_align_context: Option<unsafe extern "C-unwind" fn(*mut c_void)>,
    is_same_adjustment: Boolean,
) {
    /* Deference the input parameters. */
    let mut new_align: *mut BlastCompo_Alignment = *p_new_align;
    let old_alignments: *mut BlastCompo_Alignment = *p_old_alignments;
    /* represents the current
    alignment in loops */
    let mut align: *mut BlastCompo_Alignment;
    /* true if the new alignment
    may be added to the list */
    let mut include_new_align: i32;
    *p_new_align = null_mut();
    include_new_align = 1;

    align = old_alignments;
    while !align.is_null() {
        /* If all HSPs were computed with the same adjustment (and subject
        segging), then simply compare end points. Otherwise, check if the
        end point of the new HSPs is contained within an old one and
        whether it lies on the same diagonal as the end point of the old
        HSP. */
        if (*align).frame == (*new_align).frame
            && (is_same_adjustment != 0 && s_is_same_end_point(new_align, align) != 0
                || is_same_adjustment == 0 && s_is_similar_end_point(new_align, align) != 0)
        {
            /* At least one of the endpoints of newAlign matches an endpoint
            of align. */
            if (*new_align).score <= (*align).score {
                /* newAlign cannot be added to the list. */
                include_new_align = 0;
                break;
            }
        }
        align = (*align).next;
    }
    if include_new_align != 0 {
        /* tail of the list being created */
        let mut tail: *mut *mut BlastCompo_Alignment;

        tail = &raw mut (*new_align).next;
        align = old_alignments;
        while !align.is_null() {
            /* Save align->next because align may be deleted. */
            let align_next: *mut BlastCompo_Alignment = (*align).next;
            (*align).next = null_mut();
            if (*align).frame == (*new_align).frame
                && ((*align).query_start == (*new_align).query_start
                    && (*align).match_start == (*new_align).match_start
                    || (*align).query_end == (*new_align).query_end
                        && (*align).match_end == (*new_align).match_end)
            {
                /* The alignment shares an end with newAlign; */
                /* delete it. */
                blast_compo_alignments_free(&raw mut align, free_align_context);
            } else {
                /* The alignment does not share an end with newAlign; */
                /* add it to the output list. */
                *tail = align;
                tail = &raw mut (*align).next;
            }
            align = align_next;
        } /* end while align != NULL */
        *p_old_alignments = new_align;
    } else {
        /* do not include_new_align */
        blast_compo_alignments_free(&raw mut new_align, free_align_context);
    } /* end else do not include newAlign */
}

/// Release the data associated with this object.
pub unsafe extern "C-unwind" fn s_sequence_data_release(self_: *mut BlastCompo_SequenceData) {
    if !(*self_).buffer.is_null() {
        free((*self_).buffer.cast());
    }
    (*self_).data = null_mut();
    (*self_).buffer = null_mut();
}

/// Create and initialize a new s_WindowInfo.
///
/// Parameters to this function correspond directly to fields of
/// s_WindowInfo.
pub unsafe extern "C-unwind" fn s_window_info_new(
    begin: i32,
    end: i32,
    context: i32,
    query_origin: i32,
    query_length: i32,
    query_index: i32,
    mut align: *mut BlastCompo_Alignment,
) -> *mut s_WindowInfo {
    let window: *mut s_WindowInfo; /* new window to be returned */

    window = malloc(size_of::<s_WindowInfo>()).cast();
    if !window.is_null() {
        (*window).subject_range.begin = begin;
        (*window).subject_range.end = end;
        (*window).subject_range.context = context;
        (*window).query_range.begin = query_origin;
        (*window).query_range.end = query_origin + query_length;
        (*window).query_range.context = query_index;
        (*window).align = align;
        (*window).hspcnt = 0;
        while !align.is_null() {
            (*window).hspcnt += 1;
            align = (*align).next;
        }
    }
    window
}

/// Swap the query and subject range
pub unsafe extern "C-unwind" fn s_window_swap_range(self_: *mut s_WindowInfo) {
    let mut range: BlastCompo_SequenceRange = core::mem::zeroed();
    range.begin = (*self_).subject_range.begin;
    range.end = (*self_).subject_range.end;
    range.context = (*self_).subject_range.context;
    (*self_).subject_range.begin = (*self_).query_range.begin;
    (*self_).subject_range.end = (*self_).query_range.end;
    (*self_).subject_range.context = (*self_).query_range.context;
    (*self_).query_range.begin = range.begin;
    (*self_).query_range.end = range.end;
    (*self_).query_range.context = range.context;
}

/// Free an instance of s_WindowInfo.
///
/// @param *window   on entry the window to be freed; on exit NULL
pub unsafe extern "C-unwind" fn s_window_info_free(window: *mut *mut s_WindowInfo) {
    if !(*window).is_null() {
        blast_compo_alignments_free(&raw mut (**window).align, None);
        free((*window).cast());
    }
    *window = null_mut();
}

/// Join two instance of s_WindowInfo into a single window
///
/// @param win1      on entry, one of the two windows to be joined; on exit
///                  the combined window
/// @param *pwin2    on entry, the other window to be joined, on exit NULL
pub unsafe extern "C-unwind" fn s_window_info_join(win1: *mut s_WindowInfo, pwin2: *mut *mut s_WindowInfo) {
    /* the second window, which will be deleted when this routine exits */
    let win2: *mut s_WindowInfo = *pwin2;
    let mut align: *mut BlastCompo_Alignment;
    let mut tail: *mut *mut BlastCompo_Alignment;
    /* subject ranges for the two windows */
    let sbjct_range1: *mut BlastCompo_SequenceRange = &raw mut (*win1).subject_range;
    let sbjct_range2: *mut BlastCompo_SequenceRange = &raw mut (*win2).subject_range;

    debug_assert!((*sbjct_range1).context == (*sbjct_range2).context);
    debug_assert!((*win1).query_range.context == (*win2).query_range.context);

    (*sbjct_range1).begin = MIN((*sbjct_range1).begin, (*sbjct_range2).begin);
    (*sbjct_range1).end = MAX((*sbjct_range1).end, (*sbjct_range2).end);
    (*win1).hspcnt += (*win2).hspcnt;

    tail = &raw mut (*win1).align;
    align = (*win1).align;
    while !align.is_null() {
        tail = &raw mut (*align).next;
        align = (*align).next;
    }
    *tail = (*win2).align;
    (*win2).align = null_mut();

    s_window_info_free(pwin2);
}

/// A comparison routine used to sort a list of windows, first by frame
/// and then by location.
pub unsafe extern "C" fn s_location_compare_windows(vp1: *const c_void, vp2: *const c_void) -> i32 {
    /* w1 and w2 are the windows being compared */
    let w1: *mut s_WindowInfo = *vp1.cast_mut().cast();
    let w2: *mut s_WindowInfo = *vp2.cast_mut().cast();
    /* the subject ranges of the two windows */
    let sr1: *mut BlastCompo_SequenceRange = &raw mut (*w1).subject_range;
    let sr2: *mut BlastCompo_SequenceRange = &raw mut (*w2).subject_range;
    /* the query indices of the two windows */
    /* the query ranges of the two windows */
    let qr1: *mut BlastCompo_SequenceRange = &raw mut (*w1).query_range;
    let qr2: *mut BlastCompo_SequenceRange = &raw mut (*w2).query_range;

    let mut result: i32; /* result of the comparison */
    if 0 == ({
        result = CMP((*qr1).context, (*qr2).context);
        result
    }) && 0
        == ({
            result = CMP((*sr1).context, (*sr2).context);
            result
        })
        && 0 == ({
            result = CMP((*sr1).begin, (*sr2).begin);
            result
        })
        && 0 == ({
            result = CMP((*sr1).end, (*sr2).end);
            result
        })
        && 0 == ({
            result = CMP((*qr1).begin, (*qr2).begin);
            result
        })
    {
        result = CMP((*qr1).end, (*qr2).end);
    }
    result
}

/// A comparison routine used to sort a list of windows by position in
/// the subject, ignoring strand and frame. Ties are broken
/// deterministically.
pub unsafe extern "C" fn s_subject_compare_windows(vp1: *const c_void, vp2: *const c_void) -> i32 {
    /* w1 and w2 are the windows being compared */
    let w1: *mut s_WindowInfo = *vp1.cast_mut().cast();
    let w2: *mut s_WindowInfo = *vp2.cast_mut().cast();
    /* the subject ranges of the two windows */
    let sr1: *mut BlastCompo_SequenceRange = &raw mut (*w1).subject_range;
    let sr2: *mut BlastCompo_SequenceRange = &raw mut (*w2).subject_range;
    /* the query ranges of the two windows */
    let qr1: *mut BlastCompo_SequenceRange = &raw mut (*w1).query_range;
    let qr2: *mut BlastCompo_SequenceRange = &raw mut (*w2).query_range;

    let mut result: i32; /* result of the comparison */
    if 0 == ({
        result = CMP((*sr1).begin, (*sr2).begin);
        result
    }) && 0
        == ({
            result = CMP((*sr1).end, (*sr2).end);
            result
        })
        && 0 == ({
            result = CMP((*sr1).context, (*sr2).context);
            result
        })
        && 0 == ({
            result = CMP((*qr1).begin, (*qr2).begin);
            result
        })
        && 0 == ({
            result = CMP((*qr1).end, (*qr2).end);
            result
        })
    {
        result = CMP((*qr1).context, (*qr2).context);
    }
    result
}

pub unsafe extern "C-unwind" fn s_get_translated_length(length: i32, frame: i32, is_pos_based: i32) -> i32 {
    if is_pos_based != 0 {
        let f: i32 = if frame < 0 { ABS(frame) + 2 } else { frame - 1 };
        let nucl_length: i32 = (length - 5) / 2 + 2;
        return (nucl_length - f % 3) / 3;
    }

    (length - ABS(frame) + 1) / 3
}

/// Read a list of alignments from a translated search and create a
/// new array of pointers to s_WindowInfo so that each alignment is
/// contained in exactly one window. See s_WindowsFromAligns for the
/// meaning of the parameters. (@sa s_WindowsFromAligns).
///
/// @return 0 on success, -1 on out-of-memory
pub unsafe extern "C-unwind" fn s_windows_from_translated_aligns(
    alignments: *mut BlastCompo_Alignment,
    query_info: *mut BlastCompo_QueryInfo,
    hspcnt: i32,
    border: i32,
    sequence_length: i32,
    pwindows: *mut *mut *mut s_WindowInfo,
    n_windows: *mut i32,
    subject_is_translated: i32,
    is_pos_based: i32,
) -> i32 {
    let mut k: i32; /* iteration index */
    let windows: *mut *mut s_WindowInfo; /* the output list of windows */
    /* the current length of the
    list of joined windows */
    let mut length_joined: i32;
    /* represents the current
    alignment in the main loop */
    let mut align: *mut BlastCompo_Alignment;
    'error_return: {
        *n_windows = 0;
        *pwindows = calloc(hspcnt as usize, size_of::<*mut s_WindowInfo>()).cast();
        windows = *pwindows;
        if windows.is_null() {
            break 'error_return;
        }

        *n_windows = hspcnt;
        align = alignments;
        k = 0;
        while !align.is_null() {
            let frame: i32; /* translation frame */
            /* index of the query contained in the
            current HSP */
            let query_index: i32;
            let query_length: i32; /* length of the current query */
            /* length of the translation of the entire
            nucleotide sequence in this frame */
            let translated_length: i32;
            let begin: i32;
            /* interval in amino acid coordinates of
            the translated window */
            let end: i32;
            /* copy of the current alignment to add to the window */
            let mut align_copy: *mut BlastCompo_Alignment;
            frame = (*align).frame;
            query_index = (*align).query_index;
            query_length = (*query_info.offset(query_index as isize)).seq.length;
            translated_length = s_get_translated_length(sequence_length, frame, is_pos_based);

            align_copy = s_alignment_copy(align);
            if align_copy.is_null() {
                break 'error_return;
            }

            if subject_is_translated != 0 {
                begin = MAX(0, (*align).match_start - border);
                end = MIN(translated_length, (*align).match_end + border);
                *windows.offset(k as isize) =
                    s_window_info_new(begin, end, frame, 0, query_length, query_index, align_copy);
            } else {
                begin = MAX(0, (*align).query_start - border);
                end = MIN(query_length, (*align).query_end + border);
                /* for blastx, temporarily swap subject and query ranges*/
                *windows.offset(k as isize) =
                    s_window_info_new(begin, end, query_index, 0, sequence_length, 0, align_copy);
            }
            if (*windows.offset(k as isize)).is_null() {
                blast_compo_alignments_free(&raw mut align_copy, None);
                break 'error_return;
            }
            align = (*align).next;
            k += 1;
        }
        qsort(
            windows.cast(),
            hspcnt as usize,
            size_of::<*mut s_WindowInfo>(),
            Some(s_location_compare_windows),
        );

        /* Join windows that overlap or are too close together.  */
        length_joined = 0;
        k = 0;
        while k < hspcnt {
            /* for all windows in the
            original list */
            let window: *mut s_WindowInfo; /* window at this value of k */
            /* window at the next
            value of k, or NULL if
            no such window
            exists */
            let next_window: *mut s_WindowInfo;
            window = *windows.offset(k as isize);
            next_window = if k + 1 < hspcnt { *windows.offset((k + 1) as isize) } else { null_mut() };

            if !next_window.is_null()
                && (*window).subject_range.context == (*next_window).subject_range.context
                && (*window).query_range.context == (*next_window).query_range.context
                && (*window).subject_range.end >= (*next_window).subject_range.begin
            {
                /* Join the current window with the next window.  Do not add the
                current window to the output list. */
                s_window_info_join(next_window, windows.offset(k as isize));
            } else {
                /* Don't join the current window with the next window.  Add the
                current window to the output list instead */
                *windows.offset(length_joined as isize) = window;
                length_joined += 1;
            } /* end else don't join the current window with the next window */
            k += 1;
        } /* end for all windows in the original list */
        *n_windows = length_joined;

        k = length_joined;
        while k < hspcnt {
            *windows.offset(k as isize) = null_mut();
            k += 1;
        }

        /* for blastx, swap query and subject range */
        if subject_is_translated == 0 {
            k = 0;
            while k < length_joined {
                s_window_swap_range(*windows.offset(k as isize));
                k += 1;
            }
        }

        k = 0;
        while k < length_joined {
            s_distinct_alignments_sort(
                &raw mut (**windows.offset(k as isize)).align,
                (**windows.offset(k as isize)).hspcnt,
            );
            k += 1;
        }
        qsort(
            windows.cast(),
            *n_windows as usize,
            size_of::<*mut s_WindowInfo>(),
            Some(s_subject_compare_windows),
        );
        return 0; /* normal return */
    }
    if !windows.is_null() {
        k = 0;
        while k < *n_windows {
            if !(*windows.offset(k as isize)).is_null() {
                s_window_info_free(windows.offset(k as isize));
            }
            k += 1;
        }
        free(windows.cast());
    }
    *pwindows = null_mut();
    -1
}

/// Read a list of alignments from a protein search and create a
/// new array of pointers to s_WindowInfo so that each alignment is
/// contained in exactly one window.  See s_WindowsFromAligns for the
/// meaning of the parameters. (@sa s_WindowsFromAligns).
///
/// @return 0 on success, -1 on out-of-memory
pub unsafe extern "C-unwind" fn s_windows_from_protein_aligns(
    alignments: *mut BlastCompo_Alignment,
    query_info: *mut BlastCompo_QueryInfo,
    num_queries: i32,
    sequence_length: i32,
    pwindows: *mut *mut *mut s_WindowInfo,
    n_windows: *mut i32,
) -> i32 {
    let mut align: *mut BlastCompo_Alignment;
    let mut query_index: i32; /* index of the query */
    let mut query_length: i32; /* length of an individual query */
    let mut window_index: i32; /* index of a window in the window list */

    /* new list of windows */
    let mut windows: *mut *mut s_WindowInfo =
        calloc(num_queries as usize, size_of::<*mut s_WindowInfo>()).cast();
    'error_return: {
        *n_windows = 0;
        if windows.is_null() {
            break 'error_return;
        }
        *n_windows = num_queries;
        align = alignments;
        while !align.is_null() {
            let copied_align: *mut BlastCompo_Alignment;

            query_index = (*align).query_index;
            query_length = (*query_info.offset(query_index as isize)).seq.length;

            if (*windows.offset(query_index as isize)).is_null() {
                *windows.offset(query_index as isize) =
                    s_window_info_new(0, sequence_length, 0, 0, query_length, query_index, null_mut());
                if (*windows.offset(query_index as isize)).is_null() {
                    break 'error_return;
                }
            }
            copied_align = s_alignment_copy(align);
            if copied_align.is_null() {
                break 'error_return;
            }
            (*copied_align).next = (**windows.offset(query_index as isize)).align;
            (**windows.offset(query_index as isize)).align = copied_align;
            (**windows.offset(query_index as isize)).hspcnt += 1;
            align = (*align).next;
        }
        window_index = 0;
        query_index = 0;
        while query_index < num_queries {
            if !(*windows.offset(query_index as isize)).is_null() {
                *windows.offset(window_index as isize) = *windows.offset(query_index as isize);
                s_alignments_rev(&raw mut (**windows.offset(window_index as isize)).align);
                window_index += 1;
            }
            query_index += 1;
        }
        /* shrink to fit */
        {
            let mut new_windows: *mut *mut s_WindowInfo = null_mut();
            if window_index > 0 {
                new_windows =
                    realloc(windows.cast(), window_index as usize * size_of::<*mut s_WindowInfo>()).cast();
            }

            if new_windows.is_null() {
                break 'error_return;
            } else {
                windows = new_windows;
                *n_windows = window_index;
            }
        }
        qsort(
            windows.cast(),
            *n_windows as usize,
            size_of::<*mut s_WindowInfo>(),
            Some(s_subject_compare_windows),
        );
        *pwindows = windows;
        /* Normal return */
        return 0;
    }
    window_index = 0;
    while window_index < *n_windows {
        s_window_info_free(windows.offset(window_index as isize));
        window_index += 1;
    }
    free(windows.cast());
    -1
}

/// Read a list of alignments from a search (protein or translated) and
/// create a new array of pointers to s_WindowInfo so that each
/// alignment is contained in exactly one window.
///
/// @param alignments        a list of alignments from a translated
///                          search
/// @param query_info        information about the query/queries used
///                          in the search
/// @param hspcnt            number of alignments
/// @param numQueries        number of queries
/// @param border            border around windows; windows with
///                          overlapping borders will be joined.
/// @param sequence_length   length of the subject sequence, in
///                          nucleotides for translated searches or
///                          in amino acids for protein searches
/// @param *pwindows         the new array of windows
/// @param nWindows          the length of *pwindows
/// @param subject_is_translated    is the subject sequence translated?
///
/// @return 0 on success, -1 on out-of-memory
pub unsafe extern "C-unwind" fn s_windows_from_aligns(
    alignments: *mut BlastCompo_Alignment,
    query_info: *mut BlastCompo_QueryInfo,
    hspcnt: i32,
    num_queries: i32,
    border: i32,
    sequence_length: i32,
    pwindows: *mut *mut *mut s_WindowInfo,
    n_windows: *mut i32,
    query_is_translated: i32,
    subject_is_translated: i32,
    is_pos_based: i32,
) -> i32 {
    if subject_is_translated != 0 || query_is_translated != 0 {
        return s_windows_from_translated_aligns(
            alignments,
            query_info,
            hspcnt,
            border,
            sequence_length,
            pwindows,
            n_windows,
            subject_is_translated,
            is_pos_based,
        );
    } else {
        return s_windows_from_protein_aligns(
            alignments,
            query_info,
            num_queries,
            sequence_length,
            pwindows,
            n_windows,
        );
    }
}

/// Compute the amino acid composition of the sequence.
///
/// @param composition          the computed composition.
/// @param alphsize             the size of the alphabet
/// @param seq                  subject/query sequence data
/// @param range                the range of the given sequence data in
///                             the complete sequence
/// @param align                an alignment of the query to the
///                             subject range
/// @param for_subject          is this done for subject or for query?
pub unsafe extern "C-unwind" fn s_get_composition(
    composition: *mut Blast_AminoAcidComposition,
    alphsize: i32,
    seq: *mut BlastCompo_SequenceData,
    range: *mut BlastCompo_SequenceRange,
    align: *mut BlastCompo_Alignment,
    query_is_translated: Boolean,
    subject_is_translated: Boolean,
) {
    let data: *mut u8; /* sequence data for the subject */
    let length: i32; /* length of the subject portion of the alignment */
    /* [left, right) is the interval of the subject to use when
     * computing composition. The endpoints are offsets into the
     * subject_range. */
    let mut left: i32 = 0;
    let mut right: i32 = 0;

    data = (*seq).data;
    length = (*range).end - (*range).begin;
    if query_is_translated != 0 || subject_is_translated != 0 {
        let start: i32;
        let end: i32;
        start = (if query_is_translated != 0 { (*align).query_start } else { (*align).match_start })
            - (*range).begin;
        end =
            (if query_is_translated != 0 { (*align).query_end } else { (*align).match_end }) - (*range).begin;
        blast_get_composition_range(&raw mut left, &raw mut right, data, length, start, end);
    } else {
        /* Use the whole subject to compute the composition */
        left = 0;
        right = length;
    }
    blast_read_aa_composition(composition, alphsize, data.offset(left as isize), right - left);
}

/// Compute an e-value from a score and a set of statistical parameters
pub unsafe extern "C-unwind" fn s_evalue_from_score(score: i32, lambda: f64, log_k: f64, searchsp: f64) -> f64 {
    searchsp * exp(-(lambda * score as f64) + log_k)
}

/// The number of bits by which the score of a previously computed
/// alignment must exceed the score of the HSP under consideration for
/// a containment relationship to be reported by the isContained
/// routine.
pub const KAPPA_BIT_TOL: f64 = 2.0;

/// Return true if an alignment is contained in a previously-computed
/// alignment of sufficiently high score.
///
/// @param in_align            the alignment to be tested
/// @param alignments          list of alignments
/// @param lambda              Karlin-Altschul statistical parameter
pub unsafe extern "C-unwind" fn s_is_contained(
    in_align: *mut BlastCompo_Alignment,
    alignments: *mut BlastCompo_Alignment,
    lambda: f64,
) -> Boolean {
    /* represents the current alignment
    in the main loop */
    let mut align: *mut BlastCompo_Alignment;
    /* Endpoints of the alignment */
    let query_offset: i32 = (*in_align).query_start;
    let query_end: i32 = (*in_align).query_end;
    let subject_offset: i32 = (*in_align).match_start;
    let subject_end: i32 = (*in_align).match_end;
    let score: f64 = (*in_align).score as f64;
    let score_thresh: f64 = score + KAPPA_BIT_TOL * LOCAL_LN2 / lambda;

    align = alignments;
    while !align.is_null() {
        /* for all elements of alignments */
        if KAPPA_SIGN((*in_align).frame) == KAPPA_SIGN((*align).frame) {
            /* hsp1 and hsp2 are in the same query/subject frame */
            if KAPPA_CONTAINED_IN_HSP(
                (*align).query_start,
                (*align).query_end,
                query_offset,
                (*align).match_start,
                (*align).match_end,
                subject_offset,
            ) && KAPPA_CONTAINED_IN_HSP(
                (*align).query_start,
                (*align).query_end,
                query_end,
                (*align).match_start,
                (*align).match_end,
                subject_end,
            ) && score_thresh <= (*align).score as f64
            {
                return 1;
            }
        }
        align = (*align).next;
    }
    0
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_redo_align_params_free(pparams: *mut *mut Blast_RedoAlignParams) {
    if !(*pparams).is_null() {
        blast_matrix_info_free(&raw mut (**pparams).matrix_info);
        free((**pparams).gapping_params.cast());
        free((*pparams).cast());
        *pparams = null_mut();
    }
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_redo_align_params_new(
    pmatrix_info: *mut *mut Blast_MatrixInfo,
    pgapping_params: *mut *mut BlastCompo_GappingParams,
    compo_adjust_mode: ECompoAdjustModes,
    position_based: i32,
    query_is_translated: i32,
    subject_is_translated: i32,
    ccat_query_length: i32,
    cutoff_s: i32,
    cutoff_e: f64,
    do_link_hsps: i32,
    callbacks: *const Blast_RedoAlignCallbacks,
    near_identical_cutoff: f64,
) -> *mut Blast_RedoAlignParams {
    let params: *mut Blast_RedoAlignParams = malloc(size_of::<Blast_RedoAlignParams>()).cast();
    if !params.is_null() {
        (*params).matrix_info = *pmatrix_info;
        *pmatrix_info = null_mut();
        (*params).gapping_params = *pgapping_params;
        *pgapping_params = null_mut();

        (*params).compo_adjust_mode = compo_adjust_mode;
        (*params).position_based = position_based;
        (*params).re_pseudocounts = kReMatrixAdjustmentPseudocounts;
        (*params).query_is_translated = query_is_translated;
        (*params).subject_is_translated = subject_is_translated;
        (*params).ccat_query_length = ccat_query_length;
        (*params).cutoff_s = cutoff_s;
        (*params).cutoff_e = cutoff_e;
        (*params).do_link_hsps = do_link_hsps;
        (*params).callbacks = callbacks;
        (*params).near_identical_cutoff = near_identical_cutoff;
    } else {
        free((*pmatrix_info).cast());
        *pmatrix_info = null_mut();
        free((*pgapping_params).cast());
        *pgapping_params = null_mut();
    }
    params
}

pub const MINIMUM_LENGTH_NEAR_IDENTICAL: i32 = 50;

/// Compare two values, for use in sorting functions.
#[inline(always)]
pub fn CMP<T: PartialOrd>(a: T, b: T) -> i32 {
    if a > b { 1 } else if a < b { -1 } else { 0 }
}

/// Test of whether one set of HSP bounds is contained in another
#[inline(always)]
pub fn KAPPA_CONTAINED_IN_HSP(a: i32, b: i32, c: i32, d: i32, e: i32, f: i32) -> bool {
    (a <= c && b >= c) && (d <= f && e >= f)
}

/// A macro that defines the mathematical "sign" function
#[inline(always)]
pub fn KAPPA_SIGN(a: i32) -> i32 {
    if a > 0 { 1 } else if a < 0 { -1 } else { 0 }
}

/// this function is called for each align in the window, hence we need both
/// arguments
pub unsafe extern "C-unwind" fn s_preliminary_test_near_identical(
    query_info: *mut BlastCompo_QueryInfo,
    window: *mut s_WindowInfo,
    align: *mut BlastCompo_Alignment,
    cutoff: f64,
) -> Boolean {
    let query_index: i32;
    let query_length: i32;
    let align_len: i32;

    /* if cutoff > 0, use the more flexible test that allows for multiple HSPs,
    and gaps in the alignments */
    if cutoff > 0.0 {
        query_index = (*align).query_index;
        query_length = (*query_info.offset(query_index as isize)).seq.length;
        if (*align).match_end - (*align).match_start + 1 < MIN(query_length, MINIMUM_LENGTH_NEAR_IDENTICAL) {
            return FALSE;
        }

        align_len = MIN((*align).query_end - (*align).query_start, (*align).match_end - (*align).match_start);

        if ((*align).score as f64 / align_len as f64) < cutoff {
            return FALSE;
        }
    } else {
        /* Otherwise fallback to the old near identical test. This is left for
        compatibility with the code in c toolkit's tools/kappa.c */
        if (*window).hspcnt > 1 || (*window).hspcnt < 1 {
            return FALSE;
        }

        query_index = (*align).query_index;
        query_length = (*query_info.offset(query_index as isize)).seq.length;
        if (*align).query_end - (*align).query_start != (*align).match_end - (*align).match_start {
            return FALSE;
        }

        if (*align).match_end - (*align).match_start + 1 < MIN(query_length, MINIMUM_LENGTH_NEAR_IDENTICAL) {
            return FALSE;
        }
    }

    TRUE
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_redo_one_match(
    alignments: *mut *mut BlastCompo_Alignment,
    params: *mut Blast_RedoAlignParams,
    incoming_aligns: *mut BlastCompo_Alignment,
    hspcnt: i32,
    lambda: f64,
    matching_seq: *mut BlastCompo_MatchingSequence,
    ccat_query_length: i32,
    query_info: *mut BlastCompo_QueryInfo,
    num_queries: i32,
    matrix: *mut *mut i32,
    alphsize: i32,
    n_rrecord: *mut Blast_CompositionWorkspace,
    pvalue_for_this_pair: *mut f64,
    composition_test_index: i32,
    lambda_ratio: *mut f64,
) -> i32 {
    let mut status: i32 = 0; /* return status */

    let mut windows: *mut *mut s_WindowInfo = core::ptr::null_mut(); /* array of windows */
    let mut n_windows: i32 = 0; /* length of windows */
    let mut window_index: i32; /* loop index */
    let mut query_index: i32; /* index of the current query */
    /* which mode of composition adjustment is actually used? */
    let mut matrix_adjust_rule: EMatrixAdjustRule = eDontAdjustMatrix;

    /* fields of params, as local variables */
    let scaled_matrix_info: *mut Blast_MatrixInfo = (*params).matrix_info;
    let compo_adjust_mode: ECompoAdjustModes = (*params).compo_adjust_mode;
    let re_pseudocounts: i32 = (*params).re_pseudocounts;
    let query_is_translated: i32 = (*params).query_is_translated;
    let subject_is_translated: i32 = (*params).subject_is_translated;
    let gapping_params: *mut BlastCompo_GappingParams = (*params).gapping_params;
    let callbacks: *const Blast_RedoAlignCallbacks = (*params).callbacks;
    'function_level_cleanup: {
        debug_assert!((compo_adjust_mode as i32) < 2 || (*params).position_based == 0);
        query_index = 0;
        while query_index < num_queries {
            *alignments.offset(query_index as isize) = null_mut();
            query_index += 1;
        }
        status = s_windows_from_aligns(
            incoming_aligns,
            query_info,
            hspcnt,
            num_queries,
            kWindowBorder,
            (*matching_seq).length,
            &raw mut windows,
            &raw mut n_windows,
            query_is_translated,
            subject_is_translated,
            (*params).position_based,
        );
        if status != 0 {
            break 'function_level_cleanup;
        }
        /* for all windows */
        window_index = 0;
        while window_index < n_windows {
            let window: *mut s_WindowInfo; /* the current window */
            let mut in_align: *mut BlastCompo_Alignment; /* the current alignment */
            let mut hsp_index: i32; /* index of the current alignment */
            /* data for the current window */
            let mut subject: BlastCompo_SequenceData = core::mem::zeroed();
            let mut query: BlastCompo_SequenceData = core::mem::zeroed();
            /* the composition of this query */
            let query_composition: *mut Blast_AminoAcidComposition;
            /* are query and subject nearly
            identical in the aligned part?*/
            let mut near_identical_status: Boolean = TRUE;
            /* were query and subject nearly
            identical for previous alignmnet
            between the same query and subject*/
            let mut old_near_identical_status: Boolean = FALSE;

            /* False means that the subject
            sequence does not have biased
            segments. True means we do
            not know */
            let mut subject_maybe_biased: Boolean = TRUE;
            /* number of matrix adjustments done in this
            window; nearly identical alignments may be
            computed with different composition
            adjustment than other alignments due to using
            full subjects instead of segged ones */
            let mut num_adjustments: i32 = 0;
            'window_index_loop_cleanup: {
                window = *windows.offset(window_index as isize);
                query_index = (*(*window).align).query_index;
                query_composition = &raw mut (*query_info.offset(query_index as isize)).composition;

                /* for all alignments in this window */
                in_align = (*window).align;
                hsp_index = 0;
                while !in_align.is_null() {
                    /* if the fist HSP for the pair or subject may have biased
                    segments; if the subject is not biased, then segging is not
                    necessary so we do not have to check for near identical status */
                    if hsp_index == 0 || subject_maybe_biased != 0 {
                        near_identical_status = s_preliminary_test_near_identical(
                            query_info,
                            window,
                            in_align,
                            (*params).near_identical_cutoff,
                        );
                    }

                    /* if the first HSP for the pair or subject may have biased
                    segments and near identical status is different than for the
                    previous HSP */
                    if hsp_index == 0
                        || subject_maybe_biased != 0 && near_identical_status != old_near_identical_status
                    {
                        /* release previously allocated sequence data */
                        s_sequence_data_release(&raw mut subject);
                        s_sequence_data_release(&raw mut query);
                        status = ((*callbacks).get_range.unwrap_unchecked())(
                            matching_seq,
                            &raw mut (*window).subject_range,
                            &raw mut subject,
                            &raw mut (*query_info.offset(query_index as isize)).seq,
                            &raw mut (*window).query_range,
                            &raw mut query,
                            (*query_info.offset(query_index as isize)).words,
                            (*window).align,
                            near_identical_status,
                            compo_adjust_mode,
                            FALSE,
                            &raw mut subject_maybe_biased,
                        );

                        if status != 0 {
                            break 'window_index_loop_cleanup;
                        }
                    }

                    /* do frequency count for partial translated query */
                    if query_is_translated != 0 {
                        s_get_composition(
                            query_composition,
                            alphsize,
                            &raw mut query,
                            &raw mut (*window).query_range,
                            in_align,
                            TRUE,
                            FALSE,
                        );
                    }
                    /* if in_align is not contained in a higher-scoring
                     * alignment */
                    if s_is_contained(in_align, *alignments.offset(query_index as isize), lambda) == 0 {
                        let mut new_align: *mut BlastCompo_Alignment; /* the new alignment */
                        /* adjust_search_failed is true only if Blast_AdjustScores
                         * is called and returns a nonzero value */
                        let mut adjust_search_failed: i32 = 0;
                        if compo_adjust_mode != eNoCompositionBasedStats
                            && (subject_is_translated != 0
                                || hsp_index == 0
                                || near_identical_status != old_near_identical_status)
                        {
                            let mut subject_composition: Blast_AminoAcidComposition = core::mem::zeroed();
                            s_get_composition(
                                &raw mut subject_composition,
                                alphsize,
                                &raw mut subject,
                                &raw mut (*window).subject_range,
                                in_align,
                                FALSE,
                                subject_is_translated as Boolean,
                            );
                            adjust_search_failed = blast_adjust_scores(
                                matrix,
                                query_composition,
                                query.length,
                                &raw mut subject_composition,
                                subject.length,
                                scaled_matrix_info,
                                compo_adjust_mode,
                                re_pseudocounts,
                                n_rrecord,
                                &raw mut matrix_adjust_rule,
                                (*callbacks).calc_lambda,
                                pvalue_for_this_pair,
                                composition_test_index,
                                lambda_ratio,
                            );
                            if adjust_search_failed < 0 {
                                /* fatal error */
                                status = adjust_search_failed;
                                break 'window_index_loop_cleanup;
                            }
                            num_adjustments += 1;
                        }

                        if adjust_search_failed == 0 {
                            new_align = ((*callbacks).redo_one_alignment.unwrap_unchecked())(
                                in_align,
                                matrix_adjust_rule,
                                &raw mut query,
                                &raw mut (*window).query_range,
                                ccat_query_length,
                                &raw mut subject,
                                &raw mut (*window).subject_range,
                                (*matching_seq).length,
                                gapping_params,
                            );
                            if !new_align.is_null() && (*new_align).score >= (*params).cutoff_s {
                                s_with_distinct_ends(
                                    &raw mut new_align,
                                    alignments.offset(query_index as isize),
                                    (*callbacks).free_align_traceback,
                                    (num_adjustments == 1) as Boolean,
                                );
                            } else {
                                blast_compo_alignments_free(
                                    &raw mut new_align,
                                    (*callbacks).free_align_traceback,
                                );
                            }
                        }
                    } /* end if in_align is not contained...*/
                    old_near_identical_status = near_identical_status;
                    in_align = (*in_align).next;
                    hsp_index += 1;
                } /* end for all alignments in this window */
            }
            if !subject.data.is_null() {
                s_sequence_data_release(&raw mut subject);
            }
            if !query.data.is_null() {
                s_sequence_data_release(&raw mut query);
            }
            if status != 0 {
                break 'function_level_cleanup;
            }
            window_index += 1;
        } /* end for all windows */
    }
    if status != 0 {
        query_index = 0;
        while query_index < num_queries {
            blast_compo_alignments_free(
                alignments.offset(query_index as isize),
                (*callbacks).free_align_traceback,
            );
            query_index += 1;
        }
    }
    window_index = 0;
    while window_index < n_windows {
        s_window_info_free(windows.offset(window_index as isize));
        window_index += 1;
    }
    free(windows.cast());

    status
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_redo_one_match_smith_waterman(
    alignments: *mut *mut BlastCompo_Alignment,
    params: *mut Blast_RedoAlignParams,
    incoming_aligns: *mut BlastCompo_Alignment,
    hspcnt: i32,
    lambda: f64,
    log_k: f64,
    matching_seq: *mut BlastCompo_MatchingSequence,
    query_info: *mut BlastCompo_QueryInfo,
    num_queries: i32,
    matrix: *mut *mut i32,
    alphsize: i32,
    n_rrecord: *mut Blast_CompositionWorkspace,
    forbidden: *mut Blast_ForbiddenRanges,
    significant_matches: *mut BlastCompo_Heap,
    pvalue_for_this_pair: *mut f64,
    composition_test_index: i32,
    lambda_ratio: *mut f64,
) -> i32 {
    let mut status: i32 = 0; /* status return value */
    let mut windows: *mut *mut s_WindowInfo = null_mut(); /* array of windows */
    let mut n_windows: i32 = 0; /* length of windows */
    let mut window_index: i32; /* loop index */
    let mut query_index: i32; /* index of the current query */
    /* which mode of composition adjustment is actually used? */
    let mut matrix_adjust_rule: EMatrixAdjustRule = eDontAdjustMatrix;

    /* fields of params, as local variables */
    let scaled_matrix_info: *mut Blast_MatrixInfo = (*params).matrix_info;
    let compo_adjust_mode: ECompoAdjustModes = (*params).compo_adjust_mode;
    let position_based: i32 = (*params).position_based;
    let re_pseudocounts: i32 = (*params).re_pseudocounts;
    let query_is_translated: i32 = (*params).query_is_translated;
    let subject_is_translated: i32 = (*params).subject_is_translated;
    let do_link_hsps: i32 = (*params).do_link_hsps;
    let ccat_query_length: i32 = (*params).ccat_query_length;
    let gapping_params: *mut BlastCompo_GappingParams = (*params).gapping_params;
    let callbacks: *const Blast_RedoAlignCallbacks = (*params).callbacks;

    let gap_open: i32 = (*gapping_params).gap_open;
    let gap_extend: i32 = (*gapping_params).gap_extend;
    'function_level_cleanup: {
        debug_assert!((compo_adjust_mode as i32) < 2 || position_based == 0);
        query_index = 0;
        while query_index < num_queries {
            *alignments.offset(query_index as isize) = null_mut();
            query_index += 1;
        }
        /* Find the multiple translation windows used by tblastn queries. */
        status = s_windows_from_aligns(
            incoming_aligns,
            query_info,
            hspcnt,
            num_queries,
            kWindowBorder,
            (*matching_seq).length,
            &raw mut windows,
            &raw mut n_windows,
            query_is_translated,
            subject_is_translated,
            (*params).position_based,
        );
        if status != 0 {
            break 'function_level_cleanup;
        }
        /* We are performing a Smith-Waterman alignment */
        window_index = 0;
        while window_index < n_windows {
            /* for all window */
            let mut window: *mut s_WindowInfo = null_mut(); /* the current window */
            let mut subject: BlastCompo_SequenceData = core::mem::zeroed();
            /* subject data for this window */
            let mut query: BlastCompo_SequenceData = core::mem::zeroed(); /* query data for this window */
            let query_composition: *mut Blast_AminoAcidComposition;
            let searchsp: f64; /* effective search space */
            /*are query and subject nearly
            identical in the aligned part?*/
            let near_identical_status: Boolean;
            /* adjust_search_failed is true only if Blast_AdjustScores
             * is called and returns a nonzero value */
            let mut adjust_search_failed: i32 = FALSE as i32;
            'window_index_loop_cleanup: {
                window = *windows.offset(window_index as isize);
                query_index = (*window).query_range.context;
                query_composition = &raw mut (*query_info.offset(query_index as isize)).composition;

                near_identical_status = s_preliminary_test_near_identical(
                    query_info,
                    window,
                    (*window).align,
                    (*params).near_identical_cutoff,
                );

                status = ((*callbacks).get_range.unwrap_unchecked())(
                    matching_seq,
                    &raw mut (*window).subject_range,
                    &raw mut subject,
                    &raw mut (*query_info.offset(query_index as isize)).seq,
                    &raw mut (*window).query_range,
                    &raw mut query,
                    (*query_info.offset(query_index as isize)).words,
                    (*window).align,
                    near_identical_status,
                    compo_adjust_mode,
                    TRUE,
                    null_mut(),
                );

                if status != 0 {
                    break 'window_index_loop_cleanup;
                }

                /* do frequency count for partial translated query */
                if query_is_translated != 0 {
                    s_get_composition(
                        query_composition,
                        alphsize,
                        &raw mut query,
                        &raw mut (*window).query_range,
                        (*window).align,
                        TRUE,
                        FALSE,
                    );
                }
                searchsp = (*query_info.offset(query_index as isize)).eff_search_space;

                /* For Smith-Waterman alignments, adjust the search using the
                 * composition of the highest scoring alignment in window */
                if compo_adjust_mode != eNoCompositionBasedStats {
                    let mut subject_composition: Blast_AminoAcidComposition = core::mem::zeroed();
                    s_get_composition(
                        &raw mut subject_composition,
                        alphsize,
                        &raw mut subject,
                        &raw mut (*window).subject_range,
                        (*window).align,
                        FALSE,
                        subject_is_translated as Boolean,
                    );
                    adjust_search_failed = blast_adjust_scores(
                        matrix,
                        query_composition,
                        query.length,
                        &raw mut subject_composition,
                        subject.length,
                        scaled_matrix_info,
                        compo_adjust_mode,
                        re_pseudocounts,
                        n_rrecord,
                        &raw mut matrix_adjust_rule,
                        (*callbacks).calc_lambda,
                        pvalue_for_this_pair,
                        composition_test_index,
                        lambda_ratio,
                    );
                    if adjust_search_failed < 0 {
                        /* fatal error */
                        status = adjust_search_failed;
                        break 'window_index_loop_cleanup;
                    }
                }
                if adjust_search_failed == 0 {
                    /* BlastCompo_AdjustSearch ran without error; compute the new
                    alignments. */
                    /* score computed by the
                     * Smith-Waterman algorithm. */
                    let mut a_sw_score: i32 = 0;
                    /* True if the score/evalue of
                     * the Smith-Waterman alignment
                     * is significant. */
                    let mut alignment_is_significant: i32;
                    blast_forbidden_ranges_clear(forbidden);
                    loop {
                        let mut match_end: i32 = 0;
                        /* end points of the alignments
                         * computed by the Smith-Waterman
                         * algorithm. */
                        let mut query_end: i32 = 0;
                        status = blast_smith_waterman_score_only(
                            &raw mut a_sw_score,
                            &raw mut match_end,
                            &raw mut query_end,
                            subject.data,
                            subject.length,
                            query.data,
                            query.length,
                            matrix,
                            gap_open,
                            gap_extend,
                            position_based,
                            forbidden,
                        );
                        if status != 0 {
                            break 'window_index_loop_cleanup;
                        }

                        if do_link_hsps != 0 {
                            alignment_is_significant = (a_sw_score >= (*params).cutoff_s) as i32;
                        } else {
                            /* evalue as computed by the
                             * Smith-Waterman algorithm */
                            let new_sw_evalue: f64;
                            new_sw_evalue = s_evalue_from_score(a_sw_score, lambda, log_k, searchsp);

                            alignment_is_significant = (new_sw_evalue < (*params).cutoff_e) as i32;
                            if (*alignments.offset(query_index as isize)).is_null() {
                                /* this is the most significant alignment; if
                                 * it will not be accepted, no alignments from
                                 * this match will */
                                alignment_is_significant = (alignment_is_significant != 0
                                    && blast_compo_heap_would_insert(
                                        /* There is one heap per query. C uses the frame's index
                                        also for blastx, past the end of the heaps. */
                                        significant_matches.offset(
                                            (if query_is_translated != 0 { query_index / 6 } else { query_index })
                                                as isize,
                                        ),
                                        new_sw_evalue,
                                        a_sw_score,
                                        (*matching_seq).index,
                                    ) != 0) as i32;
                            }
                        }
                        /* Nothing is left to align. C goes on for ever if the limit lets a score of 0 pass. */
                        if a_sw_score <= 0 && (*window).hspcnt > 1 {
                            alignment_is_significant = FALSE as i32;
                        }
                        if alignment_is_significant != 0 {
                            /* the redone alignment */
                            let mut new_align: *mut BlastCompo_Alignment = core::ptr::null_mut();
                            let mut match_start: i32 = 0;
                            /* the start of the
                             * alignment in the
                             * match/query sequence */
                            let mut query_start: i32 = 0;
                            /* score found by the SW
                            algorithm run in reverse */
                            let mut updated_score: i32 = 0;
                            status = blast_smith_waterman_find_start(
                                &raw mut updated_score,
                                &raw mut match_start,
                                &raw mut query_start,
                                subject.data,
                                subject.length,
                                query.data,
                                matrix,
                                gap_open,
                                gap_extend,
                                match_end,
                                query_end,
                                a_sw_score,
                                position_based,
                                forbidden,
                            );
                            if status != 0 {
                                break 'window_index_loop_cleanup;
                            }
                            status = ((*callbacks).new_xdrop_align.unwrap_unchecked())(
                                &raw mut new_align,
                                &raw mut query_end,
                                &raw mut match_end,
                                query_start,
                                match_start,
                                a_sw_score,
                                &raw mut query,
                                &raw mut (*window).query_range,
                                ccat_query_length,
                                &raw mut subject,
                                &raw mut (*window).subject_range,
                                (*matching_seq).length,
                                gapping_params,
                                matrix_adjust_rule,
                            );
                            if status != 0 {
                                break 'window_index_loop_cleanup;
                            }
                            (*new_align).next = *alignments.offset(query_index as isize);
                            *alignments.offset(query_index as isize) = new_align;

                            if (*window).hspcnt > 1 {
                                /* We may compute more alignments; make the range
                                of the current alignment forbidden */
                                status = blast_forbidden_ranges_push(
                                    forbidden,
                                    query_start,
                                    query_end,
                                    match_start,
                                    match_end,
                                );
                            }
                            if status != 0 {
                                break 'window_index_loop_cleanup;
                            }
                        }
                        /* end if the next local alignment is significant */
                        if !(alignment_is_significant != 0 && (*window).hspcnt > 1) {
                            break;
                        }
                    }
                    /* end do..while the next local alignment is significant, and
                     * the original blast search found more than one alignment. */
                } /* end if BlastCompo_AdjustSearch ran without error.  */
            }
            if !subject.data.is_null() {
                s_sequence_data_release(&raw mut subject);
            }
            if !query.data.is_null() {
                s_sequence_data_release(&raw mut query);
            }
            if status != 0 {
                break 'function_level_cleanup;
            }
            window_index += 1;
        } /* end for all windows */
    }
    if status != 0 {
        query_index = 0;
        while query_index < num_queries {
            blast_compo_alignments_free(
                alignments.offset(query_index as isize),
                (*callbacks).free_align_traceback,
            );
            query_index += 1;
        }
    }
    window_index = 0;
    while window_index < n_windows {
        s_window_info_free(windows.offset(window_index as isize));
        window_index += 1;
    }
    free(windows.cast());

    status
}

/// Documented in redo_alignment.h.
pub unsafe extern "C-unwind" fn blast_compo_early_termination(
    evalue: f64,
    significant_matches: *mut BlastCompo_Heap,
    num_queries: i32,
) -> i32 {
    let mut i: i32;
    i = 0;
    while i < num_queries {
        if blast_compo_heap_filled_to_cutoff(significant_matches.offset(i as isize)) != 0 {
            let ecutoff: f64 = (*significant_matches.offset(i as isize)).ecutoff;
            /* Only matches with evalue <= ethresh will be saved. */
            if evalue <= EVALUE_STRETCH as f64 * ecutoff {
                /* The evalue if this match is sufficiently small
                 * that we want to redo it to try to obtain an
                 * alignment with evalue smaller than ecutoff. */
                return FALSE as i32;
            }
        } else {
            return FALSE as i32;
        }
        i += 1;
    }
    TRUE as i32
}
