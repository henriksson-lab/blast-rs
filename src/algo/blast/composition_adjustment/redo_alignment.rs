//! Port of `include/algo/blast/composition_adjustment/redo_alignment.h` and `src/algo/blast/composition_adjustment/redo_alignment.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::composition_adjustment::compo_heap::{BlastCompo_Heap, blast_compo_heap_filled_to_cutoff, blast_compo_heap_would_insert};
use crate::algo::blast::composition_adjustment::composition_adjustment::{Blast_AminoAcidComposition, Blast_CompositionWorkspace, Blast_MatrixInfo, blast_adjust_scores, blast_get_composition_range, blast_read_aa_composition};
use crate::algo::blast::composition_adjustment::composition_constants::{ECompoAdjustModes, EMatrixAdjustRule, eDontAdjustMatrix, eNoCompositionBasedStats};
use crate::algo::blast::composition_adjustment::smith_waterman::{Blast_ForbiddenRanges, blast_forbidden_ranges_clear, blast_forbidden_ranges_push, blast_smith_waterman_find_start, blast_smith_waterman_score_only};
use crate::algo::blast::core::ncbi_std::{ABS, MAX, MIN};
use ncbi_toolkit::c_compat::{exp, qsort_slice};

// ===== include/algo/blast/composition_adjustment/redo_alignment.h =====

/// Within the composition adjustment module, an object of type
/// BlastCompo_Alignment represents a distinct alignment of the query
/// sequence to the current subject sequence.  These objects are
/// typically part of a singly linked list of distinct alignments,
/// stored in the reverse of the order in which they were computed.
///
/// `C` is the information about the alignment that the caller has, `void*` in the original.
pub struct BlastCompo_Alignment<C> {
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
    pub context: C,
    /// the next alignment in the
    /// list
    pub next: AlignmentList<C>,
}

/// A list of alignments, which owns them
pub type AlignmentList<C> = Option<Box<BlastCompo_Alignment<C>>>;

impl<C> Drop for BlastCompo_Alignment<C> {
    /// Frees the rest of the list one by one, as it may be too long for a recursion.
    fn drop(&mut self) {
        let mut align = self.next.take();
        while let Some(mut this_align) = align {
            align = this_align.next.take();
        }
    }
}

/// The alignments of a list
pub fn alignments_iter<C>(list: &AlignmentList<C>) -> impl Iterator<Item = &BlastCompo_Alignment<C>> {
    core::iter::successors(list.as_deref(), |align| align.next.as_deref())
}

/// Parameters used to compute gapped alignments
#[derive(Clone, Copy)]
pub struct BlastCompo_GappingParams {
    /// penalty for opening a gap
    pub gap_open: i32,
    /// penalty for extending a gapped alignment by
    /// one residue
    pub gap_extend: i32,
    /// for x-drop algorithms, once a path falls below
    /// the best score by this (positive) amount, the
    /// path is no longer searched
    pub x_dropoff: i32,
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
#[derive(Default)]
pub struct BlastCompo_SequenceData {
    /// the memory of the data. The original has zeros around the
    /// data, and at least one before it.
    buffer: Vec<u8>,
    /// where in buffer the data starts
    start: usize,
    /// the length of data. It is negative for some ranges, see
    /// blast_get_composition_range().
    pub length: i32,
}

impl BlastCompo_SequenceData {
    /// `buffer` with a zero before and after the data
    pub fn new(buffer: Vec<u8>) -> Self {
        assert!(buffer.len() >= 2);
        BlastCompo_SequenceData { start: 1, length: buffer.len() as i32 - 2, buffer }
    }

    /// The data, which is empty if the length is negative
    pub fn data(&self) -> &[u8] {
        &self.buffer[self.start..][..MAX(self.length, 0) as usize]
    }

    /// `length` bytes from `begin`, which may be after the data, but not after its memory
    pub fn part(&self, begin: i32, length: i32) -> &[u8] {
        &self.buffer[self.start..][begin as usize..][..length as usize]
    }

    /// The data from its first byte to the end of the memory, for the functions of the core that
    /// get a pointer. There is a byte before it.
    pub fn as_mut_ptr(&mut self) -> *mut u8 {
        self.buffer[self.start - 1..].as_mut_ptr().wrapping_add(1)
    }

    /// Fit the data to the range.
    pub fn fit(&mut self, range: &BlastCompo_SequenceRange) {
        self.start += range.begin as usize;
        self.buffer[self.start - 1] = 0;
        self.length = range.end - range.begin;
    }

    pub fn is_empty(&self) -> bool {
        self.buffer.is_empty()
    }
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
pub struct BlastCompo_MatchingSequence<L> {
    /// length of this matching sequence
    pub length: i32,
    /// index of this sequence in the database
    pub index: i32,
    /// holds any sort of data that is
    /// necessary for callbacks to access
    /// the sequence
    pub local_data: L,
}

/// Collected information about a query
pub struct BlastCompo_QueryInfo<'a> {
    /// origin of the query in a
    /// concatenated query
    pub origin: i32,
    /// sequence data for the query
    pub seq: &'a [u8],
    /// the composition of
    /// the query
    pub composition: Blast_AminoAcidComposition,
    /// effective search space of searches
    /// involving this query
    pub eff_search_space: f64,
    /// list words in the query, needed for
    /// testing whether the query and a subject
    /// are nearly identical
    pub words: Vec<u64>,
}

/// Function type: calculate the statistical parameter Lambda from a
/// set of score probabilities.
///
/// @param probs            an array of score probabilities
/// @param min_score        the score corresponding to probs[0]
/// @param max_score        the largest score in the probs array
/// @param lambda0          an initial guess for Lambda
/// @return Lambda
pub type calc_lambda_type = fn(&mut [f64], i32, i32, f64) -> f64;

/// Callbacks used by Blast_RedoOneMatch and
/// Blast_RedoOneMatchSmithWaterman routines
///
/// The original has a structure of function pointers, whose data are the `void*` of
/// BlastCompo_GappingParams, BlastCompo_Alignment and BlastCompo_MatchingSequence.
pub trait Blast_RedoAlignCallbacks {
    /// what is needed to access a matching sequence
    type LocalData;
    /// information about an existing alignment
    type Context: Clone;
    /// traceback of a new alignment
    type Traceback;

    /// The scoring matrix that the alignments are computed with
    fn matrix(&mut self) -> Vec<&mut [i32]>;

    /// @sa calc_lambda_type
    fn calc_lambda(probs: &mut [f64], min_score: i32, max_score: i32, lambda0: f64) -> f64;

    /// Get a range of data for a sequence.
    ///
    /// @param sequence        a sequence
    /// @param s_range         the range to get
    /// @param seq_data        the matching sequence data obtained
    /// @param query           the sequence of the query
    /// @param q_range         the range of the query to get
    /// @param query_data      the query data obtained
    /// @param query_words     a list of hashes of query words (used for testing
    ///                        for near identical sequences)
    /// @param align           information about the alignment between query and subject
    /// @param should_test_identical did alignment pass a preliminary test in
    ///                       redo_alignment.c that indicates the sequence
    ///                        pieces may be near identical
    /// @param subject_maybe_biased If false, subject is not biased, otherwise it is
    ///                             unknown [in|out]
    fn get_range(
        &mut self,
        sequence: &BlastCompo_MatchingSequence<Self::LocalData>,
        s_range: &BlastCompo_SequenceRange,
        seq_data: &mut BlastCompo_SequenceData,
        query: &[u8],
        q_range: &BlastCompo_SequenceRange,
        query_data: &mut BlastCompo_SequenceData,
        query_words: &[u64],
        align: &BlastCompo_Alignment<Self::Context>,
        should_test_identical: bool,
        compo_adjust_mode: ECompoAdjustModes,
        is_smith_waterman: bool,
        subject_maybe_biased: Option<&mut bool>,
    ) -> i32;

    /// Calculate the traceback for one alignment by
    /// performing an x-drop alignment in both directions
    ///
    /// @param in_align         the existing alignment, without traceback
    /// @param matrix_adjust_rule   rule used to compute the scoring matrix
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
    fn redo_one_alignment(
        &mut self,
        in_align: &BlastCompo_Alignment<Self::Context>,
        matrix_adjust_rule: EMatrixAdjustRule,
        query_data: &mut BlastCompo_SequenceData,
        query_range: &BlastCompo_SequenceRange,
        ccat_query_length: i32,
        subject_data: &mut BlastCompo_SequenceData,
        subject_range: &BlastCompo_SequenceRange,
        full_subject_length: i32,
        gapping_params: &BlastCompo_GappingParams,
    ) -> AlignmentList<Self::Traceback>;

    /// Calculate the traceback for one alignment by
    /// performing an x-drop alignment in the forward direction, possibly
    /// increasing the x-drop parameter until the desired score is
    /// attained.
    ///
    /// The start, end and score of the alignment should be obtained
    /// using the Smith-Waterman algorithm before this routine is called.
    ///
    /// @param *pnew_align      the new alignment
    /// @param *pquery_end      on entry, the end of the alignment in the
    ///                         query, as computed by the Smith-Waterman
    ///                         algorithm.  On exit, the end as computed by
    ///                         the x-drop algorithm
    /// @param *pmatch_end      like as *pquery_end, but for the subject
    ///                         sequence
    /// @param query_start      the starting point in the query
    /// @param match_start      the starting point in the subject
    /// @param score            the score of the alignment, as computed by
    ///                         the Smith-Waterman algorithm
    /// The others are those of redo_one_alignment().
    /// @return   0 on success, -1 for out-of-memory error
    fn new_xdrop_align(
        &mut self,
        pnew_align: &mut AlignmentList<Self::Traceback>,
        pquery_end: &mut i32,
        pmatch_end: &mut i32,
        query_start: i32,
        match_start: i32,
        score: i32,
        query: &mut BlastCompo_SequenceData,
        query_range: &BlastCompo_SequenceRange,
        ccat_query_length: i32,
        subject: &mut BlastCompo_SequenceData,
        subject_range: &BlastCompo_SequenceRange,
        full_subject_length: i32,
        gapping_params: &BlastCompo_GappingParams,
        matrix_adjust_rule: EMatrixAdjustRule,
    ) -> i32;
}

/// A parameter block for the Blast_RedoOneMatch and
/// Blast_RedoOneMatchSmithWaterman routines
pub struct Blast_RedoAlignParams {
    /// information about the scoring
    /// matrix used
    pub matrix_info: Blast_MatrixInfo,
    /// parameters for performing a
    /// gapped alignment
    pub gapping_params: BlastCompo_GappingParams,
    /// composition adjustment mode
    pub compo_adjust_mode: ECompoAdjustModes,
    /// true if the search is position-based
    pub position_based: bool,
    /// number of pseudocounts to use in
    /// relative-entropy based composition
    /// adjustment.
    pub re_pseudocounts: i32,
    /// true if the subject is translated
    pub subject_is_translated: bool,
    /// true if the query is translated
    pub query_is_translated: bool,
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
    pub do_link_hsps: bool,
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
pub struct s_WindowInfo<C> {
    /// range of the query
    /// included in this window
    pub query_range: BlastCompo_SequenceRange,
    /// range of the subject
    /// included in this window
    pub subject_range: BlastCompo_SequenceRange,
    /// list of existing alignments
    /// contained in this window
    pub align: AlignmentList<C>,
    /// number of alignment in
    /// this window
    pub hspcnt: i32,
}

/// Documented in redo_alignment.h.
pub fn blast_compo_alignment_new<C>(
    score: i32,
    matrix_adjust_rule: EMatrixAdjustRule,
    query_start: i32,
    query_end: i32,
    query_index: i32,
    match_start: i32,
    match_end: i32,
    frame: i32,
    context: C,
) -> Box<BlastCompo_Alignment<C>> {
    Box::new(BlastCompo_Alignment {
        score,
        matrix_adjust_rule,
        query_index,
        query_start,
        query_end,
        match_start,
        match_end,
        frame,
        context,
        next: None,
    })
}

/// Documented in redo_alignment.h.
pub fn blast_compo_alignments_free<C>(palign: &mut AlignmentList<C>) {
    *palign = None;
}

/// Reverse a list of BlastCompo_Alignments.
pub fn s_alignments_rev<C>(plist: &mut AlignmentList<C>) {
    let mut list = plist.take(); /* the forward list */
    let mut new_list = None; /* the reversed list */
    while let Some(mut align) = list {
        list = align.next.take();
        align.next = new_list;
        new_list = Some(align);
    }
    *plist = new_list;
}

/// Compare two BlastCompo_Alignments.
pub fn s_alignment_cmp<C>(a: &BlastCompo_Alignment<C>, b: &BlastCompo_Alignment<C>) -> i32 {
    let mut result: i32 = CMP(b.score, a.score);
    if result == 0 {
        result = CMP(a.match_start, b.match_start);
    }
    if result == 0 {
        result = CMP(b.match_end, a.match_end);
    }
    if result == 0 {
        result = CMP(a.query_start, b.query_start);
    }
    if result == 0 {
        /* if all other tests cannot distinguish the alignments, then
         * the final test is the result */
        result = CMP(b.query_end, a.query_end);
    }
    result
}

/// Temporary function to determine whether alignments are sorted
pub fn s_alignments_are_sorted<C>(alignments: &AlignmentList<C>) -> bool {
    alignments_iter(alignments).all(|align| align.next.as_ref().is_none_or(|next| next.score <= align.score))
}

/// Calculate the length of a list of BlastCompo_Alignment objects.
///  This is an O(n) operation
pub fn s_distinct_alignments_length<C>(list: &AlignmentList<C>) -> i32 {
    alignments_iter(list).count() as i32
}

/// Sort a list of Blast_Compo_Alignment objects, using s_AlignmentCmp
/// comparison function.  The mergesort sorting algorithm is used.
///
/// @param *plist        the list to be sorted
/// @param hspcnt        the length of the list
pub fn s_distinct_alignments_sort<C>(plist: &mut AlignmentList<C>, hspcnt: i32) {
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_distinct_alignments_length(plist) == hspcnt);
    }
    if hspcnt > 1 {
        let mut leftlist: AlignmentList<C>;
        let mut rightlist: AlignmentList<C>;
        let leftcnt: i32;
        let rightcnt: i32;

        /* Split the list in half */
        leftcnt = hspcnt / 2;
        rightcnt = hspcnt - leftcnt;

        leftlist = plist.take();
        /* Find the point to split the list */
        let mut split = &mut leftlist;
        for _ in 0..leftcnt {
            if let Some(align) = split {
                split = &mut align.next;
            } else {
                break;
            }
        }
        rightlist = split.take();

        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_distinct_alignments_length(&rightlist) == rightcnt);
            debug_assert!(s_distinct_alignments_length(&leftlist) == leftcnt);
        }
        /* Sort the two lists */
        if leftcnt > 1 {
            s_distinct_alignments_sort(&mut leftlist, leftcnt);
        }
        if rightcnt > 1 {
            s_distinct_alignments_sort(&mut rightlist, rightcnt);
        }

        /* And then merge them */
        let mut tail = &mut *plist;
        while let (Some(left), Some(right)) = (&leftlist, &rightlist) {
            let from = if s_alignment_cmp(left, right) < 0 { &mut leftlist } else { &mut rightlist };
            let mut elt = from.take().expect("neither list is empty");
            *from = elt.next.take();
            tail = &mut tail.insert(elt).next;
        }
        *tail = leftlist.or(rightlist);
        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_distinct_alignments_length(plist) == hspcnt);
            debug_assert!(s_alignments_are_sorted(plist));
        }
    }
}

/// Copy a BlastCompo_Alignment, setting the next field to NULL
pub fn s_alignment_copy<C: Clone>(align: &BlastCompo_Alignment<C>) -> Box<BlastCompo_Alignment<C>> {
    blast_compo_alignment_new(
        align.score,
        align.matrix_adjust_rule,
        align.query_start,
        align.query_end,
        align.query_index,
        align.match_start,
        align.match_end,
        align.frame,
        align.context.clone(),
    )
}

/// Do given alignments have the same left or right end point
pub fn s_is_same_end_point<C>(new_align: &BlastCompo_Alignment<C>, align: &BlastCompo_Alignment<C>) -> bool {
    debug_assert!(new_align.frame == align.frame);
    align.query_start == new_align.query_start && align.match_start == new_align.match_start
        || align.query_end == new_align.query_end && align.match_end == new_align.match_end
}

/// Does at least one end point of newAlign is contined within align and lies
/// on the same diagnol as the same end point of align
pub fn s_is_similar_end_point<C>(new_align: &BlastCompo_Alignment<C>, align: &BlastCompo_Alignment<C>) -> bool {
    /* ASSERT(newAlign->frame == align->frame); */
    /* is start of newAlign contained within align */
    let start_contained: bool = KAPPA_CONTAINED_IN_HSP(
        align.query_start,
        align.query_end,
        new_align.query_start,
        align.match_start,
        align.match_end,
        new_align.match_start,
    );
    /* is end of newAlign contained within align */
    let end_contained: bool = KAPPA_CONTAINED_IN_HSP(
        align.query_start,
        align.query_end,
        new_align.query_end,
        align.match_start,
        align.match_end,
        new_align.match_end,
    );

    /* does either end point of newAlign lie on the same diagonal as the same
    end point of align */
    start_contained && new_align.query_start - new_align.match_start == align.query_start - align.match_start
        || end_contained && new_align.query_end - new_align.match_end == align.query_end - align.match_end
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
/// @param is_same_adjustment    were all compared HSPs computed with the same
///                              composition adjustment; Nearly identical
///                              alignments are computed with exact subjects,
///                              and others with segged subjects, hence nearly
///                              identical alignments may extend farther; this
///                              makes comparing end points more difficult
pub fn s_with_distinct_ends<C>(
    p_new_align: &mut AlignmentList<C>,
    p_old_alignments: &mut AlignmentList<C>,
    is_same_adjustment: bool,
) {
    /* Deference the input parameters. */
    let Some(mut new_align) = p_new_align.take() else {
        return;
    };
    /* true if the new alignment
    may be added to the list */
    let mut include_new_align = true;

    for align in alignments_iter(p_old_alignments) {
        /* If all HSPs were computed with the same adjustment (and subject
        segging), then simply compare end points. Otherwise, check if the
        end point of the new HSPs is contained within an old one and
        whether it lies on the same diagonal as the end point of the old
        HSP. */
        if align.frame == new_align.frame
            && (is_same_adjustment && s_is_same_end_point(&new_align, align)
                || !is_same_adjustment && s_is_similar_end_point(&new_align, align))
        {
            /* At least one of the endpoints of newAlign matches an endpoint
            of align. */
            if new_align.score <= align.score {
                /* newAlign cannot be added to the list. */
                include_new_align = false;
                break;
            }
        }
    }
    if include_new_align {
        let mut align = p_old_alignments.take();
        let frame = new_align.frame;
        let start = (new_align.query_start, new_align.match_start);
        let end = (new_align.query_end, new_align.match_end);
        /* tail of the list being created */
        let mut tail = &mut new_align.next;

        while let Some(mut this_align) = align {
            align = this_align.next.take();
            if this_align.frame == frame
                && ((this_align.query_start, this_align.match_start) == start
                    || (this_align.query_end, this_align.match_end) == end)
            {
                /* The alignment shares an end with newAlign; */
                /* delete it. */
                blast_compo_alignments_free(&mut Some(this_align));
            } else {
                /* The alignment does not share an end with newAlign; */
                /* add it to the output list. */
                tail = &mut tail.insert(this_align).next;
            }
        } /* end while align != NULL */
        *p_old_alignments = Some(new_align);
    } else {
        /* do not include_new_align */
        blast_compo_alignments_free(&mut Some(new_align));
    } /* end else do not include newAlign */
}

/// Release the data associated with this object.
pub fn s_sequence_data_release(self_: &mut BlastCompo_SequenceData) {
    *self_ = Default::default();
}

/// Create and initialize a new s_WindowInfo.
///
/// Parameters to this function correspond directly to fields of
/// s_WindowInfo.
pub fn s_window_info_new<C>(
    begin: i32,
    end: i32,
    context: i32,
    query_origin: i32,
    query_length: i32,
    query_index: i32,
    align: AlignmentList<C>,
) -> s_WindowInfo<C> {
    s_WindowInfo {
        subject_range: BlastCompo_SequenceRange { begin, end, context },
        query_range: BlastCompo_SequenceRange {
            begin: query_origin,
            end: query_origin + query_length,
            context: query_index,
        },
        hspcnt: alignments_iter(&align).count() as i32,
        align,
    }
}

/// Swap the query and subject range
pub fn s_window_swap_range<C>(self_: &mut s_WindowInfo<C>) {
    core::mem::swap(&mut self_.subject_range, &mut self_.query_range);
}

/// Free an instance of s_WindowInfo.
///
/// @param window   the window to be freed
pub fn s_window_info_free<C>(mut window: s_WindowInfo<C>) {
    blast_compo_alignments_free(&mut window.align);
}

/// Join two instance of s_WindowInfo into a single window
///
/// @param win1      on entry, one of the two windows to be joined; on exit
///                  the combined window
/// @param win2      the other window to be joined
pub fn s_window_info_join<C>(win1: &mut s_WindowInfo<C>, mut win2: s_WindowInfo<C>) {
    /* subject ranges for the two windows */
    let sbjct_range1 = &mut win1.subject_range;
    let sbjct_range2 = &win2.subject_range;

    debug_assert!(sbjct_range1.context == sbjct_range2.context);
    debug_assert!(win1.query_range.context == win2.query_range.context);

    sbjct_range1.begin = MIN(sbjct_range1.begin, sbjct_range2.begin);
    sbjct_range1.end = MAX(sbjct_range1.end, sbjct_range2.end);
    win1.hspcnt += win2.hspcnt;

    let mut tail = &mut win1.align;
    while let Some(align) = tail {
        tail = &mut align.next;
    }
    *tail = win2.align.take();

    s_window_info_free(win2);
}

/// A comparison routine used to sort a list of windows, first by frame
/// and then by location.
pub fn s_location_compare_windows<C>(w1: &s_WindowInfo<C>, w2: &s_WindowInfo<C>) -> i32 {
    /* the subject and query ranges of the two windows */
    let (sr1, sr2) = (&w1.subject_range, &w2.subject_range);
    let (qr1, qr2) = (&w1.query_range, &w2.query_range);

    let mut result: i32 = CMP(qr1.context, qr2.context); /* result of the comparison */
    if result == 0 {
        result = CMP(sr1.context, sr2.context);
    }
    if result == 0 {
        result = CMP(sr1.begin, sr2.begin);
    }
    if result == 0 {
        result = CMP(sr1.end, sr2.end);
    }
    if result == 0 {
        result = CMP(qr1.begin, qr2.begin);
    }
    if result == 0 {
        result = CMP(qr1.end, qr2.end);
    }
    result
}

/// A comparison routine used to sort a list of windows by position in
/// the subject, ignoring strand and frame. Ties are broken
/// deterministically.
pub fn s_subject_compare_windows<C>(w1: &s_WindowInfo<C>, w2: &s_WindowInfo<C>) -> i32 {
    /* the subject and query ranges of the two windows */
    let (sr1, sr2) = (&w1.subject_range, &w2.subject_range);
    let (qr1, qr2) = (&w1.query_range, &w2.query_range);

    let mut result: i32 = CMP(sr1.begin, sr2.begin); /* result of the comparison */
    if result == 0 {
        result = CMP(sr1.end, sr2.end);
    }
    if result == 0 {
        result = CMP(sr1.context, sr2.context);
    }
    if result == 0 {
        result = CMP(qr1.begin, qr2.begin);
    }
    if result == 0 {
        result = CMP(qr1.end, qr2.end);
    }
    if result == 0 {
        result = CMP(qr1.context, qr2.context);
    }
    result
}

pub fn s_get_translated_length(length: i32, frame: i32, is_pos_based: bool) -> i32 {
    if is_pos_based {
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
/// @return 0 on success
pub fn s_windows_from_translated_aligns<C: Clone>(
    alignments: &AlignmentList<C>,
    query_info: &[BlastCompo_QueryInfo],
    hspcnt: i32,
    border: i32,
    sequence_length: i32,
    pwindows: &mut Vec<s_WindowInfo<C>>,
    subject_is_translated: bool,
    is_pos_based: bool,
) -> i32 {
    let mut windows: Vec<s_WindowInfo<C>> = Vec::with_capacity(hspcnt as usize);

    for align in alignments_iter(alignments) {
        /* translation frame */
        let frame: i32 = align.frame;
        /* index of the query contained in the
        current HSP */
        let query_index: i32 = align.query_index;
        /* length of the current query */
        let query_length: i32 = query_info[query_index as usize].seq.len() as i32;
        /* length of the translation of the entire
        nucleotide sequence in this frame */
        let translated_length: i32 = s_get_translated_length(sequence_length, frame, is_pos_based);
        let begin: i32;
        /* interval in amino acid coordinates of
        the translated window */
        let end: i32;
        /* copy of the current alignment to add to the window */
        let align_copy = Some(s_alignment_copy(align));

        if subject_is_translated {
            begin = MAX(0, align.match_start - border);
            end = MIN(translated_length, align.match_end + border);
            windows.push(s_window_info_new(begin, end, frame, 0, query_length, query_index, align_copy));
        } else {
            begin = MAX(0, align.query_start - border);
            end = MIN(query_length, align.query_end + border);
            /* for blastx, temporarily swap subject and query ranges*/
            windows.push(s_window_info_new(begin, end, query_index, 0, sequence_length, 0, align_copy));
        }
    }
    qsort_slice(&mut windows, s_location_compare_windows::<C>);

    /* Join windows that overlap or are too close together.  */
    let mut original_windows = windows.into_iter().peekable();
    while let Some(window) = original_windows.next() {
        /* for all windows in the
        original list */
        if let Some(next_window) = original_windows.peek_mut()
            && window.subject_range.context == next_window.subject_range.context
            && window.query_range.context == next_window.query_range.context
            && window.subject_range.end >= next_window.subject_range.begin
        {
            /* Join the current window with the next window.  Do not add the
            current window to the output list. */
            s_window_info_join(next_window, window);
        } else {
            /* Don't join the current window with the next window.  Add the
            current window to the output list instead */
            pwindows.push(window);
        } /* end else don't join the current window with the next window */
    } /* end for all windows in the original list */

    /* for blastx, swap query and subject range */
    if !subject_is_translated {
        pwindows.iter_mut().for_each(s_window_swap_range);
    }

    for window in &mut *pwindows {
        s_distinct_alignments_sort(&mut window.align, window.hspcnt);
    }
    qsort_slice(pwindows, s_subject_compare_windows::<C>);
    0 /* normal return */
}

/// Read a list of alignments from a protein search and create a
/// new array of pointers to s_WindowInfo so that each alignment is
/// contained in exactly one window.  See s_WindowsFromAligns for the
/// meaning of the parameters. (@sa s_WindowsFromAligns).
///
/// @return 0 on success, -1 on out-of-memory
pub fn s_windows_from_protein_aligns<C: Clone>(
    alignments: &AlignmentList<C>,
    query_info: &[BlastCompo_QueryInfo],
    num_queries: i32,
    sequence_length: i32,
    pwindows: &mut Vec<s_WindowInfo<C>>,
) -> i32 {
    /* the window of each query */
    let mut windows: Vec<Option<s_WindowInfo<C>>> = Vec::new();
    windows.resize_with(num_queries as usize, || None);

    for align in alignments_iter(alignments) {
        let query_index: i32 = align.query_index; /* index of the query */
        /* length of an individual query */
        let query_length: i32 = query_info[query_index as usize].seq.len() as i32;

        let window = windows[query_index as usize]
            .get_or_insert_with(|| s_window_info_new(0, sequence_length, 0, 0, query_length, query_index, None));
        let mut copied_align = s_alignment_copy(align);
        copied_align.next = window.align.take();
        window.align = Some(copied_align);
        window.hspcnt += 1;
    }
    for mut window in windows.into_iter().flatten() {
        s_alignments_rev(&mut window.align);
        pwindows.push(window);
    }
    if pwindows.is_empty() {
        return -1;
    }
    qsort_slice(pwindows, s_subject_compare_windows::<C>);
    /* Normal return */
    0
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
/// @param subject_is_translated    is the subject sequence translated?
///
/// @return 0 on success, -1 on out-of-memory
pub fn s_windows_from_aligns<C: Clone>(
    alignments: &AlignmentList<C>,
    query_info: &[BlastCompo_QueryInfo],
    hspcnt: i32,
    num_queries: i32,
    border: i32,
    sequence_length: i32,
    pwindows: &mut Vec<s_WindowInfo<C>>,
    query_is_translated: bool,
    subject_is_translated: bool,
    is_pos_based: bool,
) -> i32 {
    if subject_is_translated || query_is_translated {
        s_windows_from_translated_aligns(
            alignments,
            query_info,
            hspcnt,
            border,
            sequence_length,
            pwindows,
            subject_is_translated,
            is_pos_based,
        )
    } else {
        s_windows_from_protein_aligns(alignments, query_info, num_queries, sequence_length, pwindows)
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
pub fn s_get_composition<C>(
    composition: &mut Blast_AminoAcidComposition,
    alphsize: i32,
    seq: &BlastCompo_SequenceData,
    range: &BlastCompo_SequenceRange,
    align: &BlastCompo_Alignment<C>,
    query_is_translated: bool,
    subject_is_translated: bool,
) {
    let data: &[u8] = seq.data(); /* sequence data for the subject */
    /* [left, right) is the interval of the subject to use when
     * computing composition. The endpoints are offsets into the
     * subject_range. */
    let mut left: i32 = 0;
    let mut right: i32 = data.len() as i32;

    if query_is_translated || subject_is_translated {
        let start: i32;
        let end: i32;
        start = (if query_is_translated { align.query_start } else { align.match_start }) - range.begin;
        end = (if query_is_translated { align.query_end } else { align.match_end }) - range.begin;
        blast_get_composition_range(&mut left, &mut right, data, start, end);
    }
    /* otherwise use the whole subject to compute the composition */
    blast_read_aa_composition(composition, alphsize, data.get(left as usize..right as usize).unwrap_or_default());
}

/// Compute an e-value from a score and a set of statistical parameters
pub fn s_evalue_from_score(score: i32, lambda: f64, log_k: f64, searchsp: f64) -> f64 {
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
pub fn s_is_contained<C, T>(in_align: &BlastCompo_Alignment<C>, alignments: &AlignmentList<T>, lambda: f64) -> bool {
    let score: f64 = in_align.score as f64;
    let score_thresh: f64 = score + KAPPA_BIT_TOL * LOCAL_LN2 / lambda;

    alignments_iter(alignments).any(|align| {
        /* for all elements of alignments */
        let contains = |query: i32, subject: i32| {
            KAPPA_CONTAINED_IN_HSP(
                align.query_start,
                align.query_end,
                query,
                align.match_start,
                align.match_end,
                subject,
            )
        };
        /* hsp1 and hsp2 are in the same query/subject frame */
        KAPPA_SIGN(in_align.frame) == KAPPA_SIGN(align.frame)
            && contains(in_align.query_start, in_align.match_start)
            && contains(in_align.query_end, in_align.match_end)
            && score_thresh <= align.score as f64
    })
}

/// Documented in redo_alignment.h.
pub fn blast_redo_align_params_new(
    matrix_info: Blast_MatrixInfo,
    gapping_params: BlastCompo_GappingParams,
    compo_adjust_mode: ECompoAdjustModes,
    position_based: bool,
    query_is_translated: bool,
    subject_is_translated: bool,
    ccat_query_length: i32,
    cutoff_s: i32,
    cutoff_e: f64,
    do_link_hsps: bool,
    near_identical_cutoff: f64,
) -> Blast_RedoAlignParams {
    Blast_RedoAlignParams {
        matrix_info,
        gapping_params,
        compo_adjust_mode,
        position_based,
        re_pseudocounts: kReMatrixAdjustmentPseudocounts,
        subject_is_translated,
        query_is_translated,
        ccat_query_length,
        cutoff_s,
        cutoff_e,
        do_link_hsps,
        near_identical_cutoff,
    }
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
pub fn s_preliminary_test_near_identical<C>(
    query_info: &[BlastCompo_QueryInfo],
    window: &s_WindowInfo<C>,
    align: &BlastCompo_Alignment<C>,
    cutoff: f64,
) -> bool {
    let query_length = query_info[align.query_index as usize].seq.len() as i32;
    let query_extent: i32 = align.query_end - align.query_start;
    let match_extent: i32 = align.match_end - align.match_start;

    /* if cutoff > 0, use the more flexible test that allows for multiple HSPs,
    and gaps in the alignments */
    if cutoff > 0.0 {
        if match_extent + 1 < MIN(query_length, MINIMUM_LENGTH_NEAR_IDENTICAL) {
            return false;
        }

        let align_len: i32 = MIN(query_extent, match_extent);

        if (align.score as f64 / align_len as f64) < cutoff {
            return false;
        }
    } else {
        /* Otherwise fallback to the old near identical test. This is left for
        compatibility with the code in c toolkit's tools/kappa.c */
        if window.hspcnt > 1 || window.hspcnt < 1 {
            return false;
        }

        if query_extent != match_extent {
            return false;
        }

        if match_extent + 1 < MIN(query_length, MINIMUM_LENGTH_NEAR_IDENTICAL) {
            return false;
        }
    }

    true
}

/// Documented in redo_alignment.h.
pub fn blast_redo_one_match<K: Blast_RedoAlignCallbacks>(
    alignments: &mut [AlignmentList<K::Traceback>],
    params: &Blast_RedoAlignParams,
    incoming_aligns: &AlignmentList<K::Context>,
    hspcnt: i32,
    lambda: f64,
    matching_seq: &BlastCompo_MatchingSequence<K::LocalData>,
    ccat_query_length: i32,
    query_info: &mut [BlastCompo_QueryInfo],
    num_queries: i32,
    callbacks: &mut K,
    alphsize: i32,
    mut n_rrecord: Option<&mut Blast_CompositionWorkspace>,
    pvalue_for_this_pair: &mut f64,
    composition_test_index: i32,
    lambda_ratio: &mut f64,
) -> i32 {
    let mut status: i32; /* return status */

    let mut windows: Vec<s_WindowInfo<K::Context>> = Vec::new(); /* array of windows */
    /* which mode of composition adjustment is actually used? */
    let mut matrix_adjust_rule: EMatrixAdjustRule = eDontAdjustMatrix;

    /* fields of params, as local variables */
    let scaled_matrix_info: &Blast_MatrixInfo = &params.matrix_info;
    let compo_adjust_mode: ECompoAdjustModes = params.compo_adjust_mode;
    let query_is_translated = params.query_is_translated;
    let subject_is_translated = params.subject_is_translated;

    debug_assert!((compo_adjust_mode as i32) < 2 || !params.position_based);
    alignments[..num_queries as usize].fill_with(|| None);
    status = s_windows_from_aligns(
        incoming_aligns,
        query_info,
        hspcnt,
        num_queries,
        kWindowBorder,
        matching_seq.length,
        &mut windows,
        query_is_translated,
        subject_is_translated,
        params.position_based,
    );
    /* for all windows */
    'window_index_loop: for window in &windows {
        if status != 0 {
            break;
        }
        /* data for the current window */
        let mut subject = BlastCompo_SequenceData::default();
        let mut query = BlastCompo_SequenceData::default();
        /* are query and subject nearly
        identical in the aligned part?*/
        let mut near_identical_status = true;
        /* were query and subject nearly
        identical for previous alignmnet
        between the same query and subject*/
        let mut old_near_identical_status = false;

        /* False means that the subject
        sequence does not have biased
        segments. True means we do
        not know */
        let mut subject_maybe_biased = true;
        /* number of matrix adjustments done in this
        window; nearly identical alignments may be
        computed with different composition
        adjustment than other alignments due to using
        full subjects instead of segged ones */
        let mut num_adjustments: i32 = 0;
        /* index of the current query */
        let query_index = window.align.as_ref().map_or(0, |align| align.query_index) as usize;

        'window_index_loop_cleanup: {
            /* for all alignments in this window */
            for (hsp_index, in_align) in alignments_iter(&window.align).enumerate() {
                /* if the fist HSP for the pair or subject may have biased
                segments; if the subject is not biased, then segging is not
                necessary so we do not have to check for near identical status */
                if hsp_index == 0 || subject_maybe_biased {
                    near_identical_status =
                        s_preliminary_test_near_identical(query_info, window, in_align, params.near_identical_cutoff);
                }

                /* if the first HSP for the pair or subject may have biased
                segments and near identical status is different than for the
                previous HSP */
                if hsp_index == 0 || subject_maybe_biased && near_identical_status != old_near_identical_status {
                    /* release previously allocated sequence data */
                    s_sequence_data_release(&mut subject);
                    s_sequence_data_release(&mut query);
                    status = callbacks.get_range(
                        matching_seq,
                        &window.subject_range,
                        &mut subject,
                        query_info[query_index].seq,
                        &window.query_range,
                        &mut query,
                        &query_info[query_index].words,
                        window.align.as_deref().unwrap_or(in_align),
                        near_identical_status,
                        compo_adjust_mode,
                        false,
                        Some(&mut subject_maybe_biased),
                    );

                    if status != 0 {
                        break 'window_index_loop_cleanup;
                    }
                }

                /* the composition of this query */
                let query_composition = &mut query_info[query_index].composition;
                /* do frequency count for partial translated query */
                if query_is_translated {
                    s_get_composition(query_composition, alphsize, &query, &window.query_range, in_align, true, false);
                }
                /* if in_align is not contained in a higher-scoring
                 * alignment */
                if !s_is_contained(in_align, &alignments[query_index], lambda) {
                    /* adjust_search_failed is true only if Blast_AdjustScores
                     * is called and returns a nonzero value */
                    let mut adjust_search_failed: i32 = 0;
                    if compo_adjust_mode != eNoCompositionBasedStats
                        && (subject_is_translated
                            || hsp_index == 0
                            || near_identical_status != old_near_identical_status)
                    {
                        let mut subject_composition = Blast_AminoAcidComposition::default();
                        s_get_composition(
                            &mut subject_composition,
                            alphsize,
                            &subject,
                            &window.subject_range,
                            in_align,
                            false,
                            subject_is_translated,
                        );
                        adjust_search_failed = blast_adjust_scores(
                            &mut callbacks.matrix(),
                            query_composition,
                            query.length,
                            &subject_composition,
                            subject.length,
                            scaled_matrix_info,
                            compo_adjust_mode,
                            params.re_pseudocounts,
                            n_rrecord.as_deref_mut(),
                            &mut matrix_adjust_rule,
                            K::calc_lambda,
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
                        /* the new alignment */
                        let mut new_align = callbacks.redo_one_alignment(
                            in_align,
                            matrix_adjust_rule,
                            &mut query,
                            &window.query_range,
                            ccat_query_length,
                            &mut subject,
                            &window.subject_range,
                            matching_seq.length,
                            &params.gapping_params,
                        );
                        if new_align.as_ref().is_some_and(|new_align| new_align.score >= params.cutoff_s) {
                            s_with_distinct_ends(&mut new_align, &mut alignments[query_index], num_adjustments == 1);
                        } else {
                            blast_compo_alignments_free(&mut new_align);
                        }
                    }
                } /* end if in_align is not contained...*/
                old_near_identical_status = near_identical_status;
            } /* end for all alignments in this window */
        }
        if !subject.is_empty() {
            s_sequence_data_release(&mut subject);
        }
        if !query.is_empty() {
            s_sequence_data_release(&mut query);
        }
        if status != 0 {
            break 'window_index_loop;
        }
    } /* end for all windows */
    if status != 0 {
        alignments[..num_queries as usize].iter_mut().for_each(blast_compo_alignments_free);
    }
    windows.into_iter().for_each(s_window_info_free);

    status
}

/// Documented in redo_alignment.h.
pub fn blast_redo_one_match_smith_waterman<K: Blast_RedoAlignCallbacks, A>(
    alignments: &mut [AlignmentList<K::Traceback>],
    params: &Blast_RedoAlignParams,
    incoming_aligns: &AlignmentList<K::Context>,
    hspcnt: i32,
    lambda: f64,
    log_k: f64,
    matching_seq: &BlastCompo_MatchingSequence<K::LocalData>,
    query_info: &mut [BlastCompo_QueryInfo],
    num_queries: i32,
    callbacks: &mut K,
    alphsize: i32,
    mut n_rrecord: Option<&mut Blast_CompositionWorkspace>,
    forbidden: &mut Blast_ForbiddenRanges,
    significant_matches: &mut [BlastCompo_Heap<A>],
    pvalue_for_this_pair: &mut f64,
    composition_test_index: i32,
    lambda_ratio: &mut f64,
) -> i32 {
    let mut status: i32; /* status return value */
    let mut windows: Vec<s_WindowInfo<K::Context>> = Vec::new(); /* array of windows */
    /* which mode of composition adjustment is actually used? */
    let mut matrix_adjust_rule: EMatrixAdjustRule = eDontAdjustMatrix;

    /* fields of params, as local variables */
    let scaled_matrix_info: &Blast_MatrixInfo = &params.matrix_info;
    let compo_adjust_mode: ECompoAdjustModes = params.compo_adjust_mode;
    let position_based = params.position_based;
    let query_is_translated = params.query_is_translated;
    let subject_is_translated = params.subject_is_translated;
    let gapping_params: &BlastCompo_GappingParams = &params.gapping_params;

    let gap_open: i32 = gapping_params.gap_open;
    let gap_extend: i32 = gapping_params.gap_extend;

    debug_assert!((compo_adjust_mode as i32) < 2 || !position_based);
    alignments[..num_queries as usize].fill_with(|| None);
    /* Find the multiple translation windows used by tblastn queries. */
    status = s_windows_from_aligns(
        incoming_aligns,
        query_info,
        hspcnt,
        num_queries,
        kWindowBorder,
        matching_seq.length,
        &mut windows,
        query_is_translated,
        subject_is_translated,
        position_based,
    );
    /* We are performing a Smith-Waterman alignment */
    for window in &windows {
        if status != 0 {
            break;
        }
        /* for all window */
        let mut subject = BlastCompo_SequenceData::default();
        /* subject data for this window */
        let mut query = BlastCompo_SequenceData::default(); /* query data for this window */
        /* adjust_search_failed is true only if Blast_AdjustScores
         * is called and returns a nonzero value */
        let mut adjust_search_failed: i32 = 0;
        /* index of the current query */
        let query_index = window.query_range.context as usize;
        'window_index_loop_cleanup: {
            let Some(window_align) = window.align.as_deref() else {
                break 'window_index_loop_cleanup;
            };
            /*are query and subject nearly
            identical in the aligned part?*/
            let near_identical_status =
                s_preliminary_test_near_identical(query_info, window, window_align, params.near_identical_cutoff);

            status = callbacks.get_range(
                matching_seq,
                &window.subject_range,
                &mut subject,
                query_info[query_index].seq,
                &window.query_range,
                &mut query,
                &query_info[query_index].words,
                window_align,
                near_identical_status,
                compo_adjust_mode,
                true,
                None,
            );

            if status != 0 {
                break 'window_index_loop_cleanup;
            }

            let query_composition = &mut query_info[query_index].composition;
            /* do frequency count for partial translated query */
            if query_is_translated {
                s_get_composition(query_composition, alphsize, &query, &window.query_range, window_align, true, false);
            }
            let searchsp: f64 = query_info[query_index].eff_search_space; /* effective search space */

            /* For Smith-Waterman alignments, adjust the search using the
             * composition of the highest scoring alignment in window */
            if compo_adjust_mode != eNoCompositionBasedStats {
                let mut subject_composition = Blast_AminoAcidComposition::default();
                s_get_composition(
                    &mut subject_composition,
                    alphsize,
                    &subject,
                    &window.subject_range,
                    window_align,
                    false,
                    subject_is_translated,
                );
                adjust_search_failed = blast_adjust_scores(
                    &mut callbacks.matrix(),
                    &query_info[query_index].composition,
                    query.length,
                    &subject_composition,
                    subject.length,
                    scaled_matrix_info,
                    compo_adjust_mode,
                    params.re_pseudocounts,
                    n_rrecord.as_deref_mut(),
                    &mut matrix_adjust_rule,
                    K::calc_lambda,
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
            if subject.length < 0 {
                /* C can't allocate that much */
                status = -1;
                break 'window_index_loop_cleanup;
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
                let mut alignment_is_significant: bool;
                blast_forbidden_ranges_clear(forbidden);
                loop {
                    let mut match_end: i32 = 0;
                    /* end points of the alignments
                     * computed by the Smith-Waterman
                     * algorithm. */
                    let mut query_end: i32 = 0;
                    status = blast_smith_waterman_score_only(
                        &mut a_sw_score,
                        &mut match_end,
                        &mut query_end,
                        subject.data(),
                        query.data(),
                        &callbacks.matrix(),
                        gap_open,
                        gap_extend,
                        position_based,
                        forbidden,
                    );
                    if status != 0 {
                        break 'window_index_loop_cleanup;
                    }

                    if params.do_link_hsps {
                        alignment_is_significant = a_sw_score >= params.cutoff_s;
                    } else {
                        /* evalue as computed by the
                         * Smith-Waterman algorithm */
                        let new_sw_evalue: f64 = s_evalue_from_score(a_sw_score, lambda, log_k, searchsp);

                        alignment_is_significant = new_sw_evalue < params.cutoff_e;
                        if alignments[query_index].is_none() {
                            /* this is the most significant alignment; if
                             * it will not be accepted, no alignments from
                             * this match will */
                            alignment_is_significant = alignment_is_significant
                                && blast_compo_heap_would_insert(
                                    /* There is one heap per query. C uses the frame's index
                                    also for blastx, past the end of the heaps. */
                                    &mut significant_matches
                                        [if query_is_translated { query_index / 6 } else { query_index }],
                                    new_sw_evalue,
                                    a_sw_score,
                                    matching_seq.index,
                                );
                        }
                    }
                    /* Nothing is left to align. C goes on for ever if the limit lets a score of 0 pass. */
                    if a_sw_score <= 0 && window.hspcnt > 1 {
                        alignment_is_significant = false;
                    }
                    if alignment_is_significant {
                        /* the redone alignment */
                        let mut new_align: AlignmentList<K::Traceback> = None;
                        let mut match_start: i32 = 0;
                        /* the start of the
                         * alignment in the
                         * match/query sequence */
                        let mut query_start: i32 = 0;
                        /* score found by the SW
                        algorithm run in reverse */
                        let mut updated_score: i32 = 0;
                        status = blast_smith_waterman_find_start(
                            &mut updated_score,
                            &mut match_start,
                            &mut query_start,
                            subject.data(),
                            query.data(),
                            &callbacks.matrix(),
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
                        status = callbacks.new_xdrop_align(
                            &mut new_align,
                            &mut query_end,
                            &mut match_end,
                            query_start,
                            match_start,
                            a_sw_score,
                            &mut query,
                            &window.query_range,
                            params.ccat_query_length,
                            &mut subject,
                            &window.subject_range,
                            matching_seq.length,
                            gapping_params,
                            matrix_adjust_rule,
                        );
                        if status != 0 {
                            break 'window_index_loop_cleanup;
                        }
                        if let Some(new_align) = &mut new_align {
                            new_align.next = alignments[query_index].take();
                        }
                        alignments[query_index] = new_align;

                        if window.hspcnt > 1 {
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
                    if !(alignment_is_significant && window.hspcnt > 1) {
                        break;
                    }
                }
                /* end do..while the next local alignment is significant, and
                 * the original blast search found more than one alignment. */
            } /* end if BlastCompo_AdjustSearch ran without error.  */
        }
        if !subject.is_empty() {
            s_sequence_data_release(&mut subject);
        }
        if !query.is_empty() {
            s_sequence_data_release(&mut query);
        }
    } /* end for all windows */
    if status != 0 {
        alignments[..num_queries as usize].iter_mut().for_each(blast_compo_alignments_free);
    }
    windows.into_iter().for_each(s_window_info_free);

    status
}

/// Documented in redo_alignment.h.
pub fn blast_compo_early_termination<A>(evalue: f64, significant_matches: &[BlastCompo_Heap<A>]) -> bool {
    for matches in significant_matches {
        if blast_compo_heap_filled_to_cutoff(matches) {
            /* Only matches with evalue <= ethresh will be saved. */
            if evalue <= EVALUE_STRETCH as f64 * matches.ecutoff {
                /* The evalue if this match is sufficiently small
                 * that we want to redo it to try to obtain an
                 * alignment with evalue smaller than ecutoff. */
                return false;
            }
        } else {
            return false;
        }
    }
    true
}
