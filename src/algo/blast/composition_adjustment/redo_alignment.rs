//! Port of `include/algo/blast/composition_adjustment/redo_alignment.h` and `src/algo/blast/composition_adjustment/redo_alignment.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use crate::algo::blast::composition_adjustment::composition_adjustment::{Blast_AminoAcidComposition, Blast_MatrixInfo};
use crate::algo::blast::composition_adjustment::composition_constants::{ECompoAdjustModes, EMatrixAdjustRule};
use crate::algo::blast::core::ncbi_std::Boolean;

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
pub type calc_lambda_type = Option<unsafe extern "C" fn(*mut f64, i32, i32, f64) -> f64>;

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
pub type get_range_type = Option<unsafe extern "C" fn(*const BlastCompo_MatchingSequence, *const BlastCompo_SequenceRange, *mut BlastCompo_SequenceData, *const BlastCompo_SequenceData, *const BlastCompo_SequenceRange, *mut BlastCompo_SequenceData, *const u64, *const BlastCompo_Alignment, Boolean, ECompoAdjustModes, Boolean, *mut Boolean) -> i32>;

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
pub type redo_one_alignment_type = Option<unsafe extern "C" fn(*mut BlastCompo_Alignment, EMatrixAdjustRule, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_GappingParams) -> *mut BlastCompo_Alignment>;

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
pub type new_xdrop_align_type = Option<unsafe extern "C" fn(*mut *mut BlastCompo_Alignment, *mut i32, *mut i32, i32, i32, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_SequenceData, *mut BlastCompo_SequenceRange, i32, *mut BlastCompo_GappingParams, EMatrixAdjustRule) -> i32>;

/// Function type: free traceback data in a BlastCompo_Alignment.
///
///  @param traceback_data   data (of unknown type) to be freed
pub type free_align_traceback_type = Option<unsafe extern "C" fn(*mut c_void)>;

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

/// The number of bits by which the score of a previously computed
/// alignment must exceed the score of the HSP under consideration for
/// a containment relationship to be reported by the isContained
/// routine.
pub const KAPPA_BIT_TOL: f64 = 2.0;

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
