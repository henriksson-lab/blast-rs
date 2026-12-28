//! Port of `include/algo/blast/composition_adjustment/compo_heap.h` and `src/algo/blast/composition_adjustment/compo_heap.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;

// ===== include/algo/blast/composition_adjustment/compo_heap.h =====

/// A BlastCompo_Heap represents a collection of alignments between one
/// query sequence and several matching subject sequences.
///
/// Each matching sequence is allocated one record in a
/// BlastCompo_Heap.  The eValue of a query-subject pair is the best
/// (smallest positive) evalue of all alignments between the two
/// sequences.
///
/// The comparison function for matches is BlastCompo_HeapRecordCompare.  A
/// match will be inserted in the the BlastCompo_Heap if:
/// - there are fewer that BlastCompo_Heap::heapThreshold elements in
///   the BlastCompo_Heap;
/// - the eValue of the match is <= BlastCompo_Heap::ecutoff; or
/// - the match is less than (as determined by BlastCompo_HeapRecordCompare) the
///   largest (worst) match already in the BlastCompo_Heap.
///
/// If there are >= BlastCompo_Heap::heapThreshold matches already in
/// the BlastCompo_Heap when a new match is to be inserted, then the
/// largest match (as determined by BlastCompo_HeapRecordCompare) is
/// removed, unless the eValue of the largest match <=
/// BlastCompo_Heap::ecutoff.  Matches with eValue <=
/// BlastCompo_Heap::ecutoff are never removed by the insertion
/// routine.  As a consequence, the BlastCompo_Heap can hold an
/// arbitrarily large number of matches, although it is atypical for
/// the number of matches to be greater than
/// BlastCompo_Heap::heapThreshold.
///
/// Once all matches have been collected, the BlastCompo_HeapPop
/// routine may be invoked to return all alignments in order.
///
/// While the number of elements in a heap < BlastCompo_Heap::heapThreshold,
/// the BlastCompo_Heap is implemented as an unordered array, rather
/// than a heap-ordered array.  The BlastCompo_Heap is converted to a
/// heap-ordered array as soon as it becomes necessary to order the
/// matches by evalue.  The routines that operate on a BlastCompo_Heap
/// should behave properly whichever state the BlastCompo_Heap is in.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_Heap {
    /// The current number of elements
    pub n: i32,
    /// The maximum number of elements
    /// that may be inserted before the
    /// BlastCompo_Heap must be resized, this
    /// number must be >= heapThreshold
    pub capacity: i32,
    /// see above
    pub heap_threshold: i32,
    /// matches with evalue below ecutoff may
    /// always be inserted in the BlastCompo_Heap
    pub ecutoff: f64,
    /// the worst (biggest) evalue currently in
    /// the heap
    pub worst_evalue: f64,
    /// If the data is currently stored in an array, this field points to
    /// the data.  Otherwise, it is NULL
    pub array: *mut BlastCompo_HeapRecord,
    /// If the data is currently stored in as a heap, this field points to
    /// the data.  Otherwise, it is NULL
    pub heap_array: *mut BlastCompo_HeapRecord,
}

// ===== src/algo/blast/composition_adjustment/compo_heap.c =====

pub const COMPO_INTENSE_DEBUG: i32 = 0;

/// The initial capacity of the heap will be set to the smaller of this
/// and the heap threshold
pub const HEAP_INITIAL_CAPACITY: i32 = 100;

/// When the heap is about to exceed its capacity, it will be grown by
/// the minimum of a multiplicative factor of HEAP_RESIZE_FACTOR
/// and an additive factor of HEAP_MIN_RESIZE. The heap never
/// decreases in size
pub const HEAP_RESIZE_FACTOR: f64 = 1.5;

/// @sa HEAP_RESIZE_FACTOR
pub const HEAP_MIN_RESIZE: i32 = 100;

/// The struct BlastCompo_HeapRecord data type is used below to define
/// the internal structure of a BlastCompo_Heap (see below).  A
/// BlastCompo_HeapRecord represents all alignments of a query sequence
/// to a particular matching sequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompo_HeapRecord {
    /// best (smallest) evalue of all
    /// alignments in the record
    pub best_evalue: f64,
    /// best (largest) score; used to
    /// break ties between records with
    /// the same e-value
    pub best_score: i32,
    /// index of the subject sequence in
    /// the database
    pub subject_index: i32,
    /// a collection of alignments
    pub these_alignments: *mut c_void,
}

/// Compare two values, for use in sorting functions.
#[inline(always)]
pub fn CMP<T: PartialOrd>(a: T, b: T) -> i32 {
    if a > b { 1 } else if a < b { -1 } else { 0 }
}
