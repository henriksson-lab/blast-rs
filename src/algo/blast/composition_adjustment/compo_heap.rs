//! Port of `include/algo/blast/composition_adjustment/compo_heap.h` and `src/algo/blast/composition_adjustment/compo_heap.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, memcpy, realloc};
use crate::algo::blast::core::ncbi_std::{MAX, MIN, TRUE};
use ncbi_toolkit::c_compat::{pre_dec, pre_inc};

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

/// Compare two records in the heap.
pub unsafe extern "C-unwind" fn s_compo_heap_record_compare(
    place1: *mut BlastCompo_HeapRecord,
    place2: *mut BlastCompo_HeapRecord,
) -> i32 {
    let mut result: i32;
    if 0 == ({
        result = CMP((*place1).best_evalue, (*place2).best_evalue);
        result
    }) && 0
        == ({
            result = CMP((*place2).best_score, (*place1).best_score);
            result
        })
    {
        result = CMP((*place2).subject_index, (*place1).subject_index);
    }
    (result > 0) as i32
}

/// Swap two records in the heap.
pub unsafe extern "C-unwind" fn s_compo_heap_record_swap(
    record1: *mut BlastCompo_HeapRecord,
    record2: *mut BlastCompo_HeapRecord,
) {
    /* bestEvalue, bestScore, theseAlignments and subject_index are temporary
     * variables used to perform the swap. */
    let best_evalue: f64;
    let best_score: i32;
    let subject_index: i32;
    let these_alignments: *mut c_void;

    best_evalue = (*record1).best_evalue;
    (*record1).best_evalue = (*record2).best_evalue;
    (*record2).best_evalue = best_evalue;

    best_score = (*record1).best_score;
    (*record1).best_score = (*record2).best_score;
    (*record2).best_score = best_score;

    subject_index = (*record1).subject_index;
    (*record1).subject_index = (*record2).subject_index;
    (*record2).subject_index = subject_index;

    these_alignments = (*record1).these_alignments;
    (*record1).these_alignments = (*record2).these_alignments;
    (*record2).these_alignments = these_alignments;
}

/// Verify that the subtree rooted at element i is ordered so as to be
/// as to be a valid heap.  This routine checks every element in the
/// subtree, and so is very time consuming.  It is for debugging
/// purposes only.
pub unsafe extern "C-unwind" fn s_compo_heap_is_valid(
    heap_array: *mut BlastCompo_HeapRecord,
    i: i32,
    n: i32,
) -> i32 {
    /* indices of nodes to the left and right of node i */
    let left: i32 = 2 * i;
    let right: i32 = 2 * i + 1;

    if right <= n {
        return (s_compo_heap_record_compare(heap_array.offset(right as isize), heap_array.offset(i as isize))
            == 0
            && s_compo_heap_is_valid(heap_array, right, n) != 0) as i32;
    }
    if left <= n {
        return (s_compo_heap_record_compare(heap_array.offset(left as isize), heap_array.offset(i as isize))
            == 0
            && s_compo_heap_is_valid(heap_array, left, n) != 0) as i32;
    }
    TRUE as i32
}

/// Relocate the top element of a subtree so that on exit the subtree
/// is in valid heap order.  On entry, all elements but the root of the
/// subtree must be in valid heap order.
///
/// @param heapArray    array representing the heap stored as a binary tree
/// @param top          the index of the root element of a subtree
/// @param n            the size of the entire heap.
pub unsafe extern "C-unwind" fn s_compo_heapify_down(heap_array: *mut BlastCompo_HeapRecord, top: i32, n: i32) {
    let mut i: i32;
    let mut left: i32;
    let mut right: i32;
    let mut largest: i32; /* placeholders for indices in swapping */

    largest = top;
    loop {
        i = largest;
        left = 2 * i;
        right = 2 * i + 1;
        if left <= n
            && s_compo_heap_record_compare(heap_array.offset(left as isize), heap_array.offset(i as isize))
                != 0
        {
            largest = left;
        } else {
            largest = i;
        }
        if right <= n
            && s_compo_heap_record_compare(
                heap_array.offset(right as isize),
                heap_array.offset(largest as isize),
            ) != 0
        {
            largest = right;
        }
        if largest != i {
            s_compo_heap_record_swap(heap_array.offset(i as isize), heap_array.offset(largest as isize));
        }
        if !(largest != i) {
            break;
        }
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(heap_array, top, n) != 0);
    }
}

/// Relocate a leaf in the heap so that the entire heap is in valid
/// heap order.  On entry, all elements but the leaf must be in valid
/// heap order.
///
/// @param heapArray      array representing the heap as a binary tree
/// @param i              element in heap array that may be out of order [in]
pub unsafe extern "C-unwind" fn s_compo_heapify_up(heap_array: *mut BlastCompo_HeapRecord, mut i: i32) {
    /* index to the node that is the
    parent of node i */
    let mut parent: i32 = i / 2;
    while parent >= 1
        && s_compo_heap_record_compare(heap_array.offset(i as isize), heap_array.offset(parent as isize)) != 0
    {
        s_compo_heap_record_swap(heap_array.offset(i as isize), heap_array.offset(parent as isize));

        i = parent;
        parent /= 2;
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(heap_array, 1, i) != 0);
    }
}

/// Convert a BlastCompo_Heap from a representation as an unordered array to
///  a representation as a heap-ordered array.
///
///  @param self         the BlastCompo_Heap to convert
pub unsafe extern "C-unwind" fn s_convert_to_heap(self_: *mut BlastCompo_Heap) {
    if !(*self_).array.is_null() {
        /* If we aren't already a heap */
        let mut i: i32; /* heap node index */
        let n: i32; /* number of elements in the heap */
        (*self_).heap_array = (*self_).array;
        (*self_).array = null_mut();

        n = (*self_).n;
        i = n / 2;
        while i >= 1 {
            s_compo_heapify_down((*self_).heap_array, i, n);
            i -= 1;
        }
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid((*self_).heap_array, 1, (*self_).n) != 0);
    }
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_would_insert(
    self_: *mut BlastCompo_Heap,
    e_value: f64,
    score: i32,
    subject_index: i32,
) -> i32 {
    if (*self_).n < (*self_).heap_threshold || e_value <= (*self_).ecutoff || e_value < (*self_).worst_evalue
    {
        return TRUE as i32;
    } else {
        /* self is either currently a heap, or must be converted to
         * one; use s_CompoHeapRecordCompare to compare against
         * the worst element in the heap */
        /* temporary record to
        compare against */
        let mut heap_record: BlastCompo_HeapRecord = core::mem::zeroed();
        if (*self_).heap_array.is_null() {
            s_convert_to_heap(self_);
        }

        heap_record.best_evalue = e_value;
        heap_record.best_score = score;
        heap_record.subject_index = subject_index;
        heap_record.these_alignments = null_mut();

        return s_compo_heap_record_compare((*self_).heap_array.add(1), &raw mut heap_record);
    }
}

/// Insert a new heap record at the end of *array, possibly resizing
/// the array to hold the new record.
///
/// @param *array            the array to receive the new record
/// @param *length           number of records already in *array
/// @param *capacity         allocated size of *array
/// @param alignments        a list of alignments
/// @param eValue            the best evalue among the alignments
/// @param score             the best score among the alignments
/// @param subject_index     the index of the subject sequence in the database
/// @return 0 on success, -1 on failure (out-of-memory)
pub unsafe extern "C-unwind" fn s_comp_heap_record_insert_at_end(
    array: *mut *mut BlastCompo_HeapRecord,
    length: *mut i32,
    capacity: *mut i32,
    alignments: *mut c_void,
    e_value: f64,
    score: i32,
    subject_index: i32,
) -> i32 {
    /* destination for the new
    alignments */
    let heap_record: *mut BlastCompo_HeapRecord;
    if *length >= *capacity {
        /* The destination array must be resized */
        let new_capacity: i32; /* capacity the resized heap */
        let new_array: *mut BlastCompo_HeapRecord;

        new_capacity = MAX(HEAP_MIN_RESIZE + *capacity, (HEAP_RESIZE_FACTOR * *capacity as f64) as i32);
        new_array =
            realloc((*array).cast(), (new_capacity + 1) as usize * size_of::<BlastCompo_HeapRecord>()).cast();
        if new_array.is_null() {
            /* out of memory */
            return -1;
        }
        *array = new_array;
        *capacity = new_capacity;
    }
    heap_record = (*array).offset(pre_inc!(*length) as isize);
    (*heap_record).best_evalue = e_value;
    (*heap_record).best_score = score;
    (*heap_record).these_alignments = alignments;
    (*heap_record).subject_index = subject_index;

    0
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_insert(
    self_: *mut BlastCompo_Heap,
    alignments: *mut c_void,
    e_value: f64,
    score: i32,
    subject_index: i32,
    discarded_alignments: *mut *mut c_void,
) -> i32 {
    *discarded_alignments = null_mut();
    if !(*self_).array.is_null() && (*self_).n >= (*self_).heap_threshold {
        s_convert_to_heap(self_);
    }
    if !(*self_).array.is_null() {
        /* "self" is currently a list. Add the new alignments to the end */
        let status: i32 = s_comp_heap_record_insert_at_end(
            &raw mut (*self_).array,
            &raw mut (*self_).n,
            &raw mut (*self_).capacity,
            alignments,
            e_value,
            score,
            subject_index,
        );
        if status != 0 {
            /* out of memory */
            return -1;
        }
        if (*self_).worst_evalue < e_value {
            (*self_).worst_evalue = e_value;
        }
    } else {
        /* "self" is currently a heap */
        if (*self_).n < (*self_).heap_threshold
            || e_value <= (*self_).ecutoff && (*self_).worst_evalue <= (*self_).ecutoff
        {
            /* The new alignments must be inserted into the heap, and all old
             * alignments retained */
            let status: i32 = s_comp_heap_record_insert_at_end(
                &raw mut (*self_).heap_array,
                &raw mut (*self_).n,
                &raw mut (*self_).capacity,
                alignments,
                e_value,
                score,
                subject_index,
            );
            if status != 0 {
                /* out of memory */
                return -1;
            }
            s_compo_heapify_up((*self_).heap_array, (*self_).n);
        } else {
            /* Some set of alignments must be discarded; discardedAlignments
             * will hold a pointer to these alignments. */
            /* Candidate record
            for insertion */
            let mut heap_record: BlastCompo_HeapRecord = core::mem::zeroed();
            heap_record.best_evalue = e_value;
            heap_record.best_score = score;
            heap_record.these_alignments = alignments;
            heap_record.subject_index = subject_index;

            if s_compo_heap_record_compare((*self_).heap_array.add(1), &raw mut heap_record) != 0 {
                /* The new record should be inserted, and the largest
                 * element currently in the heap may be discarded */
                *discarded_alignments = (*(*self_).heap_array.add(1)).these_alignments;
                memcpy(
                    (*self_).heap_array.add(1).cast(),
                    (&raw mut heap_record).cast(),
                    size_of::<BlastCompo_HeapRecord>(),
                );
            } else {
                *discarded_alignments = heap_record.these_alignments;
            }
            s_compo_heapify_down((*self_).heap_array, 1, (*self_).n);
        }
        /* end else some set of alignments must be discarded */
        (*self_).worst_evalue = (*(*self_).heap_array.add(1)).best_evalue;
        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_compo_heap_is_valid((*self_).heap_array, 1, (*self_).n) != 0);
        }
    }
    /* end else "self" is currently a heap. */
    return 0; /* success */
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_filled_to_cutoff(self_: *const BlastCompo_Heap) -> i32 {
    ((*self_).n >= (*self_).heap_threshold && (*self_).worst_evalue <= (*self_).ecutoff) as i32
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_initialize(
    self_: *mut BlastCompo_Heap,
    heap_threshold: i32,
    ecutoff: f64,
) -> i32 {
    (*self_).n = 0;
    (*self_).heap_threshold = heap_threshold;
    (*self_).ecutoff = ecutoff;
    (*self_).heap_array = null_mut();
    (*self_).capacity = MIN(HEAP_INITIAL_CAPACITY, heap_threshold);
    (*self_).worst_evalue = 0.0;
    /* Begin life as a list */
    (*self_).array = calloc(((*self_).capacity + 1) as usize, size_of::<BlastCompo_HeapRecord>()).cast();

    if !(*self_).array.is_null() { 0 } else { -1 }
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_release(self_: *mut BlastCompo_Heap) {
    if !(*self_).heap_array.is_null() {
        free((*self_).heap_array.cast());
    }
    if !(*self_).array.is_null() {
        free((*self_).array.cast());
    }

    (*self_).heap_threshold = 0;
    (*self_).capacity = (*self_).heap_threshold;
    (*self_).n = (*self_).capacity;
    (*self_).heap_array = null_mut();
    (*self_).array = null_mut();
}

/// Documented in compo_heap.h.
pub unsafe extern "C-unwind" fn blast_compo_heap_pop(self_: *mut BlastCompo_Heap) -> *mut c_void {
    let mut results: *mut c_void = null_mut(); /* the list of SeqAligns to be returned */

    s_convert_to_heap(self_);
    if (*self_).n > 0 {
        /* The heap is not empty */
        let first: *mut BlastCompo_HeapRecord;
        /* The first and last
        elements of the array
        that represents the
        heap.  */
        let last: *mut BlastCompo_HeapRecord;
        first = (*self_).heap_array.add(1);
        last = (*self_).heap_array.offset((*self_).n as isize);

        results = (*first).these_alignments;
        if pre_dec!((*self_).n) > 0 {
            /* The heap is still not empty */
            memcpy(first.cast(), last.cast(), size_of::<BlastCompo_HeapRecord>());
            s_compo_heapify_down((*self_).heap_array, 1, (*self_).n);
        }
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid((*self_).heap_array, 1, (*self_).n) != 0);
    }
    results
}
