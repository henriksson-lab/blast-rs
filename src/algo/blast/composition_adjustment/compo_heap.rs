//! Port of `include/algo/blast/composition_adjustment/compo_heap.h` and `src/algo/blast/composition_adjustment/compo_heap.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::MIN;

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
///
/// `A` is what holds the alignments, `void*` in the original.
pub struct BlastCompo_Heap<A> {
    /// see above
    pub heap_threshold: i32,
    /// matches with evalue below ecutoff may
    /// always be inserted in the BlastCompo_Heap
    pub ecutoff: f64,
    /// the worst (biggest) evalue currently in
    /// the heap
    pub worst_evalue: f64,
    /// the records, as a heap if is_heap is true and in any order otherwise
    pub array: Vec<BlastCompo_HeapRecord<A>>,
    is_heap: bool,
}

// ===== src/algo/blast/composition_adjustment/compo_heap.c =====

pub const COMPO_INTENSE_DEBUG: i32 = 0;

/// The initial capacity of the heap will be set to the smaller of this
/// and the heap threshold
pub const HEAP_INITIAL_CAPACITY: i32 = 100;

/// The struct BlastCompo_HeapRecord data type is used below to define
/// the internal structure of a BlastCompo_Heap (see below).  A
/// BlastCompo_HeapRecord represents all alignments of a query sequence
/// to a particular matching sequence.
pub struct BlastCompo_HeapRecord<A> {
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
    pub these_alignments: Option<A>,
}

/// Compare two values, for use in sorting functions.
#[inline(always)]
pub fn CMP<T: PartialOrd>(a: T, b: T) -> i32 {
    if a > b { 1 } else if a < b { -1 } else { 0 }
}

/// Compare two records in the heap.
pub fn s_compo_heap_record_compare<A>(place1: &BlastCompo_HeapRecord<A>, place2: &BlastCompo_HeapRecord<A>) -> bool {
    let mut result: i32 = CMP(place1.best_evalue, place2.best_evalue);
    if result == 0 {
        result = CMP(place2.best_score, place1.best_score);
    }
    if result == 0 {
        result = CMP(place2.subject_index, place1.subject_index);
    }
    result > 0
}

/// Swap two records in the heap.
pub fn s_compo_heap_record_swap<A>(record1: &mut BlastCompo_HeapRecord<A>, record2: &mut BlastCompo_HeapRecord<A>) {
    core::mem::swap(record1, record2);
}

/* The root of a heap is element 1, so that 2 i and 2 i + 1 are below i; it is at index 0 of the
 * array. */

/// Verify that the subtree rooted at element i is ordered so as to be
/// as to be a valid heap.  This routine checks every element in the
/// subtree, and so is very time consuming.  It is for debugging
/// purposes only.
pub fn s_compo_heap_is_valid<A>(heap_array: &[BlastCompo_HeapRecord<A>], i: i32, n: i32) -> bool {
    /* indices of nodes to the left and right of node i */
    let left: i32 = 2 * i;
    let right: i32 = 2 * i + 1;
    let element = |i: i32| &heap_array[i as usize - 1];

    if right <= n {
        return !s_compo_heap_record_compare(element(right), element(i)) && s_compo_heap_is_valid(heap_array, right, n);
    }
    if left <= n {
        return !s_compo_heap_record_compare(element(left), element(i)) && s_compo_heap_is_valid(heap_array, left, n);
    }
    true
}

/// Relocate the top element of a subtree so that on exit the subtree
/// is in valid heap order.  On entry, all elements but the root of the
/// subtree must be in valid heap order.
///
/// @param heapArray    array representing the heap stored as a binary tree
/// @param top          the index of the root element of a subtree
/// @param n            the size of the entire heap.
pub fn s_compo_heapify_down<A>(heap_array: &mut [BlastCompo_HeapRecord<A>], top: i32) {
    let n = heap_array.len();
    let mut i: usize;
    let mut left: usize;
    let mut right: usize;
    let mut largest: usize; /* placeholders for indices in swapping */

    largest = top as usize;
    loop {
        i = largest;
        left = 2 * i;
        right = 2 * i + 1;
        if left <= n && s_compo_heap_record_compare(&heap_array[left - 1], &heap_array[i - 1]) {
            largest = left;
        } else {
            largest = i;
        }
        if right <= n && s_compo_heap_record_compare(&heap_array[right - 1], &heap_array[largest - 1]) {
            largest = right;
        }
        if largest == i {
            break;
        }
        let [record1, record2] = heap_array.get_disjoint_mut([i - 1, largest - 1]).expect("two records");
        s_compo_heap_record_swap(record1, record2);
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(heap_array, top, n as i32));
    }
}

/// Relocate a leaf in the heap so that the entire heap is in valid
/// heap order.  On entry, all elements but the leaf must be in valid
/// heap order.
///
/// @param heapArray      array representing the heap as a binary tree
/// @param i              element in heap array that may be out of order [in]
pub fn s_compo_heapify_up<A>(heap_array: &mut [BlastCompo_HeapRecord<A>], i: i32) {
    let mut i = i as usize;
    /* index to the node that is the
    parent of node i */
    let mut parent = i / 2;
    while parent >= 1 && s_compo_heap_record_compare(&heap_array[i - 1], &heap_array[parent - 1]) {
        let [record1, record2] = heap_array.get_disjoint_mut([i - 1, parent - 1]).expect("two records");
        s_compo_heap_record_swap(record1, record2);

        i = parent;
        parent /= 2;
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(heap_array, 1, i as i32));
    }
}

/// Convert a BlastCompo_Heap from a representation as an unordered array to
///  a representation as a heap-ordered array.
///
///  @param self         the BlastCompo_Heap to convert
pub fn s_convert_to_heap<A>(self_: &mut BlastCompo_Heap<A>) {
    if !self_.is_heap {
        /* If we aren't already a heap */
        self_.is_heap = true;
        for i in (1..=self_.array.len() as i32 / 2).rev() {
            s_compo_heapify_down(&mut self_.array, i);
        }
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(&self_.array, 1, self_.array.len() as i32));
    }
}

/// Documented in compo_heap.h.
pub fn blast_compo_heap_would_insert<A>(
    self_: &mut BlastCompo_Heap<A>,
    e_value: f64,
    score: i32,
    subject_index: i32,
) -> bool {
    if (self_.array.len() as i32) < self_.heap_threshold || e_value <= self_.ecutoff || e_value < self_.worst_evalue {
        true
    } else {
        /* self is either currently a heap, or must be converted to
         * one; use s_CompoHeapRecordCompare to compare against
         * the worst element in the heap */
        if !self_.is_heap {
            s_convert_to_heap(self_);
        }
        /* temporary record to
        compare against */
        let heap_record =
            BlastCompo_HeapRecord { best_evalue: e_value, best_score: score, subject_index, these_alignments: None };

        /* C reads behind an empty heap, which is there if the threshold is 0 */
        self_.array.first().is_some_and(|worst| s_compo_heap_record_compare(worst, &heap_record))
    }
}

/// Insert a new heap record at the end of *array.
///
/// @param *array            the array to receive the new record
/// @param alignments        a list of alignments
/// @param eValue            the best evalue among the alignments
/// @param score             the best score among the alignments
/// @param subject_index     the index of the subject sequence in the database
pub fn s_comp_heap_record_insert_at_end<A>(
    array: &mut Vec<BlastCompo_HeapRecord<A>>,
    alignments: A,
    e_value: f64,
    score: i32,
    subject_index: i32,
) {
    array.push(BlastCompo_HeapRecord {
        best_evalue: e_value,
        best_score: score,
        subject_index,
        these_alignments: Some(alignments),
    });
}

/// Documented in compo_heap.h.
pub fn blast_compo_heap_insert<A>(
    self_: &mut BlastCompo_Heap<A>,
    alignments: A,
    e_value: f64,
    score: i32,
    subject_index: i32,
    discarded_alignments: &mut Option<A>,
) {
    *discarded_alignments = None;
    if !self_.is_heap && self_.array.len() as i32 >= self_.heap_threshold {
        s_convert_to_heap(self_);
    }
    if !self_.is_heap {
        /* "self" is currently a list. Add the new alignments to the end */
        s_comp_heap_record_insert_at_end(&mut self_.array, alignments, e_value, score, subject_index);
        if self_.worst_evalue < e_value {
            self_.worst_evalue = e_value;
        }
    } else {
        /* "self" is currently a heap */
        if (self_.array.len() as i32) < self_.heap_threshold
            || e_value <= self_.ecutoff && self_.worst_evalue <= self_.ecutoff
        {
            /* The new alignments must be inserted into the heap, and all old
             * alignments retained */
            s_comp_heap_record_insert_at_end(&mut self_.array, alignments, e_value, score, subject_index);
            let n = self_.array.len() as i32;
            s_compo_heapify_up(&mut self_.array, n);
        } else {
            /* Some set of alignments must be discarded; discardedAlignments
             * will hold a pointer to these alignments. */
            /* Candidate record
            for insertion */
            let mut heap_record = BlastCompo_HeapRecord {
                best_evalue: e_value,
                best_score: score,
                subject_index,
                these_alignments: Some(alignments),
            };

            if let Some(worst) = self_.array.first_mut()
                && s_compo_heap_record_compare(worst, &heap_record)
            {
                /* The new record should be inserted, and the largest
                 * element currently in the heap may be discarded */
                core::mem::swap(worst, &mut heap_record);
            }
            *discarded_alignments = heap_record.these_alignments;
            s_compo_heapify_down(&mut self_.array, 1);
        }
        /* end else some set of alignments must be discarded */
        if let Some(worst) = self_.array.first() {
            self_.worst_evalue = worst.best_evalue;
        }
        if COMPO_INTENSE_DEBUG != 0 {
            debug_assert!(s_compo_heap_is_valid(&self_.array, 1, self_.array.len() as i32));
        }
    }
    /* end else "self" is currently a heap. */
}

/// Documented in compo_heap.h.
pub fn blast_compo_heap_filled_to_cutoff<A>(self_: &BlastCompo_Heap<A>) -> bool {
    self_.array.len() as i32 >= self_.heap_threshold && self_.worst_evalue <= self_.ecutoff
}

/// Documented in compo_heap.h.
pub fn blast_compo_heap_initialize<A>(heap_threshold: i32, ecutoff: f64) -> BlastCompo_Heap<A> {
    BlastCompo_Heap {
        heap_threshold,
        ecutoff,
        worst_evalue: 0.0,
        /* Begin life as a list */
        array: Vec::with_capacity(MIN(HEAP_INITIAL_CAPACITY, heap_threshold).max(0) as usize),
        is_heap: false,
    }
}

/// Documented in compo_heap.h.
pub fn blast_compo_heap_pop<A>(self_: &mut BlastCompo_Heap<A>) -> Option<A> {
    let mut results: Option<A> = None; /* the list of SeqAligns to be returned */

    s_convert_to_heap(self_);
    if !self_.array.is_empty() {
        /* The heap is not empty; the last element takes the place of the first */
        results = self_.array.swap_remove(0).these_alignments;
        if !self_.array.is_empty() {
            /* The heap is still not empty */
            s_compo_heapify_down(&mut self_.array, 1);
        }
    }
    if COMPO_INTENSE_DEBUG != 0 {
        debug_assert!(s_compo_heap_is_valid(&self_.array, 1, self_.array.len() as i32));
    }
    results
}
