//! Port of `include/algo/blast/core/greedy_align.h` and `src/algo/blast/core/greedy_align.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use crate::algo::blast::core::blast_util::{FENCE_SENTRY, NCBI2NA_UNPACK_BASE};
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapPrelimEditBlock, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_prelim_edit_block_add};
use crate::algo::blast::core::ncbi_math::blast_gdb3;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, TRUE};

// ===== include/algo/blast/core/greedy_align.h =====

/// sequence_length / (this number) is a measure of how hard the
/// alignment code will work to find the optimal alignment; in fact
/// this gives a worst case bound on the number of loop iterations
pub const GREEDY_MAX_COST_FRACTION: i32 = 2;

/// The largest distance to be examined for an optimal alignment
pub const GREEDY_MAX_COST: i32 = 1000;

/// Bookkeeping structure for greedy alignment. When aligning
/// two sequences, the members of this structure store the
/// largest offset into the second sequence that leads to a
/// high-scoring alignment for a given start point
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct SGreedyOffset {
    /// Best offset for a path ending in an insertion
    pub insert_off: i32,
    /// Best offset for a path ending in a match
    pub match_off: i32,
    /// Best offset for a path ending in a deletion
    pub delete_off: i32,
}

/// Space structure for greedy alignment algorithm
#[derive(Clone)]
pub struct SMBSpace {
    /// array of bookkeeping structures
    pub space_array: Vec<SGreedyOffset>,
    /// number of structures actually in use
    pub space_used: i32,
}

/// All auxiliary memory needed for the greedy extension algorithm.
pub struct SGreedyAlignMem {
    /// max distance to search
    pub max_dist: i32,
    /// Xdrop value
    pub xdrop: i32,
    /// 2-D array of distances: rows in last_seq2_off_rows or space
    pub last_seq2_off: Vec<*mut i32>,
    /// the memory of the first rows of last_seq2_off
    pub last_seq2_off_rows: Vec<i32>,
    /// array of maximum scores
    pub max_score: Vec<i32>,
    /// Like last_seq2_off but for
    /// affine searches
    pub last_seq2_off_affine: Vec<*mut SGreedyOffset>,
    /// the memory of the first rows of last_seq2_off_affine
    pub last_seq2_off_affine_rows: Vec<SGreedyOffset>,
    /// bounds on ranges of diagonals
    pub diag_bounds: Vec<i32>,
    /// local memory pool for
    /// SGreedyOffset structs
    pub space: Vec<SMBSpace>,
}

impl SGreedyAlignMem {
    /// Lets the first rows point to their memory
    pub fn set_rows(&mut self) {
        let length = (2 * self.max_dist + 6) as usize;
        for (row, memory) in self.last_seq2_off.iter_mut().zip(self.last_seq2_off_rows.chunks_mut(length)) {
            *row = memory.as_mut_ptr();
        }
        for (row, memory) in self.last_seq2_off_affine.iter_mut().zip(self.last_seq2_off_affine_rows.chunks_mut(length)) {
            *row = memory.as_mut_ptr();
        }
    }
}

impl Clone for SGreedyAlignMem {
    fn clone(&self) -> Self {
        let mut copy = SGreedyAlignMem {
            last_seq2_off: self.last_seq2_off.clone(),
            last_seq2_off_rows: self.last_seq2_off_rows.clone(),
            max_score: self.max_score.clone(),
            last_seq2_off_affine: self.last_seq2_off_affine.clone(),
            last_seq2_off_affine_rows: self.last_seq2_off_affine_rows.clone(),
            diag_bounds: self.diag_bounds.clone(),
            space: self.space.clone(),
            ..*self
        };
        copy.set_rows();
        copy
    }
}

/// Structure for locating high-scoring seeds for greedy alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SGreedySeed {
    /// query offset of start of run of matches
    pub start_q: i32,
    /// subject offset of start of run of matches
    pub start_s: i32,
    /// length of run of matches
    pub match_length: i32,
}

// ===== src/algo/blast/core/greedy_align.c =====

/// see greedy_align.h for description
pub fn mb_space_new(mut num_space_arrays: i32) -> SMBSpace {
    let k_min_space: i32 = 1000000;

    num_space_arrays = MAX(k_min_space, num_space_arrays);

    SMBSpace { space_array: vec![SGreedyOffset::default(); num_space_arrays as usize], space_used: 0 }
}

/// Mark the input collection of space structures as unused
/// @param space The space to mark
pub fn s_refresh_mb_space(space: &mut [SMBSpace]) {
    for array in space {
        array.space_used = 0;
    }
}

/// Allocate a specified number of SGreedyOffset structures from
/// a memory pool
///
/// @param pool The memory pool [in]
/// @param num_alloc The number of structures to allocate [in]
/// @return Pointer to the allocated memory, or NULL in case of error
pub fn s_get_mb_space(pool: &mut Vec<SMBSpace>, num_alloc: i32) -> *mut SGreedyOffset {
    let mut i = 0;
    if num_alloc < 0 {
        return null_mut();
    }

    /* @todo FIXME: Calling code must never ask for more
    than kMinSpace structures (defined in MBSpaceNew()) */
    while pool[i].space_used + num_alloc > pool[i].space_array.len() as i32 {
        i += 1;
        if i == pool.len() {
            pool.push(mb_space_new(num_alloc));
        }
    }

    let start = pool[i].space_used as usize;
    pool[i].space_used += num_alloc;

    // Not from a slice, which would end the use of the pointers given out before
    pool[i].space_array.as_mut_ptr().wrapping_add(start)
}

/// Signal that a diagonal is invalid
pub const kInvalidOffset: i32 = -2;

/// During the traceback for a greedy alignment with affine
/// gap penalties, determine the next state of the traceback after
/// moving upwards in the traceback array from a substitution
///
/// @param last_seq2_off Array of offsets into the second sequence;
/// last_seq2_off[d][k] gives the largest offset into
/// the second sequence that lies on diagonal k and
/// has distance d [in]
/// @param diag_lower Array of lower bounds on diagonal index [in]
/// @param diag_upper Array of upper bounds on diagonal index [in]
/// @param d Starting distance [in][out]
/// @param diag The diagonal of the current traceback position [in]
/// @param op_cost The sum of the match and mismatch scores [in]
/// @param seq2_index The offset into the second sequence after the traceback
/// operation has completed [out]
/// @return The state for the next traceback operation
pub unsafe extern "C-unwind" fn s_get_next_affine_tback_from_match(
    last_seq2_off: *mut *mut SGreedyOffset,
    diag_lower: *mut i32,
    diag_upper: *mut i32,
    d: &mut i32,
    diag: i32,
    op_cost: i32,
    seq2_index: &mut i32,
) -> EGapAlignOpType {
    let new_seq2_index: i32;

    /* the goal here is to choose the largest seq2 offset
    that leads to the current distance. There are three
    choices possible and each is checked in turn */
    if diag >= *diag_lower.offset((*d - op_cost) as isize)
        && diag <= *diag_upper.offset((*d - op_cost) as isize)
    {
        new_seq2_index = (*(*last_seq2_off.offset((*d - op_cost) as isize)).wrapping_offset(diag as isize)).match_off;
        if new_seq2_index
            >= MAX(
                (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).insert_off,
                (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).delete_off,
            )
        {
            *d -= op_cost;
            *seq2_index = new_seq2_index;
            return eGapAlignSub;
        }
    }
    if (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).insert_off
        > (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).delete_off
    {
        *seq2_index = (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).insert_off;
        return eGapAlignIns;
    } else {
        *seq2_index = (*(*last_seq2_off.offset(*d as isize)).wrapping_offset(diag as isize)).delete_off;
        return eGapAlignDel;
    }
}

/// During the traceback for a greedy alignment with affine
/// gap penalties, determine the next state of the traceback after
/// moving upwards in the traceback array from an insertion or deletion
///
/// @param last_seq2_off Array of offsets into the second sequence;
/// last_seq2_off[d][k] gives the largest offset into
/// the second sequence that lies on diagonal k and
/// has distance d [in]
/// @param diag_lower Array of lower bounds on diagonal index [in]
/// @param diag_upper Array of upper bounds on diagonal index [in]
/// @param d Starting distance [in][out]
/// @param diag The diagonal of the current traceback position [in]
/// @param gap_open open a gap [in]
/// @param gap_extend (Modified) cost to extend a gap [in]
/// @param IorD The state of the traceback at present [in]
/// @return The state for the next traceback operation
pub unsafe extern "C-unwind" fn s_get_next_affine_tback_from_indel(
    last_seq2_off: *mut *mut SGreedyOffset,
    diag_lower: *mut i32,
    diag_upper: *mut i32,
    d: &mut i32,
    diag: i32,
    gap_open: i32,
    gap_extend: i32,
    ior_d: EGapAlignOpType,
) -> EGapAlignOpType {
    let new_diag: i32;
    let new_seq2_index: i32;
    let gap_open_extend: i32 = gap_open + gap_extend;
    let mut last_d: i32;

    /* as with the previous routine, the traceback operation
    that leads to the current one must be determined. Either
    a gap is opened from a previous run of matches, or a
    gap is extended. If several traceback choices are
    available, choose the one that generates the largest
    seq2 offset */
    /* if the previous traceback operation is a gap, then it
    starts one diagonal away from the current diagonal... */
    if ior_d == eGapAlignIns {
        new_diag = diag - 1;
    } else {
        new_diag = diag + 1;
    }

    /* ...and its seq2 offset is fixed */
    last_d = *d - gap_extend;
    if new_diag >= *diag_lower.offset(last_d as isize) && new_diag <= *diag_upper.offset(last_d as isize) {
        if ior_d == eGapAlignIns {
            new_seq2_index = (*(*last_seq2_off.offset(last_d as isize)).wrapping_offset(new_diag as isize)).insert_off;
        } else {
            new_seq2_index = (*(*last_seq2_off.offset(last_d as isize)).wrapping_offset(new_diag as isize)).delete_off;
        }
    } else {
        /* signal that no gap can be extended
        to achieve distance d */
        new_seq2_index = kInvalidOffset;
    }

    /* make the next traceback operation a match if it is
    valid to do so and the resulting seq2 offset exceeds the
    one derived from extending a gap */
    last_d = *d - gap_open_extend;
    if new_diag >= *diag_lower.offset(last_d as isize)
        && new_diag <= *diag_upper.offset(last_d as isize)
        && new_seq2_index < (*(*last_seq2_off.offset(last_d as isize)).wrapping_offset(new_diag as isize)).match_off
    {
        *d -= gap_open_extend;
        return eGapAlignSub;
    }

    debug_assert!(new_seq2_index != kInvalidOffset);
    *d -= gap_extend;
    ior_d
}

/// During the traceback for a non-affine greedy alignment,
/// compute the diagonal that will result from the next
/// traceback operation
///
/// @param last_seq2_off Array of offsets into the second sequence;
/// last_seq2_off[d][k] gives the largest offset into
/// the second sequence that lies on diagonal k and
/// has distance d [in]
/// @param d Starting distance [in]
/// @param diag Index of diagonal that produced the starting distance [in]
/// @param seq2_index The offset into the second sequence after the traceback
/// operation has completed [out]
/// @return The diagonal resulting from the next traceback operation
/// being applied
pub unsafe extern "C-unwind" fn s_get_next_non_affine_tback(
    last_seq2_off: *mut *mut i32,
    d: i32,
    diag: i32,
    seq2_index: &mut i32,
) -> i32 {
    /* choose the traceback operation that results in the
    largest seq2 offset at this point, then compute the
    new diagonal that is implied by the operation */
    if *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag - 1) as isize)
        > MAX(
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(diag as isize),
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag + 1) as isize),
        )
    {
        *seq2_index = *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag - 1) as isize);
        return diag - 1; /* gap in seq2 */
    }
    if *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(diag as isize)
        > *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag + 1) as isize)
    {
        *seq2_index = *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(diag as isize);
        return diag; /* match */
    }
    *seq2_index = *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag + 1) as isize);
    return diag + 1; /* gap in seq1 */
}

/// Bits that are set in letters of 4 and more (ambiguities), for eight letters.
const AMBIGUITIES: u64 = 0xFCFC_FCFC_FCFC_FCFC;

/// The four letters of a packed byte, the first one in the lowest byte.
static UNPACKED: [u32; 256] = {
    let mut t = [0; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = (i as u32 >> 6) | (i as u32 >> 4 & 3) << 8 | (i as u32 >> 2 & 3) << 16 | (i as u32 & 3) << 24;
        i += 1;
    }
    t
};

/// Eight letters of a packed sequence from letter `pos` on, the first one in the lowest byte. Reads no byte without one of them.
#[inline(always)]
unsafe fn unpack_eight(seq: *const u8, pos: i32) -> u64 {
    let packed = seq.offset((pos / 4) as isize);
    let shift = pos % 4 * 2;
    let third = if shift != 0 { *packed.add(2) as u32 } else { 0 };
    let bytes = ((*packed as u32) << 16 | (*packed.add(1) as u32) << 8 | third) >> (8 - shift);
    UNPACKED[(bytes >> 8 & 0xFF) as usize] as u64 | (UNPACKED[(bytes & 0xFF) as usize] as u64) << 32
}

/// Find the first mismatch in a pair of sequences
/// @param seq1 First sequence (always uncompressed) [in]
/// @param seq2 Second sequence (compressed or uncompressed) [in]
/// @param len1 Length of seq1 [in]
/// @param len2 Length of seq2 [in]
/// @param seq1_index Starting offset in seq1 [in]
/// @param seq2_index Starting offset in seq2 [in]
/// @param fence_hit Set to TRUE if an end-of-initialized-data sentinel
///                  is encountered in seq2 [out]
/// @param reverse If TRUE, comparison proceeds backwards from the end
///                of seq1 and seq2 [in]
/// @param rem When seq2 is part of a larger compressed sequence, this is
///            the offset within a byte of seq2[0]. Set to 4 if seq2
///            is uncompressed [in]
/// @return Number of exact matches found before a mismatch was encountered
#[inline(always)]
pub unsafe extern "C-unwind" fn s_find_first_mismatch(
    seq1: *const u8,
    seq2: *const u8,
    len1: i32,
    len2: i32,
    mut seq1_index: i32,
    mut seq2_index: i32,
    fence_hit: Option<&mut Boolean>,
    reverse: Boolean,
    rem: u8,
) -> i32 {
    let tmp: i32 = seq1_index;

    /* Sentry detection here should be relatively inexpensive: The
    sentry value cannot appear in the query, so detection only
    needs to be done at exit from the subject-query matching loop.
    For uncompressed sequences, ambiguities in the query (i.e. seq1)
    always count as mismatches */
    if reverse != 0 {
        if rem == 4 {
            /* eight letters at a time; the first byte that isn't 0 in their difference is the mismatch */
            while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                let word1 = u64::from_le(seq1.offset((len1 - 8 - seq1_index) as isize).cast::<u64>().read_unaligned());
                let word2 = u64::from_le(seq2.offset((len2 - 8 - seq2_index) as isize).cast::<u64>().read_unaligned());
                let difference = word1 ^ word2 | word1 & AMBIGUITIES;
                if difference != 0 {
                    seq1_index += difference.leading_zeros() as i32 / 8;
                    seq2_index += difference.leading_zeros() as i32 / 8;
                    break;
                }
                seq1_index += 8;
                seq2_index += 8;
            }
            while seq1_index < len1
                && seq2_index < len2
                && *seq1.offset((len1 - 1 - seq1_index) as isize) < 4
                && *seq1.offset((len1 - 1 - seq1_index) as isize)
                    == *seq2.offset((len2 - 1 - seq2_index) as isize)
            {
                seq1_index += 1;
                seq2_index += 1;
            }

            if seq2_index < len2 && *seq2.offset((len2 - 1 - seq2_index) as isize) as i32 == FENCE_SENTRY {
                *fence_hit.expect("the sequence is a part of one, so there is somebody to tell") = TRUE;
            }
        } else {
            while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                let word1 = u64::from_le(seq1.offset((len1 - 8 - seq1_index) as isize).cast::<u64>().read_unaligned());
                let difference = word1 ^ unpack_eight(seq2, len2 - 8 - seq2_index);
                if difference != 0 {
                    seq1_index += difference.leading_zeros() as i32 / 8;
                    seq2_index += difference.leading_zeros() as i32 / 8;
                    break;
                }
                seq1_index += 8;
                seq2_index += 8;
            }
            while seq1_index < len1
                && seq2_index < len2
                && *seq1.offset((len1 - 1 - seq1_index) as isize) as i32
                    == NCBI2NA_UNPACK_BASE(
                        *seq2.offset(((len2 - 1 - seq2_index) / 4) as isize) as i32,
                        3 - (len2 - 1 - seq2_index) % 4,
                    )
            {
                seq1_index += 1;
                seq2_index += 1;
            }
        }
    } else {
        if rem == 4 {
            while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                let word1 = u64::from_le(seq1.offset(seq1_index as isize).cast::<u64>().read_unaligned());
                let word2 = u64::from_le(seq2.offset(seq2_index as isize).cast::<u64>().read_unaligned());
                let difference = word1 ^ word2 | word1 & AMBIGUITIES;
                if difference != 0 {
                    seq1_index += difference.trailing_zeros() as i32 / 8;
                    seq2_index += difference.trailing_zeros() as i32 / 8;
                    break;
                }
                seq1_index += 8;
                seq2_index += 8;
            }
            while seq1_index < len1
                && seq2_index < len2
                && *seq1.offset(seq1_index as isize) < 4
                && *seq1.offset(seq1_index as isize) == *seq2.offset(seq2_index as isize)
            {
                seq1_index += 1;
                seq2_index += 1;
            }

            if seq2_index < len2 && *seq2.offset(seq2_index as isize) as i32 == FENCE_SENTRY {
                *fence_hit.expect("the sequence is a part of one, so there is somebody to tell") = TRUE;
            }
        } else {
            while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                let word1 = u64::from_le(seq1.offset(seq1_index as isize).cast::<u64>().read_unaligned());
                let difference = word1 ^ unpack_eight(seq2, seq2_index + rem as i32);
                if difference != 0 {
                    seq1_index += difference.trailing_zeros() as i32 / 8;
                    seq2_index += difference.trailing_zeros() as i32 / 8;
                    break;
                }
                seq1_index += 8;
                seq2_index += 8;
            }
            while seq1_index < len1
                && seq2_index < len2
                && *seq1.offset(seq1_index as isize) as i32
                    == NCBI2NA_UNPACK_BASE(
                        *seq2.offset(((seq2_index + rem as i32) / 4) as isize) as i32,
                        3 - (seq2_index + rem as i32) % 4,
                    )
            {
                seq1_index += 1;
                seq2_index += 1;
            }
        }
    }

    seq1_index - tmp
}

/// Perform the greedy extension algorithm with non-affine gap penalties.
/// @param seq1 First sequence (always uncompressed) [in]
/// @param len1 Maximal extension length in first sequence [in]
/// @param seq2 Second sequence (may be compressed) [in]
/// @param len2 Maximal extension length in second sequence [in]
/// @param reverse Is extension performed in backwards direction? [in]
/// @param xdrop_threshold X-dropoff value to use in extension [in]
/// @param match_cost Match score to use in extension [in]
/// @param mismatch_cost Mismatch score to use in extension [in]
/// @param seq1_align_len Length of extension on sequence 1 [out]
/// @param seq2_align_len Length of extension on sequence 2 [out]
/// @param aux_data Structure containing all preallocated memory [in]
/// @param edit_block Edit script structure for saving traceback.
///          Traceback is not saved if NULL is passed. [in] [out]
/// @param rem Offset within a byte of the compressed second sequence.
///          Set to 4 if sequence is uncompressed. [in]
/// @param fence_hit True is returned here if overrun is detected. [in]
/// @param seed Structure to remember longest run of exact matches [out]
/// @return The minimum distance between the two sequences, i.e.
///          the number of mismatches plus gaps in the resulting alignment
pub unsafe fn blast_greedy_align(
    seq1: *const u8,
    len1: i32,
    seq2: *const u8,
    len2: i32,
    reverse: Boolean,
    xdrop_threshold: i32,
    match_cost: i32,
    mismatch_cost: i32,
    seq1_align_len: &mut i32,
    seq2_align_len: &mut i32,
    aux_data: &mut SGreedyAlignMem,
    mut edit_block: Option<&mut GapPrelimEditBlock>,
    rem: u8,
    mut fence_hit: Option<&mut Boolean>,
    seed: &mut SGreedySeed,
) -> i32 {
    let mut seq1_index: i32;
    let mut seq2_index: i32;
    let mut index: i32;
    let mut d: i32;
    let mut k: i32;
    let mut diag_lower: i32;
    let mut diag_upper: i32;
    let max_dist: i32;
    let diag_origin: i32;
    let mut best_dist: i32;
    let mut best_diag: i32;
    let last_seq2_off: *mut *mut i32;
    let max_score: *mut i32;
    let xdrop_offset: i32;
    let mut longest_match_run: i32;
    let mut end1_reached: Boolean;
    let mut end2_reached: Boolean;
    let mem_pool: &mut Vec<SMBSpace>;
    let mut converged: Boolean = FALSE;
    'done: {
        /* ordinary dynamic programming alignment, for each offset
        in seq1, walks through offsets in seq2 until an X-dropoff
        test fails, saving the best score encountered along
        the way. Instead of score, this code tracks the 'distance'
        (number of mismatches plus number of gaps) between seq1
        and seq2. Instead of walking through sequence offsets, it
        walks through diagonals that can achieve a given distance.

        Note that in what follows, the numbering of diagonals implies
        a dot matrix where increasing seq1 offsets go to the right on
        the x axis, and increasing seq2 offsets go up the y axis.
        The gapped alignment thus proceeds up and to the right in
        the graph, and diagonals are numbered increasing to the right */
        best_dist = 0;
        best_diag = 0;

        /* set the number of distinct distances the algorithm will
        examine in the search for an optimal alignment. The
        heuristic worst-case running time of the algorithm is
        O(max_dist**2 + (len1+len2)); for sequences which are
        very similar, the average running time will be sig-
        nificantly better than this */
        max_dist = aux_data.max_dist;

        /* the main loop assumes that the index of all diagonals is
        biased to lie in the middle of allocated bookkeeping
        structures */
        diag_origin = max_dist + 2;

        /* last_seq2_off[d][k] is the largest offset into seq2 that
        lies on diagonal k and has distance d */
        last_seq2_off = aux_data.last_seq2_off.as_mut_ptr();

        /* Instead of tracking the best alignment score and using
        xdrop_theshold directly, track the best score for each
        unique distance and use the best score for some previously
        computed distance to implement the X-dropoff test.

        xdrop_offset gives the distance backwards in the score
        array to look */
        xdrop_offset = (xdrop_threshold + match_cost / 2) / (match_cost + mismatch_cost) + 1;

        /* find the offset of the first mismatch between seq1 and seq2 */
        index = s_find_first_mismatch(seq1, seq2, len1, len2, 0, 0, fence_hit.as_deref_mut(), reverse, rem);

        /* update the extents of the alignment, and bail out
        early if no further work is needed */
        *seq1_align_len = index;
        *seq2_align_len = index;
        seq1_index = index;

        seed.start_q = 0;
        seed.start_s = 0;
        longest_match_run = index;
        seed.match_length = longest_match_run;

        if index == len1 || index == len2 {
            /* Return the number of differences, which is zero here */
            if let Some(edit_block) = edit_block {
                gap_prelim_edit_block_add(edit_block, eGapAlignSub, index);
            }
            return 0;
        }

        /* set up the memory pool */
        mem_pool = &mut aux_data.space;
        if edit_block.is_some() {
            s_refresh_mb_space(mem_pool);
        }

        /* set up the array of per-distance maximum scores. There
        are max_diags + xdrop_offset distances to track, the first
        xdrop_offset of which are 0 */
        max_score = aux_data.max_score.as_mut_ptr().offset(xdrop_offset as isize);
        index = 0;
        while index < xdrop_offset {
            aux_data.max_score[index as usize] = 0;
            index += 1;
        }

        /* fill in the initial offsets of the distance matrix */
        *(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize) = seq1_index;
        *max_score.add(0) = seq1_index * match_cost;
        diag_lower = diag_origin - 1;
        diag_upper = diag_origin + 1;
        end2_reached = FALSE;
        end1_reached = end2_reached;

        /* for each distance */
        d = 1;
        while d <= max_dist {
            let mut xdrop_score: i32;
            let curr_score: i32;
            let mut curr_extent: i32 = 0;
            let mut curr_seq2_index: i32 = 0;
            let mut curr_diag: i32 = 0;
            let tmp_diag_lower: i32 = diag_lower;
            let tmp_diag_upper: i32 = diag_upper;

            /* assign impossible seq2 offsets to any diagonals that
            are not in the range (diag_lower,diag_upper).
            These will serve as sentinel values for the
            inner loop */
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag_lower - 1) as isize) = kInvalidOffset;
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(diag_lower as isize) = kInvalidOffset;
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(diag_upper as isize) = kInvalidOffset;
            *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((diag_upper + 1) as isize) = kInvalidOffset;

            /* compute the score for distance d that corresponds to
            the X-dropoff criterion */
            xdrop_score = *max_score.offset((d - xdrop_offset) as isize) + (match_cost + mismatch_cost) * d
                - xdrop_threshold;
            xdrop_score = (xdrop_score as f64 / (match_cost / 2) as f64).ceil() as i32;

            /* for each diagonal of interest */
            k = tmp_diag_lower;
            while k <= tmp_diag_upper {
                /* find the largest offset into seq2 that increases
                the distance from d-1 to d (i.e. keeps the alignment
                from getting worse for as long as possible), then
                choose the offset into seq1 that will keep the
                resulting diagonal fixed at k

                Note that this requires kInvalidOffset+1 to be smaller
                than any valid offset into seq2, i.e. to be negative */
                seq2_index = MAX(
                    *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((k + 1) as isize),
                    *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset(k as isize),
                ) + 1;
                seq2_index =
                    MAX(seq2_index, *(*last_seq2_off.offset((d - 1) as isize)).wrapping_offset((k - 1) as isize));
                seq1_index = seq2_index + k - diag_origin;

                if seq2_index < 0 || seq1_index + seq2_index < xdrop_score {
                    /* if no valid diagonal can reach distance d, or the
                    X-dropoff test fails, narrow the range of diagonals
                    to test and skip to the next diagonal */
                    if k == diag_lower {
                        diag_lower += 1;
                    } else {
                        *(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize) = kInvalidOffset;
                    }
                    k += 1;
                    continue;
                }
                diag_upper = k;

                /* slide down diagonal k until a mismatch
                occurs. As long as only matches are encountered,
                the current distance d will not change */
                index = s_find_first_mismatch(
                    seq1, seq2, len1, len2, seq1_index, seq2_index, fence_hit.as_deref_mut(), reverse, rem,
                );
                if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
                    return 0;
                }

                if index > longest_match_run {
                    seed.start_q = seq1_index;
                    seed.start_s = seq2_index;
                    longest_match_run = index;
                    seed.match_length = longest_match_run;
                }
                seq1_index += index;
                seq2_index += index;

                /* set the new largest seq2 offset that achieves
                distance d on diagonal k */
                *(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize) = seq2_index;

                /* since all values of k are constrained to have the
                same distance d, the value of k which maximizes the
                alignment score is the one that covers the most
                of seq1 and seq2 */
                if seq1_index + seq2_index > curr_extent {
                    curr_extent = seq1_index + seq2_index;
                    curr_seq2_index = seq2_index;
                    curr_diag = k;
                }

                /* clamp the bounds on diagonals to avoid walking off
                either sequence. Because the bounds increase by at
                most one for each distance, diag_lower and diag_upper
                can each be of size at most max_diags+2 */
                if seq2_index == len2 {
                    diag_lower = k + 1;
                    end2_reached = TRUE;
                }
                if seq1_index == len1 {
                    diag_upper = k - 1;
                    end1_reached = TRUE;
                }
                k += 1;
            } /* end loop over diagonals */

            /* compute the maximum score possible for distance d */
            curr_score = curr_extent * (match_cost / 2) - d * (match_cost + mismatch_cost);

            /* if this is the best score seen so far, update the
            statistics of the best alignment */
            if curr_score >= *max_score.offset((d - 1) as isize) {
                *max_score.offset(d as isize) = curr_score;
                best_dist = d;
                best_diag = curr_diag;
                *seq2_align_len = curr_seq2_index;
                *seq1_align_len = curr_seq2_index + best_diag - diag_origin;
            } else {
                *max_score.offset(d as isize) = *max_score.offset((d - 1) as isize);
            }

            /* alignment has finished if the lower and upper bounds
            on diagonals to check have converged to each other */
            if diag_lower > diag_upper {
                converged = TRUE;
                break;
            }

            /* set up for the next distance to examine. Because the
            bounds increase by at most one for each distance,
            diag_lower and diag_upper can each be of size at
            most max_diags+2 */
            if end2_reached == 0 {
                diag_lower -= 1;
            }
            if end1_reached == 0 {
                diag_upper += 1;
            }

            /* if no traceback is specified, the next row of
            last_seq2_off can reuse previously allocated memory */
            if edit_block.is_none() {
                /* @todo FIXME The following assumes two arrays of
                at least max_dist+4 Int4's have already been allocated */
                *last_seq2_off.offset((d + 1) as isize) = *last_seq2_off.offset((d - 1) as isize);
            } else {
                /* traceback requires all rows of last_seq2_off to be saved,
                so a new row must be allocated. The allocator provides
                SThreeVal structures which are 3 times larger than Int4,
                so divide requested amount by 3 */
                /* @todo FIXME Should make allocator more general */
                *last_seq2_off.offset((d + 1) as isize) =
                    s_get_mb_space(mem_pool, (diag_upper - diag_lower + 7) / 3).cast();

                /* move the origin for this row backwards */
                *last_seq2_off.offset((d + 1) as isize) =
                    (*last_seq2_off.offset((d + 1) as isize)).wrapping_offset(-(diag_lower as isize)).wrapping_add(2);
            }
            d += 1;
        } /* end loop over distinct distances */

        if converged == 0 {
            return -1;
        }

        let Some(edit_block) = &mut edit_block else {
            return best_dist;
        };

        /* perform traceback */
        d = best_dist;
        seq2_index = *seq2_align_len;

        /* for all positive distances */
        if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
            break 'done;
        }

        while d > 0 {
            let new_diag: i32;
            let mut new_seq2_index: i32 = 0;

            /* retrieve the value of the diagonal after the next
            traceback operation. best_diag starts off with the
            value computed during the alignment process */
            new_diag = s_get_next_non_affine_tback(last_seq2_off, d, best_diag, &mut new_seq2_index);

            if new_diag == best_diag {
                /* same diagonal: issue a group of substitutions */
                if seq2_index - new_seq2_index > 0 {
                    gap_prelim_edit_block_add(edit_block, eGapAlignSub, seq2_index - new_seq2_index);
                }
            } else if new_diag < best_diag {
                /* smaller diagonal: issue a group of substitutions
                and then a gap in seq2 */
                if seq2_index - new_seq2_index > 0 {
                    gap_prelim_edit_block_add(edit_block, eGapAlignSub, seq2_index - new_seq2_index);
                }
                gap_prelim_edit_block_add(edit_block, eGapAlignIns, 1);
            } else {
                /* larger diagonal: issue a group of substitutions
                and then a gap in seq1 */
                if seq2_index - new_seq2_index - 1 > 0 {
                    gap_prelim_edit_block_add(edit_block, eGapAlignSub, seq2_index - new_seq2_index - 1);
                }
                gap_prelim_edit_block_add(edit_block, eGapAlignDel, 1);
            }
            d -= 1;
            best_diag = new_diag;
            seq2_index = new_seq2_index;
        }
    }
    /* handle the final group of substitutions back to distance zero,
    i.e. back to offset zero of seq1 and seq2 */
    if let Some(edit_block) = edit_block {
        gap_prelim_edit_block_add(
            edit_block,
            eGapAlignSub,
            *(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize),
        );
    }

    best_dist
}

/// Perform the greedy extension algorithm with affine gap penalties.
/// @param seq1 First sequence (always uncompressed) [in]
/// @param len1 Maximal extension length in first sequence [in]
/// @param seq2 Second sequence (may be compressed) [in]
/// @param len2 Maximal extension length in second sequence [in]
/// @param reverse Is extension performed in backwards direction? [in]
/// @param xdrop_threshold X-dropoff value to use in extension [in]
/// @param match_cost Match score to use in extension [in]
/// @param mismatch_cost Mismatch score to use in extension [in]
/// @param in_gap_open Gap opening penalty [in]
/// @param in_gap_extend Gap extension penalty [in]
/// @param seq1_align_len Length of extension on sequence 1 [out]
/// @param seq2_align_len Length of extension on sequence 2 [out]
/// @param aux_data Structure containing all preallocated memory [in]
/// @param edit_block Edit script structure for saving traceback.
///          Traceback is not saved if NULL is passed. [in] [out]
/// @param rem Offset within a byte of the compressed second sequence.
///          Set to 4 if sequence is uncompressed. [in]
/// @param fence_hit True is returned here if overrun is detected. [in]
/// @param seed Structure to remember longest run of exact matches [out]
/// @return The score of the alignment
pub unsafe fn blast_affine_greedy_align(
    seq1: *const u8,
    len1: i32,
    seq2: *const u8,
    len2: i32,
    reverse: Boolean,
    mut xdrop_threshold: i32,
    mut match_score: i32,
    mut mismatch_score: i32,
    mut in_gap_open: i32,
    mut in_gap_extend: i32,
    seq1_align_len: &mut i32,
    seq2_align_len: &mut i32,
    aux_data: &mut SGreedyAlignMem,
    edit_block: Option<&mut GapPrelimEditBlock>,
    rem: u8,
    mut fence_hit: Option<&mut Boolean>,
    seed: &mut SGreedySeed,
) -> i32 {
    let mut seq1_index: i32;
    let mut seq2_index: i32;
    let mut index: i32;
    let mut d: i32;
    let mut k: i32;
    let max_dist: i32;
    let scaled_max_dist: i32;
    let diag_origin: i32;
    let mut best_dist: i32;
    let mut best_diag: i32;
    let mut longest_match_run: i32;
    let last_seq2_off: *mut *mut SGreedyOffset;
    let max_score: *mut i32;
    let xdrop_offset: i32;
    let mut end1_diag: i32;
    let mut end2_diag: i32;
    let mem_pool: &mut Vec<SMBSpace>;

    let mut op_cost: i32;
    let mut gap_open: i32;
    let mut gap_extend: i32;
    let gap_open_extend: i32;
    let max_penalty: i32;
    let score_common_factor: i32;
    let match_score_half: i32;

    let mut diag_lower: *mut i32;
    let mut diag_upper: *mut i32;
    let mut curr_diag_lower: i32;
    let mut curr_diag_upper: i32;

    let mut num_nonempty_dist: i32;
    let k_invalid_diag: i32 = 100000000; /* larger than any valid diag. index */
    let mut converged: Boolean = FALSE;

    /* make sure bits of match_score don't disappear if it
    is divided by 2 */
    if match_score % 2 == 1 {
        match_score *= 2;
        mismatch_score *= 2;
        xdrop_threshold *= 2;
        in_gap_open *= 2;
        in_gap_extend *= 2;
    }

    if in_gap_open == 0 && in_gap_extend == 0 {
        return blast_greedy_align(
            seq1,
            len1,
            seq2,
            len2,
            reverse,
            xdrop_threshold,
            match_score,
            mismatch_score,
            seq1_align_len,
            seq2_align_len,
            aux_data,
            edit_block,
            rem,
            fence_hit.as_deref_mut(),
            seed,
        );
    }

    /* ordinary dynamic programming alignment, for each offset
    in seq1, walks through offsets in seq2 until an X-dropoff
    test fails, saving the best score encountered along
    the way. Instead of score, this code tracks the 'distance'
    (number of mismatches plus number of gaps) between seq1
    and seq2. Instead of walking through sequence offsets, it
    walks through diagonals that can achieve a given distance

    Note that in what follows, the numbering of diagonals implies
    a dot matrix where increasing seq1 offsets go to the right on
    the x axis, and increasing seq2 offsets go up the y axis.
    The gapped alignment thus proceeds up and to the right in
    the graph, and diagonals are numbered increasing to the right */
    best_dist = 0;
    best_diag = 0;

    /* fill in derived scores and penalties */
    match_score_half = match_score / 2;
    op_cost = match_score + mismatch_score;
    gap_open = in_gap_open;
    gap_extend = in_gap_extend + match_score_half;
    score_common_factor = blast_gdb3(&mut op_cost, &mut gap_open, &mut gap_extend);
    gap_open_extend = gap_open + gap_extend;
    max_penalty = MAX(op_cost, gap_open_extend);

    /* set the number of distinct distances the algorithm will
    examine in the search for an optimal alignment */
    max_dist = aux_data.max_dist;
    scaled_max_dist = max_dist * gap_extend;

    /* the main loop assumes that the index of all diagonals is
    biased to lie in the middle of allocated bookkeeping structures */
    diag_origin = max_dist + 2;

    /* last_seq2_off[d][k] is the largest offset into seq2 that
    lies on diagonal k and has distance d. Unlike the non-affine
    case, the largest offset for paths ending in an insertion,
    deletion, and match must all be separately saved for
    each d and k */
    last_seq2_off = aux_data.last_seq2_off_affine.as_mut_ptr();

    /* Instead of tracking the best alignment score and using
    xdrop_theshold directly, track the best score for each
    unique distance and use the best score for some previously
    computed distance to implement the X-dropoff test.

    xdrop_offset gives the distance backwards in the score
    array to look */
    xdrop_offset = (xdrop_threshold + match_score_half) / score_common_factor + 1;

    /* find the offset of the first mismatch between seq1 and seq2 */
    index = s_find_first_mismatch(seq1, seq2, len1, len2, 0, 0, fence_hit.as_deref_mut(), reverse, rem);

    if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
        return -1;
    }

    /* update the extents of the alignment, and bail out
    early if no further work is needed */
    *seq1_align_len = index;
    *seq2_align_len = index;
    seq1_index = index;

    seed.start_q = 0;
    seed.start_s = 0;
    longest_match_run = index;
    seed.match_length = longest_match_run;

    if index == len1 || index == len2 {
        /* return the score of the run of matches */
        if let Some(edit_block) = edit_block {
            gap_prelim_edit_block_add(edit_block, eGapAlignSub, index);
        }
        return index * match_score;
    }

    /* set up the memory pool */
    mem_pool = &mut aux_data.space;
    if edit_block.is_some() {
        s_refresh_mb_space(mem_pool);
    }

    /* set up the array of per-distance maximum scores. There
    are scaled_max_dist + xdrop_offset distances to track,
    the first xdrop_offset of which are 0 */
    max_score = aux_data.max_score.as_mut_ptr().offset(xdrop_offset as isize);
    index = 0;
    while index < xdrop_offset {
        aux_data.max_score[index as usize] = 0;
        index += 1;
    }

    /* For affine greedy alignment, contributions to distance d
    can come from distances further back than d-1 (which is
    sufficient for non-affine alignment). Where non-affine
    alignment only needs to track the current bounds on diagonals
    to test, the present code must also track the upper and
    lower bounds on diagonals for max_penalty previous distances.
    These share the same preallocated array */
    diag_lower = aux_data.diag_bounds.as_mut_ptr();
    diag_upper = diag_lower.offset(scaled_max_dist as isize).add(1).offset(max_penalty as isize);

    /* the first max_penalty elements correspond to negative
    distances; initialize with an empty range of diagonals */
    index = 0;
    while index < max_penalty {
        *diag_lower.offset(index as isize) = k_invalid_diag;
        *diag_upper.offset(index as isize) = -k_invalid_diag;
        index += 1;
    }
    diag_lower = diag_lower.offset(max_penalty as isize);
    diag_upper = diag_upper.offset(max_penalty as isize);

    /* fill in the statistics for distance zero, i.e. the initial
    run of exact matches */
    (*(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize)).match_off = seq1_index;
    (*(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize)).insert_off = kInvalidOffset;
    (*(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize)).delete_off = kInvalidOffset;
    *max_score.add(0) = seq1_index * match_score;
    *diag_lower.add(0) = diag_origin;
    *diag_upper.add(0) = diag_origin;

    /* set up for distance 1 */
    curr_diag_lower = diag_origin - 1;
    curr_diag_upper = diag_origin + 1;
    end1_diag = 0;
    end2_diag = 0;
    num_nonempty_dist = 1;
    d = 1;

    /* for each distance */
    while d <= scaled_max_dist {
        let mut xdrop_score: i32;
        let curr_score: i32;
        let mut curr_extent: i32 = 0;
        let mut curr_seq2_index: i32 = 0;
        let mut curr_diag: i32 = 0;
        let tmp_diag_lower: i32 = curr_diag_lower;
        let tmp_diag_upper: i32 = curr_diag_upper;

        /* compute the score for distance d that corresponds to
        the X-dropoff criterion */
        xdrop_score =
            *max_score.offset((d - xdrop_offset) as isize) + score_common_factor * d - xdrop_threshold;
        xdrop_score = (xdrop_score as f64 / match_score_half as f64).ceil() as i32;
        if xdrop_score < 0 {
            xdrop_score = 0;
        }

        /* for each valid diagonal */
        k = tmp_diag_lower;
        while k <= tmp_diag_upper {
            /* As with the non-affine algorithm, the object is
            to find the largest offset into seq2 that can
            achieve distance d from diagonal k. Here, however,
            contributions are possible from distances < d-1 */
            /* begin by assuming the best offset comes from opening
            a gap in seq1. Since opening a gap costs gap_open_extend,
            use the offset associated with a match from that
            far back in the table. Do not use diagonal k+1 if
            it was not valid back then */
            seq2_index = kInvalidOffset;
            if k + 1 <= *diag_upper.offset((d - gap_open_extend) as isize)
                && k + 1 >= *diag_lower.offset((d - gap_open_extend) as isize)
            {
                seq2_index = (*(*last_seq2_off.offset((d - gap_open_extend) as isize))
                    .wrapping_offset((k + 1) as isize))
                .match_off;
            }

            /* Replace with the offset derived from extending a gap
            in seq1, if that is larger */
            if k + 1 <= *diag_upper.offset((d - gap_extend) as isize)
                && k + 1 >= *diag_lower.offset((d - gap_extend) as isize)
                && seq2_index
                    < (*(*last_seq2_off.offset((d - gap_extend) as isize)).wrapping_offset((k + 1) as isize))
                        .delete_off
            {
                seq2_index =
                    (*(*last_seq2_off.offset((d - gap_extend) as isize)).wrapping_offset((k + 1) as isize)).delete_off;
            }

            /* save the index; if it was valid, a deletion
            (= gap in seq1) means seq2 offset slips by one */
            if seq2_index == kInvalidOffset {
                (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).delete_off = kInvalidOffset;
            } else {
                (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).delete_off = seq2_index + 1;
            }

            /* repeat the process assuming a gap is opened or
            extended in seq2. Gaps in seq2 do not change seq2_index */
            seq2_index = kInvalidOffset;
            if k - 1 <= *diag_upper.offset((d - gap_open_extend) as isize)
                && k - 1 >= *diag_lower.offset((d - gap_open_extend) as isize)
            {
                seq2_index = (*(*last_seq2_off.offset((d - gap_open_extend) as isize))
                    .wrapping_offset((k - 1) as isize))
                .match_off;
            }
            if k - 1 <= *diag_upper.offset((d - gap_extend) as isize)
                && k - 1 >= *diag_lower.offset((d - gap_extend) as isize)
                && seq2_index
                    < (*(*last_seq2_off.offset((d - gap_extend) as isize)).wrapping_offset((k - 1) as isize))
                        .insert_off
            {
                seq2_index =
                    (*(*last_seq2_off.offset((d - gap_extend) as isize)).wrapping_offset((k - 1) as isize)).insert_off;
            }
            (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).insert_off = seq2_index;

            /* Compare the greater of the two previous answers with
            the offset associated with a match on diagonal k. */
            seq2_index = MAX(
                (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).insert_off,
                (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).delete_off,
            );
            if k <= *diag_upper.offset((d - op_cost) as isize)
                && k >= *diag_lower.offset((d - op_cost) as isize)
            {
                seq2_index = MAX(
                    seq2_index,
                    (*(*last_seq2_off.offset((d - op_cost) as isize)).wrapping_offset(k as isize)).match_off + 1,
                );
            }

            /* choose the offset into seq1 so as to remain on diagonal k */
            seq1_index = seq2_index + k - diag_origin;

            /* perform the X-dropoff test; if it fails, or no
            previous cell can contribute to the current one,
            give up and try the next diagonal, adjusting the
            bounds on diagonals for distance d */
            if seq2_index < 0 || seq1_index + seq2_index < xdrop_score {
                if k == curr_diag_lower {
                    curr_diag_lower += 1;
                } else {
                    (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).match_off = kInvalidOffset;
                }
                k += 1;
                continue;
            }
            curr_diag_upper = k;

            /* slide down diagonal k until a mismatch
            occurs. As long as only matches are encountered,
            the current distance d will not change */
            index = s_find_first_mismatch(
                seq1, seq2, len1, len2, seq1_index, seq2_index, fence_hit.as_deref_mut(), reverse, rem,
            );

            if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
                return -1;
            }

            if index > longest_match_run {
                seed.start_q = seq1_index;
                seed.start_s = seq2_index;
                longest_match_run = index;
                seed.match_length = longest_match_run;
            }
            seq1_index += index;
            seq2_index += index;

            /* since all values of k are constrained to have the
            same distance d, the value of k which maximizes the
            alignment score is the one that covers the most
            of seq1 and seq2 */
            (*(*last_seq2_off.offset(d as isize)).wrapping_offset(k as isize)).match_off = seq2_index;
            if seq1_index + seq2_index > curr_extent {
                curr_extent = seq1_index + seq2_index;
                curr_seq2_index = seq2_index;
                curr_diag = k;
            }

            /* clamp the bounds on diagonals to avoid walking off
            either sequence */
            if seq1_index == len1 {
                curr_diag_upper = k;
                end1_diag = k - 1;
            }
            if seq2_index == len2 {
                curr_diag_lower = k;
                end2_diag = k + 1;
            }
            k += 1;
        } /* end loop over diagonals */

        /* compute the maximum score possible for distance d */
        curr_score = curr_extent * match_score_half - d * score_common_factor;

        /* if this is the best score seen so far, update the
        statistics of the best alignment */
        if curr_score > *max_score.offset((d - 1) as isize) {
            *max_score.offset(d as isize) = curr_score;
            best_dist = d;
            best_diag = curr_diag;
            *seq2_align_len = curr_seq2_index;
            *seq1_align_len = curr_seq2_index + best_diag - diag_origin;
        } else {
            *max_score.offset(d as isize) = *max_score.offset((d - 1) as isize);
        }

        /* save the bounds on diagonals to examine for distance d.
        Note that in the non-affine case the alignment could stop
        if these bounds converged to each other. Here, however,
        it's possible for distances less than d to continue the
        alignment even if no diagonals are available at distance d.
        Hence we can only stop if max_penalty consecutive ranges
        of diagonals are empty */
        if curr_diag_lower <= curr_diag_upper {
            num_nonempty_dist += 1;
            *diag_lower.offset(d as isize) = curr_diag_lower;
            *diag_upper.offset(d as isize) = curr_diag_upper;
        } else {
            *diag_lower.offset(d as isize) = k_invalid_diag;
            *diag_upper.offset(d as isize) = -k_invalid_diag;
        }

        if *diag_lower.offset((d - max_penalty) as isize) <= *diag_upper.offset((d - max_penalty) as isize) {
            num_nonempty_dist -= 1;
        }

        if num_nonempty_dist == 0 {
            converged = TRUE;
            break;
        }

        /* compute the range of diagonals to test for the next
        value of d. These must be conservative, in that any
        diagonal that could possibly contribute must be allowed.
        curr_diag_lower and curr_diag_upper can each be of size at
        most scaled_max_diags+2; they can also represent an
        empty range, in which case the next value of d will never
        improve the best score */
        d += 1;
        curr_diag_lower = MIN(
            *diag_lower.offset((d - gap_open_extend) as isize),
            *diag_lower.offset((d - gap_extend) as isize),
        ) - 1;
        curr_diag_lower = MIN(curr_diag_lower, *diag_lower.offset((d - op_cost) as isize));

        if end2_diag > 0 {
            curr_diag_lower = MAX(curr_diag_lower, end2_diag);
        }

        curr_diag_upper = MAX(
            *diag_upper.offset((d - gap_open_extend) as isize),
            *diag_upper.offset((d - gap_extend) as isize),
        ) + 1;
        curr_diag_upper = MAX(curr_diag_upper, *diag_upper.offset((d - op_cost) as isize));

        if end1_diag > 0 {
            curr_diag_upper = MIN(curr_diag_upper, end1_diag);
        }

        if d > max_penalty {
            if edit_block.is_none() {
                /* if no traceback is required, the next row of
                last_seq2_off can reuse previously allocated memory */
                *last_seq2_off.offset(d as isize) = *last_seq2_off.offset((d - max_penalty - 1) as isize);
            } else {
                /* traceback requires all rows of last_seq2_off to be saved,
                so a new row must be allocated */
                *last_seq2_off.offset(d as isize) =
                    s_get_mb_space(mem_pool, curr_diag_upper - curr_diag_lower + 1)
                        .wrapping_offset(-(curr_diag_lower as isize));
            }
        }
    } /* end loop over distances */

    if converged == 0 {
        return -1;
    }

    /* compute the traceback if necessary */
    if let Some(edit_block) = edit_block {
        let mut state: EGapAlignOpType;

        d = best_dist;
        seq2_index = *seq2_align_len;
        state = eGapAlignSub;

        while d > 0 {
            if state == eGapAlignSub {
                /* substitution */
                let mut new_seq2_index: i32 = 0;
                state = s_get_next_affine_tback_from_match(
                    last_seq2_off,
                    diag_lower,
                    diag_upper,
                    &mut d,
                    best_diag,
                    op_cost,
                    &mut new_seq2_index,
                );

                debug_assert!(seq2_index > new_seq2_index);
                gap_prelim_edit_block_add(edit_block, eGapAlignSub, seq2_index - new_seq2_index);
                seq2_index = new_seq2_index;
            } else if state == eGapAlignIns {
                /* gap in seq2 */
                gap_prelim_edit_block_add(edit_block, eGapAlignIns, 1);
                state = s_get_next_affine_tback_from_indel(
                    last_seq2_off,
                    diag_lower,
                    diag_upper,
                    &mut d,
                    best_diag,
                    gap_open,
                    gap_extend,
                    eGapAlignIns,
                );
                best_diag -= 1;
            } else {
                /* gap in seq1 */
                gap_prelim_edit_block_add(edit_block, eGapAlignDel, 1);
                state = s_get_next_affine_tback_from_indel(
                    last_seq2_off,
                    diag_lower,
                    diag_upper,
                    &mut d,
                    best_diag,
                    gap_open,
                    gap_extend,
                    eGapAlignDel,
                );
                best_diag += 1;
                seq2_index -= 1;
            }
        }

        /* write the last group of matches */
        gap_prelim_edit_block_add(
            edit_block,
            eGapAlignSub,
            (*(*last_seq2_off.add(0)).wrapping_offset(diag_origin as isize)).match_off,
        );
    }

    *max_score.offset(best_dist as isize)
}
