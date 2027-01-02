//! Port of `include/algo/blast/core/greedy_align.h` and `src/algo/blast/core/greedy_align.c` (NCBI BLAST+ 2.17.0).

use core::ops::{Index, IndexMut};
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

/// The rows of a greedy alignment, one for each distance, with an element for each diagonal: `rows[(distance, diagonal)]`.
/// Those that it starts with have room for all diagonals, others get what they need.
#[derive(Clone)]
pub struct GreedyRows<T> {
    cells: Vec<T>,
    /// Where diagonal 0 of each row would be in `cells`, which may be before them
    starts: Vec<isize>,
    /// Size of the rows that it starts with
    first_rows: usize,
    /// How many cells are in use
    used: usize,
}

impl<T: Copy + Default> GreedyRows<T> {
    pub fn new(num_rows: i32, num_first_rows: i32, num_diagonals: i32) -> Self {
        let first_rows = num_first_rows as usize * num_diagonals as usize;
        let starts = (0..num_rows).map(|row| if row < num_first_rows { row as isize * num_diagonals as isize } else { 0 });
        GreedyRows { cells: vec![T::default(); first_rows], starts: starts.collect(), first_rows, used: first_rows }
    }

    /// Gives up all rows but the first
    pub fn refresh(&mut self) {
        self.used = self.first_rows;
    }

    /// Memory of its own for a row that begins with this diagonal
    pub fn add(&mut self, distance: i32, first_diagonal: i32, num_diagonals: i32) {
        self.starts[distance as usize] = self.used as isize - first_diagonal as isize;
        /* an empty range of diagonals may even be negative */
        self.used += num_diagonals.max(0) as usize;
        if self.used > self.cells.len() {
            self.cells.resize(self.used.max(2 * self.cells.len()), T::default());
        }
    }

    /// Lets a row have the memory of another one that is no longer needed
    pub fn reuse(&mut self, distance: i32, other: i32) {
        self.starts[distance as usize] = self.starts[other as usize];
    }
}

/// Where diagonal 0 of a row would be: for loops over its diagonals, which would be slower with a check of each
#[derive(Clone, Copy)]
pub struct GreedyRow(isize);

impl<T> GreedyRows<T> {
    /// Checks that the row has these diagonals, if there are any
    #[inline(always)]
    pub fn row(&self, distance: i32, first_diagonal: i32, last_diagonal: i32) -> GreedyRow {
        if first_diagonal > last_diagonal {
            return GreedyRow(0);
        }
        let start = self.starts[distance as usize];
        assert!(
            start + first_diagonal as isize >= 0 && start + (last_diagonal as isize) < self.cells.len() as isize,
            "the row has these diagonals"
        );
        GreedyRow(start)
    }

    /// # Safety
    /// The diagonal is one of those that the row was asked for, and no row was added since.
    #[inline(always)]
    pub unsafe fn get(&self, row: GreedyRow, diagonal: i32) -> &T {
        debug_assert!(((row.0 + diagonal as isize) as usize) < self.cells.len());
        // SAFETY: as this function
        unsafe { self.cells.get_unchecked((row.0 + diagonal as isize) as usize) }
    }

    /// # Safety
    /// As for `get()`.
    #[inline(always)]
    pub unsafe fn get_mut(&mut self, row: GreedyRow, diagonal: i32) -> &mut T {
        debug_assert!(((row.0 + diagonal as isize) as usize) < self.cells.len());
        // SAFETY: as this function
        unsafe { self.cells.get_unchecked_mut((row.0 + diagonal as isize) as usize) }
    }
}

impl<T> Index<(i32, i32)> for GreedyRows<T> {
    type Output = T;
    #[inline(always)]
    fn index(&self, (distance, diagonal): (i32, i32)) -> &T {
        &self.cells[(self.starts[distance as usize] + diagonal as isize) as usize]
    }
}

impl<T> IndexMut<(i32, i32)> for GreedyRows<T> {
    #[inline(always)]
    fn index_mut(&mut self, (distance, diagonal): (i32, i32)) -> &mut T {
        &mut self.cells[(self.starts[distance as usize] + diagonal as isize) as usize]
    }
}

/// All auxiliary memory needed for the greedy extension algorithm.
#[derive(Clone)]
pub struct SGreedyAlignMem {
    /// max distance to search
    pub max_dist: i32,
    /// Xdrop value
    pub xdrop: i32,
    /// 2-D array of distances
    pub last_seq2_off: GreedyRows<i32>,
    /// array of maximum scores
    pub max_score: Vec<i32>,
    /// Like last_seq2_off but for
    /// affine searches
    pub last_seq2_off_affine: GreedyRows<SGreedyOffset>,
    /// bounds on ranges of diagonals
    pub diag_bounds: Vec<i32>,
}

/// Structure for locating high-scoring seeds for greedy alignment
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct SGreedySeed {
    /// query offset of start of run of matches
    pub start_q: i32,
    /// subject offset of start of run of matches
    pub start_s: i32,
    /// length of run of matches
    pub match_length: i32,
}

// ===== src/algo/blast/core/greedy_align.c =====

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
pub fn s_get_next_affine_tback_from_match(
    last_seq2_off: &GreedyRows<SGreedyOffset>,
    diag_lower: &[i32],
    diag_upper: &[i32],
    max_penalty: i32,
    d: &mut i32,
    diag: i32,
    op_cost: i32,
    seq2_index: &mut i32,
) -> EGapAlignOpType {
    let new_seq2_index: i32;

    /* the goal here is to choose the largest seq2 offset
    that leads to the current distance. There are three
    choices possible and each is checked in turn */
    if diag >= diag_lower[(*d - op_cost + max_penalty) as usize]
        && diag <= diag_upper[(*d - op_cost + max_penalty) as usize]
    {
        new_seq2_index = last_seq2_off[(*d - op_cost, diag)].match_off;
        if new_seq2_index
            >= MAX(
                last_seq2_off[(*d, diag)].insert_off,
                last_seq2_off[(*d, diag)].delete_off,
            )
        {
            *d -= op_cost;
            *seq2_index = new_seq2_index;
            return eGapAlignSub;
        }
    }
    if last_seq2_off[(*d, diag)].insert_off
        > last_seq2_off[(*d, diag)].delete_off
    {
        *seq2_index = last_seq2_off[(*d, diag)].insert_off;
        return eGapAlignIns;
    } else {
        *seq2_index = last_seq2_off[(*d, diag)].delete_off;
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
pub fn s_get_next_affine_tback_from_indel(
    last_seq2_off: &GreedyRows<SGreedyOffset>,
    diag_lower: &[i32],
    diag_upper: &[i32],
    max_penalty: i32,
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
    if new_diag >= diag_lower[(last_d + max_penalty) as usize] && new_diag <= diag_upper[(last_d + max_penalty) as usize] {
        if ior_d == eGapAlignIns {
            new_seq2_index = last_seq2_off[(last_d, new_diag)].insert_off;
        } else {
            new_seq2_index = last_seq2_off[(last_d, new_diag)].delete_off;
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
    if new_diag >= diag_lower[(last_d + max_penalty) as usize]
        && new_diag <= diag_upper[(last_d + max_penalty) as usize]
        && new_seq2_index < last_seq2_off[(last_d, new_diag)].match_off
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
pub fn s_get_next_non_affine_tback(
    last_seq2_off: &GreedyRows<i32>,
    d: i32,
    diag: i32,
    seq2_index: &mut i32,
) -> i32 {
    /* choose the traceback operation that results in the
    largest seq2 offset at this point, then compute the
    new diagonal that is implied by the operation */
    if last_seq2_off[(d - 1, diag - 1)]
        > MAX(
            last_seq2_off[(d - 1, diag)],
            last_seq2_off[(d - 1, diag + 1)],
        )
    {
        *seq2_index = last_seq2_off[(d - 1, diag - 1)];
        return diag - 1; /* gap in seq2 */
    }
    if last_seq2_off[(d - 1, diag)]
        > last_seq2_off[(d - 1, diag + 1)]
    {
        *seq2_index = last_seq2_off[(d - 1, diag)];
        return diag; /* match */
    }
    *seq2_index = last_seq2_off[(d - 1, diag + 1)];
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

/// Eight letters of a sequence from letter `pos` on, the first one in the lowest byte.
///
/// # Safety
/// The sequence has them.
#[inline(always)]
unsafe fn read_eight(seq: &[u8], pos: i32) -> u64 {
    // SAFETY: as this function
    u64::from_le(unsafe { seq.as_ptr().add(pos as usize).cast::<u64>().read_unaligned() })
}

/// As `read_eight()` for a packed sequence. Reads no byte without one of them.
///
/// # Safety
/// The sequence has them.
#[inline(always)]
unsafe fn unpack_eight(seq: &[u8], pos: i32) -> u64 {
    // SAFETY: as this function
    let packed = |byte: i32| unsafe { *seq.get_unchecked((pos / 4 + byte) as usize) as u32 };
    let shift = pos % 4 * 2;
    let third = if shift != 0 { packed(2) } else { 0 };
    let bytes = (packed(0) << 16 | packed(1) << 8 | third) >> (8 - shift);
    UNPACKED[(bytes >> 8 & 0xFF) as usize] as u64 | (UNPACKED[(bytes & 0xFF) as usize] as u64) << 32
}

/// Are there as many letters, the second sequence being packed from letter `rem` on if that is not 4?
fn has_lengths(seq1: &[u8], len1: i32, seq2: &[u8], len2: i32, rem: u8) -> bool {
    let letters2 = if rem == 4 { seq2.len() } else { (4 * seq2.len()).saturating_sub(rem as usize) };
    len1.max(0) as usize <= seq1.len() && len2.max(0) as usize <= letters2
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
///
/// # Safety
/// The sequences have their lengths, see `has_lengths()`, and the starting offsets are not negative.
/// There are so many calls for a few letters each that it is the caller who checks it, once.
#[inline(always)]
pub unsafe fn s_find_first_mismatch(
    seq1: &[u8],
    seq2: &[u8],
    len1: i32,
    len2: i32,
    mut seq1_index: i32,
    mut seq2_index: i32,
    fence_hit: Option<&mut Boolean>,
    reverse: Boolean,
    rem: u8,
) -> i32 {
    let tmp: i32 = seq1_index;
    debug_assert!(seq1_index >= 0 && seq2_index >= 0 && has_lengths(seq1, len1, seq2, len2, rem));

    /* Sentry detection here should be relatively inexpensive: The
    sentry value cannot appear in the query, so detection only
    needs to be done at exit from the subject-query matching loop.
    For uncompressed sequences, ambiguities in the query (i.e. seq1)
    always count as mismatches */
    // SAFETY: as this function. Nothing is read from a length on
    unsafe {
        if reverse != 0 {
            if rem == 4 {
                /* eight letters at a time; the first byte that isn't 0 in their difference is the mismatch,
                which the letters needn't be compared for again */
                'mismatch: {
                    while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                        let word1 = read_eight(seq1, len1 - 8 - seq1_index);
                        let word2 = read_eight(seq2, len2 - 8 - seq2_index);
                        let difference = word1 ^ word2 | word1 & AMBIGUITIES;
                        if difference != 0 {
                            seq1_index += difference.leading_zeros() as i32 / 8;
                            seq2_index += difference.leading_zeros() as i32 / 8;
                            break 'mismatch;
                        }
                        seq1_index += 8;
                        seq2_index += 8;
                    }
                    while seq1_index < len1
                        && seq2_index < len2
                        && *seq1.get_unchecked((len1 - 1 - seq1_index) as usize) < 4
                        && *seq1.get_unchecked((len1 - 1 - seq1_index) as usize)
                            == *seq2.get_unchecked((len2 - 1 - seq2_index) as usize)
                    {
                        seq1_index += 1;
                        seq2_index += 1;
                    }
                }

                if seq2_index < len2 && *seq2.get_unchecked((len2 - 1 - seq2_index) as usize) as i32 == FENCE_SENTRY {
                    *fence_hit.expect("the sequence is a part of one, so there is somebody to tell") = TRUE;
                }
            } else {
                'mismatch: {
                    while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                        let word1 = read_eight(seq1, len1 - 8 - seq1_index);
                        let difference = word1 ^ unpack_eight(seq2, len2 - 8 - seq2_index);
                        if difference != 0 {
                            seq1_index += difference.leading_zeros() as i32 / 8;
                            seq2_index += difference.leading_zeros() as i32 / 8;
                            break 'mismatch;
                        }
                        seq1_index += 8;
                        seq2_index += 8;
                    }
                    while seq1_index < len1
                        && seq2_index < len2
                        && *seq1.get_unchecked((len1 - 1 - seq1_index) as usize) as i32
                            == NCBI2NA_UNPACK_BASE(
                                *seq2.get_unchecked(((len2 - 1 - seq2_index) / 4) as usize) as i32,
                                3 - (len2 - 1 - seq2_index) % 4,
                            )
                    {
                        seq1_index += 1;
                        seq2_index += 1;
                    }
                }
            }
        } else {
            if rem == 4 {
                'mismatch: {
                    while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                        let word1 = read_eight(seq1, seq1_index);
                        let word2 = read_eight(seq2, seq2_index);
                        let difference = word1 ^ word2 | word1 & AMBIGUITIES;
                        if difference != 0 {
                            seq1_index += difference.trailing_zeros() as i32 / 8;
                            seq2_index += difference.trailing_zeros() as i32 / 8;
                            break 'mismatch;
                        }
                        seq1_index += 8;
                        seq2_index += 8;
                    }
                    while seq1_index < len1
                        && seq2_index < len2
                        && *seq1.get_unchecked(seq1_index as usize) < 4
                        && *seq1.get_unchecked(seq1_index as usize) == *seq2.get_unchecked(seq2_index as usize)
                    {
                        seq1_index += 1;
                        seq2_index += 1;
                    }
                }

                if seq2_index < len2 && *seq2.get_unchecked(seq2_index as usize) as i32 == FENCE_SENTRY {
                    *fence_hit.expect("the sequence is a part of one, so there is somebody to tell") = TRUE;
                }
            } else {
                'mismatch: {
                    while seq1_index + 8 <= len1 && seq2_index + 8 <= len2 {
                        let word1 = read_eight(seq1, seq1_index);
                        let difference = word1 ^ unpack_eight(seq2, seq2_index + rem as i32);
                        if difference != 0 {
                            seq1_index += difference.trailing_zeros() as i32 / 8;
                            seq2_index += difference.trailing_zeros() as i32 / 8;
                            break 'mismatch;
                        }
                        seq1_index += 8;
                        seq2_index += 8;
                    }
                    while seq1_index < len1
                        && seq2_index < len2
                        && *seq1.get_unchecked(seq1_index as usize) as i32
                            == NCBI2NA_UNPACK_BASE(
                                *seq2.get_unchecked(((seq2_index + rem as i32) / 4) as usize) as i32,
                                3 - (seq2_index + rem as i32) % 4,
                            )
                    {
                        seq1_index += 1;
                        seq2_index += 1;
                    }
                }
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
pub fn blast_greedy_align(
    seq1: &[u8],
    len1: i32,
    seq2: &[u8],
    len2: i32,
    reverse: Boolean,
    xdrop_threshold: i32,
    match_cost: i32,
    mismatch_cost: i32,
    seq1_align_len: &mut i32,
    seq2_align_len: &mut i32,
    aux_data: &mut SGreedyAlignMem,
    edit_block: Option<&mut GapPrelimEditBlock>,
    rem: u8,
    fence_hit: Option<&mut Boolean>,
    seed: &mut SGreedySeed,
) -> i32 {
    /// One copy for each kind of sequences and direction: the innermost loop is too small to ask for them each time
    #[inline(never)]
    fn align<const REVERSE: bool, const PACKED: bool>(
        seq1: &[u8],
        len1: i32,
        seq2: &[u8],
        len2: i32,
        _: Boolean,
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
        let reverse: Boolean = REVERSE as Boolean;
        let rem: u8 = if PACKED { rem & 3 } else { 4 };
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
        let last_seq2_off: &mut GreedyRows<i32>;
        let max_score: &mut [i32];
        let xdrop_offset: i32;
        let mut longest_match_run: i32;
        let mut end1_reached: Boolean;
        let mut end2_reached: Boolean;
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
            last_seq2_off = &mut aux_data.last_seq2_off;

            /* Instead of tracking the best alignment score and using
            xdrop_theshold directly, track the best score for each
            unique distance and use the best score for some previously
            computed distance to implement the X-dropoff test.

            xdrop_offset gives the distance backwards in the score
            array to look */
            xdrop_offset = (xdrop_threshold + match_cost / 2) / (match_cost + mismatch_cost) + 1;

            /* find the offset of the first mismatch between seq1 and seq2 */
            assert!(has_lengths(seq1, len1, seq2, len2, rem), "the sequences have these lengths");
            // SAFETY: that was checked
            index = unsafe { s_find_first_mismatch(seq1, seq2, len1, len2, 0, 0, fence_hit.as_deref_mut(), reverse, rem) };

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
            if edit_block.is_some() {
                last_seq2_off.refresh();
            }

            /* set up the array of per-distance maximum scores. There
            are max_diags + xdrop_offset distances to track, the first
            xdrop_offset of which are 0 */
            max_score = &mut aux_data.max_score;
            index = 0;
            while index < xdrop_offset {
                max_score[index as usize] = 0;
                index += 1;
            }

            /* fill in the initial offsets of the distance matrix */
            last_seq2_off[(0, diag_origin)] = seq1_index;
            max_score[xdrop_offset as usize] = seq1_index * match_cost;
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
                last_seq2_off[(d - 1, diag_lower - 1)] = kInvalidOffset;
                last_seq2_off[(d - 1, diag_lower)] = kInvalidOffset;
                last_seq2_off[(d - 1, diag_upper)] = kInvalidOffset;
                last_seq2_off[(d - 1, diag_upper + 1)] = kInvalidOffset;

                /* compute the score for distance d that corresponds to
                the X-dropoff criterion */
                xdrop_score = max_score[d as usize] + (match_cost + mismatch_cost) * d
                    - xdrop_threshold;
                xdrop_score = (xdrop_score as f64 / (match_cost / 2) as f64).ceil() as i32;

                let previous = last_seq2_off.row(d - 1, tmp_diag_lower - 1, tmp_diag_upper + 1);
                let current = last_seq2_off.row(d, tmp_diag_lower, tmp_diag_upper);

                /* the offsets of the diagonals k-1 and k, which the one before had read already */
                let mut offset_below: i32 = last_seq2_off[(d - 1, tmp_diag_lower - 1)];
                let mut offset_here: i32 = last_seq2_off[(d - 1, tmp_diag_lower)];

                /* for each diagonal of interest */
                // SAFETY: the rows have these diagonals, the sequences the lengths, and the offsets are checked
                unsafe {
                    k = tmp_diag_lower;
                    while k <= tmp_diag_upper {
                        /* find the largest offset into seq2 that increases
                        the distance from d-1 to d (i.e. keeps the alignment
                        from getting worse for as long as possible), then
                        choose the offset into seq1 that will keep the
                        resulting diagonal fixed at k

                        Note that this requires kInvalidOffset+1 to be smaller
                        than any valid offset into seq2, i.e. to be negative */
                        let offset_above: i32 = *last_seq2_off.get(previous, k + 1);
                        seq2_index = MAX(offset_above, offset_here) + 1;
                        seq2_index = MAX(seq2_index, offset_below);
                        offset_below = offset_here;
                        offset_here = offset_above;
                        seq1_index = seq2_index + k - diag_origin;

                        if seq2_index < 0 || seq1_index + seq2_index < xdrop_score {
                            /* if no valid diagonal can reach distance d, or the
                            X-dropoff test fails, narrow the range of diagonals
                            to test and skip to the next diagonal */
                            if k == diag_lower {
                                diag_lower += 1;
                            } else {
                                *last_seq2_off.get_mut(current, k) = kInvalidOffset;
                            }
                            k += 1;
                            continue;
                        }
                        diag_upper = k;

                        /* slide down diagonal k until a mismatch
                        occurs. As long as only matches are encountered,
                        the current distance d will not change */
                        assert!((seq1_index | seq2_index) >= 0);
                        index = s_find_first_mismatch(
                            seq1, seq2, len1, len2, seq1_index, seq2_index, fence_hit.as_deref_mut(), reverse, rem,
                        );
                        /* only sequences that aren't packed have the sentry */
                        if !PACKED && fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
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
                        *last_seq2_off.get_mut(current, k) = seq2_index;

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
                }

                /* compute the maximum score possible for distance d */
                curr_score = curr_extent * (match_cost / 2) - d * (match_cost + mismatch_cost);

                /* if this is the best score seen so far, update the
                statistics of the best alignment */
                if curr_score >= max_score[(d - 1 + xdrop_offset) as usize] {
                    max_score[(d + xdrop_offset) as usize] = curr_score;
                    best_dist = d;
                    best_diag = curr_diag;
                    *seq2_align_len = curr_seq2_index;
                    *seq1_align_len = curr_seq2_index + best_diag - diag_origin;
                } else {
                    max_score[(d + xdrop_offset) as usize] = max_score[(d - 1 + xdrop_offset) as usize];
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
                    last_seq2_off.reuse(d + 1, d - 1);
                } else {
                    /* traceback requires all rows of last_seq2_off to be saved,
                    so a new row must be allocated */
                    last_seq2_off.add(d + 1, diag_lower - 2, diag_upper - diag_lower + 7);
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
                last_seq2_off[(0, diag_origin)],
            );
        }

        best_dist
    }

    match (reverse != 0, rem != 4) {
        (false, false) => align::<false, false>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_cost, mismatch_cost, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (false, true) => align::<false, true>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_cost, mismatch_cost, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (true, false) => align::<true, false>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_cost, mismatch_cost, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (true, true) => align::<true, true>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_cost, mismatch_cost, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
    }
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
pub fn blast_affine_greedy_align(
    seq1: &[u8],
    len1: i32,
    seq2: &[u8],
    len2: i32,
    reverse: Boolean,
    xdrop_threshold: i32,
    match_score: i32,
    mismatch_score: i32,
    in_gap_open: i32,
    in_gap_extend: i32,
    seq1_align_len: &mut i32,
    seq2_align_len: &mut i32,
    aux_data: &mut SGreedyAlignMem,
    edit_block: Option<&mut GapPrelimEditBlock>,
    rem: u8,
    fence_hit: Option<&mut Boolean>,
    seed: &mut SGreedySeed,
) -> i32 {
    /// One copy for each kind of sequences and direction: the innermost loop is too small to ask for them each time
    fn align<const REVERSE: bool, const PACKED: bool>(
        seq1: &[u8],
        len1: i32,
        seq2: &[u8],
        len2: i32,
        _: Boolean,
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
        let reverse: Boolean = REVERSE as Boolean;
        let rem: u8 = if PACKED { rem & 3 } else { 4 };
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
        let last_seq2_off: &mut GreedyRows<SGreedyOffset>;
        let max_score: &mut [i32];
        let xdrop_offset: i32;
        let mut end1_diag: i32;
        let mut end2_diag: i32;

        let mut op_cost: i32;
        let mut gap_open: i32;
        let mut gap_extend: i32;
        let gap_open_extend: i32;
        let max_penalty: i32;
        let score_common_factor: i32;
        let match_score_half: i32;

        /* both begin with max_penalty elements for negative distances */
        let diag_lower: &mut [i32];
        let diag_upper: &mut [i32];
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
        last_seq2_off = &mut aux_data.last_seq2_off_affine;

        /* Instead of tracking the best alignment score and using
        xdrop_theshold directly, track the best score for each
        unique distance and use the best score for some previously
        computed distance to implement the X-dropoff test.

        xdrop_offset gives the distance backwards in the score
        array to look */
        xdrop_offset = (xdrop_threshold + match_score_half) / score_common_factor + 1;

        /* find the offset of the first mismatch between seq1 and seq2 */
        assert!(has_lengths(seq1, len1, seq2, len2, rem), "the sequences have these lengths");
        // SAFETY: that was checked
        index = unsafe { s_find_first_mismatch(seq1, seq2, len1, len2, 0, 0, fence_hit.as_deref_mut(), reverse, rem) };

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
        if edit_block.is_some() {
            last_seq2_off.refresh();
        }

        /* set up the array of per-distance maximum scores. There
        are scaled_max_dist + xdrop_offset distances to track,
        the first xdrop_offset of which are 0 */
        max_score = &mut aux_data.max_score;
        index = 0;
        while index < xdrop_offset {
            max_score[index as usize] = 0;
            index += 1;
        }

        /* For affine greedy alignment, contributions to distance d
        can come from distances further back than d-1 (which is
        sufficient for non-affine alignment). Where non-affine
        alignment only needs to track the current bounds on diagonals
        to test, the present code must also track the upper and
        lower bounds on diagonals for max_penalty previous distances.
        These share the same preallocated array */
        (diag_lower, diag_upper) = aux_data.diag_bounds.split_at_mut((scaled_max_dist + 1 + max_penalty) as usize);

        /* the first max_penalty elements correspond to negative
        distances; initialize with an empty range of diagonals */
        index = 0;
        while index < max_penalty {
            diag_lower[index as usize] = k_invalid_diag;
            diag_upper[index as usize] = -k_invalid_diag;
            index += 1;
        }

        /* fill in the statistics for distance zero, i.e. the initial
        run of exact matches */
        last_seq2_off[(0, diag_origin)].match_off = seq1_index;
        last_seq2_off[(0, diag_origin)].insert_off = kInvalidOffset;
        last_seq2_off[(0, diag_origin)].delete_off = kInvalidOffset;
        max_score[xdrop_offset as usize] = seq1_index * match_score;
        diag_lower[max_penalty as usize] = diag_origin;
        diag_upper[max_penalty as usize] = diag_origin;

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
                max_score[d as usize] + score_common_factor * d - xdrop_threshold;
            xdrop_score = (xdrop_score as f64 / match_score_half as f64).ceil() as i32;
            if xdrop_score < 0 {
                xdrop_score = 0;
            }

            /* the rows that the cells of this one come from, and their valid diagonals */
            let row = last_seq2_off.row(d, tmp_diag_lower, tmp_diag_upper);
            let (open_lower, open_upper) = (diag_lower[(d - gap_open_extend + max_penalty) as usize], diag_upper[(d - gap_open_extend + max_penalty) as usize]);
            let open_row = last_seq2_off.row(d - gap_open_extend, open_lower, open_upper);
            let (extend_lower, extend_upper) = (diag_lower[(d - gap_extend + max_penalty) as usize], diag_upper[(d - gap_extend + max_penalty) as usize]);
            let extend_row = last_seq2_off.row(d - gap_extend, extend_lower, extend_upper);
            let (op_lower, op_upper) = (diag_lower[(d - op_cost + max_penalty) as usize], diag_upper[(d - op_cost + max_penalty) as usize]);
            let op_row = last_seq2_off.row(d - op_cost, op_lower, op_upper);

            /* for each valid diagonal */
            // SAFETY: the rows have these diagonals, the sequences the lengths, and the offsets are checked
            unsafe {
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
                    if k + 1 <= open_upper
                        && k + 1 >= open_lower
                    {
                        seq2_index = last_seq2_off.get(open_row, k + 1).match_off;
                    }

                    /* Replace with the offset derived from extending a gap
                    in seq1, if that is larger */
                    if k + 1 <= extend_upper
                        && k + 1 >= extend_lower
                        && seq2_index
                            < last_seq2_off.get(extend_row, k + 1).delete_off
                    {
                        seq2_index =
                            last_seq2_off.get(extend_row, k + 1).delete_off;
                    }

                    /* save the index; if it was valid, a deletion
                    (= gap in seq1) means seq2 offset slips by one */
                    if seq2_index == kInvalidOffset {
                        last_seq2_off.get_mut(row, k).delete_off = kInvalidOffset;
                    } else {
                        last_seq2_off.get_mut(row, k).delete_off = seq2_index + 1;
                    }

                    /* repeat the process assuming a gap is opened or
                    extended in seq2. Gaps in seq2 do not change seq2_index */
                    seq2_index = kInvalidOffset;
                    if k - 1 <= open_upper
                        && k - 1 >= open_lower
                    {
                        seq2_index = last_seq2_off.get(open_row, k - 1).match_off;
                    }
                    if k - 1 <= extend_upper
                        && k - 1 >= extend_lower
                        && seq2_index
                            < last_seq2_off.get(extend_row, k - 1).insert_off
                    {
                        seq2_index =
                            last_seq2_off.get(extend_row, k - 1).insert_off;
                    }
                    last_seq2_off.get_mut(row, k).insert_off = seq2_index;

                    /* Compare the greater of the two previous answers with
                    the offset associated with a match on diagonal k. */
                    seq2_index = MAX(
                        last_seq2_off.get(row, k).insert_off,
                        last_seq2_off.get(row, k).delete_off,
                    );
                    if k <= op_upper
                        && k >= op_lower
                    {
                        seq2_index = MAX(
                            seq2_index,
                            last_seq2_off.get(op_row, k).match_off + 1,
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
                            last_seq2_off.get_mut(row, k).match_off = kInvalidOffset;
                        }
                        k += 1;
                        continue;
                    }
                    curr_diag_upper = k;

                    /* slide down diagonal k until a mismatch
                    occurs. As long as only matches are encountered,
                    the current distance d will not change */
                    assert!((seq1_index | seq2_index) >= 0);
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
                    last_seq2_off.get_mut(row, k).match_off = seq2_index;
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
            }

            /* compute the maximum score possible for distance d */
            curr_score = curr_extent * match_score_half - d * score_common_factor;

            /* if this is the best score seen so far, update the
            statistics of the best alignment */
            if curr_score > max_score[(d - 1 + xdrop_offset) as usize] {
                max_score[(d + xdrop_offset) as usize] = curr_score;
                best_dist = d;
                best_diag = curr_diag;
                *seq2_align_len = curr_seq2_index;
                *seq1_align_len = curr_seq2_index + best_diag - diag_origin;
            } else {
                max_score[(d + xdrop_offset) as usize] = max_score[(d - 1 + xdrop_offset) as usize];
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
                diag_lower[(d + max_penalty) as usize] = curr_diag_lower;
                diag_upper[(d + max_penalty) as usize] = curr_diag_upper;
            } else {
                diag_lower[(d + max_penalty) as usize] = k_invalid_diag;
                diag_upper[(d + max_penalty) as usize] = -k_invalid_diag;
            }

            if diag_lower[(d) as usize] <= diag_upper[(d) as usize] {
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
                diag_lower[(d - gap_open_extend + max_penalty) as usize],
                diag_lower[(d - gap_extend + max_penalty) as usize],
            ) - 1;
            curr_diag_lower = MIN(curr_diag_lower, diag_lower[(d - op_cost + max_penalty) as usize]);

            if end2_diag > 0 {
                curr_diag_lower = MAX(curr_diag_lower, end2_diag);
            }

            curr_diag_upper = MAX(
                diag_upper[(d - gap_open_extend + max_penalty) as usize],
                diag_upper[(d - gap_extend + max_penalty) as usize],
            ) + 1;
            curr_diag_upper = MAX(curr_diag_upper, diag_upper[(d - op_cost + max_penalty) as usize]);

            if end1_diag > 0 {
                curr_diag_upper = MIN(curr_diag_upper, end1_diag);
            }

            if d > max_penalty {
                if edit_block.is_none() {
                    /* if no traceback is required, the next row of
                    last_seq2_off can reuse previously allocated memory */
                    last_seq2_off.reuse(d, d - max_penalty - 1);
                } else {
                    /* traceback requires all rows of last_seq2_off to be saved,
                    so a new row must be allocated */
                    last_seq2_off.add(d, curr_diag_lower, curr_diag_upper - curr_diag_lower + 1);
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
                        max_penalty,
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
                        max_penalty,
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
                        max_penalty,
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
                last_seq2_off[(0, diag_origin)].match_off,
            );
        }

        max_score[(best_dist + xdrop_offset) as usize]
    }

    match (reverse != 0, rem != 4) {
        (false, false) => align::<false, false>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_score, mismatch_score, in_gap_open, in_gap_extend, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (false, true) => align::<false, true>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_score, mismatch_score, in_gap_open, in_gap_extend, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (true, false) => align::<true, false>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_score, mismatch_score, in_gap_open, in_gap_extend, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
        (true, true) => align::<true, true>(seq1, len1, seq2, len2, reverse, xdrop_threshold, match_score, mismatch_score, in_gap_open, in_gap_extend, seq1_align_len, seq2_align_len, aux_data, edit_block, rem, fence_hit, seed),
    }
}
