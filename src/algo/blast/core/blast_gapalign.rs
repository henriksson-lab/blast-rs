//! Port of `include/algo/blast/core/blast_gapalign.h` and `src/algo/blast/core/blast_gapalign.c` (NCBI BLAST+ 2.17.0).

use ncbi_toolkit::c_compat::qsort_slice;
use std::sync::Arc;
use crate::algo::blast::core::blast_encoding::kNuclSentinel;
use crate::algo::blast::core::c_array::{SeqBytes, Shared};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, CODON_LENGTH, COMPRESSION_RATIO, NUM_FRAMES};
use crate::algo::blast::core::blast_diagnostics::BlastGappedStats;
use crate::algo::blast::core::blast_extend::{BlastInitHSP, BlastInitHitList, blast_init_hit_list_is_sorted_by_score, blast_init_hit_list_sort_by_score};
use crate::algo::blast::core::blast_gapalign_priv::{BlastInitHSPNode, ChainingStruct, HSP_MAX_WINDOW};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, SubjectPart, blast_hsp_init, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_list_sort_by_score, blast_hsp_num_max};
use crate::algo::blast::core::blast_itree::{BlastIntervalTree, blast_interval_tree_add_hsp, blast_interval_tree_contains_hsp, blast_interval_tree_init, blast_interval_tree_reset, eQueryAndSubject};
use crate::algo::blast::core::blast_options::{BlastHitSavingOptions, eDynProgScoreOnly, eGreedyScoreOnly, eJumperWithTraceback};
use crate::algo::blast::core::blast_parameters::{BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_rps_blast, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePhiBlastn, eBlastTypeRpsBlast, eBlastTypeTblastn};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo, b_search_context_info, blast_get_query_index_from_context, blast_get_query_index_from_query_offset};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, PositionScores, ScoreRow, pssm_data, score_matrix};
use crate::algo::blast::core::blast_util::{FENCE_SENTRY, NCBI2NA_UNPACK_BASE, blast_frame_to_context};
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript, GapPrelimEditBlock, GapStateArrayStruct, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_edit_script_new, gap_prelim_edit_block_add, gap_prelim_edit_block_reset};
use crate::algo::blast::core::greedy_align::{GREEDY_MAX_COST, GREEDY_MAX_COST_FRACTION, GreedyRows, SGreedyAlignMem, SGreedySeed, blast_affine_greedy_align};
use crate::algo::blast::core::jumper::{JumperGapAlign, jumper_gap_align_new};
use crate::algo::blast::core::ncbi_math::blast_gdb3;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MIN, MAX, MIN, TRUE};

// ===== include/algo/blast/core/blast_gapalign.h =====

/// Split subject sequences if longer than this
pub const MAX_DBSEQ_LEN: i32 = 5000000;

/// Auxiliary structure for dynamic programming gapped extension
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct BlastGapDP {
    /// score of best path that ends in a match
    /// at this position
    pub best: i32,
    /// score of best path that ends in a gap
    /// at this position
    pub best_gap: i32,
}

/// Structure supporting the gapped alignment
#[derive(Clone)]
pub struct BlastGapAlignStruct {
    /// Is this PSI-BLAST?
    pub position_based: Boolean,
    /// Structure to keep extension
    /// state information
    pub state_struct: Vec<GapStateArrayStruct>,
    /// The rows of the traceback: the number of the array of state_struct, where in it the row begins, and the offset into the
    /// subject of its start:
    /// kept from one alignment to the next, as the original allocates them for each
    pub edit_script_rows: Vec<(usize, usize, i32)>,
    /// The traceback (gap) information
    pub edit_script: Option<Box<GapEditScript>>,
    /// traceback from right extensions
    pub fwd_prelim_tback: GapPrelimEditBlock,
    /// traceback from left extensions
    pub rev_prelim_tback: GapPrelimEditBlock,
    /// Preallocated memory for the greedy
    /// gapped extension
    pub greedy_align_mem: Option<Box<SGreedyAlignMem>>,
    /// scratch structures for dynamic programming
    pub dp_mem: Vec<BlastGapDP>,
    /// The scoring information block: who changes it has one of its own after `Arc::make_mut()`
    pub sbp: Option<Arc<BlastScoreBlk>>,
    /// X-dropoff parameter to use
    pub gap_x_dropoff: i32,
    /// Max number of mismatches for jumper
    pub max_mismatches: i32,
    /// Window sie for mismatches for jumper
    pub mismatch_window: i32,
    /// query start offset of current alignment
    pub query_start: i32,
    /// query end offseet of current alignment
    pub query_stop: i32,
    /// subject start offset current alignment
    pub subject_start: i32,
    /// subject end offset of current alignment
    pub subject_stop: i32,
    /// for greedy alignments, the query
    /// offset of the gapped start point
    pub greedy_query_seed_start: i32,
    /// for greedy alignments, the subject
    /// offset of the gapped start point
    pub greedy_subject_seed_start: i32,
    /// Return value: alignment score
    pub score: i32,
    /// data for jumper alignment
    pub jumper: Option<Box<JumperGapAlign>>,
    /// data for chaining
    pub chaining: Option<Box<ChainingStruct>>,
}

impl BlastGapAlignStruct {
    /// The scoring information, which all have but those for the alignment of a gap between two hits of a read
    #[inline]
    pub fn sbp(&self) -> &BlastScoreBlk {
        self.sbp.as_deref().expect("there is scoring information")
    }

    /// As `sbp()`, to change it: if others have it too, this structure gets a copy
    #[inline]
    pub fn sbp_mut(&mut self) -> &mut BlastScoreBlk {
        Arc::make_mut(self.sbp.as_mut().expect("there is scoring information"))
    }

    pub fn shared_sbp(&self) -> Arc<BlastScoreBlk> {
        self.sbp.clone().expect("there is scoring information")
    }
}

impl Default for BlastGapAlignStruct {
    fn default() -> Self {
        BlastGapAlignStruct {
            position_based: FALSE,
            state_struct: Vec::new(),
            edit_script_rows: Vec::new(),
            edit_script: None,
            fwd_prelim_tback: GapPrelimEditBlock::default(),
            rev_prelim_tback: GapPrelimEditBlock::default(),
            greedy_align_mem: None,
            dp_mem: Vec::new(),
            sbp: None,
            gap_x_dropoff: 0,
            max_mismatches: 0,
            mismatch_window: 0,
            query_start: 0,
            query_stop: 0,
            subject_start: 0,
            subject_stop: 0,
            greedy_query_seed_start: 0,
            greedy_subject_seed_start: 0,
            score: 0,
            jumper: None,
            chaining: None,
        }
    }
}

// ===== src/algo/blast/core/blast_gapalign.c =====

/// Lower bound for scores. Divide by two to prevent underflows.
pub const MININT: i32 = INT4_MIN/2;

/// Minimal size of a chunk for state array allocation.
pub const CHUNKSIZE: i32 = 2097152;

/// Retrieve the state structure corresponding to a given length
/// @param head Pointer to the first element of the state structures
///        array [in]
/// @param length The length for which the state structure has to be
///        found [in]
/// @return The number of the found or created state structure
pub fn s_gap_get_state(head: &mut Vec<GapStateArrayStruct>, mut length: i32) -> usize {
    let chunksize: i32 = MAX(CHUNKSIZE, length + length / 3);

    length += length / 3; /* Add on about 30% so the end will get reused. */
    let found = head.iter().position(|var| length < var.state_array.len() as i32 - var.used || var.used == 0);
    let index = found.unwrap_or(head.len());
    if found.is_none() {
        head.push(GapStateArrayStruct { used: 0, state_array: vec![0; chunksize as usize] });
    } else if length >= head[index].state_array.len() as i32 - head[index].used {
        /* If it's empty and too small, replace. */
        head[index].state_array = vec![0; chunksize as usize];
    }

    index
}

/// Remove a state from a state structure
pub fn s_gap_purge_state(state_struct: &mut [GapStateArrayStruct]) {
    for state in state_struct {
        /*
        memset(state_struct->state_array, 0, state_struct->used);
        */
        state.used = 0;
    }
}

/// Allocate memory for the greedy gapped alignment algorithm
/// @param score_params Parameters related to scoring [in]
/// @param ext_params Options and parameters related to the extension [in]
/// @param max_d The maximum distance to search [in]
/// @param Xdrop The Xdrop value [in]
/// @return The allocated SGreedyAlignMem structure
pub fn s_blast_greedy_align_mem_alloc(
    score_params: &BlastScoringParameters,
    ext_params: Option<&BlastExtensionParameters>,
    mut max_d: i32,
    mut xdrop: i32,
) -> Option<Box<SGreedyAlignMem>> {
    let max_d_1: i32;
    let d_diff: i32;
    let max_cost: i32;
    let gd: i32;
    let reward: i32;
    let penalty: i32;
    let mut gap_open: i32;
    let mut gap_extend: i32;
    let mut mis_cost: i32;
    let mut ge_cost: i32;

    if xdrop == 0 {
        let ext_params = ext_params?;
        xdrop = MAX(ext_params.gap_x_dropoff, ext_params.gap_x_dropoff_final);
        if score_params.reward as i32 % 2 == 1 {
            xdrop *= 2;
        }
    }

    if score_params.reward as i32 % 2 == 1 {
        reward = 2 * score_params.reward as i32;
        penalty = -2 * score_params.penalty as i32;
        gap_open = 2 * score_params.gap_open;
        gap_extend = 2 * score_params.gap_extend;
    } else {
        reward = score_params.reward as i32;
        penalty = -(score_params.penalty as i32);
        gap_open = score_params.gap_open;
        gap_extend = score_params.gap_extend;
    }

    if gap_open == 0 && gap_extend == 0 {
        gap_extend = reward / 2 + penalty;
    }

    let mut gamp = Box::new(SGreedyAlignMem {
        max_dist: max_d,
        xdrop,
        last_seq2_off: GreedyRows::new(0, 0, 0),
        max_score: Vec::new(),
        last_seq2_off_affine: GreedyRows::new(0, 0, 0),
        diag_bounds: Vec::new(),
    });

    if score_params.gap_open == 0 && score_params.gap_extend == 0 {
        d_diff = (xdrop + reward / 2) / (penalty + reward) + 1;

        gamp.last_seq2_off = GreedyRows::new(max_d + 2, 2, max_d + max_d + 6);
    } else {
        mis_cost = reward + penalty;
        ge_cost = gap_extend + reward / 2;
        max_d_1 = max_d;
        max_d *= ge_cost;
        max_cost = MAX(mis_cost, gap_open + ge_cost);
        gd = blast_gdb3(&mut mis_cost, &mut gap_open, &mut ge_cost);
        d_diff = (xdrop + reward / 2) / gd + 1;
        gamp.diag_bounds = vec![0; (2 * (max_d + 1 + max_cost)) as usize];
        gamp.last_seq2_off_affine = GreedyRows::new(MAX(max_d, max_cost) + 2, max_cost + 1, 2 * max_d_1 + 6);
    }
    gamp.max_score = vec![0; (max_d + 1 + d_diff) as usize];

    Some(gamp)
}

/// Documented in blast_gapalign.h
pub extern "C-unwind" fn blast_gap_align_struct_new(
    score_params: Option<&BlastScoringParameters>,
    ext_params: Option<&BlastExtensionParameters>,
    mut max_subject_length: u32,
    sbp: &Arc<BlastScoreBlk>,
    gap_align_ptr: &mut Option<Box<BlastGapAlignStruct>>,
) -> i16 {
    let status: i16 = 0;

    let (Some(score_params), Some(ext_params)) = (score_params, ext_params) else {
        return -1;
    };

    let gap_align = gap_align_ptr.insert(Box::<BlastGapAlignStruct>::default());

    gap_align.sbp = Some(sbp.clone());

    gap_align.gap_x_dropoff = ext_params.gap_x_dropoff;
    gap_align.max_mismatches = (*ext_params.options).max_mismatches;
    gap_align.mismatch_window = (*ext_params.options).mismatch_window;

    /* allocate memory either for dynamic programming or jumper */
    if (*ext_params.options).e_prelim_gap_ext != eJumperWithTraceback {
        if (*ext_params.options).e_prelim_gap_ext == eDynProgScoreOnly {
            /* allocate structures for ordinary dynamic programming */
            gap_align.dp_mem = vec![BlastGapDP::default(); 1000];
        } else {
            /* allocate structures for greedy dynamic programming */
            max_subject_length = MIN(max_subject_length, MAX_DBSEQ_LEN as u32);
            max_subject_length =
                MIN(GREEDY_MAX_COST as u32, max_subject_length / GREEDY_MAX_COST_FRACTION as u32 + 1);
            gap_align.greedy_align_mem =
                s_blast_greedy_align_mem_alloc(score_params, Some(ext_params), max_subject_length as i32, 0);
            if gap_align.greedy_align_mem.is_none() {
                *gap_align_ptr = None;
                return -1;
            }
        }
    } else {
        gap_align.jumper = Some(jumper_gap_align_new(200));
        if ext_params.gap_x_dropoff == 0 {
            gap_align.gap_x_dropoff = 3 * MAX(
                -(score_params.penalty as i32),
                score_params.gap_open + score_params.gap_extend,
            );
        }
    }

    if (*ext_params.options).chaining != 0 {
        gap_align.chaining = Some(Box::new(ChainingStruct { nodes: Vec::with_capacity(100) }));
    }

    gap_align.position_based = sbp.psi_matrix.is_some() as Boolean;

    status
}

/// Substitution
pub const SCRIPT_SUB: i32 = eGapAlignSub as i32;
/// Deletion
pub const SCRIPT_GAP_IN_A: i32 = eGapAlignDel as i32;
/// Insertion
pub const SCRIPT_GAP_IN_B: i32 = eGapAlignIns as i32;
/// Mask for edit script operations
pub const SCRIPT_OP_MASK: i32 = 0x07;
/// continue a gap in A
pub const SCRIPT_EXTEND_GAP_A: i32 = 0x10;
/// continue a gap in B
pub const SCRIPT_EXTEND_GAP_B: i32 = 0x40;

pub fn align_ex(
    a: &[u8],
    b: &[u8],
    beyond: Option<u8>,
    m: i32,
    n: i32,
    a_offset: &mut i32,
    b_offset: &mut i32,
    edit_block: &mut GapPrelimEditBlock,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    query_offset: i32,
    reversed: Boolean,
    reverse_sequence: Boolean,
    fence_hit: Option<&mut Boolean>,
) -> i32 {
    /// One copy for each direction, as the innermost loop is small
    #[inline(never)]
    fn align<const REVERSE: bool>(
        a: &[u8],
        b: &[u8],
        beyond: Option<u8>,
        m: i32,
        n: i32,
        a_offset: &mut i32,
        b_offset: &mut i32,
        edit_block: &mut GapPrelimEditBlock,
        gap_align: &mut BlastGapAlignStruct,
        score_params: &BlastScoringParameters,
        query_offset: i32,
        reversed: Boolean,
        mut fence_hit: Option<&mut Boolean>,
    ) -> i32 {
        /* See Blast_SemiGappedAlign for more general comments on
        what this code is doing; comments in this function
        only apply to the traceback computations */
        let mut i: i32;
        let mut a_index: i32;
        let mut b_index: i32;
        let mut b_size: i32;
        let mut first_b_index: i32;
        let mut last_b_index: i32;
        let gap_open: i32;
        let gap_extend: i32;
        let gap_open_extend: i32;
        let mut x_dropoff: i32;
        let mut best_score: i32;

        let matrix: &[ScoreRow];
        let mut pssm: &[ScoreRow] = &[];
        let mut matrix_row: &ScoreRow = &[0; _];

        let mut score: i32;
        let mut score_gap_row: i32;
        let mut score_gap_col: i32;
        let mut next_score: i32;

        let mut state_struct: &mut GapStateArrayStruct;
        let mut edit_script_row: &mut [u8];
        /* the rows, and the offset into B of the start of each */
        let edit_script: &mut Vec<(usize, usize, i32)>;
        let mut orig_b_index: i32;
        let mut script: u8;
        let mut next_script: u8;
        let mut script_row: u8;
        let mut script_col: u8;
        let num_extra_cells: i32;
        'done: {
            matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
            if gap_align.position_based != 0 {
                pssm = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
            }

            *a_offset = 0;
            *b_offset = 0;
            gap_open = score_params.gap_open;
            gap_extend = score_params.gap_extend;
            gap_open_extend = gap_open + gap_extend;
            x_dropoff = gap_align.gap_x_dropoff;

            if x_dropoff < gap_open_extend {
                x_dropoff = gap_open_extend;
            }

            if n <= 0 || m <= 0 {
                return 0;
            }

            /* Initialize traceback information. edit_script[] is
            a 2-D array which is filled in row by row as the
            dynamic programming takes place */
            s_gap_purge_state(&mut gap_align.state_struct);

            /* Conceptually, traceback requires a byte array of size
            MxN. To save on memory, each row of the array is allocated
            separately. edit_script[i] points to the storage reserved
            for row i, and edit_start_offset[i] gives the offset into
            the B sequence corresponding to element 0 of edit_script[i].

            Also make the number of edit script rows grow dynamically */
            edit_script = &mut gap_align.edit_script_rows;
            edit_script.clear();

            /* allocate storage for the first row of the traceback
            array. Because row elements correspond to gaps in A,
            the alignment can only go x_dropoff/gap_extend positions
            at most before failing the X dropoff criterion */
            if gap_extend > 0 {
                num_extra_cells = x_dropoff / gap_extend + 3;
            } else {
                num_extra_cells = n + 3;
            }

            let dp_mem = &mut gap_align.dp_mem;
            if num_extra_cells > dp_mem.len() as i32 {
                *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
            }

            let state = s_gap_get_state(&mut gap_align.state_struct, num_extra_cells);
            state_struct = &mut gap_align.state_struct[state];

            edit_script_row = &mut state_struct.state_array;
            edit_script.push((state, 0, 0));

            score = -gap_open_extend;
            dp_mem[0].best = 0;
            dp_mem[0].best_gap = -gap_open_extend;

            i = 1;
            while i <= n {
                if score < -x_dropoff {
                    break;
                }

                dp_mem[i as usize].best = score;
                dp_mem[i as usize].best_gap = score - gap_open_extend;
                score -= gap_extend;
                edit_script_row[i as usize] = SCRIPT_GAP_IN_A as u8;
                i += 1;
            }
            state_struct.used = i + 1;

            b_size = i;
            best_score = 0;
            first_b_index = 0;

            a_index = 1;
            while a_index <= m {
                /* Set up the next row of the edit script; this involves
                allocating memory for the row, then pointing to it.
                It is not necessary to allocate space for offsets less
                than first_b_index (since the inner loop will never
                look at them);

                It is unknown at this point how far to the right the
                current traceback row will extend; all that's known for
                sure is that the previous row fails the X-dropoff test
                after b_size cells, and that the current row can go at
                most num_extra_cells beyond that before failing the test */
                let state = if gap_extend > 0 {
                    s_gap_get_state(
                        &mut gap_align.state_struct,
                        b_size - first_b_index + num_extra_cells,
                    )
                } else {
                    s_gap_get_state(&mut gap_align.state_struct, n + 3 - first_b_index)
                };
                state_struct = &mut gap_align.state_struct[state];

                let row_start = state_struct.used as usize + 1;
                edit_script_row = &mut state_struct.state_array[row_start..];
                edit_script.push((state, row_start, first_b_index));

                /* the current traceback row begins at offset first_b_index of B */
                orig_b_index = first_b_index;

                if gap_align.position_based == 0 {
                    if REVERSE {
                        matrix_row = &matrix[a[(m - a_index) as usize] as usize];
                    } else {
                        matrix_row = &matrix[a[a_index as usize - 1] as usize];
                    }
                } else {
                    if reversed != 0 || REVERSE {
                        matrix_row = &pssm[(m - a_index) as usize];
                    } else {
                        matrix_row = &pssm[(a_index + query_offset) as usize];
                    }
                }

                score = MININT;
                score_gap_row = MININT;
                last_b_index = first_b_index;

                b_index = first_b_index;
                'row: {
                macro_rules! cell {
                    /* $score: the score for the letter, none for a fence. A fence is not in the row of the matrix, so that one
                    comparison finds it and checks the letter */
                    ($cell:expr, $edit_script_cell:expr, $letter:expr, $score:expr) => {
                    let cell: &mut BlastGapDP = $cell;
                    score_gap_col = cell.best_gap;

                    let Some(&letter_score) = $score else {
                        assert!($letter as i32 == FENCE_SENTRY, "a letter that the matrix doesn't have");
                        if let Some(fence_hit) = &mut fence_hit {
                            **fence_hit = 1;
                        }
                        break 'row;
                    };

                    next_score = cell.best + letter_score;

                    /* script, script_row and script_col contain the
                    actions specified by the dynamic programming.
                    when the inner loop has finished, 'script' con-
                    tains all of the actions to perform, and is
                    written to edit_script[a_index][b_index]. Otherwise,
                    this inner loop is exactly the same as the one
                    in Blast_SemiGappedAlign() */
                    script = SCRIPT_SUB as u8;
                    script_col = SCRIPT_EXTEND_GAP_B as u8;
                    script_row = SCRIPT_EXTEND_GAP_A as u8;

                    if score < score_gap_col {
                        script = SCRIPT_GAP_IN_B as u8;
                        score = score_gap_col;
                    }
                    if score < score_gap_row {
                        script = SCRIPT_GAP_IN_A as u8;
                        score = score_gap_row;
                    }

                    if best_score - score > x_dropoff {
                        if first_b_index == b_index {
                            first_b_index += 1;
                        } else {
                            cell.best = MININT;
                        }
                    } else {
                        last_b_index = b_index;
                        if score > best_score {
                            best_score = score;
                            *a_offset = a_index;
                            *b_offset = b_index;
                        }

                        score_gap_row -= gap_extend;
                        score_gap_col -= gap_extend;
                        if score_gap_col < score - gap_open_extend {
                            cell.best_gap = score - gap_open_extend;
                        } else {
                            cell.best_gap = score_gap_col;
                            script = (script as i32 + script_col as i32) as u8;
                        }

                        if score_gap_row < score - gap_open_extend {
                            score_gap_row = score - gap_open_extend;
                        } else {
                            script = (script as i32 + script_row as i32) as u8;
                        }

                        cell.best = score;
                    }

                    score = next_score;
                    *$edit_script_cell = script;
                    b_index += 1;
                    };
                }
                /* The last cell, if all letters of B are used up, has the letter beyond the sequence. It counts only if it is a fence,
                as the score for it is never looked at */
                let end: i32 = MIN(b_size, MIN(n, b.len() as i32));
                let cells = &mut dp_mem[b_index as usize..end as usize];
                let num_letters = cells.len();
                let letters = if REVERSE { &b[b.len() - end as usize..b.len() - b_index as usize] } else { &b[b_index as usize..end as usize] };
                let row = &mut edit_script_row[..num_letters];
                assert!(letters.len() == num_letters);
                if REVERSE {
                    for ((cell, edit_script_cell), &letter) in cells.iter_mut().zip(row).zip(letters.iter().rev()) {
                        cell!(cell, edit_script_cell, letter, matrix_row.get(letter as usize));
                    }
                } else {
                    for ((cell, edit_script_cell), &letter) in cells.iter_mut().zip(row).zip(letters.iter()) {
                        cell!(cell, edit_script_cell, letter, matrix_row.get(letter as usize));
                    }
                }
                if b_index < b_size {
                    assert!(b_index == n, "a sequence with letters missing has a fence before them");
                    let letter = beyond.unwrap_or(0);
                    cell!(&mut dp_mem[b_index as usize], &mut edit_script_row[num_letters], letter, if letter as i32 == FENCE_SENTRY { None } else { Some(&0) });
                }
                }

                if first_b_index == b_size || fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
                    break;
                }

                if last_b_index + num_extra_cells + 3 >= dp_mem.len() as i32 {
                    dp_mem.resize(MAX(last_b_index + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
                }

                if last_b_index < b_size - 1 {
                    b_size = last_b_index + 1;
                } else {
                    while score_gap_row >= best_score - x_dropoff && b_size <= n {
                        dp_mem[b_size as usize].best = score_gap_row;
                        dp_mem[b_size as usize].best_gap = score_gap_row - gap_open_extend;
                        score_gap_row -= gap_extend;
                        edit_script_row[(b_size - orig_b_index) as usize] = SCRIPT_GAP_IN_A as u8;
                        b_size += 1;
                    }
                }

                /* update the memory allocator to reflect the exact number
                of traceback cells this row needed */
                state_struct.used += MAX(b_index, b_size) - orig_b_index + 1;

                if b_size <= n {
                    dp_mem[b_size as usize].best = MININT;
                    dp_mem[b_size as usize].best_gap = MININT;
                    b_size += 1;
                }
                a_index += 1;
            }

            /* Pick the optimal path through the now complete
            edit_script[][]. This is equivalent to flattening
            the 2-D array into a 1-D list of actions. */
            a_index = *a_offset;
            b_index = *b_offset;
            script = SCRIPT_SUB as u8;

            if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
                break 'done;
            }

            while a_index > 0 || b_index > 0 {
                /* Retrieve the next action to perform. Rows of
                the traceback array do not necessarily start
                at offset zero of B, so a correction is needed
                to point to the correct position */
                let (state, row_start, start_offset) = edit_script[a_index as usize];
                next_script = gap_align.state_struct[state].state_array[row_start + (b_index - start_offset) as usize];

                match script as i32 {
                    SCRIPT_GAP_IN_A => {
                        script = (next_script as i32 & SCRIPT_OP_MASK) as u8;
                        if next_script as i32 & SCRIPT_EXTEND_GAP_A != 0 {
                            script = SCRIPT_GAP_IN_A as u8;
                        }
                    }
                    SCRIPT_GAP_IN_B => {
                        script = (next_script as i32 & SCRIPT_OP_MASK) as u8;
                        if next_script as i32 & SCRIPT_EXTEND_GAP_B != 0 {
                            script = SCRIPT_GAP_IN_B as u8;
                        }
                    }
                    _ => {
                        script = (next_script as i32 & SCRIPT_OP_MASK) as u8;
                    }
                }

                if script as i32 == SCRIPT_GAP_IN_A {
                    b_index -= 1;
                } else if script as i32 == SCRIPT_GAP_IN_B {
                    a_index -= 1;
                } else {
                    a_index -= 1;
                    b_index -= 1;
                }
                gap_prelim_edit_block_add(edit_block, script as EGapAlignOpType, 1);
            }
        }
        best_score
    }

    if reverse_sequence != 0 {
        align::<true>(a, b, beyond, m, n, a_offset, b_offset, edit_block, gap_align, score_params, query_offset, reversed, fence_hit)
    } else {
        align::<false>(a, b, beyond, m, n, a_offset, b_offset, edit_block, gap_align, score_params, query_offset, reversed, fence_hit)
    }
}

pub fn blast_semi_gapped_align(
    a: &[u8],
    b: &[u8],
    m: i32,
    n: i32,
    a_offset: &mut i32,
    b_offset: &mut i32,
    edit_block: Option<&mut GapPrelimEditBlock>,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    query_offset: i32,
    reversed: Boolean,
    reverse_sequence: Boolean,
    mut fence_hit: Option<&mut Boolean>,
) -> i32 {
    /// One copy for each direction, as the innermost loop is small
    #[inline(never)]
    fn align<const REVERSE: bool>(
        a: &[u8],
        b: &[u8],
        m: i32,
        n: i32,
        a_offset: &mut i32,
        b_offset: &mut i32,
        gap_align: &mut BlastGapAlignStruct,
        score_params: &BlastScoringParameters,
        query_offset: i32,
        reversed: Boolean,
    ) -> i32 {
        let mut i: i32; /* sequence pointers and indices */
        let mut a_index: i32;
        let mut b_index: i32;
        let mut b_size: i32;
        let mut first_b_index: i32;
        let mut last_b_index: i32;
        let gap_open: i32; /* alignment penalty variables */
        let gap_extend: i32;
        let gap_open_extend: i32;
        let mut x_dropoff: i32;

        let matrix: &[ScoreRow]; /* pointers to the score matrix */
        let mut pssm: &[ScoreRow] = &[];
        let mut matrix_row: &ScoreRow = &[0; _];

        let mut score: i32; /* score tracking variables */
        let mut score_gap_row: i32;
        let mut score_gap_col: i32;
        let mut next_score: i32;
        let mut best_score: i32;
        let num_extra_cells: i32;

        /* do initialization and sanity-checking */
        matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
        if gap_align.position_based != 0 {
            pssm = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
        }
        *a_offset = 0;
        *b_offset = 0;
        gap_open = score_params.gap_open;
        gap_extend = score_params.gap_extend;
        gap_open_extend = gap_open + gap_extend;
        x_dropoff = gap_align.gap_x_dropoff;

        if x_dropoff < gap_open_extend {
            x_dropoff = gap_open_extend;
        }

        if n <= 0 || m <= 0 {
            return 0;
        }

        /* Allocate and fill in the auxiliary bookeeping structures.
        Since A and B could be very large, maintain a window
        of auxiliary structures only large enough to contain to current
        set of DP computations. The initial window size is determined
        by the number of cells needed to fail the x-dropoff test */
        if gap_extend > 0 {
            num_extra_cells = x_dropoff / gap_extend + 3;
        } else {
            num_extra_cells = n + 3;
        }

        let dp_mem = &mut gap_align.dp_mem;
        if num_extra_cells > dp_mem.len() as i32 {
            *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
        }

        score = -gap_open_extend;
        dp_mem[0].best = 0;
        dp_mem[0].best_gap = -gap_open_extend;

        i = 1;
        while i <= n {
            if score < -x_dropoff {
                break;
            }

            dp_mem[i as usize].best = score;
            dp_mem[i as usize].best_gap = score - gap_open_extend;
            score -= gap_extend;
            i += 1;
        }

        /* The inner loop below examines letters of B from
        index 'first_b_index' to 'b_size' */
        b_size = i;
        best_score = 0;
        first_b_index = 0;

        a_index = 1;
        while a_index <= m {
            /* pick out the row of the score matrix
            appropriate for A[a_index] */
            if gap_align.position_based == 0 {
                if REVERSE {
                    matrix_row = &matrix[a[(m - a_index) as usize] as usize];
                } else {
                    matrix_row = &matrix[a[a_index as usize - 1] as usize];
                }
            } else {
                if reversed != 0 || REVERSE {
                    matrix_row = &pssm[(m - a_index) as usize];
                } else {
                    matrix_row = &pssm[(a_index + query_offset) as usize];
                }
            }

            /* initialize running-score variables */
            score = MININT;
            score_gap_row = MININT;
            last_b_index = first_b_index;

            b_index = first_b_index;
            macro_rules! cell {
                ($cell:expr, $next_score:expr) => {
                let cell: &mut BlastGapDP = $cell;
                score_gap_col = cell.best_gap;
                next_score = $next_score(cell.best);

                if score < score_gap_col {
                    score = score_gap_col;
                }

                if score < score_gap_row {
                    score = score_gap_row;
                }

                if best_score - score > x_dropoff {
                    /* the current best score failed the X-dropoff
                    criterion. Note that this does not stop the
                    inner loop, only forces future iterations to
                    skip this column of B.

                    Also, if the very first letter of B that was
                    tested failed the X dropoff criterion, make
                    sure future inner loops start one letter to
                    the right */
                    if b_index == first_b_index {
                        first_b_index += 1;
                    } else {
                        cell.best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }

                    /* If starting a gap at this position will improve
                    the best row, or column, score, update them to
                    reflect that. */
                    score_gap_row -= gap_extend;
                    score_gap_col -= gap_extend;
                    cell.best_gap =
                        MAX(score - gap_open_extend, score_gap_col);
                    score_gap_row = MAX(score - gap_open_extend, score_gap_row);
                    cell.best = score;
                }

                score = next_score;
                b_index += 1;
                };
            }
            /* The last cell, if all letters of B are used up, is without a letter: the original reads one from beyond the sequence,
            for a score that is never looked at */
            let end: i32 = MIN(b_size, n);
            let cells = &mut dp_mem[b_index as usize..end as usize];
            let letters = if REVERSE { &b[(n - end) as usize..(n - b_index) as usize] } else { &b[b_index as usize..end as usize] };
            let num_letters = letters.len();
            assert!(cells.len() == num_letters);
            if REVERSE {
                for (cell, &letter) in cells.iter_mut().zip(letters.iter().rev()) {
                    cell!(cell, |best| best + matrix_row[letter as usize]);
                }
            } else {
                for (cell, &letter) in cells.iter_mut().zip(letters.iter()) {
                    cell!(cell, |best| best + matrix_row[letter as usize]);
                }
            }
            if b_index < b_size {
                cell!(&mut dp_mem[b_index as usize], |best| best);
            }

            /* Finish aligning if the best scores for all positions
            of B will fail the X-dropoff test, i.e. the inner loop
            bounds have converged to each other */
            if first_b_index == b_size {
                break;
            }

            /* enlarge the window for score data if necessary */
            if last_b_index + num_extra_cells + 3 >= dp_mem.len() as i32 {
                dp_mem.resize(MAX(last_b_index + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
            }

            if last_b_index < b_size - 1 {
                /* This row failed the X-dropoff test earlier than
                the last row did; just shorten the loop bounds
                before doing the next row */
                b_size = last_b_index + 1;
            } else {
                /* The inner loop finished without failing the X-dropoff
                test; initialize extra bookkeeping structures until
                the X dropoff test fails or we run out of letters in B.
                The next inner loop will have larger bounds */
                while score_gap_row >= best_score - x_dropoff && b_size <= n {
                    dp_mem[b_size as usize].best = score_gap_row;
                    dp_mem[b_size as usize].best_gap = score_gap_row - gap_open_extend;
                    score_gap_row -= gap_extend;
                    b_size += 1;
                }
            }

            if b_size <= n {
                dp_mem[b_size as usize].best = MININT;
                dp_mem[b_size as usize].best_gap = MININT;
                b_size += 1;
            }
            a_index += 1;
        }

        best_score
    }

    if let Some(edit_block) = edit_block {
        return align_ex(
            a,
            b,
            None,
            m,
            n,
            a_offset,
            b_offset,
            edit_block,
            gap_align,
            score_params,
            query_offset,
            reversed,
            reverse_sequence,
            fence_hit.as_deref_mut(),
        );
    }

    if reverse_sequence != 0 {
        align::<true>(a, b, m, n, a_offset, b_offset, gap_align, score_params, query_offset, reversed)
    } else {
        align::<false>(a, b, m, n, a_offset, b_offset, gap_align, score_params, query_offset, reversed)
    }
}

/// For restricted gapped alignment, gaps may only start once in
/// this many sequence offsets
pub const RESTRICT_SIZE: i32 = 10;

/// Low level function to perform score-only gapped extension
///  in one direction. Gaps in one sequence or the other are only
///  allowed to start at sequence offsets that are a multiple of
///  RESTRICT_SIZE from the alignment start point. For more details see
/// <PRE>
/// Michael Cameron, Hugh E. Williams, Adam Cannane, "Improved
/// Gapped Alignment in BLAST". IEEE/ACM Transactions on Computational
/// Biology and Bioinformatics, vol 1 #3 (2004) pp 116-129
/// </PRE>
/// @param A The query sequence [in]
/// @param B The subject sequence [in]
/// @param M Maximal extension length in query [in]
/// @param N Maximal extension length in subject [in]
/// @param a_offset Resulting starting offset in query [out]
/// @param b_offset Resulting starting offset in subject [out]
/// @param gap_align Structure holding various information and allocated
///        memory for the gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param query_offset The starting offset in query [in]
/// @param reverse_sequence Do reverse the sequence [in]
/// @return The best alignment score found.
pub fn s_restricted_gapped_align(
    a: &[u8],
    b: &[u8],
    m: i32,
    n: i32,
    a_offset: &mut i32,
    b_offset: &mut i32,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    query_offset: i32,
    reverse_sequence: Boolean,
) -> i32 {
    /// One copy for each direction, as the innermost loop is small
    #[inline(never)]
    fn align<const REVERSE: bool>(
        a: &[u8],
        b: &[u8],
        m: i32,
        n: i32,
        a_offset: &mut i32,
        b_offset: &mut i32,
        gap_align: &mut BlastGapAlignStruct,
        score_params: &BlastScoringParameters,
        query_offset: i32,
    ) -> i32 {
        /* see Blast_SemiGappedAlign for general details */
        let mut i: i32;
        let mut a_index: i32;
        let mut b_index: i32;
        let mut b_size: i32;
        let mut first_b_index: i32;
        let mut last_b_index: i32;
        let mut b_gap: i32;

        let gap_open: i32;
        let gap_extend: i32;
        let gap_open_extend: i32;
        let mut x_dropoff: i32;

        let matrix: &[ScoreRow];
        let mut pssm: &[ScoreRow] = &[];
        let mut matrix_row: &ScoreRow = &[0; _];

        let mut score: i32;
        let mut score_gap_row: i32;
        let mut score_gap_col: i32;
        let mut next_score: i32;
        let mut best_score: i32;
        let num_extra_cells: i32;

        matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
        if gap_align.position_based != 0 {
            pssm = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
        }
        *a_offset = 0;
        *b_offset = 0;
        gap_open = score_params.gap_open;
        gap_extend = score_params.gap_extend;
        gap_open_extend = gap_open + gap_extend;
        x_dropoff = gap_align.gap_x_dropoff;

        if x_dropoff < gap_open_extend {
            x_dropoff = gap_open_extend;
        }

        if n <= 0 || m <= 0 {
            return 0;
        }

        if gap_extend > 0 {
            num_extra_cells = x_dropoff / gap_extend + 3;
        } else {
            num_extra_cells = n + 3;
        }

        let dp_mem = &mut gap_align.dp_mem;
        if num_extra_cells > dp_mem.len() as i32 {
            *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
        }

        score = -gap_open_extend;
        dp_mem[0].best = 0;
        dp_mem[0].best_gap = -gap_open_extend;

        i = 1;
        while i <= n {
            if score < -x_dropoff {
                break;
            }

            dp_mem[i as usize].best = score;
            dp_mem[i as usize].best_gap = score - gap_open_extend;
            score -= gap_extend;
            i += 1;
        }

        b_size = i;
        best_score = 0;
        first_b_index = 0;
        b_gap = 0;

        a_index = 1;
        while a_index <= m {
            if gap_align.position_based == 0 {
                if REVERSE {
                    matrix_row = &matrix[a[(m - a_index) as usize] as usize];
                } else {
                    matrix_row = &matrix[a[a_index as usize - 1] as usize];
                }
            } else {
                if REVERSE {
                    matrix_row = &pssm[(m - a_index) as usize];
                } else {
                    matrix_row = &pssm[(a_index + query_offset) as usize];
                }
            }

            score = MININT;
            score_gap_row = MININT;
            last_b_index = first_b_index;

            /* The double loop that computes the alignment is essentially
            unchanged from that of Blast_SemiGappedAlign. The only
            real difference is that a gap in A or B is not allowed to
            start unless the offset of the gap is divisible by
            RESTRICT_SIZE. This allows the ordinary dynamic programming
            recurrence relations to be simplified */
            /* The last cell, if all letters of B are used up, is without a letter: the original reads one from beyond the sequence,
            for a score that is never looked at */
            b_index = first_b_index;
            let end: i32 = MIN(b_size, n);
            let (cells, last_cell) = dp_mem[b_index as usize..b_size as usize].split_at_mut((end - b_index) as usize);
            let num_letters = cells.len();
            let letters = if REVERSE { &b[(n - end) as usize..(n - b_index) as usize] } else { &b[b_index as usize..end as usize] };
            assert!(letters.len() == num_letters);
            macro_rules! row {
                ($cell:ident) => {
                    if REVERSE {
                        for (cell, &letter) in cells.iter_mut().zip(letters.iter().rev()) {
                            $cell!(cell, |best| best + matrix_row[letter as usize]);
                        }
                    } else {
                        for (cell, &letter) in cells.iter_mut().zip(letters.iter()) {
                            $cell!(cell, |best| best + matrix_row[letter as usize]);
                        }
                    }
                    if let Some(cell) = last_cell.first_mut() {
                        $cell!(cell, |best| best);
                    }
                };
            }

            if a_index % RESTRICT_SIZE != 0 {
                /* a gap will never start in A; do not bother checking
                or updating score_gap_row */
                macro_rules! cell {
                    ($cell:expr, $next_score:expr) => {
                    let cell: &mut BlastGapDP = $cell;
                    next_score = $next_score(cell.best);

                    if b_index != b_gap {
                        /* the majority of cases fall here; a gap
                        may not start in either A or B */
                        if best_score - score > x_dropoff {
                            cell.best = MININT;
                            if b_index == first_b_index {
                                first_b_index += 1;
                            }
                        } else {
                            last_b_index = b_index;
                            if score > best_score {
                                best_score = score;
                                *a_offset = a_index;
                                *b_offset = b_index;
                            }
                            cell.best = score;
                        }
                    } else {
                        /* a gap may start in B. Update b_gap, the
                        offset when this will next happen, and
                        compute the two-term recurrence */
                        b_gap += RESTRICT_SIZE;
                        score_gap_col = cell.best_gap;

                        if score < score_gap_col {
                            score = score_gap_col;
                        }

                        if best_score - score > x_dropoff {
                            cell.best = MININT;
                            if b_index == first_b_index {
                                first_b_index += 1;
                            }
                        } else {
                            last_b_index = b_index;
                            if score > best_score {
                                best_score = score;
                                *a_offset = a_index;
                                *b_offset = b_index;
                            }

                            score_gap_col -= gap_extend;
                            cell.best_gap =
                                MAX(score - gap_open_extend, score_gap_col);
                            cell.best = score;
                        }
                    }
                    score = next_score;
                    b_index += 1;
                    };
                }
                row!(cell);

                score_gap_row = score;
            } else {
                /* gap may start in A */
                macro_rules! cell {
                    ($cell:expr, $next_score:expr) => {
                    let cell: &mut BlastGapDP = $cell;
                    next_score = $next_score(cell.best);

                    if b_index != b_gap {
                        /* gap may not start in B. Compute
                        the resulting two-term recurrence */
                        if score < score_gap_row {
                            score = score_gap_row;
                        }

                        if best_score - score > x_dropoff {
                            cell.best = MININT;
                            if b_index == first_b_index {
                                first_b_index += 1;
                            }
                        } else {
                            last_b_index = b_index;
                            if score > best_score {
                                best_score = score;
                                *a_offset = a_index;
                                *b_offset = b_index;
                            }

                            score_gap_row -= gap_extend;
                            score_gap_row = MAX(score - gap_open_extend, score_gap_row);
                            cell.best = score;
                        }
                    } else {
                        /* the ordinary case: a gap may start in A
                        or B and the full three-term recurrence
                        must be computed. This happens once every
                        RESTRICT_SIZE*RESTRICT_SIZE cells */
                        b_gap += RESTRICT_SIZE;
                        score_gap_col = cell.best_gap;

                        if score < score_gap_col {
                            score = score_gap_col;
                        }
                        if score < score_gap_row {
                            score = score_gap_row;
                        }

                        if best_score - score > x_dropoff {
                            cell.best = MININT;
                            if b_index == first_b_index {
                                first_b_index += 1;
                            }
                        } else {
                            last_b_index = b_index;
                            if score > best_score {
                                best_score = score;
                                *a_offset = a_index;
                                *b_offset = b_index;
                            }

                            score_gap_row -= gap_extend;
                            score_gap_col -= gap_extend;
                            cell.best_gap =
                                MAX(score - gap_open_extend, score_gap_col);
                            score_gap_row = MAX(score - gap_open_extend, score_gap_row);
                            cell.best = score;
                        }
                    }
                    score = next_score;
                    b_index += 1;
                    };
                }
                row!(cell);
            }

            if first_b_index == b_size {
                break;
            }

            /* compute the first offset of the next row where a
            gap in B may start */
            b_index = first_b_index % RESTRICT_SIZE;
            b_gap = first_b_index;
            if b_index > 0 {
                b_gap += RESTRICT_SIZE - b_index;
            }

            if last_b_index + num_extra_cells + 3 >= dp_mem.len() as i32 {
                dp_mem.resize(MAX(last_b_index + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
            }

            if last_b_index < b_size - 1 {
                b_size = last_b_index + 1;
            } else {
                /* The inner loop finished without failing the X-dropoff
                test; initialize extra bookkeeping structures until
                the X dropoff test fails or we run out of letters in B.
                The next inner loop will have larger bounds.

                Note that if gaps in A are not allowed for this row, then
                score_gap_row is -infinity and the loop below will not
                extend the region to explore */
                while score_gap_row >= best_score - x_dropoff && b_size <= n {
                    dp_mem[b_size as usize].best = score_gap_row;
                    dp_mem[b_size as usize].best_gap = score_gap_row - gap_open_extend;
                    score_gap_row -= gap_extend;
                    b_size += 1;
                }
            }

            if b_size <= n {
                dp_mem[b_size as usize].best = MININT;
                dp_mem[b_size as usize].best_gap = MININT;
                b_size += 1;
            }
            a_index += 1;
        }

        best_score
    }

    if reverse_sequence != 0 {
        align::<true>(a, b, m, n, a_offset, b_offset, gap_align, score_params, query_offset)
    } else {
        align::<false>(a, b, m, n, a_offset, b_offset, gap_align, score_params, query_offset)
    }
}

/// Shift 1 frame in sequence A
/// (gap 2 nucleotides)
pub const SCRIPT_AHEAD_ONE_FRAME: i32 = 1;
/// Shift 2 frames in sequence A
/// (gap 1 nucleotide)
pub const SCRIPT_AHEAD_TWO_FRAMES: i32 = 2;
/// Shift to next base (substitution)
pub const SCRIPT_NEXT_IN_FRAME: i32 = 3;
/// Shift to next base plus 1 frame
/// (gap 1 nucleotide in sequence B)
pub const SCRIPT_NEXT_PLUS_ONE_FRAME: i32 = 4;
/// Shift to next base plus 2 frames
/// (gap 2 nucleotides in sequence B)
pub const SCRIPT_NEXT_PLUS_TWO_FRAMES: i32 = 5;
/// Opening a gap
pub const SCRIPT_OOF_OPEN_GAP: i32 = 0x08;

/// Low level function to perform gapped extension with out-of-frame
/// gapping with traceback.
/// @param A The query sequence [in]
/// @param B The subject sequence [in]
/// @param M Maximal extension length in query [in]
/// @param N Maximal extension length in subject [in]
/// @param a_offset Resulting starting offset in query [out]
/// @param b_offset Resulting starting offset in subject [out]
/// @param edit_block Structure to hold generated traceback [out]
/// @param gap_align Structure holding various information and allocated
///        memory for the gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param query_offset The starting offset in query [in]
/// @param reversed Has the sequence been reversed? Used for psi-blast [in]
/// @return The best alignment score found.
pub fn s_out_of_frame_align_with_traceback(
    a: SubjectPart,
    mut b: SubjectPart,
    m: i32,
    n: i32,
    a_offset: &mut i32,
    b_offset: &mut i32,
    edit_block: &mut GapPrelimEditBlock,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    query_offset: i32,
    reversed: Boolean,
) -> i32 {
    let mut i: i32;
    let increment: i32; /* sequence pointers and indices */
    let mut a_index: i32;
    let mut b_index: i32;
    let mut b_size: i32;
    let mut first_b_index: i32;
    let mut last_b_index: i32;


    let gap_open: i32; /* alignment penalty variables */
    let gap_extend: i32;
    let gap_open_extend: i32;
    let shift_penalty: i32;
    let mut x_dropoff: i32;

    let matrix: &[ScoreRow]; /* pointers to the score matrix */
    let mut pssm: &[ScoreRow] = &[];
    let mut matrix_row: &ScoreRow = &[0; _];

    let mut score: i32; /* score tracking variables */
    let mut score_row1: i32;
    let mut score_row2: i32;
    let mut score_row3: i32;
    let mut score_gap_col: i32;
    let mut score_col1: i32;
    let mut score_col2: i32;
    let mut score_col3: i32;
    let mut score_other_frame1: i32;
    let mut score_other_frame2: i32;
    let mut best_score: i32;

    let mut state_struct: &mut GapStateArrayStruct;
    /* the rows, and the offset into B of the start of each */
    let edit_script: &mut Vec<(usize, usize, i32)>;
    let mut edit_script_row: &mut [u8];
    let mut orig_b_index: i32;
    let mut script: i8;
    let mut next_script: i8;
    let num_extra_cells: i32;

    /* do initialization and sanity-checking */
    matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
    if gap_align.position_based != 0 {
        pssm = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
    }
    *a_offset = 0;
    *b_offset = -2;
    gap_open = score_params.gap_open;
    gap_extend = score_params.gap_extend;
    gap_open_extend = gap_open + gap_extend;
    shift_penalty = score_params.shift_pen;
    x_dropoff = gap_align.gap_x_dropoff;

    if x_dropoff < gap_open_extend {
        x_dropoff = gap_open_extend;
    }

    if n <= 0 || m <= 0 {
        return 0;
    }

    /* Initialize traceback information. edit_script[] is
    a 2-D array which is filled in row by row as the
    dynamic programming takes place */
    s_gap_purge_state(&mut gap_align.state_struct);

    /* Conceptually, traceback requires a byte array of size
    MxN. To save on memory, each row of the array is allocated
    separately. edit_script[i] points to the storage reserved
    for row i, and edit_start_offset[i] gives the offset into
    the B sequence corresponding to element 0 of edit_script[i]

    Also make the number of edit script rows grow dynamically */
    edit_script = &mut gap_align.edit_script_rows;
    edit_script.clear();

    /* allocate storage for the first row of the traceback
    array. Because row elements correspond to gaps in A,
    the alignment can only go at most x_dropoff/gap_extend
    positions, in all three frames, before failing the
    X dropoff criterion */
    if gap_extend > 0 {
        num_extra_cells = CODON_LENGTH * (x_dropoff / gap_extend + 5);
    } else {
        num_extra_cells = n + 5;
    }

    let dp_mem = &mut gap_align.dp_mem;
    if num_extra_cells > dp_mem.len() as i32 {
        *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
    }

    let state = s_gap_get_state(&mut gap_align.state_struct, num_extra_cells);
    state_struct = &mut gap_align.state_struct[state];

    edit_script_row = &mut state_struct.state_array;
    edit_script.push((state, 0, 0));

    score = -gap_open_extend;
    dp_mem[0].best = 0;
    dp_mem[0].best_gap = -gap_open_extend;

    i = 3;
    while i <= n + 2 {
        dp_mem[i as usize].best = score;
        dp_mem[i as usize].best_gap = score - gap_open_extend;
        edit_script_row[i as usize] = SCRIPT_GAP_IN_B as u8;

        dp_mem[(i - 1) as usize].best = MININT;
        dp_mem[(i - 1) as usize].best_gap = MININT;
        edit_script_row[(i - 1) as usize] = SCRIPT_GAP_IN_B as u8;

        dp_mem[(i - 2) as usize].best = MININT;
        dp_mem[(i - 2) as usize].best_gap = MININT;
        edit_script_row[(i - 2) as usize] = SCRIPT_GAP_IN_B as u8;

        if score < -x_dropoff {
            break;
        }
        score -= gap_extend;
        i += 3;
    }

    /* The inner loop below examines letters of B from
    index 'first_b_index' to 'b_size' */
    dp_mem[i as usize].best = MININT;
    dp_mem[i as usize].best_gap = MININT;
    b_size = i - 2;
    state_struct.used = b_size + 1;

    best_score = 0;
    first_b_index = 0;
    if reversed != 0 {
        increment = -1;
    } else {
        /* Allow for a backwards frame shift */
        b = b.shifted(-2);
        increment = 1;
    }

    a_index = 1;
    while a_index <= m {
        /* Set up the next row of the edit script; this involves
        allocating memory for the row, then pointing to it.
        It is not necessary to allocate space for offsets less
        than first_b_index (since the inner loop will never
        look at them).

        It is unknown at this point how far to the right the
        current traceback row will extend; all that's known for
        sure is that the previous row fails the X-dropoff test
        after b_size cells, and that the current row can go at
        most num_extra_cells beyond that before failing the test */
        let state = if gap_extend > 0 {
            s_gap_get_state(&mut gap_align.state_struct, b_size - first_b_index + num_extra_cells)
        } else {
            s_gap_get_state(&mut gap_align.state_struct, n + 5 - first_b_index)
        };
        state_struct = &mut gap_align.state_struct[state];

        let row_start = state_struct.used as usize + 1;
        edit_script_row = &mut state_struct.state_array[row_start..];
        edit_script.push((state, row_start, first_b_index));

        /* the current traceback row begins at offset first_b_index of B */
        orig_b_index = first_b_index;

        if gap_align.position_based == 0 {
            matrix_row = &matrix[a.at(a_index * increment) as usize];
        } else {
            if reversed != 0 {
                matrix_row = &pssm[(m - a_index) as usize];
            } else {
                matrix_row = &pssm[(a_index + query_offset) as usize];
            }
        }

        score = MININT;
        score_row1 = MININT;
        score_row2 = MININT;
        score_row3 = MININT;
        score_gap_col = MININT;
        score_col1 = MININT;
        score_col2 = MININT;
        score_col3 = MININT;
        score_other_frame1 = MININT;
        score_other_frame2 = MININT;
        last_b_index = first_b_index;
        b_index = first_b_index;

        /* The inner loop is identical to that of OOF_SEMI_G_ALIGN,
        except that traceback operations are sprinkled throughout. */
        while b_index < b_size {
            /* FRAME 0 */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score = MAX(score, score_col1);
            if score == score_col1 {
                script = SCRIPT_NEXT_IN_FRAME as i8;
            } else if score + shift_penalty == score_other_frame1 {
                if score_other_frame1 == score_col2 {
                    script = SCRIPT_AHEAD_TWO_FRAMES as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_TWO_FRAMES as i8;
                }
            } else {
                if score_other_frame2 == score_col3 {
                    script = SCRIPT_AHEAD_ONE_FRAME as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_ONE_FRAME as i8;
                }
            }
            score += matrix_row[b.at(b_index * increment) as usize];

            score_other_frame1 = MAX(score_col1, dp_mem[b_index as usize].best);
            score_col1 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            if score < MAX(score_gap_col, score_row1) {
                if score_gap_col > score_row1 {
                    score = score_gap_col;
                    script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_A) as i8;
                } else {
                    score = score_row1;
                    script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as i8;
                }

                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row1 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }

                    score -= gap_open_extend;
                    score_row1 -= gap_extend;
                    if score > score_row1 {
                        score_row1 = score;
                    } else {
                        script |= SCRIPT_EXTEND_GAP_B as i8;
                    }

                    score_gap_col -= gap_extend;
                    if score < score_gap_col {
                        dp_mem[b_index as usize].best_gap = score_gap_col;
                        script |= SCRIPT_EXTEND_GAP_A as i8;
                    } else {
                        dp_mem[b_index as usize].best_gap = score;
                    }
                }
            }

            edit_script_row[(b_index - orig_b_index) as usize] = script as u8;
            b_index += 1;
            if b_index >= b_size {
                score = score_row1;
                score_row1 = score_row2;
                score_row2 = score_row3;
                score_row3 = score;
                break;
            }

            /* FRAME 1 */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score = MAX(score, score_col2);
            if score == score_col2 {
                script = SCRIPT_NEXT_IN_FRAME as i8;
            } else if score + shift_penalty == score_other_frame1 {
                if score_other_frame1 == score_col1 {
                    script = SCRIPT_AHEAD_ONE_FRAME as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_ONE_FRAME as i8;
                }
            } else {
                if score_other_frame2 == score_col3 {
                    script = SCRIPT_AHEAD_TWO_FRAMES as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_TWO_FRAMES as i8;
                }
            }
            score += matrix_row[b.at(b_index * increment) as usize];
            score_other_frame2 = MAX(score_col2, dp_mem[b_index as usize].best);
            score_col2 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            if score < MAX(score_gap_col, score_row2) {
                score = MAX(score_gap_col, score_row2);
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    if score == score_gap_col {
                        script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_A) as i8;
                    } else {
                        script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as i8;
                    }

                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row2 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }
                    score -= gap_open_extend;
                    score_row2 -= gap_extend;
                    if score > score_row2 {
                        score_row2 = score;
                    } else {
                        script |= SCRIPT_EXTEND_GAP_B as i8;
                    }

                    score_gap_col -= gap_extend;
                    if score < score_gap_col {
                        dp_mem[b_index as usize].best_gap = score_gap_col;
                        script |= SCRIPT_EXTEND_GAP_A as i8;
                    } else {
                        dp_mem[b_index as usize].best_gap = score;
                    }
                }
            }

            edit_script_row[(b_index - orig_b_index) as usize] = script as u8;
            b_index += 1;
            if b_index >= b_size {
                score = score_row2;
                score_row2 = score_row1;
                score_row1 = score_row3;
                score_row3 = score;
                break;
            }

            /* FRAME 2 */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score = MAX(score, score_col3);
            if score == score_col3 {
                script = SCRIPT_NEXT_IN_FRAME as i8;
            } else if score + shift_penalty == score_other_frame1 {
                if score_other_frame1 == score_col1 {
                    script = SCRIPT_AHEAD_TWO_FRAMES as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_TWO_FRAMES as i8;
                }
            } else {
                if score_other_frame2 == score_col2 {
                    script = SCRIPT_AHEAD_ONE_FRAME as i8;
                } else {
                    script = SCRIPT_NEXT_PLUS_ONE_FRAME as i8;
                }
            }
            score += matrix_row[b.at(b_index * increment) as usize];
            score_other_frame1 = score_other_frame2;
            score_other_frame2 = MAX(score_col3, dp_mem[b_index as usize].best);
            score_col3 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            if score < MAX(score_gap_col, score_row3) {
                score = MAX(score_gap_col, score_row3);
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    if score == score_gap_col {
                        script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_A) as i8;
                    } else {
                        script = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as i8;
                    }

                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row3 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }
                    score -= gap_open_extend;
                    score_row3 -= gap_extend;
                    if score > score_row3 {
                        score_row3 = score;
                    } else {
                        script |= SCRIPT_EXTEND_GAP_B as i8;
                    }

                    score_gap_col -= gap_extend;
                    if score < score_gap_col {
                        dp_mem[b_index as usize].best_gap = score_gap_col;
                        script |= SCRIPT_EXTEND_GAP_A as i8;
                    } else {
                        dp_mem[b_index as usize].best_gap = score;
                    }
                }
            }
            edit_script_row[(b_index - orig_b_index) as usize] = script as u8;
            b_index += 1;
        }

        /* Finish aligning if the best scores for all positions
        of B will fail the X-dropoff test, i.e. the inner loop
        bounds have converged to each other */
        if first_b_index == b_size {
            break;
        }

        /* Enlarge the window for score data if necessary */
        if last_b_index + num_extra_cells + 5 >= dp_mem.len() as i32 {
            dp_mem.resize(MAX(last_b_index + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
        }

        if last_b_index < b_size - 1 {
            /* This row failed the X-dropoff test earlier than
            the last row did; just shorten the loop bounds
            before doing the next row */
            b_size = last_b_index + 1;
        } else {
            /* The inner loop finished without failing the X-dropoff
            test; initialize extra bookkeeping structures until
            the X dropoff test fails or we run out of letters in B.
            The next inner loop will have larger bounds.

            Keep initializing extra structures until the X dropoff
            test fails in all frames for this row */
            score = MAX(score_row1, score_row2);
            score = MAX(score, score_row3);
            while score >= best_score - x_dropoff && b_size < n + 1 {
                dp_mem[b_size as usize].best = score_row1;
                dp_mem[b_size as usize].best_gap = score_row1 - gap_open_extend;
                score_row1 -= gap_extend;
                edit_script_row[(b_size - orig_b_index) as usize] = (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as u8;

                dp_mem[(b_size + 1) as usize].best = score_row2;
                dp_mem[(b_size + 1) as usize].best_gap = score_row2 - gap_open_extend;
                score_row2 -= gap_extend;
                edit_script_row[(b_size + 1 - orig_b_index) as usize] =
                    (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as u8;

                dp_mem[(b_size + 2) as usize].best = score_row3;
                dp_mem[(b_size + 2) as usize].best_gap = score_row3 - gap_open_extend;
                score_row3 -= gap_extend;
                edit_script_row[(b_size + 2 - orig_b_index) as usize] =
                    (SCRIPT_OOF_OPEN_GAP | SCRIPT_GAP_IN_B) as u8;
                b_size += 3;
                score -= gap_extend;
            }
        }

        /* update the memory allocator to reflect the exact number
        of traceback cells this row needed */
        b_size = MIN(b_size, n + 1);
        state_struct.used += MAX(b_index, b_size) - orig_b_index + 1;

        /* chop off the best score in each frame */
        last_b_index = MIN(b_size + 4, n + 3);
        while b_size < last_b_index {
            dp_mem[b_size as usize].best = MININT;
            dp_mem[b_size as usize].best_gap = MININT;
            b_size += 1;
        }
        a_index += 1;
    }

    a_index = *a_offset;
    b_index = *b_offset;
    script = SCRIPT_AHEAD_ONE_FRAME as i8;

    while a_index > 0 || b_index > 0 {
        /* Retrieve the next action to perform. Rows of
        the traceback array do not necessarily start
        at offset zero of B, so a correction is needed
        to point to the correct position */
        let (state, row_start, start_offset) = edit_script[a_index as usize];
        next_script = gap_align.state_struct[state].state_array[row_start + (b_index - start_offset) as usize]
            as i8;

        match script as i32 {
            SCRIPT_GAP_IN_A => {
                script = (next_script as i32 & SCRIPT_OP_MASK) as i8;
                if next_script as i32 & (SCRIPT_OOF_OPEN_GAP | SCRIPT_EXTEND_GAP_A) != 0 {
                    script = SCRIPT_GAP_IN_A as i8;
                }
            }
            SCRIPT_GAP_IN_B => {
                script = (next_script as i32 & SCRIPT_OP_MASK) as i8;
                if next_script as i32 & (SCRIPT_OOF_OPEN_GAP | SCRIPT_EXTEND_GAP_B) != 0 {
                    script = SCRIPT_GAP_IN_B as i8;
                }
            }
            _ => {
                script = (next_script as i32 & SCRIPT_OP_MASK) as i8;
            }
        }

        if script as i32 == SCRIPT_GAP_IN_B {
            b_index -= 3;
        } else {
            b_index -= script as i32;
            a_index -= 1;
        }

        gap_prelim_edit_block_add(edit_block, script as EGapAlignOpType, 1);
    }


    if reversed == 0 {
        *b_offset -= 2;
    }
    best_score
}

/// Low level function to perform gapped extension with out-of-frame
/// gapping with or without traceback.
/// @param A The query sequence [in]
/// @param B The subject sequence [in]
/// @param M Maximal extension length in query [in]
/// @param N Maximal extension length in subject [in]
/// @param a_offset Resulting starting offset in query [out]
/// @param b_offset Resulting starting offset in subject [out]
/// @param score_only Only find the score, without saving traceback [in]
/// @param edit_block Structure to hold generated traceback [out]
/// @param gap_align Structure holding various information and allocated
///        memory for the gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param query_offset The starting offset in query [in]
/// @param reversed Has the sequence been reversed? Used for psi-blast [in]
/// @return The best alignment score found.
pub fn s_out_of_frame_gapped_align(
    a: SubjectPart,
    mut b: SubjectPart,
    m: i32,
    n: i32,
    a_offset: &mut i32,
    b_offset: &mut i32,
    edit_block: Option<&mut GapPrelimEditBlock>,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    query_offset: i32,
    reversed: Boolean,
) -> i32 {
    let mut i: i32;
    let increment: i32; /* sequence pointers and indices */
    let mut a_index: i32;
    let mut b_index: i32;
    let mut b_size: i32;
    let mut first_b_index: i32;
    let mut last_b_index: i32;

    let gap_open: i32; /* alignment penalty variables */
    let gap_extend: i32;
    let gap_open_extend: i32;
    let shift_penalty: i32;
    let mut x_dropoff: i32;

    let num_extra_cells: i32;

    let matrix: &[ScoreRow]; /* pointers to the score matrix */
    let mut pssm: &[ScoreRow] = &[];
    let mut matrix_row: &ScoreRow = &[0; _];

    let mut score: i32; /* score tracking variables */
    let mut score_row1: i32;
    let mut score_row2: i32;
    let mut score_row3: i32;
    let mut score_gap_col: i32;
    let mut score_col1: i32;
    let mut score_col2: i32;
    let mut score_col3: i32;
    let mut score_other_frame1: i32;
    let mut score_other_frame2: i32;
    let mut best_score: i32;

    if let Some(edit_block) = edit_block {
        return s_out_of_frame_align_with_traceback(
            a,
            b,
            m,
            n,
            a_offset,
            b_offset,
            edit_block,
            gap_align,
            score_params,
            query_offset,
            reversed,
        );
    }

    /* do initialization and sanity-checking */
    matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
    if gap_align.position_based != 0 {
        pssm = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
    }
    *a_offset = 0;
    *b_offset = -2;
    gap_open = score_params.gap_open;
    gap_extend = score_params.gap_extend;
    gap_open_extend = gap_open + gap_extend;
    shift_penalty = score_params.shift_pen;
    x_dropoff = gap_align.gap_x_dropoff;

    if x_dropoff < gap_open_extend {
        x_dropoff = gap_open_extend;
    }

    if n <= 0 || m <= 0 {
        return 0;
    }

    /* Allocate and fill in the auxiliary bookeeping structures.
    Since A and B could be very large, maintain a window
    of auxiliary structures only large enough to contain to current
    set of DP computations. The initial window size is determined
    by the number of cells needed to fail the x-dropoff test */
    if gap_extend > 0 {
        num_extra_cells = CODON_LENGTH * (x_dropoff / gap_extend + 5);
    } else {
        num_extra_cells = n + 5;
    }

    let dp_mem = &mut gap_align.dp_mem;
    if num_extra_cells > dp_mem.len() as i32 {
        *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
    }

    score = -gap_open_extend;
    dp_mem[0].best = 0;
    dp_mem[0].best_gap = -gap_open_extend;

    i = 3;
    while i <= n + 2 {
        dp_mem[i as usize].best = score;
        dp_mem[i as usize].best_gap = score - gap_open_extend;
        dp_mem[(i - 1) as usize].best = MININT;
        dp_mem[(i - 1) as usize].best_gap = MININT;
        dp_mem[(i - 2) as usize].best = MININT;
        dp_mem[(i - 2) as usize].best_gap = MININT;
        if score < -x_dropoff {
            break;
        }
        score -= gap_extend;
        i += 3;
    }

    /* The inner loop below examines letters of B from
    index 'first_b_index' to 'b_size' */
    b_size = i - 2;
    dp_mem[i as usize].best = MININT;
    dp_mem[i as usize].best_gap = MININT;

    best_score = 0;
    first_b_index = 0;
    if reversed != 0 {
        increment = -1;
    } else {
        /* Allow for a backwards frame shift */
        b = b.shifted(-2);
        increment = 1;
    }

    a_index = 1;
    while a_index <= m {
        /* pick out the row of the score matrix
        appropriate for A[a_index] */
        if gap_align.position_based == 0 {
            matrix_row = &matrix[a.at(a_index * increment) as usize];
        } else {
            if reversed != 0 {
                matrix_row = &pssm[(m - a_index) as usize];
            } else {
                matrix_row = &pssm[(a_index + query_offset) as usize];
            }
        }

        /* initialize running-score variables */
        score = MININT;
        score_row1 = MININT;
        score_row2 = MININT;
        score_row3 = MININT;
        score_gap_col = MININT;
        score_col1 = MININT;
        score_col2 = MININT;
        score_col3 = MININT;
        score_other_frame1 = MININT;
        score_other_frame2 = MININT;
        last_b_index = first_b_index;
        b_index = first_b_index;

        while b_index < b_size {
            /* FRAME 0 */
            /* Pick the best score among all frames */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score =
                MAX(score, score_col1) + matrix_row[b.at(b_index * increment) as usize];
            score_other_frame1 = MAX(score_col1, dp_mem[b_index as usize].best);
            score_col1 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            /* Use the row and column scores if they improve
            the score overall */
            if score < MAX(score_gap_col, score_row1) {
                score = MAX(score_gap_col, score_row1);
                if best_score - score > x_dropoff {
                    /* the current best score failed the X-dropoff
                    criterion. Note that this does not stop the
                    inner loop, only forces future iterations to
                    skip this column of B.

                    Also, if the very first letter of B that was
                    tested failed the X dropoff criterion, make
                    sure future inner loops start one letter to
                    the right */
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    /* update the row and column running scores */
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row1 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    /* the current best score failed the X-dropoff
                    criterion. */
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    /* The current best score exceeds the
                    row and column scores, and thus may
                    improve on the current optimal score */
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }

                    /* compute the best scores that include gaps
                    or gap extensions */
                    score -= gap_open_extend;
                    score_row1 -= gap_extend;
                    score_row1 = MAX(score, score_row1);
                    dp_mem[b_index as usize].best_gap = MAX(score, score_gap_col - gap_extend);
                }
            }

            /* If this was the last letter of B checked, rotate
            the row scores so that code beyond the inner loop
            works correctly */
            b_index += 1;
            if b_index >= b_size {
                score = score_row1;
                score_row1 = score_row2;
                score_row2 = score_row3;
                score_row3 = score;
                break;
            }

            /* FRAME 1 */
            /* This code, and that for Frame 2, are essentially the
            same as the preceeding code. The only real difference
            is the updating of the other_frame best scores */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score =
                MAX(score, score_col2) + matrix_row[b.at(b_index * increment) as usize];
            score_other_frame2 = MAX(score_col2, dp_mem[b_index as usize].best);
            score_col2 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            if score < MAX(score_gap_col, score_row2) {
                score = MAX(score_gap_col, score_row2);
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row2 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }
                    score -= gap_open_extend;
                    score_row2 -= gap_extend;
                    score_row2 = MAX(score, score_row2);
                    dp_mem[b_index as usize].best_gap = MAX(score, score_gap_col - gap_extend);
                }
            }

            b_index += 1;
            if b_index >= b_size {
                score = score_row2;
                score_row2 = score_row1;
                score_row1 = score_row3;
                score_row3 = score;
                break;
            }

            /* FRAME 2 */
            score = MAX(score_other_frame1, score_other_frame2) - shift_penalty;
            score =
                MAX(score, score_col3) + matrix_row[b.at(b_index * increment) as usize];
            score_other_frame1 = score_other_frame2;
            score_other_frame2 = MAX(score_col3, dp_mem[b_index as usize].best);
            score_col3 = dp_mem[b_index as usize].best;
            score_gap_col = dp_mem[b_index as usize].best_gap;

            if score < MAX(score_gap_col, score_row3) {
                score = MAX(score_gap_col, score_row3);
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    dp_mem[b_index as usize].best_gap = score_gap_col - gap_extend;
                    score_row3 -= gap_extend;
                }
            } else {
                if best_score - score > x_dropoff {
                    if first_b_index == b_index {
                        first_b_index = b_index + 1;
                    } else {
                        dp_mem[b_index as usize].best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    dp_mem[b_index as usize].best = score;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }
                    score -= gap_open_extend;
                    score_row3 -= gap_extend;
                    score_row3 = MAX(score, score_row3);
                    dp_mem[b_index as usize].best_gap = MAX(score, score_gap_col - gap_extend);
                }
            }
            b_index += 1;
        }

        /* Finish aligning if the best scores for all positions
        of B will fail the X-dropoff test, i.e. the inner loop
        bounds have converged to each other */
        if first_b_index == b_size {
            break;
        }

        /* Enlarge the window for score data, if necessary */
        if b_size + num_extra_cells + 5 >= dp_mem.len() as i32 {
            dp_mem.resize(MAX(b_size + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
        }

        if last_b_index < b_size - 1 {
            /* This row failed the X-dropoff test earlier than
            the last row did; just shorten the loop bounds
            before doing the next row */
            b_size = last_b_index + 1;
        } else {
            /* The inner loop finished without failing the X-dropoff
            test; initialize extra bookkeeping structures until
            the X dropoff test fails or we run out of letters in B.
            The next inner loop will have larger bounds.

            Keep initializing extra structures until the X dropoff
            test fails in all frames for this row */
            score = MAX(score_row1, score_row2);
            score = MAX(score, score_row3);
            while score >= best_score - x_dropoff && b_size < n + 1 {
                dp_mem[b_size as usize].best = score_row1;
                dp_mem[b_size as usize].best_gap = score_row1 - gap_open_extend;
                score_row1 -= gap_extend;

                dp_mem[(b_size + 1) as usize].best = score_row2;
                dp_mem[(b_size + 1) as usize].best_gap = score_row2 - gap_open_extend;
                score_row2 -= gap_extend;

                dp_mem[(b_size + 2) as usize].best = score_row3;
                dp_mem[(b_size + 2) as usize].best_gap = score_row3 - gap_open_extend;
                score_row3 -= gap_extend;

                b_size += 3;
                score -= gap_extend;
            }
        }

        /* chop off the best score in each frame */
        b_size = MIN(b_size, n + 1);
        last_b_index = MIN(b_size + 4, n + 3);
        while b_size < last_b_index {
            dp_mem[b_size as usize].best = MININT;
            dp_mem[b_size as usize].best_gap = MININT;
            b_size += 1;
        }
        a_index += 1;
    }

    if reversed == 0 {
        /* The sequence was shifted, so length should be adjusted as well */
        *b_offset -= 2;
    }
    best_score
}

/// Simple wrapper around binary search function for BlastQueryInfo structure
/// to obtain the context in which this initial ungapped HSP is found
/// @param query_info Query information structure [in]
/// @param init_hsp Initial HSP [in]
#[inline]
pub fn s_get_ungapped_hsp_context(
    query_info: &BlastQueryInfo,
    init_hsp: &BlastInitHSP,
) -> i32 {
    b_search_context_info(init_hsp.offsets.qs().q_off as i32, query_info)
}

/// Adjust the HSP offsets in the initial ungapped HSP structure given the
/// query start
/// @param init_hsp Initial HSP [in|out]
/// @param query_start Starting offset of the query sequence in the query info
/// structure [in]
#[inline]
pub fn s_adjust_initial_hsp_offsets(init_hsp: &mut BlastInitHSP, query_start: i32) {
    init_hsp.offsets.qs_mut().q_off -= query_start as u32;
    if init_hsp.ungapped_data.is_some() {
        init_hsp.ungapped_mut().q_start -= query_start;
    }
    debug_assert!(init_hsp.ungapped_data.is_none() || init_hsp.ungapped().q_start >= 0);
}

/// Set up a BLAST_SequenceBlk structure for a single query sequence
/// @param concatenated_query Query sequence block for concatenated query [in]
/// @param query_info Query information structure for concatenated query [in]
/// @param context Context in which the HSP ocurred [in]
/// @param single_query query Output sequence block which will contain adjusted
/// sequence pointer and sequence length [out]
/// @param query_start Starting offset of the single query sequence in the
/// concatenated query [out]
pub extern "C-unwind" fn s_set_up_local_blast_sequence_blk(
    concatenated_query: &BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
    context: i32,
    single_query: &mut BLAST_SequenceBlk,
    query_start: &mut i32,
) {
    let mut query_length: i32 = 0;
    if !concatenated_query.oof_sequence.is_null() {
        /* Out-of-frame blastx case: all frames of the same parity are mixed
        together in a special sequence. */
        let mut query_end_pt: i32 = 0;
        let mixed_frame_context: i32 = context - context % CODON_LENGTH;

        *query_start = query_info.contexts()[mixed_frame_context as usize].query_offset;
        query_end_pt = query_info.contexts()[(mixed_frame_context + CODON_LENGTH - 1) as usize]
            .query_offset
            + query_info.contexts()[(mixed_frame_context + CODON_LENGTH - 1) as usize]
                .query_length;
        query_length = query_end_pt - *query_start;
        single_query.sequence = SeqBytes::default();
        single_query.oof_sequence = concatenated_query.oof_sequence.after(*query_start as usize);
    } else {
        *query_start = query_info.contexts()[context as usize].query_offset;
        query_length = query_info.contexts()[context as usize].query_length;
        /* Usually the hit before was of the same context. Threads share the count of users of the sequence, so leave it alone then. */
        if single_query.sequence.as_ptr() != concatenated_query.sequence.as_ptr().wrapping_add(*query_start as usize) {
            single_query.sequence = concatenated_query.sequence.after(*query_start as usize);
        }
        single_query.oof_sequence = SeqBytes::default();
    }
    single_query.length = query_length;
}

/// Find the HSP offsets relative to the individual query sequence instead of
/// the concatenated sequence and retrieve relevant portions of the query
/// sequence data.
/// @param query Query sequence block [in]
/// @param query_info Query information structure, including context offsets
///                   array [in]
/// @param init_hsp Initial HSP, this will be modified to hold the adjusted
///                 offsets [in] [out]
/// @param query_out query sequence block with modified sequence
///                  pointer and sequence length [out]
/// @param context Which context this HSP belongs to? [out]
pub fn s_adjust_hsp_offsets_and_get_query_data(
    query: &BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
    init_hsp: &mut BlastInitHSP,
    query_out: &mut BLAST_SequenceBlk,
    context: &mut i32,
) {
    let mut query_start: i32 = 0;


    debug_assert!(init_hsp.ungapped_data.is_none() || init_hsp.ungapped().q_start >= 0);
    *context = s_get_ungapped_hsp_context(query_info, init_hsp);
    s_set_up_local_blast_sequence_blk(query, query_info, *context, query_out, &mut query_start);
    debug_assert!(
        init_hsp.ungapped_data.is_none() || init_hsp.ungapped().q_start - query_start >= 0
    );
    s_adjust_initial_hsp_offsets(init_hsp, query_start);
}

/// Convert the initial list of traceback actions from a non-OOF
///  gapped alignment into a blast edit script. Note that this routine
///  assumes the input edit blocks have not been reversed or rearranged
///  by calling code
///  @param rev_prelim_tback Traceback from extension to the left [in]
///  @param fwd_prelim_tback Traceback from extension to the right [in]
///  @return Pointer to the resulting edit script, or NULL if there
///          are no traceback actions specified
pub fn blast_prelim_edit_block_to_gap_edit_script(
    rev_prelim_tback: &GapPrelimEditBlock,
    fwd_prelim_tback: &GapPrelimEditBlock,
) -> Option<Box<GapEditScript>> {
    let mut merge_ops: Boolean = FALSE;
    let mut index: i32 = 0;
    let mut size: i32 = 0;
    let mut fwd_ops = &fwd_prelim_tback.edit_ops[..];
    let rev_ops = &rev_prelim_tback.edit_ops[..];

    /* The fwd_prelim_tback script will get reversed here as the traceback started from the highest scoring point
    and worked backwards. The rev_prelim_tback script does NOT get reversed.  Since it was reversed when the
    traceback was produced it's already "forward" */
    if let (Some(fwd), Some(rev)) = (fwd_ops.last(), rev_ops.last())
        && fwd.op_type == rev.op_type
    {
        merge_ops = TRUE;
    }

    size = (fwd_ops.len() + rev_ops.len()) as i32;
    if merge_ops != 0 {
        size -= 1;
    }

    let mut esp = gap_edit_script_new(size)?;
    let (op_type, num) = esp.arrays();

    index = 0;
    for op in rev_ops {
        op_type[index as usize] = op.op_type;
        num[index as usize] = op.num;
        index += 1;
    }

    /* If we merge, then we skip the first one. */
    if merge_ops != 0 && let Some((op, rest)) = fwd_ops.split_last() {
        num[(index - 1) as usize] += op.num;
        fwd_ops = rest;
    }

    for op in fwd_ops.iter().rev() {
        op_type[index as usize] = op.op_type;
        num[index as usize] = op.num;
        index += 1;
    }

    Some(esp)
}

/// Fills the BlastGapAlignStruct structure with the results
///  of a greedy gapped extension.
/// @param gap_align the initialized gapped alignment structure [in] [out]
/// @param q_start The starting offset in query [in]
/// @param s_start The starting offset in subject [in]
/// @param q_end The ending offset in query [in]
/// @param s_end The ending offset in subject [in]
/// @param q_seed_start The query offset of the alignment start point [in]
/// @param s_seed_start The subject offset of the alignment start point [in]
/// @param score The alignment score [in]
/// @param esp The edit script containing the traceback information [in]
pub extern "C-unwind" fn s_blast_greedy_gap_align_struct_fill(
    gap_align: &mut BlastGapAlignStruct,
    q_start: i32,
    s_start: i32,
    q_end: i32,
    s_end: i32,
    q_seed_start: i32,
    s_seed_start: i32,
    score: i32,
    esp: Option<Box<GapEditScript>>,
) -> i16 {
    gap_align.query_start = q_start;
    gap_align.query_stop = q_end;
    gap_align.subject_start = s_start;
    gap_align.subject_stop = s_end;
    gap_align.greedy_query_seed_start = q_seed_start;
    gap_align.greedy_subject_seed_start = s_seed_start;
    gap_align.score = score;

    if esp.is_some() {
        gap_align.edit_script = esp;
    }

    0
}

pub fn s_update_edit_script(esp: &mut GapEditScript, pos: i32, bf: i32, af: i32) {
    let mut op: i32;
    let mut qd: i32;
    let mut sd: i32;
    let (op_type, num) = esp.arrays();

    if bf > 0 {
        op = pos;
        sd = bf;
        qd = sd;
        loop {
            op -= 1;
            if op < 0 {
                return;
            }
            'sw2: {
                /* C cases fall through: enter at `case` and run on until a break */
                let case: i32 = match op_type[op as usize] {
                    eGapAlignSub => 0,
                    eGapAlignIns => 1,
                    eGapAlignDel => 2,
                    _ => 3,
                };
                if case <= 0 {
                    qd -= num[op as usize];
                    sd -= num[op as usize];
                    break 'sw2;
                }
                if case <= 1 {
                    qd -= num[op as usize];
                    break 'sw2;
                }
                if case <= 2 {
                    sd -= num[op as usize];
                }
            }
            if !(qd > 0 || sd > 0) {
                break;
            }
        }

        num[op as usize] = -MAX(qd, sd);
        op_type[op as usize] = eGapAlignSub;
        op += 1;
        while op < pos - 1 {
            num[op as usize] = 0;
            op += 1;
        }
        num[pos as usize] += bf;
        qd -= sd;
        op_type[(pos - 1) as usize] =
            (if qd > 0 { eGapAlignDel as i32 } else { eGapAlignIns as i32 }) as EGapAlignOpType;
        num[(pos - 1) as usize] = if qd > 0 { qd } else { -qd };
    }

    if af > 0 {
        op = pos;
        sd = af;
        qd = sd;
        loop {
            op += 1;
            if op >= op_type.len() as i32 {
                return;
            }
            'sw5: {
                /* C cases fall through: enter at `case` and run on until a break */
                let case: i32 = match op_type[op as usize] {
                    eGapAlignSub => 0,
                    eGapAlignIns => 1,
                    eGapAlignDel => 2,
                    _ => 3,
                };
                if case <= 0 {
                    qd -= num[op as usize];
                    sd -= num[op as usize];
                    break 'sw5;
                }
                if case <= 1 {
                    qd -= num[op as usize];
                    break 'sw5;
                }
                if case <= 2 {
                    sd -= num[op as usize];
                }
            }
            if !(qd > 0 || sd > 0) {
                break;
            }
        }

        num[op as usize] = -MAX(qd, sd);
        op_type[op as usize] = eGapAlignSub;
        op -= 1;
        while op > pos + 1 {
            num[op as usize] = 0;
            op -= 1;
        }
        num[pos as usize] += af;
        qd -= sd;
        op_type[(pos + 1) as usize] =
            (if qd > 0 { eGapAlignDel as i32 } else { eGapAlignIns as i32 }) as EGapAlignOpType;
        num[(pos + 1) as usize] = if qd > 0 { qd } else { -qd };
    }
}

pub fn s_rebuild_edit_script(esp: &mut GapEditScript) {
    let mut i: i32;
    let mut j: i32;
    let (op_type, num) = esp.arrays();
    i = 0;
    j = -1;
    while i < op_type.len() as i32 {
        if num[i as usize] == 0 {
            i += 1;
            continue;
        }
        if j >= 0 && op_type[i as usize] == op_type[j as usize] {
            num[j as usize] += num[i as usize];
        } else if j == -1
            || op_type[i as usize] == eGapAlignSub
            || op_type[j as usize] == eGapAlignSub
        {
            j += 1;
            op_type[j as usize] = op_type[i as usize];
            num[j as usize] = num[i as usize];
        } else {
            let d: i32 = num[j as usize] - num[i as usize];
            /* The original doesn't check that there is an element before j. No search was found that gets here without one. */
            if d > 0 {
                if j > 0 {
                    num[(j - 1) as usize] += num[i as usize];
                }
                num[j as usize] = d;
            } else if d < 0 {
                if j == 0 && i - j > 0 {
                    op_type[j as usize] = eGapAlignSub;
                    j += 1;
                } else if j > 0 {
                    num[(j - 1) as usize] += num[j as usize];
                }
                num[j as usize] = -d;
                op_type[j as usize] = op_type[i as usize];
            } else {
                if j > 0 {
                    num[(j - 1) as usize] += num[j as usize];
                }
                j -= 1;
            }
        }
        i += 1;
    }
    esp.truncate(j + 1);
}

pub fn s_reduce_gaps(
    esp: &mut GapEditScript,
    query: &[u8],
    subject: &[u8],
    mut q: i32,
    mut s: i32,
    qf: i32,
    sf: i32,
) {
    let mut i: i32;
    let mut j: i32;
    let mut nm1: i32;
    let mut nm2: i32;
    let mut d: i32;
    let mut q1: i32;
    let mut s1: i32;
    /* there is a sentinel on both sides of a nucleotide sequence */
    let residue = |sequence: &[u8], index: i32| sequence.get(index as usize).copied().unwrap_or(kNuclSentinel);

    q1 = q;
    s1 = s;
    i = 0;
    while i < esp.size() {
        if esp.num()[i as usize] == 0 {
            i += 1;
            continue;
        }
        if esp.op_type()[i as usize] == eGapAlignSub {
            if esp.num()[i as usize] >= 12 {
                nm1 = 1;
                if i > 0 {
                    while q1 - nm1 >= q
                        && residue(query, q1 - nm1) == residue(subject, s1 - nm1)
                    {
                        nm1 += 1;
                    }
                }
                q1 += esp.num()[i as usize];
                s1 += esp.num()[i as usize];
                nm2 = 0;
                if i < esp.size() - 1 {
                    while q1 + 1 < qf && s1 + 1 < sf && {
                        q1 += 1;
                        s1 += 1;
                        residue(query, q1 - 1) == residue(subject, s1 - 1)
                    } {
                        nm2 += 1;
                    }
                }
                if nm1 > 1 || nm2 > 0 {
                    s_update_edit_script(esp, i, nm1 - 1, nm2);
                }
                q1 -= 1;
                s1 -= 1;
            } else {
                q1 += esp.num()[i as usize];
                s1 += esp.num()[i as usize];
            }
        } else if esp.op_type()[i as usize] == eGapAlignIns {
            q1 += esp.num()[i as usize];
        } else {
            s1 += esp.num()[i as usize];
        }
        i += 1;
    }
    s_rebuild_edit_script(esp);

    let (op_type, num) = esp.arrays();
    i = 0;
    while i < op_type.len() as i32 {
        if op_type[i as usize] == eGapAlignSub {
            q += num[i as usize];
            s += num[i as usize];
            i += 1;
            continue;
        }
        if i > 1
            && op_type[i as usize] != op_type[(i - 2) as usize]
            && num[(i - 2) as usize] > 0
        {
            d = num[i as usize]
                + num[(i - 1) as usize]
                + num[(i - 2) as usize];
            if d == 3 {
                /* special case, no need to do further testing */
                num[(i - 2) as usize] = 0;
                num[(i - 1) as usize] = 2;
                num[i as usize] = 0;
                if op_type[i as usize] == eGapAlignIns {
                    q += 1;
                } else {
                    s += 1;
                }
            } else if d < 12 {
                /* Try reducing this sub... */
                nm1 = 0;
                nm2 = 0;
                d = MIN(num[i as usize], num[(i - 2) as usize]);
                q -= num[(i - 1) as usize];
                s -= num[(i - 1) as usize];
                q1 = q;
                s1 = s;
                if op_type[i as usize] == eGapAlignIns {
                    s -= d;
                } else {
                    q -= d;
                }
                j = 0;
                while j < num[(i - 1) as usize] {
                    if residue(query, q1) == residue(subject, s1) {
                        nm1 += 1;
                    }
                    if residue(query, q) == residue(subject, s) {
                        nm2 += 1;
                    }
                    j += 1;
                    q1 += 1;
                    s1 += 1;
                    q += 1;
                    s += 1;
                }
                j = 0;
                while j < d {
                    if residue(query, q) == residue(subject, s) {
                        nm2 += 1;
                    }
                    j += 1;
                    q += 1;
                    s += 1;
                }
                if nm2 >= nm1 - d {
                    num[(i - 2) as usize] -= d;
                    num[(i - 1) as usize] += d;
                    num[i as usize] -= d;
                } else {
                    q = q1;
                    s = s1;
                }
            }
        }
        if op_type[i as usize] == eGapAlignIns {
            q += num[i as usize];
        } else {
            s += num[i as usize];
        }
        i += 1;
    }
    s_rebuild_edit_script(esp);
}

/// Greedy gapped alignment, with or without traceback.
/// Given two sequences, relevant options and an offset pair, fills the
/// gap_align structure with alignment endpoints and, if traceback is
/// performed, gap information.
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param query_length The query sequence length [in]
/// @param subject_length The subject sequence length [in]
/// @param gap_align The structure holding various information and memory
///        needed for gapped alignment [in] [out]
/// @param score_params Parameters related to scoring alignments [in]
/// @param q_off Starting offset in query [in]
/// @param s_off Starting offset in subject [in]
/// @param compressed_subject Is subject sequence compressed? [in]
/// @param do_traceback Should traceback be saved? [in]
/// @param fence_hit True is returned here if overrun is detected. [in]
pub fn blast_greedy_gapped_alignment(
    query: &[u8],
    subject: &[u8],
    query_length: i32,
    subject_length: i32,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    q_off: i32,
    s_off: i32,
    compressed_subject: Boolean,
    do_traceback: Boolean,
    mut fence_hit: Option<&mut Boolean>,
) -> i16 {
    let q: &[u8];
    let s: &[u8];
    let mut score: i32 = 0;
    let x: i32;
    let q_avail: i32;
    let s_avail: i32;
    let mut q_ext_l: i32 = 0;
    let mut q_ext_r: i32 = 0;
    let mut s_ext_l: i32 = 0;
    let mut s_ext_r: i32 = 0;
    let mut fwd_start_point: SGreedySeed = SGreedySeed::default();
    let mut rev_start_point: SGreedySeed = SGreedySeed::default();
    let mut rem: u8;
    let mut esp: Option<Box<GapEditScript>> = None;
    let mut q_seed_start: i32 = q_off;
    let mut s_seed_start: i32 = s_off;

    q_avail = query_length - q_off;
    s_avail = subject_length - s_off;

    q = &query[q_off as usize..];
    if compressed_subject == 0 {
        s = &subject[s_off as usize..];
        /* Special value to indicate that sequence is already
        uncompressed */
        rem = 4;
    } else {
        s = &subject[(s_off / 4) as usize..];
        rem = (s_off % 4) as u8;
    }

    x = gap_align.gap_x_dropoff;

    if do_traceback != 0 {
        gap_prelim_edit_block_reset(&mut gap_align.fwd_prelim_tback);
        gap_prelim_edit_block_reset(&mut gap_align.rev_prelim_tback);
    }

    /* extend to the right */
    while TRUE != 0 {
        let new_dist: i32;
        let xdrop: i32;
        let Some(greedy_align_mem) = &mut gap_align.greedy_align_mem else {
            return -1;
        };
        score = blast_affine_greedy_align(
            q,
            q_avail,
            s,
            s_avail,
            FALSE,
            x,
            score_params.reward as i32,
            -(score_params.penalty as i32),
            score_params.gap_open,
            score_params.gap_extend,
            &mut q_ext_r,
            &mut s_ext_r,
            greedy_align_mem,
            if do_traceback != 0 { Some(&mut gap_align.fwd_prelim_tback) } else { None },
            rem,
            fence_hit.as_deref_mut(),
            &mut fwd_start_point,
        );

        if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
            return -1;
        }

        if score >= 0 {
            break;
        }

        /* double the max distance */
        new_dist = greedy_align_mem.max_dist * 2;
        xdrop = greedy_align_mem.xdrop;
        gap_align.greedy_align_mem = s_blast_greedy_align_mem_alloc(score_params, None, new_dist, xdrop);

        if gap_align.greedy_align_mem.is_none() {
            return -1;
        }
    }

    if compressed_subject != 0 {
        rem = 0;
    }

    /* extend to the left */
    while TRUE != 0 {
        let new_dist: i32;
        let xdrop: i32;
        let Some(greedy_align_mem) = &mut gap_align.greedy_align_mem else {
            return -1;
        };
        let score1: i32;
        score1 = blast_affine_greedy_align(
            query,
            q_off,
            subject,
            s_off,
            TRUE,
            x,
            score_params.reward as i32,
            -(score_params.penalty as i32),
            score_params.gap_open,
            score_params.gap_extend,
            &mut q_ext_l,
            &mut s_ext_l,
            greedy_align_mem,
            if do_traceback != 0 { Some(&mut gap_align.rev_prelim_tback) } else { None },
            rem,
            fence_hit.as_deref_mut(),
            &mut rev_start_point,
        );
        if fence_hit.as_deref().is_some_and(|hit| *hit != 0) {
            return -1;
        }
        if score1 >= 0 {
            score += score1;
            break;
        }

        /* double the max distance */
        new_dist = greedy_align_mem.max_dist * 2;
        xdrop = greedy_align_mem.xdrop;
        gap_align.greedy_align_mem = s_blast_greedy_align_mem_alloc(score_params, None, new_dist, xdrop);

        if gap_align.greedy_align_mem.is_none() {
            return -1;
        }
    }

    /* In basic case the greedy algorithm returns number of
    differences, hence we need to convert it to score */
    if score_params.gap_open == 0 && score_params.gap_extend == 0 {
        score = (q_ext_r + s_ext_r + q_ext_l + s_ext_l) * score_params.reward as i32 / 2
            - score * (score_params.reward as i32 - score_params.penalty as i32);
    } else if score_params.reward as i32 % 2 == 1 {
        score /= 2;
    }

    if do_traceback != 0 {
        esp = blast_prelim_edit_block_to_gap_edit_script(&gap_align.rev_prelim_tback, &gap_align.fwd_prelim_tback);
        /* check for possible gap elimination */
        debug_assert!(compressed_subject == 0);
        if let Some(esp) = &mut esp {
            s_reduce_gaps(
                esp,
                query,
                subject,
                q_off - q_ext_l,
                s_off - s_ext_l,
                q_off + q_ext_r,
                s_off + s_ext_r,
            );
        }
    } else {
        /* estimate the best alignment start point. This is the middle
        of the longest run of exact matches found by the aligner,
        subject to the constraint that the start point lies in the
        box formed by the optimal alignment */
        let q_box_l: i32 = q_off - q_ext_l;
        let s_box_l: i32 = s_off - s_ext_l;
        let q_box_r: i32 = q_off + q_ext_r;
        let s_box_r: i32 = s_off + s_ext_r;
        let mut q_seed_start_l: i32 = q_off - rev_start_point.start_q;
        let mut s_seed_start_l: i32 = s_off - rev_start_point.start_s;
        let mut q_seed_start_r: i32 = q_off + fwd_start_point.start_q;
        let mut s_seed_start_r: i32 = s_off + fwd_start_point.start_s;
        let mut valid_seed_len_l: i32 = 0;
        let mut valid_seed_len_r: i32 = 0;

        if q_seed_start_r < q_box_r && s_seed_start_r < s_box_r {
            valid_seed_len_r = MIN(q_box_r - q_seed_start_r, s_box_r - s_seed_start_r);
            valid_seed_len_r = MIN(valid_seed_len_r, fwd_start_point.match_length) / 2;
        } else {
            q_seed_start_r = q_off;
            s_seed_start_r = s_off;
        }

        if q_seed_start_l > q_box_l && s_seed_start_l > s_box_l {
            valid_seed_len_l = MIN(q_seed_start_l - q_box_l, s_seed_start_l - s_box_l);
            valid_seed_len_l = MIN(valid_seed_len_l, rev_start_point.match_length) / 2;
        } else {
            q_seed_start_l = q_off;
            s_seed_start_l = s_off;
        }

        if valid_seed_len_r > valid_seed_len_l {
            q_seed_start = q_seed_start_r + valid_seed_len_r;
            s_seed_start = s_seed_start_r + valid_seed_len_r;
        } else {
            q_seed_start = q_seed_start_l - valid_seed_len_l;
            s_seed_start = s_seed_start_l - valid_seed_len_l;
        }
    }

    s_blast_greedy_gap_align_struct_fill(
        gap_align,
        q_off - q_ext_l,
        s_off - s_ext_l,
        q_off + q_ext_r,
        s_off + s_ext_r,
        q_seed_start,
        s_seed_start,
        score,
        esp,
    );
    0
}

/// Performs dynamic programming style gapped extension, given an initial
/// HSP (offset pair), two sequence blocks and scoring and extension options.
/// Note: traceback is not done in this function.
/// @param query_blk The query sequence [in]
/// @param subject_blk The subject sequence [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param init_hsp The initial HSP that needs to be extended [in]
pub fn s_blast_dyn_prog_nt_gapped_alignment(
    query_blk: &BLAST_SequenceBlk,
    subject_blk: &BLAST_SequenceBlk,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    init_hsp: &BlastInitHSP,
) -> i16 {
    let mut q_length: i32;
    let mut s_length: i32;
    let mut private_q_start: i32 = 0;
    let mut private_s_start: i32 = 0;
    let mut score_right: i32 = 0;
    let mut score_left: i32 = 0;
    let offset_adjustment: u8;
    let query: &[u8] = &query_blk.sequence;
    let subject: &[u8] = &subject_blk.sequence;
    let mut x_dropoff: i32 = gap_align.gap_x_dropoff;

    if init_hsp.ungapped().score < x_dropoff {
        x_dropoff = init_hsp.ungapped().score;
    }

    /* If subject offset is not at the start of a full byte,
    s_BlastAlignPackedNucl won't work, so shift the alignment start
    to the next multiple of 4 subject letters. Note that the
    shift amount is always nonzero, so a left extension always happens
    (and has a few presumed exact matches to start with). In the case
    of the smallest ungapped alignment (4 nucleotides), this can
    conceivably put the start point at the end of one sequence */
    offset_adjustment =
        (COMPRESSION_RATIO as u32 - init_hsp.offsets.qs().s_off % COMPRESSION_RATIO as u32) as u8;
    q_length = (init_hsp.offsets.qs().q_off + offset_adjustment as u32) as i32;
    s_length = (init_hsp.offsets.qs().s_off + offset_adjustment as u32) as i32;

    /* This prevents the starting point from being at the end of a sequence
    as mentioned in the comment above. */
    if q_length > query_blk.length || s_length > subject_blk.length {
        q_length -= COMPRESSION_RATIO;
        s_length -= COMPRESSION_RATIO;
    }

    /* perform extension to left */
    score_left = s_blast_align_packed_nucl(
        query,
        subject,
        q_length,
        s_length,
        &mut private_q_start,
        &mut private_s_start,
        gap_align,
        score_params,
        TRUE,
        x_dropoff,
    );
    if score_left < 0 {
        return -1;
    }
    gap_align.query_start = q_length - private_q_start;
    gap_align.subject_start = s_length - private_s_start;

    /* perform extension to right */
    if q_length < query_blk.length && s_length < subject_blk.length {
        let (mut query_stop, mut subject_stop) = (gap_align.query_stop, gap_align.subject_stop);
        score_right = s_blast_align_packed_nucl(
            &query[q_length as usize..],
            &subject[((s_length + 3) / COMPRESSION_RATIO) as usize..],
            query_blk.length - q_length,
            subject_blk.length - s_length,
            &mut query_stop,
            &mut subject_stop,
            gap_align,
            score_params,
            FALSE,
            x_dropoff,
        );
        (gap_align.query_stop, gap_align.subject_stop) = (query_stop, subject_stop);
        if score_right < 0 {
            return -1;
        }
        gap_align.query_stop += q_length;
        gap_align.subject_stop += s_length;
    } else {
        gap_align.query_stop = q_length;
        gap_align.subject_stop = s_length;
    }

    gap_align.score = score_right + score_left;

    0
}

/// Aligns two nucleotide sequences, one (A) should be packed in the
/// same way as the BLAST databases, the other (B) should contain one
/// basepair/byte. Traceback is not done in this function.
/// @param B The query sequence [in]
/// @param A The subject sequence [in]
/// @param N Maximal extension length in query [in]
/// @param M Maximal extension length in subject [in]
/// @param b_offset Resulting starting offset in query [out]
/// @param a_offset Resulting starting offset in subject [out]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param reverse_sequence Reverse the sequence.
/// @return The best alignment score found.
pub fn s_blast_align_packed_nucl(
    b: &[u8],
    a: &[u8],
    n: i32,
    m: i32,
    b_offset: &mut i32,
    a_offset: &mut i32,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    reverse_sequence: Boolean,
    x_dropoff: i32,
) -> i32 {
    /// One copy for each direction, as the innermost loop is small
    #[inline(never)]
    fn align<const REVERSE: bool>(
        b: &[u8],
        a: &[u8],
        n: i32,
        m: i32,
        b_offset: &mut i32,
        a_offset: &mut i32,
        gap_align: &mut BlastGapAlignStruct,
        score_params: &BlastScoringParameters,
        mut x_dropoff: i32,
    ) -> i32 {
        let mut i: i32; /* sequence pointers and indices */
        let mut a_index: i32;
        let mut a_base_pair: i32;
        let mut b_index: i32;
        let mut b_size: i32;
        let mut first_b_index: i32;
        let mut last_b_index: i32;
        let num_extra_cells: i32;

        let gap_open: i32; /* alignment penalty variables */
        let gap_extend: i32;
        let gap_open_extend: i32;

        let matrix: &[ScoreRow]; /* pointers to the score matrix */
        let mut matrix_row: &ScoreRow;

        let mut score: i32; /* score tracking variables */
        let mut score_gap_row: i32;
        let mut score_gap_col: i32;
        let mut next_score: i32;
        let mut best_score: i32;

        /* do initialization and sanity-checking */
        matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
        *a_offset = 0;
        *b_offset = 0;
        gap_open = score_params.gap_open;
        gap_extend = score_params.gap_extend;
        gap_open_extend = gap_open + gap_extend;

        if x_dropoff < gap_open_extend {
            x_dropoff = gap_open_extend;
        }

        if n <= 0 || m <= 0 {
            return 0;
        }

        /* Allocate and fill in the auxiliary bookeeping structures.
        Since A and B could be very large, maintain a window
        of auxiliary structures only large enough to contain the current
        set of DP computations. The initial window size is determined
        by the number of cells needed to fail the x-dropoff test */
        if gap_extend > 0 {
            num_extra_cells = x_dropoff / gap_extend + 3;
        } else {
            num_extra_cells = n + 3;
        }

        let dp_mem = &mut gap_align.dp_mem;
        if num_extra_cells > dp_mem.len() as i32 {
            *dp_mem = vec![BlastGapDP::default(); MAX(num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize];
        }

        score = -gap_open_extend;
        dp_mem[0].best = 0;
        dp_mem[0].best_gap = -gap_open_extend;

        i = 1;
        while i <= n {
            if score < -x_dropoff {
                break;
            }

            dp_mem[i as usize].best = score;
            dp_mem[i as usize].best_gap = score - gap_open_extend;
            score -= gap_extend;
            i += 1;
        }

        /* The inner loop below examines letters of B from
        index 'first_b_index' to 'b_size' */
        b_size = i;
        best_score = 0;
        first_b_index = 0;

        a_index = 1;
        while a_index <= m {
            /* pick out the row of the score matrix
            appropriate for A[a_index] */
            if REVERSE {
                a_base_pair =
                    NCBI2NA_UNPACK_BASE(a[((m - a_index) / 4) as usize] as i32, (a_index - 1) % 4);
                matrix_row = &matrix[a_base_pair as usize];
            } else {
                a_base_pair = NCBI2NA_UNPACK_BASE(
                    a[((a_index - 1) / 4) as usize] as i32,
                    3 - (a_index - 1) % 4,
                );
                matrix_row = &matrix[a_base_pair as usize];
            }

            /* initialize running-score variables */
            score = MININT;
            score_gap_row = MININT;
            last_b_index = first_b_index;

            b_index = first_b_index;
            macro_rules! cell {
                ($cell:expr, $next_score:expr) => {
                let cell: &mut BlastGapDP = $cell;
                score_gap_col = cell.best_gap;
                next_score = $next_score(cell.best);

                if score < score_gap_col {
                    score = score_gap_col;
                }

                if score < score_gap_row {
                    score = score_gap_row;
                }

                if best_score - score > x_dropoff {
                    /* the current best score failed the X-dropoff
                    criterion. Note that this does not stop the
                    inner loop, only forces future iterations to
                    skip this column of B.

                    Also, if the very first letter of B that was
                    tested failed the X dropoff criterion, make
                    sure future inner loops start one letter to
                    the right */
                    if b_index == first_b_index {
                        first_b_index += 1;
                    } else {
                        cell.best = MININT;
                    }
                } else {
                    last_b_index = b_index;
                    if score > best_score {
                        best_score = score;
                        *a_offset = a_index;
                        *b_offset = b_index;
                    }

                    /* If starting a gap at this position will improve
                    the best row or column score, update them to
                    reflect that. */
                    score_gap_row -= gap_extend;
                    score_gap_col -= gap_extend;
                    cell.best_gap =
                        MAX(score - gap_open_extend, score_gap_col);
                    score_gap_row = MAX(score - gap_open_extend, score_gap_row);

                    cell.best = score;
                }

                score = next_score;
                b_index += 1;
                };
            }
            /* The last cell, if all letters of B are used up, is without a letter: the original reads one from beyond the sequence,
            for a score that is never looked at. A letter in blastna has 4 bits, which saves a check */
            let end: i32 = MIN(b_size, n);
            let cells = &mut dp_mem[b_index as usize..end as usize];
            let num_letters = cells.len();
            let letters = if REVERSE { &b[(n - end) as usize..(n - b_index) as usize] } else { &b[b_index as usize..end as usize] };
            assert!(letters.len() == num_letters);
            if REVERSE {
                for (cell, &letter) in cells.iter_mut().zip(letters.iter().rev()) {
                    cell!(cell, |best| best + matrix_row[(letter & 15) as usize]);
                }
            } else {
                for (cell, &letter) in cells.iter_mut().zip(letters.iter()) {
                    cell!(cell, |best| best + matrix_row[(letter & 15) as usize]);
                }
            }
            if b_index < b_size {
                cell!(&mut dp_mem[b_index as usize], |best| best);
            }

            /* Finish aligning if the best scores for all positions
            of B will fail the X-dropoff test, i.e. the inner loop
            bounds have converged to each other */
            if first_b_index == b_size {
                break;
            }

            if last_b_index + num_extra_cells + 3 >= dp_mem.len() as i32 {
                dp_mem.resize(MAX(last_b_index + num_extra_cells + 100, 2 * dp_mem.len() as i32) as usize, BlastGapDP::default());
            }

            if last_b_index < b_size - 1 {
                /* This row failed the X-dropoff test earlier than
                the last row did; just shorten the loop bounds
                before doing the next row */
                b_size = last_b_index + 1;
            } else {
                /* The inner loop finished without failing the X-dropoff
                test; initialize extra bookkeeping structures until
                the X dropoff test fails or we run out of letters in B.
                The next inner loop will have larger bounds */
                while score_gap_row >= best_score - x_dropoff && b_size <= n {
                    dp_mem[b_size as usize].best = score_gap_row;
                    dp_mem[b_size as usize].best_gap = score_gap_row - gap_open_extend;
                    score_gap_row -= gap_extend;
                    b_size += 1;
                }
            }

            if b_size <= n {
                dp_mem[b_size as usize].best = MININT;
                dp_mem[b_size as usize].best_gap = MININT;
                b_size += 1;
            }
            a_index += 1;
        }

        best_score
    }

    if reverse_sequence != 0 {
        align::<true>(b, a, n, m, b_offset, a_offset, gap_align, score_params, x_dropoff)
    } else {
        align::<false>(b, a, n, m, b_offset, a_offset, gap_align, score_params, x_dropoff)
    }
}

/// Function to look for the highest scoring window (of size HSP_MAX_WINDOW)
/// in an HSP and return the middle of this.  Used by the gapped-alignment
/// functions to start the gapped alignments.
/// Should be used instead of BlastGetStartForGappedAlignment
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param sbp Scoring block, containing matrix [in]
/// @param hsp start and stops of HSP [in]
/// @param q_retval query offset to use [out]
/// @param s_retval subject offset to use [out]
pub fn blast_get_offsets_for_gapped_alignment(
    query: &[u8],
    subject: SubjectPart,
    sbp: &BlastScoreBlk,
    hsp: &BlastHSP,
    q_retval: &mut i32,
    s_retval: &mut i32,
) -> Boolean {
    let mut index1: i32;
    let mut max_offset: i32;
    let mut score: i32;
    let mut max_score: i32;
    let mut hsp_end: i32;
    let position_based: Boolean = sbp.psi_matrix.is_some() as Boolean;
    let pssm: &[ScoreRow] = if position_based != 0 { pssm_data(sbp) } else { &[] };
    let q_length: i32 = hsp.query.end - hsp.query.offset;
    let s_length: i32 = hsp.subject.end - hsp.subject.offset;
    let q_start: i32 = hsp.query.offset;
    let s_start: i32 = hsp.subject.offset;

    if q_length <= HSP_MAX_WINDOW {
        *q_retval = q_start + q_length / 2;
        *s_retval = s_start + q_length / 2;
        return TRUE;
    }

    let subject_var: &[u8] = subject.after(s_start);
    /* of the residues at an offset in the query and as far from the start in the subject */
    let score_at = |index: i32| -> i32 {
        let residue = subject_var[(index - q_start) as usize] as usize;
        if position_based == 0 {
            score_matrix(sbp).data[query[index as usize] as usize][residue]
        } else {
            pssm[index as usize][residue]
        }
    };

    hsp_end = q_start + HSP_MAX_WINDOW;
    score = 0;
    index1 = q_start;
    while index1 < hsp_end {
        score += score_at(index1);
        index1 += 1;
    }
    max_score = score;
    max_offset = hsp_end - 1;
    hsp_end = q_start + MIN(q_length, s_length);
    index1 = q_start + HSP_MAX_WINDOW;
    while index1 < hsp_end {
        score -= score_at(index1 - HSP_MAX_WINDOW);
        score += score_at(index1);
        if score > max_score {
            max_score = score;
            max_offset = index1;
        }
        index1 += 1;
    }

    if max_score > 0 {
        *q_retval = max_offset;
        *s_retval = max_offset - q_start + s_start;
        return TRUE;
    } else {
        /* Test the window around the ends of the HSP. */
        score = 0;
        let subject_var: &[u8] = subject.after(s_start + s_length - HSP_MAX_WINDOW);
        index1 = hsp.query.end - HSP_MAX_WINDOW;
        for &residue in &subject_var[..HSP_MAX_WINDOW as usize] {
            if position_based == 0 {
                score += score_matrix(sbp).data[query[index1 as usize] as usize][residue as usize];
            } else {
                score += pssm[index1 as usize][residue as usize];
            }
            index1 += 1;
        }
        if score > 0 {
            *q_retval = hsp.query.end - HSP_MAX_WINDOW / 2;
            *s_retval = hsp.subject.end - HSP_MAX_WINDOW / 2;
            return TRUE;
        }
    }
    FALSE
}

/// Function to look for the longest identity match run (up to size HSP_MAX_IDENT_RUN)
/// in an HSP and return the middle of this.  Used by the gapped-alignment
/// functions to start the gapped alignments.
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param hsp On return, the gapped_start will be filled. [in][out]
pub fn blast_get_start_for_gapped_alignment_nucl(
    query: &[u8],
    subject: &[u8],
    hsp: &mut BlastHSP,
) {
    /* We will stop when the identity count reaches to this number */
    let mut hsp_max_ident_run: i32 = 10;
    let mut q: i32;
    let mut s: i32;
    /* there is a sentinel on both sides of a nucleotide sequence */
    let residue = |sequence: &[u8], index: i32| sequence.get(index as usize).copied().unwrap_or(kNuclSentinel);
    let mut index: i32;
    let mut max_offset: i32;
    let mut score: i32;
    let mut max_score: i32;
    let mut q_start: i32;
    let mut s_start: i32;
    let mut q_len: i32;
    let mut match_: Boolean;
    let mut prev_match: Boolean;
    let offset: i32 = MIN(
        hsp.subject.gapped_start - hsp.subject.offset,
        hsp.query.gapped_start - hsp.query.offset,
    );
    /* first check if the old value is ok */
    q_start = hsp.query.gapped_start;
    s_start = hsp.subject.gapped_start;
    score = -1;
    q = q_start;
    s = s_start;
    q_len = hsp.query.end;
    while q < q_len && residue(query, q) == residue(subject, s) {
        q += 1;
        s += 1;
        score += 1;
        if score > hsp_max_ident_run {
            return;
        }
    }
    q = q_start;
    s = s_start;
    while q >= 0 && residue(query, q) == residue(subject, s) {
        q -= 1;
        s -= 1;
        score += 1;
        if score > hsp_max_ident_run {
            return;
        }
    }
    hsp_max_ident_run = (hsp_max_ident_run as f64 * 1.5) as i32; /* Demand larger value if we move */
    /* if the old value is not ok, try to find a better point */
    q_start = hsp.query.gapped_start - offset;
    s_start = hsp.subject.gapped_start - offset;
    q_len = MIN(hsp.subject.end - s_start, hsp.query.end - q_start);
    q = q_start;
    s = s_start;
    max_score = 0;
    max_offset = q_start;
    score = 0;
    match_ = FALSE;
    prev_match = FALSE;
    index = q_start;
    while index < q_start + q_len {
        match_ = (residue(query, q) == residue(subject, s)) as Boolean;
        q += 1;
        s += 1;
        if match_ != prev_match {
            prev_match = match_;
            if match_ != 0 {
                score = 1;
            } else if score > max_score {
                max_score = score;
                max_offset = index - score / 2;
            }
        } else if match_ != 0 {
            score += 1;
            if score > hsp_max_ident_run {
                max_offset = index - hsp_max_ident_run / 2;
                hsp.query.gapped_start = max_offset;
                hsp.subject.gapped_start = max_offset + s_start - q_start;
                return;
            }
        }
        index += 1;
    }
    if match_ != 0 && score > max_score {
        max_score = score;
        max_offset = index - score / 2;
    }
    if max_score > 0 {
        hsp.query.gapped_start = max_offset;
        hsp.subject.gapped_start = max_offset + s_start - q_start;
    }
}

/// Function to look for the highest scoring window (of size HSP_MAX_WINDOW)
/// in an HSP and return the middle of this.  Used by the gapped-alignment
/// functions to start the gapped alignments.
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param sbp Scoring block, containing matrix [in]
/// @param q_start Starting offset in query [in]
/// @param q_length Length of HSP in query [in]
/// @param s_start Starting offset in subject [in]
/// @param s_length Length of HSP in subject [in]
/// @return The offset at which alignment should be started [out]
pub fn blast_get_start_for_gapped_alignment(
    query: &[u8],
    subject: &[u8],
    sbp: &BlastScoreBlk,
    q_start: u32,
    q_length: u32,
    s_start: u32,
    s_length: u32,
) -> i32 {
    let mut index1: i32;
    let mut max_offset: i32;
    let mut score: i32;
    let mut max_score: i32;
    let mut hsp_end: i32;
    let position_based: Boolean = sbp.psi_matrix.is_some() as Boolean;
    let pssm: &[ScoreRow] = if position_based != 0 { pssm_data(sbp) } else { &[] };

    if q_length <= HSP_MAX_WINDOW as u32 {
        max_offset = (q_start + q_length / 2) as i32;
        return max_offset;
    }

    hsp_end = (q_start + HSP_MAX_WINDOW as u32) as i32;
    let subject_var: &[u8] = &subject[s_start as usize..];
    /* of the residues at an offset in the query and as far from the start in the subject */
    let score_at = |index: i32| -> i32 {
        let residue = subject_var[(index - q_start as i32) as usize] as usize;
        if position_based == 0 {
            score_matrix(sbp).data[query[index as usize] as usize][residue]
        } else {
            pssm[index as usize][residue]
        }
    };
    score = 0;
    index1 = q_start as i32;
    while index1 < hsp_end {
        score += score_at(index1);
        index1 += 1;
    }
    max_score = score;
    max_offset = hsp_end - 1;
    hsp_end = (q_start + MIN(q_length, s_length)) as i32;
    index1 = (q_start + HSP_MAX_WINDOW as u32) as i32;
    while index1 < hsp_end {
        score -= score_at(index1 - HSP_MAX_WINDOW);
        score += score_at(index1);
        if score > max_score {
            max_score = score;
            max_offset = index1;
        }
        index1 += 1;
    }
    if max_score > 0 {
        max_offset -= HSP_MAX_WINDOW / 2;
    } else {
        max_offset = q_start as i32;
    }

    max_offset
}

pub fn s_compare_init_hs_ps_by_query_offset_score(h1: &BlastInitHSP, h2: &BlastInitHSP) -> i32 {
    if h1.ungapped().q_start < h2.ungapped().q_start {
        return -1;
    }
    if h1.ungapped().q_start > h2.ungapped().q_start {
        return 1;
    }

    if h1.ungapped().score < h2.ungapped().score {
        return 1;
    }
    if h1.ungapped().score > h2.ungapped().score {
        return -1;
    }

    0
}

/// Approximate gapped alignment score by chaining co-linear ungapped alignments.
/// The region between ungapped alignments is assumed to score at most
/// ungapped alignment cutoff and we assume presence of a gap between each pair
/// of ungapped alignments. If the approximate score plus the penalty for a
/// single gap, plus ungapped cutoff is smaller than gapped cutoff, the ugapped
/// alignments are dropped, because the gapped alignment is unlikely to generate
/// score above the gapped cutoff.
/// @param query_info Query data [in]
/// @param gap_align Structure holding various information and allocated
///        memory for the gapped alignment [in]
/// @param score_params Scoring parameters [in]
/// @param hit_params Hit saving parameters [in]
/// @param word_params Ungapped alignment parameters [in]
/// @param init_hitlist Ungapped alignments [in|out]
pub fn s_chaining_alignment(
    query_info: &BlastQueryInfo,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    hit_params: &BlastHitSavingParameters,
    word_params: &BlastInitialWordParameters,
    init_hitlist: &mut BlastInitHitList,
) -> i16 {
    let mut context: i32 = query_info.first_context;
    let mut i: i32 = 0;
    let mut k: i32;
    let Some(chaining) = &mut gap_align.chaining else {
        return -1;
    };
    let nodes = &mut chaining.nodes;
    /* penalty for a single gap */
    let gap_score: i32 = score_params.gap_open + score_params.gap_extend;

    /* sort ungapped HSPs by query position, we need to group ungapped
    alignments by context */
    let init_array = &mut init_hitlist.init_hsp_array;
    qsort_slice(init_array, s_compare_init_hs_ps_by_query_offset_score);

    while i < init_array.len() as i32 {
        let pctx: &BlastContextInfo;
        let num_nodes: i32;

        /* find context of the first ungapped alignment */
        while init_array[i as usize].offsets.qs().q_off
            > (query_info.contexts()[context as usize].query_offset
                + query_info.contexts()[context as usize].query_length) as u32
            && context <= query_info.last_context()
        {
            context += 1;
        }
        debug_assert!(context <= query_info.last_context());
        if context > query_info.last_context() {
            return -1;
        }
        pctx = &query_info.contexts()[context as usize];

        nodes.clear();
        nodes.push(BlastInitHSPNode {
            init_hsp: i as usize,
            best_score: init_array[i as usize].ungapped().score,
            next: None,
        });

        /* find remaining ungapped alignments from the same context */
        i += 1;
        while i < init_array.len() as i32
            && init_array[i as usize].offsets.qs().q_off
                < (pctx.query_offset + pctx.query_length) as u32
        {
            nodes.push(BlastInitHSPNode {
                init_hsp: i as usize,
                best_score: init_array[i as usize].ungapped().score,
                next: None,
            });
            i += 1;
        }
        num_nodes = nodes.len() as i32;

        /* process all ungapped alignments from query context: assess
        gapped score with a simplified dynamic programming */
        k = num_nodes - 1;
        while k >= 0 {
            let mut j: i32;
            let self_score: i32 = nodes[k as usize].best_score;
            j = k + 1;
            while j < num_nodes {
                let mut new_score: i32 = 0;

                let q_diff: i32 = init_array[nodes[j as usize].init_hsp].ungapped().q_start
                    - init_array[nodes[k as usize].init_hsp].ungapped().q_start
                    + init_array[nodes[k as usize].init_hsp].ungapped().length;
                let s_diff: i32 = init_array[nodes[j as usize].init_hsp].ungapped().s_start
                    - init_array[nodes[k as usize].init_hsp].ungapped().s_start
                    + init_array[nodes[k as usize].init_hsp].ungapped().length;

                debug_assert!(q_diff >= 0);

                /* use only colinear alignments */
                if s_diff < 0 {
                    j += 1;
                    continue;
                }

                new_score = self_score + nodes[j as usize].best_score;

                /* segment between ungapped alignments, assume a few matches
                that score less than ungapped alignment score cutoff */
                new_score += MIN(
                    MIN(q_diff, s_diff) * 3,
                    (&word_params.cutoffs)[context as usize].cutoff_score,
                );

                /* there must be at least one gap, because there are two
                ungapped segments */
                new_score -= MAX((q_diff - s_diff).abs(), 1) + score_params.gap_open;

                if new_score > nodes[k as usize].best_score {
                    nodes[k as usize].best_score = new_score;
                    nodes[k as usize].next = Some(j as usize);
                }
                j += 1;
            }
            k -= 1;
        }

        /* check whether to drop ungapped alignments */
        k = 0;
        while k < num_nodes {
            /* We assume that there must be at least one gap and additional
            score from gapped extension will not be smaller than ungapped
            alignment score cutoff (if there was a better scoring segment
            we would have seen it as another ungapped alignment). Note
            that this works for alignments with identity above 60% and may
            not work for very low percent identities. */
            if nodes[k as usize].best_score - gap_score
                + (&word_params.cutoffs)[context as usize].cutoff_score
                - 1
                < (&hit_params.cutoffs)[context as usize].cutoff_score
            {
                /* ungapped_data == NULL indicates removed init_hsp */
                init_array[nodes[k as usize].init_hsp].ungapped_data = None;
            }
            k += 1;
        }
    }

    /* Remove dropped initial HSPs */
    while init_array.last().is_some_and(|init_hsp| init_hsp.ungapped_data.is_none()) {
        init_array.pop();
    }
    k = 0;
    while k < init_array.len() as i32 - 1 {
        if init_array[k as usize].ungapped_data.is_none() {
            /* the last one comes here */
            init_array.swap_remove(k as usize);
            while init_array.len() as i32 - 1 > k && init_array[init_array.len() - 1].ungapped_data.is_none() {
                init_array.pop();
            }
        }
        k += 1;
    }

    /* initial HSPs must be sorted by score for the gapped alignment code */
    blast_init_hit_list_sort_by_score(init_hitlist);

    0
}

/// Performs gapped extension for all non-Mega BLAST programs, given
/// that ungapped extension has been done earlier.
/// Sorts initial HSPs by score (from ungapped extension);
/// Deletes HSPs that are included in already extended HSPs;
/// Performs gapped extension;
/// Saves HSPs into an HSP list.
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence block [in]
/// @param query_info Query information structure, containing offsets into
///                   the concatenated sequence [in]
/// @param subject The subject sequence block [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Options and parameters related to scoring [in]
/// @param ext_params Options and parameters related to extensions [in]
/// @param hit_params Options related to saving hits [in]
/// @param word_params Options related to ungapped alignments [in]
/// @param init_hitlist List of initial HSPs (offset pairs with additional
///        information from the ungapped alignment performed earlier) [in]
/// @param hsp_list_ptr Structure containing all saved HSPs [out]
/// @param gapped_stats Return statistics (not filled if NULL) [out]
/// @param fence_hit True is returned here if overrun is detected. [in]
pub fn blast_get_gapped_score(
    program_number: EBlastProgramType,
    query: Option<&BLAST_SequenceBlk>,
    query_info: &BlastQueryInfo,
    subject: Option<&BLAST_SequenceBlk>,
    gap_align: Option<&mut BlastGapAlignStruct>,
    score_params: Option<&BlastScoringParameters>,
    ext_params: Option<&BlastExtensionParameters>,
    hit_params: Option<&BlastHitSavingParameters>,
    word_params: &BlastInitialWordParameters,
    init_hitlist: Option<&mut BlastInitHitList>,
    hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    mut gapped_stats: Option<&mut BlastGappedStats>,
    mut fence_hit: Option<&mut Boolean>,
) -> i16 {
    let mut index: i32;
    let mut q_start: i32;
    let mut s_start: i32;
    let mut q_end: i32;
    let mut s_end: i32;
    let is_prot: Boolean;
    /* if allocated, restricted
    alignment option per query */
    /* empty if there is none */
    let mut restricted_align_array: Vec<Boolean> = Vec::new();
    let is_greedy: Boolean;
    let is_rpsblast: Boolean = blast_program_is_rps_blast(program_number);
    let mut max_offset: i32;
    let mut rps_cutoff_index: i32 = 0;
    let mut status: i16 = 0;
    let mut query_tmp = BLAST_SequenceBlk::default();
    let mut context: i32 = 0;
    let mut tree: BlastIntervalTree;
    let mut score: i32;
    /* Pointer to concatenated PSSMs in
    RPS-BLAST database */
    let mut rpsblast_pssms: Option<Shared<ScoreRow>> = None;
    /* fraction of the ordinary cutoff score
    used for approximate gapped alignment */
    let k_restricted_mult: f64 = 0.68;
    let mut redo_index: i32 = -1; /* these are used for recomputing alignmnets if the */
    let mut redo_query: i32 = -1; /* approximate alignment score is inconclusive */

    let (Some(query), Some(subject), Some(gap_align), Some(score_params), Some(ext_params), Some(hit_params), Some(init_hitlist)) =
        (query, subject, gap_align, score_params, ext_params, hit_params, init_hitlist)
    else {
        return 1;
    };
    let hit_options = hit_params.options;
    let k_hsp_num_max: i32 = blast_hsp_num_max(TRUE, &*hit_options);

    if init_hitlist.total() == 0 {
        return 0;
    }

    is_prot = (program_number != eBlastTypeBlastn
        && program_number != eBlastTypePhiBlastn
        && program_number != eBlastTypeMapping) as Boolean;
    is_greedy = ((*ext_params.options).e_prelim_gap_ext == eGreedyScoreOnly) as Boolean;

    /* Compute approximate gapped alignment scores by chaining ungapped
    alignments and drop ungapped alignments that score below the gapped cutoff */
    if (*ext_params.options).chaining != 0
        && is_prot != 0
        && (&(*score_params.options).matrix).as_deref() == Some(c"BLOSUM62")
    {
        /* Chaining has only been tested for protein searches with BLOSUM62. */
        status =
            s_chaining_alignment(query_info, gap_align, score_params, hit_params, word_params, init_hitlist);
        if status != 0 {
            return 1;
        }
    }

    /* turn on approximate gapped alignment if 1) the search
    specifies it, and 2) the first, highest-scoring ungapped
    alignment in init_hitlist scores below a reduced cutoff.
    The second condition is used to avoid computing approximate
    alignments that experiment shows are likely to be thrown
    away and recomputed optimally */
    if hit_params.restricted_align != 0 && (*score_params.options).is_ooframe == 0 {
        let mut found: Vec<Boolean> = vec![FALSE; ((*query_info).last_context() + 1) as usize];

        restricted_align_array = vec![
            FALSE;
            (blast_get_query_index_from_context((*query_info).last_context(), program_number) + 1) as usize
        ];

        /* find the first ungapped alignment for each query and determine
        whetherto use approximate gapped alignment for the query */
        for init_hsp in &init_hitlist.init_hsp_array {
            let mut contxt: i32; /* context */
            let mut query_index: i32 = -1;
            let q_off: i32;

            /* find query index */
            q_off = init_hsp.offsets.qs().q_off as i32;
            contxt = (*query_info).first_context;
            while contxt <= (*query_info).last_context() {
                if q_off >= (*query_info).contexts()[contxt as usize].query_offset
                    && q_off
                        < (*query_info).contexts()[contxt as usize].query_offset
                            + (*query_info).contexts()[contxt as usize].query_length
                {
                    query_index = blast_get_query_index_from_context(contxt, program_number);
                    break;
                }
                contxt += 1;
            }
            debug_assert!(query_index >= 0);

            /* if this is not the first initial hit for the query, disregard it */
            if found[query_index as usize] != 0 {
                continue;
            }

            found[query_index as usize] = TRUE;

            /* use approximate gapped alignment if the highest scoring ungapped
            alignment scores below the reduced cutoff */
            if init_hsp.ungapped_data.is_some()
                && init_hsp.ungapped().score
                    < (k_restricted_mult
                        * (&hit_params.cutoffs)[contxt as usize].cutoff_score as f64)
                        as i32
            {
                restricted_align_array[query_index as usize] = TRUE;
            } else {
                restricted_align_array[query_index as usize] = FALSE;
            }
        }
    }

    if is_rpsblast != 0 {
        rpsblast_pssms = Some(gap_align.sbp().lent_pssm());
        if program_number == eBlastTypeRpsBlast {
            rps_cutoff_index = (*subject).oid;
        } else {
            rps_cutoff_index =
                (*subject).oid * NUM_FRAMES + blast_frame_to_context((*subject).frame, program_number);
        }
    }

    debug_assert!(blast_init_hit_list_is_sorted_by_score(init_hitlist) != 0);

    let hsp_list = hsp_list_ptr.get_or_insert_with(|| blast_hsp_list_new(k_hsp_num_max));

    /* Initialize the interval tree with the maximum possible
    query and subject offsets. For query sequences this is always
    query->length, and for subject sequences it is subject->length
    except for out-of-frame tblastn. In that case, subject->length
    is the length of one strand of the subject sequence, but the
    subject offsets of each ungapped alignment are wrt all six subject
    frames concatenated together. Finally, add 1 to the maximum,
    to account for HSPs that include the end of a sequence */
    if blast_subject_is_translated(program_number) != 0 && (*score_params.options).is_ooframe != 0 {
        /* OOF search only supported for tblastn and blastx. (blastx
        does not have a translated subject, so can't get here.) */
        debug_assert!(program_number == eBlastTypeTblastn);

        tree =
            blast_interval_tree_init(0, (*query).length + 1, 0, 2 * ((*subject).length + CODON_LENGTH) + 1);
    } else {
        tree = blast_interval_tree_init(0, (*query).length + 1, 0, (*subject).length + 1);
    }

    let init_hsp_array = &init_hitlist.init_hsp_array;
    let mut found_high_score = vec![0i32; (*query_info).num_queries as usize];
    if hit_params.low_score.is_some() {
        for init_hsp in init_hsp_array {
            let query_index: i32 = blast_get_query_index_from_query_offset(
                init_hsp.offsets.qs().q_off as i32,
                program_number,
                &*query_info,
            );
            if init_hsp.ungapped().score
                > hit_params.low_score.as_ref().unwrap()[query_index as usize]
            {
                found_high_score[query_index as usize] = 1;
            }
        }
    }

    index = 0;
    while index < init_hsp_array.len() as i32 {
        let mut tmp_hsp: BlastHSP = BlastHSP::default();
        let mut query_index: i32 = 0;
        let mut restricted_alignment: Boolean = FALSE;

        /* make a local copy of the initial HSP */
        let mut init_hsp: BlastInitHSP = init_hsp_array[index as usize];

        s_adjust_hsp_offsets_and_get_query_data(
            &*query,
            query_info,
            &mut init_hsp,
            &mut query_tmp,
            &mut context,
        );

        query_index = blast_get_query_index_from_context(context, program_number);

        /* If redo_index > -1 and redo_query > -1, the main loop is recomputing
        gappaed alignments for a single query, becuase the approximate
        alignment score was inconclusive. This recomputing was triggered when
        index was equal to redo_index. Until index reaches redo_index again,
        skip all concatenated queries with index different from redo_query */
        if index < redo_index && query_index != redo_query {
            index += 1;
            continue;
        }

        if !restricted_align_array.is_empty() && restricted_align_array[query_index as usize] != 0 {
            restricted_alignment = TRUE;
        }

        if hit_params.low_score.is_some() {
            if found_high_score[query_index as usize] == 0 {
                index += 1;
                continue;
            }
        }

        if let Some(rpsblast_pssms) = &rpsblast_pssms {
            gap_align.sbp_mut().set_pssm_data(PositionScores::Lent(rpsblast_pssms
                .after((*query_info).contexts()[context as usize].query_offset as usize)));
        }

        if init_hsp.ungapped_data.is_none() {
            q_end = init_hsp.offsets.qs().q_off as i32;
            q_start = q_end;
            s_end = init_hsp.offsets.qs().s_off as i32;
            s_start = s_end;
            score = INT4_MIN;
        } else {
            q_start = init_hsp.ungapped().q_start;
            q_end = q_start + init_hsp.ungapped().length;
            s_start = init_hsp.ungapped().s_start;
            s_end = s_start + init_hsp.ungapped().length;
            score = init_hsp.ungapped().score;
        }

        tmp_hsp.score = score;
        tmp_hsp.context = context;
        tmp_hsp.query.offset = q_start;
        tmp_hsp.query.end = q_end;
        tmp_hsp.query.frame = (*query_info).contexts()[context as usize].frame as i16;
        tmp_hsp.subject.offset = s_start;
        tmp_hsp.subject.end = s_end;
        tmp_hsp.subject.frame = (*subject).frame;

        /* use priate interval tree when recomputing alignments */
        if blast_interval_tree_contains_hsp(
            &tree,
            &tmp_hsp,
            query_info,
            (*hit_options).min_diag_separation,
        ) == 0
        {
            let mut new_hsp: Option<Box<BlastHSP>> = None;
            let cutoff: i32;
            let mut restricted_cutoff: i32 = 0;

            if is_rpsblast != 0 {
                cutoff = (&hit_params.cutoffs)[rps_cutoff_index as usize].cutoff_score;
            } else {
                cutoff = (&hit_params.cutoffs)[context as usize].cutoff_score;
            }

            if restricted_alignment != 0 {
                restricted_cutoff = (k_restricted_mult * cutoff as f64) as i32;
            }

            if let Some(gapped_stats) = &mut gapped_stats {
                gapped_stats.extensions += 1;
            }

            if is_prot != 0 && (*score_params.options).is_ooframe == 0 {
                max_offset = blast_get_start_for_gapped_alignment(
                    &query_tmp.sequence,
                    &subject.sequence,
                    gap_align.sbp(),
                    init_hsp.ungapped().q_start as u32,
                    init_hsp.ungapped().length as u32,
                    init_hsp.ungapped().s_start as u32,
                    init_hsp.ungapped().length as u32,
                );
                init_hsp.offsets.qs_mut().s_off = init_hsp.offsets.qs().s_off.wrapping_add((max_offset as u32).wrapping_sub(init_hsp.offsets.qs().q_off));
                init_hsp.offsets.qs_mut().q_off = max_offset as u32;
            }

            if is_prot != 0 {
                status = s_blast_prot_gapped_alignment(
                    program_number,
                    &query_tmp,
                    &*subject,
                    Some(gap_align),
                    score_params,
                    &mut init_hsp,
                    restricted_alignment,
                    fence_hit.as_deref_mut(),
                );

                if restricted_alignment != 0
                    && gap_align.score < cutoff
                    && gap_align.score >= restricted_cutoff
                {
                    /* the alignment score is inconclusive; it may really be
                    low-scoring, or the approximate gapped alignment
                    could be highly suboptimal. Recomputing the alignment
                    would resolve the ambiguity, but when the final list of
                    HSPs contains a mix of approximate and exact gapped
                    alignments it's possible for a highly suboptimal
                    alignment to make it to the traceback phase, where
                    its start point is reused. We sidestep this problem
                    by throwing away all the previously computed gapped
                    alignments and recomputing them exactly. */
                    let mut new_hsp_list = blast_hsp_list_new(k_hsp_num_max);
                    debug_assert!(!restricted_align_array.is_empty());
                    restricted_align_array[query_index as usize] = FALSE;

                    blast_interval_tree_reset(&mut tree);

                    /* remove all HSPs computed for the current query */
                    for hsp2 in hsp_list.hsps_mut() {
                        let hsp2 = hsp2.take().unwrap();
                        let q_index2: i32 = blast_get_query_index_from_context(hsp2.context, program_number);

                        if q_index2 != query_index {
                            status = blast_interval_tree_add_hsp(&hsp2, &mut tree, query_info, eQueryAndSubject);
                            blast_hsp_list_save_hsp(&mut new_hsp_list, hsp2);
                        }
                    }
                    *hsp_list = new_hsp_list;

                    /* restart the loop over initial hits to recompute
                    alignments for the current query */
                    redo_index = index;
                    redo_query = query_index;
                    index = -1;
                    index += 1;
                    continue;
                }
            } else if is_greedy != 0 {
                if init_hsp.ungapped_data.is_some() {
                    init_hsp.offsets.qs_mut().q_off = (init_hsp.ungapped().q_start
                        + init_hsp.ungapped().length / 2)
                        as u32;
                    init_hsp.offsets.qs_mut().s_off = (init_hsp.ungapped().s_start
                        + init_hsp.ungapped().length / 2)
                        as u32;
                }
                status = blast_greedy_gapped_alignment(
                    &query_tmp.sequence,
                    &subject.sequence,
                    query_tmp.length,
                    (*subject).length,
                    gap_align,
                    score_params,
                    init_hsp.offsets.qs().q_off as i32,
                    init_hsp.offsets.qs().s_off as i32,
                    TRUE,
                    FALSE,
                    fence_hit.as_deref_mut(),
                );
                /* override the alignment start point with the estimate
                by the aligner of the best start point */
                init_hsp.offsets.qs_mut().q_off = gap_align.greedy_query_seed_start as u32;
                init_hsp.offsets.qs_mut().s_off = gap_align.greedy_subject_seed_start as u32;
            } else {
                /*  Assuming the ungapped alignment is long enough to
                contain an 8-letter seed of exact matches, start
                the gapped alignment inside the first byte of the
                seed that contains all matches. Note that even if
                the ungapped alignment is not long enough,
                s_BlastDynProgNtGappedAlignment will still round
                the start point up to the first 4-base boundary
                on the subject sequence */
                if s_end >= init_hsp.offsets.qs().s_off as i32 + 8 {
                    init_hsp.offsets.qs_mut().s_off += 3;
                    init_hsp.offsets.qs_mut().q_off += 3;
                }
                status = s_blast_dyn_prog_nt_gapped_alignment(
                    &query_tmp,
                    &*subject,
                    gap_align,
                    score_params,
                    &init_hsp,
                );
            }

            if status != 0 {
                if let Some(rpsblast_pssms) = rpsblast_pssms {
                    gap_align.sbp_mut().set_pssm_data(PositionScores::Lent(rpsblast_pssms));
                }
                return status;
            }

            if gap_align.score >= cutoff {
                let mut query_frame: i16 = 0;
                /* For mixed-frame search, the query frame is determined
                from the offset, not only from context. */
                if (*score_params.options).is_ooframe != 0 && program_number == eBlastTypeBlastx {
                    query_frame = (gap_align.query_start % CODON_LENGTH + 1) as i16;
                    if context % NUM_FRAMES >= CODON_LENGTH {
                        query_frame = -(query_frame as i32) as i16;
                    }
                } else {
                    query_frame = (*query_info).contexts()[context as usize].frame as i16;
                }

                status = blast_hsp_init(
                    gap_align.query_start,
                    gap_align.query_stop,
                    gap_align.subject_start,
                    gap_align.subject_stop,
                    init_hsp.offsets.qs().q_off as i32,
                    init_hsp.offsets.qs().s_off as i32,
                    context,
                    query_frame,
                    (*subject).frame,
                    gap_align.score,
                    Some(&mut gap_align.edit_script),
                    &mut new_hsp,
                );
                if status != 0 {
                    return status;
                }
                /* the original saves it first, and a full list may have freed it then */
                let new_hsp = new_hsp.unwrap();
                status = blast_interval_tree_add_hsp(&new_hsp, &mut tree, query_info, eQueryAndSubject);
                if status != 0 {
                    break;
                }
                status = blast_hsp_list_save_hsp(hsp_list, new_hsp);
                if status != 0 {
                    break;
                }
            } else {
                /* a greedy alignment may have traceback associated with it;
                free that traceback if the alignment will not be used */
                if is_greedy != 0 {
                    gap_align.edit_script = None;
                }
            }
        }
        index += 1;
    }

    if let Some(rpsblast_pssms) = rpsblast_pssms {
        gap_align.sbp_mut().set_pssm_data(PositionScores::Lent(rpsblast_pssms));
    }

    status
}

/// Out-of-frame gapped alignment wrapper function.
/// @param query Query sequence [in]
/// @param subject Subject sequence [in]
/// @param q_off Offset in query [in]
/// @param s_off Offset in subject [in]
/// @param private_q_start Extent of alignment in query [out]
/// @param private_s_start Extent of alignment in subject [out]
/// @param score_only Return score only, without traceback [in]
/// @param edit_block Structure to hold generated traceback [out]
/// @param gap_align Gapped alignment information and preallocated
///                  memory [in] [out]
/// @param score_params Scoring parameters [in]
/// @param psi_offset Starting position in PSI-BLAST matrix [in]
/// @param reversed Direction of the extension [in]
/// @param switch_seq Sequences need to be switched for blastx,
///                   but not for tblastn [in]
pub fn s_out_of_frame_semi_gapped_align_wrap(
    query: SubjectPart,
    subject: SubjectPart,
    q_off: i32,
    s_off: i32,
    private_q_start: &mut i32,
    private_s_start: &mut i32,
    edit_block: Option<&mut GapPrelimEditBlock>,
    gap_align: &mut BlastGapAlignStruct,
    score_params: &BlastScoringParameters,
    psi_offset: i32,
    reversed: Boolean,
    switch_seq: Boolean,
) -> i32 {
    if switch_seq != 0 {
        return s_out_of_frame_gapped_align(
            subject,
            query,
            s_off,
            q_off,
            private_s_start,
            private_q_start,
            edit_block,
            gap_align,
            score_params,
            psi_offset,
            reversed,
        );
    } else {
        return s_out_of_frame_gapped_align(
            query,
            subject,
            q_off,
            s_off,
            private_q_start,
            private_s_start,
            edit_block,
            gap_align,
            score_params,
            psi_offset,
            reversed,
        );
    }
}

/// Maximal subject length after which the offsets are adjusted to a
/// subsequence.
pub const MAX_SUBJECT_OFFSET: i32 = 90000;

/// Approximate upper bound on a number of gaps in an HSP, needed to determine
/// the length of the subject subsequence to be retrieved for alignment with
/// traceback.
pub const MAX_TOTAL_GAPS: i32 = 3000;

/// Adjusts range of subject sequence to be passed for gapped extension,
/// taking into account the length and starting position of the alignment in
/// query.
/// @param subject_offset_ptr Start of the subject range [out]
/// @param subject_length_ptr Length of the subject range [out]
/// @param query_offset Offset in query from which alignment starts [in]
/// @param query_length Length of the query sequence [in]
/// @param start_shift The offset by which the output range is shifted with
///                    respect to the full subject sequence [out]
pub extern "C-unwind" fn adjust_subject_range(
    subject_offset_ptr: &mut i32,
    subject_length_ptr: &mut i32,
    query_offset: i32,
    query_length: i32,
    start_shift: &mut i32,
) {
    let s_offset: i32;
    let subject_length: i32 = *subject_length_ptr;
    let max_extension_left: i32;
    let max_extension_right: i32;

    /* If subject sequence is not too long, leave everything as is */
    if subject_length < MAX_SUBJECT_OFFSET {
        *start_shift = 0;
        return;
    }

    s_offset = *subject_offset_ptr;
    /* Maximal extension length is the remaining length in the query, plus
    an estimate of a maximal total number of gaps. */
    max_extension_left = query_offset + MAX_TOTAL_GAPS;
    max_extension_right = query_length - query_offset + MAX_TOTAL_GAPS;

    if s_offset <= max_extension_left {
        *start_shift = 0;
    } else {
        *start_shift = s_offset - max_extension_left;
        *subject_offset_ptr = max_extension_left;
    }

    *subject_length_ptr = MIN(subject_length, s_offset + max_extension_right) - *start_shift;
}

/// Performs gapped extension for protein sequences, given two
/// sequence blocks, scoring and extension options, and an initial HSP
/// with information from the previously performed ungapped extension
/// @param program BLAST program [in]
/// @param query_blk The query sequence block [in]
/// @param subject_blk The subject sequence block [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param init_hsp The initial HSP information [in]
/// @param restricted_alignment If true and search is not out-of-frame,
///              use a faster approximate gapped alignment algorithm [in]
/// @param fence_hit If not NULL, pointer to a boolean that is set to
///                  TRUE if gapped extension reaches a neighborhood
///                  of the subject sequence that is not initialized [in][out]
pub fn s_blast_prot_gapped_alignment(
    program: EBlastProgramType,
    query_blk: &BLAST_SequenceBlk,
    subject_blk: &BLAST_SequenceBlk,
    gap_align: Option<&mut BlastGapAlignStruct>,
    score_params: &BlastScoringParameters,
    init_hsp: &mut BlastInitHSP,
    restricted_alignment: Boolean,
    mut fence_hit: Option<&mut Boolean>,
) -> i16 {
    let mut found_start: Boolean;
    let mut found_end: Boolean;
    let mut q_length: i32 = 0;
    let mut s_length: i32 = 0;
    let mut score_right: i32;
    let mut score_left: i32;
    let mut private_q_start: i32 = 0;
    let mut private_s_start: i32 = 0;
    let mut query: SubjectPart = SubjectPart::from(&[][..]);
    let mut subject: SubjectPart = SubjectPart::from(&[][..]);
    let mut switch_seq: Boolean = FALSE;
    /* the letters in frame; `query` and `subject` are for the mixed-frame sequences */
    let subject_letters: &[u8] = &subject_blk.sequence;
    let mut query_length: i32 = query_blk.length;
    let mut subject_length: i32 = subject_blk.length;
    let mut subject_shift: i32 = 0;
    let score_options = score_params.options;

    let Some(gap_align) = gap_align else {
        return -1;
    };
    /* they aren't used with a profile, and an RPS search doesn't have them */
    let position_based = gap_align.position_based != 0;
    let query_letters = |from: i32, to: i32| if position_based { &[] } else { &query_blk.sequence[from as usize..to as usize] };

    if (*score_options).is_ooframe != 0 {
        debug_assert!(program == eBlastTypeTblastn || program == eBlastTypeBlastx);

        q_length = init_hsp.offsets.qs().q_off as i32;
        /* For negative subject frames, make subject offset relative to the part
        of the mixed-frame sequence corresponding to the reverse strand. */
        if program == eBlastTypeTblastn && subject_blk.frame < 0 {
            init_hsp.offsets.qs_mut().s_off -= (subject_length + 1) as u32;
        }

        s_length = init_hsp.offsets.qs().s_off as i32;

        if program == eBlastTypeBlastx {
            subject = SubjectPart::from(&subject_blk.sequence[..]).shifted(s_length);
            query = SubjectPart::from(&query_blk.oof_sequence[..]).shifted(CODON_LENGTH + q_length);
            query_length -= CODON_LENGTH - 1;
            switch_seq = TRUE;
        } else if program == eBlastTypeTblastn {
            subject = SubjectPart::from(&subject_blk.oof_sequence[..]).shifted(CODON_LENGTH + s_length);
            query = SubjectPart::from(&query_blk.sequence[..]).shifted(q_length);
            subject_length -= CODON_LENGTH - 1;
        }
    } else {
        q_length = (init_hsp.offsets.qs().q_off + 1) as i32;
        s_length = (init_hsp.offsets.qs().s_off + 1) as i32;
    }

    adjust_subject_range(
        &mut s_length,
        &mut subject_length,
        q_length,
        query_length,
        &mut subject_shift,
    );

    found_start = FALSE;
    found_end = FALSE;

    /* Looking for "left" score */
    score_left = 0;
    if q_length != 0 && s_length != 0 {
        found_start = TRUE;
        if (*score_options).is_ooframe != 0 {
            score_left = s_out_of_frame_semi_gapped_align_wrap(
                query,
                subject,
                q_length,
                s_length,
                &mut private_q_start,
                &mut private_s_start,
                None,
                gap_align,
                score_params,
                q_length,
                TRUE,
                switch_seq,
            );
        } else {
            if restricted_alignment != 0 {
                score_left = s_restricted_gapped_align(
                    query_letters(0, q_length),
                    &subject_letters[subject_shift as usize..][..s_length as usize],
                    q_length,
                    s_length,
                    &mut private_q_start,
                    &mut private_s_start,
                    gap_align,
                    score_params,
                    init_hsp.offsets.qs().q_off as i32,
                    TRUE,
                );
            } else {
                score_left = blast_semi_gapped_align(
                    query_letters(0, q_length),
                    &subject_letters[subject_shift as usize..][..s_length as usize],
                    q_length,
                    s_length,
                    &mut private_q_start,
                    &mut private_s_start,
                    None,
                    gap_align,
                    score_params,
                    init_hsp.offsets.qs().q_off as i32,
                    FALSE,
                    TRUE,
                    fence_hit.as_deref_mut(),
                );
            }
        }
        gap_align.query_start = q_length - private_q_start;
        gap_align.subject_start = s_length - private_s_start + subject_shift;
    }

    score_right = 0;
    if q_length < query_length && s_length < subject_length {
        found_end = TRUE;
        if (*score_options).is_ooframe != 0 {
            let (mut query_stop, mut subject_stop) = (gap_align.query_stop, gap_align.subject_stop);
            score_right = s_out_of_frame_semi_gapped_align_wrap(
                query.shifted(-1),
                subject.shifted(-1),
                query_length - q_length + 1,
                subject_length - s_length + 1,
                &mut query_stop,
                &mut subject_stop,
                None,
                gap_align,
                score_params,
                q_length,
                FALSE,
                switch_seq,
            );
            (gap_align.query_stop, gap_align.subject_stop) = (query_stop, subject_stop);
            gap_align.query_stop += q_length;
            gap_align.subject_stop += s_length + subject_shift;
        } else {
            if restricted_alignment != 0 {
                let (mut query_stop, mut subject_stop) = (gap_align.query_stop, gap_align.subject_stop);
                score_right = s_restricted_gapped_align(
                    query_letters(q_length, query_length),
                    &subject_letters[init_hsp.offsets.qs().s_off as usize + 1..][..(subject_length - s_length) as usize],
                    query_length - q_length,
                    subject_length - s_length,
                    &mut query_stop,
                    &mut subject_stop,
                    gap_align,
                    score_params,
                    init_hsp.offsets.qs().q_off as i32,
                    FALSE,
                );
                (gap_align.query_stop, gap_align.subject_stop) = (query_stop, subject_stop);
            } else {
                let (mut query_stop, mut subject_stop) = (gap_align.query_stop, gap_align.subject_stop);
                score_right = blast_semi_gapped_align(
                    query_letters(q_length, query_length),
                    &subject_letters[init_hsp.offsets.qs().s_off as usize + 1..][..(subject_length - s_length) as usize],
                    query_length - q_length,
                    subject_length - s_length,
                    &mut query_stop,
                    &mut subject_stop,
                    None,
                    gap_align,
                    score_params,
                    init_hsp.offsets.qs().q_off as i32,
                    FALSE,
                    FALSE,
                    fence_hit.as_deref_mut(),
                );
                (gap_align.query_stop, gap_align.subject_stop) = (query_stop, subject_stop);
            }
            /* Make end offsets point to the byte after the end of the
            alignment */
            gap_align.query_stop =
                (gap_align.query_stop as u32 + (init_hsp.offsets.qs().q_off + 1)) as i32;
            gap_align.subject_stop =
                (gap_align.subject_stop as u32 + (init_hsp.offsets.qs().s_off + 1)) as i32;
        }
    }

    if found_start == FALSE {
        /* impossible for in-frame */
        gap_align.query_start = init_hsp.offsets.qs().q_off as i32;
        gap_align.subject_start = init_hsp.offsets.qs().s_off as i32;
    }
    if found_end == FALSE {
        /* impossible for out-of-frame */
        gap_align.query_stop = init_hsp.offsets.qs().q_off as i32;
        gap_align.subject_stop = init_hsp.offsets.qs().s_off as i32;
    }

    gap_align.score = score_right + score_left;

    0
}

/// Converts OOF traceback from a gapped alignment to a GapEditScript.
/// This function is for out-of-frame gapping.
/// @param rev_prelim_tback Traceback operations for left extension [in]
/// @param fwd_prelim_tback Traceback operations for right extension [in]
/// @param nucl_align_length Length of alignment on the translated
///                          nucleotide sequence [in]
/// @param edit_script_ptr The resulting edit block [out]
/// @return Always zero
pub fn s_blast_oof_traceback_to_gap_edit_script(
    rev_prelim_tback: &GapPrelimEditBlock,
    fwd_prelim_tback: &mut GapPrelimEditBlock,
    nucl_align_length: i32,
    edit_script_ptr: &mut Option<Box<GapEditScript>>,
) -> i16 {
    let mut e_script: Box<GapEditScript>;
    let mut last_op: EGapAlignOpType;
    let mut last_num: i32;
    let mut tmp_prelim_tback = GapPrelimEditBlock::default();
    let mut i: i32;
    let mut num_nuc: i32;
    let mut extra_needed: i32 = 0;

    /* prepend a substitution, since the input sequences were
    shifted prior to the OOF alignment */
    last_op = eGapAlignSub;
    last_num = 1;

    /* Propagate the extra substitution through the edit script. */
    for op in &rev_prelim_tback.edit_ops {
        let next_op: EGapAlignOpType = op.op_type;
        let next_num: i32 = op.num;

        if next_op == last_op {
            /* merge consecutive operations that are identical */
            last_num += next_num;
        } else if next_op == eGapAlignIns || next_op == eGapAlignDel {
            /* Propagating the initial extra substitution requires
            that edit operations which are not in-frame gaps must
            'flow through' an in-frame gap; the last non-gap
            operation before the gap will appear after the gap.
            This could mean either one or two edit blocks
            getting created */
            if last_num > 1 {
                gap_prelim_edit_block_add(&mut tmp_prelim_tback, last_op, last_num - 1);
            }
            gap_prelim_edit_block_add(&mut tmp_prelim_tback, next_op, next_num);
            last_num = 1; /* last_op unchanged; one 'orphan' now */
        } else {
            /* write out the last edit operation and
            move forward in the script */
            gap_prelim_edit_block_add(&mut tmp_prelim_tback, last_op, last_num);
            last_op = next_op;
            last_num = next_num;
        }
    }

    /* Handle the crossing over from the left extension to
    the right extension. Begin by writing out the final
    group of ops from the left extension, except for the
    one op that must be merged */
    last_num -= 1;
    if last_num > 0 {
        gap_prelim_edit_block_add(&mut tmp_prelim_tback, last_op, last_num);
    }

    if last_op != eGapAlignSub {
        /* the last traceback letter from the left extension must
        be folded into the right extension. */
        while let Some(new_script) = fwd_prelim_tback.edit_ops.last_mut() {
            if new_script.op_type == eGapAlignIns || new_script.op_type == eGapAlignDel {
                /* do not merge with in-frame gaps; just write out
                the gaps and 'flow through' the last op */
                gap_prelim_edit_block_add(&mut tmp_prelim_tback, new_script.op_type, new_script.num);
            } else {
                /* merge with the first letter of new_script */
                last_op = last_op.wrapping_add(new_script.op_type.wrapping_sub(eGapAlignSub));
                gap_prelim_edit_block_add(&mut tmp_prelim_tback, last_op, 1);

                /* borrow one letter from new_script to complete the
                merge, and skip new_script if it only had one letter */
                new_script.num -= 1;
                if new_script.num == 0 {
                    fwd_prelim_tback.edit_ops.pop();
                }
                break;
            }
            fwd_prelim_tback.edit_ops.pop();
        }
    }

    /* form the final edit block */
    e_script = blast_prelim_edit_block_to_gap_edit_script(&tmp_prelim_tback, fwd_prelim_tback).expect("the traceback is empty");

    /* postprocess the edit script */
    num_nuc = 0;
    i = 0;
    while i < e_script.size() {
        let mut total_actions: i32 = 0;
        /* Count the number of nucleotides in the next
        traceback operation and delete any traceback operations
        that would make the alignment too long. This check is
        not needed for in-frame alignment because the
        traceback is never changed after it is computed */
        last_op = e_script.op_type()[i as usize];

        if last_op == eGapAlignIns {
            last_op = eGapAlignSub;
        }

        total_actions = (last_op * e_script.num()[i as usize] as u32) as i32;

        if num_nuc + total_actions >= nucl_align_length {
            e_script.num_mut()[i as usize] =
                (((nucl_align_length - num_nuc) as u32 + last_op - 1) / last_op) as i32;
            break; /* We delete the rest of the script. */
        } else {
            num_nuc += total_actions;
        }
        i += 1;
    }
    e_script.truncate(MIN(i + 1, e_script.size()));
    /* If we broke out early then we truncate the edit script. */
    extra_needed = 0;
    i = 0;
    while i < e_script.size() {
        if e_script.op_type()[i as usize] % 3 != 0 && e_script.num()[i as usize] > 1 {
            extra_needed += e_script.num()[i as usize] - 1;
        }
        i += 1;
    }

    if extra_needed != 0 {
        let mut new_esp: Box<GapEditScript> = gap_edit_script_new(extra_needed + e_script.size()).expect("the size is above 0");
        let (op_type, num) = new_esp.arrays();
        let mut new_esp_i: i32 = 0;
        i = 0;
        while i < e_script.size() {
            /* Only one frame shift operation at a time is
            allowed in a single edit script element. */
            num[new_esp_i as usize] = e_script.num()[i as usize];
            op_type[new_esp_i as usize] = e_script.op_type()[i as usize];
            new_esp_i += 1;
            last_op = e_script.op_type()[i as usize];
            if last_op % 3 != 0 && e_script.num()[i as usize] > 1 {
                let num_ops: i32 = e_script.num()[i as usize];
                let mut esp_index: i32 = 0;
                num[(new_esp_i - 1) as usize] = 1;
                esp_index = 1;
                while esp_index < num_ops {
                    num[new_esp_i as usize] = 1;
                    op_type[new_esp_i as usize] = last_op;
                    new_esp_i += 1;
                    esp_index += 1;
                }
            }
            i += 1;
        }
        e_script = new_esp;
    }

    /* finally, add one to the size of any block of substitutions
    that follows a frame shift op */
    last_op = e_script.op_type()[0];
    i = 1;
    while i < e_script.size() {
        if e_script.op_type()[i as usize] == eGapAlignSub && last_op % 3 != 0 {
            e_script.num_mut()[i as usize] += 1;
        }

        last_op = e_script.op_type()[i as usize];
        i += 1;
    }

    *edit_script_ptr = Some(e_script);

    0
}

/// Perform a gapped alignment with traceback
/// @param program Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param gap_align The gapped alignment structure [in] [out]
/// @param score_params Scoring parameters [in]
/// @param q_start Offset in query where to start alignment [in]
/// @param s_start Offset in subject where to start alignment [in]
/// @param query_length Maximal allowed extension in query [in]
/// @param subject_length Maximal allowed extension in subject [in]
/// @param fence_hit True is returned here if overrun is detected. [in]
pub fn blast_gapped_alignment_with_traceback(
    program: EBlastProgramType,
    query: SubjectPart,
    subject: SubjectPart,
    gap_align: Option<&mut BlastGapAlignStruct>,
    score_params: &BlastScoringParameters,
    q_start: i32,
    s_start: i32,
    query_length: i32,
    subject_length: i32,
    mut fence_hit: Option<&mut Boolean>,
) -> i16 {
    let mut found_end: Boolean;
    let mut score_right: i32;
    let mut score_left: i32;
    let mut private_q_length: i32 = 0;
    let mut private_s_length: i32 = 0;
    let mut q_length: i32;
    let mut s_length: i32;
    let is_ooframe: Boolean = (*score_params.options).is_ooframe;
    let mut status: i16 = 0;
    let mut switch_seq: Boolean = FALSE;

    let Some(gap_align) = gap_align else {
        return -1;
    };

    /* they aren't used with a profile, and an RPS search doesn't have them */
    let position_based = gap_align.position_based != 0;
    let query_letters = |from: i32, to: i32| if position_based { &[] } else { query.part(from, to) };

    gap_prelim_edit_block_reset(&mut gap_align.fwd_prelim_tback);
    gap_prelim_edit_block_reset(&mut gap_align.rev_prelim_tback);

    found_end = FALSE;

    q_length = query_length;
    s_length = subject_length;
    if is_ooframe != 0 {
        /* The mixed frame sequence is shifted to the 3rd position, so its
        maximal available length for extension is less by 2 than its
        total length. */
        switch_seq = (program == eBlastTypeBlastx) as Boolean;
        if switch_seq != 0 {
            q_length -= CODON_LENGTH - 1;
        } else {
            s_length -= CODON_LENGTH - 1;
        }
    }

    score_left = 0;

    if is_ooframe != 0 {
        /* NB: Left extension does not include starting point corresponding
        to the offset pair; the right extension does. */
        let mut prelim_tback = core::mem::take(&mut gap_align.rev_prelim_tback);
        score_left = s_out_of_frame_semi_gapped_align_wrap(
            query.shifted(q_start),
            subject.shifted(s_start),
            q_start,
            s_start,
            &mut private_q_length,
            &mut private_s_length,
            Some(&mut prelim_tback),
            gap_align,
            score_params,
            q_start,
            TRUE,
            switch_seq,
        );
        gap_align.rev_prelim_tback = prelim_tback;
        gap_align.query_start = q_start - private_q_length;
        gap_align.subject_start = s_start - private_s_length;
    } else {
        /* NB: The left extension includes the starting point
        [q_start,s_start]; the right extension does not. */
        // <AG> score_left =
        //    Blast_SemiGappedAlign(query, subject, q_start+1, s_start+1,
        //       &private_q_length, &private_s_length, FALSE, rev_prelim_tback,
        //       gap_align, score_params, q_start, FALSE, TRUE,
        //       fence_hit);
        /*reversed*/
        /*reverse_sequence*/
        let mut prelim_tback = core::mem::take(&mut gap_align.rev_prelim_tback);
        score_left = align_ex(
            query_letters(0, q_start + 1),
            subject.part(0, s_start + 1),
            subject.get(-1),
            q_start + 1,
            s_start + 1,
            &mut private_q_length,
            &mut private_s_length,
            &mut prelim_tback,
            gap_align,
            score_params,
            q_start,
            FALSE,
            TRUE,
            fence_hit.as_deref_mut(),
        );
        gap_align.rev_prelim_tback = prelim_tback;

        gap_align.query_start = q_start - private_q_length + 1;
        gap_align.subject_start = s_start - private_s_length + 1;
    }

    score_right = 0;

    if !(fence_hit.as_deref().is_some_and(|hit| *hit != 0)) && q_start < q_length && s_start < s_length {
        found_end = TRUE;
        if is_ooframe != 0 {
            let mut prelim_tback = core::mem::take(&mut gap_align.fwd_prelim_tback);
            score_right = s_out_of_frame_semi_gapped_align_wrap(
                query.shifted(q_start - 1),
                subject.shifted(s_start - 1),
                q_length - q_start,
                s_length - s_start,
                &mut private_q_length,
                &mut private_s_length,
                Some(&mut prelim_tback),
                gap_align,
                score_params,
                q_start,
                FALSE,
                switch_seq,
            );
            gap_align.fwd_prelim_tback = prelim_tback;
        } else {
            // <AG> score_right =
            //    Blast_SemiGappedAlign(query+q_start, subject+s_start,
            //       q_length-q_start-1, s_length-s_start-1, &private_q_length,
            //       &private_s_length, FALSE, fwd_prelim_tback, gap_align,
            //       score_params, q_start, FALSE, FALSE,
            //       fence_hit);
            let mut prelim_tback = core::mem::take(&mut gap_align.fwd_prelim_tback);
            score_right = align_ex(
                query_letters(q_start + 1, q_length),
                subject.part(s_start + 1, s_length),
                subject.get(s_length),
                q_length - q_start - 1,
                s_length - s_start - 1,
                &mut private_q_length,
                &mut private_s_length,
                &mut prelim_tback,
                gap_align,
                score_params,
                q_start,
                FALSE,
                FALSE,
                fence_hit.as_deref_mut(),
            );
            gap_align.fwd_prelim_tback = prelim_tback;
        }

        gap_align.query_stop = q_start + private_q_length + 1;
        gap_align.subject_stop = s_start + private_s_length + 1;
    }

    if found_end == FALSE {
        gap_align.query_stop = q_start - 1;
        gap_align.subject_stop = s_start - 1;
    }

    if is_ooframe != 0 {
        let nucl_align_length: i32;
        if program == eBlastTypeBlastx {
            nucl_align_length = gap_align.query_stop - gap_align.query_start;
        } else {
            nucl_align_length = gap_align.subject_stop - gap_align.subject_start;
        }
        status = s_blast_oof_traceback_to_gap_edit_script(
            &gap_align.rev_prelim_tback,
            &mut gap_align.fwd_prelim_tback,
            nucl_align_length,
            &mut gap_align.edit_script,
        );
    } else {
        let mut esp: Option<Box<GapEditScript>> =
            blast_prelim_edit_block_to_gap_edit_script(&gap_align.rev_prelim_tback, &gap_align.fwd_prelim_tback);

        /* rarely (typically when the scoring system changes between
        the score-only and traceback stages, as happens with
        composition-based statistics) it is possible to compute an
        optimal alignment with a leading or trailing gap. Prune
        these unneeded gaps here and update the score and
        alignment boundaries */
        if let Some(esp) = &mut esp {
            while let (Some(&op_type), Some(&num)) = (esp.op_type().first(), esp.num().first())
                && op_type != eGapAlignSub
            {
                score_left += score_params.gap_open + num * score_params.gap_extend;

                if op_type == eGapAlignDel {
                    gap_align.subject_start += num;
                } else {
                    gap_align.query_start += num;
                }

                esp.remove_first(1);
            }
            while let (Some(&op_type), Some(&num)) = (esp.op_type().last(), esp.num().last())
                && op_type != eGapAlignSub
            {
                score_right += score_params.gap_open + num * score_params.gap_extend;

                if op_type == eGapAlignDel {
                    gap_align.subject_stop -= num;
                } else {
                    gap_align.query_stop -= num;
                }

                esp.truncate(esp.size() - 1);
            }
        }
        gap_align.edit_script = esp;
    }

    gap_align.score = score_right + score_left;
    status
}

/// Convert initial HSP list to an HSP list: to be used in ungapped search.
/// Ungapped data must be available in the initial HSP list for this function
/// to work.
/// @param init_hitlist List of initial HSPs with ungapped extension
///                     information [in]
/// @param query_info Query information structure, containing offsets into
///                   the concatenated queries/strands/frames [in]
/// @param subject Subject sequence block containing frame information [in]
/// @param hit_options Hit saving options [in]
/// @param hsp_list_ptr HSPs in the final form [out]
pub fn blast_get_ungapped_hsp_list(
    init_hitlist: Option<&mut BlastInitHitList>,
    query_info: &BlastQueryInfo,
    subject: &BLAST_SequenceBlk,
    hit_options: &BlastHitSavingOptions,
    hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
) -> i16 {
    let k_hsp_num_max: i32 = blast_hsp_num_max(FALSE, hit_options);

    let Some(init_hitlist) = init_hitlist else {
        if let Some(hsp_list) = hsp_list_ptr {
            hsp_list.hsps_mut().fill_with(|| None);
            hsp_list.hspcnt = 0;
        }
        return 0;
    };

    for init_hsp in &mut init_hitlist.init_hsp_array {
        let mut new_hsp: Option<Box<BlastHSP>> = None;
        let mut context: i32 = 0;
        if init_hsp.ungapped_data.is_none() {
            continue;
        }

        /* The BlastHSPList structure can be allocated and passed from outside */
        let hsp_list = hsp_list_ptr.get_or_insert_with(|| blast_hsp_list_new(k_hsp_num_max));
        /* Adjust the initial HSP's coordinates in case of concatenated
        multiple queries/strands/frames */
        context = s_get_ungapped_hsp_context(query_info, init_hsp);
        s_adjust_initial_hsp_offsets(
            init_hsp,
            (*query_info).contexts()[context as usize].query_offset,
        );
        let ungapped_data = init_hsp.ungapped();
        blast_hsp_init(
            ungapped_data.q_start,
            ungapped_data.length + ungapped_data.q_start,
            ungapped_data.s_start,
            ungapped_data.length + ungapped_data.s_start,
            init_hsp.offsets.qs().q_off as i32,
            init_hsp.offsets.qs().s_off as i32,
            context,
            (*query_info).contexts()[context as usize].frame as i16,
            subject.frame,
            ungapped_data.score,
            None,
            &mut new_hsp,
        );
        blast_hsp_list_save_hsp(hsp_list, new_hsp.unwrap());
    }

    /* Sort the HSP array by score */
    blast_hsp_list_sort_by_score(hsp_list_ptr.as_deref_mut());

    0
}
