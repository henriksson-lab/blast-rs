//! Port of `include/algo/blast/core/blast_sw.h` and `src/algo/blast/core/blast_sw.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_stat::ScoreRows;
use crate::algo::blast::core::c_array::Shared;
use crate::algo::blast::core::blast_stat::{PositionScores, ScoreRow, pssm_data, score_matrix};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, NUM_FRAMES};
use crate::algo::blast::core::blast_diagnostics::BlastGappedStats;
use crate::algo::blast::core::blast_extend::BlastInitHitList;
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, BlastGapDP};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, blast_hsp_adjust_subject_offset, blast_hsp_init, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_num_max, blast_hsp_test_identity_and_length};
use crate::algo::blast::core::blast_options::{BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_rps_blast, eBlastTypeBlastn, eBlastTypeMapping, eBlastTypePhiBlastn, eBlastTypeRpsTblastn};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo};
use crate::algo::blast::core::blast_util::{NCBI2NA_UNPACK_BASE, blast_frame_to_context};
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_edit_script_new, gap_prelim_edit_block_add, gap_prelim_edit_block_reset};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, TRUE};

// ===== src/algo/blast/core/blast_sw.c =====

/// Compute the score of the best local alignment between
///  two protein sequences. When using Smith-Waterman, the vast
///  majority of the runtime is tied up in this routine.
/// @param A The first sequence [in]
/// @param a_size Length of the first sequence [in]
/// @param B The second sequence [in]
/// @param b_size Length of the second sequence [in]
/// @param gap_open Gap open penalty [in]
/// @param gap_extend Gap extension penalty [in]
/// @param gap_align Auxiliary data for gapped alignment
///             (used for score matrix info) [in]
/// @return The score of the best local alignment between A and B
pub unsafe extern "C-unwind" fn s_smith_waterman_score_only(
    mut a: *const u8,
    mut a_size: i32,
    mut b: *const u8,
    mut b_size: i32,
    gap_open: i32,
    gap_extend: i32,
    gap_align: &mut BlastGapAlignStruct,
) -> i32 {
    let mut i: i32;
    let mut j: i32;
    let matrix: &[ScoreRow];
    let mut matrix_row: &ScoreRow;

    let mut final_best_score: i32;
    let mut best_score: i32;
    let mut insert_score: i32;
    let mut row_score: i32;
    let scores: *mut BlastGapDP;

    let is_pssm: Boolean = gap_align.position_based;
    let gap_open_extend: i32 = gap_open + gap_extend;

    /* choose the score matrix */
    if is_pssm != 0 {
        matrix = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
    } else {
        /* for square score matrices, assume the matrix
        is symmetric. This means that A and B can be
        switched without changing the score, and this
        saves memory if one sequence is large but the
        other is not */
        if a_size < b_size {
            {
                let tmp: *const u8 = a;
                a = b;
                b = tmp;
            }
            {
                let tmp: i32 = a_size;
                a_size = b_size;
                b_size = tmp;
            }
        }
        matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
    }

    /* allocate space for scratch structures */
    let dp_mem = &mut gap_align.dp_mem;
    if b_size + 1 > dp_mem.len() as i32 {
        *dp_mem = vec![BlastGapDP::default(); MAX(b_size + 100, 2 * dp_mem.len() as i32) as usize];
    }
    dp_mem[..(b_size + 1) as usize].fill(BlastGapDP::default());
    scores = dp_mem.as_mut_ptr();
    final_best_score = 0;

    i = 1;
    while i <= a_size {
        if is_pssm != 0 {
            matrix_row = matrix.row((i - 1) as usize);
        } else {
            matrix_row = matrix.row(*a.offset((i - 1) as isize) as usize);
        }

        insert_score = 0;
        row_score = 0;

        j = 1;
        while j <= b_size {
            /* score of best alignment ending at (i,j) with gap in B */
            best_score = (*scores.offset(j as isize)).best_gap - gap_extend;
            if (*scores.offset(j as isize)).best - gap_open_extend > best_score {
                best_score = (*scores.offset(j as isize)).best - gap_open_extend;
            }
            (*scores.offset(j as isize)).best_gap = best_score;

            /* score of best alignment ending at (i,j) with gap in A */
            best_score = insert_score - gap_extend;
            if row_score - gap_open_extend > best_score {
                best_score = row_score - gap_open_extend;
            }
            insert_score = best_score;

            /* score of best alignment ending at (i,j) */
            best_score = MAX(
                (*scores.offset((j - 1) as isize)).best
                    + *matrix_row.get_unchecked(*b.offset((j - 1) as isize) as usize),
                0,
            );
            if insert_score > best_score {
                best_score = insert_score;
            }
            if (*scores.offset(j as isize)).best_gap > best_score {
                best_score = (*scores.offset(j as isize)).best_gap;
            }

            if best_score > final_best_score {
                final_best_score = best_score;
            }

            (*scores.offset((j - 1) as isize)).best = row_score;
            row_score = best_score;
            j += 1;
        }

        (*scores.offset((j - 1) as isize)).best = row_score;
        i += 1;
    }

    final_best_score
}

/// Compute the score of the best local alignment between
///  two nucleotide sequences. One of the sequences must be in
///  packed format. For nucleotide Smith-Waterman, the vast
///  majority of the runtime is tied up in this routine.
/// @param B The first sequence (must be in ncbi2na format) [in]
/// @param b_size Length of the first sequence [in]
/// @param A The second sequence [in]
/// @param a_size Length of the second sequence [in]
/// @param gap_open Gap open penalty [in]
/// @param gap_extend Gap extension penalty [in]
/// @param gap_align Auxiliary data for gapped alignment
///             (used for score matrix info) [in]
/// @return The score of the best local alignment between A and B
pub unsafe extern "C-unwind" fn s_nucl_smith_waterman(
    b: *const u8,
    b_size: i32,
    a: *const u8,
    a_size: i32,
    gap_open: i32,
    gap_extend: i32,
    gap_align: &mut BlastGapAlignStruct,
) -> i32 {
    let mut i: i32;
    let mut j: i32;
    let matrix: &[ScoreRow];
    let mut matrix_row: &ScoreRow;

    let mut final_best_score: i32;
    let mut best_score: i32;
    let mut insert_score: i32;
    let mut row_score: i32;
    let scores: *mut BlastGapDP;

    let gap_open_extend: i32 = gap_open + gap_extend;

    /* position-specific scoring is not allowed, because
    the loops below assume the score matrix is symmetric */
    matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;

    let dp_mem = &mut gap_align.dp_mem;
    if a_size + 1 > dp_mem.len() as i32 {
        *dp_mem = vec![BlastGapDP::default(); MAX(a_size + 100, 2 * dp_mem.len() as i32) as usize];
    }
    dp_mem[..(a_size + 1) as usize].fill(BlastGapDP::default());
    scores = dp_mem.as_mut_ptr();
    final_best_score = 0;

    i = 1;
    while i <= b_size {
        /* The only real difference between this routine
        and its unpacked counterpart is the choice of
        score matrix row in the outer loop */
        let base_pair: i32 = NCBI2NA_UNPACK_BASE(*b.offset(((i - 1) / 4) as isize) as i32, 3 - (i - 1) % 4);
        matrix_row = matrix.row(base_pair as usize);
        insert_score = 0;
        row_score = 0;

        j = 1;
        while j <= a_size {
            /* score of best alignment ending at (i,j) with gap in A */
            best_score = (*scores.offset(j as isize)).best_gap - gap_extend;
            if (*scores.offset(j as isize)).best - gap_open_extend > best_score {
                best_score = (*scores.offset(j as isize)).best - gap_open_extend;
            }
            (*scores.offset(j as isize)).best_gap = best_score;

            /* score of best alignment ending at (i,j) with gap in B */
            best_score = insert_score - gap_extend;
            if row_score - gap_open_extend > best_score {
                best_score = row_score - gap_open_extend;
            }
            insert_score = best_score;

            /* score of best alignment ending at (i,j) */
            best_score = MAX(
                (*scores.offset((j - 1) as isize)).best
                    + *matrix_row.get_unchecked(*a.offset((j - 1) as isize) as usize),
                0,
            );
            if insert_score > best_score {
                best_score = insert_score;
            }
            if (*scores.offset(j as isize)).best_gap > best_score {
                best_score = (*scores.offset(j as isize)).best_gap;
            }

            if best_score > final_best_score {
                final_best_score = best_score;
            }

            (*scores.offset((j - 1) as isize)).best = row_score;
            row_score = best_score;
            j += 1;
        }

        (*scores.offset((j - 1) as isize)).best = row_score;
        i += 1;
    }

    final_best_score
}

/// Substitution
pub const EDIT_SUB: i32 = eGapAlignSub as i32;
/// Deletion
pub const EDIT_GAP_IN_A: i32 = eGapAlignDel as i32;
/// Insertion
pub const EDIT_GAP_IN_B: i32 = eGapAlignIns as i32;
/// Mask for edit script operations
pub const EDIT_OP_MASK: i32 = 0x07;
/// open a gap in A
pub const EDIT_START_GAP_A: i32 = 0x10;
/// open a gap in B
pub const EDIT_START_GAP_B: i32 = 0x20;

/// Generate the traceback for a single local alignment
///  between two (unpacked) sequences, then create an HSP
///  for the alignment and add to a list of such HSPs
/// @param program_number Blast program requesting traceback [in]
/// @param trace 2-D array of edit actions, size (a_size+1) x (b_size+1) [in]
/// @param A The first sequence [in]
/// @param B The second sequence [in]
/// @param b_size Length of the second sequence [in]
/// @param gap_open Gap open penalty [in]
/// @param gap_extend Gap extension penalty [in]
/// @param gap_align Auxiliary data for gapped alignment
///             (used for score matrix info) [in]
/// @param a_end The alignment end offset on A (plus one) [in]
/// @param b_end The alignment end offset on B (plus one) [in]
/// @param best_score Score of the alignment [in]
/// @param hsp_list Collection of alignments found so far [in][out]
/// @param swapped TRUE if A and B were swapped before the alignment
///               was found [in]
/// @param template_hsp Placeholder alignment, used only to
///               determine contexts and frames [in]
/// @param score_options Structure containing gap penalties [in]
/// @param hit_options Structure used for percent identity calculation [in]
/// @param start_shift Bias to be applied to subject offsets [in]
pub unsafe extern "C-unwind" fn s_get_traceback(
    program_number: EBlastProgramType,
    trace: *const u8,
    mut a: *const u8,
    mut b: *const u8,
    b_size: i32,
    gap_open: i32,
    gap_extend: i32,
    gap_align: &mut BlastGapAlignStruct,
    mut a_end: i32,
    mut b_end: i32,
    best_score: i32,
    hsp_list: &mut BlastHSPList,
    swapped: Boolean,
    template_hsp: &BlastHSP,
    score_options: &BlastScoringOptions,
    hit_options: &BlastHitSavingOptions,
    start_shift: i32,
) {
    let mut i: i32;
    let mut j: i32;
    let mut script: u8;
    let mut next_action: u8;
    let mut traceback_row: *const u8;
    let mut a_start: i32;
    let mut b_start: i32;
    let matrix: &[ScoreRow];
    let mut curr_score: i32 = -best_score;
    let is_pssm: Boolean = gap_align.position_based;
    let prelim_tback = &mut gap_align.fwd_prelim_tback;
    let mut new_hsp: Option<Box<BlastHSP>> = None;

    i = a_end;
    j = b_end;
    traceback_row = trace.offset((i * (b_size + 1)) as isize);
    script = (*traceback_row.offset(j as isize) as i32 & EDIT_OP_MASK) as u8;
    gap_prelim_edit_block_reset(prelim_tback);

    if is_pssm != 0 {
        matrix = pssm_data(gap_align.sbp.as_deref().expect("there is scoring information"));
    } else {
        matrix = &score_matrix(gap_align.sbp.as_deref().expect("there is scoring information")).data;
    }

    /* Only the start point of the alignment is unknown, but
    there was no bookkeeping performed to remember where the
    start point is located. We know the list of traceback
    actions backwards from (i,j) and know the score of the
    alignment, so the start point will be the offset pair where
    the score becomes zero after edit operations are applied */
    while curr_score != 0 {
        next_action = *traceback_row.offset(j as isize);
        gap_prelim_edit_block_add(prelim_tback, script as EGapAlignOpType, 1);

        match script as i32 {
            EDIT_SUB => {
                if is_pssm != 0 {
                    curr_score +=
                        matrix.at((i - 1) as usize, *b.offset((j - 1) as isize) as usize);
                } else {
                    curr_score += matrix.at(*a.offset((i - 1) as isize) as usize, *b.offset((j - 1) as isize) as usize);
                }

                i -= 1;
                j -= 1;
                traceback_row = traceback_row.wrapping_offset(-((b_size + 1) as isize));
                script = (*traceback_row.offset(j as isize) as i32 & EDIT_OP_MASK) as u8;
            }
            EDIT_GAP_IN_A => {
                j -= 1;
                if next_action as i32 & EDIT_START_GAP_A != 0 {
                    script = (*traceback_row.offset(j as isize) as i32 & EDIT_OP_MASK) as u8;
                    curr_score -= gap_open;
                }
                curr_score -= gap_extend;
            }
            EDIT_GAP_IN_B => {
                i -= 1;
                traceback_row = traceback_row.wrapping_offset(-((b_size + 1) as isize));
                if next_action as i32 & EDIT_START_GAP_B != 0 {
                    script = (*traceback_row.offset(j as isize) as i32 & EDIT_OP_MASK) as u8;
                    curr_score -= gap_open;
                }
                curr_score -= gap_extend;
            }
            _ => {}
        }
    }

    /* found the start point. Now create the final (reversed)
    edit script; if A and B were swapped before calling
    this routine, swap them back */
    a_start = i;
    b_start = j;
    let mut final_tback: Option<Box<GapEditScript>> = gap_edit_script_new(prelim_tback.edit_ops.len() as i32);
    let (op_type, num) = final_tback.as_mut().map_or((&mut [][..], &mut [][..]), |script| script.arrays());
    j = 0;
    for p in prelim_tback.edit_ops.iter().rev() {
        num[j as usize] = p.num;
        op_type[j as usize] = p.op_type;
        if swapped != 0 {
            if p.op_type == eGapAlignIns {
                op_type[j as usize] = eGapAlignDel;
            } else if p.op_type == eGapAlignDel {
                op_type[j as usize] = eGapAlignIns;
            }
        }
        j += 1;
    }

    if swapped != 0 {
        {
            let tmp: *const u8 = a;
            a = b;
            b = tmp;
        }
        {
            let tmp: i32 = a_start;
            a_start = b_start;
            b_start = tmp;
        }
        {
            let tmp: i32 = a_end;
            a_end = b_end;
            b_end = tmp;
        }
    }

    /* construct an HSP, verify it meets length and percent
    identity criteria, and save it */
    blast_hsp_init(
        a_start,
        a_end,
        b_start,
        b_end,
        a_start,
        b_start,
        template_hsp.context,
        template_hsp.query.frame,
        template_hsp.subject.frame,
        best_score,
        Some(&mut final_tback),
        &mut new_hsp,
    );
    let mut new_hsp = new_hsp.unwrap();

    if blast_hsp_test_identity_and_length(program_number, &mut new_hsp, a, b, score_options, hit_options) != 0 {
        drop(new_hsp);
    } else {
        blast_hsp_adjust_subject_offset(&mut new_hsp, start_shift);
        blast_hsp_list_save_hsp(hsp_list, new_hsp);
    }
}

/// Auxiliary structures for Smith-Waterman alignment
///  with traceback
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct BlastGapSW {
    /// Score of best alignment at this position
    pub best: i32,
    /// Score of best alignment at this position that
    /// ends in a gap
    pub best_gap: i32,
    /// The highest score that the alignment at this
    /// position has previously achieved
    pub path_score: i32,
    /// Offset (plus one) on the first sequence where
    /// path_score occurs
    pub path_stop_i: i32,
    /// Offset (plus one) on the second sequence where
    /// path_score occurs
    pub path_stop_j: i32,
}

/// See blast_sw.h for details
pub unsafe extern "C-unwind" fn smith_waterman_score_with_traceback(
    program_number: EBlastProgramType,
    mut a: *const u8,
    mut a_size: i32,
    mut b: *const u8,
    mut b_size: i32,
    template_hsp: &BlastHSP,
    hsp_list: &mut BlastHSPList,
    score_params: &BlastScoringParameters,
    hit_params: &BlastHitSavingParameters,
    gap_align: &mut BlastGapAlignStruct,
    start_shift: i32,
    cutoff: i32,
) {
    let mut i: i32;
    let mut j: i32;
    let mut matrix_row: ScoreRow; /* a copy, as the traceback changes `gap_align` */
    let mut swapped: Boolean = FALSE;

    let mut best_score: i32;
    let mut insert_score: i32;
    let mut row_score: i32;
    let mut row_path_score: i32;
    let mut row_path_stop_i: i32;
    let mut row_path_stop_j: i32;
    let mut new_path_score: i32;
    let mut new_path_stop_i: i32;
    let mut new_path_stop_j: i32;
    let scores: *mut BlastGapSW;

    let is_pssm: Boolean = gap_align.position_based;
    let gap_open: i32 = score_params.gap_open;
    let gap_extend: i32 = score_params.gap_extend;
    let gap_open_extend: i32 = gap_open + gap_extend;

    let traceback_array: *mut u8;
    let mut traceback_row: *mut u8;
    let mut script: u8;

    /* choose the score matrix */
    if is_pssm == 0 {
        /* for square score matrices, assume the matrix
        is symmetric. This means that A and B can be
        switched without changing the score, and this
        saves memory if one sequence is large but the
        other is not */
        if a_size < b_size {
            swapped = TRUE;
            {
                let tmp: *const u8 = a;
                a = b;
                b = tmp;
            }
            {
                let tmp: i32 = a_size;
                a_size = b_size;
                b_size = tmp;
            }
        }
    }

    /* allocate space for scratch structures */
    let mut score_row = vec![BlastGapSW::default(); (b_size + 1) as usize];
    let mut traceback_rows = vec![0u8; ((a_size + 1) * (b_size + 1)) as usize];
    scores = score_row.as_mut_ptr();
    traceback_array = traceback_rows.as_mut_ptr();
    traceback_row = traceback_array;
    i = 0;
    while i <= b_size {
        *traceback_row.offset(i as isize) = EDIT_GAP_IN_A as u8;
        i += 1;
    }
    traceback_row = traceback_row.offset((b_size + 1) as isize);

    i = 1;
    while i <= a_size {
        if is_pssm != 0 {
            matrix_row = *pssm_data(gap_align.sbp()).row((i - 1) as usize);
        } else {
            matrix_row = *score_matrix(gap_align.sbp()).data.row(*a.offset((i - 1) as isize) as usize);
        }

        insert_score = 0;
        row_score = 0;
        row_path_stop_i = 0;
        row_path_stop_j = 0;
        row_path_score = 0;
        *traceback_row.add(0) = EDIT_GAP_IN_B as u8;

        j = 1;
        while j <= b_size {
            /* score of best alignment ending at (i,j) with gap in B */
            best_score = (*scores.offset(j as isize)).best_gap - gap_extend;
            script = 0;
            if (*scores.offset(j as isize)).best - gap_open_extend > best_score {
                script |= EDIT_START_GAP_B as u8;
                best_score = (*scores.offset(j as isize)).best - gap_open_extend;
            }
            (*scores.offset(j as isize)).best_gap = best_score;

            /* score of best alignment ending at (i,j) with gap in A */
            best_score = insert_score - gap_extend;
            if row_score - gap_open_extend > best_score {
                script |= EDIT_START_GAP_A as u8;
                best_score = row_score - gap_open_extend;
            }
            insert_score = best_score;

            /* Every cell computed by Smith-Waterman lies on exactly
            one highest-scoring path. This means that at any given
            time there are only b_size possible paths that need
            bookkeeping information. In addition to the 3-way
            maximum needed to choose the highest score, we also
            need to choose the path that (i,j) extends. Begin by
            assuming (i,j) extends the substitution path */
            best_score = MAX(
                (*scores.offset((j - 1) as isize)).best
                    + *matrix_row.get_unchecked(*b.offset((j - 1) as isize) as usize),
                0,
            );
            *traceback_row.offset(j as isize) = (script as i32 | EDIT_SUB) as u8;
            new_path_score = (*scores.offset((j - 1) as isize)).path_score;
            new_path_stop_i = (*scores.offset((j - 1) as isize)).path_stop_i;
            new_path_stop_j = (*scores.offset((j - 1) as isize)).path_stop_j;

            /* switch to the insertion or deletion path, if one
            of these has the highest overall score */
            if insert_score > best_score {
                best_score = insert_score;
                *traceback_row.offset(j as isize) = (script as i32 | EDIT_GAP_IN_A) as u8;

                new_path_score = row_path_score;
                new_path_stop_i = row_path_stop_i;
                new_path_stop_j = row_path_stop_j;
            }
            if (*scores.offset(j as isize)).best_gap >= best_score {
                best_score = (*scores.offset(j as isize)).best_gap;
                *traceback_row.offset(j as isize) = (script as i32 | EDIT_GAP_IN_B) as u8;

                new_path_score = (*scores.offset(j as isize)).path_score;
                new_path_stop_i = (*scores.offset(j as isize)).path_stop_i;
                new_path_stop_j = (*scores.offset(j as isize)).path_stop_j;
            }

            if best_score == 0 {
                /* the score of the path extended by (i,j) has
                decayed to zero, meaning this path can never
                be extended again. Before proceeding to the
                next cell and forgetting about this path, check
                whether the highest score previously achieved
                by this path exceeds the cutoff for the overall
                search, and if so then recover the alignment for
                the current path right now */
                if new_path_score >= cutoff {
                    s_get_traceback(
                        program_number,
                        traceback_array,
                        a,
                        b,
                        b_size,
                        gap_open,
                        gap_extend,
                        gap_align,
                        new_path_stop_i,
                        new_path_stop_j,
                        new_path_score,
                        hsp_list,
                        swapped,
                        template_hsp,
                        &*score_params.options,
                        &*hit_params.options,
                        start_shift,
                    );
                }
                new_path_score = 0;
            }

            /* check if (i,j) is a new local maximum score
            for this path */
            if best_score > new_path_score {
                new_path_score = best_score;
                new_path_stop_i = i;
                new_path_stop_j = j;
            }

            /* save path information */
            (*scores.offset((j - 1) as isize)).best = row_score;
            (*scores.offset((j - 1) as isize)).path_score = row_path_score;
            (*scores.offset((j - 1) as isize)).path_stop_i = row_path_stop_i;
            (*scores.offset((j - 1) as isize)).path_stop_j = row_path_stop_j;

            row_score = best_score;
            row_path_score = new_path_score;
            row_path_stop_i = new_path_stop_i;
            row_path_stop_j = new_path_stop_j;
            j += 1;
        }

        /* save path information for the last cell in row i */
        (*scores.offset((j - 1) as isize)).best = row_score;
        (*scores.offset((j - 1) as isize)).path_score = row_path_score;
        (*scores.offset((j - 1) as isize)).path_stop_i = row_path_stop_i;
        (*scores.offset((j - 1) as isize)).path_stop_j = row_path_stop_j;

        /* the last cell may not have decayed to zero, but the
        best score of the path containing it can still exceed
        the cutoff. Recover the alignment if this is the case;
        it is the last chance to do so */
        if (*scores.offset((j - 1) as isize)).path_score >= cutoff {
            s_get_traceback(
                program_number,
                traceback_array,
                a,
                b,
                b_size,
                gap_open,
                gap_extend,
                gap_align,
                (*scores.offset((j - 1) as isize)).path_stop_i,
                (*scores.offset((j - 1) as isize)).path_stop_j,
                (*scores.offset((j - 1) as isize)).path_score,
                hsp_list,
                swapped,
                template_hsp,
                &*score_params.options,
                &*hit_params.options,
                start_shift,
            );
        }
        traceback_row = traceback_row.offset((b_size + 1) as isize);
        i += 1;
    }

    /* finally, check the last row again for paths that
    have not decayed to zero */
    i = 0;
    while i < b_size {
        if (*scores.offset(i as isize)).best != 0 && (*scores.offset(i as isize)).path_score >= cutoff {
            s_get_traceback(
                program_number,
                traceback_array,
                a,
                b,
                b_size,
                gap_open,
                gap_extend,
                gap_align,
                (*scores.offset(i as isize)).path_stop_i,
                (*scores.offset(i as isize)).path_stop_j,
                (*scores.offset(i as isize)).path_score,
                hsp_list,
                swapped,
                template_hsp,
                &*score_params.options,
                &*hit_params.options,
                start_shift,
            );
        }
        i += 1;
    }
}

/// See blast_sw.h for details
pub unsafe extern "C-unwind" fn blast_smith_waterman_get_gapped_score(
    program_number: EBlastProgramType,
    query: Option<&BLAST_SequenceBlk>,
    query_info: &BlastQueryInfo,
    subject: Option<&BLAST_SequenceBlk>,
    gap_align: Option<&mut BlastGapAlignStruct>,
    score_params: Option<&BlastScoringParameters>,
    ext_params: Option<&BlastExtensionParameters>,
    hit_params: Option<&BlastHitSavingParameters>,
    _word_params: &BlastInitialWordParameters,
    init_hitlist: Option<&mut BlastInitHitList>,
    hsp_list_ptr: &mut Option<Box<BlastHSPList>>,
    _gapped_stats: Option<&mut BlastGappedStats>,
    _fence_hit: Option<&mut Boolean>,
) -> i16 {
    let is_prot: Boolean;
    let mut cutoff_score: i32 = 0;
    let mut context: i32;
    /* Pointer to concatenated PSSMs in
    RPS-BLAST database */
    let mut rpsblast_pssms: Option<Shared<ScoreRow>> = None;

    let (Some(query), Some(subject), Some(gap_align), Some(score_params), Some(_), Some(hit_params), Some(_)) =
        (query, subject, gap_align, score_params, ext_params, hit_params, init_hitlist)
    else {
        return 1;
    };
    let hit_options = hit_params.options;
    let k_hsp_num_max: i32 = blast_hsp_num_max(TRUE, &*hit_options);

    is_prot = (program_number != eBlastTypeBlastn
        && program_number != eBlastTypePhiBlastn
        && program_number != eBlastTypeMapping) as Boolean;

    if blast_program_is_rps_blast(program_number) != 0 {
        let mut rps_context: i32 = subject.oid;
        rpsblast_pssms = Some(gap_align.sbp().lent_pssm());
        if program_number == eBlastTypeRpsTblastn {
            rps_context = rps_context * NUM_FRAMES + blast_frame_to_context(subject.frame, program_number);
        }
        /* only one cutoff applies to an RPS search */
        cutoff_score = (&hit_params.cutoffs)[rps_context as usize].cutoff_score;
    }

    let hsp_list = hsp_list_ptr.get_or_insert_with(|| blast_hsp_list_new(k_hsp_num_max));

    /* ignore any initial ungapped alignments; just search
    all contexts against the subject sequence, one context
    at a time */
    context = query_info.first_context;
    while context <= query_info.last_context() {
        let curr_ctx: &BlastContextInfo = &query_info.contexts()[context as usize];
        let score: i32;
        let mut new_hsp: Option<Box<BlastHSP>> = None;

        if curr_ctx.is_valid == 0 {
            context += 1;
            continue;
        }

        if let Some(rpsblast_pssms) = &rpsblast_pssms {
            gap_align.sbp_mut().set_pssm_data(PositionScores::Lent(rpsblast_pssms.after(curr_ctx.query_offset as usize)));
        } else {
            cutoff_score = (&hit_params.cutoffs)[context as usize].cutoff_score;
        }

        if is_prot != 0 {
            score = s_smith_waterman_score_only(
                (*query).sequence.as_ptr().offset(curr_ctx.query_offset as isize),
                curr_ctx.query_length,
                subject.sequence.as_ptr(),
                subject.length,
                score_params.gap_open,
                score_params.gap_extend,
                gap_align,
            );
        } else {
            score = s_nucl_smith_waterman(
                subject.sequence.as_ptr(),
                subject.length,
                (*query).sequence.as_ptr().offset(curr_ctx.query_offset as isize),
                curr_ctx.query_length,
                score_params.gap_open,
                score_params.gap_extend,
                gap_align,
            );
        }

        if score >= cutoff_score {
            /* we know the score of the highest-scoring alignment but
            not its boundaries. Use a single placeholder HSP to carry
            score, context and frame information to the traceback phase */
            blast_hsp_init(
                0,
                curr_ctx.query_length,
                0,
                subject.length,
                0,
                0,
                context,
                curr_ctx.frame as i16,
                subject.frame,
                score,
                None,
                &mut new_hsp,
            );
            blast_hsp_list_save_hsp(hsp_list, new_hsp.unwrap());
        }
        context += 1;
    }

    if let Some(rpsblast_pssms) = rpsblast_pssms {
        gap_align.sbp_mut().set_pssm_data(PositionScores::Lent(rpsblast_pssms));
    }

    0
}
