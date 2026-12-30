//! Port of `include/algo/blast/core/phi_gapalign.h` and `src/algo/blast/core/phi_gapalign.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, malloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, SPHIPatternInfo, sfree};
use crate::algo::blast::core::blast_diagnostics::BlastGappedStats;
use crate::algo::blast::core::blast_extend::{BlastInitHSP, BlastInitHitList};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, BlastGapDP, blast_prelim_edit_block_to_gap_edit_script, blast_semi_gapped_align};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, SPHIHspInfo, blast_hsp_init, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_list_sort_by_score, blast_hsp_num_max};
use crate::algo::blast::core::blast_options::{BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_stat::SBlastScoreMatrix;
use crate::algo::blast::core::gapinfo::{GapPrelimEditBlock, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_prelim_edit_block_add, gap_prelim_edit_block_append, gap_prelim_edit_block_free, gap_prelim_edit_block_new, gap_prelim_edit_block_reset};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MIN, MAX, MIN, TRUE};
use crate::algo::blast::core::pattern::{PHI_BITS_PACKED_PER_WORD, PHI_MAX_HIT, SExtraLongPatternItems, SLongPatternItems, SPHIPatternSearchBlk, SShortPatternItems, _phi_blast_find_hits_short, _phi_get_right_one_bits, _phi_pattern_words_bitwise_and, _phi_pattern_words_bitwise_or, _phi_pattern_words_left_shift, eMultiWord, eOneWord};
use crate::algo::blast::core::phi_lookup::kMaskAaAlphabetBits;
use ncbi_toolkit::c_compat::post_inc;

// ===== src/algo/blast/core/phi_gapalign.c =====

/// @todo FIXME Figure out what these mean and document.
pub type EDiagonalState = u32;
pub const eDiagonalInsert: EDiagonalState = 1;
pub const eDiagonalDelete: EDiagonalState = 2;
pub const eInsertCode: EDiagonalState = 10;
pub const eDeleteCode: EDiagonalState = 20;

/// Returns the cost of an optimum conversion within highDiag and lowDiag
/// between two sequence segments and appends such a conversion to the current
/// script.
/// @param seq1 Points 1 byte before the start of the first sequence segment [in]
/// @param seq2 Points 1 byte before the start of the second sequence segment [in]
/// @param end1 Length of the first sequence segment [in]
/// @param end2 Length of the second sequence segment [in]
/// @param lowDiag Low diagonal for the alignment [in]
/// @param highDiag High diagonal for the alignment [in]
/// @param matrix Scoring matrix [in]
/// @param gapOpen Gap opening cost [in]
/// @param gapExtend Gap extension cost [in]
/// @param alignScript Stores traceback information. [out]
pub unsafe extern "C-unwind" fn s_align(
    seq1: *mut u8,
    seq2: *mut u8,
    end1: i32,
    end2: i32,
    low_diag: i32,
    high_diag: i32,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    align_script: *mut GapPrelimEditBlock,
) -> i32 {
    let mut next_state: i32; /*stores code for next entry in state*/
    let score: i32; /*score to return*/
    /*number of diagonals between highDiag and lowDiag
    inclusive*/
    let band: i32;
    let mut diag_index: i32; /*loop index over diagonals*/
    let mut leftd: i32;
    let mut rightd: i32; /* diagonal indices for CC, DD, CP and DP */
    let mut score_array: *mut BlastGapDP; /*array for dynamic program information*/
    let mut curd: i32; /* current index for CC, DD CP and DP */
    let mut i: i32; /*loop index*/
    let mut index1: i32; /*index on seq1*/
    let mut temp_sub_score: i32 = 0; /*placeholder for a substitution score */
    let mut temp_indel_score: i32 = 0; /*placeholder for an indel score */
    /*dual of temp_indel_score for the case where a
    horizontal edge (insertion) is the last step*/
    let mut temp_hor_score: i32;
    let mut score_row: *mut BlastGapDP = null_mut(); /*points to a row of CD*/
    let mut state_decoder: i32; /*used to decode the edge information in a state*/
    let mut initial_score: i32; /*score to initialize dynamic program entries*/
    let mut matrix_row: *mut i32; /*row of score matrix*/
    let mut state: *mut *mut i8; /*stores dynamic program information*/
    let mut state_row: *mut i8; /*holds one row of state*/
    let mut edit_instructions: *mut i8; /*holds instruction for string-to-string edit*/
    let mut index2: i32; /*index on seq2*/
    /*counts number of characters involved in
    optimal edit sequence*/
    let mut char_counter: i32;
    /*index over character positions in optimal
    edit sequence*/
    let mut char_index: i32;
    let mut edit_step: i32;
    let mut next_edit_step: i32; /*steps in string conversion sequence*/
    let k_min_score: i32 = INT4_MIN / 2;
    let gap_cost: i32 = gap_open + gap_extend;

    /* Boundary cases: end1 <= 0 , end2 <= 0, or highDiag-lowDiag <= 0 */
    band = high_diag - low_diag + 1;

    /* Allocate array of scores. */
    score_array = calloc((band + 2) as usize, size_of::<BlastGapDP>()).cast();

    state = malloc(size_of::<*mut i8>() * (end1 + 1) as usize).cast();
    *state.add(0) = malloc(((end1 + 1) * (band + 2)) as usize).cast();
    index1 = 1;
    while index1 <= end1 {
        *state.offset(index1 as isize) = (*state.offset((index1 - 1) as isize)).offset(band as isize).add(2);
        index1 += 1;
    }

    /* Initialization */
    leftd = 1 - low_diag;
    rightd = high_diag - low_diag + 1;

    (*score_array.offset(leftd as isize)).best = 0;
    *(*state.add(0)).offset(leftd as isize) = -1;
    initial_score = -gap_open;
    diag_index = leftd + 1;
    while diag_index <= rightd {
        initial_score = initial_score - gap_extend;
        (*score_array.offset(diag_index as isize)).best = initial_score;
        (*score_array.offset((diag_index - 1) as isize)).best_gap = initial_score - gap_cost;
        *(*state.add(0)).offset(diag_index as isize) = eDiagonalInsert as i8;
        diag_index += 1;
    }
    (*score_array.offset((rightd + 1) as isize)).best = k_min_score;
    (*score_array.offset(rightd as isize)).best_gap = k_min_score;
    (*score_array.offset((leftd - 1) as isize)).best_gap = -gap_cost;
    (*score_array.offset((leftd - 1) as isize)).best = k_min_score;
    i = 1;
    while i <= end1 {
        if i > end2 - high_diag {
            rightd -= 1;
        }
        if leftd > 1 {
            leftd -= 1;
        }
        matrix_row = *matrix.add(*seq1.offset(i as isize) as usize);
        temp_indel_score = (*score_array.offset(leftd as isize)).best_gap;
        next_state = 0;
        index2 = leftd + low_diag - 1 + i;
        if index2 > 0 {
            temp_sub_score = (*score_array.offset(leftd as isize)).best
                + *matrix_row.add(*seq2.offset(index2 as isize) as usize);
        }
        if temp_indel_score > temp_sub_score || index2 <= 0 {
            temp_sub_score = temp_indel_score;
            next_state = eDiagonalDelete as i32;
        }
        temp_hor_score = temp_sub_score - gap_cost;
        if leftd >= 1 {
            if ({
                temp_indel_score -= gap_extend;
                temp_indel_score
            }) >= temp_hor_score
            {
                (*score_array.offset((leftd - 1) as isize)).best_gap = temp_indel_score;
                next_state += eDeleteCode as i32;
            } else {
                (*score_array.offset((leftd - 1) as isize)).best_gap = temp_hor_score;
            }
        }
        state_row = (*state.offset(i as isize)).offset(leftd as isize);
        *post_inc!(state_row) = next_state as i8;
        (*score_array.offset(leftd as isize)).best = temp_sub_score;
        curd = leftd + 1;
        score_row = score_array.offset(curd as isize);
        while curd <= rightd {
            temp_sub_score = (*score_row).best
                + *matrix_row.add(*seq2.offset((curd + low_diag - 1 + i) as isize) as usize);
            temp_indel_score = (*score_row).best_gap;
            if temp_indel_score > temp_sub_score {
                if temp_indel_score > temp_hor_score {
                    (*score_row).best = temp_indel_score;
                    temp_hor_score -= gap_extend;
                    (*post_inc!(score_row).sub(1)).best_gap = temp_indel_score - gap_extend;
                    *post_inc!(state_row) =
                        (eDeleteCode as i32 + eInsertCode as i32 + eDiagonalDelete as i32) as i8;
                } else {
                    (*score_row).best = temp_hor_score;
                    temp_hor_score -= gap_extend;
                    (*post_inc!(score_row).sub(1)).best_gap = temp_indel_score - gap_extend;
                    *post_inc!(state_row) =
                        (eDeleteCode as i32 + eInsertCode as i32 + eDiagonalInsert as i32) as i8;
                }
            } else if temp_hor_score > temp_sub_score {
                (*score_row).best = temp_hor_score;
                temp_hor_score -= gap_extend;
                (*post_inc!(score_row).sub(1)).best_gap = temp_indel_score - gap_extend;
                *post_inc!(state_row) =
                    (eDeleteCode as i32 + eInsertCode as i32 + eDiagonalInsert as i32) as i8;
            } else {
                (*score_row).best = temp_sub_score;
                if ({
                    temp_sub_score -= gap_cost;
                    temp_sub_score
                }) > ({
                    temp_hor_score -= gap_extend;
                    temp_hor_score
                }) {
                    temp_hor_score = temp_sub_score;
                    next_state = 0;
                } else {
                    next_state = eInsertCode as i32;
                }
                if temp_sub_score
                    > ({
                        temp_indel_score -= gap_extend;
                        temp_indel_score
                    })
                {
                    *post_inc!(state_row) = next_state as i8;
                    (*post_inc!(score_row).sub(1)).best_gap = temp_sub_score;
                } else {
                    *post_inc!(state_row) = (next_state + eDeleteCode as i32) as i8;
                    (*post_inc!(score_row).sub(1)).best_gap = temp_indel_score;
                }
            }
            curd += 1;
        }
        i += 1;
    }

    /* decide which path to be traced back */
    score = (*score_row.sub(1)).best;

    edit_instructions = malloc((end1 + end2) as usize).cast();
    index1 = end1;
    diag_index = rightd;
    edit_step = 0;
    char_counter = 0;
    while index1 >= 0 {
        next_edit_step = ({
            state_decoder = *(*state.offset(index1 as isize)).offset(diag_index as isize) as i32;
            state_decoder
        }) % eInsertCode as i32;
        if state_decoder == -1 {
            break;
        }
        if edit_step == eDiagonalInsert as i32 && state_decoder / eInsertCode as i32 % 2 == 1 {
            next_edit_step = eDiagonalInsert as i32;
        }
        if edit_step == eDiagonalDelete as i32 && state_decoder / eDeleteCode as i32 == 1 {
            next_edit_step = eDiagonalDelete as i32;
        }
        if next_edit_step == eDiagonalInsert as i32 {
            diag_index -= 1;
            index1 += 1;
        } else if next_edit_step == eDiagonalDelete as i32 {
            diag_index += 1;
        }
        edit_step = next_edit_step;
        *edit_instructions.offset(char_counter as isize) = edit_step as i8;
        index1 -= 1;
        char_counter += 1;
    }
    char_index = char_counter - 1;
    while char_index >= 0 {
        match *edit_instructions.offset(char_index as isize) as u32 {
            0 => {
                gap_prelim_edit_block_add(align_script, eGapAlignSub, 1);
            }
            eDiagonalInsert => {
                gap_prelim_edit_block_add(align_script, eGapAlignDel, 1);
            }
            eDiagonalDelete => {
                gap_prelim_edit_block_add(align_script, eGapAlignIns, 1);
            }
            _ => {}
        }
        char_index -= 1;
    }
    sfree!(edit_instructions);
    sfree!(*state.add(0));
    sfree!(state);
    sfree!(score_array);

    score
}

/// k-symbol indel cost.
/// @param gap_open Gap opening cost [in]
/// @param gap_extend Gap extension cost [in]
/// @param length Length of a gap [in]
/// @return Total cost of this gap = gap open + (gap extend)*length.
pub unsafe extern "C-unwind" fn s_gap_cost(gap_open: i32, gap_extend: i32, length: i32) -> i32 {
    if length <= 0 { 0 } else { gap_open + gap_extend * length }
}

/// Do a banded gapped alignment of two sequences.
/// @param seq1 First sequence [in]
/// @param seq2 Second sequence [in]
/// @param start1 Starting position in seq1 [in]
/// @param start2 Starting position in seq2 [in]
/// @param lowDiag Low diagonal in the banded alignment [in]
/// @param highDiag High diagonal in the banded alignment [in]
/// @param matrix Scoring matrix [in]
/// @param gapOpen Gap opening penalty [in]
/// @param gapExtend Gap extension penalty [in]
/// @param alignScript Stores traceback information [in] [out]
/// @return Alignment score.
pub unsafe extern "C-unwind" fn s_banded_align(
    seq1: *mut u8,
    seq2: *mut u8,
    start1: i32,
    start2: i32,
    mut low_diag: i32,
    mut high_diag: i32,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    align_script: *mut GapPrelimEditBlock,
) -> i32 {
    let mut score: i32; /*score to return*/
    let mut i: i32; /*index over sequences*/

    low_diag = MIN(MAX(-start1, low_diag), MIN(start2 - start1, 0));
    high_diag = MAX(MIN(start2, high_diag), MAX(start2 - start1, 0));

    if start2 <= 0 {
        if start1 > 0 {
            gap_prelim_edit_block_add(align_script, eGapAlignIns, start1);
        }
        return -s_gap_cost(gap_open, gap_extend, start1);
    }
    if start1 <= 0 {
        gap_prelim_edit_block_add(align_script, eGapAlignDel, start2);
        return -s_gap_cost(gap_open, gap_extend, start2);
    }

    if high_diag - low_diag + 1 <= 1 {
        score = 0;
        i = 1;
        while i <= start1 {
            gap_prelim_edit_block_add(align_script, eGapAlignSub, 1);
            score += *(*matrix.add(*seq1.offset(i as isize) as usize)).add(*seq2.offset(i as isize) as usize);
            i += 1;
        }
        return score;
    }

    score =
        s_align(seq1, seq2, start1, start2, low_diag, high_diag, matrix, gap_open, gap_extend, align_script);

    score
}

/// Finds the position of the first pattern match in an input sequence, if
/// pattern consists of a single word.
/// The existence of the pattern in sequence must be already established.
/// @param seq Sequence to find pattern in [in]
/// @param len Length of seq [in]
/// @param start Start of pattern [out]
/// @param end End of pattern [out]
/// @param pattern_blk Pattern information [in]
pub unsafe extern "C-unwind" fn s_phi_get_short_pattern(
    seq: *mut u8,
    len: i32,
    start: *mut i32,
    end: *mut i32,
    pattern_blk: *mut SPHIPatternSearchBlk,
) -> i16 {
    /*mask of input pattern positions after which
    a match can be declared*/
    let mask: i32;
    let mask_shift_plus1: i32; /*mask shifted left plus 1*/
    /*indicates where pattern aligns
    with seq; e.g., if value is 9 = 0101 then
    last 3 chars of seq match first 3 positions in pattern
    and last 1 char of seq matches 1 position of pattern*/
    let mut prefix_matched_bit_pattern: i32 = 0;
    let mut i: i32; /*index over seq */
    /*loop index looking for 1 in both mask and
    prefixMatchedBitPattern*/
    let mut right_one: i32 = 0;
    let mut right_mask_only: i32 = 0; /*rightmost bit that is 1 in the mask only*/
    let word_items: *mut SShortPatternItems = (*pattern_blk).one_word_items;

    mask = (*word_items).match_mask;
    mask_shift_plus1 = (mask << 1) + 1;
    i = 0;
    prefix_matched_bit_pattern = 0;
    while i < len {
        prefix_matched_bit_pattern = (prefix_matched_bit_pattern << 1 | mask_shift_plus1)
            & *(*word_items).which_position_ptr.add(*seq.offset(i as isize) as usize);
        i += 1;
    }

    _phi_get_right_one_bits(prefix_matched_bit_pattern, mask, &raw mut right_one, &raw mut right_mask_only);

    *start = right_mask_only + 1;
    *end = right_one;
    0
}

/// Finds the position of the first pattern match in an input sequence, if
/// pattern consists of a more than one word. The existence of the pattern in
/// sequence must be already established.
/// @param seq Sequence to find pattern in [in]
/// @param len Length of seq [in]
/// @param start Start of pattern [out]
/// @param end End of pattern [out]
/// @param pattern_blk Pattern information [in]
pub unsafe extern "C-unwind" fn s_phi_get_long_pattern(
    seq: *mut u8,
    len: i32,
    start: *mut i32,
    end: *mut i32,
    pattern_blk: *mut SPHIPatternSearchBlk,
) {
    /*mask of input pattern positions after which
    a match can be declared*/
    let mut mask: *mut i32;
    let mut prefix_matched_bit_pattern: *mut i32; /*indicates where pattern aligns with seq*/
    let mut word_index: i32; /*index over words in pattern*/
    let mut i: i32; /*index over seq*/
    let mut right_mask_only: i32; /*rightmost bit that is 1 in the mask only*/
    let mut j: i32 = 0; /*index over bits in a word*/
    let mut found: Boolean = FALSE; /*found match position yet*/
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
    let num_words: i32 = (*multiword_items).num_words;

    mask = calloc(num_words as usize, size_of::<i32>()).cast();
    prefix_matched_bit_pattern = calloc(num_words as usize, size_of::<i32>()).cast();
    word_index = 0;
    while word_index < num_words {
        *mask.offset(word_index as isize) = (*multiword_items).match_mask_l[word_index as usize];
        *prefix_matched_bit_pattern.offset(word_index as isize) = 0;
        word_index += 1;
    }
    _phi_pattern_words_left_shift(mask, 1, num_words);
    i = 0;
    while i < len {
        _phi_pattern_words_left_shift(prefix_matched_bit_pattern, 0, num_words);
        _phi_pattern_words_bitwise_or(prefix_matched_bit_pattern, mask, num_words);
        _phi_pattern_words_bitwise_and(
            prefix_matched_bit_pattern,
            prefix_matched_bit_pattern,
            (&raw mut (*multiword_items).bit_pattern_by_letter[*seq.offset(i as isize) as usize]).cast(),
            num_words,
        );
        i += 1;
    }
    _phi_pattern_words_bitwise_and(
        prefix_matched_bit_pattern,
        prefix_matched_bit_pattern,
        (&raw mut (*multiword_items).match_mask_l).cast(),
        num_words,
    );
    right_mask_only = -1;
    word_index = 0;
    while word_index < num_words && found == 0 {
        j = 0;
        while j < PHI_BITS_PACKED_PER_WORD && found == 0 {
            if (*prefix_matched_bit_pattern.offset(word_index as isize) >> j) % 2 == 1 {
                found = TRUE;
            } else if ((*multiword_items).match_mask_l[word_index as usize] >> j) % 2 == 1 {
                right_mask_only = word_index * PHI_BITS_PACKED_PER_WORD + j;
            }
            j += 1;
        }
        word_index += 1;
    }
    if found != 0 {
        word_index -= 1;
        j -= 1;
    }
    sfree!(prefix_matched_bit_pattern);
    sfree!(mask);
    *start = right_mask_only + 1;
    *end = word_index * PHI_BITS_PACKED_PER_WORD + j;
}

/// Maximal possible size of the hits array for one word of pattern.
pub const MAX_HITS_IN_WORD: i32 = 64;

/// Find pattern occurrences in seq when the pattern description is
/// extra long, report the results back in hitArray
/// @param seq Sequence to find pattern in [in]
/// @param len Length of seq [in]
/// @param hitArray Stores pairs of length/position for matches [out]
/// @param pattern_blk All necessary information about pattern [in]
pub unsafe extern "C-unwind" fn s_phi_get_extra_long_pattern(
    seq: *mut u8,
    len: i32,
    hit_array: *mut i32,
    pattern_blk: *mut SPHIPatternSearchBlk,
) -> i16 {
    let mut i: i32;
    let mut j: i32; /*indices on one word hits*/
    let mut word_index: i32;
    let mut word_index2: i32; /*indices on words in pattern representation*/
    /*Twice the number of hits against one
    word of the pattern*/
    let mut twice_hits_one_word: i32;
    let mut hit_index: i32; /*index over hits against one word*/
    let mut pos: i32 = 0; /*keeps track of how many intermediate hits*/
    let mut hit_array1: [i32; PHI_MAX_HIT as usize] = [0; PHI_MAX_HIT as usize];
    /*hits for one word of
    pattern representation*/
    let mut one_word_hit_array: [i32; MAX_HITS_IN_WORD as usize] = [0; MAX_HITS_IN_WORD as usize];
    let one_word_items: *mut SShortPatternItems = (*pattern_blk).one_word_items;
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
    let extra_items: *mut SExtraLongPatternItems = (*multiword_items).extra_long_items;
    let num_words: i32 = (*multiword_items).num_words;

    i = 1;

    *hit_array.add(0) = (*extra_items).num_places_in_word[0];
    word_index = 1;
    while word_index < num_words {
        (*one_word_items).which_position_ptr = (&raw mut (*multiword_items).sll[word_index as usize]).cast();
        (*one_word_items).match_mask = (*multiword_items).match_mask_l[word_index as usize];
        pos = 0;
        j = 0;
        while j < i {
            let last_offset: i32 = *hit_array.offset((j + word_index - 1) as isize);
            twice_hits_one_word = _phi_blast_find_hits_short(
                one_word_hit_array.as_mut_ptr(),
                seq.offset(last_offset as isize),
                MIN(
                    len - last_offset,
                    (*extra_items).spacing[(word_index - 1) as usize]
                        + (*extra_items).num_places_in_word[word_index as usize],
                ),
                pattern_blk,
            );
            hit_index = 0;
            while hit_index < twice_hits_one_word {
                word_index2 = 0;
                while word_index2 < word_index {
                    hit_array1[(pos + word_index2) as usize] = *hit_array.offset((j + word_index2) as isize);
                    word_index2 += 1;
                }
                hit_array1[(pos + word_index2) as usize] =
                    hit_array1[(pos + word_index2 - 1) as usize] + one_word_hit_array[hit_index as usize] + 1;
                hit_index += 2;
                pos += word_index + 1;
            }
            j += word_index;
        }
        i = pos;
        j = 0;
        while j < pos {
            *hit_array.offset(j as isize) = hit_array1[j as usize];
            j += 1;
        }
        word_index += 1;
    }
    j = 0;
    while j < pos {
        if *hit_array.offset((j + num_words - 1) as isize) == len {
            i = 0;
            while i < num_words {
                *hit_array.offset(i as isize) = *hit_array.offset((i + j) as isize);
                i += 1;
            }
            return 0;
        }
        j += num_words;
    }
    /* This point should never be reached. */
    -1
}

/// Align pattern occurrences of the query and subject sequences.
/// @param querySeq Pointer to start of pattern in query [in]
/// @param dbSeq Pointer to start of pattern in subject [in]
/// @param lenQuerySeq Length of pattern occurrence in query [in]
/// @param lenDbSeq Length of pattern occurrence in subject [in]
/// @param alignScript Traceback script [out]
/// @param score_options Scoring options [in]
/// @param score_matrix Scoring matrix [in]
/// @param pattern_blk Structure with information about pattern [in]
/// @return Score for this alignment.
pub unsafe extern "C-unwind" fn s_phi_blast_align_patterns(
    mut query_seq: *mut u8,
    mut db_seq: *mut u8,
    len_query_seq: i32,
    len_db_seq: i32,
    align_script: *mut GapPrelimEditBlock,
    score_options: *const BlastScoringOptions,
    score_matrix: *mut SBlastScoreMatrix,
    pattern_blk: *mut SPHIPatternSearchBlk,
) -> i32 {
    let k_band_low: i32 = -5;
    let k_band_high: i32 = 5;

    let mut start_query_match: i32;
    /*positions delimiting
    where query matches pattern first */
    let mut end_query_match: i32;
    let mut start_db_match: i32;
    /*positions delimiting where
    database sequence matches pattern first*/
    let mut end_db_match: i32;
    let mut local_score: i32; /*score for return*/
    let mut query_match_offset: i32;
    /*offset from sequence start where
    pattern character matches,
    used as indices*/
    let mut db_match_offset: i32;
    let mut pattern_pos_query: i32;
    /*positions in pattern
    for matches to query and database sequences*/
    let mut pattern_pos_db: i32;

    let mut place_index: i32; /*index over places in pattern*/
    let mut hit_array1: *mut i32 = null_mut();
    let mut hit_array2: *mut i32 = null_mut();
    let gap_open: i32; /*gap opening penalty*/
    let gap_extend: i32; /*gap extension penalty*/
    let matrix: *mut *mut i32 = (*score_matrix).data;
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;

    gap_open = (*score_options).gap_open;
    gap_extend = (*score_options).gap_extend;

    start_query_match = 0;
    end_query_match = len_query_seq - 1;
    start_db_match = 0;
    end_db_match = len_db_seq - 1;
    local_score = 0;

    if (*pattern_blk).flag_pattern_length == eOneWord {
        s_phi_get_short_pattern(
            query_seq,
            len_query_seq,
            &raw mut start_query_match,
            &raw mut end_query_match,
            pattern_blk,
        );
        s_phi_get_short_pattern(
            db_seq,
            len_db_seq,
            &raw mut start_db_match,
            &raw mut end_db_match,
            pattern_blk,
        );
    } else if (*pattern_blk).flag_pattern_length == eMultiWord {
        s_phi_get_long_pattern(
            query_seq,
            len_query_seq,
            &raw mut start_query_match,
            &raw mut end_query_match,
            pattern_blk,
        );
        s_phi_get_long_pattern(
            db_seq,
            len_db_seq,
            &raw mut start_db_match,
            &raw mut end_db_match,
            pattern_blk,
        );
    } else {
        let mut query_word: i32;
        let mut db_word: i32;
        let mut query_var_size: i32;
        let mut db_var_size: i32;
        let extra_items: *mut SExtraLongPatternItems = (*multiword_items).extra_long_items;

        hit_array1 = calloc(PHI_MAX_HIT as usize, size_of::<i32>()).cast();
        hit_array2 = calloc(PHI_MAX_HIT as usize, size_of::<i32>()).cast();
        /* Populate the hit arrays by matching the pattern to the query and
        subject sequence segments. */
        s_phi_get_extra_long_pattern(query_seq, len_query_seq, hit_array1, pattern_blk);
        s_phi_get_extra_long_pattern(db_seq, len_db_seq, hit_array2, pattern_blk);

        db_match_offset = 0;
        query_match_offset = db_match_offset;
        db_word = 0;
        query_word = db_word;
        db_var_size = 0;
        query_var_size = db_var_size;

        place_index = 0;
        while place_index < (*extra_items).highest_place {
            let pattern_word: i32 = (*multiword_items).input_pattern_masked[place_index as usize];

            if pattern_word < 0 {
                query_var_size += *hit_array1.offset(query_word as isize)
                    - *hit_array1.offset((query_word - 1) as isize)
                    - (*extra_items).num_places_in_word[query_word as usize];
                db_var_size += *hit_array2.offset(db_word as isize)
                    - *hit_array2.offset((db_word - 1) as isize)
                    - (*extra_items).num_places_in_word[db_word as usize];
            } else if pattern_word == kMaskAaAlphabetBits {
                query_var_size += 1;
                db_var_size += 1;
            } else {
                if query_var_size != 0 || db_var_size != 0 {
                    if query_var_size == db_var_size {
                        gap_prelim_edit_block_add(align_script, eGapAlignSub, query_var_size);
                    } else {
                        local_score += s_banded_align(
                            query_seq.sub(1),
                            db_seq.sub(1),
                            query_var_size,
                            db_var_size,
                            k_band_low,
                            k_band_high,
                            matrix,
                            gap_open,
                            gap_extend,
                            align_script,
                        );
                    }
                    query_match_offset += query_var_size;
                    query_seq = query_seq.offset(query_var_size as isize);
                    db_match_offset += db_var_size;
                    db_seq = db_seq.offset(db_var_size as isize);
                }

                gap_prelim_edit_block_add(align_script, eGapAlignSub, 1);
                query_match_offset += 1;
                query_seq = query_seq.add(1);
                db_match_offset += 1;
                db_seq = db_seq.add(1);
                db_var_size = 0;
                query_var_size = db_var_size;
            }

            if query_match_offset + query_var_size >= *hit_array1.offset(query_word as isize) {
                query_word += 1;
            }
            if db_match_offset + db_var_size >= *hit_array2.offset(db_word as isize) {
                db_word += 1;
            }
            place_index += 1;
        }

        sfree!(hit_array1);
        sfree!(hit_array2);

        return local_score;
    }

    pattern_pos_query = start_query_match;
    pattern_pos_db = start_db_match;
    while pattern_pos_query <= end_query_match || pattern_pos_db <= end_db_match {
        if (*multiword_items).input_pattern_masked[pattern_pos_query as usize] != kMaskAaAlphabetBits
            && (*multiword_items).input_pattern_masked[pattern_pos_db as usize] != kMaskAaAlphabetBits
        {
            gap_prelim_edit_block_add(align_script, eGapAlignSub, 1);
            pattern_pos_query += 1;
            pattern_pos_db += 1;
            query_seq = query_seq.add(1);
            db_seq = db_seq.add(1);
        } else {
            query_match_offset = 0;
            while (*multiword_items).input_pattern_masked[pattern_pos_query as usize] == kMaskAaAlphabetBits
                && pattern_pos_query <= end_query_match
            {
                pattern_pos_query += 1;
                query_match_offset += 1;
            }
            db_match_offset = 0;
            while (*multiword_items).input_pattern_masked[pattern_pos_db as usize] == kMaskAaAlphabetBits
                && pattern_pos_db <= end_db_match
            {
                pattern_pos_db += 1;
                db_match_offset += 1;
            }
            if query_match_offset == db_match_offset {
                loop {
                    gap_prelim_edit_block_add(align_script, eGapAlignSub, 1);
                    query_seq = query_seq.add(1);
                    db_seq = db_seq.add(1);
                    query_match_offset -= 1;
                    if !(query_match_offset > 0) {
                        break;
                    }
                }
            } else {
                local_score += s_banded_align(
                    query_seq.sub(1),
                    db_seq.sub(1),
                    query_match_offset,
                    db_match_offset,
                    k_band_low,
                    k_band_high,
                    matrix,
                    gap_open,
                    gap_extend,
                    align_script,
                );
                query_seq = query_seq.offset(query_match_offset as isize);
                db_seq = db_seq.offset(db_match_offset as isize);
            }
        }
    }
    local_score
}

/// Performs gapped extension for PHI BLAST, given two
/// sequence blocks, scoring and extension options, and an initial HSP
/// with information from the previously performed ungapped extension
/// @param query_blk The query sequence block [in]
/// @param subject_blk The subject sequence block [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param query_offset Start of pattern in query [in]
/// @param subject_offset Start of pattern in subject [in]
/// @param query_length Length of pattern in query [in]
/// @param subject_length Length of pattern in subject [in]
pub unsafe extern "C-unwind" fn s_phi_gapped_alignment(
    query_blk: *mut BLAST_SequenceBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    query_offset: i32,
    subject_offset: i32,
    query_length: i32,
    subject_length: i32,
) -> i16 {
    let mut found_start: Boolean;
    let mut found_end: Boolean;
    let mut q_length: i32 = 0;
    let mut s_length: i32 = 0;
    let mut score_right: i32;
    let mut score_left: i32;
    let mut private_q_start: i32 = 0;
    let mut private_s_start: i32 = 0;
    let query: *mut u8;
    let subject: *mut u8;

    if gap_align.is_null() {
        return -1;
    }

    q_length = query_offset;
    s_length = subject_offset;
    query = (*query_blk).sequence;
    subject = (*subject_blk).sequence;

    found_start = FALSE;
    found_end = FALSE;

    /* Looking for "left" score */
    score_left = 0;
    if q_length != 0 && s_length != 0 {
        found_start = TRUE;
        score_left = blast_semi_gapped_align(
            query,
            subject,
            q_length,
            s_length,
            &raw mut private_q_start,
            &raw mut private_s_start,
            TRUE,
            null_mut(),
            gap_align,
            score_params,
            query_offset,
            FALSE,
            TRUE,
            null_mut(),
        );

        (*gap_align).query_start = q_length - private_q_start + 1;
        (*gap_align).subject_start = s_length - private_s_start + 1;
    }

    /* Pattern itself is not included in the gapped alignment */
    q_length += query_length - 1;
    s_length += subject_length - 1;

    score_right = 0;
    if q_length < (*query_blk).length && s_length < (*subject_blk).length {
        found_end = TRUE;
        score_right = blast_semi_gapped_align(
            query.offset(q_length as isize),
            subject.offset(s_length as isize),
            (*query_blk).length - q_length - 1,
            (*subject_blk).length - s_length - 1,
            &raw mut (*gap_align).query_stop,
            &raw mut (*gap_align).subject_stop,
            TRUE,
            null_mut(),
            gap_align,
            score_params,
            q_length,
            FALSE,
            FALSE,
            null_mut(),
        );
        (*gap_align).query_stop += q_length;
        (*gap_align).subject_stop += s_length;
    }

    if found_start == FALSE {
        /* Start never found */
        (*gap_align).query_start = query_offset;
        (*gap_align).subject_start = subject_offset;
    }

    if found_end == FALSE {
        (*gap_align).query_stop = query_offset + query_length;
        (*gap_align).subject_stop = subject_offset + subject_length;
    }

    (*gap_align).score = score_right + score_left;

    0
}

/// Preliminary gapped alignment for PHI BLAST.
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence block [in]
/// @param query_info Query information structure, containing offsets into
///                   the concatenated sequence [in]
/// @param subject The subject sequence block [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Parameters related to scoring [in]
/// @param ext_params Parameters related to extensions (not used) [in]
/// @param hit_params Parameters related to saving hits [in]
/// @param word_params Options related to ungapped alignments [in]
/// @param init_hitlist List of initial HSPs, including offset pairs and
///                     pattern match lengths [in]
/// @param hsp_list_ptr Structure containing all saved HSPs [out]
/// @param gapped_stats Return statistics (not filled if NULL) [out]
/// @param fence_hit Not curently supported for PHI-blast but here
///   for compatiability.  Normally true here indicates that an
///   overrun was detected. [out]
/// @return Status, 0 on success, -1 on failure.
pub unsafe extern "C-unwind" fn phi_get_gapped_score(
    _program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    subject: *mut BLAST_SequenceBlk,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    _ext_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    _word_params: *const BlastInitialWordParameters,
    init_hitlist: *mut BlastInitHitList,
    hsp_list_ptr: *mut *mut BlastHSPList,
    gapped_stats: *mut BlastGappedStats,
    fence_hit: *mut Boolean,
) -> i16 {
    let hsp_list: *mut BlastHSPList;
    let mut init_hsp: *mut BlastInitHSP;
    let mut index: i32;
    let mut status: i16 = 0;
    let hit_options: *mut BlastHitSavingOptions;
    let mut pattern_index: i32;
    let num_patterns: i32;
    let mut hsp_num_max: i32 = 0;

    /* PHI does not support partial fetching at the moment. */
    debug_assert!(fence_hit.is_null());

    if query.is_null()
        || subject.is_null()
        || gap_align.is_null()
        || score_params.is_null()
        || hit_params.is_null()
        || init_hitlist.is_null()
        || hsp_list_ptr.is_null()
    {
        return -1;
    }

    if (*init_hitlist).total == 0 {
        return 0;
    }

    hit_options = (*hit_params).options;
    hsp_num_max = blast_hsp_num_max((*(*score_params).options).gapped_calculation, hit_options);

    if (*hsp_list_ptr).is_null() {
        hsp_list = blast_hsp_list_new(hsp_num_max);
        *hsp_list_ptr = hsp_list;
    } else {
        hsp_list = *hsp_list_ptr;
    }

    num_patterns = (*(*query_info).pattern_info).num_patterns;

    pattern_index = 0;
    while pattern_index < num_patterns {
        let query_pattern: *mut SPHIPatternInfo =
            (*(*query_info).pattern_info).occurrences.offset(pattern_index as isize);
        let q_pat_offset: u32 = (*query_pattern).offset as u32;
        let q_pat_length: u32 = (*query_pattern).length as u32;

        index = 0;
        while index < (*init_hitlist).total {
            let mut new_hsp: *mut BlastHSP = core::ptr::null_mut();
            let s_pat_offset: i32;
            let s_pat_length: i32;

            init_hsp = (*init_hitlist).init_hsp_array.offset(index as isize);
            s_pat_offset = (*init_hsp).offsets.phi_offsets.s_start as i32;
            s_pat_length =
                ((*init_hsp).offsets.phi_offsets.s_end - (*init_hsp).offsets.phi_offsets.s_start + 1) as i32;

            if !gapped_stats.is_null() {
                (*gapped_stats).extensions += 1;
            }

            status = s_phi_gapped_alignment(
                query,
                subject,
                gap_align,
                score_params,
                q_pat_offset as i32,
                s_pat_offset,
                q_pat_length as i32,
                s_pat_length,
            );

            if status != 0 {
                return status;
            }

            /* PHI BLAST does not support query concatenation, so context is
            always 0. */
            if (*gap_align).score >= (*hit_params).cutoff_score_min {
                blast_hsp_init(
                    (*gap_align).query_start,
                    (*gap_align).query_stop,
                    (*gap_align).subject_start,
                    (*gap_align).subject_stop,
                    q_pat_offset as i32,
                    s_pat_offset,
                    0,
                    (*(*query_info).contexts.add(0)).frame as i16,
                    (*subject).frame,
                    (*gap_align).score,
                    &raw mut (*gap_align).edit_script,
                    &raw mut new_hsp,
                );

                /* Save pattern index and subject length in the HSP structure. */
                (*new_hsp).pat_info = malloc(size_of::<SPHIHspInfo>()).cast();

                (*(*new_hsp).pat_info).index = pattern_index;
                (*(*new_hsp).pat_info).length = s_pat_length;

                blast_hsp_list_save_hsp(hsp_list, new_hsp);
            }
            index += 1;
        }
        pattern_index += 1;
    }

    /* Sort the HSP array by score */
    blast_hsp_list_sort_by_score(hsp_list);

    *hsp_list_ptr = hsp_list;
    status
}

/// Perform a gapped alignment with traceback for PHI BLAST
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param gap_align The gapped alignment structure [in] [out]
/// @param score_params Scoring parameters [in]
/// @param q_start Offset in query where to start alignment [in]
/// @param s_start Offset in subject where to start alignment [in]
/// @param query_length Maximal allowed extension in query [in]
/// @param subject_length Maximal allowed extension in subject [in]
/// @param q_pat_length Length of this pattern in query. [in]
/// @param s_pat_length Length of this pattern in subject. [in]
/// @param pattern_blk Detailed pattern information. [in]
/// @return Status, 0 on success, -1 on failure.
pub unsafe extern "C-unwind" fn phi_gapped_alignment_with_traceback(
    query: *mut u8,
    subject: *mut u8,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    mut q_start: i32,
    mut s_start: i32,
    query_length: i32,
    subject_length: i32,
    q_pat_length: i32,
    s_pat_length: i32,
    pattern_blk: *mut SPHIPatternSearchBlk,
) -> i16 {
    let mut found_end: Boolean;
    let mut score_right: i32;
    let score_left: i32;
    let mut private_q_length: i32 = 0;
    let mut private_s_length: i32 = 0;
    let status: i16 = 0;
    let fwd_prelim_tback: *mut GapPrelimEditBlock;
    let rev_prelim_tback: *mut GapPrelimEditBlock;
    let pat_prelim_tback: *mut GapPrelimEditBlock = gap_prelim_edit_block_new();

    if gap_align.is_null() || score_params.is_null() || pattern_blk.is_null() {
        return -1;
    }

    fwd_prelim_tback = (*gap_align).fwd_prelim_tback;
    rev_prelim_tback = (*gap_align).rev_prelim_tback;
    gap_prelim_edit_block_reset(fwd_prelim_tback);
    gap_prelim_edit_block_reset(rev_prelim_tback);

    found_end = FALSE;

    score_left = blast_semi_gapped_align(
        query,
        subject,
        q_start,
        s_start,
        &raw mut private_q_length,
        &raw mut private_s_length,
        FALSE,
        rev_prelim_tback,
        gap_align,
        score_params,
        q_start,
        FALSE,
        TRUE,
        null_mut(),
    );
    (*gap_align).query_start = q_start - private_q_length;
    (*gap_align).subject_start = s_start - private_s_length;

    s_phi_blast_align_patterns(
        query.offset(q_start as isize),
        subject.offset(s_start as isize),
        q_pat_length,
        s_pat_length,
        pat_prelim_tback,
        (*score_params).options,
        (*(*gap_align).sbp).matrix,
        pattern_blk,
    );

    /* Pattern traceback and left alignment traceback are both going in forward
    direction, so the former can be simply appended to the end of the
    latter. */
    gap_prelim_edit_block_append(rev_prelim_tback, pat_prelim_tback);
    gap_prelim_edit_block_free(pat_prelim_tback);

    score_right = 0;

    q_start += q_pat_length - 1;
    s_start += s_pat_length - 1;

    if q_start < query_length && s_start < subject_length {
        found_end = TRUE;
        score_right = blast_semi_gapped_align(
            query.offset(q_start as isize),
            subject.offset(s_start as isize),
            query_length - q_start - 1,
            subject_length - s_start - 1,
            &raw mut private_q_length,
            &raw mut private_s_length,
            FALSE,
            fwd_prelim_tback,
            gap_align,
            score_params,
            q_start,
            FALSE,
            FALSE,
            null_mut(),
        );

        (*gap_align).query_stop = q_start + private_q_length + 1;
        (*gap_align).subject_stop = s_start + private_s_length + 1;
    }

    if found_end == FALSE {
        (*gap_align).query_stop = q_start;
        (*gap_align).subject_stop = s_start;
    }

    (*gap_align).edit_script = blast_prelim_edit_block_to_gap_edit_script(rev_prelim_tback, fwd_prelim_tback);

    (*gap_align).score = score_right + score_left;
    status
}
