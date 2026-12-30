//! Port of `include/algo/blast/core/blast_setup.h` and `src/algo/blast/core/blast_setup.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long};
use core::ptr::null_mut;
use ncbi_toolkit::corelib::ncbiexpt::abort;
use libc::{snprintf, strcmp, strdup, strlen};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastMaskLoc, BlastSeqLoc, sfree};
use crate::algo::blast::core::blast_encoding::{BLASTAA_SEQ_CODE, BLASTNA_SEQ_CODE};
use crate::algo::blast::core::blast_filter::{blast_complement_mask_locations, blast_filtering_options_from_string, blast_mask_loc_free, blast_mask_loc_protein_to_dna, blast_seq_loc_node_free, blast_set_up_get_filtering_locations, blast_set_up_mask_query};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, blast_gap_align_struct_new};
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_MEMORY, BLASTERR_SUBJECT_LENGTH_INVALID, Blast_Message, blast_message_write, blast_perror_ex, eBlastSevWarning, kBlastMessageNoContext};
use crate::algo::blast::core::blast_options::{BLAST_GAP_EXTN_MEGABLAST, BLAST_GAP_OPEN_MEGABLAST, BLAST_PENALTY, BLAST_REWARD, BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastScoringOptions, QuerySetUpOptions, SBlastFilterOptions, blast_effective_lengths_options_is_search_space_set, s_blast_filter_options_free, s_blast_filter_options_mask_at_hash};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters, blast_effective_lengths_parameters_free, blast_effective_lengths_parameters_new, blast_extension_parameters_free, blast_extension_parameters_new, blast_hit_saving_parameters_new, blast_hit_saving_parameters_update, blast_initial_word_parameters_update, blast_link_hsp_parameters_update, blast_scoring_parameters_free, blast_scoring_parameters_new};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_mapping, blast_program_is_phi_blast, blast_query_is_pssm, blast_query_is_translated, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePhiBlastn};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, blast_seq_src_get_max_seq_len, blast_seq_src_get_min_seq_len, blast_seq_src_get_num_seqs, blast_seq_src_get_num_seqs_stats, blast_seq_src_get_seq_len, blast_seq_src_get_tot_len, blast_seq_src_get_tot_len_stats};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_KarlinBlk, GET_MATRIX_PATH, blast_compute_length_adjustment, blast_get_alpha_beta, blast_get_nucl_alpha_beta, blast_gumbel_blk_calc, blast_karlin_blk_copy, blast_karlin_blk_gapped_calc, blast_karlin_blk_new, blast_karlin_blk_nucl_gapped_calc, blast_score_blk_kbp_ideal_calc, blast_score_blk_kbp_ungapped_calc, blast_score_blk_matrix_fill, blast_score_blk_new, blast_score_freq_new, blast_score_set_ambig_res};
use crate::algo::blast::core::blast_util::{blast_create_mixed_frame_dna_translation, blast_str_to_upper};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, MAX, MIN, NULLB, TRUE, blast_mem_dup};
use crate::algo::blast::core::pattern::{SPHIPatternSearchBlk, phi_get_pattern_occurrences, sphi_query_info_new};

/// See description in blast_setup.h
pub unsafe extern "C-unwind" fn blast_score_blk_kbp_gapped_calc(
    sbp: *mut BlastScoreBlk,
    scoring_options: *const BlastScoringOptions,
    program: EBlastProgramType,
    query_info: *const BlastQueryInfo,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut index: i32 = 0;
    let mut retval: i16 = 0;

    if sbp.is_null() || scoring_options.is_null() {
        blast_perror_ex(error_return, BLASTERR_INVALIDPARAM as i16, c"blast_setup.c".as_ptr(), 51, -1);
        return 1;
    }

    /* Fill values for gumbel parameters*/
    if program == eBlastTypeBlastn {
        /* TODO gumbel parameters are not supported for nucleotide search yet
        retval =
        Blast_KarlinBlkNuclGappedCalc(sbp->kbp_gap_std[index],
        scoring_options->gap_open, scoring_options->gap_extend,
        scoring_options->reward, scoring_options->penalty,
        sbp->kbp_std[index], &(sbp->round_down), error_return); */
    } else if !(*sbp).gbp.is_null() {
        retval = blast_gumbel_blk_calc(
            (*sbp).gbp,
            (*scoring_options).gap_open,
            (*scoring_options).gap_extend,
            (*sbp).name,
            error_return,
        );
    }
    if retval != 0 {
        return retval;
    }

    /* Allocate and fill values for a gapped Karlin block, given the scoring
    options, then copy it for all the query contexts, as long as they're
    contexts that will be searched (i.e.: valid) */
    index = (*query_info).first_context;
    while index <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(index as isize)).is_valid == 0 {
            index += 1;
            continue;
        }

        *(*sbp).kbp_gap_std.offset(index as isize) = blast_karlin_blk_new();

        /* At this stage query sequences are nucleotide only for blastn */
        if program == eBlastTypeBlastn {
            /* If reward/penalty are both zero the calling program is
             * indicating that a matrix must be used to score both the
             * ungapped and gapped alignments.  If this is the case
             * set reward/penalty to allowed values so that extraneous
             * KA stats can be performed without error. -RMH-
             */
            if (*scoring_options).reward == 0 && (*scoring_options).penalty == 0 {
                retval = blast_karlin_blk_nucl_gapped_calc(
                    *(*sbp).kbp_gap_std.offset(index as isize),
                    (*scoring_options).gap_open,
                    (*scoring_options).gap_extend,
                    BLAST_REWARD,
                    BLAST_PENALTY,
                    *(*sbp).kbp_std.offset(index as isize),
                    &raw mut (*sbp).round_down,
                    error_return,
                );
            } else {
                retval = blast_karlin_blk_nucl_gapped_calc(
                    *(*sbp).kbp_gap_std.offset(index as isize),
                    (*scoring_options).gap_open,
                    (*scoring_options).gap_extend,
                    (*scoring_options).reward as i32,
                    (*scoring_options).penalty as i32,
                    *(*sbp).kbp_std.offset(index as isize),
                    &raw mut (*sbp).round_down,
                    error_return,
                );
            }
        } else {
            retval = blast_karlin_blk_gapped_calc(
                *(*sbp).kbp_gap_std.offset(index as isize),
                (*scoring_options).gap_open,
                (*scoring_options).gap_extend,
                (*sbp).name,
                error_return,
            );
        }
        if retval != 0 {
            return retval;
        }

        /* For right now, copy the contents from kbp_gap_std to
         * kbp_gap_psi (as in old code - BLASTSetUpSearchInternalByLoc) */
        if program != eBlastTypeBlastn && program != eBlastTypeMapping {
            *(*sbp).kbp_gap_psi.offset(index as isize) = blast_karlin_blk_new();
            blast_karlin_blk_copy(
                *(*sbp).kbp_gap_psi.offset(index as isize),
                *(*sbp).kbp_gap_std.offset(index as isize),
            );
        }
        index += 1;
    }

    /* Set gapped Blast_KarlinBlk* alias */
    (*sbp).kbp_gap = if blast_query_is_pssm(program) != 0 { (*sbp).kbp_gap_psi } else { (*sbp).kbp_gap_std };

    0
}

/// Fills a scoring block structure for a PHI BLAST search.
/// @param sbp Scoring block structure [in] [out]
/// @param options Scoring options structure [in]
/// @param blast_message Structure for reporting errors [out]
/// @param get_path callback function for matrix path [in]
pub unsafe extern "C-unwind" fn s_phi_score_blk_fill(
    sbp: *mut BlastScoreBlk,
    options: *const BlastScoringOptions,
    blast_message: *mut *mut Blast_Message,
    get_path: GET_MATRIX_PATH,
) -> i16 {
    let kbp: *mut Blast_KarlinBlk;
    let mut buffer: [c_char; 1024] = [0; 1024];
    let mut status: i16 = 0;
    let mut index: i32;

    (*sbp).read_in_matrix = TRUE;
    status = blast_score_blk_matrix_fill(sbp, get_path);
    if status != 0 {
        return status;
    }
    *(*sbp).kbp_gap_std.add(0) = blast_karlin_blk_new();
    kbp = *(*sbp).kbp_gap_std.add(0);
    /* Point both non-allocated Karlin block arrays to kbp_gap_std. */
    (*sbp).kbp_gap = (*sbp).kbp_gap_std;

    /* For PHI BLAST, the H value is not used, but it is not allowed to be 0,
    so set it to 1. */
    (*kbp).h = 1.0;

    /* This is populated so that the checks for valid contexts don't fail,
     * note that this field is not used at all during a PHI-BLAST search */
    *(*sbp).sfp.add(0) = blast_score_freq_new((*sbp).loscore, (*sbp).hiscore);

    /* Ideal Karlin block is filled unconditionally. */
    status = blast_score_blk_kbp_ideal_calc(sbp);
    if status != 0 {
        return status;
    }

    if 0 == strcmp(c"BLOSUM62".as_ptr(), (*options).matrix) {
        (*kbp).param_c = 0.50;
        if 11 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.270;
            (*kbp).k = 0.047;
        } else if 9 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.285;
            (*kbp).k = 0.075;
        } else if 8 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.265;
            (*kbp).k = 0.046;
        } else if 7 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.243;
            (*kbp).k = 0.032;
        } else if 12 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.281;
            (*kbp).k = 0.057;
        } else if 10 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.250;
            (*kbp).k = 0.033;
        } else {
            status = -1;
        }
    } else if 0 == strcmp(c"PAM30".as_ptr(), (*options).matrix) {
        (*kbp).param_c = 0.30;
        if 9 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.295;
            (*kbp).k = 0.13;
        } else if 7 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.306;
            (*kbp).k = 0.15;
        } else if 6 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.292;
            (*kbp).k = 0.13;
        } else if 5 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.263;
            (*kbp).k = 0.077;
        } else if 10 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.309;
            (*kbp).k = 0.15;
        } else if 8 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.270;
            (*kbp).k = 0.070;
        } else {
            status = -1;
        }
    } else if 0 == strcmp(c"PAM70".as_ptr(), (*options).matrix) {
        (*kbp).param_c = 0.35;
        if 10 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.291;
            (*kbp).k = 0.089;
        } else if 8 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.303;
            (*kbp).k = 0.13;
        } else if 7 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.287;
            (*kbp).k = 0.095;
        } else if 6 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.269;
            (*kbp).k = 0.079;
        } else if 11 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.307;
            (*kbp).k = 0.13;
        } else if 9 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.269;
            (*kbp).k = 0.058;
        } else {
            status = -1;
        }
    } else if 0 == strcmp(c"BLOSUM80".as_ptr(), (*options).matrix) {
        (*kbp).param_c = 0.40;
        if 10 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.300;
            (*kbp).k = 0.072;
        } else if 8 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.308;
            (*kbp).k = 0.089;
        } else if 7 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.295;
            (*kbp).k = 0.077;
        } else if 6 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.271;
            (*kbp).k = 0.051;
        } else if 11 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.314;
            (*kbp).k = 0.096;
        } else if 9 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.277;
            (*kbp).k = 0.046;
        } else {
            status = -1;
        }
    } else if 0 == strcmp(c"BLOSUM45".as_ptr(), (*options).matrix) {
        (*kbp).param_c = 0.60;
        if 14 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.199;
            (*kbp).k = 0.040;
        } else if 13 == (*options).gap_open && 3 == (*options).gap_extend {
            (*kbp).lambda = 0.209;
            (*kbp).k = 0.057;
        } else if 12 == (*options).gap_open && 3 == (*options).gap_extend {
            (*kbp).lambda = 0.203;
            (*kbp).k = 0.049;
        } else if 11 == (*options).gap_open && 3 == (*options).gap_extend {
            (*kbp).lambda = 0.193;
            (*kbp).k = 0.037;
        } else if 10 == (*options).gap_open && 3 == (*options).gap_extend {
            (*kbp).lambda = 0.182;
            (*kbp).k = 0.029;
        } else if 15 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.206;
            (*kbp).k = 0.049;
        } else if 13 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.190;
            (*kbp).k = 0.032;
        } else if 12 == (*options).gap_open && 2 == (*options).gap_extend {
            (*kbp).lambda = 0.177;
            (*kbp).k = 0.023;
        } else if 19 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.209;
            (*kbp).k = 0.049;
        } else if 18 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.202;
            (*kbp).k = 0.041;
        } else if 17 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.195;
            (*kbp).k = 0.034;
        } else if 16 == (*options).gap_open && 1 == (*options).gap_extend {
            (*kbp).lambda = 0.183;
            (*kbp).k = 0.024;
        } else {
            status = -1;
        }
    } else {
        status = -2;
    }

    if status == -1 {
        snprintf(buffer.as_mut_ptr(), size_of_val(&buffer), c"The combination %d for gap opening cost and %d for gap extension is not supported in PHI-BLAST with matrix %s\n".as_ptr(), (*options).gap_open, (*options).gap_extend, (*options).matrix);
    } else if status == -2 {
        snprintf(
            buffer.as_mut_ptr(),
            size_of_val(&buffer),
            c"Matrix %s not allowed in PHI-BLAST\n".as_ptr(),
            (*options).matrix,
        );
    }
    if status != 0 {
        blast_message_write(blast_message, eBlastSevWarning, kBlastMessageNoContext, buffer.as_mut_ptr());
    } else {
        /* fill in the rest of kbp_gap_std */
        index = 1;
        while index < (*sbp).number_of_contexts {
            *(*sbp).kbp_gap_std.offset(index as isize) =
                blast_mem_dup((*(*sbp).kbp_gap_std.add(0)).cast(), size_of::<Blast_KarlinBlk>()).cast();
            index += 1;
        }

        /* copy kbp_gap_std to kbp_std */
        index = 0;
        while index < (*sbp).number_of_contexts {
            *(*sbp).kbp_std.offset(index as isize) =
                blast_mem_dup((*(*sbp).kbp_gap_std.add(0)).cast(), size_of::<Blast_KarlinBlk>()).cast();
            index += 1;
        }

        (*sbp).kbp = (*sbp).kbp_std;
    }

    status
}

/// Initializes the substitution matrix in the BlastScoreBlk according to the
/// scoring options specified.
/// @todo Should be moved to blast_stat.c in the future.
/// @param program_number Used to set fields on sbp [in]
/// @param scoring_options Scoring_options [in]
/// @param sbp Contains fields to be set, should not be NULL. [out]
/// @param get_path callback function to get matrix path [in]
pub unsafe extern "C-unwind" fn blast_score_blk_matrix_init(
    program_number: EBlastProgramType,
    scoring_options: *const BlastScoringOptions,
    sbp: *mut BlastScoreBlk,
    get_path: GET_MATRIX_PATH,
) -> i16 {
    let mut status: i16 = 0;

    if sbp.is_null() || scoring_options.is_null() {
        return 1;
    }

    /* Matrix only scoring is used to disable the greedy extension
    optimisations which avoid use of a full-matrix.  This is
    currently only turned on in RMBlastN -RMH-  */
    (*sbp).matrix_only_scoring = FALSE;

    if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
        blast_score_set_ambig_res(sbp, b'N' as c_char);
        blast_score_set_ambig_res(sbp, b'-' as c_char);

        /* If reward/penalty are both zero the calling program is
         * indicating that a matrix must be used to score both the
         * ungapped and gapped alignments.  Set the new
         * matrix_only_scoring.  For now reset reward/penalty to
         * allowed blastn values so that extraneous KA stats can be
         * performed without error. -RMH-
         */
        if (*scoring_options).penalty == 0 && (*scoring_options).reward == 0 {
            (*sbp).matrix_only_scoring = TRUE;
            (*sbp).penalty = BLAST_PENALTY;
            (*sbp).reward = BLAST_REWARD;
        } else {
            (*sbp).penalty = (*scoring_options).penalty as i32;
            (*sbp).reward = (*scoring_options).reward as i32;
        }

        if !(*scoring_options).matrix.is_null() && *(*scoring_options).matrix != NULLB {
            (*sbp).read_in_matrix = TRUE;
            (*sbp).name = strdup((*scoring_options).matrix);
        } else {
            let mut buffer: [c_char; 50] = [0; 50];
            (*sbp).read_in_matrix = FALSE;
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"blastn matrix:%ld %ld".as_ptr(),
                (*sbp).reward as c_long,
                (*sbp).penalty as c_long,
            );
            (*sbp).name = strdup(buffer.as_mut_ptr());
        }
    } else {
        (*sbp).read_in_matrix = TRUE;
        blast_score_set_ambig_res(sbp, b'X' as c_char);
        (*sbp).name = blast_str_to_upper((*scoring_options).matrix);
    }
    status = blast_score_blk_matrix_fill(sbp, get_path);
    if status != 0 {
        return status;
    }

    status
}

pub unsafe extern "C-unwind" fn s_jumper_score_blk_fill(
    sbp: *mut BlastScoreBlk,
    query_info: *const BlastQueryInfo,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut context: i32;
    let kbp: *mut Blast_KarlinBlk;
    let mut status: i16;

    /* Create ungapped block */
    status = blast_score_blk_kbp_ideal_calc(sbp);
    if status != 0 {
        return status;
    }

    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }

        *(*sbp).sfp.offset(context as isize) = null_mut();
        *(*sbp).kbp_std.offset(context as isize) = blast_karlin_blk_new();
        blast_karlin_blk_copy(*(*sbp).kbp_std.offset(context as isize), (*sbp).kbp_ideal);
        context += 1;
    }
    (*sbp).kbp = (*sbp).kbp_std;

    /* Create gapped block */
    context = (*query_info).first_context;
    while (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
        context += 1;
    }

    kbp = blast_karlin_blk_new();
    *(*sbp).kbp_gap_std.offset(context as isize) = kbp;
    status = blast_karlin_blk_nucl_gapped_calc(
        kbp,
        BLAST_GAP_OPEN_MEGABLAST,
        BLAST_GAP_EXTN_MEGABLAST,
        BLAST_REWARD,
        BLAST_PENALTY,
        *(*sbp).kbp_std.offset(context as isize),
        &raw mut (*sbp).round_down,
        error_return,
    );
    if status != 0 {
        return status;
    }

    context += 1;
    while context <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }

        *(*sbp).kbp_gap_std.offset(context as isize) = blast_karlin_blk_new();
        blast_karlin_blk_copy(*(*sbp).kbp_gap_std.offset(context as isize), kbp);
        context += 1;
    }
    (*sbp).kbp_gap = (*sbp).kbp_gap_std;

    status
}

/// Initializes the score block structure.
/// @param query_blk Query sequence(s) [in]
/// @param query_info Additional query information [in]
/// @param scoring_options Scoring options [in]
/// @param program_number BLAST program type [in]
/// @param sbpp Initialized score block [out]
/// @param scale_factor Matrix scaling factor for this search [in]
/// @param blast_message Error message [out]
/// @param get_path callback function to get matrix path [in]
pub unsafe extern "C-unwind" fn blast_setup_score_blk_init(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    scoring_options: *const BlastScoringOptions,
    program_number: EBlastProgramType,
    sbpp: *mut *mut BlastScoreBlk,
    scale_factor: f64,
    blast_message: *mut *mut Blast_Message,
    get_path: GET_MATRIX_PATH,
) -> i16 {
    let sbp: *mut BlastScoreBlk;
    let mut status: i16 = 0; /* return value. */
    debug_assert!(!blast_message.is_null());

    if sbpp.is_null() {
        return 1;
    }

    if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
        sbp = blast_score_blk_new(BLASTNA_SEQ_CODE as u8, (*query_info).last_context + 1);
        /* disable new FSC rules for nucleotide case for now */
        if !sbp.is_null() && !(*sbp).gbp.is_null() {
            sfree!((*sbp).gbp);
            (*sbp).gbp = null_mut();
        }
    } else {
        sbp = blast_score_blk_new(BLASTAA_SEQ_CODE as u8, (*query_info).last_context + 1);
    }

    if sbp.is_null() {
        blast_perror_ex(blast_message, BLASTERR_MEMORY as i16, c"blast_setup.c".as_ptr(), 486, -1);
        return 1;
    }

    *sbpp = sbp;
    (*sbp).scale_factor = scale_factor;

    /* Flag to indicate if we are using cross_match-like complexity
    adjustments on the raw scores.  RMBlastN is the currently
    the only program using this flag. -RMH- */
    (*sbp).complexity_adjusted_scoring = (*scoring_options).complexity_adjusted_scoring;

    status = blast_score_blk_matrix_init(program_number, scoring_options, sbp, get_path);
    if status != 0 {
        blast_perror_ex(blast_message, status, c"blast_setup.c".as_ptr(), 500, kBlastMessageNoContext);
        return status;
    }

    /* Fills in block for gapped blast. */
    if blast_program_is_phi_blast(program_number) != 0 {
        status = s_phi_score_blk_fill(sbp, scoring_options, blast_message, get_path);
    } else if blast_program_is_mapping(program_number) != 0 {
        /* Create fake score blocks for each query without computing base
        frequencies. We do not compute e-values for mapping, so the
        KA statistics are not needed, but the data structures are checked
        and used in BLAST engine. */
        status = s_jumper_score_blk_fill(sbp, query_info, blast_message);
    } else {
        status = blast_score_blk_kbp_ungapped_calc(
            program_number,
            sbp,
            (*query_blk).sequence,
            query_info,
            blast_message,
        );

        if (*scoring_options).gapped_calculation != 0 {
            status = blast_score_blk_kbp_gapped_calc(
                sbp,
                scoring_options,
                program_number,
                query_info,
                blast_message,
            );
        } else {
            debug_assert!((*sbp).kbp_gap.is_null());
            /* for ungapped cases we do not have gbp filled */
            if !(*sbp).gbp.is_null() {
                sfree!((*sbp).gbp);
                (*sbp).gbp = null_mut();
            }
        }
    }

    status
}

/// Validation function for the setup of queries for the BLAST search.
/// @param query_info properly set up BlastQueryInfo structure [in]
/// @param score_blk optional properly set up BlastScoreBlk structure (may be
/// NULL)[in]
/// @return If no valid queries are found, 1 is returned, otherwise 0.
pub unsafe extern "C-unwind" fn blast_setup_validate(
    query_info: *const BlastQueryInfo,
    score_blk: *const BlastScoreBlk,
) -> i16 {
    let mut index: i32;
    let mut valid_context_found: Boolean = FALSE;
    debug_assert!(!query_info.is_null());

    index = (*query_info).first_context;
    while index <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(index as isize)).is_valid != 0 {
            valid_context_found = TRUE;
        } else if !score_blk.is_null() {
            debug_assert!((*(*score_blk).kbp.offset(index as isize)).is_null());
            debug_assert!((*(*score_blk).sfp.offset(index as isize)).is_null());
            if !(*score_blk).kbp_gap.is_null() {
                debug_assert!((*(*score_blk).kbp_gap.offset(index as isize)).is_null());
            }
        }
        index += 1;
    }

    if valid_context_found != 0 {
        return 0;
    } else {
        return 1;
    }
}

/// "Main" setup routine for BLAST. Calculates all information for BLAST search
/// that is dependent on the ASN.1 structures.
/// @todo FIXME: this function only filters query and sets up score block structure
/// @param program_number Type of BLAST program (0=blastn, ...). [in]
/// @param qsup_options options for query setup. [in]
/// @param scoring_options options for scoring. [in]
/// @param query_blk BLAST_SequenceBlk* for the query. [in]
/// @param query_info The query information block [in]
/// @param scale_factor Multiplier for cutoff and dropoff scores [in]
/// @param lookup_segments Start/stop locations for non-masked query
///                        segments [out]
/// @param mask masking locations. [out]
/// @param sbpp Contains scoring information. [out]
/// @param blast_message error or warning [out]
/// @param get_path callback function to get matrix path [in]
pub unsafe extern "C-unwind" fn blast_main_set_up(
    program_number: EBlastProgramType,
    qsup_options: *const QuerySetUpOptions,
    scoring_options: *const BlastScoringOptions,
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    scale_factor: f64,
    lookup_segments: *mut *mut BlastSeqLoc,
    mask: *mut *mut BlastMaskLoc,
    sbpp: *mut *mut BlastScoreBlk,
    blast_message: *mut *mut Blast_Message,
    get_path: GET_MATRIX_PATH,
) -> i16 {
    let mut mask_at_hash: Boolean = FALSE; /* mask only for making lookup table? */
    let mut status: i16 = 0; /* return value */
    let mut filter_maskloc: *mut BlastMaskLoc = null_mut(); /* Local variable for mask locs. */

    let mut filter_options: *mut SBlastFilterOptions = (*qsup_options).filtering_options;
    let mut filter_options_allocated: Boolean = FALSE;

    debug_assert!(!blast_message.is_null());

    if !mask.is_null() {
        *mask = null_mut();
    }

    if filter_options.is_null() && !(*qsup_options).filter_string.is_null() {
        status = blast_filtering_options_from_string(
            program_number,
            (*qsup_options).filter_string,
            &raw mut filter_options,
            blast_message,
        );
        if status != 0 {
            filter_options = s_blast_filter_options_free(filter_options);
            return status;
        }
        filter_options_allocated = TRUE;
    }
    debug_assert!(!filter_options.is_null());

    status = blast_set_up_get_filtering_locations(
        query_blk,
        query_info,
        program_number,
        filter_options,
        &raw mut filter_maskloc,
        blast_message,
    );

    if status != 0 {
        if filter_options_allocated != 0 {
            filter_options = s_blast_filter_options_free(filter_options);
        }
        return status;
    }

    mask_at_hash = s_blast_filter_options_mask_at_hash(filter_options);

    if filter_options_allocated != 0 {
        filter_options = s_blast_filter_options_free(filter_options);
    }

    if mask_at_hash == 0 {
        blast_set_up_mask_query(query_blk, query_info, filter_maskloc, program_number);
    }

    if program_number == eBlastTypeBlastx && (*scoring_options).is_ooframe != 0 {
        blast_create_mixed_frame_dna_translation(query_blk, query_info);
    }

    /* Find complement of the mask locations, for which lookup table will be
     * created. This should only be done if we do want to create a lookup table,
     * i.e. if it is a full search, not a traceback-only search.
     */
    if !lookup_segments.is_null() {
        blast_complement_mask_locations(program_number, query_info, filter_maskloc, lookup_segments);
    }

    if !mask.is_null() {
        if blast_query_is_translated(program_number) != 0 {
            /* Filter locations so far are in protein coordinates;
            convert them back to nucleotide here. */
            blast_mask_loc_protein_to_dna(filter_maskloc, query_info);
        }
        *mask = filter_maskloc;
        filter_maskloc = null_mut();
    } else {
        filter_maskloc = blast_mask_loc_free(filter_maskloc);
    }

    status = blast_setup_score_blk_init(
        query_blk,
        query_info,
        scoring_options,
        program_number,
        sbpp,
        scale_factor,
        blast_message,
        get_path,
    );
    if status != 0 {
        return status;
    }

    status = (blast_setup_validate(query_info, *sbpp) != 0) as i16;
    if status != 0 {
        if (*blast_message).is_null() {
            blast_perror_ex(blast_message, status, c"blast_setup.c".as_ptr(), 661, kBlastMessageNoContext);
        }
        return 1;
    }

    status
}

/// Return the search space appropriate for a given context from
/// a list of tabulated search spaces
/// @param eff_len_options Container for search spaces [in]
/// @param context_index Identifier for the search space to return [in]
/// @param blast_message List of messages, to receive possible warnings [in][out]
/// @return The selected search space
pub unsafe extern "C-unwind" fn s_get_effective_search_space_for_context(
    eff_len_options: *const BlastEffectiveLengthsOptions,
    context_index: i32,
    blast_message: *mut *mut Blast_Message,
) -> i64 {
    let mut retval: i64 = 0;

    if (*eff_len_options).num_searchspaces == 0 {
        retval = 0;
    } else if (*eff_len_options).num_searchspaces == 1 {
        if context_index != 0 {
            blast_message_write(
                blast_message,
                eBlastSevWarning,
                context_index,
                c"One search space is being used for multiple sequences".as_ptr(),
            );
        }
        retval = *(*eff_len_options).searchsp_eff.add(0);
    } else if (*eff_len_options).num_searchspaces > 1 {
        debug_assert!(context_index < (*eff_len_options).num_searchspaces);
        retval = *(*eff_len_options).searchsp_eff.offset(context_index as isize);
    } else {
        abort(); /* should never happen */
    }
    retval
}

/// Function to calculate effective query length and db length as well as
/// effective search space.
/// @param program_number blastn, blastp, blastx, etc. [in]
/// @param scoring_options options for scoring. [in]
/// @param eff_len_params Used to calculate effective lengths [in]
/// @param sbp Karlin-Altschul parameters [out]
/// @param query_info The query information block, which stores the effective
///                   search spaces for all queries [in] [out]
/// @param blast_message Error message [out]
pub unsafe extern "C-unwind" fn blast_calc_eff_lengths(
    program_number: EBlastProgramType,
    scoring_options: *const BlastScoringOptions,
    eff_len_params: *const BlastEffectiveLengthsParameters,
    sbp: *const BlastScoreBlk,
    query_info: *mut BlastQueryInfo,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut alpha: f64 = 0.0;
    let mut beta: f64 = 0.0; /*alpha and beta for new scoring system */
    let mut index: i32; /* loop index. */
    let db_num_seqs: i32; /* number of sequences in database. */
    let mut db_length: i64; /* total length of database. */
    let kbp_ptr: *mut *mut Blast_KarlinBlk; /* Array of Karlin block pointers */
    let eff_len_options: *const BlastEffectiveLengthsOptions = (*eff_len_params).options;

    if query_info.is_null() || sbp.is_null() {
        return -1;
    }

    /* use overriding value from effective lengths options or the real value
    from effective lengths parameters. */
    if (*eff_len_options).db_length > 0 {
        db_length = (*eff_len_options).db_length;
    } else {
        db_length = (*eff_len_params).real_db_length;
    }

    /* If database (subject) length is not available at this stage, and
     * overriding value of effective search space is not provided by user,
     * do nothing.
     * This situation can occur in the initial set up for a non-database search,
     * where each subject is treated as an individual database.
     */
    if db_length == 0 && blast_effective_lengths_options_is_search_space_set(eff_len_options) == 0 {
        return 0;
    }

    if blast_subject_is_translated(program_number) != 0 {
        db_length = db_length / 3;
    }

    if (*eff_len_options).dbseq_num > 0 {
        db_num_seqs = (*eff_len_options).dbseq_num;
    } else {
        db_num_seqs = (*eff_len_params).real_num_seqs;
    }

    /* Mapping does not need length correction */
    if blast_program_is_mapping(program_number) != 0 {
        index = (*query_info).first_context;
        while index <= (*query_info).last_context {
            (*(*query_info).contexts.offset(index as isize)).eff_searchsp = db_length;
            index += 1;
        }

        return 0;
    }

    /* PHI BLAST search space calculation is different. */
    if blast_program_is_phi_blast(program_number) != 0 {
        index = (*query_info).first_context;
        while index <= (*query_info).last_context {
            let effective_search_space: i64 = db_length
                - (db_num_seqs * (*(*query_info).contexts.offset(index as isize)).length_adjustment) as i64;
            (*(*query_info).contexts.offset(index as isize)).eff_searchsp = effective_search_space;
            index += 1;
        }

        return 0;
    }

    /* N.B.: the old code used kbp_gap_std instead of the kbp_gap alias (which
     * could be kbp_gap_psi), hence we duplicate that behavior here */
    kbp_ptr = if (*scoring_options).gapped_calculation != 0 { (*sbp).kbp_gap_std } else { (*sbp).kbp };

    index = (*query_info).first_context;
    while index <= (*query_info).last_context {
        let kbp: *mut Blast_KarlinBlk; /* statistical parameters for the current context */
        let mut length_adjustment: i32 = 0; /* length adjustment for current iteration. */
        let query_length: i32; /* length of an individual query sequence */

        /* Effective search space for a given sequence/strand/frame */
        let mut effective_search_space: i64 =
            s_get_effective_search_space_for_context(eff_len_options, index, blast_message);

        kbp = *kbp_ptr.offset(index as isize);

        if (*(*query_info).contexts.offset(index as isize)).is_valid != 0
            && ({
                query_length = (*(*query_info).contexts.offset(index as isize)).query_length;
                query_length
            }) > 0
        {
            /* Use the correct Karlin block. For blastn, two identical Karlin
             * blocks are allocated for each sequence (one per strand), but we
             * only need one of them.
             */
            if program_number == eBlastTypeBlastn {
                /* Setting reward and penalty to zero is being used to indicate
                 * that matrix scoring should be used for ungapped and gapped
                 * alignment.  For now reward/penalty are being reset to the
                 * default blastn values to not disturb the KA calcs  -RMH- */
                if (*scoring_options).reward == 0 && (*scoring_options).penalty == 0 {
                    blast_get_nucl_alpha_beta(
                        BLAST_REWARD,
                        BLAST_PENALTY,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        *(*sbp).kbp_std.offset(index as isize),
                        (*scoring_options).gapped_calculation,
                        &raw mut alpha,
                        &raw mut beta,
                    );
                } else {
                    blast_get_nucl_alpha_beta(
                        (*scoring_options).reward as i32,
                        (*scoring_options).penalty as i32,
                        (*scoring_options).gap_open,
                        (*scoring_options).gap_extend,
                        *(*sbp).kbp_std.offset(index as isize),
                        (*scoring_options).gapped_calculation,
                        &raw mut alpha,
                        &raw mut beta,
                    );
                }
            } else {
                blast_get_alpha_beta(
                    (*sbp).name,
                    &raw mut alpha,
                    &raw mut beta,
                    (*scoring_options).gapped_calculation,
                    (*scoring_options).gap_open,
                    (*scoring_options).gap_extend,
                    *(*sbp).kbp_std.offset(index as isize),
                );
            }
            blast_compute_length_adjustment(
                (*kbp).k,
                (*kbp).log_k,
                alpha / (*kbp).lambda,
                beta,
                query_length,
                db_length,
                db_num_seqs,
                &raw mut length_adjustment,
            );

            if effective_search_space == 0 {
                /* if the database length was specified, do not
                adjust it when calculating the search space;
                it's counter-intuitive to specify a value and
                not have that value be used */
                /* Changing this rule for now sicne cutoff score depends
                 * on the effective seach space length. SB-902
                 */
                let mut effective_db_length: i64 = db_length - db_num_seqs as i64 * length_adjustment as i64;

                // Just in case effective_db_length < 0
                if effective_db_length <= 0 {
                    effective_db_length = 1;
                }

                effective_search_space = effective_db_length * (query_length - length_adjustment) as i64;
            }
        }
        (*(*query_info).contexts.offset(index as isize)).eff_searchsp = effective_search_space;
        (*(*query_info).contexts.offset(index as isize)).length_adjustment = length_adjustment;
        index += 1;
    }
    0
}

/// Auxiliary function to retrieve the subject's number of sequences and total
/// length.
/// @note In the case of a Blast2Sequences search, this function assumes a
/// single sequence and returns the length of the first sequence only
pub unsafe extern "C-unwind" fn blast_get_subject_totals(
    seqsrc: *const BlastSeqSrc,
    total_length: *mut i64,
    num_seqs: *mut i32,
) {
    debug_assert!(!total_length.is_null() && !num_seqs.is_null());

    *total_length = -1;
    *num_seqs = -1;

    if seqsrc.is_null() {
        return;
    }

    *total_length = blast_seq_src_get_tot_len_stats(seqsrc);
    if *total_length <= 0 {
        *total_length = blast_seq_src_get_tot_len(seqsrc);
    }

    if *total_length > 0 {
        *num_seqs = blast_seq_src_get_num_seqs_stats(seqsrc);
        if *num_seqs <= 0 {
            *num_seqs = blast_seq_src_get_num_seqs(seqsrc);
        }
    } else {
        /* Not a database search; each subject sequence is considered
        individually */
        let mut oid: i32 = 0; /* Get length of first sequence. */
        *total_length = blast_seq_src_get_seq_len(seqsrc, (&raw mut oid).cast()) as i64;
        if *total_length < 0 {
            *total_length = -1;
            *num_seqs = -1;
            return;
        }
        *num_seqs = 1;
    }
}

/// Set up the auxiliary structures for gapped alignment / traceback only
/// @param program_number blastn, blastp, blastx, etc. [in]
/// @param seq_src Sequence source information, with callbacks to get
///                sequences, their lengths, etc. [in]
/// @param scoring_options options for scoring. [in]
/// @param eff_len_options Options overriding real database sizes for
///                        calculating effective lengths [in]
/// @param ext_options options for gapped extension. [in]
/// @param hit_options options for saving hits. [in]
/// @param query_info The query information block [in]
/// @param sbp Contains scoring information. [in]
/// @param score_params Parameters for scoring [out]
/// @param ext_params Parameters for gapped extension [out]
/// @param hit_params Parameters for saving hits [out]
/// @param eff_len_params Parameters for search space calculations [out]
/// @param gap_align Gapped alignment information and allocated memory [out]
pub unsafe extern "C-unwind" fn blast_gap_align_set_up(
    program_number: EBlastProgramType,
    seq_src: *const BlastSeqSrc,
    scoring_options: *const BlastScoringOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    query_info: *mut BlastQueryInfo,
    sbp: *mut BlastScoreBlk,
    score_params: *mut *mut BlastScoringParameters,
    ext_params: *mut *mut BlastExtensionParameters,
    hit_params: *mut *mut BlastHitSavingParameters,
    eff_len_params: *mut *mut BlastEffectiveLengthsParameters,
    gap_align: *mut *mut BlastGapAlignStruct,
) -> i16 {
    let mut status: i16 = 0;
    let max_subject_length: u32;
    let mut min_subject_length: u32;
    let mut total_length: i64 = -1;
    let mut num_seqs: i32 = -1;

    if !seq_src.is_null() {
        total_length = blast_seq_src_get_tot_len_stats(seq_src);
        if total_length <= 0 {
            total_length = blast_seq_src_get_tot_len(seq_src);
        }

        /* Set the database length for new FSC */
        if !(*sbp).gbp.is_null() {
            let mut dbl: i64 = total_length;
            /* Override the database length or set one (e.g., blast2seq). */
            if (*eff_len_options).db_length != 0 {
                dbl = (*eff_len_options).db_length;
            }
            (*(*sbp).gbp).db_length =
                if blast_subject_is_translated(program_number) != 0 { dbl / 3 } else { dbl };
        }

        if total_length > 0 {
            num_seqs = blast_seq_src_get_num_seqs_stats(seq_src);
            if num_seqs <= 0 {
                num_seqs = blast_seq_src_get_num_seqs(seq_src);
            }
        } else {
            /* Not a database search; each subject sequence is considered
            individually */
            let mut oid: i32 = 0; /* Get length of first sequence. */
            total_length = blast_seq_src_get_seq_len(seq_src, (&raw mut oid).cast()) as i64;
            if total_length < 0 {
                total_length = -1;
                num_seqs = -1;
            }
            num_seqs = 1;
        }
    }

    /* Initialize the effective length parameters with real values of
    database length and number of sequences */
    blast_effective_lengths_parameters_new(eff_len_options, total_length, num_seqs, eff_len_params);
    /* Effective lengths are calculated for all programs except PHI BLAST. */
    status =
        blast_calc_eff_lengths(program_number, scoring_options, *eff_len_params, sbp, query_info, null_mut());
    if status != 0 {
        *eff_len_params = blast_effective_lengths_parameters_free(*eff_len_params);
        return status;
    }

    status = blast_scoring_parameters_new(scoring_options, sbp, score_params);
    if status != 0 {
        *eff_len_params = blast_effective_lengths_parameters_free(*eff_len_params);
        *score_params = blast_scoring_parameters_free(*score_params);
        return status;
    }

    status = blast_extension_parameters_new(program_number, ext_options, sbp, query_info, ext_params);
    if status != 0 {
        *eff_len_params = blast_effective_lengths_parameters_free(*eff_len_params);
        *score_params = blast_scoring_parameters_free(*score_params);
        *ext_params = blast_extension_parameters_free(*ext_params);
        return status;
    }

    if !(*sbp).gbp.is_null() {
        min_subject_length = blast_seq_src_get_min_seq_len(seq_src) as u32;
        if blast_subject_is_translated(program_number) != 0 {
            min_subject_length /= 3;
        }
    } else {
        min_subject_length = (total_length / num_seqs as i64) as u32;
    }

    if min_subject_length <= 0 {
        return BLASTERR_SUBJECT_LENGTH_INVALID as i16;
    }

    status = blast_hit_saving_parameters_new(
        program_number,
        hit_options,
        sbp,
        query_info,
        min_subject_length as i32,
        (*(**ext_params).options).composition_based_stats,
        hit_params,
    );
    if status != 0 {
        return status;
    }

    /* To initialize the gapped alignment structure, we need to know the
    maximal subject sequence length */
    max_subject_length = blast_seq_src_get_max_seq_len(seq_src) as u32;

    status = blast_gap_align_struct_new(*score_params, *ext_params, max_subject_length, sbp, gap_align);
    if status != 0 {
        return status;
    }

    status
}

/// Recalculates the parameters that depend on an individual sequence, if
/// this is not a database search.
/// @param program_number BLAST program [in]
/// @param subject_length Length of the current subject sequence [in]
/// @param scoring_options Scoring options [in]
/// @param query_info The query information structure. Effective lengths
///                   are recalculated here. [in] [out]
/// @param sbp Scoring statistical parameters [in]
/// @param hit_params Parameters for saving hits. Score cutoffs are recalculated
///                   here [in] [out]
/// @param word_params Parameters for ungapped extension. Score cutoffs are
///                    recalculated here [in] [out]
/// @param eff_len_params Parameters for effective lengths calculation. Reset
///                       with the current sequence data [in] [out]
pub unsafe extern "C-unwind" fn blast_one_subject_update_parameters(
    program_number: EBlastProgramType,
    subject_length: u32,
    scoring_options: *const BlastScoringOptions,
    query_info: *mut BlastQueryInfo,
    sbp: *const BlastScoreBlk,
    hit_params: *mut BlastHitSavingParameters,
    word_params: *mut BlastInitialWordParameters,
    eff_len_params: *mut BlastEffectiveLengthsParameters,
) -> i16 {
    let mut status: i16 = 0;
    (*eff_len_params).real_db_length = subject_length as i64;
    status =
        blast_calc_eff_lengths(program_number, scoring_options, eff_len_params, sbp, query_info, null_mut());
    if status != 0 {
        return status;
    }
    /* Update cutoff scores in hit saving parameters */
    /* FIXME */
    blast_hit_saving_parameters_update(program_number, sbp, query_info, subject_length as i32, 0, hit_params);

    if !word_params.is_null() {
        /* Update cutoff scores in initial word parameters */
        blast_initial_word_parameters_update(
            program_number,
            hit_params,
            sbp,
            query_info,
            subject_length,
            word_params,
        );
        /* Update the parameters for linking HSPs, if necessary. */
        blast_link_hsp_parameters_update(word_params, hit_params, (*scoring_options).gapped_calculation);
    }
    status
}

/// Adjusts the mask locations coordinates to a sequence interval. Removes those
/// mask locations that do not intersect the interval. Can do this either for all
/// queries or only for the first one.
/// @param mask Structure containing a mask location. [in] [out]
/// @param from Starting offset of a sequence interval [in]
/// @param to Ending offset of a sequence interval [in]
pub unsafe extern "C-unwind" fn blast_seq_loc_restrict_to_interval(
    mask: *mut *mut BlastSeqLoc,
    from: i32,
    mut to: i32,
) {
    let mut head_loc: *mut BlastSeqLoc = null_mut();
    let mut last_loc: *mut BlastSeqLoc = null_mut();
    let mut next_loc: *mut BlastSeqLoc;
    let mut seqloc: *mut BlastSeqLoc;

    to = MAX(to, 0);

    /* If there is no mask, or if both coordinates passed are 0, which indicates
    the full sequence, just return - there is nothing to be done. */
    if mask.is_null() || (*mask).is_null() || from == 0 && to == 0 {
        return;
    }

    seqloc = *mask;
    while !seqloc.is_null() {
        next_loc = (*seqloc).next;
        (*(*seqloc).ssr).left = MAX(0, (*(*seqloc).ssr).left - from);
        (*(*seqloc).ssr).right = MIN((*(*seqloc).ssr).right, to) - from;
        /* If this mask location does not intersect the [from,to] interval,
        do not add it to the newly constructed list and free its contents. */
        if (*(*seqloc).ssr).left > (*(*seqloc).ssr).right {
            /* Shift the pointer to the next link in chain and free this link. */
            if !last_loc.is_null() {
                (*last_loc).next = (*seqloc).next;
            }
            seqloc = blast_seq_loc_node_free(seqloc);
        } else if head_loc.is_null() {
            /* First time a mask was found within the range. */
            last_loc = seqloc;
            head_loc = last_loc;
        } else {
            /* Append to the previous masks. */
            (*last_loc).next = seqloc;
            last_loc = (*last_loc).next;
        }
        seqloc = next_loc;
    }
    *mask = head_loc;
}

/// In a PHI BLAST search, adds pattern information to the BlastQueryInfo
/// structure.
/// @param program Type of PHI BLAST program [in]
/// @param pattern_blk Auxiliary pattern items structure [in]
/// @param query Query sequence [in]
/// @param lookup_segments Locations on query sequence to find pattern on [in]
/// @param query_info Query information structure, where pattern occurrences
///                   will be saved. [in][out]
/// @param blast_message will be filled in if pattern not found on query [in][out]
/// @return Status, 0 on success, -1 on error.
pub unsafe extern "C-unwind" fn blast_set_phi_pattern_info(
    program: EBlastProgramType,
    pattern_blk: *const SPHIPatternSearchBlk,
    query: *const BLAST_SequenceBlk,
    lookup_segments: *const BlastSeqLoc,
    query_info: *mut BlastQueryInfo,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let k_is_na: Boolean = (program == eBlastTypePhiBlastn) as Boolean;
    let mut num_patterns: i32 = 0;

    debug_assert!(blast_program_is_phi_blast(program) != 0);
    debug_assert!(!query_info.is_null() && !pattern_blk.is_null());

    (*query_info).pattern_info = sphi_query_info_new();

    /* If pattern is not found in query, return failure status. */
    num_patterns = phi_get_pattern_occurrences(pattern_blk, query, lookup_segments, k_is_na, query_info);
    if num_patterns == 0 {
        let mut buffer: [c_char; 512] = [0; 512];
        snprintf(
            buffer.as_mut_ptr(),
            size_of_val(&buffer),
            c"The pattern %s was not found in the query.".as_ptr(),
            (*pattern_blk).pattern,
        );
        if !blast_message.is_null() {
            blast_message_write(blast_message, eBlastSevWarning, kBlastMessageNoContext, buffer.as_mut_ptr());
        }
        return -1;
    } else if num_patterns == INT4_MAX {
        let mut buffer: [c_char; 512] = [0; 512];
        snprintf(
            buffer.as_mut_ptr(),
            size_of_val(&buffer),
            c"The pattern (%s) may not cover the entire query.".as_ptr(),
            (*pattern_blk).pattern,
        );
        if !blast_message.is_null() {
            blast_message_write(blast_message, eBlastSevWarning, kBlastMessageNoContext, buffer.as_mut_ptr());
        }
        return -1;
    } else if num_patterns < 0 {
        return -1;
    }

    /* Save pattern probability, because it needs to be passed back to
    formatting stage, where lookup table will not be available. */
    (*(*query_info).pattern_info).probability = (*pattern_blk).pattern_probability;

    /* Also needed for formatting. */
    (*(*query_info).pattern_info).pattern =
        blast_mem_dup((*pattern_blk).pattern.cast(), 1 + strlen((*pattern_blk).pattern)).cast();

    /* Save minimal pattern length in the length adjustment field, because
    that is essentially its meaning. */
    (*(*query_info).contexts.add(0)).length_adjustment = (*pattern_blk).min_pattern_match_length;

    0
}
