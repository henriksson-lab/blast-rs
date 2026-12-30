//! Port of `include/algo/blast/core/blast_kappa.h` and `src/algo/blast/core/blast_kappa.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use libc::{calloc, free, malloc, memcpy, memset, strcmp, strdup, strlen};
use crate::algo::blast::composition_adjustment::compo_heap::{BlastCompo_Heap, blast_compo_heap_initialize, blast_compo_heap_insert, blast_compo_heap_pop, blast_compo_heap_release, blast_compo_heap_would_insert};
use crate::algo::blast::composition_adjustment::composition_adjustment::{Blast_CompositionWorkspace, Blast_MatrixInfo, blast_composition_workspace_free, blast_composition_workspace_init, blast_composition_workspace_new, blast_int4_matrix_from_freq, blast_matrix_info_new, blast_read_aa_composition, eStopChar, eXchar};
use crate::algo::blast::composition_adjustment::composition_constants::{ECompoAdjustModes, EMatrixAdjustRule, eCompoScaleOldMatrix, eCompositionBasedStats, eCompositionMatrixAdjust, eDontAdjustMatrix, eNoCompositionBasedStats};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_frequency_data_is_available;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::{nlm_int4_matrix_free, nlm_int4_matrix_new};
use crate::algo::blast::composition_adjustment::redo_alignment::{BlastCompo_Alignment, BlastCompo_GappingParams, BlastCompo_MatchingSequence, BlastCompo_QueryInfo, BlastCompo_SequenceData, BlastCompo_SequenceRange, Blast_RedoAlignCallbacks, Blast_RedoAlignParams, blast_compo_alignment_new, blast_compo_alignments_free, blast_compo_early_termination, blast_redo_align_params_free, blast_redo_align_params_new, blast_redo_one_match, blast_redo_one_match_smith_waterman};
use crate::algo::blast::composition_adjustment::smith_waterman::{Blast_ForbiddenRanges, blast_forbidden_ranges_initialize, blast_forbidden_ranges_release};
use crate::algo::blast::composition_adjustment::unified_pvalues::blast_overall_p_value;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc, CODON_LENGTH, SBlastTargetTranslation, sfree};
use crate::algo::blast::core::blast_encoding::{BLASTAA_SIZE, EBlastEncoding, eBlastEncodingNcbi4na, eBlastEncodingProtein};
use crate::algo::blast::core::blast_filter::{blast_filtering_options_from_string, blast_mask_the_residues, blast_seq_loc_free, blast_set_up_filter};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, BlastGapDP, align_ex, blast_gap_align_struct_free, blast_gap_align_struct_new, blast_gapped_alignment_with_traceback, blast_prelim_edit_block_to_gap_edit_script};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, blast_hit_list_free, blast_hit_list_new, blast_hit_list_update, blast_hsp_free, blast_hsp_get_num_identities_and_positives, blast_hsp_get_target_translation, blast_hsp_init, blast_hsp_list_free, blast_hsp_list_get_evalues, blast_hsp_list_new, blast_hsp_list_reap_by_evalue, blast_hsp_list_save_hsp, blast_hsp_list_sort_by_score, blast_hsp_list_swap, blast_hsp_results_free, blast_hsp_results_new, blast_hsp_results_reverse_order};
use crate::algo::blast::core::blast_hits_priv::CONTAINED_IN_HSP;
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, blast_hsp_stream_read, blast_hsp_stream_t_back_close, kBlastHSPStream_Eof};
use crate::algo::blast::core::blast_options::{BlastExtensionOptions, BlastScoringOptions, PSIBlastOptions, PSI_INCLUSION_ETHRESH, SBlastFilterOptions, eSmithWatermanTbck, s_blast_filter_options_free};
use crate::algo::blast::core::blast_parameters::{BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_posit::{Kappa_compactSearchItems, Kappa_posSearchItems, kappa_compact_search_items_free, kappa_compact_search_items_new, kappa_impala_scaling, kappa_pos_search_items_free, kappa_pos_search_items_new};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_query_is_pssm, blast_subject_is_translated, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypePsiBlast, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastn};
use crate::algo::blast::core::blast_psi_priv::{_PSIInternalPssmData, _psi_convert_freq_ratios_to_pssm, _psi_copy_matrix_double, _psi_copy_matrix_int, _psi_internal_pssm_data_free, _psi_internal_pssm_data_new};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo};
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, BlastSeqSrcGetSeqArg, BlastSeqSrcSetRangesArg, blast_seq_src_copy, blast_seq_src_free, blast_seq_src_get_max_seq_len, blast_seq_src_get_seq_len, blast_seq_src_get_sequence, blast_seq_src_get_supports_partial_fetching, blast_seq_src_release_sequence};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_GumbelBlk, Blast_KarlinBlk, Blast_ScoreFreq, SBlastScoreMatrix, SPsiBlastScoreMatrix, blast_karlin_blk_copy, blast_karlin_blk_free, blast_karlin_blk_new, blast_karlin_eto_p, blast_karlin_lambda_nr, blast_karlin_pto_e, blast_score_blk_free, blast_score_blk_new, blast_score_freq_new, s_psi_blast_score_matrix_new};
use crate::algo::blast::core::blast_traceback::{blast_setup_partial_fetching, blast_traceback_get_encoding};
use crate::algo::blast::core::blast_traceback_mt_priv::{SThreadLocalData, SThreadLocalDataArray, s_thread_local_data_array_consolidate_results, s_thread_local_data_array_new, s_thread_local_data_free};
use crate::algo::blast::core::blast_util::{blast_get_partial_translation, blast_get_standard_aa_probabilities, blast_sequence_blk_free, blast_target_translation_free, blast_target_translation_new};
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript, GapPrelimEditBlock, GapPrelimEditScript, GapStateArrayStruct, gap_edit_script_delete, gap_prelim_edit_block_reset};
use crate::algo::blast::core::gencode_singleton::gen_code_singleton_find;
use crate::algo::blast::core::greedy_align::SGreedyAlignMem;
use crate::algo::blast::core::link_hsps::blast_link_hsps;
use crate::algo::blast::core::matrix_freq_ratios::{SFreqRatios, _psi_matrix_frequency_ratios_free, _psi_matrix_frequency_ratios_new};
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, MAX, MIN, NCBIMATH_LN2, TRUE};
use ncbi_toolkit::c_compat::{log, post_inc};

// ===== src/algo/blast/core/blast_kappa.c =====

pub const KAPPA_BLASTP_NO_SEG_SEQUENCE: i32 = 0;

pub const KAPPA_TBLASTN_NO_SEG_SEQUENCE: i32 = 0;

/// Given a list of HSPs with (possibly) high-precision scores, rescale
/// the scores to have standard precision and set the scale-independent
/// bit scores.  This routine does *not* resort the list; it is assumed
/// that the list is already sorted according to e-values that have been
/// computed using the initial, higher-precision scores.
///
/// @param hsp_list          the HSP list
/// @param logK              Karlin-Altschul statistical parameter [in]
/// @param lambda            Karlin-Altschul statistical parameter [in]
/// @param scoreDivisor      the value by which reported scores are to be
pub unsafe extern "C-unwind" fn s_hsp_list_normalize_scores(
    hsp_list: *mut BlastHSPList,
    lambda: f64,
    log_k: f64,
    score_divisor: f64,
) {
    let mut hsp_index: i32;
    hsp_index = 0;
    while hsp_index < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(hsp_index as isize);

        (*hsp).score = blast_nint((*hsp).score as f64 / score_divisor) as i32;
        /* Compute the bit score using the newly computed scaled score. */
        (*hsp).bit_score = ((*hsp).score as f64 * lambda * score_divisor - log_k) / NCBIMATH_LN2;
        hsp_index += 1;
    }
}

/// Adjusts the E-values in a BLAST_HitList to be composites of
/// a composition-based P-value and a score/alignment-based P-value
///
/// @param hsp_list           the hitlist whose E-values need to be adjusted
/// @param comp_p_value      P-value from sequence composition
/// @param seqSrc            a source of sequence data
/// @param subject_length    length of database sequence
/// @param query_context     info about this query context; needed when
///                          multiple queries are being used
/// @param LambdaRatio       the ratio between the observed value of Lambda
///                          and the predicted value of lambda (used to print
///                          diagnostics)
/// @param subject_id        the subject id of this sequence (used to print
///                          diagnostics)
pub unsafe extern "C-unwind" fn s_adjust_evalues_for_composition(
    hsp_list: *mut BlastHSPList,
    comp_p_value: f64,
    seq_src: *const BlastSeqSrc,
    subject_length: i32,
    query_context: *const BlastContextInfo,
    lambda_ratio: f64,
    subject_id: i32,
) {
    /* Smallest observed evalue after adjustment */
    let mut best_evalue: f64 = f64::MAX;

    /* True length of the query */
    let query_length: i32 = (*query_context).query_length;
    /* Length adjustment to compensate for edge effects */
    let length_adjustment: i32 = (*query_context).length_adjustment;

    /* Effective lengths of the query, subject, and database */
    let query_eff: f64 = MAX(query_length - length_adjustment, 1) as f64;
    let subject_eff: f64 = MAX((subject_length - length_adjustment) as f64, 1.0);
    let dblen_eff: f64 = (*query_context).eff_searchsp as f64 / query_eff;

    /* Scale factor to convert the database E-value to the sequence E-value */
    let db_to_sequence_scale: f64 = subject_eff / dblen_eff;

    let mut hsp_index: i32;
    hsp_index = 0;
    while hsp_index < (*hsp_list).hspcnt {
        /* for all HSPs */
        let align_p_value: f64; /* P-value for the alignment score */
        let combined_p_value: f64; /* combination of two P-values */

        /* HSP for this iteration */
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(hsp_index as isize);
        /* Original E-value, saved if diagnostics are printed. */
        (*hsp).evalue *= db_to_sequence_scale;

        align_p_value = blast_karlin_eto_p((*hsp).evalue);
        combined_p_value = blast_overall_p_value(comp_p_value, align_p_value);
        (*hsp).evalue = blast_karlin_pto_e(combined_p_value);
        (*hsp).evalue /= db_to_sequence_scale;

        if (*hsp).evalue < best_evalue {
            best_evalue = (*hsp).evalue;
        }
        /*GI of a sequence*/
        /*list of GI's for a sequence*/
        hsp_index += 1;
    } /* end for all HSPs */

    (*hsp_list).best_evalue = best_evalue;

    /* suppress unused parameter warnings if diagnostics are not printed */
    let _ = seq_src;
    let _ = query_length;
    let _ = lambda_ratio;
    let _ = subject_id;
}

/// Remove from a hitlist all HSPs that are completely contained in an
/// HSP that occurs earlier in the list and that:
/// - is on the same strand; and
/// - has equal or greater score.  T
/// The hitlist should be sorted by some measure of significance before
/// this routine is called.
/// @param hsp_array         array to be reaped
/// @param hspcnt            length of hsp_array
pub unsafe extern "C-unwind" fn s_hitlist_reap_contained(hsp_array: *mut *mut BlastHSP, hspcnt: *mut i32) {
    let mut iread: i32; /* iteration index used to read the hitlist */
    let mut iwrite: i32; /* iteration index used to write to the hitlist */
    let old_hspcnt: i32; /* number of HSPs in the hitlist on entry */

    old_hspcnt = *hspcnt;

    iread = 1;
    while iread < *hspcnt {
        /* for all HSPs in the hitlist */
        let mut iread_back: i32; /* iterator over indices less than iread */
        let mut hsp1: *mut BlastHSP; /* an HSP that is a candidate for deletion */

        hsp1 = *hsp_array.offset(iread as isize);
        iread_back = 0;
        while iread_back < iread && !hsp1.is_null() {
            /* for all HSPs before hsp1 in the hitlist and while hsp1
             * has not been deleted */
            /* an HSP that occurs earlier in hsp_array
             * than hsp1 */
            let hsp2: *mut BlastHSP;
            hsp2 = *hsp_array.offset(iread_back as isize);

            if hsp2.is_null() {
                /* hsp2 was deleted in a prior iteration. */
                iread_back += 1;
                continue;
            }
            if (*hsp2).query.frame == (*hsp1).query.frame && (*hsp2).subject.frame == (*hsp1).subject.frame {
                /* hsp1 and hsp2 are in the same query/subject frame. */
                if CONTAINED_IN_HSP(
                    (*hsp2).query.offset,
                    (*hsp2).query.end,
                    (*hsp1).query.offset,
                    (*hsp2).subject.offset,
                    (*hsp2).subject.end,
                    (*hsp1).subject.offset,
                ) != 0
                    && CONTAINED_IN_HSP(
                        (*hsp2).query.offset,
                        (*hsp2).query.end,
                        (*hsp1).query.end,
                        (*hsp2).subject.offset,
                        (*hsp2).subject.end,
                        (*hsp1).subject.end,
                    ) != 0
                    && (*hsp1).score <= (*hsp2).score
                {
                    *hsp_array.offset(iread as isize) = blast_hsp_free(*hsp_array.offset(iread as isize));
                    hsp1 = *hsp_array.offset(iread as isize);
                }
            } /* end if hsp1 and hsp2 are in the same query/subject frame */
            iread_back += 1;
        } /* end for all HSPs before hsp1 in the hitlist */
        iread += 1;
    } /* end for all HSPs in the hitlist */

    /* Condense the hsp_array, removing any NULL items. */
    iwrite = 0;
    iread = 0;
    while iread < *hspcnt {
        if !(*hsp_array.offset(iread as isize)).is_null() {
            *hsp_array.offset(post_inc!(iwrite) as isize) = *hsp_array.offset(iread as isize);
        }
        iread += 1;
    }
    *hspcnt = iwrite;
    /* Fill the remaining memory in hsp_array with NULL pointers. */
    while iwrite < old_hspcnt {
        *hsp_array.offset(iwrite as isize) = null_mut();
        iwrite += 1;
    }
}

/// A callback used to free an EditScript that has been stored in a
/// BlastCompo_Alignment.
pub unsafe extern "C-unwind" fn s_free_edit_script(edit_script: *mut c_void) {
    if !edit_script.is_null() {
        gap_edit_script_delete(edit_script.cast());
    }
}

/// Converts a list of objects of type BlastCompo_Alignment to an
/// new object of type BlastHSPList and returns the result. Conversion
/// in this direction is lossless.  The list passed to this routine is
/// freed to ensure that there is no aliasing of fields between the
/// list of BlastCompo_Alignments and the new hitlist.
///
/// @param hsp_list   The hsp_list to populate
/// @param alignments A list of distinct alignments; freed before return [in]
/// @param oid        Ordinal id of a database sequence [in]
/// @param queryInfo  information about all queries in this search [in]
/// @param frame     query frame
/// @return Allocated and filled BlastHSPList structure.
pub unsafe extern "C-unwind" fn s_hsp_list_from_distinct_alignments(
    mut hsp_list: *mut BlastHSPList,
    alignments: *mut *mut BlastCompo_Alignment,
    oid: i32,
    _query_info: *const BlastQueryInfo,
    frame: i32,
) -> i32 {
    let mut status: i32 = 0; /* return code for any routine called */
    /* dummy constant to use when a
    parameter value is not known */
    static unknown_value: i32 = 0;
    let mut align: *mut BlastCompo_Alignment; /* an alignment in the list */

    if hsp_list.is_null() {
        return -1;
    }
    (*hsp_list).oid = oid;

    align = *alignments;
    while !align.is_null() {
        let mut new_hsp: *mut BlastHSP = null_mut();
        let mut edit_script: *mut GapEditScript = (*align).context.cast();
        (*align).context = null_mut();

        status = blast_hsp_init(
            (*align).query_start,
            (*align).query_end,
            (*align).match_start,
            (*align).match_end,
            unknown_value,
            unknown_value,
            (*align).query_index,
            frame as i16,
            (*align).frame as i16,
            (*align).score,
            &raw mut edit_script,
            &raw mut new_hsp,
        ) as i32;
        match (*align).matrix_adjust_rule {
            eDontAdjustMatrix => {
                (*new_hsp).comp_adjustment_method = eNoCompositionBasedStats as i16;
            }
            eCompoScaleOldMatrix => {
                (*new_hsp).comp_adjustment_method = eCompositionBasedStats as i16;
            }
            _ => {
                (*new_hsp).comp_adjustment_method = eCompositionMatrixAdjust as i16;
            }
        }
        if status != 0 {
            break;
        }
        /* At this point, the subject and possibly the query sequence have
         * been filtered; since it is not clear that num_ident of the
         * filtered sequences, rather than the original, is desired,
         * explicitly leave num_ident blank. */
        (*new_hsp).num_ident = 0;

        status = blast_hsp_list_save_hsp(hsp_list, new_hsp) as i32;
        if status != 0 {
            break;
        }
        align = (*align).next;
    }
    if status == 0 {
        blast_compo_alignments_free(alignments, Some(s_free_edit_script));
        blast_hsp_list_sort_by_score(hsp_list);
    } else {
        hsp_list = blast_hsp_list_free(hsp_list);
    }
    0
}

pub unsafe extern "C-unwind" fn s_get_subject_length(
    total_subj_length: i32,
    program_number: EBlastProgramType,
) -> i32 {
    if program_number == eBlastTypeRpsTblastn {
        ((total_subj_length - 5) / 2 + 2 - 1) / 3
    } else {
        total_subj_length
    }
}

/// Adding evalues to a list of HSPs and remove those that do not have
/// sufficiently good (low) evalue.
///
/// @param *pbestScore      best (highest) score in the list
/// @param *pbestEvalue     best (lowest) evalue in the list
/// @param hsp_list         the list
/// @param seqSrc            a source of sequence data
/// @param subject_length   length of the subject sequence
/// @param program_number   the type of BLAST search being performed
/// @param queryInfo        information about the queries
/// @param context_index      the index of the query corresponding to
///                         the HSPs in hsp_list
/// @param sbp              the score block for this search
/// @param hitParams        parameters used to assign evalues and
///                         decide whether to save hits.
/// @param pvalueForThisPair  composition p-value
/// @param LambdaRatio        lambda ratio, if available
/// @param subject_id         index of subject
///
/// @return 0 on success; -1 on failure (can fail because some methods
///         of generating evalues use auxiliary structures)
pub unsafe extern "C-unwind" fn s_hitlist_evaluate_and_purge(
    pbest_score: *mut i32,
    pbest_evalue: *mut f64,
    hsp_list: *mut BlastHSPList,
    seq_src: *const BlastSeqSrc,
    subject_length: i32,
    program_number: EBlastProgramType,
    query_info: *const BlastQueryInfo,
    context_index: i32,
    sbp: *mut BlastScoreBlk,
    hit_params: *const BlastHitSavingParameters,
    pvalue_for_this_pair: f64,
    lambda_ratio: f64,
    subject_id: i32,
) -> i32 {
    let mut status: i32 = 0;
    *pbest_evalue = f64::MAX;
    *pbest_score = 0;
    if (*hit_params).do_sum_stats != 0 {
        status = blast_link_hsps(
            program_number,
            hsp_list,
            query_info,
            subject_length,
            sbp,
            (*hit_params).link_hsp_params,
            TRUE,
        ) as i32;
    } else {
        /* use a non-zero gap decay
        only when linking HSPs */
        /* Use scaling factor equal to
        1, because both scores and
        Lambda are scaled, so they
        will cancel each other. */
        status = blast_hsp_list_get_evalues(
            program_number,
            query_info,
            s_get_subject_length(subject_length, program_number),
            hsp_list,
            TRUE,
            FALSE,
            sbp,
            0.0,
            1.0,
        ) as i32;
    }
    if eBlastTypeBlastp == program_number || eBlastTypeBlastx == program_number {
        if 0.0 <= pvalue_for_this_pair && pvalue_for_this_pair <= 1.0 {
            s_adjust_evalues_for_composition(
                hsp_list,
                pvalue_for_this_pair,
                seq_src,
                subject_length,
                (*query_info).contexts.offset(context_index as isize),
                lambda_ratio,
                subject_id,
            );
        }
    }
    if status == 0 {
        blast_hsp_list_reap_by_evalue(hsp_list, (*hit_params).options);
        if (*hsp_list).hspcnt > 0 {
            *pbest_evalue = (*hsp_list).best_evalue;
            *pbest_score = (**(*hsp_list).hsp_array.add(0)).score;
        }
    }
    if status == 0 { 0 } else { -1 }
}

/// Compute the number of identities for the HSPs in the hsp_list
/// @note Should work for blastp and tblastn now.
///
/// @param query_blk the query sequence data [in]
/// @param query_info structure describing the query_blk structure [in]
/// @param seq_src source of subject sequence data [in]
/// @param hsp_list list of HSPs to be processed [in|out]
/// @param scoring_options scoring options [in]
/// @gen_code_string Genetic code for tblastn [in]
pub unsafe extern "C-unwind" fn s_compute_num_identities(
    query_blk: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    mut subject_blk: *mut BLAST_SequenceBlk,
    seq_src: *const BlastSeqSrc,
    hsp_list: *mut BlastHSPList,
    scoring_options: *const BlastScoringOptions,
    gen_code_string: *const u8,
    sbp: *const BlastScoreBlk,
    ranges: *mut BlastSeqSrcSetRangesArg,
) {
    let mut query: *mut u8 = null_mut();
    let mut query_nomask: *mut u8 = null_mut();
    let mut subject: *mut u8 = null_mut();
    let program_number: EBlastProgramType = (*scoring_options).program_number;
    let k_is_out_of_frame: Boolean = (*scoring_options).is_ooframe;
    let encoding: EBlastEncoding = blast_traceback_get_encoding(program_number);
    let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
    let mut status: i16 = 0;
    let mut i: i32;
    let mut target_t: *mut SBlastTargetTranslation = null_mut();

    if hsp_list.is_null() {
        return;
    }

    /* Initialize the subject */
    if !seq_src.is_null() {
        memset((&raw mut seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());
        seq_arg.oid = (*hsp_list).oid;
        seq_arg.encoding = encoding;
        seq_arg.check_oid_exclusion = TRUE;
        seq_arg.ranges = ranges;
        status = blast_seq_src_get_sequence(seq_src, (&raw mut seq_arg).cast::<c_void>().cast());
        debug_assert!(status == 0);
        let _ = status; /* to pacify compiler warning */

        if program_number == eBlastTypeTblastn {
            subject_blk = seq_arg.seq;
            blast_target_translation_new(
                subject_blk,
                gen_code_string,
                eBlastTypeTblastn,
                k_is_out_of_frame,
                &raw mut target_t,
            );
        } else {
            subject = (*seq_arg.seq).sequence;
        }
    } else {
        subject = (*subject_blk).sequence;
    }

    i = 0;
    while i < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(i as isize);

        /* Initialize the query */
        if program_number == eBlastTypeBlastx && k_is_out_of_frame != 0 {
            let context: i32 = (*hsp).context - (*hsp).context % CODON_LENGTH;
            let context_offset: i32 = (*(*query_info).contexts.offset(context as isize)).query_offset;
            query = (*query_blk).oof_sequence.offset(CODON_LENGTH as isize).offset(context_offset as isize);
            query_nomask =
                (*query_blk).oof_sequence.offset(CODON_LENGTH as isize).offset(context_offset as isize);
        } else {
            query = (*query_blk)
                .sequence
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
            query_nomask = (*query_blk)
                .sequence_nomask
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
        }

        /* Translate subject if needed. */
        if program_number == eBlastTypeTblastn {
            let target_sequence: *const u8 = blast_hsp_get_target_translation(target_t, hsp, null_mut());
            status = blast_hsp_get_num_identities_and_positives(
                query,
                target_sequence,
                hsp,
                scoring_options,
                null_mut(),
                sbp,
            );
        } else {
            status = blast_hsp_get_num_identities_and_positives(
                query_nomask,
                subject,
                hsp,
                scoring_options,
                null_mut(),
                sbp,
            );
        }

        debug_assert!(status == 0);
        i += 1;
    }
    target_t = blast_target_translation_free(target_t);
    if !seq_src.is_null() {
        // ranges allocated outside of this fcuntion
        seq_arg.ranges = null_mut();
        blast_seq_src_release_sequence(seq_src, (&raw mut seq_arg).cast::<c_void>().cast());
        blast_sequence_blk_free(seq_arg.seq);
    }
}

/// A callback routine: compute lambda for the given score
/// probabilities.
/// (@sa calc_lambda_type).
pub unsafe extern "C-unwind" fn s_calc_lambda(probs: *mut f64, min_score: i32, max_score: i32, lambda0: f64) -> f64 {
    let mut i: i32; /* loop index */
    let score_range: i32; /* range of possible scores */
    let mut avg: f64; /* expected score of aligning two characters */
    let mut freq: Blast_ScoreFreq = core::mem::zeroed(); /* score frequency data */

    score_range = max_score - min_score + 1;
    avg = 0.0;
    i = 0;
    while i < score_range {
        avg += (min_score + i) as f64 * *probs.offset(i as isize);
        i += 1;
    }
    freq.score_min = min_score;
    freq.score_max = max_score;
    freq.obs_min = min_score;
    freq.obs_max = max_score;
    freq.sprob0 = probs;
    freq.sprob = probs.offset(-min_score as isize);
    freq.score_avg = avg;

    blast_karlin_lambda_nr(&raw mut freq, lambda0)
}

/// Fill a two-dimensional array with the frequency ratios that
/// underlie a position specific score matrix (PSSM).
///
/// @param returnRatios     a two-dimensional array with BLASTAA_SIZE
///                         columns
/// @param numPositions     the number of rows in returnRatios
/// @param query            query sequence data, of length numPositions
/// @param matrixName       the name of the position independent matrix
///                         corresponding to this PSSM
/// @param startNumerator   position-specific data used to generate the
///                         PSSM
/// @return   0 on success; -1 if the named matrix isn't known, or if
///           there was a memory error
/// @todo find out what start numerator is.
pub unsafe extern "C-unwind" fn s_get_pos_based_start_freq_ratios(
    return_ratios: *mut *mut f64,
    num_positions: i32,
    query: *mut u8,
    matrix_name: *const c_char,
    start_numerator: *mut *mut f64,
) -> i32 {
    let mut i: i32;
    let mut j: i32; /* loop indices */
    /* frequency ratios for the
    named matrix. */
    let mut std_freq_ratios: *mut SFreqRatios = null_mut();
    /* probabilities of each
    letter*/
    let mut standard_prob: *mut f64;
    /* values below this cutoff
    are treated specially */
    let k_pos_epsilon: f64 = 0.0001;

    std_freq_ratios = _psi_matrix_frequency_ratios_new(matrix_name);
    if std_freq_ratios.is_null() {
        return -1;
    }
    i = 0;
    while i < num_positions {
        j = 0;
        while j < BLASTAA_SIZE {
            *(*return_ratios.offset(i as isize)).offset(j as isize) =
                *(*(*std_freq_ratios).data.add(*query.offset(i as isize) as usize)).offset(j as isize);
            j += 1;
        }
        i += 1;
    }
    std_freq_ratios = _psi_matrix_frequency_ratios_free(std_freq_ratios);

    standard_prob = blast_get_standard_aa_probabilities();
    if standard_prob.is_null() {
        return -1;
    }
    /*reverse multiplication done in posit.c*/
    i = 0;
    while i < num_positions {
        j = 0;
        while j < BLASTAA_SIZE {
            if *standard_prob.add(*query.offset(i as isize) as usize) > k_pos_epsilon
                && *standard_prob.offset(j as isize) > k_pos_epsilon
                && j != eStopChar
                && j != eXchar
                && *(*start_numerator.offset(i as isize)).offset(j as isize) > k_pos_epsilon
            {
                *(*return_ratios.offset(i as isize)).offset(j as isize) =
                    *(*start_numerator.offset(i as isize)).offset(j as isize)
                        / *standard_prob.offset(j as isize);
            }
            j += 1;
        }
        i += 1;
    }
    sfree!(standard_prob);

    0
}

/// Fill a two-dimensional array with the frequency ratios that underlie the
/// named score matrix.
///
/// @param returnRatios  a two-dimensional array of size
///                      BLASTAA_SIZE x  BLASTAA_SIZE
/// @param matrixName    the name of a matrix
/// @return   0 on success; -1 if the named matrix isn't known, or if
///           there was a memory error
pub unsafe extern "C-unwind" fn s_get_start_freq_ratios(
    return_ratios: *mut *mut f64,
    matrix_name: *const c_char,
) -> i32 {
    /* Loop indices */
    let mut i: i32;
    let mut j: i32;
    /* Frequency ratios for the matrix */
    let mut std_freq_ratios: *mut SFreqRatios = null_mut();

    std_freq_ratios = _psi_matrix_frequency_ratios_new(matrix_name);
    if std_freq_ratios.is_null() {
        return -1;
    }
    i = 0;
    while i < BLASTAA_SIZE {
        j = 0;
        while j < BLASTAA_SIZE {
            *(*return_ratios.offset(i as isize)).offset(j as isize) =
                *(*(*std_freq_ratios).data.offset(i as isize)).offset(j as isize);
            j += 1;
        }
        i += 1;
    }
    std_freq_ratios = _psi_matrix_frequency_ratios_free(std_freq_ratios);

    0
}

/// SCALING_FACTOR is a multiplicative factor used to get more bits of
/// precision in the integer matrix scores. It cannot be arbitrarily
/// large because we do not want total alignment scores to exceed
/// -(BLAST_SCORE_MIN)
pub const SCALING_FACTOR: i32 = 32;

/// Produce a scaled-up version of the position-specific matrix
/// with a given set of position-specific residue frequencies.
///
/// @param fillPosMatrix     is the matrix to be filled
/// @param matrixName        name of the standard substitution matrix [in]
/// @param posFreqs          PSSM's frequency ratios [in]
/// @param query             Query sequence data [in]
/// @param queryLength       Length of the query sequence above [in]
/// @param sbp               stores various parameters of the search
/// @param scale_factor      amount by which ungapped parameters should be
///                          scaled.
/// @return 0 on success; -1 on failure
pub unsafe extern "C-unwind" fn s_scale_pos_matrix(
    fill_pos_matrix: *mut *mut i32,
    matrix_name: *const c_char,
    pos_freqs: *mut *mut f64,
    query: *mut u8,
    query_length: i32,
    sbp: *mut BlastScoreBlk,
    scale_factor: f64,
) -> i32 {
    /* Data used by scaling routines */
    let mut pos_search: *mut Kappa_posSearchItems = null_mut();
    /* A reduced collection of search parameters used by PSI-blast */
    let mut compact_search: *mut Kappa_compactSearchItems = null_mut();
    /* Representation of a PSSM internal to PSI-blast */
    let mut internal_pssm: *mut _PSIInternalPssmData = null_mut();
    /* return code */
    let mut status: i32 = 0;
    'cleanup: {
        pos_search = kappa_pos_search_items_new(query_length as u32, matrix_name, fill_pos_matrix, pos_freqs);
        compact_search = kappa_compact_search_items_new(query, query_length as u32, sbp);
        /* Copy data into new structures */
        internal_pssm = _psi_internal_pssm_data_new(query_length as u32, BLASTAA_SIZE as u32);
        if pos_search.is_null() || compact_search.is_null() || internal_pssm.is_null() {
            status = -1;
            break 'cleanup;
        }
        _psi_copy_matrix_int(
            (*internal_pssm).pssm,
            (*pos_search).pos_matrix,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        _psi_copy_matrix_int(
            (*internal_pssm).scaled_pssm,
            (*pos_search).pos_private_matrix,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        _psi_copy_matrix_double(
            (*internal_pssm).freq_ratios,
            (*pos_search).pos_freqs,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        status = _psi_convert_freq_ratios_to_pssm(internal_pssm, query, sbp, (*compact_search).standard_prob);
        if status != 0 {
            break 'cleanup;
        }
        /* Copy data from new structures to posSearchItems */
        _psi_copy_matrix_int(
            (*pos_search).pos_matrix,
            (*internal_pssm).pssm,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        _psi_copy_matrix_int(
            (*pos_search).pos_private_matrix,
            (*internal_pssm).scaled_pssm,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        _psi_copy_matrix_double(
            (*pos_search).pos_freqs,
            (*internal_pssm).freq_ratios,
            (*internal_pssm).ncols,
            (*internal_pssm).nrows,
        );
        status = kappa_impala_scaling(pos_search, compact_search, scale_factor, FALSE, sbp);
    }
    internal_pssm = _psi_internal_pssm_data_free(internal_pssm);
    pos_search = kappa_pos_search_items_free(pos_search);
    compact_search = kappa_compact_search_items_free(compact_search);

    status
}

/// Convert an array of HSPs to a list of BlastCompo_Alignment objects.
/// The context field of each BlastCompo_Alignment is set to point to the
/// corresponding HSP.
///
/// @param self                 the array of alignment to be filled
/// @param numAligns            number of alignments
/// @param hsp_array             an array of HSPs
/// @param hspcnt                the length of hsp_array
/// @param init_context          the initial context to process
/// @param queryInfo            information about the concatenated query
/// @param localScalingFactor    the amount by which this search is scaled
///
/// @return the new list of alignments; or NULL if there is an out-of-memory
///         error (or if the original array is empty)
pub unsafe extern "C-unwind" fn s_result_hsp_to_distinct_align(
    self_: *mut *mut BlastCompo_Alignment,
    num_aligns: *mut i32,
    hsp_array: *mut *mut BlastHSP,
    hspcnt: i32,
    init_context: i32,
    _query_info: *const BlastQueryInfo,
    local_scaling_factor: f64,
) -> i32 {
    let mut tail: [*mut BlastCompo_Alignment; 6] = core::mem::zeroed(); /* last element in aligns */
    let mut hsp_index: i32; /* loop index */
    let mut frame_index: i32;

    frame_index = 0;
    while frame_index < 6 {
        tail[frame_index as usize] = null_mut();
        *num_aligns.offset(frame_index as isize) = 0;
        frame_index += 1;
    }

    hsp_index = 0;
    while hsp_index < hspcnt {
        let hsp: *mut BlastHSP = *hsp_array.offset(hsp_index as isize); /* current HSP */
        let new_align: *mut BlastCompo_Alignment; /* newly-created alignment */
        frame_index = (*hsp).context - init_context;
        debug_assert!(frame_index < 6 && frame_index >= 0);
        /* Incoming alignments will have coordinates of the query
        portion relative to a particular query context; they must
        be shifted for used in the composition_adjustment library.
        */
        new_align = blast_compo_alignment_new(
            ((*hsp).score as f64 * local_scaling_factor) as i32,
            eDontAdjustMatrix,
            (*hsp).query.offset,
            (*hsp).query.end,
            (*hsp).context,
            (*hsp).subject.offset,
            (*hsp).subject.end,
            (*hsp).subject.frame as i32,
            hsp.cast(),
        );
        if new_align.is_null() {
            /* out of memory */
            return -1;
        }
        if tail[frame_index as usize].is_null() {
            /* if the list aligns is empty; */
            /* make new_align the first element in the list */
            *self_.offset(frame_index as isize) = new_align;
        } else {
            /* otherwise add new_align to the end of the list */
            (*tail[frame_index as usize]).next = new_align;
        }
        tail[frame_index as usize] = new_align;
        *num_aligns.offset(frame_index as isize) += 1;
        hsp_index += 1;
    }
    0
}

/// Redo a S-W alignment using an x-drop alignment.  The result will
/// usually be the same as the S-W alignment. The call to ALIGN_EX
/// attempts to force the endpoints of the alignment to match the
/// optimal endpoints determined by the Smith-Waterman algorithm.
/// ALIGN_EX is used, so that if the data structures for storing BLAST
/// alignments are changed, the code will not break
///
/// @param query         the query data
/// @param queryStart    start of the alignment in the query sequence
/// @param queryEnd      end of the alignment in the query sequence,
///                      as computed by the Smith-Waterman algorithm
/// @param subject       the subject (database) sequence
/// @param matchStart    start of the alignment in the subject sequence
/// @param matchEnd      end of the alignment in the query sequence,
///                      as computed by the Smith-Waterman algorithm
/// @param gap_align     parameters for a gapped alignment
/// @param scoringParams Settings for gapped alignment.[in]
/// @param score         score computed by the Smith-Waterman algorithm
/// @param queryAlignmentExtent  length of the alignment in the query sequence,
///                              as computed by the x-drop algorithm
/// @param matchAlignmentExtent  length of the alignment in the subject
///                              sequence, as computed by the x-drop algorithm
/// @param newScore              alignment score computed by the x-drop
///                              algorithm
pub unsafe extern "C-unwind" fn s_sw_find_final_ends_using_xdrop(
    query: *mut BlastCompo_SequenceData,
    query_start: i32,
    query_end: i32,
    subject: *mut BlastCompo_SequenceData,
    match_start: i32,
    match_end: i32,
    gap_align: *mut BlastGapAlignStruct,
    scoring_params: *const BlastScoringParameters,
    score: i32,
    query_alignment_extent: *mut i32,
    match_alignment_extent: *mut i32,
    new_score: *mut i32,
) {
    /* alignment score obtained using X-dropoff
     * method rather than Smith-Waterman */
    let mut xdrop_align_score: i32;
    /* number of times X-dropoff had to be
     * doubled */
    let mut doubling_count: i32 = 0;
    let gap_x_dropoff_orig: i32 = (*gap_align).gap_x_dropoff;

    gap_prelim_edit_block_reset((*gap_align).rev_prelim_tback);
    gap_prelim_edit_block_reset((*gap_align).fwd_prelim_tback);
    loop {
        xdrop_align_score = align_ex(
            (*query).data.offset(query_start as isize).sub(1),
            (*subject).data.offset(match_start as isize).sub(1),
            query_end - query_start + 1,
            match_end - match_start + 1,
            query_alignment_extent,
            match_alignment_extent,
            (*gap_align).fwd_prelim_tback,
            gap_align,
            scoring_params,
            query_start - 1,
            FALSE,
            FALSE,
            null_mut(),
        );

        (*gap_align).gap_x_dropoff *= 2;
        doubling_count += 1;
        if xdrop_align_score < score && doubling_count < 3 {
            gap_prelim_edit_block_reset((*gap_align).fwd_prelim_tback);
        }
        if !(xdrop_align_score < score && doubling_count < 3) {
            break;
        }
    }

    (*gap_align).gap_x_dropoff = gap_x_dropoff_orig;
    *new_score = xdrop_align_score;
}

/// BLAST-specific information that is associated with a
/// BlastCompo_MatchingSequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_SequenceInfo {
    /// identifies the type of blast
    /// search being performed. The type
    /// of search determines how sequence
    /// data should be obtained.
    pub prog_number: EBlastProgramType,
    /// BLAST sequence data source
    pub seq_src: *const BlastSeqSrc,
    /// argument to GetSequence method
    /// of the BlastSeqSrc (@todo this
    /// structure was designed to be
    /// allocated on the stack, i.e.: in
    /// Kappa_MatchingSequenceInitialize)
    pub seq_arg: BlastSeqSrcGetSeqArg,
}

/// Release the resources associated with a matching sequence.
pub unsafe extern "C-unwind" fn s_matching_sequence_release(self_: *mut BlastCompo_MatchingSequence) {
    if !self_.is_null() {
        if (*self_).index >= 0 {
            let local_data: *mut BlastKappa_SequenceInfo = (*self_).local_data.cast();
            if (*self_).length > 0 {
                blast_seq_src_release_sequence((*local_data).seq_src, &raw mut (*local_data).seq_arg);
                blast_sequence_blk_free((*local_data).seq_arg.seq);
            }
            free((*self_).local_data);
        }
        (*self_).local_data = null_mut();
    }
}

/// Do a simple gapped extension to the right from the beginning of query and
/// subject ranges examining only matches and mismatches. The extension stops
/// when there are more than max_shift mismatches or mismatches or gaps are not
/// followed by two identical matches. This is a simplified version of the
/// Danielle and Jean Thierry-Miegs' jumper
/// alignment implemented in NCBI Magic
/// https://www.ncbi.nlm.nih.gov/IEB/Research/Acembly/Download/Downloads.html
///
/// @param query_seq Query sequence [in]
/// @param query_len Query length [in]
/// @param subject_seq Subject sequence [in]
/// @param subject_len Subject length [in]
/// @param max_shift Maximum number of mismatches or gaps, extension stops if
///        this number is reached [in]
/// @param query_ext_len Extension length on the query [out]
/// @param subject_ext_len Extension length on the subject [out]
/// @param align_len Alignment length [out]
/// @return Number of identical residues
pub unsafe extern "C-unwind" fn s_extend_right(
    query_seq: *mut u8,
    query_len: i32,
    subject_seq: *mut u8,
    subject_len: i32,
    max_shift: i32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    align_len: *mut i32,
) -> i32 {
    let mut num_identical: i32 = 0;
    let mut q_pos: i32;
    let mut s_pos: i32;
    let mut gaps_in_query: i32 = 0;
    let mut gaps_in_subject: i32 = 0;
    q_pos = 0;
    s_pos = 0;
    while q_pos < query_len && s_pos < subject_len {
        let mut n: i32;
        let mut match_: i32 = 0;

        while q_pos < query_len
            && s_pos < subject_len
            && *query_seq.offset(q_pos as isize) == *subject_seq.offset(s_pos as isize)
        {
            num_identical += 1;
            q_pos += 1;
            s_pos += 1;
        }

        /* try to skip mismatches or gaps */
        n = 1;
        while n < max_shift && q_pos + n + 1 < query_len && s_pos + n + 1 < subject_len && match_ == 0 {
            /* mismatches */
            if *query_seq.offset((q_pos + n) as isize) == *subject_seq.offset((s_pos + n) as isize)
                && *query_seq.offset((q_pos + n + 1) as isize)
                    == *subject_seq.offset((s_pos + n + 1) as isize)
            {
                /* we have already checked that two positions behind mismatches
                match so we can advance further */
                q_pos += n + 2;
                s_pos += n + 2;
                num_identical += 2;
                match_ = 1;
            }

            /* gap in subject */
            if match_ == 0
                && *query_seq.offset((q_pos + n) as isize) == *subject_seq.offset(s_pos as isize)
                && *query_seq.offset((q_pos + n + 1) as isize) == *subject_seq.offset((s_pos + 1) as isize)
            {
                q_pos += n + 2;
                s_pos += 2;
                num_identical += 2;
                gaps_in_subject += n;
                match_ = 1;
            }

            /* gap in query */
            if match_ == 0
                && *query_seq.offset(q_pos as isize) == *subject_seq.offset((s_pos + n) as isize)
                && *query_seq.offset((q_pos + 1) as isize) == *subject_seq.offset((s_pos + n + 1) as isize)
            {
                q_pos += 2;
                s_pos += n + 2;
                num_identical += 2;
                gaps_in_query += n;
                match_ = 1;
            }
            n += 1;
        }

        if match_ != 0 {
            continue;
        }

        /* exit the loop */
        break;
    }
    *query_ext_len = q_pos;
    *subject_ext_len = s_pos;
    *align_len = if q_pos > s_pos { q_pos + gaps_in_query } else { s_pos + gaps_in_subject };

    num_identical
}

/// Extend left from the end of the sequence and subject ranges and count
/// identities. The extension stops when there are more than max_shift
/// mismatches or mismatches or gaps are not followed by two identical matches.
/// See description for s_ExtendRight for more details.
///
/// @param query_seq Query sequence [in]
/// @param query_len Query length [in]
/// @param subject_seq Subject sequence [in]
/// @param subject_len Subject length [in]
/// @param max_shift Maximum number of mismatches or gaps, extension stops if
///        this number is reached [in]
/// @param query_ext_len Extension length on the query [out]
/// @param subject_ext_len Extension length on the subject [out]
/// @param align_len Alignment length [out]
/// @return Number of identical residues
pub unsafe extern "C-unwind" fn s_extend_left(
    query_seq: *mut u8,
    query_len: i32,
    subject_seq: *mut u8,
    subject_len: i32,
    max_shift: i32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    align_len: *mut i32,
) -> i32 {
    let mut q_pos: i32 = query_len - 1;
    let mut s_pos: i32 = subject_len - 1;
    let mut num_identical: i32 = 0;
    let mut gaps_in_query: i32 = 0;
    let mut gaps_in_subject: i32 = 0;
    while q_pos >= 0 && s_pos >= 0 {
        let mut n: i32;
        let mut match_: i32 = 0;

        /* process identies */
        while q_pos > 0
            && s_pos > 0
            && *query_seq.offset(q_pos as isize) == *subject_seq.offset(s_pos as isize)
        {
            num_identical += 1;
            q_pos -= 1;
            s_pos -= 1;
        }

        /* try to skip mismatches or gaps */
        n = 1;
        while n < max_shift && q_pos - n - 1 > 0 && s_pos - n - 1 > 0 && match_ == 0 {
            /* mismatch */
            if *query_seq.offset((q_pos - n) as isize) == *subject_seq.offset((s_pos - n) as isize)
                && *query_seq.offset((q_pos - n - 1) as isize)
                    == *subject_seq.offset((s_pos - n - 1) as isize)
            {
                q_pos -= n + 2;
                s_pos -= n + 2;
                num_identical += 2;
                match_ = 1;
            }

            /* gap in subject */
            if match_ == 0
                && *query_seq.offset((q_pos - n) as isize) == *subject_seq.offset(s_pos as isize)
                && *query_seq.offset((q_pos - n - 1) as isize) == *subject_seq.offset((s_pos - 1) as isize)
            {
                q_pos -= n + 2;
                s_pos -= 2;
                num_identical += 2;
                gaps_in_subject += n;
                match_ = 1;
            }

            /* gap in query */
            if match_ == 0
                && *query_seq.offset(q_pos as isize) == *subject_seq.offset((s_pos - n) as isize)
                && *query_seq.offset((q_pos - 1) as isize) == *subject_seq.offset((s_pos - n - 1) as isize)
            {
                q_pos -= 2;
                s_pos -= n + 2;
                num_identical += 2;
                gaps_in_query += n;
                match_ = 1;
            }
            n += 1;
        }

        if match_ != 0 {
            continue;
        }

        break;
    }
    *query_ext_len = query_len - q_pos - 1;
    *subject_ext_len = subject_len - s_pos - 1;
    *align_len += if *query_ext_len > *subject_ext_len {
        *query_ext_len + gaps_in_query
    } else {
        *subject_ext_len + gaps_in_subject
    };

    num_identical
}

/// Get hash for a word of word_size residues assuming 28-letter alphabet
///
/// @param data Sequence [in]
/// @param word_size Word size [in]
/// @return Hash value
pub unsafe extern "C-unwind" fn s_get_hash(data: *const u8, word_size: i32) -> u64 {
    let mut hash: u64 = 0;
    let mut k: i32;
    k = 0;
    while k < word_size {
        hash <<= 5;
        hash += *data.offset(k as isize) as u64;
        k += 1;
    }
    hash
}

/// Find a local number of identical residues in two aligned sequences by
/// finding word matches and doing a simple gapped extensions from the word hits
///
/// @param query_seq Query sequence [in]
/// @param query_hashes Array of query words with index of each word
///        corresponding to word position in the query [in]
/// @param query_len Query length [in]
/// @param subject_seq Subject sequence [in]
/// @param subject_len Subject length [in]
/// @param max_shift Maximum number of local mismatches or gaps for extensions
///        [in]
/// @return Number of identical residues
pub unsafe extern "C-unwind" fn s_find_num_identical(
    query_seq: *mut u8,
    query_hashes: *const u64,
    query_len: i32,
    subject_seq: *mut u8,
    subject_len: i32,
    max_shift: i32,
) -> i32 {
    let word_size: i32 = 8; /* word size for k-mer matching */
    let mut hash: u64 = 0;
    /* mask for computing hash
    values */
    let mask: u64 = 1099511627775;
    let mut query_from: i32 = 0;
    let mut subject_from: i32 = 0;

    let mut s_pos: i32; /* position in the subject sequence */
    let mut num_identical: i32 = 0; /* number of identical residues found */
    let mut match_: Boolean = FALSE;

    /* if query or subject length is smaller than word size, exit */
    if query_seq.is_null()
        || query_hashes.is_null()
        || subject_seq.is_null()
        || query_len < word_size
        || subject_len < word_size
    {
        return 0;
    }

    /* for each subject position */
    s_pos = 0;
    while s_pos < subject_len - word_size {
        let mut q_pos: i32;

        /* find word hash */
        if s_pos == 0 || match_ != 0 {
            hash = s_get_hash(subject_seq.offset(s_pos as isize), word_size);
        } else {
            hash <<= 5;
            hash &= mask;
            hash += *subject_seq.offset((s_pos + word_size - 1) as isize) as u64;
        }

        /* find matching query word; index of hash is position of the word
        the query */
        q_pos = query_from;
        while q_pos < query_len - word_size {
            if *query_hashes.offset(q_pos as isize) == hash {
                break;
            }
            q_pos += 1;
        }

        /* if match */
        if q_pos < query_len - word_size {
            let query_start: i32 = q_pos;
            let subject_start: i32 = s_pos;

            let mut query_left_len: i32 = 0;
            let mut query_right_len: i32 = 0;
            let mut subject_left_len: i32 = 0;
            let mut subject_right_len: i32 = 0;
            let mut align_len_left: i32 = 0;
            let mut align_len_right: i32 = 0;

            match_ = TRUE;
            num_identical += word_size;

            /* extend left from word match */
            num_identical += s_extend_left(
                query_seq.offset(query_from as isize),
                query_start - query_from,
                subject_seq.offset(subject_from as isize),
                subject_start - subject_from,
                max_shift,
                &raw mut query_left_len,
                &raw mut subject_left_len,
                &raw mut align_len_left,
            );

            /* extend right from word match */
            num_identical += s_extend_right(
                query_seq.offset(query_start as isize).offset(word_size as isize),
                query_len - query_start - word_size,
                subject_seq.offset(subject_start as isize).offset(word_size as isize),
                subject_len - subject_start - word_size,
                max_shift,
                &raw mut query_right_len,
                &raw mut subject_right_len,
                &raw mut align_len_right,
            );

            /* disregard already matched and extended words when matching
            further positions */
            query_from = query_start + word_size + query_right_len;
            subject_from = subject_start + word_size + subject_right_len;
            /* s_pos will be incremented in the loop */
            s_pos = subject_from - 1;
        } else {
            match_ = FALSE;
        }
        s_pos += 1;
    }

    num_identical
}

/// Test whether the aligned parts of two sequences that
/// have a high-scoring gapless alignment are nearly identical.
///
/// First extend from the left end of the query and subject ranges and stop if
/// there are too manu mismatches. Then extend from the right end. Then for the
/// remaining protion of ths sequences find matching words and extend left and
/// right from the word hit. Repeat the last steo until the whole alignment
/// ranges are processed.
///
/// @params seqData Subject sequence [in]
/// @params seqOffse Starting offset of the subject sequence in alignment data
///        [in]
/// @params queryData Query sequence [in]
/// @params queryOffset Starting offset of the query sequence in alignment data
///         [in]
/// @param query_words Array of query words with word index corresponding to
///        word's position in the query [in]
/// @param align Alignment data [in]
/// @return True if sequence parts are nearly identical, false otherwise
pub unsafe extern "C-unwind" fn s_test_near_identical(
    seq_data: *const BlastCompo_SequenceData,
    seq_offset: i32,
    query_data: *const BlastCompo_SequenceData,
    query_offset: i32,
    query_words: *const u64,
    align: *const BlastCompo_Alignment,
) -> Boolean {
    let q_start: i32 = (*align).query_start - query_offset;
    /* align->queryEnd points to one position past alignment end */
    let q_end: i32 = (*align).query_end - query_offset - 1;
    let s_start: i32 = (*align).match_start - seq_offset;
    let s_end: i32 = (*align).match_end - seq_offset - 1;
    let k_min_fraction_near_identical: f64 = 0.95;
    let max_shift: i32 = 8;

    let query_len: i32 = q_end - q_start + 1;
    let subject_len: i32 = s_end - s_start + 1;
    let align_len: i32 = MIN(query_len, subject_len);

    let mut query_left_len: i32 = 0;
    let mut subject_left_len: i32 = 0;
    let mut query_right_len: i32 = 0;
    let mut subject_right_len: i32 = 0;
    let mut align_left_len: i32 = 0;
    let mut align_right_len: i32 = 0;

    let fraction_identical: f64;

    /* first find number of identies going from the beginning of the query
    and subject ranges */
    let mut num_identical: i32 = s_extend_right(
        (*query_data).data.offset(q_start as isize),
        query_len,
        (*seq_data).data.offset(s_start as isize),
        subject_len,
        max_shift,
        &raw mut query_right_len,
        &raw mut subject_right_len,
        &raw mut align_right_len,
    );

    /* if the whole query range was processed return near identical status */
    if query_right_len >= query_len || subject_right_len >= subject_len {
        fraction_identical = num_identical as f64 / align_len as f64;
        debug_assert!(fraction_identical - 1.0 < 1e-10);
        return (fraction_identical > k_min_fraction_near_identical) as Boolean;
    }

    /* find the number of identies going from the end of the query and subject
    ranges */
    num_identical += s_extend_left(
        (*query_data).data.offset(q_start as isize).offset(query_right_len as isize),
        query_len - query_right_len,
        (*seq_data).data.offset(s_start as isize).offset(subject_right_len as isize),
        subject_len - subject_right_len,
        max_shift,
        &raw mut query_left_len,
        &raw mut subject_left_len,
        &raw mut align_left_len,
    );

    /* if the whole alignment ranges where covered, return the near identical
    status */
    if query_left_len + query_right_len >= query_len || subject_left_len + subject_right_len >= subject_len {
        fraction_identical = num_identical as f64 / align_len as f64;
        debug_assert!(fraction_identical - 1.0 < 1e-10);
        return (fraction_identical > k_min_fraction_near_identical) as Boolean;
    }

    /* find the number of identical matches in the middle portion of the
    alignment ranges */
    num_identical += s_find_num_identical(
        (*query_data).data.offset(q_start as isize).offset(query_right_len as isize),
        query_words.offset(q_start as isize).offset(query_right_len as isize),
        query_len - query_left_len - query_right_len,
        (*seq_data).data.offset(s_start as isize).offset(subject_right_len as isize),
        subject_len - subject_left_len - subject_right_len,
        max_shift,
    );

    fraction_identical = num_identical as f64 / align_len as f64;
    debug_assert!(fraction_identical - 1.0 < 1e-10);
    if fraction_identical > k_min_fraction_near_identical {
        return TRUE;
    } else {
        return FALSE;
    }
}

/// Initialize a new matching sequence, obtaining information about the
/// sequence from the search.
///
/// @param self              object to be initialized
/// @param seqSrc            A pointer to a source from which sequence data
///                          may be obtained
/// @param program_number    identifies the type of blast search being
///                          performed.
/// @param default_db_genetic_code   default genetic code to use when
///                          subject sequences are translated and there is
///                          no other guidance on what code to use
/// @param subject_index     index of the matching sequence in the database
pub unsafe extern "C-unwind" fn s_matching_sequence_initialize(
    self_: *mut BlastCompo_MatchingSequence,
    program_number: EBlastProgramType,
    seq_src: *const BlastSeqSrc,
    default_db_genetic_code: i32,
    subject_index: i32,
    ranges: *mut BlastSeqSrcSetRangesArg,
) -> i32 {
    /* BLAST-specific sequence
    information */
    let seq_info: *mut BlastKappa_SequenceInfo;
    (*self_).length = 0;
    (*self_).local_data = null_mut();

    seq_info = malloc(size_of::<BlastKappa_SequenceInfo>()).cast();
    if !seq_info.is_null() {
        (*self_).local_data = seq_info.cast();

        (*seq_info).seq_src = seq_src;
        (*seq_info).prog_number = program_number;

        memset((&raw mut (*seq_info).seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());
        (*self_).index = subject_index;
        (*seq_info).seq_arg.oid = (*self_).index;
        (*seq_info).seq_arg.check_oid_exclusion = TRUE;
        (*seq_info).seq_arg.ranges = ranges;

        if program_number == eBlastTypeTblastn {
            (*seq_info).seq_arg.encoding = eBlastEncodingNcbi4na;
        } else {
            (*seq_info).seq_arg.encoding = eBlastEncodingProtein;
        }
        if blast_seq_src_get_sequence(seq_src, &raw mut (*seq_info).seq_arg) >= 0 {
            (*self_).length = blast_seq_src_get_seq_len(seq_src, (&raw mut (*seq_info).seq_arg).cast());

            /* If the subject is translated and the BlastSeqSrc implementation
             * doesn't provide a genetic code string, use the default genetic
             * code for all subjects (as in the C toolkit) */
            if blast_subject_is_translated(program_number) != 0
                && (*(*seq_info).seq_arg.seq).gen_code_string.is_null()
            {
                (*(*seq_info).seq_arg.seq).gen_code_string =
                    gen_code_singleton_find(default_db_genetic_code as u32);
                debug_assert!(!(*(*seq_info).seq_arg.seq).gen_code_string.is_null());
            }
        } else {
            (*self_).length = 0;
        }
    }
    if (*self_).length == 0 {
        /* Could not obtain the required data */
        s_matching_sequence_release(self_);
        return -1;
    } else {
        return 0;
    }
}

/// NCBIstdaa encoding for 'X' character
pub const BLASTP_MASK_RESIDUE: i32 = 21;

/// Default instructions and mask residue for SEG filtering
pub const BLASTP_MASK_INSTRUCTIONS: &core::ffi::CStr = c"S 10 1.8 2.1";

/// Filter low complexity regions from the sequence data; uses the SEG
/// algorithm.
///
/// @param seqData            data to be filtered
/// @param program_name       type of search being performed
/// @return   0 for success; -1 for out-of-memory
pub unsafe extern "C-unwind" fn s_do_seg_sequence_data(
    seq_data: *mut BlastCompo_SequenceData,
    program_name: EBlastProgramType,
    is_seq_biased: *mut Boolean,
) -> i32 {
    let mut status: i32 = 0;
    let mut mask_seqloc: *mut BlastSeqLoc = null_mut();
    let mut filter_options: *mut SBlastFilterOptions = null_mut();

    status = blast_filtering_options_from_string(
        program_name,
        BLASTP_MASK_INSTRUCTIONS.as_ptr(),
        &raw mut filter_options,
        null_mut(),
    ) as i32;
    if status == 0 {
        status = blast_set_up_filter(
            program_name,
            (*seq_data).data,
            (*seq_data).length,
            0,
            filter_options,
            &raw mut mask_seqloc,
            null_mut(),
        ) as i32;
        filter_options = s_blast_filter_options_free(filter_options);
    }
    if !is_seq_biased.is_null() {
        *is_seq_biased = (!mask_seqloc.is_null()) as Boolean;
    }
    if status == 0 {
        blast_mask_the_residues((*seq_data).data, (*seq_data).length, FALSE, mask_seqloc, FALSE, 0);
    }
    if !mask_seqloc.is_null() {
        mask_seqloc = blast_seq_loc_free(mask_seqloc);
    }
    status
}

/// Obtain a string of translated data
///
/// @param self          the sequence from which to obtain the data [in]
/// @param range         the range and translation frame to get [in]
/// @param seqData       the resulting data [out]
/// @param queryData     the query sequence [in]
/// @param queryOffset   offset for align if there are multiple queries
/// @param align          information about the alignment between query and subject
/// @param shouldTestIdentical did alignment pass a preliminary test in
///                       redo_alignment.c that indicates the sequence
///                        pieces may be near identical
///
/// @return 0 on success; -1 on failure
pub unsafe extern "C-unwind" fn s_sequence_get_translated_range(
    self_: *const BlastCompo_MatchingSequence,
    range: *const BlastCompo_SequenceRange,
    seq_data: *mut BlastCompo_SequenceData,
    q_range: *const BlastCompo_SequenceRange,
    query_data: *mut BlastCompo_SequenceData,
    query_words: *const u64,
    align: *const BlastCompo_Alignment,
    should_test_identical: Boolean,
    compo_adjust_mode: ECompoAdjustModes,
    _is_smith_waterman: Boolean,
    subject_maybe_biased: *mut Boolean,
) -> i32 {
    let mut status: i32 = 0;
    /* BLAST-specific
    information associated
    with the sequence */
    let local_data: *mut BlastKappa_SequenceInfo;
    /* a buffer for the translated,
    amino-acid sequence */
    let mut translation_buffer: *mut u8 = core::ptr::null_mut();
    let mut translated_length: i32 = 0; /* length of the translated sequence */
    let translation_frame: i32; /* frame in which to translate */
    let na_sequence: *mut u8; /* the nucleotide sequence */
    /* location in na_sequence to start
    translating */
    let translation_start: i32;
    let num_nucleotides: i32; /* the number of nucleotides to be translated */

    local_data = (*self_).local_data.cast();
    na_sequence = (*(*local_data).seq_arg.seq).sequence_start;

    /* Initialize seqData to nil, in case this routine fails */
    (*seq_data).buffer = null_mut();
    (*seq_data).data = null_mut();
    (*seq_data).length = 0;

    translation_frame = (*range).context;
    if translation_frame > 0 {
        translation_start = 3 * (*range).begin;
    } else {
        translation_start = (*self_).length - 3 * (*range).end + translation_frame + 1;
    }
    num_nucleotides = 3 * ((*range).end - (*range).begin) + ABS(translation_frame) - 1;

    status = blast_get_partial_translation(
        na_sequence.offset(translation_start as isize),
        num_nucleotides,
        translation_frame as i16,
        (*(*local_data).seq_arg.seq).gen_code_string,
        &raw mut translation_buffer,
        &raw mut translated_length,
        null_mut(),
    );
    if status == 0 {
        (*seq_data).buffer = translation_buffer;
        (*seq_data).data = translation_buffer.add(1);
        (*seq_data).length = translated_length;

        if KAPPA_TBLASTN_NO_SEG_SEQUENCE == 0 {
            if compo_adjust_mode != 0 && (subject_maybe_biased.is_null() || *subject_maybe_biased != 0) {
                if should_test_identical == 0
                    || should_test_identical != 0
                        && s_test_near_identical(
                            seq_data,
                            (*range).begin,
                            query_data,
                            (*q_range).begin,
                            query_words,
                            align,
                        ) == 0
                {
                    status = s_do_seg_sequence_data(seq_data, eBlastTypeTblastn, subject_maybe_biased);
                    if status != 0 {
                        free((*seq_data).buffer.cast());
                        (*seq_data).buffer = null_mut();
                        (*seq_data).data = null_mut();
                        (*seq_data).length = 0;
                    }
                }
            }
        }
    }
    status
}

/// Get a string of protein data from a protein sequence.
///
/// @param self          a protein sequence [in]
/// @param range         the range to get [in]
/// @param seqData       the resulting data [out]
/// @param queryData     the query sequence [in]
/// @param queryOffset   offset for align if there are multiple queries
/// @param align          information about the alignment
///                         between query and subject [in]
/// @param shouldTestIdentical did alignment pass a preliminary test in
///                       redo_alignment.c that indicates the sequence
///                        pieces may be near identical [in]
///
/// @return 0 on success; -1 on failure
pub unsafe extern "C-unwind" fn s_sequence_get_protein_range(
    self_: *const BlastCompo_MatchingSequence,
    range: *const BlastCompo_SequenceRange,
    seq_data: *mut BlastCompo_SequenceData,
    q_range: *const BlastCompo_SequenceRange,
    query_data: *mut BlastCompo_SequenceData,
    query_words: *const u64,
    align: *const BlastCompo_Alignment,
    should_test_identical: Boolean,
    compo_adjust_mode: ECompoAdjustModes,
    _is_smith_waterman: Boolean,
    subject_maybe_biased: *mut Boolean,
) -> i32 {
    let mut status: i32 = 0; /* return status */
    let mut idx: i32; /* loop index */
    let mut orig_data: *mut u8; /* the unfiltered data for the sequence */
    /* BLAST-specific sequence information */
    let local_data: *mut BlastKappa_SequenceInfo = (*self_).local_data.cast();
    let seq: *mut BLAST_SequenceBlk = (*self_).local_data.cast();

    if (*self_).local_data.is_null() {
        return -1;
    }

    (*seq_data).data = null_mut();
    (*seq_data).length = 0;
    /* Copy the entire sequence (necessary for SEG filtering.) */
    (*seq_data).buffer = calloc(((*self_).length + 2) as usize, size_of::<u8>()).cast();
    if (*seq_data).buffer.is_null() {
        return -1;
    }
    /* First and last characters of the buffer MUST be '\0', which is
     * true here because the buffer was allocated using calloc. */
    (*seq_data).data = (*seq_data).buffer.add(1);
    (*seq_data).length = (*self_).length;

    orig_data = if (*self_).index >= 0 { (*(*local_data).seq_arg.seq).sequence } else { (*seq).sequence };
    if (*self_).index < 0 && (*align).frame != 0 {
        let mut i: i32 = 0;
        let mut offsets: i32 = 0;
        let f: i32 = if (*align).frame < 0 { ABS((*align).frame) + 2 } else { (*align).frame - 1 };
        let nucl_length: i32 = ((*self_).length - 5) / 2 + 2;
        (*seq_data).length = (nucl_length - f % 3) / 3;
        while i < f {
            offsets = (nucl_length - i % 3) / 3 + 1;
            orig_data = orig_data.offset(offsets as isize);
            i += 1;
        }
    }
    /* Copy the sequence data */
    idx = 0;
    while idx < (*seq_data).length {
        *(*seq_data).data.offset(idx as isize) = *orig_data.offset(idx as isize);
        idx += 1;
    }

    if KAPPA_BLASTP_NO_SEG_SEQUENCE == 0 {
        if compo_adjust_mode != 0 && (subject_maybe_biased.is_null() || *subject_maybe_biased != 0) {
            if should_test_identical == 0
                || should_test_identical != 0
                    && s_test_near_identical(seq_data, 0, query_data, (*q_range).begin, query_words, align)
                        == 0
            {
                status = s_do_seg_sequence_data(seq_data, eBlastTypeBlastp, subject_maybe_biased);
            }
        }
    }
    /* Fit the data to the range. */
    (*seq_data).data = (*seq_data).data.offset(((*range).begin - 1) as isize);
    *post_inc!((*seq_data).data) = 0;
    (*seq_data).length = (*range).end - (*range).begin;

    if status != 0 {
        free((*seq_data).buffer.cast());
        (*seq_data).buffer = null_mut();
        (*seq_data).data = null_mut();
    }
    status
}

/// Obtain the sequence data that lies within the given range.
///
/// @param self          sequence information [in]
/// @param range        range specifying the range of data [in]
/// @param seqData       the sequence data obtained [out]
/// @param seqData       the resulting data [out]
/// @param queryData     the query sequence [in]
/// @param queryOffset   offset for align if there are multiple queries
/// @param align          information about the alignment between query and subject
/// @param shouldTestIdentical did alignment pass a preliminary test in
///                       redo_alignment.c that indicates the sequence
///                        pieces may be near identical
///
/// @return 0 on success; -1 on failure
pub unsafe extern "C-unwind" fn s_sequence_get_range(
    self_: *const BlastCompo_MatchingSequence,
    s_range: *const BlastCompo_SequenceRange,
    seq_data: *mut BlastCompo_SequenceData,
    query: *const BlastCompo_SequenceData,
    q_range: *const BlastCompo_SequenceRange,
    query_data: *mut BlastCompo_SequenceData,
    query_words: *const u64,
    align: *const BlastCompo_Alignment,
    should_test_identical: Boolean,
    compo_adjust_mode: ECompoAdjustModes,
    is_smith_waterman: Boolean,
    subject_maybe_biased: *mut Boolean,
) -> i32 {
    let mut idx: i32;
    let seq_info: *mut BlastKappa_SequenceInfo = (*self_).local_data.cast();
    let orig_data: *mut u8 = (*query).data.offset((*q_range).begin as isize);
    /* Copy the query sequence (necessary for SEG filtering.) */
    (*query_data).length = (*q_range).end - (*q_range).begin;
    (*query_data).buffer = calloc(((*query_data).length + 2) as usize, size_of::<u8>()).cast();
    (*query_data).data = (*query_data).buffer.add(1);

    idx = 0;
    while idx < (*query_data).length {
        /* Copy the sequence data, replacing occurrences of amino acid
         * number 24 (Selenocysteine) with number 3 (Cysteine). */
        *(*query_data).data.offset(idx as isize) =
            (if *orig_data.offset(idx as isize) != 24 { *orig_data.offset(idx as isize) as i32 } else { 3 })
                as u8;
        idx += 1;
    }
    if !seq_info.is_null() && (*seq_info).prog_number == eBlastTypeTblastn {
        /* The sequence must be translated. */
        return s_sequence_get_translated_range(
            self_,
            s_range,
            seq_data,
            q_range,
            query_data,
            query_words,
            align,
            should_test_identical,
            compo_adjust_mode,
            is_smith_waterman,
            subject_maybe_biased,
        );
    } else {
        return s_sequence_get_protein_range(
            self_,
            s_range,
            seq_data,
            q_range,
            query_data,
            query_words,
            align,
            should_test_identical,
            compo_adjust_mode,
            is_smith_waterman,
            subject_maybe_biased,
        );
    }
}

/// Data and data-structures needed to perform a gapped alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_GappingParamsContext {
    /// scoring parameters for a
    /// gapped alignment
    pub scoring_params: *const BlastScoringParameters,
    /// additional parameters for a
    /// gapped alignment
    pub gap_align: *mut BlastGapAlignStruct,
    /// the score block for this search
    pub sbp: *mut BlastScoreBlk,
    /// the amount by which this
    /// search has been scaled
    pub local_scaling_factor: f64,
    /// the type of search being
    /// performed
    pub prog_number: EBlastProgramType,
}

/// Reads a BlastGapAlignStruct that has been used to compute a
/// traceback, and return a BlastCompo_Alignment representing the
/// alignment.  The BlastGapAlignStruct is in coordinates local to the
/// ranges being aligned; the resulting alignment is in coordinates w.r.t.
/// the whole query and subject.
///
/// @param gap_align         the BlastGapAlignStruct
/// @param *edit_script      the edit script from the alignment; on exit
///                          NULL.  The edit_script is usually
///                          gap_align->edit_script, but we don't want
///                          an implicit side effect on the gap_align.
/// @param query_range       the range of the query used in this alignment
/// @param subject_range     the range of the subject used in this alignment
/// @param matrix_adjust_rule   the rule used to compute the scoring matrix
///
/// @return the new alignment on success or NULL on error
pub unsafe extern "C-unwind" fn s_new_alignment_from_gap_align(
    gap_align: *mut BlastGapAlignStruct,
    edit_script: *mut *mut GapEditScript,
    query_range: *mut BlastCompo_SequenceRange,
    subject_range: *mut BlastCompo_SequenceRange,
    matrix_adjust_rule: EMatrixAdjustRule,
) -> *mut BlastCompo_Alignment {
    /* parameters to BlastCompo_AlignmentNew */
    let query_start: i32;
    let query_end: i32;
    let query_index: i32;
    let match_start: i32;
    let match_end: i32;
    let frame: i32;
    let obj: *mut BlastCompo_Alignment; /* the new alignment */

    /* In the composition_adjustment library, the query start/end are
    indices into the concatenated query, and so must be shifted.  */
    query_start = (*gap_align).query_start + (*query_range).begin;
    query_end = (*gap_align).query_stop + (*query_range).begin;
    query_index = (*query_range).context;
    match_start = (*gap_align).subject_start + (*subject_range).begin;
    match_end = (*gap_align).subject_stop + (*subject_range).begin;
    frame = (*subject_range).context;

    obj = blast_compo_alignment_new(
        (*gap_align).score,
        matrix_adjust_rule,
        query_start,
        query_end,
        query_index,
        match_start,
        match_end,
        frame,
        (*edit_script).cast(),
    );
    if !obj.is_null() {
        *edit_script = null_mut();
    }
    obj
}

/// A callback used when performing SmithWaterman alignments:
/// Calculate the traceback for one alignment by performing an x-drop
/// alignment in the forward direction, possibly increasing the x-drop
/// parameter until the desired score is attained.
///
/// The start, end and score of the alignment should be obtained
/// using the Smith-Waterman algorithm before this routine is called.
///
/// @param *pnewAlign       the new alignment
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
/// @param matrix_adjust_rule    the rule used to compute the scoring matrix
///
/// @returns 0   (posts a fatal error if it fails)
/// @sa new_xdrop_align_type
pub unsafe extern "C-unwind" fn s_new_alignment_using_xdrop(
    pnew_align: *mut *mut BlastCompo_Alignment,
    pquery_end: *mut i32,
    pmatch_end: *mut i32,
    query_start: i32,
    match_start: i32,
    score: i32,
    query: *mut BlastCompo_SequenceData,
    query_range: *mut BlastCompo_SequenceRange,
    ccat_query_length: i32,
    subject: *mut BlastCompo_SequenceData,
    subject_range: *mut BlastCompo_SequenceRange,
    full_subject_length: i32,
    gapping_params: *mut BlastCompo_GappingParams,
    matrix_adjust_rule: EMatrixAdjustRule,
) -> i32 {
    let mut new_score: i32 = 0;
    /* Extent of the alignment as computed by an x-drop alignment
     * (usually the same as (queryEnd - queryStart) and (matchEnd -
     * matchStart)) */
    let mut query_extent: i32 = 0;
    let mut match_extent: i32 = 0;
    let mut obj: *mut BlastCompo_Alignment = null_mut(); /* the new object */
    /* BLAST-specific parameters needed compute an X-drop alignment */
    let context: *mut BlastKappa_GappingParamsContext = (*gapping_params).context.cast();
    /* Auxiliarly structure for computing gapped alignments */
    let gap_align: *mut BlastGapAlignStruct = (*context).gap_align;
    /* Scoring parameters for gapped alignments */
    let scoring_params: *const BlastScoringParameters = (*context).scoring_params;
    /* A structure containing the traceback of a gapped alignment */
    let mut edit_script: *mut GapEditScript = null_mut();

    /* suppress unused parameter warnings; this is a callback
    function, so these parameter cannot be deleted */
    let _ = ccat_query_length;
    let _ = full_subject_length;

    (*gap_align).gap_x_dropoff = (*gapping_params).x_dropoff;

    s_sw_find_final_ends_using_xdrop(
        query,
        query_start,
        *pquery_end,
        subject,
        match_start,
        *pmatch_end,
        gap_align,
        scoring_params,
        score,
        &raw mut query_extent,
        &raw mut match_extent,
        &raw mut new_score,
    );
    *pquery_end = query_start + query_extent;
    *pmatch_end = match_start + match_extent;

    edit_script = blast_prelim_edit_block_to_gap_edit_script(
        (*gap_align).rev_prelim_tback,
        (*gap_align).fwd_prelim_tback,
    );
    if !edit_script.is_null() {
        /* Shifted values of the endpoints */
        let aquery_start: i32 = query_start + (*query_range).begin;
        let aquery_end: i32 = *pquery_end + (*query_range).begin;
        let amatch_start: i32 = match_start + (*subject_range).begin;
        let amatch_end: i32 = *pmatch_end + (*subject_range).begin;

        obj = blast_compo_alignment_new(
            new_score,
            matrix_adjust_rule,
            aquery_start,
            aquery_end,
            (*query_range).context,
            amatch_start,
            amatch_end,
            (*subject_range).context,
            edit_script.cast(),
        );
        if obj.is_null() {
            gap_edit_script_delete(edit_script);
        }
    }
    *pnew_align = obj;

    if !obj.is_null() { 0 } else { -1 }
}

/// A callback: calculate the traceback for one alignment by
/// performing an x-drop alignment in both directions
///
/// @param in_align         the existing alignment, without traceback
/// @param matrix_adjust_rule    the rule used to compute the scoring matrix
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
/// @sa redo_one_alignment_type
pub unsafe extern "C-unwind" fn s_redo_one_alignment(
    in_align: *mut BlastCompo_Alignment,
    matrix_adjust_rule: EMatrixAdjustRule,
    query_data: *mut BlastCompo_SequenceData,
    query_range: *mut BlastCompo_SequenceRange,
    ccat_query_length: i32,
    subject_data: *mut BlastCompo_SequenceData,
    subject_range: *mut BlastCompo_SequenceRange,
    full_subject_length: i32,
    gapping_params: *mut BlastCompo_GappingParams,
) -> *mut BlastCompo_Alignment {
    let status: i32; /* return code */
    let q_start: i32;
    let s_start: i32; /* starting point in query and subject */
    /* BLAST-specific parameters needed to compute a gapped alignment */
    let context: *mut BlastKappa_GappingParamsContext = (*gapping_params).context.cast();
    /* Auxiliary structure for computing gapped alignments */
    let gap_align: *mut BlastGapAlignStruct = (*context).gap_align;
    /* The preliminary gapped HSP that were are recomputing */
    let hsp: *mut BlastHSP = (*in_align).context.cast();
    let mut fence_hit: Boolean = FALSE;

    /* suppress unused parameter warnings; this is a callback
    function, so these parameter cannot be deleted */
    let _ = ccat_query_length;
    let _ = full_subject_length;

    /* Use the starting point supplied by the HSP. */
    q_start = (*hsp).query.gapped_start - (*query_range).begin;
    s_start = (*hsp).subject.gapped_start - (*subject_range).begin;

    (*gap_align).gap_x_dropoff = (*gapping_params).x_dropoff;

    /*
     * Previously, last argument was NULL which could cause problems for
     * tblastn.
     */
    status = blast_gapped_alignment_with_traceback(
        (*context).prog_number,
        (*query_data).data,
        (*subject_data).data,
        gap_align,
        (*context).scoring_params,
        q_start,
        s_start,
        (*query_data).length,
        (*subject_data).length,
        &raw mut fence_hit,
    ) as i32;
    if status == 0 {
        return s_new_alignment_from_gap_align(
            gap_align,
            &raw mut (*gap_align).edit_script,
            query_range,
            subject_range,
            matrix_adjust_rule,
        );
    } else {
        return null_mut();
    }
}

/// A BlastKappa_SavedParameters holds the value of certain search
/// parameters on entry to RedoAlignmentCore.  These values are
/// restored on exit.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastKappa_SavedParameters {
    /// a penalty for the existence of a gap
    pub gap_open: i32,
    /// a penalty for each residue in the
    /// gap
    pub gap_extend: i32,
    /// the original scale factor
    pub scale_factor: f64,
    /// The original matrix values
    pub orig_matrix: *mut *mut i32,
    /// expect value on entry
    pub original_expect_value: f64,
    /// copy of the original gapped Karlin-Altschul block
    /// corresponding to the first context
    pub kbp_gap_orig: *mut *mut Blast_KarlinBlk,
    /// Number of queries in this search
    pub num_queries: i32,
}

/// Release the data associated with a BlastKappa_SavedParameters and
/// delete the object
/// @param searchParams the object to be deleted [in][out]
pub unsafe extern "C-unwind" fn s_saved_parameters_free(search_params: *mut *mut BlastKappa_SavedParameters) {
    /* for convenience, remove one level of indirection from searchParams */
    let sp: *mut BlastKappa_SavedParameters = *search_params;

    if !sp.is_null() {
        if !(*sp).kbp_gap_orig.is_null() {
            let mut i: i32;
            i = 0;
            while i < (*sp).num_queries {
                if !(*(*sp).kbp_gap_orig.offset(i as isize)).is_null() {
                    blast_karlin_blk_free(*(*sp).kbp_gap_orig.offset(i as isize));
                }
                i += 1;
            }
            free((*sp).kbp_gap_orig.cast());
        }
        if !(*sp).orig_matrix.is_null() {
            nlm_int4_matrix_free(&raw mut (*sp).orig_matrix);
        }
    }
    sfree!(*search_params);
    *search_params = null_mut();
}

/// Create a new instance of BlastKappa_SavedParameters
///
/// @param rows               number of rows in the scoring matrix
/// @param numQueries         number of queries in this search
/// @param compo_adjust_mode  if >0, use composition-based statistics
/// @param positionBased      if true, the search is position-based
pub unsafe extern "C-unwind" fn s_saved_parameters_new(
    rows: i32,
    num_queries: i32,
    compo_adjust_mode: ECompoAdjustModes,
    position_based: Boolean,
) -> *mut BlastKappa_SavedParameters {
    let mut i: i32;
    let mut sp: *mut BlastKappa_SavedParameters; /* the new object */
    'error_return: {
        sp = malloc(size_of::<BlastKappa_SavedParameters>()).cast();

        if sp.is_null() {
            break 'error_return;
        }
        (*sp).kbp_gap_orig = null_mut();
        (*sp).orig_matrix = null_mut();

        (*sp).kbp_gap_orig = calloc(num_queries as usize, size_of::<*mut Blast_KarlinBlk>()).cast();
        if (*sp).kbp_gap_orig.is_null() {
            break 'error_return;
        }
        (*sp).num_queries = num_queries;
        i = 0;
        while i < num_queries {
            *(*sp).kbp_gap_orig.offset(i as isize) = null_mut();
            i += 1;
        }
        if compo_adjust_mode != eNoCompositionBasedStats {
            if position_based != 0 {
                (*sp).orig_matrix = nlm_int4_matrix_new(rows, BLASTAA_SIZE);
            } else {
                (*sp).orig_matrix = nlm_int4_matrix_new(BLASTAA_SIZE, BLASTAA_SIZE);
            }
            if (*sp).orig_matrix.is_null() {
                break 'error_return;
            }
        }
        return sp;
    }
    s_saved_parameters_free(&raw mut sp);
    null_mut()
}

/// Record the initial value of the search parameters that are to be
/// adjusted.
///
/// @param searchParams       holds the recorded values [out]
/// @param sbp                a score block [in]
/// @param scoring            gapped alignment parameters [in]
/// @param query_length       length of the concatenated query [in]
/// @param compo_adjust_mode  composition adjustment mode [in]
/// @param positionBased     is this search position-based [in]
pub unsafe extern "C-unwind" fn s_record_initial_search(
    search_params: *mut BlastKappa_SavedParameters,
    sbp: *mut BlastScoreBlk,
    scoring: *const BlastScoringParameters,
    query_length: i32,
    compo_adjust_mode: ECompoAdjustModes,
    position_based: Boolean,
) -> i32 {
    let mut i: i32;

    (*search_params).gap_open = (*scoring).gap_open;
    (*search_params).gap_extend = (*scoring).gap_extend;
    (*search_params).scale_factor = (*scoring).scale_factor;

    i = 0;
    while i < (*search_params).num_queries {
        if !(*(*sbp).kbp_gap.offset(i as isize)).is_null() {
            /* There is a kbp_gap for query i and it must be copied */
            *(*search_params).kbp_gap_orig.offset(i as isize) = blast_karlin_blk_new();
            if (*(*search_params).kbp_gap_orig.offset(i as isize)).is_null() {
                return -1;
            }
            blast_karlin_blk_copy(
                *(*search_params).kbp_gap_orig.offset(i as isize),
                *(*sbp).kbp_gap.offset(i as isize),
            );
        }
        i += 1;
    }

    if compo_adjust_mode != eNoCompositionBasedStats {
        let matrix: *mut *mut i32; /* scoring matrix */
        let mut j: i32; /* iteration index */
        let rows: i32; /* number of rows in matrix */
        if position_based != 0 {
            matrix = (*(*(*sbp).psi_matrix).pssm).data;
            rows = query_length;
        } else {
            matrix = (*(*sbp).matrix).data;
            rows = BLASTAA_SIZE;
        }

        i = 0;
        while i < rows {
            j = 0;
            while j < BLASTAA_SIZE {
                *(*(*search_params).orig_matrix.offset(i as isize)).offset(j as isize) =
                    *(*matrix.offset(i as isize)).offset(j as isize);
                j += 1;
            }
            i += 1;
        }
    }
    0
}

/// Rescale the search parameters in the search object and options
/// object to obtain more precision.
///
/// @param sbp               score block to be rescaled
/// @param sp                scoring parameters to be rescaled
/// @param num_queries       number of queries in this search
/// @param scale_factor      amount by which to scale this search
pub unsafe extern "C-unwind" fn s_rescale_search(
    sbp: *mut BlastScoreBlk,
    sp: *mut BlastScoringParameters,
    num_queries: i32,
    scale_factor: f64,
) {
    let mut i: i32;
    i = 0;
    while i < num_queries {
        if !(*(*sbp).kbp_gap.offset(i as isize)).is_null() {
            let kbp: *mut Blast_KarlinBlk = *(*sbp).kbp_gap.offset(i as isize);
            (*kbp).lambda /= scale_factor;
            (*kbp).log_k = log((*kbp).k);
        }
        i += 1;
    }

    (*sp).gap_open = blast_nint((*sp).gap_open as f64 * scale_factor) as i32;
    (*sp).gap_extend = blast_nint((*sp).gap_extend as f64 * scale_factor) as i32;
    (*sp).scale_factor = scale_factor;
}

/// Restore the parameters that were adjusted to their original values.
///
/// @param sbp                the score block to be restored
/// @param scoring            the scoring parameters to be restored
/// @param searchParams       the initial recorded values of the parameters
/// @param query_length       the concatenated query length
/// @param positionBased      is this search position-based
/// @param compo_adjust_mode  mode of composition adjustment
pub unsafe extern "C-unwind" fn s_restore_search(
    sbp: *mut BlastScoreBlk,
    scoring: *mut BlastScoringParameters,
    search_params: *const BlastKappa_SavedParameters,
    query_length: i32,
    position_based: Boolean,
    compo_adjust_mode: ECompoAdjustModes,
) {
    let mut i: i32;

    (*scoring).gap_open = (*search_params).gap_open;
    (*scoring).gap_extend = (*search_params).gap_extend;
    (*scoring).scale_factor = (*search_params).scale_factor;

    i = 0;
    while i < (*search_params).num_queries {
        if !(*(*sbp).kbp_gap.offset(i as isize)).is_null() {
            blast_karlin_blk_copy(
                *(*sbp).kbp_gap.offset(i as isize),
                *(*search_params).kbp_gap_orig.offset(i as isize),
            );
        }
        i += 1;
    }
    if compo_adjust_mode != eNoCompositionBasedStats {
        let mut j: i32; /* iteration index */
        let matrix: *mut *mut i32; /* matrix to be restored */
        let rows: i32; /* number of rows in the matrix */

        if position_based != 0 {
            matrix = (*(*(*sbp).psi_matrix).pssm).data;
            rows = query_length;
        } else {
            matrix = (*(*sbp).matrix).data;
            rows = BLASTAA_SIZE;
        }
        i = 0;
        while i < rows {
            j = 0;
            while j < BLASTAA_SIZE {
                *(*matrix.offset(i as isize)).offset(j as isize) =
                    *(*(*search_params).orig_matrix.offset(i as isize)).offset(j as isize);
                j += 1;
            }
            i += 1;
        }
    }
}

/// Initialize an object of type Blast_MatrixInfo.
///
/// @param self            object being initialized
/// @param queryBlk        the query sequence data
/// @param sbp             score block for this search
/// @param scale_factor    amount by which ungapped parameters should be
///                        scaled
/// @param matrixName      name of the matrix
pub unsafe extern "C-unwind" fn s_matrix_info_init(
    self_: *mut Blast_MatrixInfo,
    query_blk: *mut BLAST_SequenceBlk,
    sbp: *mut BlastScoreBlk,
    scale_factor: f64,
    matrix_name: *const c_char,
) -> i32 {
    let mut status: i32 = 0; /* return status */
    let len_name: usize; /* length of matrixName as a string */

    /* copy the matrix name (strdup is not standard C) */
    len_name = strlen(matrix_name);
    if ({
        (*self_).matrix_name = malloc(len_name + 1).cast();
        (*self_).matrix_name
    })
    .is_null()
    {
        return -1;
    }
    memcpy((*self_).matrix_name.cast(), matrix_name.cast(), len_name + 1);

    if (*self_).position_based != 0 {
        status = s_get_pos_based_start_freq_ratios(
            (*self_).start_freq_ratios,
            (*query_blk).length,
            (*query_blk).sequence,
            matrix_name,
            (*(*sbp).psi_matrix).freq_ratios,
        );
        if status == 0 {
            status = s_scale_pos_matrix(
                (*self_).start_matrix,
                matrix_name,
                (*(*sbp).psi_matrix).freq_ratios,
                (*query_blk).sequence,
                (*query_blk).length,
                sbp,
                scale_factor,
            );
            (*self_).ungapped_lambda = (**(*sbp).kbp_psi.add(0)).lambda / scale_factor;
        }
    } else {
        (*self_).ungapped_lambda = (*(*sbp).kbp_ideal).lambda / scale_factor;
        status = s_get_start_freq_ratios((*self_).start_freq_ratios, matrix_name);
        if status == 0 {
            blast_int4_matrix_from_freq(
                (*self_).start_matrix,
                (*self_).cols,
                (*self_).start_freq_ratios,
                (*self_).ungapped_lambda,
            );
        }
    }
    status
}

/// Create an array of 8-mers for a sequence, such that index of each 8-mer
/// is the same as its position in the query
pub unsafe extern "C-unwind" fn s_create_word_array(seq_data: *const u8, seq_len: i32, words: *mut *mut u64) -> i32 {
    let word_size: i32 = 8; /* word size for k-mer matching */
    let query_hashes: *mut u64; /* list of hashes for query words */
    /* mask for computing hash
    values */
    let mask: u64 = 1099511627775;
    let mut i: i32;

    /* if query or subject length is smaller than word size, exit */
    if seq_data.is_null() || words.is_null() || seq_len < word_size {
        return -1;
    }

    query_hashes = calloc((seq_len - word_size + 1) as usize, size_of::<u64>()).cast();
    *words = query_hashes;

    if query_hashes.is_null() {
        return -1;
    }

    /* find query word hashes */
    *query_hashes.add(0) = s_get_hash(seq_data.add(0), word_size);
    i = 1;
    while i < seq_len - word_size {
        *query_hashes.offset(i as isize) = *query_hashes.offset((i - 1) as isize);
        *query_hashes.offset(i as isize) <<= 5;
        *query_hashes.offset(i as isize) &= mask;
        *query_hashes.offset(i as isize) += *seq_data.offset((i + word_size - 1) as isize) as u64;
        i += 1;
    }

    0
}

pub unsafe extern "C-unwind" fn s_free_blast_compo_query_info_array(
    query_info: *mut *mut BlastCompo_QueryInfo,
    num_queries: i32,
) {
    let mut i: i32;

    if query_info.is_null() {
        return;
    }

    i = 0;
    while i < num_queries {
        if !(*(*query_info).offset(i as isize)).words.is_null() {
            free((*(*query_info).offset(i as isize)).words.cast());
        }
        i += 1;
    }

    free((*query_info).cast());
    *query_info = null_mut();
}

/// Save information about all queries in an array of objects of type
/// BlastCompo_QueryInfo.
///
/// @param query_data        query sequence data
/// @param blast_query_info  information about all queries, as an
///                          internal blast data structure
///
/// @return the new array on success, or NULL on error
pub unsafe extern "C-unwind" fn s_get_query_info(
    query_data: *mut u8,
    blast_query_info: *const BlastQueryInfo,
    skip: Boolean,
) -> *mut BlastCompo_QueryInfo {
    let mut i: i32; /* loop index */
    let compo_query_info: *mut BlastCompo_QueryInfo; /* the new array */
    /* the number of queries/elements in
    compo_query_info */
    let num_queries: i32;

    num_queries = (*blast_query_info).last_context + 1;
    compo_query_info = calloc(num_queries as usize, size_of::<BlastCompo_QueryInfo>()).cast();
    if !compo_query_info.is_null() {
        i = 0;
        while i < num_queries {
            let query_info: *mut BlastCompo_QueryInfo = compo_query_info.offset(i as isize);
            let query_context: *const BlastContextInfo = (*blast_query_info).contexts.offset(i as isize);

            (*query_info).eff_search_space = (*query_context).eff_searchsp as f64;
            (*query_info).origin = (*query_context).query_offset;
            (*query_info).seq.data = query_data.offset((*query_info).origin as isize);
            (*query_info).seq.length = (*query_context).query_length;
            (*query_info).words = null_mut();

            s_create_word_array(
                (*query_info).seq.data,
                (*query_info).seq.length,
                &raw mut (*query_info).words,
            );
            if skip == 0 {
                blast_read_aa_composition(
                    &raw mut (*query_info).composition,
                    BLASTAA_SIZE,
                    (*query_info).seq.data,
                    (*query_info).seq.length,
                );
            }
            i += 1;
        }
    }
    compo_query_info
}

/// Create a new object of type BlastCompo_GappingParams.  The new
/// object contains the parameters needed by the composition adjustment
/// library to compute a gapped alignment.
///
/// @param context     the data structures needed by callback functions
///                    that perform the gapped alignments.
/// @param extendParams parameters used for a gapped extension
/// @param num_queries  the number of queries in the concatenated query
pub unsafe extern "C-unwind" fn s_gapping_params_new(
    context: *mut BlastKappa_GappingParamsContext,
    extend_params: *const BlastExtensionParameters,
    num_queries: i32,
) -> *mut BlastCompo_GappingParams {
    let mut i: i32;
    let mut min_lambda: f64 = f64::MAX; /* smallest gapped Lambda */
    let scoring: *const BlastScoringParameters = (*context).scoring_params;
    let options: *const BlastExtensionOptions = (*extend_params).options;
    /* The new object */
    let mut gapping_params: *mut BlastCompo_GappingParams = null_mut();

    gapping_params = malloc(size_of::<BlastCompo_GappingParams>()).cast();
    if gapping_params.is_null() {
        return null_mut();
    }

    (*gapping_params).gap_open = (*scoring).gap_open;
    (*gapping_params).gap_extend = (*scoring).gap_extend;
    (*gapping_params).context = context.cast();

    i = 0;
    while i < num_queries {
        if !(*(*(*context).sbp).kbp_gap.offset(i as isize)).is_null()
            && (**(*(*context).sbp).kbp_gap.offset(i as isize)).lambda < min_lambda
        {
            min_lambda = (**(*(*context).sbp).kbp_gap.offset(i as isize)).lambda;
        }
        i += 1;
    }
    (*gapping_params).x_dropoff = MAX(
        (*options).gap_x_dropoff_final * NCBIMATH_LN2 / min_lambda,
        (*extend_params).gap_x_dropoff_final as f64,
    ) as i32;
    (*(*context).gap_align).gap_x_dropoff = (*gapping_params).x_dropoff;

    gapping_params
}

pub static mut redo_align_callbacks: Blast_RedoAlignCallbacks = Blast_RedoAlignCallbacks {
    calc_lambda: Some(s_calc_lambda),
    get_range: Some(s_sequence_get_range),
    redo_one_alignment: Some(s_redo_one_alignment),
    new_xdrop_align: Some(s_new_alignment_using_xdrop),
    free_align_traceback: Some(s_free_edit_script),
};

/// Bit score per alignment position threshold for preliminaru near identical
/// test
pub const NEAR_IDENTICAL_BITS_PER_POSITION: f64 = 1.74;

/// Declared inside Blast_RedoAlignmentCore_MT in the original.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPListLinkedList {
    pub match_: *mut BlastHSPList,
    pub next: *mut BlastHSPListLinkedList,
}

/// Read the parameters required for the Blast_RedoOneMatch* functions from
/// the corresponding parameters in standard BLAST datatypes.  Return a new
/// object representing these parameters.
pub unsafe extern "C-unwind" fn s_get_align_params(
    context: *mut BlastKappa_GappingParamsContext,
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    hit_params: *const BlastHitSavingParameters,
    extend_params: *const BlastExtensionParameters,
) -> *mut Blast_RedoAlignParams {
    let mut status: i32 = 0; /* status code */
    let rows: i32; /* number of rows in the scoring matrix */
    let cutoff_s: i32; /* cutoff score for saving an alignment */
    let cutoff_e: f64; /* cutoff evalue for saving an alignment */
    /* parameters needed to compute a gapped
    alignment */
    let mut gapping_params: *mut BlastCompo_GappingParams = null_mut();
    let mut scaled_matrix_info: *mut Blast_MatrixInfo; /* information about the scoring matrix */
    /* does this kind of search translate the database sequence */
    let subject_is_translated: i32 = ((*context).prog_number == eBlastTypeTblastn
        || (*context).prog_number == eBlastTypeRpsTblastn) as i32;
    let query_is_translated: i32 = ((*context).prog_number == eBlastTypeBlastx) as i32;
    /* is this a positiion-based search */
    let position_based: Boolean = (!(*(*context).sbp).psi_matrix.is_null()) as Boolean;
    /* will BLAST_LinkHsps be called to assign e-values */
    let do_link_hsps: Boolean = (*hit_params).do_sum_stats;
    let compo_adjust_mode: ECompoAdjustModes =
        (*(*extend_params).options).composition_based_stats as ECompoAdjustModes;

    /* per position bit score cutoff for testing whether sequences are
    near identical */
    let near_identical_cutoff_bits: f64 = NEAR_IDENTICAL_BITS_PER_POSITION;

    /* score block is already scaled by context->localScalingFactor */
    let mut near_identical_cutoff: f64 = 0.0;
    let mut index: i32;
    index = (*query_info).first_context;
    while index <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(index as isize)).is_valid != 0 {
            near_identical_cutoff = near_identical_cutoff_bits * NCBIMATH_LN2
                / (**(*(*context).sbp).kbp_gap.offset(index as isize)).lambda;
            break;
        }
        index += 1;
    }

    if do_link_hsps != 0 {
        debug_assert!(!(*hit_params).link_hsp_params.is_null());
        cutoff_s = ((*hit_params).cutoff_score_min as f64 * (*context).local_scaling_factor) as i32;
    } else {
        /* There is no cutoff score; we consider e-values instead */
        cutoff_s = 1;
    }
    cutoff_e = (*(*hit_params).options).expect_value;
    rows = (if position_based != 0 { (*query_info).max_length } else { BLASTAA_SIZE as u32 }) as i32;
    scaled_matrix_info = blast_matrix_info_new(rows, BLASTAA_SIZE, position_based as i32);
    status = s_matrix_info_init(
        scaled_matrix_info,
        query_blk,
        (*context).sbp,
        (*context).local_scaling_factor,
        (*(*(*context).scoring_params).options).matrix,
    );
    if status != 0 {
        return null_mut();
    }
    gapping_params = s_gapping_params_new(context, extend_params, (*query_info).last_context + 1);
    if gapping_params.is_null() {
        return null_mut();
    } else {
        return blast_redo_align_params_new(
            &raw mut scaled_matrix_info,
            &raw mut gapping_params,
            compo_adjust_mode,
            position_based as i32,
            query_is_translated,
            subject_is_translated,
            (*query_info).max_length as i32,
            cutoff_s,
            cutoff_e,
            do_link_hsps as i32,
            &raw const redo_align_callbacks,
            near_identical_cutoff,
        );
    }
}

/// Convert an array of BlastCompo_Heap objects to a BlastHSPResults structure.
///
/// @param results        BLAST core external results structure (pre-SeqAlign)
///                       [out]
/// @param heaps          an array of BlastCompo_Heap objects
/// @param hitlist_size   size of each list in the results structure above [in]
pub unsafe extern "C-unwind" fn s_fill_results_from_compo_heaps(
    results: *mut BlastHSPResults,
    heaps: *mut BlastCompo_Heap,
    hitlist_size: i32,
) {
    let mut query_index: i32; /* loop index */
    let num_queries: i32; /* Number of queries in this search */

    num_queries = (*results).num_queries;
    query_index = 0;
    while query_index < num_queries {
        let mut hsp_list: *mut BlastHSPList;
        let hitlist: *mut BlastHitList;
        let heap: *mut BlastCompo_Heap = heaps.offset(query_index as isize);

        *(*results).hitlist_array.offset(query_index as isize) = blast_hit_list_new(hitlist_size);
        hitlist = *(*results).hitlist_array.offset(query_index as isize);

        while !({
            hsp_list = blast_compo_heap_pop(heap).cast();
            hsp_list
        })
        .is_null()
        {
            blast_hit_list_update(hitlist, hsp_list);
        }
        query_index += 1;
    }
    blast_hsp_results_reverse_order(results);
}

/// Remove all matches from a BlastCompo_Heap.
pub unsafe extern "C-unwind" fn s_clear_heap(self_: *mut BlastCompo_Heap) {
    let mut hsp_list: *mut BlastHSPList = null_mut(); /* an element of the heap */

    while !({
        hsp_list = blast_compo_heap_pop(self_).cast();
        hsp_list
    })
    .is_null()
    {
        hsp_list = blast_hsp_list_free(hsp_list);
    }
}

/// Free a BlastGapAlignStruct copy created by s_BlastGapAlignStruct_Copy
///
/// @param copy Pointer to BlastGapAlignStruct to be freed
pub unsafe extern "C-unwind" fn s_blast_gap_align_struct_free(mut copy: *mut BlastGapAlignStruct) {
    {
        while !(*copy).state_struct.is_null() {
            let mut cur: *mut GapStateArrayStruct = (*copy).state_struct;
            (*copy).state_struct = (*(*copy).state_struct).next;
            if !(*cur).state_array.is_null() {
                sfree!((*cur).state_array);
            }
            if !cur.is_null() {
                sfree!(cur);
            }
        }
    }
    {
        if !(*copy).edit_script.is_null() {
            if !(*(*copy).edit_script).op_type.is_null() {
                sfree!((*(*copy).edit_script).op_type);
            }
            if !(*(*copy).edit_script).num.is_null() {
                sfree!((*(*copy).edit_script).num);
            }
            sfree!((*copy).edit_script);
        }
    }
    {
        if !(*copy).fwd_prelim_tback.is_null() {
            if !(*(*copy).fwd_prelim_tback).edit_ops.is_null() {
                sfree!((*(*copy).fwd_prelim_tback).edit_ops);
            }
            sfree!((*copy).fwd_prelim_tback);
        }
    }
    {
        if !(*copy).rev_prelim_tback.is_null() {
            if !(*(*copy).rev_prelim_tback).edit_ops.is_null() {
                sfree!((*(*copy).rev_prelim_tback).edit_ops);
            }
            sfree!((*copy).rev_prelim_tback);
        }
    }
    {
        if !(*copy).greedy_align_mem.is_null() {
            sfree!((*copy).greedy_align_mem);
        }
    }
    {
        if !(*copy).dp_mem.is_null() {
            sfree!((*copy).dp_mem);
        }
    }
    {
        if !(*copy).sbp.is_null() {
            sfree!((*copy).sbp);
        }
    }
    sfree!(copy);
}

/// Create a "deep" copy of a BlastGapAlignStruct structure.
///
/// Non-pointer structure members are copied.  Pointers to data which will
/// only be read are copied.  For data which will be changing, memory for copies
/// will be allocated and new pointers will be assigned to them.  The process
/// repeats down the structure hierarchy until all pointers are dealt with.
///
/// @param orig Pointer to BlastGapAlignStruct structure to be copied
/// @param sbp  Pointer to BlastScoreBlk structure, required to set copy->sbp
///
/// @return Pointer to copy of original BlastGapAlignStruct structure
pub unsafe extern "C-unwind" fn s_blast_gap_align_struct_copy(
    orig: *mut BlastGapAlignStruct,
    sbp: *mut BlastScoreBlk,
) -> *mut BlastGapAlignStruct {
    let copy: *mut BlastGapAlignStruct = calloc(1, size_of::<BlastGapAlignStruct>()).cast();

    // Copy plain old data (ints, doubles, booleans, ...).
    // Any pointer members will be processed separately.
    memcpy(copy.cast(), orig.cast(), size_of::<BlastGapAlignStruct>());

    {
        let mut o: *mut GapStateArrayStruct = (*orig).state_struct;
        if !o.is_null() {
            let mut c: *mut GapStateArrayStruct = calloc(1, size_of::<GapStateArrayStruct>()).cast();
            (*copy).state_struct = c;
            memcpy(c.cast(), o.cast(), size_of::<GapStateArrayStruct>());
            (*c).state_array = calloc((*c).length as usize, size_of::<u8>()).cast();
            let mut i: i32;
            i = 0;
            while i < (*c).length {
                *(*c).state_array.offset(i as isize) = *(*o).state_array.offset(i as isize);
                i += 1;
            }
            while !(*o).next.is_null() {
                (*c).next = calloc(1, size_of::<GapStateArrayStruct>()).cast();
                c = (*c).next;
                o = (*o).next;
                memcpy(c.cast(), o.cast(), size_of::<GapStateArrayStruct>());
                (*c).state_array = calloc((*c).length as usize, size_of::<u8>()).cast();
                let mut i: i32;
                i = 0;
                while i < (*c).length {
                    *(*c).state_array.offset(i as isize) = *(*o).state_array.offset(i as isize);
                    i += 1;
                }
            }
        }
    }
    {
        let o: *mut GapEditScript = (*orig).edit_script;
        if !o.is_null() {
            let c: *mut GapEditScript = calloc(1, size_of::<GapEditScript>()).cast();
            (*copy).edit_script = c;
            memcpy(c.cast(), o.cast(), size_of::<GapEditScript>());
            (*c).op_type = calloc((*o).size as usize, size_of::<EGapAlignOpType>()).cast();
            (*c).num = calloc((*o).size as usize, size_of::<i32>()).cast();
            let mut i: i32;
            i = 0;
            while i < (*o).size {
                *(*c).op_type.offset(i as isize) = *(*o).op_type.offset(i as isize);
                *(*c).num.offset(i as isize) = *(*o).num.offset(i as isize);
                i += 1;
            }
        }
    }
    {
        let o: *mut GapPrelimEditBlock = (*orig).fwd_prelim_tback;
        if !o.is_null() {
            let c: *mut GapPrelimEditBlock = calloc(1, size_of::<GapPrelimEditBlock>()).cast();
            (*copy).fwd_prelim_tback = c;
            memcpy(c.cast(), o.cast(), size_of::<GapPrelimEditBlock>());
            (*c).edit_ops = calloc((*o).num_ops_allocated as usize, size_of::<GapPrelimEditScript>()).cast();
            let mut i: i32;
            i = 0;
            while i < (*o).num_ops_allocated {
                (*(*c).edit_ops.offset(i as isize)).op_type = (*(*o).edit_ops.offset(i as isize)).op_type;
                (*(*c).edit_ops.offset(i as isize)).num = (*(*o).edit_ops.offset(i as isize)).num;
                i += 1;
            }
        }
    }
    {
        let o: *mut GapPrelimEditBlock = (*orig).rev_prelim_tback;
        if !o.is_null() {
            let c: *mut GapPrelimEditBlock = calloc(1, size_of::<GapPrelimEditBlock>()).cast();
            (*copy).rev_prelim_tback = c;
            memcpy(c.cast(), o.cast(), size_of::<GapPrelimEditBlock>());
            (*c).edit_ops = calloc((*o).num_ops_allocated as usize, size_of::<GapPrelimEditScript>()).cast();
            let mut i: i32;
            i = 0;
            while i < (*o).num_ops_allocated {
                (*(*c).edit_ops.offset(i as isize)).op_type = (*(*o).edit_ops.offset(i as isize)).op_type;
                (*(*c).edit_ops.offset(i as isize)).num = (*(*o).edit_ops.offset(i as isize)).num;
                i += 1;
            }
        }
    }
    {
        let o: *mut SGreedyAlignMem = (*orig).greedy_align_mem;
        if !o.is_null() {
            let c: *mut SGreedyAlignMem = calloc(1, size_of::<SGreedyAlignMem>()).cast();
            (*copy).greedy_align_mem = c;
            memcpy(c.cast(), o.cast(), size_of::<SGreedyAlignMem>());
        }
    }
    {
        let o: *mut BlastGapDP = (*orig).dp_mem;
        if !o.is_null() {
            let c: *mut BlastGapDP = calloc((*orig).dp_mem_alloc as usize, size_of::<BlastGapDP>()).cast();
            (*copy).dp_mem = c;
            memcpy(c.cast(), o.cast(), (*orig).dp_mem_alloc as usize * size_of::<BlastGapDP>());
        }
    }
    {
        (*copy).sbp = sbp;
    }

    copy
}

/// Free a BlastScoreBlk copy created by s_BlastScoreBlk_Copy
///
/// BlastScoreBlk* pointer "bsb_ptr" should be passed as (&bsb_ptr);
/// this function will set bsb_ptr to NULL before returning.
///
/// @param copy Pointer to (pointer to BlastScoreBlk to be freed)
pub unsafe extern "C-unwind" fn s_blast_score_blk_free(copy: *mut *mut BlastScoreBlk) {
    blast_score_blk_free(*copy);
    *copy = null_mut();
}

/// Create a "deep" copy of a BlastScoreBlk structure.
///
/// Non-pointer structure members are copied.  Pointers to data which will
/// only be read are copied.  For data which will be changing, memory for copies
/// will be allocated and new pointers will be assigned to them.  The process
/// repeats down the structure hierarchy until all pointers are dealt with.
///
/// @param program            The program type
/// @param orig               Pointer to BlastScoreBlk structure to be copied
/// @param alphabet_code      Alphabet code
/// @param number_of_contexts Number of contexts
///
/// @return Pointer to copy of original BlastScoreBlk structure
pub unsafe extern "C-unwind" fn s_blast_score_blk_copy(
    program: EBlastProgramType,
    orig: *mut BlastScoreBlk,
    _alphabet_code: u8,
    _number_of_contexts: i32,
) -> *mut BlastScoreBlk {
    let copy: *mut BlastScoreBlk = blast_score_blk_new((*orig).alphabet_code, (*orig).number_of_contexts);
    if copy.is_null() {
        return null_mut();
    }

    (*copy).alphabet_start = (*orig).alphabet_start;
    (*copy).name = strdup((*orig).name);
    (*copy).comments = (*orig).comments;
    /* Deep-copy orig->matrix */
    if !(*orig).matrix.is_null() {
        if (*copy).matrix.is_null() {
            return blast_score_blk_free(copy);
        }
        let m: *mut SBlastScoreMatrix = (*copy).matrix;
        if !(*m).data.is_null() && !(*(*orig).matrix).data.is_null() {
            let mut i: i32;
            i = 0;
            while (i as usize) < (*(*orig).matrix).ncols {
                memcpy(
                    (*(*m).data.offset(i as isize)).cast(),
                    (*(*(*orig).matrix).data.offset(i as isize)).cast(),
                    (*m).nrows * size_of::<i32>(),
                );
                i += 1;
            }
        }
        if !(*m).freqs.is_null() && !(*(*orig).matrix).freqs.is_null() {
            memcpy((*m).freqs.cast(), (*(*orig).matrix).freqs.cast(), (*m).ncols * size_of::<f64>());
        }
        (*m).lambda = (*(*orig).matrix).lambda;
    }
    /* Deep-copy orig->psi_matrix */
    if !(*orig).psi_matrix.is_null() && !(*(*orig).psi_matrix).pssm.is_null() {
        (*copy).psi_matrix = s_psi_blast_score_matrix_new((*(*(*orig).psi_matrix).pssm).ncols);
        if (*copy).psi_matrix.is_null() {
            return blast_score_blk_free(copy);
        }
        let pm: *mut SPsiBlastScoreMatrix = (*copy).psi_matrix;
        let m: *mut SBlastScoreMatrix = (*pm).pssm;
        if !(*m).data.is_null() && !(*(*(*orig).psi_matrix).pssm).data.is_null() {
            let mut i: i32;
            i = 0;
            while (i as usize) < (*(*(*orig).psi_matrix).pssm).ncols {
                memcpy(
                    (*(*m).data.offset(i as isize)).cast(),
                    (*(*(*(*orig).psi_matrix).pssm).data.offset(i as isize)).cast(),
                    (*m).nrows * size_of::<i32>(),
                );
                i += 1;
            }
        }
        if !(*m).freqs.is_null() && !(*(*(*orig).psi_matrix).pssm).freqs.is_null() {
            memcpy(
                (*m).freqs.cast(),
                (*(*(*orig).psi_matrix).pssm).freqs.cast(),
                (*m).ncols * size_of::<f64>(),
            );
        }
        (*m).lambda = (*(*(*orig).psi_matrix).pssm).lambda;
        if !(*pm).freq_ratios.is_null() && !(*(*orig).psi_matrix).freq_ratios.is_null() {
            let mut i: i32;
            i = 0;
            while (i as usize) < (*(*(*orig).psi_matrix).pssm).ncols {
                memcpy(
                    (*(*pm).freq_ratios.offset(i as isize)).cast(),
                    (*(*(*orig).psi_matrix).freq_ratios.offset(i as isize)).cast(),
                    (*(*(*orig).psi_matrix).pssm).nrows * size_of::<f64>(),
                );
                i += 1;
            }
        }
        if !(*(*orig).psi_matrix).kbp.is_null() {
            memcpy((*pm).kbp.cast(), (*(*orig).psi_matrix).kbp.cast(), size_of::<Blast_KarlinBlk>());
        }
    }
    (*copy).matrix_only_scoring = (*orig).matrix_only_scoring;
    (*copy).complexity_adjusted_scoring = (*orig).complexity_adjusted_scoring;
    (*copy).loscore = (*orig).loscore;
    (*copy).hiscore = (*orig).hiscore;
    (*copy).penalty = (*orig).penalty;
    (*copy).reward = (*orig).reward;
    (*copy).read_in_matrix = (*orig).read_in_matrix;
    if blast_query_is_pssm(program) != 0 {
        (*copy).kbp = (*copy).kbp_psi;
        (*copy).kbp_gap = (*copy).kbp_gap_psi;
    } else {
        (*copy).kbp = (*copy).kbp_std;
        (*copy).kbp_gap = (*copy).kbp_gap_std;
    }
    if !(*orig).gbp.is_null() {
        memcpy((*copy).gbp.cast(), (*orig).gbp.cast(), size_of::<Blast_GumbelBlk>());
    }
    let mut ctx: i32;
    ctx = 0;
    while ctx < (*orig).number_of_contexts {
        if !(*orig).sfp.is_null() && !(*(*orig).sfp.offset(ctx as isize)).is_null() {
            *(*copy).sfp.offset(ctx as isize) = blast_score_freq_new(
                (**(*orig).sfp.offset(ctx as isize)).score_min,
                (**(*orig).sfp.offset(ctx as isize)).score_max,
            );
            if (*(*copy).sfp.offset(ctx as isize)).is_null() {
                return blast_score_blk_free(copy);
            }
            (**(*copy).sfp.offset(ctx as isize)).obs_min = (**(*orig).sfp.offset(ctx as isize)).obs_min;
            (**(*copy).sfp.offset(ctx as isize)).obs_max = (**(*orig).sfp.offset(ctx as isize)).obs_max;
            (**(*copy).sfp.offset(ctx as isize)).score_avg = (**(*orig).sfp.offset(ctx as isize)).score_avg;
            let r: i32 = (**(*orig).sfp.offset(ctx as isize)).score_max
                - (**(*orig).sfp.offset(ctx as isize)).score_min
                + 1;
            memcpy(
                (**(*copy).sfp.offset(ctx as isize)).sprob0.cast(),
                (**(*orig).sfp.offset(ctx as isize)).sprob0.cast(),
                r as usize * size_of::<f64>(),
            );
        }
        if !(*orig).kbp_std.is_null() && !(*(*orig).kbp_std.offset(ctx as isize)).is_null() {
            *(*copy).kbp_std.offset(ctx as isize) = blast_karlin_blk_new();
            if blast_karlin_blk_copy(
                *(*copy).kbp_std.offset(ctx as isize),
                *(*orig).kbp_std.offset(ctx as isize),
            ) != 0
            {
                return blast_score_blk_free(copy);
            }
        }
        if !(*orig).kbp_gap_std.is_null() && !(*(*orig).kbp_gap_std.offset(ctx as isize)).is_null() {
            *(*copy).kbp_gap_std.offset(ctx as isize) = blast_karlin_blk_new();
            if blast_karlin_blk_copy(
                *(*copy).kbp_gap_std.offset(ctx as isize),
                *(*orig).kbp_gap_std.offset(ctx as isize),
            ) != 0
            {
                return blast_score_blk_free(copy);
            }
        }
        if !(*orig).kbp_psi.is_null() && !(*(*orig).kbp_psi.offset(ctx as isize)).is_null() {
            *(*copy).kbp_psi.offset(ctx as isize) = blast_karlin_blk_new();
            if blast_karlin_blk_copy(
                *(*copy).kbp_psi.offset(ctx as isize),
                *(*orig).kbp_psi.offset(ctx as isize),
            ) != 0
            {
                return blast_score_blk_free(copy);
            }
        }
        if !(*orig).kbp_gap_psi.is_null() && !(*(*orig).kbp_gap_psi.offset(ctx as isize)).is_null() {
            *(*copy).kbp_gap_psi.offset(ctx as isize) = blast_karlin_blk_new();
            if blast_karlin_blk_copy(
                *(*copy).kbp_gap_psi.offset(ctx as isize),
                *(*orig).kbp_gap_psi.offset(ctx as isize),
            ) != 0
            {
                return blast_score_blk_free(copy);
            }
        }
        if blast_query_is_pssm(program) != 0 {
            *(*copy).kbp.offset(ctx as isize) = *(*copy).kbp_psi.offset(ctx as isize);
            *(*copy).kbp_gap.offset(ctx as isize) = *(*copy).kbp_gap_psi.offset(ctx as isize);
        } else {
            *(*copy).kbp.offset(ctx as isize) = *(*copy).kbp_std.offset(ctx as isize);
            *(*copy).kbp_gap.offset(ctx as isize) = *(*copy).kbp_gap_std.offset(ctx as isize);
        }
        ctx += 1;
    }
    if !(*orig).kbp_ideal.is_null() {
        (*copy).kbp_ideal = blast_karlin_blk_new();
        if blast_karlin_blk_copy((*copy).kbp_ideal, (*orig).kbp_ideal) != 0 {
            return blast_score_blk_free(copy);
        }
    }
    (*copy).ambiguous_res = calloc((*orig).ambig_size as usize, size_of::<u8>()).cast();
    if !(*orig).ambiguous_res.is_null() {
        memcpy((*copy).ambiguous_res.cast(), (*orig).ambiguous_res.cast(), (*orig).ambig_size as usize);
    }
    (*copy).ambig_size = (*orig).ambig_size;
    (*copy).ambig_occupy = (*orig).ambig_occupy;
    (*copy).round_down = (*orig).round_down;

    copy
}

///  Recompute alignments for each match found by the gapped BLAST
///  algorithm.  Single-thread adapter to Blast_RedoAlignmentCore_MT.
pub unsafe extern "C-unwind" fn blast_redo_alignment_core(
    program_number: EBlastProgramType,
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    sbp: *mut BlastScoreBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    seq_src: *const BlastSeqSrc,
    default_db_genetic_code: i32,
    this_match: *mut BlastHSPList,
    hsp_stream: *mut BlastHSPStream,
    scoring_params: *mut BlastScoringParameters,
    extend_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    psi_options: *const PSIBlastOptions,
    results: *mut BlastHSPResults,
) -> i16 {
    /* number of threads */
    blast_redo_alignment_core_mt(
        program_number,
        1,
        query_blk,
        query_info,
        sbp,
        subject_blk,
        seq_src,
        default_db_genetic_code,
        this_match,
        hsp_stream,
        scoring_params,
        extend_params,
        hit_params,
        psi_options,
        results,
    )
}

///  Recompute alignments for each match found by the gapped BLAST
///  algorithm.
pub unsafe extern "C-unwind" fn blast_redo_alignment_core_mt(
    program_number: EBlastProgramType,
    _num_threads: u32,
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    sbp: *mut BlastScoreBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    seq_src: *const BlastSeqSrc,
    default_db_genetic_code: i32,
    this_match: *mut BlastHSPList,
    hsp_stream: *mut BlastHSPStream,
    scoring_params: *mut BlastScoringParameters,
    extend_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    psi_options: *const PSIBlastOptions,
    results: *mut BlastHSPResults,
) -> i16 {
    let mut status_code: i32 = 0; /* return value code */
    /* the factor by which to scale the scoring system in order to
     * obtain greater precision */
    let local_scaling_factor: f64;
    /* forbidden ranges for each database position (used in
     * Smith-Waterman alignments) */
    let _forbidden: Blast_ForbiddenRanges = core::mem::zeroed();
    /* a collection of alignments for each query sequence with
     * sequences from the database */
    let mut redone_matches: *mut BlastCompo_Heap = null_mut();
    /* stores all fields needed for computing a compositionally
     * adjusted score matrix using Newton's method */
    let mut n_rrecord_tld: *mut *mut Blast_CompositionWorkspace = null_mut();
    /* loop index */
    let mut query_index: i32;
    /* number of queries in the concatenated query */
    let num_queries: i32 = (*query_info).num_queries;
    /* number of contexts in the concatenated query */
    let num_contexts: i32 = (*query_info).last_context + 1;
    /* number of contexts within a query */
    let num_frames: i32 = if program_number == eBlastTypeBlastx { 6 } else { 1 };
    /* keeps track of gapped alignment params */
    let mut gap_align: *mut BlastGapAlignStruct = null_mut();
    /* the values of the search parameters that will be recorded, altered
     * in the search structure in this routine, and then restored before
     * the routine exits. */
    let mut saved_params: *mut BlastKappa_SavedParameters = null_mut();
    /* All alignments above this value will be reported, no matter how many. */
    let inclusion_ethresh: f64;

    let mut local_results: *mut BlastHSPResults = null_mut();

    let mut query_info_tld: *mut *mut BlastCompo_QueryInfo = null_mut();
    let mut num_contexts_tld: *mut i32 = null_mut();
    let mut num_queries_tld: *mut i32 = null_mut();
    let mut composition_test_index_tld: *mut i32 = null_mut();
    let mut redo_align_params_tld: *mut *mut Blast_RedoAlignParams = null_mut();
    let mut subject_blk_tld: *mut *mut BLAST_SequenceBlk = null_mut();
    let position_based: Boolean = (!(*sbp).psi_matrix.is_null()) as Boolean;
    let mut compo_adjust_mode: ECompoAdjustModes =
        (*(*extend_params).options).composition_based_stats as ECompoAdjustModes;
    let smith_waterman: Boolean = ((*(*extend_params).options).e_tback_ext == eSmithWatermanTbck) as Boolean;

    /* which test function do we use to see if a composition-adjusted
    p-value is desired; value needs to be passed in eventually*/
    let composition_test_index: i32 = (*(*extend_params).options).unified_p;
    let genetic_code_string: *mut u8 = gen_code_singleton_find(default_db_genetic_code as u32);
    let actual_num_threads: i32;
    let mut redone_matches_tld: *mut *mut BlastCompo_Heap = core::ptr::null_mut();
    let mut alignments_tld: *mut *mut *mut BlastCompo_Alignment = core::ptr::null_mut();
    let mut incoming_align_set_tld: *mut *mut *mut BlastCompo_Alignment = core::ptr::null_mut();
    let mut saved_params_tld: *mut *mut BlastKappa_SavedParameters = core::ptr::null_mut();
    let mut sbp_tld: *mut *mut BlastScoreBlk = core::ptr::null_mut();
    let mut gapping_params_context_tld: *mut BlastKappa_GappingParamsContext = core::ptr::null_mut();
    let mut matrix_tld: *mut *mut *mut i32 = core::ptr::null_mut();
    let mut status_code_tld: *mut i32 = core::ptr::null_mut();
    let mut seqsrc_tld: *mut *mut BlastSeqSrc = core::ptr::null_mut();
    let mut gap_align_tld: *mut *mut BlastGapAlignStruct = core::ptr::null_mut();
    let mut score_params_tld: *mut *mut BlastScoringParameters = core::ptr::null_mut();
    let mut hit_params_tld: *mut *mut BlastHitSavingParameters = core::ptr::null_mut();
    let mut results_tld: *mut *mut BlastHSPResults = core::ptr::null_mut();
    let mut forbidden_tld: *mut *mut Blast_ForbiddenRanges = core::ptr::null_mut();
    let mut i: i32;
    let mut these_matches: *mut *mut BlastHSPList = core::ptr::null_mut();
    'function_cleanup: {
        debug_assert!(
            program_number == eBlastTypeBlastp
                || program_number == eBlastTypeTblastn
                || program_number == eBlastTypeBlastx
                || program_number == eBlastTypePsiBlast
                || program_number == eBlastTypeRpsBlast
                || program_number == eBlastTypeRpsTblastn
        );

        if 0 == strcmp((*(*scoring_params).options).matrix, c"BLOSUM62_20".as_ptr())
            && compo_adjust_mode == eNoCompositionBasedStats
        {
            /* BLOSUM62_20 only makes sense if
             * compo_adjust_mode is on */
            return -1;
        }
        if position_based != 0 {
            /* Position based searches can only use traditional
             * composition based stats */
            if compo_adjust_mode as i32 > 1 {
                compo_adjust_mode = eCompositionBasedStats;
            }
            /* A position-based search can only have one query */
            debug_assert!((*query_info).num_queries == 1);
            debug_assert!((*query_blk).length == (*(*(*sbp).psi_matrix).pssm).ncols as i32);
        }

        if compo_adjust_mode as i32 > 1
            && blast_frequency_data_is_available((*(*scoring_params).options).matrix) == 0
        {
            return -1; /* Unsupported matrix */
        }
        /**/
        /* this can be NULL for CBl2Seq */
        inclusion_ethresh =
            if !psi_options.is_null() { (*psi_options).inclusion_ethresh } else { PSI_INCLUSION_ETHRESH };
        debug_assert!(inclusion_ethresh != 0.0);

        actual_num_threads = 1;

        /* Initialize savedParams */
        saved_params = s_saved_parameters_new(
            (*query_info).max_length as i32,
            num_contexts,
            compo_adjust_mode,
            position_based,
        );
        if saved_params.is_null() {
            status_code = -1;
            break 'function_cleanup;
        }
        status_code = s_record_initial_search(
            saved_params,
            sbp,
            scoring_params,
            (*query_info).max_length as i32,
            compo_adjust_mode,
            position_based,
        );
        if status_code != 0 {
            break 'function_cleanup;
        }

        if compo_adjust_mode != eNoCompositionBasedStats {
            if 0 == strcmp((*(*scoring_params).options).matrix, c"BLOSUM62_20".as_ptr()) {
                local_scaling_factor = (SCALING_FACTOR / 10) as f64;
            } else {
                local_scaling_factor = SCALING_FACTOR as f64;
            }
        } else {
            local_scaling_factor = 1.0;
        }
        s_rescale_search(sbp, scoring_params, num_contexts, local_scaling_factor);
        status_code = blast_gap_align_struct_new(
            scoring_params,
            extend_params,
            (if !seq_src.is_null() { blast_seq_src_get_max_seq_len(seq_src) } else { (*subject_blk).length })
                as u32,
            sbp,
            &raw mut gap_align,
        ) as i32;
        if status_code != 0 {
            return status_code as i16;
        }

        redone_matches = calloc(num_queries as usize, size_of::<BlastCompo_Heap>()).cast();
        if redone_matches.is_null() {
            status_code = -1;
            break 'function_cleanup;
        }
        query_index = 0;
        while query_index < num_queries {
            status_code = blast_compo_heap_initialize(
                redone_matches.offset(query_index as isize),
                (*(*hit_params).options).hitlist_size,
                inclusion_ethresh,
            );
            if status_code != 0 {
                break 'function_cleanup;
            }
            query_index += 1;
        }

        redone_matches_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastCompo_Heap>()).cast();
        alignments_tld =
            calloc(actual_num_threads as usize, size_of::<*mut *mut BlastCompo_Alignment>()).cast();
        incoming_align_set_tld =
            calloc(actual_num_threads as usize, size_of::<*mut *mut BlastCompo_Alignment>()).cast();
        saved_params_tld =
            calloc(actual_num_threads as usize, size_of::<*mut BlastKappa_SavedParameters>()).cast();
        sbp_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastScoreBlk>()).cast();
        gapping_params_context_tld =
            calloc(actual_num_threads as usize, size_of::<BlastKappa_GappingParamsContext>()).cast();
        matrix_tld = calloc(actual_num_threads as usize, size_of::<*mut *mut i32>()).cast();

        n_rrecord_tld =
            calloc(actual_num_threads as usize, size_of::<*mut Blast_CompositionWorkspace>()).cast();

        subject_blk_tld = calloc(actual_num_threads as usize, size_of::<*mut BLAST_SequenceBlk>()).cast();
        redo_align_params_tld =
            calloc(actual_num_threads as usize, size_of::<*mut Blast_RedoAlignParams>()).cast();
        status_code_tld = calloc(actual_num_threads as usize, size_of::<i32>()).cast();
        seqsrc_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastSeqSrc>()).cast();
        gap_align_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastGapAlignStruct>()).cast();
        score_params_tld =
            calloc(actual_num_threads as usize, size_of::<*mut BlastScoringParameters>()).cast();
        hit_params_tld =
            calloc(actual_num_threads as usize, size_of::<*mut BlastHitSavingParameters>()).cast();
        results_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastHSPResults>()).cast();
        query_info_tld = calloc(actual_num_threads as usize, size_of::<*mut BlastCompo_QueryInfo>()).cast();
        num_contexts_tld = calloc(actual_num_threads as usize, size_of::<i32>()).cast();
        composition_test_index_tld = calloc(actual_num_threads as usize, size_of::<i32>()).cast();
        num_queries_tld = calloc(actual_num_threads as usize, size_of::<i32>()).cast();
        forbidden_tld = calloc(actual_num_threads as usize, size_of::<*mut Blast_ForbiddenRanges>()).cast();

        i = 0;
        while i < actual_num_threads {
            *query_info_tld.offset(i as isize) = s_get_query_info(
                (*query_blk).sequence,
                query_info,
                (program_number == eBlastTypeBlastx) as Boolean,
            );
            if (*query_info_tld.offset(i as isize)).is_null() {
                status_code = -1;
                break 'function_cleanup;
            }

            *sbp_tld.offset(i as isize) =
                s_blast_score_blk_copy(program_number, sbp, (*sbp).alphabet_code, (*sbp).number_of_contexts);

            if smith_waterman != 0 {
                *forbidden_tld.offset(i as isize) = calloc(1, size_of::<Blast_ForbiddenRanges>()).cast();
                status_code = blast_forbidden_ranges_initialize(
                    *forbidden_tld.offset(i as isize),
                    (*query_info).max_length as i32,
                );
                if status_code != 0 {
                    break 'function_cleanup;
                }
            }

            *num_contexts_tld.offset(i as isize) = num_contexts;
            *num_queries_tld.offset(i as isize) = num_queries;
            *composition_test_index_tld.offset(i as isize) = composition_test_index;
            *seqsrc_tld.offset(i as isize) = blast_seq_src_copy(seq_src);
            *gap_align_tld.offset(i as isize) =
                s_blast_gap_align_struct_copy(gap_align, *sbp_tld.offset(i as isize));
            *score_params_tld.offset(i as isize) = scoring_params;
            *hit_params_tld.offset(i as isize) = hit_params.cast_mut();
            *results_tld.offset(i as isize) = blast_hsp_results_new((*query_info).num_queries);
            *subject_blk_tld.offset(i as isize) = subject_blk;

            *redone_matches_tld.offset(i as isize) =
                calloc(num_queries as usize, size_of::<BlastCompo_Heap>()).cast();
            if (*redone_matches_tld.offset(i as isize)).is_null() {
                status_code = -1;
                break 'function_cleanup;
            }
            query_index = 0;
            while query_index < num_queries {
                status_code = blast_compo_heap_initialize(
                    (*redone_matches_tld.offset(i as isize)).offset(query_index as isize),
                    (*(*hit_params).options).hitlist_size,
                    inclusion_ethresh,
                );
                if status_code != 0 {
                    break 'function_cleanup;
                }
                query_index += 1;
            }

            *alignments_tld.offset(i as isize) =
                calloc(num_contexts as usize, size_of::<*mut BlastCompo_Alignment>()).cast();
            *incoming_align_set_tld.offset(i as isize) =
                calloc(num_frames as usize, size_of::<*mut BlastCompo_Alignment>()).cast();

            *saved_params_tld.offset(i as isize) = s_saved_parameters_new(
                (*query_info).max_length as i32,
                num_contexts,
                compo_adjust_mode,
                position_based,
            );
            if (*saved_params_tld.offset(i as isize)).is_null() {
                status_code = -1;
                break 'function_cleanup;
            }
            status_code = s_record_initial_search(
                *saved_params_tld.offset(i as isize),
                sbp,
                scoring_params,
                (*query_info).max_length as i32,
                compo_adjust_mode,
                position_based,
            );
            if status_code != 0 {
                break 'function_cleanup;
            }

            if compo_adjust_mode as i32 > 1 && position_based == 0 {
                *n_rrecord_tld.offset(i as isize) = blast_composition_workspace_new();
                status_code = blast_composition_workspace_init(
                    *n_rrecord_tld.offset(i as isize),
                    (*(*scoring_params).options).matrix,
                );
                if status_code != 0 {
                    break 'function_cleanup;
                }
            }

            (*gapping_params_context_tld.offset(i as isize)).gap_align = *gap_align_tld.offset(i as isize);
            (*gapping_params_context_tld.offset(i as isize)).scoring_params =
                *score_params_tld.offset(i as isize);
            (*gapping_params_context_tld.offset(i as isize)).sbp = *sbp_tld.offset(i as isize);
            (*gapping_params_context_tld.offset(i as isize)).local_scaling_factor = local_scaling_factor;
            (*gapping_params_context_tld.offset(i as isize)).prog_number = program_number;

            *redo_align_params_tld.offset(i as isize) = s_get_align_params(
                gapping_params_context_tld.offset(i as isize),
                query_blk,
                query_info,
                hit_params,
                extend_params,
            );
            if (*redo_align_params_tld.offset(i as isize)).is_null() {
                status_code = -1;
                break 'function_cleanup;
            }

            if position_based != 0 {
                *matrix_tld.offset(i as isize) = (*(*(**sbp_tld.offset(i as isize)).psi_matrix).pssm).data;
            } else {
                *matrix_tld.offset(i as isize) = (*(**sbp_tld.offset(i as isize)).matrix).data;
            }
            /* Validate parameters *************/
            if (*matrix_tld.offset(i as isize)).is_null() {
                break 'function_cleanup;
            }
            i += 1;
        }

        /*
         * There are two use cases here.
         * (1) hsp_stream == NULL, so single match is passed in thisMatch.
         *     Also, seqSrc == NULL and subjectBlk are != NULL.
         * (2) hsp_stream != NULL, so one or more matches are taken from
         *     hsp_stream, and thisMatch is (probably) NULL.
         *     Also, seqSrc != NULL, subjectBlk and thisMatch are == NULL.
         */

        these_matches = null_mut();
        let mut num_matches: i32 = 0;
        if hsp_stream.is_null() {
            these_matches = calloc(1, size_of::<*mut BlastHSPList>()).cast();
            *these_matches = this_match;
            num_matches = 1;
        } else {
            let mut local_match: *mut BlastHSPList = null_mut();
            let mut head: *mut BlastHSPListLinkedList = null_mut();
            let mut tail: *mut BlastHSPListLinkedList = null_mut();
            /*
             * Collect matches from stream into linked list, counting them
             * along the way.
             */
            while blast_hsp_stream_read(hsp_stream, &raw mut local_match) != kBlastHSPStream_Eof {
                let entry: *mut BlastHSPListLinkedList =
                    calloc(1, size_of::<BlastHSPListLinkedList>()).cast();
                (*entry).match_ = local_match;
                if head.is_null() {
                    head = entry;
                } else {
                    (*tail).next = entry;
                }
                tail = entry;
                num_matches += 1;
            }
            /*
             * Convert linked list of matches into array.
             */
            these_matches = calloc(num_matches as usize, size_of::<*mut BlastHSPList>()).cast();
            let mut i: i32;
            i = 0;
            while i < num_matches {
                *these_matches.offset(i as isize) = (*head).match_;
                let mut here: *mut BlastHSPListLinkedList = head;
                head = (*head).next;
                sfree!(here);
                i += 1;
            }
        }

        let mut interrupt: Boolean = FALSE;
        {
            let mut b: i32;
            b = 0;
            'l6: while b < num_matches {
                if interrupt == 0 {
                    let mut alignments: *mut *mut BlastCompo_Alignment = null_mut();
                    let mut incoming_align_set: *mut *mut BlastCompo_Alignment = null_mut();
                    let mut n_rrecord: *mut Blast_CompositionWorkspace = null_mut();
                    let mut query_info_: *mut BlastCompo_QueryInfo = null_mut();

                    let mut num_aligns: [i32; 6] = [0; 6];
                    let mut kbp: *mut Blast_KarlinBlk = null_mut();
                    let mut matching_seq: BlastCompo_MatchingSequence = core::mem::zeroed();
                    let mut hsp_list: *mut BlastHSPList = null_mut();
                    let mut incoming_aligns: *mut BlastCompo_Alignment = null_mut();
                    let redo_align_params: *mut Blast_RedoAlignParams;
                    let mut best_evalue: f64 = 0.0;
                    let mut best_score: i32 = 0;
                    let query_index: i32;
                    let mut context_index: i32;
                    let mut frame_index: i32;
                    let mut discarded_aligns: *mut c_void = null_mut();
                    let seq_src: *mut BlastSeqSrc;
                    let scoring_params: *mut BlastScoringParameters;
                    let hit_params: *mut BlastHitSavingParameters;
                    let redone_matches: *mut BlastCompo_Heap;
                    let sbp: *mut BlastScoreBlk;
                    let subject_blk: *mut BLAST_SequenceBlk;
                    let num_contexts: i32;
                    let num_queries: i32;
                    let composition_test_index: i32;
                    /* existing alignments for a match */
                    let matrix: *mut *mut i32; /* score matrix */
                    let p_status_code: *mut i32;
                    let mut forbidden: *mut Blast_ForbiddenRanges = null_mut();

                    /* p-value for this match
                    for composition; -1 == no adjustment*/
                    let mut pvalue_for_this_pair: f64 = -1.0;
                    let mut lambda_ratio: f64 = 0.0; /*lambda ratio*/

                    let tid: i32 = 0;
                    let mut local_match: *mut BlastHSPList;
                    'query_loop_cleanup: {
                        seq_src = *seqsrc_tld.offset(tid as isize);
                        scoring_params = *score_params_tld.offset(tid as isize);
                        hit_params = *hit_params_tld.offset(tid as isize);
                        redone_matches = *redone_matches_tld.offset(tid as isize);
                        alignments = *alignments_tld.offset(tid as isize);
                        incoming_align_set = *incoming_align_set_tld.offset(tid as isize);
                        n_rrecord = *n_rrecord_tld.offset(tid as isize);
                        sbp = *sbp_tld.offset(tid as isize);
                        redo_align_params = *redo_align_params_tld.offset(tid as isize);
                        matrix = *matrix_tld.offset(tid as isize);
                        p_status_code = status_code_tld.offset(tid as isize);
                        query_info_ = *query_info_tld.offset(tid as isize);
                        num_contexts = *num_contexts_tld.offset(tid as isize);
                        num_queries = *num_queries_tld.offset(tid as isize);
                        composition_test_index = *composition_test_index_tld.offset(tid as isize);
                        subject_blk = *subject_blk_tld.offset(tid as isize);
                        forbidden = *forbidden_tld.offset(tid as isize);

                        local_match = *these_matches.offset(b as isize);

                        if (*local_match).hsp_array.is_null() {
                            if !seq_src.is_null() {
                                b += 1;
                                continue 'l6;
                            }
                            if actual_num_threads > 1 {
                                interrupt = TRUE;
                                b += 1;
                                continue 'l6;
                            }
                        }

                        if blast_compo_early_termination(
                            (*local_match).best_evalue,
                            redone_matches,
                            num_queries,
                        ) != 0
                        {
                            blast_hsp_list_free(local_match);
                            if !seq_src.is_null() {
                                b += 1;
                                continue 'l6;
                            }
                            if actual_num_threads > 1 {
                                interrupt = TRUE;
                                b += 1;
                                continue 'l6;
                            }
                        }

                        query_index = (*local_match).query_index;
                        context_index = query_index * num_frames;
                        let mut ranges: *mut BlastSeqSrcSetRangesArg = null_mut();
                        /* Get the sequence for this match */
                        if !seq_src.is_null() && blast_seq_src_get_supports_partial_fetching(seq_src) != 0 {
                            ranges = blast_setup_partial_fetching(
                                program_number,
                                seq_src,
                                (&raw mut local_match).cast(),
                                1,
                            );
                        }

                        if !subject_blk.is_null() {
                            matching_seq.length = (*subject_blk).length;
                            matching_seq.index = -1;
                            matching_seq.local_data = subject_blk.cast();
                        } else {
                            *p_status_code = s_matching_sequence_initialize(
                                &raw mut matching_seq,
                                program_number,
                                seq_src,
                                default_db_genetic_code,
                                (*local_match).oid,
                                ranges,
                            );
                            if *p_status_code != 0 {
                                /*
                                 * some sequences may have been excluded by membit filtering
                                 * so this is not really an exception
                                 */
                                *p_status_code = 0;
                                break 'query_loop_cleanup;
                            }
                        }
                        /* o */
                        /* o */
                        /* i */
                        /* i */
                        /* i */
                        /* i */
                        /* i */
                        *p_status_code = s_result_hsp_to_distinct_align(
                            incoming_align_set,
                            num_aligns.as_mut_ptr(),
                            (*local_match).hsp_array,
                            (*local_match).hspcnt,
                            context_index,
                            query_info,
                            local_scaling_factor,
                        );
                        if *p_status_code != 0 {
                            break 'query_loop_cleanup;
                        }

                        hsp_list = blast_hsp_list_new(0);
                        frame_index = 0;
                        while frame_index < num_frames {
                            incoming_aligns = *incoming_align_set.offset(frame_index as isize);
                            if incoming_aligns.is_null() {
                                frame_index += 1;
                                context_index += 1;
                                continue;
                            }
                            /*
                             * All alignments in thisMatch should be to the same query
                             */
                            kbp = *(*sbp).kbp_gap.offset(context_index as isize);
                            if smith_waterman != 0 {
                                *p_status_code = blast_redo_one_match_smith_waterman(
                                    alignments,
                                    redo_align_params,
                                    incoming_aligns,
                                    num_aligns[frame_index as usize],
                                    (*kbp).lambda,
                                    (*kbp).log_k,
                                    &raw mut matching_seq,
                                    query_info_,
                                    num_queries,
                                    matrix,
                                    BLASTAA_SIZE,
                                    n_rrecord,
                                    forbidden,
                                    redone_matches,
                                    &raw mut pvalue_for_this_pair,
                                    composition_test_index,
                                    &raw mut lambda_ratio,
                                );
                            } else {
                                // thread-local
                                // thread-local
                                // thread-local
                                // local
                                // thread-local
                                // thread-local
                                // const
                                // thread-local
                                // thread-local
                                // thread-local
                                // const
                                // thread-local
                                // local
                                // thread-local
                                // local
                                *p_status_code = blast_redo_one_match(
                                    alignments,
                                    redo_align_params,
                                    incoming_aligns,
                                    num_aligns[frame_index as usize],
                                    (*kbp).lambda,
                                    &raw mut matching_seq,
                                    -1,
                                    query_info_,
                                    num_contexts,
                                    matrix,
                                    BLASTAA_SIZE,
                                    n_rrecord,
                                    &raw mut pvalue_for_this_pair,
                                    composition_test_index,
                                    &raw mut lambda_ratio,
                                );
                            }

                            if *p_status_code != 0 {
                                break 'query_loop_cleanup;
                            }

                            if !(*alignments.offset(context_index as isize)).is_null() {
                                let mut qframe: i16 = frame_index as i16;
                                if program_number == eBlastTypeBlastx {
                                    if qframe < 3 {
                                        qframe += 1;
                                    } else {
                                        qframe = (2 - qframe as i32) as i16;
                                    }
                                }
                                *p_status_code = s_hsp_list_from_distinct_alignments(
                                    hsp_list,
                                    alignments.offset(context_index as isize),
                                    matching_seq.index,
                                    query_info,
                                    qframe as i32,
                                );
                                if *p_status_code != 0 {
                                    break 'query_loop_cleanup;
                                }
                            }
                            blast_compo_alignments_free(&raw mut incoming_aligns, None);
                            *incoming_align_set.offset(frame_index as isize) = null_mut();
                            frame_index += 1;
                            context_index += 1;
                        }

                        if (*hsp_list).hspcnt > 1 {
                            s_hitlist_reap_contained((*hsp_list).hsp_array, &raw mut (*hsp_list).hspcnt);
                        }
                        *p_status_code = s_hitlist_evaluate_and_purge(
                            &raw mut best_score,
                            &raw mut best_evalue,
                            hsp_list,
                            seq_src,
                            matching_seq.length,
                            program_number,
                            query_info,
                            context_index,
                            sbp,
                            hit_params,
                            pvalue_for_this_pair,
                            lambda_ratio,
                            matching_seq.index,
                        );
                        if *p_status_code != 0 {
                            break 'query_loop_cleanup;
                        }
                        if best_evalue <= (*(*hit_params).options).expect_value {
                            /* The best alignment is significant */
                            s_hsp_list_normalize_scores(
                                hsp_list,
                                (*kbp).lambda,
                                (*kbp).log_k,
                                local_scaling_factor,
                            );
                            s_compute_num_identities(
                                query_blk,
                                query_info,
                                subject_blk,
                                seq_src,
                                hsp_list,
                                (*scoring_params).options,
                                genetic_code_string,
                                sbp,
                                ranges,
                            );
                            if seq_src.is_null() {
                                break 'query_loop_cleanup;
                            }
                            if blast_compo_heap_would_insert(
                                redone_matches.offset(query_index as isize),
                                best_evalue,
                                best_score,
                                (*local_match).oid,
                            ) != 0
                            {
                                *p_status_code = blast_compo_heap_insert(
                                    redone_matches.offset(query_index as isize),
                                    hsp_list.cast(),
                                    best_evalue,
                                    best_score,
                                    (*local_match).oid,
                                    &raw mut discarded_aligns,
                                );
                                if *p_status_code == 0 {
                                    hsp_list = null_mut();
                                }
                            } else {
                                hsp_list = blast_hsp_list_free(hsp_list);
                            }

                            if *p_status_code != 0 {
                                break 'query_loop_cleanup;
                            }
                            if !discarded_aligns.is_null() {
                                blast_hsp_list_free(discarded_aligns.cast());
                            }
                        }
                    }
                    if !seq_src.is_null() {
                        local_match = blast_hsp_list_free(local_match);
                    } else {
                        blast_hsp_list_swap(local_match, hsp_list);
                        (*local_match).oid = (*hsp_list).oid;
                    }
                    hsp_list = blast_hsp_list_free(hsp_list);

                    if *p_status_code != 0 {
                        context_index = 0;
                        while context_index < num_contexts {
                            blast_compo_alignments_free(
                                alignments.offset(context_index as isize),
                                Some(s_free_edit_script),
                            );
                            context_index += 1;
                        }
                    }
                    s_matching_sequence_release(&raw mut matching_seq);
                    blast_compo_alignments_free(&raw mut incoming_aligns, None);
                    if actual_num_threads > 1 && (*p_status_code != 0 || seq_src.is_null()) {
                        interrupt = TRUE;
                        b += 1;
                        continue;
                    }
                } /* end of if(!interrupt) */
                b += 1;
            }
            /*
             * end of omp parallel section
             */
        }
    }

    i = 0;
    while i < actual_num_threads {
        if *status_code_tld.offset(i as isize) != 0 {
            status_code = *status_code_tld.offset(i as isize);
        }
        i += 1;
    }
    i = 0;
    while i < actual_num_threads {
        if !seq_src.is_null() && status_code == 0 {
            s_fill_results_from_compo_heaps(
                *results_tld.offset(i as isize),
                *redone_matches_tld.offset(i as isize),
                (*(*hit_params).options).hitlist_size,
            );
            if !(*redone_matches_tld.offset(i as isize)).is_null() {
                let mut qi: i32;
                qi = 0;
                while qi < num_queries {
                    sfree!((*(*redone_matches_tld.offset(i as isize)).offset(qi as isize)).array);
                    sfree!((*(*redone_matches_tld.offset(i as isize)).offset(qi as isize)).heap_array);
                    qi += 1;
                }
                s_clear_heap(*redone_matches_tld.offset(i as isize));
            }
        } else {
            if !(*redone_matches_tld.offset(i as isize)).is_null() {
                let mut qi: i32;
                qi = 0;
                while qi < num_queries {
                    /* An error can leave matches here. C frees the arrays under them, and crashes in s_ClearHeap. */
                    if (*(*redone_matches_tld.offset(i as isize)).offset(qi as isize)).n > 0 {
                        s_clear_heap((*redone_matches_tld.offset(i as isize)).offset(qi as isize));
                    }
                    sfree!((*(*redone_matches_tld.offset(i as isize)).offset(qi as isize)).array);
                    sfree!((*(*redone_matches_tld.offset(i as isize)).offset(qi as isize)).heap_array);
                    qi += 1;
                }
                s_clear_heap(*redone_matches_tld.offset(i as isize));
            }
        }
        sfree!(*redone_matches_tld.offset(i as isize));
        i += 1;
    }
    if !redone_matches.is_null() {
        let mut qi: i32;
        qi = 0;
        while qi < num_queries {
            sfree!((*redone_matches.offset(qi as isize)).array);
            sfree!((*redone_matches.offset(qi as isize)).heap_array);
            qi += 1;
        }
        s_clear_heap(redone_matches);
    }

    if !hsp_stream.is_null() {
        /* Reduce results from all threads and continue with business as usual */
        let mut thread_data: *mut SThreadLocalDataArray =
            s_thread_local_data_array_new(actual_num_threads as u32);
        let mut i: i32;
        i = 0;
        while i < actual_num_threads {
            let tdi: *mut SThreadLocalData = *(*thread_data).tld.offset(i as isize);
            let rdi: *mut BlastHSPResults = *results_tld.offset(i as isize);
            (*tdi).hit_params = *hit_params_tld.offset(i as isize);
            *hit_params_tld.offset(i as isize) = null_mut();
            (*tdi).results = calloc(1, size_of::<BlastHSPResults>()).cast();
            (*(*tdi).results).num_queries = (*rdi).num_queries;
            (*(*tdi).results).hitlist_array =
                calloc((*(*tdi).results).num_queries as usize, size_of::<*mut BlastHitList>()).cast();
            let mut j: i32;
            j = 0;
            while j < (*(*tdi).results).num_queries {
                *(*(*tdi).results).hitlist_array.offset(j as isize) =
                    *(*rdi).hitlist_array.offset(j as isize);
                *(*rdi).hitlist_array.offset(j as isize) = null_mut();
                j += 1;
            }
            i += 1;
        }
        local_results = s_thread_local_data_array_consolidate_results(thread_data);
        debug_assert!(!local_results.is_null());

        /* post-traceback pipes */
        blast_hsp_stream_t_back_close(hsp_stream, local_results);

        i = 0;
        while i < (*local_results).num_queries {
            *(*results).hitlist_array.offset(i as isize) = *(*local_results).hitlist_array.offset(i as isize);
            *(*local_results).hitlist_array.offset(i as isize) = null_mut();
            i += 1;
        }
        i = 0;
        while i < actual_num_threads {
            (**(*thread_data).tld.offset(i as isize)).hit_params = null_mut();
            let mut j: i32;
            j = 0;
            while j < (*local_results).num_queries {
                *(*(**(*thread_data).tld.offset(i as isize)).results).hitlist_array.offset(j as isize) =
                    blast_hit_list_free(
                        *(*(**(*thread_data).tld.offset(i as isize)).results)
                            .hitlist_array
                            .offset(j as isize),
                    );
                j += 1;
            }
            sfree!((*(**(*thread_data).tld.offset(i as isize)).results).hitlist_array);
            sfree!((**(*thread_data).tld.offset(i as isize)).results);
            *(*thread_data).tld.offset(i as isize) =
                s_thread_local_data_free(*(*thread_data).tld.offset(i as isize));
            i += 1;
        }
        sfree!((*thread_data).tld);
        sfree!(thread_data);
        blast_hsp_results_free(local_results);
    }

    if !redone_matches.is_null() {
        query_index = 0;
        while query_index < num_queries {
            blast_compo_heap_release(redone_matches.offset(query_index as isize));
            query_index += 1;
        }
        sfree!(redone_matches);
        redone_matches = null_mut();
    }
    if !gap_align.is_null() {
        gap_align = blast_gap_align_struct_free(gap_align);
    }
    s_restore_search(
        sbp,
        scoring_params,
        saved_params,
        (*query_blk).length,
        position_based,
        compo_adjust_mode,
    );
    s_saved_parameters_free(&raw mut saved_params);

    i = 0;
    while i < actual_num_threads {
        s_blast_score_blk_free(sbp_tld.offset(i as isize));
        (**gap_align_tld.offset(i as isize)).sbp = null_mut();
        s_blast_gap_align_struct_free(*gap_align_tld.offset(i as isize));
        blast_redo_align_params_free(redo_align_params_tld.offset(i as isize));
        sfree!(*alignments_tld.offset(i as isize));
        sfree!(*incoming_align_set_tld.offset(i as isize));
        blast_composition_workspace_free(n_rrecord_tld.offset(i as isize));
        s_saved_parameters_free(saved_params_tld.offset(i as isize));
        blast_seq_src_free(*seqsrc_tld.offset(i as isize));
        *results_tld.offset(i as isize) = blast_hsp_results_free(*results_tld.offset(i as isize));
        s_free_blast_compo_query_info_array(query_info_tld.offset(i as isize), num_contexts);
        if smith_waterman != 0 {
            blast_forbidden_ranges_release(*forbidden_tld.offset(i as isize));
        }
        i += 1;
    }
    sfree!(alignments_tld);
    sfree!(composition_test_index_tld);
    sfree!(gap_align_tld);
    sfree!(gapping_params_context_tld);
    sfree!(hit_params_tld);
    sfree!(incoming_align_set_tld);
    sfree!(matrix_tld);
    sfree!(n_rrecord_tld);
    sfree!(num_contexts_tld);
    sfree!(num_queries_tld);
    sfree!(query_info_tld);
    sfree!(redo_align_params_tld);
    sfree!(redone_matches_tld);
    sfree!(results_tld);
    sfree!(saved_params_tld);
    sfree!(sbp_tld);
    sfree!(score_params_tld);
    sfree!(seqsrc_tld);
    sfree!(status_code_tld);
    sfree!(subject_blk_tld);
    sfree!(forbidden_tld);
    sfree!(these_matches);

    status_code as i16
}
