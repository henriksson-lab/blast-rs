//! Port of `include/algo/blast/core/blast_traceback.h` and `src/algo/blast/core/blast_traceback.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use core::ptr::{null, null_mut};
use libc::{calloc, getenv, malloc, memset};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, CODON_LENGTH, NUM_FRAMES, SBlastProgress, SBlastTargetTranslation, SPHIQueryInfo, TInterruptFnPtr, eTracebackSearch, sfree};
use crate::algo::blast::core::blast_encoding::{BLASTAA_SIZE, EBlastEncoding, eBlastEncodingNcbi4na, eBlastEncodingNucleotide, eBlastEncodingProtein};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, adjust_subject_range, blast_gapped_alignment_with_traceback, blast_get_offsets_for_gapped_alignment, blast_get_start_for_gapped_alignment_nucl, blast_greedy_gapped_alignment};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, BlastHitList, BlastSeg, blast_hit_list_purge_null_hsp_lists, blast_hsp_adjust_subject_offset, blast_hsp_free, blast_hsp_get_num_identities_and_positives, blast_hsp_get_target_translation, blast_hsp_list_dup, blast_hsp_list_free, blast_hsp_list_get_bit_scores, blast_hsp_list_get_evalues, blast_hsp_list_is_sorted_by_score, blast_hsp_list_phi_get_bit_scores, blast_hsp_list_phi_get_evalues, blast_hsp_list_purge_hs_ps_with_common_endpoints, blast_hsp_list_purge_null_hs_ps, blast_hsp_list_reap_by_evalue, blast_hsp_list_reap_by_query_coverage, blast_hsp_list_sort_by_score, blast_hsp_list_subject_best_hit, blast_hsp_list_swap, blast_hsp_new, blast_hsp_reevaluate_with_ambiguities_gapped, blast_hsp_results_apply_masklevel, blast_hsp_results_free, blast_hsp_results_insert_hsp_list, blast_hsp_results_new, blast_hsp_results_sort_by_evalue, blast_hsp_test, blast_hsp_test_identity_and_length, blast_trim_hsp_list_by_max_hsps};
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, BlastHSPStreamResultBatch, blast_hsp_stream_close, blast_hsp_stream_read, blast_hsp_stream_result_batch_reset, blast_hsp_stream_t_back_close, blast_hspcbs_stream_close, kBlastHSPStream_Eof};
use crate::algo::blast::core::blast_hspstream_mt_utils::{BlastHSPStreamResultsBatchArray, blast_hsp_stream_results_batch_array_free, blast_hsp_stream_to_hsp_stream_results_batch};
use crate::algo::blast::core::blast_itree::{BlastIntervalTree, blast_interval_tree_add_hsp, blast_interval_tree_contains_hsp, blast_interval_tree_free, blast_interval_tree_init, blast_interval_tree_reset, eQueryAndSubject};
use crate::algo::blast::core::blast_kappa::{blast_redo_alignment_core, blast_redo_alignment_core_mt};
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_INTERRUPTED, BLASTERR_MEMORY};
use crate::algo::blast::core::blast_options::{BlastDatabaseOptions, BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastScoringOptions, PSIBlastOptions, eGreedyTbck, eSmithWatermanTbck, eSmithWatermanTbckFull};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_subject_is_protein, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypeRpsBlast, eBlastTypeRpsTblastn};
use crate::algo::blast::core::blast_psi_priv::{_psi_allocate_matrix, _psi_deallocate_matrix};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_get_one_query_structs, blast_query_info_free, blast_query_info_new, context_offsets_to_offset_array, offset_array_to_context_offsets};
use crate::algo::blast::core::blast_rps::{BlastRPSFreqRatiosHeader, BlastRPSInfo, BlastRPSProfileHeader, FREQ_RATIO_SCALE, RPS_MAGIC_NUM};
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, BlastSeqSrcGetSeqArg, BlastSeqSrcSetRangesArg, blast_seq_src_get_seq_len, blast_seq_src_get_sequence, blast_seq_src_get_supports_partial_fetching, blast_seq_src_get_tot_len, blast_seq_src_release_sequence, blast_seq_src_set_ranges_arg_add_range, blast_seq_src_set_ranges_arg_build, blast_seq_src_set_ranges_arg_free, blast_seq_src_set_ranges_arg_new};
use crate::algo::blast::core::blast_setup::blast_one_subject_update_parameters;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, SBlastScoreMatrix, SPsiBlastScoreMatrix, blast_karlin_blk_copy, blast_karlin_blk_new, rps_rescale_pssm};
use crate::algo::blast::core::blast_sw::smith_waterman_score_with_traceback;
use crate::algo::blast::core::blast_traceback_mt_priv::{SThreadLocalDataArray, s_thread_local_data_array_consolidate_results, s_thread_local_data_array_free, s_thread_local_data_array_new, s_thread_local_data_array_setup, s_thread_local_data_array_trim};
use crate::algo::blast::core::blast_util::{blast_frame_to_context, blast_sequence_blk_free, blast_target_translation_free, blast_target_translation_new};
use crate::algo::blast::core::gapinfo::{GapEditScript, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_edit_script_delete};
use crate::algo::blast::core::gencode_singleton::gen_code_singleton_find;
use crate::algo::blast::core::link_hsps::blast_link_hsps;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MIN, MAX, MIN, TRUE, blast_mem_dup};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use crate::algo::blast::core::phi_gapalign::phi_gapped_alignment_with_traceback;
use ncbi_toolkit::c_compat::log;

// ===== src/algo/blast/core/blast_traceback.c =====

/// Window size used to scan HSP for highest score region, where gapped
/// extension starts.
pub const HSP_MAX_WINDOW: i32 = 11;

/// Modifies the HSP data after the final gapped alignment.
/// Input includes only data that likely needs modification. This function
/// could be static in blast_traceback.c, but for a unit test which checks its
/// functionality.
/// @param gap_align Structure containing gapped alignment information [in]
/// @param hsp Original HSP from the preliminary stage [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_update_with_traceback(
    gap_align: *mut BlastGapAlignStruct,
    hsp: *mut BlastHSP,
) -> i16 {
    if hsp.is_null() || gap_align.is_null() {
        return -1;
    }

    (*hsp).score = (*gap_align).score;
    (*hsp).query.offset = (*gap_align).query_start;
    (*hsp).subject.offset = (*gap_align).subject_start;
    (*hsp).query.end = (*gap_align).query_stop;
    (*hsp).subject.end = (*gap_align).subject_stop;
    /* If editing block is non-NULL, transfer ownership to the HSP structure.
    Then fill the missing infomation in the editing block. */
    if !(*gap_align).edit_script.is_null() {
        (*hsp).gap_info = (*gap_align).edit_script;
        (*gap_align).edit_script = null_mut();
    }

    0
}

/// Remove scaling from scores previously calculated on the hsp_list.
/// @param hsp_list list of HPSs with the score field calculated [in|out]
/// @param scale_factor factor by which scores are scaled, for everything other
/// than RPS-BLAST this should be 1 [in]
/// @todo rename to something which is more intention revealing, merge with
/// function of the same name in blast_kappa.c
pub unsafe extern "C-unwind" fn s_hsp_list_rescale_scores(hsp_list: *mut BlastHSPList, scale_factor: f64) {
    let mut index: i32;

    index = 0;
    while index < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(index as isize);

        /* Remove any scaling of the calculated score */
        (*hsp).score = (((*hsp).score as f64 + 0.5 * scale_factor) / scale_factor) as i32;
        index += 1;
    }

    /* Sort HSPs by score again because after the loop above scores that
     * were previously different can become equal, and then the order of HSPs
     * should be determined by the tie-breaking criteria
     * (e.g.: subject offsets, ...) */
    blast_hsp_list_sort_by_score(hsp_list);
}

/// Swaps insertions and deletions in an edit script for RPS BLAST search.
/// This is necessary because query and subject are switched during the
/// traceback alignment, and must be switched back.
/// @param hsp HSP structure to fix. [in] [out]
pub unsafe extern "C-unwind" fn s_blast_hsprps_update(hsp: *mut BlastHSP) {
    let esp: *mut GapEditScript = (*hsp).gap_info;
    let mut index: i32;

    if (*hsp).gap_info.is_null() {
        return;
    }

    index = 0;
    while index < (*esp).size {
        if *(*esp).op_type.offset(index as isize) == eGapAlignIns {
            *(*esp).op_type.offset(index as isize) = eGapAlignDel;
        } else if *(*esp).op_type.offset(index as isize) == eGapAlignDel {
            *(*esp).op_type.offset(index as isize) = eGapAlignIns;
        }
        index += 1;
    }
}

/// Switches back the query and subject in all HSPs in an HSP list; also
/// reassigns contexts to indicate query context, needed to pick correct
/// Karlin block later in the code.
/// @param program Program type: RPS or RPS tblastn [in]
/// @param hsplist List of HSPs [in] [out]
pub unsafe extern "C-unwind" fn s_blast_hsp_list_rps_update(program: EBlastProgramType, hsplist: *mut BlastHSPList) {
    let mut i: i32;
    let hsp: *mut *mut BlastHSP;
    let mut tmp: BlastSeg = core::mem::zeroed();

    /* If this is not an RPS BLAST search, do not do anything. */
    if blast_program_is_rps_blast(program) == 0 {
        return;
    }

    hsp = (*hsplist).hsp_array;
    i = 0;
    while i < (*hsplist).hspcnt {
        /* switch query and subject (which are already in local coordinates) */
        tmp = (**hsp.offset(i as isize)).query;
        (**hsp.offset(i as isize)).query = (**hsp.offset(i as isize)).subject;
        (**hsp.offset(i as isize)).subject = tmp;

        /* Change the traceback information to reflect the query and subject
        sequences getting switched */
        s_blast_hsprps_update(*hsp.offset(i as isize));

        /* If query was nucleotide, set context, because it is needed in order
        to pick correct Karlin block for calculating bit scores. There are
        6 contexts corresponding to each nucleotide query sequence. */
        if program == eBlastTypeRpsTblastn {
            (**hsp.offset(i as isize)).context =
                blast_frame_to_context((**hsp.offset(i as isize)).query.frame, program);
        }
        i += 1;
    }
    blast_hsp_list_sort_by_score(hsplist);
}

/// Updates the e-values after the traceback alignment. Also includes relinking
/// of HSPs in case of sum statistics and calculation of bit scores.
/// @param program_number Type of BLAST program [in]
/// @param hsp_list HSPList obtained after a traceback alignment [in] [out]
/// @param query_info Query information structure [in]
/// @param score_params Scoring parameters [in]
/// @param hit_params Hit saving parameters [in]
/// @param sbp Scoring block [in]
/// @param subject_length Length of the subject sequence - needed for linking
///                       HSPs [in]
pub unsafe extern "C-unwind" fn s_hsp_list_post_traceback_update(
    program_number: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_info: *const BlastQueryInfo,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    sbp: *const BlastScoreBlk,
    subject_length: i32,
) -> i16 {
    let score_options: *mut BlastScoringOptions = (*score_params).options;
    let k_gapped: Boolean = (*score_options).gapped_calculation;

    /* Revert query and subject to their traditional meanings.
    This involves switching the offsets around and reversing
    any traceback information */
    s_blast_hsp_list_rps_update(program_number, hsp_list);

    /* Relink and rereap the HSP list, if needed. */
    if !(*hit_params).link_hsp_params.is_null() {
        blast_link_hsps(
            program_number,
            hsp_list,
            query_info,
            subject_length,
            sbp,
            (*hit_params).link_hsp_params,
            k_gapped,
        );
    } else {
        /* Only use the scaling factor from parameters structure for RPS BLAST,
         * because for other programs either there is no scaling at all, or, in
         * case of composition based statistics, Lambda is scaled as well as
         * scores, and hence scaling factor should not be used for e-value
         * computations.
         */
        let scale_factor: f64 =
            if blast_program_is_rps_blast(program_number) != 0 { (*score_params).scale_factor } else { 1.0 };

        /* For nucleotide search, if match score is = 2, the odd scores
        are rounded down to the nearest even number. */
        blast_hsp_list_get_evalues(
            program_number,
            query_info,
            subject_length,
            hsp_list,
            k_gapped,
            FALSE,
            sbp,
            0.0,
            scale_factor,
        );
    }

    blast_hsp_list_reap_by_evalue(hsp_list, (*hit_params).options);

    /* Rescale the scores by scaling factor, if necessary. This rescaling
     * should be done for all programs where scaling factor is not 1.
     */
    s_hsp_list_rescale_scores(hsp_list, (*score_params).scale_factor);

    /* Calculate and fill the bit scores. @todo: This is not the only time
     * when they are calculated, s_HSPListRescaleScores also does this in
     * blast_kappa.c.
     */
    blast_hsp_list_get_bit_scores(hsp_list, k_gapped, sbp);

    0
}

/// Comments in blast_traceback.h
pub unsafe extern "C-unwind" fn blast_traceback_from_hsp_list(
    program_number: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_blk: *const BLAST_SequenceBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    query_info_in: *const BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    sbp: *const BlastScoreBlk,
    score_params: *const BlastScoringParameters,
    ext_options: *const BlastExtensionOptions,
    hit_params: *const BlastHitSavingParameters,
    gen_code_string: *const u8,
    fence_hit: *mut Boolean,
) -> i16 {
    let mut index: i32;
    let mut hsp: *mut BlastHSP;
    let mut query: *mut u8;
    let mut query_nomask: *mut u8 = null_mut();
    let mut subject: *const u8 = null();
    let mut query_length: i32;
    let mut hsp_array: *mut *mut BlastHSP;
    let mut subject_length: i32 = 0;
    let mut q_start: i32 = 0;
    let mut s_start: i32 = 0;
    let hit_options: *mut BlastHitSavingOptions = (*hit_params).options;
    let score_options: *mut BlastScoringOptions = (*score_params).options;
    let mut translation_buffer: *mut u8 = null_mut();
    let mut frame_offsets: *mut i32 = null_mut();
    let mut frame_offsets_a: *mut i32 = null_mut();
    let mut matcounts: [i32; 32] = [0; 32]; // -RMH-
    let mut ridx: i32;
    let mut bidx: i32;
    let mut query_idx: i32;
    let mut count: i32;
    let mut t_counts: i32; // -RMH-
    let mut t_factor: f64;
    let mut t_sum: f64;
    let mut adj_score: f64; // -RMH-
    let is_rpsblast: Boolean = blast_program_is_rps_blast(program_number);
    let k_is_out_of_frame: Boolean = (*score_options).is_ooframe;
    let k_greedy_traceback: Boolean = ((*ext_options).e_tback_ext == eGreedyTbck) as Boolean;
    let k_translate_subject: Boolean = (blast_subject_is_translated(program_number) != 0
        || program_number == eBlastTypeRpsTblastn) as Boolean;
    let k_full_translation: Boolean = (!fence_hit.is_null() && *fence_hit != 0) as Boolean;
    let k_smith_waterman: Boolean = ((*ext_options).e_tback_ext == eSmithWatermanTbckFull) as Boolean;
    let mut query_info: *const BlastQueryInfo = query_info_in;
    let mut stat_length: i32 = (*subject_blk).length;
    let mut offsets: [i32; 2] = [0; 2];
    let num_initial_hsps: i32 = (*hsp_list).hspcnt;
    let mut tree: *mut BlastIntervalTree = null_mut();
    let mut orig_hsplist: *mut BlastHSPList = null_mut();
    let mut fence_error: Boolean = FALSE;
    let mut target_t: *mut SBlastTargetTranslation = null_mut();
    let mut status: i16 = 0;

    if num_initial_hsps == 0 {
        return 0;
    }

    if !fence_hit.is_null() {
        orig_hsplist = blast_hsp_list_dup(hsp_list);
        *fence_hit = FALSE; /* reset fence_hit */
    }

    hsp_array = (*hsp_list).hsp_array;

    /* for Smith-Waterman, the results do not overwrite
    the input list of HSPs one by one; instead, hsp_list
    is rebuilt from scratch */
    if k_smith_waterman != 0 {
        (*hsp_list).hspcnt = 0;
        (*hsp_list).hsp_array = malloc((*hsp_list).allocated as usize * size_of::<*mut BlastHSP>()).cast();
    }

    if k_translate_subject != 0 {
        if gen_code_string.is_null() && program_number != eBlastTypeRpsTblastn {
            if !orig_hsplist.is_null() {
                blast_hsp_list_free(orig_hsplist);
            }
            return -1;
        }

        if program_number == eBlastTypeRpsTblastn {
            translation_buffer = (*subject_blk).sequence.sub(1);
            frame_offsets = context_offsets_to_offset_array(query_info_in);
            frame_offsets_a = frame_offsets;
        } else {
            blast_target_translation_new(
                subject_blk,
                gen_code_string,
                program_number,
                k_is_out_of_frame,
                &raw mut target_t,
            );
        }
        if k_is_out_of_frame != 0 {
            subject_length = (*subject_blk).length;
        }
    } else {
        /* Subject is not translated */
        subject = (*subject_blk).sequence;
        subject_length = (*subject_blk).length;
    }

    if blast_program_is_rps_blast(program_number) != 0 {
        /* Create a local BlastQueryInfo structure for this subject sequence
        that has been switched with the query. */
        let qi: *mut BlastQueryInfo = blast_mem_dup(query_info_in.cast(), size_of::<BlastQueryInfo>()).cast();
        (*qi).last_context = 0;
        (*qi).first_context = (*qi).last_context;
        (*qi).num_queries = 1;
        offsets[0] = 0;
        offsets[1] = (*query_blk).length + 1;
        offset_array_to_context_offsets(qi, offsets.as_mut_ptr(), program_number);
        query_info = qi;
    }

    /* Make sure the HSPs in the HSP list are sorted by score, as they should
    be. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(hsp_list) != 0);

    /* set up the tree for HSP containment tests. subject_length
    is zero only for translated subject sequences, whose maximum
    length is bounded by the length of the first frame */
    tree = blast_interval_tree_init(
        0,
        (*query_blk).length + 1,
        0,
        (if subject_length > 0 { subject_length } else { (*subject_blk).length / CODON_LENGTH }) + 1,
    );

    index = 0;
    while index < num_initial_hsps {
        hsp = *hsp_array.offset(index as isize);
        if program_number == eBlastTypeBlastx && k_is_out_of_frame != 0 {
            let context: i32 = (*hsp).context - (*hsp).context % CODON_LENGTH;
            let context_offset: i32 = (*(*query_info).contexts.offset(context as isize)).query_offset;

            query = (*query_blk).oof_sequence.offset(CODON_LENGTH as isize).offset(context_offset as isize);
            query_nomask = query;
            query_length = (*(*query_info).contexts.offset((context + 2) as isize)).query_offset
                + (*(*query_info).contexts.offset((context + 2) as isize)).query_length
                - context_offset;
        } else {
            query = (*query_blk)
                .sequence
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
            query_nomask = (*query_blk)
                .sequence_nomask
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
            query_length = (*(*query_info).contexts.offset((*hsp).context as isize)).query_length;
        }

        /* preliminary RPS blast alignments have not had
        the composition-based correction applied yet, so
        we cannot reliably check whether an HSP is contained
        within another */
        /* @todo FIXME Traceback is always performed for rpsblast
         * because the composition-based correction can change an
         * HSP. It is optional for RPStblastn since no corrections
         * are applied there. Such corrections should be added.
         */
        if program_number == eBlastTypeRpsBlast
            || blast_interval_tree_contains_hsp(tree, hsp, query_info, (*hit_options).min_diag_separation)
                == 0
        {
            let mut start_shift: i32 = 0;
            let mut adjusted_s_length: i32;
            let mut adjusted_subject: *const u8;
            let cutoff: i32;
            let mut delete_hsp: Boolean = FALSE;

            if k_translate_subject != 0 {
                if program_number == eBlastTypeRpsTblastn {
                    let context: i32 = blast_frame_to_context((*hsp).subject.frame, program_number);
                    subject =
                        translation_buffer.offset(*frame_offsets.offset(context as isize) as isize).add(1);
                    subject_length = *frame_offsets.offset((context + 1) as isize)
                        - *frame_offsets.offset(context as isize)
                        - 1;
                } else if k_is_out_of_frame != 0 {
                    /* Out-of-frame with full translation; point subject to the
                    start of the right strand in the mixed-frame sequence. */
                    subject = (*subject_blk).oof_sequence.offset(CODON_LENGTH as isize);
                    if (*hsp).subject.frame < 0 {
                        subject = subject.offset((subject_length + 1) as isize);
                    }
                } else if k_full_translation != 0 {
                    /* previous traceback has hit the fence, will do full translation */
                    let mut hsp_new: *mut BlastHSP = blast_hsp_new();
                    (*hsp_new).subject.frame = (*hsp).subject.frame;
                    (*hsp_new).subject.offset = -1;
                    subject = blast_hsp_get_target_translation(target_t, hsp_new, &raw mut subject_length);
                    hsp_new = blast_hsp_free(hsp_new);
                } else {
                    subject = blast_hsp_get_target_translation(target_t, hsp, &raw mut subject_length);
                }
                if subject_length > 0 {
                    stat_length = subject_length;
                }
            }

            if k_is_out_of_frame == 0 && (*hsp).query.gapped_start == 0 && (*hsp).subject.gapped_start == 0 {
                let retval: Boolean = blast_get_offsets_for_gapped_alignment(
                    query,
                    subject,
                    sbp,
                    hsp,
                    &raw mut q_start,
                    &raw mut s_start,
                );
                if retval == 0 {
                    /* Unable to find start for this HSP */
                    *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
                    index += 1;
                    continue;
                }
                (*hsp).query.gapped_start = q_start;
                (*hsp).subject.gapped_start = s_start;
            } else {
                if k_is_out_of_frame != 0 {
                    /* Code below should be investigated for possible
                    optimization for OOF */
                    (*gap_align).subject_start = 0;
                    (*gap_align).query_start = 0;
                } else if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
                    /* Find the optimal starting offset */
                    blast_get_start_for_gapped_alignment_nucl(query, subject, hsp);
                }
                q_start = (*hsp).query.gapped_start;
                s_start = (*hsp).subject.gapped_start;
            }

            adjusted_s_length = subject_length;
            adjusted_subject = subject;

            if k_translate_subject == 0 && k_smith_waterman == 0 {
                adjust_subject_range(
                    &raw mut s_start,
                    &raw mut adjusted_s_length,
                    q_start,
                    query_length,
                    &raw mut start_shift,
                );
                adjusted_subject = subject.offset(start_shift as isize);
                /* Shift the gapped start in HSP structure, to compensate for
                a shift in the other direction later. */
                (*hsp).subject.gapped_start = s_start;
            }

            /* compute the cutoff score to use */
            if is_rpsblast != 0 {
                let mut rps_context: i32 = (*hsp_list).query_index;
                if program_number == eBlastTypeRpsTblastn {
                    rps_context = (*hsp_list).query_index * NUM_FRAMES
                        + blast_frame_to_context((*hsp).subject.frame, program_number);
                }
                cutoff = (*(*hit_params).cutoffs.offset(rps_context as isize)).cutoff_score;
            } else {
                cutoff = (*(*hit_params).cutoffs.offset((*hsp).context as isize)).cutoff_score;
            }

            /* Perform the gapped extension with traceback */
            if k_smith_waterman != 0 {
                /* with Smith-Waterman, 'hsp' is a placeholder that gives
                the context and frames of local alignments. The following
                will compute all of the HSPs that really belong to this
                query-subject pair, then append them to hsp_list. */
                smith_waterman_score_with_traceback(
                    program_number,
                    query,
                    query_length,
                    adjusted_subject,
                    adjusted_s_length,
                    hsp,
                    hsp_list,
                    score_params,
                    hit_params,
                    gap_align,
                    start_shift,
                    cutoff,
                );
                /* remove the original HSP unconditionally */
                (*gap_align).score = INT4_MIN;
            } else if k_greedy_traceback != 0 {
                blast_greedy_gapped_alignment(
                    query,
                    adjusted_subject,
                    query_length,
                    adjusted_s_length,
                    gap_align,
                    score_params,
                    q_start,
                    s_start,
                    FALSE,
                    TRUE,
                    fence_hit,
                );
            } else {
                blast_gapped_alignment_with_traceback(
                    program_number,
                    query,
                    adjusted_subject,
                    gap_align,
                    score_params,
                    q_start,
                    s_start,
                    query_length,
                    adjusted_s_length,
                    fence_hit,
                );
                debug_assert!(!(k_full_translation != 0 && *fence_hit != 0));
            }

            fence_error = (!fence_hit.is_null() && *fence_hit != 0) as Boolean;

            if fence_error != 0 {
                break;
            }

            // -RMH- Complexity adjusted scoring
            if (*sbp).complexity_adjusted_scoring != 0
                && !(*(*sbp).matrix).freqs.is_null()
                && !(*gap_align).edit_script.is_null()
            {
                query_idx = 0;
                t_factor = 0.0;
                t_sum = 0.0;
                t_counts = 0;

                /* support both protein/dna */
                ridx = 0;
                while ridx < 32 {
                    matcounts[ridx as usize] = 0;
                    ridx += 1;
                }

                // Calculate aligned query composition
                ridx = 0;
                while ridx < (*(*gap_align).edit_script).size {
                    if *(*(*gap_align).edit_script).op_type.offset(ridx as isize) == eGapAlignSub {
                        bidx = 0;
                        while bidx < *(*(*gap_align).edit_script).num.offset(ridx as isize) {
                            matcounts[*query
                                .offset((*gap_align).query_start as isize)
                                .offset(query_idx as isize)
                                as usize] += 1;
                            query_idx += 1;
                            bidx += 1;
                        }
                    } else if *(*(*gap_align).edit_script).op_type.offset(ridx as isize) == eGapAlignIns {
                        query_idx += *(*(*gap_align).edit_script).num.offset(ridx as isize);
                    }
                    ridx += 1;
                }

                ridx = 0;
                while ridx < (*sbp).alphabet_size as i32 {
                    if matcounts[ridx as usize] != 0
                        && *(*(*sbp).matrix).freqs.offset(ridx as isize) > 0.0
                        && log(*(*(*sbp).matrix).freqs.offset(ridx as isize)) != 0.0
                    {
                        count = matcounts[ridx as usize];
                        t_factor += count as f64 * log(count as f64);
                        t_sum += count as f64 * log(*(*(*sbp).matrix).freqs.offset(ridx as isize));
                        t_counts += count;
                    }
                    ridx += 1;
                }
                t_factor -= t_counts as f64 * log(t_counts as f64);
                t_sum -= t_factor;
                adj_score = (*gap_align).score as f64 + t_sum / (*(*sbp).matrix).lambda + 0.999;

                if adj_score < 0.0 {
                    adj_score = 0.0;
                }
                (*gap_align).score = adj_score as i32;

                // Due to a recent change in blast/core we need to free up
                // the hit here now.
                if (*gap_align).score < cutoff {
                    /* Score is below threshold */
                    (*gap_align).edit_script = gap_edit_script_delete((*gap_align).edit_script);
                    *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
                }
            }

            // RMH: The complexity adjustment/thresholding code in the
            //      above block may now remove the current hit.  Only
            //      consider the following if we haven't freed the
            //      hit
            if !(*hsp_array.offset(index as isize)).is_null() {
                blast_hsp_update_with_traceback(gap_align, hsp);

                if delete_hsp == 0 && k_greedy_traceback == 0 {
                    /* Calculate number of identities and check if this HSP meets the
                    percent identity and length criteria. */
                    let mut align_length: i32 = 0;
                    blast_hsp_get_num_identities_and_positives(
                        query_nomask,
                        adjusted_subject,
                        hsp,
                        score_options,
                        &raw mut align_length,
                        sbp,
                    );

                    delete_hsp = blast_hsp_test(hsp, hit_options, align_length);
                }
                if delete_hsp == 0 {
                    blast_hsp_adjust_subject_offset(hsp, start_shift);
                    status = blast_interval_tree_add_hsp(hsp, tree, query_info, eQueryAndSubject);
                    if status != 0 {
                        return status;
                    }
                } else {
                    *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
                }
            }
        } else {
            /* Contained within another HSP, delete. */
            *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
        }
        index += 1;
    } /* End loop on HSPs */

    blast_hsp_list_purge_null_hs_ps(hsp_list);

    if program_number != eBlastTypeRpsTblastn {
        if !translation_buffer.is_null() {
            sfree!(translation_buffer);
        }
    }

    target_t = blast_target_translation_free(target_t);

    if k_smith_waterman != 0 {
        /* switch over to the result of the traceback */
        sfree!(hsp_array);
        hsp_array = (*hsp_list).hsp_array;
    }

    if !frame_offsets_a.is_null() {
        sfree!(frame_offsets_a);
    }

    if fence_error == 0 {
        /* Remove any HSPs that share a starting or ending diagonal
        with a higher-scoring HSP. */
        let mut extra_start: i32 =
            blast_hsp_list_purge_hs_ps_with_common_endpoints(program_number, hsp_list, FALSE);

        /* Low level greedy algorithm ignores ambiguities, so the score
         * needs to be reevaluated. */
        if k_greedy_traceback != 0 {
            extra_start = 0;
        }
        /* Try to make use of the remaining part of the longer hsps that
        get purged otherwise */
        index = extra_start;
        while index < (*hsp_list).hspcnt {
            let mut delete_hsp: Boolean = FALSE;
            hsp = *hsp_array.offset(index as isize);
            if hsp.is_null() {
                index += 1;
                continue;
            }
            query = (*query_blk)
                .sequence
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
            query_nomask = (*query_blk)
                .sequence_nomask
                .offset((*(*query_info).contexts.offset((*hsp).context as isize)).query_offset as isize);
            query_length = (*(*query_info).contexts.offset((*hsp).context as isize)).query_length;
            /* the remaining part of the hsp may be extended further */
            delete_hsp = blast_hsp_reevaluate_with_ambiguities_gapped(
                hsp,
                query,
                query_length,
                subject,
                subject_length,
                hit_params,
                score_params,
                sbp,
            );
            if delete_hsp == 0 {
                delete_hsp = blast_hsp_test_identity_and_length(
                    program_number,
                    hsp,
                    query_nomask,
                    subject,
                    score_options,
                    hit_options,
                );
            }
            if delete_hsp != 0 {
                *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
            }
            index += 1;
        }
        blast_hsp_list_purge_null_hs_ps(hsp_list);
        if program_number == eBlastTypeBlastn {
            blast_hsp_list_purge_hs_ps_with_common_endpoints(program_number, hsp_list, TRUE);
        }

        /* Sort HSPs by score again, as the scores might have changed. */
        blast_hsp_list_sort_by_score(hsp_list);

        /* Remove any HSPs that are contained within other HSPs.
        Since the list is sorted by score already, any HSP
        contained by a previous HSP is guaranteed to have a
        lower score, and may be purged. */
        blast_interval_tree_reset(tree);
        index = 0;
        while index < (*hsp_list).hspcnt {
            hsp = *hsp_array.offset(index as isize);

            if blast_interval_tree_contains_hsp(tree, hsp, query_info, (*hit_options).min_diag_separation)
                != 0
            {
                *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
            } else {
                status = blast_interval_tree_add_hsp(hsp, tree, query_info, eQueryAndSubject);
                if status != 0 {
                    return status;
                }
            }
            index += 1;
        }
    }

    tree = blast_interval_tree_free(tree);

    /* Free the local query_info structure, if necessary (RPS tblastn only) */
    if query_info != query_info_in {
        sfree!(query_info);
    }

    if fence_error != 0 {
        /* Roll back this function by restoring the input HSP list. */
        blast_hsp_list_swap(hsp_list, orig_hsplist);
        blast_hsp_list_free(orig_hsplist);

        if !(*gap_align).edit_script.is_null() {
            (*gap_align).edit_script = gap_edit_script_delete((*gap_align).edit_script);
        }
    } else {
        blast_hsp_list_purge_null_hs_ps(hsp_list);

        if !orig_hsplist.is_null() {
            blast_hsp_list_free(orig_hsplist);
        }
        s_hsp_list_post_traceback_update(
            program_number,
            hsp_list,
            query_info_in,
            score_params,
            hit_params,
            sbp,
            stat_length,
        );
    }

    0
}

/// Performs traceback alignment for one HSP list in a PHI BLAST search.
/// @param program_number eBlastTypePhiBlastn or eBlastTypePhiBlastp [in]
/// @param hsp_list HSP list for a single query/subject pair, with preliminary
///                 alignment information [in]
/// @param query_blk Query sequence [in]
/// @param subject_blk Subject sequence [in]
/// @param gap_align Gapped alignment structure [in]
/// @param sbp Scoring block [in]
/// @param score_params Scoring parameters [in]
/// @param hit_params Hit saving parameters [in]
/// @param query_info Query information, including pattern occurrences in
///                   query [in]
/// @param pattern_blk Pattern information and auxiliary structures [in]
pub unsafe extern "C-unwind" fn s_phi_traceback_from_hsp_list(
    program_number: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_blk: *mut BLAST_SequenceBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    gap_align: *mut BlastGapAlignStruct,
    sbp: *mut BlastScoreBlk,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    query_info: *const BlastQueryInfo,
    pattern_blk: *mut SPHIPatternSearchBlk,
) -> i16 {
    let mut index: i32;
    let mut hsp: *mut BlastHSP;
    let query: *mut u8;
    let subject: *mut u8;
    let query_length: i32;
    let mut subject_length: i32 = 0;
    let hsp_array: *mut *mut BlastHSP;
    let mut q_start: i32;
    let mut s_start: i32;
    let mut pattern_info: *mut SPHIQueryInfo = null_mut();

    if blast_program_is_phi_blast(program_number) == 0 {
        return -1;
    }

    debug_assert!(
        !hsp_list.is_null()
            && !query_blk.is_null()
            && !subject_blk.is_null()
            && !gap_align.is_null()
            && !sbp.is_null()
            && !score_params.is_null()
            && !hit_params.is_null()
            && !query_info.is_null()
            && !pattern_blk.is_null()
    );

    if (*hsp_list).hspcnt == 0 {
        return 0;
    }

    hsp_array = (*hsp_list).hsp_array;

    query = (*query_blk).sequence;
    query_length = (*query_blk).length;
    subject = (*subject_blk).sequence;
    subject_length = (*subject_blk).length;
    pattern_info = (*query_info).pattern_info;

    /* Make sure the HSPs in the HSP list are sorted by score, as they should
    be. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(hsp_list) != 0);

    index = 0;
    while index < (*hsp_list).hspcnt {
        let query_pattern_length: i32;
        hsp = *hsp_array.offset(index as isize);

        q_start = (*hsp).query.gapped_start;
        s_start = (*hsp).subject.gapped_start;
        query_pattern_length =
            (*(*pattern_info).occurrences.offset((*(*hsp).pat_info).index as isize)).length;

        /* Perform the gapped extension with traceback */
        phi_gapped_alignment_with_traceback(
            query,
            subject,
            gap_align,
            score_params,
            q_start,
            s_start,
            query_length,
            subject_length,
            query_pattern_length,
            (*(*hsp).pat_info).length,
            pattern_blk,
        );

        if (*gap_align).score >= (*hit_params).cutoff_score_min {
            blast_hsp_update_with_traceback(gap_align, hsp);
        } else {
            /* Score is below threshold */
            (*gap_align).edit_script = gap_edit_script_delete((*gap_align).edit_script);
            *hsp_array.offset(index as isize) = blast_hsp_free(hsp);
        }
        index += 1;
    } /* End loop on HSPs */

    /* Sort HSPs by score again, as the scores might have changed. */
    blast_hsp_list_sort_by_score(hsp_list);
    blast_hsp_list_purge_null_hs_ps(hsp_list);

    /* Calculate scores and e-values. */
    blast_hsp_list_phi_get_evalues(hsp_list, sbp, query_info, pattern_blk);
    blast_hsp_list_reap_by_evalue(hsp_list, (*hit_params).options);

    blast_hsp_list_phi_get_bit_scores(hsp_list, sbp);

    0
}

/// Get the subject sequence encoding type for the traceback,
/// given a program number.
pub extern "C-unwind" fn blast_traceback_get_encoding(program_number: EBlastProgramType) -> EBlastEncoding {
    if blast_subject_is_protein(program_number) != 0 {
        return eBlastEncodingProtein;
    } else if blast_subject_is_translated(program_number) != 0 {
        return eBlastEncodingNcbi4na;
    } else {
        return eBlastEncodingNucleotide;
    }
}

/// Delete hsps below query coverage percentage
/// @param results All results after traceback [in] [out]
/// @param hit_options hits options [in]
/// @param query_info  query info [in]
/// @param program_number  blast program number [in]
pub unsafe extern "C-unwind" fn s_filter_blast_results(
    results: *mut BlastHSPResults,
    hit_options: *const BlastHitSavingOptions,
    query_info: *const BlastQueryInfo,
    program_number: EBlastProgramType,
) {
    let mut query_index: i32;
    let mut subject_index: i32;
    let mut hit_list: *mut BlastHitList;

    query_index = 0;
    while query_index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(query_index as isize);
        if hit_list.is_null() {
            query_index += 1;
            continue;
        }
        subject_index = 0;
        while subject_index < (*hit_list).hsplist_count {
            let hsp_list: *mut BlastHSPList = *(*hit_list).hsplist_array.offset(subject_index as isize);
            if (*hit_options).max_hsps_per_subject != 0 {
                blast_trim_hsp_list_by_max_hsps(hsp_list, hit_options);
            }
            if (*hit_options).query_cov_hsp_perc != 0.0 {
                blast_hsp_list_reap_by_query_coverage(hsp_list, hit_options, query_info, program_number);
                if (*hsp_list).hspcnt == 0 {
                    *(*hit_list).hsplist_array.offset(subject_index as isize) = blast_hsp_list_free(hsp_list);
                }
            }
            if !(*hit_options).hsp_filt_opt.is_null()
                && !(*(*hit_options).hsp_filt_opt).subject_besthit_opts.is_null()
            {
                blast_hsp_list_subject_best_hit(
                    program_number,
                    (*(*hit_options).hsp_filt_opt).subject_besthit_opts,
                    query_info,
                    hsp_list,
                );
            }
            subject_index += 1;
        }
        if (*hit_options).query_cov_hsp_perc != 0.0 {
            blast_hit_list_purge_null_hsp_lists(hit_list);
        }
        query_index += 1;
    }
}

/// Delete extra subject sequences hits, if after-traceback hit list size is
/// smaller than preliminary hit list size.
/// @param results All results after traceback, assumed already sorted by best
///                e-value [in] [out]
/// @param hitlist_size Final hit list size [in]
pub unsafe extern "C-unwind" fn s_blast_prune_extra_hits(results: *mut BlastHSPResults, hitlist_size: i32) {
    let mut query_index: i32;
    let mut subject_index: i32;
    let mut hit_list: *mut BlastHitList;

    query_index = 0;
    while query_index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(query_index as isize);
        if hit_list.is_null() {
            query_index += 1;
            continue;
        }
        subject_index = hitlist_size;
        while subject_index < (*hit_list).hsplist_count {
            *(*hit_list).hsplist_array.offset(subject_index as isize) =
                blast_hsp_list_free(*(*hit_list).hsplist_array.offset(subject_index as isize));
            subject_index += 1;
        }
        (*hit_list).hsplist_count = MIN((*hit_list).hsplist_count, hitlist_size);
        query_index += 1;
    }
}

pub unsafe extern "C-unwind" fn rps_psi_matrix_attach(
    sbp: *mut BlastScoreBlk,
    rps_pssm: *mut *mut i32,
    alphabet_size: i32,
) {
    debug_assert!(!sbp.is_null());

    /* Create a dummy PSI-BLAST matrix structure, only to then free it as we'd
     * like to piggy back on the already created structure to use the gapped
     * alignment routines */
    (*sbp).psi_matrix = calloc(1, size_of::<SPsiBlastScoreMatrix>()).cast();
    debug_assert!(!(*sbp).psi_matrix.is_null());

    (*(*sbp).psi_matrix).pssm = calloc(1, size_of::<SBlastScoreMatrix>()).cast();
    debug_assert!(!(*(*sbp).psi_matrix).pssm.is_null());

    /* The only data fields that RPS-BLAST really needs */
    (*(*(*sbp).psi_matrix).pssm).data = rps_pssm;
    (*(*(*sbp).psi_matrix).pssm).nrows = alphabet_size as usize;
}

pub unsafe extern "C-unwind" fn rps_psi_matrix_detach(sbp: *mut BlastScoreBlk) {
    debug_assert!(!sbp.is_null());
    (*(*(*sbp).psi_matrix).pssm).data = null_mut();
    sfree!((*(*sbp).psi_matrix).pssm);
    (*(*sbp).psi_matrix).freq_ratios = null_mut();
    sfree!((*sbp).psi_matrix);
}

/// Prepares an auxiliary BlastQueryInfo structure for the concatenated
/// database and creates a memory mapped PSSM for RPS BLAST traceback.
/// @param concat_db_info BlastQueryInfo structure to fill. [out]
/// @param gap_align Gapped alignment structure to modify [in] [out]
/// @param rps_info RPS BLAST information structure [in]
pub unsafe extern "C-unwind" fn s_rps_gap_align_data_prepare(
    concat_db_info: *mut BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    rps_info: *const BlastRPSInfo,
    rps_freq: *mut *mut *mut i32,
) -> i16 {
    let mut rps_pssm: *mut *mut i32 = null_mut();
    let num_profiles: i32;
    let num_pssm_rows: i32;
    let mut pssm_start: *mut i32;
    let mut freq_start: *mut i32 = null_mut();
    let profile_header: *mut BlastRPSProfileHeader;
    let freq_header: *mut BlastRPSFreqRatiosHeader;
    let mut index: i32;
    let alphabet_size: i32;

    if rps_info.is_null() {
        return -1;
    }

    debug_assert!(!concat_db_info.is_null());

    profile_header = (*rps_info).profile_header;
    freq_header = (*rps_info).freq_ratios_header;
    num_profiles = (*profile_header).num_profiles;

    /* force the alphabet size to match up to the on-disk format */
    if (*profile_header).magic_number == RPS_MAGIC_NUM {
        alphabet_size = 26;
    } else {
        alphabet_size = 28;
    }

    /* Construct an auxiliary BlastQueryInfo structure for the concatenated
    database. */
    offset_array_to_context_offsets(
        concat_db_info,
        (&raw mut (*(*rps_info).profile_header).start_offsets).cast(),
        eBlastTypeRpsBlast,
    );

    num_pssm_rows = *(&raw const (*profile_header).start_offsets).cast::<i32>().offset(num_profiles as isize);
    rps_pssm = malloc((num_pssm_rows + 1) as usize * size_of::<*mut i32>()).cast();
    pssm_start =
        (&raw mut (*profile_header).start_offsets).cast::<i32>().offset(num_profiles as isize).add(1);

    if !freq_header.is_null() {
        *rps_freq = malloc((num_pssm_rows + 1) as usize * size_of::<*mut i32>()).cast();
        freq_start =
            (&raw mut (*freq_header).start_offsets).cast::<i32>().offset(num_profiles as isize).add(1);
    }

    index = 0;
    while index < num_pssm_rows + 1 {
        *rps_pssm.offset(index as isize) = pssm_start;
        pssm_start = pssm_start.offset(alphabet_size as isize);
        if !freq_header.is_null() {
            *(*rps_freq).offset(index as isize) = freq_start;
            freq_start = freq_start.offset(alphabet_size as isize);
        }
        index += 1;
    }

    (*gap_align).position_based = TRUE;
    rps_psi_matrix_attach((*gap_align).sbp, rps_pssm, alphabet_size);
    0
}

pub unsafe extern "C-unwind" fn s_rps_fill_freq_ratios_in_psi_matrix(
    psi_matrix: *mut SPsiBlastScoreMatrix,
    freq: *mut *mut i32,
    ncol: i32,
) {
    let mut ic: i32;
    let mut ir: i32;
    (*(*psi_matrix).pssm).ncols = ncol as usize;
    (*psi_matrix).freq_ratios =
        _psi_allocate_matrix(ncol as u32, BLASTAA_SIZE as u32, size_of::<f64>() as u32).cast();
    ic = 0;
    while ic < ncol {
        ir = 0;
        while (ir as usize) < (*(*psi_matrix).pssm).nrows {
            *(*(*psi_matrix).freq_ratios.offset(ic as isize)).offset(ir as isize) =
                *(*freq.offset(ic as isize)).offset(ir as isize) as f64 / FREQ_RATIO_SCALE as f64;
            ir += 1;
        }
        while ir < BLASTAA_SIZE {
            *(*(*psi_matrix).freq_ratios.offset(ic as isize)).offset(ir as isize) = 0.0;
            ir += 1;
        }
        ic += 1;
    }
}

/// Factor to multiply the Karlin-Altschul K parameter by for RPS BLAST, to make
/// e-values more conservative.
pub const RPS_K_MULT: f64 = 1.2;

/// Compute traceback information for alignments found by an
///  RPS blast search. This function performs two major tasks:
///  - Computes a composition-specific PSSM to be used during the
///    traceback computation (non-translated searches only)
///  - After traceback is computed, switch query offsets with
///    subject offsets and switch the edit blocks that describe
///    the alignment. This is required because the entire RPS search
///    was performed with these quatities reversed.
/// This call is also the first time that enough information
/// exists to compute E-values for alignments that are found.
///
/// @param program_number Type of the BLAST program [in]
/// @param hsp_stream A stream for reading HSP lists [in]
/// @param seq_src Source of RPS database consensus sequences; needed only
///                to calculate number of identities in alignments [in]
/// @param query The original query sequence [in]
/// @param query_info Information associated with the original query.
///                   Only used for the search space [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Scoring parameters (esp. scale factor) [in]
/// @param ext_params Gapped extension parameters [in]
/// @param hit_params Parameters for saving hits. Can change if not a
/// database search [in]
/// @param rps_info Extra information about RPS database. [in]
/// @param results Results structure containing all HSPs, with added
///                traceback information. [out]
/// @param interrupt_search function callback to allow interruption of BLAST
///                   search [in, optional]
/// @param progress_info contains information about the progress of the current
///                   BLAST search [in|out]
/// @return nonzero indicates failure, otherwise zero
pub unsafe extern "C-unwind" fn s_rps_compute_traceback(
    program_number: EBlastProgramType,
    hsp_stream: *mut BlastHSPStream,
    seq_src: *const BlastSeqSrc,
    default_db_genetic_code: i32,
    query: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *mut BlastScoringParameters,
    ext_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    rps_info: *const BlastRPSInfo,
    psi_options: *const PSIBlastOptions,
    results: *mut BlastHSPResults,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut status: i16 = 0;
    let mut hsp_list: *mut BlastHSPList = core::ptr::null_mut();
    let sbp: *mut BlastScoreBlk;
    let mut rpsblast_pssms: *mut *mut i32 = null_mut();
    let mut rpsblast_freqs: *mut *mut i32 = null_mut();
    let mut db_seq_start: i32;
    let encoding: EBlastEncoding;
    let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
    let mut one_query_info: *mut BlastQueryInfo = null_mut();
    let mut one_query: *mut BLAST_SequenceBlk = null_mut();
    let mut concat_db_info: *mut BlastQueryInfo = null_mut();
    let make_up_kbp: Boolean = FALSE;
    let mut index: i32;
    let mut valid_kb_index: i32 = -1;

    if hsp_stream.is_null() || seq_src.is_null() || results.is_null() {
        return -1;
    }

    concat_db_info = blast_query_info_new(program_number, (*(*rps_info).profile_header).num_profiles);
    // Note that if rpsblast_freqs is not NULL, memory has been allocated in s_RPSGAPAlignDataPrepare
    status = s_rps_gap_align_data_prepare(concat_db_info, gap_align, rps_info, &raw mut rpsblast_freqs);
    if status != 0 {
        if !rpsblast_freqs.is_null() {
            sfree!(rpsblast_freqs);
        }

        return status;
    }

    sbp = (*gap_align).sbp;
    rpsblast_pssms = (*(*(*(*gap_align).sbp).psi_matrix).pssm).data;

    encoding = blast_traceback_get_encoding(program_number);
    memset((&raw mut seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());

    /* At this point, any of the (concatenated) contexts in query_info
    may be invalid and their corresponding Karlin blocks will be NULL.

    All non-NULL Karlin blocks are distinct structures in memory,
    but happen to contain the same information.

    The downstream traceback code operates on one query-subject pair
    at a time, and as such only knows about the first six Karlin blocks. */
    /* find the first valid Karlin block */
    index = (*query_info).first_context;
    while index <= (*query_info).last_context {
        if !(*(*sbp).kbp_gap.offset(index as isize)).is_null() {
            valid_kb_index = index;
            break;
        }
        index += 1;
    }

    debug_assert!(valid_kb_index != -1);

    /* ensure that the first six Karlin blocks are populated */
    index = 0;
    while index < 6 && index < (*sbp).number_of_contexts {
        if (*(*sbp).kbp_gap.offset(index as isize)).is_null() {
            *(*sbp).kbp_gap.offset(index as isize) = blast_karlin_blk_new();
            blast_karlin_blk_copy(
                *(*sbp).kbp_gap.offset(index as isize),
                *(*sbp).kbp_gap.offset(valid_kb_index as isize),
            );
        }
        if (*(*sbp).kbp_gap_psi.offset(index as isize)).is_null() {
            *(*sbp).kbp_gap_psi.offset(index as isize) = blast_karlin_blk_new();
            blast_karlin_blk_copy(
                *(*sbp).kbp_gap_psi.offset(index as isize),
                *(*sbp).kbp_gap_psi.offset(valid_kb_index as isize),
            );
        }
        if (*(*sbp).kbp_psi.offset(index as isize)).is_null() {
            *(*sbp).kbp_psi.offset(index as isize) = blast_karlin_blk_new();
            blast_karlin_blk_copy(
                *(*sbp).kbp_psi.offset(index as isize),
                *(*sbp).kbp_psi.offset(valid_kb_index as isize),
            );
        }
        index += 1;
    }

    /* for CBS the scaling of PSSM is ignored.  So we scale the gap parameters back */
    if (*(*ext_params).options).composition_based_stats > 0 {
        let scale_factor: i32 = (*score_params).scale_factor as i32;
        debug_assert!(scale_factor != 0);
        (*score_params).gap_open /= scale_factor;
        (*score_params).gap_extend /= scale_factor;
        (*score_params).shift_pen /= scale_factor;
    }

    while blast_hsp_stream_read(hsp_stream, &raw mut hsp_list) != kBlastHSPStream_Eof {
        /* check for interrupt */
        if interrupt_search.is_some() && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE {
            hsp_list = blast_hsp_list_free(hsp_list);
            status = BLASTERR_INTERRUPTED as i16;
            break;
        }

        if hsp_list.is_null() {
            continue;
        }

        /* Restrict the query sequence block and information structures
        to the one query this HSP list corresponds to. */
        if blast_get_one_query_structs(
            &raw mut one_query_info,
            &raw mut one_query,
            query_info,
            query,
            (*hsp_list).query_index,
        ) != 0
        {
            if !rpsblast_freqs.is_null() {
                sfree!(rpsblast_freqs);
            }
            return -1;
        }

        /* Pick out one of the sequences from the concatenated DB (given by the
        OID of this HSPList). The sequence length does not include the
        trailing NULL. The sequence itself is only needed to calculate number
        of identities, since scoring is done with a portion of the PSSM
        corresponding to this sequence. */
        seq_arg.oid = (*hsp_list).oid;
        seq_arg.encoding = encoding;
        if blast_seq_src_get_sequence(seq_src, &raw mut seq_arg) < 0 {
            continue;
        }

        db_seq_start = (*(*concat_db_info).contexts.offset((*hsp_list).oid as isize)).query_offset;

        /* Update the statistics for this database sequence
        (if not a translated search) */
        if program_number == eBlastTypeRpsTblastn {
            if (*(*ext_params).options).composition_based_stats > 0 {
                let karlin_k: *const f64 = (*rps_info).aux_info.karlin_k;

                (*(*(*sbp).psi_matrix).pssm).data = _psi_allocate_matrix(
                    (*seq_arg.seq).length as u32,
                    BLASTAA_SIZE as u32,
                    size_of::<i32>() as u32,
                )
                .cast();
                (**(*sbp).kbp_gap.add(0)).k = RPS_K_MULT * *karlin_k.offset((*hsp_list).oid as isize);
                (**(*sbp).kbp_gap.add(0)).log_k =
                    log(RPS_K_MULT * *karlin_k.offset((*hsp_list).oid as isize));
            } else {
                (*(*(*sbp).psi_matrix).pssm).data = rpsblast_pssms.offset(db_seq_start as isize);
            }
        } else {
            let karlin_k: *const f64 = (*rps_info).aux_info.karlin_k;

            /* for CBS only allocate memory for PSSM matrix */
            if (*(*ext_params).options).composition_based_stats > 0 {
                (*(*(*sbp).psi_matrix).pssm).data = _psi_allocate_matrix(
                    (*seq_arg.seq).length as u32,
                    BLASTAA_SIZE as u32,
                    size_of::<i32>() as u32,
                )
                .cast();
            } else {
                /* for no CBS option rescale PSSM matrix with the half-way CBS */
                /* replace the PSSM and the Karlin values for this DB sequence
                and this query sequence. */
                (*(*(*sbp).psi_matrix).pssm).data = rps_rescale_pssm(
                    (*score_params).scale_factor,
                    (*one_query).length,
                    (*one_query).sequence,
                    (*seq_arg.seq).length,
                    rpsblast_pssms.offset(db_seq_start as isize),
                    sbp,
                );
                /* The composition of the query could have caused this one
                subject sequence to produce a bad PSSM. This should
                not be a fatal error, so just go on to the next subject
                sequence */
                if (*(*(*sbp).psi_matrix).pssm).data.is_null() {
                    /* @todo FIXME Results should not be silently skipped,
                     *        need a warning here
                     */
                    hsp_list = blast_hsp_list_free(hsp_list);
                    blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);
                    continue;
                }
            }

            (**(*sbp).kbp_gap.add(0)).k = RPS_K_MULT * *karlin_k.offset((*hsp_list).oid as isize);
            (**(*sbp).kbp_gap.add(0)).log_k = log(RPS_K_MULT * *karlin_k.offset((*hsp_list).oid as isize));
        }

        /* compute the traceback information and calculate E values
        for all HSPs in the list */
        if (*(*ext_params).options).composition_based_stats > 0 {
            let mut offsets: [i32; 2] = [0; 2];
            let query_index: i32;
            s_rps_fill_freq_ratios_in_psi_matrix(
                (*sbp).psi_matrix,
                rpsblast_freqs.offset(db_seq_start as isize),
                (*seq_arg.seq).length,
            );
            (*one_query_info).last_context = 0;
            (*one_query_info).first_context = (*one_query_info).last_context;
            (*one_query_info).num_queries = 1;
            offsets[0] = 0;
            offsets[1] = (*seq_arg.seq).length + 1;
            (*one_query_info).max_length = (*seq_arg.seq).length as u32;
            offset_array_to_context_offsets(one_query_info, offsets.as_mut_ptr(), program_number);
            query_index = (*hsp_list).query_index;
            (*hsp_list).query_index = 0;
            blast_redo_alignment_core(
                program_number,
                seq_arg.seq,
                one_query_info,
                sbp,
                one_query,
                null(),
                default_db_genetic_code,
                hsp_list,
                null_mut(),
                score_params,
                ext_params,
                hit_params,
                psi_options,
                null_mut(),
            );
            (*hsp_list).query_index = query_index;
            s_blast_hsp_list_rps_update(program_number, hsp_list);
        } else {
            blast_traceback_from_hsp_list(
                program_number,
                hsp_list,
                seq_arg.seq,
                one_query,
                one_query_info,
                gap_align,
                sbp,
                score_params,
                (*ext_params).options,
                hit_params,
                null(),
                null_mut(),
            );
        }

        blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);

        if program_number != eBlastTypeRpsTblastn {
            _psi_deallocate_matrix((*(*(*sbp).psi_matrix).pssm).data.cast(), (*seq_arg.seq).length as u32);
        }

        if (*(*ext_params).options).composition_based_stats > 0 {
            _psi_deallocate_matrix((*(*sbp).psi_matrix).freq_ratios.cast(), (*seq_arg.seq).length as u32);
            if program_number == eBlastTypeRpsTblastn {
                _psi_deallocate_matrix(
                    (*(*(*sbp).psi_matrix).pssm).data.cast(),
                    (*seq_arg.seq).length as u32,
                );
            }
        }
        if (*hsp_list).hspcnt == 0 {
            hsp_list = blast_hsp_list_free(hsp_list);
            continue;
        }

        /* Save this HSP list in the results structure. */
        blast_hsp_results_insert_hsp_list(results, hsp_list, (*(*hit_params).options).hitlist_size);
    }

    /* post-traceback pipes */
    blast_hsp_stream_t_back_close(hsp_stream, results);

    if make_up_kbp != 0 {
        *(*sbp).kbp_gap.add(0) = null_mut();
    }

    blast_query_info_free(concat_db_info);

    /* Free the sequence block allocated inside the loop */
    blast_sequence_blk_free(seq_arg.seq);

    /* Free the single-query structures allocated inside the loop. */
    blast_query_info_free(one_query_info);
    blast_sequence_blk_free(one_query);

    /* The traceback calculated the E values, so it's safe
    to sort the results now */
    blast_hsp_results_sort_by_evalue(results);

    /* Free the allocated array of memory mapped matrix columns and restore
    the original settings in the gapped alignment structure. */
    if !rpsblast_freqs.is_null() {
        sfree!(rpsblast_freqs);
    }

    sfree!(rpsblast_pssms);
    (*gap_align).position_based = FALSE;
    rps_psi_matrix_detach(sbp);

    status
}

/// Attempts to set up partial fetching, if it fails (e.g.: due to memory
/// allocation failure), it cleans up and exits silently.
pub unsafe extern "C-unwind" fn blast_setup_partial_fetching(
    program_number: EBlastProgramType,
    seq_src: *mut BlastSeqSrc,
    hsplist_array: *mut *const BlastHSPList,
    num_hsplists: i32,
) -> *mut BlastSeqSrcSetRangesArg {
    let mut oid: i32 = (**hsplist_array.add(0)).oid;
    let mut num_hsps: i32 = 0;
    let mut i: i32 = 0;
    let mut j: i32 = 0;
    let mut arg: *mut BlastSeqSrcSetRangesArg = null_mut();
    let mut succeeded: Boolean = TRUE;
    let len: i32 = blast_seq_src_get_seq_len(seq_src, (&raw mut oid).cast());
    debug_assert!(blast_seq_src_get_supports_partial_fetching(seq_src) != 0);

    /* pre-allocate space for ranges */
    i = 0;
    while i < num_hsplists {
        num_hsps += (**hsplist_array.offset(i as isize)).hspcnt;
        i += 1;
    }
    arg = blast_seq_src_set_ranges_arg_new(num_hsps);
    (*arg).oid = oid;

    /* iterate through the hsps and add ranges */
    i = 0;
    while i < num_hsplists {
        let hsp_list: *const BlastHSPList = *hsplist_array.offset(i as isize);
        j = 0;
        while j < (*hsp_list).hspcnt {
            let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(j as isize);
            let mut begin: i32 = (*hsp).subject.offset;
            let mut end: i32 = (*hsp).subject.end;

            if blast_subject_is_translated(program_number) != 0 {
                // increase the range to offset frame shift approximations
                begin = (begin - 2) * CODON_LENGTH;
                end = (end + 2) * CODON_LENGTH;
                if (*hsp).subject.frame < 0 {
                    let len: i32 = blast_seq_src_get_seq_len(seq_src, (&raw mut oid).cast());
                    let begin_new: i32 = len - end;
                    end = len - begin;
                    begin = begin_new;
                }
            }
            if blast_seq_src_set_ranges_arg_add_range(arg, begin, end, len) != 0 {
                succeeded = FALSE;
                break;
            }
            j += 1;
        }
        i += 1;
    }

    if succeeded != 0 {
        blast_seq_src_set_ranges_arg_build(arg);
        return arg;
    }
    arg = blast_seq_src_set_ranges_arg_free(arg);
    null_mut()
}

/// Given the preliminary alignment results from a database search, redo
/// the gapped alignment with traceback, if it has not yet been done.
/// @param program_number Type of the BLAST program [in]
/// @param hsp_stream A stream for reading HSP lists [in]
/// @param query The query sequence [in]
/// @param query_info Information about the query [in]
/// @param seq_src Source of subject sequences [in]
/// @param gap_align The auxiliary structure for gapped alignment [in]
/// @param score_params Scoring parameters (esp. scale factor) [in]
/// @param ext_params Gapped extension parameters [in]
/// @param hit_params Parameters for saving hits. Can change if not a
/// database search [in]
/// @param eff_len_params Parameters for recalculating effective search
///                       space. Can change if not a database search. [in]
/// @param db_options Options containing database genetic code string [in]
/// @param psi_options Options for iterative searches [in]
/// @param rps_info RPS BLAST auxiliary data structure [in]
/// @param pattern_blk PHI BLAST auxiliary data structure [in]
/// @param results All results from the BLAST search [out]
/// @param interrupt_search function callback to allow interruption of BLAST
/// search [in, optional]
/// @param progress_info contains information about the progress of the current
/// BLAST search [in|out]
/// @return nonzero indicates failure, otherwise zero
pub unsafe extern "C-unwind" fn blast_compute_traceback(
    program_number: EBlastProgramType,
    hsp_stream: *mut BlastHSPStream,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *mut BlastScoringParameters,
    ext_params: *const BlastExtensionParameters,
    hit_params: *mut BlastHitSavingParameters,
    eff_len_params: *mut BlastEffectiveLengthsParameters,
    db_options: *const BlastDatabaseOptions,
    psi_options: *const PSIBlastOptions,
    rps_info: *const BlastRPSInfo,
    pattern_blk: *mut SPHIPatternSearchBlk,
    results_out: *mut *mut BlastHSPResults,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut status: i16 = 0;
    let mut thread_data: *mut SThreadLocalDataArray = s_thread_local_data_array_new(1);
    if thread_data.is_null() {
        return BLASTERR_MEMORY as i16;
    }
    status = s_thread_local_data_array_setup(
        thread_data,
        program_number,
        (*score_params).options,
        (*eff_len_params).options,
        (*ext_params).options,
        (*hit_params).options,
        query_info,
        (*gap_align).sbp,
        seq_src.cast_mut(),
    );
    if status != 0 {
        return status;
    }
    status = blast_compute_traceback_mt(
        program_number,
        hsp_stream,
        query,
        query_info,
        thread_data,
        db_options,
        psi_options,
        rps_info,
        pattern_blk,
        results_out,
        interrupt_search,
        progress_info,
    );
    thread_data = s_thread_local_data_array_free(thread_data);
    status
}

/// Set the raw X-dropoff value for the final gapped extension with traceback
pub unsafe extern "C-unwind" fn s_s_thread_local_data_array_set_gap_x_dropoff_final(
    array: *mut SThreadLocalDataArray,
) {
    if !array.is_null() {
        let mut i: u32;
        i = 0;
        while i < (*array).num_elems {
            (*(**(*array).tld.add(i as usize)).gap_align).gap_x_dropoff =
                (*(**(*array).tld.add(i as usize)).ext_params).gap_x_dropoff_final;
            i += 1;
        }
    }
}

pub unsafe extern "C-unwind" fn blast_compute_traceback_mt(
    program_number: EBlastProgramType,
    hsp_stream: *mut BlastHSPStream,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    thread_data: *mut SThreadLocalDataArray,
    db_options: *const BlastDatabaseOptions,
    psi_options: *const PSIBlastOptions,
    rps_info: *const BlastRPSInfo,
    pattern_blk: *mut SPHIPatternSearchBlk,
    results_out: *mut *mut BlastHSPResults,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut retval: i16 = 0;
    let mut results: *mut BlastHSPResults = null_mut();
    let mut sbp: *mut BlastScoreBlk = null_mut();
    let mut score_params: *mut BlastScoringParameters = null_mut();
    let mut ext_params: *const BlastExtensionParameters = null();
    let mut hit_params: *const BlastHitSavingParameters = null();
    let mut gap_align: *mut BlastGapAlignStruct = null_mut();
    let mut seq_src: *const BlastSeqSrc = null();
    let default_db_genetic_code: i32 = (*db_options).genetic_code;

    if query_info.is_null() || hsp_stream.is_null() || results_out.is_null() {
        return -1;
    }

    debug_assert!((*thread_data).num_elems != 0);
    seq_src = (**(*thread_data).tld.add(0)).seqsrc;
    gap_align = (**(*thread_data).tld.add(0)).gap_align;
    score_params = (**(*thread_data).tld.add(0)).score_params;
    ext_params = (**(*thread_data).tld.add(0)).ext_params;
    hit_params = (**(*thread_data).tld.add(0)).hit_params;

    s_s_thread_local_data_array_set_gap_x_dropoff_final(thread_data);

    sbp = (*gap_align).sbp;

    /* signal the traceback stage has started */
    if !progress_info.is_null() {
        (*progress_info).stage = eTracebackSearch;
    }

    if blast_program_is_rps_blast(program_number) != 0 {
        results = blast_hsp_results_new((*query_info).num_queries);
        retval = s_rps_compute_traceback(
            program_number,
            hsp_stream,
            seq_src,
            default_db_genetic_code,
            query,
            query_info,
            gap_align,
            score_params,
            ext_params,
            hit_params,
            rps_info,
            psi_options,
            results,
            interrupt_search,
            progress_info,
        );
    } else if (*(*ext_params).options).composition_based_stats > 0
        || (*(*ext_params).options).e_tback_ext == eSmithWatermanTbck
    {
        /* An ungapped search has no statistics for gapped alignments, which C uses without a check */
        if (*sbp).kbp_gap.is_null() {
            return BLASTERR_INVALIDPARAM as i16;
        }
        let num_threads: u32 = MAX(1, (*thread_data).num_elems);
        results = blast_hsp_results_new((*query_info).num_queries);
        /* FIXME partial sequence fetching/translation could lead to fence hit
        and seg fault */
        retval = blast_redo_alignment_core_mt(
            program_number,
            num_threads,
            query,
            query_info,
            sbp,
            null_mut(),
            seq_src,
            default_db_genetic_code,
            null_mut(),
            hsp_stream,
            score_params,
            ext_params,
            hit_params,
            psi_options,
            results,
        );
    } else {
        let mut i: i32;
        let mut actual_num_threads: u32 = 0;
        let mut batches: *mut BlastHSPStreamResultsBatchArray = null_mut();
        let mut has_been_interrupted: Boolean = FALSE;

        retval = blast_hsp_stream_to_hsp_stream_results_batch(hsp_stream, &raw mut batches) as i16;
        if retval != 0 {
            return retval;
        }
        debug_assert!(!batches.is_null());
        actual_num_threads = MAX(1, MIN((*thread_data).num_elems, (*batches).num_batches));
        /* Added for testing purposes only */
        if !getenv(c"NCBI_BLAST_DISABLE_OPENMP".as_ptr()).is_null() {
            actual_num_threads = 1;
        }
        if actual_num_threads != (*thread_data).num_elems {
            s_thread_local_data_array_trim(thread_data, actual_num_threads);
        }
        i = 0;
        while (i as u32) < (*batches).num_batches {
            let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
            let mut hsplist_itr: i32 = 0;
            let mut status: i16 = 0;
            let tid: i32 = 0;
            let perform_traceback: Boolean = (*(*score_params).options).gapped_calculation;
            let batch: *mut BlastHSPStreamResultBatch = *(*batches).array_of_batches.offset(i as isize);
            let encoding: EBlastEncoding = blast_traceback_get_encoding(program_number);
            let mut seqsrc: *mut BlastSeqSrc = null_mut();
            let mut gap_align: *mut BlastGapAlignStruct = null_mut();
            let mut perform_partial_fetch: Boolean = FALSE;
            seqsrc = (**(*thread_data).tld.offset(tid as isize)).seqsrc;
            gap_align = (**(*thread_data).tld.offset(tid as isize)).gap_align;
            perform_partial_fetch = blast_seq_src_get_supports_partial_fetching(seqsrc);

            /* check for interrupt */
            if interrupt_search.is_some()
                && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE
                && actual_num_threads > 1
            {
                *(*batches).array_of_batches.offset(i as isize) = blast_hsp_stream_result_batch_reset(batch);
                {
                    retval = BLASTERR_INTERRUPTED as i16;
                    has_been_interrupted = TRUE;
                }
            }
            if has_been_interrupted != 0 {
                *(*batches).array_of_batches.offset(i as isize) = blast_hsp_stream_result_batch_reset(batch);
                i += 1;
                continue;
            }

            /* setup traceback: will require fetching the subject sequence */
            if perform_traceback != 0 {
                /* set up partial fetching */
                let mut ranges: *mut BlastSeqSrcSetRangesArg = null_mut();
                if perform_partial_fetch != 0 {
                    ranges = blast_setup_partial_fetching(
                        program_number,
                        seqsrc,
                        (*batch).hsplist_array.cast(),
                        (*batch).num_hsplists,
                    );
                }

                seq_arg.oid = (**(*batch).hsplist_array.add(0)).oid;
                seq_arg.encoding = encoding;
                seq_arg.check_oid_exclusion = TRUE;
                seq_arg.reset_ranges = FALSE;
                seq_arg.ranges = ranges;

                if blast_seq_src_get_sequence(seqsrc, &raw mut seq_arg) < 0 {
                    *(*batches).array_of_batches.offset(i as isize) =
                        blast_hsp_stream_result_batch_reset(batch);
                    seq_arg.ranges = blast_seq_src_set_ranges_arg_free(ranges);
                    i += 1;
                    continue;
                }

                /* If the subject is translated and the BlastSeqSrc implementation
                 * doesn't provide a genetic code string, use the default genetic
                 * code for all subjects (as in the C toolkit) */
                if blast_subject_is_translated(program_number) != 0
                    && (*seq_arg.seq).gen_code_string.is_null()
                {
                    if actual_num_threads > 1 {
                        (*seq_arg.seq).gen_code_string =
                            gen_code_singleton_find(default_db_genetic_code as u32).map_or(null_mut(), |s| s.as_ptr().cast_mut());
                        debug_assert!(!(*seq_arg.seq).gen_code_string.is_null());
                    } else {
                        (*seq_arg.seq).gen_code_string =
                            gen_code_singleton_find(default_db_genetic_code as u32).map_or(null_mut(), |s| s.as_ptr().cast_mut());
                    }
                }

                if blast_seq_src_get_tot_len(seqsrc) == 0 {
                    let qi: *mut BlastQueryInfo = (**(*thread_data).tld.offset(tid as isize)).query_info;
                    let elp: *mut BlastEffectiveLengthsParameters =
                        (**(*thread_data).tld.offset(tid as isize)).eff_len_params;
                    let hp: *mut BlastHitSavingParameters =
                        (**(*thread_data).tld.offset(tid as isize)).hit_params;
                    /* This is not a database search, so effective search spaces
                     * need to be recalculated based on this subject sequence
                     * length.
                     * NB: The initial word parameters structure is not available
                     * here, so the small gap cutoff score for linking of HSPs will
                     * not be updated. Since by default linking is done with uneven
                     * gap statistics, this can only influence a corner non-default
                     * case, and is a tradeoff for a benefit of not having to deal
                     * with ungapped extension parameters in the traceback stage.
                     */
                    status = blast_one_subject_update_parameters(
                        program_number,
                        (*seq_arg.seq).length as u32,
                        (*score_params).options,
                        qi,
                        sbp,
                        hp,
                        null_mut(),
                        elp,
                    );
                    if status != 0 {
                        *(*batches).array_of_batches.offset(i as isize) =
                            blast_hsp_stream_result_batch_reset(batch);
                        if actual_num_threads > 1 {
                            retval = status;
                            has_been_interrupted = TRUE;
                        } else {
                            retval = status;
                            has_been_interrupted = TRUE;
                        }
                        i += 1;
                        continue;
                    }
                }
            } /* end of set up for traceback */

            /* process all the hits to this subject sequence, one list at a time */
            hsplist_itr = 0;
            while hsplist_itr < (*batch).num_hsplists {
                let mut hsp_list: *mut BlastHSPList = *(*batch).hsplist_array.offset(hsplist_itr as isize);

                if perform_traceback != 0 {
                    if blast_program_is_phi_blast(program_number) != 0 {
                        s_phi_traceback_from_hsp_list(
                            program_number,
                            hsp_list,
                            query,
                            seq_arg.seq,
                            gap_align,
                            sbp,
                            score_params,
                            hit_params,
                            query_info,
                            pattern_blk,
                        );
                    } else {
                        let mut fence_hit: Boolean = FALSE;
                        blast_traceback_from_hsp_list(
                            program_number,
                            hsp_list,
                            query,
                            seq_arg.seq,
                            query_info,
                            gap_align,
                            sbp,
                            score_params,
                            (*ext_params).options,
                            hit_params,
                            (*seq_arg.seq).gen_code_string,
                            &raw mut fence_hit,
                        );

                        if fence_hit != 0 {
                            /* Disable range support and refetch the
                            (whole) subject sequence */
                            seq_arg.reset_ranges = TRUE;
                            blast_seq_src_release_sequence(seqsrc, &raw mut seq_arg);
                            blast_seq_src_get_sequence(seqsrc, &raw mut seq_arg);

                            /* The C toolkit will erase genetic_code, so do it again */
                            if blast_subject_is_translated(program_number) != 0
                                && (*seq_arg.seq).gen_code_string.is_null()
                            {
                                if actual_num_threads > 1 {
                                    (*seq_arg.seq).gen_code_string =
                                        gen_code_singleton_find(default_db_genetic_code as u32).map_or(null_mut(), |s| s.as_ptr().cast_mut());
                                    debug_assert!(!(*seq_arg.seq).gen_code_string.is_null());
                                } else {
                                    (*seq_arg.seq).gen_code_string =
                                        gen_code_singleton_find(default_db_genetic_code as u32).map_or(null_mut(), |s| s.as_ptr().cast_mut());
                                }
                            }

                            /* Retry the alignment with fence_hit set*/
                            blast_traceback_from_hsp_list(
                                program_number,
                                hsp_list,
                                query,
                                seq_arg.seq,
                                query_info,
                                gap_align,
                                sbp,
                                score_params,
                                (*ext_params).options,
                                hit_params,
                                (*seq_arg.seq).gen_code_string,
                                &raw mut fence_hit,
                            );
                            debug_assert!(fence_hit == FALSE);
                        } /* fence_hit */
                    } /* !phi_blast */
                } else {
                    /* traceback skipped; compute bit scores for searches
                    where the traceback phase is seperated from the
                    preliminary search. */
                    blast_hsp_list_get_bit_scores(hsp_list, FALSE, sbp);
                }

                /* Free HSP list if all HSPs have been deleted. */
                *(*batch).hsplist_array.offset(hsplist_itr as isize) = null_mut();
                if (*hsp_list).hspcnt == 0 {
                    hsp_list = blast_hsp_list_free(hsp_list);
                } else {
                    blast_hsp_results_insert_hsp_list(
                        (**(*thread_data).tld.offset(tid as isize)).results,
                        hsp_list,
                        (*(*hit_params).options).hitlist_size,
                    );
                }
                hsplist_itr += 1;
            } /* loop over one HSPList batch */
            if perform_traceback != 0 {
                blast_seq_src_release_sequence(seqsrc, &raw mut seq_arg);
                blast_sequence_blk_free(seq_arg.seq);
            }
            i += 1;
        } /* end of omp parallel for */
        batches = blast_hsp_stream_results_batch_array_free(batches);

        /* Reduce results from all threads and continue with business as usual */
        results = s_thread_local_data_array_consolidate_results(thread_data);
        debug_assert!(!results.is_null());

        /* post-traceback pipes */
        blast_hsp_stream_t_back_close(hsp_stream, results);
    } /* end of else */

    // -RMH-: Apply masklevel filter
    if !results.is_null() && (*hit_params).mask_level < 101 {
        // printf("Masklevel being invoked at level: %d\n",
        // hit_params->mask_level );
        #[allow(unused_variables)] // as in the original
        let mut total_cnt: i32 = 0;
        let mut rm_idx: i32;
        let mut hsp_idx: i32;
        rm_idx = 0;
        while rm_idx < (*results).num_queries {
            if (*(*results).hitlist_array.offset(rm_idx as isize)).is_null() {
                rm_idx += 1;
                continue;
            }
            hsp_idx = 0;
            while hsp_idx < (**(*results).hitlist_array.offset(rm_idx as isize)).hsplist_count {
                total_cnt += (**(**(*results).hitlist_array.offset(rm_idx as isize))
                    .hsplist_array
                    .offset(hsp_idx as isize))
                .hspcnt;
                hsp_idx += 1;
            }
            rm_idx += 1;
        }
        // printf("Before masklevel total = %d\n", totalCnt );
        blast_hsp_results_apply_masklevel(results, query_info, (*hit_params).mask_level, (*query).length);

        total_cnt = 0;
        rm_idx = 0;
        while rm_idx < (*results).num_queries {
            if (*(*results).hitlist_array.offset(rm_idx as isize)).is_null() {
                rm_idx += 1;
                continue;
            }
            hsp_idx = 0;
            while hsp_idx < (**(*results).hitlist_array.offset(rm_idx as isize)).hsplist_count {
                total_cnt += (**(**(*results).hitlist_array.offset(rm_idx as isize))
                    .hsplist_array
                    .offset(hsp_idx as isize))
                .hspcnt;
                hsp_idx += 1;
            }
            rm_idx += 1;
        }
        // printf("After masklevel total = %d\n", totalCnt );
    }
    // -RMH-: end of change
    if (*(*hit_params).options).query_cov_hsp_perc > 0.0
        || (*(*hit_params).options).max_hsps_per_subject > 0
        || !(*(*hit_params).options).hsp_filt_opt.is_null()
            && !(*(*(*hit_params).options).hsp_filt_opt).subject_besthit_opts.is_null()
    {
        s_filter_blast_results(results, (*hit_params).options, query_info, program_number);
    }

    /* Re-sort the hit lists according to their best e-values, because they
    could have changed. Only do this for a database search. */
    if blast_seq_src_get_tot_len(seq_src) > 0 {
        blast_hsp_results_sort_by_evalue(results);
    }

    /* Eliminate extra hits from results, if preliminary hit list size is
    larger than the final hit list size */
    s_blast_prune_extra_hits(results, (*(*hit_params).options).hitlist_size);

    if retval as i32 == BLASTERR_INTERRUPTED {
        results = blast_hsp_results_free(results);
    }

    *results_out = results;

    retval
}

/// Entry point from the API level to perform the traceback stage of a BLAST
/// search, given the source of HSP lists, obtained from the preliminary stage.
/// The parameters internal to the engine are calculated here independently of
/// the similar calculation in the preliminary stage, effectively making the two
/// stages independent of each other.
/// @param program BLAST program type [in]
/// @param query Query sequence(s) structure [in]
/// @param query_info Additional query information [in]
/// @param seq_src Source of subject sequences [in]
/// @param score_options Scoring options [in]
/// @param ext_options Word extension options, needed for cutoff scores
///                    calculation only [in]
/// @param hit_options Hit saving options [in]
/// @param eff_len_options Options for calculating effective lengths [in]
/// @param db_options Database options (database genetic code) [in]
/// @param psi_options PSI BLAST options [in]
/// @param sbp Scoring block with statistical parameters and matrix [in]
/// @param hsp_stream Source of HSP lists. [in]
/// @param rps_info RPS database information structure [in]
/// @param pattern_blk PHI BLAST auxiliary data structure [in]
/// @param results Where to save the results after traceback. [out]
/// @param num_threads Maximum number of threads to spawn [in]
pub unsafe extern "C-unwind" fn blast_run_traceback_search(
    program: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    score_options: *const BlastScoringOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    db_options: *const BlastDatabaseOptions,
    psi_options: *const PSIBlastOptions,
    sbp: *mut BlastScoreBlk,
    hsp_stream: *mut BlastHSPStream,
    rps_info: *const BlastRPSInfo,
    pattern_blk: *mut SPHIPatternSearchBlk,
    results: *mut *mut BlastHSPResults,
    num_threads: usize,
) -> i16 {
    blast_run_traceback_search_with_interrupt(
        program,
        query,
        query_info,
        seq_src,
        score_options,
        ext_options,
        hit_options,
        eff_len_options,
        db_options,
        psi_options,
        sbp,
        hsp_stream,
        rps_info,
        pattern_blk,
        results,
        None,
        null_mut(),
        num_threads,
    )
}

/// Entry point from the API level to perform the traceback stage of a BLAST
/// search, given the source of HSP lists, obtained from the preliminary stage.
/// The parameters internal to the engine are calculated here independently of
/// the similar calculation in the preliminary stage, effectively making the two
/// stages independent of each other.
/// @param program BLAST program type [in]
/// @param query Query sequence(s) structure [in]
/// @param query_info Additional query information [in]
/// @param seq_src Source of subject sequences [in]
/// @param score_options Scoring options [in]
/// @param ext_options Word extension options, needed for cutoff scores
///                    calculation only [in]
/// @param hit_options Hit saving options [in]
/// @param eff_len_options Options for calculating effective lengths [in]
/// @param db_options Database options (database genetic code) [in]
/// @param psi_options PSI BLAST options [in]
/// @param sbp Scoring block with statistical parameters and matrix [in]
/// @param hsp_stream Source of HSP lists. [in]
/// @param rps_info RPS database information structure [in]
/// @param pattern_blk PHI BLAST auxiliary data structure [in]
/// @param results Where to save the results after traceback. [out]
/// @param interrupt_search User specified function to interrupt search [in]
/// @param progress_info User supplied data structure to aid interrupt [in]
/// @param num_threads Maximum number of threads to spawn [in]
pub unsafe extern "C-unwind" fn blast_run_traceback_search_with_interrupt(
    program: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    score_options: *const BlastScoringOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    db_options: *const BlastDatabaseOptions,
    psi_options: *const PSIBlastOptions,
    sbp: *mut BlastScoreBlk,
    hsp_stream: *mut BlastHSPStream,
    rps_info: *const BlastRPSInfo,
    pattern_blk: *mut SPHIPatternSearchBlk,
    results: *mut *mut BlastHSPResults,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
    num_threads: usize,
) -> i16 {
    let n_t: i32 = if num_threads == 0 { 1 } else { num_threads as i32 };
    let mut status: i16 = 0;
    let mut thread_data: *mut SThreadLocalDataArray = s_thread_local_data_array_new(n_t as u32);
    let adaptive_cbs_env: *mut c_char = getenv(c"ADAPTIVE_CBS".as_ptr());

    if thread_data.is_null() {
        return BLASTERR_MEMORY as i16;
    }

    status = s_thread_local_data_array_setup(
        thread_data,
        program,
        score_options,
        eff_len_options,
        ext_options,
        hit_options,
        query_info,
        sbp,
        seq_src.cast_mut(),
    );
    if status != 0 {
        return status;
    }

    /* Prohibit any subsequent writing to the HSP stream. */
    if !adaptive_cbs_env.is_null()
        && (*ext_options).composition_based_stats != 0
        && (*hit_options).hitlist_size < 1000
    {
        blast_hspcbs_stream_close(hsp_stream, (*hit_options).hitlist_size);
    } else {
        blast_hsp_stream_close(hsp_stream);
    }

    status = blast_compute_traceback_mt(
        program,
        hsp_stream,
        query,
        query_info,
        thread_data,
        db_options,
        psi_options,
        rps_info,
        pattern_blk,
        results,
        interrupt_search,
        progress_info,
    );
    thread_data = s_thread_local_data_array_free(thread_data);
    status
}
