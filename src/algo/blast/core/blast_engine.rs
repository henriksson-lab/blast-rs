//! Port of `include/algo/blast/core/blast_engine.h` and `src/algo/blast/core/blast_engine.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::{null, null_mut};
use libc::{calloc, getenv, malloc, memset};
use crate::algo::blast::core::aa_ungapped::{blast_aa_word_finder, blast_rps_word_finder};
use crate::algo::blast::core::blast_aalookup::{BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable};
use crate::algo::blast::core::blast_aascan::blast_choose_protein_scan_subject;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, CODON_LENGTH, COMPRESSION_RATIO, SBlastProgress, SSeqRange, TInterruptFnPtr, eHardSubjMasking, eNoSubjMasking, ePrelimSearch, eSoftSubjMasking, sfree};
use crate::algo::blast::core::blast_diagnostics::{BlastDiagnostics, BlastGappedStats, BlastRawCutoffs, BlastUngappedStats, blast_diagnostics_free, blast_diagnostics_init, blast_diagnostics_update};
use crate::algo::blast::core::blast_encoding::{eBlastEncodingNcbi2na, eBlastEncodingProtein};
use crate::algo::blast::core::blast_extend::{BlastInitHSP, BlastInitHitList, Blast_ExtendWord, blast_extend_word_free, blast_extend_word_new, blast_init_hit_list_free, blast_init_hit_list_new, blast_init_hit_list_reset, blast_init_hit_list_sort_by_score};
use crate::algo::blast::core::blast_gapalign::{BlastGapAlignStruct, MAX_DBSEQ_LEN, blast_gap_align_struct_free, blast_get_gapped_score, blast_get_ungapped_hsp_list};
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, BlastHSPResults, DBSEQ_CHUNK_OVERLAP, blast_hsp_free, blast_hsp_list_adjust_offsets, blast_hsp_list_append, blast_hsp_list_free, blast_hsp_list_get_bit_scores, blast_hsp_list_get_evalues, blast_hsp_list_purge_hs_ps_with_common_endpoints, blast_hsp_list_reap_by_query_coverage, blast_hsp_list_reap_by_raw_score, blast_hsp_list_reevaluate_ungapped, blast_hsp_list_sort_by_score, blast_hsp_list_subject_best_hit, blast_hsp_lists_merge, blast_hsp_num_max};
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, blast_hsp_stream_close, blast_hsp_stream_write};
use crate::algo::blast::core::blast_message::{BLASTERR_INTERRUPTED, BLASTERR_SEQSRC};
use crate::algo::blast::core::blast_nascan::blast_choose_nucleotide_scan_subject;
use crate::algo::blast::core::blast_options::{BlastDatabaseOptions, BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastInitialWordOptions, BlastScoringOptions, PSIBlastOptions, eAaLookupTable, eCompressedAaLookupTable, eIndexedMBLookupTable, eJumperWithTraceback, ePhiLookupTable, ePhiNaLookupTable, eRPSLookupTable, eSmithWatermanScoreOnly};
use crate::algo::blast::core::blast_parameters::{BlastEffectiveLengthsParameters, BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters, blast_effective_lengths_parameters_free, blast_extension_parameters_free, blast_hit_saving_parameters_free, blast_initial_word_parameters_free, blast_initial_word_parameters_new, blast_link_hsp_parameters_update, blast_scoring_parameters_free, calculate_link_hsp_cutoffs};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_mapping, blast_program_is_nucleotide, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_subject_is_translated, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypeRpsBlast, eBlastTypeRpsTblastn};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo, b_search_context_info, blast_get_one_query_structs, blast_query_info_free, blast_query_info_new, context_offsets_to_offset_array, offset_array_to_context_offsets};
use crate::algo::blast::core::blast_rps::BlastRPSInfo;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_EOF, BLAST_SEQSRC_ERROR, BlastSeqSrc, BlastSeqSrcGetSeqArg, blast_seq_src_get_avg_seq_len, blast_seq_src_get_num_seqs, blast_seq_src_get_sequence, blast_seq_src_get_tot_len, blast_seq_src_iterator_free, blast_seq_src_iterator_new_ex, blast_seq_src_iterator_next, blast_seq_src_release_sequence};
use crate::algo::blast::core::blast_seqsrc_impl::BlastSeqSrcIterator;
use crate::algo::blast::core::blast_setup::{blast_gap_align_set_up, blast_one_subject_update_parameters};
use crate::algo::blast::core::blast_stat::BlastScoreBlk;
use crate::algo::blast::core::blast_sw::blast_smith_waterman_get_gapped_score;
use crate::algo::blast::core::blast_traceback::{blast_compute_traceback, rps_psi_matrix_attach, rps_psi_matrix_detach};
use crate::algo::blast::core::blast_util::{blast_context_to_frame, blast_get_all_translations, blast_sequence_blk_free};
use crate::algo::blast::core::gencode_singleton::gen_code_singleton_find;
use crate::algo::blast::core::jumper::do_anchored_search;
use crate::algo::blast::core::link_hsps::blast_link_hsps;
use crate::algo::blast::core::lookup_wrap::{LookupTableWrap, get_offset_array_size};
use crate::algo::blast::core::mb_indexed_lookup::{LAST_VOL_IDX_INIT, T_MB_IdbCheckOid, T_MB_IdxEndSearchIndication, eNoResults};
use crate::algo::blast::core::na_ungapped::{MapperWordHits, blast_choose_na_extend, blast_na_word_finder, jumper_na_word_finder, mapper_word_hits_free, mapper_word_hits_new, mb_indexed_word_finder, short_read_indexed_word_finder};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, INT4_MIN, MAX, TRUE};
use crate::algo::blast::core::pattern::{PHI_MAX_HIT, SPHIPatternSearchBlk};
use crate::algo::blast::core::phi_extend::phi_blast_word_finder;
use crate::algo::blast::core::phi_gapalign::phi_get_gapped_score;

// ===== include/algo/blast/core/blast_engine.h =====

/// Gapped extension function pointer type
pub type BlastGetGappedScoreType = Option<unsafe extern "C-unwind" fn(EBlastProgramType, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut BLAST_SequenceBlk, *mut BlastGapAlignStruct, *const BlastScoringParameters, *const BlastExtensionParameters, *const BlastHitSavingParameters, *const BlastInitialWordParameters, *mut BlastInitHitList, *mut *mut BlastHSPList, *mut BlastGappedStats, *mut Boolean) -> i16>;

/// Word finder function pointer type
pub type BlastWordFinderType = Option<unsafe extern "C-unwind" fn(*mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut LookupTableWrap, *mut *mut i32, *const BlastInitialWordParameters, *mut Blast_ExtendWord, *mut BlastOffsetPair, i32, *mut BlastInitHitList, *mut BlastUngappedStats) -> i16>;

/// Short read mapper function pointer type
pub type JumperGappedType = Option<unsafe extern "C-unwind" fn(*mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut LookupTableWrap, *const BlastInitialWordParameters, *const BlastScoringParameters, *const BlastHitSavingParameters, *mut BlastOffsetPair, *mut MapperWordHits, i32, *mut BlastGapAlignStruct, *mut BlastInitHitList, *mut *mut BlastHSPList, *mut BlastUngappedStats, *mut BlastGappedStats) -> i16>;

// ===== src/algo/blast/core/blast_engine.c =====

pub const kBlastMajorVersion: i32 = 2;

pub const kBlastMinorVersion: i32 = 17;

pub const kBlastPatchVersion: i32 = 0;

/// Structure to be passed to s_BlastSearchEngineCore, containing pointers
/// to various preallocated structures and arrays.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCoreAuxStruct {
    /// Structure for keeping track of diagonal
    /// information for initial word matches
    pub ewp: *mut Blast_ExtendWord,
    /// Word finder function pointer
    pub word_finder: BlastWordFinderType,
    /// Gapped extension function
    /// pointer
    pub get_gapped_score: BlastGetGappedScoreType,
    /// Word finder and gapped extension
    /// for mapping short reads
    pub jumper_gapped: JumperGappedType,
    /// Placeholder for HSPs after
    /// ungapped extension
    pub init_hitlist: *mut BlastInitHitList,
    /// Array of offset pairs for initial seeds.
    pub offset_pairs: *mut BlastOffsetPair,
    pub mapper_wordhits: *mut MapperWordHits,
    /// Placeholder for translated subject
    /// sequences
    pub translation_buffer: *mut u8,
    /// Translation table for forward strand
    pub translation_table: *mut u8,
    /// Translation table for reverse
    /// strand
    pub translation_table_rc: *mut u8,
}

/// Deallocates all memory in BlastCoreAuxStruct
pub unsafe extern "C-unwind" fn s_blast_core_aux_struct_free(
    mut aux_struct: *mut BlastCoreAuxStruct,
) -> *mut BlastCoreAuxStruct {
    blast_extend_word_free((*aux_struct).ewp);
    blast_init_hit_list_free((*aux_struct).init_hitlist);
    sfree!((*aux_struct).offset_pairs);
    mapper_word_hits_free((*aux_struct).mapper_wordhits);

    sfree!(aux_struct);
    null_mut()
}

/// Structure used for subject sequence split
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectSplitStruct {
    /// backup of original sequence
    pub sequence: *mut u8,
    /// full sequence range
    pub full_range: SSeqRange,
    /// backup of original sequence range
    pub seq_ranges: *mut SSeqRange,
    /// backup of original number of items in seq_ranges
    pub num_seq_ranges: i32,
    /// number of seq_range allocated for subject
    pub allocated: i32,
    /// sequence ranges for hard masking
    pub hard_ranges: *mut SSeqRange,
    /// number of hard masking ranges
    pub num_hard_ranges: i32,
    /// the current hard masking range index
    pub hm_index: i32,
    /// sequence ranges for soft masking
    pub soft_ranges: *mut SSeqRange,
    /// number of soft masking ranges
    pub num_soft_ranges: i32,
    /// the current soft masking range index
    pub sm_index: i32,
    /// the offset of current chunk
    pub offset: i32,
    /// the offset of next chunk
    pub next: i32,
}

pub unsafe extern "C-unwind" fn s_backup_subject(subject: *mut BLAST_SequenceBlk, backup: *mut SubjectSplitStruct) {
    if !(*backup).sequence.is_null() {
        return;
    }

    (*backup).sequence = (*subject).sequence;
    (*backup).full_range.left = 0;
    (*backup).full_range.right = (*subject).length;

    (*backup).seq_ranges = (*subject).seq_ranges;
    (*backup).num_seq_ranges = (*subject).num_seq_ranges as i32;
    (*backup).allocated = 0;

    (*backup).hard_ranges = &raw mut (*backup).full_range;
    (*backup).num_hard_ranges = 1;
    (*backup).hm_index = 0;

    (*backup).soft_ranges = &raw mut (*backup).full_range;
    (*backup).num_soft_ranges = 1;
    (*backup).sm_index = 0;

    if (*subject).mask_type == eSoftSubjMasking {
        debug_assert!(!(*backup).seq_ranges.is_null());
        debug_assert!((*backup).num_seq_ranges >= 1);
        (*backup).soft_ranges = (*backup).seq_ranges;
        (*backup).num_soft_ranges = (*backup).num_seq_ranges;
    } else if (*subject).mask_type == eHardSubjMasking {
        debug_assert!(!(*backup).seq_ranges.is_null());
        debug_assert!((*backup).num_seq_ranges >= 1);
        (*backup).hard_ranges = (*backup).seq_ranges;
        (*backup).num_hard_ranges = (*backup).num_seq_ranges;
    }

    (*backup).offset = (*(*backup).hard_ranges.add(0)).left;
    (*backup).next = (*backup).offset;
    (*subject).chunk = -1;
}

pub unsafe extern "C-unwind" fn s_allocate_seq_range(
    subject: *mut BLAST_SequenceBlk,
    backup: *mut SubjectSplitStruct,
    num_seq_ranges: i32,
) {
    debug_assert!(num_seq_ranges >= 1);
    (*subject).num_seq_ranges = num_seq_ranges as u32;
    if (*backup).allocated >= num_seq_ranges {
        return;
    }
    if (*backup).allocated != 0 {
        sfree!((*subject).seq_ranges);
    }

    (*backup).allocated = num_seq_ranges;
    (*subject).seq_ranges = calloc((*backup).allocated as usize, size_of::<SSeqRange>()).cast();
}

pub unsafe extern "C-unwind" fn s_restore_subject(subject: *mut BLAST_SequenceBlk, backup: *mut SubjectSplitStruct) {
    if (*backup).sequence.is_null() {
        return;
    }

    (*subject).sequence = (*backup).sequence;
    (*subject).length = (*backup).full_range.right;

    if (*backup).allocated != 0 {
        sfree!((*subject).seq_ranges);
    }
    (*subject).seq_ranges = (*backup).seq_ranges;
    (*subject).num_seq_ranges = (*backup).num_seq_ranges as u32;

    (*backup).sequence = null_mut();
}

pub const SUBJECT_SPLIT_DONE: i16 = 0;

pub const SUBJECT_SPLIT_OK: i16 = 1;

pub const SUBJECT_SPLIT_NO_RANGE: i16 = 2;

pub unsafe extern "C-unwind" fn s_get_next_subject_chunk(
    subject: *mut BLAST_SequenceBlk,
    backup: *mut SubjectSplitStruct,
    is_nucleotide: Boolean,
    chunk_overlap: i32,
) -> i16 {
    let mut start: i32;
    let mut len: i32;
    let mut i: i32;
    let residual: i32;
    let dbseq_chunk_overlap: i32;

    if chunk_overlap > 0 {
        dbseq_chunk_overlap = chunk_overlap;
    } else {
        dbseq_chunk_overlap = DBSEQ_CHUNK_OVERLAP;
    }

    debug_assert!(!subject.is_null());
    debug_assert!(!backup.is_null());

    if (*backup).next >= (*backup).full_range.right {
        return SUBJECT_SPLIT_DONE;
    }

    residual = if is_nucleotide != 0 { (*backup).next % COMPRESSION_RATIO } else { 0 };
    (*backup).offset = (*backup).next - residual;
    (*subject).sequence = (*backup).sequence.offset(
        (if is_nucleotide != 0 { (*backup).offset / COMPRESSION_RATIO } else { (*backup).offset }) as isize,
    );

    if (*backup).offset + MAX_DBSEQ_LEN < (*(*backup).hard_ranges.offset((*backup).hm_index as isize)).right {
        (*subject).length = MAX_DBSEQ_LEN;
        (*backup).next = (*backup).offset + MAX_DBSEQ_LEN - dbseq_chunk_overlap;
    } else {
        (*subject).length =
            (*(*backup).hard_ranges.offset((*backup).hm_index as isize)).right - (*backup).offset;
        (*backup).hm_index += 1;
        (*backup).next = if (*backup).hm_index < (*backup).num_hard_ranges {
            (*(*backup).hard_ranges.offset((*backup).hm_index as isize)).left
        } else {
            (*backup).full_range.right
        };
    }

    (*subject).chunk += 1;

    /* if no chunking is performed */
    if (*backup).offset == 0 && residual == 0 && (*backup).next == (*backup).full_range.right {
        (*subject).seq_ranges = (*backup).soft_ranges;
        (*subject).num_seq_ranges = (*backup).num_soft_ranges as u32;
        return SUBJECT_SPLIT_OK;
    }

    /* if soft masking is off */
    if (*subject).mask_type != eSoftSubjMasking {
        s_allocate_seq_range(subject, backup, 1);
        (*(*subject).seq_ranges.add(0)).left = residual;
        (*(*subject).seq_ranges.add(0)).right = (*subject).length;
        return SUBJECT_SPLIT_OK;
    }

    /* soft masking is on, sequence is chunked, must re-allocate and adjust */
    debug_assert!(residual == 0);
    start = (*backup).offset;
    len = start + (*subject).length;
    i = (*backup).sm_index;

    while (*(*backup).soft_ranges.offset(i as isize)).right < start {
        i += 1;
    }
    start = i;

    while i < (*backup).num_soft_ranges && (*(*backup).soft_ranges.offset(i as isize)).left < len {
        i += 1;
    }
    len = i - start;
    (*backup).sm_index = i - 1;

    debug_assert!(len >= 0);
    debug_assert!((*backup).sm_index >= 0);

    if len == 0 {
        return SUBJECT_SPLIT_NO_RANGE;
    }

    s_allocate_seq_range(subject, backup, len);

    i = 0;
    while i < len {
        (*(*subject).seq_ranges.offset(i as isize)).left =
            (*(*backup).soft_ranges.offset((i + start) as isize)).left - (*backup).offset;
        (*(*subject).seq_ranges.offset(i as isize)).right =
            (*(*backup).soft_ranges.offset((i + start) as isize)).right - (*backup).offset;
        i += 1;
    }

    if (*(*subject).seq_ranges.add(0)).left < 0 {
        (*(*subject).seq_ranges.add(0)).left = 0;
    }
    if (*(*subject).seq_ranges.offset((len - 1) as isize)).right > (*subject).length {
        (*(*subject).seq_ranges.offset((len - 1) as isize)).right = (*subject).length;
    }

    SUBJECT_SPLIT_OK
}

/// Adjust HSP coordinates for out-of-frame gapped extension.
/// @param program One of blastx or tblastn [in]
/// @param init_hitlist List of hits after ungapped extension [in]
/// @param query_info Query information containing context offsets;
///                   needed for blastx only [in]
/// @param subject_frame Frame of the subject sequence; tblastn only [in]
/// @param subject_length Length of the original nucleotide subject sequence;
///                       tblastn only [in]
/// @param offset Shift in the subject sequence protein coordinates [in]
pub unsafe extern "C-unwind" fn s_translate_hs_ps_to_dnap_coord(
    program: EBlastProgramType,
    init_hitlist: *mut BlastInitHitList,
    query_info: *const BlastQueryInfo,
    subject_frame: i16,
    subject_length: i32,
    offset: i32,
) {
    let mut init_hsp: *mut BlastInitHSP = null_mut();
    let mut index: i32 = 0;

    index = 0;
    while index < (*init_hitlist).total {
        let contexts: *mut BlastContextInfo = (*query_info).contexts;
        init_hsp = (*init_hitlist).init_hsp_array.offset(index as isize);

        if program == eBlastTypeBlastx {
            let mut context_idx: i32 = 0; /* Index of this HSP's context */
            /* Index of this frame within set of
            frames with same query and sign */
            let mut frame_idx: i32 = 0;
            let mut init_frame_idx: i32 = 0; /* First frame of this query */
            let mut frame_pos: i32 = 0; /* Start of this frame in DNA */

            /* Find context containing this HSP */
            context_idx = b_search_context_info((*init_hsp).offsets.qs_offsets.q_off as i32, query_info);

            frame_idx = context_idx % CODON_LENGTH;
            init_frame_idx = context_idx - frame_idx;

            frame_pos = (*contexts.offset(init_frame_idx as isize)).query_offset + frame_idx;

            (*init_hsp).offsets.qs_offsets.q_off = ((*init_hsp).offsets.qs_offsets.q_off
                - (*contexts.offset(context_idx as isize)).query_offset as u32)
                * CODON_LENGTH as u32
                + frame_pos as u32;

            (*(*init_hsp).ungapped_data).q_start = ((*(*init_hsp).ungapped_data).q_start
                - (*contexts.offset(context_idx as isize)).query_offset)
                * CODON_LENGTH
                + frame_pos;
        } else {
            (*init_hsp).offsets.qs_offsets.s_off += offset as u32;
            (*(*init_hsp).ungapped_data).s_start += offset;
            if subject_frame > 0 {
                (*init_hsp).offsets.qs_offsets.s_off =
                    (*init_hsp).offsets.qs_offsets.s_off * CODON_LENGTH as u32 + subject_frame as u32 - 1;
                (*(*init_hsp).ungapped_data).s_start =
                    (*(*init_hsp).ungapped_data).s_start * CODON_LENGTH + subject_frame as i32 - 1;
            } else {
                (*init_hsp).offsets.qs_offsets.s_off =
                    ((*init_hsp).offsets.qs_offsets.s_off * CODON_LENGTH as u32 + subject_length as u32)
                        .wrapping_sub(subject_frame as u32);
                (*(*init_hsp).ungapped_data).s_start = (*(*init_hsp).ungapped_data).s_start * CODON_LENGTH
                    + subject_length
                    - subject_frame as i32;
            }
        }
        index += 1;
    }
    blast_init_hit_list_sort_by_score(init_hitlist);
}

/// Set up context offsets for the auxiliary BlastQueryInfo structure that is
/// created for the concatenated database in RPS BLAST search. Calls the public
/// function OffsetArrayToContextOffsets with a blastp program, because subjects
/// are protein sequences. This guarantees that all frames are set to 0.
/// @param info The preallocated structure [in] [out]
/// @param new_offsets The array context offsets to fill [in]
pub unsafe extern "C-unwind" fn s_rps_offset_array_to_context_offsets(
    info: *mut BlastQueryInfo,
    new_offsets: *mut i32,
) {
    let k_program: EBlastProgramType = eBlastTypeBlastp;
    offset_array_to_context_offsets(info, new_offsets, k_program);
}

/// Searches only one context of a database sequence, but does all chunks if it is split.
/// @param program_number BLAST program type [in]
/// @param query Query sequence structure [in]
/// @param query_info Query information [in]
/// @param subject Subject sequence structure [in]
/// @param orig_length original length of query before translation [in]
/// @param lookup Lookup table [in]
/// @param gap_align Structure for gapped alignment information [in]
/// @param score_params Scoring parameters [in]
/// @param word_params Initial word finding and ungapped extension
///                    parameters [in]
/// @param ext_params Gapped extension parameters [in]
/// @param hit_params Hit saving parameters [in]
/// @param diagnostics Hit counts and other diagnostics [in] [out]
/// @param aux_struct Structure containing different auxiliary data and memory
///                   for the preliminary stage of the BLAST search [in]
/// @param hsp_list_out_ptr List of HSPs found for a given subject sequence [out]
/// @param interrupt_search function callback to allow interruption of BLAST
///                   search [in, optional]
/// @param progress_info contains information about the progress of the current
///                   BLAST search [in|out]
pub unsafe extern "C-unwind" fn s_blast_search_engine_one_context(
    program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    subject: *mut BLAST_SequenceBlk,
    orig_length: i32,
    lookup: *mut LookupTableWrap,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    word_params: *const BlastInitialWordParameters,
    ext_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    diagnostics: *mut BlastDiagnostics,
    aux_struct: *mut BlastCoreAuxStruct,
    hsp_list_out_ptr: *mut *mut BlastHSPList,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut status: i16 = 0; /* return value */
    let mut combined_hsp_list: *mut BlastHSPList = null_mut();
    let mut hsp_list: *mut BlastHSPList = null_mut();
    let init_hitlist: *mut BlastInitHitList = (*aux_struct).init_hitlist;
    let score_options: *mut BlastScoringOptions = (*score_params).options;
    let mut ungapped_stats: *mut BlastUngappedStats = null_mut();
    let mut gapped_stats: *mut BlastGappedStats = null_mut();
    let matrix: *mut *mut i32 = if (*gap_align).position_based != 0 {
        (*(*(*(*gap_align).sbp).psi_matrix).pssm).data
    } else {
        (*(*(*gap_align).sbp).matrix).data
    };
    let k_translated_subject: Boolean = (blast_subject_is_translated(program_number) != 0
        || program_number == eBlastTypeRpsTblastn) as Boolean;
    let k_nucleotide: Boolean = blast_program_is_nucleotide(program_number);
    let k_hsp_num_max: i32 = blast_hsp_num_max((*score_options).gapped_calculation, (*hit_params).options);
    let k_scan_subject_offset_array_size: i32 = get_offset_array_size(lookup);
    let dbseq_chunk_overlap: i32;
    let mut overlap: i32;

    let mut backup: SubjectSplitStruct = core::mem::zeroed();
    backup.sequence = null_mut();

    /* increase overlap on db chunks for mapping to 1.5 times the longest
    query */
    if blast_program_is_mapping(program_number) != 0 && ((*query_info).max_length as i32) < 110 {
        dbseq_chunk_overlap = ((*query_info).max_length + (*query_info).max_length / 2) as i32;
    } else {
        dbseq_chunk_overlap = DBSEQ_CHUNK_OVERLAP;
    }

    if !diagnostics.is_null() {
        ungapped_stats = (*diagnostics).ungapped_stat;
        gapped_stats = (*diagnostics).gapped_stat;
    }

    s_backup_subject(subject, &raw mut backup);

    while TRUE != 0 {
        status = s_get_next_subject_chunk(subject, &raw mut backup, k_nucleotide, dbseq_chunk_overlap);

        if status == SUBJECT_SPLIT_DONE {
            break;
        }
        if status == SUBJECT_SPLIT_NO_RANGE {
            continue;
        }
        debug_assert!(status == SUBJECT_SPLIT_OK);
        debug_assert!((*subject).num_seq_ranges >= 1);
        debug_assert!(!(*subject).seq_ranges.is_null());

        /* Delete if not done in last loop iteration to prevent memory leak. */
        hsp_list = blast_hsp_list_free(hsp_list);

        blast_init_hit_list_reset(init_hitlist);

        if (*aux_struct).word_finder.is_some() {
            ((*aux_struct).word_finder.unwrap_unchecked())(
                subject,
                query,
                query_info,
                lookup,
                matrix,
                word_params,
                (*aux_struct).ewp,
                (*aux_struct).offset_pairs,
                k_scan_subject_offset_array_size,
                init_hitlist,
                ungapped_stats,
            );

            if (*init_hitlist).total == 0 {
                continue;
            }
        }

        if (*score_options).gapped_calculation != 0 {
            let mut prot_length: i32 = 0;
            if (*score_options).is_ooframe != 0 {
                /* Convert query offsets in all HSPs into the mixed-frame
                coordinates */
                s_translate_hs_ps_to_dnap_coord(
                    program_number,
                    init_hitlist,
                    query_info,
                    (*subject).frame,
                    orig_length,
                    backup.offset,
                );
                if k_translated_subject != 0 {
                    prot_length = (*subject).length;
                    (*subject).length = orig_length;
                }
            }
            /* NB: If queries are concatenated, HSP offsets must be adjusted
             * inside the following function call, so coordinates are
             * relative to the individual contexts (i.e. queries, strands or
             * frames). Contexts should also be filled in HSPs when they
             * are saved.
             */
            /* fence_hit is null, since this is only for prelim stage. */
            if (*aux_struct).get_gapped_score.is_some() {
                status = ((*aux_struct).get_gapped_score.unwrap_unchecked())(
                    program_number,
                    query,
                    query_info,
                    subject,
                    gap_align,
                    score_params,
                    ext_params,
                    hit_params,
                    word_params,
                    init_hitlist,
                    &raw mut hsp_list,
                    gapped_stats,
                    null_mut(),
                );
            } else if (*aux_struct).jumper_gapped.is_some() {
                status = ((*aux_struct).jumper_gapped.unwrap_unchecked())(
                    subject,
                    query,
                    query_info,
                    lookup,
                    word_params,
                    score_params,
                    hit_params,
                    (*aux_struct).offset_pairs,
                    (*aux_struct).mapper_wordhits,
                    k_scan_subject_offset_array_size,
                    gap_align,
                    init_hitlist,
                    &raw mut hsp_list,
                    ungapped_stats,
                    gapped_stats,
                );
            }
            if status != 0 {
                break;
            }

            /* No need to do this for short reads */
            if (*aux_struct).get_gapped_score.is_some() {
                /* Removes redundant HSPs. */
                blast_hsp_list_purge_hs_ps_with_common_endpoints(program_number, hsp_list, TRUE);
                /* For nucleotide search, if match score is = 2, the odd scores
                are rounded down to the nearest even number. */
            }

            blast_hsp_list_sort_by_score(hsp_list);

            if (*score_options).is_ooframe != 0 && k_translated_subject != 0 {
                (*subject).length = prot_length;
            }
        } else {
            blast_get_ungapped_hsp_list(
                init_hitlist,
                query_info,
                subject,
                (*hit_params).options,
                &raw mut hsp_list,
            );
        }

        if (*hsp_list).hspcnt == 0 {
            continue;
        }

        /* The subject ordinal id is not yet filled in this HSP list */
        (*hsp_list).oid = (*subject).oid;

        /* check for interrupt */
        if interrupt_search.is_some() && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE {
            combined_hsp_list = blast_hsp_list_free(combined_hsp_list);
            blast_init_hit_list_reset(init_hitlist);
            status = BLASTERR_INTERRUPTED as i16;
            break;
        }

        blast_hsp_list_adjust_offsets(hsp_list, backup.offset);
        overlap = if backup.offset == (*backup.hard_ranges.offset(backup.hm_index as isize)).left {
            0
        } else {
            dbseq_chunk_overlap
        };
        status = blast_hsp_lists_merge(
            &raw mut hsp_list,
            &raw mut combined_hsp_list,
            k_hsp_num_max,
            &raw mut backup.offset,
            INT4_MIN,
            overlap,
            (*score_options).gapped_calculation,
            blast_program_is_mapping(program_number),
        );

        if !(*(*hit_params).options).hsp_filt_opt.is_null()
            && !(*(*(*hit_params).options).hsp_filt_opt).subject_besthit_opts.is_null()
        {
            blast_hsp_list_subject_best_hit(
                program_number,
                (*(*(*hit_params).options).hsp_filt_opt).subject_besthit_opts,
                query_info,
                combined_hsp_list,
            );
        }
    } /* End loop on chunks of subject sequence */

    s_restore_subject(subject, &raw mut backup);

    hsp_list = blast_hsp_list_free(hsp_list); /* In case this was not freed in above loop. */

    *hsp_list_out_ptr = combined_hsp_list;

    status
}

/// Clean up function for s_BlastSearchEngineCore
/// @param program_number BLAST program type [in]
/// @param query_info Query information structure local to
/// s_BlastSearchEngineCore, which may or may not be deallocated [in]
/// @param query_info_in Query information [in]
/// @param translation_buffer buffer containing translated sequence data [in]
/// @param frame_offsets_a FIXME
pub unsafe extern "C-unwind" fn s_blast_search_engine_core_clean_up(
    program_number: EBlastProgramType,
    query_info: *mut BlastQueryInfo,
    query_info_in: *const BlastQueryInfo,
    mut translation_buffer: *mut u8,
    mut frame_offsets_a: *mut u32,
) {
    /* Free the local query info structure when needed (in RPS BLAST). */
    if query_info != query_info_in.cast_mut() {
        blast_query_info_free(query_info);
    }

    /* Free translation buffer and frame offsets, except for RPS tblastn,
     * where they are taken from different structures, and hence shouldn't
     * be freed here.
     */
    if program_number != eBlastTypeRpsTblastn {
        if !translation_buffer.is_null() {
            sfree!(translation_buffer);
        }
    }

    if !frame_offsets_a.is_null() {
        sfree!(frame_offsets_a);
    }
}

/// Discard the HSPs above the prelim e-value threshold from the HSP list
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param hit_params Parameters block containing the prelim e-value [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_list_reap_by_prelim_evalue(
    hsp_list: *mut BlastHSPList,
    hit_params: *const BlastHitSavingParameters,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let mut hsp_cnt: i32 = 0;
    let mut index: i32;
    let cutoff: f64;

    if hsp_list.is_null() {
        return 0;
    }

    cutoff = (*hit_params).prelim_evalue;

    hsp_array = (*hsp_list).hsp_array;
    index = 0;
    while index < (*hsp_list).hspcnt {
        hsp = *hsp_array.offset(index as isize);

        debug_assert!(!hsp.is_null());

        if (*hsp).evalue > cutoff {
            *hsp_array.offset(index as isize) = blast_hsp_free(*hsp_array.offset(index as isize));
        } else {
            if index > hsp_cnt {
                *hsp_array.offset(hsp_cnt as isize) = *hsp_array.offset(index as isize);
            }
            hsp_cnt += 1;
        }
        index += 1;
    }

    (*hsp_list).hspcnt = hsp_cnt;

    0
}

/// The core of the BLAST search: comparison between the (concatenated)
/// query against one subject sequence. Translation of the subject sequence
/// into 6 frames is done inside, if necessary. If subject sequence is
/// too long, it can be split into several chunks.
/// @param program_number BLAST program type [in]
/// @param query Query sequence structure [in]
/// @param query_info_in Query information [in]
/// @param subject Subject sequence structure [in]
/// @param lookup Lookup table [in]
/// @param gap_align Structure for gapped alignment information [in]
/// @param score_params Scoring parameters [in]
/// @param word_params Initial word finding and ungapped extension
///                    parameters [in]
/// @param ext_params Gapped extension parameters [in]
/// @param hit_params Hit saving parameters [in]
/// @param db_options Database options [in]
/// @param diagnostics Hit counts and other diagnostics [in] [out]
/// @param aux_struct Structure containing different auxiliary data and memory
///                   for the preliminary stage of the BLAST search [in]
/// @param hsp_list_out_ptr List of HSPs found for a given subject sequence [in]
/// @param interrupt_search function callback to allow interruption of BLAST
///                   search [in, optional]
/// @param progress_info contains information about the progress of the current
///                   BLAST search [in|out]
pub unsafe extern "C-unwind" fn s_blast_search_engine_core(
    program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info_in: *mut BlastQueryInfo,
    subject: *mut BLAST_SequenceBlk,
    lookup: *mut LookupTableWrap,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    word_params: *const BlastInitialWordParameters,
    ext_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
    _db_options: *const BlastDatabaseOptions,
    diagnostics: *mut BlastDiagnostics,
    aux_struct: *mut BlastCoreAuxStruct,
    hsp_list_out_ptr: *mut *mut BlastHSPList,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut hsp_list_out: *mut BlastHSPList = null_mut();
    let mut translation_buffer: *mut u8 = null_mut();
    let mut frame_offsets: *mut u32 = null_mut();
    let mut frame_offsets_a: *mut u32 = null_mut(); /* Will be freed if non-null */
    let hit_options: *mut BlastHitSavingOptions = (*hit_params).options;
    let score_options: *mut BlastScoringOptions = (*score_params).options;
    let mut status: i16 = 0;
    let mut context: u32;
    let mut first_context: u32;
    let mut last_context: u32;
    let mut query_info: *mut BlastQueryInfo = query_info_in;
    let orig_length: i32 = (*subject).length;
    let mut stat_length: i32 = (*subject).length;
    // To support rmblastn -RMH-
    let sbp: *mut BlastScoreBlk = (*gap_align).sbp;

    let k_translated_subject: Boolean = (blast_subject_is_translated(program_number) != 0
        || program_number == eBlastTypeRpsTblastn) as Boolean;
    let k_nucleotide: Boolean = blast_program_is_nucleotide(program_number);
    let k_hsp_num_max: i32 = blast_hsp_num_max((*score_options).gapped_calculation, hit_options);
    let mut is_rps: Boolean = FALSE;
    let mut backup: SubjectSplitStruct = core::mem::zeroed();

    if blast_program_is_rps_blast(program_number) != 0 {
        is_rps = TRUE;
    }

    backup.sequence = null_mut();

    *hsp_list_out_ptr = null_mut();

    if k_translated_subject != 0 {
        s_backup_subject(subject, &raw mut backup);
        if (*subject).mask_type != eNoSubjMasking {
            s_allocate_seq_range(subject, &raw mut backup, backup.num_seq_ranges);
        } else {
            (*subject).num_seq_ranges = 0;
            (*subject).seq_ranges = null_mut();
        }

        first_context = 0;
        last_context = 5;
        if (*score_options).is_ooframe != 0 {
            blast_get_all_translations(
                backup.sequence,
                eBlastEncodingNcbi2na,
                backup.full_range.right,
                (*subject).gen_code_string,
                &raw mut translation_buffer,
                &raw mut frame_offsets,
                &raw mut (*subject).oof_sequence,
            );
            (*subject).oof_sequence_allocated = TRUE;
            frame_offsets_a = frame_offsets;
        } else if program_number == eBlastTypeRpsTblastn {
            /* For RPS tblastn, subject is actually query, which has already
            been translated during the setup stage. */
            translation_buffer = backup.sequence.sub(1);
            frame_offsets = context_offsets_to_offset_array(query_info_in).cast();
            frame_offsets_a = frame_offsets;
        } else {
            blast_get_all_translations(
                backup.sequence,
                eBlastEncodingNcbi2na,
                backup.full_range.right,
                (*subject).gen_code_string,
                &raw mut translation_buffer,
                &raw mut frame_offsets,
                null_mut(),
            );
            frame_offsets_a = frame_offsets;
            /* The following limits the search to plus or minus strand if desired. */
            if (*subject).subject_strand == 1 {
                first_context = 0;
                last_context = 2;
            } else if (*subject).subject_strand == 2 {
                first_context = 3;
                last_context = 5;
            }
        }
    } else if k_nucleotide != 0 {
        first_context = 1;
        last_context = 1;
    } else {
        first_context = 0;
        last_context = 0;
    }

    /* Substitute query info by concatenated database info for RPS BLAST search */
    if is_rps != 0 {
        let lut: *mut BlastRPSLookupTable = (*lookup).lut.cast();
        query_info = blast_query_info_new(eBlastTypeRpsBlast, (*lut).num_profiles);
        /* Since this will really be "subject info", not "query info",
        pass program argument such that all frames will be set to 0. */
        s_rps_offset_array_to_context_offsets(query_info, (*lut).rps_seq_offsets);
    }

    /* Loop over frames of the subject sequence */
    context = first_context;
    while context <= last_context {
        let mut hsp_list_for_chunks: *mut BlastHSPList = null_mut();

        if k_translated_subject != 0 {
            let mut i: u32;
            (*subject).frame = blast_context_to_frame(eBlastTypeBlastx, context) as i16;
            (*subject).sequence =
                translation_buffer.add(*frame_offsets.add(context as usize) as usize).add(1);
            (*subject).length = (*frame_offsets.add((context + 1) as usize)
                - *frame_offsets.add(context as usize)
                - 1) as i32;
            if (*subject).length > 0 {
                stat_length = (*subject).length;
            }

            /* perform per-context mask translation */
            if context == 0 {
                /* first positive context */
                i = 0;
                while i < (*subject).num_seq_ranges {
                    (*(*subject).seq_ranges.add(i as usize)).left =
                        (*backup.seq_ranges.add(i as usize)).left / CODON_LENGTH;
                    (*(*subject).seq_ranges.add(i as usize)).right =
                        (*backup.seq_ranges.add(i as usize)).right / CODON_LENGTH;
                    i += 1;
                }
            } else if context == 3 {
                /* first negative context */
                i = 0;
                while i < (*subject).num_seq_ranges {
                    (*(*subject).seq_ranges.add(((*subject).num_seq_ranges - i - 1) as usize)).left =
                        (*subject).length - (*backup.seq_ranges.add(i as usize)).right / CODON_LENGTH;
                    (*(*subject).seq_ranges.add(((*subject).num_seq_ranges - i - 1) as usize)).right =
                        (*subject).length - (*backup.seq_ranges.add(i as usize)).left / CODON_LENGTH;
                    i += 1;
                }
            }
        } else {
            (*subject).frame = context as i16;
        }

        status = s_blast_search_engine_one_context(
            program_number,
            query,
            query_info,
            subject,
            orig_length,
            lookup,
            gap_align,
            score_params,
            word_params,
            ext_params,
            hit_params,
            diagnostics,
            aux_struct,
            &raw mut hsp_list_for_chunks,
            interrupt_search,
            progress_info,
        );
        if status != 0 {
            break;
        }

        if blast_hsp_list_append(&raw mut hsp_list_for_chunks, &raw mut hsp_list_out, k_hsp_num_max) != 0 {
            status = 1;
            break;
        }

        /* if searching was interrupted, delete accumulated results
        but continue execution so temporary structures get freed */
        if interrupt_search.is_some() && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE {
            status = BLASTERR_INTERRUPTED as i16;
            break;
        }
        context += 1;
    } /* End loop on frames */

    /* restore mask ranges  */
    if k_translated_subject != 0 {
        s_restore_subject(subject, &raw mut backup);
    }

    if status != 0 {
        hsp_list_out = blast_hsp_list_free(hsp_list_out);
        s_blast_search_engine_core_clean_up(
            program_number,
            query_info,
            query_info_in,
            translation_buffer,
            frame_offsets_a,
        );
        return status;
    }

    if !(*hit_params).link_hsp_params.is_null() {
        status = blast_link_hsps(
            program_number,
            hsp_list_out,
            query_info,
            (*subject).length,
            (*gap_align).sbp,
            (*hit_params).link_hsp_params,
            (*score_options).gapped_calculation,
        );
    } else if blast_program_is_phi_blast(program_number) == 0
        && !(is_rps != 0 && (*sbp).gbp.is_null())
        && program_number != eBlastTypeMapping
    {
        /* do not calculate E-values for mapping */
        /* Calculate e-values for all HSPs. Skip this step
        for PHI or RPS with old FSC, since calculating the E values
        requires precomputation that has not been done yet */
        let mut scale_factor: f64 = 1.0;
        if is_rps != 0 {
            scale_factor = (*score_params).scale_factor;
        }
        blast_hsp_list_get_evalues(
            program_number,
            query_info,
            stat_length,
            hsp_list_out,
            (*score_options).gapped_calculation,
            is_rps,
            (*gap_align).sbp,
            0.0,
            scale_factor,
        );
    }

    /* Use score threshold rather than evalue if
     * matrix_only_scoring is used.  -RMH-
     */
    if (*sbp).matrix_only_scoring != 0 {
        status = blast_hsp_list_reap_by_raw_score(hsp_list_out, hit_options);
    } else {
        /* Discard HSPs that don't pass the e-value test. */
        status = s_blast_hsp_list_reap_by_prelim_evalue(hsp_list_out, hit_params);
    }

    /* If there are no HSPs left, destroy the HSP list too. */
    if !hsp_list_out.is_null() && (*hsp_list_out).hspcnt == 0 {
        hsp_list_out = blast_hsp_list_free(hsp_list_out);
        *hsp_list_out_ptr = hsp_list_out;
    }

    if !diagnostics.is_null()
        && !(*diagnostics).gapped_stat.is_null()
        && !hsp_list_out.is_null()
        && (*hsp_list_out).hspcnt > 0
    {
        let gapped_stats: *mut BlastGappedStats = (*diagnostics).gapped_stat;
        (*gapped_stats).num_seqs_passed += 1;
        (*gapped_stats).good_extensions += (*hsp_list_out).hspcnt;
    }

    s_blast_search_engine_core_clean_up(
        program_number,
        query_info,
        query_info_in,
        translation_buffer,
        frame_offsets_a,
    );

    *hsp_list_out_ptr = hsp_list_out;

    status
}

/// Fills the output information about the cutoffs uses in a BLAST search.
/// @param return_cutoffs Structure for saving cutoffs information [in] [out]
/// @param score_params Scoring parameters, containing the scaling factor [in]
/// @param word_params Initial word parameters [in]
/// @param ext_params Gapped extension parameters [in]
/// @param hit_params Hit saving parameters [in]
pub unsafe extern "C-unwind" fn s_fill_return_cutoffs_info(
    return_cutoffs: *mut BlastRawCutoffs,
    score_params: *const BlastScoringParameters,
    word_params: *const BlastInitialWordParameters,
    ext_params: *const BlastExtensionParameters,
    hit_params: *const BlastHitSavingParameters,
) -> i16 {
    /* since the cutoff score here will be used for display
    purposes, strip out any internal scaling of the scores

    If this was a multi-query search, use the least stringent
    cutoff and most generous dropoff value among all the
    possible sequences */
    let scale_factor: i32 = (*score_params).scale_factor as i32;

    if return_cutoffs.is_null() {
        return -1;
    }

    (*return_cutoffs).x_drop_ungapped = (*word_params).x_dropoff_max / scale_factor;
    (*return_cutoffs).x_drop_gap = (*ext_params).gap_x_dropoff / scale_factor;
    (*return_cutoffs).x_drop_gap_final = (*ext_params).gap_x_dropoff_final / scale_factor;
    (*return_cutoffs).ungapped_cutoff = (*word_params).cutoff_score_min / scale_factor;
    (*return_cutoffs).cutoff_score = (*hit_params).cutoff_score_min / scale_factor;

    0
}

/// Setup of the auxiliary BLAST structures;
/// also calculates internally used parameters from options.
/// @param seq_src Sequence source information, with callbacks to get
///             sequences, their lengths, etc. [in]
/// @param lookup_wrap Lookup table, already constructed. [in]
/// @param word_params Parameters for initial word finding and ungapped
///                    extension. [in]
/// @param ext_options options for gapped extension. [in]
/// @param hit_options options for saving hits. [in]
/// @param query The query sequence block [in]
/// @param aux_struct_ptr Placeholder joining various auxiliary memory
///                       structures [out]
pub unsafe extern "C-unwind" fn s_blast_set_up_aux_structures(
    seq_src: *const BlastSeqSrc,
    lookup_wrap: *mut LookupTableWrap,
    word_params: *const BlastInitialWordParameters,
    ext_options: *const BlastExtensionOptions,
    _hit_options: *const BlastHitSavingOptions,
    query: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
    aux_struct_ptr: *mut *mut BlastCoreAuxStruct,
) -> i16 {
    let mut status: i16 = 0;
    let aux_struct: *mut BlastCoreAuxStruct;
    let blastp: Boolean = ((*lookup_wrap).lut_type == eAaLookupTable
        || (*lookup_wrap).lut_type == eCompressedAaLookupTable) as Boolean;
    let rpsblast: Boolean = ((*lookup_wrap).lut_type == eRPSLookupTable) as Boolean;
    // Boolean indexed_mb_lookup = (lookup_wrap->lut_type == eIndexedMBLookupTable);
    let indexed_mb_lookup: Boolean = (!(*lookup_wrap).read_indexed_db.is_null()) as Boolean;
    let phi_lookup: Boolean = ((*lookup_wrap).lut_type == ePhiLookupTable
        || (*lookup_wrap).lut_type == ePhiNaLookupTable) as Boolean;
    let smith_waterman: Boolean = ((*ext_options).e_prelim_gap_ext == eSmithWatermanScoreOnly) as Boolean;

    let jumper: Boolean = ((*ext_options).e_prelim_gap_ext == eJumperWithTraceback) as Boolean;
    let mut offset_array_size: i32 = get_offset_array_size(lookup_wrap);

    if phi_lookup != 0 {
        offset_array_size = PHI_MAX_HIT;
    }
    debug_assert!(!seq_src.is_null());

    aux_struct = calloc(1, size_of::<BlastCoreAuxStruct>()).cast();
    *aux_struct_ptr = aux_struct;

    status = blast_extend_word_new((*query).length as u32, word_params, &raw mut (*aux_struct).ewp);
    if status != 0 {
        return status;
    }

    (*aux_struct).jumper_gapped = None;
    (*aux_struct).mapper_wordhits = null_mut();

    if smith_waterman != 0 {
        (*aux_struct).word_finder = None;
    /*
    } else if (indexed_mb_lookup) {
    aux_struct->WordFinder = MB_IndexedWordFinder;
    */
    } else if phi_lookup != 0 {
        (*aux_struct).word_finder = Some(phi_blast_word_finder);
    } else if blastp != 0 {
        blast_choose_protein_scan_subject(lookup_wrap);
        (*aux_struct).word_finder = Some(blast_aa_word_finder);
    } else if rpsblast != 0 {
        (*aux_struct).word_finder = Some(blast_rps_word_finder);
    } else {
        if (*lookup_wrap).lut_type != eIndexedMBLookupTable {
            blast_choose_nucleotide_scan_subject(lookup_wrap);
            blast_choose_na_extend(lookup_wrap);
        }

        if indexed_mb_lookup != 0 {
            (*aux_struct).word_finder = Some(mb_indexed_word_finder);
        } else {
            (*aux_struct).word_finder = Some(blast_na_word_finder);
        }

        if jumper != 0 {
            (*aux_struct).word_finder = None;
        }
    }

    (*aux_struct).offset_pairs = malloc(offset_array_size as usize * size_of::<BlastOffsetPair>()).cast();

    (*aux_struct).init_hitlist = blast_init_hit_list_new();
    /* Pick which gapped alignment algorithm to use. */
    if phi_lookup != 0 {
        (*aux_struct).get_gapped_score = Some(phi_get_gapped_score);
    } else if smith_waterman != 0 {
        (*aux_struct).get_gapped_score = Some(blast_smith_waterman_get_gapped_score);
    } else if jumper != 0 {
        (*aux_struct).get_gapped_score = None;

        /* Create several lists of word hits for mapper with large number of
        queries */
        if (*query_info).num_queries > 1000 {
            (*aux_struct).mapper_wordhits = mapper_word_hits_new(query, query_info);
        }

        if indexed_mb_lookup != 0 {
            (*aux_struct).jumper_gapped = Some(short_read_indexed_word_finder);
        } else {
            (*aux_struct).jumper_gapped = Some(jumper_na_word_finder);
        }
    } else {
        (*aux_struct).get_gapped_score = Some(blast_get_gapped_score);
    }

    status
}

/// Performs the preliminary stage of an RPS BLAST search, after all set up has
/// already been done.
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param query_info Additional query information [in]
/// @param seq_src Structure containing BLAST database [in]
/// @param score_params Hit scoring parameters [in]
/// @param lookup_wrap The lookup table, constructed earlier [in]
/// @param aux_struct Wrapper for auxiliary structures used in preliminary
///                   search [in]
/// @param word_params Parameters for processing initial word hits [in]
/// @param ext_params Parameters for the gapped extension [in]
/// @param gap_align Structure containing scoring block and memory allocated
///                  for gapped alignment. [in]
/// @param hit_params Parameters for saving the HSPs [in]
/// @param hsp_stream Placeholder for saving HSP lists [in]
/// @param diagnostics Return statistics containing numbers of hits on
///                    different stages of the search. Statistics saved only
///                    for the allocated parts of the structure. [in] [out]
/// @param interrupt_search function callback to allow interruption of BLAST
///                   search [in, optional]
/// @param progress_info contains information about the progress of the current
///                   BLAST search [in|out]
pub unsafe extern "C-unwind" fn s_rps_preliminary_search_engine(
    program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    score_params: *const BlastScoringParameters,
    lookup_wrap: *mut LookupTableWrap,
    aux_struct: *mut BlastCoreAuxStruct,
    word_params: *const BlastInitialWordParameters,
    ext_params: *const BlastExtensionParameters,
    gap_align: *mut BlastGapAlignStruct,
    hit_params: *const BlastHitSavingParameters,
    hsp_stream: *mut BlastHSPStream,
    diagnostics: *mut BlastDiagnostics,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut hsp_list: *mut BlastHSPList = null_mut();
    let mut status: i16 = 0;
    let dbsize: i64;
    let num_db_seqs: i32;
    let lookup: *mut BlastRPSLookupTable = (*lookup_wrap).lut.cast();
    let mut concat_db: BLAST_SequenceBlk = core::mem::zeroed();
    let mut one_query_info: *mut BlastQueryInfo = null_mut();
    let mut one_query: *mut BLAST_SequenceBlk = null_mut();
    let mut index: i32;

    if blast_program_is_rps_blast(program_number) == 0 {
        return -1;
    }

    /* modify scoring and gap alignment structures for
    use with RPS blast. */
    (*gap_align).position_based = TRUE;
    rps_psi_matrix_attach((*gap_align).sbp, (*lookup).rps_pssm, (*lookup).alphabet_size);

    /* determine the total number of residues in the db.
    This figure must also include one trailing NULL for
    each DB sequence */
    num_db_seqs = blast_seq_src_get_num_seqs(seq_src);
    dbsize = blast_seq_src_get_tot_len(seq_src) + num_db_seqs as i64;
    if dbsize > INT4_MAX as i64 {
        return -3;
    }

    /* Concatenate all of the DB sequences together, and pretend
    this is a large multiplexed sequence. Note that because the
    scoring is position-specific, the actual sequence data is
    not needed */
    memset((&raw mut concat_db).cast(), 0, size_of::<BLAST_SequenceBlk>()); /* fill in SequenceBlk */
    concat_db.length = dbsize as i32;

    /* Change the table of diagonals that will be used for the
    search; we need a diag table that can fit the entire
    concatenated DB */
    blast_extend_word_free((*aux_struct).ewp);
    blast_extend_word_new(concat_db.length as u32, word_params, &raw mut (*aux_struct).ewp);

    /* Run the search; the input query is what gets scanned
    and the concatenated DB is the sequence associated with
    the score matrix. This essentially means that 'query'
    and 'subject' have opposite conventions for the search.

    Note that while scores can be calculated for any alignment
    found, we have not set up any Karlin parameters or effective
    search space sizes for the concatenated DB. This means that
    E-values cannot be calculated after hits are found. */
    index = 0;
    while index < (*query_info).num_queries {
        /* Separate one query from the set: create an auxiliary query_info
        structure which refers to this single query. */
        if blast_get_one_query_structs(&raw mut one_query_info, &raw mut one_query, query_info, query, index)
            != 0
        {
            return -1;
        }

        /* It is OK to pass NULL for the BlastDatabaseOptions argument, because it
        will not be checked for RPS BLAST program types. */
        status = s_blast_search_engine_core(
            program_number,
            &raw mut concat_db,
            one_query_info,
            one_query,
            lookup_wrap,
            gap_align,
            score_params,
            word_params,
            ext_params,
            hit_params,
            null(),
            diagnostics,
            aux_struct,
            &raw mut hsp_list,
            interrupt_search,
            progress_info,
        );

        if interrupt_search.is_some() && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE {
            hsp_list = blast_hsp_list_free(hsp_list);
            status = BLASTERR_INTERRUPTED as i16;
            break;
        }

        /* Save the resulting list of HSPs. 'query' and 'subject' are
        still reversed */
        if !hsp_list.is_null() && (*hsp_list).hspcnt > 0 {
            (*hsp_list).query_index = index;
            /* Save the HSP list */
            blast_hsp_stream_write(hsp_stream, &raw mut hsp_list);
        }
        index += 1;
    }

    blast_query_info_free(one_query_info);
    blast_sequence_blk_free(one_query);

    /* Restore original settings in the gapped alignment structure. */
    rps_psi_matrix_detach((*gap_align).sbp);
    (*gap_align).position_based = FALSE;

    /* Fill the cutoff values in the diagnostics structure */
    if !diagnostics.is_null() && !(*diagnostics).cutoffs.is_null() {
        s_fill_return_cutoffs_info((*diagnostics).cutoffs, score_params, word_params, ext_params, hit_params);
    }

    status
}

pub unsafe extern "C-unwind" fn s_adjust_subject_for_translated_sra_search(
    hsp_list: *mut BlastHSPList,
    offset: u8,
    length: i32,
) {
    let mut i: i32 = 0;
    let hsp_array: *mut *mut BlastHSP = (*hsp_list).hsp_array;
    i = 0;
    while i < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *hsp_array.offset(i as isize);
        let mut fix_co: Boolean = FALSE;

        if (*hsp).subject.frame > 0 {
            match offset {
                1 => {
                    if (*hsp).subject.frame == 1 {
                        (*hsp).subject.frame = 3;
                        fix_co = TRUE;
                    } else if (*hsp).subject.frame == 2 {
                        (*hsp).subject.frame = 1;
                    } else if (*hsp).subject.frame == 3 {
                        (*hsp).subject.frame = 2;
                    }
                }
                2 => {
                    if (*hsp).subject.frame == 1 {
                        (*hsp).subject.frame = 2;
                        fix_co = TRUE;
                    } else if (*hsp).subject.frame == 2 {
                        (*hsp).subject.frame = 3;
                        fix_co = TRUE;
                    } else if (*hsp).subject.frame == 3 {
                        (*hsp).subject.frame = 1;
                    }
                }
                3 => {
                    fix_co = TRUE;
                }
                _ => {}
            }

            if fix_co != 0 {
                if (*hsp).subject.offset == 0 {
                    (*hsp).query.offset += 1;
                }

                if (*hsp).subject.offset > 0 {
                    (*hsp).subject.offset -= 1;
                }

                (*hsp).subject.end -= 1;
                (*hsp).subject.gapped_start -= 1;
            }
        } else {
            let max_end: i32 = length - offset as i32;
            let subj_end: i32 = ((*hsp).subject.end + 1) * CODON_LENGTH - (*hsp).subject.frame as i32 - 2;
            if subj_end > max_end {
                (*hsp).subject.end -= 1;
                (*hsp).query.end -= 1;
            }
        }
        i += 1;
    }
}

pub unsafe extern "C-unwind" fn s_adjust_subject_for_sra_search(hsp_list: *mut BlastHSPList, offset: u8) {
    let mut i: i32 = 0;
    let hsp_array: *mut *mut BlastHSP = (*hsp_list).hsp_array;

    i = 0;
    while i < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *hsp_array.offset(i as isize);

        if (*hsp).subject.offset <= offset as i32 {
            let q_offset: u32 = (offset as i32 - (*hsp).subject.offset) as u32;
            (*hsp).subject.offset = 0;
            (*hsp).query.offset = ((*hsp).query.offset as u32 + q_offset) as i32;

            if (*hsp).subject.gapped_start <= offset as i32 {
                (*hsp).subject.gapped_start = 0;
            } else {
                (*hsp).subject.gapped_start -= offset as i32;
            }

            if (*hsp).query.gapped_start < (*hsp).query.offset {
                (*hsp).query.gapped_start = ((*hsp).query.gapped_start as u32 + q_offset) as i32;
            }
        } else {
            (*hsp).subject.offset -= offset as i32;
            (*hsp).subject.gapped_start -= offset as i32;
        }

        (*hsp).subject.end -= offset as i32;

        debug_assert!((*hsp).subject.offset < (*hsp).subject.end);
        debug_assert!((*hsp).query.offset < (*hsp).query.end);
        i += 1;
    }
}

pub unsafe extern "C-unwind" fn s_get_minimum_subj_seq_len(lookup_wrap: *mut LookupTableWrap) -> i32 {
    let mut word_length: i32 = 1;
    if (*lookup_wrap).lut_type == eAaLookupTable {
        let lut: *mut BlastAaLookupTable;
        lut = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
    } else if (*lookup_wrap).lut_type == eCompressedAaLookupTable {
        let lut: *mut BlastCompressedAaLookupTable;
        lut = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
    }
    word_length * 3 + 2
}

/// Perform the preliminary stage of the BLAST search.
/// @param  program_number Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param query_info Additional query information [in]
/// @param seq_src Structure containing BLAST database [in]
/// @param gap_align Structure containing scoring block and memory allocated
///                  for gapped alignment. [in]
/// @param score_params Hit scoring parameters [in]
/// @param lookup_wrap The lookup table, constructed earlier [in]
/// @param word_options Options for processing initial word hits [in]
/// @param ext_params Parameters for the gapped extension [in]
/// @param hit_params Parameters for saving the HSPs [in]
/// @param eff_len_params Parameters for setting effective lengths [in]
/// @param psi_options Options specific to PSI-BLAST [in]
/// @param db_options Options for handling BLAST database [in]
/// @param hsp_stream Placeholder for saving HSP lists [in]
/// @param diagnostics Return statistics containing numbers of hits on
///                    different stages of the search. Statistics saved only
///                    for the allocated parts of the structure. [in] [out]
/// @param interrupt_search function callback to allow interruption of BLAST
/// search [in, optional]
/// @param progress_info contains information about the progress of the current
/// BLAST search [in|out]
pub unsafe extern "C-unwind" fn blast_preliminary_search_engine(
    program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *mut BlastScoringParameters,
    lookup_wrap: *mut LookupTableWrap,
    word_options: *const BlastInitialWordOptions,
    ext_params: *mut BlastExtensionParameters,
    hit_params: *mut BlastHitSavingParameters,
    eff_len_params: *mut BlastEffectiveLengthsParameters,
    _psi_options: *const PSIBlastOptions,
    db_options: *const BlastDatabaseOptions,
    hsp_stream: *mut BlastHSPStream,
    diagnostics: *mut BlastDiagnostics,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i32 {
    let mut aux_struct: *mut BlastCoreAuxStruct = null_mut();
    let mut hsp_list: *mut BlastHSPList = null_mut();
    let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
    let mut status: i16 = 0;
    let mut db_length: i64 = 0;
    let mut min_subj_seq_length: i32 = 1;
    let score_options: *const BlastScoringOptions = (*score_params).options;
    let hit_options: *const BlastHitSavingOptions = (*hit_params).options;
    let ext_options: *const BlastExtensionOptions = (*ext_params).options;
    let mut word_params: *mut BlastInitialWordParameters = null_mut();
    let gapped_calculation: Boolean = (*score_options).gapped_calculation;
    let sbp: *mut BlastScoreBlk = (*gap_align).sbp;
    let mut itr: *mut BlastSeqSrcIterator;
    let k_nucleotide: Boolean = blast_program_is_nucleotide(program_number);

    let check_index_oid: T_MB_IdbCheckOid =
        core::mem::transmute::<*mut c_void, T_MB_IdbCheckOid>((*lookup_wrap).check_index_oid);
    let mut last_vol_idx: i32 = LAST_VOL_IDX_INIT;

    if blast_subject_is_translated(program_number) != 0 {
        min_subj_seq_length = s_get_minimum_subj_seq_len(lookup_wrap);
    }

    blast_initial_word_parameters_new(
        program_number,
        word_options,
        hit_params,
        lookup_wrap,
        sbp,
        query_info,
        blast_seq_src_get_avg_seq_len(seq_src) as u32,
        &raw mut word_params,
    );

    status = s_blast_set_up_aux_structures(
        seq_src,
        lookup_wrap,
        word_params,
        ext_options,
        hit_options,
        query,
        query_info,
        &raw mut aux_struct,
    );
    if status != 0 {
        return status as i32;
    }

    /* remember the current search state */
    if !progress_info.is_null() {
        (*progress_info).stage = ePrelimSearch;
    }

    /* For RPS BLAST, there is no loop over subject sequences, so the preliminary
    search engine is done in a separate function. */
    if blast_program_is_rps_blast(program_number) != 0 {
        status = s_rps_preliminary_search_engine(
            program_number,
            query,
            query_info,
            seq_src,
            score_params,
            lookup_wrap,
            aux_struct,
            word_params,
            ext_params,
            gap_align,
            hit_params,
            hsp_stream,
            diagnostics,
            interrupt_search,
            progress_info,
        );
        word_params = blast_initial_word_parameters_free(word_params);
        s_blast_core_aux_struct_free(aux_struct);
        return status as i32;
    }

    /* Update the parameters for linking HSPs, if necessary. */
    blast_link_hsp_parameters_update(word_params, hit_params, gapped_calculation);

    memset((&raw mut seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());

    /* Encoding is set so there are no sentinel bytes, and protein/nucleotide
    sequences are retieved in ncbistdaa/ncbi2na encodings respectively. */
    seq_arg.encoding = eBlastEncodingProtein;

    db_length = blast_seq_src_get_tot_len(seq_src);

    itr = blast_seq_src_iterator_new_ex(MAX(blast_seq_src_get_num_seqs(seq_src) / 100, 1) as u32);

    /* iterate over all subject sequences */
    while {
        seq_arg.oid = blast_seq_src_iterator_next(seq_src, itr);
        seq_arg.oid != BLAST_SEQSRC_EOF
    } {
        let mut stat_length: i32;
        if seq_arg.oid == BLAST_SEQSRC_ERROR {
            status = BLASTERR_SEQSRC as i16;
            break;
        }

        if check_index_oid.is_some()
            && (check_index_oid.unwrap_unchecked())(seq_arg.oid, &raw mut last_vol_idx) == eNoResults as i32
        {
            continue;
        }

        if blast_seq_src_get_sequence(seq_src, &raw mut seq_arg) < 0 {
            continue;
        }

        if (*seq_arg.seq).length < min_subj_seq_length {
            blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);
            continue;
        }

        if db_length == 0 {
            /* This is not a database search, hence need to recalculate and save
            the effective search spaces and length adjustments for all
            queries based on the length of the current single subject
            sequence. */
            status = blast_one_subject_update_parameters(
                program_number,
                (*seq_arg.seq).length as u32,
                score_options,
                query_info,
                sbp,
                hit_params,
                word_params,
                eff_len_params,
            );
            if status != 0 {
                return status as i32;
            }
        }

        stat_length = (*seq_arg.seq).length;

        /* Calculate cutoff scores for linking HSPs. Do this only for
        ungapped protein searches and ungapped translated
        searches. */
        if !(*hit_params).link_hsp_params.is_null() && k_nucleotide == 0 && gapped_calculation == 0 {
            calculate_link_hsp_cutoffs(
                program_number,
                query_info,
                sbp,
                (*hit_params).link_hsp_params,
                word_params,
                db_length,
                (*seq_arg.seq).length,
            );
        }

        if blast_subject_is_translated(program_number) != 0 {
            /* If the subject is translated and the BlastSeqSrc implementation
             * doesn't provide a genetic code string, use the default genetic
             * code for all subjects (as in the C toolkit) */
            if (*seq_arg.seq).gen_code_string.is_null() {
                (*seq_arg.seq).gen_code_string = gen_code_singleton_find((*db_options).genetic_code as u32).map_or(null_mut(), |s| s.as_ptr().cast_mut());
            }
            debug_assert!(!(*seq_arg.seq).gen_code_string.is_null());
            stat_length /= CODON_LENGTH;
        }
        status = s_blast_search_engine_core(
            program_number,
            query,
            query_info,
            seq_arg.seq,
            lookup_wrap,
            gap_align,
            score_params,
            word_params,
            ext_params,
            hit_params,
            db_options,
            diagnostics,
            aux_struct,
            &raw mut hsp_list,
            interrupt_search,
            progress_info,
        );
        if status != 0 {
            break;
        }

        if !hsp_list.is_null() && (*hsp_list).hspcnt > 0 {
            let mut query_index: i32 = 0; /* Used to loop over queries below. */
            if gapped_calculation == 0 {
                if (*seq_arg.seq).bases_offset > 0 {
                    if blast_subject_is_translated(program_number) != 0 {
                        s_adjust_subject_for_translated_sra_search(
                            hsp_list,
                            (*seq_arg.seq).bases_offset,
                            (*seq_arg.seq).length,
                        );
                    } else {
                        s_adjust_subject_for_sra_search(hsp_list, (*seq_arg.seq).bases_offset);
                    }
                }
                /* The following must be performed for any ungapped
                search with a nucleotide database. */
                status = blast_hsp_list_reevaluate_ungapped(
                    program_number,
                    hsp_list,
                    query,
                    seq_arg.seq,
                    word_params,
                    hit_params,
                    query_info,
                    sbp,
                    score_params,
                    seq_src,
                    (*seq_arg.seq).gen_code_string,
                );
                if status != 0 {
                    /* Tell the indexing library that this thread is done with
                    preliminary search.
                    */
                    if check_index_oid.is_some() {
                        (core::mem::transmute::<*mut c_void, T_MB_IdxEndSearchIndication>(
                            (*lookup_wrap).end_search_indication,
                        )
                        .unwrap_unchecked())(last_vol_idx);
                    }

                    blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);
                    return status as i32;
                }
                /* Relink HSPs if sum statistics is used, because scores might
                 * have changed after reevaluation with ambiguities, and there
                 * will be no traceback stage where relinking is done normally.
                 * If sum statistics are not used, just recalculate e-values.
                 */
                if !(*hit_params).link_hsp_params.is_null() {
                    status = blast_link_hsps(
                        program_number,
                        hsp_list,
                        query_info,
                        (*seq_arg.seq).length,
                        sbp,
                        (*hit_params).link_hsp_params,
                        gapped_calculation,
                    );
                } else {
                    blast_hsp_list_get_evalues(
                        program_number,
                        query_info,
                        stat_length,
                        hsp_list,
                        gapped_calculation,
                        FALSE,
                        sbp,
                        0.0,
                        1.0,
                    );
                }
                /* Use score threshold rather than evalue if
                 * matrix_only_scoring is used.  -RMH-
                 */
                if (*sbp).matrix_only_scoring != 0 {
                    status = blast_hsp_list_reap_by_raw_score(hsp_list, (*hit_params).options);
                } else {
                    status = s_blast_hsp_list_reap_by_prelim_evalue(hsp_list, hit_params);
                }

                blast_hsp_list_reap_by_query_coverage(
                    hsp_list,
                    (*hit_params).options,
                    query_info,
                    program_number,
                );
                /* Calculate and fill the bit scores, since there will be no
                traceback stage where this can be done. */
                blast_hsp_list_get_bit_scores(hsp_list, gapped_calculation, sbp);
            }

            // This should only happen for sra searches
            if (*seq_arg.seq).bases_offset > 0 && gapped_calculation != 0 {
                if blast_subject_is_translated(program_number) != 0 {
                    s_adjust_subject_for_translated_sra_search(
                        hsp_list,
                        (*seq_arg.seq).bases_offset,
                        (*seq_arg.seq).length,
                    );
                } else {
                    s_adjust_subject_for_sra_search(hsp_list, (*seq_arg.seq).bases_offset);
                }
            }

            /* Save the results. */
            status = blast_hsp_stream_write(hsp_stream, &raw mut hsp_list) as i16;
            if status != 0 {
                break;
            }

            /* Do anchored search for mapping */
            if blast_program_is_mapping(program_number) != 0 && !getenv(c"MAPPER_ANCHOR".as_ptr()).is_null() {
                let word_size: i32 = 12;

                do_anchored_search(
                    query,
                    seq_arg.seq,
                    word_size,
                    query_info,
                    gap_align,
                    score_params,
                    hit_params,
                    hsp_stream,
                );
            }

            if !(*hit_params).low_score.is_null() {
                query_index = 0;
                while query_index < (*(*hsp_stream).results).num_queries {
                    if !(*(*(*hsp_stream).results).hitlist_array.offset(query_index as isize)).is_null()
                        && (**(*(*hsp_stream).results).hitlist_array.offset(query_index as isize)).heapified
                            != 0
                    {
                        *(*hit_params).low_score.offset(query_index as isize) = MAX(
                            *(*hit_params).low_score.offset(query_index as isize) as f64,
                            (*(*hit_params).options).low_score_perc
                                * (**(*(*hsp_stream).results).hitlist_array.offset(query_index as isize))
                                    .low_score as f64,
                        )
                            as i32;
                    }
                    query_index += 1;
                }
            }
        }

        blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);

        /* check for interrupt */
        if interrupt_search.is_some() && (interrupt_search.unwrap_unchecked())(progress_info) == TRUE {
            status = BLASTERR_INTERRUPTED as i16;
            break;
        }
    }

    /* Tell the indexing library that this thread is done with
    preliminary search.
    */
    if check_index_oid.is_some() {
        (core::mem::transmute::<*mut c_void, T_MB_IdxEndSearchIndication>(
            (*lookup_wrap).end_search_indication,
        )
        .unwrap_unchecked())(last_vol_idx);
    }

    hsp_list = blast_hsp_list_free(hsp_list); /* in case we were interrupted */
    blast_sequence_blk_free(seq_arg.seq);
    itr = blast_seq_src_iterator_free(itr);

    /* Fill the cutoff values in the diagnostics structure */
    if !diagnostics.is_null() && !(*diagnostics).cutoffs.is_null() {
        s_fill_return_cutoffs_info((*diagnostics).cutoffs, score_params, word_params, ext_params, hit_params);
    }

    word_params = blast_initial_word_parameters_free(word_params);
    s_blast_core_aux_struct_free(aux_struct);
    status as i32
}

/// The high level function performing the BLAST search against a BLAST
/// database after all the setup has been done.
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param query_info Additional query information [in]
/// @param seq_src Structure containing BLAST database [in]
/// @param score_options Hit scoring options [in]
/// @param sbp Scoring and statistical parameters [in]
/// @param lookup_wrap The lookup table, constructed earlier [in]
/// @param word_options Options for processing initial word hits [in]
/// @param ext_options Options and parameters for the gapped extension [in]
/// @param hit_options Options for saving the HSPs [in]
/// @param eff_len_options Options for setting effective lengths [in]
/// @param psi_options Options specific to PSI-BLAST [in]
/// @param db_options Options for handling BLAST database [in]
/// @param hsp_stream Structure for streaming results [in] [out]
/// @param diagnostics Return statistics containing numbers of hits on
///                    different stages of the search [out]
pub unsafe extern "C-unwind" fn blast_run_preliminary_search(
    program: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    score_options: *const BlastScoringOptions,
    sbp: *mut BlastScoreBlk,
    lookup_wrap: *mut LookupTableWrap,
    word_options: *const BlastInitialWordOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    psi_options: *const PSIBlastOptions,
    db_options: *const BlastDatabaseOptions,
    hsp_stream: *mut BlastHSPStream,
    diagnostics: *mut BlastDiagnostics,
) -> i16 {
    blast_run_preliminary_search_with_interrupt(
        program,
        query,
        query_info,
        seq_src,
        score_options,
        sbp,
        lookup_wrap,
        word_options,
        ext_options,
        hit_options,
        eff_len_options,
        psi_options,
        db_options,
        hsp_stream,
        diagnostics,
        None,
        null_mut(),
    )
}

/// Same as above, with support for user interrupt function
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param query_info Additional query information [in]
/// @param seq_src Structure containing BLAST database [in]
/// @param score_options Hit scoring options [in]
/// @param sbp Scoring and statistical parameters [in]
/// @param lookup_wrap The lookup table, constructed earlier [in]
/// @param word_options Options for processing initial word hits [in]
/// @param ext_options Options and parameters for the gapped extension [in]
/// @param hit_options Options for saving the HSPs [in]
/// @param eff_len_options Options for setting effective lengths [in]
/// @param psi_options Options specific to PSI-BLAST [in]
/// @param db_options Options for handling BLAST database [in]
/// @param hsp_stream Structure for streaming results [in] [out]
/// @param diagnostics Return statistics containing numbers of hits on
///                    different stages of the search [out]
/// @param interrupt_search User defined function to interrupt search [in]
/// @param progress_info User supplied data structure to aid interrupt [in]
pub unsafe extern "C-unwind" fn blast_run_preliminary_search_with_interrupt(
    program: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    score_options: *const BlastScoringOptions,
    sbp: *mut BlastScoreBlk,
    lookup_wrap: *mut LookupTableWrap,
    word_options: *const BlastInitialWordOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    psi_options: *const PSIBlastOptions,
    db_options: *const BlastDatabaseOptions,
    hsp_stream: *mut BlastHSPStream,
    diagnostics: *mut BlastDiagnostics,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i16 {
    let mut status: i16 = 0;
    let mut score_params: *mut BlastScoringParameters = null_mut(); /*< Scoring parameters */
    /*< Gapped extension
    parameters */
    let mut ext_params: *mut BlastExtensionParameters = null_mut();
    let mut hit_params: *mut BlastHitSavingParameters = null_mut(); /*< Hit saving parameters */
    /*< Parameters
    for effective lengths calculations */
    let mut eff_len_params: *mut BlastEffectiveLengthsParameters = null_mut();
    let mut gap_align: *mut BlastGapAlignStruct = null_mut(); /*< Gapped alignment structure */

    /* Use a local diagnostics structure, because the one passed in an input
    argument can be shared between multiple threads, so we don't want to pass
    it to the engine and have a lot of mutex contention. */
    let local_diagnostics: *mut BlastDiagnostics = blast_diagnostics_init();

    status = blast_gap_align_set_up(
        program,
        seq_src,
        score_options,
        eff_len_options,
        ext_options,
        hit_options,
        query_info,
        sbp,
        &raw mut score_params,
        &raw mut ext_params,
        &raw mut hit_params,
        &raw mut eff_len_params,
        &raw mut gap_align,
    );
    if status != 0 {
        /* Blast_DiagnosticsUpdate(diagnostics, local_diagnostics); */
        blast_diagnostics_free(local_diagnostics);
        return status;
    }

    status = blast_preliminary_search_engine(
        program,
        query,
        query_info,
        seq_src,
        gap_align,
        score_params,
        lookup_wrap,
        word_options,
        ext_params,
        hit_params,
        eff_len_params,
        psi_options,
        db_options,
        hsp_stream,
        local_diagnostics,
        interrupt_search,
        progress_info,
    ) as i16;
    if status != 0 {
        gap_align = blast_gap_align_struct_free(gap_align);
        score_params = blast_scoring_parameters_free(score_params);
        hit_params = blast_hit_saving_parameters_free(hit_params);
        ext_params = blast_extension_parameters_free(ext_params);
        eff_len_params = blast_effective_lengths_parameters_free(eff_len_params);
        /* Blast_DiagnosticsUpdate(diagnostics, local_diagnostics); */
        blast_diagnostics_free(local_diagnostics);
        return status;
    }

    /* Do not destruct score block here */
    (*gap_align).sbp = null_mut();
    gap_align = blast_gap_align_struct_free(gap_align);

    score_params = blast_scoring_parameters_free(score_params);
    hit_params = blast_hit_saving_parameters_free(hit_params);
    ext_params = blast_extension_parameters_free(ext_params);
    eff_len_params = blast_effective_lengths_parameters_free(eff_len_params);

    /* Now update the input diagonistics structure. */
    blast_diagnostics_update(diagnostics, local_diagnostics);
    blast_diagnostics_free(local_diagnostics);

    status
}

/// Function to deallocate data structures allocated in Blast_RunFullSearch
pub unsafe extern "C-unwind" fn s_blast_run_full_search_clean_up(
    gap_align: *mut BlastGapAlignStruct,
    score_params: *mut BlastScoringParameters,
    ext_params: *mut BlastExtensionParameters,
    hit_params: *mut BlastHitSavingParameters,
    eff_len_params: *mut BlastEffectiveLengthsParameters,
) {
    /* Do not destruct score block here */
    (*gap_align).sbp = null_mut();
    blast_gap_align_struct_free(gap_align);

    blast_scoring_parameters_free(score_params);
    blast_hit_saving_parameters_free(hit_params);
    blast_extension_parameters_free(ext_params);
    blast_effective_lengths_parameters_free(eff_len_params);
}

/// The high level function performing the BLAST search against a BLAST
/// database after all the setup has been done.
/// @param program_number Type of BLAST program [in]
/// @param query The query sequence [in]
/// @param query_info Additional query information [in]
/// @param seq_src Structure containing BLAST database [in]
/// @param sbp Scoring and statistical parameters [in]
/// @param score_options Hit scoring options [in]
/// @param lookup_wrap The lookup table, constructed earlier [in]
/// @param word_options Options for processing initial word hits [in]
/// @param ext_options Options and parameters for the gapped extension [in]
/// @param hit_options Options for saving the HSPs [in]
/// @param eff_len_options Options for setting effective lengths [in]
/// @param psi_options Options specific to PSI-BLAST [in]
/// @param db_options Options for handling BLAST database [in]
/// @param hsp_stream Structure for streaming results [in] [out]
/// @param rps_info RPS BLAST auxiliary data structure [in]
/// @param diagnostics Return statistics containing numbers of hits on
///                    different stages of the search [out]
/// @param results Results of the BLAST search [out]
/// @param interrupt_search function callback to allow interruption of BLAST
/// search [in, optional]
/// @param progress_info contains information about the progress of the current
/// BLAST search [in|out]
pub unsafe extern "C-unwind" fn blast_run_full_search(
    program_number: EBlastProgramType,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    seq_src: *const BlastSeqSrc,
    sbp: *mut BlastScoreBlk,
    score_options: *const BlastScoringOptions,
    lookup_wrap: *mut LookupTableWrap,
    word_options: *const BlastInitialWordOptions,
    ext_options: *const BlastExtensionOptions,
    hit_options: *const BlastHitSavingOptions,
    eff_len_options: *const BlastEffectiveLengthsOptions,
    psi_options: *const PSIBlastOptions,
    db_options: *const BlastDatabaseOptions,
    hsp_stream: *mut BlastHSPStream,
    rps_info: *const BlastRPSInfo,
    diagnostics: *mut BlastDiagnostics,
    results: *mut *mut BlastHSPResults,
    interrupt_search: TInterruptFnPtr,
    progress_info: *mut SBlastProgress,
) -> i32 {
    let mut status: i32 = 0;
    let mut score_params: *mut BlastScoringParameters = null_mut();
    let mut ext_params: *mut BlastExtensionParameters = null_mut();
    let mut hit_params: *mut BlastHitSavingParameters = null_mut();
    let mut eff_len_params: *mut BlastEffectiveLengthsParameters = null_mut();
    let mut gap_align: *mut BlastGapAlignStruct = null_mut();
    let mut pattern_blk: *mut SPHIPatternSearchBlk = null_mut();

    status = blast_gap_align_set_up(
        program_number,
        seq_src,
        score_options,
        eff_len_options,
        ext_options,
        hit_options,
        query_info,
        sbp,
        &raw mut score_params,
        &raw mut ext_params,
        &raw mut hit_params,
        &raw mut eff_len_params,
        &raw mut gap_align,
    ) as i32;
    if status != 0 {
        s_blast_run_full_search_clean_up(gap_align, score_params, ext_params, hit_params, eff_len_params);
        return status;
    }

    status = blast_preliminary_search_engine(
        program_number,
        query,
        query_info,
        seq_src,
        gap_align,
        score_params,
        lookup_wrap,
        word_options,
        ext_params,
        hit_params,
        eff_len_params,
        psi_options,
        db_options,
        hsp_stream,
        diagnostics,
        interrupt_search,
        progress_info,
    );
    if status != 0 {
        s_blast_run_full_search_clean_up(gap_align, score_params, ext_params, hit_params, eff_len_params);
        return status;
    }

    /* Prohibit any subsequent writing to the HSP stream. */
    blast_hsp_stream_close(hsp_stream);

    if blast_program_is_phi_blast(program_number) != 0 {
        pattern_blk = (*lookup_wrap).lut.cast();
        (*pattern_blk).num_patterns_db = (*(*diagnostics).ungapped_stat).lookup_hits as i32;
    }

    status = blast_compute_traceback(
        program_number,
        hsp_stream,
        query,
        query_info,
        seq_src,
        gap_align,
        score_params,
        ext_params,
        hit_params,
        eff_len_params,
        db_options,
        psi_options,
        rps_info,
        pattern_blk,
        results,
        interrupt_search,
        progress_info,
    ) as i32;
    if status != 0 {
        s_blast_run_full_search_clean_up(gap_align, score_params, ext_params, hit_params, eff_len_params);
        return status;
    }

    s_blast_run_full_search_clean_up(gap_align, score_params, ext_params, hit_params, eff_len_params);
    status
}
