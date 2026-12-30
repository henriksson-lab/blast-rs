//! Port of `include/algo/blast/core/blast_hits.h` and `src/algo/blast/core/blast_hits.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long, c_void};
use core::ptr::{null, null_mut};
use libc::{calloc, free, getenv, malloc, memcpy, memset, qsort, realloc};
use crate::algo::blast::core::blast_def::{BLAST_CMP, BLAST_SequenceBlk, CODON_LENGTH, SBlastTargetTranslation, SPHIQueryInfo, sfree};
use crate::algo::blast::core::blast_encoding::{EBlastEncoding, eBlastEncodingNcbi4na, eBlastEncodingNucleotide};
use crate::algo::blast::core::blast_hits_priv::CONTAINED_IN_HSP;
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, blast_hsp_stream_read, kBlastHSPStream_Eof};
use crate::algo::blast::core::blast_itree::{BlastIntervalTree, blast_interval_tree_add_hsp, blast_interval_tree_free, blast_interval_tree_init, blast_interval_tree_masks_hsp, blast_interval_tree_reset, eQueryOnlyStrandIndifferent};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_options::{BlastExtensionOptions, BlastHSPSubjectBestHitOptions, BlastHitSavingOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_parameters::{BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_query_is_translated, blast_subject_is_nucleotide, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeRpsTblastn, eBlastTypeTblastn};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_EXCLUDED, BlastSeqSrc, BlastSeqSrcGetSeqArg, blast_seq_src_get_sequence, blast_seq_src_release_sequence};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_KarlinBlk, blast_gap_decay_divisor, blast_karlin_sto_e_simple, blast_spouge_sto_e};
use crate::algo::blast::core::blast_util::{FENCE_SENTRY, MAX_FULL_TRANSLATION, blast_frame_to_context, blast_get_partial_translation, blast_get_translation, blast_target_translation_free, blast_target_translation_new, get_reverse_nucl_sequence};
use crate::algo::blast::core::gapinfo::{GapEditScript, eGapAlignDel, eGapAlignDel1, eGapAlignDel2, eGapAlignIns, eGapAlignIns1, eGapAlignIns2, eGapAlignSub, gap_edit_script_delete, gap_edit_script_dup, gap_edit_script_new, gap_edit_script_partial_copy};
use crate::algo::blast::core::jumper::{JumperEditsBlock, SequenceOverhangs, jumper_edits_block_dup, jumper_edits_block_free, sequence_overhangs_free};
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, INT4_MAX, MAX, MIN, NCBIMATH_LN2, TRUE, blast_mem_dup};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use ncbi_toolkit::c_compat::{exp, log, post_inc, pre_dec};

// ===== include/algo/blast/core/blast_hits.h =====

/// Keeps prelim_hitlist_size and HitSavingOptions
/// together, mostly for use by hspstream.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SBlastHitsParameters {
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
}

/// One sequence segment within an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeg {
    /// Translation frame
    pub frame: i16,
    /// Start of hsp
    pub offset: i32,
    /// End of hsp
    pub end: i32,
    /// Where the gapped extension started.
    pub gapped_start: i32,
}

/// In PHI BLAST: information about pattern match in a given HSP.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SPHIHspInfo {
    /// Index of query pattern occurrence for this HSP.
    pub index: i32,
    /// Length of this pattern occurrence in subject.
    pub length: i32,
}

/// Mapping information for an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMappingInfo {
    /// Information about mismatches and gaps, used
    /// for mapping short reads
    pub edits: *mut JumperEditsBlock,
    /// Two subject bases before the alignment in the four
    /// least significant bits and flags in most significat
    /// bits (for RNA-seq mapping)
    pub left_edge: u8,
    /// < Same as above for subject bases after the alignment
    /// (for RNA-seq mapping)
    pub right_edge: u8,
    /// Additional information about this HSP
    pub flags: i32,
    /// Unaligned subject subsequence
    pub subject_overhangs: *mut SequenceOverhangs,
}

/// Structure holding all information about an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSP {
    /// This HSP's raw score
    pub score: i32,
    /// Number of identical base pairs in this HSP
    pub num_ident: i32,
    /// Bit score, calculated from score
    pub bit_score: f64,
    /// This HSP's e-value
    pub evalue: f64,
    /// Query sequence info.
    pub query: BlastSeg,
    /// Subject sequence info.
    pub subject: BlastSeg,
    /// Context number of query
    pub context: i32,
    /// ALL gapped alignment is here
    pub gap_info: *mut GapEditScript,
    /// How many HSP's are linked together for sum
    /// statistics evaluation? If unset (0), this HSP is
    /// not part of a linked set, i.e. value 0 is treated
    /// the same way as 1.
    pub num: i32,
    /// which mode of composition
    /// adjustment was used; relevant
    /// only for blastp and tblastn
    pub comp_adjustment_method: i16,
    /// In PHI BLAST, information about this pattern
    /// match.
    pub pat_info: *mut SPHIHspInfo,
    pub num_positives: i32,
    pub map_info: *mut BlastHSPMappingInfo,
}

/// The structure to hold all HSPs for a given sequence after the gapped
///  alignment.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPList {
    /// The ordinal id of the subject sequence this HSP list is for
    pub oid: i32,
    /// Index of the query which this HSPList corresponds to.
    /// Set to 0 if not applicable
    pub query_index: i32,
    /// Array of pointers to individual HSPs
    pub hsp_array: *mut *mut BlastHSP,
    /// Number of HSPs saved
    pub hspcnt: i32,
    /// The allocated size of the hsp_array
    pub allocated: i32,
    /// The maximal number of HSPs allowed to be saved
    pub hsp_max: i32,
    /// Is reallocation of the hsp_array allowed?
    pub do_not_reallocate: Boolean,
    /// Smallest e-value for HSPs in this list. Filled after
    /// e-values are calculated. Necessary because HSPs are
    /// sorted by score, but highest scoring HSP may not have
    /// the lowest e-value if sum statistics is used.
    pub best_evalue: f64,
}

/// The structure to contain all BLAST results for one query sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHitList {
    /// Filled size of the HSP lists array
    pub hsplist_count: i32,
    /// Maximal allowed size of the HSP lists array
    pub hsplist_max: i32,
    /// Highest of the best e-values among the HSP
    /// lists
    pub worst_evalue: f64,
    /// The lowest of the best scores among the HSP lists
    pub low_score: i32,
    /// Is this hit list already heapified?
    pub heapified: Boolean,
    /// Array of HSP lists for individual
    /// database hits
    pub hsplist_array: *mut *mut BlastHSPList,
    /// Number of allocated HSP list arrays.
    pub hsplist_current: i32,
    /// Number of similar hits for the query (for mapping)
    pub num_hits: i32,
}

/// The structure to contain all BLAST results, for multiple queries
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPResults {
    /// Number of query sequences
    pub num_queries: i32,
    /// Array of results for individual
    /// query sequences
    pub hitlist_array: *mut *mut BlastHitList,
}

/// By how much should the chunks of a subject sequence overlap if it is
/// too long and has to be split
pub const DBSEQ_CHUNK_OVERLAP: i32 = 100;

// ===== src/algo/blast/core/blast_hits.c =====

pub unsafe extern "C-unwind" fn get_prelim_hitlist_size(
    hitlist_size: i32,
    composition_based_stats: i32,
    gapped_calculation: Boolean,
) -> i32 {
    let mut prelim_hitlist_size: i32 = hitlist_size;
    let adaptive_cbs_env: *mut c_char = getenv(c"ADAPTIVE_CBS".as_ptr());
    if composition_based_stats != 0 {
        if !adaptive_cbs_env.is_null() {
            if hitlist_size < 1000 {
                prelim_hitlist_size = MAX(prelim_hitlist_size + 1000, 1500);
            } else {
                prelim_hitlist_size = prelim_hitlist_size * 2 + 50;
            }
        } else {
            if hitlist_size <= 500 {
                prelim_hitlist_size = 1050;
            } else {
                prelim_hitlist_size = prelim_hitlist_size * 2 + 50;
            }
        }
    } else if gapped_calculation != 0 {
        prelim_hitlist_size = MIN(MAX(2 * prelim_hitlist_size, 10), prelim_hitlist_size + 50);
    }
    prelim_hitlist_size
}

/// Sets up small structures used by blast_hit.c for saving HSPs.
/// @param hit_options field hitlist_size and hsp_num_max needed, a pointer to
///      this structure will be stored on resulting structure.[in]
/// @param ext_options field compositionBasedStats needed here. [in]
/// @param scoring_options gapped_calculation needed here. [in]
/// @param retval the allocated SBlastHitsParameters*
/// @return zero on success, 1 on NULL parameter, 2 if calloc fails.
pub unsafe extern "C-unwind" fn s_blast_hits_parameters_new(
    hit_options: *const BlastHitSavingOptions,
    ext_options: *const BlastExtensionOptions,
    scoring_options: *const BlastScoringOptions,
    retval: *mut *mut SBlastHitsParameters,
) -> i16 {
    debug_assert!(!retval.is_null());
    *retval = null_mut();

    if hit_options.is_null() || ext_options.is_null() || scoring_options.is_null() {
        return 1;
    }

    *retval = malloc(size_of::<SBlastHitsParameters>()).cast();
    if (*retval).is_null() {
        return 2;
    }

    (**retval).prelim_hitlist_size = get_prelim_hitlist_size(
        (*hit_options).hitlist_size,
        (*ext_options).composition_based_stats,
        (*scoring_options).gapped_calculation,
    );

    (**retval).hsp_num_max = blast_hsp_num_max((*scoring_options).gapped_calculation, hit_options);

    0
}

/// Make a deep copy of the SBlastHitsParameters structure passed in
/// @param hit_params source hit parameters structure [in]
/// @return NULL if out of memory, otherwise deep copy of first argument
pub unsafe extern "C-unwind" fn s_blast_hits_parameters_dup(
    hit_params: *const SBlastHitsParameters,
) -> *mut SBlastHitsParameters {
    let retval: *mut SBlastHitsParameters = malloc(size_of::<SBlastHitsParameters>()).cast();

    if retval.is_null() {
        return null_mut();
    }

    memcpy(retval.cast(), hit_params.cast_mut().cast(), size_of::<SBlastHitsParameters>());
    retval
}

pub unsafe extern "C-unwind" fn s_blast_hits_parameters_free(
    mut param: *mut SBlastHitsParameters,
) -> *mut SBlastHitsParameters {
    if !param.is_null() {
        sfree!(param);
    }
    null_mut()
}

/// Functions manipulating BlastHSP's
pub unsafe extern "C-unwind" fn blast_hsp_free(mut hsp: *mut BlastHSP) -> *mut BlastHSP {
    if hsp.is_null() {
        return null_mut();
    }
    (*hsp).gap_info = gap_edit_script_delete((*hsp).gap_info);
    (*hsp).map_info = blast_hsp_mapping_info_free((*hsp).map_info);
    sfree!((*hsp).pat_info);
    sfree!(hsp);
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_hsp_new() -> *mut BlastHSP {
    let new_hsp: *mut BlastHSP = calloc(1, size_of::<BlastHSP>()).cast();
    new_hsp
}

/// Comments in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hsp_init(
    query_start: i32,
    query_end: i32,
    subject_start: i32,
    subject_end: i32,
    query_gapped_start: i32,
    subject_gapped_start: i32,
    query_context: i32,
    query_frame: i16,
    subject_frame: i16,
    score: i32,
    gap_edit: *mut *mut GapEditScript,
    ret_hsp: *mut *mut BlastHSP,
) -> i16 {
    let mut new_hsp: *mut BlastHSP = null_mut();

    if ret_hsp.is_null() {
        return -1;
    }

    new_hsp = blast_hsp_new();

    *ret_hsp = null_mut();

    if new_hsp.is_null() {
        return BLASTERR_MEMORY as i16;
    }

    (*new_hsp).query.offset = query_start;
    (*new_hsp).subject.offset = subject_start;
    (*new_hsp).query.end = query_end;
    (*new_hsp).subject.end = subject_end;
    (*new_hsp).query.gapped_start = query_gapped_start;
    (*new_hsp).subject.gapped_start = subject_gapped_start;
    (*new_hsp).context = query_context;
    (*new_hsp).query.frame = query_frame;
    (*new_hsp).subject.frame = subject_frame;
    (*new_hsp).score = score;
    if !gap_edit.is_null() && !(*gap_edit).is_null() {
        /* If this is non-NULL transfer ownership. */
        (*new_hsp).gap_info = *gap_edit;
        *gap_edit = null_mut();
    }

    *ret_hsp = new_hsp;

    0
}

pub unsafe extern "C-unwind" fn blast_hsp_mapping_info_free(
    mut info: *mut BlastHSPMappingInfo,
) -> *mut BlastHSPMappingInfo {
    if info.is_null() {
        return null_mut();
    }

    (*info).edits = jumper_edits_block_free((*info).edits);
    if !(*info).subject_overhangs.is_null() {
        sequence_overhangs_free((*info).subject_overhangs);
    }
    sfree!(info);

    null_mut()
}

pub unsafe extern "C-unwind" fn blast_hsp_mapping_info_new() -> *mut BlastHSPMappingInfo {
    let retval: *mut BlastHSPMappingInfo = calloc(1, size_of::<BlastHSPMappingInfo>()).cast();
    retval
}

/// Calculated the number of HSPs that should be saved.
/// @param gapped_calculation ungapped if false [in]
/// @param options HitSavingoptions object [in]
/// @return number of HSPs to save.
pub unsafe extern "C-unwind" fn blast_hsp_num_max(
    _gapped_calculation: Boolean,
    options: *const BlastHitSavingOptions,
) -> i32 {
    let mut retval: i32 = 0;

    /* per-subject HSP limits do not apply to gapped searches; JIRA SB-616 */
    if (*options).hsp_num_max <= 0 {
        retval = INT4_MAX;
    } else {
        retval = (*options).hsp_num_max;
    }

    retval
}

/// Copies all contents of a BlastHSP structure. Used in PHI BLAST for splitting
/// results corresponding to different pattern occurrences in query.
/// @param hsp Original HSP [in]
/// @return New HSP, copied from the original.
pub unsafe extern "C-unwind" fn s_blast_hsp_copy(hsp: *const BlastHSP) -> *mut BlastHSP {
    let mut new_hsp: *mut BlastHSP = null_mut();
    /* Do not pass the edit script, because we don't want to tranfer
    ownership. */
    blast_hsp_init(
        (*hsp).query.offset,
        (*hsp).query.end,
        (*hsp).subject.offset,
        (*hsp).subject.end,
        (*hsp).query.gapped_start,
        (*hsp).subject.gapped_start,
        (*hsp).context,
        (*hsp).query.frame,
        (*hsp).subject.frame,
        (*hsp).score,
        null_mut(),
        &raw mut new_hsp,
    );
    (*new_hsp).evalue = (*hsp).evalue;
    (*new_hsp).num = (*hsp).num;
    (*new_hsp).num_ident = (*hsp).num_ident;
    (*new_hsp).bit_score = (*hsp).bit_score;
    (*new_hsp).comp_adjustment_method = (*hsp).comp_adjustment_method;
    if !(*hsp).gap_info.is_null() {
        (*new_hsp).gap_info = gap_edit_script_dup((*hsp).gap_info);
    }

    if !(*hsp).pat_info.is_null() {
        /* Copy this HSP's pattern data. */
        (*new_hsp).pat_info = blast_mem_dup((*hsp).pat_info.cast(), size_of::<SPHIHspInfo>()).cast();
    }
    new_hsp
}

/// Make a deep copy of an HSP
pub unsafe extern "C-unwind" fn blast_hsp_clone(hsp: *const BlastHSP) -> *mut BlastHSP {
    let mut retval: *mut BlastHSP = null_mut();

    if hsp.is_null() {
        return null_mut();
    }

    retval = blast_hsp_new();
    if !retval.is_null() {
        (*retval).score = (*hsp).score;
        (*retval).num_ident = (*hsp).num_ident;
        memcpy((&raw mut (*retval).query).cast(), (&raw const (*hsp).query).cast(), size_of::<BlastSeg>());
        memcpy(
            (&raw mut (*retval).subject).cast(),
            (&raw const (*hsp).subject).cast(),
            size_of::<BlastSeg>(),
        );
        (*retval).context = (*hsp).context;
        (*retval).evalue = (*hsp).evalue;
        (*retval).bit_score = (*hsp).bit_score;
        (*retval).num = (*hsp).num;
        (*retval).comp_adjustment_method = (*hsp).comp_adjustment_method;
        (*retval).num_positives = (*hsp).num_positives;

        /* copy gapped traceback */
        if !(*hsp).gap_info.is_null() {
            (*retval).gap_info = gap_edit_script_dup((*hsp).gap_info);
            if (*retval).gap_info.is_null() {
                blast_hsp_free(retval);
                return null_mut();
            }
        }

        /* copy short read mapping data */
        if !(*hsp).map_info.is_null() {
            (*retval).map_info = blast_hsp_mapping_info_new();
            if (*retval).map_info.is_null() {
                blast_hsp_free(retval);
                return null_mut();
            }
            (*(*retval).map_info).edits = jumper_edits_block_dup((*(*hsp).map_info).edits);
            if (*(*retval).map_info).edits.is_null() {
                blast_hsp_free(retval);
                return null_mut();
            }
            (*(*retval).map_info).left_edge = (*(*hsp).map_info).left_edge;
            (*(*retval).map_info).right_edge = (*(*hsp).map_info).right_edge;

            if !(*(*hsp).map_info).subject_overhangs.is_null() {
                let old: *mut SequenceOverhangs = (*(*hsp).map_info).subject_overhangs;
                let copy: *mut SequenceOverhangs = calloc(1, size_of::<SequenceOverhangs>()).cast();
                if copy.is_null() {
                    blast_hsp_free(retval);
                    return null_mut();
                }

                if !(*old).left.is_null() && (*old).left_len > 0 {
                    (*copy).left_len = (*old).left_len;
                    (*copy).left = malloc((*copy).left_len as usize * size_of::<u8>()).cast();
                    if (*copy).left.is_null() {
                        sequence_overhangs_free(copy);
                        blast_hsp_free(retval);
                        return null_mut();
                    }
                    memcpy(
                        (*copy).left.cast(),
                        (*old).left.cast(),
                        (*copy).left_len as usize * size_of::<u8>(),
                    );
                }

                if !(*old).right.is_null() && (*old).right_len > 0 {
                    (*copy).right_len = (*old).right_len;
                    (*copy).right = malloc((*copy).right_len as usize * size_of::<u8>()).cast();
                    if (*copy).right.is_null() {
                        sequence_overhangs_free(copy);
                        blast_hsp_free(retval);
                    }
                    memcpy(
                        (*copy).right.cast(),
                        (*old).right.cast(),
                        (*copy).right_len as usize * size_of::<u8>(),
                    );
                }

                (*(*retval).map_info).subject_overhangs = copy;
            }
        }

        /* copy phi-blast pattern data */
        if !(*hsp).pat_info.is_null() {
            (*retval).pat_info = blast_mem_dup((*hsp).pat_info.cast(), size_of::<SPHIHspInfo>()).cast();
        }
    }

    retval
}

/// Count the number of occurrences of pattern in sequence, which
/// do not overlap by more than half the pattern match length.
/// @param query_info Query information structure, containing pattern info. [in]
pub unsafe extern "C-unwind" fn phi_blast_get_effective_number_of_patterns(
    query_info: *const BlastQueryInfo,
) -> i32 {
    let mut index: i32; /*loop index*/
    let mut last_effective_occurrence: i32; /*last nonoverlapping occurrence*/
    let mut count: i32; /* Count of effective (nonoverlapping) occurrences */
    let min_pattern_length: i32;
    let pat_info: *mut SPHIQueryInfo;

    debug_assert!(
        !query_info.is_null() && !(*query_info).pattern_info.is_null() && !(*query_info).contexts.is_null()
    );

    pat_info = (*query_info).pattern_info;

    if (*pat_info).num_patterns <= 1 {
        return (*pat_info).num_patterns;
    }

    /* Minimal length of a pattern is saved in the length adjustment field. */
    min_pattern_length = (*(*query_info).contexts.add(0)).length_adjustment;

    count = 1;
    last_effective_occurrence = (*(*pat_info).occurrences.add(0)).offset;
    index = 1;
    while index < (*pat_info).num_patterns {
        if ((*(*pat_info).occurrences.offset(index as isize)).offset - last_effective_occurrence) * 2
            > min_pattern_length
        {
            last_effective_occurrence = (*(*pat_info).occurrences.offset(index as isize)).offset;
            count += 1;
        }
        index += 1;
    }

    count
}

/// Calculate e-value for an HSP found by PHI BLAST.
/// @param hsp An HSP found by PHI BLAST [in]
/// @param sbp Scoring block with statistical parameters [in]
/// @param query_info Structure containing information about pattern counts [in]
/// @param pattern_blk Structure containing counts of PHI pattern hits [in]
pub unsafe extern "C-unwind" fn s_hspphi_get_evalue(
    hsp: *mut BlastHSP,
    sbp: *mut BlastScoreBlk,
    query_info: *const BlastQueryInfo,
    pattern_blk: *const SPHIPatternSearchBlk,
) {
    let param_c: f64;
    let lambda: f64;

    debug_assert!(!query_info.is_null() && !hsp.is_null() && !sbp.is_null() && !pattern_blk.is_null());

    param_c = (**(*sbp).kbp.add(0)).param_c;
    lambda = (**(*sbp).kbp.add(0)).lambda;

    /* We have the actual number of occurrences of pattern in db. */
    (*hsp).evalue = param_c
        * (1.0 + lambda * (*hsp).score as f64)
        * phi_blast_get_effective_number_of_patterns(query_info) as f64
        * (*pattern_blk).num_patterns_db as f64
        * exp(-lambda * (*hsp).score as f64);
}

/// Update HSP data after reevaluation with ambiguities. In particular this
/// function calculates number of identities and checks if the percent identity
/// criterion is satisfied.
/// @param hsp HSP to update [in] [out]
/// @param gapped Is this a gapped search? [in]
/// @param cutoff_score Cutoff score for saving the HSP [in]
/// @param score New score [in]
/// @param query_start Start of query sequence [in]
/// @param subject_start Start of subject sequence [in]
/// @param best_q_start Pointer to start of the new alignment in query [in]
/// @param best_q_end Pointer to end of the new alignment in query [in]
/// @param best_s_start Pointer to start of the new alignment in subject [in]
/// @param best_s_end Pointer to end of the new alignment in subject [in]
/// @param best_start_esp_index index of the edit script array where the new alignment
///                       starts. [in]
/// @param best_end_esp_index index in the edit script array where the new alignment
///                     ends. [in]
/// @param best_end_esp_num Number of edit operations in the last edit script,
///                         that are included in the alignment. [in]
/// @return TRUE if HSP is scheduled to be deleted.
pub unsafe extern "C-unwind" fn s_update_reevaluated_hsp(
    hsp: *mut BlastHSP,
    gapped: Boolean,
    cutoff_score: i32,
    score: i32,
    query_start: *const u8,
    subject_start: *const u8,
    best_q_start: *const u8,
    best_q_end: *const u8,
    best_s_start: *const u8,
    best_s_end: *const u8,
    best_start_esp_index: i32,
    best_end_esp_index: i32,
    best_end_esp_num: i32,
) -> Boolean {
    let mut delete_hsp: Boolean = TRUE;

    (*hsp).score = score;

    if (*hsp).score >= cutoff_score {
        /* Update all HSP offsets. */
        (*hsp).query.offset = best_q_start.offset_from(query_start) as i32;
        (*hsp).query.end = best_q_end.offset((*hsp).query.offset as isize).offset_from(best_q_start) as i32;
        (*hsp).subject.offset = best_s_start.offset_from(subject_start) as i32;
        (*hsp).subject.end =
            best_s_end.offset((*hsp).subject.offset as isize).offset_from(best_s_start) as i32;

        if gapped != 0 {
            let mut last_num: i32 = (*(*hsp).gap_info).size - 1;
            if best_end_esp_index != last_num || best_start_esp_index > 0 {
                let esp_temp: *mut GapEditScript =
                    gap_edit_script_new(best_end_esp_index - best_start_esp_index + 1);
                gap_edit_script_partial_copy(
                    esp_temp,
                    0,
                    (*hsp).gap_info,
                    best_start_esp_index,
                    best_end_esp_index,
                );
                (*hsp).gap_info = gap_edit_script_delete((*hsp).gap_info);
                (*hsp).gap_info = esp_temp;
            }
            last_num = (*(*hsp).gap_info).size - 1;
            *(*(*hsp).gap_info).num.offset(last_num as isize) = best_end_esp_num;
            debug_assert!(best_end_esp_num >= 0);
        }
        delete_hsp = FALSE;
    }

    delete_hsp
}

/// Reevaluate the HSP's score and percent identity after taking
/// into account the ambiguity information. Used only for blastn after a greedy
/// gapped extension with traceback. This function can remove part of the
/// alignment at either end, if its score becomes negative after reevaluation.
/// Traceback is also adjusted in that case.
/// @param hsp The HSP structure [in] [out]
/// @param query_start Pointer to the start of the query sequence [in]
/// @param query_length Length of the query sequence [in]
/// @param subject_start Pointer to the start of the subject sequence [in]
/// @param subject_length Length of the subject sequence [in]
/// @param hit_params Hit saving parameters containing score cut-off [in]
/// @param score_params Scoring parameters [in]
/// @param sbp Score block with Karlin-Altschul parameters [in]
/// @return Should this HSP be deleted after the score reevaluation?
pub unsafe extern "C-unwind" fn blast_hsp_reevaluate_with_ambiguities_gapped(
    hsp: *mut BlastHSP,
    q: *const u8,
    qlen: i32,
    s: *const u8,
    slen: i32,
    hit_params: *const BlastHitSavingParameters,
    score_params: *const BlastScoringParameters,
    sbp: *const BlastScoreBlk,
) -> Boolean {
    let mut sum: i32;
    let mut score: i32;
    let gap_open: i32;
    let gap_extend: i32;
    let mut index: i32; /* loop index */
    let mut qp: i32;
    let mut sp: i32;
    let mut ext: i32;

    let mut best_start_esp_index: i32 = 0;
    let mut best_end_esp_index: i32 = 0;
    let mut current_start_esp_index: i32 = 0;
    let mut best_end_esp_num: i32 = 0;
    let esp: *mut GapEditScript; /* Used to hold GapEditScript of hsp->gap_info */

    let mut best_q_start: *const u8; /* Start of the best scoring part in query. */
    let mut best_s_start: *const u8; /* Start of the best scoring part in subject. */
    let mut best_q_end: *const u8; /* End of the best scoring part in query. */
    let mut best_s_end: *const u8; /* End of the best scoring part in subject. */

    /* Start of the current part of the alignment in
    query. */
    let mut current_q_start: *const u8;
    /* Start of the current part of the alignment in
    subject. */
    let mut current_s_start: *const u8;

    let mut query: *const u8;
    let mut subject: *const u8;
    let matrix: *mut *mut i32;
    let mut factor: i16 = 1;
    let k_residue_mask: u8 = 0x0f;
    let cutoff_score: i32 = (*(*hit_params).cutoffs.offset((*hsp).context as isize)).cutoff_score;

    matrix = (*(*sbp).matrix).data;

    /* For a non-affine greedy case, calculate the real value of the gap
    extension penalty. Multiply all scores by 2 if it is not integer. */
    if (*score_params).gap_open == 0 && (*score_params).gap_extend == 0 {
        if (*score_params).reward as i32 % 2 == 1 {
            factor = 2;
        }
        gap_open = 0;
        gap_extend = ((*score_params).reward as i32 - 2 * (*score_params).penalty as i32) * factor as i32 / 2;
    } else {
        gap_open = (*score_params).gap_open;
        gap_extend = (*score_params).gap_extend;
    }

    query = q.offset((*hsp).query.offset as isize);
    subject = s.offset((*hsp).subject.offset as isize);
    score = 0;
    sum = 0;

    /* Point all pointers to the beginning of the alignment. */
    current_q_start = query;
    best_q_end = current_q_start;
    best_q_start = best_q_end;
    current_s_start = subject;
    best_s_end = current_s_start;
    best_s_start = best_s_end;
    /* There are no previous edit scripts at the beginning. */
    best_end_esp_num = -1;
    esp = (*hsp).gap_info;
    if esp.is_null() {
        return TRUE;
    }
    index = 0;
    while index < (*esp).size {
        let mut op_index: i32 = 0; /* Index of an operation within a single edit script. */
        op_index = 0;
        while op_index < *(*esp).num.offset(index as isize) {
            /* Process substitutions one operation at a time, full gaps in one step. */
            if *(*esp).op_type.offset(index as isize) == eGapAlignSub {
                sum +=
                    factor as i32 * *(*matrix.add((*query & k_residue_mask) as usize)).add(*subject as usize);
                query = query.add(1);
                subject = subject.add(1);
                op_index += 1;
            } else if *(*esp).op_type.offset(index as isize) == eGapAlignDel {
                sum -= gap_open + gap_extend * *(*esp).num.offset(index as isize);
                subject = subject.offset(*(*esp).num.offset(index as isize) as isize);
                op_index += *(*esp).num.offset(index as isize);
            } else if *(*esp).op_type.offset(index as isize) == eGapAlignIns {
                sum -= gap_open + gap_extend * *(*esp).num.offset(index as isize);
                query = query.offset(*(*esp).num.offset(index as isize) as isize);
                op_index += *(*esp).num.offset(index as isize);
            }

            if sum < 0 {
                /* Point current edit script chain start to the new place.
                If we are in the middle of an edit script, reduce its length and
                point operation index to the beginning of a modified edit script;
                if we are at the end, move to the next edit script. */
                if op_index < *(*esp).num.offset(index as isize) {
                    *(*esp).num.offset(index as isize) -= op_index;
                    current_start_esp_index = index;
                    op_index = 0;
                } else {
                    current_start_esp_index = index + 1;
                }
                /* Set sum to 0, to start a fresh count. */
                sum = 0;
                /* Set current starting positions in sequences to the new start. */
                current_q_start = query;
                current_s_start = subject;

                /* If score has passed the cutoff at some point, leave the best score
                and edit scripts positions information untouched, otherwise reset
                the best score to 0 and point the best edit script positions to
                the new start. */
                if score < cutoff_score {
                    /* Start from new offset; discard all previous information. */
                    best_q_start = query;
                    best_s_start = subject;
                    score = 0;

                    /* Set best start and end edit script pointers to new start. */
                    best_start_esp_index = current_start_esp_index;
                    best_end_esp_index = current_start_esp_index;
                }
            /* break; */
            /* start on next GapEditScript. */
            } else if sum > score {
                /* Remember this point as the best scoring end point, and the current
                start of the alignment as the start of the best alignment. */
                score = sum;

                best_q_start = current_q_start;
                best_s_start = current_s_start;
                best_q_end = query;
                best_s_end = subject;

                best_start_esp_index = current_start_esp_index;
                best_end_esp_index = index;
                best_end_esp_num = op_index;
            }
        }
        index += 1;
    } /* loop on edit scripts */

    score /= factor as i32;

    if best_start_esp_index < (*esp).size && best_end_esp_index < (*esp).size {
        /* post processing: try to extend further */
        debug_assert!(*(*esp).op_type.offset(best_start_esp_index as isize) == eGapAlignSub);
        debug_assert!(*(*esp).op_type.offset(best_end_esp_index as isize) == eGapAlignSub);

        qp = best_q_start.offset_from(q) as i32;
        sp = best_s_start.offset_from(s) as i32;
        ext = 0;
        while qp > 0
            && sp > 0
            && *q.offset(pre_dec!(qp) as isize) == *s.offset(pre_dec!(sp) as isize)
            && *q.offset(qp as isize) < 4
        {
            ext += 1;
        }
        best_q_start = best_q_start.offset(-(ext as isize));
        best_s_start = best_s_start.offset(-(ext as isize));
        *(*esp).num.offset(best_start_esp_index as isize) += ext;
        if best_end_esp_index == best_start_esp_index {
            best_end_esp_num += ext;
        }
        score += ext * (*score_params).reward as i32;

        qp = best_q_end.offset_from(q) as i32;
        sp = best_s_end.offset_from(s) as i32;
        ext = 0;
        while qp < qlen
            && sp < slen
            && *q.offset(qp as isize) < 4
            && *q.offset(post_inc!(qp) as isize) == *s.offset(post_inc!(sp) as isize)
        {
            ext += 1;
        }
        best_q_end = best_q_end.offset(ext as isize);
        best_s_end = best_s_end.offset(ext as isize);
        *(*esp).num.offset(best_end_esp_index as isize) += ext;
        best_end_esp_num += ext;
        score += ext * (*score_params).reward as i32;
    }

    /* Update HSP data. */
    s_update_reevaluated_hsp(
        hsp,
        TRUE,
        cutoff_score,
        score,
        q,
        s,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
        best_start_esp_index,
        best_end_esp_index,
        best_end_esp_num,
    )
}

/// Update HSP data after reevaluation with ambiguities for an ungapped search.
/// In particular this function calculates number of identities and checks if the
/// percent identity criterion is satisfied.
/// @param hsp HSP to update [in] [out]
/// @param cutoff_score Cutoff score for saving the HSP [in]
/// @param score New score [in]
/// @param query_start Start of query sequence [in]
/// @param subject_start Start of subject sequence [in]
/// @param best_q_start Pointer to start of the new alignment in query [in]
/// @param best_q_end Pointer to end of the new alignment in query [in]
/// @param best_s_start Pointer to start of the new alignment in subject [in]
/// @param best_s_end Pointer to end of the new alignment in subject [in]
/// @return TRUE if HSP is scheduled to be deleted.
pub unsafe extern "C-unwind" fn s_update_reevaluated_hsp_ungapped(
    hsp: *mut BlastHSP,
    cutoff_score: i32,
    score: i32,
    query_start: *const u8,
    subject_start: *const u8,
    best_q_start: *const u8,
    best_q_end: *const u8,
    best_s_start: *const u8,
    best_s_end: *const u8,
) -> Boolean {
    s_update_reevaluated_hsp(
        hsp,
        FALSE,
        cutoff_score,
        score,
        query_start,
        subject_start,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
        0,
        0,
        0,
    )
}

/// Reevaluate the HSP's score and percent identity after taking into
/// account the ambiguity information. Used for ungapped searches with
/// nucleotide database (blastn, tblastn, tblastx).
/// @param hsp The HSP structure [in] [out]
/// @param query_start Pointer to the start of the query sequence [in]
/// @param subject_start Pointer to the start of the subject sequence [in]
/// @param word_params Initial word parameters with ungapped cutoff score [in]
/// @param sbp Score block with Karlin-Altschul parameters [in]
/// @param translated Are sequences protein (with a translated subject)? [in]
/// @return Should this HSP be deleted after the score reevaluation?
pub unsafe extern "C-unwind" fn blast_hsp_reevaluate_with_ambiguities_ungapped(
    hsp: *mut BlastHSP,
    query_start: *const u8,
    subject_start: *const u8,
    word_params: *const BlastInitialWordParameters,
    sbp: *mut BlastScoreBlk,
    translated: Boolean,
) -> Boolean {
    let mut sum: i32;
    let mut score: i32;
    let matrix: *mut *mut i32;
    let mut query: *const u8;
    let mut subject: *const u8;
    let mut best_q_start: *const u8;
    let mut best_s_start: *const u8;
    let mut best_q_end: *const u8;
    let mut best_s_end: *const u8;
    let mut current_q_start: *const u8;
    let mut current_s_start: *const u8;
    let mut index: i32;
    let k_residue_mask: u8 = (if translated != 0 { 0xff } else { 0x0f }) as u8;
    let hsp_length: i32 = (*hsp).query.end - (*hsp).query.offset;
    let cutoff_score: i32 = (*(*word_params).cutoffs.offset((*hsp).context as isize)).cutoff_score;

    matrix = (*(*sbp).matrix).data;

    query = query_start.offset((*hsp).query.offset as isize);
    subject = subject_start.offset((*hsp).subject.offset as isize);
    score = 0;
    sum = 0;
    current_q_start = query;
    best_q_end = current_q_start;
    best_q_start = best_q_end;
    current_s_start = subject;
    best_s_end = current_s_start;
    best_s_start = best_s_end;

    index = 0;
    while index < hsp_length {
        sum += *(*matrix.add((*query & k_residue_mask) as usize)).add(*subject as usize);
        query = query.add(1);
        subject = subject.add(1);
        if sum < 0 {
            /* Start from new offset */
            sum = 0;
            current_q_start = query;
            current_s_start = subject;
            /* If previous top score never reached the cutoff, discard the front
            part of the alignment completely. Otherwise keep pointer to the
            top-scoring front part. */
            if score < cutoff_score {
                best_q_end = query;
                best_q_start = best_q_end;
                best_s_end = subject;
                best_s_start = best_s_end;
                score = 0;
            }
        } else if sum > score {
            /* Remember this point as the best scoring end point */
            score = sum;
            best_q_end = query;
            best_s_end = subject;
            /* Set start of alignment to the current start, dismissing the
            previous top-scoring piece. */
            best_q_start = current_q_start;
            best_s_start = current_s_start;
        }
        index += 1;
    }

    /* Update HSP data. */
    s_update_reevaluated_hsp_ungapped(
        hsp,
        cutoff_score,
        score,
        query_start,
        subject_start,
        best_q_start,
        best_q_end,
        best_s_start,
        best_s_end,
    )
}

/// Calculate number of identities in a regular HSP.
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP [in]
/// @param num_ident_ptr Number of identities [out]
/// @param align_length_ptr The alignment length, including gaps [out]
/// @param sbp Blast score blk [in]
/// @param num_pos_ptr Number of Positives [out]
/// @return 0 on success, -1 on invalid parameters or error
pub unsafe extern "C-unwind" fn s_blast_hsp_get_num_identities_and_positives(
    query: *const u8,
    subject: *const u8,
    hsp: *const BlastHSP,
    num_ident_ptr: *mut i32,
    align_length_ptr: *mut i32,
    sbp: *const BlastScoreBlk,
    num_pos_ptr: *mut i32,
) -> i16 {
    let mut i: i32;
    let mut num_ident: i32;
    let mut align_length: i32;
    let q_off: i32;
    let s_off: i32;
    let mut q: *mut u8;
    let mut s: *mut u8;
    let q_length: i32 = (*hsp).query.end - (*hsp).query.offset;
    let s_length: i32 = (*hsp).subject.end - (*hsp).subject.offset;
    let mut matrix: *mut *mut i32 = null_mut();
    let mut num_pos: i32 = 0;

    q_off = (*hsp).query.offset;
    s_off = (*hsp).subject.offset;

    if subject.is_null() || query.is_null() || hsp.is_null() {
        return -1;
    }

    q = query.offset(q_off as isize).cast_mut();
    s = subject.offset(s_off as isize).cast_mut();

    num_ident = 0;
    align_length = 0;

    if !sbp.is_null() {
        if (*sbp).protein_alphabet != 0 {
            matrix = (*(*sbp).matrix).data;
        }
    }

    if (*hsp).gap_info.is_null() {
        /* Ungapped case. Check that lengths are the same in query and subject,
        then count number of matches. */
        if q_length != s_length {
            return -1;
        }
        align_length = q_length;
        i = 0;
        while i < align_length {
            if *q == *s {
                num_ident += 1;
            } else if !matrix.is_null() {
                if *(*matrix.add(*q as usize)).add(*s as usize) > 0 {
                    num_pos += 1;
                }
            }
            q = q.add(1);
            s = s.add(1);
            i += 1;
        }
    } else {
        let mut index: i32;
        let esp: *mut GapEditScript = (*hsp).gap_info;
        index = 0;
        while index < (*esp).size {
            align_length += *(*esp).num.offset(index as isize);
            match *(*esp).op_type.offset(index as isize) {
                eGapAlignSub => {
                    i = 0;
                    while i < *(*esp).num.offset(index as isize) {
                        if *q == *s {
                            num_ident += 1;
                        } else if !matrix.is_null() {
                            if *(*matrix.add(*q as usize)).add(*s as usize) > 0 {
                                num_pos += 1;
                            }
                        }
                        q = q.add(1);
                        s = s.add(1);
                        i += 1;
                    }
                }
                eGapAlignDel => {
                    s = s.offset(*(*esp).num.offset(index as isize) as isize);
                }
                eGapAlignIns => {
                    q = q.offset(*(*esp).num.offset(index as isize) as isize);
                }
                _ => {
                    s = s.offset(*(*esp).num.offset(index as isize) as isize);
                    q = q.offset(*(*esp).num.offset(index as isize) as isize);
                }
            }
            index += 1;
        }
    }

    if !align_length_ptr.is_null() {
        *align_length_ptr = align_length;
    }
    *num_ident_ptr = num_ident;

    if !matrix.is_null() {
        *num_pos_ptr = num_pos + num_ident;
    }

    0
}

/// Calculate number of identities in an HSP for an out-of-frame alignment.
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP [in]
/// @param program BLAST program (blastx or tblastn) [in]
/// @param num_ident_ptr Number of identities [out]
/// @param align_length_ptr The alignment length, including gaps [out]
/// @param sbp Blast score blk [in]
/// @param num_pos_ptr Number of Positives [out]
/// @return 0 on success, -1 on invalid parameters or error
pub unsafe extern "C-unwind" fn s_blast_hsp_get_oof_num_identities_and_positives(
    query: *const u8,
    subject: *const u8,
    hsp: *const BlastHSP,
    program: EBlastProgramType,
    num_ident_ptr: *mut i32,
    align_length_ptr: *mut i32,
    sbp: *const BlastScoreBlk,
    num_pos_ptr: *mut i32,
) -> i16 {
    let mut num_ident: i32;
    let mut align_length: i32;
    let mut index: i32;
    let mut q: *mut u8;
    let mut s: *mut u8;
    let esp: *mut GapEditScript;
    let mut matrix: *mut *mut i32 = null_mut();
    let mut num_pos: i32 = 0;

    if (*hsp).gap_info.is_null() || subject.is_null() || query.is_null() {
        return -1;
    }

    if !sbp.is_null() {
        if (*sbp).protein_alphabet != 0 {
            matrix = (*(*sbp).matrix).data;
        }
    }

    if program == eBlastTypeTblastn || program == eBlastTypeRpsTblastn {
        q = query.offset((*hsp).query.offset as isize).cast_mut();
        s = subject.offset((*hsp).subject.offset as isize).cast_mut();
    } else {
        s = query.offset((*hsp).query.offset as isize).cast_mut();
        q = subject.offset((*hsp).subject.offset as isize).cast_mut();
    }
    num_ident = 0;
    align_length = 0;

    esp = (*hsp).gap_info;
    index = 0;
    while index < (*esp).size {
        let mut i: i32;
        match *(*esp).op_type.offset(index as isize) {
            eGapAlignSub => {
                /* Substitution */
                align_length += *(*esp).num.offset(index as isize);
                i = 0;
                while i < *(*esp).num.offset(index as isize) {
                    if *q == *s {
                        num_ident += 1;
                    } else if !matrix.is_null() {
                        if *(*matrix.add(*q as usize)).add(*s as usize) > 0 {
                            num_pos += 1;
                        }
                    }
                    q = q.add(1);
                    s = s.offset(CODON_LENGTH as isize);
                    i += 1;
                }
            }
            eGapAlignIns => {
                /* Insertion */
                align_length += *(*esp).num.offset(index as isize);
                s = s.offset((*(*esp).num.offset(index as isize) * CODON_LENGTH) as isize);
            }
            eGapAlignDel => {
                /* Deletion */
                align_length += *(*esp).num.offset(index as isize);
                q = q.offset(*(*esp).num.offset(index as isize) as isize);
            }
            eGapAlignDel2 => {
                /* Gap of two nucleotides. */
                s = s.sub(2);
            }
            eGapAlignDel1 => {
                /* Gap of one nucleotide. */
                s = s.sub(1);
            }
            eGapAlignIns1 => {
                /* Insertion of one nucleotide. */
                s = s.add(1);
            }
            eGapAlignIns2 => {
                /* Insertion of two nucleotides. */
                s = s.add(2);
            }
            _ => {
                s = s.offset((*(*esp).num.offset(index as isize) * CODON_LENGTH) as isize);
                q = q.offset(*(*esp).num.offset(index as isize) as isize);
            }
        }
        index += 1;
    }

    if !align_length_ptr.is_null() {
        *align_length_ptr = align_length;
    }
    *num_ident_ptr = num_ident;

    if !matrix.is_null() {
        *num_pos_ptr = num_pos + num_ident;
    }

    0
}

/// Calculate number of identities in an HSP and set the BlastHSP::num_ident
/// field (unconditionally)
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP, the output of this function will
/// be stored in its num_ident field [in|out]
/// @param score_options Scoring options [in]
/// @param align_length_ptr The alignment length, including gaps (optional) [out]
/// @return 0 on success, -1 on invalid parameters or error
pub unsafe extern "C-unwind" fn blast_hsp_get_num_identities(
    query: *const u8,
    subject: *const u8,
    hsp: *mut BlastHSP,
    score_options: *const BlastScoringOptions,
    align_length_ptr: *mut i32,
) -> i16 {
    let mut retval: i16 = 0;

    /* Calculate alignment length and number of identical letters.
    Do not get the number of identities if the query is not available */
    if (*score_options).is_ooframe != 0 {
        retval = s_blast_hsp_get_oof_num_identities_and_positives(
            query,
            subject,
            hsp,
            (*score_options).program_number,
            &raw mut (*hsp).num_ident,
            align_length_ptr,
            null(),
            null_mut(),
        );
    } else {
        retval = s_blast_hsp_get_num_identities_and_positives(
            query,
            subject,
            hsp,
            &raw mut (*hsp).num_ident,
            align_length_ptr,
            null(),
            null_mut(),
        );
    }

    retval
}

/// Calculate number of identities and positives in an HSP and set the
///  BlastHSP::num_ident  and BlastHSP::num_positives fields
/// @param query The query sequence [in]
/// @param subject The uncompressed subject sequence [in]
/// @param hsp All information about the HSP, the output of this function will
/// be stored in its num_ident field [in|out]
/// @param score_options Scoring options [in]
/// @param align_length_ptr The alignment length, including gaps (optional) [out]
/// @param sbp Score blk containing the matrix for counting positives [in]
/// @return 0 on success, -1 on invalid parameters or error
pub unsafe extern "C-unwind" fn blast_hsp_get_num_identities_and_positives(
    query: *const u8,
    subject: *const u8,
    hsp: *mut BlastHSP,
    score_options: *const BlastScoringOptions,
    align_length_ptr: *mut i32,
    sbp: *const BlastScoreBlk,
) -> i16 {
    let mut retval: i16 = 0;

    /* Calculate alignment length and number of identical letters.
    Do not get the number of identities if the query is not available */
    if (*score_options).is_ooframe != 0 {
        retval = s_blast_hsp_get_oof_num_identities_and_positives(
            query,
            subject,
            hsp,
            (*score_options).program_number,
            &raw mut (*hsp).num_ident,
            align_length_ptr,
            sbp,
            &raw mut (*hsp).num_positives,
        );
    } else {
        retval = s_blast_hsp_get_num_identities_and_positives(
            query,
            subject,
            hsp,
            &raw mut (*hsp).num_ident,
            align_length_ptr,
            sbp,
            &raw mut (*hsp).num_positives,
        );
    }

    retval
}

pub unsafe extern "C-unwind" fn s_hsp_test(
    hsp: *const BlastHSP,
    hit_options: *const BlastHitSavingOptions,
    align_length: i32,
) -> Boolean {
    ((*hsp).num_ident as f64 * 100.0 < align_length as f64 * (*hit_options).percent_identity
        || align_length < (*hit_options).min_hit_length) as Boolean
}

/// Calculates number of identities and alignment lengths of an HSP via
/// Blast_HSPGetNumIdentities and determines whether this HSP should be kept or
/// deleted.
/// @param program_number Type of BLAST program [in]
/// @param hsp An HSP structure [in] [out]
/// @param query Query sequence [in]
/// @param subject Subject sequence [in]
/// @param score_options Scoring options, needed to distinguish the
///                      out-of-frame case. [in]
/// @param hit_options Hit saving options containing percent identity and
///                    HSP length thresholds.
/// @return FALSE if HSP passes the test, TRUE if it should be deleted.
pub unsafe extern "C-unwind" fn blast_hsp_test_identity_and_length(
    _program_number: EBlastProgramType,
    hsp: *mut BlastHSP,
    query: *const u8,
    subject: *const u8,
    score_options: *const BlastScoringOptions,
    hit_options: *const BlastHitSavingOptions,
) -> Boolean {
    let mut align_length: i32 = 0;
    let mut delete_hsp: Boolean = FALSE;
    let mut status: i16 = 0;

    debug_assert!(
        !hsp.is_null()
            && !query.is_null()
            && !subject.is_null()
            && !score_options.is_null()
            && !hit_options.is_null()
    );

    status = blast_hsp_get_num_identities(query, subject, hsp, score_options, &raw mut align_length);
    debug_assert!(status == 0);
    let _ = status; /* to pacify compiler warning */

    /* Check whether this HSP passes the percent identity and minimal hit
    length criteria, and delete it if it does not. */
    delete_hsp = s_hsp_test(hsp, hit_options, align_length);

    delete_hsp
}

/// Determines whether this HSP should be kept or
/// deleted.
/// @param hsp An HSP structure [in] [out]
/// @param hit_options Hit saving options containing percent identity and
///                    HSP length thresholds.
/// @param align_length alignment length including gaps
/// @return FALSE if HSP passes the test, TRUE if it should be deleted.
pub unsafe extern "C-unwind" fn blast_hsp_test(
    hsp: *mut BlastHSP,
    hit_options: *const BlastHitSavingOptions,
    align_length: i32,
) -> Boolean {
    s_hsp_test(hsp, hit_options, align_length)
}

/// Calculate query coverage percentage of an hsp
///  @param hsp An HSP structure [in]
///  @param query_length	Length of query [in]
///  @return percentage query coverage of the input hsp
pub unsafe extern "C-unwind" fn blast_hsp_get_query_coverage(hsp: *const BlastHSP, query_length: i32) -> f64 {
    let mut pct: f64 = 0.0;
    if query_length > 0 {
        pct = 100.0 * ((*hsp).query.end - (*hsp).query.offset) as f64 / query_length as f64;
        if pct < 99.0 {
            pct += 0.5;
        }
    }
    pct
}

/// Calculate query coverage percentage of an hsp
///  @param hsp An HSP structure [in]
///  @param min_query_coverage_pct Min query coverage pct for saving the hsp[in]
///  @param query_length	Length of query [in]
///  @return true if hsp's query coverage pct  < min_query_coverage_pct (delete hsp)
pub unsafe extern "C-unwind" fn blast_hsp_query_coverage_test(
    hsp: *mut BlastHSP,
    min_query_coverage_pct: f64,
    query_length: i32,
) -> Boolean {
    let hsp_coverage: f64 = blast_hsp_get_query_coverage(hsp, query_length);
    (hsp_coverage < min_query_coverage_pct) as Boolean
}

/// Calculate length of an HSP as length in query plus length of gaps in
/// query. If gap information is unavailable, return maximum between length in
/// query and in subject.
/// @param hsp An HSP structure [in]
/// @param length Length of this HSP [out]
/// @param gaps Total number of gaps in this HSP [out]
/// @param gap_opens Number of gap openings in this HSP [out]
pub unsafe extern "C-unwind" fn blast_hsp_calc_length_and_gaps(
    hsp: *const BlastHSP,
    length_out: *mut i32,
    gaps_out: *mut i32,
    gap_opens_out: *mut i32,
) {
    let mut length: i32 = (*hsp).query.end - (*hsp).query.offset;
    let s_length: i32 = (*hsp).subject.end - (*hsp).subject.offset;
    let mut gap_opens: i32 = 0;
    let mut gaps: i32 = 0;

    if !(*hsp).gap_info.is_null() {
        let esp: *mut GapEditScript = (*hsp).gap_info;
        let mut index: i32;
        index = 0;
        while index < (*esp).size {
            if *(*esp).op_type.offset(index as isize) == eGapAlignDel {
                length += *(*esp).num.offset(index as isize);
                gaps += *(*esp).num.offset(index as isize);
                gap_opens += 1;
            } else if *(*esp).op_type.offset(index as isize) == eGapAlignIns {
                gap_opens += 1;
                gaps += *(*esp).num.offset(index as isize);
            }
            index += 1;
        }
    } else if s_length > length {
        length = s_length;
    }

    *length_out = length;
    *gap_opens_out = gap_opens;
    *gaps_out = gaps;
}

/// Adjust start and end of an HSP in a translated sequence segment.
/// @param segment BlastSeg structure (part of BlastHSP) [in]
/// @param seq_length Length of the full sequence [in]
/// @param start Start of the alignment in this segment in nucleotide
///              coordinates, 1-offset [out]
/// @param end End of the alignment in this segment in nucleotide
///            coordinates, 1-offset [out]
pub unsafe extern "C-unwind" fn s_blast_seg_get_translated_offsets(
    segment: *const BlastSeg,
    seq_length: i32,
    start: *mut i32,
    end: *mut i32,
) {
    if (*segment).frame < 0 {
        *start = seq_length - CODON_LENGTH * (*segment).offset + (*segment).frame as i32;
        *end = seq_length - CODON_LENGTH * (*segment).end + (*segment).frame as i32 + 1;
    } else if (*segment).frame > 0 {
        *start = CODON_LENGTH * (*segment).offset + (*segment).frame as i32 - 1;
        *end = CODON_LENGTH * (*segment).end + (*segment).frame as i32 - 2;
    } else {
        *start = (*segment).offset + 1;
        *end = (*segment).end;
    }
}

/// Adjust HSP endpoint offsets according to strand/frame; return values in
/// 1-offset coordinates instead of internal 0-offset.
/// @param program Type of BLAST program [in]
/// @param hsp An HSP structure [in]
/// @param query_length Length of query [in]
/// @param subject_length Length of subject [in]
/// @param q_start Start of alignment in query [out]
/// @param q_end End of alignment in query [out]
/// @param s_start Start of alignment in subject [out]
/// @param s_end End of alignment in subject [out]
pub unsafe extern "C-unwind" fn blast_hsp_get_adjusted_offsets(
    program: EBlastProgramType,
    hsp: *mut BlastHSP,
    query_length: i32,
    subject_length: i32,
    q_start: *mut i32,
    q_end: *mut i32,
    s_start: *mut i32,
    s_end: *mut i32,
) {
    if (*hsp).gap_info.is_null() {
        *q_start = (*hsp).query.offset + 1;
        *q_end = (*hsp).query.end;
        *s_start = (*hsp).subject.offset + 1;
        *s_end = (*hsp).subject.end;
        return;
    }

    if blast_query_is_translated(program) == 0 && blast_subject_is_translated(program) == 0 {
        if (*hsp).query.frame != (*hsp).subject.frame {
            /* Blastn: if different strands, flip offsets in query; leave
            offsets in subject as they are, but change order for correct
            correspondence. */
            *q_end = query_length - (*hsp).query.offset;
            *q_start = *q_end - (*hsp).query.end + (*hsp).query.offset + 1;
            *s_end = (*hsp).subject.offset + 1;
            *s_start = (*hsp).subject.end;
        } else {
            *q_start = (*hsp).query.offset + 1;
            *q_end = (*hsp).query.end;
            *s_start = (*hsp).subject.offset + 1;
            *s_end = (*hsp).subject.end;
        }
    } else {
        s_blast_seg_get_translated_offsets(&raw mut (*hsp).query, query_length, q_start, q_end);
        s_blast_seg_get_translated_offsets(&raw mut (*hsp).subject, subject_length, q_start, s_end);
    }
}

/// Returns a buffer with a protein translated from nucleotide.
/// @param target_t SBlastTargetTranslation* with information about translation [in]
/// @param hsp The hit to work on [in]
/// @param translated_length length of the protein sequence [in]
pub unsafe extern "C-unwind" fn blast_hsp_get_target_translation(
    target_t: *mut SBlastTargetTranslation,
    hsp: *const BlastHSP,
    translated_length: *mut i32,
) -> *const u8 {
    let mut context: i32 = -1;
    let start: i32;
    let stop: i32;

    debug_assert!(!target_t.is_null());

    if hsp.is_null() {
        return null();
    }

    context = blast_frame_to_context((*hsp).subject.frame, (*target_t).program_number);
    start = *(*target_t).range.offset((2 * context) as isize);
    stop = *(*target_t).range.offset((2 * context + 1) as isize);

    /* skip translation if full translation has already been done */
    if (*target_t).partial != 0 && (start != 0 || stop < (*(*target_t).subject_blk).length / CODON_LENGTH - 3)
    {
        let k_max_translation: i32 = 99; /* Needs to be divisible by three (?) */
        let mut nucl_length: i32 = 0;
        let mut translation_length: i32 = 0;
        let mut nucl_start: i32 = 0;
        let mut nucl_end: i32 = 0;
        let mut nucl_shift: i32 = 0;
        let mut start_shift: i32 = 0;

        /* HSP coordinates are in terms of protein sequences. */
        if (*hsp).subject.offset < 0 {
            nucl_start = 0;
            nucl_end = (*(*target_t).subject_blk).length;
        } else {
            nucl_start = MAX(0, 3 * (*hsp).subject.offset - k_max_translation);
            nucl_end = MIN((*(*target_t).subject_blk).length, 3 * (*hsp).subject.end + k_max_translation);
            /* extend to the end of the sequence if close */
            if (*(*target_t).subject_blk).length - nucl_end <= 21 {
                nucl_end = (*(*target_t).subject_blk).length;
            }
        }

        nucl_length = nucl_end - nucl_start;

        translation_length = 1 + nucl_length / CODON_LENGTH;
        start_shift = nucl_start / CODON_LENGTH;

        if (*hsp).subject.frame < 0 {
            nucl_shift = (*(*target_t).subject_blk).length - nucl_start - nucl_length;
        } else {
            nucl_shift = nucl_start;
        }

        if start_shift < start || start_shift + translation_length > stop {
            /* needs re-translation */
            let mut length: i32 = 0; /* actual translation length */
            let nucl_seq: *mut u8 = (*(*target_t).subject_blk).sequence.offset(nucl_shift as isize);
            let mut nucl_seq_rev: *mut u8 = null_mut();

            *(*target_t).range.offset((2 * context) as isize) = start_shift;

            if translation_length > stop - start {
                /* needs re-allocation */
                sfree!(*(*target_t).translations.offset(context as isize));
                *(*target_t).translations.offset(context as isize) =
                    malloc((translation_length + 2) as usize).cast();
            }

            if (*hsp).subject.frame < 0 {
                /* needs reverse sequence */
                get_reverse_nucl_sequence(nucl_seq, nucl_length, &raw mut nucl_seq_rev);
            }

            length = blast_get_translation(
                nucl_seq,
                nucl_seq_rev,
                nucl_length,
                (*hsp).subject.frame,
                *(*target_t).translations.offset(context as isize),
                (*target_t).gen_code_string,
            );

            *(*target_t).range.offset((2 * context + 1) as isize) = start_shift + length;

            sfree!(nucl_seq_rev);

            /* partial translation needs to be fenced */
            if (*hsp).subject.offset >= 0 {
                *(*(*target_t).translations.offset(context as isize)).add(0) = FENCE_SENTRY as u8;
                *(*(*target_t).translations.offset(context as isize)).offset((length + 1) as isize) =
                    FENCE_SENTRY as u8;
            }
        }
    }
    if !translated_length.is_null() {
        *translated_length = *(*target_t).range.offset((2 * context + 1) as isize);
    }

    /* +1 as the first byte is a sentinel. */
    (*(*target_t).translations.offset(context as isize))
        .offset(-(*(*target_t).range.offset((2 * context) as isize) as isize))
        .add(1)
}

/// Performs the translation and coordinates adjustment, if only part of the
/// subject sequence is translated for gapped alignment.
/// @param subject_blk Subject sequence structure [in]
/// @param hsp The HSP information [in] [out]
/// @param is_ooframe Return a mixed-frame sequence if TRUE [in]
/// @param gen_code_string Database genetic code [in]
/// @param translation_buffer_ptr Pointer to buffer holding the translation [out]
/// @param subject_ptr Pointer to sequence to be passed to the gapped
///                    alignment [out]
/// @param subject_length_ptr Length of the translated sequence [out]
/// @param start_shift_ptr How far is the partial sequence shifted w.r.t. the
///                        full sequence. [out]
pub unsafe extern "C-unwind" fn blast_hsp_get_partial_subject_translation(
    subject_blk: *mut BLAST_SequenceBlk,
    hsp: *mut BlastHSP,
    is_ooframe: Boolean,
    gen_code_string: *const u8,
    translation_buffer_ptr: *mut *mut u8,
    subject_ptr: *mut *mut u8,
    subject_length_ptr: *mut i32,
    start_shift_ptr: *mut i32,
) -> i16 {
    let translation_length: i32;
    let mut translation_buffer: *mut u8;
    let subject: *mut u8;
    let mut start_shift: i32;
    let nucl_shift: i32;
    let mut status: i16 = 0;

    debug_assert!(
        !subject_blk.is_null()
            && !hsp.is_null()
            && !gen_code_string.is_null()
            && !translation_buffer_ptr.is_null()
            && !subject_ptr.is_null()
            && !subject_length_ptr.is_null()
            && !start_shift_ptr.is_null()
    );

    translation_buffer = *translation_buffer_ptr;
    sfree!(translation_buffer);

    if is_ooframe == 0 {
        start_shift = MAX(0, 3 * (*hsp).subject.offset - MAX_FULL_TRANSLATION);
        translation_length =
            MIN(3 * (*hsp).subject.end + MAX_FULL_TRANSLATION, (*subject_blk).length) - start_shift;
        if (*hsp).subject.frame > 0 {
            nucl_shift = start_shift;
        } else {
            nucl_shift = (*subject_blk).length - start_shift - translation_length;
        }
        status = blast_get_partial_translation(
            (*subject_blk).sequence_start.offset(nucl_shift as isize),
            translation_length,
            (*hsp).subject.frame,
            gen_code_string,
            &raw mut translation_buffer,
            subject_length_ptr,
            null_mut(),
        ) as i16;
        /* Below, the start_shift will be used for the protein
        coordinates, so need to divide it by 3 */
        start_shift /= CODON_LENGTH;
    } else {
        let oof_end: i32;
        oof_end = (*subject_blk).length;

        start_shift = MAX(0, (*hsp).subject.offset - MAX_FULL_TRANSLATION);
        translation_length = MIN((*hsp).subject.end + MAX_FULL_TRANSLATION, oof_end) - start_shift;
        if (*hsp).subject.frame > 0 {
            nucl_shift = start_shift;
        } else {
            nucl_shift = oof_end - start_shift - translation_length;
        }
        status = blast_get_partial_translation(
            (*subject_blk).sequence_start.offset(nucl_shift as isize),
            translation_length,
            (*hsp).subject.frame,
            gen_code_string,
            null_mut(),
            subject_length_ptr,
            &raw mut translation_buffer,
        ) as i16;
    }
    (*hsp).subject.offset -= start_shift;
    (*hsp).subject.end -= start_shift;
    (*hsp).subject.gapped_start -= start_shift;
    *translation_buffer_ptr = translation_buffer;
    *start_shift_ptr = start_shift;

    if is_ooframe == 0 {
        subject = translation_buffer.add(1);
    } else {
        subject = translation_buffer.offset(CODON_LENGTH as isize);
    }
    *subject_ptr = subject;

    status
}

/// Adjusts offsets if partial sequence was used for extension.
/// @param hsp The hit to work on [in][out]
/// @param start_shift amount of database sequence not used for extension. [in]
pub unsafe extern "C-unwind" fn blast_hsp_adjust_subject_offset(hsp: *mut BlastHSP, start_shift: i32) {
    /* Adjust subject offsets if shifted (partial) sequence was used
    for extension */
    if start_shift > 0 {
        (*hsp).subject.offset += start_shift;
        (*hsp).subject.end += start_shift;
        (*hsp).subject.gapped_start += start_shift;
    }
}

pub unsafe extern "C" fn score_compare_hs_ps(h1: *const c_void, h2: *const c_void) -> i32 {
    let hsp1: *mut BlastHSP;
    let hsp2: *mut BlastHSP; /* the HSPs to be compared */
    let mut result: i32 = 0; /* the result of the comparison */

    hsp1 = *h1.cast_mut().cast();
    hsp2 = *h2.cast_mut().cast();

    /* Null HSPs are "greater" than any non-null ones, so they go to the end
    of a sorted list. */
    if hsp1.is_null() && hsp2.is_null() {
        return 0;
    } else if hsp1.is_null() {
        return 1;
    } else if hsp2.is_null() {
        return -1;
    }

    if 0 == ({
        result = BLAST_CMP((*hsp2).score, (*hsp1).score);
        result
    }) && 0
        == ({
            result = BLAST_CMP((*hsp1).subject.offset, (*hsp2).subject.offset);
            result
        })
        && 0 == ({
            result = BLAST_CMP((*hsp2).subject.end, (*hsp1).subject.end);
            result
        })
        && 0 == ({
            result = BLAST_CMP((*hsp1).query.offset, (*hsp2).query.offset);
            result
        })
    {
        /* if all other test can't distinguish the HSPs, then the final
        test is the result */
        result = BLAST_CMP((*hsp2).query.end, (*hsp1).query.end);
    }
    result
}

/// Check if HSP list is sorted by score.
/// @param hsp_list The list to check [in]
/// @return TRUE if sorted, FALSE if not.
pub unsafe extern "C-unwind" fn blast_hsp_list_is_sorted_by_score(hsp_list: *const BlastHSPList) -> Boolean {
    let mut index: i32;

    if hsp_list.is_null() || (*hsp_list).hspcnt <= 1 {
        return TRUE;
    }

    index = 0;
    while index < (*hsp_list).hspcnt - 1 {
        if score_compare_hs_ps(
            (*hsp_list).hsp_array.offset(index as isize).cast(),
            (*hsp_list).hsp_array.offset((index + 1) as isize).cast(),
        ) > 0
        {
            return FALSE;
        }
        index += 1;
    }
    TRUE
}

/// Sort the HSPs in an HSP list by score. This type of sorting is done before
/// the e-values are calcaulted, and also at the beginning of the traceback stage,
/// where it is needed to eliminate the effects of wrong score order because of
/// application of sum statistics.
/// Checks if the HSP array is already sorted before proceeding with quicksort.
/// @param hsp_list Structure containing array of HSPs to be sorted. [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_list_sort_by_score(hsp_list: *mut BlastHSPList) {
    if hsp_list.is_null() || (*hsp_list).hspcnt <= 1 {
        return;
    }

    if blast_hsp_list_is_sorted_by_score(hsp_list) == 0 {
        qsort(
            (*hsp_list).hsp_array.cast(),
            (*hsp_list).hspcnt as usize,
            size_of::<*mut BlastHSP>(),
            Some(score_compare_hs_ps),
        );
    }
}

/// Compares 2 evalues, consider them equal if both are close enough to zero.
/// @param evalue1 First evalue [in]
/// @param evalue2 Second evalue [in]
pub unsafe extern "C-unwind" fn s_evalue_comp(evalue1: f64, evalue2: f64) -> i32 {
    let epsilon: f64 = 1.0e-180;
    if evalue1 < epsilon && evalue2 < epsilon {
        return 0;
    }

    if evalue1 < evalue2 {
        return -1;
    } else if evalue1 > evalue2 {
        return 1;
    } else {
        return 0;
    }
}

/// Comparison callback function for sorting HSPs by e-value and score, before
/// saving BlastHSPList in a BlastHitList. E-value has priority over score,
/// because lower scoring HSPs might have lower e-values, if they are linked
/// with sum statistics.
/// E-values are compared only up to a certain precision.
/// @param v1 Pointer to first HSP [in]
/// @param v2 Pointer to second HSP [in]
pub unsafe extern "C" fn s_evalue_compare_hs_ps(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let mut retval: i32 = 0;

    h1 = *v1.cast_mut().cast();
    h2 = *v2.cast_mut().cast();

    /* Check if one or both of these are null. Those HSPs should go to the end */
    if h1.is_null() && h2.is_null() {
        return 0;
    } else if h1.is_null() {
        return 1;
    } else if h2.is_null() {
        return -1;
    }

    retval = s_evalue_comp((*h1).evalue, (*h2).evalue);
    if retval != 0 {
        return retval;
    }

    score_compare_hs_ps(v1, v2)
}

/// Sort the HSPs in an HSP list by e-value, with scores and other criteria
/// used to resolve ties. Checks if the HSP array is already sorted before
/// proceeding with quicksort.
/// @param hsp_list Structure containing array of HSPs to be sorted. [in] [out]
pub unsafe extern "C-unwind" fn blast_hsp_list_sort_by_evalue(hsp_list: *mut BlastHSPList) {
    if hsp_list.is_null() {
        return;
    }

    if (*hsp_list).hspcnt > 1 {
        let mut index: i32;
        let hsp_array: *mut *mut BlastHSP = (*hsp_list).hsp_array;
        /* First check if HSP array is already sorted. */
        index = 0;
        while index < (*hsp_list).hspcnt - 1 {
            if s_evalue_compare_hs_ps(
                hsp_array.offset(index as isize).cast(),
                hsp_array.offset((index + 1) as isize).cast(),
            ) > 0
            {
                break;
            }
            index += 1;
        }
        /* Sort the HSP array if it is not sorted yet. */
        if index < (*hsp_list).hspcnt - 1 {
            qsort(
                (*hsp_list).hsp_array.cast(),
                (*hsp_list).hspcnt as usize,
                size_of::<*mut BlastHSP>(),
                Some(s_evalue_compare_hs_ps),
            );
        }
    }
}

/// Retrieve the starting diagonal of an HSP
/// @param hsp The target HSP
/// @return The starting diagonal
pub unsafe extern "C-unwind" fn s_hsp_start_diag(hsp: *const BlastHSP) -> i32 {
    (*hsp).query.offset - (*hsp).subject.offset
}

/// Retrieve the ending diagonal of an HSP
/// @param hsp The target HSP
/// @return The ending diagonal
pub unsafe extern "C-unwind" fn s_hsp_end_diag(hsp: *const BlastHSP) -> i32 {
    (*hsp).query.end - (*hsp).subject.end
}

/// Given two hits, check if the hits can be merged and do
/// the merge if so. Hits must not contain traceback
/// @param hsp1 The first hit. If merging happens, this hit is
///             overwritten with the merged version [in][out]
/// @param hsp2 The second hit [in]
/// @return TRUE if a merge was performed, FALSE if not
pub unsafe extern "C-unwind" fn s_blast_merge_two_hs_ps(
    hsp1: *mut BlastHSP,
    hsp2: *mut BlastHSP,
    allow_gap: Boolean,
) -> Boolean {
    debug_assert!((*hsp1).gap_info.is_null() || (*hsp2).gap_info.is_null());

    /* do not merge off-diagonal hsps for ungapped search */
    if allow_gap == 0
        && (*hsp1).subject.offset - (*hsp2).subject.offset - (*hsp1).query.offset + (*hsp2).query.offset != 0
    {
        return FALSE;
    }

    if (*hsp1).subject.frame != (*hsp2).subject.frame {
        return FALSE;
    }

    /* combine the boundaries of the two HSPs,
    assuming they intersect at all */
    if CONTAINED_IN_HSP(
        (*hsp1).query.offset,
        (*hsp1).query.end,
        (*hsp2).query.offset,
        (*hsp1).subject.offset,
        (*hsp1).subject.end,
        (*hsp2).subject.offset,
    ) != 0
        || CONTAINED_IN_HSP(
            (*hsp1).query.offset,
            (*hsp1).query.end,
            (*hsp2).query.end,
            (*hsp1).subject.offset,
            (*hsp1).subject.end,
            (*hsp2).subject.end,
        ) != 0
    {
        let score_density: f64 = ((*hsp1).score + (*hsp2).score) as f64 * 1.0
            / ((*hsp1).query.end - (*hsp1).query.offset + ((*hsp2).query.end - (*hsp2).query.offset)) as f64;
        (*hsp1).query.offset = MIN((*hsp1).query.offset, (*hsp2).query.offset);
        (*hsp1).subject.offset = MIN((*hsp1).subject.offset, (*hsp2).subject.offset);
        (*hsp1).query.end = MAX((*hsp1).query.end, (*hsp2).query.end);
        (*hsp1).subject.end = MAX((*hsp1).subject.end, (*hsp2).subject.end);
        if (*hsp2).score > (*hsp1).score {
            (*hsp1).query.gapped_start = (*hsp2).query.gapped_start;
            (*hsp1).subject.gapped_start = (*hsp2).subject.gapped_start;
            (*hsp1).score = (*hsp2).score;
        }

        (*hsp1).score =
            MAX((score_density * ((*hsp1).query.end - (*hsp1).query.offset) as f64) as i32, (*hsp1).score);
        return TRUE;
    }

    FALSE
}

/// Maximal diagonal distance between HSP starting offsets, within which HSPs
/// from search of different chunks of subject sequence are considered for
/// merging.
pub const OVERLAP_DIAG_CLOSE: i32 = 10;

/// Functions manipulating BlastHSPList's
pub unsafe extern "C-unwind" fn blast_hsp_list_free(mut hsp_list: *mut BlastHSPList) -> *mut BlastHSPList {
    let mut index: i32;

    if hsp_list.is_null() {
        return hsp_list;
    }

    index = 0;
    while index < (*hsp_list).hspcnt {
        blast_hsp_free(*(*hsp_list).hsp_array.offset(index as isize));
        index += 1;
    }
    sfree!((*hsp_list).hsp_array);

    sfree!(hsp_list);
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_hsp_list_new(hsp_max: i32) -> *mut BlastHSPList {
    let hsp_list: *mut BlastHSPList = calloc(1, size_of::<BlastHSPList>()).cast();
    let k_default_allocated: i32 = 100;

    /* hsp_max is max number of HSP's allowed in an HSP list;
    INT4_MAX taken as infinity. */
    (*hsp_list).hsp_max = INT4_MAX;
    if hsp_max > 0 {
        (*hsp_list).hsp_max = hsp_max;
    }

    (*hsp_list).allocated = MIN(k_default_allocated, (*hsp_list).hsp_max);

    (*hsp_list).hsp_array = calloc((*hsp_list).allocated as usize, size_of::<*mut BlastHSP>()).cast();

    hsp_list
}

/// Returns true if the BlastHSPList contains no HSPs
/// @param hsp_list list of HSPs to examine [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_is_empty(hsp_list: *const BlastHSPList) -> Boolean {
    (if !hsp_list.is_null() && (*hsp_list).hspcnt == 0 { TRUE as i32 } else { FALSE as i32 }) as Boolean
}

pub unsafe extern "C-unwind" fn blast_hsp_list_dup(hsp_list: *const BlastHSPList) -> *mut BlastHSPList {
    let mut rv: *mut BlastHSPList = null_mut();

    if !hsp_list.is_null() {
        let mut index: i32 = 0;
        let num: i32 = (*hsp_list).hspcnt;

        rv = malloc(size_of::<BlastHSPList>()).cast();
        *rv = *hsp_list;

        if num != 0 {
            (*rv).hsp_array = malloc(size_of::<*mut BlastHSP>() * num as usize).cast();

            index = 0;
            while index < (*hsp_list).hspcnt {
                let h: *mut BlastHSP = *(*hsp_list).hsp_array.offset(index as isize);
                let h2: *mut *mut BlastHSP = (*rv).hsp_array.offset(index as isize);

                if !h.is_null() {
                    *h2 = malloc(size_of::<BlastHSP>()).cast();
                    **h2 = *h;
                } else {
                    *h2 = null_mut();
                }
                index += 1;
            }
        }
    }

    rv
}

/// Swaps the two HSP lists via structure assignment
pub unsafe extern "C-unwind" fn blast_hsp_list_swap(list1: *mut BlastHSPList, list2: *mut BlastHSPList) {
    let mut tmp: BlastHSPList = core::mem::zeroed();

    tmp = *list1;
    *list1 = *list2;
    *list2 = tmp;
}

/// This is a copy of a static function from ncbimisc.c.
/// Turns array into a heap with respect to a given comparison function.
pub unsafe extern "C-unwind" fn s_heapify(
    base0: *mut c_char,
    mut base: *mut c_char,
    lim: *mut c_char,
    last: *mut c_char,
    width: usize,
    compar: Option<unsafe extern "C" fn(*const c_void, *const c_void) -> i32>,
) {
    let mut i: usize;
    let mut ch: c_char;
    let mut left_son: *mut c_char;
    let mut large_son: *mut c_char;

    left_son = base0.offset((2 * base.offset_from(base0) as c_long) as isize).add(width);
    while base <= lim {
        if left_son == last {
            large_son = left_son;
        } else {
            large_son = if (compar.unwrap_unchecked())(left_son.cast(), left_son.add(width).cast()) >= 0 {
                left_son
            } else {
                left_son.add(width)
            };
        }
        if (compar.unwrap_unchecked())(base.cast(), large_son.cast()) < 0 {
            i = 0;
            while i < width {
                ch = *base.add(i);
                *base.add(i) = *large_son.add(i);
                *large_son.add(i) = ch;
                i += 1;
            }
            base = large_son;
            left_son = base0.offset((2 * base.offset_from(base0) as c_long) as isize).add(width);
        } else {
            break;
        }
    }
}

/// Creates a heap of elements based on a comparison function.
/// @param b An array [in] [out]
/// @param nel Number of elements in b [in]
/// @param width The size of each element [in]
/// @param compar Callback to compare two heap elements [in]
pub unsafe extern "C-unwind" fn s_create_heap(
    b: *mut c_void,
    nel: usize,
    width: usize,
    compar: Option<unsafe extern "C" fn(*const c_void, *const c_void) -> i32>,
) {
    let mut base: *mut c_char = b.cast();
    let mut i: usize;
    let base0: *mut c_char = base;
    let lim: *mut c_char;
    let basef: *mut c_char;

    if nel < 2 {
        return;
    }

    lim = base.add((nel - 2) / 2 * width);
    basef = base.add((nel - 1) * width);
    i = nel / 2;
    base = base0.add((i - 1) * width);
    while i > 0 {
        s_heapify(base0, base, lim, basef, width, compar);
        i -= 1;
        base = base.sub(width);
    }
}

/// Given a BlastHSPList* with a heapified HSP array, check whether the
/// new HSP is better than the worst scoring.  If it is, then remove the
/// worst scoring and insert, otherwise free the new one.
/// HSP and insert the new HSP in the heap.
/// @param hsp_list Contains all HSPs for a given subject. [in] [out]
/// @param hsp A pointer to new HSP to be inserted into the HSP list [in] [out]
pub unsafe extern "C-unwind" fn s_blast_hsp_list_insert_hsp_in_heap(
    hsp_list: *mut BlastHSPList,
    hsp: *mut *mut BlastHSP,
) {
    let hsp_array: *mut *mut BlastHSP = (*hsp_list).hsp_array;
    if score_compare_hs_ps(hsp.cast(), hsp_array.add(0).cast()) > 0 {
        blast_hsp_free(*hsp);
        return;
    } else {
        blast_hsp_free(*hsp_array.add(0));
    }

    *hsp_array.add(0) = *hsp;
    if (*hsp_list).hspcnt >= 2 {
        s_heapify(
            hsp_array.cast(),
            hsp_array.cast(),
            hsp_array.offset(((*hsp_list).hspcnt / 2 - 1) as isize).cast(),
            hsp_array.offset(((*hsp_list).hspcnt - 1) as isize).cast(),
            size_of::<*mut BlastHSP>(),
            Some(score_compare_hs_ps),
        );
    }
}

/// Gets the best (lowest) evalue from the BlastHSPList.
/// @param hsp_list object containing the evalues [in]
/// @return TRUE if OK, FALSE otherwise.
pub unsafe extern "C-unwind" fn s_blast_get_best_evalue(hsp_list: *const BlastHSPList) -> f64 {
    let mut index: i32 = 0;
    let mut best_evalue: f64 = INT4_MAX as f64;

    index = 0;
    while index < (*hsp_list).hspcnt {
        best_evalue = MIN((**(*hsp_list).hsp_array.offset(index as isize)).evalue, best_evalue);
        index += 1;
    }

    best_evalue
}

/// Comments in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hsp_list_save_hsp(
    hsp_list: *mut BlastHSPList,
    mut new_hsp: *mut BlastHSP,
) -> i16 {
    let mut hsp_array: *mut *mut BlastHSP;
    let hspcnt: i32;
    let mut hsp_allocated: i32; /* how many hsps are in the array. */
    let mut status: i16 = 0;

    hspcnt = (*hsp_list).hspcnt;
    hsp_allocated = (*hsp_list).allocated;
    hsp_array = (*hsp_list).hsp_array;

    /* Check if list is already full, then reallocate. */
    if hspcnt >= hsp_allocated && (*hsp_list).do_not_reallocate == FALSE {
        let new_allocated: i32 = MIN(2 * (*hsp_list).allocated, (*hsp_list).hsp_max);
        if new_allocated > (*hsp_list).allocated {
            hsp_array = realloc(hsp_array.cast(), new_allocated as usize * size_of::<*mut BlastHSP>()).cast();
            if hsp_array.is_null() {
                (*hsp_list).do_not_reallocate = TRUE;
                hsp_array = (*hsp_list).hsp_array;
                /* Return a non-zero status, because restriction on number
                of HSPs here is a result of memory allocation failure. */
                status = -1;
            } else {
                (*hsp_list).hsp_array = hsp_array;
                (*hsp_list).allocated = new_allocated;
                hsp_allocated = new_allocated;
            }
        } else {
            (*hsp_list).do_not_reallocate = TRUE;
        }
        /* If it is the first time when the HSP array is filled to capacity,
        create a heap now. */
        if (*hsp_list).do_not_reallocate != 0 {
            s_create_heap(
                hsp_array.cast(),
                hspcnt as usize,
                size_of::<*mut BlastHSP>(),
                Some(score_compare_hs_ps),
            );
        }
    }

    /* If there is space in the allocated HSP array, simply save the new HSP.
    Othewise, if the new HSP has lower score than the worst HSP in the heap,
    then delete it, else insert it in the heap. */
    if hspcnt < hsp_allocated {
        *hsp_array.offset((*hsp_list).hspcnt as isize) = new_hsp;
        (*hsp_list).hspcnt += 1;
        return status;
    } else {
        /* Insert the new HSP in heap. */
        s_blast_hsp_list_insert_hsp_in_heap(hsp_list, &raw mut new_hsp);
    }

    status
}

/// Calculate the expected values for all HSPs in a hit list, without using
/// the sum statistics. In case of multiple queries, the offsets are assumed
/// to be already adjusted to individual query coordinates, and the contexts
/// are set for each HSP.
/// @param program_number Type of BLAST program [in]
/// @param query_info Auxiliary query information - needed only for effective
///                   search space calculation if it is not provided [in]
/// @param subject_length Subject length - needed for Spouge's new FSC [in]
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param gapped_calculation Is this for a gapped or ungapped search? [in]
/// @param RPS_prelim Is this for a RPS preliminary search? [in]
/// @param sbp Structure containing statistical information [in]
/// @param gap_decay_rate Adjustment parameter to compensate for the effects of
/// performing multiple tests when linking HSPs. No adjustment is made if 0. [in]
/// @param scaling_factor Scaling factor by which Lambda should be divided. Used in
///                       RPS BLAST only; should be set to 1.0 in other cases. [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_get_evalues(
    program_number: EBlastProgramType,
    query_info: *const BlastQueryInfo,
    subject_length: i32,
    hsp_list: *mut BlastHSPList,
    gapped_calculation: Boolean,
    rps_prelim: Boolean,
    sbp: *const BlastScoreBlk,
    gap_decay_rate: f64,
    scaling_factor: f64,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let kbp: *mut *mut Blast_KarlinBlk;
    let hsp_cnt: i32;
    let mut index: i32;
    let mut kbp_context: i32;
    let mut score: i32;
    let mut gap_decay_divisor: f64 = 1.0;
    let is_rps: Boolean = blast_program_is_rps_blast(program_number);

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    kbp = if gapped_calculation != 0 { (*sbp).kbp_gap } else { (*sbp).kbp };
    hsp_cnt = (*hsp_list).hspcnt;
    hsp_array = (*hsp_list).hsp_array;

    if gap_decay_rate != 0.0 {
        gap_decay_divisor = blast_gap_decay_divisor(gap_decay_rate, 1);
    }

    index = 0;
    while index < hsp_cnt {
        hsp = *hsp_array.offset(index as isize);

        debug_assert!(!hsp.is_null());
        debug_assert!(scaling_factor != 0.0);
        /* Divide Lambda by the scaling factor, so e-value is
        calculated correctly from a scaled score. This is needed only
        for RPS BLAST, where scores are scaled, but Lambda is not. */
        kbp_context = (*hsp).context;
        if rps_prelim != 0 {
            /* All kbp in preliminary stage are equivalent.  However, some
            may be invalid.  Search for the first populated kbp */
            let mut i: i32;
            i = 0;
            while i < (*sbp).number_of_contexts {
                if !(*kbp.offset(i as isize)).is_null() {
                    break;
                }
                i += 1;
            }
            kbp_context = i;
        }
        debug_assert!(!(*kbp.offset(kbp_context as isize)).is_null());
        (**kbp.offset(kbp_context as isize)).lambda /= scaling_factor;

        /* Round score down to even number for E-value calculations only. */
        /* Added 2018/5/16 by rackerst, SB-2303 */
        score = (*hsp).score;
        if !hsp_list.is_null() && (*hsp_list).hspcnt != 0 && gapped_calculation != 0 && (*sbp).round_down != 0
        {
            score &= !1i32;
        }

        if !(*sbp).gbp.is_null() {
            /* Only try Spouge's method if gumbel parameters are available */
            if is_rps == 0 {
                (*hsp).evalue = blast_spouge_sto_e(
                    score,
                    *kbp.offset(kbp_context as isize),
                    (*sbp).gbp,
                    (*(*query_info).contexts.offset((*hsp).context as isize)).query_length,
                    subject_length,
                );
            } else {
                /* for RPS blast, query and subject is swapped */
                (*hsp).evalue = blast_spouge_sto_e(
                    score,
                    *kbp.offset(kbp_context as isize),
                    (*sbp).gbp,
                    subject_length,
                    (*(*query_info).contexts.offset((*hsp).context as isize)).query_length,
                );
            }
        } else {
            /* Get effective search space from the query information block */
            (*hsp).evalue = blast_karlin_sto_e_simple(
                score,
                *kbp.offset(kbp_context as isize),
                (*(*query_info).contexts.offset((*hsp).context as isize)).eff_searchsp,
            );
        }

        (*hsp).evalue /= gap_decay_divisor;
        /* Put back the unscaled value of Lambda. */
        (**kbp.offset(kbp_context as isize)).lambda *= scaling_factor;
        index += 1;
    }

    /* Assign the best e-value field. Here the best e-value will always be
    attained for the first HSP in the list. Check that the incoming
    HSP list is properly sorted by score. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(hsp_list) != 0);
    (*hsp_list).best_evalue = s_blast_get_best_evalue(hsp_list);

    0
}

/// Calculate bit scores from raw scores in an HSP list.
/// @param hsp_list List of HSPs [in] [out]
/// @param gapped_calculation Is this a gapped search? [in]
/// @param sbp Scoring block with statistical parameters [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_get_bit_scores(
    hsp_list: *mut BlastHSPList,
    gapped_calculation: Boolean,
    sbp: *const BlastScoreBlk,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let kbp: *mut *mut Blast_KarlinBlk;
    let mut index: i32;

    if hsp_list.is_null() {
        return 1;
    }

    kbp = if gapped_calculation != 0 { (*sbp).kbp_gap } else { (*sbp).kbp };

    index = 0;
    while index < (*hsp_list).hspcnt {
        hsp = *(*hsp_list).hsp_array.offset(index as isize);
        debug_assert!(!hsp.is_null());
        (*hsp).bit_score = ((*hsp).score as f64 * (**kbp.offset((*hsp).context as isize)).lambda
            - (**kbp.offset((*hsp).context as isize)).log_k)
            / NCBIMATH_LN2;
        index += 1;
    }

    0
}

/// Calculate bit scores from raw scores in an HSP list for a PHI BLAST search.
/// @param hsp_list List of HSPs [in] [out]
/// @param sbp Scoring block with statistical parameters [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_phi_get_bit_scores(
    hsp_list: *mut BlastHSPList,
    sbp: *mut BlastScoreBlk,
) {
    let mut index: i32;

    let lambda: f64;
    let log_c: f64;

    debug_assert!(!sbp.is_null() && !(*sbp).kbp_gap.is_null() && !(*(*sbp).kbp_gap.add(0)).is_null());

    lambda = (**(*sbp).kbp_gap.add(0)).lambda;
    log_c = log((**(*sbp).kbp_gap.add(0)).param_c);

    index = 0;
    while index < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(index as isize);
        debug_assert!(!hsp.is_null());
        (*hsp).bit_score =
            ((*hsp).score as f64 * lambda - log_c - log(1.0 + (*hsp).score as f64 * lambda)) / NCBIMATH_LN2;
        index += 1;
    }
}

/// Calculate e-values for a PHI BLAST HSP list.
/// @param hsp_list HSP list found by PHI BLAST [in] [out]
/// @param sbp Scoring block with statistical parameters [in]
/// @param query_info Structure containing information about pattern counts [in]
/// @param pattern_blk Structure containing information about pattern hits in db [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_phi_get_evalues(
    hsp_list: *mut BlastHSPList,
    sbp: *mut BlastScoreBlk,
    query_info: *const BlastQueryInfo,
    pattern_blk: *const SPHIPatternSearchBlk,
) {
    let mut index: i32;
    let mut hsp: *mut BlastHSP;

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return;
    }

    index = 0;
    while index < (*hsp_list).hspcnt {
        hsp = *(*hsp_list).hsp_array.offset(index as isize);
        s_hspphi_get_evalue(hsp, sbp, query_info, pattern_blk);
        index += 1;
    }
    /* The best e-value is the one for the highest scoring HSP, which
    must be the first in the list. Check that HSPs are sorted by score
    to make sure this assumption is correct. */
    debug_assert!(blast_hsp_list_is_sorted_by_score(hsp_list) != 0);
    (*hsp_list).best_evalue = s_blast_get_best_evalue(hsp_list);
}

/// Discard the HSPs above the e-value threshold from the HSP list
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param hit_options Options block containing the e-value cut-off [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_reap_by_evalue(
    hsp_list: *mut BlastHSPList,
    hit_options: *const BlastHitSavingOptions,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let mut hsp_cnt: i32 = 0;
    let mut index: i32;
    let cutoff: f64;

    if hsp_list.is_null() {
        return 0;
    }

    cutoff = (*hit_options).expect_value;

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

/// Discard the HSPs below the min query coverage pct from the HSP list
/// @param hsp_list List of HSPs for one subject sequence [in] [out]
/// @param hit_options Options block containing the min query coverage pct [in]
/// @param query_info Structure containing information about the queries  [in]
/// @param program_number Type of BLAST program.
pub unsafe extern "C-unwind" fn blast_hsp_list_reap_by_query_coverage(
    hsp_list: *mut BlastHSPList,
    hit_options: *const BlastHitSavingOptions,
    query_info: *const BlastQueryInfo,
    _program_number: EBlastProgramType,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let mut hsp_cnt: i32 = 0;
    let mut index: i32;
    let mut removed: Boolean = FALSE;

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 || (*hit_options).query_cov_hsp_perc == 0.0 {
        return 0;
    }

    hsp_array = (*hsp_list).hsp_array;
    index = 0;
    while index < (*hsp_list).hspcnt {
        hsp = *hsp_array.offset(index as isize);
        debug_assert!(!hsp.is_null());
        if blast_hsp_query_coverage_test(
            hsp,
            (*hit_options).query_cov_hsp_perc,
            (*(*query_info).contexts.offset((*hsp).context as isize)).query_length,
        ) != 0
        {
            *hsp_array.offset(index as isize) = blast_hsp_free(*hsp_array.offset(index as isize));
            removed = TRUE;
        } else {
            if index > hsp_cnt {
                *hsp_array.offset(hsp_cnt as isize) = *hsp_array.offset(index as isize);
            }
            hsp_cnt += 1;
        }
        index += 1;
    }

    (*hsp_list).hspcnt = hsp_cnt;

    if removed != 0 {
        (*hsp_list).best_evalue = s_blast_get_best_evalue(hsp_list);
    }

    0
}

pub unsafe extern "C-unwind" fn blast_trim_hsp_list_by_max_hsps(
    hsp_list: *mut BlastHSPList,
    hit_options: *const BlastHitSavingOptions,
) -> i16 {
    let hsp_array: *mut *mut BlastHSP;
    let mut index: i32;
    let hsp_max: i32;

    if hsp_list.is_null()
        || (*hit_options).max_hsps_per_subject == 0
        || (*hsp_list).hspcnt <= (*hit_options).max_hsps_per_subject
    {
        return 0;
    }

    hsp_max = (*hit_options).max_hsps_per_subject;
    hsp_array = (*hsp_list).hsp_array;
    index = hsp_max;
    while index < (*hsp_list).hspcnt {
        *hsp_array.offset(index as isize) = blast_hsp_free(*hsp_array.offset(index as isize));
        index += 1;
    }

    (*hsp_list).hspcnt = hsp_max;
    0
}

/// Same as Blast_HSPListReapByEvalue() except that it uses
///  the raw score of the hit and the HitSavingOptions->cutoff_score
///  to filter out hits. -RMH-
pub unsafe extern "C-unwind" fn blast_hsp_list_reap_by_raw_score(
    hsp_list: *mut BlastHSPList,
    hit_options: *const BlastHitSavingOptions,
) -> i16 {
    let mut hsp: *mut BlastHSP;
    let hsp_array: *mut *mut BlastHSP;
    let mut hsp_cnt: i32 = 0;
    let mut index: i32;

    if hsp_list.is_null() {
        return 0;
    }

    hsp_array = (*hsp_list).hsp_array;
    index = 0;
    while index < (*hsp_list).hspcnt {
        hsp = *hsp_array.offset(index as isize);

        debug_assert!(!hsp.is_null());

        if (*hsp).score < (*hit_options).cutoff_score {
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

/// callback used to sort HSP lists in order of increasing OID
/// @param x First HSP list [in]
/// @param y Second HSP list [in]
/// @return compare result
pub unsafe extern "C" fn s_sort_hsp_list_by_oid(x: *const c_void, y: *const c_void) -> i32 {
    let xx: *mut *mut BlastHSPList = x.cast_mut().cast();
    let yy: *mut *mut BlastHSPList = y.cast_mut().cast();
    (**xx).oid - (**yy).oid
}

/// Combine two hitlists; both HitLists must contain HSPs that
/// represent alignments to the same query sequence
/// @param old_hit_list_ptr Pointer to original HitList, will be NULLed
///                          out on return [in|out]
/// @param combined_hit_list_ptr Pointer to the combined HitList [in|out]
/// t* @param contexts_per_query The number of different contexts that can
///             occur in hits from old_hit_list and combined_hit_list [in]
/// @param split_offsets the query offset that marks the boundary between
///             combined_hit_list and old_hit_list. HSPs in old_hit_list
///             that hit to context i are assumed to lie to the right
///             of split_offsets[i] [in]
/// @param chunk_overlap_size The length of the overlap region between the
///                    sequence region containing hit_list and that
///                    containing combined_hit_list [in]
/// @param allow_gap Allow merging HSPs at different diagonals [in]
pub unsafe extern "C-unwind" fn blast_hit_list_merge(
    old_hit_list_ptr: *mut *mut BlastHitList,
    combined_hit_list_ptr: *mut *mut BlastHitList,
    contexts_per_query: i32,
    split_offsets: *mut i32,
    chunk_overlap_size: i32,
    allow_gap: Boolean,
) -> i16 {
    let mut i: i32;
    let mut j: i32;
    let mut query_is_split: Boolean;
    let hitlist1: *mut BlastHitList = *old_hit_list_ptr;
    let hitlist2: *mut BlastHitList = *combined_hit_list_ptr;
    let new_hitlist: *mut BlastHitList;
    let num_hsplists1: i32;
    let num_hsplists2: i32;

    if hitlist1.is_null() {
        return 0;
    }
    if hitlist2.is_null() {
        *combined_hit_list_ptr = hitlist1;
        *old_hit_list_ptr = null_mut();
        return 0;
    }
    num_hsplists1 = (*hitlist1).hsplist_count;
    num_hsplists2 = (*hitlist2).hsplist_count;
    new_hitlist = blast_hit_list_new((*hitlist1).hsplist_max);

    /* sort the lists of HSPs by oid */
    if num_hsplists1 > 1 {
        qsort(
            (*hitlist1).hsplist_array.cast(),
            num_hsplists1 as usize,
            size_of::<*mut BlastHSPList>(),
            Some(s_sort_hsp_list_by_oid),
        );
    }
    if num_hsplists2 > 1 {
        qsort(
            (*hitlist2).hsplist_array.cast(),
            num_hsplists2 as usize,
            size_of::<*mut BlastHSPList>(),
            Some(s_sort_hsp_list_by_oid),
        );
    }

    /* find out if the two hitlists contain hits for a single
    (split) query sequence */
    query_is_split = FALSE;
    i = 0;
    while i < contexts_per_query {
        if *split_offsets.offset(i as isize) > 0 {
            query_is_split = TRUE;
            break;
        }
        i += 1;
    }
    debug_assert!(chunk_overlap_size != 0);

    /* merge the HSPlists of the two HitLists */
    j = 0;
    i = j;
    while i < num_hsplists1 && j < num_hsplists2 {
        let hsplist1: *mut BlastHSPList = *(*hitlist1).hsplist_array.offset(i as isize);
        let hsplist2: *mut BlastHSPList = *(*hitlist2).hsplist_array.offset(j as isize);

        if (*hsplist1).oid < (*hsplist2).oid {
            blast_hit_list_update(new_hitlist, hsplist1);
            i += 1;
        } else if (*hsplist1).oid > (*hsplist2).oid {
            blast_hit_list_update(new_hitlist, hsplist2);
            j += 1;
        } else {
            /* the old and new Hitlists contain hits to the same
            DB sequence, and these must be merged. */
            if query_is_split != 0 {
                blast_hsp_lists_merge(
                    (*hitlist1).hsplist_array.offset(i as isize),
                    (*hitlist2).hsplist_array.offset(j as isize),
                    (*hsplist2).hsp_max,
                    split_offsets,
                    contexts_per_query,
                    chunk_overlap_size,
                    allow_gap,
                    FALSE,
                );
            } else {
                blast_hsp_list_append(
                    (*hitlist1).hsplist_array.offset(i as isize),
                    (*hitlist2).hsplist_array.offset(j as isize),
                    (*hsplist2).hsp_max,
                );
            }
            blast_hit_list_update(new_hitlist, *(*hitlist2).hsplist_array.offset(j as isize));
            i += 1;
            j += 1;
        }
    }
    while i < num_hsplists1 {
        let hsplist1: *mut BlastHSPList = *(*hitlist1).hsplist_array.offset(i as isize);
        blast_hit_list_update(new_hitlist, hsplist1);
        i += 1;
    }
    while j < num_hsplists2 {
        let hsplist2: *mut BlastHSPList = *(*hitlist2).hsplist_array.offset(j as isize);
        blast_hit_list_update(new_hitlist, hsplist2);
        j += 1;
    }
    (*hitlist1).hsplist_count = 0;
    blast_hit_list_free(hitlist1);
    (*hitlist2).hsplist_count = 0;
    blast_hit_list_free(hitlist2);

    *old_hit_list_ptr = null_mut();
    *combined_hit_list_ptr = new_hitlist;
    0
}

/// See description in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hsp_list_purge_null_hs_ps(hsp_list: *mut BlastHSPList) -> i16 {
    let mut index: i32;
    let mut index1: i32; /* loop indices. */
    let hspcnt: i32; /* total number of HSP's to iterate over. */
    let hsp_array: *mut *mut BlastHSP; /* hsp_array to purge. */

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    hsp_array = (*hsp_list).hsp_array;
    hspcnt = (*hsp_list).hspcnt;

    index1 = 0;
    index = 0;
    while index < hspcnt {
        if !(*hsp_array.offset(index as isize)).is_null() {
            *hsp_array.offset(index1 as isize) = *hsp_array.offset(index as isize);
            index1 += 1;
        }
        index += 1;
    }

    index = index1;
    while index < hspcnt {
        *hsp_array.offset(index as isize) = null_mut();
        index += 1;
    }

    (*hsp_list).hspcnt = index1;

    0
}

/// Callback for sorting HSPs by starting offset in query. Sorting is by
/// increasing context, then increasing query start offset, then increasing
/// subject start offset, then decreasing score, then increasing query end
/// offset, then increasing subject end offset. Null HSPs are moved to the
/// end of the array.
/// @param v1 pointer to first HSP [in]
/// @param v2 pointer to second HSP [in]
/// @return Result of comparison.
pub unsafe extern "C" fn s_query_offset_compare_hs_ps(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut BlastHSP;
    let hp2: *mut *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = *hp1;
    h2 = *hp2;

    if h1.is_null() && h2.is_null() {
        return 0;
    } else if h1.is_null() {
        return 1;
    } else if h2.is_null() {
        return -1;
    }

    /* If these are from different contexts, don't compare offsets */
    if (*h1).context < (*h2).context {
        return -1;
    }
    if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return -1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return 1;
    }

    if (*h1).subject.offset < (*h2).subject.offset {
        return -1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return 1;
    }

    /* tie breakers: sort by decreasing score, then
    by increasing size of query range, then by
    increasing subject range. */
    if (*h1).score < (*h2).score {
        return 1;
    }
    if (*h1).score > (*h2).score {
        return -1;
    }

    if (*h1).query.end < (*h2).query.end {
        return 1;
    }
    if (*h1).query.end > (*h2).query.end {
        return -1;
    }

    if (*h1).subject.end < (*h2).subject.end {
        return 1;
    }
    if (*h1).subject.end > (*h2).subject.end {
        return -1;
    }

    0
}

/// Callback for sorting HSPs by ending offset in query. Sorting is by
/// increasing context, then increasing query end offset, then increasing
/// subject end offset, then decreasing score, then decreasing query start
/// offset, then decreasing subject start offset. Null HSPs are moved to the
/// end of the array.
/// @param v1 pointer to first HSP [in]
/// @param v2 pointer to second HSP [in]
/// @return Result of comparison.
pub unsafe extern "C" fn s_query_end_compare_hs_ps(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSP;
    let h2: *mut BlastHSP;
    let hp1: *mut *mut BlastHSP;
    let hp2: *mut *mut BlastHSP;

    hp1 = v1.cast_mut().cast();
    hp2 = v2.cast_mut().cast();
    h1 = *hp1;
    h2 = *hp2;

    if h1.is_null() && h2.is_null() {
        return 0;
    } else if h1.is_null() {
        return 1;
    } else if h2.is_null() {
        return -1;
    }

    /* If these are from different contexts, don't compare offsets */
    if (*h1).context < (*h2).context {
        return -1;
    }
    if (*h1).context > (*h2).context {
        return 1;
    }

    if (*h1).query.end < (*h2).query.end {
        return -1;
    }
    if (*h1).query.end > (*h2).query.end {
        return 1;
    }

    if (*h1).subject.end < (*h2).subject.end {
        return -1;
    }
    if (*h1).subject.end > (*h2).subject.end {
        return 1;
    }

    /* tie breakers: sort by decreasing score, then
    by increasing size of query range, then by
    increasing size of subject range. The shortest range
    means the *largest* sequence offset must come
    first */
    if (*h1).score < (*h2).score {
        return 1;
    }
    if (*h1).score > (*h2).score {
        return -1;
    }

    if (*h1).query.offset < (*h2).query.offset {
        return 1;
    }
    if (*h1).query.offset > (*h2).query.offset {
        return -1;
    }

    if (*h1).subject.offset < (*h2).subject.offset {
        return 1;
    }
    if (*h1).subject.offset > (*h2).subject.offset {
        return -1;
    }

    0
}

/// cut off the GapEditScript according to hsp offset and end
pub unsafe extern "C-unwind" fn s_cut_off_gap_edit_script(
    hsp: *mut BlastHSP,
    mut q_cut: i32,
    mut s_cut: i32,
    cut_begin: Boolean,
) {
    let mut index: i32;
    let mut opid: i32;
    let mut qid: i32;
    let mut sid: i32;
    let mut found: Boolean = FALSE;
    let esp: *mut GapEditScript = (*hsp).gap_info;
    qid = 0;
    sid = 0;
    opid = 0;
    q_cut -= (*hsp).query.offset;
    s_cut -= (*hsp).subject.offset;
    index = 0;
    while index < (*esp).size {
        opid = 0;
        while opid < *(*esp).num.offset(index as isize) {
            if *(*esp).op_type.offset(index as isize) == eGapAlignSub {
                qid += 1;
                sid += 1;
                opid += 1;
            } else if *(*esp).op_type.offset(index as isize) == eGapAlignDel {
                sid += *(*esp).num.offset(index as isize);
                opid += *(*esp).num.offset(index as isize);
            } else if *(*esp).op_type.offset(index as isize) == eGapAlignIns {
                qid += *(*esp).num.offset(index as isize);
                opid += *(*esp).num.offset(index as isize);
            }
            if qid >= q_cut && sid >= s_cut {
                found = TRUE;
            }
            if found != 0 {
                break;
            }
        }
        if found != 0 {
            break;
        }
        index += 1;
    }

    // RMH: Unless both cut sites where found the following
    //      block would access memory outside the GapEditScript
    //      array.
    if found != 0 {
        if cut_begin != 0 {
            let mut new_index: i32 = 0;
            if opid < *(*esp).num.offset(index as isize) {
                debug_assert!(*(*esp).op_type.offset(index as isize) == eGapAlignSub);
                *(*esp).op_type.add(0) = *(*esp).op_type.offset(index as isize);
                *(*esp).num.add(0) = *(*esp).num.offset(index as isize) - opid;
                new_index += 1;
            }
            index += 1;
            while index < (*esp).size {
                *(*esp).op_type.offset(new_index as isize) = *(*esp).op_type.offset(index as isize);
                *(*esp).num.offset(new_index as isize) = *(*esp).num.offset(index as isize);
                index += 1;
                new_index += 1;
            }
            (*esp).size = new_index;
            (*hsp).query.offset += qid;
            (*hsp).subject.offset += sid;
        } else {
            if opid < *(*esp).num.offset(index as isize) {
                debug_assert!(*(*esp).op_type.offset(index as isize) == eGapAlignSub);
                *(*esp).num.offset(index as isize) = opid;
            }
            (*esp).size = index + 1;
            (*hsp).query.end = (*hsp).query.offset + qid;
            (*hsp).subject.end = (*hsp).subject.offset + sid;
        }
    }
}

/// Check for an overlap of two different alignments and remove redundant HSPs.
/// A sufficient overlap is when two alignments have the same start or end values
/// If an overlap is found the HSP with the lowest score is removed, if both scores
/// are the same then the first is removed.
/// @param program Type of BLAST program. For some programs (PHI BLAST), the
///                purge should not be performed. [in]
/// @param hsp_list Contains array of pointers to HSPs to purge [in]
/// @param purge Should the hsp be purged? [in]
/// @return The number of valid alignments remaining.
pub unsafe extern "C-unwind" fn blast_hsp_list_purge_hs_ps_with_common_endpoints(
    program: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    mut purge: Boolean,
) -> i32 {
    let hsp_array: *mut *mut BlastHSP; /* hsp_array to purge. */
    let mut hsp: *mut BlastHSP;
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut hsp_count: i32;
    purge |= (program != eBlastTypeBlastn) as u8;

    /* If HSP list is empty, return immediately. */
    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    /* Do nothing for PHI BLAST, because HSPs corresponding to different pattern
    occurrences may have common end points, but should all be kept. */
    if blast_program_is_phi_blast(program) != 0 {
        return (*hsp_list).hspcnt;
    }

    hsp_array = (*hsp_list).hsp_array;
    hsp_count = (*hsp_list).hspcnt;

    qsort(
        hsp_array.cast(),
        hsp_count as usize,
        size_of::<*mut BlastHSP>(),
        Some(s_query_offset_compare_hs_ps),
    );
    i = 0;
    while i < hsp_count {
        j = 1;
        while i + j < hsp_count
            && !(*hsp_array.offset(i as isize)).is_null()
            && !(*hsp_array.offset((i + j) as isize)).is_null()
            && (**hsp_array.offset(i as isize)).context == (**hsp_array.offset((i + j) as isize)).context
            && (**hsp_array.offset(i as isize)).query.offset
                == (**hsp_array.offset((i + j) as isize)).query.offset
            && (**hsp_array.offset(i as isize)).subject.offset
                == (**hsp_array.offset((i + j) as isize)).subject.offset
            && (**hsp_array.offset(i as isize)).subject.frame
                == (**hsp_array.offset((i + j) as isize)).subject.frame
        {
            hsp_count -= 1;
            hsp = *hsp_array.offset((i + j) as isize);
            if purge == 0 && (*hsp).query.end > (**hsp_array.offset(i as isize)).query.end {
                s_cut_off_gap_edit_script(
                    hsp,
                    (**hsp_array.offset(i as isize)).query.end,
                    (**hsp_array.offset(i as isize)).subject.end,
                    TRUE,
                );
            } else {
                hsp = blast_hsp_free(hsp);
            }
            k = i + j;
            while k < hsp_count {
                *hsp_array.offset(k as isize) = *hsp_array.offset((k + 1) as isize);
                k += 1;
            }
            *hsp_array.offset(hsp_count as isize) = hsp;
        }
        i += j;
    }

    qsort(hsp_array.cast(), hsp_count as usize, size_of::<*mut BlastHSP>(), Some(s_query_end_compare_hs_ps));
    i = 0;
    while i < hsp_count {
        j = 1;
        while i + j < hsp_count
            && !(*hsp_array.offset(i as isize)).is_null()
            && !(*hsp_array.offset((i + j) as isize)).is_null()
            && (**hsp_array.offset(i as isize)).context == (**hsp_array.offset((i + j) as isize)).context
            && (**hsp_array.offset(i as isize)).query.end == (**hsp_array.offset((i + j) as isize)).query.end
            && (**hsp_array.offset(i as isize)).subject.end
                == (**hsp_array.offset((i + j) as isize)).subject.end
            && (**hsp_array.offset(i as isize)).subject.frame
                == (**hsp_array.offset((i + j) as isize)).subject.frame
        {
            hsp_count -= 1;
            hsp = *hsp_array.offset((i + j) as isize);
            if purge == 0 && (*hsp).query.offset < (**hsp_array.offset(i as isize)).query.offset {
                s_cut_off_gap_edit_script(
                    hsp,
                    (**hsp_array.offset(i as isize)).query.offset,
                    (**hsp_array.offset(i as isize)).subject.offset,
                    FALSE,
                );
            } else {
                hsp = blast_hsp_free(hsp);
            }
            k = i + j;
            while k < hsp_count {
                *hsp_array.offset(k as isize) = *hsp_array.offset((k + 1) as isize);
                k += 1;
            }
            *hsp_array.offset(hsp_count as isize) = hsp;
        }
        i += j;
    }

    if purge != 0 {
        blast_hsp_list_purge_null_hs_ps(hsp_list);
    }

    hsp_count
}

pub unsafe extern "C-unwind" fn blast_hsp_list_subject_best_hit(
    program: EBlastProgramType,
    subject_besthit_opts: *const BlastHSPSubjectBestHitOptions,
    query_info: *const BlastQueryInfo,
    hsp_list: *mut BlastHSPList,
) -> i32 {
    let hsp_array: *mut *mut BlastHSP; /* hsp_array to purge. */
    let range_diff: i32 = (*subject_besthit_opts).max_range_diff as i32;
    let is_blastn: Boolean = (program == eBlastTypeBlastn) as Boolean;
    let mut i: u32;
    let mut j: u32;
    let mut o: i32;
    let mut e: i32;
    let mut curr_context: i32;
    let mut target_context: i32;
    let mut qlen: i32;

    /* If HSP list is empty, return immediately. */
    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    if blast_program_is_phi_blast(program) != 0 {
        return (*hsp_list).hspcnt;
    }

    hsp_array = (*hsp_list).hsp_array;

    // The hsp list is sorted by score
    i = 0;
    while i < ((*hsp_list).hspcnt - 1) as u32 {
        if (*hsp_array.add(i as usize)).is_null() {
            i += 1;
            continue;
        }
        j = 1;
        o = (**hsp_array.add(i as usize)).query.offset - range_diff;
        e = (**hsp_array.add(i as usize)).query.end + range_diff;
        if o < 0 {
            o = 0;
        }
        if e < 0 {
            e = (**hsp_array.add(i as usize)).query.end;
        }
        while i + j < (*hsp_list).hspcnt as u32 {
            if !(*hsp_array.add((i + j) as usize)).is_null()
                && (**hsp_array.add(i as usize)).context == (**hsp_array.add((i + j) as usize)).context
                && ((**hsp_array.add((i + j) as usize)).query.offset >= o
                    && (**hsp_array.add((i + j) as usize)).query.end <= e)
            {
                *hsp_array.add((i + j) as usize) = blast_hsp_free(*hsp_array.add((i + j) as usize));
            }
            j += 1;
        }
        i += 1;
    }

    blast_hsp_list_purge_null_hs_ps(hsp_list);

    if is_blastn != 0 {
        i = 0;
        while i < ((*hsp_list).hspcnt - 1) as u32 {
            if (*hsp_array.add(i as usize)).is_null() {
                i += 1;
                continue;
            }
            // Flip query offsets of current hsp to target context frame
            j = 1;
            curr_context = (**hsp_array.add(i as usize)).context;
            qlen = (*(*query_info).contexts.offset(curr_context as isize)).query_length;
            target_context = if (**hsp_array.add(i as usize)).query.frame > 0 {
                curr_context + 1
            } else {
                curr_context - 1
            };
            e = qlen - ((**hsp_array.add(i as usize)).query.offset - range_diff);
            o = qlen - ((**hsp_array.add(i as usize)).query.end + range_diff);
            while i + j < (*hsp_list).hspcnt as u32 {
                if !(*hsp_array.add((i + j) as usize)).is_null()
                    && (**hsp_array.add((i + j) as usize)).context == target_context
                    && ((**hsp_array.add((i + j) as usize)).query.offset >= o
                        && (**hsp_array.add((i + j) as usize)).query.end <= e)
                {
                    *hsp_array.add((i + j) as usize) = blast_hsp_free(*hsp_array.add((i + j) as usize));
                }
                j += 1;
            }
            i += 1;
        }
        blast_hsp_list_purge_null_hs_ps(hsp_list);
    }
    (*hsp_list).hspcnt
}

/// Reevaluate all ungapped HSPs in an HSP list.
/// This is only done for an ungapped search, or if traceback is
/// already available.
/// Subject sequence is uncompressed and saved here (for nucleotide sequences).
/// The number of identities is calculated for each HSP along the way,
/// hence this function is called for all programs.
/// @param program Type of BLAST program [in]
/// @param hsp_list The list of HSPs for one subject sequence [in] [out]
/// @param query_blk The query sequence [in]
/// @param subject_blk The subject sequence [in] [out]
/// @param word_params Initial word parameters, containing ungapped cutoff
///                    score [in]
/// @param hit_params Hit saving parameters, including cutoff score [in]
/// @param query_info Auxiliary query information [in]
/// @param sbp The statistical information [in]
/// @param score_params Parameters related to scoring [in]
/// @param seq_src The BLAST database structure (for retrieving uncompressed
///             sequence) [in]
/// @param gen_code_string Genetic code string in case of a translated
///                        database search. [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_reevaluate_ungapped(
    program: EBlastProgramType,
    hsp_list: *mut BlastHSPList,
    query_blk: *mut BLAST_SequenceBlk,
    subject_blk: *mut BLAST_SequenceBlk,
    word_params: *const BlastInitialWordParameters,
    hit_params: *const BlastHitSavingParameters,
    query_info: *const BlastQueryInfo,
    sbp: *mut BlastScoreBlk,
    score_params: *const BlastScoringParameters,
    seq_src: *const BlastSeqSrc,
    gen_code_string: *const u8,
) -> i16 {
    let hsp_array: *mut *mut BlastHSP;
    let mut hsp: *mut BlastHSP;
    let mut subject_start: *const u8 = null();
    let mut query_start: *mut u8;
    let mut index: i32;
    let mut context: i32;
    let hspcnt: i32;
    let mut purge: Boolean;
    let status: i16 = 0;
    let k_translate_subject: Boolean = blast_subject_is_translated(program);
    let k_nucleotide_subject: Boolean = blast_subject_is_nucleotide(program);
    let mut target_t: *mut SBlastTargetTranslation = null_mut();

    debug_assert!((*(*score_params).options).gapped_calculation == 0);

    if hsp_list.is_null() {
        return status;
    }

    hspcnt = (*hsp_list).hspcnt;
    hsp_array = (*hsp_list).hsp_array;

    if (*hsp_list).hspcnt == 0 {
        /* All HSPs have been deleted */
        return status;
    }

    /* Retrieve the unpacked subject sequence and save it in the
    sequence_start element of the subject structure.
    NB: for the BLAST 2 Sequences case, the uncompressed sequence must
    already be there */
    if !seq_src.is_null() {
        /* Wrap subject sequence block into a BlastSeqSrcGetSeqArg structure, which is
        needed by the BlastSeqSrc API. */
        /* If this was a protein subject, leave as is. */
        if k_nucleotide_subject != 0 {
            let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
            memset((&raw mut seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());
            seq_arg.oid = (*subject_blk).oid;
            seq_arg.encoding = (if k_translate_subject != 0 {
                eBlastEncodingNcbi4na as i32
            } else {
                eBlastEncodingNucleotide as i32
            }) as EBlastEncoding;
            seq_arg.check_oid_exclusion = TRUE;
            seq_arg.seq = subject_blk;
            /* Return the packed sequence to the database */
            blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);
            /* Get the unpacked sequence */
            if BLAST_SEQSRC_EXCLUDED == blast_seq_src_get_sequence(seq_src, &raw mut seq_arg) as i32 {
                index = 0;
                while index < hspcnt {
                    *hsp_array.offset(index as isize) = blast_hsp_free(*hsp_array.offset(index as isize));
                    index += 1;
                }
                blast_hsp_list_purge_null_hs_ps(hsp_list);
                return 0;
            } else if status < 0 {
                return status;
            }
        }
    }

    if k_translate_subject != 0 {
        if gen_code_string.is_null() {
            return -1;
        }
        /* Get the translation buffer */
        blast_target_translation_new(
            subject_blk,
            gen_code_string,
            program,
            (*(*score_params).options).is_ooframe,
            &raw mut target_t,
        );
    } else {
        /* Store sequence in blastna encoding in sequence_start */
        if !(*subject_blk).sequence_start.is_null() {
            subject_start = (*subject_blk).sequence_start.add(1);
        } else {
            subject_start = (*subject_blk).sequence;
        }
    }

    purge = FALSE;
    index = 0;
    while index < hspcnt {
        let mut delete_hsp: Boolean = FALSE;
        if (*hsp_array.offset(index as isize)).is_null() {
            index += 1;
            continue;
        } else {
            hsp = *hsp_array.offset(index as isize);
        }

        context = (*hsp).context;

        query_start = (*query_blk)
            .sequence
            .offset((*(*query_info).contexts.offset(context as isize)).query_offset as isize);

        if k_translate_subject != 0 {
            subject_start = blast_hsp_get_target_translation(target_t, hsp, null_mut());
        }

        if k_nucleotide_subject != 0 {
            delete_hsp = blast_hsp_reevaluate_with_ambiguities_ungapped(
                hsp,
                query_start,
                subject_start,
                word_params,
                sbp,
                k_translate_subject,
            );
        }

        if delete_hsp == 0 {
            let query_nomask: *const u8 = (*query_blk)
                .sequence_nomask
                .offset((*(*query_info).contexts.offset(context as isize)).query_offset as isize);
            let mut align_length: i32 = 0;
            blast_hsp_get_num_identities_and_positives(
                query_nomask,
                subject_start,
                hsp,
                (*score_params).options,
                &raw mut align_length,
                sbp,
            );

            delete_hsp = blast_hsp_test(hsp, (*hit_params).options, align_length);
        }
        if delete_hsp != 0 {
            /* This HSP is now below the cutoff */
            *hsp_array.offset(index as isize) = blast_hsp_free(*hsp_array.offset(index as isize));
            purge = TRUE;
        }
        index += 1;
    }

    if !target_t.is_null() {
        target_t = blast_target_translation_free(target_t);
    }

    if purge != 0 {
        blast_hsp_list_purge_null_hs_ps(hsp_list);
    }

    /* Sort the HSP array by score (scores may have changed!) */
    blast_hsp_list_sort_by_score(hsp_list);
    blast_hsp_list_adjust_odd_blastn_scores(hsp_list, FALSE, sbp);
    0
}

/// Combine two HSP lists, without altering the individual HSPs, and without
/// reallocating the HSP array.
/// @param hsp_list New HSP list [in]
/// @param combined_hsp_list Old HSP list, to which new HSPs are added [in] [out]
/// @param new_hspcnt How many HSPs to save in the combined list? The extra ones
///                   are freed. The best scoring HSPs are saved. This argument
///                   cannot be greater than the allocated size of the
///                   combined list's HSP array. [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_lists_combine_by_score(
    hsp_list: *mut BlastHSPList,
    combined_hsp_list: *mut BlastHSPList,
    new_hspcnt: i32,
) {
    let mut index: i32;
    let mut index1: i32;
    let mut index2: i32;
    let new_hsp_array: *mut *mut BlastHSP;

    debug_assert!(new_hspcnt <= (*combined_hsp_list).allocated);

    if new_hspcnt >= (*hsp_list).hspcnt + (*combined_hsp_list).hspcnt {
        /* All HSPs from both arrays are saved */
        index = (*combined_hsp_list).hspcnt;
        index1 = 0;
        while index1 < (*hsp_list).hspcnt {
            if !(*(*hsp_list).hsp_array.offset(index1 as isize)).is_null() {
                *(*combined_hsp_list).hsp_array.offset(post_inc!(index) as isize) =
                    *(*hsp_list).hsp_array.offset(index1 as isize);
            }
            index1 += 1;
        }
        (*combined_hsp_list).hspcnt = new_hspcnt;
        blast_hsp_list_sort_by_score(combined_hsp_list);
    } else {
        /* Not all HSPs are be saved; sort both arrays by score and save only
        the new_hspcnt best ones.
        For the merged set of HSPs, allocate array the same size as in the
        old HSP list. */
        new_hsp_array = malloc((*combined_hsp_list).allocated as usize * size_of::<*mut BlastHSP>()).cast();

        blast_hsp_list_sort_by_score(combined_hsp_list);
        blast_hsp_list_sort_by_score(hsp_list);
        index2 = 0;
        index1 = index2;
        index = 0;
        while index < new_hspcnt {
            if index1 < (*combined_hsp_list).hspcnt
                && (index2 >= (*hsp_list).hspcnt
                    || score_compare_hs_ps(
                        (*combined_hsp_list).hsp_array.offset(index1 as isize).cast(),
                        (*hsp_list).hsp_array.offset(index2 as isize).cast(),
                    ) <= 0)
            {
                *new_hsp_array.offset(index as isize) =
                    *(*combined_hsp_list).hsp_array.offset(index1 as isize);
                index1 += 1;
            } else {
                *new_hsp_array.offset(index as isize) = *(*hsp_list).hsp_array.offset(index2 as isize);
                index2 += 1;
            }
            index += 1;
        }
        /* Free the extra HSPs that could not be saved */
        while index1 < (*combined_hsp_list).hspcnt {
            *(*combined_hsp_list).hsp_array.offset(index1 as isize) =
                blast_hsp_free(*(*combined_hsp_list).hsp_array.offset(index1 as isize));
            index1 += 1;
        }
        while index2 < (*hsp_list).hspcnt {
            *(*hsp_list).hsp_array.offset(index2 as isize) =
                blast_hsp_free(*(*hsp_list).hsp_array.offset(index2 as isize));
            index2 += 1;
        }
        /* Point combined_hsp_list's HSP array to the new one */
        sfree!((*combined_hsp_list).hsp_array);
        (*combined_hsp_list).hsp_array = new_hsp_array;
        (*combined_hsp_list).hspcnt = new_hspcnt;
    }

    /* Second HSP list now does not own any HSPs */
    (*hsp_list).hspcnt = 0;
}

/// Append one HSP list to the other. Discard lower scoring HSPs if there is
/// not enough space to keep all.
/// @param old_hsp_list_ptr list of HSPs, will be NULLed out on return [in|out]
/// @param combined_hsp_list_ptr Pointer to the combined list of HSPs, possibly
///                              containing previously saved HSPs [in] [out]
/// @param hsp_num_max Maximal allowed number of HSPs to save (unlimited if INT4_MAX) [in]
/// @return Status: 0 on success, -1 on failure.
pub unsafe extern "C-unwind" fn blast_hsp_list_append(
    old_hsp_list_ptr: *mut *mut BlastHSPList,
    combined_hsp_list_ptr: *mut *mut BlastHSPList,
    hsp_num_max: i32,
) -> i16 {
    let combined_hsp_list: *mut BlastHSPList = *combined_hsp_list_ptr;
    let mut hsp_list: *mut BlastHSPList = *old_hsp_list_ptr;
    let mut new_hspcnt: i32;

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    /* If no previous HSP list, return a pointer to the old one */
    if combined_hsp_list.is_null() {
        *combined_hsp_list_ptr = hsp_list;
        *old_hsp_list_ptr = null_mut();
        return 0;
    }

    /* Just append new list to the end of the old list, in case of
    multiple frames of the subject sequence */
    new_hspcnt = MIN((*combined_hsp_list).hspcnt + (*hsp_list).hspcnt, hsp_num_max);
    if new_hspcnt > (*combined_hsp_list).allocated && (*combined_hsp_list).do_not_reallocate == 0 {
        let new_allocated: i32 = MIN(2 * new_hspcnt, hsp_num_max);
        let new_hsp_array: *mut *mut BlastHSP;
        new_hsp_array = realloc(
            (*combined_hsp_list).hsp_array.cast(),
            new_allocated as usize * size_of::<*mut BlastHSP>(),
        )
        .cast();

        if !new_hsp_array.is_null() {
            (*combined_hsp_list).allocated = new_allocated;
            (*combined_hsp_list).hsp_array = new_hsp_array;
        } else {
            (*combined_hsp_list).do_not_reallocate = TRUE;
            new_hspcnt = (*combined_hsp_list).allocated;
        }
    }
    if (*combined_hsp_list).allocated == hsp_num_max {
        (*combined_hsp_list).do_not_reallocate = TRUE;
    }

    s_blast_hsp_lists_combine_by_score(hsp_list, combined_hsp_list, new_hspcnt);

    hsp_list = blast_hsp_list_free(hsp_list);
    *old_hsp_list_ptr = null_mut();

    0
}

/// Merge an HSP list from a chunk of the subject sequence into a previously
/// computed HSP list.
/// @param hsp_list Contains HSPs from the new chunk [in]
/// @param combined_hsp_list_ptr Contains HSPs from previous chunks [in] [out]
/// @param hsp_num_max Maximal allowed number of HSPs to save (unlimited if INT4_MAX) [in]
/// @param split_points Offset The sequence offset (query or subject) that is
///             the boundary between HSPs in combined_hsp_list and hsp_list. [in]
/// @param contexts_per_query If positive, the number of query contexts
///                    that hits can contain. If negative, the (one) split
///                    point occurs on the subject sequence [in]
/// @param chunk_overlap_size The length of the overlap region between the
///                    sequence region containing hsp_list and that
///                    containing combined_hsp_list [in]
/// @param allow_gap Allow merging HSPs at different diagonals [in]
/// @param short_reads Assume that queries are shorter than the database
///                    overlap region [in]
/// @return 0 if HSP lists have been merged successfully, -1 otherwise.
pub unsafe extern "C-unwind" fn blast_hsp_lists_merge(
    hsp_list_ptr: *mut *mut BlastHSPList,
    combined_hsp_list_ptr: *mut *mut BlastHSPList,
    hsp_num_max: i32,
    split_offsets: *mut i32,
    contexts_per_query: i32,
    chunk_overlap_size: i32,
    allow_gap: Boolean,
    short_reads: Boolean,
) -> i16 {
    let combined_hsp_list: *mut BlastHSPList = *combined_hsp_list_ptr;
    let mut hsp_list: *mut BlastHSPList = *hsp_list_ptr;
    let mut hsp1: *mut BlastHSP;
    let mut hsp2: *mut BlastHSP;
    let mut hsp_var: *mut BlastHSP;
    let hspp1: *mut *mut BlastHSP;
    let hspp2: *mut *mut BlastHSP;
    let mut index1: i32;
    let mut index2: i32;
    let mut hspcnt1: i32;
    let mut hspcnt2: i32;
    let mut new_hspcnt: i32 = 0;
    let mut start_diag: i32;
    let mut end_diag: i32;
    let mut offset_idx: i32;
    let new_hsp_array: *mut *mut BlastHSP;

    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    /* If no previous HSP list, just return a copy of the new one. */
    if combined_hsp_list.is_null() {
        *combined_hsp_list_ptr = hsp_list;
        *hsp_list_ptr = null_mut();
        return 0;
    }

    /* Merge the two HSP lists for successive chunks of the subject sequence.
    First put all HSPs that intersect the overlap region at the front of
    the respective HSP arrays. Note that if the query sequence is
    assumed split, each context of the query sequence can have a
    different split point */
    hspcnt2 = 0;
    hspcnt1 = hspcnt2;

    if contexts_per_query < 0 {
        /* subject seq is split */
        index1 = 0;
        while index1 < (*combined_hsp_list).hspcnt {
            hsp1 = *(*combined_hsp_list).hsp_array.offset(index1 as isize);
            if (*hsp1).subject.end > *split_offsets.add(0) {
                /* At least part of this HSP lies in the overlap strip. */
                hsp_var = *(*combined_hsp_list).hsp_array.offset(hspcnt1 as isize);
                *(*combined_hsp_list).hsp_array.offset(hspcnt1 as isize) = hsp1;
                *(*combined_hsp_list).hsp_array.offset(index1 as isize) = hsp_var;
                hspcnt1 += 1;
            }
            index1 += 1;
        }
        index2 = 0;
        while index2 < (*hsp_list).hspcnt {
            hsp2 = *(*hsp_list).hsp_array.offset(index2 as isize);
            if (*hsp2).subject.offset < *split_offsets.add(0) + chunk_overlap_size {
                /* At least part of this HSP lies in the overlap strip. */
                hsp_var = *(*hsp_list).hsp_array.offset(hspcnt2 as isize);
                *(*hsp_list).hsp_array.offset(hspcnt2 as isize) = hsp2;
                *(*hsp_list).hsp_array.offset(index2 as isize) = hsp_var;
                hspcnt2 += 1;
            }
            index2 += 1;
        }
    } else {
        /* query seq is split */
        /* An HSP can be a candidate for merging if it lies in the
        overlap region. Whether this is true depends on whether the
        HSP starts to the left of the split point, or ends to the
        right of the overlap region. A complication is that 'left'
        and 'right' have opposite meaning when the HSP is on the
        minus strand of the query sequence */
        index1 = 0;
        while index1 < (*combined_hsp_list).hspcnt {
            hsp1 = *(*combined_hsp_list).hsp_array.offset(index1 as isize);
            offset_idx = (*hsp1).context % contexts_per_query;
            if *split_offsets.offset(offset_idx as isize) < 0 {
                index1 += 1;
                continue;
            }
            if (*hsp1).query.frame >= 0 && (*hsp1).query.end > *split_offsets.offset(offset_idx as isize)
                || (*hsp1).query.frame < 0
                    && (*hsp1).query.offset < *split_offsets.offset(offset_idx as isize) + chunk_overlap_size
            {
                /* At least part of this HSP lies in the overlap strip. */
                hsp_var = *(*combined_hsp_list).hsp_array.offset(hspcnt1 as isize);
                *(*combined_hsp_list).hsp_array.offset(hspcnt1 as isize) = hsp1;
                *(*combined_hsp_list).hsp_array.offset(index1 as isize) = hsp_var;
                hspcnt1 += 1;
            }
            index1 += 1;
        }
        index2 = 0;
        while index2 < (*hsp_list).hspcnt {
            hsp2 = *(*hsp_list).hsp_array.offset(index2 as isize);
            offset_idx = (*hsp2).context % contexts_per_query;
            if *split_offsets.offset(offset_idx as isize) < 0 {
                index2 += 1;
                continue;
            }
            if (*hsp2).query.frame < 0 && (*hsp2).query.end > *split_offsets.offset(offset_idx as isize)
                || (*hsp2).query.frame >= 0
                    && (*hsp2).query.offset < *split_offsets.offset(offset_idx as isize) + chunk_overlap_size
            {
                /* At least part of this HSP lies in the overlap strip. */
                hsp_var = *(*hsp_list).hsp_array.offset(hspcnt2 as isize);
                *(*hsp_list).hsp_array.offset(hspcnt2 as isize) = hsp2;
                *(*hsp_list).hsp_array.offset(index2 as isize) = hsp_var;
                hspcnt2 += 1;
            }
            index2 += 1;
        }
    }

    /* the merge process is independent of whether merging happens
    between query chunks or subject chunks */
    if hspcnt1 > 0 && hspcnt2 > 0 {
        hspp1 = (*combined_hsp_list).hsp_array;
        hspp2 = (*hsp_list).hsp_array;

        index1 = 0;
        while index1 < hspcnt1 {
            hsp1 = *hspp1.offset(index1 as isize);

            index2 = 0;
            while index2 < hspcnt2 {
                hsp2 = *hspp2.offset(index2 as isize);

                /* Skip already deleted HSPs, or HSPs from different contexts */
                if hsp2.is_null() || (*hsp1).context != (*hsp2).context {
                    index2 += 1;
                    continue;
                }

                /* Short read qureies are shorter than the overlap region and may
                already have a traceback */
                if short_reads != 0 {
                    *hspp2.offset(index2 as isize) = blast_hsp_free(hsp2);
                    index2 += 1;
                    continue;
                }

                /* we have to determine the starting diagonal of one HSP
                and the ending diagonal of the other */
                if contexts_per_query < 0 || (*hsp1).query.frame >= 0 {
                    end_diag = s_hsp_end_diag(hsp1);
                    start_diag = s_hsp_start_diag(hsp2);
                } else {
                    end_diag = s_hsp_end_diag(hsp2);
                    start_diag = s_hsp_start_diag(hsp1);
                }

                if ABS(end_diag - start_diag) < OVERLAP_DIAG_CLOSE {
                    if s_blast_merge_two_hs_ps(hsp1, hsp2, allow_gap) != 0 {
                        /* Free the second HSP. */
                        *hspp2.offset(index2 as isize) = blast_hsp_free(hsp2);
                    }
                }
                index2 += 1;
            }
            index1 += 1;
        }

        /* Purge the nulled out HSPs from the new HSP list */
        blast_hsp_list_purge_null_hs_ps(hsp_list);
    }

    /* The new number of HSPs is now the sum of the remaining counts in the
    two lists, but if there is a restriction on the number of HSPs to keep,
    it might have to be reduced. */
    new_hspcnt = MIN((*hsp_list).hspcnt + (*combined_hsp_list).hspcnt, hsp_num_max);

    if new_hspcnt >= (*combined_hsp_list).allocated - 1 && (*combined_hsp_list).do_not_reallocate == FALSE {
        let new_allocated: i32 = MIN(2 * new_hspcnt, hsp_num_max);
        if new_allocated > (*combined_hsp_list).allocated {
            new_hsp_array = realloc(
                (*combined_hsp_list).hsp_array.cast(),
                new_allocated as usize * size_of::<*mut BlastHSP>(),
            )
            .cast();
            if new_hsp_array.is_null() {
                (*combined_hsp_list).do_not_reallocate = TRUE;
            } else {
                (*combined_hsp_list).hsp_array = new_hsp_array;
                (*combined_hsp_list).allocated = new_allocated;
            }
        } else {
            (*combined_hsp_list).do_not_reallocate = TRUE;
        }
        new_hspcnt = MIN(new_hspcnt, (*combined_hsp_list).allocated);
    }

    s_blast_hsp_lists_combine_by_score(hsp_list, combined_hsp_list, new_hspcnt);

    hsp_list = blast_hsp_list_free(hsp_list);
    *hsp_list_ptr = null_mut();

    0
}

/// Adjust subject offsets in an HSP list if only part of the subject sequence
/// was searched. Used when long subject sequence is split into more manageable
/// chunks.
/// @param hsp_list List of HSPs from a chunk of a subject sequence [in]
/// @param offset Offset where the chunk starts [in]
pub unsafe extern "C-unwind" fn blast_hsp_list_adjust_offsets(hsp_list: *mut BlastHSPList, offset: i32) {
    let mut index: i32;

    if offset == 0 {
        return;
    }

    index = 0;
    while index < (*hsp_list).hspcnt {
        let hsp: *mut BlastHSP = *(*hsp_list).hsp_array.offset(index as isize);
        (*hsp).subject.offset += offset;
        (*hsp).subject.end += offset;
        (*hsp).subject.gapped_start += offset;
        index += 1;
    }
}

/// For nucleotide BLAST, if the match reward score is equal to 2,
/// random alignments are dominated by runs of exact matches, which all have even
/// scores. This makes it impossible to estimate statistical parameters correctly
/// for odd scores. Hence the raw score formula is adjusted - all scores are
/// rounded down to the nearest even value in order to provide a conservative estimate.
/// @param hsp_list HSP list structure to adjust scores for. [in] [out]
/// @param gapped_calculation not an ungapped alignment [in]
/// @param sbp used for round_down Boolean
pub unsafe extern "C-unwind" fn blast_hsp_list_adjust_odd_blastn_scores(
    hsp_list: *mut BlastHSPList,
    gapped_calculation: Boolean,
    sbp: *const BlastScoreBlk,
) {
    let mut index: i32;

    if hsp_list.is_null()
        || (*hsp_list).hspcnt == 0
        || gapped_calculation == FALSE
        || (*sbp).round_down == FALSE
    {
        return;
    }

    index = 0;
    while index < (*hsp_list).hspcnt {
        (**(*hsp_list).hsp_array.offset(index as isize)).score &= !1i32;
        index += 1;
    }

    /* Sort the HSPs again, since the order may have to be different now. */
    blast_hsp_list_sort_by_score(hsp_list);
}

/// Callback for sorting hsp lists by their best evalue/score;
/// Evalues are compared with the condition that if both are close enough to
/// zero (currently < 1.0e-180), they are considered equal.
/// It is assumed that the HSP arrays in each hit list are already sorted by
/// e-value/score.
pub unsafe extern "C" fn s_evalue_compare_hsp_lists(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastHSPList;
    let h2: *mut BlastHSPList;
    let mut retval: i32 = 0;

    h1 = *v1.cast_mut().cast();
    h2 = *v2.cast_mut().cast();

    /* If any of the HSP lists is empty, it is considered "worse" than the
    other, unless the other is also empty. */
    if (*h1).hspcnt == 0 && (*h2).hspcnt == 0 {
        return 0;
    } else if (*h1).hspcnt == 0 {
        return 1;
    } else if (*h2).hspcnt == 0 {
        return -1;
    }

    retval = s_evalue_comp((*h1).best_evalue, (*h2).best_evalue);
    if retval != 0 {
        return retval;
    }

    if (**(*h1).hsp_array.add(0)).score > (**(*h2).hsp_array.add(0)).score {
        return -1;
    }
    if (**(*h1).hsp_array.add(0)).score < (**(*h2).hsp_array.add(0)).score {
        return 1;
    }

    /* In case of equal best E-values and scores, order will be determined
    by ordinal ids of the subject sequences */
    BLAST_CMP((*h2).oid, (*h1).oid)
}

/// Callback for sorting hsp lists by their best e-value/score, in
/// reverse order - from higher e-value to lower (lower score to higher).
pub unsafe extern "C" fn s_evalue_compare_hsp_lists_rev(v1: *const c_void, v2: *const c_void) -> i32 {
    s_evalue_compare_hsp_lists(v2, v1)
}

/// description in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hit_list_new(hitlist_size: i32) -> *mut BlastHitList {
    let new_hitlist: *mut BlastHitList = calloc(1, size_of::<BlastHitList>()).cast();
    (*new_hitlist).hsplist_max = hitlist_size;
    (*new_hitlist).low_score = INT4_MAX;
    (*new_hitlist).hsplist_count = 0;
    (*new_hitlist).hsplist_current = 0;
    new_hitlist
}

/// description in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hit_list_free(mut hitlist: *mut BlastHitList) -> *mut BlastHitList {
    if hitlist.is_null() {
        return null_mut();
    }

    blast_hit_list_hsp_lists_free(hitlist);
    sfree!(hitlist);
    null_mut()
}

/// description in blast_hits.h
pub unsafe extern "C-unwind" fn blast_hit_list_hsp_lists_free(hitlist: *mut BlastHitList) -> i16 {
    let mut index: i32;

    if hitlist.is_null() {
        return 0;
    }

    index = 0;
    while index < (*hitlist).hsplist_count {
        *(*hitlist).hsplist_array.offset(index as isize) =
            blast_hsp_list_free(*(*hitlist).hsplist_array.offset(index as isize));
        index += 1;
    }

    sfree!((*hitlist).hsplist_array);

    (*hitlist).hsplist_count = 0;

    0
}

/// Purge a BlastHitList of empty HSP lists.
/// @param hit_list BLAST hit list structure. [in] [out]
pub unsafe extern "C-unwind" fn s_blast_hit_list_purge(hit_list: *mut BlastHitList) {
    let mut index: i32;
    let hsplist_count: i32;

    if hit_list.is_null() {
        return;
    }

    hsplist_count = (*hit_list).hsplist_count;
    index = 0;
    while index < hsplist_count && (**(*hit_list).hsplist_array.offset(index as isize)).hspcnt > 0 {
        index += 1;
    }

    (*hit_list).hsplist_count = index;
    /* Free all empty HSP lists */
    while index < hsplist_count {
        blast_hsp_list_free(*(*hit_list).hsplist_array.offset(index as isize));
        index += 1;
    }
}

/// Given a BlastHitList* with a heapified HSP list array, remove
///  the worst scoring HSP list and insert the new HSP list in the heap
/// @param hit_list Contains all HSP lists for a given query [in] [out]
/// @param hsp_list A new HSP list to be inserted into the hit list [in]
pub unsafe extern "C-unwind" fn s_blast_hit_list_insert_hsp_list_in_heap(
    hit_list: *mut BlastHitList,
    hsp_list: *mut BlastHSPList,
) {
    blast_hsp_list_free(*(*hit_list).hsplist_array.add(0));
    *(*hit_list).hsplist_array.add(0) = hsp_list;
    if (*hit_list).hsplist_count >= 2 {
        s_heapify(
            (*hit_list).hsplist_array.cast(),
            (*hit_list).hsplist_array.cast(),
            (*hit_list).hsplist_array.offset(((*hit_list).hsplist_count / 2 - 1) as isize).cast(),
            (*hit_list).hsplist_array.offset(((*hit_list).hsplist_count - 1) as isize).cast(),
            size_of::<*mut BlastHSPList>(),
            Some(s_evalue_compare_hsp_lists),
        );
    }
    (*hit_list).worst_evalue = (**(*hit_list).hsplist_array.add(0)).best_evalue;
    (*hit_list).low_score = (**(**(*hit_list).hsplist_array.add(0)).hsp_array.add(0)).score;
}

/// Given a BlastHitList pointer this function makes the
/// hsplist_array larger, up to a maximum size.
/// These incremental increases are mostly an issue for users who
/// put in a very large number for number of hits to save, but only save a few.
/// @param hit_list object containing the hsplist_array to grow [in]
/// @return zero on success, 1 if full already.
pub unsafe extern "C-unwind" fn s_blast_hit_list_grow_hsp_list_array(hit_list: *mut BlastHitList) -> i16 {
    let k_start_value: i32 = 100; /* default number of hsplist_array to start with. */

    debug_assert!(!hit_list.is_null());

    if (*hit_list).hsplist_current >= (*hit_list).hsplist_max {
        return 1;
    }

    if (*hit_list).hsplist_current <= 0 {
        (*hit_list).hsplist_current = k_start_value;
    } else {
        (*hit_list).hsplist_current = MIN(2 * (*hit_list).hsplist_current, (*hit_list).hsplist_max);
    }

    (*hit_list).hsplist_array = realloc(
        (*hit_list).hsplist_array.cast(),
        (*hit_list).hsplist_current as usize * size_of::<*mut BlastHSPList>(),
    )
    .cast();

    if (*hit_list).hsplist_array.is_null() {
        return BLASTERR_MEMORY as i16;
    }

    0
}

/// Insert a new HSP list into the hit list.
/// Before capacity of the hit list is reached, just add to the end;
/// After that, store in a heap, to ensure efficient insertion and deletion.
/// The heap order is reverse, with worst e-value on top, for convenience
/// of deletion.
/// @param hit_list Contains all HSP lists saved so far [in] [out]
/// @param hsp_list A new HSP list to be inserted into the hit list [in]
pub unsafe extern "C-unwind" fn blast_hit_list_update(
    hit_list: *mut BlastHitList,
    mut hsp_list: *mut BlastHSPList,
) -> i16 {
    (*hsp_list).best_evalue = s_blast_get_best_evalue(hsp_list);
    /* NCBI_FAKE_WARNING */
    /* _DEBUG */
    if (*hit_list).hsplist_count < (*hit_list).hsplist_max {
        /* If the array of HSP lists for this query is not yet allocated,
        do it here */
        if (*hit_list).hsplist_current == (*hit_list).hsplist_count {
            let status: i16 = s_blast_hit_list_grow_hsp_list_array(hit_list);
            if status != 0 {
                return status;
            }
        }
        /* Just add to the end; sort later */
        *(*hit_list).hsplist_array.offset(post_inc!((*hit_list).hsplist_count) as isize) = hsp_list;
        (*hit_list).worst_evalue = MAX((*hsp_list).best_evalue, (*hit_list).worst_evalue);
        (*hit_list).low_score = MIN((**(*hsp_list).hsp_array.add(0)).score, (*hit_list).low_score);
    } else {
        let mut evalue_order: i32 = 0;
        if (*hit_list).heapified == 0 {
            /* make sure all hsp_list is sorted */
            let mut index: i32;
            index = 0;
            while index < (*hit_list).hsplist_count {
                blast_hsp_list_sort_by_evalue(*(*hit_list).hsplist_array.offset(index as isize));
                (**(*hit_list).hsplist_array.offset(index as isize)).best_evalue =
                    s_blast_get_best_evalue(*(*hit_list).hsplist_array.offset(index as isize));
                index += 1;
            }
            s_create_heap(
                (*hit_list).hsplist_array.cast(),
                (*hit_list).hsplist_count as usize,
                size_of::<*mut BlastHSPList>(),
                Some(s_evalue_compare_hsp_lists),
            );
            (*hit_list).heapified = TRUE;
        }

        /* make sure the hsp_list is sorted.  We actually do not need to sort
        the full list: all that we need is the best score.   However, the
        following code assumes hsp_list->hsp_array[0] has the best score. */
        blast_hsp_list_sort_by_evalue(hsp_list);
        (*hsp_list).best_evalue = s_blast_get_best_evalue(hsp_list);
        evalue_order =
            s_evalue_compare_hsp_lists((*hit_list).hsplist_array.add(0).cast(), (&raw mut hsp_list).cast());
        if evalue_order < 0 {
            /* This hit list is less significant than any of those already saved;
            discard it. Note that newer hits with score and e-value both equal
            to the current worst will be saved, at the expense of some older
            hit.
            */
            blast_hsp_list_free(hsp_list);
        } else {
            s_blast_hit_list_insert_hsp_list_in_heap(hit_list, hsp_list);
        }
    }
    0
}

/// Purges a BlastHitList of NULL HSP lists.
/// @param hit_list BLAST hit list to purge. [in] [out]
pub unsafe extern "C-unwind" fn blast_hit_list_purge_null_hsp_lists(hit_list: *mut BlastHitList) -> i16 {
    let mut index: i32;
    let mut index1: i32; /* loop indices. */
    let hsplist_count: i32; /* total number of HSPList's to iterate over. */
    let hsplist_array: *mut *mut BlastHSPList; /* hsplist_array to purge. */

    if hit_list.is_null() || (*hit_list).hsplist_count == 0 {
        return 0;
    }

    hsplist_array = (*hit_list).hsplist_array;
    hsplist_count = (*hit_list).hsplist_count;

    index1 = 0;
    index = 0;
    while index < hsplist_count {
        if !(*hsplist_array.offset(index as isize)).is_null() {
            *hsplist_array.offset(index1 as isize) = *hsplist_array.offset(index as isize);
            index1 += 1;
        }
        index += 1;
    }

    index = index1;
    while index < hsplist_count {
        *hsplist_array.offset(index as isize) = null_mut();
        index += 1;
    }

    (*hit_list).hsplist_count = index1;

    0
}

/// Sort BlastHitLIst bon evalue
///  @param hit_lsit BLAST hit list to be sorted [in] [out]
pub unsafe extern "C-unwind" fn blast_hit_list_sort_by_evalue(hit_list: *mut BlastHitList) -> i16 {
    if !hit_list.is_null() && (*hit_list).hsplist_count > 1 {
        qsort(
            (*hit_list).hsplist_array.cast(),
            (*hit_list).hsplist_count as usize,
            size_of::<*mut BlastHSPList>(),
            Some(s_evalue_compare_hsp_lists),
        );
    }
    s_blast_hit_list_purge(hit_list);
    0
}

/// Functions manipulating BlastHSPResults
pub unsafe extern "C-unwind" fn blast_hsp_results_new(num_queries: i32) -> *mut BlastHSPResults {
    let mut retval: *mut BlastHSPResults = null_mut();

    retval = calloc(1, size_of::<BlastHSPResults>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).num_queries = num_queries;
    (*retval).hitlist_array = calloc(num_queries as usize, size_of::<*mut BlastHitList>()).cast();

    if (*retval).hitlist_array.is_null() {
        return blast_hsp_results_free(retval);
    }

    retval
}

pub unsafe extern "C-unwind" fn blast_hsp_results_free(mut results: *mut BlastHSPResults) -> *mut BlastHSPResults {
    let mut index: i32;

    if results.is_null() {
        return null_mut();
    }

    if !(*results).hitlist_array.is_null() {
        index = 0;
        while index < (*results).num_queries {
            blast_hit_list_free(*(*results).hitlist_array.offset(index as isize));
            index += 1;
        }
        sfree!((*results).hitlist_array);
    }
    sfree!(results);
    null_mut()
}

/// Sort each hit list in the BLAST results by best e-value
pub unsafe extern "C-unwind" fn blast_hsp_results_sort_by_evalue(results: *mut BlastHSPResults) -> i16 {
    let mut index: i32;
    let mut hit_list: *mut BlastHitList;

    if results.is_null() {
        return 0;
    }

    index = 0;
    while index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(index as isize);
        if !hit_list.is_null() && (*hit_list).hsplist_count > 1 && !(*hit_list).hsplist_array.is_null() {
            qsort(
                (*hit_list).hsplist_array.cast(),
                (*hit_list).hsplist_count as usize,
                size_of::<*mut BlastHSPList>(),
                Some(s_evalue_compare_hsp_lists),
            );
        }
        s_blast_hit_list_purge(hit_list);
        index += 1;
    }
    0
}

/// Sort each hit list in the BLAST results by best e-value, in reverse
/// order.
pub unsafe extern "C-unwind" fn blast_hsp_results_reverse_sort(results: *mut BlastHSPResults) -> i16 {
    let mut index: i32;
    let mut hit_list: *mut BlastHitList;

    index = 0;
    while index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(index as isize);
        if !hit_list.is_null() && (*hit_list).hsplist_count > 1 {
            qsort(
                (*hit_list).hsplist_array.cast(),
                (*hit_list).hsplist_count as usize,
                size_of::<*mut BlastHSPList>(),
                Some(s_evalue_compare_hsp_lists_rev),
            );
        }
        s_blast_hit_list_purge(hit_list);
        index += 1;
    }
    0
}

/// Reverse order of HSP lists in each hit list in the BLAST results.
/// This allows to return HSP lists from the end of the arrays when reading
/// from a collector HSP stream.
pub unsafe extern "C-unwind" fn blast_hsp_results_reverse_order(results: *mut BlastHSPResults) -> i16 {
    let mut index: i32;
    let mut hit_list: *mut BlastHitList;

    index = 0;
    while index < (*results).num_queries {
        hit_list = *(*results).hitlist_array.offset(index as isize);
        if !hit_list.is_null() && (*hit_list).hsplist_count > 1 {
            let mut hsplist: *mut BlastHSPList;
            let mut index1: i32;
            /* Swap HSP lists: first with last; second with second from the end,
            etc. */
            index1 = 0;
            while index1 < (*hit_list).hsplist_count / 2 {
                hsplist = *(*hit_list).hsplist_array.offset(index1 as isize);
                *(*hit_list).hsplist_array.offset(index1 as isize) =
                    *(*hit_list).hsplist_array.offset(((*hit_list).hsplist_count - index1 - 1) as isize);
                *(*hit_list).hsplist_array.offset(((*hit_list).hsplist_count - index1 - 1) as isize) =
                    hsplist;
                index1 += 1;
            }
        }
        index += 1;
    }
    0
}

/// Auxiliary structure for sorting HSPs
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SHspWrap {
    /// The HSPList to which this HSP belongs
    pub hsplist: *mut BlastHSPList,
    /// HSP described by this structure
    pub hsp: *mut BlastHSP,
}

/// callback used to sort a list of encapsulated HSP
///  structures in order of decreasing raw score
///  -RMH-
pub unsafe extern "C" fn s_sort_hsp_wrap_raw_score(x: *const c_void, y: *const c_void) -> i32 {
    let wrap1: *mut SHspWrap = x.cast_mut().cast();
    let wrap2: *mut SHspWrap = y.cast_mut().cast();
    if (*(*wrap1).hsp).score > (*(*wrap2).hsp).score {
        return -1;
    }
    if (*(*wrap1).hsp).score < (*(*wrap2).hsp).score {
        return 1;
    }

    0
}

/// Apply Cross_match like masklevel to HSP list.  -RMH-
pub unsafe extern "C-unwind" fn blast_hsp_results_apply_masklevel(
    results: *mut BlastHSPResults,
    query_info: *const BlastQueryInfo,
    masklevel: i32,
    query_length: i32,
) -> i16 {
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut m: i32;
    let mut hsp_count: i32;
    let mut hsp_array: *mut SHspWrap;
    let mut tree: *mut BlastIntervalTree;

    /* set up the interval tree; subject offsets are not needed */
    tree = blast_interval_tree_init(0, query_length + 1, 0, 0);

    i = 0;
    while i < (*results).num_queries {
        let hitlist: *mut BlastHitList = *(*results).hitlist_array.offset(i as isize);
        if hitlist.is_null() {
            i += 1;
            continue;
        }

        hsp_count = 0;
        j = hsp_count;
        while j < (*hitlist).hsplist_count {
            let hsplist: *mut BlastHSPList = *(*hitlist).hsplist_array.offset(j as isize);
            hsp_count += (*hsplist).hspcnt;
            j += 1;
        }

        /* empty each HSP into a combined HSP array, then
        sort the array by raw score */
        hsp_array = malloc(hsp_count as usize * size_of::<SHspWrap>()).cast();

        k = 0;
        j = k;
        while j < (*hitlist).hsplist_count {
            let hsplist: *mut BlastHSPList = *(*hitlist).hsplist_array.offset(j as isize);
            m = 0;
            while m < (*hsplist).hspcnt {
                let hsp: *mut BlastHSP = *(*hsplist).hsp_array.offset(m as isize);
                (*hsp_array.offset(k as isize)).hsplist = hsplist;
                (*hsp_array.offset(k as isize)).hsp = hsp;
                k += 1;
                m += 1;
            }
            (*hsplist).hspcnt = 0;
            j += 1;
        }

        qsort(hsp_array.cast(), hsp_count as usize, size_of::<SHspWrap>(), Some(s_sort_hsp_wrap_raw_score));

        /* Starting with the best HSP, use the interval tree to
        check that the query range of each HSP in the list has
        not already been enveloped by too many higher-scoring
        HSPs. If this is not the case, add the HSP back into results */
        blast_interval_tree_reset(tree);

        j = 0;
        while j < hsp_count {
            let hsplist: *mut BlastHSPList = (*hsp_array.offset(j as isize)).hsplist;
            let hsp: *mut BlastHSP = (*hsp_array.offset(j as isize)).hsp;

            if blast_interval_tree_masks_hsp(tree, hsp, query_info, 0, masklevel) != 0 {
                blast_hsp_free(hsp);
            } else {
                blast_interval_tree_add_hsp(hsp, tree, query_info, eQueryOnlyStrandIndifferent);
                blast_hsp_list_save_hsp(hsplist, hsp);

                /* the first HSP added back into an HSPList
                automatically has the best e-value */
                // RMH: hmmmmmmm
                if (*hsplist).hspcnt == 1 {
                    (*hsplist).best_evalue = (*hsp).evalue;
                }
            }
            j += 1;
        }
        sfree!(hsp_array);

        /* remove any HSPLists that are still empty after the
        culling process. Sort any remaining lists by score */
        j = 0;
        while j < (*hitlist).hsplist_count {
            let hsplist: *mut BlastHSPList = *(*hitlist).hsplist_array.offset(j as isize);
            if (*hsplist).hspcnt == 0 {
                *(*hitlist).hsplist_array.offset(j as isize) =
                    blast_hsp_list_free(*(*hitlist).hsplist_array.offset(j as isize));
            } else {
                blast_hsp_list_sort_by_score(*(*hitlist).hsplist_array.offset(j as isize));
            }
            j += 1;
        }
        blast_hit_list_purge_null_hsp_lists(hitlist);
        i += 1;
    }

    tree = blast_interval_tree_free(tree);
    0
}

/// Blast_HSPResultsInsertHSPList
/// Insert an HSP list to the appropriate place in the results structure.
/// All HSPs in this list must be from the same query and same subject; the oid
/// and query_index fields must be set in the BlastHSPList input structure.
/// @param results The structure holding results for all queries [in] [out]
/// @param hsp_list The results for one query-subject sequence pair. [in]
/// @param hitlist_size Maximal allowed hit list size. [in]
pub unsafe extern "C-unwind" fn blast_hsp_results_insert_hsp_list(
    results: *mut BlastHSPResults,
    hsp_list: *mut BlastHSPList,
    hitlist_size: i32,
) -> i16 {
    if hsp_list.is_null() || (*hsp_list).hspcnt == 0 {
        return 0;
    }

    debug_assert!((*hsp_list).query_index < (*results).num_queries);

    if (*(*results).hitlist_array.offset((*hsp_list).query_index as isize)).is_null() {
        *(*results).hitlist_array.offset((*hsp_list).query_index as isize) = blast_hit_list_new(hitlist_size);
    }
    blast_hit_list_update(*(*results).hitlist_array.offset((*hsp_list).query_index as isize), hsp_list);
    0
}

pub unsafe extern "C-unwind" fn phi_blast_hsp_results_split(
    results: *const BlastHSPResults,
    pattern_info: *const SPHIQueryInfo,
) -> *mut *mut BlastHSPResults {
    let mut phi_results: *mut *mut BlastHSPResults = null_mut();
    let mut pattern_index: i32;
    let mut hit_index: i32;
    let num_patterns: i32;
    let mut hit_list: *mut BlastHitList = null_mut();
    let mut hsplist_array: *mut *mut BlastHSPList; /* Temporary per-pattern HSP lists. */

    if pattern_info.is_null() || (*pattern_info).num_patterns == 0 {
        return null_mut();
    }

    num_patterns = (*pattern_info).num_patterns;

    phi_results = calloc(num_patterns as usize, size_of::<*mut BlastHSPResults>()).cast();

    if results.is_null() || (*(*results).hitlist_array.add(0)).is_null() {
        return phi_results; /* An empty results set is expected if no hits. */
    }

    hsplist_array = calloc(num_patterns as usize, size_of::<*mut BlastHSPList>()).cast();
    hit_list = *(*results).hitlist_array.add(0);

    hit_index = 0;
    while hit_index < (*hit_list).hsplist_count {
        let hsp_list: *mut BlastHSPList = *(*hit_list).hsplist_array.offset(hit_index as isize);
        let mut hsp_index: i32;
        /* Copy HSPs corresponding to different pattern occurrences into
        separate HSP lists. */
        hsp_index = 0;
        while hsp_index < (*hsp_list).hspcnt {
            let hsp: *mut BlastHSP = s_blast_hsp_copy(*(*hsp_list).hsp_array.offset(hsp_index as isize));
            pattern_index = (*(*hsp).pat_info).index;
            if (*hsplist_array.offset(pattern_index as isize)).is_null() {
                *hsplist_array.offset(pattern_index as isize) = blast_hsp_list_new(0);
            }
            (**hsplist_array.offset(pattern_index as isize)).oid = (*hsp_list).oid;
            blast_hsp_list_save_hsp(*hsplist_array.offset(pattern_index as isize), hsp);
            hsp_index += 1;
        }

        /* Save HSP lists corresponding to different pattern occurrences
        in separate results structures. */
        pattern_index = 0;
        while pattern_index < num_patterns {
            if !(*hsplist_array.offset(pattern_index as isize)).is_null() {
                if (*phi_results.offset(pattern_index as isize)).is_null() {
                    *phi_results.offset(pattern_index as isize) = blast_hsp_results_new(1);
                }
                blast_hsp_results_insert_hsp_list(
                    *phi_results.offset(pattern_index as isize),
                    *hsplist_array.offset(pattern_index as isize),
                    (*hit_list).hsplist_max,
                );
                *hsplist_array.offset(pattern_index as isize) = null_mut();
            }
            pattern_index += 1;
        }
        hit_index += 1;
    }

    sfree!(hsplist_array);

    /* Sort HSPLists in each of the results structures by e-value. */
    pattern_index = 0;
    while pattern_index < num_patterns {
        blast_hsp_results_sort_by_evalue(*phi_results.offset(pattern_index as isize));
        pattern_index += 1;
    }

    phi_results
}

/// Move all of the hits within an HSPStream into a BlastHSPResults
/// structure.
/// @param hsp_stream The HSPStream [in][out]
/// @param num_queries Number of queries in the search [in]
/// @param hit_param Hit parameters [in]
/// @return The generated collection of HSP results
pub unsafe extern "C-unwind" fn blast_hsp_results_from_hsp_stream(
    hsp_stream: *mut BlastHSPStream,
    num_queries: usize,
    bhp: *mut SBlastHitsParameters,
) -> *mut BlastHSPResults {
    let mut retval: *mut BlastHSPResults = null_mut();
    let mut hsp_list: *mut BlastHSPList = null_mut();

    retval = blast_hsp_results_new(num_queries as i32);

    while blast_hsp_stream_read(hsp_stream, &raw mut hsp_list) != kBlastHSPStream_Eof {
        blast_hsp_results_insert_hsp_list(retval, hsp_list, (*bhp).prelim_hitlist_size);
    }
    s_blast_hits_parameters_free(bhp);
    retval
}

/// Comparison function for sorting HSP lists in increasing order of the
/// number of HSPs in a hit. Needed for s_TrimResultsByTotalHSPLimit below.
/// @param v1 Pointer to the first HSP list [in]
/// @param v2 Pointer to the second HSP list [in]
pub unsafe extern "C" fn s_compare_hsplist_hspcnt(v1: *const c_void, v2: *const c_void) -> i32 {
    let r1: *mut BlastHSPList = *v1.cast_mut().cast();
    let r2: *mut BlastHSPList = *v2.cast_mut().cast();

    if (*r1).hspcnt < (*r2).hspcnt {
        return -1;
    } else if (*r1).hspcnt > (*r2).hspcnt {
        return 1;
    } else {
        return 0;
    }
}

/// Removes extra results if a limit is imposed on the total number of HSPs
/// returned. If the search involves multiple query sequences, the total HSP
/// limit is applied separately to each query.
/// The trimming algorithm makes sure that at least 1 HSP is returned for each
/// database sequence hit. Suppose results for a given query consist of HSP
/// lists for N database sequences, and the limit is T. HSP lists are sorted in
/// order of increasing number of HSPs in each list. Then the algorithm proceeds
/// by leaving at most i*T/N HSPs for the first i HSP lists, for every
/// i = 1, 2, ..., N.
/// @param results Results after preliminary stage of a BLAST search [in|out]
/// @param total_hsp_limit Limit on total number of HSPs [in]
/// @return TRUE if HSP limit has been exceeded, FALSE otherwise.
pub unsafe extern "C-unwind" fn s_trim_results_by_total_hsp_limit(
    results: *mut BlastHSPResults,
    total_hsp_limit: u32,
) -> Boolean {
    let mut query_index: i32;
    let mut hsp_limit_exceeded: Boolean = FALSE;

    if total_hsp_limit == 0 {
        return hsp_limit_exceeded;
    }

    query_index = 0;
    while query_index < (*results).num_queries {
        let mut hit_list: *mut BlastHitList = null_mut();
        let mut hsplist_array: *mut *mut BlastHSPList = null_mut();
        let mut hsplist_count: i32 = 0;
        let mut subj_index: i32;

        hit_list = *(*results).hitlist_array.offset(query_index as isize);
        if hit_list.is_null() {
            query_index += 1;
            continue;
        }
        /* The count of HSPs is separate for each query. */
        hsplist_count = (*hit_list).hsplist_count;

        hsplist_array = malloc(hsplist_count as usize * size_of::<*mut BlastHSPList>()).cast();

        subj_index = 0;
        while subj_index < hsplist_count {
            *hsplist_array.offset(subj_index as isize) =
                *(*hit_list).hsplist_array.offset(subj_index as isize);
            subj_index += 1;
        }

        qsort(
            hsplist_array.cast(),
            hsplist_count as usize,
            size_of::<*mut BlastHSPList>(),
            Some(s_compare_hsplist_hspcnt),
        );

        {
            let mut tot_hsps: i32 = 0; /* total number of HSPs */
            let hsp_per_seq: u32 = MAX(1, total_hsp_limit / hsplist_count as u32);
            subj_index = 0;
            while subj_index < hsplist_count {
                let allowed_hsp_num: i32 = ((subj_index + 1) as u32 * hsp_per_seq - tot_hsps as u32) as i32;
                let hsp_list: *mut BlastHSPList = *hsplist_array.offset(subj_index as isize);
                if (*hsp_list).hspcnt > allowed_hsp_num {
                    /* Free the extra HSPs */
                    let mut hsp_index: i32;
                    hsp_index = allowed_hsp_num;
                    while hsp_index < (*hsp_list).hspcnt {
                        blast_hsp_free(*(*hsp_list).hsp_array.offset(hsp_index as isize));
                        hsp_index += 1;
                    }
                    (*hsp_list).hspcnt = allowed_hsp_num;
                    hsp_limit_exceeded = TRUE;
                }
                tot_hsps += (*hsp_list).hspcnt;
                subj_index += 1;
            }
        }
        sfree!(hsplist_array);
        query_index += 1;
    }

    hsp_limit_exceeded
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPwOid {
    pub hsp: *mut BlastHSP,
    pub oid: i32,
}

pub unsafe extern "C" fn s_compare_score_hs_pw_oid(v1: *const c_void, v2: *const c_void) -> i32 {
    let r1: *mut BlastHSPwOid = v1.cast_mut().cast();
    let r2: *mut BlastHSPwOid = v2.cast_mut().cast();
    s_evalue_compare_hs_ps((&raw mut (*r1).hsp).cast(), (&raw mut (*r2).hsp).cast())
}

pub unsafe extern "C" fn s_compare_oid_hs_pw_oid(v1: *const c_void, v2: *const c_void) -> i32 {
    let r1: *mut BlastHSPwOid = v1.cast_mut().cast();
    let r2: *mut BlastHSPwOid = v2.cast_mut().cast();
    ((*r1).oid > (*r2).oid) as i32
}

/// extended version of the above function. Provides information about query number
/// which exceeded number of HSP.
/// The hsp_limit_exceeded is of results->num_queries size guarantied.
pub unsafe extern "C-unwind" fn s_trim_results_by_total_hsp_limit_ex(
    results: *mut BlastHSPResults,
    total_hsp_limit: u32,
    hsp_limit_exceeded: *mut Boolean,
) -> Boolean {
    let mut query_index: i32;
    let mut any_hsp_limit_exceeded: Boolean = FALSE;

    if total_hsp_limit == 0 {
        return any_hsp_limit_exceeded;
    }

    query_index = 0;
    while query_index < (*results).num_queries {
        let mut hit_list: *mut BlastHitList = null_mut();
        let mut hsplist_count: i32 = 0;
        let mut subj_index: i32;
        let mut total_hsps: i32 = 0; /* total number of HSPs */

        if !hsp_limit_exceeded.is_null() {
            *hsp_limit_exceeded.offset(query_index as isize) = FALSE;
        }

        hit_list = *(*results).hitlist_array.offset(query_index as isize);
        if hit_list.is_null() {
            query_index += 1;
            continue;
        }
        /* The count of HSPs is separate for each query. */
        hsplist_count = (*hit_list).hsplist_count;

        subj_index = 0;
        while subj_index < hsplist_count {
            total_hsps += (**(*hit_list).hsplist_array.offset(subj_index as isize)).hspcnt;
            subj_index += 1;
        }

        if total_hsps as u32 > total_hsp_limit {
            let everything_list: *mut BlastHSPwOid =
                malloc(total_hsps as usize * size_of::<BlastHSPwOid>()).cast();
            let mut subj_list: *mut BlastHSPList;
            let mut hsp_counter: i32 = 0;
            let max_hit_list_size: i32 = (*hit_list).hsplist_max;
            if !hsp_limit_exceeded.is_null() {
                *hsp_limit_exceeded.offset(query_index as isize) = TRUE;
                any_hsp_limit_exceeded = TRUE;
            }
            subj_index = 0;
            while subj_index < hsplist_count {
                let mut subj_hsp: i32;
                let hsps_per_subj: *mut *mut BlastHSP;
                subj_list = *(*hit_list).hsplist_array.offset(subj_index as isize);
                hsps_per_subj = (*subj_list).hsp_array;
                subj_hsp = 0;
                while subj_hsp < (*subj_list).hspcnt {
                    (*everything_list.offset(hsp_counter as isize)).hsp =
                        *hsps_per_subj.offset(subj_hsp as isize);
                    (*everything_list.offset(hsp_counter as isize)).oid = (*subj_list).oid;
                    *hsps_per_subj.offset(subj_hsp as isize) = null_mut();
                    hsp_counter += 1;
                    subj_hsp += 1;
                }
                subj_index += 1;
            }
            *(*results).hitlist_array.offset(query_index as isize) = blast_hit_list_free(hit_list);
            qsort(
                everything_list.cast(),
                total_hsps as usize,
                size_of::<BlastHSPwOid>(),
                Some(s_compare_score_hs_pw_oid),
            );

            hsp_counter = total_hsp_limit as i32;
            while hsp_counter < total_hsps {
                (*everything_list.offset(hsp_counter as isize)).hsp =
                    blast_hsp_free((*everything_list.offset(hsp_counter as isize)).hsp);
                (*everything_list.offset(hsp_counter as isize)).oid = 0x7fffff;
                hsp_counter += 1;
            }

            qsort(
                everything_list.cast(),
                total_hsp_limit as usize,
                size_of::<BlastHSPwOid>(),
                Some(s_compare_oid_hs_pw_oid),
            );
            subj_list = null_mut();
            hsp_counter = 0;
            while (hsp_counter as u32) < total_hsp_limit {
                let hsp_counter_start: i32 = hsp_counter;
                let mut hspcnt: i32;
                let num_hsp: i32;

                while (*everything_list.offset(hsp_counter as isize)).oid
                    == (*everything_list.offset((hsp_counter + 1) as isize)).oid
                    && ((hsp_counter + 1) as u32) < total_hsp_limit
                {
                    hsp_counter += 1;
                }
                num_hsp = hsp_counter - hsp_counter_start + 1;
                subj_list = blast_hsp_list_new(num_hsp);
                (*subj_list).oid = (*everything_list.offset(hsp_counter as isize)).oid;
                (*subj_list).query_index = query_index;

                hspcnt = 0;
                while hspcnt < num_hsp {
                    blast_hsp_list_save_hsp(
                        subj_list,
                        (*everything_list.offset((hsp_counter_start + hspcnt) as isize)).hsp,
                    );
                    hspcnt += 1;
                }

                blast_hsp_results_insert_hsp_list(results, subj_list, max_hit_list_size);
                hsp_counter += 1;
            }
            free(everything_list.cast());
        }
        query_index += 1;
    }

    any_hsp_limit_exceeded
}

/// As Blast_HSPResultsFromHSPStream, except the total number of
/// HSPs kept for each query does not exceed an explicit limit.
/// The database sequences with the smallest number of hits are
/// saved first, and hits are removed from query i if the average
/// number of hits saved threatens to exceed (max_num_hsps / (number
/// of DB sequences with hits to query i))
/// @param hsp_stream The HSPStream [in][out]
/// @param num_queries Number of queries in the search [in]
/// @param hit_param Hit parameters [in]
/// @param max_num_hsps The limit on the number of HSPs to be
///                     kept for each query sequence [in]
/// @param removed_hsps Set to TRUE if any hits were removed [out]
/// @return The generated collection of HSP results
pub unsafe extern "C-unwind" fn blast_hsp_results_from_hsp_stream_with_limit(
    hsp_stream: *mut BlastHSPStream,
    num_queries: u32,
    hit_param: *mut SBlastHitsParameters,
    max_num_hsps: u32,
    removed_hsps: *mut Boolean,
) -> *mut BlastHSPResults {
    let mut rm_hsps: Boolean = FALSE;
    let retval: *mut BlastHSPResults =
        blast_hsp_results_from_hsp_stream(hsp_stream, num_queries as usize, hit_param);

    rm_hsps = s_trim_results_by_total_hsp_limit(retval, max_num_hsps);
    if !removed_hsps.is_null() {
        *removed_hsps = rm_hsps;
    }
    retval
}

/// As Blast_HSPResultsFromHSPStreamWithLimit, except accept and return
/// array of Boolen flags specifying which query exceeded HSP limits.
pub unsafe extern "C-unwind" fn blast_hsp_results_from_hsp_stream_with_limit_ex(
    hsp_stream: *mut BlastHSPStream,
    num_queries: u32,
    hit_param: *mut SBlastHitsParameters,
    max_num_hsps: u32,
    removed_hsps: *mut Boolean,
) -> *mut BlastHSPResults {
    let mut rm_hsps: Boolean = FALSE;
    let retval: *mut BlastHSPResults =
        blast_hsp_results_from_hsp_stream(hsp_stream, num_queries as usize, hit_param);

    rm_hsps = s_trim_results_by_total_hsp_limit_ex(retval, max_num_hsps, removed_hsps);
    if !removed_hsps.is_null() {
        *removed_hsps = rm_hsps;
    }
    retval
}
