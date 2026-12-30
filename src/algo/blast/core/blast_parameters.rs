//! Port of `include/algo/blast/core/blast_parameters.h` and `src/algo/blast/core/blast_parameters.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use ncbi_toolkit::corelib::ncbiexpt::abort;
use libc::{calloc, printf};
use crate::algo::blast::core::blast_def::{CODON_LENGTH, DEFAULT_LONGEST_INTRON, NUM_FRAMES, sfree};
use crate::algo::blast::core::blast_hits::phi_blast_get_effective_number_of_patterns;
use crate::algo::blast::core::blast_message::BLASTERR_NOVALIDKARLINALTSCHUL;
use crate::algo::blast::core::blast_options::{BlastEffectiveLengthsOptions, BlastExtensionOptions, BlastHitSavingOptions, BlastInitialWordOptions, BlastScoringOptions};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_nucleotide, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_query_is_pattern, blast_query_is_translated, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastn, eBlastTypeTblastx};
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_KarlinBlk, blast_cutoffs, blast_spouge_eto_s};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, MAX, MIN, NCBIMATH_LN2, TRUE};
use ncbi_toolkit::c_compat::{exp, log};

// ===== include/algo/blast/core/blast_parameters.h =====

/// Default parameters for linking HSPs
/// Gap probability for ungapped search
pub const BLAST_GAP_PROB: f64 = 0.5;

/// Gap probability for gapped search
pub const BLAST_GAP_PROB_GAPPED: f64 = 1.0;

/// Gap decay rate for ungapped search
pub const BLAST_GAP_DECAY_RATE: f64 = 0.5;

/// Gap decay rate for gapped search
pub const BLAST_GAP_DECAY_RATE_GAPPED: f64 = 0.1;

/// Default gap size
pub const BLAST_GAP_SIZE: i32 = 40;

/// Default overlap size
pub const BLAST_OVERLAP_SIZE: i32 = 9;

/// Expect values corresponding to the default cutoff
///  scores for all ungapped and gapped blastn alignments.
/// default evalue (blastn)
pub const CUTOFF_E_BLASTN: f64 = 0.05;

/// default evalue (ungapped blastp)
pub const CUTOFF_E_BLASTP: f64 = 1e-300;

/// default evalue (ungapped blastx)
pub const CUTOFF_E_BLASTX: f64 = 1.0;

/// default evalue (ungapped tblastn)
pub const CUTOFF_E_TBLASTN: f64 = 1.0;

/// default evalue (tblastx)
pub const CUTOFF_E_TBLASTX: f64 = 1e-300;

/// specifies the data structures used for bookkeeping
///  during computation of ungapped extensions
pub type ESeedContainerType = u32;
/// use diagonal structures with array of last hits
/// and levels.
pub const eDiagArray: ESeedContainerType = 0;
/// use hash table (blastn only)
pub const eDiagHash: ESeedContainerType = eDiagArray + 1;
/// maximum value for this enumeration
pub const eMaxContainerType: ESeedContainerType = eDiagHash + 1;

/// All the ungapped cutoff values that can change
///  from context to context
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastUngappedCutoffs {
    /// Raw X-dropoff value specified by the
    /// bit score in BlastInitialWordOptions
    pub x_dropoff_init: i32,
    /// Raw X-dropoff value used in the ungapped extension
    pub x_dropoff: i32,
    /// Cutoff score for saving ungapped hits.
    pub cutoff_score: i32,
    /// for blastn, a reduced cutoff score
    /// for use with approximate ungapped
    /// alignments
    pub reduced_nucl_cutoff_score: i32,
}

/// Parameter block that contains a pointer to BlastInitialWordOptions
/// and the values derived from it.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitialWordParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastInitialWordOptions,
    /// largest X-drop cutoff across all contexts
    pub x_dropoff_max: i32,
    /// smallest cutoff score across all contexts
    pub cutoff_score_min: i32,
    /// cutoff values (one per context)
    pub cutoffs: *mut BlastUngappedCutoffs,
    /// How to store offset pairs for initial
    /// seeds?
    pub container_type: ESeedContainerType,
    /// the combined score of all match/mismatch
    /// combinations for aligning four bases
    pub nucl_score_table: [i32; 256],
    /// Use the scoring matrix ( not table )
    /// to score ungapped and gapped alignments
    /// -RMH-
    pub matrix_only_scoring: Boolean,
    /// Should an ungapped extension be
    /// performed?
    pub ungapped_extension: Boolean,
}

/// Computed values used as parameters for gapped alignments.
///  Note that currently the value of the X-dropoff parameter
///  is fixed for all search contexts
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastExtensionParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastExtensionOptions,
    /// X-dropoff value for gapped extension (raw)
    pub gap_x_dropoff: i32,
    /// X-dropoff value for the final gapped
    /// extension (raw)
    pub gap_x_dropoff_final: i32,
}

/// Parameter block for linking HSPs with sum statistics.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastLinkHSPParameters {
    /// Probability of decay for linking HSPs
    pub gap_prob: f64,
    /// Small gap size for linking HSPs
    pub gap_size: i32,
    /// Maximal overlap allowed in successive linked
    /// HSPs
    pub overlap_size: i32,
    /// Decay rate for linking HSPs and calculating
    /// cutoff scores.
    pub gap_decay_rate: f64,
    /// Cutoff sum score for linked HSPs with small
    /// gaps. Small gap calculations are ignored if
    /// this value is set to 0.
    pub cutoff_small_gap: i32,
    /// Cutoff sum score for linked HSPs with big gaps.
    pub cutoff_big_gap: i32,
    /// Length of a longest intron for uneven gap linking
    /// of HSPs.
    pub longest_intron: i32,
}

/// All the gapped cutoff values that can change
///  from context to context
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGappedCutoffs {
    /// Raw cutoff score corresponding to the e-value
    /// provided by the user if no sum stats, the lowest score
    /// to attempt linking on if sum stats are used.
    pub cutoff_score: i32,
    /// Raw cutoff score corresponding to the e-value
    /// provided by user, cutoff_score must be <= this.
    pub cutoff_score_max: i32,
}

/// Parameter block that contains a pointer to BlastHitSavingOptions
/// and the values derived from it.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHitSavingParameters {
    /// The original (unparsed) options.
    pub options: *mut BlastHitSavingOptions,
    /// smallest cutoff score across all contexts
    pub cutoff_score_min: i32,
    /// per-context gapped cutoff information
    pub cutoffs: *mut BlastGappedCutoffs,
    /// Parameters for linking HSPs
    /// with sum statistics; linking
    /// is not done if NULL.
    pub link_hsp_params: *mut BlastLinkHSPParameters,
    /// TRUE if approximate score-only gapped
    /// alignment is used
    pub restricted_align: Boolean,
    /// TRUE if sum stats will be used.  Can override the
    /// do_sum_stats Boolean in the options if criteria for
    /// doing sum stats are not met.
    pub do_sum_stats: Boolean,
    /// Only keep the highest scoring HSP when more than
    /// one HSP overlaps the same region of the query by
    /// more than or equal to mask_level %. -RMH-
    pub mask_level: i32,
    /// lowest ungapped score that can trigger a
    /// gapped alignment if the histlist is already full.
    /// One value for each query.
    pub low_score: *mut i32,
    /// evalue for preliminary search (may be higher for CBS).
    pub prelim_evalue: f64,
}

/// Because approximate gapped alignment adds extra overhead,
///  it should be avoided if there is no performance benefit
///  to using it. To be benficial, most score-only gapped alignments
///  should be the restricted kind, and we can only assure that
///  if the e-value cutoff is not too generous
pub const RESTRICTED_ALIGNMENT_WORST_EVALUE: f64 = 10.0;

/// Scoring parameters block
///  Contains scoring-related information that is actually used
///  for the blast search
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastScoringParameters {
    /// User-provided values for these params
    pub options: *mut BlastScoringOptions,
    /// Reward for a match
    pub reward: i16,
    /// Penalty for a mismatch
    pub penalty: i16,
    /// Extra penalty for starting a gap (scaled version)
    pub gap_open: i32,
    /// Penalty for each gap residue  (scaled version)
    pub gap_extend: i32,
    /// Penalty for shifting a frame in out-of-frame
    /// gapping (scaled version)
    pub shift_pen: i32,
    /// multiplier for all cutoff scores
    pub scale_factor: f64,
}

/// Parameters for setting up effective lengths and search spaces.
/// The real database size values to be used for statistical calculations, if
/// there are no overriding values in options.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastEffectiveLengthsParameters {
    /// User provided values for these
    /// parameters
    pub options: *mut BlastEffectiveLengthsOptions,
    /// Total database length to use in search space
    /// calculations.
    pub real_db_length: i64,
    /// Number of subject sequences to use for search
    /// space calculations
    pub real_num_seqs: i32,
}

/// Returns true if the Karlin-Altschul block doesn't have its lambda, K, and H
/// fields set to negative values. -1 is the sentinel used to mark them as
/// invalid. This can happen if a query sequence is completely masked for
/// example.
/// @param kbp Karlin-Altschul block to examine [in]
/// @return TRUE if its valid, else FALSE
pub unsafe extern "C-unwind" fn s_blast_karlin_blk_is_valid(kbp: *const Blast_KarlinBlk) -> Boolean {
    if kbp.is_null() {
        return FALSE;
    } else {
        return ((*kbp).lambda > 0.0 && (*kbp).k > 0.0 && (*kbp).h > 0.0) as Boolean;
    }
}

/// Returns the first valid Karlin-Altchul block from the list of blocks.
/// @sa s_BlastKarlinBlkIsValid
/// @param kbp_in array of Karlin blocks to be searched [in]
/// @param query_info information on number of queries (specifies number of
/// elements in above array) [in]
/// @param kbp_ret the object to be pointed at [out]
/// @return zero on success, 1 if no valid block found
pub unsafe extern "C-unwind" fn s_blast_find_valid_karlin_blk(
    kbp_in: *mut *mut Blast_KarlinBlk,
    query_info: *const BlastQueryInfo,
    kbp_ret: *mut *mut Blast_KarlinBlk,
) -> i16 {
    let mut i: i32; /* Look for the first valid kbp. */

    /* BLASTERR_NOVALIDKARLINALTSCHUL means no valid block found (blast_message.h) */
    let mut status: i16 = BLASTERR_NOVALIDKARLINALTSCHUL as i16;

    debug_assert!(!kbp_in.is_null() && !query_info.is_null() && !kbp_ret.is_null());

    i = (*query_info).first_context;
    while i <= (*query_info).last_context {
        debug_assert!(
            s_blast_karlin_blk_is_valid(*kbp_in.offset(i as isize))
                == (*(*query_info).contexts.offset(i as isize)).is_valid
        );
        if s_blast_karlin_blk_is_valid(*kbp_in.offset(i as isize)) != 0 {
            *kbp_ret = *kbp_in.offset(i as isize);
            status = 0;
            break;
        }
        i += 1;
    }
    status
}

/// Returns the smallest lambda value from a collection
///  of Karlin-Altchul blocks
/// @param kbp_in array of Karlin blocks to be searched [in]
/// @param query_info information on number of queries (specifies number of
/// elements in above array) [in]
/// @param kbp_out Karlin blocks with smallest lambda [out]
/// @return The smallest lambda value
pub unsafe extern "C-unwind" fn s_blast_find_smallest_lambda(
    kbp_in: *mut *mut Blast_KarlinBlk,
    query_info: *const BlastQueryInfo,
    kbp_out: *mut *mut Blast_KarlinBlk,
) -> f64 {
    let mut i: i32;
    let mut min_lambda: f64 = INT4_MAX as f64;

    debug_assert!(!kbp_in.is_null() && !query_info.is_null());

    i = (*query_info).first_context;
    while i <= (*query_info).last_context {
        debug_assert!(
            s_blast_karlin_blk_is_valid(*kbp_in.offset(i as isize))
                == (*(*query_info).contexts.offset(i as isize)).is_valid
        );
        if s_blast_karlin_blk_is_valid(*kbp_in.offset(i as isize)) != 0 {
            if min_lambda > (**kbp_in.offset(i as isize)).lambda {
                min_lambda = (**kbp_in.offset(i as isize)).lambda;
                if !kbp_out.is_null() {
                    *kbp_out = *kbp_in.offset(i as isize);
                }
            }
        }
        i += 1;
    }

    debug_assert!(min_lambda > 0.0);
    min_lambda
}

/// Deallocate memory for BlastInitialWordParameters.
/// @param parameters Structure to free [in]
pub unsafe extern "C-unwind" fn blast_initial_word_parameters_free(
    mut parameters: *mut BlastInitialWordParameters,
) -> *mut BlastInitialWordParameters {
    if !parameters.is_null() {
        sfree!((*parameters).cutoffs);
        sfree!(parameters);
    }
    null_mut()
}

/// Compute the default cutoff expect value for ungapped extensions
/// @param program The blast program type
/// @return The default per-program expect value
pub unsafe extern "C-unwind" fn s_get_cutoff_evalue(program: EBlastProgramType) -> f64 {
    match program {
        eBlastTypeMapping | eBlastTypeBlastn => {
            return CUTOFF_E_BLASTN;
        }
        eBlastTypeBlastp | eBlastTypeRpsBlast => {
            return CUTOFF_E_BLASTP;
        }
        eBlastTypeBlastx => {
            return CUTOFF_E_BLASTX;
        }
        eBlastTypeTblastn | eBlastTypePsiTblastn | eBlastTypeRpsTblastn => {
            return CUTOFF_E_TBLASTN;
        }
        eBlastTypeTblastx => {
            return CUTOFF_E_TBLASTX;
        }
        _ => {
            abort(); /* should never happen */
        }
    }
    0.0
}

/// Allocate memory for BlastInitialWordParameters and set x_dropoff.
/// Calling BlastInitialWordParametersNew calculates the
/// raw x_dropoff from the bit x_dropoff and puts it into
/// the x_dropoff field of BlastInitialWordParameters*.
/// The container type is also set.  For blastn queries over a certain
/// length eDiagHash is set, otherwise it's eDiagArray.
/// The extension method is also set via a call to s_GetBestExtensionMethod
///
/// @param program_number Type of BLAST program [in]
/// @param word_options The initial word options [in]
/// @param hit_params The hit saving options (needed to calculate cutoff score
///                    for ungapped extensions) [in]
/// @param lookup_wrap contains lookup table so the proper extension
///        method can be set [in]
/// @param sbp Statistical (Karlin-Altschul) information [in]
/// @param query_info Query information [in]
/// @param subject_length Average subject sequence length [in]
/// @param parameters Resulting parameters [out]
pub unsafe extern "C-unwind" fn blast_initial_word_parameters_new(
    program_number: EBlastProgramType,
    word_options: *const BlastInitialWordOptions,
    hit_params: *const BlastHitSavingParameters,
    _lookup_wrap: *const LookupTableWrap,
    sbp: *const BlastScoreBlk,
    query_info: *mut BlastQueryInfo,
    subject_length: u32,
    parameters: *mut *mut BlastInitialWordParameters,
) -> i16 {
    let p: *mut BlastInitialWordParameters;
    let mut kbp: *mut Blast_KarlinBlk = core::ptr::null_mut();
    let mut status: i16 = 0;
    let mut context: i32;
    /* For blastn, use hash table rather
    than diag array for any query longer
    than this */
    let k_query_len_for_hash_table: i32 = 8000;

    /* If parameters pointer is NULL, there is nothing to fill,
    so don't do anything */
    if parameters.is_null() {
        return 0;
    }

    debug_assert!(!word_options.is_null());
    debug_assert!(!sbp.is_null());
    status = s_blast_find_valid_karlin_blk((*sbp).kbp, query_info, &raw mut kbp);
    if status != 0 {
        return status;
    }

    *parameters = calloc(1, size_of::<BlastInitialWordParameters>()).cast();
    p = *parameters;

    if blast_program_is_phi_blast(program_number) != 0 {
        (*p).ungapped_extension = FALSE;
    } else {
        (*p).ungapped_extension = TRUE;
    }

    (*p).cutoffs =
        calloc(((*query_info).last_context + 1) as usize, size_of::<BlastUngappedCutoffs>()).cast();

    (*p).options = word_options.cast_mut();

    /* for each context, compute the expected X-dropoff value */
    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }
        kbp = *(*sbp).kbp.offset(context as isize);
        debug_assert!(s_blast_karlin_blk_is_valid(kbp) != 0);
        if program_number == eBlastTypeBlastn && (*sbp).matrix_only_scoring != 0 {
            /* In this mode our scoring system is matrix only.  Reward/Penalty
             * parameters are shutoff.  Also as the matrix parameters of
             * lambda and K are not available.  We need to treat all scores as
             * raw and avoid using/breaking KA stats. This supports the
             * rmblastn app.
             * -RMH-
             */
            (*(*p).cutoffs.offset(context as isize)).x_dropoff_init = (*word_options).x_dropoff as i32;
        } else {
            (*(*p).cutoffs.offset(context as isize)).x_dropoff_init = ((*sbp).scale_factor
                * ((*word_options).x_dropoff * NCBIMATH_LN2 / (*kbp).lambda).ceil())
                as i32;
        }
        context += 1;
    }

    if blast_program_is_nucleotide(program_number) != 0
        && blast_query_is_pattern(program_number) == 0
        && (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_offset
            + (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_length
            > k_query_len_for_hash_table
    {
        (*p).container_type = eDiagHash;
    } else {
        (*p).container_type = eDiagArray;
    }

    status =
        blast_initial_word_parameters_update(program_number, hit_params, sbp, query_info, subject_length, p);

    if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
        let mut i: i32;
        let reward: i32 = (*sbp).reward;
        let penalty: i32 = (*sbp).penalty;
        let table: *mut i32 = (&raw mut (*p).nucl_score_table).cast();

        /* nucleotide ungapped extensions are first computed
        approximately, and then recomputed exactly if the
        approximate score is high enough. The approximate
        computation considers nucleotides in batches of 4,
        so a table is needed that contains the combined scores
        of all combinations of 4 matches/mismatches */
        i = 0;
        while i < 256 {
            /* break the bit pattern of i into four 2-bit groups.
            If bits in a group are set, that group represents
            a mismatch */
            let mut score: i32 = 0;
            if i & 3 != 0 {
                score += penalty;
            } else {
                score += reward;
            }
            if i >> 2 & 3 != 0 {
                score += penalty;
            } else {
                score += reward;
            }
            if i >> 4 & 3 != 0 {
                score += penalty;
            } else {
                score += reward;
            }
            if i >> 6 != 0 {
                score += penalty;
            } else {
                score += reward;
            }
            *table.offset(i as isize) = score;
            i += 1;
        }
    }

    /* Inherit the state of the ScoreBlk matrix_only_scoring flag to
     * our BlastInitialWordParameters matrix_only_scoring flag.  This
     * is used to disable reward/penalty scoring and bypass KA stats
     * usage.
     * -RMH-
     */
    if program_number == eBlastTypeBlastn && (*sbp).matrix_only_scoring != 0 {
        (*p).matrix_only_scoring = TRUE;
    } else {
        (*p).matrix_only_scoring = FALSE;
    }

    status
}

/// Update cutoff scores in BlastInitialWordParameters structure.
/// @param program_number Type of BLAST program [in]
/// @param hit_params The hit saving parameters, needed to calculate cutoff
///                   score for ungapped extensions. The HSP linking cutoff
///                   might have to be adjusted here. [in] [out]
/// @param sbp Statistical (Karlin-Altschul) information [in]
/// @param query_info Query information [in]
/// @param subject_length Average subject sequence length [in]
/// @param parameters Preallocated parameters [in] [out]
pub unsafe extern "C-unwind" fn blast_initial_word_parameters_update(
    program_number: EBlastProgramType,
    hit_params: *const BlastHitSavingParameters,
    sbp: *const BlastScoreBlk,
    query_info: *mut BlastQueryInfo,
    subj_length: u32,
    parameters: *mut BlastInitialWordParameters,
) -> i16 {
    let kbp_array: *mut *mut Blast_KarlinBlk;
    let mut gapped_calculation: Boolean = TRUE;
    let mut gap_decay_rate: f64 = 0.0;
    let mut cutoff_min: i32 = INT4_MAX;
    let mut xdrop_max: i32 = 0;
    let mut context: i32;
    let k_options: *const BlastInitialWordOptions = (*parameters).options;

    debug_assert!(!sbp.is_null());
    debug_assert!(!hit_params.is_null());
    debug_assert!(!query_info.is_null());

    if !(*sbp).kbp_gap.is_null() {
        kbp_array = (*sbp).kbp_gap;
    } else if !(*sbp).kbp_std.is_null() {
        kbp_array = (*sbp).kbp_std;
        gapped_calculation = FALSE;
    } else {
        return -1;
    }

    /* @todo FIXME hit_params->link_hsp_params is NULL for
    gapped blastn, and so is gap_decay_rate. */
    if !hit_params.is_null() && !(*hit_params).link_hsp_params.is_null() {
        gap_decay_rate = (*(*hit_params).link_hsp_params).gap_decay_rate;
    }

    /* determine the cutoff values for each context, and
    the smallest cutoff score across all contexts */
    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        let mut gap_trigger: i32 = INT4_MAX;
        let mut kbp: *mut Blast_KarlinBlk;
        let mut new_cutoff: i32 = 1;
        let curr_cutoffs: *mut BlastUngappedCutoffs = (*parameters).cutoffs.offset(context as isize);

        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            /* either this context was never valid, or it was
            valid at the beginning of the search but is not
            valid now. The latter means that ungapped
            alignments can still occur to this context,
            so we set the cutoff score to be infinite */
            (*curr_cutoffs).cutoff_score = INT4_MAX;
            context += 1;
            continue;
        }

        /* We calculate the gap_trigger value here and use it as a cutoff
        to save ungapped alignments in a gapped search. The gap trigger
        is also a maximum value for the cutoff in an ungapped search.
        Ungapped blastn is an exception, and it's not clear that it
        should be exceptional. */
        if !(*sbp).kbp_std.is_null() {
            /* this may not be set for gapped blastn */
            kbp = *(*sbp).kbp_std.offset(context as isize);
            if s_blast_karlin_blk_is_valid(kbp) != 0 {
                gap_trigger =
                    (((*k_options).gap_trigger * NCBIMATH_LN2 + (*kbp).log_k) / (*kbp).lambda) as i32;
            }
        }

        if gapped_calculation == 0 || (*sbp).matrix_only_scoring != 0 {
            let mut cutoff_e: f64 = s_get_cutoff_evalue(program_number);
            let mut query_length: i32 = (*(*query_info).contexts.offset(context as isize)).query_length;

            /* include the length of reverse complement for blastn searchs. */
            debug_assert!(query_length > 0);
            if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
                query_length *= 2;
            }

            kbp = *kbp_array.offset(context as isize);
            debug_assert!(s_blast_karlin_blk_is_valid(kbp) != 0);
            blast_cutoffs(
                &raw mut new_cutoff,
                &raw mut cutoff_e,
                kbp,
                (MIN(subj_length as u64, query_length as u64) * subj_length as u64) as i64,
                TRUE,
                gap_decay_rate,
            );

            /* Perform this check for compatibility with the old code */
            if program_number != eBlastTypeBlastn {
                new_cutoff = MIN(new_cutoff, gap_trigger);
            }
        } else {
            new_cutoff = gap_trigger;
        }
        new_cutoff *= (*sbp).scale_factor as i32;
        new_cutoff = MIN(new_cutoff, (*(*hit_params).cutoffs.offset(context as isize)).cutoff_score_max);
        (*curr_cutoffs).cutoff_score = new_cutoff;

        /* Note that x_dropoff_init stays constant throughout the search,
        but the cutoff_score and x_dropoff parameters may be updated
        multiple times, if every subject sequence is treated individually */
        if (*curr_cutoffs).x_dropoff_init == 0 {
            (*curr_cutoffs).x_dropoff = new_cutoff;
        } else {
            (*curr_cutoffs).x_dropoff = (*curr_cutoffs).x_dropoff_init;
        }

        if program_number == eBlastTypeBlastn && (*sbp).matrix_only_scoring != 0 {
            /* In this mode our scoring system is matrix only.  Reward/Penalty
             * parameters are shutoff.  Also as the matrix parameters of
             * lambda and K are not available.  We need to treat all scores as
             * raw and avoid using KA stats. This supports the rmblastn app.
             * Override the modification of x_dropoff and hold it at the
             * initial value.
             * -RMH-
             */
            (*curr_cutoffs).x_dropoff = (*curr_cutoffs).x_dropoff_init;
        }

        /* Check if this is the smallest cutoff seen so far, and
        save both the cutoff and its associated X-drop value if so */
        if new_cutoff < cutoff_min {
            cutoff_min = new_cutoff;
        }

        if xdrop_max < (*curr_cutoffs).x_dropoff {
            xdrop_max = (*curr_cutoffs).x_dropoff;
        }

        /* Nucleotide searches first compute an approximate ungapped
        alignment and compare it to a reduced ungapped cutoff score */
        if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
            (*curr_cutoffs).reduced_nucl_cutoff_score = (0.8 * new_cutoff as f64) as i32;
        }
        context += 1;
    }

    (*parameters).cutoff_score_min = cutoff_min;
    (*parameters).x_dropoff_max = xdrop_max;
    0
}

/// Calculate the raw values for the X-dropoff parameters
/// @param blast_program Program number [in]
/// @param options Already allocated extension options [in]
/// @param sbp Structure containing statistical information [in]
/// @param query_info Query information, needed only for determining the first
///                   context [in]
/// @param parameters Extension parameters [out]
pub unsafe extern "C-unwind" fn blast_extension_parameters_new(
    program_number: EBlastProgramType,
    options: *const BlastExtensionOptions,
    sbp: *mut BlastScoreBlk,
    query_info: *mut BlastQueryInfo,
    parameters: *mut *mut BlastExtensionParameters,
) -> i16 {
    let params: *mut BlastExtensionParameters;

    /* If parameters pointer is NULL, there is nothing to fill,
    so don't do anything */
    if parameters.is_null() {
        return 0;
    }

    if !(*sbp).kbp.is_null() {
        let mut kbp: *mut Blast_KarlinBlk = null_mut();
        let mut status: i16 = 0;
        status = s_blast_find_valid_karlin_blk((*sbp).kbp, query_info, &raw mut kbp);
        if status != 0 {
            return status;
        }
    } else {
        /* The Karlin block is not found, can't do any calculations */
        *parameters = null_mut();
        return -1;
    }

    params = calloc(1, size_of::<BlastExtensionParameters>()).cast();
    *parameters = params;

    (*params).options = options.cast_mut();

    /* Set gapped X-dropoffs only if it is a gapped search. */
    /* @todo FIXME there are no per-context X-dropoff structures
     * because the gapped lambda values happen to be the same for
     * all contexts. That may change in the future
     */
    if !(*sbp).kbp_gap.is_null() {
        let min_lambda: f64 = s_blast_find_smallest_lambda((*sbp).kbp_gap, query_info, null_mut());
        (*params).gap_x_dropoff = ((*options).gap_x_dropoff * NCBIMATH_LN2 / min_lambda) as i32;
        /* Note that this conversion from bits to raw score is done prematurely
        when rescaling and composition based statistics is applied, as we
        lose precision. Therefore this is redone in Kappa_RedoAlignmentCore */
        (*params).gap_x_dropoff_final =
            MAX((*options).gap_x_dropoff_final * NCBIMATH_LN2 / min_lambda, (*params).gap_x_dropoff as f64)
                as i32;
    }

    if (*sbp).scale_factor > 1.0 {
        debug_assert!(blast_program_is_rps_blast(program_number) != 0);
        (*params).gap_x_dropoff *= (*sbp).scale_factor as i32;
        (*params).gap_x_dropoff_final *= (*sbp).scale_factor as i32;
    }

    if program_number == eBlastTypeBlastn && (*sbp).matrix_only_scoring != 0 {
        /* In this mode our scoring system is matrix only.  Reward/Penalty
         * parameters are shutoff.  Also as the matrix parameters of
         * lambda and K are not available.  We need to treat all scores as
         * raw and avoid using/breaking KA stats. This supports the
         * rmblastn app.
         * -RMH-
         */
        (*params).gap_x_dropoff = (*options).gap_x_dropoff as i32;
        (*params).gap_x_dropoff_final = (*options).gap_x_dropoff_final as i32;
    }

    if program_number == eBlastTypeMapping {
        (*params).gap_x_dropoff = (*options).gap_x_dropoff as i32;
    }

    0
}

/// Deallocate memory for BlastExtensionParameters.
/// @param parameters Structure to free [in]
pub unsafe extern "C-unwind" fn blast_extension_parameters_free(
    mut parameters: *mut BlastExtensionParameters,
) -> *mut BlastExtensionParameters {
    sfree!(parameters);
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_scoring_parameters_free(
    mut parameters: *mut BlastScoringParameters,
) -> *mut BlastScoringParameters {
    sfree!(parameters);
    null_mut()
}

/// -RMH-: Added new function ( for debuging )
pub unsafe extern "C-unwind" fn print_blast_scoring_parameters(params: *mut BlastScoringParameters) {
    if params.is_null() {
        printf(c"parameters{ null }\n".as_ptr());
        return;
    }
    printf(c"BlastScoringParameters:\n".as_ptr());
    if (*params).options.is_null() {
        printf(c"  options = NULL\n".as_ptr());
    } else {
        let options: *mut BlastScoringOptions = (*params).options;
        printf(c"  options:\n".as_ptr());
        printf(c"    matrix = %s\n".as_ptr(), (*options).matrix);
        printf(c"    matrix_path = %s\n".as_ptr(), (*options).matrix_path);
        printf(c"    reward = %d\n".as_ptr(), (*options).reward as i32);
        printf(c"    penalty = %d\n".as_ptr(), (*options).penalty as i32);
        printf(c"    gapped_calculation = %d\n".as_ptr(), (*options).gapped_calculation as i32);
        printf(
            c"    complexity_adjusted_scoring = %d\n".as_ptr(),
            (*options).complexity_adjusted_scoring as i32,
        );
        printf(c"    gap_open = %d\n".as_ptr(), (*options).gap_open);
        printf(c"    gap_extend = %d\n".as_ptr(), (*options).gap_extend);
        printf(c"    is_ooframe = %d\n".as_ptr(), (*options).is_ooframe as i32);
        printf(c"    shift_pen = %d\n".as_ptr(), (*options).shift_pen);
        printf(c"    program_number = %d\n".as_ptr(), (*options).program_number);
    }
    printf(c"  reward = %d\n".as_ptr(), (*params).reward as i32);
    printf(c"  penalty = %d\n".as_ptr(), (*params).penalty as i32);
    printf(c"  gap_open = %d\n".as_ptr(), (*params).gap_open);
    printf(c"  gap_extend = %d\n".as_ptr(), (*params).gap_extend);
    printf(c"  shift_pen = %d\n".as_ptr(), (*params).shift_pen);
    printf(c"  scale_factor = %f\n\n".as_ptr(), (*params).scale_factor);
}

/// Calculate scaled cutoff scores and gap penalties
/// @param options Already allocated scoring options [in]
/// @param sbp Structure containing scale factor [in]
/// @param parameters Scoring parameters [out]
pub unsafe extern "C-unwind" fn blast_scoring_parameters_new(
    score_options: *const BlastScoringOptions,
    sbp: *mut BlastScoreBlk,
    parameters: *mut *mut BlastScoringParameters,
) -> i16 {
    let params: *mut BlastScoringParameters;
    let scale_factor: f64;

    if score_options.is_null() {
        return 1;
    }

    params = calloc(1, size_of::<BlastScoringParameters>()).cast();
    *parameters = params;
    if params.is_null() {
        return 2;
    }

    (*params).options = score_options.cast_mut();
    scale_factor = (*sbp).scale_factor;
    (*params).scale_factor = scale_factor;
    (*params).reward = (*score_options).reward;
    (*params).penalty = (*score_options).penalty;
    (*params).gap_open = (*score_options).gap_open * scale_factor as i32;
    (*params).gap_extend = (*score_options).gap_extend * scale_factor as i32;
    (*params).shift_pen = (*score_options).shift_pen * scale_factor as i32;
    0
}

/// Deallocate memory for BlastEffectiveLengthsParameters*.
/// @param parameters Structure to free [in]
pub unsafe extern "C-unwind" fn blast_effective_lengths_parameters_free(
    mut parameters: *mut BlastEffectiveLengthsParameters,
) -> *mut BlastEffectiveLengthsParameters {
    sfree!(parameters);

    null_mut()
}

/// Allocate memory for BlastEffectiveLengthsParameters
/// @param options The user provided options [in]
/// @param db_length The database length [in]
/// @param num_seqs Number of sequences in database [in]
/// @param parameters The parameters structure returned [out]
pub unsafe extern "C-unwind" fn blast_effective_lengths_parameters_new(
    options: *const BlastEffectiveLengthsOptions,
    db_length: i64,
    num_seqs: i32,
    parameters: *mut *mut BlastEffectiveLengthsParameters,
) -> i16 {
    *parameters = calloc(1, size_of::<BlastEffectiveLengthsParameters>()).cast();
    (**parameters).options = options.cast_mut();
    (**parameters).real_db_length = db_length;
    (**parameters).real_num_seqs = num_seqs;
    0
}

/// Deallocate memory for BlastLinkHSPParameters;
/// @param parameters Structure to free [in]
pub unsafe extern "C-unwind" fn blast_link_hsp_parameters_free(
    mut parameters: *mut BlastLinkHSPParameters,
) -> *mut BlastLinkHSPParameters {
    sfree!(parameters);
    null_mut()
}

/// Initialize the linking HSPs parameters with default values.
/// @param program_number Type of BLAST program [in]
/// @param gapped_calculation Is this a gapped search? [in]
/// @param link_hsp_params Initialized parameters structure [out]
pub unsafe extern "C-unwind" fn blast_link_hsp_parameters_new(
    program_number: EBlastProgramType,
    gapped_calculation: Boolean,
    link_hsp_params: *mut *mut BlastLinkHSPParameters,
) -> i16 {
    let params: *mut BlastLinkHSPParameters;

    if link_hsp_params.is_null() {
        return -1;
    }

    params = calloc(1, size_of::<BlastLinkHSPParameters>()).cast();

    if program_number == eBlastTypeBlastn || gapped_calculation == 0 {
        (*params).gap_prob = BLAST_GAP_PROB;
        (*params).gap_decay_rate = BLAST_GAP_DECAY_RATE;
    } else {
        (*params).gap_prob = BLAST_GAP_PROB_GAPPED;
        (*params).gap_decay_rate = BLAST_GAP_DECAY_RATE_GAPPED;
    }
    (*params).gap_size = BLAST_GAP_SIZE;
    (*params).overlap_size = BLAST_OVERLAP_SIZE;

    *link_hsp_params = params;
    0
}

/// Update BlastLinkHSPParameters, using calculated values of other parameters.
/// @param word_params Initial word parameters [in]
/// @param hit_params Hit saving parameters, including the link HSP
///                   parameters [in] [out]
/// @param gapped_calculation Is this a gapped search? [in]
pub unsafe extern "C-unwind" fn blast_link_hsp_parameters_update(
    word_params: *const BlastInitialWordParameters,
    hit_params: *const BlastHitSavingParameters,
    gapped_calculation: Boolean,
) -> i16 {
    if word_params.is_null() || hit_params.is_null() {
        return -1;
    }
    if (*hit_params).link_hsp_params.is_null() {
        return 0;
    }

    if gapped_calculation != 0 {
        /* FIXME, is this correct?? */
        (*(*hit_params).link_hsp_params).cutoff_small_gap = (*word_params).cutoff_score_min;
    } else {
        /* For all ungapped programs other than blastn, this value will be
        recalculated anyway in CalculateLinkHSPCutoffs, but for blastn
        this will be the final value. */
        (*(*hit_params).link_hsp_params).cutoff_small_gap = (*word_params).cutoff_score_min;
    }

    0
}

/// Returns the estimated expect value for the pattern match with a given scoring alignment.
///  The true expect value is calculated based upon the number of times a pattern is actually
///  found in the database.
/// @param score score from alignment [in]
/// @param query_info provides statistical information on pattern [in]
/// @param sbp provides Karlin-Altschul statistical params [in]
/// @param effNumPatterns Number of times pattern occurs taking overlaps into account [in]
/// @return estimated expect value.
pub unsafe extern "C-unwind" fn s_get_estimated_phi_expect(
    score: i32,
    query_info: *const BlastQueryInfo,
    sbp: *const BlastScoreBlk,
    eff_num_patterns: i32,
) -> f64 {
    let param_c: f64;
    let lambda: f64;
    let evalue: f64;
    let pattern_space: i64;

    param_c = (**(*sbp).kbp.add(0)).param_c;
    lambda = (**(*sbp).kbp.add(0)).lambda;

    pattern_space = (*(*query_info).contexts.add(0)).eff_searchsp;

    /* We estimate the number of times pattern will occur. */
    evalue = pattern_space as f64
        * param_c
        * (1.0 + lambda * score as f64)
        * eff_num_patterns as f64
        * (*(*query_info).pattern_info).probability
        * exp(-lambda * score as f64);

    evalue
}

/// Estimates a cutoff score for use in preliminary gapped stage of phiblast.
/// The low score must be at least 1 so that hits matching only the pattern
/// are not returned.
/// @param ethresh expect value to provide score for [in]
/// @param query_info provides statistical information on pattern [in]
/// @param sbp provides Karlin-Altschul statistical params [in]
/// @return cutoff score
pub unsafe extern "C-unwind" fn s_phi_blast_cutoff_score(
    ethresh: f64,
    query_info: *const BlastQueryInfo,
    sbp: *const BlastScoreBlk,
) -> i32 {
    let mut low_score: i32 = 1;
    let mut high_score: i32 = 100;
    let mut iteration: i32 = 0;
    let k_max_iter: i32 = 20;
    let mut eff_num_patterns: i32 = 0;

    debug_assert!(!query_info.is_null() && !(*query_info).pattern_info.is_null() && !sbp.is_null());

    eff_num_patterns = phi_blast_get_effective_number_of_patterns(query_info);

    iteration = 0;
    while iteration < k_max_iter {
        let target_score: i32 = (low_score + high_score) / 2;
        let expect: f64 = s_get_estimated_phi_expect(target_score, query_info, sbp, eff_num_patterns);
        if expect > ethresh {
            low_score = target_score;
        } else {
            high_score = target_score;
        }

        if high_score - low_score <= 1 {
            break;
        }
        iteration += 1;
    }
    low_score
}

/// Deallocate memory for BlastHitSavingOptions*.
/// @param parameters Structure to free [in]
pub unsafe extern "C-unwind" fn blast_hit_saving_parameters_free(
    mut parameters: *mut BlastHitSavingParameters,
) -> *mut BlastHitSavingParameters {
    if !parameters.is_null() {
        sfree!((*parameters).cutoffs);
        sfree!((*parameters).link_hsp_params);
        if !(*parameters).low_score.is_null() {
            sfree!((*parameters).low_score);
        }
        sfree!(parameters);
    }
    null_mut()
}

/// Allocate memory and initialize the BlastHitSavingParameters structure.
/// Calculates the (raw) score cutoff given an expect value and puts
/// it in the "cutoff_score" field of the returned BlastHitSavingParameters*
///
/// @param program_number Number of the BLAST program [in]
/// @param options The given hit saving options [in]
/// @param sbp Scoring block, needed for calculating score cutoff from
///            e-value [in]
/// @param query_info Query information, needed for calculating score cutoff
///                   from e-value [in]
/// @param avg_subject_length average length of subject sequence [in]
/// @param compositionBasedStats follows -t option in blastp [in]
/// @param parameters Resulting parameters [out]
pub unsafe extern "C-unwind" fn blast_hit_saving_parameters_new(
    program_number: EBlastProgramType,
    options: *const BlastHitSavingOptions,
    sbp: *const BlastScoreBlk,
    query_info: *const BlastQueryInfo,
    avg_subj_length: i32,
    composition_based_stats: i32,
    parameters: *mut *mut BlastHitSavingParameters,
) -> i16 {
    let mut gapped_calculation: Boolean = TRUE;
    let mut status: i16 = 0;
    let params: *mut BlastHitSavingParameters;

    /* If parameters pointer is NULL, there is nothing to fill,
    so don't do anything */
    if parameters.is_null() {
        return 0;
    }

    *parameters = null_mut();

    debug_assert!(!options.is_null());
    debug_assert!(!sbp.is_null());

    if (*sbp).kbp_gap.is_null() {
        gapped_calculation = FALSE;
    }

    if (*options).do_sum_stats != 0 && gapped_calculation != 0 && avg_subj_length <= 0 {
        return 1;
    }

    /* If parameters have not yet been created, allocate and fill all
    parameters that are constant throughout the search */
    params = calloc(1, size_of::<BlastHitSavingParameters>()).cast();
    *parameters = params;

    if params.is_null() {
        return 1;
    }

    // -RMH-  Initialize mask_level to default
    (*params).mask_level = 101;

    (*params).do_sum_stats = (*options).do_sum_stats;
    (*params).options = options.cast_mut();
    /* Each context gets its own gapped cutoff data */
    (*params).cutoffs =
        calloc(((*query_info).last_context + 1) as usize, size_of::<BlastGappedCutoffs>()).cast();

    if (*params).do_sum_stats != 0 {
        blast_link_hsp_parameters_new(program_number, gapped_calculation, &raw mut (*params).link_hsp_params);

        if (blast_query_is_translated(program_number) != 0
            || blast_subject_is_translated(program_number) != 0)
            && program_number != eBlastTypeTblastx
        {
            /* The program may use Blast_UnevenGapLinkHSPs find significant
            collections of distinct alignments */
            /* the largest gap permitted in the
             * translated sequence */
            let max_protein_gap: i32;

            max_protein_gap = ((*options).longest_intron - 2) / 3;
            if gapped_calculation != 0 {
                if (*options).longest_intron == 0 {
                    /* a zero value of longest_intron invokes the
                     * default behavior, which for gapped calculation is
                     * to set longest_intron to a predefined value. */
                    (*(*params).link_hsp_params).longest_intron = (DEFAULT_LONGEST_INTRON - 2) / 3;
                } else if max_protein_gap <= 0 {
                    /* A nonpositive value of max_protein_gap disables linking */
                    (*params).link_hsp_params = blast_link_hsp_parameters_free((*params).link_hsp_params);
                    (*params).do_sum_stats = FALSE;
                } else {
                    /* the value of max_protein_gap is positive */
                    (*(*params).link_hsp_params).longest_intron = max_protein_gap;
                }
            } else {
                /* This is an ungapped calculation. */
                /* For ungapped calculations, we preserve the old behavior
                 * of the longest_intron parameter to maintain
                 * backward-compatibility with older versions of BLAST. */
                (*(*params).link_hsp_params).longest_intron = MAX(max_protein_gap, 0);
            }
        }
    }

    if (*options).low_score_perc > 0.00001 {
        (*params).low_score = calloc((*query_info).num_queries as usize, size_of::<i32>()).cast();
    } else {
        (*params).low_score = null_mut();
    }

    status = blast_hit_saving_parameters_update(
        program_number,
        sbp,
        query_info,
        avg_subj_length,
        composition_based_stats,
        params,
    );

    status
}

/// Updates cutoff scores in hit saving parameters.
/// @param program_number Number of the BLAST program [in]
/// @param sbp Scoring block, needed for calculating score cutoff from
///            e-value [in]
/// @param query_info Query information, needed for calculating score cutoff
///                   from e-value [in]
/// @param avg_subject_length average length of subject sequence, used in sum_stats
///            mode [in]
/// @param compositionBasedStats follows -t option in blastp [in]
/// @param parameters Preallocated parameters [in] [out]
pub unsafe extern "C-unwind" fn blast_hit_saving_parameters_update(
    program_number: EBlastProgramType,
    sbp: *const BlastScoreBlk,
    query_info: *const BlastQueryInfo,
    avg_subject_length: i32,
    composition_based_stats: i32,
    params: *mut BlastHitSavingParameters,
) -> i16 {
    let options: *mut BlastHitSavingOptions;
    let kbp_array: *mut *mut Blast_KarlinBlk;
    let scale_factor: f64 = (*sbp).scale_factor;
    let mut gapped_calculation: Boolean = TRUE;
    let mut context: i32;

    debug_assert!(!params.is_null());
    debug_assert!(!query_info.is_null());

    options = (*params).options;

    /* if there is a performance benefit to doing so, perform
    approximate score-only gapped alignment. While this can
    in principle apply to any search, only blastp has been
    carefully analyzed */
    if program_number == eBlastTypeBlastp
        && gapped_calculation != 0
        && (*options).expect_value <= RESTRICTED_ALIGNMENT_WORST_EVALUE
    {
        (*params).restricted_align = TRUE;
    }

    /* Scoring options are not available here, but we can determine whether
    this is a gapped or ungapped search by checking whether gapped
    Karlin blocks have been set. */
    if !(*sbp).kbp_gap.is_null() {
        kbp_array = (*sbp).kbp_gap;
    } else if !(*sbp).kbp.is_null() {
        kbp_array = (*sbp).kbp;
        gapped_calculation = FALSE;
    } else {
        return -1;
    }
    (*params).prelim_evalue = (*options).expect_value; /* evalue and prelim_evalue same if no CBS. */

    // Set masklevel parameter -RMH-
    if (program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping)
        && (*options).mask_level >= 0
    {
        (*params).mask_level = (*options).mask_level;
    }

    /* Calculate cutoffs based on effective length information */
    if (*options).cutoff_score > 0 {
        let new_cutoff: i32 = (*options).cutoff_score * (*sbp).scale_factor as i32;
        context = (*query_info).first_context;
        while context <= (*query_info).last_context {
            (*(*params).cutoffs.offset(context as isize)).cutoff_score = new_cutoff;
            (*(*params).cutoffs.offset(context as isize)).cutoff_score_max = new_cutoff;
            if program_number == eBlastTypeBlastn && (*sbp).matrix_only_scoring != 0 {
                /* In this mode our scoring system is matrix only.  Reward/Penalty
                 * parameters are shutoff.  Also as the matrix parameters of
                 * lambda and K are not available.  We need to treat all scores as
                 * raw and avoid using KA stats. This supports the rmblastn app.
                 * Override the modification of x_dropoff and hold it at the
                 * initial value.
                 * -RMH-
                 */
                (*(*params).cutoffs.offset(context as isize)).cutoff_score = (*options).cutoff_score;
                (*(*params).cutoffs.offset(context as isize)).cutoff_score_max = (*options).cutoff_score / 2;
            }
            context += 1;
        }
        (*params).cutoff_score_min = new_cutoff;
    } else if blast_program_is_phi_blast(program_number) != 0 {
        let new_cutoff: i32 = (*sbp).scale_factor as i32
            * s_phi_blast_cutoff_score(5.0 * (*options).expect_value, query_info, sbp);
        context = (*query_info).first_context;
        while context <= (*query_info).last_context {
            (*(*params).cutoffs.offset(context as isize)).cutoff_score = new_cutoff;
            (*(*params).cutoffs.offset(context as isize)).cutoff_score_max = new_cutoff;
            context += 1;
        }
        (*params).cutoff_score_min = new_cutoff;
    } else {
        let mut cutoff_min: i32 = INT4_MAX;
        let mut kbp: *mut Blast_KarlinBlk;

        context = (*query_info).first_context;
        while context <= (*query_info).last_context {
            let mut searchsp: i64;
            let mut new_cutoff: i32 = 1;
            let mut evalue: f64 = (*options).expect_value;

            if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
                (*(*params).cutoffs.offset(context as isize)).cutoff_score = INT4_MAX;
                context += 1;
                continue;
            }

            kbp = *kbp_array.offset(context as isize);
            debug_assert!(s_blast_karlin_blk_is_valid(kbp) != 0);
            searchsp = (*(*query_info).contexts.offset(context as isize)).eff_searchsp;

            /* translated RPS searches must scale the search space down */
            /* @todo FIXME why only scale down rpstblastn search space?  */
            if program_number == eBlastTypeRpsTblastn {
                searchsp /= NUM_FRAMES as i64;
            }

            (*params).prelim_evalue = evalue; /* evalue and prelim_evalue same if no CBS. */
            /* Get cutoff_score for specified evalue. */
            if !(*sbp).gbp.is_null() && (*(*sbp).gbp).filled != 0 {
                /* If cbs greater than 1 (2 or 3), then increase expect value by 5 for preliminary search. */
                let cbs_stretch: i32 = if composition_based_stats > 1 { 5 } else { 1 };
                (*params).prelim_evalue = cbs_stretch as f64 * evalue;
                new_cutoff = blast_spouge_eto_s(
                    cbs_stretch as f64 * evalue,
                    kbp,
                    (*sbp).gbp,
                    (*(*query_info).contexts.offset(context as isize)).query_length,
                    avg_subject_length,
                );
            } else {
                blast_cutoffs(&raw mut new_cutoff, &raw mut evalue, kbp, searchsp, FALSE, 0.0);
            }
            (*(*params).cutoffs.offset(context as isize)).cutoff_score = new_cutoff;
            (*(*params).cutoffs.offset(context as isize)).cutoff_score_max = new_cutoff;
            context += 1;
        }

        /* If using sum statistics, use a modified cutoff score
        if that turns out smaller */
        if !(*params).link_hsp_params.is_null() && gapped_calculation != 0 {
            let mut evalue_hsp: f64 = 1.0;
            let concat_qlen: i32 = (*(*query_info).contexts.offset((*query_info).last_context as isize))
                .query_offset
                + (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_length;
            let avg_qlen: i32 = concat_qlen / ((*query_info).last_context + 1);
            let searchsp: i64 = MIN(avg_qlen, avg_subject_length) as i64 * avg_subject_length as i64;

            debug_assert!(!(*params).link_hsp_params.is_null());

            context = (*query_info).first_context;
            while context <= (*query_info).last_context {
                let mut new_cutoff: i32 = 1;

                if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
                    context += 1;
                    continue;
                }

                kbp = *kbp_array.offset(context as isize);
                debug_assert!(s_blast_karlin_blk_is_valid(kbp) != 0);
                blast_cutoffs(
                    &raw mut new_cutoff,
                    &raw mut evalue_hsp,
                    kbp,
                    searchsp,
                    TRUE,
                    (*(*params).link_hsp_params).gap_decay_rate,
                );
                (*(*params).cutoffs.offset(context as isize)).cutoff_score =
                    MIN(new_cutoff, (*(*params).cutoffs.offset(context as isize)).cutoff_score);
                context += 1;
            }
        }

        /* scale up the computed cutoffs, and find the smallest one */
        context = (*query_info).first_context;
        while context <= (*query_info).last_context {
            if (*(*query_info).contexts.offset(context as isize)).is_valid != 0 {
                (*(*params).cutoffs.offset(context as isize)).cutoff_score *= scale_factor as i32;
                (*(*params).cutoffs.offset(context as isize)).cutoff_score_max *= scale_factor as i32;
                cutoff_min = MIN(cutoff_min, (*(*params).cutoffs.offset(context as isize)).cutoff_score);
            }
            context += 1;
        }
        (*params).cutoff_score_min = cutoff_min;
    }

    0
}

/// FIXME, move to blast_engine.c and make private?
pub unsafe extern "C-unwind" fn calculate_link_hsp_cutoffs(
    program: EBlastProgramType,
    query_info: *mut BlastQueryInfo,
    sbp: *const BlastScoreBlk,
    link_hsp_params: *mut BlastLinkHSPParameters,
    word_params: *const BlastInitialWordParameters,
    mut db_length: i64,
    mut subject_length: i32,
) {
    let mut kbp: *mut Blast_KarlinBlk = null_mut();
    let gap_prob: f64;
    let gap_decay_rate: f64;
    let mut x_variable: f64;
    let y_variable: f64;
    let expected_length: i32;
    let window_size: i32;
    let mut query_length: i32;
    let search_sp: i64;
    let k_epsilon: f64 = 1.0e-9;

    if link_hsp_params.is_null() {
        return;
    }

    /* Get KarlinBlk for context with smallest lambda (still greater than zero) */
    s_blast_find_smallest_lambda((*sbp).kbp, query_info, &raw mut kbp);
    if kbp.is_null() {
        return;
    }

    window_size = (*link_hsp_params).gap_size + (*link_hsp_params).overlap_size + 1;
    (*link_hsp_params).gap_prob = BLAST_GAP_PROB;
    gap_prob = (*link_hsp_params).gap_prob;
    gap_decay_rate = (*link_hsp_params).gap_decay_rate;
    /* Use average query length */
    query_length = ((*(*query_info).contexts.offset((*query_info).last_context as isize)).query_offset
        + (*(*query_info).contexts.offset((*query_info).last_context as isize)).query_length
        - 1)
        / ((*query_info).last_context + 1);

    if blast_subject_is_translated(program) != 0 || program == eBlastTypeRpsTblastn {
        /* Lengths in subsequent calculations should be on the protein scale */
        subject_length /= CODON_LENGTH;
        db_length /= CODON_LENGTH as i64;
    }

    /* Subtract off the expected score. */
    expected_length =
        blast_nint(log((*kbp).k * query_length as f64 * subject_length as f64) / (*kbp).h) as i32;
    query_length = query_length - expected_length;

    subject_length = subject_length - expected_length;
    query_length = MAX(query_length, 1);
    subject_length = MAX(subject_length, 1);

    /* If this is a database search, use database length, else the single
    subject sequence length */
    if db_length > subject_length as i64 {
        y_variable = log(db_length as f64 / subject_length as f64) * (*kbp).k / gap_decay_rate;
    } else {
        y_variable = log((subject_length + expected_length) as f64 / subject_length as f64) * (*kbp).k
            / gap_decay_rate;
    }

    search_sp = query_length as i64 * subject_length as i64;
    x_variable = 0.25 * y_variable * search_sp as f64;

    /* To use "small" gaps the query and subject must be "large" compared to
    the gap size. If small gaps may be used, then the cutoff values must be
    adjusted for the "bayesian" possibility that both large and small gaps
    are being checked for. */
    if search_sp > (8 * window_size * window_size) as i64 {
        x_variable /= 1.0 - gap_prob + k_epsilon;
        (*link_hsp_params).cutoff_big_gap = (log(x_variable) / (*kbp).lambda).floor() as i32 + 1;
        x_variable = y_variable * (window_size * window_size) as f64;
        x_variable /= gap_prob + k_epsilon;
        (*link_hsp_params).cutoff_small_gap =
            MAX((*word_params).cutoff_score_min, (log(x_variable) / (*kbp).lambda).floor() as i32 + 1);
    } else {
        (*link_hsp_params).cutoff_big_gap = (log(x_variable) / (*kbp).lambda).floor() as i32 + 1;
        /* The following is equivalent to forcing small gap rule to be ignored
        when linking HSPs. */
        (*link_hsp_params).gap_prob = 0.0;
        (*link_hsp_params).cutoff_small_gap = 0;
    }

    (*link_hsp_params).cutoff_big_gap *= (*sbp).scale_factor as i32;
    (*link_hsp_params).cutoff_small_gap *= (*sbp).scale_factor as i32;
}

/// For debugging within the C core -RMH-
pub unsafe extern "C-unwind" fn print_blast_initial_word_paramters(
    word_params: *mut BlastInitialWordParameters,
    query_info: *mut BlastQueryInfo,
) {
    let mut context: i32;
    printf(c"BlastInitialWordParamters:\n".as_ptr());
    printf(c"  x_dropoff_max = %d\n".as_ptr(), (*word_params).x_dropoff_max);
    printf(c"  cutoff_score_min = %d\n".as_ptr(), (*word_params).cutoff_score_min);
    printf(c"  cutoffs:\n".as_ptr());
    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }
        printf(
            c"    %d x_dropoff_init = %d\n".as_ptr(),
            context,
            (*(*word_params).cutoffs.offset(context as isize)).x_dropoff_init,
        );
        printf(
            c"    %d x_dropoff = %d\n".as_ptr(),
            context,
            (*(*word_params).cutoffs.offset(context as isize)).x_dropoff,
        );
        printf(
            c"    %d cutoff_score = %d\n".as_ptr(),
            context,
            (*(*word_params).cutoffs.offset(context as isize)).cutoff_score,
        );
        printf(
            c"    %d reduced_nucl_cutoff_score = %d\n".as_ptr(),
            context,
            (*(*word_params).cutoffs.offset(context as isize)).reduced_nucl_cutoff_score,
        );
        context += 1;
    }
}

/// For debugging within the C core -RMH-
pub unsafe extern "C-unwind" fn print_blast_extension_parameters(ext_params: *mut BlastExtensionParameters) {
    printf(c"BlastExtensionParameters:\n".as_ptr());
    printf(c"  gap_x_dropoff = %d\n".as_ptr(), (*ext_params).gap_x_dropoff);
    printf(c"  gap_x_dropoff_final = %d\n".as_ptr(), (*ext_params).gap_x_dropoff_final);
}

/// For debugging within the C core -RMH-
pub unsafe extern "C-unwind" fn print_blast_hit_saving_parameters(
    hit_params: *mut BlastHitSavingParameters,
    query_info: *mut BlastQueryInfo,
) {
    let mut context: i32;
    printf(c"BlastHitSavingParameters:\n".as_ptr());
    printf(c"  cutoff_score_min = %d\n".as_ptr(), (*hit_params).cutoff_score_min);
    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        if (*(*query_info).contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }
        printf(
            c"    %d cutoff_score = %d\n".as_ptr(),
            context,
            (*(*hit_params).cutoffs.offset(context as isize)).cutoff_score,
        );
        printf(
            c"    %d cutoff_score_max = %d\n".as_ptr(),
            context,
            (*(*hit_params).cutoffs.offset(context as isize)).cutoff_score_max,
        );
        context += 1;
    }
}

/// For debugging within the C core -RMH-
pub unsafe extern "C-unwind" fn print_all_parameters(
    hit_params: *mut BlastHitSavingParameters,
    ext_params: *mut BlastExtensionParameters,
    word_params: *mut BlastInitialWordParameters,
    query_info: *mut BlastQueryInfo,
) {
    print_blast_initial_word_paramters(word_params, query_info);
    print_blast_extension_parameters(ext_params);
    print_blast_hit_saving_parameters(hit_params, query_info);
}
