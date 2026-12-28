//! Port of `src/algo/blast/core/blast_posit.c` and `src/algo/blast/core/blast_posit.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use core::ptr::null_mut;
use libc::calloc;
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_encoding::{BLASTAA_SEQ_CODE, BLASTAA_SIZE};
use crate::algo::blast::core::blast_psi_priv::{_psi_allocate_matrix, _psi_deallocate_matrix, _psi_update_lambda_k, kPSIScaleFactor, kPositScalingNumIterations, kPositScalingPercent};
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MAX, BLAST_SCORE_MIN, BlastScoreBlk, Blast_KarlinBlk, Blast_ScoreFreq, blast_karlin_lambda_nr, blast_score_freq_free};
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::matrix_freq_ratios::{SFreqRatios, _psi_matrix_frequency_ratios_free, _psi_matrix_frequency_ratios_new};
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, INT2_MIN, TRUE};
use crate::c_compat::fmuladd;

// ===== src/algo/blast/core/blast_posit.h =====

/// number of real aminoacids (i.e.: does not include U, X, B, etc)
pub const PRO_TRUE_ALPHABET_SIZE: i32 = 20;

/// range of scores in a matrix
pub const kScoreMatrixScoreRange: i32 = 10000;

/// Structure used to pass data into the scaling routines. All fields marked as
/// alias are not owned by this structure.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Kappa_posSearchItems {
    /// PSSM
    pub pos_matrix: *mut *mut i32,
    /// Scaled PSSM [alias]
    pub pos_private_matrix: *mut *mut i32,
    /// PSSM's frequency ratios [alias]
    pub pos_freqs: *mut *mut f64,
    /// Frequecy ratios for underlying scoring matrix
    pub std_freq_ratios: *mut SFreqRatios,
    /// Length of the query sequence, specifies the number of columns in the
    /// matrices in this structure
    pub query_length: u32,
}

/// Structure used to pass data into the scaling routines. All fields marked as
/// aliases refer to fields in the BlastScoreBlk structure and are NOT owned by
/// this structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Kappa_compactSearchItems {
    /// Query sequence data in ncbistdaa format without sentinel bytes [alias]
    pub query: *mut u8,
    /// Length of the sequence above
    pub qlength: i32,
    /// Size of the alphabet @sa BLASTAA_SIZE
    pub alphabet_size: i32,
    /// Standard substitution scoring matrix [alias]
    pub matrix: *mut *mut i32,
    /// Ungapped Karlin-Altschul parameters [alias]
    pub kbp_std: *mut *mut Blast_KarlinBlk,
    /// Ungapped PSI-BLAST Karlin-Altschul parameters [alias]
    pub kbp_psi: *mut *mut Blast_KarlinBlk,
    /// Gapped Karlin-Altschul parameters [alias]
    pub kbp_gap_std: *mut *mut Blast_KarlinBlk,
    /// Gapped PSI-BLAST Karlin-Altschul parameters [alias]
    pub kbp_gap_psi: *mut *mut Blast_KarlinBlk,
    /// Lambda calculated using standard residue compositions for the query and
    /// database sequences
    pub lambda_ideal: f64,
    /// K calculated using standard residue compositions for the query and
    /// database sequences
    pub k_ideal: f64,
    /// Array of standard residue probabilities, as those returned by
    /// BLAST_GetStandardAaProbabilities
    pub standard_prob: *mut f64,
}

// ===== src/algo/blast/core/blast_posit.c =====

pub static trueCharPositions: [i32; PRO_TRUE_ALPHABET_SIZE as usize] = [1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,22];

/// Allocates a new Kappa_posSearchItems structure
/// @param queryLength length of the query sequence [in]
/// @param matrix_name name of the underlying matrix name to use [in]
/// @param posPrivateMatrix scaled pssm, allocated with dimensions queryLength
/// by BLASTAA_SIZE. This is owned by the caller [in|out]
/// @param posFreqs PSSM's frequency ratios, allocated with dimensions
/// queryLength by BLASTAA_SIZE. This is owned by the caller [in|out]
/// @return newly allocated structure or NULL if out of memory
pub unsafe extern "C" fn kappa_pos_search_items_new(
    query_length: u32,
    matrix_name: *const c_char,
    pos_private_matrix: *mut *mut i32,
    pos_freqs: *mut *mut f64,
) -> *mut Kappa_posSearchItems {
    let mut retval: *mut Kappa_posSearchItems = null_mut();

    retval = calloc(1, size_of::<Kappa_posSearchItems>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).pos_matrix =
        _psi_allocate_matrix(query_length, BLASTAA_SIZE as u32, size_of::<i32>() as u32).cast();
    if (*retval).pos_matrix.is_null() {
        return kappa_pos_search_items_free(retval);
    }

    (*retval).std_freq_ratios = _psi_matrix_frequency_ratios_new(matrix_name);
    if (*retval).std_freq_ratios.is_null() {
        return kappa_pos_search_items_free(retval);
    }

    (*retval).query_length = query_length;
    (*retval).pos_private_matrix = pos_private_matrix;
    (*retval).pos_freqs = pos_freqs;

    retval
}

/// Deallocates the Kappa_posSearchItems structure.
/// @param posSearchItems data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn kappa_pos_search_items_free(
    mut pos_search: *mut Kappa_posSearchItems,
) -> *mut Kappa_posSearchItems {
    if pos_search.is_null() {
        return null_mut();
    }

    if !(*pos_search).pos_matrix.is_null() {
        (*pos_search).pos_matrix =
            _psi_deallocate_matrix((*pos_search).pos_matrix.cast(), (*pos_search).query_length).cast();
    }

    if !(*pos_search).std_freq_ratios.is_null() {
        (*pos_search).std_freq_ratios = _psi_matrix_frequency_ratios_free((*pos_search).std_freq_ratios);
    }

    (*pos_search).pos_private_matrix = null_mut();
    (*pos_search).pos_freqs = null_mut();

    sfree!(pos_search);

    null_mut()
}

/// Creates a new Kappa_compactSearchItems structure
/// @param query query sequence data in ncbistdaa format without sentinel
/// bytes [in]
/// @param queryLength length of the sequence above [in]
/// @param sbp BLAST scoring block structure [in]
/// @return newly allocated structure or NULL if out of memory
pub unsafe extern "C" fn kappa_compact_search_items_new(
    query: *const u8,
    query_length: u32,
    sbp: *mut BlastScoreBlk,
) -> *mut Kappa_compactSearchItems {
    let mut retval: *mut Kappa_compactSearchItems = null_mut();

    debug_assert!(!sbp.is_null());
    debug_assert!(!query.is_null());

    retval = calloc(1, size_of::<Kappa_compactSearchItems>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).standard_prob = blast_get_standard_aa_probabilities();
    if (*retval).standard_prob.is_null() {
        return kappa_compact_search_items_free(retval);
    }

    debug_assert!((*sbp).alphabet_code as i32 == BLASTAA_SEQ_CODE);
    debug_assert!((*sbp).protein_alphabet == TRUE);
    debug_assert!((*sbp).alphabet_size as i32 == BLASTAA_SIZE);
    debug_assert!(!(*sbp).matrix.is_null());

    (*retval).query = query.cast_mut();
    (*retval).qlength = query_length as i32;
    (*retval).alphabet_size = BLASTAA_SIZE;
    (*retval).matrix = (*(*sbp).matrix).data;
    (*retval).kbp_std = (*sbp).kbp_std;
    (*retval).kbp_psi = (*sbp).kbp_psi;
    (*retval).kbp_gap_std = (*sbp).kbp_gap_std;
    (*retval).kbp_gap_psi = (*sbp).kbp_gap_psi;
    (*retval).lambda_ideal = (*(*sbp).kbp_ideal).lambda;
    (*retval).k_ideal = (*(*sbp).kbp_ideal).k;

    retval
}

/// Deallocates the Kappa_compactSearchItems structure.
/// @param compactSearchItems data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn kappa_compact_search_items_free(
    mut compact_search: *mut Kappa_compactSearchItems,
) -> *mut Kappa_compactSearchItems {
    if compact_search.is_null() {
        return null_mut();
    }

    if !(*compact_search).standard_prob.is_null() {
        sfree!((*compact_search).standard_prob);
    }

    (*compact_search).query = null_mut();
    (*compact_search).qlength = 0;
    (*compact_search).alphabet_size = 0;
    (*compact_search).matrix = null_mut();
    (*compact_search).kbp_std = null_mut();
    (*compact_search).kbp_psi = null_mut();
    (*compact_search).kbp_gap_std = null_mut();
    (*compact_search).kbp_gap_psi = null_mut();
    (*compact_search).lambda_ideal = 0.0;
    (*compact_search).k_ideal = 0.0;

    sfree!(compact_search);

    null_mut()
}

/// Replace/refactor with either one of the already existing variants of this
/// function: posfillSfp (blast_kappa.c), _PSIComputeScoreProbabilities
/// (blast_psi_priv.c) or BlastScoreFreqCalc (blast_stat.c) or RPSFillScores
/// (blast_stat.c)
pub unsafe extern "C" fn fill_sfp(
    matrix: *mut *mut i32,
    matrix_length: i32,
    query_prob_array: *mut f64,
    score_array: *mut f64,
    return_sfp: *mut Blast_ScoreFreq,
) -> *mut Blast_ScoreFreq {
    let mut min_score: i32;
    let mut max_score: i32; /* observed minimum and maximum scores */
    let mut i: i32;
    let mut j: i32;
    let mut k: i32; /* indices */
    let mut one_pos_frac: f64; /* 1/matrix length as a double */

    min_score = BLAST_SCORE_MAX;
    max_score = BLAST_SCORE_MIN;

    i = 0;
    while i < matrix_length {
        j = 0;
        while j < PRO_TRUE_ALPHABET_SIZE {
            k = trueCharPositions[j as usize];
            if *(*matrix.offset(i as isize)).offset(k as isize) != BLAST_SCORE_MIN
                && *(*matrix.offset(i as isize)).offset(k as isize) < min_score
            {
                min_score = *(*matrix.offset(i as isize)).offset(k as isize);
            }
            if *(*matrix.offset(i as isize)).offset(k as isize) > max_score {
                max_score = *(*matrix.offset(i as isize)).offset(k as isize);
            }
            j += 1;
        }
        i += 1;
    }
    debug_assert!(min_score != INT2_MAX);
    debug_assert!(max_score != INT2_MIN);

    (*return_sfp).obs_min = min_score;
    (*return_sfp).obs_max = max_score;
    if max_score - min_score >= kScoreMatrixScoreRange {
        return null_mut();
    }
    i = 0;
    while i < kScoreMatrixScoreRange {
        *score_array.offset(i as isize) = 0.0;
        i += 1;
    }
    (*return_sfp).sprob = score_array.offset(-min_score as isize); /* center around 0 */
    one_pos_frac = 1.0 / matrix_length as f64;
    i = 0;
    while i < matrix_length {
        j = 0;
        while j < PRO_TRUE_ALPHABET_SIZE {
            k = trueCharPositions[j as usize];
            if *(*matrix.offset(i as isize)).offset(k as isize) >= min_score {
                *(*return_sfp).sprob.offset(*(*matrix.offset(i as isize)).offset(k as isize) as isize) =
                    fmuladd(
                        one_pos_frac,
                        *query_prob_array.offset(k as isize),
                        *(*return_sfp)
                            .sprob
                            .offset(*(*matrix.offset(i as isize)).offset(k as isize) as isize),
                    );
            }
            j += 1;
        }
        i += 1;
    }
    (*return_sfp).score_avg = 0.0;
    i = min_score;
    while i <= max_score {
        (*return_sfp).score_avg =
            fmuladd(i as f64, *(*return_sfp).sprob.offset(i as isize), (*return_sfp).score_avg);
        i += 1;
    }
    return_sfp
}

/// Copy of posit2.c's impalaScaleMatrix
/// @todo refactor this function along with all scaling code!
/// @param compactSearch [in]
/// @param posMatrix PSSM [in|out]
/// @param posPrivateMatrix scaled PSSM [in|out]
/// @param scalingFactor impala scaling factor [in]
/// @param doBinarySearch perform binary search? [in]
/// @param sbp BLAST scoring block structure, Karlin-Altschul parameters are
/// updated [in|out]
pub unsafe extern "C" fn impala_scale_matrix(
    compact_search: *mut Kappa_compactSearchItems,
    pos_matrix: *mut *mut i32,
    pos_private_matrix: *mut *mut i32,
    scaling_factor: f64,
    do_binary_search: Boolean,
    sbp: *mut BlastScoreBlk,
) -> Boolean {
    let mut dim1: i32;
    let mut dim2: i32; /* number of rows and number of columns */
    let mut a: i32;
    let mut c: i32; /* loop indices */
    let mut too_high: Boolean = TRUE;
    let mut done: Boolean;
    /* control variables for
    binary search */
    let mut first_time: Boolean;
    /* multiplicative factors in binary search */
    let mut factor: f64;
    let mut factor_low: f64 = 1.0;
    let mut factor_high: f64 = 1.0;
    let mut lambda: f64;
    let mut new_lambda: f64; /* Karlin-Altschul parameter */
    let mut index: u32; /* loop index for binary search */
    /* pointer to locally manipulated version of
    the matrix */
    let mut private_matrix: *mut *mut i32;
    let mut matrix: *mut *mut i32;
    let mut scalefactor: f64; /* local version of amount of scaling */
    let mut div_factor: f64; /* 1/scalefacor */
    let mut this_sfp: *mut Blast_ScoreFreq;
    /* score frequency pointers
    to compute lambda */
    let mut return_sfp: *mut Blast_ScoreFreq;
    let mut score_array: *mut f64; /* array of score probabilities */

    score_array = calloc(kScoreMatrixScoreRange as usize, size_of::<f64>()).cast();
    return_sfp = calloc(1, size_of::<Blast_ScoreFreq>()).cast();

    private_matrix = pos_private_matrix;
    matrix = pos_matrix;

    /* Bracket the values. */
    dim1 = (*compact_search).qlength;
    dim2 = (*compact_search).alphabet_size;

    lambda = (*compact_search).lambda_ideal / scaling_factor;
    div_factor = kPSIScaleFactor as f64 / scaling_factor;
    factor = 1.0;

    if do_binary_search != 0 {
        done = FALSE;
        first_time = TRUE;
        while done != TRUE {
            c = 0;
            while c < dim1 {
                a = 0;
                while a < dim2 {
                    if *(*private_matrix.offset(c as isize)).offset(a as isize) == BLAST_SCORE_MIN {
                        *(*matrix.offset(c as isize)).offset(a as isize) = BLAST_SCORE_MIN;
                    } else {
                        *(*matrix.offset(c as isize)).offset(a as isize) =
                            (factor * *(*private_matrix.offset(c as isize)).offset(a as isize) as f64
                                / div_factor) as i32;
                    }
                    a += 1;
                }
                c += 1;
            }

            this_sfp = fill_sfp(matrix, dim1, (*compact_search).standard_prob, score_array, return_sfp);
            if this_sfp.is_null() {
                sfree!(score_array);
                blast_score_freq_free(return_sfp);
                return FALSE;
            }
            new_lambda = blast_karlin_lambda_nr(
                this_sfp,
                (**(*compact_search).kbp_psi.add(0)).lambda / scaling_factor,
            );

            if new_lambda > lambda {
                if first_time != 0 {
                    factor_high = 1.0 + kPositScalingPercent;
                    factor = factor_high;
                    factor_low = 1.0;
                    too_high = TRUE;
                    first_time = FALSE;
                } else {
                    if too_high == FALSE {
                        break;
                    }
                    factor_high += factor_high - 1.0;
                    factor = factor_high;
                }
            } else {
                if first_time != 0 {
                    factor_high = 1.0;
                    factor_low = 1.0 - kPositScalingPercent;
                    factor = factor_low;
                    too_high = FALSE;
                    first_time = FALSE;
                } else {
                    if too_high == TRUE {
                        break;
                    }
                    factor_low += factor_low - 1.0;
                    factor = factor_low;
                }
            }
        }

        /* binary search for ten times. */
        index = 0;
        while index < kPositScalingNumIterations {
            factor = 0.5 * (factor_high + factor_low);
            c = 0;
            while c < dim1 {
                a = 0;
                while a < dim2 {
                    if *(*private_matrix.offset(c as isize)).offset(a as isize) == BLAST_SCORE_MIN {
                        *(*matrix.offset(c as isize)).offset(a as isize) = BLAST_SCORE_MIN;
                    } else {
                        *(*matrix.offset(c as isize)).offset(a as isize) =
                            (factor * *(*private_matrix.offset(c as isize)).offset(a as isize) as f64
                                / div_factor) as i32;
                    }
                    a += 1;
                }
                c += 1;
            }

            this_sfp = fill_sfp(matrix, dim1, (*compact_search).standard_prob, score_array, return_sfp);
            if this_sfp.is_null() {
                sfree!(score_array);
                blast_score_freq_free(return_sfp);
                return FALSE;
            }
            new_lambda = blast_karlin_lambda_nr(
                this_sfp,
                (**(*compact_search).kbp_psi.add(0)).lambda / scaling_factor,
            );

            if new_lambda > lambda {
                factor_low = factor;
            } else {
                factor_high = factor;
            }
            index += 1;
        }
    }

    c = 0;
    while c < dim1 {
        a = 0;
        while a < dim2 {
            if BLAST_SCORE_MIN != *(*private_matrix.offset(c as isize)).offset(a as isize) {
                *(*matrix.offset(c as isize)).offset(a as isize) = blast_nint(
                    *(*private_matrix.offset(c as isize)).offset(a as isize) as f64 * factor
                        / kPSIScaleFactor as f64,
                ) as i32;
            }
            a += 1;
        }
        c += 1;
    }

    _psi_update_lambda_k(
        matrix.cast(),
        (*compact_search).query,
        (*compact_search).qlength as u32,
        (*compact_search).standard_prob,
        sbp,
    );

    scalefactor = scaling_factor / kPSIScaleFactor as f64;
    c = 0;
    while c < dim1 {
        a = 0;
        while a < dim2 {
            if BLAST_SCORE_MIN != *(*private_matrix.offset(c as isize)).offset(a as isize) {
                *(*private_matrix.offset(c as isize)).offset(a as isize) = blast_nint(
                    *(*private_matrix.offset(c as isize)).offset(a as isize) as f64 * factor * scalefactor,
                ) as i32;
            }
            a += 1;
        }
        c += 1;
    }

    sfree!(score_array);
    blast_score_freq_free(return_sfp);
    TRUE
}

/// Copied from posit2.c
/// @return 0 on success, 1 on failure
pub unsafe extern "C" fn kappa_impala_scaling(
    pos_search: *mut Kappa_posSearchItems,
    compact_search: *mut Kappa_compactSearchItems,
    scaling_factor: f64,
    do_binary_search: Boolean,
    sbp: *mut BlastScoreBlk,
) -> i32 {
    /* Sorry about the aliasing, this needs refactoring! */
    debug_assert!((*sbp).kbp_std == (*compact_search).kbp_std);
    debug_assert!((*sbp).kbp_psi == (*compact_search).kbp_psi);
    debug_assert!((*sbp).kbp_gap_std == (*compact_search).kbp_gap_std);
    debug_assert!((*sbp).kbp_gap_psi == (*compact_search).kbp_gap_psi);
    debug_assert!((*(*sbp).kbp_ideal).lambda == (*compact_search).lambda_ideal);
    debug_assert!((*(*sbp).kbp_ideal).k == (*compact_search).k_ideal);

    if impala_scale_matrix(
        compact_search,
        (*pos_search).pos_matrix,
        (*pos_search).pos_private_matrix,
        scaling_factor,
        do_binary_search,
        sbp,
    ) == TRUE
    {
        0
    } else {
        1
    }
}
