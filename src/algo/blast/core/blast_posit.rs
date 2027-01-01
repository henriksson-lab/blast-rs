//! Port of `src/algo/blast/core/blast_posit.c` and `src/algo/blast/core/blast_posit.h` (NCBI BLAST+ 2.17.0).

use core::ffi::CStr;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use crate::algo::blast::core::blast_encoding::{BLASTAA_SEQ_CODE, BLASTAA_SIZE};
use crate::algo::blast::core::blast_psi_priv::{_psi_update_lambda_k, kPSIScaleFactor, kPositScalingNumIterations, kPositScalingPercent};
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MAX, BLAST_SCORE_MIN, BlastScoreBlk, Blast_ScoreFreq, blast_karlin_lambda_nr, karlin_blk};
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::matrix_freq_ratios::{SFreqRatios, _psi_matrix_frequency_ratios_new};
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, INT2_MIN, TRUE};

// ===== src/algo/blast/core/blast_posit.h =====

/// number of real aminoacids (i.e.: does not include U, X, B, etc)
pub const PRO_TRUE_ALPHABET_SIZE: i32 = 20;

/// range of scores in a matrix
pub const kScoreMatrixScoreRange: i32 = 10000;

/// Structure used to pass data into the scaling routines. All fields marked as
/// alias are not owned by this structure.
pub struct Kappa_posSearchItems<'a> {
    /// PSSM
    pub pos_matrix: Nlm_DenseMatrix<i32>,
    /// Scaled PSSM [alias]
    pub pos_private_matrix: &'a mut Nlm_DenseMatrix<i32>,
    /// PSSM's frequency ratios [alias]
    pub pos_freqs: Vec<&'a [f64]>,
    /// Frequecy ratios for underlying scoring matrix
    pub std_freq_ratios: SFreqRatios,
    /// Length of the query sequence, specifies the number of columns in the
    /// matrices in this structure
    pub query_length: u32,
}

/// Structure used to pass data into the scaling routines. The original also has
/// the matrix and the Karlin-Altschul parameters of the BlastScoreBlk, which the
/// routines get anyway
pub struct Kappa_compactSearchItems<'a> {
    /// Query sequence data in ncbistdaa format without sentinel bytes [alias]
    pub query: &'a [u8],
    /// Size of the alphabet @sa BLASTAA_SIZE
    pub alphabet_size: i32,
    /// Lambda calculated using standard residue compositions for the query and
    /// database sequences
    pub lambda_ideal: f64,
    /// K calculated using standard residue compositions for the query and
    /// database sequences
    pub k_ideal: f64,
    /// Array of standard residue probabilities, as those returned by
    /// BLAST_GetStandardAaProbabilities
    pub standard_prob: [f64; BLASTAA_SIZE as usize],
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
/// @return new structure, None if there are no frequency ratios for the matrix
pub fn kappa_pos_search_items_new<'a>(
    query_length: u32,
    matrix_name: &CStr,
    pos_private_matrix: &'a mut Nlm_DenseMatrix<i32>,
    pos_freqs: Vec<&'a [f64]>,
) -> Option<Kappa_posSearchItems<'a>> {
    Some(Kappa_posSearchItems {
        pos_matrix: Nlm_DenseMatrix::new(query_length as i32, BLASTAA_SIZE),
        pos_private_matrix,
        pos_freqs,
        std_freq_ratios: _psi_matrix_frequency_ratios_new(matrix_name)?,
        query_length,
    })
}

/// Creates a new Kappa_compactSearchItems structure
/// @param query query sequence data in ncbistdaa format without sentinel
/// bytes [in]
/// @param sbp BLAST scoring block structure [in]
///
/// # Safety
/// The ideal Karlin-Altschul parameters of `sbp` have to be set.
pub unsafe fn kappa_compact_search_items_new<'a>(query: &'a [u8], sbp: &BlastScoreBlk) -> Kappa_compactSearchItems<'a> {
    debug_assert!(sbp.alphabet_code as i32 == BLASTAA_SEQ_CODE);
    debug_assert!(sbp.protein_alphabet == TRUE);
    debug_assert!(sbp.alphabet_size as i32 == BLASTAA_SIZE);

    Kappa_compactSearchItems {
        query,
        alphabet_size: BLASTAA_SIZE,
        lambda_ideal: sbp.kbp_ideal.as_ref().unwrap().lambda,
        k_ideal: sbp.kbp_ideal.as_ref().unwrap().k,
        standard_prob: blast_get_standard_aa_probabilities(),
    }
}

/// Replace/refactor with either one of the already existing variants of this
/// function: posfillSfp (blast_kappa.c), _PSIComputeScoreProbabilities
/// (blast_psi_priv.c) or BlastScoreFreqCalc (blast_stat.c) or RPSFillScores
/// (blast_stat.c)
///
/// The probabilities in `return_sfp` are those in `score_array`. False if there are too many scores for it.
pub fn fill_sfp(
    matrix: &Nlm_DenseMatrix<i32>,
    matrix_length: i32,
    query_prob_array: &[f64; BLASTAA_SIZE as usize],
    score_array: &mut [f64; kScoreMatrixScoreRange as usize],
    return_sfp: &mut Blast_ScoreFreq,
) -> bool {
    let mut min_score: i32;
    let mut max_score: i32; /* observed minimum and maximum scores */
    let one_pos_frac: f64; /* 1/matrix length as a double */

    min_score = BLAST_SCORE_MAX;
    max_score = BLAST_SCORE_MIN;

    for i in 0..matrix_length as usize {
        for k in trueCharPositions {
            let score = matrix[i][k as usize];
            if score != BLAST_SCORE_MIN && score < min_score {
                min_score = score;
            }
            if score > max_score {
                max_score = score;
            }
        }
    }
    debug_assert!(min_score != INT2_MAX);
    debug_assert!(max_score != INT2_MIN);

    return_sfp.obs_min = min_score;
    return_sfp.obs_max = max_score;
    if max_score - min_score >= kScoreMatrixScoreRange {
        return false;
    }
    score_array.fill(0.0);
    return_sfp.sprob = score_array.as_mut_ptr().wrapping_offset(-min_score as isize); /* center around 0 */
    one_pos_frac = 1.0 / matrix_length as f64;
    for i in 0..matrix_length as usize {
        for k in trueCharPositions {
            let score = matrix[i][k as usize];
            if score >= min_score {
                score_array[(score - min_score) as usize] += one_pos_frac * query_prob_array[k as usize];
            }
        }
    }
    return_sfp.score_avg = 0.0;
    for (i, sprob) in (min_score..=max_score).zip(&*score_array) {
        return_sfp.score_avg += i as f64 * sprob;
    }
    true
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
///
/// # Safety
/// The Karlin-Altschul parameters of `sbp` have to be set.
pub unsafe fn impala_scale_matrix(
    compact_search: &Kappa_compactSearchItems,
    pos_matrix: &mut Nlm_DenseMatrix<i32>,
    pos_private_matrix: &mut Nlm_DenseMatrix<i32>,
    scaling_factor: f64,
    do_binary_search: Boolean,
    sbp: &mut BlastScoreBlk,
) -> Boolean {
    let dim1: i32; /* number of rows */
    let mut too_high = true;
    /* control variables for
    binary search */
    let mut first_time: bool;
    /* multiplicative factors in binary search */
    let mut factor: f64;
    let mut factor_low: f64 = 1.0;
    let mut factor_high: f64 = 1.0;
    let lambda: f64;
    let scalefactor: f64; /* local version of amount of scaling */
    let div_factor: f64; /* 1/scalefacor */
    /* score frequency pointers
    to compute lambda */
    let mut return_sfp: Blast_ScoreFreq = core::mem::zeroed();
    let mut score_array = Box::new([0.0; kScoreMatrixScoreRange as usize]); /* array of score probabilities */

    /* Bracket the values. */
    dim1 = compact_search.query.len() as i32;

    lambda = compact_search.lambda_ideal / scaling_factor;
    div_factor = kPSIScaleFactor as f64 / scaling_factor;
    factor = 1.0;

    if do_binary_search != 0 {
        let initial_lambda_guess = karlin_blk(&sbp.kbp_psi, 0).unwrap().lambda / scaling_factor;
        /* Karlin-Altschul parameter of the matrix with this factor; None if its scores differ too much */
        let mut new_lambda = |factor: f64| {
            for (score, &private) in pos_matrix.data_mut().iter_mut().zip(pos_private_matrix.data()) {
                *score = if private == BLAST_SCORE_MIN {
                    BLAST_SCORE_MIN
                } else {
                    (factor * private as f64 / div_factor) as i32
                };
            }

            fill_sfp(pos_matrix, dim1, &compact_search.standard_prob, &mut score_array, &mut return_sfp).then(|| {
                // Safety: `score_array` has the probabilities
                unsafe { blast_karlin_lambda_nr(&raw mut return_sfp, initial_lambda_guess) }
            })
        };

        first_time = true;
        loop {
            let Some(new_lambda) = new_lambda(factor) else {
                return FALSE;
            };

            if new_lambda > lambda {
                if first_time {
                    factor_high = 1.0 + kPositScalingPercent;
                    factor = factor_high;
                    factor_low = 1.0;
                    too_high = true;
                    first_time = false;
                } else {
                    if !too_high {
                        break;
                    }
                    factor_high += factor_high - 1.0;
                    factor = factor_high;
                }
            } else {
                if first_time {
                    factor_high = 1.0;
                    factor_low = 1.0 - kPositScalingPercent;
                    factor = factor_low;
                    too_high = false;
                    first_time = false;
                } else {
                    if too_high {
                        break;
                    }
                    factor_low += factor_low - 1.0;
                    factor = factor_low;
                }
            }
        }

        /* binary search for ten times. */
        for _ in 0..kPositScalingNumIterations {
            factor = 0.5 * (factor_high + factor_low);
            let Some(new_lambda) = new_lambda(factor) else {
                return FALSE;
            };

            if new_lambda > lambda {
                factor_low = factor;
            } else {
                factor_high = factor;
            }
        }
    }

    for (score, &private) in pos_matrix.data_mut().iter_mut().zip(pos_private_matrix.data()) {
        if BLAST_SCORE_MIN != private {
            *score = blast_nint(private as f64 * factor / kPSIScaleFactor as f64) as i32;
        }
    }

    _psi_update_lambda_k(pos_matrix, compact_search.query, &compact_search.standard_prob, sbp);

    scalefactor = scaling_factor / kPSIScaleFactor as f64;
    /* the matrix for composition adjustment has another row */
    for private in &mut pos_private_matrix.data_mut()[..pos_matrix.data().len()] {
        if BLAST_SCORE_MIN != *private {
            *private = blast_nint(*private as f64 * factor * scalefactor) as i32;
        }
    }

    TRUE
}

/// Copied from posit2.c
/// @return 0 on success, 1 on failure
///
/// # Safety
/// The Karlin-Altschul parameters of `sbp` have to be set.
pub unsafe fn kappa_impala_scaling(
    pos_search: &mut Kappa_posSearchItems,
    compact_search: &Kappa_compactSearchItems,
    scaling_factor: f64,
    do_binary_search: Boolean,
    sbp: &mut BlastScoreBlk,
) -> i32 {
    debug_assert!(sbp.kbp_ideal.as_ref().unwrap().lambda == compact_search.lambda_ideal);
    debug_assert!(sbp.kbp_ideal.as_ref().unwrap().k == compact_search.k_ideal);

    if impala_scale_matrix(
        compact_search,
        &mut pos_search.pos_matrix,
        pos_search.pos_private_matrix,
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
