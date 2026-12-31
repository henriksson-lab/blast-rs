//! Port of `include/algo/blast/composition_adjustment/composition_adjustment.h` and `src/algo/blast/composition_adjustment/composition_adjustment.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{CStr, c_long};
use std::ffi::CString;
use std::io::{Write, stderr};
use ncbi_toolkit::corelib::ncbiexpt::exit;
use crate::algo::blast::composition_adjustment::compo_mode_condition::blast_choose_matrix_adjust_rule;
use crate::algo::blast::composition_adjustment::composition_constants::{COMPO_LARGEST_ALPHABET, COMPO_NUM_TRUE_AA, COMPO_SCORE_MIN, ECompoAdjustModes, EMatrixAdjustRule, eCompoScaleOldMatrix, eCompositionBasedStats, eRelEntropyOldMatrixNewContext, eRelEntropyOldMatrixOldContext, eUnconstrainedRelEntropy, eUserSpecifiedRelEntropy};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_get_joint_probs_for_matrix;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::{Nlm_DenseMatrix, nlm_add_vectors};
use crate::algo::blast::composition_adjustment::redo_alignment::calc_lambda_type;
use crate::algo::blast::composition_adjustment::optimize_target_freq::blast_optimize_target_frequencies;
use crate::algo::blast::composition_adjustment::unified_pvalues::{COMPO_MIN_LAMBDA, blast_composition_pvalue};
use crate::algo::blast::core::ncbi_std::{MAX, MIN};
use ncbi_toolkit::c_compat::{exp, log};

// ===== include/algo/blast/composition_adjustment/composition_adjustment.h =====

pub const eGapChar: i32 = 0;
pub const eBchar: i32 = 2;
pub const eCchar: i32 = 3;
pub const eDchar: i32 = 4;
pub const eEchar: i32 = 5;
pub const eIchar: i32 = 9;
pub const eLchar: i32 = 11;
pub const eNchar: i32 = 13;
pub const eQchar: i32 = 15;
pub const eXchar: i32 = 21;
pub const eZchar: i32 = 23;
pub const eSelenocysteine: i32 = 24;
pub const eStopChar: i32 = 25;
pub const eOchar: i32 = 26;
pub const eJchar: i32 = 27;

/// Represents the composition of an amino-acid sequence, in the ncbistdaa
/// alphabet.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct Blast_AminoAcidComposition {
    /// probabilities of each amino acid
    pub prob: [f64; COMPO_LARGEST_ALPHABET as usize],
    /// number of true amino acids in the sequence,
    /// omitting nonstandard amino acids
    pub num_true_amino_acids: i32,
}

/// Information about a amino-acid substitution matrix
pub struct Blast_MatrixInfo {
    /// name of the matrix
    pub matrix_name: CString,
    /// Rescaled values of the original matrix
    pub start_matrix: Nlm_DenseMatrix<i32>,
    /// frequency ratios used to calculate matrix
    /// scores
    pub start_freq_ratios: Nlm_DenseMatrix<f64>,
    /// the number of rows in the scoring
    /// matrix.
    pub rows: i32,
    /// the number of columns in the scoring
    /// matrix, i.e. the alphabet size.
    pub cols: i32,
    /// is the matrix position-based
    pub position_based: bool,
    /// ungapped Lambda value for this matrix
    /// in standard context
    pub ungapped_lambda: f64,
}

/// Work arrays used to perform composition-based matrix adjustment
pub struct Blast_CompositionWorkspace {
    /// joint probabilities for the matrix in
    /// standard context
    pub mat_b: Nlm_DenseMatrix<f64>,
    /// optimized target frequencies
    pub mat_final: Nlm_DenseMatrix<f64>,
    /// background frequency vector
    /// of the first sequence
    pub first_standard_freq: [f64; COMPO_NUM_TRUE_AA as usize],
    /// background frequency vector of
    /// the second sequence
    pub second_standard_freq: [f64; COMPO_NUM_TRUE_AA as usize],
}

// ===== src/algo/blast/composition_adjustment/composition_adjustment.c =====

/// positions of true characters in protein alphabet
pub static trueCharPositions: [i32; COMPO_NUM_TRUE_AA as usize] = [1,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,22];

/// conversion from 26 letter NCBIstdaa alphabet to 20 letter order
/// for true amino acids: ARNDCQEGHILKMFPSTWYV.  This order is
/// alphabetical in the standard three-letter abbreviation of each
/// amino acid
pub static alphaConvert: [i32; COMPO_LARGEST_ALPHABET as usize] = [(-1), 0, (-1),  4, 3, 6, 13, 7, 8, 9, 11, 10, 12, 2, 14, 5, 1, 15,
   16, 19, 17, (-1), 18, (-1), (-1), (-1), (-1), (-1)];

/// Desired margin between an end of region used for computing a
/// composition, and the nearest StopChar; the desired margin may
/// not be attained.
pub const kCompositionMargin: i32 = 20;

/// iteration limit for Newton's method for computing Lambda
pub const kLambdaIterationLimit: i32 = 100;

/// bound on error for estimating lambda
pub const kLambdaErrorTolerance: f64 = 0.0000001;

/// bound on the difference between the expected value of
///  exp(lambda x S) and 1
pub const kLambdaFunctionTolerance: f64 = 0.00001;

/// bound on error for Newton's method
pub const kCompoAdjustErrTolerance: f64 = 0.00000001;

/// iteration limit for Newton's method
pub const kCompoAdjustIterationLimit: i32 = 2000;

/// relative entropy of BLOSUM62
pub const kFixedReBlosum62: f64 = 0.44;

/// largest permitted value of score(i,X), when scores are computed using
/// composition adjustment
pub const kMaximumXscore: f64 = -1.0;

/// The BLOSUM62 matrix for the ARND... alphabet, using standard scale
pub static BLOS62: [[f64; COMPO_NUM_TRUE_AA as usize]; COMPO_NUM_TRUE_AA as usize] = [[4.0, -1.0, -2.0, -2.0, 0.0, -1.0, -1.0, 0.0, -2.0, -1.0, -1.0, -1.0, -1.0, -2.0, -1.0, 1.0, 0.0, -3.0, -2.0, 0.0],
 [-1.0, 5.0, 0.0, -2.0, -3.0, 1.0, 0.0, -2.0, 0.0, -3.0, -2.0, 2.0, -1.0, -3.0, -2.0, -1.0, -1.0, -3.0, -2.0, -3.0],
 [-2.0, 0.0, 6.0, 1.0, -3.0, 0.0, 0.0, 0.0, 1.0, -3.0, -3.0, 0.0, -2.0, -3.0, -2.0, 1.0, 0.0, -4.0, -2.0, -3.0],
 [-2.0, -2.0, 1.0, 6.0, -3.0, 0.0, 2.0, -1.0, -1.0, -3.0, -4.0, -1.0, -3.0, -3.0, -1.0, 0.0, -1.0, -4.0, -3.0, -3.0],
 [0.0,-3.0,-3.0,-3.0, 9.0, -3.0, -4.0, -3.0, -3.0, -1.0, -1.0, -3.0, -1.0, -2.0, -3.0, -1.0, -1.0, -2.0, -2.0, -1.0],
 [-1.0, 1.0, 0.0, 0.0, -3.0, 5.0, 2.0, -2.0, 0.0, -3.0, -2.0, 1.0, 0.0, -3.0, -1.0, 0.0, -1.0, -2.0, -1.0, -2.0],
 [-1.0, 0.0, 0.0, 2.0, -4.0, 2.0, 5.0, -2.0, 0.0, -3.0, -3.0, 1.0, -2.0, -3.0, -1.0, 0.0, -1.0, -3.0, -2.0, -2.0],
 [0.0, -2.0, 0.0, -1.0, -3.0, -2.0, -2.0, 6.0, -2.0, -4.0, -4.0, -2.0, -3.0, -3.0, -2.0, 0.0, -2.0, -2.0, -3.0, -3.0],
 [-2.0, 0.0, 1.0, -1.0, -3.0, 0.0, 0.0, -2.0, 8.0, -3.0, -3.0, -1.0, -2.0, -1.0, -2.0, -1.0, -2.0, -2.0, 2.0, -3.0],
 [-1.0, -3.0, -3.0, -3.0, -1.0, -3.0, -3.0, -4.0, -3.0, 4.0, 2.0, -3.0, 1.0, 0.0, -3.0, -2.0, -1.0, -3.0, -1.0, 3.0],
 [-1.0, -2.0, -3.0, -4.0, -1.0, -2.0, -3.0, -4.0, -3.0, 2.0, 4.0, -2.0, 2.0, 0.0, -3.0, -2.0, -1.0, -2.0, -1.0, 1.0],
 [-1.0, 2.0, 0.0, -1.0, -3.0, 1.0, 1.0, -2.0, -1.0, -3.0, -2.0, 5.0, -1.0, -3.0, -1.0, 0.0, -1.0, -3.0, -2.0, -2.0],
 [-1.0, -1.0, -2.0, -3.0, -1.0, 0.0, -2.0, -3.0, -2.0, 1.0, 2.0, -1.0, 5.0, 0.0, -2.0, -1.0, -1.0, -1.0, -1.0, 1.0],
 [-2.0, -3.0, -3.0, -3.0, -2.0, -3.0, -3.0, -3.0, -1.0, 0.0, 0.0, -3.0, 0.0, 6.0, -4.0, -2.0, -2.0, 1.0, 3.0, -1.0],
 [-1.0,-2.0,-2.0,-1.0, -3.0, -1.0, -1.0, -2.0, -2.0, -3.0, -3.0, -1.0, -2.0, -4.0, 7.0, -1.0, -1.0, -4.0, -3.0, -2.0],
 [1.0, -1.0, 1.0, 0.0, -1.0, 0.0, 0.0, 0.0, -1.0, -2.0, -2.0, 0.0, -1.0, -2.0, -1.0, 4.0, 1.0, -3.0, -2.0, -2.0],
 [0.0, -1.0, 0.0, -1.0, -1.0, -1.0, -1.0, -2.0, -2.0, -1.0, -1.0, -1.0, -1.0, -2.0, -1.0, 1.0, 5.0, -2.0, -2.0, 0.0],
 [-3.0,-3.0,-4.0,-4.0, -2.0, -2.0, -3.0, -2.0, -2.0, -3.0, -2.0, -3.0, -1.0, 1.0, -4.0, -3.0, -2.0, 11.0, 2.0, -3.0],
 [-2.0, -2.0, -2.0, -3.0, -2.0, -1.0, -2.0, -3.0, 2.0, -1.0, -1.0, -2.0, -1.0, 3.0, -3.0, -2.0, -2.0, 2.0, 7.0, -1.0],
 [0.0, -3.0, -3.0, -3.0, -1.0, -2.0, -2.0, -3.0, -3.0, 3.0, 1.0, -2.0, 1.0, -1.0, -2.0, -2.0, 0.0, -3.0, -1.0, 4.0]];

/// Documented in composition_adjustment.h.
pub fn blast_apply_pseudocounts(
    probs20: &mut [f64],
    number_of_observations: i32,
    background_probs20: &[f64],
    pseudocounts: i32,
) {
    let weight: f64; /* weight assigned to pseudocounts */
    let mut sum: f64; /* sum of the observed frequencies */
    /* pseudocounts as a double */
    let dpseudocounts: f64 = pseudocounts as f64;

    /* Normalize probabilities */
    sum = 0.0;
    for prob in &*probs20 {
        sum += prob;
    }
    if sum == 0.0 {
        /* Can't normalize a zero vector */
        sum = 1.0;
    }
    weight = dpseudocounts / (number_of_observations as f64 + dpseudocounts);
    for (prob, background_prob) in probs20.iter_mut().zip(background_probs20) {
        *prob = (1.0 - weight) * *prob / sum + weight * background_prob;
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_get_relative_entropy(a: &[f64], b: &[f64]) -> f64 {
    let mut temp: f64; /* intermediate term */
    let mut value: f64 = 0.0; /* square of relative entropy */

    for (&a_i, &b_i) in a.iter().zip(b) {
        temp = (a_i + b_i) / 2.0;
        if temp > 0.0 {
            if a_i > 0.0 {
                value += a_i * log(a_i / temp) / 2.0;
            }
            if b_i > 0.0 {
                value += b_i * log(b_i / temp) / 2.0;
            }
        }
    }
    if value < 0.0 {
        /* must be numerical rounding error */
        value = 0.0;
    }
    value.sqrt()
}

/// Blast_CalcLambdaFullPrecision -- interface documented in
/// composition_adjustment.h.
///
/// If the average score for a composition is negative, and the maximum
/// score that occurs with nonzero probability is positive, then
/// statistical parameter Lambda exists and is the unique, positive
/// solution to
///
///    phi(lambda) = sum_{i,j} P_1(i) P_2(j) exp(S_{ij} lambda) - 1 = 0,
///
/// where S_{ij} is the matrix "score" and P_1 and P_2 are row_probs and
/// col_probs respectively.
///
/// It is simpler to solve this problem in x = exp(-lambda) than it is
/// to solve it in lambda, because we know that for x, a solution lies
/// in [0,1].  Furthermore, if M is the largest S_{ij} so that P_1(i)
/// and P_2(j) are nonzero, then the function
///
///    f(x) = -x^M - sum_{i,j} P_1(i) P_2(j) x^{M - S_{ij}},
///
/// obtained by multiplying phi(lambda) by x^M, is well behaved in
/// (0,1] -- if the scores are integers, it is a polynomial.  Since x = 0
/// is not a solution, x solves f(x) = 0 in [0,1), if and only if
/// lambda = -ln(x) is a positive solution to phi(lambda).  Therefore,
/// we may define a safeguarded Newton iteration to find a solution of
/// f(x) = 0.
///
/// For the most part, this is a standard safeguarded Newton iteration:
/// define an interval of uncertainty [a,b] with f(a) > 0 and f(b) < 0
/// (except for the initial value b = 1, where f(b) = 0); evaluate the
/// function and use the sign of that value to shrink the interval of
/// uncertainty; compute a Newton step; and if the Newton step suggests
/// a point outside the interval of uncertainty or fails to decrease
/// the function sufficiently, then bisect.  There are three further
/// details needed to understand the algorithm:
///
/// 1)  If y the unique solution in [0,1], then f is positive to the left of
///     y, and negative to the right.  Therefore, we may determine whether
///     the Newton step -f(x)/f'(x) is moving toward, or away from, y by
///     examining the sign of f'(x).  If f'(x) >= 0, we bisect, instead
///     of taking the Newton step.
/// 2)  There is a neighborhood around x = 1 for which f'(x) >= 0,
///     so (1) prevents convergence to x = 1.
/// 3)  Conditions like  fabs(p) < lambda_tolerance * x * (1-x) are used in
///     convergence criteria because these values translate to a bound
///     on the relative error in lambda.  This is proved in the
///     "Blast Scoring Parameters" document that accompanies the BLAST
///     code.
///
/// We have observed that in typical cases the safeguarded Newton
/// iteration on f(x) requires half the iterations of a Newton
/// iteration on phi(lambda). More importantly, the iteration on f(x)
/// is robust and doesn't overflow; defining a robust safeguarded
/// Newton iteration on phi(lambda) that cannot converge to zero and
/// that is protected against overflow is more difficult.  So (despite
/// the length of this comment) the Newton iteration on f(x) is the
/// simpler solution.
pub fn blast_calc_lambda_full_precision(
    plambda: &mut f64,
    piterations: &mut i32,
    score: &Nlm_DenseMatrix<f64>,
    alphsize: i32,
    row_prob: &[f64],
    col_prob: &[f64],
    lambda_tolerance: f64,
    function_tolerance: f64,
    max_iterations: i32,
) {
    /* The current function value; initially
    set to a value greater than any possible
    real value of f */
    let mut f: f64 = 4.0;
    let mut left: f64 = 0.0;
    /* (left, right) is an interval containing
    a solution */
    let mut right: f64 = 1.0;
    let mut x: f64 = 0.367879441171; /* The current iterate; initially exp(-1) */
    /* true if the last iteration was a Newton
    step; initially false */
    let mut is_newton = false;
    let alphsize = alphsize as usize;
    let mut k: i32; /* iteration index */
    /* maximum score that occurs with nonzero probability */
    let mut max_score: f64 = COMPO_SCORE_MIN as f64;
    /* average score */
    let mut avg_score: f64 = 0.0;

    /* Find the maximum score with nonzero probability */
    for (i, &row_prob_i) in row_prob[..alphsize].iter().enumerate() {
        if row_prob_i == 0.0 {
            continue;
        }
        for (&score_ij, &col_prob_j) in score[i][..alphsize].iter().zip(col_prob) {
            if col_prob_j == 0.0 {
                continue;
            }
            if max_score < score_ij {
                max_score = score_ij;
            }
            avg_score += row_prob_i * col_prob_j * score_ij;
        }
    }
    if max_score <= 0.0 || avg_score >= 0.0 {
        /* The iteration cannot converge if max_score is nonpositive
         * or the average score is nonnegative; lambda doesn't exist */
        *piterations = max_iterations;
        *plambda = -1.0;
        return;
    }
    k = 0;
    while k < max_iterations {
        let mut slope: f64; /* slope of f at x */
        let fold: f64 = f; /* previous value of f */
        let x_pow_max_score: f64; /* x raised to the power max_score */
        let lambda: f64 = -log(x); /* the iterate lambda, see above */
        /* true if the previous iteration
        was a Newton step; instead of a
        bisection step */
        let was_newton = is_newton;
        /* Evaluate the function and its derivative */
        x_pow_max_score = exp(-max_score * lambda);
        f = -x_pow_max_score;
        slope = max_score * f / x;
        for (i, &row_prob_i) in row_prob[..alphsize].iter().enumerate() {
            if row_prob_i == 0.0 {
                continue;
            }
            for (&score_ij, &col_prob_j) in score[i][..alphsize].iter().zip(col_prob) {
                let ff: f64; /* a term in the sum used to compute f */

                if col_prob_j == 0.0 {
                    continue;
                }
                if max_score != score_ij {
                    let diff_score: f64 = max_score - score_ij;

                    ff = row_prob_i * col_prob_j * exp(-lambda * diff_score);
                    slope += diff_score * ff / x;
                } else {
                    ff = row_prob_i * col_prob_j;
                }
                f += ff;
            }
        }
        /* Finished evaluating the function and its derivative */
        if f > 0.0 {
            left = x; /* move the left endpoint */
        } else if f < 0.0 {
            right = x; /* move the right endpoint */
        } else {
            /* f == 0 */
            break; /* x is an exact solution */
        }
        if right - left <= 2.0 * left * (1.0 - right) * lambda_tolerance
            && (f / x_pow_max_score).abs() <= function_tolerance
        {
            /* The midpoint of the interval converged */
            x = (left + right) / 2.0;
            break;
        }
        if was_newton && f.abs() > 0.9 * fold.abs() || slope >= 0.0 {
            /* if the previous iteration was a Newton step but didn't
             * decrease f sufficiently; or */
            /* if a Newton step will move us away from the desired solution */
            /* then */
            x = (left + right) / 2.0; /* bisect */
        } else {
            let p: f64 = -f / slope; /* The Newton step */
            let y: f64 = x + p; /* The proposed next iterate */
            if y <= left || y >= right {
                /* The proposed iterate is
                not in (left,right) */
                x = (left + right) / 2.0; /* bisect */
            } else {
                /* The proposed iterate is in (left,right). Accept it. */
                is_newton = true;
                x = y;
                if p.abs() <= lambda_tolerance * x * (1.0 - x)
                    && (f / x_pow_max_score).abs() <= function_tolerance
                {
                    break;
                }
            }
        }
        k += 1;
    } /* End for all iterations k */
    *plambda = if k < max_iterations { -log(x) } else { -1.0 };
    *piterations = k;
}

/// Documented in composition_adjustment.h.
pub fn blast_matrix_entropy(matrix: &Nlm_DenseMatrix<f64>, alphsize: i32, row_prob: &[f64], col_prob: &[f64], lambda: f64) -> f64 {
    let mut entropy: f64 = 0.0;
    let alphsize = alphsize as usize;
    for (i, row_prob_i) in row_prob[..alphsize].iter().enumerate() {
        for (matrix_ij, col_prob_j) in matrix[i][..alphsize].iter().zip(col_prob) {
            /* the score at (i,j), rescaled to nats */
            let nat_score: f64 = lambda * matrix_ij;
            entropy += nat_score * exp(nat_score) * row_prob_i * col_prob_j;
        }
    }
    entropy
}

/// Documented in composition_adjustment.h.
pub fn blast_target_freq_entropy(target_freq: &Nlm_DenseMatrix<f64>) -> f64 {
    let mut entropy: f64; /* the entropy to be returned */
    /* Row probabilities consistent with the target frequencies */
    let mut row_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut col_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];

    s_context_of(target_freq, &mut row_prob, &mut col_prob);
    entropy = 0.0;
    for (i, row_prob_i) in row_prob.iter().enumerate() {
        for (freq, col_prob_j) in target_freq[i].iter().zip(&col_prob) {
            entropy += freq * log(freq / row_prob_i / col_prob_j);
        }
    }
    entropy
}

/// Adds the sums of the rows and of the columns of `target_freq`.
fn s_context_of(target_freq: &Nlm_DenseMatrix<f64>, row_prob: &mut [f64], col_prob: &mut [f64]) {
    for (i, row_prob_i) in row_prob.iter_mut().enumerate() {
        for (freq, col_prob_j) in target_freq[i].iter().zip(&mut *col_prob) {
            *row_prob_i += freq;
            *col_prob_j += freq;
        }
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_calc_freq_ratios(ratios: &mut Nlm_DenseMatrix<f64>, alphsize: i32, row_prob: &[f64], col_prob: &[f64]) {
    let alphsize = alphsize as usize;
    for (i, &row_prob_i) in row_prob[..alphsize].iter().enumerate() {
        if row_prob_i > 0.0 {
            for (ratio, &col_prob_j) in ratios[i][..alphsize].iter_mut().zip(col_prob) {
                if col_prob_j > 0.0 {
                    *ratio /= row_prob_i * col_prob_j;
                }
            }
        }
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_freq_ratio_to_score(matrix: &mut Nlm_DenseMatrix<f64>, rows: i32, cols: i32, lambda: f64) {
    for i in 0..rows as usize {
        for x in &mut matrix[i][..cols as usize] {
            *x = if 0.0 == *x { COMPO_SCORE_MIN as f64 } else { log(*x) / lambda };
        }
    }
}

/// Convert letter probabilities from the NCBIstdaa alphabet to
/// a 20 letter ARND... amino acid alphabet. (@see alphaConvert)
///
/// @param outputLetterProbs   the ARND letter probabilities [out]
/// @param inputLetterProbs    the NCBIstdaa letter probabilities [in]
/// @param alphsize            the size of the alphabet
pub fn s_gather_letter_probs(output_letter_probs: &mut [f64], input_letter_probs: &[f64], alphsize: i32) {
    for (&c, prob) in alphaConvert[..alphsize as usize].iter().zip(input_letter_probs) {
        if -1 != c {
            output_letter_probs[c as usize] = *prob;
        }
    }
}

/// Convert letter probabilities from a a 20 letter ARND... amino acid
/// alphabet to the NCBIstdaa alphabet, (@see alphaConvert) setting
/// probabilities for nonstandard characters to zero.
///
/// @param std_probs   the NCBIstdaa letter probabilities [out]
/// @param alphsize    size of the NCBIstdaa alphabet [in]
/// @param probs       the ARND letter probabilities [in]
pub fn s_unpack_letter_probs(std_probs: &mut [f64], alphsize: i32, probs: &[f64]) {
    for (&c, std_prob) in alphaConvert[..alphsize as usize].iter().zip(std_probs) {
        *std_prob = if -1 != c { probs[c as usize] } else { 0.0 };
    }
}

/// Set the probabilities for the two-character ambiguity characters.
/// @param probs     the probabilities for the NCBIstdaa alphabet.
///                  On entry, values for the standard amino acids must
///                  be set; on exit, values for the two-character
///                  ambiguities will also be set.
/// @param alphsize  the size of the alphabet
pub fn s_set_pair_ambig_probs_to_sum(probs: &mut [f64], alphsize: i32) {
    probs[eBchar as usize] = probs[eDchar as usize] + probs[eNchar as usize];
    probs[eZchar as usize] = probs[eEchar as usize] + probs[eQchar as usize];
    if alphsize > eJchar {
        probs[eJchar as usize] = probs[eIchar as usize] + probs[eLchar as usize];
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_entropy_old_freq_new_context(
    entropy: &mut f64,
    lambda: &mut f64,
    iter_count: &mut i32,
    target_freq: &Nlm_DenseMatrix<f64>,
    row_prob: &[f64],
    col_prob: &[f64],
) -> i32 {
    /* Status flag; will be set to zero on success */
    let mut status: i32 = 1;
    /* A matrix of scores in the context consistent with the target
     * frequencies */
    let mut scores: Nlm_DenseMatrix<f64>;
    /* Row and column probabilities consistent with the target
     * frequencies; the old context */
    let mut old_col_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut old_row_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];

    *entropy = 0.0;

    /* Calculate the matrix "scores" from the target frequencies */
    scores = Nlm_DenseMatrix::new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA);
    s_context_of(target_freq, &mut old_row_prob, &mut old_col_prob);
    scores.data_mut().copy_from_slice(target_freq.data());
    blast_calc_freq_ratios(&mut scores, COMPO_NUM_TRUE_AA, &old_row_prob, &old_col_prob);
    blast_freq_ratio_to_score(&mut scores, COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA, 1.0);
    /* Finished calculating the matrix "scores" */
    blast_calc_lambda_full_precision(
        lambda,
        iter_count,
        &scores,
        COMPO_NUM_TRUE_AA,
        row_prob,
        col_prob,
        kLambdaErrorTolerance,
        kLambdaFunctionTolerance,
        kLambdaIterationLimit,
    );
    if *iter_count < kLambdaIterationLimit {
        *entropy = blast_matrix_entropy(&scores, COMPO_NUM_TRUE_AA, row_prob, col_prob, *lambda);
        status = 0;
    }
    status
}

/// Documented in composition_adjustment.h.
pub fn blast_true_aa_to_std_target_freqs(std_freq: &mut Nlm_DenseMatrix<f64>, std_alphsize: i32, freq: &Nlm_DenseMatrix<f64>) {
    /* Note I'm using a rough convention for this routine that uppercase
     * letters refer to quantities in the standard (larger) alphabet
     * and lowercase letters refer to the true amino acid (smaller)
     * alphabet.
     */
    let mut sum: f64; /* sum of values in target_freq; used to normalize */
    sum = 0.0;
    for x in freq.data() {
        sum += x;
    }
    for (a, &a_) in alphaConvert[..std_alphsize as usize].iter().enumerate() {
        /* for all rows */
        let std_freq = &mut std_freq[a][..std_alphsize as usize];
        if a_ < 0 {
            /* the row corresponds to a nonstandard reside */
            std_freq.fill(0.0);
        } else {
            /* the row corresponds to a standard reside */
            let freq = &freq[a_ as usize];
            for (std_freq, &b_) in std_freq.iter_mut().zip(&alphaConvert) {
                /* for all columns; those of nonstandard residues are zero */
                *std_freq = if b_ < 0 { 0.0 } else { freq[b_ as usize] / sum };
            }
            /* Set values for two-character ambiguities */
            std_freq[eBchar as usize] = std_freq[eDchar as usize] + std_freq[eNchar as usize];
            std_freq[eZchar as usize] = std_freq[eEchar as usize] + std_freq[eQchar as usize];
            if std_alphsize > eJchar {
                std_freq[eJchar as usize] = std_freq[eIchar as usize] + std_freq[eLchar as usize];
            }
        }
    }
    /* Add rows to set values for two-character ambiguities */
    let mut row = [0.0; COMPO_LARGEST_ALPHABET as usize];
    let row = &mut row[..std_alphsize as usize];
    let mut add_row = |ambiguity: i32, first: i32, second: i32| {
        row.copy_from_slice(&std_freq[second as usize][..std_alphsize as usize]);
        std_freq.copy_row(first as usize, ambiguity as usize);
        nlm_add_vectors(&mut std_freq[ambiguity as usize], std_alphsize, 1.0, row);
    };
    add_row(eBchar, eDchar, eNchar);
    add_row(eZchar, eEchar, eQchar);
    if std_alphsize > eJchar {
        add_row(eJchar, eIchar, eLchar);
    }
}

/// Calculate the average score of a row or column of a matrix.
///
/// @param M            a vector of scores
/// @param alphsize     the size of the alphabet
/// @param incM         stride between elements of M; used to pass a column
///                     of a score matrix to this routine by setting incM
///                     to the number of elements in a column.
/// @param probs        background probabilities for a sequence.
pub fn s_calc_avg_score(m: &[f64], alphsize: i32, inc_m: i32, probs: &[f64]) -> f64 {
    let mut score_i_x: f64 = 0.0; /* score of character i substituted by X */

    for ((&c, m), prob) in alphaConvert[..alphsize as usize].iter().zip(m.iter().step_by(inc_m as usize)).zip(probs) {
        if c >= 0 {
            /* If the column corresponds to a true amino acid */
            score_i_x += m * prob;
        }
    }
    score_i_x
}

/// Calculate values for the X ambiguity score, give an vector of scores and
/// a set of character probabilities.
/// @param M            a vector of scores
/// @param alphsize     the size of the alphabet
/// @param incM         stride between elements of M; used to pass a column
///                     of a score matrix to this routine by setting incM
///                     to the number of elements in a column.
/// @param probs        background probabilities for a sequence.
pub fn s_calc_x_score(m: &[f64], alphsize: i32, inc_m: i32, probs: &[f64]) -> f64 {
    MIN(s_calc_avg_score(m, alphsize, inc_m, probs), kMaximumXscore)
}

/// Given a standard matrix with the scores for true amino acid, and
/// pairwise ambiguity scores set, calculate and set the scores for the
/// X, U (Selenocystiene) and O (pyrrolysine) characters.
///
/// @param M             a scoring matrix
/// @param alphsize      the size of the alphabet
/// @param row_probs     character frequencies for the sequence corresponding
///                      to the rows of M.
/// @param col_probs     character frequencies for the sequence corresponding
///                      to the columns of M.
pub fn s_set_xuo_scores(m: &mut Nlm_DenseMatrix<f64>, alphsize: i32, row_probs: &[f64], col_probs: &[f64]) {
    let mut score_xx: f64 = 0.0; /* score of matching an X to an X */
    /* the matrix has alphsize colums (this variable exists just to
    make things easier to read) */
    let cols: i32 = alphsize;
    let x_char = eXchar as usize;

    for i in 0..alphsize as usize {
        if alphaConvert[i] >= 0 {
            let avg_i_x: f64 = s_calc_avg_score(&m[i], alphsize, 1, col_probs);
            m[i][x_char] = MIN(avg_i_x, kMaximumXscore);
            score_xx += avg_i_x * row_probs[i];

            m[x_char][i] = s_calc_x_score(&m.data()[i..], alphsize, cols, row_probs);
        }
    }
    m[x_char][x_char] = MIN(score_xx, kMaximumXscore);

    /* Set X scores for pairwise ambiguity characters */
    let mut set_x_scores = |ambiguity: i32| {
        let c = ambiguity as usize;
        m[c][x_char] = s_calc_x_score(&m[c], alphsize, 1, col_probs);
        m[x_char][c] = s_calc_x_score(&m.data()[c..], alphsize, cols, row_probs);
    };
    set_x_scores(eBchar);
    set_x_scores(eZchar);
    if alphsize > eJchar {
        set_x_scores(eJchar);
    }
    /* Copy C scores to U */
    m.copy_row(eCchar as usize, eSelenocysteine as usize);
    for i in 0..alphsize as usize {
        m[i][eSelenocysteine as usize] = m[i][eCchar as usize];
    }
    /* Copy X scores to O */
    if alphsize > eOchar {
        m.copy_row(x_char, eOchar as usize);
        for i in 0..alphsize as usize {
            m[i][eOchar as usize] = m[i][x_char];
        }
    }
}

/// Return the nearest integer to x.
pub fn nint(mut x: f64) -> c_long {
    x += if x >= 0.0 { 0.5 } else { -0.5 };
    x as c_long
}

/// Round a floating point matrix of scores to produce an integer matrix of
/// scores.
///
/// @param matrix             the matrix of integer valued scores [out]
/// @param floatScoreMatrix   the matrix of floating point valued
///                           scores [in]
/// @param rows               the number of rows of the matrices.
/// @param cols               the number of columns in matrix.
pub fn s_round_score_matrix(matrix: &mut [&mut [i32]], rows: i32, cols: i32, float_score_matrix: &Nlm_DenseMatrix<f64>) {
    for (p, row) in matrix[..rows as usize].iter_mut().enumerate() {
        for (score, &float_score) in row[..cols as usize].iter_mut().zip(&float_score_matrix[p]) {
            *score = if float_score < i32::MIN as f64 { i32::MIN } else { nint(float_score) as i32 };
        }
    }
}

/// Copies the scores of the stop character.
fn s_copy_stop_scores(matrix: &mut [&mut [i32]], alphsize: i32, start_matrix: &Nlm_DenseMatrix<i32>) {
    let stop = eStopChar as usize;
    for i in 0..alphsize as usize {
        matrix[i][stop] = start_matrix[i][stop];
        matrix[stop][i] = start_matrix[stop][i];
    }
}

/// Given a set of target frequencies and two sets of character
/// probabilities for the true amino acids in the ARND alphabet,
/// calculate a scoring matrix that has valid entries for all
/// characters in the NCBIstdaa amino acid alphabet.
///
/// @param Matrix        the newly computed matrix
/// @param Alphsize      the size of the NCBIstdaa alphabet
/// @param target_freq   target frequencies for true amino acids (20x20)
/// @param StartMatrix   a matrix containing values for the stop character
/// @param row_prob      probabilities of true amino acids in the sequence
///                      corresponding to the rows of matrix (length = 20)
/// @param col_prob      probabilities of true amino acids in the sequence
///                      corresponding to the columns of matrix (length = 20)
/// @param Lambda        the desired scale of this matrix
pub fn s_scores_std_alphabet(
    matrix: &mut [&mut [i32]],
    alphsize: i32,
    target_freq: &Nlm_DenseMatrix<f64>,
    start_matrix: &Nlm_DenseMatrix<i32>,
    row_prob: &[f64],
    col_prob: &[f64],
    lambda: f64,
) -> i32 {
    /* Note: I'm using a rough convention for this routine that uppercase
     * letters refer to quantities in the standard (larger) alphabet
     * and lowercase letters refer to the true amino acid (smaller)
     * alphabet.
     */
    /* row and column probabilities in the NCBIstdaa alphabet */
    let mut row_prob_: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    let mut col_prob_: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    /* A double precision score matrix */
    let mut scores = Nlm_DenseMatrix::new(alphsize, alphsize);

    s_unpack_letter_probs(&mut row_prob_, alphsize, row_prob);
    s_set_pair_ambig_probs_to_sum(&mut row_prob_, alphsize);

    s_unpack_letter_probs(&mut col_prob_, alphsize, col_prob);
    s_set_pair_ambig_probs_to_sum(&mut col_prob_, alphsize);

    blast_true_aa_to_std_target_freqs(&mut scores, alphsize, target_freq);
    blast_calc_freq_ratios(&mut scores, alphsize, &row_prob_, &col_prob_);
    blast_freq_ratio_to_score(&mut scores, alphsize, alphsize, lambda);
    s_set_xuo_scores(&mut scores, alphsize, &row_prob_, &col_prob_);

    s_round_score_matrix(matrix, alphsize, alphsize, &scores);
    s_copy_stop_scores(matrix, alphsize, start_matrix);
    0
}

/// Find the range of scores contained in an scoring matrix.
/// @param obs_min    smallest value in the matrix
/// @param obs_max    largest value in the matrix
/// @param matrix     a scoring matrix for the ncbistdaa alphabet
/// @param rows       number of rows in the matrix
pub fn s_get_score_range(obs_min: &mut i32, obs_max: &mut i32, matrix: &Nlm_DenseMatrix<i32>, rows: i32) {
    let mut min_score: i32;
    let mut max_score: i32; /* largest and smallest observed scores */

    max_score = 0;
    min_score = max_score;
    for irow in 0..rows as usize {
        let row = &matrix[irow];
        for &jcol in &trueCharPositions {
            let score = row[jcol as usize];
            if score < min_score && score > COMPO_SCORE_MIN {
                min_score = score;
            }
            if score > max_score {
                max_score = score;
            }
        }
    }
    *obs_min = min_score;
    *obs_max = max_score;
}

/// Compute the score probabilities for a given amino acid substitution matrix
/// in the context of given query and subject amino acid frequencies.
///
/// @param *obs_min          the smallest score in the score matrix [out]
/// @param *obs_max          the largest score in the score matrix [out]
/// @param *scoreProb        the new array, of length (*obs_max - *obs_min + 1),
///                          of score probabilities, where (*scoreProb)[0] is
///                          the probability for score *obs_min.
/// @param matrix            a amino-acid substitution matrix (not
///                          position-specific)
/// @param alphsize          the size of the alphabet
/// @param subjectProbArray  is an array containing the probability of
///                          occurrence of each residue in the subject
/// @param queryProbArray    is an array containing the probability of
///                          occurrence of each residue in the query
/// @param scoreProb         is an array of probabilities for each score
///                          that is to be used as a field in return_sfp
/// @return 0 on success, -1 on out-of-memory
pub fn s_get_matrix_score_probs(
    score_prob: &mut Vec<f64>,
    obs_min: &mut i32,
    obs_max: &mut i32,
    matrix: &Nlm_DenseMatrix<i32>,
    alphsize: i32,
    subject_prob_array: &[f64],
    query_prob_array: &[f64],
) -> i32 {
    /* smallest score in matrix; the same value as
    (*obs_min). */
    let min_score: i32;

    s_get_score_range(obs_min, obs_max, matrix, alphsize);
    min_score = *obs_min;
    *score_prob = vec![0.0; (*obs_max - *obs_min + 1) as usize];
    for irow in 0..alphsize as usize {
        let row = &matrix[irow];
        for &jcol in &trueCharPositions {
            let score = row[jcol as usize];
            if score >= min_score {
                score_prob[(score - min_score) as usize] += query_prob_array[irow] * subject_prob_array[jcol as usize];
            }
        }
    }
    0
}

/// Compute the score probabilities for a given amino acid position-specific
/// substitution matrix in the context of a given set of subject amino
/// acid frequencies.
///
/// @param *obs_min          the smallest score in the score matrix [out]
/// @param *obs_max          the largest score in the score matrix [out]
/// @param *scoreProb        the new array, of length (*obs_max - *obs_min + 1),
///                          of score probabilities, where (*scoreProb)[0] is
///                          the probability for score *obs_min.
/// @param matrix            a position-specific amino-acid substitution matrix.
/// @param rows              the number of rows in matrix.
/// @param subjectProbArray  is an array containing the probability of
///                          occurrence of each residue in the subject
/// @return 0 on success, -1 on out-of-memory
pub fn s_get_pssm_score_probs(
    score_prob: &mut Vec<f64>,
    obs_min: &mut i32,
    obs_max: &mut i32,
    matrix: &Nlm_DenseMatrix<i32>,
    rows: i32,
    subject_prob_array: &[f64],
) -> i32 {
    let one_pos_frac: f64; /* matrix length as a double*/
    /* smallest score in matrix; the same value as
    (*obs_min). */
    let min_score: i32;

    s_get_score_range(obs_min, obs_max, matrix, rows);
    min_score = *obs_min;
    *score_prob = vec![0.0; (*obs_max - *obs_min + 1) as usize];
    one_pos_frac = 1.0 / rows as f64;
    for irow in 0..rows as usize {
        let row = &matrix[irow];
        for &jcol in &trueCharPositions {
            let score = row[jcol as usize];
            if score >= min_score {
                score_prob[(score - min_score) as usize] += one_pos_frac * subject_prob_array[jcol as usize];
            }
        }
    }
    0
}

/// Documented in composition_adjustment.h.
pub fn blast_int4_matrix_from_freq(matrix: &mut [&mut [i32]], alphsize: i32, freq: &Nlm_DenseMatrix<f64>, lambda: f64) {
    /* A row of the matrix in double precision */
    let mut d_matrix = Nlm_DenseMatrix::new(1, alphsize);

    for i in 0..alphsize as usize {
        d_matrix[0].copy_from_slice(&freq[i][..alphsize as usize]);
        blast_freq_ratio_to_score(&mut d_matrix, 1, alphsize, lambda);
        s_round_score_matrix(&mut matrix[i..], 1, alphsize, &d_matrix);
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_matrix_info_new(rows: i32, cols: i32, position_based: bool) -> Blast_MatrixInfo {
    let mut ss = Blast_MatrixInfo {
        matrix_name: CString::default(),
        start_matrix: Nlm_DenseMatrix::new(rows + 1, cols),
        start_freq_ratios: Nlm_DenseMatrix::new(rows + 1, cols),
        rows,
        cols,
        position_based,
        ungapped_lambda: 0.0,
    };
    ss.start_matrix[rows as usize].fill(COMPO_SCORE_MIN);
    ss.start_freq_ratios[rows as usize].fill(COMPO_SCORE_MIN as f64);
    ss
}

/// Fill in all scores for a PSSM at a given scale Lambda.
///
/// @param matrix       the newly computed matrix [output]
/// @param rows         number of positions (rows) in the PSSM
/// @param cols         the number of columns in the PSSM; the alphabet size
/// @param freq_ratios  frequency ratios defining the PSSM
/// @param start_matrix an existing PSSM; used to set values for the
///                     stop character.
/// @param col_prob     letter probabilities
/// @param Lambda       scale of the new matrix
pub fn s_scale_pssm(
    matrix: &mut [&mut [i32]],
    rows: i32,
    cols: i32,
    freq_ratios: &Nlm_DenseMatrix<f64>,
    start_matrix: &Nlm_DenseMatrix<i32>,
    col_prob: &[f64],
    lambda: f64,
) {
    /* A matrix with one row, the scores corresponding to one position in the PSSM */
    let mut row_matrix = Nlm_DenseMatrix::new(1, cols);

    for p in 0..rows as usize {
        let xscore: f64;
        row_matrix[0].copy_from_slice(&freq_ratios[p]);

        blast_freq_ratio_to_score(&mut row_matrix, 1, cols, lambda);
        let row = &mut row_matrix[0];
        xscore = s_calc_x_score(row, cols, 1, col_prob);
        row[eXchar as usize] = xscore;
        /* use Cysteine score for Selenocysteine */
        row[eSelenocysteine as usize] = row[eCchar as usize];
        if cols > eOchar {
            row[eOchar as usize] = xscore;
        }
        s_round_score_matrix(&mut matrix[p..], 1, cols, &row_matrix);

        matrix[p][eStopChar as usize] = start_matrix[p][eStopChar as usize];
    }
}

/// Fill in all scores for a scoring matrix for the NCBIstdaa alphabet
/// at a given scale Lambda.
///
/// @param matrix       the newly computed matrix [output]
/// @param alphsize     the alphabet size
/// @param freq_ratios  frequency ratios defining the PSSM
/// @param start_matrix an existing matrix; used to set values for the
///                     stop character.
/// @param row_prob     letter probabilities for the sequence
///                     corresponding to the rows of the matrix.
/// @param col_prob     letter probabilities for the sequence
///                     corresponding to the columns of the matrix.
/// @param Lambda       scale of the new matrix
pub fn s_scale_square_matrix(
    matrix: &mut [&mut [i32]],
    alphsize: i32,
    freq_ratios: &Nlm_DenseMatrix<f64>,
    start_matrix: &Nlm_DenseMatrix<i32>,
    row_prob: &[f64],
    col_prob: &[f64],
    lambda: f64,
) -> i32 {
    let mut scores = Nlm_DenseMatrix::new(alphsize, alphsize); /* a double precision matrix of scores */

    for i in 0..alphsize as usize {
        scores[i].copy_from_slice(&freq_ratios[i][..alphsize as usize]);
    }
    blast_freq_ratio_to_score(&mut scores, alphsize, alphsize, lambda);
    s_set_xuo_scores(&mut scores, alphsize, row_prob, col_prob);
    s_round_score_matrix(matrix, alphsize, alphsize, &scores);
    s_copy_stop_scores(matrix, alphsize, start_matrix);

    0
}

/// LambdaRatioLowerBound is used when the expected score is too large
/// causing impalaKarlinLambdaNR to give a Lambda estimate that
/// is too small, or to fail entirely returning -1
pub const LambdaRatioLowerBound: f64 = 0.5;

/// Documented in composition_adjustment.h.
pub fn blast_composition_based_stats(
    matrix: &mut [&mut [i32]],
    lambda_ratio: &mut f64,
    ss: &Blast_MatrixInfo,
    query_prob: &[f64],
    res_prob: &[f64],
    calc_lambda: calc_lambda_type,
    p_value_adjustment: bool,
) -> i32 {
    let correct_ungapped_lambda: f64; /* new value of ungapped lambda */
    let mut obs_min: i32 = 0;
    /* smallest and largest score in the
    unscaled matrix */
    let mut obs_max: i32 = 0;
    let mut score_array: Vec<f64> = vec![]; /* an array of score probabilities */

    if ss.position_based {
        s_get_pssm_score_probs(&mut score_array, &mut obs_min, &mut obs_max, &ss.start_matrix, ss.rows, res_prob);
    } else {
        s_get_matrix_score_probs(&mut score_array, &mut obs_min, &mut obs_max, &ss.start_matrix, ss.cols, res_prob, query_prob);
    }
    correct_ungapped_lambda = calc_lambda(&mut score_array, obs_min, obs_max, ss.ungapped_lambda);

    /* calc_lambda will return -1 in the case where the
     * expected score is >=0; however, because of the MAX statement 3
     * lines below, LambdaRatio should always be > 0; the succeeding
     * test is retained as a vestige, in case one wishes to remove the
     * MAX statement and allow LambdaRatio to take on the error value
     * -1 */
    *lambda_ratio = correct_ungapped_lambda / ss.ungapped_lambda;
    if !p_value_adjustment {
        *lambda_ratio = MIN(1.0, *lambda_ratio);
    }
    *lambda_ratio = MAX(*lambda_ratio, LambdaRatioLowerBound);

    if *lambda_ratio > 0.0 {
        let scaled_lambda: f64 = ss.ungapped_lambda / *lambda_ratio;
        if ss.position_based {
            s_scale_pssm(matrix, ss.rows, ss.cols, &ss.start_freq_ratios, &ss.start_matrix, res_prob, scaled_lambda);
        } else {
            s_scale_square_matrix(matrix, ss.cols, &ss.start_freq_ratios, &ss.start_matrix, query_prob, res_prob, scaled_lambda);
        }
    }

    0
}

/// Documented in composition_adjustment.h.
pub fn blast_read_aa_composition(composition: &mut Blast_AminoAcidComposition, alphsize: i32, sequence: &[u8]) {
    /* fields of composition as local variables */
    let mut num_true_amino_acids: i32 = 0;
    let prob = &mut composition.prob;

    prob[..alphsize as usize].fill(0.0);
    for &c in sequence {
        if alphaConvert[c as usize] >= 0 || c as i32 == eSelenocysteine {
            prob[c as usize] += 1.0;
            num_true_amino_acids += 1;
        }
    }

    /* Count Selenocysteine (U) as if it was Cysteine (C) to avoid a result
    where C aligned to U is scored higher than C aligned to C. Otherwise,
    because U is not counted as a true amino acid, sequences with U would
    appear more complex than those composed only of the 20 "true" amino
    acids. Therefore computationally adjusted alignment score would be
    larger for sequences containing U than for sequences with C. */
    if prob[eSelenocysteine as usize] > 0.0 {
        prob[eCchar as usize] += prob[eSelenocysteine as usize];
        prob[eSelenocysteine as usize] = 0.0;
    }

    composition.num_true_amino_acids = num_true_amino_acids;
    if num_true_amino_acids > 0 {
        prob[..alphsize as usize].iter_mut().for_each(|p| *p /= num_true_amino_acids as f64);
    }
}

/// Documented in composition_adjustment.h.
///
/// The alignment may end, and even start, after `subject_data`: for rpstblastn with one strand of
/// the query, s_GetTranslatedLength gives half the length. The original then reads zeros, which are
/// no residues, from the rest of a larger buffer; here `right` is at most the length.
pub fn blast_get_composition_range(pleft: &mut i32, pright: &mut i32, subject_data: &[u8], start: i32, finish: i32) {
    let mut left: i32;
    let mut right: i32;
    let is_stop = |&residue: &u8| residue as i32 == eStopChar;

    left = start;
    /* Search leftward for a StopChar */
    if let Some(i) = subject_data[..subject_data.len().min(left as usize)].iter().rposition(is_stop) {
        /* We have found a StopChar. Unless the StopChar is
         * too close to the start of the subject region of the
         * HSP, */
        let i = i as i32 + 1;
        if i + kCompositionMargin < left {
            /* reset the left endpoint. */
            left = i + kCompositionMargin;
        }
    } else {
        /* No stop codon was found to the left. */
        left = 0;
    }
    right = finish;
    /* Search rightward for a StopChar */
    if let Some(i) = subject_data.iter().skip(right as usize).position(is_stop) {
        /* We have found a StopChar. Unless the StopChar is
         * too close to the end of the subject region of the
         * HSP, */
        let i = right + i as i32;
        if i - kCompositionMargin > right {
            /* reset the right endpoint */
            right = i - kCompositionMargin;
        }
    } else {
        /* No stop codon was found to the right. */
        right = subject_data.len() as i32;
    }
    *pleft = left;
    *pright = right;
}

/// Documented in composition_adjustment.h.
pub fn blast_composition_workspace_new() -> Blast_CompositionWorkspace {
    Blast_CompositionWorkspace {
        mat_b: Nlm_DenseMatrix::new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA),
        mat_final: Nlm_DenseMatrix::new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA),
        first_standard_freq: [0.0; COMPO_NUM_TRUE_AA as usize],
        second_standard_freq: [0.0; COMPO_NUM_TRUE_AA as usize],
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_composition_workspace_init(n_rrecord: &mut Blast_CompositionWorkspace, matrix_name: &CStr) -> i32 {
    let Blast_CompositionWorkspace { mat_b, first_standard_freq, second_standard_freq, .. } = n_rrecord;
    if 0 == blast_get_joint_probs_for_matrix(mat_b, first_standard_freq, second_standard_freq, matrix_name) {
        0
    } else {
        let message = [b"Matrix ", matrix_name.to_bytes(), b" not currently supported for RE based adjustment\n"].concat();
        let _ = stderr().write_all(&message);
        -1
    }
}

/// Documented in composition_adjustment.h.
pub fn blast_composition_matrix_adj(
    matrix: &mut [&mut [i32]],
    alphsize: i32,
    matrix_adjust_rule: EMatrixAdjustRule,
    length1: i32,
    length2: i32,
    stdaa_row_probs: &[f64],
    stdaa_col_probs: &[f64],
    pseudocounts: i32,
    specified_re: f64,
    n_rrecord: &mut Blast_CompositionWorkspace,
    matrix_info: &Blast_MatrixInfo,
) -> i32 {
    let mut iteration_count: i32 = 0;
    let mut status: i32;
    let mut row_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut col_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    /* Target RE when optimizing the matrix; zero if the relative
    entropy should not be constrained. */
    let mut dummy: f64 = 0.0;
    let mut desired_re: f64 = 0.0;

    s_gather_letter_probs(&mut row_probs, stdaa_row_probs, alphsize);
    s_gather_letter_probs(&mut col_probs, stdaa_col_probs, alphsize);

    match matrix_adjust_rule {
        eUnconstrainedRelEntropy => {
            desired_re = 0.0;
        }
        eRelEntropyOldMatrixNewContext => {
            /* Calculate the desired re using the new marginal probs with
            the old matrix */
            status = blast_entropy_old_freq_new_context(
                &mut desired_re,
                &mut dummy,
                &mut iteration_count,
                &n_rrecord.mat_b,
                &row_probs,
                &col_probs,
            );
            if status < 0 {
                /* Error, e.g. memory */
                return status;
            } else if status > 0 {
                /* we could not calculate the desired re */
                desired_re = 0.0; /* so, leave the re unconstrained */
            }
        }
        eRelEntropyOldMatrixOldContext => {
            desired_re = blast_target_freq_entropy(&n_rrecord.mat_b);
        }
        eUserSpecifiedRelEntropy => {
            desired_re = specified_re;
        }
        _ => {
            /* I assert that we can't get here */
            let _ = stderr().write_all(b"Unknown flag for setting relative entropyin composition matrix adjustment");
            exit(1);
        }
    }
    blast_apply_pseudocounts(&mut row_probs, length1, &n_rrecord.first_standard_freq, pseudocounts);
    blast_apply_pseudocounts(&mut col_probs, length2, &n_rrecord.second_standard_freq, pseudocounts);

    status = blast_optimize_target_frequencies(
        n_rrecord.mat_final.data_mut(),
        COMPO_NUM_TRUE_AA,
        &mut iteration_count,
        n_rrecord.mat_b.data(),
        &row_probs,
        &col_probs,
        desired_re > 0.0,
        desired_re,
        kCompoAdjustErrTolerance,
        kCompoAdjustIterationLimit,
    );

    if status != 0 {
        /* Did not compute the target freqs */
        return status;
    }

    s_scores_std_alphabet(
        matrix,
        alphsize,
        &n_rrecord.mat_final,
        &matrix_info.start_matrix,
        &row_probs,
        &col_probs,
        matrix_info.ungapped_lambda,
    )
}

/// Documented in composition_adjustment.h.
pub fn blast_adjust_scores(
    matrix: &mut [&mut [i32]],
    query_composition: &Blast_AminoAcidComposition,
    query_length: i32,
    subject_composition: &Blast_AminoAcidComposition,
    subject_length: i32,
    matrix_info: &Blast_MatrixInfo,
    composition_adjust_mode: ECompoAdjustModes,
    re_pseudocounts: i32,
    n_rrecord: Option<&mut Blast_CompositionWorkspace>,
    matrix_adjust_rule: &mut EMatrixAdjustRule,
    calc_lambda: calc_lambda_type,
    pvalue_for_this_pair: &mut f64,
    composition_test_index: i32,
    ratio_to_pass_back: &mut f64,
) -> i32 {
    let alphsize: i32 = matrix_info.cols;

    let mut lambda_for_pair: f64 = 0.0; /*lambda for this pair of compositions*/
    let mut iter_count: i32 = 0; /*used as argument to Blast_CalcLambdaFullPrecision*/

    /* The next two arrays are letter probabilities of query and
     * match in 20 letter ARND... alphabet. */
    let mut permuted_query_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut permuted_match_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];

    if query_composition.num_true_amino_acids == 0 || subject_composition.num_true_amino_acids == 0 {
        /* Either the query or subject contains only ambiguity
        characters, most likely because the entire subject has been
        SEGed.  Compositional adjustment is meaningless. */
        return 1;
    }

    if composition_test_index > 0
        || !matrix_info.position_based && composition_adjust_mode != eCompositionBasedStats
    {
        s_gather_letter_probs(
            &mut permuted_query_probs,
            &query_composition.prob,
            alphsize,
        );
        s_gather_letter_probs(
            &mut permuted_match_probs,
            &subject_composition.prob,
            alphsize,
        );
    }

    if composition_test_index > 0 {
        /* a score matrix to pass*/
        let mut scores = Nlm_DenseMatrix::new(alphsize, alphsize);

        for (i, row) in BLOS62.iter().enumerate() {
            scores[i][..row.len()].copy_from_slice(row);
        }
        blast_calc_lambda_full_precision(
            &mut lambda_for_pair,
            &mut iter_count,
            &scores,
            COMPO_NUM_TRUE_AA,
            &permuted_query_probs,
            &permuted_match_probs,
            kLambdaErrorTolerance,
            kLambdaFunctionTolerance,
            kLambdaIterationLimit,
        );
        if iter_count >= kLambdaIterationLimit {
            /* The algorithm for lambda didn't converge, likely
             * because the matrix has positive expected score;
             * set lambda to the smallest value in the table. */
            lambda_for_pair = COMPO_MIN_LAMBDA;
        }
        /*use lengths of query and subject not counting X's */
        *pvalue_for_this_pair = blast_composition_pvalue(lambda_for_pair);
    }

    if matrix_info.position_based || composition_adjust_mode == eCompositionBasedStats {
        /* Use old-style composition-based statistics unconditionally. */
        *matrix_adjust_rule = eCompoScaleOldMatrix;
    } else {
        /* else call Yi-Kuo's code to choose mode for matrix adjustment. */
        *matrix_adjust_rule = blast_choose_matrix_adjust_rule(
            query_length,
            subject_length,
            &permuted_query_probs,
            &permuted_match_probs,
            &matrix_info.matrix_name,
            composition_adjust_mode,
        );
    } /* end else call Yi-Kuo's code to choose mode for matrix adjustment. */

    if eCompoScaleOldMatrix != *matrix_adjust_rule {
        /* the caller made the workspace for all modes that come here */
        let Some(n_rrecord) = n_rrecord else {
            return -1;
        };
        /* Try matrix optimization, if it fails to converge, we
        fall back to traditional scaling below */
        let status: i32 = blast_composition_matrix_adj(
            matrix,
            alphsize,
            *matrix_adjust_rule,
            query_composition.num_true_amino_acids,
            subject_composition.num_true_amino_acids,
            &query_composition.prob,
            &subject_composition.prob,
            re_pseudocounts,
            kFixedReBlosum62,
            n_rrecord,
            matrix_info,
        );

        *ratio_to_pass_back = 1.0; /* meaningless for this mode */
        if status <= 0 {
            return status; /* Success (=0) or fatal error (<0)*/
        }
    } /* End try matrix optimization */

    *matrix_adjust_rule = eCompoScaleOldMatrix;
    blast_composition_based_stats(
        matrix,
        ratio_to_pass_back,
        matrix_info,
        &query_composition.prob,
        &subject_composition.prob,
        calc_lambda,
        composition_test_index > 0,
    )
}
