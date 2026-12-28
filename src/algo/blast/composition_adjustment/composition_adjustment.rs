//! Port of `include/algo/blast/composition_adjustment/composition_adjustment.h` and `src/algo/blast/composition_adjustment/composition_adjustment.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long};
use core::ptr::null_mut;
use libc::{calloc, exit, free, malloc, memcpy};
use crate::algo::blast::composition_adjustment::compo_mode_condition::blast_choose_matrix_adjust_rule;
use crate::algo::blast::composition_adjustment::composition_constants::{COMPO_LARGEST_ALPHABET, COMPO_NUM_TRUE_AA, COMPO_SCORE_MIN, ECompoAdjustModes, EMatrixAdjustRule, eCompoScaleOldMatrix, eCompositionBasedStats, eRelEntropyOldMatrixNewContext, eRelEntropyOldMatrixOldContext, eUnconstrainedRelEntropy, eUserSpecifiedRelEntropy};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_get_joint_probs_for_matrix;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::{nlm_add_vectors, nlm_dense_matrix_free, nlm_dense_matrix_new, nlm_int4_matrix_free, nlm_int4_matrix_new};
use crate::algo::blast::composition_adjustment::optimize_target_freq::blast_optimize_target_frequencies;
use crate::algo::blast::composition_adjustment::unified_pvalues::{COMPO_MIN_LAMBDA, blast_composition_pvalue};
use crate::algo::blast::core::ncbi_std::{MAX, MIN};
use crate::c_compat::{__stderrp, exp, fmuladd, fprintf, log};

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
#[derive(Clone, Copy)]
pub struct Blast_AminoAcidComposition {
    /// probabilities of each amino acid
    pub prob: [f64; COMPO_LARGEST_ALPHABET as usize],
    /// number of true amino acids in the sequence,
    /// omitting nonstandard amino acids
    pub num_true_amino_acids: i32,
}

/// Information about a amino-acid substitution matrix
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_MatrixInfo {
    /// name of the matrix
    pub matrix_name: *mut c_char,
    /// Rescaled values of the original matrix
    pub start_matrix: *mut *mut i32,
    /// frequency ratios used to calculate matrix
    /// scores
    pub start_freq_ratios: *mut *mut f64,
    /// the number of rows in the scoring
    /// matrix.
    pub rows: i32,
    /// the number of columns in the scoring
    /// matrix, i.e. the alphabet size.
    pub cols: i32,
    /// is the matrix position-based
    pub position_based: i32,
    /// ungapped Lambda value for this matrix
    /// in standard context
    pub ungapped_lambda: f64,
}

/// Work arrays used to perform composition-based matrix adjustment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_CompositionWorkspace {
    /// joint probabilities for the matrix in
    /// standard context
    pub mat_b: *mut *mut f64,
    /// optimized target frequencies
    pub mat_final: *mut *mut f64,
    /// background frequency vector
    /// of the first sequence
    pub first_standard_freq: *mut f64,
    /// background frequency vector of
    /// the second sequence
    pub second_standard_freq: *mut f64,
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
pub unsafe extern "C" fn blast_apply_pseudocounts(
    probs20: *mut f64,
    number_of_observations: i32,
    background_probs20: *const f64,
    pseudocounts: i32,
) {
    let mut i: i32; /* loop index */
    let mut weight: f64; /* weight assigned to pseudocounts */
    let mut sum: f64; /* sum of the observed frequencies */
    /* pseudocounts as a double */
    let dpseudocounts: f64 = pseudocounts as f64;

    /* Normalize probabilities */
    sum = 0.0;
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        sum += *probs20.offset(i as isize);
        i += 1;
    }
    if sum == 0.0 {
        /* Can't normalize a zero vector */
        sum = 1.0;
    }
    weight = dpseudocounts / (number_of_observations as f64 + dpseudocounts);
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        *probs20.offset(i as isize) = fmuladd(
            weight,
            *background_probs20.offset(i as isize),
            (1.0 - weight) * *probs20.offset(i as isize) / sum,
        );
        i += 1;
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_get_relative_entropy(a: *const f64, b: *const f64) -> f64 {
    let mut i: i32; /* loop index over letters */
    let mut temp: f64; /* intermediate term */
    let mut value: f64 = 0.0; /* square of relative entropy */

    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        temp = (*a.offset(i as isize) + *b.offset(i as isize)) / 2.0;
        if temp > 0.0 {
            if *a.offset(i as isize) > 0.0 {
                value += *a.offset(i as isize) * log(*a.offset(i as isize) / temp) / 2.0;
            }
            if *b.offset(i as isize) > 0.0 {
                value += *b.offset(i as isize) * log(*b.offset(i as isize) / temp) / 2.0;
            }
        }
        i += 1;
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
pub unsafe extern "C" fn blast_calc_lambda_full_precision(
    plambda: *mut f64,
    piterations: *mut i32,
    score: *mut *mut f64,
    alphsize: i32,
    row_prob: *const f64,
    col_prob: *const f64,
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
    let mut is_newton: i32 = 0;
    let mut i: i32;
    let mut j: i32;
    let mut k: i32; /* iteration indices */
    /* maximum score that occurs with nonzero probability */
    let mut max_score: f64 = COMPO_SCORE_MIN as f64;
    /* average score */
    let mut avg_score: f64 = 0.0;

    /* Find the maximum score with nonzero probability */
    i = 0;
    while i < alphsize {
        if *row_prob.offset(i as isize) == 0.0 {
            i += 1;
            continue;
        }
        j = 0;
        while j < alphsize {
            if *col_prob.offset(j as isize) == 0.0 {
                j += 1;
                continue;
            }
            if max_score < *(*score.offset(i as isize)).offset(j as isize) {
                max_score = *(*score.offset(i as isize)).offset(j as isize);
            }
            avg_score = fmuladd(
                *row_prob.offset(i as isize) * *col_prob.offset(j as isize),
                *(*score.offset(i as isize)).offset(j as isize),
                avg_score,
            );
            j += 1;
        }
        i += 1;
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
        let mut x_pow_max_score: f64; /* x raised to the power max_score */
        let lambda: f64 = -log(x); /* the iterate lambda, see above */
        /* true if the previous iteration
        was a Newton step; instead of a
        bisection step */
        let was_newton: i32 = is_newton;
        /* Evaluate the function and its derivative */
        x_pow_max_score = exp(-max_score * lambda);
        f = -x_pow_max_score;
        slope = max_score * f / x;
        i = 0;
        while i < alphsize {
            if *row_prob.offset(i as isize) == 0.0 {
                i += 1;
                continue;
            }
            j = 0;
            while j < alphsize {
                let mut ff: f64; /* a term in the sum used to compute f */

                if *col_prob.offset(j as isize) == 0.0 {
                    j += 1;
                    continue;
                }
                if max_score != *(*score.offset(i as isize)).offset(j as isize) {
                    let diff_score: f64 = max_score - *(*score.offset(i as isize)).offset(j as isize);

                    ff = *row_prob.offset(i as isize)
                        * *col_prob.offset(j as isize)
                        * exp(-lambda * diff_score);
                    slope += diff_score * ff / x;
                } else {
                    ff = *row_prob.offset(i as isize) * *col_prob.offset(j as isize);
                }
                f += ff;
                j += 1;
            }
            i += 1;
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
        if was_newton != 0 && f.abs() > 0.9 * fold.abs() || slope >= 0.0 {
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
                is_newton = 1;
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
pub unsafe extern "C" fn blast_matrix_entropy(
    matrix: *mut *mut f64,
    alphsize: i32,
    row_prob: *const f64,
    col_prob: *const f64,
    lambda: f64,
) -> f64 {
    let mut i: i32;
    let mut j: i32;
    let mut entropy: f64 = 0.0;
    i = 0;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            /* the score at (i,j), rescaled to nats */
            let nat_score: f64 = lambda * *(*matrix.offset(i as isize)).offset(j as isize);
            entropy = fmuladd(
                nat_score * exp(nat_score) * *row_prob.offset(i as isize),
                *col_prob.offset(j as isize),
                entropy,
            );
            j += 1;
        }
        i += 1;
    }
    entropy
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_target_freq_entropy(target_freq: *mut *mut f64) -> f64 {
    let mut i: i32;
    let mut j: i32; /* iteration indices */
    let mut entropy: f64; /* the entropy to be returned */
    /* Row probabilities consistent with the target frequencies */
    let mut row_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; 20];
    let mut col_prob: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; 20];

    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        j = 0;
        while j < COMPO_NUM_TRUE_AA {
            row_prob[i as usize] += *(*target_freq.offset(i as isize)).offset(j as isize);
            col_prob[j as usize] += *(*target_freq.offset(i as isize)).offset(j as isize);
            j += 1;
        }
        i += 1;
    }
    entropy = 0.0;
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        j = 0;
        while j < COMPO_NUM_TRUE_AA {
            let freq: f64 = *(*target_freq.offset(i as isize)).offset(j as isize);
            entropy = fmuladd(freq, log(freq / row_prob[i as usize] / col_prob[j as usize]), entropy);
            j += 1;
        }
        i += 1;
    }
    entropy
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_calc_freq_ratios(
    ratios: *mut *mut f64,
    alphsize: i32,
    row_prob: *mut f64,
    col_prob: *mut f64,
) {
    let mut i: i32;
    let mut j: i32;
    i = 0;
    while i < alphsize {
        if *row_prob.offset(i as isize) > 0.0 {
            j = 0;
            while j < alphsize {
                if *col_prob.offset(j as isize) > 0.0 {
                    *(*ratios.offset(i as isize)).offset(j as isize) /=
                        *row_prob.offset(i as isize) * *col_prob.offset(j as isize);
                }
                j += 1;
            }
        }
        i += 1;
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_freq_ratio_to_score(matrix: *mut *mut f64, rows: i32, cols: i32, lambda: f64) {
    let mut i: i32;
    i = 0;
    while i < rows {
        let mut j: i32;
        j = 0;
        while j < cols {
            if 0.0 == *(*matrix.offset(i as isize)).offset(j as isize) {
                *(*matrix.offset(i as isize)).offset(j as isize) = COMPO_SCORE_MIN as f64;
            } else {
                *(*matrix.offset(i as isize)).offset(j as isize) =
                    log(*(*matrix.offset(i as isize)).offset(j as isize)) / lambda;
            }
            j += 1;
        }
        i += 1;
    }
}

/// Convert letter probabilities from the NCBIstdaa alphabet to
/// a 20 letter ARND... amino acid alphabet. (@see alphaConvert)
///
/// @param outputLetterProbs   the ARND letter probabilities [out]
/// @param inputLetterProbs    the NCBIstdaa letter probabilities [in]
/// @param alphsize            the size of the alphabet
pub unsafe extern "C" fn s_gather_letter_probs(
    output_letter_probs: *mut f64,
    input_letter_probs: *const f64,
    alphsize: i32,
) {
    let mut c: i32; /*index over characters*/

    c = 0;
    while c < alphsize {
        if -1 != alphaConvert[c as usize] {
            *output_letter_probs.offset(alphaConvert[c as usize] as isize) =
                *input_letter_probs.offset(c as isize);
        }
        c += 1;
    }
}

/// Convert letter probabilities from a a 20 letter ARND... amino acid
/// alphabet to the NCBIstdaa alphabet, (@see alphaConvert) setting
/// probabilities for nonstandard characters to zero.
///
/// @param std_probs   the NCBIstdaa letter probabilities [out]
/// @param alphsize    size of the NCBIstdaa alphabet [in]
/// @param probs       the ARND letter probabilities [in]
pub unsafe extern "C" fn s_unpack_letter_probs(std_probs: *mut f64, alphsize: i32, probs: *const f64) {
    let mut c: i32; /*index over characters*/

    c = 0;
    while c < alphsize {
        if -1 != alphaConvert[c as usize] {
            *std_probs.offset(c as isize) = *probs.offset(alphaConvert[c as usize] as isize);
        } else {
            *std_probs.offset(c as isize) = 0.0;
        }
        c += 1;
    }
}

/// Set the probabilities for the two-character ambiguity characters.
/// @param probs     the probabilities for the NCBIstdaa alphabet.
///                  On entry, values for the standard amino acids must
///                  be set; on exit, values for the two-character
///                  ambiguities will also be set.
/// @param alphsize  the size of the alphabet
pub unsafe extern "C" fn s_set_pair_ambig_probs_to_sum(probs: *mut f64, alphsize: i32) {
    *probs.offset(eBchar as isize) = *probs.offset(eDchar as isize) + *probs.offset(eNchar as isize);
    *probs.offset(eZchar as isize) = *probs.offset(eEchar as isize) + *probs.offset(eQchar as isize);
    if alphsize > eJchar {
        *probs.offset(eJchar as isize) = *probs.offset(eIchar as isize) + *probs.offset(eLchar as isize);
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_entropy_old_freq_new_context(
    entropy: *mut f64,
    lambda: *mut f64,
    iter_count: *mut i32,
    target_freq: *mut *mut f64,
    row_prob: *const f64,
    col_prob: *const f64,
) -> i32 {
    /* iteration indices */
    let mut i: i32;
    let mut j: i32;
    /* Status flag; will be set to zero on success */
    let mut status: i32 = 1;
    /* A matrix of scores in the context consistent with the target
     * frequencies */
    let mut scores: *mut *mut f64;
    /* Row and column probabilities consistent with the target
     * frequencies; the old context */
    let mut old_col_prob: [f64; COMPO_NUM_TRUE_AA as usize] =
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let mut old_row_prob: [f64; COMPO_NUM_TRUE_AA as usize] =
        [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];

    *entropy = 0.0;
    status = 1;

    /* Calculate the matrix "scores" from the target frequencies */
    scores = nlm_dense_matrix_new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA);
    if scores.is_null() {
        return -1;
    }
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        j = 0;
        while j < COMPO_NUM_TRUE_AA {
            old_row_prob[i as usize] += *(*target_freq.offset(i as isize)).offset(j as isize);
            old_col_prob[j as usize] += *(*target_freq.offset(i as isize)).offset(j as isize);
            j += 1;
        }
        i += 1;
    }
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        memcpy(
            (*scores.offset(i as isize)).cast(),
            (*target_freq.offset(i as isize)).cast(),
            COMPO_NUM_TRUE_AA as usize * size_of::<f64>(),
        );
        i += 1;
    }
    blast_calc_freq_ratios(scores, COMPO_NUM_TRUE_AA, old_row_prob.as_mut_ptr(), old_col_prob.as_mut_ptr());
    blast_freq_ratio_to_score(scores, COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA, 1.0);
    /* Finished calculating the matrix "scores" */
    blast_calc_lambda_full_precision(
        lambda,
        iter_count,
        scores,
        COMPO_NUM_TRUE_AA,
        row_prob,
        col_prob,
        kLambdaErrorTolerance,
        kLambdaFunctionTolerance,
        kLambdaIterationLimit,
    );
    if *iter_count < kLambdaIterationLimit {
        *entropy = blast_matrix_entropy(scores, COMPO_NUM_TRUE_AA, row_prob, col_prob, *lambda);
        status = 0;
    }
    nlm_dense_matrix_free(&raw mut scores);
    status
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_true_aa_to_std_target_freqs(
    std_freq: *mut *mut f64,
    std_alphsize: i32,
    freq: *mut *mut f64,
) {
    /* Note I'm using a rough convention for this routine that uppercase
     * letters refer to quantities in the standard (larger) alphabet
     * and lowercase letters refer to the true amino acid (smaller)
     * alphabet.
     */
    /* Shorter names for the sizes of the two alphabets */
    let small_alphsize: i32 = COMPO_NUM_TRUE_AA;
    let mut a: i32;
    let mut b: i32; /* characters in the std (big) alphabet */
    let mut a_: i32;
    let mut b_: i32; /* characters in the small alphabet */
    let mut sum: f64; /* sum of values in target_freq; used to normalize */
    sum = 0.0;
    a_ = 0;
    while a_ < small_alphsize {
        b_ = 0;
        while b_ < small_alphsize {
            sum += *(*freq.offset(a_ as isize)).offset(b_ as isize);
            b_ += 1;
        }
        a_ += 1;
    }
    a = 0;
    while a < std_alphsize {
        /* for all rows */
        if alphaConvert[a as usize] < 0 {
            /* the row corresponds to a nonstandard reside */
            b = 0;
            while b < std_alphsize {
                *(*std_freq.offset(a as isize)).offset(b as isize) = 0.0;
                b += 1;
            }
        } else {
            /* the row corresponds to a standard reside */
            a_ = alphaConvert[a as usize];

            b = 0;
            while b < std_alphsize {
                /* for all columns */
                if alphaConvert[b as usize] < 0 {
                    /* the column corresponds to a nonstandard reside */
                    *(*std_freq.offset(a as isize)).offset(b as isize) = 0.0;
                } else {
                    /* the column corresponds to a standard reside */
                    b_ = alphaConvert[b as usize];
                    *(*std_freq.offset(a as isize)).offset(b as isize) =
                        *(*freq.offset(a_ as isize)).offset(b_ as isize) / sum;
                }
                b += 1;
            }
            /* Set values for two-character ambiguities */
            *(*std_freq.offset(a as isize)).offset(eBchar as isize) = *(*std_freq.offset(a as isize))
                .offset(eDchar as isize)
                + *(*std_freq.offset(a as isize)).offset(eNchar as isize);
            *(*std_freq.offset(a as isize)).offset(eZchar as isize) = *(*std_freq.offset(a as isize))
                .offset(eEchar as isize)
                + *(*std_freq.offset(a as isize)).offset(eQchar as isize);
            if std_alphsize > eJchar {
                *(*std_freq.offset(a as isize)).offset(eJchar as isize) = *(*std_freq.offset(a as isize))
                    .offset(eIchar as isize)
                    + *(*std_freq.offset(a as isize)).offset(eLchar as isize);
            }
        }
        a += 1;
    }
    /* Add rows to set values for two-character ambiguities */
    memcpy(
        (*std_freq.offset(eBchar as isize)).cast(),
        (*std_freq.offset(eDchar as isize)).cast(),
        std_alphsize as usize * size_of::<f64>(),
    );
    nlm_add_vectors(*std_freq.offset(eBchar as isize), std_alphsize, 1.0, *std_freq.offset(eNchar as isize));

    memcpy(
        (*std_freq.offset(eZchar as isize)).cast(),
        (*std_freq.offset(eEchar as isize)).cast(),
        std_alphsize as usize * size_of::<f64>(),
    );
    nlm_add_vectors(*std_freq.offset(eZchar as isize), std_alphsize, 1.0, *std_freq.offset(eQchar as isize));

    if std_alphsize > eJchar {
        memcpy(
            (*std_freq.offset(eJchar as isize)).cast(),
            (*std_freq.offset(eIchar as isize)).cast(),
            std_alphsize as usize * size_of::<f64>(),
        );
        nlm_add_vectors(
            *std_freq.offset(eJchar as isize),
            std_alphsize,
            1.0,
            *std_freq.offset(eLchar as isize),
        );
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
pub unsafe extern "C" fn s_calc_avg_score(m: *mut f64, alphsize: i32, inc_m: i32, probs: *const f64) -> f64 {
    let mut j: i32; /* iteration index */
    let mut score_i_x: f64 = 0.0; /* score of character i substituted by X */

    j = 0;
    while j < alphsize {
        if alphaConvert[j as usize] >= 0 {
            /* If the column corresponds to a true amino acid */
            score_i_x = fmuladd(*m.offset((j * inc_m) as isize), *probs.offset(j as isize), score_i_x);
        }
        j += 1;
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
pub unsafe extern "C" fn s_calc_x_score(m: *mut f64, alphsize: i32, inc_m: i32, probs: *const f64) -> f64 {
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
pub unsafe extern "C" fn s_set_xuo_scores(
    m: *mut *mut f64,
    alphsize: i32,
    row_probs: *const f64,
    col_probs: *const f64,
) {
    let mut i: i32; /* iteration index */
    let mut score_xx: f64 = 0.0; /* score of matching an X to an X */
    /* the matrix has alphsize colums (this variable exists just to
    make things easier to read) */
    let cols: i32 = alphsize;

    i = 0;
    while i < alphsize {
        if alphaConvert[i as usize] >= 0 {
            let avg_i_x: f64 = s_calc_avg_score(*m.offset(i as isize), alphsize, 1, col_probs);
            *(*m.offset(i as isize)).offset(eXchar as isize) = MIN(avg_i_x, kMaximumXscore);
            score_xx = fmuladd(avg_i_x, *row_probs.offset(i as isize), score_xx);

            *(*m.offset(eXchar as isize)).offset(i as isize) =
                s_calc_x_score((*m.add(0)).offset(i as isize), alphsize, cols, row_probs);
        }
        i += 1;
    }
    *(*m.offset(eXchar as isize)).offset(eXchar as isize) = MIN(score_xx, kMaximumXscore);

    /* Set X scores for pairwise ambiguity characters */
    *(*m.offset(eBchar as isize)).offset(eXchar as isize) =
        s_calc_x_score(*m.offset(eBchar as isize), alphsize, 1, col_probs);
    *(*m.offset(eXchar as isize)).offset(eBchar as isize) =
        s_calc_x_score((*m.add(0)).offset(eBchar as isize), alphsize, cols, row_probs);

    *(*m.offset(eZchar as isize)).offset(eXchar as isize) =
        s_calc_x_score(*m.offset(eZchar as isize), alphsize, 1, col_probs);
    *(*m.offset(eXchar as isize)).offset(eZchar as isize) =
        s_calc_x_score((*m.add(0)).offset(eZchar as isize), alphsize, cols, row_probs);
    if alphsize > eJchar {
        *(*m.offset(eJchar as isize)).offset(eXchar as isize) =
            s_calc_x_score(*m.offset(eJchar as isize), alphsize, 1, col_probs);
        *(*m.offset(eXchar as isize)).offset(eJchar as isize) =
            s_calc_x_score((*m.add(0)).offset(eJchar as isize), alphsize, cols, row_probs);
    }
    /* Copy C scores to U */
    memcpy(
        (*m.offset(eSelenocysteine as isize)).cast(),
        (*m.offset(eCchar as isize)).cast(),
        alphsize as usize * size_of::<f64>(),
    );
    i = 0;
    while i < alphsize {
        *(*m.offset(i as isize)).offset(eSelenocysteine as isize) =
            *(*m.offset(i as isize)).offset(eCchar as isize);
        i += 1;
    }
    /* Copy X scores to O */
    if alphsize > eOchar {
        memcpy(
            (*m.offset(eOchar as isize)).cast(),
            (*m.offset(eXchar as isize)).cast(),
            alphsize as usize * size_of::<f64>(),
        );
        i = 0;
        while i < alphsize {
            *(*m.offset(i as isize)).offset(eOchar as isize) =
                *(*m.offset(i as isize)).offset(eXchar as isize);
            i += 1;
        }
    }
}

/// Return the nearest integer to x.
pub unsafe extern "C" fn nint(mut x: f64) -> c_long {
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
pub unsafe extern "C" fn s_round_score_matrix(
    matrix: *mut *mut i32,
    rows: i32,
    cols: i32,
    float_score_matrix: *mut *mut f64,
) {
    let mut p: i32;
    let mut c: i32; /*indices over positions and characters*/

    p = 0;
    while p < rows {
        c = 0;
        while c < cols {
            if *(*float_score_matrix.offset(p as isize)).offset(c as isize) < i32::MIN as f64 {
                *(*matrix.offset(p as isize)).offset(c as isize) = i32::MIN;
            } else {
                *(*matrix.offset(p as isize)).offset(c as isize) =
                    nint(*(*float_score_matrix.offset(p as isize)).offset(c as isize)) as i32;
            }
            c += 1;
        }
        p += 1;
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
pub unsafe extern "C" fn s_scores_std_alphabet(
    matrix: *mut *mut i32,
    alphsize: i32,
    target_freq: *mut *mut f64,
    start_matrix: *mut *mut i32,
    row_prob: *const f64,
    col_prob: *const f64,
    lambda: f64,
) -> i32 {
    /* Note: I'm using a rough convention for this routine that uppercase
     * letters refer to quantities in the standard (larger) alphabet
     * and lowercase letters refer to the true amino acid (smaller)
     * alphabet.
     */
    let mut i: i32;
    /* row and column probabilities in the NCBIstdaa alphabet */
    let mut row_prob_: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    let mut col_prob_: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    /* A double precision score matrix */
    let mut scores: *mut *mut f64 = nlm_dense_matrix_new(alphsize, alphsize);
    if scores.is_null() {
        return -1;
    }
    s_unpack_letter_probs(row_prob_.as_mut_ptr(), alphsize, row_prob);
    s_set_pair_ambig_probs_to_sum(row_prob_.as_mut_ptr(), alphsize);

    s_unpack_letter_probs(col_prob_.as_mut_ptr(), alphsize, col_prob);
    s_set_pair_ambig_probs_to_sum(col_prob_.as_mut_ptr(), alphsize);

    blast_true_aa_to_std_target_freqs(scores, alphsize, target_freq);
    blast_calc_freq_ratios(scores, alphsize, row_prob_.as_mut_ptr(), col_prob_.as_mut_ptr());
    blast_freq_ratio_to_score(scores, alphsize, alphsize, lambda);
    s_set_xuo_scores(scores, alphsize, row_prob_.as_mut_ptr(), col_prob_.as_mut_ptr());

    s_round_score_matrix(matrix, alphsize, alphsize, scores);
    nlm_dense_matrix_free(&raw mut scores);

    i = 0;
    while i < alphsize {
        *(*matrix.offset(i as isize)).offset(eStopChar as isize) =
            *(*start_matrix.offset(i as isize)).offset(eStopChar as isize);
        *(*matrix.offset(eStopChar as isize)).offset(i as isize) =
            *(*start_matrix.offset(eStopChar as isize)).offset(i as isize);
        i += 1;
    }
    0
}

/// Find the range of scores contained in an scoring matrix.
/// @param obs_min    smallest value in the matrix
/// @param obs_max    largest value in the matrix
/// @param matrix     a scoring matrix for the ncbistdaa alphabet
/// @param rows       number of rows in the matrix
pub unsafe extern "C" fn s_get_score_range(
    obs_min: *mut i32,
    obs_max: *mut i32,
    matrix: *mut *mut i32,
    rows: i32,
) {
    /* index of an amino-acid in the 20
    letter alphabet */
    let mut aa: i32;
    let mut irow: i32;
    let mut jcol: i32; /* matrix row and column indices */
    let mut min_score: i32;
    let mut max_score: i32; /* largest and smallest observed scores */

    max_score = 0;
    min_score = max_score;
    irow = 0;
    while irow < rows {
        aa = 0;
        while aa < COMPO_NUM_TRUE_AA {
            jcol = trueCharPositions[aa as usize];
            if *(*matrix.offset(irow as isize)).offset(jcol as isize) < min_score
                && *(*matrix.offset(irow as isize)).offset(jcol as isize) > COMPO_SCORE_MIN
            {
                min_score = *(*matrix.offset(irow as isize)).offset(jcol as isize);
            }
            if *(*matrix.offset(irow as isize)).offset(jcol as isize) > max_score {
                max_score = *(*matrix.offset(irow as isize)).offset(jcol as isize);
            }
            aa += 1;
        }
        irow += 1;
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
pub unsafe extern "C" fn s_get_matrix_score_probs(
    score_prob: *mut *mut f64,
    obs_min: *mut i32,
    obs_max: *mut i32,
    matrix: *mut *mut i32,
    alphsize: i32,
    subject_prob_array: *const f64,
    query_prob_array: *const f64,
) -> i32 {
    /* index of an amino-acid in the 20 letter
    alphabet */
    let mut aa: i32;
    let mut irow: i32;
    let mut jcol: i32; /* matrix row and column indices */
    /* a pointer to the element of the score
    probabilities array that represents the
    probability of the score 0*/
    let mut sprob: *mut f64;
    /* smallest score in matrix; the same value as
    (*obs_min). */
    let mut min_score: i32;
    let mut range: i32; /* the range of scores in the matrix */

    s_get_score_range(obs_min, obs_max, matrix, alphsize);
    min_score = *obs_min;
    range = *obs_max - *obs_min + 1;
    *score_prob = calloc(range as usize, size_of::<f64>()).cast();
    if (*score_prob).is_null() {
        return -1;
    }
    sprob = (*score_prob).offset(-*obs_min as isize); /*center around 0*/
    irow = 0;
    while irow < alphsize {
        aa = 0;
        while aa < COMPO_NUM_TRUE_AA {
            jcol = trueCharPositions[aa as usize];
            if *(*matrix.offset(irow as isize)).offset(jcol as isize) >= min_score {
                *sprob.offset(*(*matrix.offset(irow as isize)).offset(jcol as isize) as isize) = fmuladd(
                    *query_prob_array.offset(irow as isize),
                    *subject_prob_array.offset(jcol as isize),
                    *sprob.offset(*(*matrix.offset(irow as isize)).offset(jcol as isize) as isize),
                );
            }
            aa += 1;
        }
        irow += 1;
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
pub unsafe extern "C" fn s_get_pssm_score_probs(
    score_prob: *mut *mut f64,
    obs_min: *mut i32,
    obs_max: *mut i32,
    matrix: *mut *mut i32,
    rows: i32,
    subject_prob_array: *const f64,
) -> i32 {
    /* index of an amino-acid in the 20 letter
    alphabet */
    let mut aa: i32;
    let mut irow: i32;
    let mut jcol: i32; /* matrix row and column indices */
    let mut one_pos_frac: f64; /* matrix length as a double*/
    /* pointer to the element of the score
     * probabilities array the represents the
     * probability of zero */
    let mut sprob: *mut f64;
    /* smallest score in matrix; the same value as
    (*obs_min). */
    let mut min_score: i32;
    let mut range: i32; /* the range of scores in the matrix */

    s_get_score_range(obs_min, obs_max, matrix, rows);
    min_score = *obs_min;
    range = *obs_max - *obs_min + 1;
    *score_prob = calloc(range as usize, size_of::<f64>()).cast();
    if (*score_prob).is_null() {
        return -1;
    }
    sprob = (*score_prob).offset(-*obs_min as isize); /*center around 0*/
    one_pos_frac = 1.0 / rows as f64;
    irow = 0;
    while irow < rows {
        aa = 0;
        while aa < COMPO_NUM_TRUE_AA {
            jcol = trueCharPositions[aa as usize];
            if *(*matrix.offset(irow as isize)).offset(jcol as isize) >= min_score {
                *sprob.offset(*(*matrix.offset(irow as isize)).offset(jcol as isize) as isize) = fmuladd(
                    one_pos_frac,
                    *subject_prob_array.offset(jcol as isize),
                    *sprob.offset(*(*matrix.offset(irow as isize)).offset(jcol as isize) as isize),
                );
            }
            aa += 1;
        }
        irow += 1;
    }
    0
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_int4_matrix_from_freq(
    matrix: *mut *mut i32,
    alphsize: i32,
    freq: *mut *mut f64,
    lambda: f64,
) {
    /* A row of the matrix in double precision */
    let mut d_matrix_store: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    let mut d_matrix: [*mut f64; 1] = core::mem::zeroed();
    let mut i: i32;

    d_matrix[0] = d_matrix_store.as_mut_ptr();

    i = 0;
    while i < alphsize {
        memcpy(d_matrix[0].cast(), (*freq.offset(i as isize)).cast(), alphsize as usize * size_of::<f64>());
        blast_freq_ratio_to_score(d_matrix.as_mut_ptr(), 1, alphsize, lambda);
        s_round_score_matrix(matrix.offset(i as isize), 1, alphsize, d_matrix.as_mut_ptr());
        i += 1;
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_matrix_info_free(ss: *mut *mut Blast_MatrixInfo) {
    if !(*ss).is_null() {
        free((**ss).matrix_name.cast());
        nlm_int4_matrix_free(&raw mut (**ss).start_matrix);
        nlm_dense_matrix_free(&raw mut (**ss).start_freq_ratios);
        free((*ss).cast());
        *ss = null_mut();
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_matrix_info_new(
    rows: i32,
    cols: i32,
    position_based: i32,
) -> *mut Blast_MatrixInfo {
    let mut i: i32; /* loop index */
    let mut ss: *mut Blast_MatrixInfo = malloc(size_of::<Blast_MatrixInfo>()).cast();
    'normal_return: {
        'error_return: {
            if !ss.is_null() {
                (*ss).rows = rows;
                (*ss).cols = cols;
                (*ss).position_based = position_based;

                (*ss).matrix_name = null_mut();
                (*ss).start_matrix = null_mut();
                (*ss).start_freq_ratios = null_mut();

                (*ss).start_matrix = nlm_int4_matrix_new(rows + 1, cols);
                if (*ss).start_matrix.is_null() {
                    break 'error_return;
                }
                (*ss).start_freq_ratios = nlm_dense_matrix_new(rows + 1, cols);

                if (*ss).start_freq_ratios.is_null() {
                    break 'error_return;
                }
                i = 0;
                while i < cols {
                    *(*(*ss).start_matrix.offset(rows as isize)).offset(i as isize) = COMPO_SCORE_MIN;
                    *(*(*ss).start_freq_ratios.offset(rows as isize)).offset(i as isize) =
                        COMPO_SCORE_MIN as f64;
                    i += 1;
                }
            }
            break 'normal_return;
        }
        blast_matrix_info_free(&raw mut ss);
    }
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
pub unsafe extern "C" fn s_scale_pssm(
    matrix: *mut *mut i32,
    rows: i32,
    cols: i32,
    freq_ratios: *mut *mut f64,
    start_matrix: *mut *mut i32,
    col_prob: *const f64,
    lambda: f64,
) {
    let mut p: i32; /* index over matrix rows */
    /* A row of scores corresponding to one position in the PSSM */
    let mut row: [f64; COMPO_LARGEST_ALPHABET as usize] = [0.0; COMPO_LARGEST_ALPHABET as usize];
    /* A matrix with one row */
    let mut row_matrix: [*mut f64; 1] = core::mem::zeroed();

    row_matrix[0] = row.as_mut_ptr();

    p = 0;
    while p < rows {
        let mut xscore: f64;
        memcpy(
            row.as_mut_ptr().cast(),
            (*freq_ratios.offset(p as isize)).cast(),
            cols as usize * size_of::<f64>(),
        );

        blast_freq_ratio_to_score(row_matrix.as_mut_ptr(), 1, cols, lambda);
        xscore = s_calc_x_score(row.as_mut_ptr(), cols, 1, col_prob);
        row[eXchar as usize] = xscore;
        /* use Cysteine score for Selenocysteine */
        row[eSelenocysteine as usize] = row[eCchar as usize];
        if cols > eOchar {
            row[eOchar as usize] = xscore;
        }
        s_round_score_matrix(matrix.offset(p as isize), 1, cols, row_matrix.as_mut_ptr());

        *(*matrix.offset(p as isize)).offset(eStopChar as isize) =
            *(*start_matrix.offset(p as isize)).offset(eStopChar as isize);
        p += 1;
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
pub unsafe extern "C" fn s_scale_square_matrix(
    matrix: *mut *mut i32,
    alphsize: i32,
    freq_ratios: *mut *mut f64,
    start_matrix: *mut *mut i32,
    row_prob: *const f64,
    col_prob: *const f64,
    lambda: f64,
) -> i32 {
    let mut scores: *mut *mut f64; /* a double precision matrix of scores */
    let mut i: i32; /* iteration index */

    scores = nlm_dense_matrix_new(alphsize, alphsize);
    if scores.is_null() {
        return -1;
    }

    i = 0;
    while i < alphsize {
        memcpy(
            (*scores.offset(i as isize)).cast(),
            (*freq_ratios.offset(i as isize)).cast(),
            alphsize as usize * size_of::<f64>(),
        );
        i += 1;
    }
    blast_freq_ratio_to_score(scores, alphsize, alphsize, lambda);
    s_set_xuo_scores(scores, alphsize, row_prob, col_prob);
    s_round_score_matrix(matrix, alphsize, alphsize, scores);
    i = 0;
    while i < alphsize {
        *(*matrix.offset(i as isize)).offset(eStopChar as isize) =
            *(*start_matrix.offset(i as isize)).offset(eStopChar as isize);
        *(*matrix.offset(eStopChar as isize)).offset(i as isize) =
            *(*start_matrix.offset(eStopChar as isize)).offset(i as isize);
        i += 1;
    }
    nlm_dense_matrix_free(&raw mut scores);

    0
}

/// LambdaRatioLowerBound is used when the expected score is too large
/// causing impalaKarlinLambdaNR to give a Lambda estimate that
/// is too small, or to fail entirely returning -1
pub const LambdaRatioLowerBound: f64 = 0.5;

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_composition_based_stats(
    matrix: *mut *mut i32,
    lambda_ratio: *mut f64,
    ss: *const Blast_MatrixInfo,
    query_prob: *const f64,
    res_prob: *const f64,
    calc_lambda: Option<unsafe extern "C" fn(*mut f64, i32, i32, f64) -> f64>,
    p_value_adjustment: i32,
) -> i32 {
    let mut correct_ungapped_lambda: f64; /* new value of ungapped lambda */
    let mut obs_min: i32 = 0;
    /* smallest and largest score in the
    unscaled matrix */
    let mut obs_max: i32 = 0;
    let mut score_array: *mut f64 = core::ptr::null_mut(); /* an array of score probabilities */
    let mut out_of_memory: i32; /* status flag to indicate out of memory */

    if (*ss).position_based != 0 {
        out_of_memory = s_get_pssm_score_probs(
            &raw mut score_array,
            &raw mut obs_min,
            &raw mut obs_max,
            (*ss).start_matrix,
            (*ss).rows,
            res_prob,
        );
    } else {
        out_of_memory = s_get_matrix_score_probs(
            &raw mut score_array,
            &raw mut obs_min,
            &raw mut obs_max,
            (*ss).start_matrix,
            (*ss).cols,
            res_prob,
            query_prob,
        );
    }
    if out_of_memory != 0 {
        return -1;
    }
    correct_ungapped_lambda =
        (calc_lambda.unwrap_unchecked())(score_array, obs_min, obs_max, (*ss).ungapped_lambda);

    /* calc_lambda will return -1 in the case where the
     * expected score is >=0; however, because of the MAX statement 3
     * lines below, LambdaRatio should always be > 0; the succeeding
     * test is retained as a vestige, in case one wishes to remove the
     * MAX statement and allow LambdaRatio to take on the error value
     * -1 */
    *lambda_ratio = correct_ungapped_lambda / (*ss).ungapped_lambda;
    if 0 == p_value_adjustment {
        *lambda_ratio = MIN(1.0, *lambda_ratio);
    }
    *lambda_ratio = MAX(*lambda_ratio, LambdaRatioLowerBound);

    if *lambda_ratio > 0.0 {
        let scaled_lambda: f64 = (*ss).ungapped_lambda / *lambda_ratio;
        if (*ss).position_based != 0 {
            s_scale_pssm(
                matrix,
                (*ss).rows,
                (*ss).cols,
                (*ss).start_freq_ratios,
                (*ss).start_matrix,
                res_prob,
                scaled_lambda,
            );
        } else {
            s_scale_square_matrix(
                matrix,
                (*ss).cols,
                (*ss).start_freq_ratios,
                (*ss).start_matrix,
                query_prob,
                res_prob,
                scaled_lambda,
            );
        }
    }
    free(score_array.cast());

    0
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_read_aa_composition(
    composition: *mut Blast_AminoAcidComposition,
    alphsize: i32,
    sequence: *const u8,
    length: i32,
) {
    let mut i: i32; /* iteration index */

    /* fields of composition as local variables */
    let mut num_true_amino_acids: i32 = 0;
    let prob: *mut f64 = (&raw mut (*composition).prob).cast();

    i = 0;
    while i < alphsize {
        *prob.offset(i as isize) = 0.0;
        i += 1;
    }
    i = 0;
    while i < length {
        if alphaConvert[*sequence.offset(i as isize) as usize] >= 0
            || *sequence.offset(i as isize) as i32 == eSelenocysteine
        {
            *prob.add(*sequence.offset(i as isize) as usize) += 1.0;
            num_true_amino_acids += 1;
        }
        i += 1;
    }

    /* Count Selenocysteine (U) as if it was Cysteine (C) to avoid a result
    where C aligned to U is scored higher than C aligned to C. Otherwise,
    because U is not counted as a true amino acid, sequences with U would
    appear more complex than those composed only of the 20 "true" amino
    acids. Therefore computationally adjusted alignment score would be
    larger for sequences containing U than for sequences with C. */
    if *prob.offset(eSelenocysteine as isize) > 0.0 {
        *prob.offset(eCchar as isize) += *prob.offset(eSelenocysteine as isize);
        *prob.offset(eSelenocysteine as isize) = 0.0;
    }

    (*composition).num_true_amino_acids = num_true_amino_acids;
    if num_true_amino_acids > 0 {
        i = 0;
        while i < alphsize {
            *prob.offset(i as isize) /= num_true_amino_acids as f64;
            i += 1;
        }
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_get_composition_range(
    pleft: *mut i32,
    pright: *mut i32,
    subject_data: *const u8,
    length: i32,
    start: i32,
    finish: i32,
) {
    let mut i: i32; /* iteration index */
    let mut left: i32;
    let mut right: i32;

    left = start;
    /* Search leftward for a StopChar */
    i = left;
    while i > 0 {
        if *subject_data.offset((i - 1) as isize) as i32 == eStopChar {
            /* We have found a StopChar. Unless the StopChar is
             * too close to the start of the subject region of the
             * HSP, */
            if i + kCompositionMargin < left {
                /* reset the left endpoint. */
                left = i + kCompositionMargin;
            }
            break;
        }
        i -= 1;
    }
    if i == 0 {
        /* No stop codon was found to the left. */
        left = 0;
    }
    right = finish;
    /* Search rightward for a StopChar */
    i = right;
    while i < length {
        if *subject_data.offset(i as isize) as i32 == eStopChar {
            /* We have found a StopChar. Unless the StopChar is
             * too close to the end of the subject region of the
             * HSP, */
            if i - kCompositionMargin > right {
                /* reset the right endpoint */
                right = i - kCompositionMargin;
            }
            break;
        }
        i += 1;
    }
    if i == length {
        /* No stop codon was found to the right. */
        right = length;
    }
    *pleft = left;
    *pright = right;
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_composition_workspace_free(p_n_rrecord: *mut *mut Blast_CompositionWorkspace) {
    let n_rrecord: *mut Blast_CompositionWorkspace = *p_n_rrecord;

    if !n_rrecord.is_null() {
        free((*n_rrecord).first_standard_freq.cast());
        free((*n_rrecord).second_standard_freq.cast());

        nlm_dense_matrix_free(&raw mut (*n_rrecord).mat_final);
        nlm_dense_matrix_free(&raw mut (*n_rrecord).mat_b);

        free(n_rrecord.cast());
    }
    *p_n_rrecord = null_mut();
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_composition_workspace_new() -> *mut Blast_CompositionWorkspace {
    /* record to allocate
    and return */
    let mut n_rrecord: *mut Blast_CompositionWorkspace;
    let mut i: i32; /* loop index */
    'normal_return: {
        'error_return: {
            n_rrecord = malloc(size_of::<Blast_CompositionWorkspace>()).cast();
            if n_rrecord.is_null() {
                break 'error_return;
            }

            (*n_rrecord).first_standard_freq = null_mut();
            (*n_rrecord).second_standard_freq = null_mut();
            (*n_rrecord).mat_final = null_mut();
            (*n_rrecord).mat_b = null_mut();

            (*n_rrecord).first_standard_freq = malloc(COMPO_NUM_TRUE_AA as usize * size_of::<f64>()).cast();
            if (*n_rrecord).first_standard_freq.is_null() {
                break 'error_return;
            }

            (*n_rrecord).second_standard_freq = malloc(COMPO_NUM_TRUE_AA as usize * size_of::<f64>()).cast();
            if (*n_rrecord).second_standard_freq.is_null() {
                break 'error_return;
            }

            (*n_rrecord).mat_final = nlm_dense_matrix_new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA);
            if (*n_rrecord).mat_final.is_null() {
                break 'error_return;
            }

            (*n_rrecord).mat_b = nlm_dense_matrix_new(COMPO_NUM_TRUE_AA, COMPO_NUM_TRUE_AA);
            if (*n_rrecord).mat_b.is_null() {
                break 'error_return;
            }

            i = 0;
            while i < COMPO_NUM_TRUE_AA {
                *(*n_rrecord).second_standard_freq.offset(i as isize) = 0.0;
                *(*n_rrecord).first_standard_freq.offset(i as isize) =
                    *(*n_rrecord).second_standard_freq.offset(i as isize);
                i += 1;
            }

            break 'normal_return;
        }
        blast_composition_workspace_free(&raw mut n_rrecord);
    }
    n_rrecord
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_composition_workspace_init(
    n_rrecord: *mut Blast_CompositionWorkspace,
    matrix_name: *const c_char,
) -> i32 {
    if 0 == blast_get_joint_probs_for_matrix(
        (*n_rrecord).mat_b,
        (*n_rrecord).first_standard_freq,
        (*n_rrecord).second_standard_freq,
        matrix_name,
    ) {
        return 0;
    } else {
        fprintf(
            __stderrp,
            c"Matrix %s not currently supported for RE based adjustment\n".as_ptr(),
            matrix_name,
        );
        return -1;
    }
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_composition_matrix_adj(
    matrix: *mut *mut i32,
    alphsize: i32,
    matrix_adjust_rule: EMatrixAdjustRule,
    length1: i32,
    length2: i32,
    stdaa_row_probs: *const f64,
    stdaa_col_probs: *const f64,
    pseudocounts: i32,
    specified_re: f64,
    n_rrecord: *mut Blast_CompositionWorkspace,
    matrix_info: *const Blast_MatrixInfo,
) -> i32 {
    let mut iteration_count: i32 = 0;
    let mut status: i32;
    let mut row_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut col_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    /* Target RE when optimizing the matrix; zero if the relative
    entropy should not be constrained. */
    let mut dummy: f64 = 0.0;
    let mut desired_re: f64 = 0.0;

    s_gather_letter_probs(row_probs.as_mut_ptr(), stdaa_row_probs, alphsize);
    s_gather_letter_probs(col_probs.as_mut_ptr(), stdaa_col_probs, alphsize);

    match matrix_adjust_rule {
        eUnconstrainedRelEntropy => {
            desired_re = 0.0;
        }
        eRelEntropyOldMatrixNewContext => {
            /* Calculate the desired re using the new marginal probs with
            the old matrix */
            status = blast_entropy_old_freq_new_context(
                &raw mut desired_re,
                &raw mut dummy,
                &raw mut iteration_count,
                (*n_rrecord).mat_b,
                row_probs.as_mut_ptr(),
                col_probs.as_mut_ptr(),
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
            desired_re = blast_target_freq_entropy((*n_rrecord).mat_b);
        }
        eUserSpecifiedRelEntropy => {
            desired_re = specified_re;
        }
        _ => {
            /* I assert that we can't get here */
            fprintf(
                __stderrp,
                c"Unknown flag for setting relative entropyin composition matrix adjustment".as_ptr(),
            );
            exit(1);
        }
    }
    blast_apply_pseudocounts(row_probs.as_mut_ptr(), length1, (*n_rrecord).first_standard_freq, pseudocounts);
    blast_apply_pseudocounts(
        col_probs.as_mut_ptr(),
        length2,
        (*n_rrecord).second_standard_freq,
        pseudocounts,
    );

    status = blast_optimize_target_frequencies(
        (*(*n_rrecord).mat_final.add(0)).add(0),
        COMPO_NUM_TRUE_AA,
        &raw mut iteration_count,
        (*(*n_rrecord).mat_b.add(0)).add(0),
        row_probs.as_mut_ptr(),
        col_probs.as_mut_ptr(),
        (desired_re > 0.0) as i32,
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
        (*n_rrecord).mat_final,
        (*matrix_info).start_matrix,
        row_probs.as_mut_ptr(),
        col_probs.as_mut_ptr(),
        (*matrix_info).ungapped_lambda,
    )
}

/// Documented in composition_adjustment.h.
pub unsafe extern "C" fn blast_adjust_scores(
    matrix: *mut *mut i32,
    query_composition: *const Blast_AminoAcidComposition,
    query_length: i32,
    subject_composition: *const Blast_AminoAcidComposition,
    subject_length: i32,
    matrix_info: *const Blast_MatrixInfo,
    composition_adjust_mode: ECompoAdjustModes,
    re_pseudocounts: i32,
    n_rrecord: *mut Blast_CompositionWorkspace,
    matrix_adjust_rule: *mut EMatrixAdjustRule,
    calc_lambda: Option<unsafe extern "C" fn(*mut f64, i32, i32, f64) -> f64>,
    pvalue_for_this_pair: *mut f64,
    composition_test_index: i32,
    ratio_to_pass_back: *mut f64,
) -> i32 {
    let alphsize: i32 = (*matrix_info).cols;

    let mut lambda_for_pair: f64 = 0.0; /*lambda for this pair of compositions*/
    let mut iter_count: i32 = 0; /*used as argument to Blast_CalcLambdaFullPrecision*/

    /* The next two arrays are letter probabilities of query and
     * match in 20 letter ARND... alphabet. */
    let mut permuted_query_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    let mut permuted_match_probs: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];

    if (*query_composition).num_true_amino_acids == 0 || (*subject_composition).num_true_amino_acids == 0 {
        /* Either the query or subject contains only ambiguity
        characters, most likely because the entire subject has been
        SEGed.  Compositional adjustment is meaningless. */
        return 1;
    }

    if composition_test_index > 0
        || (*matrix_info).position_based == 0 && composition_adjust_mode != eCompositionBasedStats
    {
        s_gather_letter_probs(
            permuted_query_probs.as_mut_ptr(),
            (&raw const (*query_composition).prob).cast(),
            alphsize,
        );
        s_gather_letter_probs(
            permuted_match_probs.as_mut_ptr(),
            (&raw const (*subject_composition).prob).cast(),
            alphsize,
        );
    }

    if composition_test_index > 0 {
        let mut i: i32;
        let mut j: i32; /*loop indices*/
        /* a score matrix to pass*/
        let mut scores: *mut *mut f64 = nlm_dense_matrix_new(alphsize, alphsize);

        if scores.is_null() {
            return -1;
        }
        i = 0;
        while i < COMPO_NUM_TRUE_AA {
            j = 0;
            while j < COMPO_NUM_TRUE_AA {
                *(*scores.offset(i as isize)).offset(j as isize) = BLOS62[i as usize][j as usize];
                j += 1;
            }
            i += 1;
        }
        blast_calc_lambda_full_precision(
            &raw mut lambda_for_pair,
            &raw mut iter_count,
            scores,
            COMPO_NUM_TRUE_AA,
            permuted_query_probs.as_mut_ptr(),
            permuted_match_probs.as_mut_ptr(),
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

        nlm_dense_matrix_free(&raw mut scores);
    }

    if (*matrix_info).position_based != 0 || composition_adjust_mode == eCompositionBasedStats {
        /* Use old-style composition-based statistics unconditionally. */
        *matrix_adjust_rule = eCompoScaleOldMatrix;
    } else {
        /* else call Yi-Kuo's code to choose mode for matrix adjustment. */
        *matrix_adjust_rule = blast_choose_matrix_adjust_rule(
            query_length,
            subject_length,
            permuted_query_probs.as_mut_ptr(),
            permuted_match_probs.as_mut_ptr(),
            (*matrix_info).matrix_name,
            composition_adjust_mode,
        );
    } /* end else call Yi-Kuo's code to choose mode for matrix adjustment. */

    if eCompoScaleOldMatrix != *matrix_adjust_rule {
        /* Try matrix optimization, if it fails to converge, we
        fall back to traditional scaling below */
        let status: i32 = blast_composition_matrix_adj(
            matrix,
            alphsize,
            *matrix_adjust_rule,
            (*query_composition).num_true_amino_acids,
            (*subject_composition).num_true_amino_acids,
            (&raw const (*query_composition).prob).cast(),
            (&raw const (*subject_composition).prob).cast(),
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
        (&raw const (*query_composition).prob).cast(),
        (&raw const (*subject_composition).prob).cast(),
        calc_lambda,
        (composition_test_index > 0) as i32,
    )
}
