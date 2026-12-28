//! Port of `include/algo/blast/composition_adjustment/compo_mode_condition.h` and `src/algo/blast/composition_adjustment/compo_mode_condition.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::composition_adjustment::composition_adjustment::blast_get_relative_entropy;
use crate::algo::blast::composition_adjustment::composition_constants::{COMPO_NUM_TRUE_AA, ECompoAdjustModes, EMatrixAdjustRule, eCompoScaleOldMatrix, eDontAdjustMatrix, eUserSpecifiedRelEntropy};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_get_matrix_background_freq;
use crate::algo::blast::core::ncbi_std::FALSE;
use crate::c_compat::{acos, fmuladd};

// ===== src/algo/blast/composition_adjustment/compo_mode_condition.c =====

/// 180 degrees in half a circle
pub const HALF_CIRCLE_DEGREES: i32 = 180;

/// some digits of PI
pub const PI: f64 = 3.1415926543;

/// @{ thresholds used to determine which composition mode to use
pub const QUERY_MATCH_DISTANCE_THRESHOLD: f64 = 0.16;

pub const LENGTH_RATIO_THRESHOLD: f64 = 3.0;

pub const ANGLE_DEGREE_THRESHOLD: f64 = 70.0;

pub const HIGH_PAIR_THRESHOLD: f64 = 0.4;

pub const LENGTH_LOWER_THRESHOLD: i32 = 50;

/// type of function used to choose a mode for composition-based
/// statistics. The variables are Queryseq_length, Matchseq_length,
/// query_amino_count, match_amino_account and matrix_name.
pub type Condition = Option<unsafe extern "C" fn(i32, i32, *const f64, *const f64, *const c_char) -> EMatrixAdjustRule>;

/// Return true if length > 50 and the two most frequent letters
/// occur a total of more that 40% of the time.
pub unsafe extern "C" fn s_high_pair_frequencies(letter_probs: *const f64, length: i32) -> i32 {
    let mut i: i32; /*index*/
    let mut max: f64;
    let mut second: f64; /*two highest letter probabilities*/

    if length <= LENGTH_LOWER_THRESHOLD {
        return FALSE as i32;
    }
    max = 0.0;
    second = 0.0;
    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        if *letter_probs.offset(i as isize) > second {
            second = *letter_probs.offset(i as isize);
            if *letter_probs.offset(i as isize) > max {
                second = max;
                max = *letter_probs.offset(i as isize);
            }
        }
        i += 1;
    }
    (max + second > HIGH_PAIR_THRESHOLD) as i32
}

/// Return true if either the query or the matching sequences
/// passes the test in s_HighPairFrequencies.
pub unsafe extern "C" fn s_high_pair_either_seq(
    p_query: *const f64,
    length1: i32,
    p_match: *const f64,
    length2: i32,
) -> i32 {
    let mut result1: i32;
    let mut result2: i32;

    result1 = s_high_pair_frequencies(p_query, length1);
    result2 = s_high_pair_frequencies(p_match, length2);

    (result1 != 0 || result2 != 0) as i32
}

/// Return eDontAdjustMatrix unconditionally
pub unsafe extern "C" fn s_never_adjust_matrix(
    len_query: i32,
    len_match: i32,
    p_query: *const f64,
    p_match: *const f64,
    matrix_name: *const c_char,
) -> EMatrixAdjustRule {
    /* Suppress unused variable warnings */
    let _ = len_query;
    let _ = len_match;
    let _ = p_query;
    let _ = p_match;
    let _ = matrix_name;

    eDontAdjustMatrix
}

/// Return eCompoScaleOldMatrix unconditionally
pub unsafe extern "C" fn s_just_scale_old_matrix(
    len_query: i32,
    len_match: i32,
    p_query: *const f64,
    p_match: *const f64,
    matrix_name: *const c_char,
) -> EMatrixAdjustRule {
    /* Suppress unused variable warnings */
    let _ = len_query;
    let _ = len_match;
    let _ = p_query;
    let _ = p_match;
    let _ = matrix_name;

    eCompoScaleOldMatrix
}

/// A function used to choose a mode for composition-based statistics.
/// If this function is used relative-entropy score adjustment is
/// always applied, with a fixed value as the target relative entropy
pub unsafe extern "C" fn s_test_to_apply_re_adjustment_unconditional(
    len_query: i32,
    len_match: i32,
    p_query: *const f64,
    p_match: *const f64,
    matrix_name: *const c_char,
) -> EMatrixAdjustRule {
    /* Suppress unused variable warnings */
    let _ = len_query;
    let _ = len_match;
    let _ = p_query;
    let _ = p_match;
    let _ = matrix_name;

    eUserSpecifiedRelEntropy
}

/// A function used to choose a mode for composition-based statistics.
/// Decide whether a relative-entropy score adjustment should be used
/// based on lengths and letter counts of the two matched sequences;
/// matrix_name is the underlying score matrix
pub unsafe extern "C" fn s_test_to_apply_re_adjustment_conditional(
    len_query: i32,
    len_match: i32,
    p_query: *const f64,
    p_match: *const f64,
    matrix_name: *const c_char,
) -> EMatrixAdjustRule {
    /* which relative entropy mode to
    return */
    let mut which_rule: EMatrixAdjustRule;
    let mut i: i32; /* loop indices */
    let mut p_query_: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    /*letter probabilities
    for query and match*/
    let mut p_match_: [f64; COMPO_NUM_TRUE_AA as usize] = [0.0; COMPO_NUM_TRUE_AA as usize];
    /* letter probabilities used in
    constructing matrix name*/
    let mut p_matrix: *const f64;
    let mut d_m_mat: f64;
    let mut d_q_mat: f64;
    /* distances between match and
    original between query and
    original between match and
    query*/
    let mut d_m_q: f64;
    /* correlation between how p_query
    and p_match deviate from p_matrix
    */
    let mut corr_factor: f64 = 0.0;
    let mut len_q: f64;
    /* lengths of query and matching
    sequence in floating point */
    let mut len_m: f64;
    let mut len_large: f64;
    /* store the larger and smaller of
    len_q and len_m */
    let mut len_small: f64;
    /* angle between query and match
    probabilities */
    let mut angle: f64;

    p_matrix = blast_get_matrix_background_freq(matrix_name);

    i = 0;
    while i < COMPO_NUM_TRUE_AA {
        p_query_[i as usize] = *p_query.offset(i as isize);
        p_match_[i as usize] = *p_match.offset(i as isize);
        corr_factor = fmuladd(
            p_query_[i as usize] - *p_matrix.offset(i as isize),
            p_match_[i as usize] - *p_matrix.offset(i as isize),
            corr_factor,
        );
        i += 1;
    }
    d_m_mat = blast_get_relative_entropy(p_match_.as_mut_ptr(), p_matrix);
    d_q_mat = blast_get_relative_entropy(p_query_.as_mut_ptr(), p_matrix);
    d_m_q = blast_get_relative_entropy(p_match_.as_mut_ptr(), p_query_.as_mut_ptr());

    angle =
        acos(fmuladd(-d_m_q, d_m_q, fmuladd(d_m_mat, d_m_mat, d_q_mat * d_q_mat)) / 2.0 / d_m_mat / d_q_mat);
    /* convert from radians to degrees */
    angle = angle * HALF_CIRCLE_DEGREES as f64 / PI;

    len_q = 1.0 * len_query as f64;
    len_m = 1.0 * len_match as f64;
    if len_q > len_m {
        len_large = len_q;
        len_small = len_m;
    } else {
        len_large = len_m;
        len_small = len_q;
    }
    if s_high_pair_either_seq(p_query, len_query, p_match, len_match) != 0 {
        which_rule = eUserSpecifiedRelEntropy;
    } else {
        if d_m_q > QUERY_MATCH_DISTANCE_THRESHOLD
            && len_large / len_small > LENGTH_RATIO_THRESHOLD
            && angle > ANGLE_DEGREE_THRESHOLD
        {
            which_rule = eCompoScaleOldMatrix;
        } else {
            which_rule = eUserSpecifiedRelEntropy;
        }
    }
    which_rule
}

pub static mut Cond_func: [Condition; 5] = [
    Some(s_never_adjust_matrix),
    Some(s_just_scale_old_matrix),
    Some(s_test_to_apply_re_adjustment_conditional),
    Some(s_test_to_apply_re_adjustment_unconditional),
    None,
];

/// Documented in compo_mode_condition.h.
pub unsafe extern "C" fn blast_choose_matrix_adjust_rule(
    length1: i32,
    length2: i32,
    prob_array1: *const f64,
    prob_array2: *const f64,
    matrix_name: *const c_char,
    composition_adjust_mode: ECompoAdjustModes,
) -> EMatrixAdjustRule {
    let test_function_index: i32 = composition_adjust_mode as i32;

    (Cond_func[test_function_index as usize].unwrap_unchecked())(
        length1,
        length2,
        prob_array1,
        prob_array2,
        matrix_name,
    )
}
