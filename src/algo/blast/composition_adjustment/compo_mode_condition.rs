//! Port of `include/algo/blast/composition_adjustment/compo_mode_condition.h` and `src/algo/blast/composition_adjustment/compo_mode_condition.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::composition_adjustment::composition_constants::EMatrixAdjustRule;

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

pub static mut Cond_func: [Condition; 5] = [
    Some(s_never_adjust_matrix),
    Some(s_just_scale_old_matrix),
    Some(s_test_to_apply_re_adjustment_conditional),
    Some(s_test_to_apply_re_adjustment_unconditional),
    None,
];
