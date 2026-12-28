//! Port of `include/algo/blast/composition_adjustment/composition_adjustment.h` and `src/algo/blast/composition_adjustment/composition_adjustment.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::composition_adjustment::composition_constants::{COMPO_LARGEST_ALPHABET, COMPO_NUM_TRUE_AA};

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

/// LambdaRatioLowerBound is used when the expected score is too large
/// causing impalaKarlinLambdaNR to give a Lambda estimate that
/// is too small, or to fail entirely returning -1
pub const LambdaRatioLowerBound: f64 = 0.5;
