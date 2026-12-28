//! Port of `include/algo/blast/core/blast_stat.h` and `src/algo/blast/core/blast_stat.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::ncbi_std::{Boolean, INT2_MAX, INT2_MIN, ListNode};

// ===== include/algo/blast/core/blast_stat.h =====

/// Defines for the matrix 'preferences' (as specified by S. Altschul).
/// Used in arrays such as blosum45_prefs in blast_stat.c
/// acceptable values, not recommended.
pub const BLAST_MATRIX_NOMINAL: i32 = 0;

/// These value are preferred over others.
pub const BLAST_MATRIX_PREFERRED: i32 = 1;

/// This is the best value, only one per matrix.
pub const BLAST_MATRIX_BEST: i32 = 2;

/// Default location for blast databases.
pub const BLASTMAT_DIR: &core::ffi::CStr = c"/usr/ncbi/blast/matrix";

/// callback to resolve the path to blast score matrices
pub type GET_MATRIX_PATH = Option<unsafe extern "C" fn(*const c_char, Boolean) -> *mut c_char>;

/// Structure to hold the Karlin-Altschul parameters.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_KarlinBlk {
    /// Lambda value used in statistics
    pub lambda: f64,
    /// K value used in statistics
    pub k: f64,
    /// natural log of K value used in statistics
    pub log_k: f64,
    /// H value used in statistics
    pub h: f64,
    /// for use in seed.
    pub param_c: f64,
}

/// Tabulated results for faster erfc(x) lookup.
/// erfc(x) = 1/2 + 1/sqrt(2*pi) * \int_0^x { exp(-y^2/2)} dy
/// erfc(-\inf) = 0.0
/// erfc(+\inf) = 1.0
/// The erfc(x) is tabulated in p with step h, starting from a to b
#[repr(C)]
#[derive(Clone, Copy)]
pub struct erfc_table {
    pub eps: f64,
    pub a: f64,
    pub b: f64,
    pub n: i32,
    pub h: f64,
    pub p: *mut f64,
}

/// Structure to hold the Gumbel parameters (for FSC).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_GumbelBlk {
    /// the unscaled Lambda value
    pub lambda: f64,
    pub c: f64,
    /// G is the total penalty for extension
    pub g: f64,
    /// avg(L) = a     y + b
    pub a: f64,
    /// var(L) = alpha y + beta
    pub alpha: f64,
    /// cov(L) = sigma y + tau
    pub sigma: f64,
    /// Ungapped a
    pub a_un: f64,
    /// Ungapped alpha
    pub alpha_un: f64,
    /// 2*G*(a_un - a)
    pub b: f64,
    /// 2*G*(alpha_un - alpha)
    pub beta: f64,
    /// 2*G*(alpha_un - Sigma)
    pub tau: f64,
    /// total length of database
    pub db_length: i64,
    /// flag indicate the values of gbp are prepared
    pub filled: Boolean,
}

/// Structures relating to scoring or the BlastScoreBlk
/// minimum allowed score (for one letter comparison).
pub const BLAST_SCORE_MIN: i32 = INT2_MIN;

/// maximum allowed score (for one letter comparison).
pub const BLAST_SCORE_MAX: i32 = INT2_MAX;

/// Holds score frequencies used in calculation
/// of Karlin-Altschul parameters for an ungapped search.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ScoreFreq {
    /// lowest allowed scores
    pub score_min: i32,
    /// highest allowed scores
    pub score_max: i32,
    /// lowest observed (actual) scores
    pub obs_min: i32,
    /// highest observed (actual) scores
    pub obs_max: i32,
    /// average score, must be negative for local alignment.
    pub score_avg: f64,
    /// arrays for frequency of given score
    pub sprob0: *mut f64,
    /// arrays for frequency of given score, shifted down by score_min.
    pub sprob: *mut f64,
}

/// Scoring matrix used in BLAST
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SBlastScoreMatrix {
    /// actual scoring matrix data, stored in row-major
    /// form
    pub data: *mut *mut i32,
    /// number of columns
    pub ncols: usize,
    /// number of rows
    pub nrows: usize,
    /// array of assumed matrix background frequencies -RMH-
    pub freqs: *mut f64,
    /// derived value of the matrix lambda -RMH-
    pub lambda: f64,
}

/// Scoring matrix data used in PSI-BLAST
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SPsiBlastScoreMatrix {
    /// position-specific score matrix
    pub pssm: *mut SBlastScoreMatrix,
    /// PSSM's frequency ratios, dimensions are
    /// specified in pssm data above
    pub freq_ratios: *mut *mut f64,
    /// Karlin-Altschul block associated with this
    /// PSSM
    pub kbp: *mut Blast_KarlinBlk,
}

/// Structure used for scoring calculations.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastScoreBlk {
    /// TRUE if alphabet_code is for a
    /// protein alphabet (e.g., ncbistdaa etc.), FALSE for nt. alphabets.
    pub protein_alphabet: Boolean,
    /// NCBI alphabet code.
    pub alphabet_code: u8,
    /// size of alphabet.
    pub alphabet_size: i16,
    /// numerical value of 1st letter.
    pub alphabet_start: i16,
    /// name of scoring matrix.
    pub name: *mut c_char,
    /// Comments about scoring matrix.
    pub comments: *mut ListNode,
    /// scoring matrix data
    pub matrix: *mut SBlastScoreMatrix,
    /// PSSM and associated data. If this
    /// is not NULL, then the BLAST search is
    /// position specific (i.e.: PSI-BLAST)
    pub psi_matrix: *mut SPsiBlastScoreMatrix,
    /// Score ungapped/gapped alignment only
    /// using the matrix parameters and
    /// with raw scores. Ignore
    /// penalty/reward and do not report
    /// Karlin-Altschul stats.  This is used
    /// by the rmblastn program. -RMH-
    pub matrix_only_scoring: Boolean,
    /// Use cross_match-like complexity
    /// adjustment on raw scores. -RMH-
    pub complexity_adjusted_scoring: Boolean,
    /// Min.  substitution scores
    pub loscore: i32,
    /// Max. substitution scores
    pub hiscore: i32,
    /// penalty for mismatch in blastn.
    pub penalty: i32,
    /// reward for match in blastn.
    pub reward: i32,
    /// multiplier for all cutoff and dropoff scores
    pub scale_factor: f64,
    /// If TRUE, matrix is read in, otherwise
    /// produce one from penalty and reward above. @todo should this be
    /// an allowed way of specifying the matrix to use?
    pub read_in_matrix: Boolean,
    /// score frequencies for scoring matrix.
    pub sfp: *mut *mut Blast_ScoreFreq,
    /// kbp & kbp_gap are ptrs that should be set to kbp_std, kbp_psi, etc.
    /// Karlin-Altschul parameters. Actually just a placeholder.
    pub kbp: *mut *mut Blast_KarlinBlk,
    /// K-A parameters for gapped alignments.  Actually just a placeholder.
    pub kbp_gap: *mut *mut Blast_KarlinBlk,
    /// Gumbel parameters for FSC.
    pub gbp: *mut Blast_GumbelBlk,
    /// Below are the Karlin-Altschul parameters for non-position based ('std')
    /// and position based ('psi') searches.
    /// K-A parameters for ungapped alignments
    pub kbp_std: *mut *mut Blast_KarlinBlk,
    /// Below are the Karlin-Altschul parameters for non-position based ('std')
    /// and position based ('psi') searches.
    /// K-A parameters for position-based alignments.
    pub kbp_psi: *mut *mut Blast_KarlinBlk,
    /// Below are the Karlin-Altschul parameters for non-position based ('std')
    /// and position based ('psi') searches.
    /// K-A parameters for std (not position-based) alignments
    pub kbp_gap_std: *mut *mut Blast_KarlinBlk,
    /// Below are the Karlin-Altschul parameters for non-position based ('std')
    /// and position based ('psi') searches.
    /// K-A parameters for psi alignments.
    pub kbp_gap_psi: *mut *mut Blast_KarlinBlk,
    /// Ideal values (for query with average database composition).
    pub kbp_ideal: *mut Blast_KarlinBlk,
    /// Used by sfp and kbp, how large are these
    pub number_of_contexts: i32,
    /// Array of ambiguous res. (e.g, 'X', 'N')
    pub ambiguous_res: *mut u8,
    /// size of array above. FIXME: not needed here?
    pub ambig_size: i16,
    /// How many occupied?
    pub ambig_occupy: i16,
    /// Score must be rounded down to nearest even score if odd.
    pub round_down: Boolean,
}

/// Scoring matrix data used for compressed protein alphabets
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SCompressedAlphabet {
    /// letters in the compressed alphabet
    pub compressed_alphabet_size: i32,
    /// score matrix
    pub matrix: *mut SBlastScoreMatrix,
    /// translation table (AA->compressed)
    pub compress_table: *mut u8,
}

/// Stores the letter frequency of a sequence or database.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ResFreq {
    /// indicates alphabet.
    pub alphabet_code: u8,
    /// letter probs, (possible) non-zero offset.
    pub prob: *mut f64,
    /// probs, zero offset.
    pub prob0: *mut f64,
}

// ===== src/algo/blast/core/blast_stat.c =====

/// maximum allowed range of BLAST scores.
pub const BLAST_SCORE_RANGE_MAX: i32 = BLAST_SCORE_MAX - BLAST_SCORE_MIN;

/// For more accuracy in the calculation of K, set K_SUMLIMIT to 0.00001.
/// For high speed in the calculation of K, use a K_SUMLIMIT of 0.001
/// Note:  statistical significance is often not greatly affected by the value
/// of K, so high accuracy is generally unwarranted.
/// K_SUMLIMIT_DEFAULT == sumlimit used in BlastKarlinLHtoK()
pub const BLAST_KARLIN_K_SUMLIMIT_DEFAULT: f64 = 0.0001;

/// LAMBDA_ACCURACY_DEFAULT == accuracy to which Lambda should be calc'd
pub const BLAST_KARLIN_LAMBDA_ACCURACY_DEFAULT: f64 = 1.0e-5;

/// LAMBDA_ITER_DEFAULT == no. of iterations in LambdaBis = ln(accuracy)/ln(2)
pub const BLAST_KARLIN_LAMBDA_ITER_DEFAULT: i32 = 17;

/// Initial guess for the value of Lambda in BlastKarlinLambdaNR
pub const BLAST_KARLIN_LAMBDA0_DEFAULT: f64 = 0.5;

/// upper limit on iterations for BlastKarlinLHtoK
pub const BLAST_KARLIN_K_ITER_MAX: i32 = 100;

/// Number of statistical parameters in each row of the precomputed tables.
/// originally 8, now 11 to support Spouge's FSC. see notes below
pub const BLAST_NUM_STAT_VALUES: i32 = 11;

/// Holds values (gap-opening, extension, etc.) for a matrix.
pub type array_of_8 = [f64; BLAST_NUM_STAT_VALUES as usize];

/// Used to temporarily store matrix values for retrieval.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct MatrixInfo {
    /// name of matrix (e.g., BLOSUM90).
    pub name: *mut c_char,
    /// The values (gap-opening, extension etc.).
    pub values: *mut array_of_8,
    /// Preferences for display.
    pub prefs: *mut i32,
    /// number of values (e.g., BLOSUM90_VALUES_MAX).
    pub max_number_values: i32,
}

/// How the statistical parameters for the matrices are stored:
/// -----------------------------------------------------------
/// They parameters are stored in a two-dimensional array double (i.e.,
/// doubles, which has as it's first dimensions the number of different
/// gap existence and extension combinations and as it's second dimension 8.
/// The eight different columns specify:
///
/// 1.) gap existence penalty (INT2_MAX denotes infinite).
/// 2.) gap extension penalty (INT2_MAX denotes infinite).
/// 3.) decline to align penalty (this field is ignored)
/// 4.) Lambda
/// 5.) K
/// 6.) H
/// 7.) alpha
/// 8.) beta
///
/// (Items 4-8 are explained in:
/// Altschul SF, Bundschuh R, Olsen R, Hwa T.
/// The estimation of statistical parameters for local alignment score distributions.
/// Nucleic Acids Res. 2001 Jan 15;29(2):351-61.).
///
/// N.B.: to support John Spouge's idea of FSC, the table is augmented with 3
/// more parameters:
///
/// 9.) C
/// 10.) alpha_v
/// 11.) sigma
///
/// where C is the prefactor to the p-value expression, alpha_v is the alpha parameter
/// for the variance of length correction:
/// var(L) = alpha_v * score + beta_v
/// in contrast, the original alpha is the alpha parameter for the mean of length correction:
/// avg(L) = alpha * score + beta.
/// and finally sigma is the alpha parameter for the covariance of length correction:
/// cov(L1, L2) = sigma * score + tau
/// Note: in Spouge's theory, beta, beta_v, and tau are dependent variables.
///
/// The values tabulated below are based on the following URL:
/// https://www.ncbi.nlm.nih.gov/CBBresearch/Spouge/html.ncbi/blast/index.html
///
/// Take BLOSUM45 (below) as an example.  Currently (5/17/02) there are
/// 14 different allowed combinations (specified by "#define BLOSUM45_VALUES_MAX 14").
/// The first row in the array "blosum45_values" has INT2_MAX (i.e., 32767) for gap
/// existence, extension, and decline-to-align penalties.  For all practical purposes
/// this value is large enough to be infinite, so the alignments will be ungapped.
/// BLAST may also use this value (INT2_MAX) as a signal to skip gapping, so a
/// different value should not be used if the intent is to have gapless extensions.
/// The next row is for the gap existence penalty 13 and the extension penalty 3.
/// The decline-to-align penalty is only supported in a few cases, so it is normally
/// set to INT2_MAX.
///
///
/// How to add a new matrix to blast_stat.c:
/// --------------------------------------
/// To add a new matrix to blast_stat.c it is necessary to complete
/// four steps.  As an example consider adding the matrix
/// called TESTMATRIX
///
/// 1.) add a define specifying how many different existence and extensions
/// penalties are allowed, so it would be necessary to add the line:
///
/// #define TESTMATRIX_VALUES_MAX 14
///
/// if 14 values were to be allowed.
///
/// 2.) add a two-dimensional array to contain the statistical parameters:
///
/// static array_of_8 testmatrix_values[TESTMATRIX_VALUES_MAX] ={ ...
///
/// 3.) add a "prefs" array that should hint about the "optimal"
/// gap existence and extension penalties:
///
/// static Int4 testmatrix_prefs[TESTMATRIX_VALUES_MAX] = {
/// BLAST_MATRIX_NOMINAL,
/// ...
/// };
///
/// 4.) Go to the function BlastLoadMatrixValues (in this file) and
/// add two lines before the return at the end of the function:
///
/// matrix_info = MatrixInfoNew("TESTMATRIX", testmatrix_values, testmatrix_prefs, TESTMATRIX_VALUES_MAX);
/// ListNodeAddPointer(&retval, 0, matrix_info);
/// Number of different combinations supported for BLOSUM45.
pub const BLOSUM45_VALUES_MAX: i32 = 14;

pub static blosum45_values: [array_of_8; BLOSUM45_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.2291, 0.0924, 0.2514, 0.9113, -5.7, 0.641318, 9.611060, 9.611060],
    [13.0, 3.0, INT2_MAX as f64, 0.207, 0.049, 0.14, 1.5, -22.0, 0.671128, 35.855900, 35.963900],
    [12.0, 3.0, INT2_MAX as f64, 0.199, 0.039, 0.11, 1.8, -34.0, 0.691530, 45.693600, 45.851700],
    [11.0, 3.0, INT2_MAX as f64, 0.190, 0.031, 0.095, 2.0, -38.0, 0.691181, 62.874100, 63.103700],
    [10.0, 3.0, INT2_MAX as f64, 0.179, 0.023, 0.075, 2.4, -51.0, 0.710529, 88.286800, 88.639100],
    [16.0, 2.0, INT2_MAX as f64, 0.210, 0.051, 0.14, 1.5, -24.0, 0.666680, 36.279800, 36.452400],
    [15.0, 2.0, INT2_MAX as f64, 0.203, 0.041, 0.12, 1.7, -31.0, 0.673871, 44.825700, 45.060400],
    [14.0, 2.0, INT2_MAX as f64, 0.195, 0.032, 0.10, 1.9, -36.0, 0.685753, 60.736200, 61.102300],
    [13.0, 2.0, INT2_MAX as f64, 0.185, 0.024, 0.084, 2.2, -45.0, 0.698480, 85.148100, 85.689400],
    [12.0, 2.0, INT2_MAX as f64, 0.171, 0.016, 0.061, 2.8, -65.0, 0.713429, 127.758000, 128.582000],
    [19.0, 1.0, INT2_MAX as f64, 0.205, 0.040, 0.11, 1.9, -43.0, 0.672302, 53.071400, 53.828200],
    [18.0, 1.0, INT2_MAX as f64, 0.198, 0.032, 0.10, 2.0, -43.0, 0.682580, 72.342400, 73.403900],
    [17.0, 1.0, INT2_MAX as f64, 0.189, 0.024, 0.079, 2.4, -57.0, 0.695035, 103.055000, 104.721000],
    [16.0, 1.0, INT2_MAX as f64, 0.176, 0.016, 0.063, 2.8, -67.0, 0.712966, 170.100000, 173.003000],
];

pub static blosum45_prefs: [i32; BLOSUM45_VALUES_MAX as usize] = [
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL
];

/// Number of different combinations supported for BLOSUM50.
pub const BLOSUM50_VALUES_MAX: i32 = 16;

pub static blosum50_values: [array_of_8; BLOSUM50_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.2318, 0.112, 0.3362, 0.6895, -4.0, 0.609639, 5.388310, 5.388310],
    [13.0, 3.0, INT2_MAX as f64, 0.212, 0.063, 0.19, 1.1, -16.0, 0.639287, 18.113800, 18.202800],
    [12.0, 3.0, INT2_MAX as f64, 0.206, 0.055, 0.17, 1.2, -18.0, 0.644715, 22.654600, 22.777700],
    [11.0, 3.0, INT2_MAX as f64, 0.197, 0.042, 0.14, 1.4, -25.0, 0.656327, 29.861100, 30.045700],
    [10.0, 3.0, INT2_MAX as f64, 0.186, 0.031, 0.11, 1.7, -34.0, 0.671150, 42.393800, 42.674000],
    [9.0, 3.0, INT2_MAX as f64, 0.172, 0.022, 0.082, 2.1, -48.0, 0.694326, 66.069600, 66.516400],
    [16.0, 2.0, INT2_MAX as f64, 0.215, 0.066, 0.20, 1.05, -15.0, 0.633899, 17.951800, 18.092100],
    [15.0, 2.0, INT2_MAX as f64, 0.210, 0.058, 0.17, 1.2, -20.0, 0.641985, 21.940100, 22.141800],
    [14.0, 2.0, INT2_MAX as f64, 0.202, 0.045, 0.14, 1.4, -27.0, 0.650682, 28.681200, 28.961900],
    [13.0, 2.0, INT2_MAX as f64, 0.193, 0.035, 0.12, 1.6, -32.0, 0.660984, 42.059500, 42.471600],
    [12.0, 2.0, INT2_MAX as f64, 0.181, 0.025, 0.095, 1.9, -41.0, 0.678090, 63.747600, 64.397300],
    [19.0, 1.0, INT2_MAX as f64, 0.212, 0.057, 0.18, 1.2, -21.0, 0.635714, 26.311200, 26.923300],
    [18.0, 1.0, INT2_MAX as f64, 0.207, 0.050, 0.15, 1.4, -28.0, 0.643523, 34.903700, 35.734800],
    [17.0, 1.0, INT2_MAX as f64, 0.198, 0.037, 0.12, 1.6, -33.0, 0.654504, 48.895800, 50.148600],
    [16.0, 1.0, INT2_MAX as f64, 0.186, 0.025, 0.10, 1.9, -42.0, 0.667750, 76.469100, 78.443000],
    [15.0, 1.0, INT2_MAX as f64, 0.171, 0.015, 0.063, 2.7, -76.0, 0.694575, 140.053000, 144.160000],
];

pub static blosum50_prefs: [i32; BLOSUM50_VALUES_MAX as usize] = [
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL
];

/// Number of different combinations supported for BLOSUM62.
pub const BLOSUM62_VALUES_MAX: i32 = 12;

pub static blosum62_values: [array_of_8; BLOSUM62_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.3176, 0.134, 0.4012, 0.7916, -3.2, 0.623757, 4.964660, 4.964660],
    [11.0, 2.0, INT2_MAX as f64, 0.297, 0.082, 0.27, 1.1, -10.0, 0.641766, 12.673800, 12.757600],
    [10.0, 2.0, INT2_MAX as f64, 0.291, 0.075, 0.23, 1.3, -15.0, 0.649362, 16.474000, 16.602600],
    [9.0, 2.0, INT2_MAX as f64, 0.279, 0.058, 0.19, 1.5, -19.0, 0.659245, 22.751900, 22.950000],
    [8.0, 2.0, INT2_MAX as f64, 0.264, 0.045, 0.15, 1.8, -26.0, 0.672692, 35.483800, 35.821300],
    [7.0, 2.0, INT2_MAX as f64, 0.239, 0.027, 0.10, 2.5, -46.0, 0.702056, 61.238300, 61.886000],
    [6.0, 2.0, INT2_MAX as f64, 0.201, 0.012, 0.061, 3.3, -58.0, 0.740802, 140.417000, 141.882000],
    [13.0, 1.0, INT2_MAX as f64, 0.292, 0.071, 0.23, 1.2, -11.0, 0.647715, 19.506300, 19.893100],
    [12.0, 1.0, INT2_MAX as f64, 0.283, 0.059, 0.19, 1.5, -19.0, 0.656391, 27.856200, 28.469900],
    [11.0, 1.0, INT2_MAX as f64, 0.267, 0.041, 0.14, 1.9, -30.0, 0.669720, 42.602800, 43.636200],
    [10.0, 1.0, INT2_MAX as f64, 0.243, 0.024, 0.10, 2.5, -44.0, 0.693267, 83.178700, 85.065600],
    [9.0, 1.0, INT2_MAX as f64, 0.206, 0.010, 0.052, 4.0, -87.0, 0.731887, 210.333000, 214.842000],
];

pub static blosum62_prefs: [i32; BLOSUM62_VALUES_MAX as usize] = [
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_BEST,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
];

/// Number of different combinations supported for BLOSUM80.
pub const BLOSUM80_VALUES_MAX: i32 = 10;

pub static blosum80_values: [array_of_8; BLOSUM80_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.3430, 0.177, 0.6568, 0.5222, -1.6, 0.564057, 1.918130, 1.918130],
    [25.0, 2.0, INT2_MAX as f64, 0.342, 0.17, 0.66, 0.52, -1.6, 0.563956, 1.731000, 1.731300],
    [13.0, 2.0, INT2_MAX as f64, 0.336, 0.15, 0.57, 0.59, -3.0, 0.570979, 2.673470, 2.692300],
    [9.0, 2.0, INT2_MAX as f64, 0.319, 0.11, 0.42, 0.76, -6.0, 0.587837, 5.576090, 5.667860],
    [8.0, 2.0, INT2_MAX as f64, 0.308, 0.090, 0.35, 0.89, -9.0, 0.597556, 7.536950, 7.686230],
    [7.0, 2.0, INT2_MAX as f64, 0.293, 0.070, 0.27, 1.1, -14.0, 0.615254, 11.586600, 11.840400],
    [6.0, 2.0, INT2_MAX as f64, 0.268, 0.045, 0.19, 1.4, -19.0, 0.644054, 19.958100, 20.441200],
    [11.0, 1.0, INT2_MAX as f64, 0.314, 0.095, 0.35, 0.90, -9.0, 0.590702, 8.808610, 9.223320],
    [10.0, 1.0, INT2_MAX as f64, 0.299, 0.071, 0.27, 1.1, -14.0, 0.609620, 13.833800, 14.533400],
    [9.0, 1.0, INT2_MAX as f64, 0.279, 0.048, 0.20, 1.4, -19.0, 0.623800, 24.252000, 25.490400],
];

pub static blosum80_prefs: [i32; BLOSUM80_VALUES_MAX as usize] = [
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_BEST,
    BLAST_MATRIX_NOMINAL
];

/// Number of different combinations supported for BLOSUM90.
pub const BLOSUM90_VALUES_MAX: i32 = 8;

pub static blosum90_values: [array_of_8; BLOSUM90_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.3346, 0.190, 0.7547, 0.4434, -1.4 , 0.544178, 1.377760, 1.377760],
    [9.0, 2.0, INT2_MAX as f64, 0.310, 0.12, 0.46, 0.67, -6.0 , 0.570267, 4.232290, 4.334170],
    [8.0, 2.0, INT2_MAX as f64, 0.300, 0.099, 0.39, 0.76, -7.0, 0.581580, 5.797020, 5.961420],
    [7.0, 2.0, INT2_MAX as f64, 0.283, 0.072, 0.30, 0.93, -11.0, 0.600024, 9.040880, 9.321600],
    [6.0, 2.0, INT2_MAX as f64, 0.259, 0.048, 0.22, 1.2, -16.0, 0.629344, 16.024400, 16.531600],
    [11.0, 1.0, INT2_MAX as f64, 0.302, 0.093, 0.39, 0.78, -8.0, 0.576919, 7.143250, 7.619190],
    [10.0, 1.0, INT2_MAX as f64, 0.290, 0.075, 0.28, 1.04, -15.0, 0.591366, 11.483900, 12.269800],
    [9.0, 1.0, INT2_MAX as f64, 0.265, 0.044, 0.20, 1.3, -19.0, 0.613013, 21.408300, 22.840900],
];

pub static blosum90_prefs: [i32; BLOSUM90_VALUES_MAX as usize] = [
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_NOMINAL,
   BLAST_MATRIX_BEST,
   BLAST_MATRIX_NOMINAL
];

/// Number of different combinations supported for PAM250.
pub const PAM250_VALUES_MAX: i32 = 16;

pub static pam250_values: [array_of_8; PAM250_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.2252, 0.0868, 0.2223, 0.98, -5.0, 0.660059, 11.754300, 11.754300],
    [15.0, 3.0, INT2_MAX as f64, 0.205, 0.049, 0.13, 1.6, -23.0, 0.687656, 34.578400, 34.928000],
    [14.0, 3.0, INT2_MAX as f64, 0.200, 0.043, 0.12, 1.7, -26.0, 0.689768, 43.353000, 43.443800],
    [13.0, 3.0, INT2_MAX as f64, 0.194, 0.036, 0.10, 1.9, -31.0, 0.697431, 50.948500, 51.081700],
    [12.0, 3.0, INT2_MAX as f64, 0.186, 0.029, 0.085, 2.2, -41.0, 0.704565, 69.606500, 69.793600],
    [11.0, 3.0, INT2_MAX as f64, 0.174, 0.020, 0.070, 2.5, -48.0, 0.722438, 98.653500, 98.927100],
    [17.0, 2.0, INT2_MAX as f64, 0.204, 0.047, 0.12, 1.7, -28.0, 0.684799, 41.583800, 41.735800],
    [16.0, 2.0, INT2_MAX as f64, 0.198, 0.038, 0.11, 1.8, -29.0, 0.691098, 51.635200, 51.843900],
    [15.0, 2.0, INT2_MAX as f64, 0.191, 0.031, 0.087, 2.2, -44.0, 0.699051, 67.256700, 67.558500],
    [14.0, 2.0, INT2_MAX as f64, 0.182, 0.024, 0.073, 2.5, -53.0, 0.714103, 96.315100, 96.756800],
    [13.0, 2.0, INT2_MAX as f64, 0.171, 0.017, 0.059, 2.9, -64.0, 0.728738, 135.653000, 136.339000],
    [21.0, 1.0, INT2_MAX as f64, 0.205, 0.045, 0.11, 1.8, -34.0, 0.683265, 48.728200, 49.218800],
    [20.0, 1.0, INT2_MAX as f64, 0.199, 0.037, 0.10, 1.9, -35.0, 0.689380, 60.832000, 61.514100],
    [19.0, 1.0, INT2_MAX as f64, 0.192, 0.029, 0.083, 2.3, -52.0, 0.696344, 84.019700, 84.985600],
    [18.0, 1.0, INT2_MAX as f64, 0.183, 0.021, 0.070, 2.6, -60.0, 0.710525, 113.829000, 115.184000],
    [17.0, 1.0, INT2_MAX as f64, 0.171, 0.014, 0.052, 3.3, -86.0, 0.727000, 175.071000, 177.196000],
];

pub static pam250_prefs: [i32; PAM250_VALUES_MAX as usize] = [
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL
];

/// Number of different combinations supported for PAM30.
pub const PAM30_VALUES_MAX: i32 = 11;

pub static pam30_values: [array_of_8; PAM30_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.3400, 0.283, 1.754, 0.1938, -0.3, 0.436164, 0.161818, 0.161818],
    [7.0, 2.0, INT2_MAX as f64, 0.305, 0.15, 0.87, 0.35, -3.0, 0.479087, 1.014010, 1.162730],
    [6.0, 2.0, INT2_MAX as f64, 0.287, 0.11, 0.68, 0.42, -4.0, 0.499980, 1.688060, 1.951430],
    [5.0, 2.0, INT2_MAX as f64, 0.264, 0.079, 0.45, 0.59, -7.0, 0.533009, 3.377010, 3.871950],
    [10.0, 1.0, INT2_MAX as f64, 0.309, 0.15, 0.88, 0.35, -3.0, 0.474741, 1.372050, 1.788770],
    [9.0, 1.0, INT2_MAX as f64, 0.294, 0.11, 0.61, 0.48, -6.0, 0.492716, 2.463920, 3.186150],
    [8.0, 1.0, INT2_MAX as f64, 0.270, 0.072, 0.40, 0.68, -10.0, 0.521286, 5.368130, 6.763480],
    [15.0, 3.0, INT2_MAX as f64, 0.339, 0.28, 1.70, 0.20, -0.5, 0.437688, 0.157089, 0.155299],
    [14.0, 2.0, INT2_MAX as f64, 0.337, 0.27, 1.62, 0.21, -0.8, 0.440010, 0.206970, 0.198524],
    [14.0, 1.0, INT2_MAX as f64, 0.333, 0.27, 1.43, 0.23, -1.4, 0.444817, 0.436301, 0.361947],
    [13.0, 3.0, INT2_MAX as f64, 0.338, 0.27, 1.69, 0.20, -0.5, 0.439086, 0.178973, 0.175436],
];

pub static pam30_prefs: [i32; PAM30_VALUES_MAX as usize] = [
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
];

/// Number of different combinations supported for PAM70.
pub const PAM70_VALUES_MAX: i32 = 9;

pub static pam70_values: [array_of_8; PAM70_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.3345, 0.229, 1.029, 0.3250,   -0.7, 0.511296, 0.633439, 0.633439],
    [8.0, 2.0, INT2_MAX as f64, 0.301, 0.12, 0.54, 0.56, -5.0, 0.549019, 2.881650, 3.025710],
    [7.0, 2.0, INT2_MAX as f64, 0.286, 0.093, 0.43, 0.67, -7.0, 0.565659, 4.534540, 4.785780],
    [6.0, 2.0, INT2_MAX as f64, 0.264, 0.064, 0.29, 0.90, -12.0, 0.596330, 7.942630, 8.402720],
    [11.0, 1.0, INT2_MAX as f64, 0.305, 0.12, 0.52, 0.59, -6.0, 0.543514, 3.681400, 4.108020],
    [10.0, 1.0, INT2_MAX as f64, 0.291, 0.091, 0.41, 0.71, -9.0, 0.560723, 6.002970, 6.716570],
    [9.0, 1.0, INT2_MAX as f64, 0.270, 0.060, 0.28, 0.97, -14.0, 0.585186, 11.360800, 12.636700],
    [11.0, 2.0, INT2_MAX as f64, 0.323, 0.186, 0.80, 1.32, -27.0, 0.524062, 1.321301, 1.281671],
    [12.0, 3.0, INT2_MAX as f64, 0.330, 0.219, 0.93, 0.82, -16.0, 0.516845, 0.818768, 0.811240],
];

pub static pam70_prefs: [i32; PAM70_VALUES_MAX as usize] = [
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_BEST,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL,
BLAST_MATRIX_NOMINAL
];

pub const PROT_IDENTITY_VALUES_MAX: i32 = 2;

pub static prot_idenity_values: [array_of_8; PROT_IDENTITY_VALUES_MAX as usize] = [
    [INT2_MAX as f64, INT2_MAX as f64, INT2_MAX as f64, 0.28768, 0.282, 1.69, 0.1703, -0.3, 0.43828, 0.16804, 0.16804],
    [15.0, 2.0, INT2_MAX as f64, 0.2835, 0.255, 1.49, 0.19, -1.0, 0.44502, 0.24613, 0.22743]
];

pub static prot_identity_prefs: [i32; PROT_IDENTITY_VALUES_MAX as usize] = [
    BLAST_MATRIX_NOMINAL,
    BLAST_MATRIX_BEST
];

/// Karlin-Altschul parameter values for substitution scores 1 and -5.
pub static blastn_values_1_5: [array_of_8; 2] = [
    [ 0.0, 0.0, 1.39, 0.747, 1.38, 1.00,  0.0, 100.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 3.0, 3.0, 1.39, 0.747, 1.38, 1.00,  0.0, 100.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 1 and -4.
pub static blastn_values_1_4: [array_of_8; 5] = [
    [ 0.0, 0.0, 1.383, 0.738, 1.36, 1.02,  0.0, 100.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 2.0,  1.36,  0.67,  1.2,  1.1,  0.0,  98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 2.0,  1.26,  0.43, 0.90,  1.4, -1.0,  91.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 1.0,  1.35,  0.61,  1.1,  1.2, -1.0,  98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 1.0,  1.22,  0.35, 0.72,  1.7, -3.0,  88.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 2 and -7.
/// These parameters can only be applied to even scores. Any odd score must be
/// rounded down to the nearest even number before calculating the e-value.
pub static blastn_values_2_7: [array_of_8; 5] = [
    [ 0.0, 0.0,  0.69, 0.73, 1.34, 0.515,  0.0, 100.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 4.0,  0.68, 0.67,  1.2,  0.55,  0.0,  99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 4.0,  0.63, 0.43, 0.90,   0.7, -1.0,  91.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 2.0, 0.675, 0.62,  1.1,   0.6, -1.0,  98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 2.0,  0.61, 0.35, 0.72,   1.7, -3.0,  88.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 1 and -3.
pub static blastn_values_1_3: [array_of_8; 6] = [
    [ 0.0, 0.0, 1.374, 0.711, 1.31, 1.05,  0.0, 100.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 2.0,  1.37,  0.70,  1.2,  1.1,  0.0,  99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 2.0,  1.35,  0.64,  1.1,  1.2, -1.0,  98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 2.0,  1.25,  0.42, 0.83,  1.5, -2.0,  91.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 1.0,  1.34,  0.60,  1.1,  1.2, -1.0,  97.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 1.0,  1.21,  0.34, 0.71,  1.7, -2.0,  88.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 2 and -5.
/// These parameters can only be applied to even scores. Any odd score must be
/// rounded down to the nearest even number before calculating the e-value.
pub static blastn_values_2_5: [array_of_8; 5] = [
    [ 0.0, 0.0, 0.675, 0.65,  1.1,  0.6, -1.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 4.0,  0.67, 0.59,  1.1,  0.6, -1.0, 98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 4.0,  0.62, 0.39, 0.78,  0.8, -2.0, 91.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 2.0,  0.67, 0.61,  1.0, 0.65, -2.0, 98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 2.0,  0.56, 0.32, 0.59, 0.95, -4.0, 82.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 1 and -2.
pub static blastn_values_1_2: [array_of_8; 7] = [
    [ 0.0, 0.0, 1.28, 0.46, 0.85, 1.5, -2.0, 96.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 2.0, 1.33, 0.62,  1.1, 1.2,  0.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 2.0, 1.30, 0.52, 0.93, 1.4, -2.0, 97.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 2.0, 1.19, 0.34, 0.66, 1.8, -3.0, 89.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 3.0, 1.0, 1.32, 0.57,  1.0, 1.3, -1.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 1.0, 1.29, 0.49, 0.92, 1.4, -1.0, 96.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0, 1.0, 1.14, 0.26, 0.52, 2.2, -5.0, 85.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 2 and -3.
/// These parameters can only be applied to even scores. Any odd score must be
/// rounded down to the nearest even number before calculating the e-value.
pub static blastn_values_2_3: [array_of_8; 9] = [
    [ 0.0, 0.0,  0.55, 0.21, 0.46,  1.2, -5.0, 87.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 4.0,  0.63, 0.42, 0.84, 0.75, -2.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 4.0, 0.615, 0.37, 0.72, 0.85, -3.0, 97.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0, 4.0,  0.55, 0.21, 0.46,  1.2, -5.0, 87.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 3.0, 3.0, 0.615, 0.37, 0.68,  0.9, -3.0, 97.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 6.0, 2.0,  0.63, 0.42, 0.84, 0.75, -2.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 5.0, 2.0, 0.625, 0.41, 0.78,  0.8, -2.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 2.0,  0.61, 0.35, 0.68,  0.9, -3.0, 96.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0, 2.0, 0.515, 0.14, 0.33, 1.55, -9.0, 81.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 3 and -4.
pub static blastn_values_3_4: [array_of_8; 6] = [
    [ 6.0, 3.0, 0.389, 0.25, 0.56, 0.7, -5.0, 95.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 5.0, 3.0, 0.375, 0.21, 0.47, 0.8, -6.0, 92.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 3.0, 0.351, 0.14, 0.35, 1.0, -9.0, 86.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 6.0, 2.0, 0.362, 0.16, 0.45, 0.8, -4.0, 88.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 5.0, 2.0, 0.330, 0.092, 0.28, 1.2, -13.0, 81.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 2.0, 0.281, 0.046, 0.16, 1.8, -23.0, 69.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 4 and -5.
pub static blastn_values_4_5: [array_of_8; 5] = [
    [ 0.0, 0.0, 0.22, 0.061, 0.22, 1.0, -15.0, 74.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 6.0, 5.0, 0.28,  0.21, 0.47, 0.6 , -7.0, 93.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 5.0, 5.0, 0.27,  0.17, 0.39, 0.7,  -9.0, 90.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0, 5.0, 0.25,  0.10, 0.31, 0.8, -10.0, 83.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 3.0, 5.0, 0.23, 0.065, 0.25, 0.9, -11.0, 76.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 1 and -1.
pub static blastn_values_1_1: [array_of_8; 7] = [
    [ 3.0,  2.0, 1.09,  0.31, 0.55, 2.0,  -2.0, 99.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0,  2.0, 1.07,  0.27, 0.49, 2.2,  -3.0, 97.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 1.0,  2.0, 1.02,  0.21, 0.36, 2.8,  -6.0, 92.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 0.0,  2.0, 0.80, 0.064, 0.17, 4.8, -16.0, 72.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 4.0,  1.0, 1.08,  0.28, 0.54, 2.0,  -2.0, 98.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 3.0,  1.0, 1.06,  0.25, 0.46, 2.3,  -4.0, 96.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [ 2.0,  1.0, 0.99,  0.17, 0.30, 3.3, -10.0, 90.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 3 and -2.
pub static blastn_values_3_2: [array_of_8; 1] = [
    [  5.0,  5.0, 0.208, 0.030, 0.072, 2.9, -47.0, 77.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Karlin-Altschul parameter values for substitution scores 5 and -4.
pub static blastn_values_5_4: [array_of_8; 2] = [
    [ 10.0, 6.0, 0.163, 0.068, 0.16, 1.0, -19.0, 85.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
],
    [  8.0, 6.0, 0.146, 0.039, 0.11, 1.3, -29.0, 76.0, /* C zero-fills the rest */
    0.0, 0.0, 0.0,
]
];

/// Records probability of letter appearing in sequence.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BLAST_LetterProb {
    /// residue
    pub ch: c_char,
    /// probability of residue.
    pub p: f64,
}

/// amino acid background frequencies from Robinson and Robinson
pub static Robinson_prob: [BLAST_LetterProb; 20] = [
      BLAST_LetterProb { ch: b'A' as c_char, p: 78.05 },
      BLAST_LetterProb { ch: b'C' as c_char, p: 19.25 },
      BLAST_LetterProb { ch: b'D' as c_char, p: 53.64 },
      BLAST_LetterProb { ch: b'E' as c_char, p: 62.95 },
      BLAST_LetterProb { ch: b'F' as c_char, p: 38.56 },
      BLAST_LetterProb { ch: b'G' as c_char, p: 73.77 },
      BLAST_LetterProb { ch: b'H' as c_char, p: 21.99 },
      BLAST_LetterProb { ch: b'I' as c_char, p: 51.42 },
      BLAST_LetterProb { ch: b'K' as c_char, p: 57.44 },
      BLAST_LetterProb { ch: b'L' as c_char, p: 90.19 },
      BLAST_LetterProb { ch: b'M' as c_char, p: 22.43 },
      BLAST_LetterProb { ch: b'N' as c_char, p: 44.87 },
      BLAST_LetterProb { ch: b'P' as c_char, p: 52.03 },
      BLAST_LetterProb { ch: b'Q' as c_char, p: 42.64 },
      BLAST_LetterProb { ch: b'R' as c_char, p: 51.29 },
      BLAST_LetterProb { ch: b'S' as c_char, p: 71.20 },
      BLAST_LetterProb { ch: b'T' as c_char, p: 58.41 },
      BLAST_LetterProb { ch: b'V' as c_char, p: 64.41 },
      BLAST_LetterProb { ch: b'W' as c_char, p: 13.30 },
      BLAST_LetterProb { ch: b'Y' as c_char, p: 32.16 }
   ];

pub static nt_prob: [BLAST_LetterProb; 4] = [
      BLAST_LetterProb { ch: b'A' as c_char, p: 25.00 },
      BLAST_LetterProb { ch: b'C' as c_char, p: 25.00 },
      BLAST_LetterProb { ch: b'G' as c_char, p: 25.00 },
      BLAST_LetterProb { ch: b'T' as c_char, p: 25.00 }
   ];

/// Intermediate structure to store the composition of a sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ResComp {
    /// indicates alphabet.
    pub alphabet_code: u8,
    /// store composition of a string.
    pub comp: *mut i32,
    /// Same array as above, starts at zero.
    pub comp0: *mut i32,
}

pub const BUF_SZ_1024: i32 = 1024;

pub const BUF_SZ_2048: i32 = 2048;

/// Internal data structure used by Romberg integration callbacks.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SRombergCbackArgs {
    /// number of HSPs
    pub num_hsps: i32,
    /// number of HSPs minus 2
    pub num_hsps_minus_2: i32,
    /// Nat log of r**(r-2)/((r-1)! (r-2)!)
    pub adj1: f64,
    /// adj1 - score
    pub adj2: f64,
    /// score divided by number of HSPs.
    pub sdvir: f64,
    /// convergence criteria for Romberg integration.
    pub epsilon: f64,
}

/// 2-D array mapping compressed letters to sets
/// of ordinary protein letters
pub type CompressedReverseLookup = [[i8; (BLASTAA_SIZE+1) as usize]; (BLASTAA_SIZE+1) as usize];

/// 23-to-10 letter compressed alphabet. Based on SE-V(10)
pub const s_alphabet10: *const c_char = c"IJLMV AST BDENZ KQR G FY P H C W".as_ptr();

/// 23-to-15 letter compressed alphabet. Based on SE_B(14)
pub const s_alphabet15: *const c_char = c"ST IJV LM KR EQZ A G BD P N F Y H C W".as_ptr();
