//! Port of `include/algo/blast/core/blast_stat.h` and `src/algo/blast/core/blast_stat.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long, c_void};
use core::ptr::{null, null_mut};
use libc::{calloc, getenv, isalpha, isdigit, isspace, malloc, memcpy, memset, snprintf, sscanf, strcasecmp, strchr, strcpy, strdup, strlen, strstr, strtok, toupper};
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SEQ_CODE, BLASTAA_SIZE, BLASTNA_SEQ_CODE, BLASTNA_SIZE, BLASTNA_TO_NCBI4NA, IUPACNA_TO_BLASTNA, IUPACNA_TO_NCBI4NA, NCBI4NA_SEQ_CODE};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevError, eBlastSevWarning, kBlastErrMsg_CantCalculateUngappedKAParams, kBlastMessageNoContext};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_query_is_pssm, blast_query_is_translated, eBlastTypeBlastx, eBlastTypeRpsTblastn, eBlastTypeTblastx};
use crate::algo::blast::core::blast_psi_priv::{_psi_allocate_matrix, _psi_deallocate_matrix};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo};
use crate::algo::blast::core::boost_erf::erf_c;
use crate::algo::blast::core::matrix_freq_ratios::{SFreqRatios, _psi_matrix_frequency_ratios_free, _psi_matrix_frequency_ratios_new};
use crate::algo::blast::core::ncbi_math::{blast_expm1, blast_gcd, blast_ln_factorial, blast_ln_gamma_int, blast_log1p, blast_nint, blast_powi, blast_romberg_integrate};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, INT2_MIN, INT4_MAX, INT4_MIN, ListNode, MAX, NULLB, TRUE, blast_mem_dup, list_node_add_pointer, list_node_copy_str, list_node_free, list_node_free_data};
use crate::c_compat::{HUGE_VAL, exp, fclose, fgets, fmuladd, fopen, log, post_dec, post_inc, pre_inc};
use crate::util::tables::raw_scoremat::{SNCBIPackedScoreMatrix, ncbism_get_score, ncbism_get_standard_matrix};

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

/// Deallocates SBlastScoreMatrix structure
/// @param matrix structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn s_blast_score_matrix_free(
    mut matrix: *mut SBlastScoreMatrix,
) -> *mut SBlastScoreMatrix {
    if matrix.is_null() {
        return null_mut();
    }

    if !(*matrix).data.is_null() {
        (*matrix).data = _psi_deallocate_matrix((*matrix).data.cast(), (*matrix).ncols as u32).cast();
    }

    /* Deallocate the matrix frequencies which is used by the
     * nucleotide custom matrix reader. -RMH-
     */
    if !(*matrix).freqs.is_null() {
        sfree!((*matrix).freqs);
    }

    sfree!(matrix);
    null_mut()
}

/// Allocates a new SBlastScoreMatrix structure of the specified dimensions.
/// @param ncols number of columns [in]
/// @param nrows number of rows [in]
/// @return NULL in case of memory allocation failure, else new
/// SBlastScoreMatrix structure
pub unsafe extern "C" fn s_blast_score_matrix_new(ncols: usize, nrows: usize) -> *mut SBlastScoreMatrix {
    let mut retval: *mut SBlastScoreMatrix = null_mut();

    retval = calloc(1, size_of::<SBlastScoreMatrix>()).cast();
    if retval.is_null() {
        return s_blast_score_matrix_free(retval);
    }

    (*retval).data = _psi_allocate_matrix(ncols as u32, nrows as u32, size_of::<i32>() as u32).cast();
    if (*retval).data.is_null() {
        return s_blast_score_matrix_free(retval);
    }

    /* Allocate additional attributes for use with custom
     * nucleotide matrices. -RMH-
     */
    (*retval).freqs = calloc(ncols, size_of::<f64>()).cast();
    (*retval).lambda = 0.0;

    (*retval).ncols = ncols;
    (*retval).nrows = nrows;
    retval
}

/// Deallocates a SPsiBlastScoreMatrix structure.
/// @param matrix structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn s_psi_blast_score_matrix_free(
    mut matrix: *mut SPsiBlastScoreMatrix,
) -> *mut SPsiBlastScoreMatrix {
    if matrix.is_null() {
        return null_mut();
    }

    if !(*matrix).freq_ratios.is_null() {
        (*matrix).freq_ratios =
            _psi_deallocate_matrix((*matrix).freq_ratios.cast(), (*(*matrix).pssm).ncols as u32).cast();
    }

    (*matrix).pssm = s_blast_score_matrix_free((*matrix).pssm);
    (*matrix).kbp = blast_karlin_blk_free((*matrix).kbp);
    sfree!(matrix);
    null_mut()
}

/// Allocates a new SPsiBlastScoreMatrix structure of dimensions ncols by
/// BLASTAA_SIZE.
/// @param ncols number of columns (i.e.: query length) [in]
/// @return NULL in case of memory allocation failure, else new
/// SPsiBlastScoreMatrix structure
pub unsafe extern "C" fn s_psi_blast_score_matrix_new(ncols: usize) -> *mut SPsiBlastScoreMatrix {
    let mut retval: *mut SPsiBlastScoreMatrix = null_mut();

    retval = calloc(1, size_of::<SPsiBlastScoreMatrix>()).cast();
    if retval.is_null() {
        return s_psi_blast_score_matrix_free(retval);
    }

    (*retval).pssm = s_blast_score_matrix_new(ncols, BLASTAA_SIZE as usize);

    if (*retval).pssm.is_null() {
        return s_psi_blast_score_matrix_free(retval);
    }

    (*retval).freq_ratios =
        _psi_allocate_matrix(ncols as u32, BLASTAA_SIZE as u32, size_of::<f64>() as u32).cast();
    if (*retval).freq_ratios.is_null() {
        return s_psi_blast_score_matrix_free(retval);
    }

    (*retval).kbp = blast_karlin_blk_new();
    if (*retval).kbp.is_null() {
        return s_psi_blast_score_matrix_free(retval);
    }

    retval
}

/// allocate space for gumbel block
pub unsafe extern "C" fn s_blast_gumbel_blk_new() -> *mut Blast_GumbelBlk {
    calloc(1, size_of::<Blast_GumbelBlk>()).cast()
}

/// free space for gumbel blcok
pub unsafe extern "C" fn s_blast_gumbel_blk_free(mut gbp: *mut Blast_GumbelBlk) -> *mut Blast_GumbelBlk {
    if gbp.is_null() {
        return null_mut();
    }
    sfree!(gbp);
    null_mut()
}

/// Check that score blk is valid, returns zero if it is.
/// @param sbp ScoreBlk to check [in]
/// @return zero if valid
pub unsafe extern "C" fn blast_score_blk_check(sbp: *mut BlastScoreBlk) -> i32 {
    let mut index: i32 = 0;
    let mut found: Boolean = FALSE;

    if sbp.is_null() {
        return -1;
    }

    if (*sbp).kbp.is_null() || (*sbp).sfp.is_null() {
        return 1;
    }

    index = 0;
    while index < (*sbp).number_of_contexts {
        if !(*(*sbp).kbp.offset(index as isize)).is_null() || !(*(*sbp).sfp.offset(index as isize)).is_null()
        {
            found = TRUE;
            break;
        }
        index += 1;
    }

    if found != 0 {
        return 0;
    } else {
        return 1;
    }
}

/// Allocates memory for the BlastScoreBlk*.
pub unsafe extern "C" fn blast_score_blk_new(alphabet: u8, number_of_contexts: i32) -> *mut BlastScoreBlk {
    let mut sbp: *mut BlastScoreBlk;
    let mut use_old_fsc: *mut c_char;

    sbp = calloc(1, size_of::<BlastScoreBlk>()).cast();

    if sbp.is_null() {
        return null_mut();
    }

    (*sbp).alphabet_code = alphabet;
    if alphabet as i32 != BLASTNA_SEQ_CODE {
        (*sbp).alphabet_size = BLASTAA_SIZE as i16;
    } else {
        (*sbp).alphabet_size = BLASTNA_SIZE as i16;
    }

    /* set the alphabet type (protein or not). */
    match alphabet as i32 {
        BLASTAA_SEQ_CODE => {
            (*sbp).protein_alphabet = TRUE;
        }
        BLASTNA_SEQ_CODE => {
            (*sbp).protein_alphabet = FALSE;
        }
        _ => {}
    }

    (*sbp).matrix = s_blast_score_matrix_new((*sbp).alphabet_size as usize, (*sbp).alphabet_size as usize);
    if (*sbp).matrix.is_null() {
        return blast_score_blk_free(sbp);
    }
    (*sbp).scale_factor = 1.0;

    /* FSCOLD: to switch back to original FSC, comment out the following line */
    use_old_fsc = getenv(c"OLD_FSC".as_ptr());
    if use_old_fsc.is_null() {
        (*sbp).gbp = s_blast_gumbel_blk_new();
    }

    (*sbp).number_of_contexts = number_of_contexts;
    (*sbp).sfp = calloc((*sbp).number_of_contexts as usize, size_of::<*mut Blast_ScoreFreq>()).cast();
    (*sbp).kbp_std = calloc((*sbp).number_of_contexts as usize, size_of::<*mut Blast_KarlinBlk>()).cast();
    (*sbp).kbp_gap_std = calloc((*sbp).number_of_contexts as usize, size_of::<*mut Blast_KarlinBlk>()).cast();
    (*sbp).kbp_psi = calloc((*sbp).number_of_contexts as usize, size_of::<*mut Blast_KarlinBlk>()).cast();
    (*sbp).kbp_gap_psi = calloc((*sbp).number_of_contexts as usize, size_of::<*mut Blast_KarlinBlk>()).cast();

    sbp
}

/// Deallocates the score frequencies structure
/// @param sfp the structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn blast_score_freq_free(mut sfp: *mut Blast_ScoreFreq) -> *mut Blast_ScoreFreq {
    if sfp.is_null() {
        return null_mut();
    }

    if !(*sfp).sprob0.is_null() {
        sfree!((*sfp).sprob0);
    }
    sfree!(sfp);
    sfp
}

/// Deallocates the Karlin Block.
pub unsafe extern "C" fn blast_karlin_blk_free(mut kbp: *mut Blast_KarlinBlk) -> *mut Blast_KarlinBlk {
    sfree!(kbp);

    kbp
}

pub unsafe extern "C" fn blast_score_blk_free(mut sbp: *mut BlastScoreBlk) -> *mut BlastScoreBlk {
    let mut index: i32;
    if sbp.is_null() {
        return null_mut();
    }

    index = 0;
    while index < (*sbp).number_of_contexts {
        if !(*sbp).sfp.is_null() {
            *(*sbp).sfp.offset(index as isize) = blast_score_freq_free(*(*sbp).sfp.offset(index as isize));
        }
        if !(*sbp).kbp_std.is_null() {
            *(*sbp).kbp_std.offset(index as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_std.offset(index as isize));
        }
        if !(*sbp).kbp_gap_std.is_null() {
            *(*sbp).kbp_gap_std.offset(index as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_gap_std.offset(index as isize));
        }
        if !(*sbp).kbp_psi.is_null() {
            *(*sbp).kbp_psi.offset(index as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_psi.offset(index as isize));
        }
        if !(*sbp).kbp_gap_psi.is_null() {
            *(*sbp).kbp_gap_psi.offset(index as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_gap_psi.offset(index as isize));
        }
        index += 1;
    }
    if !(*sbp).kbp_ideal.is_null() {
        (*sbp).kbp_ideal = blast_karlin_blk_free((*sbp).kbp_ideal);
    }
    if !(*sbp).gbp.is_null() {
        (*sbp).gbp = s_blast_gumbel_blk_free((*sbp).gbp);
    }
    sfree!((*sbp).sfp);
    (*sbp).kbp = null_mut();
    (*sbp).kbp_gap = null_mut();
    sfree!((*sbp).kbp_std);
    sfree!((*sbp).kbp_psi);
    sfree!((*sbp).kbp_gap_std);
    sfree!((*sbp).kbp_gap_psi);
    (*sbp).matrix = s_blast_score_matrix_free((*sbp).matrix);
    (*sbp).comments = list_node_free_data((*sbp).comments);
    if !(*sbp).name.is_null() {
        sfree!((*sbp).name);
    }
    (*sbp).psi_matrix = s_psi_blast_score_matrix_free((*sbp).psi_matrix);
    sfree!((*sbp).ambiguous_res);
    sfree!(sbp);

    null_mut()
}

/// Set the ambiguous residue (e.g, 'N', 'X') in the BlastScoreBlk*.
/// Convert from ncbieaa to sbp->alphabet_code (i.e., ncbistdaa) first.
pub unsafe extern "C" fn blast_score_set_ambig_res(sbp: *mut BlastScoreBlk, ambiguous_res: c_char) -> i16 {
    let mut index: i16;
    let mut ambig_buffer: *mut u8;

    if sbp.is_null() {
        return 1;
    }

    if (*sbp).ambig_occupy >= (*sbp).ambig_size {
        (*sbp).ambig_size = ((*sbp).ambig_size as i32 + 5) as i16;
        ambig_buffer = calloc((*sbp).ambig_size as usize, size_of::<u8>()).cast();
        index = 0;
        while index < (*sbp).ambig_occupy {
            *ambig_buffer.offset(index as isize) = *(*sbp).ambiguous_res.offset(index as isize);
            index += 1;
        }
        sfree!((*sbp).ambiguous_res);
        (*sbp).ambiguous_res = ambig_buffer;
    }

    if (*sbp).alphabet_code as i32 == BLASTAA_SEQ_CODE {
        *(*sbp).ambiguous_res.offset((*sbp).ambig_occupy as isize) =
            AMINOACID_TO_NCBISTDAA[toupper(ambiguous_res as u8 as i32) as usize];
    } else {
        if (*sbp).alphabet_code as i32 == BLASTNA_SEQ_CODE {
            *(*sbp).ambiguous_res.offset((*sbp).ambig_occupy as isize) =
                IUPACNA_TO_BLASTNA[toupper(ambiguous_res as u8 as i32) as usize];
        } else if (*sbp).alphabet_code as i32 == NCBI4NA_SEQ_CODE {
            *(*sbp).ambiguous_res.offset((*sbp).ambig_occupy as isize) =
                IUPACNA_TO_NCBI4NA[toupper(ambiguous_res as u8 as i32) as usize];
        }
    }
    (*sbp).ambig_occupy += 1;

    0
}

/// Fill in the matrix for blastn using the penaly and rewards
/// The query sequence alphabet is blastna, the subject sequence
/// is ncbi2na.  The alphabet blastna is defined in blast_stat.h
/// and the first four elements of blastna are identical to ncbi2na.
/// @param sbp the BlastScoreBlk on which reward, penalty, and matrix will be set [in|out]
/// @return zero on success.
pub unsafe extern "C" fn blast_score_blk_nucl_matrix_create(sbp: *mut BlastScoreBlk) -> i16 {
    let mut index1: i16;
    let mut index2: i16;
    let mut degen: i16;
    let mut degeneracy: [i16; (BLASTNA_SIZE + 1) as usize] = [0; (BLASTNA_SIZE + 1) as usize];
    let mut reward: i32; /* reward for match of bases. */
    let mut penalty: i32; /* cost for mismatch of bases. */
    let mut matrix: *mut *mut i32; /* matrix to be populated. */
    /* How many of the first bases are ambiguous (four, of course). */
    let k_number_non_ambig_bp: i32 = 4;

    debug_assert!(!sbp.is_null());
    debug_assert!((*sbp).alphabet_size as i32 == BLASTNA_SIZE);
    debug_assert!(!(*sbp).matrix.is_null());
    debug_assert!((*(*sbp).matrix).ncols == BLASTNA_SIZE as usize);
    debug_assert!((*(*sbp).matrix).nrows == BLASTNA_SIZE as usize);

    reward = (*sbp).reward;
    penalty = (*sbp).penalty;
    matrix = (*(*sbp).matrix).data;

    index1 = 0;
    while (index1 as i32) < BLASTNA_SIZE {
        index2 = 0;
        while (index2 as i32) < BLASTNA_SIZE {
            *(*matrix.offset(index1 as isize)).offset(index2 as isize) = 0;
            index2 += 1;
        }
        index1 += 1;
    }

    /* In blastna the 1st four bases are A, C, G, and T, exactly as it is
    ncbi2na. */
    /* ncbi4na gives them the value 1, 2, 4, and 8.  */
    /* Set the first four bases to degen. one */
    index1 = 0;
    while (index1 as i32) < k_number_non_ambig_bp {
        degeneracy[index1 as usize] = 1;
        index1 += 1;
    }

    index1 = k_number_non_ambig_bp as i16;
    while (index1 as i32) < BLASTNA_SIZE {
        degen = 0;
        index2 = 0;
        while (index2 as i32) < k_number_non_ambig_bp {
            /* ncbi2na */
            if BLASTNA_TO_NCBI4NA[index1 as usize] & BLASTNA_TO_NCBI4NA[index2 as usize] != 0 {
                degen += 1;
            }
            index2 += 1;
        }
        degeneracy[index1 as usize] = degen;
        index1 += 1;
    }

    index1 = 0;
    while (index1 as i32) < BLASTNA_SIZE {
        index2 = index1;
        while (index2 as i32) < BLASTNA_SIZE {
            if BLASTNA_TO_NCBI4NA[index1 as usize] & BLASTNA_TO_NCBI4NA[index2 as usize] != 0 {
                /* round up for positive scores, down for negatives. */
                *(*matrix.offset(index1 as isize)).offset(index2 as isize) = blast_nint(
                    ((degeneracy[index2 as usize] as i32 - 1) * penalty + reward) as f64
                        / degeneracy[index2 as usize] as f64,
                ) as i32;
                if index1 != index2 {
                    *(*matrix.offset(index2 as isize)).offset(index1 as isize) =
                        *(*matrix.offset(index1 as isize)).offset(index2 as isize);
                }
            } else {
                *(*matrix.offset(index1 as isize)).offset(index2 as isize) = penalty;
                *(*matrix.offset(index2 as isize)).offset(index1 as isize) = penalty;
            }
            index2 += 1;
        }
        index1 += 1;
    }

    /* The value of 15 is a gap, which is a sentinel between strands in
    the ungapped extension algorithm */
    index1 = 0;
    while (index1 as i32) < BLASTNA_SIZE {
        *(*matrix.offset((BLASTNA_SIZE - 1) as isize)).offset(index1 as isize) = INT4_MIN / 2;
        index1 += 1;
    }
    index1 = 0;
    while (index1 as i32) < BLASTNA_SIZE {
        *(*matrix.offset(index1 as isize)).offset((BLASTNA_SIZE - 1) as isize) = INT4_MIN / 2;
        index1 += 1;
    }

    0
}

/// Read in a custom nucleotide matrix from the FILE *fp.
/// This function ASSUMES that the matrices are in the
/// format:
///
/// # FREQS A 0.255 C 0.245 G 0.245 T 0.255
///    A   R   G   C   Y   T   K   M   S   W   N   X
/// A  9   1  -5 -12 -12 -13  -9  -1  -8  -2  -1 -27
/// R  3   2   1 -12 -12 -13  -5  -4  -5  -4  -1 -27
/// ...
///
/// @param sbp the BlastScoreBlk with the matrix to be populated [in|out]
/// @param fp the file pointer to read from [in]
/// @return zero on success
///
/// -RMH-
pub unsafe extern "C" fn blast_score_blk_nucleotide_matrix_read(
    sbp: *mut BlastScoreBlk,
    fp: *mut c_void,
) -> i16 {
    let mut matrix: *mut *mut i32;
    let mut freqs: *mut f64;
    let mut i: i32 = 0;
    let mut j: i32 = 0;
    let mut row_idx: i32;
    let mut col_idx: i32;
    let mut val: i32 = 0;
    let mut base: i32;
    let mut num_freqs: i32 = 0;
    let mut alpha_size: i32 = 0;
    let mut fval: f64 = 0.0;
    let mut index1: i32;
    let mut index2: i32;
    let mut fbuf: [c_char; 515] = [0; 515];
    let mut alphabet: [c_char; 24] = [0; 24];
    let mut cp: *mut c_char;
    let mut ncp: *mut c_char;
    let mut lp: *mut c_char;
    let mut lambda_upper: f64 = 0.0;
    let mut lambda_lower: f64 = 0.0;
    let mut lambda: f64 = 0.5;
    let mut sum: f64;
    let mut check: f64;
    let k_comment_char: c_char = b'#' as c_char;
    let k_token_str: *const c_char = c" \t\n\r".as_ptr();

    // Initialize matrix to default values
    matrix = (*(*sbp).matrix).data;
    index1 = 0;
    while index1 < (*sbp).alphabet_size as i32 {
        index2 = 0;
        while index2 < (*sbp).alphabet_size as i32 {
            *(*matrix.offset(index1 as isize)).offset(index2 as isize) = BLAST_SCORE_MIN;
            index2 += 1;
        }
        index1 += 1;
    }

    // Initialize matrix freqs to default values
    freqs = (*(*sbp).matrix).freqs;
    index1 = 0;
    while index1 < (*sbp).alphabet_size as i32 {
        *freqs.offset(index1 as isize) = 0.0;
        index1 += 1;
    }

    alphabet[0] = 0;
    while !fgets(fbuf.as_mut_ptr(), size_of_val(&fbuf) as i32, fp).is_null() {
        if strchr(fbuf.as_mut_ptr(), i32::from(b'\n')).is_null() {
            return 2;
        }

        /* initialize column pointer */
        cp = fbuf.as_mut_ptr();

        /* eat whitespace */
        while *cp != 0 && isspace(*cp as i32) != 0 {
            cp = cp.add(1);
        }

        if *cp == k_comment_char {
            /* special case FREQS line ( must exist ) */
            ncp = strstr(cp, c"FREQS".as_ptr());
            if !ncp.is_null() {
                cp = ncp.add(5);
                /* eat whitespace */
                while *cp != 0 && isspace(*cp as i32) != 0 {
                    cp = cp.add(1);
                }

                lp = strtok(cp, k_token_str);
                /* Missing values */
                if lp.is_null() {
                    return 2;
                }

                num_freqs = 0;
                while !lp.is_null() {
                    // Read Nucleotide
                    base = IUPACNA_TO_BLASTNA[toupper(*lp as u8 as i32) as usize] as i32;

                    lp = strtok(null_mut(), k_token_str);
                    /* Expected a token pair */
                    if lp.is_null() {
                        return 2;
                    }

                    // Read Frequency
                    if sscanf(lp, c"%lf".as_ptr(), &raw mut fval) != 1 {
                        return 2;
                    }

                    // Store base/fval
                    *freqs.offset(base as isize) = fval;
                    num_freqs += 1;
                    lp = strtok(null_mut(), k_token_str);
                }
            } else {
                /* save the comment line in a linked list */
                *strchr(cp, i32::from(b'\n')) = NULLB;
                list_node_copy_str(&raw mut (*sbp).comments, 0, cp);
            }
            continue;
        }

        /* alphabet line */
        if isalpha(*cp as i32) != 0 && alphabet[0] == 0 {
            j = 0;
            lp = strtok(cp, k_token_str);
            while !lp.is_null() {
                alphabet[post_inc!(j) as usize] = toupper(*lp as u8 as i32) as c_char;
                lp = strtok(null_mut(), k_token_str);
            }
            alphabet[j as usize] = 0;
            alpha_size = j;
            continue;
        } else if isalpha(*cp as i32) != 0 {
            /* Chew off first alphabet character */
            cp = cp.add(1);
            /* eat whitespace */
            while *cp != 0 && isspace(*cp as i32) != 0 {
                cp = cp.add(1);
            }
        }

        /* Matrix data */
        if isdigit(*cp as i32) != 0 || *cp == b'-' as c_char {
            j = 0;
            lp = strtok(cp, k_token_str);
            row_idx = IUPACNA_TO_BLASTNA[toupper(alphabet[i as usize] as u8 as i32) as usize] as i32;
            while !lp.is_null() {
                if sscanf(lp, c"%d".as_ptr(), &raw mut val) != 1 {
                    return 2;
                }
                col_idx =
                    IUPACNA_TO_BLASTNA[toupper(alphabet[post_inc!(j) as usize] as u8 as i32) as usize] as i32;
                *(*matrix.offset(row_idx as isize)).offset(col_idx as isize) = val;
                lp = strtok(null_mut(), k_token_str);
            }
            /* We should have as many values as we do characters in the
            alphabet */
            if j != alpha_size {
                return 2;
            }
            i += 1;
            continue;
        }
    }

    /* Expected 4 base frequencies, and a square matrix */
    if num_freqs != 4 || i != alpha_size {
        return 2;
    }

    /* Calculate lambda for complexity adjusted scoring. This
    scoring system was designed by Phil Green and used in the
    cross_match package.  It was also used in MaskerAid to make
    wublast compatable with RepeatMasker. */
    loop {
        sum = 0.0;
        check = 0.0;
        i = 0;
        while i < (*sbp).alphabet_size as i32 {
            j = 0;
            while j < (*sbp).alphabet_size as i32 {
                if *freqs.offset(i as isize) != 0.0 && *freqs.offset(j as isize) != 0.0 {
                    sum = fmuladd(
                        *freqs.offset(i as isize) * *freqs.offset(j as isize),
                        exp(lambda * *(*matrix.offset(i as isize)).offset(j as isize) as f64),
                        sum,
                    );
                    check = fmuladd(*freqs.offset(i as isize), *freqs.offset(j as isize), check);
                }
                j += 1;
            }
            i += 1;
        }
        debug_assert!(check < 1.001 && check > 0.999);
        if sum < 1.0 {
            lambda_lower = lambda;
            lambda *= 2.0;
        }
        if !(sum < 1.0) {
            break;
        }
    }

    lambda_upper = lambda;

    while lambda_upper - lambda_lower > 0.00001 {
        lambda = (lambda_lower + lambda_upper) / 2.0;
        sum = 0.0;
        check = 0.0;
        i = 0;
        while i < (*sbp).alphabet_size as i32 {
            j = 0;
            while j < (*sbp).alphabet_size as i32 {
                if *freqs.offset(i as isize) != 0.0 && *freqs.offset(j as isize) != 0.0 {
                    sum = fmuladd(
                        *freqs.offset(i as isize) * *freqs.offset(j as isize),
                        exp(lambda * *(*matrix.offset(i as isize)).offset(j as isize) as f64),
                        sum,
                    );
                    check = fmuladd(*freqs.offset(i as isize), *freqs.offset(j as isize), check);
                }
                j += 1;
            }
            i += 1;
        }
        debug_assert!(check < 1.001 && check > 0.999);
        if sum >= 1.0 {
            lambda_upper = lambda;
        } else {
            lambda_lower = lambda;
        }
    }
    (*(*sbp).matrix).lambda = lambda;

    /* The value of 15 is a gap, which is a sentinel between strands in
    the ungapped extension algorithm. */
    index1 = 0;
    while index1 < BLASTNA_SIZE {
        *(*matrix.offset((BLASTNA_SIZE - 1) as isize)).offset(index1 as isize) = INT4_MIN / 2;
        index1 += 1;
    }
    index1 = 0;
    while index1 < BLASTNA_SIZE {
        *(*matrix.offset(index1 as isize)).offset((BLASTNA_SIZE - 1) as isize) = INT4_MIN / 2;
        index1 += 1;
    }

    0
}

/// Read in the matrix from the FILE *fp.
/// This function ASSUMES that the matrices are in the ncbistdaa
/// @param sbp the BlastScoreBlk with the matrix to be populated [in|out]
/// @param fp the file pointer to read from [in]
/// @return zero on success
pub unsafe extern "C" fn blast_score_blk_protein_matrix_read(
    sbp: *mut BlastScoreBlk,
    fp: *mut c_void,
) -> i16 {
    let mut buf: [c_char; 515] = [0; 515];
    let mut temp: [c_char; 512] = [0; 512];
    let mut cp: *mut c_char;
    let mut lp: *mut c_char;
    let mut ch: c_char;
    let mut matrix: *mut *mut i32;
    let mut m: *mut i32;
    let mut score: i32;
    let mut a1cnt: u32 = 0;
    let mut a2cnt: u32 = 0;
    let mut a1chars: [c_char; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize];
    let mut a2chars: [c_char; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize];
    let mut lineno: c_long = 0;
    let mut xscore: f64 = 0.0;
    let mut index1: i32;
    let mut index2: i32;
    let mut x_index: i32;
    let mut u_index: i32;
    let mut o_index: i32;
    let mut c_index: i32;
    let k_comment_char: c_char = b'#' as c_char;
    let k_token_str: *const c_char = c" \t\n\r".as_ptr();

    debug_assert!((*sbp).alphabet_size as i32 == BLASTAA_SIZE);
    debug_assert!(!(*sbp).matrix.is_null());
    debug_assert!((*(*sbp).matrix).ncols == BLASTAA_SIZE as usize);
    debug_assert!((*(*sbp).matrix).nrows == BLASTAA_SIZE as usize);

    matrix = (*(*sbp).matrix).data;

    if (*sbp).alphabet_code as i32 != BLASTNA_SEQ_CODE {
        index1 = 0;
        while index1 < (*sbp).alphabet_size as i32 {
            index2 = 0;
            while index2 < (*sbp).alphabet_size as i32 {
                *(*matrix.offset(index1 as isize)).offset(index2 as isize) = BLAST_SCORE_MIN;
                index2 += 1;
            }
            index1 += 1;
        }
    }

    /* Read the residue names for the second alphabet */
    while !fgets(buf.as_mut_ptr(), size_of_val(&buf) as i32, fp).is_null() {
        lineno += 1;
        if strchr(buf.as_mut_ptr(), i32::from(b'\n')).is_null() {
            return 2;
        }

        if buf[0] == k_comment_char {
            /* save the comment line in a linked list */
            *strchr(buf.as_mut_ptr(), i32::from(b'\n')) = NULLB;
            list_node_copy_str(&raw mut (*sbp).comments, 0, buf.as_mut_ptr().add(1));
            continue;
        }
        cp = strchr(buf.as_mut_ptr(), k_comment_char as i32);
        if !cp.is_null() {
            *cp = NULLB;
        }
        lp = strtok(buf.as_mut_ptr(), k_token_str);
        if lp.is_null() {
            /* skip blank lines */
            continue;
        }
        while !lp.is_null() {
            if (*sbp).alphabet_code as i32 == BLASTAA_SEQ_CODE {
                ch = AMINOACID_TO_NCBISTDAA[toupper(*lp as u8 as i32) as usize] as c_char;
            } else if (*sbp).alphabet_code as i32 == BLASTNA_SEQ_CODE {
                ch = IUPACNA_TO_BLASTNA[toupper(*lp as u8 as i32) as usize] as c_char;
            } else {
                ch = *lp;
            }
            a2chars[post_inc!(a2cnt) as usize] = ch;
            lp = strtok(null_mut(), k_token_str);
        }

        break; /* Exit loop after reading one line. */
    }

    if a2cnt <= 1 {
        return 2;
    }

    while !fgets(buf.as_mut_ptr(), size_of_val(&buf) as i32, fp).is_null() {
        lineno += 1;
        cp = strchr(buf.as_mut_ptr(), i32::from(b'\n'));
        if cp.is_null() {
            return 2;
        }
        cp = strchr(buf.as_mut_ptr(), k_comment_char as i32);
        if !cp.is_null() {
            *cp = NULLB;
        }
        lp = strtok(buf.as_mut_ptr(), k_token_str);
        if lp.is_null() {
            continue;
        }
        ch = *lp;
        cp = strtok(null_mut(), k_token_str);
        if cp.is_null() {
            return 2;
        }
        if a1cnt as usize >= size_of_val(&a1chars) / size_of::<c_char>() {
            return 2;
        }

        if (*sbp).alphabet_code as i32 == BLASTAA_SEQ_CODE {
            ch = AMINOACID_TO_NCBISTDAA[toupper(ch as u8 as i32) as usize] as c_char;
        } else {
            if (*sbp).alphabet_code as i32 == BLASTNA_SEQ_CODE {
                ch = IUPACNA_TO_BLASTNA[toupper(ch as u8 as i32) as usize] as c_char;
            }
        }
        a1chars[post_inc!(a1cnt) as usize] = ch;
        m = (*matrix.offset(ch as isize)).add(0);
        index2 = 0;
        while !cp.is_null() {
            if index2 >= a2cnt as i32 {
                return 2;
            }
            strcpy(temp.as_mut_ptr(), cp);

            if strcasecmp(temp.as_mut_ptr(), c"na".as_ptr()) == 0 {
                score = BLAST_SCORE_MIN;
            } else {
                if sscanf(temp.as_mut_ptr(), c"%lg".as_ptr(), &raw mut xscore) != 1 {
                    return 2;
                }
                /*xscore = MAX(xscore, BLAST_SCORE_1MIN);*/
                if xscore > BLAST_SCORE_MAX as f64 || xscore < BLAST_SCORE_MIN as f64 {
                    return 2;
                }
                xscore += if xscore >= 0.0 { 0.5 } else { -0.5 };
                score = xscore as i32;
            }

            *m.offset(a2chars[post_inc!(index2) as usize] as isize) = score;

            cp = strtok(null_mut(), k_token_str);
        }
    }

    if a1cnt <= 1 {
        return 2;
    }

    /* Use the C scores for U and X scores for O characters;
    if this is not done then they will never align to non-gap residues */
    x_index = AMINOACID_TO_NCBISTDAA[b'X' as usize] as i32;
    u_index = AMINOACID_TO_NCBISTDAA[b'U' as usize] as i32;
    o_index = AMINOACID_TO_NCBISTDAA[b'O' as usize] as i32;
    c_index = AMINOACID_TO_NCBISTDAA[b'C' as usize] as i32;
    index1 = 0;
    while index1 < (*sbp).alphabet_size as i32 {
        *(*matrix.offset(u_index as isize)).offset(index1 as isize) =
            *(*matrix.offset(c_index as isize)).offset(index1 as isize);
        *(*matrix.offset(index1 as isize)).offset(u_index as isize) =
            *(*matrix.offset(index1 as isize)).offset(c_index as isize);
        *(*matrix.offset(o_index as isize)).offset(index1 as isize) =
            *(*matrix.offset(x_index as isize)).offset(index1 as isize);
        *(*matrix.offset(index1 as isize)).offset(o_index as isize) =
            *(*matrix.offset(index1 as isize)).offset(x_index as isize);
        index1 += 1;
    }

    0
}

/// Sets maximum and minimum scores on the BlastScoreBlk for a
/// given matrix
/// @param sbp the BlastScoreBlk on which loscore and hiscore
///   will be set [in|out]
/// @return zero on success
pub unsafe extern "C" fn blast_score_blk_max_score_set(sbp: *mut BlastScoreBlk) -> i16 {
    let mut score: i32;
    let mut matrix: *mut *mut i32;
    let mut index1: i16;
    let mut index2: i16;

    (*sbp).loscore = BLAST_SCORE_MAX;
    (*sbp).hiscore = BLAST_SCORE_MIN;
    matrix = (*(*sbp).matrix).data;
    index1 = 0;
    while index1 < (*sbp).alphabet_size {
        index2 = 0;
        while index2 < (*sbp).alphabet_size {
            score = *(*matrix.offset(index1 as isize)).offset(index2 as isize);
            if score <= BLAST_SCORE_MIN || score >= BLAST_SCORE_MAX {
                index2 += 1;
                continue;
            }
            if (*sbp).loscore > score {
                (*sbp).loscore = score;
            }
            if (*sbp).hiscore < score {
                (*sbp).hiscore = score;
            }
            index2 += 1;
        }
        index1 += 1;
    }
    /* If the lo/hi-scores are BLAST_SCORE_MIN/BLAST_SCORE_MAX, (i.e., for
    gaps), then use other scores. */
    if (*sbp).loscore < BLAST_SCORE_MIN {
        (*sbp).loscore = BLAST_SCORE_MIN;
    }
    if (*sbp).hiscore > BLAST_SCORE_MAX {
        (*sbp).hiscore = BLAST_SCORE_MAX;
    }

    0
}

/// Sets sbp->matrix->data field using sbp->name field using
/// the matrices in the toolkit (util/tables/raw_scoremat.h).
/// @param sbp the object containing matrix and name [in|out]
/// @return 0 on success, 1 if matrix could not be loaded
pub unsafe extern "C" fn blast_score_blk_protein_matrix_load(sbp: *mut BlastScoreBlk) -> i16 {
    let status: i16 = 0;
    let mut matrix: *mut *mut i32 = null_mut();
    let mut i: i32;
    let mut j: i32; /* loop indices */
    let mut x_index: i32;
    let mut u_index: i32;
    let mut o_index: i32;
    let mut c_index: i32;
    let mut psm: *const SNCBIPackedScoreMatrix;

    debug_assert!(!sbp.is_null());
    psm = ncbism_get_standard_matrix((*sbp).name);
    if psm.is_null() {
        return 1;
    }

    debug_assert!((*sbp).alphabet_size as i32 == BLASTAA_SIZE);
    debug_assert!(!(*sbp).matrix.is_null());
    debug_assert!((*(*sbp).matrix).ncols == BLASTAA_SIZE as usize);
    debug_assert!((*(*sbp).matrix).nrows == BLASTAA_SIZE as usize);

    matrix = (*(*sbp).matrix).data;

    /* Initialize with BLAST_SCORE_MIN */
    i = 0;
    while i < (*sbp).alphabet_size as i32 {
        j = 0;
        while j < (*sbp).alphabet_size as i32 {
            *(*matrix.offset(i as isize)).offset(j as isize) = BLAST_SCORE_MIN;
            j += 1;
        }
        i += 1;
    }

    i = 0;
    while i < (*sbp).alphabet_size as i32 {
        j = 0;
        while j < (*sbp).alphabet_size as i32 {
            /* skip special characters */
            if i == AMINOACID_TO_NCBISTDAA[b'U' as usize] as i32
                || i == AMINOACID_TO_NCBISTDAA[b'O' as usize] as i32
                || i == AMINOACID_TO_NCBISTDAA[b'-' as usize] as i32
                || j == AMINOACID_TO_NCBISTDAA[b'U' as usize] as i32
                || j == AMINOACID_TO_NCBISTDAA[b'O' as usize] as i32
                || j == AMINOACID_TO_NCBISTDAA[b'-' as usize] as i32
            {
                j += 1;
                continue;
            }
            *(*matrix.offset(i as isize)).offset(j as isize) = ncbism_get_score(psm, i, j);
            j += 1;
        }
        i += 1;
    }

    /* Use the C scores for U and X scores for the O characters;
    if this is not done then they will never align to non-gap residues */
    x_index = AMINOACID_TO_NCBISTDAA[b'X' as usize] as i32;
    u_index = AMINOACID_TO_NCBISTDAA[b'U' as usize] as i32;
    o_index = AMINOACID_TO_NCBISTDAA[b'O' as usize] as i32;
    c_index = AMINOACID_TO_NCBISTDAA[b'C' as usize] as i32;
    i = 0;
    while i < (*sbp).alphabet_size as i32 {
        *(*matrix.offset(u_index as isize)).offset(i as isize) =
            *(*matrix.offset(c_index as isize)).offset(i as isize);
        *(*matrix.offset(i as isize)).offset(u_index as isize) =
            *(*matrix.offset(i as isize)).offset(c_index as isize);
        *(*matrix.offset(o_index as isize)).offset(i as isize) =
            *(*matrix.offset(x_index as isize)).offset(i as isize);
        *(*matrix.offset(i as isize)).offset(o_index as isize) =
            *(*matrix.offset(i as isize)).offset(x_index as isize);
        i += 1;
    }

    status
}

/// This function fills in the BlastScoreBlk structure.
/// Tasks are:
/// -read in the matrix
/// -set maxscore
/// @param sbp Scoring block [in] [out]
/// @param get_path pointer to function that will return path to matrix.  Only called
///  if built-in matrix not found [in]
pub unsafe extern "C" fn blast_score_blk_matrix_fill(
    sbp: *mut BlastScoreBlk,
    get_path: GET_MATRIX_PATH,
) -> i16 {
    let mut matrix_found: Boolean = FALSE;
    let mut status: i16 = 0;

    /* For nucleotide case we first create a default matrix, based on the
    match and mismatch scores. */
    if (*sbp).alphabet_code as i32 == BLASTNA_SEQ_CODE {
        /* RMBLASTN supports reading a custom matrix.  Currently
         * I am using the sbp->read_in_matrix parameter to tell if
         * we should invoke the matrix reader.
         * -RMH-
         */
        if (*sbp).read_in_matrix != 0 && get_path.is_some() {
            // Read in custom rmblastn matrix
            matrix_found = FALSE;
        } else {
            status = blast_score_blk_nucl_matrix_create(sbp);
            if status != 0 {
                return status;
            }
            matrix_found = TRUE;
        }
    } else {
        /* Try to get compiled in matrix for proteins. */
        status = blast_score_blk_protein_matrix_load(sbp);
        if status == 0 {
            matrix_found = TRUE;
        }
    }

    if matrix_found == FALSE && (*sbp).read_in_matrix != 0 && get_path.is_some() {
        // -RMH- Changed to FALSE
        let mut matrix_path: *mut c_char = (get_path.unwrap_unchecked())((*sbp).name, FALSE);
        if !matrix_path.is_null() {
            let mut fp: *mut c_void = null_mut();
            let mut full_matrix_path: *mut c_char = null_mut();
            let path_len: usize = strlen(matrix_path);
            let buflen: usize = path_len + strlen((*sbp).name);

            full_matrix_path = malloc((buflen + 1) * size_of::<c_char>()).cast();
            if full_matrix_path.is_null() {
                return -1;
            }
            memcpy(full_matrix_path.cast(), matrix_path.cast(), path_len);
            memcpy(full_matrix_path.add(path_len).cast(), (*sbp).name.cast(), buflen - path_len);
            *full_matrix_path.add(buflen) = 0;

            sfree!(matrix_path);

            fp = fopen(full_matrix_path, c"r".as_ptr());
            if fp.is_null() {
                return -1;
            }
            sfree!(full_matrix_path);

            if (*sbp).alphabet_code as i32 == BLASTNA_SEQ_CODE {
                /* nucleotide blast ( rmblastn ) which can utilize a
                 * a custom matrix -RMH-
                 */
                status = blast_score_blk_nucleotide_matrix_read(sbp, fp);
                if status != 0 {
                    fclose(fp);
                    return status;
                }
            } else {
                /* protein blast */
                status = blast_score_blk_protein_matrix_read(sbp, fp);
                if status != 0 {
                    fclose(fp);
                    return status;
                }
            }

            fclose(fp);
            matrix_found = TRUE;
        }
    }

    if matrix_found == FALSE {
        return -1;
    }

    status = blast_score_blk_max_score_set(sbp);
    if status != 0 {
        return status;
    }

    status
}

pub unsafe extern "C" fn blast_res_freq_free(mut rfp: *mut Blast_ResFreq) -> *mut Blast_ResFreq {
    if rfp.is_null() {
        return null_mut();
    }

    if !(*rfp).prob0.is_null() {
        sfree!((*rfp).prob0);
    }

    sfree!(rfp);

    rfp
}

/// Allocates the Blast_ResFreq* and then fills in the frequencies
/// in the probabilities.
pub unsafe extern "C" fn blast_res_freq_new(sbp: *const BlastScoreBlk) -> *mut Blast_ResFreq {
    let mut rfp: *mut Blast_ResFreq;

    if sbp.is_null() {
        return null_mut();
    }

    rfp = calloc(1, size_of::<Blast_ResFreq>()).cast();
    if rfp.is_null() {
        return null_mut();
    }

    (*rfp).alphabet_code = (*sbp).alphabet_code;

    (*rfp).prob0 = calloc((*sbp).alphabet_size as usize, size_of::<f64>()).cast();
    if (*rfp).prob0.is_null() {
        rfp = blast_res_freq_free(rfp);
        return rfp;
    }
    (*rfp).prob = (*rfp).prob0.offset(-((*sbp).alphabet_start as isize));

    rfp
}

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

/// Normalizes all the residue frequencies and then normalizes them to "norm".
/// If "norm" is one, then they will all sum to one.
/// @param sbp needed for alphabet information [in]
/// @param rfp array of residue frequencies to be normalized [in|out]
/// @param norm value to normalize to [in]
/// @return zero on success, 1 otherwise
pub unsafe extern "C" fn blast_res_freq_normalize(
    sbp: *const BlastScoreBlk,
    rfp: *mut Blast_ResFreq,
    norm: f64,
) -> i16 {
    let mut alphabet_stop: i16;
    let mut index: i16;
    let mut sum: f64 = 0.0;
    let mut p: f64;

    if norm == 0.0 {
        return 1;
    }

    alphabet_stop = ((*sbp).alphabet_start as i32 + (*sbp).alphabet_size as i32) as i16;
    index = (*sbp).alphabet_start;
    while index < alphabet_stop {
        p = *(*rfp).prob.offset(index as isize);
        if p < 0.0 {
            return 1;
        }
        sum += p;
        index += 1;
    }
    if sum <= 0.0 {
        return 0;
    }

    index = (*sbp).alphabet_start;
    while index < alphabet_stop {
        *(*rfp).prob.offset(index as isize) /= sum;
        *(*rfp).prob.offset(index as isize) *= norm;
        index += 1;
    }
    0
}

/// Fills a buffer with the 'standard' alphabet
/// (given by STD_AMINO_ACID_FREQS[index].ch).
///
/// @param alphabet_code specifies alphabet [in]
/// @param residues buffer to be filled in [in|out]
/// @param residue_size size of "residues" buffer [in]
/// @return Number of residues in alphabet or negative returns upon error.
pub unsafe extern "C" fn blast_get_std_alphabet(
    alphabet_code: u8,
    residues: *mut u8,
    residues_size: u32,
) -> i16 {
    let mut index: i16;

    if (residues_size as usize) < size_of_val(&Robinson_prob) / size_of::<BLAST_LetterProb>() {
        return -2;
    }

    index = 0;
    while (index as i32) < (size_of_val(&Robinson_prob) / size_of::<BLAST_LetterProb>()) as i32 {
        if alphabet_code as i32 == BLASTAA_SEQ_CODE {
            *residues.offset(index as isize) =
                AMINOACID_TO_NCBISTDAA[toupper(Robinson_prob[index as usize].ch as u8 as i32) as usize];
        } else {
            *residues.offset(index as isize) = Robinson_prob[index as usize].ch as u8;
        }
        index += 1;
    }

    index
}

/// Calculates residues frequencies given a standard distribution.
/// @param sbp the BlastScoreBlk provides information on alphabet.
/// @param rfp the prob element on this Blast_ResFreq is used.
/// @return zero on success
pub unsafe extern "C" fn blast_res_freq_std_comp(sbp: *const BlastScoreBlk, rfp: *mut Blast_ResFreq) -> i16 {
    let mut index: u32;

    if (*sbp).protein_alphabet == TRUE {
        let mut retval: i16;
        let mut residues: *mut u8 =
            calloc(size_of_val(&Robinson_prob) / size_of::<BLAST_LetterProb>(), size_of::<u8>()).cast();
        retval = blast_get_std_alphabet(
            (*sbp).alphabet_code,
            residues,
            (size_of_val(&Robinson_prob) / size_of::<BLAST_LetterProb>()) as u32,
        );
        if retval < 1 {
            return retval;
        }

        index = 0;
        while (index as usize) < size_of_val(&Robinson_prob) / size_of::<BLAST_LetterProb>() {
            *(*rfp).prob.add(*residues.add(index as usize) as usize) = Robinson_prob[index as usize].p;
            index += 1;
        }
        sfree!(residues);
    } else {
        /* beginning of blastna and ncbi2na are the same. */
        /* Only blastna used  for nucleotides. */
        index = 0;
        while (index as usize) < size_of_val(&nt_prob) / size_of::<BLAST_LetterProb>() {
            *(*rfp).prob.add(index as usize) = nt_prob[index as usize].p;
            index += 1;
        }
    }

    blast_res_freq_normalize(sbp, rfp, 1.0);

    0
}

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

/// Deallocates Blast_ResComp structure and
/// associated arrays.
/// @param rcp the object to be freed [in|out]
/// @return NULL
pub unsafe extern "C" fn blast_res_comp_destruct(mut rcp: *mut Blast_ResComp) -> *mut Blast_ResComp {
    if rcp.is_null() {
        return null_mut();
    }

    if !(*rcp).comp0.is_null() {
        sfree!((*rcp).comp0);
    }

    sfree!(rcp);
    null_mut()
}

/// Allocated the Blast_ResComp* for a given alphabet.  Only the
///  alphabets ncbistdaa and ncbi4na should be used by BLAST.
/// @param sbp contains alphabet code and size.
/// @return pointer to Blast_ResComp, corectly initialized.
pub unsafe extern "C" fn blast_res_comp_new(sbp: *const BlastScoreBlk) -> *mut Blast_ResComp {
    let mut rcp: *mut Blast_ResComp;

    rcp = calloc(1, size_of::<Blast_ResComp>()).cast();
    if rcp.is_null() {
        return null_mut();
    }

    (*rcp).alphabet_code = (*sbp).alphabet_code;

    /* comp0 has zero offset, comp starts at 0, only one
    array is allocated.  */
    (*rcp).comp0 = calloc((*sbp).alphabet_size as usize, size_of::<i32>()).cast();
    if (*rcp).comp0.is_null() {
        rcp = blast_res_comp_destruct(rcp);
        return rcp;
    }

    (*rcp).comp = (*rcp).comp0.offset(-((*sbp).alphabet_start as isize));

    rcp
}

/// Store the composition of a (query) string.
/// @param sbp needed for alphabet information [in]
/// @param rcp object to be filled in [in|out]
/// @param str sequence to have composition calculated for [in]
/// @param length length of sequence [in]
/// @return zero on success, 1 otherwise.
pub unsafe extern "C" fn blast_res_comp_str(
    sbp: *const BlastScoreBlk,
    rcp: *mut Blast_ResComp,
    str: *mut c_char,
    length: i32,
) -> i16 {
    let mut lp: *mut c_char;
    let mut lpmax: *mut c_char;
    let mut index: i16;
    let mut mask: u8;

    if sbp.is_null() || rcp.is_null() || str.is_null() {
        return 1;
    }

    if (*rcp).alphabet_code != (*sbp).alphabet_code {
        return 1;
    }

    /* For megablast, check only the first 4 bits of the sequence values */
    mask = (if (*sbp).protein_alphabet != 0 { 0xff } else { 0x0f }) as u8;

    /* comp0 starts at zero and extends for "num", comp is the same array, but
    "start_at" offset. */
    index = 0;
    while index < (*sbp).alphabet_size {
        *(*rcp).comp0.offset(index as isize) = 0;
        index += 1;
    }

    lp = str;
    lpmax = lp.offset(length as isize);
    while lp < lpmax {
        *(*rcp).comp.offset((*lp as i32 & mask as i32) as isize) += 1;
        lp = lp.add(1);
    }

    /* Don't count ambig. residues. */
    index = 0;
    while index < (*sbp).ambig_occupy {
        *(*rcp).comp.add(*(*sbp).ambiguous_res.offset(index as isize) as usize) = 0;
        index += 1;
    }

    0
}

/// Sets prob elements of Blast_ResFreq to zero
/// @param sbp needed for alphabet information [in]
/// @param rfp contains elements to be zeroed [in|out]
/// @return zero on success.
pub unsafe extern "C" fn blast_res_freq_clr(sbp: *const BlastScoreBlk, rfp: *mut Blast_ResFreq) -> i16 {
    let mut alphabet_max: i16;
    let mut index: i16;

    alphabet_max = ((*sbp).alphabet_start as i32 + (*sbp).alphabet_size as i32) as i16;
    index = (*sbp).alphabet_start;
    while index < alphabet_max {
        *(*rfp).prob.offset(index as isize) = 0.0;
        index += 1;
    }

    0
}

/// Calculate the residue frequencies associated with the provided ResComp
///  This function takes into account the composition of a given sequence
///  (expressed through rcp) rather than just doing it for a standard distribution.
/// @param sbp contains alphabet information [in]
/// @param rfp object to be filled in [in|out]
/// @param rcp object with composition information [in]
/// @return zero on success, 1 on failure
pub unsafe extern "C" fn blast_res_freq_res_comp(
    sbp: *const BlastScoreBlk,
    rfp: *mut Blast_ResFreq,
    rcp: *const Blast_ResComp,
) -> i16 {
    let mut alphabet_max: i16;
    let mut index: i16;
    let mut sum: f64 = 0.0;

    if rfp.is_null() || rcp.is_null() {
        return 1;
    }

    if (*rfp).alphabet_code != (*rcp).alphabet_code {
        return 1;
    }

    alphabet_max = ((*sbp).alphabet_start as i32 + (*sbp).alphabet_size as i32) as i16;
    index = (*sbp).alphabet_start;
    while index < alphabet_max {
        sum += *(*rcp).comp.offset(index as isize) as f64;
        index += 1;
    }

    if sum == 0.0 {
        blast_res_freq_clr(sbp, rfp);
        return 0;
    }

    index = (*sbp).alphabet_start;
    while index < alphabet_max {
        *(*rfp).prob.offset(index as isize) = *(*rcp).comp.offset(index as isize) as f64 / sum;
        index += 1;
    }

    0
}

/// Fills in residue frequences for a given sequence.
/// @param sbp needed for alphabet information [in]
/// @param rfp object to be populated [in|out]
/// @param string sequence for calculation [in]
/// @param length length of above sequence [in]
pub unsafe extern "C" fn blast_res_freq_string(
    sbp: *const BlastScoreBlk,
    rfp: *mut Blast_ResFreq,
    string: *mut c_char,
    length: i32,
) -> i16 {
    let mut rcp: *mut Blast_ResComp;

    rcp = blast_res_comp_new(sbp);

    blast_res_comp_str(sbp, rcp, string, length);

    blast_res_freq_res_comp(sbp, rfp, rcp);

    rcp = blast_res_comp_destruct(rcp);

    0
}

/// Check that the lo and hi score are within the allowed ranges
/// @param lo the lowest permitted value [in]
/// @param hi the highest permitted value [in]
/// @return zero on success, 1 otherwise
pub unsafe extern "C" fn blast_score_chk(lo: i32, hi: i32) -> i16 {
    if lo >= 0 || hi <= 0 || lo < BLAST_SCORE_MIN || hi > BLAST_SCORE_MAX {
        return 1;
    }

    if hi - lo > BLAST_SCORE_RANGE_MAX {
        return 1;
    }

    0
}

/// Creates a new structure to keep track of score frequencies for a scoring
/// system.
/// @param score_min Minimum score [in]
/// @param score_max Maximum score [in]
/// @return allocated and initialized pointer to Blast_ScoreFreq
pub unsafe extern "C" fn blast_score_freq_new(score_min: i32, score_max: i32) -> *mut Blast_ScoreFreq {
    let mut sfp: *mut Blast_ScoreFreq;
    let mut range: i32;

    if blast_score_chk(score_min, score_max) != 0 {
        return null_mut();
    }

    sfp = calloc(1, size_of::<Blast_ScoreFreq>()).cast();
    if sfp.is_null() {
        return null_mut();
    }

    range = score_max - score_min + 1;
    (*sfp).sprob = calloc(range as usize, size_of::<f64>()).cast();
    if (*sfp).sprob.is_null() {
        blast_score_freq_free(sfp);
        return null_mut();
    }

    (*sfp).sprob0 = (*sfp).sprob;
    (*sfp).sprob = (*sfp).sprob.offset(-(score_min as isize)); /* center around 0 */
    (*sfp).score_min = score_min;
    (*sfp).score_max = score_max;
    (*sfp).obs_max = 0;
    (*sfp).obs_min = (*sfp).obs_max;
    (*sfp).score_avg = 0.0;
    sfp
}

/// Calculates the score frequencies.
///
/// @param sbp object with scoring information [in]
/// @param sfp object to hold frequency information [in|out]
/// @param rfp1 letter frequencies for first sequence (query) [in]
/// @param rfp2 letter frequencies for second sequence (database) [in]
/// @return zero on success
pub unsafe extern "C" fn blast_score_freq_calc(
    sbp: *const BlastScoreBlk,
    sfp: *mut Blast_ScoreFreq,
    rfp1: *mut Blast_ResFreq,
    rfp2: *mut Blast_ResFreq,
) -> i16 {
    let mut matrix: *mut *mut i32;
    let mut score: i32;
    let mut obs_min: i32;
    let mut obs_max: i32;
    let mut score_sum: f64;
    let mut score_avg: f64;
    let mut alphabet_start: i16;
    let mut alphabet_end: i16;
    let mut index1: i16;
    let mut index2: i16;

    if sbp.is_null() || sfp.is_null() {
        return 1;
    }

    if (*sbp).loscore < (*sfp).score_min || (*sbp).hiscore > (*sfp).score_max {
        return 1;
    }

    score = (*sfp).score_min;
    while score <= (*sfp).score_max {
        *(*sfp).sprob.offset(score as isize) = 0.0;
        score += 1;
    }

    matrix = (*(*sbp).matrix).data;

    alphabet_start = (*sbp).alphabet_start;
    alphabet_end = (alphabet_start as i32 + (*sbp).alphabet_size as i32) as i16;
    index1 = alphabet_start;
    while index1 < alphabet_end {
        index2 = alphabet_start;
        while index2 < alphabet_end {
            score = *(*matrix.offset(index1 as isize)).offset(index2 as isize);
            if score >= (*sbp).loscore {
                *(*sfp).sprob.offset(score as isize) = fmuladd(
                    *(*rfp1).prob.offset(index1 as isize),
                    *(*rfp2).prob.offset(index2 as isize),
                    *(*sfp).sprob.offset(score as isize),
                );
            }
            index2 += 1;
        }
        index1 += 1;
    }

    score_sum = 0.0;
    obs_max = BLAST_SCORE_MIN;
    obs_min = obs_max;
    score = (*sfp).score_min;
    while score <= (*sfp).score_max {
        if *(*sfp).sprob.offset(score as isize) > 0.0 {
            score_sum += *(*sfp).sprob.offset(score as isize);
            obs_max = score;
            if obs_min == BLAST_SCORE_MIN {
                obs_min = score;
            }
        }
        score += 1;
    }
    (*sfp).obs_min = obs_min;
    (*sfp).obs_max = obs_max;

    score_avg = 0.0;
    if score_sum > 0.0001 || score_sum < -0.0001 {
        score = obs_min;
        while score <= obs_max {
            *(*sfp).sprob.offset(score as isize) /= score_sum;
            score_avg = fmuladd(score as f64, *(*sfp).sprob.offset(score as isize), score_avg);
            score += 1;
        }
    }
    (*sfp).score_avg = score_avg;

    0
}

/// The following procedure computes K. The input includes Lambda, H,
///  and an array of probabilities for each score.
///  There are distinct closed form for three cases:
///  1. high score is 1 low score is -1
///  2. high score is 1 low score is not -1
///  3. low score is -1, high score is not 1
///
/// Otherwise, in most cases the value is computed as:
/// -exp(-2.0*outerSum) / ((H/lambda)*(exp(-lambda) - 1)
/// The last term (exp(-lambda) - 1) can be computed in two different
/// ways depending on whether lambda is small or not.
/// outerSum is a sum of the terms
/// innerSum/j, where j is denoted by iterCounter in the code.
/// The sum is truncated when the new term innersum/j i sufficiently small.
/// innerSum is a weighted sum of the probabilities of
/// of achieving a total score i in a gapless alignment,
/// which we denote by P(i,j).
/// of exactly j characters. innerSum(j) has two parts
/// Sum over i < 0  P(i,j)exp(-i * lambda) +
/// Sum over i >=0  P(i,j)
/// The terms P(i,j) are computed by dynamic programming.
/// An earlier version was flawed in that ignored the special case 1
/// and tried to replace the tail of the computation of outerSum
/// by a geometric series, but the base of the geometric series
/// was not accurately estimated in some cases.
///
/// @param sfp object holding scoring frequency information [in]
/// @param lambda a Karlin-Altschul parameter [in]
/// @param H a Karlin-Altschul parameter [in]
/// @return K, another Karlin-Altschul parameter
pub unsafe extern "C" fn blast_karlin_l_hto_k(sfp: *mut Blast_ScoreFreq, mut lambda: f64, h: f64) -> f64 {
    /*The next array stores the probabilities of getting each possible
    score in an alignment of fixed length; the array is shifted
    during part of the computation, so that
    entry 0 is for score 0.  */
    let mut alignment_score_probabilities: *mut f64 = null_mut();
    let mut low: i32; /* Lowest score (must be negative) */
    let mut high: i32; /* Highest score (must be positive) */
    let mut range: i32; /* range of scores, computed as high - low*/
    let mut k: f64; /* local copy of K  to return*/
    let mut i: i32; /*loop index*/
    let mut iter_counter: i32; /*counter on iterations*/
    /*candidate divisor of all scores with
    non-zero probabilities*/
    let mut divisor: i32;
    /*highest and lowest possible alignment scores for current length*/
    let mut low_alignment_score: i32;
    let mut high_alignment_score: i32;
    let mut first: i32;
    let mut last: i32; /*loop indices for dynamic program*/
    let mut inner_sum: f64;
    let mut oldsum: f64;
    /* values of innerSum on previous
    iterations*/
    let mut oldsum2: f64;
    /* holds sum over j of (innerSum
    for iteration j/j)*/
    let mut outer_sum: f64;

    let mut score_avg: f64; /*average score*/
    /*first term to use in the closed form for the case where
    high == 1 or low == -1, but not both*/
    let mut first_term_closed_form: f64; /*usually store H/lambda*/
    let mut iterlimit: i32; /*upper limit on iterations*/
    /*lower limit on contributions
    to sum over scores*/
    let mut sumlimit: f64;

    /*array of score probabilities reindexed so that low is at index 0*/
    let mut prob_array_start_low: *mut f64;

    /*pointers used in dynamic program*/
    let mut ptr_p: *mut f64;
    let mut ptr1: *mut f64;
    let mut ptr2: *mut f64;
    let mut ptr1e: *mut f64;
    let mut exp_minus_lambda: f64; /*e^^(-Lambda) */

    if lambda <= 0.0 || h <= 0.0 {
        /* Theory dictates that H and lambda must be positive, so
         * return -1 to indicate an error */
        return -1.0;
    }

    /*Karlin-Altschul theory works only if the expected score
    is negative*/
    if (*sfp).score_avg >= 0.0 {
        return -1.0;
    }

    low = (*sfp).obs_min;
    high = (*sfp).obs_max;
    range = high - low;

    prob_array_start_low = (*sfp).sprob.offset(low as isize);
    /* Look for the greatest common divisor ("delta" in Appendix of PNAS 87 of
    Karlin&Altschul (1990) */
    i = 1;
    divisor = -low;
    while i <= range && divisor > 1 {
        if *prob_array_start_low.offset(i as isize) != 0.0 {
            divisor = blast_gcd(divisor, i);
        }
        i += 1;
    }

    high /= divisor;
    low /= divisor;
    lambda *= divisor as f64;

    range = high - low;

    first_term_closed_form = h / lambda;
    exp_minus_lambda = exp(-lambda);

    if low == -1 && high == 1 {
        k = (*(*sfp).sprob.offset((low * divisor) as isize)
            - *(*sfp).sprob.offset((high * divisor) as isize))
            * (*(*sfp).sprob.offset((low * divisor) as isize)
                - *(*sfp).sprob.offset((high * divisor) as isize))
            / *(*sfp).sprob.offset((low * divisor) as isize);
        return k;
    }

    if low == -1 || high == 1 {
        if high != 1 {
            score_avg = (*sfp).score_avg / divisor as f64;
            first_term_closed_form = score_avg * score_avg / first_term_closed_form;
        }
        return first_term_closed_form * (1.0 - exp_minus_lambda);
    }

    sumlimit = BLAST_KARLIN_K_SUMLIMIT_DEFAULT;
    iterlimit = BLAST_KARLIN_K_ITER_MAX;

    alignment_score_probabilities = calloc((iterlimit * range + 1) as usize, size_of::<f64>()).cast();
    if alignment_score_probabilities.is_null() {
        return -1.0;
    }

    outer_sum = 0.0;
    high_alignment_score = 0;
    low_alignment_score = high_alignment_score;
    oldsum2 = 1.0;
    oldsum = oldsum2;
    inner_sum = oldsum;
    *alignment_score_probabilities.add(0) = inner_sum;

    iter_counter = 0;
    while iter_counter < iterlimit && inner_sum > sumlimit {
        last = range;
        first = last;
        low_alignment_score += low;
        high_alignment_score += high;
        /*dynamic program to compute P(i,j)*/
        ptr_p = alignment_score_probabilities.offset((high_alignment_score - low_alignment_score) as isize);
        while ptr_p >= alignment_score_probabilities {
            ptr1 = ptr_p.offset(-(first as isize));
            ptr1e = ptr_p.offset(-(last as isize));
            ptr2 = prob_array_start_low.offset(first as isize);
            inner_sum = 0.0;
            while ptr1 >= ptr1e {
                inner_sum = fmuladd(*ptr1, *ptr2, inner_sum);
                ptr1 = ptr1.sub(1);
                ptr2 = ptr2.add(1);
            }
            if first != 0 {
                first -= 1;
            }
            if (ptr_p.offset_from(alignment_score_probabilities) as c_long) <= range as c_long {
                last -= 1;
            }
            *post_dec!(ptr_p) = inner_sum;
        }
        /* Horner's rule */
        inner_sum = *pre_inc!(ptr_p);
        i = low_alignment_score + 1;
        while i < 0 {
            inner_sum = fmuladd(inner_sum, exp_minus_lambda, *pre_inc!(ptr_p));
            i += 1;
        }
        inner_sum *= exp_minus_lambda;

        while i <= high_alignment_score {
            inner_sum += *pre_inc!(ptr_p);
            i += 1;
        }
        oldsum2 = oldsum;
        oldsum = inner_sum;
        outer_sum += {
            inner_sum /= pre_inc!(iter_counter) as f64;
            inner_sum
        };
    }
    /*old code assumed that the later terms in sum were
    asymptotically comparable to those of a geometric
    progression, and tried to speed up convergence by
    guessing the estimated ratio between sucessive terms
    and using the explicit terms of a geometric progression
    to speed up convergence. However, the assumption does not
    always hold, and convergenece of the above code is fast
    enough in practice*/
    /* Terms of geometric progression added for correction */
    /* fraction used to generate the
    geometric progression */
    k = -exp(-2.0 * outer_sum) / (first_term_closed_form * blast_expm1(-lambda));

    if !alignment_score_probabilities.is_null() {
        sfree!(alignment_score_probabilities);
    }

    k
}

/// Find positive solution to
///
///     sum_{i=low}^{high} exp(i lambda) * probs[i] = 1.
///
/// Note that this solution does not exist unless the average score is
/// negative and the largest score that occurs with nonzero probability
/// is positive.
///
/// @param probs         probabilities of a score occurring
/// @param d             the gcd of the possible scores. This equals 1 if
///                      the scores are not a lattice
/// @param low           the lowest possible score that occurs with
///                      nonzero probability
/// @param high          the highest possible score that occurs with
///                      nonzero probability.
/// @param lambda0       an initial guess for lambda
/// @param tolx          the tolerance to which lambda must be computed
/// @param itmax         the maximum number of times the function may be
///                      evaluated
/// @param maxNewton     the maximum permissible number of Newton
///                      iterations; after that the computation will proceed
///                      by bisection.
/// @param *itn          the number of iterations needed to compute Lambda,
///                      or itmax if Lambda could not be computed.
///
/// Let phi(lambda) =  sum_{i=low}^{high} exp(i lambda) - 1. Then
/// phi(lambda) may be written
///
///     phi(lambda) = exp(u lambda) f( exp(-lambda) )
///
/// where f(x) is a polynomial that has exactly two zeros, one at x = 1
/// and one at x = exp(-lambda).  It is simpler to solve this problem
/// in x = exp(-lambda) than it is to solve it in lambda, because we
/// know that for x, a solution lies in [0,1], and because Newton's
/// method is generally more stable and efficient for polynomials than
/// it is for exponentials.
///
/// For the most part, this function is a standard safeguarded Newton
/// iteration: define an interval of uncertainty [a,b] with f(a) > 0
/// and f(b) < 0 (except for the initial value b = 1, where f(b) = 0);
/// evaluate the function and use the sign of that value to shrink the
/// interval of uncertainty; compute a Newton step; and if the Newton
/// step suggests a point outside the interval of uncertainty or fails
/// to decrease the function sufficiently, then bisect.  There are
/// three further details needed to understand the algorithm:
///
/// 1)  If y the unique solution in [0,1], then f is positive to the left of
///     y, and negative to the right.  Therefore, we may determine whether
///     the Newton step -f(x)/f'(x) is moving toward, or away from, y by
///     examining the sign of f'(x).  If f'(x) >= 0, we bisect instead
///     of taking the Newton step.
/// 2)  There is a neighborhood around x = 1 for which f'(x) >= 0, so
///     (1) prevents convergence to x = 1 (and for a similar reason
///     prevents convergence to x = 0, if the function is incorrectly
///     called with probs[high] == 0).
/// 3)  Conditions like  fabs(p) < lambda_tolerance * x * (1-x) are used in
///     convergence criteria because these values translate to a bound
///     on the relative error in lambda.  This is proved in the
///     "Blast Scoring Parameters" document that accompanies the BLAST
///     code.
///
/// The iteration on f(x) is robust and doesn't overflow; defining a
/// robust safeguarded Newton iteration on phi(lambda) that cannot
/// converge to lambda = 0 and that is protected against overflow is
/// more difficult.  So (despite the length of this comment) the Newton
/// iteration on f(x) is the simpler solution.
pub unsafe extern "C" fn nlm_karlin_lambda_nr(
    probs: *mut f64,
    d: i32,
    low: i32,
    high: i32,
    lambda0: f64,
    tolx: f64,
    itmax: i32,
    max_newton: i32,
    itn: *mut i32,
) -> f64 {
    let mut k: i32;
    let mut x0: f64;
    let mut x: f64;
    let mut a: f64 = 0.0;
    let mut b: f64 = 1.0;
    let mut f: f64 = 4.0; /* Larger than any possible value of the poly in [0,1] */
    let mut is_newton: i32 = 0; /* we haven't yet taken a Newton step. */

    debug_assert!(d > 0);

    x0 = exp(-lambda0);
    x = if 0.0 < x0 && x0 < 1.0 { x0 } else { 0.5 };

    k = 0;
    while k < itmax {
        /* all iteration indices k */
        let mut i: i32;
        let mut g: f64;
        let fold: f64 = f;
        let was_newton: i32 = is_newton; /* If true, then the previous step was a */
        /* Newton step */
        is_newton = 0; /* Assume that this step is not */

        /* Horner's rule for evaluating a polynomial and its derivative */
        g = 0.0;
        f = *probs.offset(low as isize);
        i = low + d;
        while i < 0 {
            g = fmuladd(x, g, f);
            f = fmuladd(f, x, *probs.offset(i as isize));
            i += d;
        }
        g = fmuladd(x, g, f);
        f = fmuladd(f, x, *probs.add(0)) - 1.0;
        i = d;
        while i <= high {
            g = fmuladd(x, g, f);
            f = fmuladd(f, x, *probs.offset(i as isize));
            i += d;
        }
        /* End Horner's rule */
        if f > 0.0 {
            a = x; /* move the left endpoint */
        } else if f < 0.0 {
            b = x; /* move the right endpoint */
        } else {
            /* f == 0 */
            break; /* x is an exact solution */
        }
        if b - a < 2.0 * a * (1.0 - b) * tolx {
            /* The midpoint of the interval converged */
            x = (a + b) / 2.0;
            break;
        }

        if k >= max_newton || was_newton != 0 && f.abs() > 0.9 * fold.abs() || g >= 0.0 {
            /* If convergence of Newton's method appears to be failing; or */
            /* if the previous iteration was a Newton step but didn't decrease
             * f sufficiently; or */
            /* if a Newton step will move us away from the desired solution */
            /* then */
            /* bisect */
            x = (a + b) / 2.0;
        } else {
            /* try a Newton step */
            let p: f64 = -f / g;
            let y: f64 = x + p;
            if y <= a || y >= b {
                /* The proposed iterate is not in (a,b) */
                x = (a + b) / 2.0;
            } else {
                /* The proposed iterate is in (a,b). Accept it. */
                is_newton = 1;
                x = y;
                if p.abs() < tolx * x * (1.0 - x) {
                    break; /* Converged */
                }
            } /* else the proposed iterate is in (a,b) */
        } /* else try a Newton step. */
        k += 1;
    } /* end for all iteration indices k */
    *itn = k;
    -log(x) / d as f64
}

/// Calculates the parameter Lambda given an initial guess for its value
pub unsafe extern "C" fn blast_karlin_lambda_nr(sfp: *mut Blast_ScoreFreq, initial_lambda_guess: f64) -> f64 {
    let mut low: i32; /* Lowest score (must be negative)  */
    let mut high: i32; /* Highest score (must be positive) */
    let mut itn: i32 = 0;
    let mut i: i32;
    let mut d: i32;
    let mut sprob: *mut f64;
    let mut return_value: f64;

    low = (*sfp).obs_min;
    high = (*sfp).obs_max;
    if (*sfp).score_avg >= 0.0 {
        /* Expected score must be negative */
        return -1.0;
    }
    if blast_score_chk(low, high) != 0 {
        return -1.0;
    }

    sprob = (*sfp).sprob;
    /* Find greatest common divisor of all scores */
    i = 1;
    d = -low;
    while i <= high - low && d > 1 {
        if *sprob.offset((i + low) as isize) != 0.0 {
            d = blast_gcd(d, i);
        }
        i += 1;
    }
    return_value = nlm_karlin_lambda_nr(
        sprob,
        d,
        low,
        high,
        initial_lambda_guess,
        BLAST_KARLIN_LAMBDA_ACCURACY_DEFAULT,
        20,
        20 + BLAST_KARLIN_LAMBDA_ITER_DEFAULT,
        &raw mut itn,
    );

    return_value
}

/// Calculate H, the relative entropy of the p's and q's
///
/// @param sfp object containing scoring frequency information [in]
/// @param lambda a Karlin-Altschul parameter [in]
/// @return H, a Karlin-Altschul parameter
pub unsafe extern "C" fn blast_karlin_lto_h(sfp: *mut Blast_ScoreFreq, lambda: f64) -> f64 {
    let mut score: i32;
    let mut h: f64;
    let mut etonlam: f64;
    let mut sum: f64;
    let mut scale: f64;

    let probs: *mut f64 = (*sfp).sprob;
    let low: i32 = (*sfp).obs_min;
    let high: i32 = (*sfp).obs_max;

    if lambda < 0.0 {
        return -1.0;
    }
    if blast_score_chk(low, high) != 0 {
        return -1.0;
    }

    etonlam = exp(-lambda);
    sum = low as f64 * *probs.offset(low as isize);
    score = low + 1;
    while score <= high {
        sum = fmuladd(score as f64, *probs.offset(score as isize), etonlam * sum);
        score += 1;
    }

    scale = blast_powi(etonlam, high);
    if scale > 0.0 {
        h = lambda * sum / scale;
    } else {
        /* Underflow of exp( -lambda * high ) */
        h = lambda * exp(fmuladd(lambda, high as f64, log(sum)));
    }
    h
}

/// Statistical Significance Parameter Subroutine ****************
///
/// Version 1.0     February 2, 1990
/// Version 1.2     July 6,     1990
///
/// Program by:     Stephen Altschul
///
/// Address:        National Center for Biotechnology Information
/// National Library of Medicine
/// National Institutes of Health
/// Bethesda, MD  20894
///
/// Internet:       altschul@ncbi.nlm.nih.gov
///
/// See:  Karlin, S. & Altschul, S.F. "Methods for Assessing the Statistical
/// Significance of Molecular Sequence Features by Using General Scoring
/// Schemes,"  Proc. Natl. Acad. Sci. USA 87 (1990), 2264-2268.
///
/// Computes the parameters lambda and K for use in calculating the
/// statistical significance of high-scoring segments or subalignments.
///
/// The scoring scheme must be integer valued.  A positive score must be
/// possible, but the expected (mean) score must be negative.
///
/// A program that calls this routine must provide the value of the lowest
/// possible score, the value of the greatest possible score, and a pointer
/// to an array of probabilities for the occurrence of all scores between
/// these two extreme scores.  For example, if score -2 occurs with
/// probability 0.7, score 0 occurs with probability 0.1, and score 3
/// occurs with probability 0.2, then the subroutine must be called with
/// low = -2, high = 3, and pr pointing to the array of values
/// { 0.7, 0.0, 0.1, 0.0, 0.0, 0.2 }.  The calling program must also provide
/// pointers to lambda and K; the subroutine will then calculate the values
/// of these two parameters.  In this example, lambda=0.330 and K=0.154.
///
/// The parameters lambda and K can be used as follows.  Suppose we are
/// given a length N random sequence of independent letters.  Associated
/// with each letter is a score, and the probabilities of the letters
/// determine the probability for each score.  Let S be the aggregate score
/// of the highest scoring contiguous segment of this sequence.  Then if N
/// is sufficiently large (greater than 100), the following bound on the
/// probability that S is greater than or equal to x applies:
///
/// P( S >= x )   <=   1 - exp [ - KN exp ( - lambda * x ) ].
///
/// In other words, the p-value for this segment can be written as
/// 1-exp[-KN*exp(-lambda*S)].
///
/// This formula can be applied to pairwise sequence comparison by assigning
/// scores to pairs of letters (e.g. amino acids), and by replacing N in the
/// formula with N*M, where N and M are the lengths of the two sequences
/// being compared.
///
/// In addition, letting y = KN*exp(-lambda*S), the p-value for finding m
/// distinct segments all with score >= S is given by:
///
/// 2             m-1           -y
/// 1 - [ 1 + y + y /2! + ... + y   /(m-1)! ] e
///
/// Notice that for m=1 this formula reduces to 1-exp(-y), which is the same
/// as the previous formula.
pub unsafe extern "C" fn blast_karlin_blk_ungapped_calc(
    kbp: *mut Blast_KarlinBlk,
    sfp: *mut Blast_ScoreFreq,
) -> i16 {
    'err_exit: {
        if kbp.is_null() || sfp.is_null() {
            return 1;
        }

        /* Calculate the parameter Lambda */
        (*kbp).lambda = blast_karlin_lambda_nr(sfp, BLAST_KARLIN_LAMBDA0_DEFAULT);
        if (*kbp).lambda < 0.0 {
            break 'err_exit;
        }

        /* Calculate H */
        (*kbp).h = blast_karlin_lto_h(sfp, (*kbp).lambda);
        if (*kbp).h < 0.0 {
            break 'err_exit;
        }

        /* Calculate K and log(K) */
        (*kbp).k = blast_karlin_l_hto_k(sfp, (*kbp).lambda, (*kbp).h);
        if (*kbp).k < 0.0 {
            break 'err_exit;
        }
        (*kbp).log_k = log((*kbp).k);

        /* Normal return */
        return 0;
    }
    (*kbp).k = -1.0;
    (*kbp).h = (*kbp).k;
    (*kbp).lambda = (*kbp).h;
    (*kbp).log_k = HUGE_VAL;
    1
}

/// Calculate and fill the ungapped Karlin-Altschul parameters in the
/// BlastScoreBlk structure (fields kbp_std, kbp_psi, and kbp of that structure).
/// @param program BLAST program type, needed to decide whether to substitute
///                ideal values. [in]
/// @param sbp Scoring block to work with [in] [out]
/// @param query Buffer containing (concatenated) query sequence [in]
/// @param query_info Information about offsets of concatenated queries [in]
/// @param blast_message returns queries that could not be processed [out]
/// @return 0 if ungapped Karlin-Altschul parameters could be calculated for
///        all of the query sequence's contexts; 1 if any of the contexts
///        failed (but all others will be populated).
pub unsafe extern "C" fn blast_score_blk_kbp_ungapped_calc(
    program: EBlastProgramType,
    sbp: *mut BlastScoreBlk,
    query: *mut u8,
    query_info: *const BlastQueryInfo,
    blast_message: *mut *mut Blast_Message,
) -> i16 {
    let mut status: i16 = 0;
    let mut context: i32; /* loop variable. */
    let mut rfp: *mut Blast_ResFreq;
    let mut stdrfp: *mut Blast_ResFreq;
    let contexts: *mut BlastContextInfo = (*query_info).contexts;
    let check_ideal: Boolean = (program == eBlastTypeBlastx
        || program == eBlastTypeTblastx
        || program == eBlastTypeRpsTblastn) as Boolean;
    let mut valid_context: Boolean = FALSE;

    debug_assert!(!contexts.is_null());

    /* Ideal Karlin block is filled unconditionally. */
    status = blast_score_blk_kbp_ideal_calc(sbp);
    if status != 0 {
        return status;
    }

    stdrfp = blast_res_freq_new(sbp);
    blast_res_freq_std_comp(sbp, stdrfp);
    rfp = blast_res_freq_new(sbp);

    context = (*query_info).first_context;
    while context <= (*query_info).last_context {
        let mut context_offset: i32;
        let mut query_length: i32;
        let mut buffer: *mut u8; /* holds sequence */
        let mut kbp: *mut Blast_KarlinBlk;
        let mut loop_status: i16; /* status flag for functions in this loop. */

        if (*contexts.offset(context as isize)).is_valid == 0 {
            context += 1;
            continue;
        }

        query_length = (*contexts.offset(context as isize)).query_length;
        context_offset = (*contexts.offset(context as isize)).query_offset;
        buffer = query.offset(context_offset as isize);

        blast_res_freq_string(sbp, rfp, buffer.cast(), query_length);
        *(*sbp).sfp.offset(context as isize) = blast_score_freq_new((*sbp).loscore, (*sbp).hiscore);
        blast_score_freq_calc(sbp, *(*sbp).sfp.offset(context as isize), rfp, stdrfp);
        kbp = blast_karlin_blk_new();
        *(*sbp).kbp_std.offset(context as isize) = kbp;
        loop_status = blast_karlin_blk_ungapped_calc(kbp, *(*sbp).sfp.offset(context as isize));
        if loop_status != 0 {
            (*contexts.offset(context as isize)).is_valid = FALSE;
            *(*sbp).sfp.offset(context as isize) =
                blast_score_freq_free(*(*sbp).sfp.offset(context as isize));
            *(*sbp).kbp_std.offset(context as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_std.offset(context as isize));
            if blast_query_is_translated(program) == 0 {
                blast_message_write(
                    blast_message,
                    eBlastSevWarning,
                    context,
                    kBlastErrMsg_CantCalculateUngappedKAParams,
                );
            }
            context += 1;
            continue;
        }
        /* For searches with translated queries, check whether ideal values
        should be substituted instead of calculated values, so a more
        conservative (smaller) Lambda is used. */
        if check_ideal != 0 && (*kbp).lambda >= (*(*sbp).kbp_ideal).lambda {
            blast_karlin_blk_copy(kbp, (*sbp).kbp_ideal);
        }

        *(*sbp).kbp_psi.offset(context as isize) = blast_karlin_blk_new();
        loop_status = blast_karlin_blk_ungapped_calc(
            *(*sbp).kbp_psi.offset(context as isize),
            *(*sbp).sfp.offset(context as isize),
        );
        if loop_status != 0 {
            (*contexts.offset(context as isize)).is_valid = FALSE;
            *(*sbp).sfp.offset(context as isize) =
                blast_score_freq_free(*(*sbp).sfp.offset(context as isize));
            *(*sbp).kbp_std.offset(context as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_std.offset(context as isize));
            *(*sbp).kbp_psi.offset(context as isize) =
                blast_karlin_blk_free(*(*sbp).kbp_psi.offset(context as isize));
            context += 1;
            continue;
        }
        valid_context = TRUE;
        context += 1;
    }

    rfp = blast_res_freq_free(rfp);
    stdrfp = blast_res_freq_free(stdrfp);

    if valid_context == FALSE {
        /* No valid contexts were found. */
        /* Message for non-translated search issued above. */
        if blast_query_is_translated(program) != 0 {
            blast_message_write(
                blast_message,
                eBlastSevWarning,
                kBlastMessageNoContext,
                kBlastErrMsg_CantCalculateUngappedKAParams,
            );
        }
        status = 1; /* Not a single context was valid. */
    }

    /* Set ungapped Blast_KarlinBlk* alias */
    (*sbp).kbp = if blast_query_is_pssm(program) != 0 { (*sbp).kbp_psi } else { (*sbp).kbp_std };

    status
}

/// Calculates the Karlin-Altschul parameters assuming standard residue
/// compositions for the query and subject sequences. It populates the kbp_ideal
/// field of its sbp argument. This is used if the query is translated and the
/// calculated (real) Karlin parameters are bad, as they're calculated for
/// non-coding regions.
/// @param sbp ScoreBlk used to calculate "ideal" values. [in|out]
/// @return 0 on success, 1 on failure
pub unsafe extern "C" fn blast_score_blk_kbp_ideal_calc(sbp: *mut BlastScoreBlk) -> i16 {
    let mut stdrfp: *mut Blast_ResFreq = null_mut();
    let mut sfp: *mut Blast_ScoreFreq = null_mut();
    let mut status: i16 = 0;

    if sbp.is_null() {
        status = 1;
        return status;
    }

    stdrfp = blast_res_freq_new(sbp);
    blast_res_freq_std_comp(sbp, stdrfp);
    sfp = blast_score_freq_new((*sbp).loscore, (*sbp).hiscore);
    blast_score_freq_calc(sbp, sfp, stdrfp, stdrfp);
    (*sbp).kbp_ideal = blast_karlin_blk_new();
    blast_karlin_blk_ungapped_calc((*sbp).kbp_ideal, sfp);

    stdrfp = blast_res_freq_free(stdrfp);
    sfp = blast_score_freq_free(sfp);

    status
}

/// Creates the Karlin Block.
pub unsafe extern "C" fn blast_karlin_blk_new() -> *mut Blast_KarlinBlk {
    let mut kbp: *mut Blast_KarlinBlk;

    kbp = calloc(1, size_of::<Blast_KarlinBlk>()).cast();

    kbp
}

/// Copies contents of one Karlin block to another. Both must be allocated
/// before this function is called.
/// @param kbp_to Karlin block to copy values to [in] [out]
/// @param kbp_from Karlin block to copy values from [in]
/// @return 0 on success; -1 if either argument is NULL on input.
pub unsafe extern "C" fn blast_karlin_blk_copy(
    kbp_to: *mut Blast_KarlinBlk,
    kbp_from: *mut Blast_KarlinBlk,
) -> i16 {
    if kbp_to.is_null() || kbp_from.is_null() {
        return -1;
    }

    (*kbp_to).lambda = (*kbp_from).lambda;
    (*kbp_to).k = (*kbp_from).k;
    (*kbp_to).log_k = (*kbp_from).log_k;
    (*kbp_to).h = (*kbp_from).h;
    (*kbp_to).param_c = (*kbp_from).param_c;
    0
}

/// Deallocates MatrixInfo as well as name string.
/// @param matrix_info the object to be deallocated [in]
/// @return NULL pointer
pub unsafe extern "C" fn matrix_info_destruct(mut matrix_info: *mut MatrixInfo) -> *mut MatrixInfo {
    if matrix_info.is_null() {
        return null_mut();
    }

    sfree!((*matrix_info).name);
    sfree!(matrix_info);
    null_mut()
}

/// Allocates New MatrixInfo*
/// @param name name of matrix [in]
/// @param values array contains information about a matrix [in]
/// @param prefs contains information on a which values are preferred [in]
/// @param max_number size of those arrays [in]
/// @return pointer to the allocated MatrixInfo
pub unsafe extern "C" fn matrix_info_new(
    name: *const c_char,
    values: *mut array_of_8,
    prefs: *mut i32,
    max_number: i32,
) -> *mut MatrixInfo {
    let mut matrix_info: *mut MatrixInfo;

    matrix_info = calloc(1, size_of::<MatrixInfo>()).cast();
    (*matrix_info).name = strdup(name);
    (*matrix_info).values = values;
    (*matrix_info).prefs = prefs;
    (*matrix_info).max_number_values = max_number;

    matrix_info
}

/// Free linked list of MatrixValues and all associated data
/// @param vnp linked list of MatrixValues [in]
/// @return NULL pointer
pub unsafe extern "C" fn blast_matrix_values_destruct(mut vnp: *mut ListNode) -> *mut ListNode {
    let mut head: *mut ListNode;

    head = vnp;
    while !vnp.is_null() {
        matrix_info_destruct((*vnp).ptr.cast());
        vnp = (*vnp).next;
    }

    head = list_node_free(head);

    head
}

/// Loads all the matrix values, returns a ListNode* chain that contains
///  MatrixInfo*'s.
/// @return list of MatrixInfos.
pub unsafe extern "C" fn blast_load_matrix_values(standard_only: Boolean) -> *mut ListNode {
    let mut matrix_info: *mut MatrixInfo;
    let mut retval: *mut ListNode = null_mut();

    matrix_info = matrix_info_new(
        c"BLOSUM80".as_ptr(),
        blosum80_values.as_ptr().cast_mut(),
        blosum80_prefs.as_ptr().cast_mut(),
        BLOSUM80_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"BLOSUM62".as_ptr(),
        blosum62_values.as_ptr().cast_mut(),
        blosum62_prefs.as_ptr().cast_mut(),
        BLOSUM62_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"BLOSUM50".as_ptr(),
        blosum50_values.as_ptr().cast_mut(),
        blosum50_prefs.as_ptr().cast_mut(),
        BLOSUM50_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"BLOSUM45".as_ptr(),
        blosum45_values.as_ptr().cast_mut(),
        blosum45_prefs.as_ptr().cast_mut(),
        BLOSUM45_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"PAM250".as_ptr(),
        pam250_values.as_ptr().cast_mut(),
        pam250_prefs.as_ptr().cast_mut(),
        PAM250_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"BLOSUM90".as_ptr(),
        blosum90_values.as_ptr().cast_mut(),
        blosum90_prefs.as_ptr().cast_mut(),
        BLOSUM90_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"PAM30".as_ptr(),
        pam30_values.as_ptr().cast_mut(),
        pam30_prefs.as_ptr().cast_mut(),
        PAM30_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    matrix_info = matrix_info_new(
        c"PAM70".as_ptr(),
        pam70_values.as_ptr().cast_mut(),
        pam70_prefs.as_ptr().cast_mut(),
        PAM70_VALUES_MAX,
    );
    list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());

    if standard_only == 0 {
        matrix_info = matrix_info_new(
            c"IDENTITY".as_ptr(),
            prot_idenity_values.as_ptr().cast_mut(),
            prot_identity_prefs.as_ptr().cast_mut(),
            PROT_IDENTITY_VALUES_MAX,
        );
        list_node_add_pointer(&raw mut retval, 0, matrix_info.cast());
    }

    retval
}

/// Obtains arrays of the allowed opening and extension penalties for gapped BLAST for
/// the given matrix.  Also obtains arrays of Lambda, K, and H.  Any of these fields that
/// are not required should be set to NULL.  The Int2 return value is the length of the arrays.
/// @param matrix name of the matrix [in]
/// @param open gap existence parameter [in|out]
/// @param extension cost to extend a gap by one letter [in|out]
/// @param lambda Karlin-Altschul parameter [in|out]
/// @param K Karlin-Altschul parameter [in|out]
/// @param H Karlin-Altschul parameter [in|out]
/// @param alpha Karlin-Altschul parameter [in|out]
/// @param beta Karlin-Altschul parameter [in|out]
/// @param pref_flags describes preferred values [in|out]
/// @return maximum number of values (length of arrays).
pub unsafe extern "C" fn blast_get_matrix_values(
    matrix: *const c_char,
    open: *mut *mut i32,
    extension: *mut *mut i32,
    lambda: *mut *mut f64,
    k: *mut *mut f64,
    h: *mut *mut f64,
    alpha: *mut *mut f64,
    beta: *mut *mut f64,
    pref_flags: *mut *mut i32,
) -> i16 {
    let mut values: *mut array_of_8 = null_mut();
    let mut found_matrix: Boolean = FALSE;
    let mut index: i32;
    let mut max_number_values: i32 = 0;
    let mut open_array: *mut i32 = null_mut();
    let mut extension_array: *mut i32 = null_mut();
    let mut pref_flags_array: *mut i32 = null_mut();
    let mut prefs: *mut i32 = null_mut();
    let mut lambda_array: *mut f64 = null_mut();
    let mut k_array: *mut f64 = null_mut();
    let mut h_array: *mut f64 = null_mut();
    let mut alpha_array: *mut f64 = null_mut();
    let mut beta_array: *mut f64 = null_mut();
    let mut matrix_info: *mut MatrixInfo;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;

    if matrix.is_null() {
        return 0;
    }

    head = blast_load_matrix_values(FALSE);
    vnp = head;

    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        if strcasecmp((*matrix_info).name, matrix) == 0 {
            values = (*matrix_info).values;
            max_number_values = (*matrix_info).max_number_values;
            prefs = (*matrix_info).prefs;
            found_matrix = TRUE;
            break;
        }
        vnp = (*vnp).next;
    }

    if found_matrix != 0 {
        if !open.is_null() {
            open_array = calloc(max_number_values as usize, size_of::<i32>()).cast();
            *open = open_array;
        }
        if !extension.is_null() {
            extension_array = calloc(max_number_values as usize, size_of::<i32>()).cast();
            *extension = extension_array;
        }
        if !lambda.is_null() {
            lambda_array = calloc(max_number_values as usize, size_of::<f64>()).cast();
            *lambda = lambda_array;
        }
        if !k.is_null() {
            k_array = calloc(max_number_values as usize, size_of::<f64>()).cast();
            *k = k_array;
        }
        if !h.is_null() {
            h_array = calloc(max_number_values as usize, size_of::<f64>()).cast();
            *h = h_array;
        }
        if !alpha.is_null() {
            alpha_array = calloc(max_number_values as usize, size_of::<f64>()).cast();
            *alpha = alpha_array;
        }
        if !beta.is_null() {
            beta_array = calloc(max_number_values as usize, size_of::<f64>()).cast();
            *beta = beta_array;
        }
        if !pref_flags.is_null() {
            pref_flags_array = calloc(max_number_values as usize, size_of::<i32>()).cast();
            *pref_flags = pref_flags_array;
        }

        index = 0;
        while index < max_number_values {
            if !open.is_null() {
                *open_array.offset(index as isize) = (*values.offset(index as isize))[0] as i32;
            }
            if !extension.is_null() {
                *extension_array.offset(index as isize) = (*values.offset(index as isize))[1] as i32;
            }
            /* decline_align value is skipped */
            if !lambda.is_null() {
                *lambda_array.offset(index as isize) = (*values.offset(index as isize))[3];
            }
            if !k.is_null() {
                *k_array.offset(index as isize) = (*values.offset(index as isize))[4];
            }
            if !h.is_null() {
                *h_array.offset(index as isize) = (*values.offset(index as isize))[5];
            }
            if !alpha.is_null() {
                *alpha_array.offset(index as isize) = (*values.offset(index as isize))[6];
            }
            if !beta.is_null() {
                *beta_array.offset(index as isize) = (*values.offset(index as isize))[7];
            }
            if !pref_flags.is_null() {
                *pref_flags_array.offset(index as isize) = *prefs.offset(index as isize);
            }
            index += 1;
        }
    }

    blast_matrix_values_destruct(head);

    max_number_values as i16
}

/// Extract the alpha and beta settings for this matrixName, and these
/// gap open and gap extension costs
pub unsafe extern "C" fn blast_get_alpha_beta(
    matrix_name: *const c_char,
    alpha: *mut f64,
    beta: *mut f64,
    gapped: Boolean,
    gap_open: i32,
    gap_extend: i32,
    kbp_ungapped: *const Blast_KarlinBlk,
) {
    let mut gap_open_arr: *mut i32 = core::ptr::null_mut();
    let mut gap_extend_arr: *mut i32 = core::ptr::null_mut();
    let mut pref_flags: *mut i32 = core::ptr::null_mut();
    let mut alpha_arr: *mut f64 = core::ptr::null_mut();
    let mut beta_arr: *mut f64 = core::ptr::null_mut();
    let mut num_values: i16;
    let mut i: i32; /*loop index*/

    num_values = blast_get_matrix_values(
        matrix_name,
        &raw mut gap_open_arr,
        &raw mut gap_extend_arr,
        null_mut(),
        null_mut(),
        null_mut(),
        &raw mut alpha_arr,
        &raw mut beta_arr,
        &raw mut pref_flags,
    );

    if gapped != 0 {
        if 0 == gap_open && 0 == gap_extend {
            i = 1;
            while i < num_values as i32 {
                if *pref_flags.offset(i as isize) == BLAST_MATRIX_BEST {
                    *alpha = *alpha_arr.offset(i as isize);
                    *beta = *beta_arr.offset(i as isize);
                    break;
                }
                i += 1;
            }
        } else {
            i = 1;
            while i < num_values as i32 {
                if *gap_open_arr.offset(i as isize) == gap_open
                    && *gap_extend_arr.offset(i as isize) == gap_extend
                {
                    *alpha = *alpha_arr.offset(i as isize);
                    *beta = *beta_arr.offset(i as isize);
                    break;
                }
                i += 1;
            }
        }
    } else if num_values > 0 {
        *alpha = *alpha_arr.add(0);
        *beta = *beta_arr.add(0);
    } else {
        *alpha = (*kbp_ungapped).lambda / (*kbp_ungapped).h;
        *beta = 0.0;
    }

    sfree!(gap_open_arr);
    sfree!(gap_extend_arr);
    sfree!(pref_flags);
    sfree!(alpha_arr);
    sfree!(beta_arr);
}

/// Splits an ArrayOf8 into two arrays of supported gap costs.  One is for non-affine
/// (megablast linear values) and the other is for standard (typically affine) values.
/// @param input the array to be split [in]
/// @param normal the standard (typically affine) values [out]
/// @param non_affine the megablast (linear) values [out]
/// @param split Boolean specifying whether the non-affine values are populated [out]
/// @return 0 on success, -1 on error
pub unsafe extern "C" fn s_split_array_of8(
    input: *const array_of_8,
    normal: *mut *const array_of_8,
    non_affine: *mut *const array_of_8,
    split: *mut Boolean,
) -> i16 {
    if input.is_null() || normal.is_null() || non_affine.is_null() {
        return -1;
    }

    *normal = null();
    *non_affine = null();

    if (*input.add(0))[0] == 0.0 && (*input.add(0))[1] == 0.0 {
        *normal = input.add(1);
        *non_affine = input;
        *split = TRUE;
    } else {
        *normal = input;
        *split = FALSE;
    }
    0
}

/// Adjust Lambda and H if reward and penalty have a non-1 gcd.
/// the two arrays (normal and linear) should be filled in with values already.
/// @param normal the values for normal (e.g, "affine") gap costs [in|out]
/// @param linear specialized values used for megablast [in|out]
/// @param size Number of supported combinations for this match/mismatch pair [out]
/// @param gap_existence_max start of infinite regime for gap existence [in|out]
/// @param gap_extend_max start of infinite regime for gap extension [in|out]
/// @param divisor divisor for gap costs [out]
pub unsafe extern "C" fn s_adjust_gap_parameters_by_gcd(
    normal: *mut array_of_8,
    linear: *mut array_of_8,
    size: i32,
    gap_existence_max: *mut i32,
    gap_extend_max: *mut i32,
    divisor: i32,
) -> i16 {
    if divisor == 1 {
        return 0;
    }

    if size <= 0 {
        return 1;
    }

    *gap_existence_max *= divisor;
    *gap_extend_max *= divisor;

    if !normal.is_null() {
        let mut i: i32;

        i = 0;
        while i < size {
            /* divide lambda and alpha by divisor. */
            /* multiply gap existence and extension by divisor. */
            (*normal.offset(i as isize))[0] *= divisor as f64;
            (*normal.offset(i as isize))[1] *= divisor as f64;
            (*normal.offset(i as isize))[2] /= divisor as f64;
            (*normal.offset(i as isize))[5] /= divisor as f64;
            i += 1;
        }
    }
    if !linear.is_null() {
        /* divide lambda and alpha by divisor. */
        (*linear.add(0))[0] *= divisor as f64;
        (*linear.add(0))[1] *= divisor as f64;
        (*linear.add(0))[2] /= divisor as f64;
        (*linear.add(0))[5] /= divisor as f64;
    }

    0
}

/// Returns the array of values corresponding to the given match/mismatch
/// scores, the number of supported gap cost combinations and thresholds for
/// the gap costs, beyond which the ungapped statistics can be applied.
/// @param reward Match reward score [in]
/// @param penalty Mismatch penalty score [in]
/// @param array_size Number of supported combinations for this match/mismatch
///                   pair [out]
/// @param normal the values for normal (e.g, "affine") gap costs [out]
/// @param non_affine specialized values used for megablast [out]
/// @param gap_open_max Gap opening cost threshold for infinite gap costs [out]
/// @param gap_extend_max Gap extension cost threshold for infinite gap costs [out]
/// @param round_down if set to TRUE only even scores should be used for calculation
///    of expect value or bit scores [out]
/// @param error_return Pointer to error message [out]
/// @return zero on success, other values if error
pub unsafe extern "C" fn s_get_nucl_values_array(
    mut reward: i32,
    mut penalty: i32,
    array_size: *mut i32,
    normal: *mut *mut array_of_8,
    non_affine: *mut *mut array_of_8,
    gap_open_max: *mut i32,
    gap_extend_max: *mut i32,
    round_down: *mut Boolean,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut status: i16 = 0;
    let mut k_values: *const array_of_8 = null();
    let mut k_values_non_affine: *const array_of_8 = null();
    let mut split: Boolean = FALSE;
    let divisor: i32 = blast_gcd(reward, penalty);

    *round_down = FALSE;

    *array_size = 0;
    *normal = null_mut();
    *non_affine = null_mut();

    if divisor != 1 {
        reward /= divisor;
        penalty /= divisor;
    }

    if reward == 1 && penalty == -5 {
        status = s_split_array_of8(
            blastn_values_1_5.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_1_5) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 3;
        *gap_extend_max = 3;
    } else if reward == 1 && penalty == -4 {
        status = s_split_array_of8(
            blastn_values_1_4.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_1_4) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 2;
        *gap_extend_max = 2;
    } else if reward == 2 && penalty == -7 {
        status = s_split_array_of8(
            blastn_values_2_7.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *round_down = TRUE;
        *array_size = (size_of_val(&blastn_values_2_7) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 4;
        *gap_extend_max = 4;
    } else if reward == 1 && penalty == -3 {
        status = s_split_array_of8(
            blastn_values_1_3.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_1_3) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 2;
        *gap_extend_max = 2;
    } else if reward == 2 && penalty == -5 {
        status = s_split_array_of8(
            blastn_values_2_5.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *round_down = TRUE;
        *array_size = (size_of_val(&blastn_values_2_5) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 4;
        *gap_extend_max = 4;
    } else if reward == 1 && penalty == -2 {
        status = s_split_array_of8(
            blastn_values_1_2.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_1_2) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 2;
        *gap_extend_max = 2;
    } else if reward == 2 && penalty == -3 {
        status = s_split_array_of8(
            blastn_values_2_3.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *round_down = TRUE;
        *array_size = (size_of_val(&blastn_values_2_3) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 6;
        *gap_extend_max = 4;
    } else if reward == 3 && penalty == -4 {
        status = s_split_array_of8(
            blastn_values_3_4.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *round_down = TRUE;
        *array_size = (size_of_val(&blastn_values_3_4) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 6;
        *gap_extend_max = 3;
    } else if reward == 1 && penalty == -1 {
        status = s_split_array_of8(
            blastn_values_1_1.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_1_1) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 4;
        *gap_extend_max = 2;
    } else if reward == 3 && penalty == -2 {
        status = s_split_array_of8(
            blastn_values_3_2.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_3_2) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 5;
        *gap_extend_max = 5;
    } else if reward == 4 && penalty == -5 {
        status = s_split_array_of8(
            blastn_values_4_5.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_4_5) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 12;
        *gap_extend_max = 8;
    } else if reward == 5 && penalty == -4 {
        status = s_split_array_of8(
            blastn_values_5_4.as_ptr(),
            &raw mut k_values,
            &raw mut k_values_non_affine,
            &raw mut split,
        );
        if status != 0 {
            return status;
        }

        *array_size = (size_of_val(&blastn_values_5_4) / size_of::<array_of_8>()) as i32;
        *gap_open_max = 25;
        *gap_extend_max = 10;
    } else {
        /* Unsupported reward-penalty */
        status = -1;
        if !error_return.is_null() {
            let mut buffer: [c_char; 256] = [0; 256];
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"Substitution scores %d and %d are not supported".as_ptr(),
                reward,
                penalty,
            );
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());
        }
    }
    if split != 0 {
        *array_size -= 1;
    }

    if status == 0 {
        if *array_size > 0 {
            *normal = blast_mem_dup(k_values.cast(), *array_size as usize * size_of::<array_of_8>()).cast();
        }
        if !k_values_non_affine.is_null() {
            *non_affine = blast_mem_dup(k_values_non_affine.cast(), size_of::<array_of_8>()).cast();
        }

        status = s_adjust_gap_parameters_by_gcd(
            *normal,
            *non_affine,
            *array_size,
            gap_open_max,
            gap_extend_max,
            divisor,
        );
    }

    status
}

/// Extract the recommended gap existence and extension values.
/// Only to be used with protein matrices.
/// @param  matrixName name of the matrix [in]
/// @param gap_existence returns recommended existence cost [in|out]
/// @param gap_extension returns recommended extension cost [in|out]
/// @return zero on success
pub unsafe extern "C" fn blast_get_protein_gap_existence_extend_params(
    matrix_name: *const c_char,
    gap_existence: *mut i32,
    gap_extension: *mut i32,
) -> i16 {
    let mut gap_open_arr: *mut i32 = core::ptr::null_mut();
    let mut gap_extend_arr: *mut i32 = core::ptr::null_mut();
    let mut pref_flags: *mut i32 = core::ptr::null_mut();
    let mut i: i32; /*loop index*/
    let num_values: i16 = blast_get_matrix_values(
        matrix_name,
        &raw mut gap_open_arr,
        &raw mut gap_extend_arr,
        null_mut(),
        null_mut(),
        null_mut(),
        null_mut(),
        null_mut(),
        &raw mut pref_flags,
    );

    if num_values <= 0 {
        return -1;
    }

    i = 1;
    while i < num_values as i32 {
        if *pref_flags.offset(i as isize) == BLAST_MATRIX_BEST {
            *gap_existence = *gap_open_arr.offset(i as isize);
            *gap_extension = *gap_extend_arr.offset(i as isize);
            break;
        }
        i += 1;
    }

    sfree!(gap_open_arr);
    sfree!(gap_extend_arr);
    sfree!(pref_flags);

    0
}

/// Extract the recommended gap existence and extension values.
/// Only to be used with blastn searches.
/// @param reward match score [in]
/// @param penalty mismatch score [in]
/// @param gap_existence returns recommended existence cost [in|out]
/// @param gap_extension returns recommended extension cost [in|out]
/// @return zero on success
pub unsafe extern "C" fn blast_get_nucleotide_gap_existence_extend_params(
    reward: i32,
    penalty: i32,
    gap_existence: *mut i32,
    gap_extension: *mut i32,
) -> i16 {
    let mut array_size: i32 = 0; /* dummy parameter. */
    let mut normal: *mut array_of_8 = null_mut(); /* dummy parameter */
    let mut non_affine: *mut array_of_8 = null_mut(); /* dummy parameter */
    let mut round_down: Boolean = FALSE;
    let mut gap_existence_max: i32 = 0;
    let mut gap_extension_max: i32 = 0;
    let mut status: i16 = s_get_nucl_values_array(
        reward,
        penalty,
        &raw mut array_size,
        &raw mut normal,
        &raw mut non_affine,
        &raw mut gap_existence_max,
        &raw mut gap_extension_max,
        &raw mut round_down,
        null_mut(),
    );

    if status != 0 {
        sfree!(normal);
        sfree!(non_affine);
        return status;
    }

    if *gap_existence == 0 && *gap_extension == 0 && !non_affine.is_null() {
        status = 0; /* these values are supported. */
    } else {
        let mut index: i32 = 0;
        let mut found: Boolean = FALSE;
        while index < array_size {
            if *gap_existence as f64 == (*normal.offset(index as isize))[0]
                && *gap_extension as f64 == (*normal.offset(index as isize))[1]
            {
                found = TRUE;
                break; /* these values are supported. */
            }
            index += 1;
        }

        if found == 0 {
            /* If values are above max, then use. Otherwise set max values. */
            if *gap_existence < gap_existence_max || *gap_extension < gap_extension_max {
                *gap_existence = gap_existence_max;
                *gap_extension = gap_extension_max;
            }
        }
        status = 0;
    }
    sfree!(normal);
    sfree!(non_affine);
    status
}

/// Check the validity of the reward and penalty scores.
/// Only to be used with blastn searches.
/// @param reward match score [in]
/// @param penalty mismatch score [in]
/// @return TRUE on success
pub unsafe extern "C" fn blast_check_reward_penalty_scores(reward: i32, penalty: i32) -> Boolean {
    let mut array_size: i32 = 0; /* dummy parameter. */
    let mut normal: *mut array_of_8 = null_mut(); /* dummy parameter */
    let mut non_affine: *mut array_of_8 = null_mut(); /* dummy parameter */
    let mut round_down: Boolean = FALSE;
    let mut gap_existence_max: i32 = 0;
    let mut gap_extension_max: i32 = 0;
    let status: i16 = s_get_nucl_values_array(
        reward,
        penalty,
        &raw mut array_size,
        &raw mut normal,
        &raw mut non_affine,
        &raw mut gap_existence_max,
        &raw mut gap_extension_max,
        &raw mut round_down,
        null_mut(),
    );

    sfree!(normal);
    sfree!(non_affine);

    (status == 0) as Boolean
}

/// Fills in error_return with strings describing the allowed values.
/// @param matrix_name name of the matrix [in]
/// @param error_return object to be filled in [in|out]
/// @return zero on success.
pub unsafe extern "C" fn blast_karlin_report_allowed_values(
    matrix_name: *const c_char,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut values: *mut array_of_8 = null_mut();
    let mut found_matrix: Boolean = FALSE;
    let mut max_number_values: i32 = 0;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;
    let mut matrix_info: *mut MatrixInfo;

    head = blast_load_matrix_values(FALSE);
    vnp = head;
    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        if strcasecmp((*matrix_info).name, matrix_name) == 0 {
            values = (*matrix_info).values;
            max_number_values = (*matrix_info).max_number_values;
            found_matrix = TRUE;
            break;
        }
        vnp = (*vnp).next;
    }

    if found_matrix != 0 {
        let mut index: i32;
        let mut buffer: [c_char; 256] = [0; 256];
        index = 0;
        while index < max_number_values {
            if blast_nint((*values.offset(index as isize))[2]) == INT2_MAX as c_long {
                snprintf(
                    buffer.as_mut_ptr(),
                    size_of_val(&buffer),
                    c"Gap existence and extension values of %ld and %ld are supported".as_ptr(),
                    blast_nint((*values.offset(index as isize))[0]),
                    blast_nint((*values.offset(index as isize))[1]),
                );
            } else {
                snprintf(
                    buffer.as_mut_ptr(),
                    size_of_val(&buffer),
                    c"Gap existence, extension and decline-to-align values of %ld, %ld and %ld are supported"
                        .as_ptr(),
                    blast_nint((*values.offset(index as isize))[0]),
                    blast_nint((*values.offset(index as isize))[1]),
                    blast_nint((*values.offset(index as isize))[2]),
                );
            }
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());
            index += 1;
        }
    }

    blast_matrix_values_destruct(head);

    0
}

/// Supplies lambda, H, and K values, as calcualted by Stephen Altschul
/// in Methods in Enzy. (vol 266, page 474).
///
/// if kbp is NULL, then a validation is perfomed.
pub unsafe extern "C" fn blast_karlin_blk_gapped_calc(
    kbp: *mut Blast_KarlinBlk,
    gap_open: i32,
    gap_extend: i32,
    matrix_name: *const c_char,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut buffer: [c_char; 256] = [0; 256];
    let status: i16 = blast_karlin_blk_gapped_load_from_tables(kbp, gap_open, gap_extend, matrix_name, FALSE);

    if status != 0 && !error_return.is_null() {
        if status == 1 {
            let mut matrix_info: *mut MatrixInfo;
            let mut vnp: *mut ListNode;
            let mut head: *mut ListNode;

            head = blast_load_matrix_values(FALSE);
            vnp = head;

            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"%s is not a supported matrix".as_ptr(),
                matrix_name,
            );
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());

            while !vnp.is_null() {
                matrix_info = (*vnp).ptr.cast();
                snprintf(
                    buffer.as_mut_ptr(),
                    size_of_val(&buffer),
                    c"%s is a supported matrix".as_ptr(),
                    (*matrix_info).name,
                );
                blast_message_write(
                    error_return,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    buffer.as_mut_ptr(),
                );
                vnp = (*vnp).next;
            }

            blast_matrix_values_destruct(head);
        } else if status == 2 {
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"Gap existence and extension values of %ld and %ld not supported for %s".as_ptr(),
                gap_open as c_long,
                gap_extend as c_long,
                matrix_name,
            );
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());
            blast_karlin_report_allowed_values(matrix_name, error_return);
        }
    }

    status
}

/// Attempts to fill KarlinBlk for given gap opening, extensions etc.
/// Will return non-zero status if that fails.
///
/// return values: -1 if matrix_name is NULL;
/// 1 if matrix not found
/// 2 if matrix found, but open, extend etc. values not supported.
pub unsafe extern "C" fn blast_karlin_blk_gapped_load_from_tables(
    kbp: *mut Blast_KarlinBlk,
    gap_open: i32,
    gap_extend: i32,
    matrix_name: *const c_char,
    standard_only: Boolean,
) -> i16 {
    let mut found_matrix: Boolean = FALSE;
    let mut values: *mut array_of_8;
    let mut status: i16 = 0;
    let mut max_number_values: i32 = 0;
    let mut matrix_info: *mut MatrixInfo;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;

    if matrix_name.is_null() {
        return -1;
    }

    values = null_mut();

    head = blast_load_matrix_values(standard_only);
    vnp = head;
    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        if strcasecmp((*matrix_info).name, matrix_name) == 0 {
            values = (*matrix_info).values;
            max_number_values = (*matrix_info).max_number_values;
            found_matrix = TRUE;
            break;
        }
        vnp = (*vnp).next;
    }

    if found_matrix != 0 {
        let mut found_values: Boolean = FALSE;
        let mut index: i32;
        index = 0;
        while index < max_number_values {
            if blast_nint((*values.offset(index as isize))[0]) == gap_open as c_long
                && blast_nint((*values.offset(index as isize))[1]) == gap_extend as c_long
            {
                if !kbp.is_null() {
                    (*kbp).lambda = (*values.offset(index as isize))[3];
                    (*kbp).k = (*values.offset(index as isize))[4];
                    (*kbp).log_k = log((*kbp).k);
                    (*kbp).h = (*values.offset(index as isize))[5];
                }
                found_values = TRUE;
                break;
            }
            index += 1;
        }

        if found_values == TRUE {
            status = 0;
        } else {
            status = 2;
        }
    } else {
        status = 1;
    }

    blast_matrix_values_destruct(head);

    status
}

/// Supplies Gumbel parameters for p-value estimation with FSC
pub unsafe extern "C" fn blast_gumbel_blk_calc(
    gbp: *mut Blast_GumbelBlk,
    gap_open: i32,
    gap_extend: i32,
    matrix_name: *const c_char,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let mut buffer: [c_char; 256] = [0; 256];
    let status: i16 = blast_gumbel_blk_load_from_tables(gbp, gap_open, gap_extend, matrix_name);

    if status != 0 && !error_return.is_null() {
        if status == 1 {
            let mut matrix_info: *mut MatrixInfo;
            let mut vnp: *mut ListNode;
            let mut head: *mut ListNode;

            head = blast_load_matrix_values(FALSE);
            vnp = head;

            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"%s is not a supported matrix".as_ptr(),
                matrix_name,
            );
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());

            while !vnp.is_null() {
                matrix_info = (*vnp).ptr.cast();
                snprintf(
                    buffer.as_mut_ptr(),
                    size_of_val(&buffer),
                    c"%s is a supported matrix".as_ptr(),
                    (*matrix_info).name,
                );
                blast_message_write(
                    error_return,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    buffer.as_mut_ptr(),
                );
                vnp = (*vnp).next;
            }

            blast_matrix_values_destruct(head);
        } else if status == 2 {
            snprintf(
                buffer.as_mut_ptr(),
                size_of_val(&buffer),
                c"Gap existence and extension values of %ld and %ld not supported for %s".as_ptr(),
                gap_open as c_long,
                gap_extend as c_long,
                matrix_name,
            );
            blast_message_write(error_return, eBlastSevError, kBlastMessageNoContext, buffer.as_mut_ptr());
            blast_karlin_report_allowed_values(matrix_name, error_return);
        }
    }

    status
}

/// Attempts to fill gumbel parameters.
/// Will return non-zero status if that fails.
///
/// return values: -1 if matrix_name is NULL;
/// 1 if matrix not found
/// 2 if matrix found, but open, extend etc. values not supported.
pub unsafe extern "C" fn blast_gumbel_blk_load_from_tables(
    gbp: *mut Blast_GumbelBlk,
    gap_open: i32,
    gap_extend: i32,
    matrix_name: *const c_char,
) -> i16 {
    let mut found_matrix: Boolean = FALSE;
    let mut values: *mut array_of_8;
    let mut status: i16 = 0;
    let mut max_number_values: i32 = 0;
    let mut matrix_info: *mut MatrixInfo;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;

    if matrix_name.is_null() {
        return -1;
    }

    values = null_mut();

    head = blast_load_matrix_values(FALSE);
    vnp = head;
    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        if strcasecmp((*matrix_info).name, matrix_name) == 0 {
            values = (*matrix_info).values;
            max_number_values = (*matrix_info).max_number_values;
            found_matrix = TRUE;
            break;
        }
        vnp = (*vnp).next;
    }

    if found_matrix != 0 {
        let mut found_values: Boolean = FALSE;
        let mut index: i32;
        index = 0;
        while index < max_number_values {
            if blast_nint((*values.offset(index as isize))[0]) == gap_open as c_long
                && blast_nint((*values.offset(index as isize))[1]) == gap_extend as c_long
            {
                if !gbp.is_null() {
                    (*gbp).lambda = (*values.offset(index as isize))[3];
                    (*gbp).c = (*values.offset(index as isize))[8];
                    (*gbp).g = (gap_open + gap_extend) as f64;
                    (*gbp).a = (*values.offset(index as isize))[6];
                    (*gbp).alpha = (*values.offset(index as isize))[9];
                    (*gbp).sigma = (*values.offset(index as isize))[10];
                    (*gbp).a_un = (*values.add(0))[6];
                    (*gbp).alpha_un = (*values.add(0))[9];
                    (*gbp).b = 2.0 * (*gbp).g * ((*gbp).a_un - (*gbp).a);
                    (*gbp).beta = 2.0 * (*gbp).g * ((*gbp).alpha_un - (*gbp).alpha);
                    (*gbp).tau = 2.0 * (*gbp).g * ((*gbp).alpha_un - (*gbp).sigma);
                    (*gbp).filled = TRUE;
                }
                found_values = TRUE;
                break;
            }
            index += 1;
        }

        status = (if found_values != 0 { 0 } else { 2 }) as i16;
    } else {
        status = 1;
    }

    blast_matrix_values_destruct(head);

    status
}

pub unsafe extern "C" fn blast_print_matrix_message(
    matrix_name: *const c_char,
    standard_only: Boolean,
) -> *mut c_char {
    let mut buffer_sz: i32 = BUF_SZ_1024;
    let mut out_sz: i32;
    let buffer: *mut c_char = calloc(buffer_sz as usize, size_of::<c_char>()).cast(); // buffer_sz!
    let mut ptr: *mut c_char;
    let mut matrix_info: *mut MatrixInfo;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;

    ptr = buffer;
    out_sz = snprintf(
        ptr,
        buffer_sz as usize,
        c"%s is not a supported matrix, supported matrices are:\n".as_ptr(),
        matrix_name,
    );
    buffer_sz -= 1 + out_sz;
    if buffer_sz < 0 {
        buffer_sz = 0; // decrease out buffer size first, "+1" for null termination , once.
    }

    ptr = ptr.add(strlen(ptr));

    head = blast_load_matrix_values(standard_only);
    vnp = head;

    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        out_sz = snprintf(ptr, buffer_sz as usize, c"%s \n".as_ptr(), (*matrix_info).name);
        buffer_sz -= out_sz;
        if buffer_sz < 0 {
            buffer_sz = 0;
        }
        ptr = ptr.add(strlen(ptr));
        vnp = (*vnp).next;
    }
    blast_matrix_values_destruct(head);

    buffer
}

pub const BUF_SZ_1024: i32 = 1024;

pub unsafe extern "C" fn blast_print_allowed_values(
    matrix_name: *const c_char,
    gap_open: i32,
    gap_extend: i32,
) -> *mut c_char {
    let mut values: *mut array_of_8 = null_mut();
    let mut found_matrix: Boolean = FALSE;
    let mut buffer: *mut c_char;
    let mut ptr: *mut c_char;
    let mut index: i32;
    let mut max_number_values: i32 = 0;
    let mut matrix_info: *mut MatrixInfo;
    let mut vnp: *mut ListNode;
    let mut head: *mut ListNode;
    let mut buffer_sz: i32 = BUF_SZ_2048;
    let mut out_sz: i32 = 0;

    buffer = calloc(buffer_sz as usize, size_of::<c_char>()).cast();
    ptr = buffer;

    out_sz = snprintf(
        ptr,
        buffer_sz as usize,
        c"Gap existence and extension values of %ld and %ld not supported for %s\nsupported values are:\n"
            .as_ptr(),
        gap_open as c_long,
        gap_extend as c_long,
        matrix_name,
    );

    buffer_sz -= 1 + out_sz;
    if buffer_sz < 0 {
        buffer_sz = 0; // decrease out buffer size first, "+1" for null termination , once.
    }
    ptr = ptr.add(strlen(ptr)); // advance writing buffer position

    head = blast_load_matrix_values(FALSE);
    vnp = head;
    while !vnp.is_null() {
        matrix_info = (*vnp).ptr.cast();
        if strcasecmp((*matrix_info).name, matrix_name) == 0 {
            values = (*matrix_info).values;
            max_number_values = (*matrix_info).max_number_values;
            found_matrix = TRUE;
            break;
        }
        vnp = (*vnp).next;
    }

    if found_matrix != 0 {
        index = 0;
        while index < max_number_values {
            if blast_nint((*values.offset(index as isize))[2]) == INT2_MAX as c_long {
                out_sz = snprintf(
                    ptr,
                    buffer_sz as usize,
                    c"%ld, %ld\n".as_ptr(),
                    blast_nint((*values.offset(index as isize))[0]),
                    blast_nint((*values.offset(index as isize))[1]),
                );
            } else {
                out_sz = snprintf(
                    ptr,
                    buffer_sz as usize,
                    c"%ld, %ld, %ld\n".as_ptr(),
                    blast_nint((*values.offset(index as isize))[0]),
                    blast_nint((*values.offset(index as isize))[1]),
                    blast_nint((*values.offset(index as isize))[2]),
                );
            }
            buffer_sz -= out_sz;
            if buffer_sz < 0 {
                buffer_sz = 0; // decrease out buffer size first, "+1" for null termination , once.
            }
            ptr = ptr.add(strlen(ptr));
            index += 1;
        }
    }

    blast_matrix_values_destruct(head);

    buffer
}

pub const BUF_SZ_2048: i32 = 2048;

/// Retrieves Karlin-Altschul parameters from precomputed tables, given the
/// substitution and gap scores. Gap cost values greater than any of those
/// listed in the tables ("greater" meaning that both values are greater than or
/// equal, and at least one is strictly greater), are treated as infinite, and
/// parameters values are copied from the ungapped Karlin block.
/// @param kbp Allocated Karlin block to fill [in] [out]
/// @param gap_open Gap openening (existence) cost [in]
/// @param gap_extend Gap extension cost [in]
/// @param reward Match reward score [in]
/// @param penalty Mismatch penalty score [in]
/// @param kbp_ungap Karlin block with ungapped Karlin-Altschul parameters [in]
/// @param round_down specifies that the score should be rounded down to nearest even
///      score in some cases [in|out]
/// @param error_return Pointer to error message. [in] [out]
pub unsafe extern "C" fn blast_karlin_blk_nucl_gapped_calc(
    kbp: *mut Blast_KarlinBlk,
    gap_open: i32,
    gap_extend: i32,
    reward: i32,
    penalty: i32,
    kbp_ungap: *mut Blast_KarlinBlk,
    round_down: *mut Boolean,
    error_return: *mut *mut Blast_Message,
) -> i16 {
    let k_gap_open_index: i32 = 0;
    let k_gap_ext_index: i32 = 1;
    let k_lambda_index: i32 = 2;
    let k_k_index: i32 = 3;
    let k_h_index: i32 = 4;
    let mut num_combinations: i32 = 0;
    let mut gap_open_max: i32 = 0;
    let mut gap_extend_max: i32 = 0;
    let mut normal: *mut array_of_8 = null_mut();
    let mut linear: *mut array_of_8 = null_mut();
    let status: i16 = s_get_nucl_values_array(
        reward,
        penalty,
        &raw mut num_combinations,
        &raw mut normal,
        &raw mut linear,
        &raw mut gap_open_max,
        &raw mut gap_extend_max,
        round_down,
        error_return,
    );

    if status != 0 {
        sfree!(normal);
        sfree!(linear);
        return status;
    }

    debug_assert!(!kbp.is_null() && !kbp_ungap.is_null());

    /* Try to find the table entry corresponding to input gap costs. */
    if gap_open == 0 && gap_extend == 0 && !linear.is_null() {
        (*kbp).lambda = (*linear.add(0))[k_lambda_index as usize];
        (*kbp).k = (*linear.add(0))[k_k_index as usize];
        (*kbp).log_k = log((*kbp).k);
        (*kbp).h = (*linear.add(0))[k_h_index as usize];
    } else {
        let mut index: i32 = 0;
        index = 0;
        while index < num_combinations {
            if (*normal.offset(index as isize))[k_gap_open_index as usize] == gap_open as f64
                && (*normal.offset(index as isize))[k_gap_ext_index as usize] == gap_extend as f64
            {
                (*kbp).lambda = (*normal.offset(index as isize))[k_lambda_index as usize];
                (*kbp).k = (*normal.offset(index as isize))[k_k_index as usize];
                (*kbp).log_k = log((*kbp).k);
                (*kbp).h = (*normal.offset(index as isize))[k_h_index as usize];
                break;
            }
            index += 1;
        }

        /* If gap costs are not found in the table, check if they belong to the
        infinite domain, where ungapped values of the parameters can be used. */
        if index == num_combinations {
            /* If gap costs are larger than maximal provided in tables, copy
            the values from the ungapped Karlin block. */
            if gap_open >= gap_open_max && gap_extend >= gap_extend_max {
                blast_karlin_blk_copy(kbp, kbp_ungap);
            } else if !error_return.is_null() {
                let mut buffer_sz: i32 = 8192;
                let mut out_sz: i32;
                let mut buffer: [c_char; 8192] = [0; 8192]; // buffer_sz
                let mut i: i32 = 0;
                let mut len: usize = 0;
                /* Unsupported gap costs combination. */
                out_sz = snprintf(buffer.as_mut_ptr(), buffer_sz as usize, c"Gap existence and extension values %ld and %ld are not supported for substitution scores %ld and %ld\n".as_ptr(), gap_open as c_long, gap_extend as c_long, reward as c_long, penalty as c_long);
                buffer_sz -= 1 + out_sz;
                if buffer_sz < 0 {
                    buffer_sz = 0; // decrease out buffer size, "+1" for null termination , once.
                }
                i = 0;
                while i < num_combinations {
                    len = strlen(buffer.as_mut_ptr());
                    out_sz = snprintf(
                        buffer.as_mut_ptr().add(len),
                        buffer_sz as usize,
                        c"%ld and %ld are supported existence and extension values\n".as_ptr(),
                        (*normal.offset(i as isize))[k_gap_open_index as usize] as c_long,
                        (*normal.offset(i as isize))[k_gap_ext_index as usize] as c_long,
                    );
                    buffer_sz -= out_sz;
                    if buffer_sz < 0 {
                        buffer_sz = 0;
                    }
                    i += 1;
                }
                len = strlen(buffer.as_mut_ptr());
                out_sz = snprintf(
                    buffer.as_mut_ptr().add(len),
                    buffer_sz as usize,
                    c"%ld and %ld are supported existence and extension values\n".as_ptr(),
                    gap_open_max as c_long,
                    gap_extend_max as c_long,
                );
                buffer_sz -= out_sz;
                if buffer_sz < 0 {
                    buffer_sz = 0;
                }
                len = strlen(buffer.as_mut_ptr());
                out_sz = snprintf(
                    buffer.as_mut_ptr().add(len),
                    buffer_sz as usize,
                    c"Any values more stringent than %ld and %ld are supported\n".as_ptr(),
                    gap_open_max as c_long,
                    gap_extend_max as c_long,
                );
                buffer_sz -= out_sz;
                if buffer_sz < 0 {
                    buffer_sz = 0;
                }
                blast_message_write(
                    error_return,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    buffer.as_mut_ptr(),
                );
                sfree!(normal);
                sfree!(linear);
                return 1;
            }
        }
    }

    sfree!(normal);
    sfree!(linear);
    0
}

/// Returns the beta statistical parameter value, given the nucleotide
/// substitution scores.
/// @param reward Match reward score [in]
/// @param penalty Mismatch penalty score [in]
/// @return The value of the beta parameter.
pub unsafe extern "C" fn s_get_ungapped_beta(reward: i32, penalty: i32) -> f64 {
    let mut beta: f64 = 0.0;
    if reward == 1 && penalty == -1 || reward == 2 && penalty == -3 {
        beta = -2.0;
    }

    beta
}

/// Extract the alpha and beta settings for these substitution and gap scores.
/// If substitution or gap costs are not found in the tables, assume an ungapped
/// search. Then alpha is computed using the formula Alpha = Lambda/H, and beta
/// is equal to 0 except for some special cases.
/// @param reward Match reward score [in]
/// @param penalty Mismatch penalty score [in]
/// @param gap_open Gap opening (existence) cost [in]
/// @param gap_extend Gap extension cost [in]
/// @param kbp Karlin block containing already computed Lambda, K and H
///            parameters.
/// @param gapped_calculation Is this a gapped search? [in]
/// @param alpha Alpha parameter for this scoring system [out]
/// @param beta Beta parameter for this scoring system [out]
pub unsafe extern "C" fn blast_get_nucl_alpha_beta(
    reward: i32,
    penalty: i32,
    gap_open: i32,
    gap_extend: i32,
    kbp: *mut Blast_KarlinBlk,
    gapped_calculation: Boolean,
    alpha: *mut f64,
    beta: *mut f64,
) -> i16 {
    let k_gap_open_index: i32 = 0;
    let k_gap_ext_index: i32 = 1;
    let k_alpha_index: i32 = 5;
    let k_beta_index: i32 = 6;
    let mut num_combinations: i32 = 0;
    let mut gap_open_max: i32 = 0;
    let mut gap_extend_max: i32 = 0;
    let mut index: i32 = 0;
    let mut normal: *mut array_of_8 = null_mut();
    let mut linear: *mut array_of_8 = null_mut();
    let mut round_down: Boolean = FALSE;
    let mut found: Boolean = FALSE;
    let status: i16 = s_get_nucl_values_array(
        reward,
        penalty,
        &raw mut num_combinations,
        &raw mut normal,
        &raw mut linear,
        &raw mut gap_open_max,
        &raw mut gap_extend_max,
        &raw mut round_down,
        null_mut(),
    );

    if status != 0 {
        return status;
    }

    debug_assert!(!alpha.is_null() && !beta.is_null() && !kbp.is_null());

    /* For ungapped search return ungapped values of alpha and beta. */
    if gapped_calculation != 0 && !normal.is_null() {
        if gap_open == 0 && gap_extend == 0 && !linear.is_null() {
            *alpha = (*linear.add(0))[k_alpha_index as usize];
            *beta = (*linear.add(0))[k_beta_index as usize];
            found = TRUE;
        } else {
            index = 0;
            while index < num_combinations {
                if (*normal.offset(index as isize))[k_gap_open_index as usize] == gap_open as f64
                    && (*normal.offset(index as isize))[k_gap_ext_index as usize] == gap_extend as f64
                {
                    *alpha = (*normal.offset(index as isize))[k_alpha_index as usize];
                    *beta = (*normal.offset(index as isize))[k_beta_index as usize];
                    found = TRUE;
                    break;
                }
                index += 1;
            }
        }
    }

    /* If input values not found in tables, or if this is an ungapped search,
    return the ungapped values of alpha and beta. */
    if found == 0 {
        *alpha = (*kbp).lambda / (*kbp).h;
        *beta = s_get_ungapped_beta(reward, penalty);
    }

    sfree!(linear);
    sfree!(normal);
    0
}

/// Calculates score from expect value and search space.
/// @param E expect value [in]
/// @param kbp contains Karlin-Altschul parameters [in]
/// @param searchsp query times database size [in]
/// @return score
pub unsafe extern "C" fn blast_karlin_eto_s_simple(
    mut e: f64,
    kbp: *const Blast_KarlinBlk,
    searchsp: i64,
) -> i32 {
    let mut lambda: f64;
    let mut k: f64;
    let mut h: f64; /* parameters for Karlin statistics */
    let mut s: i32;
    /* Smallest float that might not cause a floating point exception in
    S = (Int4) (ceil( log((double)(K * searchsp / E)) / Lambda )); below.  */
    let k_small_float: f64 = 1.0e-297;

    lambda = (*kbp).lambda;
    k = (*kbp).k;
    h = (*kbp).h;
    if lambda < 0.0 || k < 0.0 || h < 0.0 {
        return BLAST_SCORE_MIN;
    }

    e = MAX(e, k_small_float);

    s = (log(k * searchsp as f64 / e) / lambda).ceil() as i32;
    s
}

/// Compute a divisor used to weight the evalue of a collection of
/// "nsegs" distinct alignments.  These divisors are used to compensate
/// for the effect of choosing the best among multiple collections of
/// alignments.  See
///
/// Stephen F. Altschul. Evaluating the statitical significance of
/// multiple distinct local alignments. In Suhai, editior, Theoretical
/// and Computational Methods in Genome Research, pages 1-14. Plenum
/// Press, New York, 1997.
///
/// The "decayrate" parameter of this routine is a value in the
/// interval (0,1). Typical values of decayrate are .1 and .5.
pub unsafe extern "C" fn blast_gap_decay_divisor(decayrate: f64, nsegs: u32) -> f64 {
    (1.0 - decayrate) * blast_powi(decayrate, (nsegs - 1) as i32)
}

/// BlastCutoffs
/// Calculate the cutoff score, S, and the highest expected score.
pub unsafe extern "C" fn blast_cutoffs(
    s: *mut i32,
    e: *mut f64,
    kbp: *mut Blast_KarlinBlk,
    searchsp: i64,
    dodecay: Boolean,
    gap_decay_rate: f64,
) -> i16 {
    let mut s_: i32 = *s;
    let mut es: i32;
    let mut e_: f64 = *e;
    let mut esave: f64;
    let mut s_changed: Boolean = FALSE;

    if (*kbp).lambda == -1.0 || (*kbp).k == -1.0 || (*kbp).h == -1.0 {
        return 1;
    }

    /*
    Calculate a cutoff score, S, from the Expected
    (or desired) number of reported HSPs, E.
    */
    es = 1;
    esave = e_;
    if e_ > 0.0 {
        if dodecay != 0 {
            /* Invert the adjustment to the e-value that will be applied
             * to compensate for the effect of choosing the best among
             * multiple alignments */
            if gap_decay_rate > 0.0 && gap_decay_rate < 1.0 {
                e_ *= blast_gap_decay_divisor(gap_decay_rate, 1);
            }
        }
        es = blast_karlin_eto_s_simple(e_, kbp, searchsp);
    }
    /*
    Pick the larger cutoff score between the user's choice
    and that calculated from the value of E.
    */
    if es > s_ {
        s_changed = TRUE;
        s_ = es;
        *s = s_;
    }

    /*
    Re-calculate E from the cutoff score, if E going in was too high
    */
    if esave <= 0.0 || s_changed == 0 {
        e_ = blast_karlin_sto_e_simple(s_, kbp, searchsp);
        if dodecay != 0 {
            /* Weight the e-value to compensate for the effect of
             * choosing the best of more than one collection of
             * distinct alignments */
            if gap_decay_rate > 0.0 && gap_decay_rate < 1.0 {
                e_ /= blast_gap_decay_divisor(gap_decay_rate, 1);
            }
        }
        *e = e_;
    }

    0
}

/// BlastKarlinStoE() -- given a score, return the associated Expect value
///
/// Error return value is -1.
pub unsafe extern "C" fn blast_karlin_sto_e_simple(s: i32, kbp: *mut Blast_KarlinBlk, searchsp: i64) -> f64 {
    let mut lambda: f64;
    let mut k: f64;
    let mut h: f64; /* parameters for Karlin statistics */

    lambda = (*kbp).lambda;
    k = (*kbp).k;
    h = (*kbp).h;
    if lambda < 0.0 || k < 0.0 || h < 0.0 {
        return -1.0;
    }

    searchsp as f64 * exp(-lambda * s as f64 + (*kbp).log_k)
}

/// Convert a P-value to an E-value.
pub unsafe extern "C" fn blast_karlin_pto_e(p: f64) -> f64 {
    if p < 0.0 || p > 1.0 {
        return INT4_MIN as f64;
    }
    if p == 1.0 {
        return INT4_MAX as f64;
    }

    -blast_log1p(-p)
}

/// Convert an E-value to a P-value.
pub unsafe extern "C" fn blast_karlin_eto_p(x: f64) -> f64 {
    -blast_expm1(-x)
}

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

/// Callback for the Romberg integration function.
///  This is the second of the double integrals that
///  BlastSumPCalc calculates This is eqn. 4 of Karlin
///  and Altschul, PNAS USA, 90, 5873-5877 (1993).
///
/// @param x variable to integrate over [in]
/// @param vp pointer to parameters [in]
/// @return value of integrand
pub unsafe extern "C" fn s_outer_integral_cback(x: f64, vp: *mut c_void) -> f64 {
    let callback_args: *mut SRombergCbackArgs = vp.cast();
    let y: f64 = exp(x - (*callback_args).sdvir);

    if y == HUGE_VAL {
        return 0.0;
    }

    if (*callback_args).num_hsps_minus_2 == 0 {
        return exp((*callback_args).adj2 - y);
    }
    if x == 0.0 {
        return 0.0;
    }
    exp(fmuladd((*callback_args).num_hsps_minus_2 as f64, log(x), (*callback_args).adj2) - y)
}

/// Callback for the Romberg integration function.
///  This is the first of the double integrals that
///  BlastSumPCalc calculates.  This is the integral
///  described in the paragraph after eqn. 4 of Karlin
///  and Altschul, PNAS USA, 90, 5873-5877 (1993).
///
/// @param s variable to integrate over [in]
/// @param vp pointer to parameters [in]
/// @return value of integrand
pub unsafe extern "C" fn s_inner_integral_cback(s: f64, vp: *mut c_void) -> f64 {
    let mut mx: f64;
    let callback_args: *mut SRombergCbackArgs = vp.cast();

    (*callback_args).adj2 = (*callback_args).adj1 - s;
    (*callback_args).sdvir = s / (*callback_args).num_hsps as f64;
    mx = if s > 0.0 { (*callback_args).sdvir + 3.0 } else { 3.0 };
    blast_romberg_integrate(Some(s_outer_integral_cback), vp, 0.0, mx, (*callback_args).epsilon, 0, 1)
}

///   Evaluate the following double integral, where r = number of segments
///
///   and s = the adjusted score in nats:
///
///                   (r-2)         oo           oo
///    Prob(r,s) =   r              -            -   (r-2)
///                -------------   |   exp(-y)  |   x   exp(-exp(x - y/r)) dx dy
///                (r-1)! (r-2)!  U            U
///                               s            0
/// @param r number of segments
/// @param s adjusted score in nats
/// @return P value
pub unsafe extern "C" fn s_blast_sum_p_calc(r: i32, s: f64) -> f64 {
    let mut r1: i32;
    let mut itmin: i32;
    let mut t: f64;
    let mut d: f64;
    let mut mean: f64;
    let mut stddev: f64;
    let mut stddev4: f64;
    let mut logr: f64;
    let mut callback_args: SRombergCbackArgs = core::mem::zeroed();
    let k_sump_epsilon: f64 = 0.002;

    if r == 1 {
        if s > 8.0 {
            return exp(-s);
        }
        return -blast_expm1(-exp(-s));
    }
    if r < 1 {
        return 0.0;
    }

    if r < 8 {
        if s <= -2.3 * r as f64 {
            return 1.0;
        }
    } else if r < 15 {
        if s <= -2.5 * r as f64 {
            return 1.0;
        }
    } else if r < 27 {
        if s <= -3.0 * r as f64 {
            return 1.0;
        }
    } else if r < 51 {
        if s <= -3.4 * r as f64 {
            return 1.0;
        }
    } else if r < 101 {
        if s <= -4.0 * r as f64 {
            return 1.0;
        }
    }

    /* stddev in the limit of infinite r, but quite good for even small r */
    stddev = (r as f64).sqrt();
    stddev4 = 4.0 * stddev;
    r1 = r - 1;

    if r > 100 {
        /* Calculate lower bound on the mean using inequality log(r) <= r */
        let est_mean: f64 = (-r * r1) as f64;
        if s <= est_mean - stddev4 {
            return 1.0;
        }
    }

    /* mean is rather close to the mode, and the mean is readily calculated */
    /* mean in the limit of infinite r, but quite good for even small r */
    logr = log(r as f64);
    mean = fmuladd(r as f64, 1.0 - logr, -0.5);
    if s <= mean - stddev4 {
        return 1.0;
    }

    if s >= mean {
        t = fmuladd(6.0, stddev, s);
        itmin = 1;
    } else {
        t = fmuladd(6.0, stddev, mean);
        itmin = 2;
    }

    memset((&raw mut callback_args).cast(), 0, size_of::<SRombergCbackArgs>());
    callback_args.num_hsps = r;
    callback_args.num_hsps_minus_2 = r - 2;
    callback_args.adj1 =
        fmuladd(callback_args.num_hsps_minus_2 as f64, logr, -blast_ln_gamma_int(r1)) - blast_ln_gamma_int(r);
    callback_args.epsilon = k_sump_epsilon;

    loop {
        d = blast_romberg_integrate(
            Some(s_inner_integral_cback),
            (&raw mut callback_args).cast(),
            s,
            t,
            callback_args.epsilon,
            0,
            itmin,
        );
        if d == HUGE_VAL {
            return d;
        }
        if !(s < mean && d < 0.4 && post_inc!(itmin) < 4) {
            break;
        }
    }

    if d < 1.0 { d } else { 1.0 }
}

/// Estimate the Sum P-value by calculation or interpolation, as appropriate.
/// Approx. 2-1/2 digits accuracy minimum throughout the range of r, s.
/// @param r number of segments [in]
/// @param s total score (in nats), adjusted by -r*log(KN) [in]
/// @return p-value
pub unsafe extern "C" fn s_blast_sum_p(r: i32, s: f64) -> f64 {
    /* table for r == 2 */
    static k_tab2: [f64; 19] = [
        0.01669, 0.0249, 0.03683, 0.05390, 0.07794, 0.1111, 0.1559, 0.2146, 0.2890, 0.3794, 0.4836, 0.5965,
        0.7092, 0.8114, 0.8931, 0.9490, 0.9806, 0.9944, 0.9989,
    ];
    /* table for r == 3 */
    static k_tab3: [f64; 38] = [
        0.9806, 0.9944, 0.9989, 0.0001682, 0.0002542, 0.0003829, 0.0005745, 0.0008587, 0.001278, 0.001893,
        0.002789, 0.004088, 0.005958, 0.008627, 0.01240, 0.01770, 0.02505, 0.03514, 0.04880, 0.06704,
        0.09103, 0.1220, 0.1612, 0.2097, 0.2682, 0.3368, 0.4145, 0.4994, 0.5881, 0.6765, 0.7596, 0.8326,
        0.8922, 0.9367, 0.9667, 0.9846, 0.9939, 0.9980,
    ];
    /* table for r == 4 */
    static k_tab4: [f64; 55] = [
        2.658e-07, 4.064e-07, 6.203e-07, 9.450e-07, 1.437e-06, 2.181e-06, 3.302e-06, 4.990e-06, 7.524e-06,
        1.132e-05, 1.698e-05, 2.541e-05, 3.791e-05, 5.641e-05, 8.368e-05, 0.0001237, 0.0001823, 0.0002677,
        0.0003915, 0.0005704, 0.0008275, 0.001195, 0.001718, 0.002457, 0.003494, 0.004942, 0.006948,
        0.009702, 0.01346, 0.01853, 0.02532, 0.03431, 0.04607, 0.06128, 0.08068, 0.1051, 0.1352, 0.1719,
        0.2157, 0.2669, 0.3254, 0.3906, 0.4612, 0.5355, 0.6110, 0.6849, 0.7544, 0.8168, 0.8699, 0.9127,
        0.9451, 0.9679, 0.9827, 0.9915, 0.9963,
    ];
    let mut k_table: [*const f64; 3] = [k_tab2.as_ptr(), k_tab3.as_ptr(), k_tab4.as_ptr()];
    let mut k_tabsize: [i32; 3] = [
        (size_of_val(&k_tab2) / size_of::<f64>() - 1) as i32,
        (size_of_val(&k_tab3) / size_of::<f64>() - 1) as i32,
        (size_of_val(&k_tab4) / size_of::<f64>() - 1) as i32,
    ]; /* sizes of tab2, tab3, tab4 */

    if r == 1 {
        return -blast_expm1(-exp(-s));
    }

    if r <= 4 {
        let mut r1: i32;
        let mut a: f64;

        if r < 1 {
            return 0.0;
        }
        r1 = r - 1;
        if s >= (r * r + r1) as f64 {
            a = blast_ln_gamma_int(r + 1);
            return r as f64 * exp(fmuladd(r1 as f64, log(s), -s) - a - a);
        }
        if s > (-2 * r) as f64 {
            let mut i: i32;
            let mut r2: i32;
            /* interpolate */
            a = s + s + (4 * r) as f64;
            i = a as i32;
            a -= i as f64;
            i = k_tabsize[({
                r2 = r - 2;
                r2
            }) as usize]
                - i;
            return fmuladd(
                a,
                *k_table[r2 as usize].offset((i - 1) as isize),
                (1.0 - a) * *k_table[r2 as usize].offset(i as isize),
            );
        }
        return 1.0;
    }

    s_blast_sum_p_calc(r, s)
}

/// Calculates the e-value for alignments with "small" gaps (typically
/// under fifty residues/basepairs) following ideas of Stephen Altschul's.
pub unsafe extern "C" fn blast_small_gap_sum_e(
    starting_points: i32,
    num: i16,
    mut xsum: f64,
    query_length: i32,
    subject_length: i32,
    searchsp_eff: i64,
    weight_divisor: f64,
) -> f64 {
    let mut sum_e: f64; /* The e-value of this set of alignments */

    if num == 1 {
        sum_e = searchsp_eff as f64 * exp(-xsum);
    } else {
        /* The effective size of the search
         * space, for this query-subject pair */
        let mut pair_search_space: f64;
        let mut sum_p: f64; /* The p-value of this set of alignments */

        pair_search_space = subject_length as f64 * query_length as f64;

        xsum -= fmuladd((2 * (num as i32 - 1)) as f64, log(starting_points as f64), log(pair_search_space));

        xsum -= blast_ln_factorial(num as f64);

        sum_p = s_blast_sum_p(num as i32, xsum);
        sum_e = blast_karlin_pto_e(sum_p) * (searchsp_eff as f64 / pair_search_space);
    }
    if weight_divisor == 0.0
        || ({
            sum_e /= weight_divisor;
            sum_e
        }) > INT4_MAX as f64
    {
        sum_e = INT4_MAX as f64;
    }

    sum_e
}

/// Calculates the e-value of a collection multiple distinct
/// alignments with asymmetric gaps between the alignments. The gaps
/// in one (protein) sequence are typically small (like in
/// BLAST_SmallGapSumE) gap an the gaps in the other (translated DNA)
/// sequence are possibly large (up to 4000 bp.)  This routine is used
/// for linking HSPs representing exons in the DNA sequence that are
/// separated by introns.
/// @param query_start_points  the number of starting points in
///                            the query sequence permitted
///                            between adjacent alignments [in]
/// @param subject_start_points the number of starting points in
///                             the subject sequence permitted
///                             between adjacent alignments [in]
/// @param num The number of distinct alignments in this collection [in]
/// @param xsum The sum of the scores of these alignments, each normalized
///                     using an appropriate value of Lambda and logK [in]
/// @param query_length The effective len of the query seq [in]
/// @param subject_length The effective len of the database seq [in]
/// @param searchsp_eff effective size of the search space [in]
/// @param weight_divisor A divisor used to weight the e-value when multiple
///                       collections of alignments are being considered by
///                       the calling routine [in]
/// @return Resulting e-value of a combined set.
pub unsafe extern "C" fn blast_uneven_gap_sum_e(
    query_start_points: i32,
    subject_start_points: i32,
    num: i16,
    mut xsum: f64,
    query_length: i32,
    subject_length: i32,
    searchsp_eff: i64,
    weight_divisor: f64,
) -> f64 {
    let mut sum_e: f64; /* The e-value of this set of alignments */

    if num == 1 {
        sum_e = searchsp_eff as f64 * exp(-xsum);
    } else {
        let mut sum_p: f64; /* The p-value of this set of alignments */

        /* The effective size of the search
         * space, for this query-subject pair */
        let mut pair_search_space: f64;
        pair_search_space = subject_length as f64 * query_length as f64;

        xsum -= fmuladd(
            (num as i32 - 1) as f64,
            log(query_start_points as f64) + log(subject_start_points as f64),
            log(pair_search_space),
        );
        xsum -= blast_ln_factorial(num as f64);

        sum_p = s_blast_sum_p(num as i32, xsum);
        sum_e = blast_karlin_pto_e(sum_p) * (searchsp_eff as f64 / pair_search_space);
    }
    if weight_divisor == 0.0
        || ({
            sum_e /= weight_divisor;
            sum_e
        }) > INT4_MAX as f64
    {
        sum_e = INT4_MAX as f64;
    }

    sum_e
}

/// Calculates the e-value if a collection of distinct alignments with
/// arbitrarily large gaps between the alignments
pub unsafe extern "C" fn blast_large_gap_sum_e(
    num: i16,
    mut xsum: f64,
    query_length: i32,
    subject_length: i32,
    searchsp_eff: i64,
    weight_divisor: f64,
) -> f64 {
    let mut sum_p: f64; /* The p-value of this set of alignments */
    let mut sum_e: f64; /* The e-value of this set of alignments */

    /* The next two variables are for compatability with Warren's code. */
    let mut lcl_subject_length: f64; /* query_length as a float */
    let mut lcl_query_length: f64; /* subject_length as a float */

    lcl_query_length = query_length as f64;
    lcl_subject_length = subject_length as f64;

    if num == 1 {
        sum_e = searchsp_eff as f64 * exp(-xsum);
    } else {
        xsum -=
            fmuladd(num as f64, log(lcl_subject_length * lcl_query_length), -blast_ln_factorial(num as f64));

        sum_p = s_blast_sum_p(num as i32, xsum);

        sum_e = blast_karlin_pto_e(sum_p) * (searchsp_eff as f64 / (lcl_query_length * lcl_subject_length));
    }
    if weight_divisor == 0.0
        || ({
            sum_e /= weight_divisor;
            sum_e
        }) > INT4_MAX as f64
    {
        sum_e = INT4_MAX as f64;
    }

    sum_e
}

/// Please see comment in blast_stat.h
pub unsafe extern "C" fn blast_fill_residue_probability(
    sequence: *const u8,
    length: i32,
    res_prob: *mut f64,
) {
    let mut frequency: [i32; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize]; /*frequency of each letter*/
    let mut i: i32; /*index*/
    let mut denominator: i32; /*length not including X's*/

    denominator = length;
    i = 0;
    while i < BLASTAA_SIZE {
        frequency[i as usize] = 0;
        i += 1;
    }

    i = 0;
    while i < length {
        if *sequence.offset(i as isize) != AMINOACID_TO_NCBISTDAA[b'X' as usize] {
            frequency[*sequence.offset(i as isize) as usize] += 1;
        } else {
            denominator -= 1;
        }
        i += 1;
    }

    i = 0;
    while i < BLASTAA_SIZE {
        if frequency[i as usize] == 0 {
            *res_prob.offset(i as isize) = 0.0;
        } else {
            *res_prob.offset(i as isize) = frequency[i as usize] as f64 / denominator as f64;
        }
        i += 1;
    }
}

/// Gets the ungapped lambda calculated for the matrix in question given
/// standard residue composition for both query and subject sequences.
/// @param matrixName name of amino acid substitution matrix [in]
/// @return lambda ungapped or 0.0 if matrix is not supported
pub unsafe extern "C" fn rp_sfind_ungapped_lambda(matrix_name: *const c_char) -> f64 {
    let mut lambda_array: *mut f64 = null_mut();
    let num_lambdas: i32 = blast_get_matrix_values(
        matrix_name,
        null_mut(),
        null_mut(),
        &raw mut lambda_array,
        null_mut(),
        null_mut(),
        null_mut(),
        null_mut(),
        null_mut(),
    ) as i32;
    if num_lambdas > 0 {
        let retval: f64 = *lambda_array.add(0);
        sfree!(lambda_array);
        return retval;
    } else {
        sfree!(lambda_array);
        return 0.0;
    }
}

///  the routine RPSFillScores computes the probability of each score weighted
///       by the probability of each query residue and fills those probabilities
///       into scoreArray and puts scoreArray as a field in
///       that in the structure that is returned
///  for indexing convenience the field storing scoreArray points to the
///       entry for score 0, so that referring to the -k index corresponds to
///       score -k
/// FIXME: This can be replaced by _PSIComputeScoreProbabilities??
/// @param matrix a position-specific score matrix with matrixLength positions [in]
/// @param matrixLength number of positions in the pssm (arg above) [in]
/// @param queryProbArray an array containing the probability of occurrence
///       of each residue in the query [in]
/// @param scoreArray an array of probabilities for each score that is
///       to be used as a field in return_sfp
/// @param return_sfp a structure to be filled in and returned [in|out]
/// @param range the size of scoreArray and is an upper bound on the
///       difference between maximum score and minimum score in the matrix [in]
/// @param alphabet_size Number of letters in the alphabet of the input
///                  score matrix [in]
pub unsafe extern "C" fn rps_fill_scores(
    matrix: *mut *mut i32,
    matrix_length: i32,
    query_prob_array: *mut f64,
    score_array: *mut f64,
    return_sfp: *mut Blast_ScoreFreq,
    range: i32,
    alphabet_size: i32,
) {
    let mut min_score: i32;
    let mut max_score: i32; /*observed minimum and maximum scores */
    let mut i: i32;
    let mut j: i32; /* indices */
    let mut recip_length: f64; /* 1/matrix length as a double */

    max_score = 0;
    min_score = max_score;
    i = 0;
    while i < matrix_length {
        j = 0;
        while j < alphabet_size {
            if j == AMINOACID_TO_NCBISTDAA[b'X' as usize] as i32 {
                j += 1;
                continue;
            }
            if *(*matrix.offset(i as isize)).offset(j as isize) > BLAST_SCORE_MIN
                && *(*matrix.offset(i as isize)).offset(j as isize) < min_score
            {
                min_score = *(*matrix.offset(i as isize)).offset(j as isize);
            }
            if *(*matrix.offset(i as isize)).offset(j as isize) > max_score {
                max_score = *(*matrix.offset(i as isize)).offset(j as isize);
            }
            j += 1;
        }
        i += 1;
    }

    (*return_sfp).obs_min = min_score;
    (*return_sfp).obs_max = max_score;
    memset(score_array.cast(), 0, (max_score - min_score + 1) as usize * size_of::<f64>());

    (*return_sfp).sprob = score_array.offset(-min_score as isize); /*center around 0*/
    recip_length = 1.0 / matrix_length as f64;
    i = 0;
    while i < matrix_length {
        j = 0;
        while j < alphabet_size {
            if j == AMINOACID_TO_NCBISTDAA[b'X' as usize] as i32 {
                j += 1;
                continue;
            }
            if *(*matrix.offset(i as isize)).offset(j as isize) >= min_score {
                *(*return_sfp).sprob.offset(*(*matrix.offset(i as isize)).offset(j as isize) as isize) =
                    fmuladd(
                        recip_length,
                        *query_prob_array.offset(j as isize),
                        *(*return_sfp)
                            .sprob
                            .offset(*(*matrix.offset(i as isize)).offset(j as isize) as isize),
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
}

pub unsafe extern "C" fn rps_rescale_pssm(
    scaling_factor: f64,
    rps_query_length: i32,
    rps_query_seq: *const u8,
    db_seq_length: i32,
    pos_matrix: *mut *mut i32,
    sbp: *mut BlastScoreBlk,
) -> *mut *mut i32 {
    let mut score_array: *mut f64; /*array of score probabilities*/
    let mut res_prob: *mut f64; /*array of probabilities for each residue*/
    let mut return_sfp: *mut Blast_ScoreFreq; /*score frequency pointers to compute lambda*/
    let mut return_matrix: *mut *mut i32; /*the PSSM to return */
    let mut initial_ungapped_lambda: f64;
    let mut scaled_initial_ungapped_lambda: f64;
    let mut correct_ungapped_lambda: f64;
    let mut final_lambda: f64;
    let mut temp: f64; /*intermediate variable for adjusting matrix*/
    let mut index: i32;
    let mut inner_index: i32;
    let mut alphabet_size: i32;

    res_prob = malloc(BLASTAA_SIZE as usize * size_of::<f64>()).cast();
    score_array = malloc(BLAST_SCORE_RANGE_MAX as usize * size_of::<f64>()).cast();
    return_sfp = malloc(size_of::<Blast_ScoreFreq>()).cast();

    blast_fill_residue_probability(rps_query_seq, rps_query_length, res_prob);

    alphabet_size = (*(*(*sbp).psi_matrix).pssm).nrows as i32;
    rps_fill_scores(
        pos_matrix,
        db_seq_length,
        res_prob,
        score_array,
        return_sfp,
        BLAST_SCORE_RANGE_MAX,
        alphabet_size,
    );

    initial_ungapped_lambda = rp_sfind_ungapped_lambda((*sbp).name);
    debug_assert!(initial_ungapped_lambda > 0.0);
    scaled_initial_ungapped_lambda = initial_ungapped_lambda / scaling_factor;
    correct_ungapped_lambda = blast_karlin_lambda_nr(return_sfp, scaled_initial_ungapped_lambda);
    sfree!(res_prob);
    sfree!(score_array);
    sfree!(return_sfp);
    if correct_ungapped_lambda == -1.0 {
        return null_mut();
    }

    final_lambda = correct_ungapped_lambda / scaled_initial_ungapped_lambda;

    /* note that the final score matrix returned has an
    alphabet size of BLASTAA_SIZE, even if the initial
    PSSM has a smaller alphabet*/
    return_matrix =
        _psi_allocate_matrix(db_seq_length as u32, BLASTAA_SIZE as u32, size_of::<i32>() as u32).cast();

    index = 0;
    while index < db_seq_length {
        inner_index = 0;
        while inner_index < alphabet_size {
            if *(*pos_matrix.offset(index as isize)).offset(inner_index as isize) <= BLAST_SCORE_MIN
                || inner_index == AMINOACID_TO_NCBISTDAA[b'X' as usize] as i32
            {
                *(*return_matrix.offset(index as isize)).offset(inner_index as isize) =
                    *(*pos_matrix.offset(index as isize)).offset(inner_index as isize);
            } else {
                temp =
                    *(*pos_matrix.offset(index as isize)).offset(inner_index as isize) as f64 * final_lambda;
                *(*return_matrix.offset(index as isize)).offset(inner_index as isize) =
                    blast_nint(temp) as i32;
            }
            inner_index += 1;
        }
        while inner_index < BLASTAA_SIZE {
            *(*return_matrix.offset(index as isize)).offset(inner_index as isize) = BLAST_SCORE_MIN;
            inner_index += 1;
        }
        index += 1;
    }

    return_matrix
}

/// 2-D array mapping compressed letters to sets
/// of ordinary protein letters
pub type CompressedReverseLookup = [[i8; (BLASTAA_SIZE+1) as usize]; (BLASTAA_SIZE+1) as usize];

/// parse the string defining the conversion between the
/// ordinary protein alphabet and a compressed alphabet
/// @param trans_string The alphabet mappig [in]
/// @param table A map from protein letter to compressed letter.
///              Protein letter that have no compressed equivalent
///              will translate to value alphabet_size [out]
/// @param compressed_alphabet_size The anticipated size of the
///              compressed alphabet [in]
/// @param rev_table A (one-to-many) mapping from compressed letter to
///              protein letter. The list of protein letters in each
///              row of the table ends with a negative value [out]
pub unsafe extern "C" fn s_build_compressed_translation(
    trans_string: *const c_char,
    table: *mut u8,
    compressed_alphabet_size: i32,
    rev_table: *mut [i8; 29],
) {
    let mut i: i32;
    let mut j: i32;
    let mut compressed_letter: i32;

    i = 0;
    while i < BLASTAA_SIZE {
        *table.offset(i as isize) = compressed_alphabet_size as u8;
        i += 1;
    }

    compressed_letter = 0;
    j = compressed_letter;
    i = j;
    while *trans_string.offset(i as isize) != 0 {
        let c: i32 = *trans_string.offset(i as isize) as i32;

        if isspace(c) != 0 {
            compressed_letter += 1;
            j = 0;
        } else if isalpha(c) != 0 {
            let aa_letter: i32 = AMINOACID_TO_NCBISTDAA[c as usize] as i32;
            *table.offset(aa_letter as isize) = compressed_letter as u8;
            (*rev_table.offset(compressed_letter as isize))[post_inc!(j) as usize] = aa_letter as i8;
            (*rev_table.offset(compressed_letter as isize))[j as usize] = -1;
        }
        i += 1;
    }

    debug_assert!(compressed_letter == compressed_alphabet_size - 1);
}

/// Calculate conditional probability of each letter in each group
/// @param sbp Structure containing alphabet information [in]
/// @param compressed_prob Array containing final probabilities [out]
/// @param compressed_alphabet_size size of the alphabet [in]
/// @param rev_table A (one-to-many) mapping from compressed letter to
///              protein letter. The list of protein letters in each
///              row of the table ends with a negative value [in]
pub unsafe extern "C" fn s_get_compressed_probs(
    sbp: *mut BlastScoreBlk,
    compressed_prob: *mut f64,
    compressed_alphabet_size: i32,
    rev_table: *mut [i8; 29],
) -> i16 {
    let mut i: i32;
    let mut letter: i32;
    let mut rfp: *mut Blast_ResFreq;

    rfp = blast_res_freq_new(sbp);
    if rfp.is_null() {
        return -1;
    }

    /* get the normalized background residue frequencies
    for the protein alphabet */
    blast_res_freq_std_comp(sbp, rfp);

    i = 0;
    while i < BLASTAA_SIZE {
        *compressed_prob.offset(i as isize) = 0.0;
        i += 1;
    }

    letter = 0;
    while letter < compressed_alphabet_size {
        let mut prob_sum: f64 = 0.0;

        /* sum the frequencies of the protein letters making
        up this compressed letter */
        i = 0;
        while i < BLASTAA_SIZE {
            let aa: i32 = (*rev_table.offset(letter as isize))[i as usize] as i32;

            if aa < 0 {
                break;
            }
            prob_sum += *(*rfp).prob.offset(aa as isize);
            i += 1;
        }

        /* compute P(i | letter) */
        i = 0;
        while i < BLASTAA_SIZE {
            let aa: i32 = (*rev_table.offset(letter as isize))[i as usize] as i32;

            if aa < 0 {
                break;
            }
            *compressed_prob.offset(aa as isize) = *(*rfp).prob.offset(aa as isize) / prob_sum;
            i += 1;
        }
        letter += 1;
    }

    blast_res_freq_free(rfp);
    0
}

/// Compute a (non-square) score matrix for a compressed alphabet
/// @param sbp Structure containing alphabet and scoring information [in]
/// @param new_alphabet Structure defining the new alphabet, including the
///                     final score matrix [in][out]
/// @param matrix_scale_factor Score matrix entries are scaled by this value [in]
/// @param rev_table A (one-to-many) mapping from compressed letter to
///              protein letter. The list of protein letters in each
///              row of the table ends with a negative value [in]
pub unsafe extern "C" fn s_build_compressed_score_matrix(
    sbp: *mut BlastScoreBlk,
    new_alphabet: *mut SCompressedAlphabet,
    mut matrix_scale_factor: f64,
    rev_table: *mut [i8; 29],
) -> i16 {
    let mut compressed_prob: [f64; BLASTAA_SIZE as usize] = [0.0; BLASTAA_SIZE as usize];
    let mut lambda: f64;
    let mut std_freqs: *mut SFreqRatios;
    let mut new_matrix: *mut SBlastScoreMatrix;
    let compressed_alphabet_size: i32 = (*new_alphabet).compressed_alphabet_size;

    /* get the ungapped lambda for the protein score matrix */
    lambda = rp_sfind_ungapped_lambda((*sbp).name);
    if lambda <= 0.0 {
        return -1;
    }

    matrix_scale_factor /= lambda;

    /* get the frequency ratios for the protein score matrix */
    std_freqs = _psi_matrix_frequency_ratios_new((*sbp).name);
    if std_freqs.is_null() {
        return -2;
    }

    /* sum the background frequencies of each compressed letter */
    if s_get_compressed_probs(sbp, compressed_prob.as_mut_ptr(), compressed_alphabet_size, rev_table) < 0 {
        _psi_matrix_frequency_ratios_free(std_freqs);
        return -3;
    }

    (*new_alphabet).matrix =
        s_blast_score_matrix_new(BLASTAA_SIZE as usize, compressed_alphabet_size as usize);
    new_matrix = (*new_alphabet).matrix;
    if !new_matrix.is_null() {
        let scores: *mut *mut i32 = (*new_matrix).data;
        let mut i: i32;
        let mut q: i32;
        let mut s: i32;
        let min_freq: f64 = BLAST_SCORE_MIN as f64 / matrix_scale_factor;

        q = 0;
        while q < BLASTAA_SIZE {
            s = 0;
            while s < compressed_alphabet_size {
                let mut val: f64 = 0.0; /* combined frequency ratio */

                i = 0;
                while i < BLASTAA_SIZE {
                    let aa: i32 = (*rev_table.offset(s as isize))[i as usize] as i32;
                    if aa < 0 {
                        break;
                    }

                    /* find the frequency of the original letter, then
                    adjust using letter's weight */
                    val = fmuladd(
                        *(*(*std_freqs).data.offset(q as isize)).offset(aa as isize),
                        compressed_prob[aa as usize],
                        val,
                    );
                    i += 1;
                }

                val = if val < 1e-8 { min_freq } else { log(val) };
                *(*scores.offset(q as isize)).offset(s as isize) =
                    blast_nint(val * matrix_scale_factor) as i32;
                s += 1;
            }
            q += 1;
        }
    }

    _psi_matrix_frequency_ratios_free(std_freqs);
    0
}

/// 23-to-10 letter compressed alphabet. Based on SE-V(10)
pub const s_alphabet10: *const c_char = c"IJLMV AST BDENZ KQR G FY P H C W".as_ptr();

/// 23-to-15 letter compressed alphabet. Based on SE_B(14)
pub const s_alphabet15: *const c_char = c"ST IJV LM KR EQZ A G BD P N F Y H C W".as_ptr();

/// Allocate a new compressed alphabet and score matrix
/// @param sbp Current score matrix information [in]
/// @param compressed_alphabet_size Desired size of compressed
///                  alphabet (current choices are limited to 10 or 15) [in]
/// @param scale_factor Score matrix entries are scaled by this value [in]
/// @return the new alphabet, or NULL on failure
pub unsafe extern "C" fn s_compressed_alphabet_new(
    sbp: *mut BlastScoreBlk,
    compressed_alphabet_size: i32,
    matrix_scale_factor: f64,
) -> *mut SCompressedAlphabet {
    let mut new_alphabet: *mut SCompressedAlphabet;
    let mut rev_table: CompressedReverseLookup = core::mem::zeroed();
    let alphabet_string: *const c_char =
        if compressed_alphabet_size == 10 { s_alphabet10 } else { s_alphabet15 };

    debug_assert!(compressed_alphabet_size == 10 || compressed_alphabet_size == 15);

    new_alphabet = calloc(1, size_of::<SCompressedAlphabet>()).cast();

    /* parse the compressed alphabet */
    (*new_alphabet).compressed_alphabet_size = compressed_alphabet_size;
    (*new_alphabet).compress_table = malloc(BLASTAA_SIZE as usize * size_of::<u8>()).cast();

    s_build_compressed_translation(
        alphabet_string,
        (*new_alphabet).compress_table,
        compressed_alphabet_size,
        rev_table.as_mut_ptr(),
    );

    /* build the corresponding score matrix */
    if s_build_compressed_score_matrix(sbp, new_alphabet, matrix_scale_factor, rev_table.as_mut_ptr()) < 0 {
        return s_compressed_alphabet_free(new_alphabet);
    }

    new_alphabet
}

/// Free a compressed alphabet and score matrix
/// @param alphabet The compressed alphabet structure
/// @return Always NULL
pub unsafe extern "C" fn s_compressed_alphabet_free(
    mut alphabet: *mut SCompressedAlphabet,
) -> *mut SCompressedAlphabet {
    if !alphabet.is_null() {
        s_blast_score_matrix_free((*alphabet).matrix);
        sfree!((*alphabet).compress_table);
        sfree!(alphabet);
    }
    null_mut()
}

/// Computes the adjustment to the lengths of the query and database sequences
/// that is used to compensate for edge effects when computing evalues.
///
/// The length adjustment is an integer-valued approximation to the fixed
/// point of the function
///
///    f(ell) = beta +
///               (alpha/lambda) * (log K + log((m - ell)*(n - N ell)))
///
/// where m is the query length n is the length of the database and N is the
/// number of sequences in the database. The values beta, alpha, lambda and
/// K are statistical, Karlin-Altschul parameters.
///
/// The value of the length adjustment computed by this routine, A,
/// will always be an integer smaller than the fixed point of
/// f(ell). Usually, it will be the largest such integer.  However, the
/// computed length adjustment, A, will also be so small that
///
///    K * (m - A) * (n - N * A) > MAX(m,n).
///
/// Moreover, an iterative method is used to compute A, and under
/// unusual circumstances the iterative method may not converge.
///
/// @param K      the statistical parameter K
/// @param logK   the natural logarithm of K
/// @param alpha_d_lambda    the ratio of the statistical parameters
///                          alpha and lambda (for ungapped alignments, the
///                          value 1/H should be used)
/// @param beta              the statistical parameter beta (for ungapped
///                          alignments, beta == 0)
/// @param query_length      the length of the query sequence
/// @param db_length         the length of the database
/// @param db_num_seqs       the number of sequences in the database
/// @param length_adjustment the computed value of the length adjustment [out]
///
/// @return   0 if length_adjustment is known to be the largest integer less
///           than the fixed point of f(ell); 1 otherwise.
pub unsafe extern "C" fn blast_compute_length_adjustment(
    k: f64,
    log_k: f64,
    alpha_d_lambda: f64,
    beta: f64,
    query_length: i32,
    db_length: i64,
    db_num_seqs: i32,
    length_adjustment: *mut i32,
) -> i32 {
    let mut i: i32; /* iteration index */
    let k_max_iterations: i32 = 20; /* maximum allowed iterations */
    let m: f64 = query_length as f64;
    let n: f64 = db_length as f64;
    let n_: f64 = db_num_seqs as f64;

    let mut ell: f64; /* A float value of the length adjustment */
    let mut ss: f64; /* effective size of the search space */
    let mut ell_min: f64 = 0.0;
    /* At each iteration i,
     * ell_min <= ell <= ell_max. */
    let mut ell_max: f64;
    let mut converged: Boolean = FALSE; /* True if the iteration converged */
    /* Value the variable ell takes at iteration
     * i + 1 */
    let mut ell_next: f64 = 0.0;
    /* Choose ell_max to be the largest nonnegative value that satisfies
     *
     *    K * (m - ell) * (n - N * ell) > MAX(m,n)
     *
     * Use quadratic formula: 2 c /( - b + sqrt( b*b - 4 * a * c )) */
    {
        /* scope of a, mb, and c, the coefficients in the quadratic formula
         * (the variable mb is -b) */
        let a: f64 = n_;
        let mb: f64 = fmuladd(m, n_, n);
        let c: f64 = fmuladd(n, m, -(MAX(m, n) / k));

        if c < 0.0 {
            *length_adjustment = 0;
            return 1;
        } else {
            ell_max = 2.0 * c / (mb + fmuladd(mb, mb, -(4.0 * a * c)).sqrt());
        }
    } /* end scope of a, mb and c */

    i = 1;
    while i <= k_max_iterations {
        /* for all iteration indices */
        let mut ell_bar: f64; /* proposed next value of ell */
        ell = ell_next;
        ss = (m - ell) * fmuladd(-n_, ell, n);
        ell_bar = fmuladd(alpha_d_lambda, log_k + log(ss), beta);
        if ell_bar >= ell {
            /* ell is no bigger than the true fixed point */
            ell_min = ell;
            if ell_bar - ell_min <= 1.0 {
                converged = TRUE;
                break;
            }
            if ell_min == ell_max {
                /* There are no more points to check */
                break;
            }
        } else {
            /* else ell is greater than the true fixed point */
            ell_max = ell;
        }
        if ell_min <= ell_bar && ell_bar <= ell_max {
            /* ell_bar is in range. Accept it */
            ell_next = ell_bar;
        } else {
            /* else ell_bar is not in range. Reject it */
            ell_next = if i == 1 { ell_max } else { (ell_min + ell_max) / 2.0 };
        }
        i += 1;
    } /* end for all iteration indices */
    if converged != 0 {
        /* the iteration converged */
        /* If ell_fixed is the (unknown) true fixed point, then we
         * wish to set (*length_adjustment) to floor(ell_fixed).  We
         * assume that floor(ell_min) = floor(ell_fixed) */
        *length_adjustment = ell_min as i32;
        /* But verify that ceil(ell_min) != floor(ell_fixed) */
        ell = ell_min.ceil();
        if ell <= ell_max {
            ss = (m - ell) * fmuladd(-n_, ell, n);
            if fmuladd(alpha_d_lambda, log_k + log(ss), beta) >= ell {
                /* ceil(ell_min) == floor(ell_fixed) */
                *length_adjustment = ell as i32;
            }
        }
    } else {
        /* else the iteration did not converge. */
        /* Use the best value seen so far */
        *length_adjustment = ell_min as i32;
    }

    if converged != 0 { 0 } else { 1 }
}

/// BlastSpougeStoE() -- given a score, return the associated Expect value
/// using Spouge's FSC
///
/// Error return value is -1.
pub unsafe extern "C" fn blast_spouge_sto_e(
    y_: i32,
    kbp: *mut Blast_KarlinBlk,
    gbp: *mut Blast_GumbelBlk,
    m_: i32,
    n_: i32,
) -> f64 {
    // the score and lambda may have been rescaled.  We will compute the scaling factor
    // and use it to scale a, alpha, and Sigma similarly.
    let scale_factor: f64 = (*kbp).lambda / (*gbp).lambda;

    // the pair-wise e-value must be scaled back to db-wise e-value
    let db_scale_factor: f64 = if (*gbp).db_length != 0 { (*gbp).db_length as f64 / n_ as f64 } else { 1.0 };

    let lambda_: f64 = (*kbp).lambda;
    let k_: f64 = (*kbp).k;
    let ai_hat_: f64 = (*gbp).a * scale_factor;
    let bi_hat_: f64 = (*gbp).b;
    let alphai_hat_: f64 = (*gbp).alpha * scale_factor;
    let betai_hat_: f64 = (*gbp).beta;
    let sigma_hat_: f64 = (*gbp).sigma * scale_factor;
    let tau_hat_: f64 = (*gbp).tau;

    /* here we consider symmetric matrix only */
    let aj_hat_: f64 = ai_hat_;
    let bj_hat_: f64 = bi_hat_;
    let alphaj_hat_: f64 = alphai_hat_;
    let betaj_hat_: f64 = betai_hat_;

    /* this is 1/sqrt(2.0*PI) */
    static const_val: f64 = 0.39894228040143267793994605993438;

    let mut m_li_y: f64;
    let mut vi_y: f64;
    let mut sqrt_vi_y: f64;
    let mut m_f: f64;
    let mut p_m_f: f64;
    let mut n_lj_y: f64;
    let mut vj_y: f64;
    let mut sqrt_vj_y: f64;
    let mut n_f: f64;
    let mut p_n_f: f64;
    let mut c_y: f64;
    let mut p1: f64;
    let mut p2: f64;
    let mut area: f64;
    let mut e_value: f64;

    m_li_y = m_ as f64 - fmuladd(ai_hat_, y_ as f64, bi_hat_);
    vi_y = MAX(2.0 * alphai_hat_ / lambda_, fmuladd(alphai_hat_, y_ as f64, betai_hat_));
    sqrt_vi_y = vi_y.sqrt();
    m_f = m_li_y / sqrt_vi_y;
    p_m_f = erf_c(-m_f / 2.0f64.sqrt()) / 2.0;
    p1 = fmuladd(m_li_y, p_m_f, sqrt_vi_y * const_val * exp(-0.5 * m_f * m_f));

    n_lj_y = n_ as f64 - fmuladd(aj_hat_, y_ as f64, bj_hat_);
    vj_y = MAX(2.0 * alphaj_hat_ / lambda_, fmuladd(alphaj_hat_, y_ as f64, betaj_hat_));
    sqrt_vj_y = vj_y.sqrt();
    n_f = n_lj_y / sqrt_vj_y;
    p_n_f = erf_c(-n_f / 2.0f64.sqrt()) / 2.0;
    p2 = fmuladd(n_lj_y, p_n_f, sqrt_vj_y * const_val * exp(-0.5 * n_f * n_f));

    c_y = MAX(2.0 * sigma_hat_ / lambda_, fmuladd(sigma_hat_, y_ as f64, tau_hat_));
    area = fmuladd(p1, p2, c_y * p_m_f * p_n_f);

    e_value = area * k_ * exp(-lambda_ * y_ as f64) * db_scale_factor;
    debug_assert!(e_value >= 0.0);

    e_value
}

/// Estimate the score for a specified expect value.
/// @param E the expect value of the alignment. [in]
/// @param gbp the Gumbel parameters. [in]
/// @param qlen the query length. [in]
/// @param slen the subject length. [in]
/// @return the score
pub unsafe extern "C" fn blast_spouge_eto_s(
    e0: f64,
    kbp: *mut Blast_KarlinBlk,
    gbp: *mut Blast_GumbelBlk,
    m: i32,
    n: i32,
) -> i32 {
    let mut a: i32 = 0;
    let mut b: i32;
    let mut c: i32;
    let mut e: f64;
    let db_scale_factor: f64 = if (*gbp).db_length != 0 { (*gbp).db_length as f64 } else { 1.0 };

    b = MAX((log(db_scale_factor / e0) / (*kbp).lambda) as i32, 2);

    e = blast_spouge_sto_e(b, kbp, gbp, m, n);

    if e > e0 {
        while e > e0 {
            a = b;
            b *= 2;
            e = blast_spouge_sto_e(b, kbp, gbp, m, n);
        }
    } else {
        a = 0;
    }
    while b - a > 1 {
        c = (a + b) / 2;
        e = blast_spouge_sto_e(c, kbp, gbp, m, n);
        if e > e0 {
            a = c;
        } else {
            b = c;
        }
    }
    a
}
