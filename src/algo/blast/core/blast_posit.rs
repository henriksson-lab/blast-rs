//! Port of `src/algo/blast/core/blast_posit.c` and `src/algo/blast/core/blast_posit.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_stat::Blast_KarlinBlk;
use crate::algo::blast::core::matrix_freq_ratios::SFreqRatios;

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
