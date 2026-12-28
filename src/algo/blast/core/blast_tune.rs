//! Port of `include/algo/blast/core/blast_tune.h` and `src/algo/blast/core/blast_tune.c` (NCBI BLAST+ 2.17.0).


// ===== src/algo/blast/core/blast_tune.c =====

/// structure containing intermediate data to be processed
#[repr(C)]
#[derive(Clone, Copy)]
pub struct MatrixData {
    /// max matrix size
    pub matrix_dim_alloc: i32,
    /// current matrix size
    pub matrix_dim: i32,
    /// for the current Markov chain, the
    /// probability that blastn will find
    /// a hit of specified length with
    /// specified identity
    pub hit_probability: f64,
    /// the target percent identity, used
    /// to choose the blastn word size
    pub percent_identity: f64,
    /// space for iterated Markov chain
    pub power_matrix: *mut f64,
    /// scratch space for matrix multiply
    pub prod_matrix: *mut f64,
}

/// the probability that a random alignment will be found.
/// Given particulars about the alignment, we will attempt
/// to compute the largest blastn word size that has at least
/// this probability of finding a random alignment
pub const TARGET_HIT_PROB: f64 = 0.98;
