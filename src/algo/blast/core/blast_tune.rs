//! Port of `include/algo/blast/core/blast_tune.h` and `src/algo/blast/core/blast_tune.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::MIN;

// ===== src/algo/blast/core/blast_tune.c =====

/// structure containing intermediate data to be processed
#[derive(Default)]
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
    pub power_matrix: Vec<f64>,
    /// scratch space for matrix multiply
    pub prod_matrix: Vec<f64>,
}

/// the probability that a random alignment will be found.
/// Given particulars about the alignment, we will attempt
/// to compute the largest blastn word size that has at least
/// this probability of finding a random alignment
pub const TARGET_HIT_PROB: f64 = 0.98;

/// Set up for the next calculation of hit probability.
/// @param m Space for the Markov chain calculation [in][out]
/// @param new_word_size The blastn word size to be used
///              for the current test. The internally generated
///              matrix has dimension one larger than this [in]
/// @param percent_identity The desired amount of identity in
///              alignments. A fractional number (0...1) [in]
pub fn s_matrix_data_reset(m: &mut MatrixData, new_word_size: i32, percent_identity: f64) {
    m.hit_probability = 0.0;
    m.percent_identity = percent_identity;
    m.matrix_dim = new_word_size + 1;

    /* reallocate the two scratch matrices only if the new
    matrix dimension exceeds the amount of space previously
    allocated */
    if m.matrix_dim > m.matrix_dim_alloc {
        let num_cells = (m.matrix_dim * m.matrix_dim) as usize;
        m.matrix_dim_alloc = m.matrix_dim;
        m.power_matrix.resize(num_cells, 0.0);
        m.prod_matrix.resize(num_cells, 0.0);
    }
}

/// Loads the initial value for matrix exponentiation. This is
///  the starting Markov chain described in the reference.
/// @param matrix The matrix to be initialized [in][out]
/// @param matrix_dim Dimension of the matrix [in]
/// @param identity The desired amount of identity in
///              alignments. A fractional number (0...1) [in]
pub fn s_set_initial_matrix(matrix: &mut [f64], matrix_dim: i32, identity: f64) {
    let dim = matrix_dim as usize;
    let matrix = &mut matrix[..dim * dim];
    matrix.fill(0.0);

    for (i, row) in matrix.chunks_exact_mut(dim).enumerate() {
        if i < dim - 1 {
            row[0] = 1.0 - identity;
            row[i + 1] = identity;
        } else {
            row[i] = 1.0;
        }
    }
}

/// Multiply the current exponentiated matrix by the original
///  state transition matrix. Since the latter is very sparse and
///  has a regular structure, this operation is essentially
///  instantaneous compared to an ordinary matrix-matrix multiply
/// @param a Matrix to multiply [in]
/// @param identity The desired amount of identity in
///              alignments. A fractional number (0...1). Note that
///              this is the only information needed to create the
///              state transition matrix, and its structure is sufficiently
///              regular that the matrix can be implicitly used [in]
/// @param prod space for the matrix product [out]
/// @param dim The dimension of all matrices [in]
pub fn s_matrix_multiply(a: &[f64], identity: f64, prod: &mut [f64], dim: i32) {
    let dim = dim as usize;
    let comp_identity = 1.0 - identity;

    for (a_row, prod_row) in a.chunks_exact(dim).zip(prod.chunks_exact_mut(dim)).take(dim) {
        /* compute the first column of the product */
        let mut accum = 0.0;
        for x in &a_row[..dim - 1] {
            accum += x;
        }
        prod_row[0] = comp_identity * accum;

        /* computed the second to the last columns */
        for j in 1..dim {
            prod_row[j] = identity * a_row[j - 1];
        }

        /* modify the last column slightly */
        prod_row[dim - 1] += a_row[dim - 1];
    }
}

/// Multiply a square matrix by itself
/// @param a The matrix [in]
/// @param prod Space to store the product [out]
/// @param dim The matrix dimesnion [in]
pub fn s_matrix_square(a: &[f64], prod: &mut [f64], dim: i32) {
    let full_entries = (dim & !3) as usize;
    let dim = dim as usize;

    /* matrix multiplication is probably the most heavily
    studied computational problem, and there are many
    high-quality implementations for computing matrix
    products. All of them 1) are enormously faster than
    this implementation, 2) are far more complicated than
    is practical, 3) are optimized for matrix sizes much
    larger than are dealt with here, and 4) are not worth
    adding a dependency on a BLAS implementation just for
    this application. The following is 'fast enough' */
    for (a_row, prod_row) in a.chunks_exact(dim).zip(prod.chunks_exact_mut(dim)).take(dim) {
        for j in 0..dim {
            let a_col = |k: usize| a[k * dim + j];
            let mut accum = 0.0;
            for k in (0..full_entries).step_by(4) {
                accum += a_row[k] * a_col(k)
                    + a_row[k + 1] * a_col(k + 1)
                    + a_row[k + 2] * a_col(k + 2)
                    + a_row[k + 3] * a_col(k + 3);
            }
            for (k, a_k) in a_row.iter().enumerate().take(dim).skip(full_entries) {
                accum += a_k * a_col(k);
            }

            prod_row[j] = accum;
        }
    }
}

/// For fixed word size and alignment properties, compute
/// the probability that blastn with that word size will
/// find a seed within a random alignment.
/// @param m Space for the Markov chain calculation [in][out]
/// @param word_size The blastn word size [in]
/// @param min_percent_identity How much identity is expected in
///              random alignments. Less identity means the probability of
///              finding such alignments is decreased [in]
/// @param min_align_length The smallest alignment length desired.
///              Longer length gives blastn more leeway to find seeds
///              and increases the computed probability that alignments
///              will be found [in]
/// @return 0 if the probability was successfully computed
pub fn s_find_hit_probability(
    m: &mut MatrixData,
    word_size: i32,
    min_percent_identity: f64,
    min_align_length: i32,
) -> i16 {
    let mut mask: u32;
    let mut num_squares: i32 = 0;

    if min_align_length == 0 {
        return -3;
    }

    s_matrix_data_reset(m, word_size, min_percent_identity);

    /* initialize the matrix of state transitions */
    s_set_initial_matrix(&mut m.power_matrix, m.matrix_dim, min_percent_identity);

    /* Exponentiate the starting matrix. The probability desired
    is the top right entry of the resulting matrix. Use left-to-
    right binary exponentiation, since this allows the original
    (very sparse) transition matrix to be used throughout the
    exponentiation process */
    mask = 0x80000000;
    while min_align_length as u32 & mask == 0 {
        mask /= 2;
    }

    mask /= 2;
    num_squares = 0;
    while mask != 0 {
        if num_squares == 0 {
            s_matrix_multiply(&m.power_matrix, m.percent_identity, &mut m.prod_matrix, m.matrix_dim);
        } else {
            s_matrix_square(&m.power_matrix, &mut m.prod_matrix, m.matrix_dim);
        }
        core::mem::swap(&mut m.prod_matrix, &mut m.power_matrix);

        if min_align_length as u32 & mask != 0 {
            s_matrix_multiply(&m.power_matrix, m.percent_identity, &mut m.prod_matrix, m.matrix_dim);
            core::mem::swap(&mut m.prod_matrix, &mut m.power_matrix);
        }
        mask /= 2;
        num_squares += 1;
    }

    m.hit_probability = m.power_matrix[m.matrix_dim as usize - 1];
    0
}

/// For specified alignment properties, compute the blastn word size
/// that will cause random alignments with those properties to be
/// found with specified (high) probability.
/// @param m Space for the Markov chain calculation [in][out]
/// @param min_percent_identity How much identity is expected in
///              random alignments [in]
/// @param min_align_length The smallest alignment length desired [in]
/// @return The optimal word size, or zero if the optimization
///         process failed
pub fn s_find_word_size(
    m: &mut MatrixData,
    min_percent_identity: f64,
    min_align_length: i32,
) -> i32 {
    let k_min_w: f64 = 4.0; /* minimum acceptable word size */
    let k_max_w: f64 = 110.0; /* maximum acceptable word size */
    let mut w0: f64;
    let mut p0: f64;
    let mut w1: f64;
    let mut p1: f64;

    /* we treat the optimization problem as an exercise in
    rootfinding, and use bisection. Bisection is appropriate
    here because the root does not need to be found to
    high accuracy (since the final word size must be an
    integer) and because the function described by
    s_FindHitProbability is monotonically decreasing but
    can drop off very sharply, i.e. can still be badly behaved.

    Begin by bracketing the target probability. The initial range
    should be appropriate for common searches */
    w1 = 28.0;
    if s_find_hit_probability(m, (w1 + 0.5) as i32, min_percent_identity, min_align_length) != 0 {
        return 0;
    }
    p1 = m.hit_probability - TARGET_HIT_PROB;

    w0 = 11.0;
    if s_find_hit_probability(m, (w0 + 0.5) as i32, min_percent_identity, min_align_length) != 0 {
        return 0;
    }
    p0 = m.hit_probability - TARGET_HIT_PROB;

    /* modify the initial range if it does not bracket the
    target probability */
    if p1 > 0.0 {
        /* push the range to the right. Progressively double
        the word size until the root is bracketed or the
        maximum word size is reached */
        while p1 > 0.0 && w1 < k_max_w {
            w0 = w1;
            p0 = p1;
            w1 = MIN(2.0 * w1, k_max_w);
            if s_find_hit_probability(m, (w1 + 0.5) as i32, min_percent_identity, min_align_length) != 0 {
                return 0;
            }
            p1 = m.hit_probability - TARGET_HIT_PROB;
        }

        /* if the root is still not bracketed, return the
        largest possible word size */
        if p1 > 0.0 {
            return (w1 + 0.5) as i32;
        }
    } else if p0 < 0.0 {
        /* push the range to the left. The smallest word size
        is reached much sooner, so choose it immediately */
        w1 = w0;
        p1 = p0;
        w0 = k_min_w;
        if s_find_hit_probability(m, (w0 + 0.5) as i32, min_percent_identity, min_align_length) != 0 {
            return 0;
        }
        p0 = m.hit_probability - TARGET_HIT_PROB;

        /* and return that word size if it's still not enough */
        if p0 < 0.0 {
            return (w0 + 0.5) as i32;
        }
    }

    /* bisect the initial range until the bounds have
    converged to each other */
    while (w1 - w0).abs() > 1.0 {
        
        let w2: f64 = (w0 + w1) / 2.0;

        if s_find_hit_probability(m, (w2 + 0.5) as i32, min_percent_identity, min_align_length) != 0 {
            return 0;
        }
        let p2: f64 = m.hit_probability - TARGET_HIT_PROB;

        if p2 > 0.0 {
            w0 = w2;
            p0 = p2;
        } else {
            w1 = w2;
            p1 = p2;
        }
    }

    /* conservatively return the lower bound, since that gives
    a more accurate word size */
    (w0 + 0.5) as i32
}

/// see blast_tune.h
pub extern "C-unwind" fn blast_find_best_nucleotide_word_size(
    min_percent_identity: f64,
    mut min_align_length: i32,
) -> i32 {
    /* perform sanity checks */
    if min_percent_identity >= 1.0 || min_percent_identity < 0.6 {
        return 0;
    }

    if min_align_length > 10000 {
        min_align_length = 10000;
    } else if min_align_length < 0 {
        return 0;
    } else if min_align_length < 8 {
        return 4;
    }

    /* find the best word size */
    s_find_word_size(&mut MatrixData::default(), min_percent_identity, min_align_length)
}
