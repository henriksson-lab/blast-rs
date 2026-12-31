//! Port of `include/algo/blast/composition_adjustment/optimize_target_freq.h` and `src/algo/blast/composition_adjustment/optimize_target_freq.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::composition_adjustment::nlm_linear_algebra::{Nlm_LtriangMatrix, nlm_add_vectors, nlm_euclidean_norm, nlm_factor_ltriang_pos_def, nlm_solve_ltriang_pos_def, nlm_step_bound};
use ncbi_toolkit::c_compat::log;

// ===== src/algo/blast/composition_adjustment/optimize_target_freq.c =====

/// Compute the symmetric product A D A^T, where A is the matrix of
/// linear constraints from the problem of generating optimal target
/// frequencies. The matrix A is constant, and is used implicitly in
/// this routine.
///
/// The symmetric product
/// \f[
///     A D A^T = \sum_{k = 0}^{n - 1} d_k \times A[:][k] \times A[:][k]^T,
/// \f]
/// where n = alphsize * alphsize and A[:][k] is column k of A.
///
/// @param alphsize     the size of the alphabet for this minimization
///                     problem
/// @param W            the product, a matrix of size 2 * alphsize - 1
/// @param diagonal     a vector that represents the diagonal of D, of
///                     length alphsize * alphsize
pub fn scaled_symmetric_product_a(w: &mut Nlm_LtriangMatrix, diagonal: &[f64], alphsize: i32) {
    let alphsize = alphsize as usize;
    let m = 2 * alphsize - 1; /* The number of rows in A; also the size of W */

    for row_w in 0..m {
        w.row_mut(row_w).fill(0.0);
    }
    for (i, diagonal) in diagonal.chunks_exact(alphsize).take(alphsize).enumerate() {
        for (j, dd) in diagonal.iter().enumerate() {
            w.row_mut(j)[j] += dd;
        }
        if i > 0 {
            let w_i = w.row_mut(i + alphsize - 1);
            for (j, dd) in diagonal.iter().enumerate() {
                w_i[j] += dd;
                w_i[i + alphsize - 1] += dd;
            }
        }
    }
}

/// Compute the product y = beta * y + alpha * A * x, where A is the
/// constraint matrix for the problem of generating optimal target
/// frequencies.  If beta == 0.0, then y need not be initialized before
/// calling routine.
///
/// @param beta         a scalar
/// @param alphsize     the alphabet size for this minimization problem
/// @param y            a vector of size 2 * alphsize - 1
/// @param alpha        a scalar
/// @param x            a vector of size alphsize * alphsize
pub fn multiply_by_a(beta: f64, y: &mut [f64], alphsize: i32, alpha: f64, x: &[f64]) {
    let alphsize = alphsize as usize;
    let y = &mut y[..2 * alphsize - 1];
    if beta == 0.0 {
        /* Initialize y to zero, without reading any elements from y */
        y.fill(0.0);
    } else if beta != 1.0 {
        /* rescale y */
        y.iter_mut().for_each(|y_i| *y_i *= beta);
    }
    let (y_cols, y_rows) = y.split_at_mut(alphsize);
    for x_i in x.chunks_exact(alphsize).take(alphsize) {
        for (y_j, x_ij) in y_cols.iter_mut().zip(x_i) {
            *y_j += alpha * x_ij;
        }
    }
    for (y_i, x_i) in y_rows.iter_mut().zip(x.chunks_exact(alphsize).skip(1)) {
        for x_ij in x_i {
            *y_i += alpha * x_ij;
        }
    }
}

/// Compute the product y = beta * y + alpha * A^T * x, where A^T is
/// the transpose of the constraint matrix for the problem of
/// generating optimal target frequencies.  If beta == 0.0, then y need
/// not be initialized before calling routine.
///
/// @param beta         a scalar
/// @param alphsize     the alphabet size for this minimization problem
/// @param y            a vector of size alphsize * alphsize
/// @param alpha        a scalar
/// @param x            a vector of size 2 * alphsize - 1
pub fn multiply_by_atranspose(beta: f64, y: &mut [f64], alphsize: i32, alpha: f64, x: &[f64]) {
    let alphsize = alphsize as usize;
    let y = &mut y[..alphsize * alphsize];
    if beta == 0.0 {
        /* Initialize y to zero, without reading any elements from y */
        y.fill(0.0);
    } else if beta != 1.0 {
        /* rescale y */
        y.iter_mut().for_each(|y_k| *y_k *= beta);
    }
    for (i, y_i) in y.chunks_exact_mut(alphsize).enumerate() {
        if i > 0 {
            let x_row = x[i + alphsize - 1];
            for (y_k, x_j) in y_i.iter_mut().zip(x) {
                *y_k += alpha * x_j;
                *y_k += alpha * x_row;
            }
        } else {
            for (y_k, x_j) in y_i.iter_mut().zip(x) {
                *y_k += alpha * x_j;
            }
        }
    }
}

/// Calculate the residuals of the linear constraints of the score
/// matrix optimization problem.
///
/// @param rA           the residual vector of the linear constraints
/// @param alphsize     the alphabet size for this minimization problem
/// @param x            the substitution probabilities
/// @param row_sums     row sums of the substitution probabilities
/// @param col_sums     column sums of the substitution probabilities
pub fn residuals_linear_constraints(r_a: &mut [f64], alphsize: i32, x: &[f64], row_sums: &[f64], col_sums: &[f64]) {
    let n = alphsize as usize;
    r_a[..n].copy_from_slice(&col_sums[..n]);
    r_a[n..2 * n - 1].copy_from_slice(&row_sums[1..n]);
    multiply_by_a(1.0, r_a, alphsize, -1.0, x);
}

/// Compute the dual residual vector of the optimization problem.  The
/// dual residual vector is also known as the gradient of the
/// Lagrangian function.
///
/// @param resids_x     the dual residual vector
/// @param z            dual variables (Lagrange multipliers)
/// @param alphsize     the alphabet size for this optimization problem
/// @param grads        the gradient of the objective function, an
///                     possibly the nonlinear relative entropy constraint.
/// @param constrain_rel_entropy    if true, then the relative entropy
///                                 constraint is used in this optimization
///                                 problem.
pub fn dual_residuals(resids_x: &mut [f64], alphsize: i32, grads: &[Vec<f64>; 2], z: &[f64], constrain_rel_entropy: bool) {
    if constrain_rel_entropy {
        /* dual variable for the relative
        entropy constraint */
        let eta = z[(2 * alphsize - 1) as usize];
        for ((resid, grad_0), grad_1) in resids_x.iter_mut().zip(&grads[0]).zip(&grads[1]) {
            *resid = -grad_0 + eta * grad_1;
        }
    } else {
        for (resid, grad_0) in resids_x.iter_mut().zip(&grads[0]) {
            *resid = -grad_0;
        }
    }
    multiply_by_atranspose(1.0, resids_x, alphsize, 1.0, z);
}

/// Calculate the primal and dual residuals the optimization problem,
/// and their combined Euclidean norm.
///
/// @param rnorm        the Euclidean norm of the residuals
/// @param resids_x     the dual residual vector (gradient of the
///                     Lagrangian)
/// @param alphsize     size of the alphabet for this minimization
///                     problem
/// @param resids_z     the primal residual vector (residuals of the
///                     original constraints)
/// @param values       a vector containing the values of the nonlinear
///                     functions
/// @param grads        a matrix whose rows are the gradients of the
///                     nonlinear functions
/// @param row_sums     row sums of the substitution probabilities
/// @param col_sums     column sums of the substitution probabilities
/// @param relative_entropy          target relative entropy
/// @param x            the substitution probabilities
/// @param z            the dual variables (Lagrange multipliers)
/// @param constrain_rel_entropy    if true, the relative entropy
///                                 constraint is used
pub fn calculate_residuals(
    rnorm: &mut f64,
    resids_x: &mut [f64],
    alphsize: i32,
    resids_z: &mut [f64],
    values: &[f64; 2],
    grads: &[Vec<f64>; 2],
    row_sums: &[f64],
    col_sums: &[f64],
    x: &[f64],
    z: &[f64],
    constrain_rel_entropy: bool,
    relative_entropy: f64,
) {
    /* Euclidean norms of the primal and dual residuals */
    let norm_resids_z: f64;
    let norm_resids_x: f64;
    let m_a = (2 * alphsize - 1) as usize; /* number of linear constraints */

    dual_residuals(resids_x, alphsize, grads, z, constrain_rel_entropy);
    norm_resids_x = nlm_euclidean_norm(resids_x);

    residuals_linear_constraints(resids_z, alphsize, x, row_sums, col_sums);

    if constrain_rel_entropy {
        resids_z[m_a] = relative_entropy - values[1];

        norm_resids_z = nlm_euclidean_norm(&resids_z[..m_a + 1]);
    } else {
        norm_resids_z = nlm_euclidean_norm(&resids_z[..m_a]);
    }
    *rnorm = (norm_resids_x * norm_resids_x + norm_resids_z * norm_resids_z).sqrt();
}

/// Represents the inverse of the matrix of the linear system that must
/// be solved at every iteration of Newton's method.  If J is the
/// Jacobian of all constraints, then the system has the form
///
///     (D     J^T)
///     (J     0  ),
///
/// where D is a diagonal matrix.  This matrix may be block reduced to
/// the form.
///
///     (D    J^T          )
///     (0    -J D^{-1} J^T)
///
/// Neither the matrix nor its inverse are stored explicitly. Rather, a
/// factorization of -J D^{-1} J^T, and the sufficient information to
/// backsolve using this factorization are stored.
pub struct ReNewtonSystem {
    /// the size of the alphabet
    pub alphsize: i32,
    /// if true, use the relative entropy
    /// constraint for this optimization
    /// problem
    pub constrain_rel_entropy: bool,
    /// A lower-triangular matrix
    /// representing a factorization of
    /// the (2,2) block, -J D^{-1} J^T, of
    /// the condensed linear system
    pub w: Nlm_LtriangMatrix,
    /// The diagonal elements of the
    /// inverse of the necessarily
    /// diagonal (1,1) block of the linear
    /// system
    pub dinv: Vec<f64>,
    /// the gradient of the
    /// relative-entropy constraint, if
    /// this constraint is used.
    pub grad_re: Vec<f64>,
}

/// Create a new uninitialized ReNewtonSystem; the fields are
/// initialized by the FactorReNewtonSystem procedure.
/// ReNewtonSystemNew and FactorReNewtonSystem are called from only the
/// newt procedure.
///
/// @param alphsize    the size of the alphabet for this optimization
///                     problem.
pub fn re_newton_system_new(alphsize: i32) -> ReNewtonSystem {
    let n = (alphsize * alphsize) as usize;
    ReNewtonSystem {
        alphsize,
        constrain_rel_entropy: true,
        w: Nlm_LtriangMatrix::new(2 * alphsize as usize),
        dinv: vec![0.0; n],
        grad_re: vec![0.0; n],
    }
}

/// Factor the linear system to be solved in this iteration of Newton's
/// method.
///
/// @param newton_system      holds the factorization
/// @param x                  the primal variables, representing the
///                           target frequencies.
/// @param z                  the dual variables (Lagrange multipliers)
/// @param grads              gradient of the objective function and
///                           (if used) the relative entropy constraint
/// @param constrain_rel_entropy    if true, then the relative entropy
///                                 constraint is used for this optimization
///                                 problem.
/// @param workspace          an allocated workspace array at least
///                           as large as the number of target frequencies
pub fn factor_re_newton_system(
    newton_system: &mut ReNewtonSystem,
    x: &[f64],
    z: &[f64],
    grads: &[Vec<f64>; 2],
    constrain_rel_entropy: bool,
    workspace: &mut [f64],
) {
    let m: i32; /* the length of z */

    newton_system.constrain_rel_entropy = constrain_rel_entropy;
    /* The names of the local variables match the names of the fields. */
    let ReNewtonSystem { alphsize, w, dinv, grad_re, .. } = newton_system;
    let alphsize = *alphsize;

    m = if constrain_rel_entropy { 2 * alphsize } else { 2 * alphsize - 1 };

    /* The original system has the form
     *
     *     (D     J^T)
     *     (J     0  ).
     *
     * We block reduce the system to
     *
     *     (D    J^T          )
     *     (0    -J D^{-1} J^T).
     *
     * First we find the inverse of the diagonal matrix D. */
    if constrain_rel_entropy {
        /* dual variable for the relative
        entropy constraint */
        let eta = z[(m - 1) as usize];
        for (dinv, x) in dinv.iter_mut().zip(x) {
            *dinv = x / (1.0 - eta);
        }
    } else {
        dinv.copy_from_slice(x);
    }

    /* Then we compute J D^{-1} J^T; First fill in the part that corresponds
     * to the linear constraints */
    scaled_symmetric_product_a(w, dinv, alphsize);

    if constrain_rel_entropy {
        /* Save the gradient of the relative entropy constraint. */
        grad_re.copy_from_slice(&grads[1]);

        /* Fill in the part of J D^{-1} J^T that corresponds to the relative
         * entropy constraint. */
        let w_last = w.row_mut((m - 1) as usize);
        let mut sum = 0.0;
        for ((workspace, dinv), grad_re) in workspace.iter_mut().zip(&*dinv).zip(&*grad_re) {
            *workspace = dinv * grad_re;

            sum += grad_re * *workspace;
        }
        w_last[(m - 1) as usize] = sum;
        multiply_by_a(0.0, w_last, alphsize, 1.0, workspace);
    }
    /* Factor J D^{-1} J^T and save the result in W. */
    nlm_factor_ltriang_pos_def(w, m);
}

/// Solve the linear system for this iteration of Newton's method, using
/// the matrix factored by the FactorReNewtonSystem routine.
///
/// @param x               on entry, the dual residuals; on exit, the
///                        step in the primal variables.
/// @param z               on entry, the primal residuals; on exit, the
///                        step in the dual variables.
/// @param newton_system   the factored matrix for the Newton system.
/// @param workspace       an allocated workspace array at least
///                        as large as the number of target frequencies
pub fn solve_re_newton_system(x: &mut [f64], z: &mut [f64], newton_system: &ReNewtonSystem, workspace: &mut [f64]) {
    let m_a: i32; /* the number of linear constraints */
    let m: i32; /* the size of z */

    /* Local variables that represent fields of newton_system */
    let ReNewtonSystem { alphsize, constrain_rel_entropy, w, dinv, grad_re } = newton_system;
    let (alphsize, constrain_rel_entropy) = (*alphsize, *constrain_rel_entropy);

    m_a = 2 * alphsize - 1;
    m = if constrain_rel_entropy { m_a + 1 } else { m_a };

    /* Apply the same block reduction to the right-hand side as was
     * applied to the matrix:
     *
     *     rzhat = rz - J D^{-1} rx
     */
    for ((workspace, x), dinv) in workspace.iter_mut().zip(&*x).zip(dinv) {
        *workspace = x * dinv;
    }
    multiply_by_a(1.0, z, alphsize, -1.0, workspace);

    if constrain_rel_entropy {
        let z_last = &mut z[(m - 1) as usize];
        for (grad_re, workspace) in grad_re.iter().zip(&*workspace) {
            *z_last -= grad_re * workspace;
        }
    }

    /* Solve for step in z, using the inverse of J D^{-1} J^T */
    nlm_solve_ltriang_pos_def(z, m, w);

    /* Backsolve for the step in x, using the newly-computed step in z.
     *
     *     x = D^{-1) (rx + J\T z)
     */
    if constrain_rel_entropy {
        let z_last = z[(m - 1) as usize];
        for (x, grad_re) in x.iter_mut().zip(grad_re) {
            *x += grad_re * z_last;
        }
    }
    multiply_by_atranspose(1.0, x, alphsize, 1.0, z);

    for (x, dinv) in x.iter_mut().zip(dinv) {
        *x *= dinv;
    }
}

/// Evaluate the nonlinear functions and derivatives associated with
/// the problem of generating optimal target frequencies.
///
/// @param values        values[0] is the value of the objective function
///                      and values[1] is the relative entropy
/// @param grads         grads[0] is the gradient of the objective function
///                      and grad[1] is the gradient of the relative entropy
///                      constraint
/// @param alphsize      the alphabet size for this problem
/// @param x             the primal variables
/// @param q             target frequencies of the standard matrix
/// @param scores        scores as computed using the target frequencies
///                      of the standard matrix, but the composition
///                      of the sequences being compared (scaled to
///                      lambda = 1).
/// @param constrain_rel_entropy     if true, the relative entropy constraint
///                                  is used in this optimization problem
pub fn evaluate_re_functions(
    values: &mut [f64; 2],
    grads: &mut [Vec<f64>; 2],
    x: &[f64],
    q: &[f64],
    scores: &[f64],
    constrain_rel_entropy: bool,
) {
    let [grad_0, grad_1] = grads;

    *values = [0.0, 0.0];
    for ((((x, q), scores), grad_0), grad_1) in x.iter().zip(q).zip(scores).zip(grad_0).zip(grad_1) {
        let mut temp = log(x / q); /* holds intermediate values in a computation */

        values[0] += x * temp;
        *grad_0 = temp + 1.0;

        if constrain_rel_entropy {
            temp += scores;

            values[1] += x * temp;
            *grad_1 = temp + 1.0;
        }
    }
}

/// Compute a set of scores (scaled to lambda = 1) from a set of target
/// frequencies and a set of background frequencies.  The target
/// frequencies need not be consistent with the background
/// frequencies.
///
/// @param scores        the resulting vector of scores, interpreted
///                      as a matrix stored in row major order
/// @param alphsize      the size of the alphabet
/// @param target_freqs  target frequencies, interpreted as a matrix
///                      stored in row-major order
/// @param row_freqs     background frequencies of one sequence
/// @param col_freqs     background frequencies of the other sequence
pub fn compute_scores_from_probs(scores: &mut [f64], alphsize: i32, target_freqs: &[f64], row_freqs: &[f64], col_freqs: &[f64]) {
    let alphsize = alphsize as usize;
    for ((scores, target_freqs), row_freq) in scores.chunks_exact_mut(alphsize).zip(target_freqs.chunks_exact(alphsize)).zip(row_freqs) {
        for ((score, target_freq), col_freq) in scores.iter_mut().zip(target_freqs).zip(col_freqs) {
            *score = log(target_freq / (row_freq * col_freq));
        }
    }
}

/// Documented in optimized_target_freq.h
pub fn blast_optimize_target_frequencies(
    x: &mut [f64],
    alphsize: i32,
    iterations: &mut i32,
    q: &[f64],
    row_sums: &[f64],
    col_sums: &[f64],
    constrain_rel_entropy: bool,
    relative_entropy: f64,
    tol: f64,
    maxits: i32,
) -> i32 {
    let mut its: i32; /* number of iterations that have been performed */
    let n = (alphsize * alphsize) as usize; /* number of target frequencies; the size of x */
    let m_a = 2 * alphsize - 1; /* number of linear constraints */
    let m = if constrain_rel_entropy { m_a + 1 } else { m_a }; /* total number of constraints */

    /* values of the nonlinear functions
    at this iterate */
    let mut values: [f64; 2] = [0.0; 2];
    /* gradients of the nonlinear
    functions at this iterate */
    let mut grads = [vec![0.0; n], vec![0.0; n]];

    /* factored matrix of the linear
    system to be solved at this
    iteration */
    let mut newton_system = re_newton_system_new(alphsize);
    let mut z = vec![0.0; (m_a + 1) as usize]; /* dual variables (Lagrange multipliers) */
    let mut resids_x = vec![0.0; n]; /* dual residuals (gradient of Lagrangian) */
    let mut resids_z = vec![0.0; (m_a + 1) as usize]; /* primal (constraint) residuals */
    /* norm of the residuals for the
    current iterate */
    let mut rnorm: f64 = 0.0;
    /* a scoring matrix, with lambda = 1,
    generated from q, row_sums and
    col_sums */
    let mut old_scores = vec![0.0; n];
    let mut workspace = vec![0.0; n]; /* A vector for intermediate computations */
    let (x, q) = (&mut x[..n], &q[..n]);

    compute_scores_from_probs(&mut old_scores, alphsize, q, row_sums, col_sums);

    /* Use q as the initial value for x */
    x.copy_from_slice(q);
    /* Initialize the iteration count. Note that we may
    converge in zero iterations if the initial x is
    optimal. */
    its = 0;
    while its <= maxits {
        /* Compute the residuals */
        evaluate_re_functions(&mut values, &mut grads, x, q, &old_scores, constrain_rel_entropy);
        calculate_residuals(
            &mut rnorm,
            &mut resids_x,
            alphsize,
            &mut resids_z,
            &values,
            &grads,
            row_sums,
            col_sums,
            x,
            &z,
            constrain_rel_entropy,
            relative_entropy,
        );

        /* and check convergence; the test correctly handles the case
        in which rnorm is NaN (not a number). */
        if !(rnorm > tol) {
            /* We converged at the current iterate */
            break;
        } else {
            /* we did not converge, so increment the iteration counter
            and start a new iteration */
            its += 1;
            if its <= maxits {
                /* We have not exceeded the maximum number of iterations;
                take a Newton step. */
                /* a positive number used to scale the
                Newton step. */
                let mut alpha: f64;

                factor_re_newton_system(&mut newton_system, x, &z, &grads, constrain_rel_entropy, &mut workspace);
                solve_re_newton_system(&mut resids_x, &mut resids_z, &newton_system, &mut workspace);

                /* Calculate a value of alpha that ensure that x is
                positive */
                alpha = nlm_step_bound(x, &resids_x, 1.0 / 0.95);
                alpha *= 0.95;

                nlm_add_vectors(x, n as i32, alpha, &resids_x);
                nlm_add_vectors(&mut z, m, alpha, &resids_z);
            }
        }
    }
    /* true if Newton's method converged
    to a *minimizer* (strong
    second-order point) */
    let mut converged = false;
    if its <= maxits && rnorm <= tol {
        /* Newton's iteration converged */
        if !constrain_rel_entropy || z[(m - 1) as usize] < 1.0 {
            /* and the final iterate is a minimizer */
            converged = true;
        }
    }
    *iterations = its;
    if converged { 0 } else { 1 }
}
