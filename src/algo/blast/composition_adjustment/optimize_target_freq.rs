//! Port of `include/algo/blast/composition_adjustment/optimize_target_freq.h` and `src/algo/blast/composition_adjustment/optimize_target_freq.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, free, malloc, memcpy};
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::{nlm_add_vectors, nlm_dense_matrix_free, nlm_dense_matrix_new, nlm_euclidean_norm, nlm_factor_ltriang_pos_def, nlm_ltriang_matrix_new, nlm_solve_ltriang_pos_def, nlm_step_bound};
use crate::c_compat::{fmuladd, log, pre_inc};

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
pub unsafe extern "C" fn scaled_symmetric_product_a(w: *mut *mut f64, diagonal: *const f64, alphsize: i32) {
    let mut row_w: i32;
    let mut col_w: i32; /* iteration indices over the rows and columns of W */
    let mut i: i32;
    let mut j: i32; /* iteration indices over characters in the alphabet */
    let mut m: i32; /* The number of rows in A; also the size of W */

    m = 2 * alphsize - 1;

    row_w = 0;
    while row_w < m {
        col_w = 0;
        while col_w <= row_w {
            *(*w.offset(row_w as isize)).offset(col_w as isize) = 0.0;
            col_w += 1;
        }
        row_w += 1;
    }
    i = 0;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            let mut dd: f64; /* an individual diagonal element */

            dd = *diagonal.offset((i * alphsize + j) as isize);

            *(*w.offset(j as isize)).offset(j as isize) += dd;
            if i > 0 {
                *(*w.offset((i + alphsize - 1) as isize)).offset(j as isize) += dd;
                *(*w.offset((i + alphsize - 1) as isize)).offset((i + alphsize - 1) as isize) += dd;
            }
            j += 1;
        }
        i += 1;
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
pub unsafe extern "C" fn multiply_by_a(beta: f64, y: *mut f64, alphsize: i32, alpha: f64, x: *const f64) {
    let mut i: i32;
    let mut j: i32; /* iteration indices over characters in the alphabet */
    if beta == 0.0 {
        /* Initialize y to zero, without reading any elements from y */
        i = 0;
        while i < 2 * alphsize - 1 {
            *y.offset(i as isize) = 0.0;
            i += 1;
        }
    } else if beta != 1.0 {
        /* rescale y */
        i = 0;
        while i < 2 * alphsize - 1 {
            *y.offset(i as isize) *= beta;
            i += 1;
        }
    }
    i = 0;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            *y.offset(j as isize) =
                fmuladd(alpha, *x.offset((i * alphsize + j) as isize), *y.offset(j as isize));
            j += 1;
        }
        i += 1;
    }
    i = 1;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            *y.offset((i + alphsize - 1) as isize) = fmuladd(
                alpha,
                *x.offset((i * alphsize + j) as isize),
                *y.offset((i + alphsize - 1) as isize),
            );
            j += 1;
        }
        i += 1;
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
pub unsafe extern "C" fn multiply_by_atranspose(
    beta: f64,
    y: *mut f64,
    alphsize: i32,
    alpha: f64,
    x: *const f64,
) {
    let mut i: i32;
    let mut j: i32; /* iteration indices over characters in the alphabet */
    /* index of a row of A transpose (a column of A); also
    an index into y */
    let mut k: i32;

    if beta == 0.0 {
        /* Initialize y to zero, without reading any elements from y */
        k = 0;
        while k < alphsize * alphsize {
            *y.offset(k as isize) = 0.0;
            k += 1;
        }
    } else if beta != 1.0 {
        /* rescale y */
        k = 0;
        while k < alphsize * alphsize {
            *y.offset(k as isize) *= beta;
            k += 1;
        }
    }
    i = 0;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            k = i * alphsize + j;

            *y.offset(k as isize) = fmuladd(alpha, *x.offset(j as isize), *y.offset(k as isize));
            if i > 0 {
                *y.offset(k as isize) =
                    fmuladd(alpha, *x.offset((i + alphsize - 1) as isize), *y.offset(k as isize));
            }
            j += 1;
        }
        i += 1;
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
pub unsafe extern "C" fn residuals_linear_constraints(
    r_a: *mut f64,
    alphsize: i32,
    x: *const f64,
    row_sums: *const f64,
    col_sums: *const f64,
) {
    let mut i: i32; /* iteration index */

    i = 0;
    while i < alphsize {
        *r_a.offset(i as isize) = *col_sums.offset(i as isize);
        i += 1;
    }
    i = 1;
    while i < alphsize {
        *r_a.offset((i + alphsize - 1) as isize) = *row_sums.offset(i as isize);
        i += 1;
    }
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
pub unsafe extern "C" fn dual_residuals(
    resids_x: *mut f64,
    alphsize: i32,
    grads: *mut *mut f64,
    z: *const f64,
    constrain_rel_entropy: i32,
) {
    let mut i: i32; /* iteration index */
    let n: i32 = alphsize * alphsize; /* size of resids_x */

    if constrain_rel_entropy != 0 {
        /* dual variable for the relative
        entropy constraint */
        let mut eta: f64;
        eta = *z.offset((2 * alphsize - 1) as isize);
        i = 0;
        while i < n {
            *resids_x.offset(i as isize) =
                fmuladd(eta, *(*grads.add(1)).offset(i as isize), -*(*grads.add(0)).offset(i as isize));
            i += 1;
        }
    } else {
        i = 0;
        while i < n {
            *resids_x.offset(i as isize) = -*(*grads.add(0)).offset(i as isize);
            i += 1;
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
pub unsafe extern "C" fn calculate_residuals(
    rnorm: *mut f64,
    resids_x: *mut f64,
    alphsize: i32,
    resids_z: *mut f64,
    values: *const f64,
    grads: *mut *mut f64,
    row_sums: *const f64,
    col_sums: *const f64,
    x: *const f64,
    z: *const f64,
    constrain_rel_entropy: i32,
    relative_entropy: f64,
) {
    /* Euclidean norms of the primal and dual residuals */
    let mut norm_resids_z: f64;
    let mut norm_resids_x: f64;

    dual_residuals(resids_x, alphsize, grads, z, constrain_rel_entropy);
    norm_resids_x = nlm_euclidean_norm(resids_x, alphsize * alphsize);

    residuals_linear_constraints(resids_z, alphsize, x, row_sums, col_sums);

    if constrain_rel_entropy != 0 {
        *resids_z.offset((2 * alphsize - 1) as isize) = relative_entropy - *values.add(1);

        norm_resids_z = nlm_euclidean_norm(resids_z, 2 * alphsize);
    } else {
        norm_resids_z = nlm_euclidean_norm(resids_z, 2 * alphsize - 1);
    }
    *rnorm = fmuladd(norm_resids_x, norm_resids_x, norm_resids_z * norm_resids_z).sqrt();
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
#[repr(C)]
#[derive(Clone, Copy)]
pub struct ReNewtonSystem {
    /// the size of the alphabet
    pub alphsize: i32,
    /// if true, use the relative entropy
    /// constraint for this optimization
    /// problem
    pub constrain_rel_entropy: i32,
    /// A lower-triangular matrix
    /// representing a factorization of
    /// the (2,2) block, -J D^{-1} J^T, of
    /// the condensed linear system
    pub w: *mut *mut f64,
    /// The diagonal elements of the
    /// inverse of the necessarily
    /// diagonal (1,1) block of the linear
    /// system
    pub dinv: *mut f64,
    /// the gradient of the
    /// relative-entropy constraint, if
    /// this constraint is used.
    pub grad_re: *mut f64,
}

/// Free the memory associated with a ReNewtonSystem.
///
/// @param newton_system      on entry *newton_system points to the
///                           system to be freed.  On exit, *newton_system
///                           is set to NULL.
pub unsafe extern "C" fn re_newton_system_free(newton_system: *mut *mut ReNewtonSystem) {
    if !(*newton_system).is_null() {
        nlm_dense_matrix_free(&raw mut (**newton_system).w);

        free((**newton_system).dinv.cast());
        (**newton_system).dinv = null_mut();

        free((**newton_system).grad_re.cast());
        (**newton_system).grad_re = null_mut();

        free((*newton_system).cast());
        *newton_system = null_mut();
    }
}

/// Create a new uninitialized ReNewtonSystem; the fields are
/// initialized by the FactorReNewtonSystem procedure.
/// ReNewtonSystemNew and FactorReNewtonSystem are called from only the
/// newt procedure.
///
/// @param alphsize    the size of the alphabet for this optimization
///                     problem.
pub unsafe extern "C" fn re_newton_system_new(alphsize: i32) -> *mut ReNewtonSystem {
    let mut newton_system: *mut ReNewtonSystem; /* the new ReNewtonSystem */
    'normal_return: {
        'error_return: {
            newton_system = malloc(size_of::<ReNewtonSystem>()).cast();
            if !newton_system.is_null() {
                (*newton_system).alphsize = alphsize;
                (*newton_system).constrain_rel_entropy = 1;
                (*newton_system).w = null_mut();
                (*newton_system).dinv = null_mut();
                (*newton_system).grad_re = null_mut();

                (*newton_system).w = nlm_ltriang_matrix_new(2 * alphsize);
                if (*newton_system).w.is_null() {
                    break 'error_return;
                }
                (*newton_system).dinv = malloc((alphsize * alphsize) as usize * size_of::<f64>()).cast();
                if (*newton_system).dinv.is_null() {
                    break 'error_return;
                }
                (*newton_system).grad_re = malloc((alphsize * alphsize) as usize * size_of::<f64>()).cast();
                if (*newton_system).grad_re.is_null() {
                    break 'error_return;
                }
            }
            break 'normal_return;
        }
        re_newton_system_free(&raw mut newton_system);
    }

    newton_system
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
pub unsafe extern "C" fn factor_re_newton_system(
    newton_system: *mut ReNewtonSystem,
    x: *const f64,
    z: *const f64,
    grads: *mut *mut f64,
    constrain_rel_entropy: i32,
    workspace: *mut f64,
) {
    let mut i: i32; /* iteration index */
    let mut n: i32; /* the length of x */
    let mut m: i32; /* the length of z */

    /* Pointers to fields in newton_systems; the names of the local
     * variables match the names of the fields. */
    let w: *mut *mut f64 = (*newton_system).w;
    let alphsize: i32 = (*newton_system).alphsize;
    let dinv: *mut f64 = (*newton_system).dinv;
    let grad_re: *mut f64 = (*newton_system).grad_re;

    n = alphsize * alphsize;
    m = if constrain_rel_entropy != 0 { 2 * alphsize } else { 2 * alphsize - 1 };

    (*newton_system).constrain_rel_entropy = constrain_rel_entropy;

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
    if constrain_rel_entropy != 0 {
        /* dual variable for the relative
        entropy constraint */
        let mut eta: f64;
        eta = *z.offset((m - 1) as isize);
        i = 0;
        while i < n {
            *dinv.offset(i as isize) = *x.offset(i as isize) / (1.0 - eta);
            i += 1;
        }
    } else {
        memcpy(dinv.cast(), x.cast(), n as usize * size_of::<f64>());
    }

    /* Then we compute J D^{-1} J^T; First fill in the part that corresponds
     * to the linear constraints */
    scaled_symmetric_product_a(w, dinv, alphsize);

    if constrain_rel_entropy != 0 {
        /* Save the gradient of the relative entropy constraint. */
        memcpy(grad_re.cast(), (*grads.add(1)).cast(), n as usize * size_of::<f64>());

        /* Fill in the part of J D^{-1} J^T that corresponds to the relative
         * entropy constraint. */
        *(*w.offset((m - 1) as isize)).offset((m - 1) as isize) = 0.0;
        i = 0;
        while i < n {
            *workspace.offset(i as isize) = *dinv.offset(i as isize) * *grad_re.offset(i as isize);

            *(*w.offset((m - 1) as isize)).offset((m - 1) as isize) = fmuladd(
                *grad_re.offset(i as isize),
                *workspace.offset(i as isize),
                *(*w.offset((m - 1) as isize)).offset((m - 1) as isize),
            );
            i += 1;
        }
        multiply_by_a(0.0, (*w.offset((m - 1) as isize)).add(0), alphsize, 1.0, workspace);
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
pub unsafe extern "C" fn solve_re_newton_system(
    x: *mut f64,
    z: *mut f64,
    newton_system: *const ReNewtonSystem,
    workspace: *mut f64,
) {
    let mut i: i32; /* iteration index */
    let mut n: i32; /* the size of x */
    let mut m_a: i32; /* the number of linear constraints */
    let mut m: i32; /* the size of z */

    /* Local variables that represent fields of newton_system */
    let w: *mut *mut f64 = (*newton_system).w;
    let dinv: *mut f64 = (*newton_system).dinv;
    let grad_re: *mut f64 = (*newton_system).grad_re;
    let alphsize: i32 = (*newton_system).alphsize;
    let constrain_rel_entropy: i32 = (*newton_system).constrain_rel_entropy;

    n = alphsize * alphsize;
    m_a = 2 * alphsize - 1;
    m = if constrain_rel_entropy != 0 { m_a + 1 } else { m_a };

    /* Apply the same block reduction to the right-hand side as was
     * applied to the matrix:
     *
     *     rzhat = rz - J D^{-1} rx
     */
    i = 0;
    while i < n {
        *workspace.offset(i as isize) = *x.offset(i as isize) * *dinv.offset(i as isize);
        i += 1;
    }
    multiply_by_a(1.0, z, alphsize, -1.0, workspace);

    if constrain_rel_entropy != 0 {
        i = 0;
        while i < n {
            *z.offset((m - 1) as isize) = fmuladd(
                -*grad_re.offset(i as isize),
                *workspace.offset(i as isize),
                *z.offset((m - 1) as isize),
            );
            i += 1;
        }
    }

    /* Solve for step in z, using the inverse of J D^{-1} J^T */
    nlm_solve_ltriang_pos_def(z, m, w);

    /* Backsolve for the step in x, using the newly-computed step in z.
     *
     *     x = D^{-1) (rx + J\T z)
     */
    if constrain_rel_entropy != 0 {
        i = 0;
        while i < n {
            *x.offset(i as isize) =
                fmuladd(*grad_re.offset(i as isize), *z.offset((m - 1) as isize), *x.offset(i as isize));
            i += 1;
        }
    }
    multiply_by_atranspose(1.0, x, alphsize, 1.0, z);

    i = 0;
    while i < n {
        *x.offset(i as isize) *= *dinv.offset(i as isize);
        i += 1;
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
pub unsafe extern "C" fn evaluate_re_functions(
    values: *mut f64,
    grads: *mut *mut f64,
    alphsize: i32,
    x: *const f64,
    q: *const f64,
    scores: *const f64,
    constrain_rel_entropy: i32,
) {
    let mut k: i32; /* iteration index over elements of x, q and scores */
    let mut temp: f64; /* holds intermediate values in a computation */

    *values.add(0) = 0.0;
    *values.add(1) = 0.0;
    k = 0;
    while k < alphsize * alphsize {
        temp = log(*x.offset(k as isize) / *q.offset(k as isize));

        *values.add(0) = fmuladd(*x.offset(k as isize), temp, *values.add(0));
        *(*grads.add(0)).offset(k as isize) = temp + 1.0;

        if constrain_rel_entropy != 0 {
            temp += *scores.offset(k as isize);

            *values.add(1) = fmuladd(*x.offset(k as isize), temp, *values.add(1));
            *(*grads.add(1)).offset(k as isize) = temp + 1.0;
        }
        k += 1;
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
pub unsafe extern "C" fn compute_scores_from_probs(
    scores: *mut f64,
    alphsize: i32,
    target_freqs: *const f64,
    row_freqs: *const f64,
    col_freqs: *const f64,
) {
    let mut i: i32;
    let mut j: i32; /* iteration indices over characters in the alphabet */
    let mut k: i32; /* index into scores and target_freqs */

    i = 0;
    while i < alphsize {
        j = 0;
        while j < alphsize {
            k = i * alphsize + j;

            *scores.offset(k as isize) = log(*target_freqs.offset(k as isize)
                / (*row_freqs.offset(i as isize) * *col_freqs.offset(j as isize)));
            j += 1;
        }
        i += 1;
    }
}

/// Documented in optimized_target_freq.h
pub unsafe extern "C" fn blast_optimize_target_frequencies(
    x: *mut f64,
    alphsize: i32,
    iterations: *mut i32,
    q: *const f64,
    row_sums: *const f64,
    col_sums: *const f64,
    constrain_rel_entropy: i32,
    relative_entropy: f64,
    tol: f64,
    maxits: i32,
) -> i32 {
    let mut its: i32; /* number of iterations that have been performed */
    let mut n: i32; /* number of target frequencies; the size of x */
    let mut m_a: i32; /* number of linear constraints */
    let mut m: i32; /* total number of constraints */

    /* values of the nonlinear functions
    at this iterate */
    let mut values: [f64; 2] = [0.0; 2];
    /* gradients of the nonlinear
    functions at this iterate */
    let mut grads: *mut *mut f64 = null_mut();

    /* factored matrix of the linear
    system to be solved at this
    iteration */
    let mut newton_system: *mut ReNewtonSystem = null_mut();
    let mut z: *mut f64 = null_mut(); /* dual variables (Lagrange multipliers) */
    let mut resids_x: *mut f64 = null_mut(); /* dual residuals (gradient of Lagrangian) */
    let mut resids_z: *mut f64 = null_mut(); /* primal (constraint) residuals */
    /* norm of the residuals for the
    current iterate */
    let mut rnorm: f64 = 0.0;
    /* a scoring matrix, with lambda = 1,
    generated from q, row_sums and
    col_sums */
    let mut old_scores: *mut f64 = null_mut();
    let mut workspace: *mut f64 = null_mut(); /* A vector for intermediate computations */
    /* true if Newton's method converged
    to a *minimizer* (strong
    second-order point) */
    let mut converged: i32;
    let mut status: i32; /* the return status */
    'normal_return: {
        'error_return: {
            n = alphsize * alphsize;
            m_a = 2 * alphsize - 1;
            m = if constrain_rel_entropy != 0 { m_a + 1 } else { m_a };

            newton_system = re_newton_system_new(alphsize);
            if newton_system.is_null() {
                break 'error_return;
            }
            resids_x = malloc(n as usize * size_of::<f64>()).cast();
            if resids_x.is_null() {
                break 'error_return;
            }
            resids_z = malloc((m_a + 1) as usize * size_of::<f64>()).cast();
            if resids_z.is_null() {
                break 'error_return;
            }
            /* z must be initialized to zero */
            z = calloc((m_a + 1) as usize, size_of::<f64>()).cast();
            if z.is_null() {
                break 'error_return;
            }
            old_scores = malloc(n as usize * size_of::<f64>()).cast();
            if old_scores.is_null() {
                break 'error_return;
            }
            workspace = malloc(n as usize * size_of::<f64>()).cast();
            if workspace.is_null() {
                break 'error_return;
            }
            grads = nlm_dense_matrix_new(2, n);
            if grads.is_null() {
                break 'error_return;
            }

            compute_scores_from_probs(old_scores, alphsize, q, row_sums, col_sums);

            /* Use q as the initial value for x */
            memcpy(x.cast(), q.cast(), n as usize * size_of::<f64>());
            /* Initialize the iteration count. Note that we may
            converge in zero iterations if the initial x is
            optimal. */
            its = 0;
            while its <= maxits {
                /* Compute the residuals */
                evaluate_re_functions(
                    values.as_mut_ptr(),
                    grads,
                    alphsize,
                    x,
                    q,
                    old_scores,
                    constrain_rel_entropy,
                );
                calculate_residuals(
                    &raw mut rnorm,
                    resids_x,
                    alphsize,
                    resids_z,
                    values.as_mut_ptr(),
                    grads,
                    row_sums,
                    col_sums,
                    x,
                    z,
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
                    if pre_inc!(its) <= maxits {
                        /* We have not exceeded the maximum number of iterations;
                        take a Newton step. */
                        /* a positive number used to scale the
                        Newton step. */
                        let mut alpha: f64;

                        factor_re_newton_system(newton_system, x, z, grads, constrain_rel_entropy, workspace);
                        solve_re_newton_system(resids_x, resids_z, newton_system, workspace);

                        /* Calculate a value of alpha that ensure that x is
                        positive */
                        alpha = nlm_step_bound(x, n, resids_x, 1.0 / 0.95);
                        alpha *= 0.95;

                        nlm_add_vectors(x, n, alpha, resids_x);
                        nlm_add_vectors(z, m, alpha, resids_z);
                    }
                }
            }
            converged = 0;
            if its <= maxits && rnorm <= tol {
                /* Newton's iteration converged */
                if constrain_rel_entropy == 0 || *z.offset((m - 1) as isize) < 1.0 {
                    /* and the final iterate is a minimizer */
                    converged = 1;
                }
            }
            status = if converged != 0 { 0 } else { 1 };
            *iterations = its;
            break 'normal_return;
        }
        status = -1;
        *iterations = 0;
    }

    nlm_dense_matrix_free(&raw mut grads);
    free(workspace.cast());
    free(old_scores.cast());
    free(z.cast());
    free(resids_z.cast());
    free(resids_x.cast());
    re_newton_system_free(&raw mut newton_system);

    status
}
