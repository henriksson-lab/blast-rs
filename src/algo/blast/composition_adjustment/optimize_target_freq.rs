//! Port of `include/algo/blast/composition_adjustment/optimize_target_freq.h` and `src/algo/blast/composition_adjustment/optimize_target_freq.c` (NCBI BLAST+ 2.17.0).


// ===== src/algo/blast/composition_adjustment/optimize_target_freq.c =====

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
