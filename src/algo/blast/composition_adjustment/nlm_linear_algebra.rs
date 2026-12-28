//! Port of `include/algo/blast/composition_adjustment/nlm_linear_algebra.h` and `src/algo/blast/composition_adjustment/nlm_linear_algebra.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, free, malloc};
use crate::c_compat::fmuladd;

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_dense_matrix_new(nrows: i32, ncols: i32) -> *mut *mut f64 {
    let mut i: i32; /* iteration index */
    let mut mat: *mut *mut f64; /* the new matrix */

    mat = calloc(nrows as usize, size_of::<*mut f64>()).cast();
    if !mat.is_null() {
        *mat.add(0) = malloc(nrows as usize * ncols as usize * size_of::<f64>()).cast();
        if !(*mat.add(0)).is_null() {
            i = 1;
            while i < nrows {
                *mat.offset(i as isize) = (*mat.add(0)).offset((i * ncols) as isize);
                i += 1;
            }
        } else {
            free(mat.cast());
            mat = null_mut();
        }
    }
    mat
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_ltriang_matrix_new(n: i32) -> *mut *mut f64 {
    let mut i: i32; /* iteration index */
    let mut l: *mut *mut f64; /* the new, lower triangular matrix */
    /* the number of elements in
    the matrix */
    let mut nelts: usize;
    nelts = n as usize * (n + 1) as usize / 2;

    l = calloc(n as usize, size_of::<*mut f64>()).cast();
    if !l.is_null() {
        *l.add(0) = malloc(nelts * size_of::<f64>()).cast();
        if !(*l.add(0)).is_null() {
            i = 1;
            while i < n {
                *l.offset(i as isize) = (*l.offset((i - 1) as isize)).offset(i as isize);
                i += 1;
            }
        } else {
            free(l.cast());
            l = null_mut();
        }
    }
    l
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_dense_matrix_free(mat: *mut *mut *mut f64) {
    if !(*mat).is_null() {
        free((*(*mat).add(0)).cast());
        free((*mat).cast());
    }
    *mat = null_mut();
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_int4_matrix_new(nrows: i32, ncols: i32) -> *mut *mut i32 {
    let mut i: i32; /* iteration index */
    let mut mat: *mut *mut i32; /* the new matrix */

    mat = calloc(nrows as usize, size_of::<*mut i32>()).cast();
    if !mat.is_null() {
        *mat.add(0) = malloc(nrows as usize * ncols as usize * size_of::<i32>()).cast();
        if !(*mat.add(0)).is_null() {
            i = 1;
            while i < nrows {
                *mat.offset(i as isize) = (*mat.add(0)).offset((i * ncols) as isize);
                i += 1;
            }
        } else {
            free(mat.cast());
            mat = null_mut();
        }
    }
    mat
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_int4_matrix_free(mat: *mut *mut *mut i32) {
    if !(*mat).is_null() {
        free((*(*mat).add(0)).cast());
        free((*mat).cast());
    }
    *mat = null_mut();
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_factor_ltriang_pos_def(a: *mut *mut f64, n: i32) {
    let mut i: i32;
    let mut j: i32;
    let mut k: i32; /* iteration indices */
    /* temporary variable for intermediate
    values in a computation */
    let mut temp: f64;

    i = 0;
    while i < n {
        j = 0;
        while j < i {
            temp = *(*a.offset(i as isize)).offset(j as isize);
            k = 0;
            while k < j {
                temp = fmuladd(
                    -*(*a.offset(i as isize)).offset(k as isize),
                    *(*a.offset(j as isize)).offset(k as isize),
                    temp,
                );
                k += 1;
            }
            *(*a.offset(i as isize)).offset(j as isize) = temp / *(*a.offset(j as isize)).offset(j as isize);
            j += 1;
        }
        temp = *(*a.offset(i as isize)).offset(i as isize);
        k = 0;
        while k < i {
            temp = fmuladd(
                -*(*a.offset(i as isize)).offset(k as isize),
                *(*a.offset(i as isize)).offset(k as isize),
                temp,
            );
            k += 1;
        }
        *(*a.offset(i as isize)).offset(i as isize) = temp.sqrt();
        i += 1;
    }
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_solve_ltriang_pos_def(x: *mut f64, n: i32, l: *mut *mut f64) {
    let mut i: i32;
    let mut j: i32; /* iteration indices */
    /* temporary variable for intermediate
    values in a computation */
    let mut temp: f64;

    /* At point x = b in the equation L L\T y = b */
    /* Forward solve; L z = b */
    i = 0;
    while i < n {
        temp = *x.offset(i as isize);
        j = 0;
        while j < i {
            temp = fmuladd(-*(*l.offset(i as isize)).offset(j as isize), *x.offset(j as isize), temp);
            j += 1;
        }
        *x.offset(i as isize) = temp / *(*l.offset(i as isize)).offset(i as isize);
        i += 1;
    }
    /* Now x = z.  Back solve the system L\T y = z */
    j = n - 1;
    while j >= 0 {
        *x.offset(j as isize) /= *(*l.offset(j as isize)).offset(j as isize);
        i = 0;
        while i < j {
            *x.offset(i as isize) = fmuladd(
                -*(*l.offset(j as isize)).offset(i as isize),
                *x.offset(j as isize),
                *x.offset(i as isize),
            );
            i += 1;
        }
        j -= 1;
    }
    /* Now x = y, the solution to  L L\T y = b */
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_euclidean_norm(v: *const f64, n: i32) -> f64 {
    let mut sum: f64 = 1.0; /* sum of squares of elements in v */
    let mut scale: f64 = 0.0; /* a scale factor for the elements in v */
    let mut i: i32; /* iteration index */

    i = 0;
    while i < n {
        if *v.offset(i as isize) != 0.0 {
            let absvi: f64 = (*v.offset(i as isize)).abs();
            if scale < absvi {
                sum = fmuladd(sum * (scale / absvi), scale / absvi, 1.0);
                scale = absvi;
            } else {
                sum = fmuladd(absvi / scale, absvi / scale, sum);
            }
        }
        i += 1;
    }
    scale * sum.sqrt()
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_add_vectors(y: *mut f64, n: i32, alpha: f64, x: *const f64) {
    let mut i: i32; /* iteration index */

    i = 0;
    while i < n {
        *y.offset(i as isize) = fmuladd(alpha, *x.offset(i as isize), *y.offset(i as isize));
        i += 1;
    }
}

/// Documented in nlm_linear_algebra.h.
pub unsafe extern "C" fn nlm_step_bound(x: *const f64, n: i32, step_x: *const f64, max: f64) -> f64 {
    let mut i: i32; /* iteration index */
    let mut alpha: f64 = max; /* current largest permitted step */

    i = 0;
    while i < n {
        let mut alpha_i: f64; /* a step to the boundary for the current i */

        alpha_i = -*x.offset(i as isize) / *step_x.offset(i as isize);
        if alpha_i >= 0.0 && alpha_i < alpha {
            alpha = alpha_i;
        }
        i += 1;
    }
    alpha
}
