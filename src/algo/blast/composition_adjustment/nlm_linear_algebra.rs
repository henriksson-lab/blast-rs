//! Port of `include/algo/blast/composition_adjustment/nlm_linear_algebra.h` and `src/algo/blast/composition_adjustment/nlm_linear_algebra.c` (NCBI BLAST+ 2.17.0).

use core::ops::{Index, IndexMut};

/// `Nlm_DenseMatrixNew()`: a matrix, the rows after each other in one array
#[derive(Clone, Debug, PartialEq)]
pub struct Nlm_DenseMatrix<T> {
    m_data: Vec<T>,
    m_ncols: usize,
}

impl<T: Copy + Default> Nlm_DenseMatrix<T> {
    pub fn new(nrows: i32, ncols: i32) -> Self {
        Nlm_DenseMatrix { m_data: vec![T::default(); nrows as usize * ncols as usize], m_ncols: ncols as usize }
    }

    pub fn copy_row(&mut self, from: usize, to: usize) {
        let n = self.m_ncols;
        self.m_data.copy_within(from * n..(from + 1) * n, to * n);
    }

    /// The same as an array of rows, which is what the core has
    pub fn rows_mut(&mut self) -> Vec<&mut [T]> {
        self.m_data.chunks_exact_mut(self.m_ncols).collect()
    }

    pub fn rows(&self) -> Vec<&[T]> {
        self.m_data.chunks_exact(self.m_ncols).collect()
    }

    /// Element `j` of row `i`: faster than `[i][j]` where the row changes all the time
    #[inline]
    pub fn at(&self, i: usize, j: usize) -> T {
        debug_assert!(j < self.m_ncols);
        self.m_data[i * self.m_ncols + j]
    }

    /// All elements
    pub fn data(&self) -> &[T] {
        &self.m_data
    }

    pub fn data_mut(&mut self) -> &mut [T] {
        &mut self.m_data
    }
}

impl<T> Index<usize> for Nlm_DenseMatrix<T> {
    type Output = [T];
    #[inline]
    fn index(&self, i: usize) -> &[T] {
        &self.m_data[i * self.m_ncols..][..self.m_ncols]
    }
}

impl<T> IndexMut<usize> for Nlm_DenseMatrix<T> {
    #[inline]
    fn index_mut(&mut self, i: usize) -> &mut [T] {
        &mut self.m_data[i * self.m_ncols..][..self.m_ncols]
    }
}

/// The rows of a matrix of the core
///
/// # Safety
/// There have to be `nrows` rows of `ncols` elements, which nothing else uses during `'a`.
pub unsafe fn nlm_rows_mut<'a, T>(matrix: *mut *mut T, nrows: i32, ncols: i32) -> Vec<&'a mut [T]> {
    (0..nrows as usize).map(|i| core::slice::from_raw_parts_mut(*matrix.add(i), ncols as usize)).collect()
}

/// The same for reading
///
/// # Safety
/// There have to be `nrows` rows of `ncols` elements, which nothing changes during `'a`.
pub unsafe fn nlm_rows<'a, T>(matrix: *const *mut T, nrows: i32, ncols: i32) -> Vec<&'a [T]> {
    (0..nrows as usize).map(|i| core::slice::from_raw_parts((*matrix.add(i)).cast_const(), ncols as usize)).collect()
}

/// `Nlm_LtriangMatrixNew()`: a lower triangular matrix, the rows after each other in one array
pub struct Nlm_LtriangMatrix {
    m_data: Vec<f64>,
    n: usize,
}

impl Nlm_LtriangMatrix {
    pub fn new(n: usize) -> Self {
        Nlm_LtriangMatrix { m_data: vec![0.0; n * (n + 1) / 2], n }
    }

    /// Row `i`, up to the diagonal
    #[inline]
    pub fn row(&self, i: usize) -> &[f64] {
        &self.m_data[i * (i + 1) / 2..][..i + 1]
    }

    #[inline]
    pub fn row_mut(&mut self, i: usize) -> &mut [f64] {
        &mut self.m_data[i * (i + 1) / 2..][..i + 1]
    }

    /// The rows before row `i`, and that row
    #[inline]
    fn split_row_mut(&mut self, i: usize) -> (&[f64], &mut [f64]) {
        let (before, rest) = self.m_data.split_at_mut(i * (i + 1) / 2);
        (before, &mut rest[..i + 1])
    }

    pub fn size(&self) -> usize {
        self.n
    }
}

/// Documented in nlm_linear_algebra.h.
pub fn nlm_factor_ltriang_pos_def(a: &mut Nlm_LtriangMatrix, n: i32) {
    for i in 0..n as usize {
        let (before, a_i) = a.split_row_mut(i);
        let mut start = 0; /* of row j in `before` */
        for j in 0..i {
            let (a_j, a_jj) = (&before[start..start + j], before[start + j]);
            let mut temp = a_i[j];
            for (a_ik, a_jk) in a_i[..j].iter().zip(a_j) {
                temp -= a_ik * a_jk;
            }
            a_i[j] = temp / a_jj;
            start += j + 1;
        }
        let mut temp = a_i[i];
        for a_ik in &a_i[..i] {
            temp -= a_ik * a_ik;
        }
        a_i[i] = temp.sqrt();
    }
}

/// Documented in nlm_linear_algebra.h.
pub fn nlm_solve_ltriang_pos_def(x: &mut [f64], n: i32, l: &Nlm_LtriangMatrix) {
    let n = n as usize;

    /* At point x = b in the equation L L\T y = b */
    /* Forward solve; L z = b */
    for i in 0..n {
        let l_i = l.row(i);
        let mut temp = x[i];
        for (l_ij, x_j) in l_i[..i].iter().zip(&*x) {
            temp -= l_ij * x_j;
        }
        x[i] = temp / l_i[i];
    }
    /* Now x = z.  Back solve the system L\T y = z */
    for j in (0..n).rev() {
        let l_j = l.row(j);
        x[j] /= l_j[j];
        let x_j = x[j];
        for (x_i, l_ji) in x[..j].iter_mut().zip(l_j) {
            *x_i -= l_ji * x_j;
        }
    }
    /* Now x = y, the solution to  L L\T y = b */
}

/// Documented in nlm_linear_algebra.h.
pub fn nlm_euclidean_norm(v: &[f64]) -> f64 {
    let mut sum: f64 = 1.0; /* sum of squares of elements in v */
    let mut scale: f64 = 0.0; /* a scale factor for the elements in v */

    for &v_i in v {
        if v_i != 0.0 {
            let absvi = v_i.abs();
            if scale < absvi {
                sum = 1.0 + sum * (scale / absvi) * (scale / absvi);
                scale = absvi;
            } else {
                sum += absvi / scale * (absvi / scale);
            }
        }
    }
    scale * sum.sqrt()
}

/// Documented in nlm_linear_algebra.h.
pub fn nlm_add_vectors(y: &mut [f64], n: i32, alpha: f64, x: &[f64]) {
    for (y_i, x_i) in y[..n as usize].iter_mut().zip(&x[..n as usize]) {
        *y_i += alpha * x_i;
    }
}

/// Documented in nlm_linear_algebra.h.
pub fn nlm_step_bound(x: &[f64], step_x: &[f64], max: f64) -> f64 {
    let mut alpha: f64 = max; /* current largest permitted step */

    for (x_i, step_x_i) in x.iter().zip(step_x) {
        let alpha_i = -x_i / step_x_i; /* a step to the boundary for the current i */
        if alpha_i >= 0.0 && alpha_i < alpha {
            alpha = alpha_i;
        }
    }
    alpha
}
