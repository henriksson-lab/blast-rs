//! util/math/matrix: matrices of numbers. Left out, as nothing calls them: input and output, the
//! operators, and what changes the shape.
use std::ops::{Index, IndexMut};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct CNcbiMatrix<T> {
    /// the data, stored as a flat vector
    m_Data: Vec<T>,
    m_Rows: usize,
    m_Cols: usize,
}

impl<T: Copy> CNcbiMatrix<T> {
    pub fn new(r: usize, c: usize, val: T) -> Self {
        CNcbiMatrix { m_Data: vec![val; r * c], m_Rows: r, m_Cols: c }
    }

    /// retrieve the number of rows in the matrix
    pub fn get_rows(&self) -> usize {
        self.m_Rows
    }

    /// retrieve the number of columns in the matrix
    pub fn get_cols(&self) -> usize {
        self.m_Cols
    }

    /// retrieve the data associated with this matrix
    pub fn get_data(&self) -> &[T] {
        &self.m_Data
    }
}

/// `operator()(i, j)`
impl<T> Index<(usize, usize)> for CNcbiMatrix<T> {
    type Output = T;
    fn index(&self, (i, j): (usize, usize)) -> &T {
        debug_assert!(i < self.m_Rows);
        debug_assert!(j < self.m_Cols);
        &self.m_Data[i * self.m_Cols + j]
    }
}

impl<T> IndexMut<(usize, usize)> for CNcbiMatrix<T> {
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut T {
        debug_assert!(i < self.m_Rows);
        debug_assert!(j < self.m_Cols);
        &mut self.m_Data[i * self.m_Cols + j]
    }
}
