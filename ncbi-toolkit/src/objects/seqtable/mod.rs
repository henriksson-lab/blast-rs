pub mod seqtable_;
mod bvector_data;
mod scaled_int_multi_data;
mod scaled_real_multi_data;
pub mod seq_table_column;
pub mod seq_table_multi_data;
pub mod seq_table_single_data;
pub mod seq_table_sparse_index;

pub use seqtable_::*;

pub struct CSeqTableException;
impl CSeqTableException {
    /// Requested column is missing
    pub const eColumnNotFound: i32 = 0;
    /// Requested row is missing
    pub const eRowNotFound: i32 = 1;
    /// Data cannot be converted to asked type
    pub const eIncompatibleValueType: i32 = 2;
    pub const eOtherError: i32 = 3;
}
