//! objtools/blast/blastdb_format/invalid_data_exception: defines invalid user input exceptions.

/// Defines invalid user input exceptions
pub struct CInvalidDataException;
impl CInvalidDataException {
    /// Invalid input data
    pub const eInvalidInput: i32 = 0;
    /// Invalid range specified
    pub const eInvalidRange: i32 = 1;
}
