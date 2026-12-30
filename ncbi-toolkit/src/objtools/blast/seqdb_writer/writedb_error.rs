//! objtools/blast/seqdb_writer/writedb_error: the exceptions of WriteDB.

/// Raised in case of errors in the WriteDB library.
pub struct CWriteDBException;
impl CWriteDBException {
    /// Argument validation failed.
    pub const eArgErr: i32 = 0;
    /// Files were missing or contents were incorrect.
    pub const eFileErr: i32 = 1;
}
