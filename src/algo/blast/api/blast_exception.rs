//! algo/blast/api/blast_exception: the exceptions of the BLAST C++ code.

/// Defines system exceptions occurred while running BLAST
pub struct CBlastSystemException;
impl CBlastSystemException {
    /// Out-of-memory
    pub const eOutOfMemory: i32 = 0;
    /// Network error
    pub const eNetworkError: i32 = 1;
}

/// Defines BLAST error codes (user errors included)
pub struct CBlastException;
impl CBlastException {
    /// FIXME: need to interpret CORE errors
    pub const eCoreBlastError: i32 = 0;
    /// Invalid algorithm options
    pub const eInvalidOptions: i32 = 1;
    /// Invalid argument to some function/method
    pub const eInvalidArgument: i32 = 2;
    /// Feature not supported
    pub const eNotSupported: i32 = 3;
    /// Invalid character in sequence data
    pub const eInvalidCharacter: i32 = 4;
    /// Initialization error in BlastSeqSrc
    pub const eSeqSrcInit: i32 = 5;
    /// Error while initializing RPS-BLAST
    pub const eRpsInit: i32 = 6;
    /// Error while setting up BLAST
    pub const eSetup: i32 = 7;
    /// System exception
    pub const eSystem: i32 = 8;
}
