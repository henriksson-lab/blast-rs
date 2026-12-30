//! objmgr/objmgr_exception: exceptions of the object manager.

pub struct CObjMgrException;
impl CObjMgrException {
    pub const eNotImplemented: i32 = 0;
    pub const eRegisterError: i32 = 1;
    pub const eFindConflict: i32 = 2;
    pub const eFindFailed: i32 = 3;
    pub const eAddDataError: i32 = 4;
    pub const eModifyDataError: i32 = 5;
    pub const eInvalidHandle: i32 = 6;
    pub const eLockedData: i32 = 7;
    pub const eTransaction: i32 = 8;
    pub const eMissingData: i32 = 9;
    pub const eOtherError: i32 = 10;
}

pub struct CAnnotException;
impl CAnnotException {
    pub const eBadLocation: i32 = 0;
    pub const eFindFailed: i32 = 1;
    pub const eLimitError: i32 = 2;
    pub const eIncomatibleType: i32 = 3;
    pub const eOtherError: i32 = 4;
}

pub struct CSeqMapException;
impl CSeqMapException {
    pub const eUnimplemented: i32 = 0;
    pub const eIteratorTooBig: i32 = 1;
    pub const eSegmentTypeError: i32 = 2;
    pub const eDataError: i32 = 3;
    pub const eOutOfRange: i32 = 4;
    pub const eInvalidIndex: i32 = 5;
    pub const eNullPointer: i32 = 6;
    pub const eSelfReference: i32 = 7;
    pub const eFail: i32 = 8;
}

pub struct CSeqVectorException;
impl CSeqVectorException {
    pub const eCodingError: i32 = 0;
    pub const eDataError: i32 = 1;
    pub const eOutOfRange: i32 = 2;
}

/// Blob state exceptions, used by GenBank loader. The state itself is not kept: only a handle for a sequence that wasn't
/// found has it in the original, and nothing in BLAST asks for that.
pub struct CBlobStateException;
impl CBlobStateException {
    pub const eBlobStateError: i32 = 0;
}

/// Data loader exceptions, used by GenBank loader.
pub struct CLoaderException;
impl CLoaderException {
    pub const eNotImplemented: i32 = 0;
    pub const eNoData: i32 = 1;
    pub const ePrivateData: i32 = 2;
    pub const eConnectionFailed: i32 = 3;
    pub const eCompressionError: i32 = 4;
    pub const eLoaderFailed: i32 = 5;
    pub const eNoConnection: i32 = 6;
    pub const eOtherError: i32 = 7;
    pub const eRepeatAgain: i32 = 8;
    pub const eBadConfig: i32 = 9;
    pub const eNotFound: i32 = 10;
}
