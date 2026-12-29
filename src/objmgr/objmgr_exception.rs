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
