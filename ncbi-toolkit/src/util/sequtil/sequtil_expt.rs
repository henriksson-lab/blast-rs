//! util/sequtil/sequtil_expt

pub struct CSeqUtilException;

impl CSeqUtilException {
    pub const eNotSupported: i32 = 0;
    pub const eInvalidCoding: i32 = 1;
    pub const eBadConversion: i32 = 2;
    pub const eBadParameter: i32 = 3;
}
