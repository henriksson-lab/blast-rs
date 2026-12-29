//! objtools/alnmgr/alnexception
pub struct CAlnException;
impl CAlnException {
    pub const eInvalidRequest: i32 = 0;
    pub const eConsensusNotPresent: i32 = 1;
    pub const eInvalidSeqId: i32 = 2;
    pub const eInvalidRow: i32 = 3;
    pub const eInvalidSegment: i32 = 4;
    pub const eInvalidAlignment: i32 = 5;
    pub const eInvalidDenseg: i32 = 6;
    pub const eTranslateFailure: i32 = 7;
    pub const eMergeFailure: i32 = 8;
    pub const eUnknownMergeFailure: i32 = 9;
    pub const eUnsupported: i32 = 10;
    pub const eInternalFailure: i32 = 11;
}
