//! objtools/format: only CIGAR strings and SAM. The rest writes GenBank flat files.
pub mod cigar_formatter;
pub mod sam_formatter;

/// `CFlatException` of flat_expt.hpp
pub struct CFlatException;
impl CFlatException {
    pub const eNotSupported: i32 = 0;
    pub const eInternal: i32 = 1;
    pub const eInvalidParam: i32 = 2;
    pub const eHaltRequested: i32 = 3;
    pub const eUnknown: i32 = 4;
}
