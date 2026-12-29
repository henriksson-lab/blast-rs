//! objtools/readers/reader_exception: made with `NCBI_THROW2!`, as it has the number of the line.

pub struct CObjReaderParseException;

impl CObjReaderParseException {
    /// catch-all
    pub const eFormat: i32 = 0;
    pub const eEOF: i32 = 1;
    pub const eNoDefline: i32 = 2;
    pub const eNoIDs: i32 = 3;
    pub const eAmbiguous: i32 = 4;
    pub const eBadSegSet: i32 = 5;
    pub const eDuplicateID: i32 = 6;
    pub const eUnusedMods: i32 = 7;
    pub const eIDTooLong: i32 = 8;
    pub const eNoResidues: i32 = 9;
    pub const eWrongGap: i32 = 10;
    pub const eInvalidID: i32 = 11;

    /// `GetErrCodeString()`
    pub fn err_code_string(err_code: i32) -> &'static str {
        match err_code {
            Self::eFormat => "eFormat",
            Self::eEOF => "eEOF",
            Self::eNoDefline => "eNoDefline",
            Self::eNoIDs => "eNoIDs",
            Self::eAmbiguous => "eAmbiguous",
            Self::eBadSegSet => "eBadSegSet",
            Self::eDuplicateID => "eDuplicateID",
            Self::eUnusedMods => "eUnusedMods",
            Self::eIDTooLong => "eIDTooLong",
            Self::eNoResidues => "eNoResidues",
            Self::eWrongGap => "eWrongGap",
            Self::eInvalidID => "eInvalidID",
            _ => "eInvalid",
        }
    }
}
