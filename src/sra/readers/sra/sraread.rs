//! sra/readers/sra/sraread, exception: the errors of the library.
//!
//! Left out: the interface to the old format of SRA (`CSraMgr`, `CSraRun`, `CSraPath`), which BLAST doesn't use.
use super::sdk::*;
use crate::STR;
use crate::corelib::string;

pub struct CSraException;

impl CSraException {
    pub const eOtherError: i32 = 0;
    /// Null pointer error
    pub const eNullPtr: i32 = 1;
    /// Invalid argument error
    pub const eInvalidArg: i32 = 3;
    /// Initialization failed
    pub const eInitFailed: i32 = 4;
    /// Data not found
    pub const eNotFound: i32 = 5;
    /// State of object is invalid for the operation
    pub const eInvalidState: i32 = 6;
    /// Invalid index for array-like retrieval
    pub const eInvalidIndex: i32 = 7;
    /// DB main file not found
    pub const eNotFoundDb: i32 = 8;
    /// DB table not found
    pub const eNotFoundTable: i32 = 9;
    /// DB column not found
    pub const eNotFoundColumn: i32 = 10;
    /// DB value not found
    pub const eNotFoundValue: i32 = 11;
    /// VDB data is incorrect
    pub const eDataError: i32 = 12;
    /// VDB index not found
    pub const eNotFoundIndex: i32 = 13;
    /// DB is protected
    pub const eProtectedDb: i32 = 14;
    /// timeout, re-try logic is recommended
    pub const eTimeout: i32 = 15;

    pub fn is_timeout(rc: rc_t) -> bool {
        GetRCTarget(rc) == rcTimeout && GetRCState(rc) == rcExhausted
    }
}

/// `CSraRcFormatter`
pub fn s_format_rc(rc: rc_t) -> string {
    let mut buffer = [0u8; 1024];
    let mut error_len = 0;
    unsafe { RCExplain(rc, buffer.as_mut_ptr().cast(), buffer.len(), &mut error_len) };
    let len = buffer.iter().position(|c| *c == 0).unwrap_or(buffer.len());
    STR!(format!("0x{rc:x}: "), &buffer[..len])
}

/// `NCBI_THROW2(CSraException, code, msg, rc)`
#[doc(hidden)]
#[macro_export]
macro_rules! SRA_THROW2 {
    ($code:ident, $msg:expr, $rc:expr) => {
        return Err($crate::SRA_EXCEPTION2!($code, $msg, $rc))
    };
}

#[doc(hidden)]
#[macro_export]
macro_rules! SRA_EXCEPTION2 {
    ($code:ident, $msg:expr, $rc:expr) => {
        $crate::corelib::ncbiexpt::CException::new(file!(), line!(), "CSraException", CSraException::$code, ::std::convert::Into::<Vec<u8>>::into($msg))
            .code_string(stringify!($code))
            .extra($crate::sra::readers::sra::sraread::s_format_rc($rc))
    };
}

/// `NCBI_THROW3(CSraException, code, msg, rc, param)`
#[doc(hidden)]
#[macro_export]
macro_rules! SRA_THROW3 {
    ($code:ident, $msg:expr, $rc:expr, $param:expr) => {{
        let mut exc = $crate::SRA_EXCEPTION2!($code, $msg, $rc);
        exc.m_param = ::std::convert::Into::<Vec<u8>>::into($param);
        return Err(exc);
    }};
}

#[doc(hidden)]
#[macro_export]
macro_rules! CHECK_VDB_TIMEOUT {
    ($msg:expr, $rc:expr) => {
        if CSraException::is_timeout($rc) {
            $crate::SRA_THROW2!(eTimeout, $msg, $rc);
        }
    };
}
