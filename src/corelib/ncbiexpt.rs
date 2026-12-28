//! corelib/ncbiexpt: exceptions. A C++ function that can throw returns `Result<_, CException>`.
use super::string;

/// Any exception class of the toolkit; `class` says which one was thrown.
#[derive(Debug, Clone)]
pub struct CException {
    pub m_file: &'static str,
    pub m_line: u32,
    pub class: &'static str,
    pub m_err_code: i32,
    /// `GetErrCodeString()`; empty where the thrower doesn't give it
    pub m_err_code_string: &'static str,
    pub m_msg: string,
    pub m_predecessor: Option<Box<CException>>,
}

impl CException {
    /// To be used ONLY as a return value; please, NEVER throw an exception with this code
    pub const eInvalid: i32 = -1;
    pub const eUnknown: i32 = 0;

    pub fn new(file: &'static str, line: u32, class: &'static str, err_code: i32, msg: string) -> Self {
        CException { m_file: file, m_line: line, class, m_err_code: err_code, m_err_code_string: "", m_msg: msg, m_predecessor: None }
    }

    /// Adds the name of the error code.
    pub fn code_string(mut self, name: &'static str) -> Self {
        self.m_err_code_string = name;
        self
    }

    /// The message, or if it is empty the one of the exception before.
    pub fn get_msg(&self) -> &string {
        match &self.m_predecessor {
            Some(prev) if self.m_msg.is_empty() => prev.get_msg(),
            _ => &self.m_msg,
        }
    }

    /// `NCBI_RETHROW_SAME(e, message)`: the same class and code with a new message; the old one is kept as predecessor.
    pub fn rethrow_same(self, file: &'static str, line: u32, message: string) -> Self {
        CException { m_file: file, m_line: line, class: self.class, m_err_code: self.m_err_code, m_err_code_string: self.m_err_code_string, m_msg: message, m_predecessor: Some(Box::new(self)) }
    }

    /// `GetErrCodeString()`. `CBlastException` doesn't have its own.
    pub fn get_err_code_string(&self) -> &'static str {
        if self.class == "CBlastException" { "eInvalid" } else { self.m_err_code_string }
    }

    /// `ReportThis()`: this exception only. File and line are those of the Rust source, and the original
    /// names the throwing function also.
    pub fn report_this(&self) -> string {
        let mut r = format!("\"{}\", line {}: Error: ({}::{}) - ", self.m_file, self.m_line, self.class, self.get_err_code_string()).into_bytes();
        r.extend_from_slice(self.get_msg());
        r
    }

    /// `ReportAll()`: with the exceptions before, the oldest first.
    pub fn report_all(&self) -> string {
        let mut pile = vec![self];
        while let Some(prev) = &pile[pile.len() - 1].m_predecessor {
            pile.push(prev);
        }
        let mut os = b"NCBI C++ Exception:\n".to_vec();
        for e in pile.iter().rev() {
            os.extend_from_slice(b"    ");
            os.extend_from_slice(&e.report_this());
            os.push(b'\n');
        }
        os
    }

    /// Whether this stands for an exception of the C++ standard library, which has no toolkit report.
    pub fn is_std(&self) -> bool {
        matches!(self.class, "runtime_error" | "out_of_range") || self.class.starts_with("std::")
    }

    /// `what()`
    pub fn what(&self) -> string {
        if self.is_std() { self.m_msg.clone() } else { self.report_all() }
    }

    /// C++ `catch (const Class&)` with a test of `GetErrCode()`.
    pub fn is(&self, class: &str, err_code: i32) -> bool {
        self.class == class && self.m_err_code == err_code
    }
}

/// `NCBI_THROW(CSeqDBException, eFileErr, msg)`: returns the error from the calling function.
#[macro_export]
macro_rules! NCBI_THROW {
    ($class:ident, $code:ident, $msg:expr) => {
        return Err($crate::corelib::ncbiexpt::CException::new(
            file!(),
            line!(),
            stringify!($class),
            $class::$code,
            ::std::convert::Into::<Vec<u8>>::into($msg),
        )
        .code_string(stringify!($code)))
    };
}
