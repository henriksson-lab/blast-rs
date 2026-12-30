//! objtools/readers/aln_errors, aln_error_reporter: the errors of the alignment reader.
//!
//! Left out: `ILineErrorListener`. BLAST never passes one, and then each report, also a warning, is thrown as a
//! `CObjReaderParseException`. The numbers of the kinds of error only go to a listener too.
use super::reader_exception::CObjReaderParseException;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW2, STR};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EAlnSubcode {
    eAlnSubcode_Undefined,
    eAlnSubcode_BadDataChars,
    eAlnSubcode_UnterminatedCommand,
    eAlnSubcode_UnterminatedBlock,
    eAlnSubcode_UnexpectedSeqId,
    eAlnSubcode_BadDataCount,
    eAlnSubcode_BadSequenceCount,
    eAlnSubcode_IllegalDataLine,
    eAlnSubcode_MissingDataLine,
    eAlnSubcode_IllegalSequenceId,
    eAlnSubcode_IllegalDefinitionLine,
    eAlnSubcode_InsufficientDeflineInfo,
    eAlnSubcode_UnsupportedFileFormat,
    eAlnSubcode_UnterminatedComment,
    eAlnSubcode_UnusedLine,
    eAlnSubcode_InconsistentMolType,
    eAlnSubcode_IllegalDataDescription,
    eAlnSubcode_FileDoesNotExist,
    eAlnSubcode_FileTooShort,
    eAlnSubcode_UnexpectedCommand,
    eAlnSubcode_UnexpectedCommandArgs,
}

/// Thrown where the alignment can't be read further
#[derive(Clone, Debug)]
pub struct SShowStopper {
    pub mLineNumber: i32,
    pub mErrCode: EAlnSubcode,
    pub mDescr: string,
    pub mSeqId: string,
}

/// What the scanners throw
#[derive(Debug)]
pub enum EAlnThrow {
    Stopper(SShowStopper),
    Exception(CException),
}

impl From<CException> for EAlnThrow {
    fn from(e: CException) -> Self {
        EAlnThrow::Exception(e)
    }
}

pub type TAlnResult<T> = Result<T, EAlnThrow>;

/// `throw SShowStopper(line, code, descr)`
pub fn stopper<T>(line_number: i32, err_code: EAlnSubcode, descr: impl Into<string>) -> TAlnResult<T> {
    stopper_id(line_number, err_code, descr, b"")
}

/// `throw SShowStopper(line, code, descr, seqId)`
pub fn stopper_id<T>(line_number: i32, err_code: EAlnSubcode, descr: impl Into<string>, seq_id: &[u8]) -> TAlnResult<T> {
    Err(EAlnThrow::Stopper(SShowStopper { mLineNumber: line_number, mErrCode: err_code, mDescr: descr.into(), mSeqId: seq_id.to_vec() }))
}

/// `catch (SShowStopper& s) { s.mLineNumber = line_number; throw; }`
pub fn with_line<T>(result: TAlnResult<T>, line_number: i32) -> TAlnResult<T> {
    result.map_err(|e| match e {
        EAlnThrow::Stopper(s) => EAlnThrow::Stopper(SShowStopper { mLineNumber: line_number, ..s }),
        e => e,
    })
}

pub fn bad_char_count_printf(expected_count: i32, actual_count: i32) -> String {
    format!("Number of characters on sequence line is different from expected. Expected number of characters is {expected_count}. Actual number of characters is {actual_count}.")
}

/// The reporter without a listener
pub struct CAlnErrorReporter;

impl CAlnErrorReporter {
    pub fn fatal(show_stopper: &SShowStopper) -> Result<(), CException> {
        Self::report(&show_stopper.mDescr, &show_stopper.mSeqId)
    }

    pub fn error(_line_number: i32, _error_code: EAlnSubcode, descr: &[u8]) -> Result<(), CException> {
        Self::report(descr, b"")
    }

    pub fn warn(_line_number: i32, _error_code: EAlnSubcode, descr: &[u8]) -> Result<(), CException> {
        Self::report(descr, b"")
    }

    pub fn report(descr: &[u8], seq_id: &[u8]) -> Result<(), CException> {
        let message = if seq_id.is_empty() { descr.to_vec() } else { STR!("At ID '", seq_id, "': ", descr) };
        NCBI_THROW2!(CObjReaderParseException, eFormat, message, 0)
    }
}
