//! Port of `include/algo/blast/core/blast_message.h` and `src/algo/blast/core/blast_message.c` (NCBI BLAST+ 2.17.0).

use std::ffi::{CStr, CString};
use std::io::Write;

// ===== include/algo/blast/core/blast_message.h =====

/// Structure to enclose the origin of an error message or warning
#[derive(Clone)]
pub struct SMessageOrigin {
    /// Name of the file
    pub filename: CString,
    /// Line number in the file above
    pub lineno: i32,
}

/// Blast error message severities .
/// These start with 1 to be consistent
/// with the C toolkit severity numbers.
pub type EBlastSeverity = u32;
pub const eBlastSevInfo: EBlastSeverity = 1;
pub const eBlastSevWarning: EBlastSeverity = eBlastSevInfo + 1;
pub const eBlastSevError: EBlastSeverity = eBlastSevWarning + 1;
pub const eBlastSevFatal: EBlastSeverity = eBlastSevError + 1;

/// Structure to hold the a message from the core of the BLAST engine. The list of messages is a Vec of them.
#[derive(Clone)]
pub struct Blast_Message {
    /// severity code
    pub severity: EBlastSeverity,
    /// User message to be saved.
    pub message: CString,
    /// Optional: origin of the message
    pub origin: Option<SMessageOrigin>,
    /// Context, allows us to print message for query number.
    /// kBlastMessageNoContext used if no context applies
    pub context: i32,
}

/// System error: out of memory condition
pub const BLASTERR_MEMORY: i32 = 50;

/// Invalid parameter: possible programmer error or pre-condition not met
pub const BLASTERR_INVALIDPARAM: i32 = 75;

/// Could not compute the ideal Karlin-Altschul parameters
pub const BLASTERR_IDEALSTATPARAMCALC: i32 = 100;

/// Composition based statistics/Smith-Waterman not supported for a program
/// type
pub const BLASTERR_REDOALIGNMENTCORE_NOTSUPPORTED: i32 = 101;

/// All queries/contexts are determined invalid in the setup code
pub const BLASTERR_INVALIDQUERIES: i32 = 102;

/// BLAST search was interrupted via a user-provided callback
pub const BLASTERR_INTERRUPTED: i32 = 103;

/// Could not calculate Karlin-Altschul statistics for any context.
pub const BLASTERR_NOVALIDKARLINALTSCHUL: i32 = 104;

/// The option is not supported with the specified program.
pub const BLASTERR_OPTION_PROGRAM_INVALID: i32 = 201;

/// The value of the option is not supported (e.g., word size too small)
pub const BLASTERR_OPTION_VALUE_INVALID: i32 = 202;

/// Subject seqs min avg length error
pub const BLASTERR_SUBJECT_LENGTH_INVALID: i32 = 203;

/// Blast seqsrc returns  BLAST_SEQSRC_ERROR
pub const BLASTERR_SEQSRC: i32 = 300;

/// Database file error
pub const BLASTERR_DB_MEMORY_MAP: i32 = 400;

pub const BLASTERR_DB_TOO_MANY_OPEN_FILES: i32 = 401;

// ===== src/algo/blast/core/blast_message.c =====

/// Declared in blast_message.h as extern const.
pub const kBlastMessageNoContext: i32 = -1;

pub const kBlastErrMsg_CantCalculateUngappedKAParams: &CStr = c"Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options";

/// Make a new SMessageOrigin structure
/// @param filename name of the file [in]
/// @param lineno line number in the file above [in]
/// @return the structure, or None without a name
pub fn s_message_origin_new(filename: Option<&CStr>, lineno: u32) -> Option<SMessageOrigin> {
    let filename = filename?;
    if filename.is_empty() {
        return None;
    }

    Some(SMessageOrigin { filename: filename.into(), lineno: lineno as i32 })
}

/// Adds a message to a list.
/// @param blast_msg list to be added to [in]
/// @param severity severity code [in]
/// @param context query context to which this error applies [in]
/// @param message User message to be saved [in]
pub fn blast_message_write(
    blast_msg: Option<&mut Vec<Blast_Message>>,
    severity: EBlastSeverity,
    context: i32,
    message: &CStr,
) -> i16 {
    let Some(blast_msg) = blast_msg else {
        return 1;
    };

    blast_msg.push(Blast_Message { severity, message: message.into(), origin: None, context });

    0
}

/// Print a message with ErrPostEx
/// @param blast_msg message to be printed [in]
pub fn blast_message_post(blast_msg: Option<&Blast_Message>) -> i16 {
    let Some(blast_msg) = blast_msg else {
        return 1;
    };

    let _ = std::io::stderr().write_all(blast_msg.message.to_bytes()); /* FIXME! */

    0
}

/// Analogous to perror
/// @param msg list to be appended to [in|out]
/// @param error_code error code returned from BLAST function [in]
/// @param context context number so that query or frame can be found [in]
pub fn blast_perror(msg: &mut Vec<Blast_Message>, error_code: i16, context: i32) {
    blast_perror_ex(msg, error_code, None, -1, context);
}

pub fn blast_perror_ex(
    msg: &mut Vec<Blast_Message>,
    error_code: i16,
    file_name: Option<&CStr>,
    lineno: i32,
    context: i32,
) {
    let (message, severity): (&CStr, EBlastSeverity) = match error_code as i32 {
        BLASTERR_IDEALSTATPARAMCALC => {
            (c"Failed to calculate ideal Karlin-Altschul parameters", eBlastSevError)
        }
        BLASTERR_REDOALIGNMENTCORE_NOTSUPPORTED => (
            c"Composition based statistics or Smith-Waterman not supported for your program type",
            eBlastSevError,
        ),
        BLASTERR_INTERRUPTED => (c"BLAST search interrupted at user's request", eBlastSevInfo),
        BLASTERR_NOVALIDKARLINALTSCHUL => {
            /* this should be a warning when multiple queries are there and at
             * least 1 is OK */
            (kBlastErrMsg_CantCalculateUngappedKAParams, eBlastSevError)
        }
        BLASTERR_MEMORY => {
            /* Fatal errors */
            /* @todo Ideally this message would be more informative (the error code
             * already conveys this information) so that this string can be
             * displayed to the end user via the CATCH_ALL macro. If this string is
             * ever changed, please update that macro accordingly (ideally this
             * error code would be caught and would lead to a CBlastSystemException
             * being thrown with the eOutOfMemory error code) */
            (c"Out of memory", eBlastSevFatal)
        }
        BLASTERR_INVALIDPARAM => (c"Invalid argument to function", eBlastSevFatal),
        BLASTERR_INVALIDQUERIES => (
            c"search cannot proceed due to errors in all contexts/frames of query sequences",
            eBlastSevFatal,
        ),
        BLASTERR_SUBJECT_LENGTH_INVALID => (c"The average subject length is too short", eBlastSevFatal),
        BLASTERR_SEQSRC => (
            c"search cannot proceed due to errors retrieving sequences from databases",
            eBlastSevFatal,
        ),
        BLASTERR_DB_MEMORY_MAP => (c"Database memory map file error", eBlastSevFatal),
        BLASTERR_DB_TOO_MANY_OPEN_FILES => {
            (c"Too many open files, please raise the open file limit", eBlastSevFatal)
        }
        0 => {
            /* No error */
            return;
        }
        _ => {
            /* Unknown error */
            (&CString::new(format!("Unknown error code {error_code}")).unwrap(), eBlastSevError)
        }
    };

    let origin = if file_name.is_some() && lineno > 0 { s_message_origin_new(file_name, lineno as u32) } else { None };
    msg.push(Blast_Message { severity, message: message.into(), origin, context });
}
