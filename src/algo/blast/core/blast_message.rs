//! Port of `include/algo/blast/core/blast_message.h` and `src/algo/blast/core/blast_message.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;

// ===== include/algo/blast/core/blast_message.h =====

/// Structure to enclose the origin of an error message or warning
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SMessageOrigin {
    /// Name of the file
    pub filename: *mut c_char,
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

/// Structure to hold the a message from the core of the BLAST engine.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_Message {
    /// next message in this list
    pub next: *mut Blast_Message,
    /// severity code
    pub severity: EBlastSeverity,
    /// User message to be saved.
    pub message: *mut c_char,
    /// Optional: origin of the message
    pub origin: *mut SMessageOrigin,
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

pub const kBlastErrMsg_CantCalculateUngappedKAParams: *const c_char = c"Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options".as_ptr();
