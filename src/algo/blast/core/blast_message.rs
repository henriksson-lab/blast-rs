//! Port of `include/algo/blast/core/blast_message.h` and `src/algo/blast/core/blast_message.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use core::ptr::{null, null_mut};
use libc::{calloc, snprintf, strdup, strlen};
use crate::algo::blast::core::blast_def::sfree;
use ncbi_toolkit::c_compat::{__stderrp, fprintf};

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

/// Allocate a new SMessageOrigin structure
/// @param filename name of the file [in]
/// @param lineno line number in the file above [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure.
pub unsafe extern "C-unwind" fn s_message_origin_new(filename: *const c_char, lineno: u32) -> *mut SMessageOrigin {
    let mut retval: *mut SMessageOrigin = null_mut();

    if filename.is_null() || !(strlen(filename) > 0) {
        return null_mut();
    }

    retval = calloc(1, size_of::<SMessageOrigin>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).filename = strdup(filename);
    (*retval).lineno = lineno as i32;
    retval
}

/// Deallocate a SMessageOrigin structure
/// @param msgo structure to deallocate [in]
/// @return NULL
pub unsafe extern "C-unwind" fn s_message_origin_free(mut msgo: *mut SMessageOrigin) -> *mut SMessageOrigin {
    if !msgo.is_null() {
        sfree!((*msgo).filename);
        sfree!(msgo);
    }
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_message_free(blast_msg: *mut Blast_Message) -> *mut Blast_Message {
    let mut var_msg: *mut Blast_Message = null_mut();
    let mut next: *mut Blast_Message = null_mut();

    if blast_msg.is_null() {
        return null_mut();
    }

    var_msg = blast_msg;
    while !var_msg.is_null() {
        sfree!((*var_msg).message);
        (*var_msg).origin = s_message_origin_free((*var_msg).origin);
        next = (*var_msg).next;
        sfree!(var_msg);
        var_msg = next;
    }

    null_mut()
}

/// Writes a message to a structure.  The Blast_Message* is allocated.
/// @param blast_msg structure to be filled in [in]
/// @param severity severity code [in]
/// @param context query context to which this error applies [in]
/// @param message User message to be saved [in]
pub unsafe extern "C-unwind" fn blast_message_write(
    blast_msg: *mut *mut Blast_Message,
    severity: EBlastSeverity,
    context: i32,
    message: *const c_char,
) -> i16 {
    let mut new_msg: *mut Blast_Message = null_mut();

    if blast_msg.is_null() {
        return 1;
    }

    new_msg = calloc(1, size_of::<Blast_Message>()).cast();
    if new_msg.is_null() {
        return -1;
    }

    (*new_msg).severity = severity;
    (*new_msg).context = context;
    (*new_msg).message = strdup(message);

    if !(*blast_msg).is_null() {
        let mut var_msg: *mut Blast_Message = *blast_msg;
        while !(*var_msg).next.is_null() {
            var_msg = (*var_msg).next;
        }
        (*var_msg).next = new_msg;
    } else {
        *blast_msg = new_msg;
    }

    0
}

/// Print a message with ErrPostEx
/// @param blast_msg message to be printed [in]
pub unsafe extern "C-unwind" fn blast_message_post(blast_msg: *mut Blast_Message) -> i16 {
    if blast_msg.is_null() {
        return 1;
    }

    fprintf(__stderrp, c"%s".as_ptr(), (*blast_msg).message); /* FIXME! */

    0
}

/// Analogous to perror
/// @param msg object to be appended to or created [in|out]
/// @param error_code error code returned from BLAST function [in]
/// @param context context number so that query or frame can be found [in]
/// @return Blast_Message structure containing error description
pub unsafe extern "C-unwind" fn blast_perror(msg: *mut *mut Blast_Message, error_code: i16, context: i32) {
    blast_perror_ex(msg, error_code, null(), -1, context);
}

pub unsafe extern "C-unwind" fn blast_perror_ex(
    msg: *mut *mut Blast_Message,
    error_code: i16,
    file_name: *const c_char,
    lineno: i32,
    context: i32,
) {
    let mut new_msg: *mut Blast_Message = calloc(1, size_of::<Blast_Message>()).cast();
    debug_assert!(!msg.is_null());

    match error_code as i32 {
        BLASTERR_IDEALSTATPARAMCALC => {
            (*new_msg).message = strdup(c"Failed to calculate ideal Karlin-Altschul parameters".as_ptr());
            (*new_msg).severity = eBlastSevError;
            (*new_msg).context = context;
        }
        BLASTERR_REDOALIGNMENTCORE_NOTSUPPORTED => {
            (*new_msg).message = strdup(
                c"Composition based statistics or Smith-Waterman not supported for your program type"
                    .as_ptr(),
            );
            (*new_msg).severity = eBlastSevError;
            (*new_msg).context = context;
        }
        BLASTERR_INTERRUPTED => {
            (*new_msg).message = strdup(c"BLAST search interrupted at user's request".as_ptr());
            (*new_msg).severity = eBlastSevInfo;
            (*new_msg).context = context;
        }
        BLASTERR_NOVALIDKARLINALTSCHUL => {
            (*new_msg).message = strdup(kBlastErrMsg_CantCalculateUngappedKAParams);
            /* this should be a warning when multiple queries are there and at
             * least 1 is OK */
            (*new_msg).severity = eBlastSevError;
            (*new_msg).context = context;
        }
        BLASTERR_MEMORY => {
            /* Fatal errors */
            /* @todo Ideally this message would be more informative (the error code
             * already conveys this information) so that this string can be
             * displayed to the end user via the CATCH_ALL macro. If this string is
             * ever changed, please update that macro accordingly (ideally this
             * error code would be caught and would lead to a CBlastSystemException
             * being thrown with the eOutOfMemory error code) */
            (*new_msg).message = strdup(c"Out of memory".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_INVALIDPARAM => {
            (*new_msg).message = strdup(c"Invalid argument to function".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_INVALIDQUERIES => {
            (*new_msg).message = strdup(
                c"search cannot proceed due to errors in all contexts/frames of query sequences".as_ptr(),
            );
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_SUBJECT_LENGTH_INVALID => {
            (*new_msg).message = strdup(c"The average subject length is too short".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_SEQSRC => {
            (*new_msg).message =
                strdup(c"search cannot proceed due to errors retrieving sequences from databases".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_DB_MEMORY_MAP => {
            (*new_msg).message = strdup(c"Database memory map file error".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        BLASTERR_DB_TOO_MANY_OPEN_FILES => {
            (*new_msg).message = strdup(c"Too many open files, please raise the open file limit".as_ptr());
            (*new_msg).severity = eBlastSevFatal;
            (*new_msg).context = context;
        }
        0 => {
            /* No error, just free the structure */
            new_msg = blast_message_free(new_msg);
        }
        _ => {
            /* Unknown error */
            {
                let mut buf: [c_char; 512] = [0; 512];
                snprintf(
                    buf.as_mut_ptr(),
                    size_of_val(&buf) - 1,
                    c"Unknown error code %d".as_ptr(),
                    error_code as i32,
                );
                (*new_msg).message = strdup(buf.as_mut_ptr());
                (*new_msg).severity = eBlastSevError;
                (*new_msg).context = context;
            }
        }
    }

    if !new_msg.is_null() && !file_name.is_null() && lineno > 0 {
        (*new_msg).origin = s_message_origin_new(file_name, lineno as u32);
    }

    if !(*msg).is_null() {
        let mut var: *mut Blast_Message = *msg;
        while !(*var).next.is_null() {
            var = (*var).next;
        }
        (*var).next = new_msg;
    } else {
        *msg = new_msg;
    }
}
