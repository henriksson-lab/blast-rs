//! Port of `src/algo/blast/vdb/error_priv.h` and `error_priv.c` (NCBI BLAST+ 2.17.0): the internal error messages.
use crate::algo::blast::core::c_array::CText;
use super::vdb_blast::RCExplain;
use core::ffi::{CStr, c_char};

/// Error codes
pub type TVDBErrCode = u32;
/// No errors
pub const eVDBSRC_NO_ERROR: TVDBErrCode = 0;
/// VDB Manager could not be loaded
pub const eVDBSRC_MGR_LOAD_ERROR: TVDBErrCode = 1;
/// VDB Manager could not be released
pub const eVDBSRC_MGR_FREE_ERROR: TVDBErrCode = 2;
/// VDB RunSet could not be loaded
pub const eVDBSRC_RUNSET_LOAD_ERROR: TVDBErrCode = 3;
/// VDB RunSet could not be loaded
pub const eVDBSRC_REFSET_LOAD_ERROR: TVDBErrCode = 4;
/// VDB RunSet could not be released
pub const eVDBSRC_RUNSET_FREE_ERROR: TVDBErrCode = 5;
/// VDB Data has not be initialized
pub const eVDBSRC_UNINIT_VDB_DATA_ERROR: TVDBErrCode = 6;
/// Failed to add any run to RunSet
pub const eVDBSRC_ADD_RUNS_ERROR: TVDBErrCode = 7;
/// Failed get run set name
pub const eVDBSRC_GET_RUNSET_NAME_ERROR: TVDBErrCode = 8;
/// Failed get num of seq
pub const eVDBSRC_GET_RUNSET_NUM_SEQ_ERROR: TVDBErrCode = 9;
/// Failed to process the NCBI-2na data
pub const eVDBSRC_READER_2NA_ERROR: TVDBErrCode = 10;
/// Failed to process the NCBI-4na data
pub const eVDBSRC_READER_4NA_ERROR: TVDBErrCode = 11;
/// Failed to read 2na (cache)
pub const eVDBSRC_READ_2NA_CACHE_ERROR: TVDBErrCode = 12;
/// Failed to read 2na (copy buffer)
pub const eVDBSRC_READ_2NA_COPY_ERROR: TVDBErrCode = 13;
/// Failed to read 4na (cache)
pub const eVDBSRC_READ_4NA_CACHE_ERROR: TVDBErrCode = 14;
/// Failed to read 4na (copy buffer)
pub const eVDBSRC_READ_4NA_COPY_ERROR: TVDBErrCode = 15;
/// No memory for the VDB data
pub const eVDBSRC_NO_MEM_FOR_VDBDATA: TVDBErrCode = 16;
/// No memory for an VDB accession
pub const eVDBSRC_NO_MEM_FOR_RUNS: TVDBErrCode = 17;
/// No memory for chunk seq
pub const eVDBSRC_NO_MEM_FOR_CHUNK_SEQ: TVDBErrCode = 18;
/// VDB returns invalid seq length
pub const eVDBSRC_SEQ_LENGTH_ERROR: TVDBErrCode = 19;
/// Read id mismatch (requested id != retrieved id)
pub const eVDBSRC_READ_ID_MISMATCH: TVDBErrCode = 20;
/// 4na convert to string error
pub const eVDBSRC_4NA_SEQ_STRING_ERROR: TVDBErrCode = 21;
/// 2na convert to string error
pub const eVDBSRC_2NA_SEQ_STRING_ERROR: TVDBErrCode = 22;
/// Num of Seqs overflow
pub const eVDBSRC_NUM_SEQ_OVERFLOW_ERROR: TVDBErrCode = 23;
/// oid correpsond to filtered read
pub const eVDBSRC_FILTERED_READ: TVDBErrCode = 24;
/// oid is out of range
pub const eVDBSRC_ID_OUT_OF_RANGE: TVDBErrCode = 25;
/// 4na seq overflow
pub const eVDBSRC_4NA_REF_SEQ_BUF_OVERFLOW: TVDBErrCode = 26;

/// Structure describing an error
#[derive(Clone)]
pub struct TVDBErrMsg {
    /// True if the object describes an error
    pub isError: bool,
    /// SRA error, rcNoErr if the error is local
    pub resultCode: u32,
    /// Local error code, set by this library
    pub localCode: TVDBErrCode,
    /// Optional context string for the error
    pub msgContext: Option<CText>,
}

/// Initialize the error message using the VDB error code.
pub fn vdbsrc_init_error_msg(vdb_err_msg: &mut TVDBErrMsg, rc: u32, local_code: TVDBErrCode) {
    *vdb_err_msg = TVDBErrMsg { isError: local_code != eVDBSRC_NO_ERROR, resultCode: rc, localCode: local_code, msgContext: None };
}

/// Initialize the error message using the VDB error code and a context string.
pub fn vdbsrc_init_error_msg_with_context(vdb_err_msg: &mut TVDBErrMsg, rc: u32, local_code: TVDBErrCode, msg_context: Option<CText>) {
    *vdb_err_msg = TVDBErrMsg { isError: true, resultCode: rc, localCode: local_code, msgContext: msg_context };
}

/// Initialize the error message using only the local error code.
pub fn vdbsrc_init_local_error_msg(vdb_err_msg: &mut TVDBErrMsg, local_code: TVDBErrCode) {
    vdbsrc_init_error_msg(vdb_err_msg, 0, local_code);
}

/// An empty message
pub const kEmptyErrorMsg: TVDBErrMsg = TVDBErrMsg { isError: false, resultCode: 0, localCode: eVDBSRC_NO_ERROR, msgContext: None };

/// Format the error message as a user-readable string.
pub fn vdbsrc_format_error_msg(vdb_err_msg: &TVDBErrMsg) -> CText {
    // Select the message prefix
    let msg_prefix: &str = match vdb_err_msg.localCode {
        eVDBSRC_NO_ERROR => "No errors reported",
        eVDBSRC_MGR_LOAD_ERROR => "Failed to create the VDB manager object",
        eVDBSRC_MGR_FREE_ERROR => "Failed to release the VDB manager object",
        eVDBSRC_RUNSET_LOAD_ERROR => "Failed to create VDB runset",
        eVDBSRC_REFSET_LOAD_ERROR => "Failed to create VDB ref set",
        eVDBSRC_RUNSET_FREE_ERROR => "Failed to release VDB runset",
        eVDBSRC_UNINIT_VDB_DATA_ERROR => "VDB Data not initialized",
        eVDBSRC_ADD_RUNS_ERROR => "Failed to add any run to VDB runset",
        eVDBSRC_GET_RUNSET_NAME_ERROR => "Failed to get run set name",
        eVDBSRC_GET_RUNSET_NUM_SEQ_ERROR => "Failed to get num of sequences",
        eVDBSRC_READER_2NA_ERROR => "2na reader error",
        eVDBSRC_READER_4NA_ERROR => "4na reader error",
        eVDBSRC_READ_2NA_CACHE_ERROR => "Failed to read 2na seq from cache",
        eVDBSRC_READ_2NA_COPY_ERROR => "Failed to read 2na seq using copy buffer",
        eVDBSRC_READ_4NA_CACHE_ERROR => "Failed to read 4na seq from cache",
        eVDBSRC_READ_4NA_COPY_ERROR => "Failed to read 4na seq using copy buffer",
        eVDBSRC_NO_MEM_FOR_VDBDATA => "Failed to allocate memory for VDB data",
        eVDBSRC_NO_MEM_FOR_RUNS => "Failed to allocate memory for the list of VDB Runs",
        eVDBSRC_NO_MEM_FOR_CHUNK_SEQ => "Failed to allocate memory for chunk seq",
        eVDBSRC_SEQ_LENGTH_ERROR => "Failed to get seq length",
        eVDBSRC_READ_ID_MISMATCH => "Mismatch read id",
        eVDBSRC_4NA_SEQ_STRING_ERROR => "4na seq convert to string error",
        eVDBSRC_2NA_SEQ_STRING_ERROR => "2na seq convert to string error",
        eVDBSRC_NUM_SEQ_OVERFLOW_ERROR => "Num of seqs overflow",
        eVDBSRC_FILTERED_READ => "Id correpsonds to filtered read",
        eVDBSRC_ID_OUT_OF_RANGE => "Id is out of range",
        eVDBSRC_4NA_REF_SEQ_BUF_OVERFLOW => "4NA ref seq buffer overflow",
        _ => "",
    };
    let mut text = msg_prefix.as_bytes().to_vec();
    // the context
    if let Some(context) = &vdb_err_msg.msgContext {
        text.extend_from_slice(b" (");
        text.extend_from_slice(context.to_bytes());
        text.push(b')');
    }
    // the message body: the library's own error
    if vdb_err_msg.resultCode != 0 {
        let mut buffer = [0 as c_char; 512];
        let mut num_writ = 0;
        // Safety: it gets the size of the buffer, and ends the text with a zero
        let explanation = unsafe {
            RCExplain(vdb_err_msg.resultCode, buffer.as_mut_ptr(), buffer.len(), &mut num_writ);
            CStr::from_ptr(buffer.as_ptr())
        };
        text.extend_from_slice(b": ");
        text.extend_from_slice(explanation.to_bytes());
    }
    CText::from(&text[..])
}
