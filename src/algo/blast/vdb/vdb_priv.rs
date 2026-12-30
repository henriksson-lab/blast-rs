//! Port of `src/algo/blast/vdb/vdb_priv.h` and `vdb_priv.c` (NCBI BLAST+ 2.17.0): the data of a sequence source of SRA runs.
use super::common_priv::*;
use super::error_priv::*;
use super::vdb_blast::*;
use super::vdbsequtil::*;
use crate::algo::blast::core::blast_def::COMPRESSION_RATIO;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::ncbi_std::*;
use core::ffi::{c_char, c_void};
use core::mem::size_of;
use core::ptr::null_mut;
use std::sync::Mutex;

/// Structure to support 2na data. For the 2na reader of the library, which can only go forward.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TVDB2naICReader {
    pub reader: *mut VdbBlast2naReader,
    pub buffer: *mut Packed2naRead,
    pub max_index: u32,
    pub current_index: u32,
    /// for storing ptr to memory allocated for chunked seq
    pub chunked_buf: *mut u8,
    pub chunked_buf_size: u32,
}

/// Structure to hold partial fetching ranges
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TVDBPartialFetchingRanges {
    pub oid: i32,
    pub num_ranges: i32,
    pub ranges: *mut i32,
}

/// Structure providing top-level VDB data access.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TVDBData {
    /// VDB Manager handle.
    pub hdlMgr: *mut VdbBlastMgr,
    /// Number of open Runs.
    pub numRuns: u32,
    /// Total number of sequences
    pub numSeqs: u64,
    /// The set of VDB runs
    pub runSet: *mut VdbBlastRunSet,
    /// The set of reference sequences, for a source of these
    pub refSet: *mut VdbBlastReferenceSet,
    /// List of database names (accessions) opened
    pub names: *mut c_char,
    /// 2na iteration
    pub reader_2na: *mut TVDB2naICReader,
    /// 4na reads
    pub reader_4na: *mut VdbBlast4naReader,
    /// Partial fetching ranges
    pub range_list: *mut TVDBPartialFetchingRanges,
    /// True if the object is initialized.
    pub isInitialized: Boolean,
}

/// Structure containing arguments needed to create a new source.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TVDBNewArgs {
    /// Array of VDB run accessions to open.
    pub vdbRunAccessions: *const *const c_char,
    /// Number of VDB run accessions to open.
    pub numRuns: u32,
    /// Protein or nucleotide
    pub isProtein: Boolean,
    /// Array of flags for each run, set if it can't be opened
    pub isRunExcluded: *mut Boolean,
    /// Error status: 0 for success, or the number of excluded runs
    pub status: u32,
    pub isCSRA: Boolean,
    pub includeFilteredReads: Boolean,
}

pub const VDB_REF_SEQ_MAX_SIZE: i32 = 1000000000;
pub const VDB_2NA_CHUNK_BUF_SIZE: i32 = VDB_REF_SEQ_MAX_SIZE / COMPRESSION_RATIO as i32 + 1;
pub const VDB_4NA_CHUNK_BUF_SIZE: usize = VDB_REF_SEQ_MAX_SIZE as usize;
pub const REF_SEQ_ID_MASK: u64 = 0x8000000000000000;

/// Get the maximum sequence length.
pub unsafe fn vdbsrc_get_max_seq_len(vdb_data: *mut TVDBData) -> u64 {
    debug_assert!(!vdb_data.is_null());
    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return 0;
    }
    if (*vdb_data).refSet.is_null() {
        VdbBlastRunSetGetMaxSeqLen((*vdb_data).runSet)
    } else {
        10000
    }
}

/// Get the average sequence length.
pub unsafe fn vdbsrc_get_avg_seq_len(vdb_data: *mut TVDBData) -> u64 {
    debug_assert!(!vdb_data.is_null());
    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return 0;
    }
    if (*vdb_data).refSet.is_null() {
        VdbBlastRunSetGetAvgSeqLen((*vdb_data).runSet)
    } else {
        200
    }
}

/// Get the total sequence length.
pub unsafe fn vdbsrc_get_tot_seq_len(vdb_data: *mut TVDBData) -> u64 {
    let mut status = eVdbBlastNoErr;
    let mut len;
    debug_assert!(!vdb_data.is_null());
    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return 0;
    }
    if (*vdb_data).refSet.is_null() {
        len = VdbBlastRunSetGetTotalLength((*vdb_data).runSet, &mut status);
        if status == eVdbBlastTooExpensive {
            len = VdbBlastRunSetGetTotalLengthApprox((*vdb_data).runSet);
        }
    } else {
        len = VdbBlastReferenceSetGetTotalLength((*vdb_data).refSet, &mut status);
    }
    len
}

/// Get sequence length from oid
pub unsafe fn vdbsrc_get_seq_len(vdb_data: *mut TVDBData, oid: u64) -> u64 {
    let mut status = eVdbBlastNoErr;
    let len;
    debug_assert!(!vdb_data.is_null());
    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return 0;
    }
    if (*vdb_data).refSet.is_null() {
        let mut err_msg = kEmptyErrorMsg;
        let mut cstr_seq = null_mut();
        let rc = vdbsrc_get4na_sequence_as_string(vdb_data, oid, &mut cstr_seq, &mut err_msg);
        if cstr_seq.is_null() || libc::strlen(cstr_seq) == 0 || rc == FALSE {
            return 0;
        }
        len = libc::strlen(cstr_seq) as u64;
        libc::free(cstr_seq.cast());
    } else {
        let read_id = oid | REF_SEQ_ID_MASK;
        len = VdbBlastReferenceSetGetReadLength((*vdb_data).refSet, read_id, &mut status);
    }
    if status != eVdbBlastNoErr && status != eVdbBlastCircularSequence {
        return 0;
    }
    len
}

/// Allocate and empty the data object.
pub unsafe fn vdbsrc_new_data(vdb_err_msg: *mut TVDBErrMsg) -> *mut TVDBData {
    let vdb_data = libc::calloc(1, size_of::<TVDBData>()).cast::<TVDBData>();
    debug_assert!(!vdb_err_msg.is_null());
    if vdb_data.is_null() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_NO_MEM_FOR_VDBDATA);
    }
    vdb_data
}

/// Initialize the data object, opening the runs.
pub unsafe fn vdbsrc_init_data(vdb_data: *mut TVDBData, vdb_args: *mut TVDBNewArgs, vdb_err_msg: *mut TVDBErrMsg, get_stats: Boolean) {
    let mut status = eVdbBlastNoErr;
    debug_assert!(!(*vdb_args).vdbRunAccessions.is_null());
    debug_assert!(!(*vdb_args).isRunExcluded.is_null());
    debug_assert!((*vdb_args).numRuns > 0);

    // Init vdb mgr
    (*vdb_args).status = 0;
    (*vdb_data).hdlMgr = vdbsrc_get_vdb_manager(&mut status);
    if status != eVdbBlastNoErr || (*vdb_data).hdlMgr.is_null() {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_MGR_LOAD_ERROR);
        (*vdb_args).status = -1i32 as u32;
        return;
    }

    // Init RunSet
    (*vdb_data).runSet = VdbBlastMgrMakeRunSet((*vdb_data).hdlMgr, &mut status, VDBSRC_MIN_READ_LENGTH, (*vdb_args).isProtein != FALSE);
    if status != eVdbBlastNoErr || (*vdb_data).runSet.is_null() {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_RUNSET_LOAD_ERROR);
        (*vdb_args).status = -1i32 as u32;
        return;
    }

    (*vdb_data).numRuns = 0;
    for i_run in 0..(*vdb_args).numRuns as usize {
        let run_accession = *(*vdb_args).vdbRunAccessions.add(i_run);
        status = VdbBlastRunSetAddRun((*vdb_data).runSet, run_accession);
        if status != eVdbBlastNoErr {
            *(*vdb_args).isRunExcluded.add(i_run) = TRUE;
            (*vdb_args).status += 1;
        } else {
            *(*vdb_args).isRunExcluded.add(i_run) = FALSE;
            (*vdb_data).numRuns += 1;
        }
    }

    if (*vdb_data).numRuns == 0 {
        (*vdb_args).status = -1i32 as u32;
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_ADD_RUNS_ERROR);
        return;
    }

    status = VdbBlastRunSetIgnoreReadFilter((*vdb_data).runSet, (*vdb_args).includeFilteredReads != FALSE);

    {
        let mut tmp = [0 as c_char; 1];
        let mut tmp_s = 0;
        // First try to get buffer size
        let buf_sz = VdbBlastRunSetGetName((*vdb_data).runSet, &mut tmp_s, tmp.as_mut_ptr(), 1) + 1;
        (*vdb_data).names = libc::malloc(buf_sz).cast();
        if (*vdb_data).names.is_null() {
            (*vdb_args).status = -1i32 as u32;
            vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_NO_MEM_FOR_RUNS);
        }
        let final_sz = VdbBlastRunSetGetName((*vdb_data).runSet, &mut status, (*vdb_data).names, buf_sz);
        if status != eVdbBlastNoErr {
            (*vdb_args).status = -1i32 as u32;
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_GET_RUNSET_NAME_ERROR);
        }
        debug_assert!(final_sz < buf_sz);
    }

    if get_stats != FALSE {
        (*vdb_data).numSeqs = VdbBlastRunSetGetNumSequences((*vdb_data).runSet, &mut status);
        if status == eVdbBlastTooExpensive {
            (*vdb_data).numSeqs = VdbBlastRunSetGetNumSequencesApprox((*vdb_data).runSet);
        } else if status != eVdbBlastNoErr {
            (*vdb_args).status = -1i32 as u32;
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_GET_RUNSET_NUM_SEQ_ERROR);
        }
        // the original also tests for a negative number, which an unsigned one can't be
    }

    // complete success
    if (*vdb_err_msg).isError == FALSE {
        (*vdb_data).isInitialized = TRUE;
    }
}

/// Release the 2na reader
pub unsafe fn vdbsrc_reset_reader_2na(vdb_data: *mut TVDBData) {
    let r2na = (*vdb_data).reader_2na;
    if !r2na.is_null() {
        if !(*r2na).reader.is_null() {
            VdbBlast2naReaderRelease((*r2na).reader);
        }
        libc::free((*r2na).chunked_buf.cast());
        libc::free((*r2na).buffer.cast());
        libc::free(r2na.cast());
    }
    (*vdb_data).reader_2na = null_mut();
}

/// Release the 4na reader
pub unsafe fn vdbsrc_reset_reader_4na(vdb_data: *mut TVDBData) {
    if !(*vdb_data).reader_4na.is_null() {
        VdbBlast4naReaderRelease((*vdb_data).reader_4na);
    }
    (*vdb_data).reader_4na = null_mut();
}

/// Release both readers
pub unsafe fn vdbsrc_reset_reader(vdb_data: *mut TVDBData) {
    vdbsrc_reset_reader_2na(vdb_data);
    vdbsrc_reset_reader_4na(vdb_data);
}

/// Forget the ranges for partial fetching
pub unsafe fn vdbsrc_reset_partial_fetching_list(vdb_data: *mut TVDBData) {
    if vdb_data.is_null() {
        return;
    }
    let range_list = (*vdb_data).range_list;
    if !range_list.is_null() {
        libc::free((*range_list).ranges.cast());
        libc::free(range_list.cast());
        (*vdb_data).range_list = null_mut();
    }
}

/// Make room for ranges for partial fetching
pub unsafe fn vdbsrc_fill_partial_fetching_list(vdb_data: *mut TVDBData, num_ranges: i32) {
    debug_assert!(!vdb_data.is_null());
    vdbsrc_reset_partial_fetching_list(vdb_data);
    if num_ranges <= 0 {
        return;
    }
    let range_list = libc::malloc(size_of::<TVDBPartialFetchingRanges>()).cast::<TVDBPartialFetchingRanges>();
    // the original leaves the oid as it is in new memory, until its callers set it
    (*range_list).oid = 0;
    (*range_list).num_ranges = num_ranges;
    (*range_list).ranges = libc::malloc(2 * num_ranges as usize * size_of::<i32>()).cast();
    (*vdb_data).range_list = range_list;
}

/// Free the data object.
pub unsafe fn vdbsrc_free_data(vdb_data: *mut TVDBData) {
    if vdb_data.is_null() {
        return;
    }
    vdbsrc_reset_reader(vdb_data);
    vdbsrc_reset_partial_fetching_list(vdb_data);
    libc::free((*vdb_data).names.cast());
    if !(*vdb_data).runSet.is_null() {
        VdbBlastRunSetRelease((*vdb_data).runSet);
    }
    if !(*vdb_data).refSet.is_null() {
        VdbBlastReferenceSetRelease((*vdb_data).refSet);
    }
    libc::free(vdb_data.cast());
}

/// Get the read name for a given OID. FALSE if it doesn't fit in the buffer.
pub unsafe fn vdbsrc_get_read_name_for_oid(vdb_data: *mut TVDBData, oid: i32, name_buffer: *mut c_char, buf_size: usize) -> Boolean {
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!(*vdb_data).runSet.is_null());
    let actual_size = if (*vdb_data).refSet.is_null() {
        VdbBlastRunSetGetReadName((*vdb_data).runSet, oid as i64 as u64, name_buffer, buf_size - 1)
    } else {
        VdbBlastReferenceSetGetReadName((*vdb_data).refSet, oid as i64 as u64 | REF_SEQ_ID_MASK, name_buffer, buf_size - 1)
    };
    if actual_size >= buf_size - 1 {
        return FALSE;
    }
    TRUE
}

fn s_get_chunked_seq_buffer_size() -> u64 {
    if let Some(buf_size) = std::env::var_os("VDB_2NA_BUFFER_SIZE")
        && let Ok(buf_size) = std::ffi::CString::new(std::os::unix::ffi::OsStringExt::into_vec(buf_size))
    {
        let sz = unsafe { libc::strtoul(buf_size.as_ptr(), null_mut(), 10) };
        if sz > 0 {
            return sz;
        }
    }
    VDB_2NA_CHUNK_BUF_SIZE as u64
}

/// Set up the reader for 2na data
pub unsafe fn vdbsrc_init2na_reader(vdb_data: *mut TVDBData, vdb_err_msg: *mut TVDBErrMsg) {
    let mut status = 0;
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!(*vdb_data).runSet.is_null());

    vdbsrc_reset_reader_2na(vdb_data);
    // zeros here, for `vdbsrc_reset_reader_2na`; not set yet in the original
    let r2na = libc::calloc(1, size_of::<TVDB2naICReader>()).cast::<TVDB2naICReader>();
    (*vdb_data).reader_2na = r2na;
    if r2na.is_null() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_NO_MEM_FOR_VDBDATA);
        return;
    }

    let n = if (*vdb_data).refSet.is_null() { VDBSRC_CACHE_ITER_BUF_SIZE } else { 1 };
    let p2na_ptr = libc::calloc(n, size_of::<Packed2naRead>()).cast::<Packed2naRead>();
    if p2na_ptr.is_null() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_NO_MEM_FOR_VDBDATA);
        return;
    }
    (*r2na).buffer = p2na_ptr;
    (*r2na).chunked_buf = null_mut();

    // Have read id always start from 0 for now
    if (*vdb_data).refSet.is_null() {
        (*r2na).reader = VdbBlastRunSetMake2naReader((*vdb_data).runSet, &mut status, 0);
        if status != eVdbBlastNoErr {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_2NA_ERROR);
            return;
        }
    } else {
        (*r2na).reader = VdbBlastReferenceSetMake2naReader((*vdb_data).refSet, &mut status, 0);
        if status != eVdbBlastNoErr {
            vdbsrc_reset_reader_2na(vdb_data);
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_2NA_ERROR);
            return;
        }
        let buf_size = s_get_chunked_seq_buffer_size() as u32;
        let buf = libc::calloc(buf_size.wrapping_add(1) as usize, 1).cast::<u8>();
        if buf.is_null() {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
            return;
        }
        (*r2na).chunked_buf = buf;
        (*r2na).chunked_buf_size = buf_size.wrapping_add(1);
    }
    (*r2na).max_index = 0;
    (*r2na).current_index = 0;
}

/// Set up the reader for 4na data
pub unsafe fn vdbsrc_init4na_reader(vdb_data: *mut TVDBData, vdb_err_msg: *mut TVDBErrMsg) {
    let mut status = 0;
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!(*vdb_data).runSet.is_null());

    vdbsrc_reset_reader_4na(vdb_data);
    (*vdb_data).reader_4na = if (*vdb_data).refSet.is_null() {
        VdbBlastRunSetMake4naReader((*vdb_data).runSet, &mut status)
    } else {
        VdbBlastReferenceSetMake4naReader((*vdb_data).refSet, &mut status)
    };
    if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_4NA_ERROR);
    }
}

/// Load 2na seqs to the buffer
pub unsafe fn vdbsrc_load2na_seq_to_buffer(vdb_data: *mut TVDBData, vdb_err_msg: *mut TVDBErrMsg) -> i16 {
    let mut status = eVdbBlastNoErr;
    let r2na = (*vdb_data).reader_2na;
    debug_assert!(!r2na.is_null());
    let ratio = COMPRESSION_RATIO as u64;

    if (*vdb_data).refSet.is_null() {
        (*r2na).max_index = VdbBlast2naReaderData((*r2na).reader, &mut status, (*r2na).buffer, VDBSRC_CACHE_ITER_BUF_SIZE as u32);
    }

    if !(*vdb_data).refSet.is_null() || status == eVdbBlastChunkedSequence {
        let mut chunk_seq_id = 0u64;
        (*r2na).max_index = 0;
        let mut seq_length = VdbBlast2naReaderRead((*r2na).reader, &mut status, &mut chunk_seq_id, (*r2na).chunked_buf, ((*r2na).chunked_buf_size.wrapping_sub(1)) as usize);
        if (*r2na).chunked_buf_size.wrapping_sub(1).wrapping_mul(4) as u64 == seq_length {
            let t_len = VdbBlastReferenceSetGetReadLength((*vdb_data).refSet, chunk_seq_id, &mut status);
            if t_len > seq_length {
                (*r2na).chunked_buf_size = ((t_len + ratio) / ratio + 1) as u32;
                (*r2na).chunked_buf = libc::realloc((*r2na).chunked_buf.cast(), (*r2na).chunked_buf_size as usize).cast();
                if (*r2na).chunked_buf.is_null() {
                    (*r2na).chunked_buf_size = 0;
                    vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
                    return BLAST_SEQSRC_ERROR as i16;
                }
                let left_over_len = VdbBlast2naReaderRead(
                    (*r2na).reader, &mut status, &mut chunk_seq_id, (*r2na).chunked_buf.add((seq_length / 4) as usize), ((t_len - seq_length + ratio) / ratio) as usize,
                );
                debug_assert!(left_over_len + seq_length == t_len);
                seq_length = t_len;
            }
        }
        // Discard circular repeat for now
        if status == eVdbBlastCircularSequence {
            let t_sz = (seq_length + ratio) / ratio + 1;
            let mut t_seq_id = 0u64;
            let t_seq_length;
            if t_sz * 2 <= (*r2na).chunked_buf_size as u64 {
                t_seq_length = VdbBlast2naReaderRead((*r2na).reader, &mut status, &mut t_seq_id, (*r2na).chunked_buf.add(t_sz as usize), (t_sz - 1) as usize);
            } else {
                let t_buf = libc::malloc(t_sz as usize).cast::<u8>();
                if t_buf.is_null() {
                    vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
                    return BLAST_SEQSRC_ERROR as i16;
                }
                t_seq_length = VdbBlast2naReaderRead((*r2na).reader, &mut status, &mut t_seq_id, t_buf, (t_sz - 1) as usize);
                libc::free(t_buf.cast());
            }
            if status != eVdbBlastNoErr {
                vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_2NA_COPY_ERROR);
                return BLAST_SEQSRC_ERROR as i16;
            }
            debug_assert!(t_seq_id == chunk_seq_id);
            debug_assert!(t_seq_length == seq_length);
        }
        if seq_length == 0 {
            if status == eVdbBlastNoErr {
                return BLAST_SEQSRC_EOF as i16;
            }
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_2NA_COPY_ERROR);
            return BLAST_SEQSRC_ERROR as i16;
        }
        (*r2na).max_index = 1;
        *(*r2na).buffer = Packed2naRead {
            read_id: chunk_seq_id & !REF_SEQ_ID_MASK,
            starting_byte: (*r2na).chunked_buf.cast::<c_void>(),
            offset_to_first_bit: 0,
            length_in_bases: seq_length as u32,
        };
    } else if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_2NA_CACHE_ERROR);
        return BLAST_SEQSRC_ERROR as i16;
    }

    if (*r2na).max_index == 0 {
        return BLAST_SEQSRC_EOF as i16;
    }
    (*r2na).current_index = 0;
    BLAST_SEQSRC_SUCCESS as i16
}

/// Make a (shallow) copy of the data object, for another thread.
pub unsafe fn vdbsrc_copy_data(vdb_data: *mut TVDBData, vdb_err_msg: *mut TVDBErrMsg) -> *mut TVDBData {
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!vdb_err_msg.is_null());
    if (*vdb_data).isInitialized == FALSE {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_UNINIT_VDB_DATA_ERROR);
        return null_mut();
    }
    let vdb_data_new = vdbsrc_new_data(vdb_err_msg);
    if !vdb_data_new.is_null() {
        (*vdb_data_new).hdlMgr = (*vdb_data).hdlMgr;
        if (*vdb_data_new).hdlMgr.is_null() {
            vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
            vdbsrc_free_data(vdb_data_new);
            return null_mut();
        }
        (*vdb_data_new).runSet = VdbBlastRunSetAddRef((*vdb_data).runSet);
        if (*vdb_data_new).runSet.is_null() {
            vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
            vdbsrc_free_data(vdb_data_new);
            return null_mut();
        }
        if !(*vdb_data).refSet.is_null() {
            (*vdb_data_new).refSet = VdbBlastReferenceSetAddRef((*vdb_data).refSet);
            if (*vdb_data_new).refSet.is_null() {
                vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
                vdbsrc_free_data(vdb_data_new);
                return null_mut();
            }
        }

        // Don't copy readers
        (*vdb_data_new).reader_2na = null_mut();
        (*vdb_data_new).reader_4na = null_mut();

        // copy misc data
        (*vdb_data_new).numRuns = (*vdb_data).numRuns;
        (*vdb_data_new).numSeqs = (*vdb_data).numSeqs;
        (*vdb_data_new).names = libc::strdup((*vdb_data).names);

        // Copy partial fetching info
        let range_list = (*vdb_data).range_list;
        if !range_list.is_null() && (*range_list).num_ranges > 0 {
            vdbsrc_fill_partial_fetching_list(vdb_data_new, (*range_list).num_ranges);
            core::ptr::copy_nonoverlapping((*range_list).ranges, (*(*vdb_data_new).range_list).ranges, 2 * (*range_list).num_ranges as usize);
            (*(*vdb_data_new).range_list).oid = (*range_list).oid;
        }

        // complete success
        (*vdb_data_new).isInitialized = TRUE;
    } else {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_NO_MEM_FOR_VDBDATA);
    }
    vdb_data_new
}

/// Whether the runs are of proteins
pub unsafe fn vdbsrc_get_is_protein(vdb_data: *mut TVDBData) -> bool {
    debug_assert!(!vdb_data.is_null());
    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return false;
    }
    VdbBlastRunSetIsProtein((*vdb_data).runSet)
}

/// Get the OID for a given read name
pub unsafe fn vdbsrc_get_oid_from_read_name(vdb_data: *mut TVDBData, name_run: *const c_char, oid: *mut i32) -> Boolean {
    let mut read_id = 0u64;
    let name_length = libc::strlen(name_run);
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!name_run.is_null());

    if (*vdb_data).isInitialized == FALSE || (*vdb_data).runSet.is_null() {
        return FALSE;
    }
    *oid = 0;
    if name_length == 0 {
        return FALSE;
    }
    let status;
    if (*vdb_data).refSet.is_null() {
        status = VdbBlastRunSetGetReadId((*vdb_data).runSet, name_run, name_length, &mut read_id);
    } else {
        status = VdbBlastReferenceSetGetReadId((*vdb_data).refSet, name_run, name_length, &mut read_id);
        read_id &= !REF_SEQ_ID_MASK;
    }
    if status != eVdbBlastNoErr {
        return FALSE;
    }
    if read_id > i32::MAX as u64 {
        return FALSE;
    }
    *oid = read_id as i32;
    TRUE
}

/// The manager of the library, of which there is one. The original has no lock around it.
struct SManager(*mut VdbBlastMgr);
unsafe impl Send for SManager {}
static vm_singleton: Mutex<SManager> = Mutex::new(SManager(null_mut()));

unsafe fn s_vdb_manager(status: *mut u32, is_get: bool) -> *mut VdbBlastMgr {
    let mut vm = vm_singleton.lock().unwrap_or_else(|e| e.into_inner());
    *status = eVdbBlastNoErr;
    if is_get {
        if vm.0.is_null() {
            vm.0 = VdbBlastInit(status);
            if *status != eVdbBlastNoErr {
                return null_mut();
            }
        }
    } else if vm.0.is_null() {
        *status = eVdbBlastErr;
    } else {
        VdbBlastMgrRelease(vm.0);
        vm.0 = null_mut();
    }
    vm.0
}

/// Get pointer to initialized VDB manager
pub unsafe fn vdbsrc_get_vdb_manager(status: *mut u32) -> *mut VdbBlastMgr {
    s_vdb_manager(status, true)
}

/// Release the VDB manager
pub unsafe fn vdbsrc_release_vdb_manager() {
    let mut status = 0;
    s_vdb_manager(&mut status, false);
}

/// 1 if the run has aligned reads, 0 if not, -1 for an error
pub unsafe fn vdbsrc_is_csra(run: *const c_char) -> i32 {
    let mut status = 0;
    let mgr = s_vdb_manager(&mut status, true);
    if mgr.is_null() || status != 0 {
        return -1;
    }
    VdbBlastMgrIsCSraRun(mgr, run) as i32
}

/// Initialize the data object for the reference sequences of the runs
pub unsafe fn vdbsrc_init_csra_data(vdb_data: *mut TVDBData, vdb_args: *mut TVDBNewArgs, vdb_err_msg: *mut TVDBErrMsg, get_stats: Boolean) {
    debug_assert!((*vdb_args).numRuns > 0);
    // Init vdb mgr
    (*vdb_args).status = 0;
    vdbsrc_init_data(vdb_data, vdb_args, vdb_err_msg, FALSE);
    if (*vdb_data).isInitialized != TRUE {
        (*vdb_args).status = -1i32 as u32;
        return;
    }
    vdbsrc_make_csra_seq_src_from_sra_seq_src(vdb_data, vdb_err_msg, get_stats);
    if (*vdb_data).isInitialized != TRUE {
        (*vdb_args).status = -1i32 as u32;
    }
}

/// Convert an object for the reads into one for the reference sequences
pub unsafe fn vdbsrc_make_csra_seq_src_from_sra_seq_src(vdb_data: *mut TVDBData, vdb_err_msg: *mut TVDBErrMsg, get_stats: Boolean) {
    let mut status = eVdbBlastNoErr;
    debug_assert!(!vdb_data.is_null());
    debug_assert!(!vdb_err_msg.is_null());
    if (*vdb_data).isInitialized != TRUE {
        vdbsrc_init_error_msg(vdb_err_msg, -1i32 as u32, eVDBSRC_REFSET_LOAD_ERROR);
        return;
    }
    (*vdb_data).isInitialized = FALSE;

    vdbsrc_reset_reader_2na(vdb_data);
    vdbsrc_reset_reader_4na(vdb_data);

    // Init RefSet
    (*vdb_data).refSet = VdbBlastRunSetMakeReferenceSet((*vdb_data).runSet, &mut status);
    if status != eVdbBlastNoErr || (*vdb_data).refSet.is_null() {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_REFSET_LOAD_ERROR);
        return;
    }

    if get_stats != FALSE {
        (*vdb_data).numSeqs = VdbBlastReferenceSetGetNumSequences((*vdb_data).refSet, &mut status);
        if status != eVdbBlastNoErr || (*vdb_data).numSeqs == 0 {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_REFSET_LOAD_ERROR);
            return;
        }
    }

    // complete success
    if (*vdb_err_msg).isError == FALSE {
        (*vdb_data).isInitialized = TRUE;
    }
}
