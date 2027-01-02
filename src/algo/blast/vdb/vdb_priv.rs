//! Port of `src/algo/blast/vdb/vdb_priv.h` and `vdb_priv.c` (NCBI BLAST+ 2.17.0): the data of a sequence source of SRA runs.
use super::common_priv::*;
use super::error_priv::*;
use super::vdb_blast::*;
use super::vdbsequtil::*;
use crate::algo::blast::core::blast_def::COMPRESSION_RATIO;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::c_array::{CArray, CText, array_ptr};
use core::ffi::{CStr, c_char, c_void};
use core::ptr::null_mut;
use ncbi_toolkit::corelib::string;
use std::ffi::CString;
use std::sync::Mutex;

/// Structure to support 2na data. For the 2na reader of the library, which can only go forward.
pub struct TVDB2naICReader {
    pub reader: Option<Handle<VdbBlast2naReader>>,
    pub buffer: Vec<Packed2naRead>,
    pub max_index: u32,
    pub current_index: u32,
    /// for chunked seq
    pub chunked_buf: Option<CArray<u8>>,
    pub chunked_buf_size: u32,
}

impl TVDB2naICReader {
    fn reader(&self) -> *mut VdbBlast2naReader {
        self.reader.as_ref().map_or(null_mut(), Handle::get)
    }
}

/// Structure to hold partial fetching ranges
#[derive(Clone)]
pub struct TVDBPartialFetchingRanges {
    pub oid: i32,
    /// Begin and end of each
    pub ranges: Vec<i32>,
}

/// Structure providing top-level VDB data access. (The readers come first, as the original frees them first.)
pub struct TVDBData {
    /// 2na iteration
    pub reader_2na: Option<TVDB2naICReader>,
    /// 4na reads
    pub reader_4na: Option<Handle<VdbBlast4naReader>>,
    /// Partial fetching ranges
    pub range_list: Option<TVDBPartialFetchingRanges>,
    /// List of database names (accessions) opened
    pub names: Option<CText>,
    /// The set of VDB runs
    pub runSet: Option<Handle<VdbBlastRunSet>>,
    /// The set of reference sequences, for a source of these
    pub refSet: Option<Handle<VdbBlastReferenceSet>>,
    /// VDB Manager handle.
    pub hdlMgr: *mut VdbBlastMgr,
    /// Number of open Runs.
    pub numRuns: u32,
    /// Total number of sequences
    pub numSeqs: u64,
    /// True if the object is initialized.
    pub isInitialized: bool,
}

// SAFETY: as in the original a thread gets a copy with references of its own to the objects of the library, which counts them for all threads
unsafe impl Send for TVDBData {}

/// Structure containing arguments needed to create a new source.
pub struct TVDBNewArgs<'a> {
    /// Array of VDB run accessions to open.
    pub vdbRunAccessions: &'a [CString],
    /// Protein or nucleotide
    pub isProtein: bool,
    /// Array of flags for each run, set if it can't be opened
    pub isRunExcluded: &'a mut [bool],
    /// Error status: 0 for success, or the number of excluded runs
    pub status: u32,
    pub isCSRA: bool,
    pub includeFilteredReads: bool,
}

pub const VDB_REF_SEQ_MAX_SIZE: i32 = 1000000000;
pub const VDB_2NA_CHUNK_BUF_SIZE: i32 = VDB_REF_SEQ_MAX_SIZE / COMPRESSION_RATIO as i32 + 1;
pub const VDB_4NA_CHUNK_BUF_SIZE: usize = VDB_REF_SEQ_MAX_SIZE as usize;
pub const REF_SEQ_ID_MASK: u64 = 0x8000000000000000;

/// Get the maximum sequence length.
pub fn vdbsrc_get_max_seq_len(vdb_data: &TVDBData) -> u64 {
    match (&vdb_data.runSet, &vdb_data.refSet) {
        (Some(run_set), None) if vdb_data.isInitialized => unsafe { VdbBlastRunSetGetMaxSeqLen(run_set.get()) },
        (Some(_), Some(_)) if vdb_data.isInitialized => 10000,
        _ => 0,
    }
}

/// Get the average sequence length.
pub fn vdbsrc_get_avg_seq_len(vdb_data: &TVDBData) -> u64 {
    match (&vdb_data.runSet, &vdb_data.refSet) {
        (Some(run_set), None) if vdb_data.isInitialized => unsafe { VdbBlastRunSetGetAvgSeqLen(run_set.get()) },
        (Some(_), Some(_)) if vdb_data.isInitialized => 200,
        _ => 0,
    }
}

/// Get the total sequence length.
pub fn vdbsrc_get_tot_seq_len(vdb_data: &TVDBData) -> u64 {
    let mut status = eVdbBlastNoErr;
    match (&vdb_data.runSet, &vdb_data.refSet) {
        (Some(run_set), None) if vdb_data.isInitialized => unsafe {
            let len = VdbBlastRunSetGetTotalLength(run_set.get(), &mut status);
            if status == eVdbBlastTooExpensive { VdbBlastRunSetGetTotalLengthApprox(run_set.get()) } else { len }
        },
        (Some(_), Some(ref_set)) if vdb_data.isInitialized => unsafe { VdbBlastReferenceSetGetTotalLength(ref_set.get(), &mut status) },
        _ => 0,
    }
}

/// Get sequence length from oid
pub fn vdbsrc_get_seq_len(vdb_data: &mut TVDBData, oid: u64) -> u64 {
    if !vdb_data.isInitialized || vdb_data.runSet.is_none() {
        return 0;
    }
    let Some(ref_set) = &vdb_data.refSet else {
        let mut err_msg = kEmptyErrorMsg;
        return vdbsrc_get4na_sequence_as_string(vdb_data, oid, &mut err_msg).map_or(0, |seq| seq.len() as u64);
    };
    let mut status = eVdbBlastNoErr;
    let len = unsafe { VdbBlastReferenceSetGetReadLength(ref_set.get(), oid | REF_SEQ_ID_MASK, &mut status) };
    if status != eVdbBlastNoErr && status != eVdbBlastCircularSequence {
        return 0;
    }
    len
}

/// An empty data object.
pub fn vdbsrc_new_data() -> Box<TVDBData> {
    Box::new(TVDBData {
        reader_2na: None,
        reader_4na: None,
        range_list: None,
        names: None,
        runSet: None,
        refSet: None,
        hdlMgr: null_mut(),
        numRuns: 0,
        numSeqs: 0,
        isInitialized: false,
    })
}

/// Initialize the data object, opening the runs.
pub fn vdbsrc_init_data(vdb_data: &mut TVDBData, vdb_args: &mut TVDBNewArgs, vdb_err_msg: &mut TVDBErrMsg, get_stats: bool) {
    let mut status = eVdbBlastNoErr;
    debug_assert!(!vdb_args.vdbRunAccessions.is_empty());

    // Init vdb mgr
    vdb_args.status = 0;
    vdb_data.hdlMgr = vdbsrc_get_vdb_manager(&mut status);
    if status != eVdbBlastNoErr || vdb_data.hdlMgr.is_null() {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_MGR_LOAD_ERROR);
        vdb_args.status = -1i32 as u32;
        return;
    }

    // Init RunSet
    vdb_data.runSet = unsafe { Handle::new(VdbBlastMgrMakeRunSet(vdb_data.hdlMgr, &mut status, VDBSRC_MIN_READ_LENGTH, vdb_args.isProtein)) };
    let run_set = match &vdb_data.runSet {
        Some(run_set) if status == eVdbBlastNoErr => run_set.get(),
        _ => {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_RUNSET_LOAD_ERROR);
            vdb_args.status = -1i32 as u32;
            return;
        }
    };

    vdb_data.numRuns = 0;
    for (run_accession, is_excluded) in vdb_args.vdbRunAccessions.iter().zip(&mut *vdb_args.isRunExcluded) {
        status = unsafe { VdbBlastRunSetAddRun(run_set, run_accession.as_ptr()) };
        *is_excluded = status != eVdbBlastNoErr;
        if *is_excluded {
            vdb_args.status += 1;
        } else {
            vdb_data.numRuns += 1;
        }
    }

    if vdb_data.numRuns == 0 {
        vdb_args.status = -1i32 as u32;
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_ADD_RUNS_ERROR);
        return;
    }

    status = unsafe { VdbBlastRunSetIgnoreReadFilter(run_set, vdb_args.includeFilteredReads) };

    {
        let mut tmp = [0 as c_char; 1];
        let mut tmp_s = 0;
        // First try to get buffer size
        let buf_sz = unsafe { VdbBlastRunSetGetName(run_set, &mut tmp_s, tmp.as_mut_ptr(), 1) } + 1;
        let mut names = vec![0u8; buf_sz];
        let final_sz = unsafe { VdbBlastRunSetGetName(run_set, &mut status, names.as_mut_ptr().cast(), buf_sz) };
        if status != eVdbBlastNoErr {
            vdb_args.status = -1i32 as u32;
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_GET_RUNSET_NAME_ERROR);
        }
        debug_assert!(final_sz < buf_sz);
        vdb_data.names = CStr::from_bytes_until_nul(&names).ok().map(CText::from);
    }

    if get_stats {
        vdb_data.numSeqs = unsafe { VdbBlastRunSetGetNumSequences(run_set, &mut status) };
        if status == eVdbBlastTooExpensive {
            vdb_data.numSeqs = unsafe { VdbBlastRunSetGetNumSequencesApprox(run_set) };
        } else if status != eVdbBlastNoErr {
            vdb_args.status = -1i32 as u32;
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_GET_RUNSET_NUM_SEQ_ERROR);
        }
        // the original also tests for a negative number, which an unsigned one can't be
    }

    // complete success
    if !vdb_err_msg.isError {
        vdb_data.isInitialized = true;
    }
}

/// Release both readers
pub fn vdbsrc_reset_reader(vdb_data: &mut TVDBData) {
    vdb_data.reader_2na = None;
    vdb_data.reader_4na = None;
}

/// Get the read name for a given OID. `None` if it doesn't fit in a buffer of this size.
pub fn vdbsrc_get_read_name_for_oid(vdb_data: &TVDBData, oid: i32, buf_size: usize) -> Option<string> {
    let read_id = oid as i64 as u64;
    let mut name = vec![0u8; buf_size];
    let name_buffer = name.as_mut_ptr().cast::<c_char>();
    // Safety: the last byte of the buffer stays 0
    let actual_size = unsafe {
        match (&vdb_data.runSet, &vdb_data.refSet) {
            (_, Some(ref_set)) => VdbBlastReferenceSetGetReadName(ref_set.get(), read_id | REF_SEQ_ID_MASK, name_buffer, buf_size - 1),
            (Some(run_set), None) => VdbBlastRunSetGetReadName(run_set.get(), read_id, name_buffer, buf_size - 1),
            (None, None) => unreachable!("only for data with runs"),
        }
    };
    if actual_size >= buf_size - 1 {
        return None;
    }
    CStr::from_bytes_until_nul(&name).ok().map(|name| name.to_bytes().to_vec())
}

/// `strtoul()` of the environment variable, if it isn't 0
fn s_get_chunked_seq_buffer_size() -> u64 {
    if let Some(buf_size) = std::env::var_os("VDB_2NA_BUFFER_SIZE") {
        let text = buf_size.as_encoded_bytes();
        let text = &text[text.iter().take_while(|c| matches!(c, b' ' | b'\t'..=b'\r')).count()..];
        let (negative, digits) = match text {
            [sign @ (b'+' | b'-'), digits @ ..] => (*sign == b'-', digits),
            _ => (false, text),
        };
        let sz = digits.iter().take_while(|c| c.is_ascii_digit()).try_fold(0u64, |n, c| n.checked_mul(10)?.checked_add((c - b'0') as u64));
        let sz = sz.map_or(u64::MAX, |n| if negative { n.wrapping_neg() } else { n });
        if sz > 0 {
            return sz;
        }
    }
    VDB_2NA_CHUNK_BUF_SIZE as u64
}

/// Set up the reader for 2na data
pub fn vdbsrc_init2na_reader(vdb_data: &mut TVDBData, vdb_err_msg: &mut TVDBErrMsg) {
    let mut status = 0;
    vdb_data.reader_2na = None;
    let run_set = vdb_data.runSet.as_ref().expect("only for data with runs").get();

    let n = if vdb_data.refSet.is_none() { VDBSRC_CACHE_ITER_BUF_SIZE } else { 1 };
    let empty = Packed2naRead { read_id: 0, starting_byte: null_mut(), offset_to_first_bit: 0, length_in_bases: 0 };
    let r2na = vdb_data.reader_2na.insert(TVDB2naICReader {
        reader: None,
        buffer: vec![empty; n],
        max_index: 0,
        current_index: 0,
        chunked_buf: None,
        chunked_buf_size: 0,
    });

    // Have read id always start from 0 for now
    if let Some(ref_set) = &vdb_data.refSet {
        r2na.reader = unsafe { Handle::new(VdbBlastReferenceSetMake2naReader(ref_set.get(), &mut status, 0)) };
        if status != eVdbBlastNoErr {
            vdb_data.reader_2na = None;
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_2NA_ERROR);
            return;
        }
        let buf_size = (s_get_chunked_seq_buffer_size() as u32).wrapping_add(1);
        r2na.chunked_buf = CArray::zeroed(buf_size as usize);
        if r2na.chunked_buf.is_none() {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
            return;
        }
        r2na.chunked_buf_size = buf_size;
    } else {
        r2na.reader = unsafe { Handle::new(VdbBlastRunSetMake2naReader(run_set, &mut status, 0)) };
        if status != eVdbBlastNoErr {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_2NA_ERROR);
        }
    }
}

/// Set up the reader for 4na data
pub fn vdbsrc_init4na_reader(vdb_data: &mut TVDBData, vdb_err_msg: &mut TVDBErrMsg) {
    let mut status = 0;
    vdb_data.reader_4na = None;
    let run_set = vdb_data.runSet.as_ref().expect("only for data with runs").get();
    vdb_data.reader_4na = unsafe {
        Handle::new(match &vdb_data.refSet {
            None => VdbBlastRunSetMake4naReader(run_set, &mut status),
            Some(ref_set) => VdbBlastReferenceSetMake4naReader(ref_set.get(), &mut status),
        })
    };
    if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READER_4NA_ERROR);
    }
}

/// Load 2na seqs to the buffer
pub fn vdbsrc_load2na_seq_to_buffer(vdb_data: &mut TVDBData, vdb_err_msg: &mut TVDBErrMsg) -> i16 {
    let mut status = eVdbBlastNoErr;
    let r2na = vdb_data.reader_2na.as_mut().expect("the caller has set up the reader");
    let ref_set = vdb_data.refSet.as_ref().map_or(null_mut(), Handle::get);
    let ratio = COMPRESSION_RATIO as u64;

    if ref_set.is_null() {
        // Safety: the buffer has this size
        r2na.max_index = unsafe { VdbBlast2naReaderData(r2na.reader(), &mut status, r2na.buffer.as_mut_ptr(), VDBSRC_CACHE_ITER_BUF_SIZE as u32) };
    }

    if !ref_set.is_null() || status == eVdbBlastChunkedSequence {
        let mut chunk_seq_id = 0u64;
        r2na.max_index = 0;
        let chunk_size = r2na.chunked_buf_size.wrapping_sub(1);
        let mut seq_length =
            unsafe { VdbBlast2naReaderRead(r2na.reader(), &mut status, &mut chunk_seq_id, array_ptr(&r2na.chunked_buf), chunk_size as usize) };
        if chunk_size.wrapping_mul(4) as u64 == seq_length {
            let t_len = unsafe { VdbBlastReferenceSetGetReadLength(ref_set, chunk_seq_id, &mut status) };
            if t_len > seq_length {
                // A larger buffer, with what was read
                let read = (seq_length / 4) as usize;
                let old = r2na.chunked_buf.take();
                r2na.chunked_buf_size = ((t_len + ratio) / ratio + 1) as u32;
                let Some(mut chunked_buf) = CArray::<u8>::zeroed(r2na.chunked_buf_size as usize) else {
                    r2na.chunked_buf_size = 0;
                    vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
                    return BLAST_SEQSRC_ERROR as i16;
                };
                if let Some(old) = old {
                    chunked_buf[..read].copy_from_slice(&old[..read]);
                }
                let rest = &mut chunked_buf[read..];
                let rest_size = ((t_len - seq_length + ratio) / ratio) as usize;
                debug_assert!(rest_size <= rest.len());
                let left_over_len = unsafe { VdbBlast2naReaderRead(r2na.reader(), &mut status, &mut chunk_seq_id, rest.as_mut_ptr(), rest_size) };
                debug_assert!(left_over_len + seq_length == t_len);
                r2na.chunked_buf = Some(chunked_buf);
                seq_length = t_len;
            }
        }
        // Discard circular repeat for now
        if status == eVdbBlastCircularSequence {
            let t_sz = (seq_length + ratio) / ratio + 1;
            let mut t_seq_id = 0u64;
            let mut t_buf = None;
            let t_ptr = if t_sz * 2 <= r2na.chunked_buf_size as u64 {
                // Safety: the buffer has twice the size
                unsafe { array_ptr(&r2na.chunked_buf).add(t_sz as usize) }
            } else {
                t_buf = CArray::<u8>::zeroed(t_sz as usize);
                if t_buf.is_none() {
                    vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
                    return BLAST_SEQSRC_ERROR as i16;
                }
                array_ptr(&t_buf)
            };
            let t_seq_length = unsafe { VdbBlast2naReaderRead(r2na.reader(), &mut status, &mut t_seq_id, t_ptr, (t_sz - 1) as usize) };
            drop(t_buf);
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
        r2na.max_index = 1;
        r2na.buffer[0] = Packed2naRead {
            read_id: chunk_seq_id & !REF_SEQ_ID_MASK,
            starting_byte: array_ptr(&r2na.chunked_buf).cast::<c_void>(),
            offset_to_first_bit: 0,
            length_in_bases: seq_length as u32,
        };
    } else if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_2NA_CACHE_ERROR);
        return BLAST_SEQSRC_ERROR as i16;
    }

    if r2na.max_index == 0 {
        return BLAST_SEQSRC_EOF as i16;
    }
    r2na.current_index = 0;
    BLAST_SEQSRC_SUCCESS as i16
}

/// Make a (shallow) copy of the data object, for another thread. Without the readers.
pub fn vdbsrc_copy_data(vdb_data: &TVDBData, vdb_err_msg: &mut TVDBErrMsg) -> Option<Box<TVDBData>> {
    if !vdb_data.isInitialized {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_UNINIT_VDB_DATA_ERROR);
        return None;
    }
    let mut vdb_data_new = vdbsrc_new_data();
    vdb_data_new.hdlMgr = vdb_data.hdlMgr;
    if vdb_data_new.hdlMgr.is_null() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
        return None;
    }
    vdb_data_new.runSet = vdb_data.runSet.as_ref().and_then(|run_set| unsafe { Handle::new(VdbBlastRunSetAddRef(run_set.get())) });
    if vdb_data_new.runSet.is_none() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
        return None;
    }
    if let Some(ref_set) = &vdb_data.refSet {
        vdb_data_new.refSet = unsafe { Handle::new(VdbBlastReferenceSetAddRef(ref_set.get())) };
        if vdb_data_new.refSet.is_none() {
            vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_MGR_LOAD_ERROR);
            return None;
        }
    }

    // copy misc data
    vdb_data_new.numRuns = vdb_data.numRuns;
    vdb_data_new.numSeqs = vdb_data.numSeqs;
    vdb_data_new.names = vdb_data.names.clone();

    // Copy partial fetching info
    vdb_data_new.range_list = vdb_data.range_list.clone();

    // complete success
    vdb_data_new.isInitialized = true;
    Some(vdb_data_new)
}

/// Whether the runs are of proteins
pub fn vdbsrc_get_is_protein(vdb_data: &TVDBData) -> bool {
    vdb_data.isInitialized && vdb_data.runSet.as_ref().is_some_and(|run_set| unsafe { VdbBlastRunSetIsProtein(run_set.get()) })
}

/// Get the OID for a given read name
pub fn vdbsrc_get_oid_from_read_name(vdb_data: &TVDBData, name_run: &CStr) -> Option<i32> {
    let mut read_id = 0u64;
    let name_length = name_run.count_bytes();
    if !vdb_data.isInitialized || name_length == 0 {
        return None;
    }
    let run_set = vdb_data.runSet.as_ref()?;
    let status;
    if let Some(ref_set) = &vdb_data.refSet {
        status = unsafe { VdbBlastReferenceSetGetReadId(ref_set.get(), name_run.as_ptr(), name_length, &mut read_id) };
        read_id &= !REF_SEQ_ID_MASK;
    } else {
        status = unsafe { VdbBlastRunSetGetReadId(run_set.get(), name_run.as_ptr(), name_length, &mut read_id) };
    }
    if status != eVdbBlastNoErr {
        return None;
    }
    i32::try_from(read_id).ok()
}

/// The manager of the library, of which there is one. The original has no lock around it.
struct SManager(*mut VdbBlastMgr);
unsafe impl Send for SManager {}
static vm_singleton: Mutex<SManager> = Mutex::new(SManager(null_mut()));

fn s_vdb_manager(status: &mut u32, is_get: bool) -> *mut VdbBlastMgr {
    let mut vm = vm_singleton.lock().unwrap_or_else(|e| e.into_inner());
    *status = eVdbBlastNoErr;
    if is_get {
        if vm.0.is_null() {
            vm.0 = unsafe { VdbBlastInit(status) };
            if *status != eVdbBlastNoErr {
                return null_mut();
            }
        }
    } else if vm.0.is_null() {
        *status = eVdbBlastErr;
    } else {
        unsafe { VdbBlastMgrRelease(vm.0) };
        vm.0 = null_mut();
    }
    vm.0
}

/// Get pointer to initialized VDB manager
pub fn vdbsrc_get_vdb_manager(status: &mut u32) -> *mut VdbBlastMgr {
    s_vdb_manager(status, true)
}

/// Release the VDB manager
pub fn vdbsrc_release_vdb_manager() {
    let mut status = 0;
    s_vdb_manager(&mut status, false);
}

/// 1 if the run has aligned reads, 0 if not, -1 for an error
pub fn vdbsrc_is_csra(run: &CStr) -> i32 {
    let mut status = 0;
    let mgr = s_vdb_manager(&mut status, true);
    if mgr.is_null() || status != 0 {
        return -1;
    }
    unsafe { VdbBlastMgrIsCSraRun(mgr, run.as_ptr()) as i32 }
}

/// Initialize the data object for the reference sequences of the runs
pub fn vdbsrc_init_csra_data(vdb_data: &mut TVDBData, vdb_args: &mut TVDBNewArgs, vdb_err_msg: &mut TVDBErrMsg, get_stats: bool) {
    // Init vdb mgr
    vdb_args.status = 0;
    vdbsrc_init_data(vdb_data, vdb_args, vdb_err_msg, false);
    if !vdb_data.isInitialized {
        vdb_args.status = -1i32 as u32;
        return;
    }
    vdbsrc_make_csra_seq_src_from_sra_seq_src(vdb_data, vdb_err_msg, get_stats);
    if !vdb_data.isInitialized {
        vdb_args.status = -1i32 as u32;
    }
}

/// Convert an object for the reads into one for the reference sequences
pub fn vdbsrc_make_csra_seq_src_from_sra_seq_src(vdb_data: &mut TVDBData, vdb_err_msg: &mut TVDBErrMsg, get_stats: bool) {
    let mut status = eVdbBlastNoErr;
    let run_set = match &vdb_data.runSet {
        Some(run_set) if vdb_data.isInitialized => run_set.get(),
        _ => {
            vdbsrc_init_error_msg(vdb_err_msg, -1i32 as u32, eVDBSRC_REFSET_LOAD_ERROR);
            return;
        }
    };
    vdb_data.isInitialized = false;

    vdbsrc_reset_reader(vdb_data);

    // Init RefSet
    vdb_data.refSet = unsafe { Handle::new(VdbBlastRunSetMakeReferenceSet(run_set, &mut status)) };
    let ref_set = match &vdb_data.refSet {
        Some(ref_set) if status == eVdbBlastNoErr => ref_set.get(),
        _ => {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_REFSET_LOAD_ERROR);
            return;
        }
    };

    if get_stats {
        vdb_data.numSeqs = unsafe { VdbBlastReferenceSetGetNumSequences(ref_set, &mut status) };
        if status != eVdbBlastNoErr || vdb_data.numSeqs == 0 {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_REFSET_LOAD_ERROR);
            return;
        }
    }

    // complete success
    if !vdb_err_msg.isError {
        vdb_data.isInitialized = true;
    }
}
