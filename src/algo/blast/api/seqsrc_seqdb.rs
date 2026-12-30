//! algo/blast/api/seqsrc_seqdb: BlastSeqSrc for a BLAST database.
//!
//! The original's exceptions pass through the C core up to the caller of the search. Here such an
//! exception is kept for the thread and the search ends as at the end of the database; callers of the
//! core then get it from `take_seq_src_exception`.
use super::seqsrc_multiseq::s_strdup;
use super::uniform_search::s_unsupported_masking;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::eMalloc;
use core::ffi::{c_char, c_void};
use core::ptr::{null, null_mut};
use std::cell::RefCell;
use std::ffi::CString;
use std::sync::Arc;

thread_local! {
    static EXCEPTION: RefCell<Option<CException>> = const { RefCell::new(None) };
}

/// The first exception that a sequence source had in this thread since the last call.
pub fn take_seq_src_exception() -> Result<(), CException> {
    EXCEPTION.take().map_or(Ok(()), Err)
}

/// Keeps an exception for `take_seq_src_exception`, if there isn't one already.
pub fn set_seq_src_exception(e: CException) {
    EXCEPTION.with_borrow_mut(|x| {
        x.get_or_insert(e);
    });
}

/// Whether an exception waits for `take_seq_src_exception` in this thread.
pub fn has_seq_src_exception() -> bool {
    EXCEPTION.with_borrow(Option::is_some)
}

fn s_catch<T>(r: Result<T, CException>, error: T) -> T {
    r.unwrap_or_else(|e| {
        set_seq_src_exception(e);
        error
    })
}

/// Encapsulates the information that this sequence source needs
struct SSeqDB_SeqSrc_Data {
    /// BLAST database object, which is missing after an error only.
    seqdb: Option<Arc<CSeqDB>>,
    /// The filtering algorithm ID to use
    mask_algo_id: i32,
    mask_type: ESubjectMaskingType,
    /// whether the sequence being processed is a copy
    copied: bool,
    /// Is this a protein database?
    isProtein: bool,
    /// Ranges of the sequence to mask
    seq_ranges: TSequenceRanges,
    /// Memory of the name that `s_SeqDbGetName` returns
    name: CString,
}
type TSeqDBData = SSeqDB_SeqSrc_Data;

impl SSeqDB_SeqSrc_Data {
    fn new(seqdb: Option<Arc<CSeqDB>>, mask_algo_id: i32, mask_type: ESubjectMaskingType, isProtein: bool) -> Self {
        SSeqDB_SeqSrc_Data { seqdb, mask_algo_id, mask_type, copied: false, isProtein, seq_ranges: TSequenceRanges::new(), name: CString::default() }
    }

    /// Make a copy of this object, sharing the same SeqDB object.
    fn clone(&self) -> Self {
        Self::new(self.seqdb.clone(), self.mask_algo_id, self.mask_type, self.isProtein)
    }
}

unsafe fn s_seqdb<'a>(seqdb_handle: *mut c_void) -> &'a CSeqDB {
    (*seqdb_handle.cast::<TSeqDBData>()).seqdb.as_deref().unwrap()
}

/// Retrieves the length of the longest sequence in the BlastSeqSrc.
unsafe extern "C" fn s_seq_db_get_max_length(seqdb_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seqdb(seqdb_handle).get_max_length()
}

/// Retrieves the length of the shortest sequence in the BlastSeqSrc.
unsafe extern "C" fn s_seq_db_get_min_length(seqdb_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seqdb(seqdb_handle).get_min_length()
}

/// Sets the number of threads for MT mode
unsafe extern "C" fn s_seq_db_set_number_of_threads(seqdb_handle: *mut c_void, n: i32) {
    s_catch(s_seqdb(seqdb_handle).set_number_of_threads(n, false), ());
}

/// Retrieves the number of sequences in the BlastSeqSrc.
unsafe extern "C" fn s_seq_db_get_num_seqs(seqdb_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seqdb(seqdb_handle).get_num_seqs()
}

/// Retrieves the number of sequences for statistical purposes, zero if there is no such number.
unsafe extern "C" fn s_seq_db_get_num_seqs_stats(seqdb_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seqdb(seqdb_handle).get_num_seqs_stats()
}

/// Retrieves the total length of all sequences in the BlastSeqSrc.
unsafe extern "C" fn s_seq_db_get_tot_len(seqdb_handle: *mut c_void, _: *mut c_void) -> i64 {
    s_seqdb(seqdb_handle).get_total_length() as i64
}

/// Retrieves the total length for statistical purposes, zero if there is no such length.
unsafe extern "C" fn s_seq_db_get_tot_len_stats(seqdb_handle: *mut c_void, _: *mut c_void) -> i64 {
    s_seqdb(seqdb_handle).get_total_length_stats() as i64
}

/// Retrieves the average length of sequences in the BlastSeqSrc.
unsafe extern "C" fn s_seq_db_get_avg_length(seqdb_handle: *mut c_void, ignoreme: *mut c_void) -> i32 {
    let total_length = s_seq_db_get_tot_len(seqdb_handle, ignoreme);
    let num_seqs = s_seq_db_get_num_seqs(seqdb_handle, ignoreme).max(1);
    (total_length / num_seqs as i64) as i32
}

/// Retrieves the name of the BLAST database.
unsafe extern "C" fn s_seq_db_get_name(seqdb_handle: *mut c_void, _: *mut c_void) -> *const c_char {
    let datap = &mut *seqdb_handle.cast::<TSeqDBData>();
    if datap.name.is_empty() {
        datap.name = CString::new(s_seqdb(seqdb_handle).get_db_name_list().as_slice()).unwrap_or_default();
    }
    datap.name.as_ptr()
}

/// Checks if a sequence source is protein or nucleotide.
unsafe extern "C" fn s_seq_db_get_is_prot(seqdb_handle: *mut c_void, _: *mut c_void) -> Boolean {
    (*seqdb_handle.cast::<TSeqDBData>()).isProtein as Boolean
}

/// Determine if partial fetching should be enabled
unsafe extern "C" fn s_seq_db_get_supports_partial_fetching(seqdb_handle: *mut c_void, _: *mut c_void) -> Boolean {
    if (*seqdb_handle.cast::<TSeqDBData>()).isProtein {
        return FALSE;
    }

    // If longest sequence is below this we quit
    const kMaxLengthCutoff: i32 = 5000;
    let seqdb = s_seqdb(seqdb_handle);
    if seqdb.get_max_length() < kMaxLengthCutoff {
        return FALSE;
    }

    // If average length is below this amount we quit
    const kAvgLengthCutoff: i32 = 2048;
    let total_length = seqdb.get_total_length() as i64;
    let num_seqs = seqdb.get_num_seqs().max(1);
    if ((total_length / num_seqs as i64) as i32) < kAvgLengthCutoff {
        return FALSE;
    }
    TRUE
}

/// Set sequence ranges for partial fetching
unsafe extern "C" fn s_seq_db_set_ranges(seqdb_handle: *mut c_void, args: *mut BlastSeqSrcSetRangesArg) {
    if seqdb_handle.is_null() || args.is_null() {
        return;
    }
    let args = &*args;
    let range = |i: usize| (*args.ranges.add(i * 2), *args.ranges.add(i * 2 + 1));
    let ranges = (0..args.num_ranges.max(0) as usize).map(range).collect();
    s_catch(s_seqdb(seqdb_handle).set_offset_ranges(args.oid, &ranges, false, false), ());
}

/// Retrieves the sequence meeting the criteria defined by its second argument.
unsafe extern "C" fn s_seq_db_get_sequence(seqdb_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
    if seqdb_handle.is_null() || args.is_null() {
        return BLAST_SEQSRC_ERROR as i16;
    }
    s_catch(x_seq_db_get_sequence(&mut *seqdb_handle.cast(), &mut *args), BLAST_SEQSRC_ERROR) as i16
}

unsafe fn x_seq_db_get_sequence(datap: &mut TSeqDBData, args: &mut BlastSeqSrcGetSeqArg) -> Result<i32, CException> {
    let seqdb = datap.seqdb.as_deref().unwrap();
    let oid = args.oid;

    // If we are asked to check for OID exclusion, and if the database has a GI list, then we check
    // whether all the seqids have been removed by filtering. If so, we return an error. The preliminary
    // search will not check for OID exclusion.
    if args.check_oid_exclusion != 0 && !seqdb.get_id_set().blank() && seqdb.get_seq_ids(oid)?.is_empty() {
        return Ok(BLAST_SEQSRC_EXCLUDED);
    }

    if datap.mask_type != eNoSubjMasking {
        debug_assert!(datap.mask_algo_id != -1);
        seqdb.get_mask_data(oid, datap.mask_algo_id, &mut datap.seq_ranges)?;
    }

    datap.copied = args.encoding == eBlastEncodingNucleotide
        || args.encoding == eBlastEncodingNcbi4na
        || (datap.mask_type == eHardSubjMasking && !datap.seq_ranges.empty() && args.check_oid_exclusion != 0);

    let has_sentinel_byte = args.encoding == eBlastEncodingNucleotide;

    // free buffers if necessary
    if !args.seq.is_null() {
        blast_sequence_blk_clean(args.seq);
    }

    // This occurs if the pre-selection of partial sequence in the traceback stage was too small to
    // perform re-evaluation of statistics. Only occurs for nucleotide sequences.
    if args.reset_ranges != 0 && !datap.isProtein {
        args.ranges = blast_seq_src_set_ranges_arg_free(args.ranges);
    }

    let mut buf: *const u8 = null();
    let len;
    if datap.copied {
        let mut copy: *mut u8 = null_mut();
        let masks = if datap.mask_type == eHardSubjMasking { Some(&mut datap.seq_ranges) } else { None };
        if datap.isProtein || args.ranges.is_null() {
            len = seqdb.get_ambig_seq_alloc(oid, &mut copy, has_sentinel_byte as i32, eMalloc, masks)?;
        } else {
            let mut partial_ranges = TSequenceRanges::new();
            for i in 0..(*args.ranges).num_ranges.max(0) as usize {
                partial_ranges.push_back(TOffsetPair { first: *(*args.ranges).ranges.add(i * 2) as u32, second: *(*args.ranges).ranges.add(i * 2 + 1) as u32 });
            }
            len = seqdb.get_ambig_partial_seq(oid, &mut copy, has_sentinel_byte as i32, eMalloc, &mut partial_ranges, masks)?;
        }
        buf = copy;
    } else {
        len = seqdb.get_sequence(oid, &mut buf)?;
    }

    if len <= 0 {
        return Ok(BLAST_SEQSRC_ERROR);
    }

    blast_set_up_seq_blk_new(buf, len, &mut args.seq, datap.copied as Boolean);
    let seq = &mut *args.seq;
    // If there is no sentinel byte, and buffer is allocated, i.e. this is the traceback stage of a
    // translated search, set "sequence" to the same position as "sequence_start".
    if datap.copied && !has_sentinel_byte {
        seq.sequence = seq.sequence_start;
    }

    // For preliminary stage, even though sequence buffer is not allocated, we set
    // sequence_allocated to TRUE, so that it is released.
    if !datap.copied {
        seq.sequence_allocated = TRUE;
    }

    seq.oid = oid;

    if datap.mask_type != eNoSubjMasking {
        // By the time seq_ranges is used, it has a padding element at both ends.
        if blast_seq_blk_set_seq_ranges(seq, datap.seq_ranges.get_data().cast(), datap.seq_ranges.size() as u32 + 1, FALSE, datap.mask_type) != 0 {
            return Ok(BLAST_SEQSRC_ERROR);
        }
    }

    Ok(BLAST_SEQSRC_SUCCESS)
}

/// Returns the memory allocated for the sequence buffer to the CSeqDB interface.
unsafe extern "C" fn s_seq_db_release_sequence(seqdb_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) {
    let datap = &*seqdb_handle.cast::<TSeqDBData>();
    let args = &mut *args;
    debug_assert!(!args.seq.is_null());
    let seq = &mut *args.seq;

    if seq.sequence_start_allocated != 0 {
        if datap.copied {
            sfree!(seq.sequence_start);
        }
        seq.sequence_start_allocated = FALSE;
        seq.sequence_start = null_mut();
    }
    if seq.sequence_allocated != 0 {
        if datap.copied {
            sfree!(seq.sequence);
        } else {
            let mut buffer = seq.sequence.cast_const();
            s_seqdb(seqdb_handle).ret_sequence(&mut buffer);
        }
        seq.sequence_allocated = FALSE;
        seq.sequence = null_mut();
    }

    if !args.ranges.is_null() {
        args.ranges = blast_seq_src_set_ranges_arg_free(args.ranges);
    }
}

/// Retrieve length of a given database sequence.
unsafe extern "C" fn s_seq_db_get_seq_len(seqdb_handle: *mut c_void, args: *mut c_void) -> i32 {
    if seqdb_handle.is_null() || args.is_null() {
        return BLAST_SEQSRC_ERROR;
    }
    s_catch(s_seqdb(seqdb_handle).get_seq_length(*args.cast()), BLAST_SEQSRC_ERROR)
}

/// Assigns next chunk of the database to the sequence source iterator.
unsafe fn s_seq_db_get_next_chunk(seqdb_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    if seqdb_handle.is_null() || itr.is_null() {
        return BLAST_SEQSRC_ERROR;
    }

    let seqdb = s_seqdb(seqdb_handle);
    let itr = &mut *itr;
    let mut oid_list = vec![];

    loop {
        let [begin, end] = &mut itr.oid_range;
        let chunk_type = match seqdb.get_next_oid_chunk(begin, end, itr.chunk_sz as i32, &mut oid_list, None) {
            Ok(x) => x,
            Err(e) => return s_catch(Err(e), BLAST_SEQSRC_EOF),
        };

        if itr.oid_range[1] <= itr.oid_range[0] {
            return BLAST_SEQSRC_EOF;
        }

        if chunk_type == EOidListType::eOidRange {
            itr.itr_type = eOidRange;
            itr.current_pos = itr.oid_range[0] as u32;
            return BLAST_SEQSRC_SUCCESS;
        }

        let new_sz = oid_list.len() as u32;
        itr.itr_type = eOidList;
        // An empty list: the next chunk (the original calls itself).
        if new_sz > 0 {
            itr.current_pos = 0;
            if itr.chunk_sz < new_sz {
                sfree!(itr.oid_list);
                itr.oid_list = libc::malloc(new_sz as usize * size_of::<i32>()).cast();
            }
            itr.chunk_sz = new_sz;
            core::ptr::copy_nonoverlapping(oid_list.as_ptr(), itr.oid_list, new_sz as usize);
            return BLAST_SEQSRC_SUCCESS;
        }
    }
}

/// Finds the next not searched ordinal id in the iterator over BLAST database.
unsafe extern "C" fn s_seq_db_iterator_next(seqdb_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    debug_assert!(!seqdb_handle.is_null());
    debug_assert!(!itr.is_null());

    if EXCEPTION.with_borrow(|e| e.is_some()) {
        return BLAST_SEQSRC_EOF;
    }

    // If internal iterator is uninitialized/invalid, retrieve the next chunk from the BlastSeqSrc
    if (*itr).current_pos == u32::MAX {
        let status = s_seq_db_get_next_chunk(seqdb_handle, itr);
        if status == BLAST_SEQSRC_ERROR || status == BLAST_SEQSRC_EOF {
            return status;
        }
    }

    let itr = &mut *itr;
    let (retval, last_pos);
    if itr.itr_type == eOidRange {
        retval = itr.current_pos as i32;
        last_pos = itr.oid_range[1] as u32;
    } else if itr.itr_type == eOidList {
        retval = *itr.oid_list.add(itr.current_pos as usize);
        last_pos = itr.chunk_sz;
    } else {
        eprintln!("Invalid iterator type: {}", itr.itr_type);
        std::process::abort();
    }

    itr.current_pos += 1;
    if itr.current_pos >= last_pos {
        itr.current_pos = u32::MAX; // invalidate internal iteration
    }

    retval
}

/// Resets CSeqDB's internal chunk bookmark
unsafe extern "C" fn s_seq_db_reset_chunk_iterator(seqdb_handle: *mut c_void) {
    let seqdb = s_seqdb(seqdb_handle);
    seqdb.reset_internal_chunk_bookmark();
    seqdb.flush_offset_range_cache();
}

/// Encapsulates the arguments needed to initialize CSeqDB.
struct CSeqDbSrcNewArgs {
    /// Database name
    m_DbName: string,
    /// Is this database protein?
    m_IsProtein: bool,
    /// Ordinal id of the first sequence to search
    m_FirstDbSeq: u32,
    /// Ordinal id of the last sequence to search
    m_FinalDbSeq: u32,
    /// filtering algorithm ID to use when retrieving sequence data
    m_MaskAlgoId: i32,
    /// type of masking to use when retrieving sequence data
    m_MaskType: ESubjectMaskingType,
}

/// SeqDb sequence source destructor: frees its internal data structure
unsafe extern "C" fn s_seq_db_src_free(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if !seq_src.is_null() {
        drop(Box::from_raw(_blast_seq_src_impl_get_data_structure(seq_src).cast::<TSeqDBData>()));
    }
    null_mut()
}

/// SeqDb sequence source copier: creates a new reference to the CSeqDB object.
unsafe extern "C" fn s_seq_db_src_copy(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if seq_src.is_null() {
        return null_mut();
    }
    let datap = &*_blast_seq_src_impl_get_data_structure(seq_src).cast::<TSeqDBData>();
    _blast_seq_src_impl_set_data_structure(seq_src, Box::into_raw(Box::new(datap.clone())).cast());
    seq_src
}

/// Initialize the function pointers of the sequence source with the functions of this file.
unsafe fn s_init_new_seq_db_src(retval: *mut BlastSeqSrc, datap: TSeqDBData) {
    debug_assert!(!retval.is_null());
    _blast_seq_src_impl_set_delete_fn_ptr(retval, Some(s_seq_db_src_free));
    _blast_seq_src_impl_set_copy_fn_ptr(retval, Some(s_seq_db_src_copy));
    _blast_seq_src_impl_set_data_structure(retval, Box::into_raw(Box::new(datap)).cast());
    _blast_seq_src_impl_set_get_num_seqs(retval, Some(s_seq_db_get_num_seqs));
    _blast_seq_src_impl_set_get_num_seqs_stats(retval, Some(s_seq_db_get_num_seqs_stats));
    _blast_seq_src_impl_set_get_max_seq_len(retval, Some(s_seq_db_get_max_length));
    _blast_seq_src_impl_set_get_min_seq_len(retval, Some(s_seq_db_get_min_length));
    _blast_seq_src_impl_set_get_avg_seq_len(retval, Some(s_seq_db_get_avg_length));
    _blast_seq_src_impl_set_get_tot_len(retval, Some(s_seq_db_get_tot_len));
    _blast_seq_src_impl_set_get_tot_len_stats(retval, Some(s_seq_db_get_tot_len_stats));
    _blast_seq_src_impl_set_get_name(retval, Some(s_seq_db_get_name));
    _blast_seq_src_impl_set_get_is_prot(retval, Some(s_seq_db_get_is_prot));
    _blast_seq_src_impl_set_get_supports_partial_fetching(retval, Some(s_seq_db_get_supports_partial_fetching));
    _blast_seq_src_impl_set_set_seq_range(retval, Some(s_seq_db_set_ranges));
    _blast_seq_src_impl_set_get_sequence(retval, Some(s_seq_db_get_sequence));
    _blast_seq_src_impl_set_get_seq_len(retval, Some(s_seq_db_get_seq_len));
    _blast_seq_src_impl_set_iter_next(retval, Some(s_seq_db_iterator_next));
    _blast_seq_src_impl_set_reset_chunk_iterator(retval, Some(s_seq_db_reset_chunk_iterator));
    _blast_seq_src_impl_set_release_sequence(retval, Some(s_seq_db_release_sequence));
    _blast_seq_src_impl_set_set_number_of_threads(retval, Some(s_seq_db_set_number_of_threads));
}

/// Populates a BlastSeqSrc, creating a new reference to the already existing SeqDB object.
unsafe extern "C" fn s_seq_db_src_shared_new(retval: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
    debug_assert!(!retval.is_null());
    debug_assert!(!args.is_null());
    s_init_new_seq_db_src(retval, (*args.cast::<TSeqDBData>()).clone());
    retval
}

/// SeqDb sequence source constructor
unsafe extern "C" fn s_seq_db_src_new(retval: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
    debug_assert!(!retval.is_null());
    debug_assert!(!args.is_null());
    let seqdb_args = &*args.cast::<CSeqDbSrcNewArgs>();
    let is_protein = seqdb_args.m_IsProtein;
    let mut datap = TSeqDBData::new(None, seqdb_args.m_MaskAlgoId, seqdb_args.m_MaskType, is_protein);

    let open = |datap: &mut TSeqDBData| -> Result<(), CException> {
        let seqdb = Arc::new(CSeqDB::new(&seqdb_args.m_DbName, if is_protein { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?);
        seqdb.set_iteration_range(seqdb_args.m_FirstDbSeq as i32, seqdb_args.m_FinalDbSeq as i32);
        datap.seqdb = Some(seqdb.clone());

        // Validate that the masking algorithm is supported
        if datap.mask_algo_id > 0 {
            let mut supported_algorithms = vec![];
            seqdb.get_available_mask_algorithms(&mut supported_algorithms)?;
            if !supported_algorithms.contains(&datap.mask_algo_id) {
                return Err(CException::new(file!(), line!(), "runtime_error", 0, s_unsupported_masking(datap.mask_algo_id, is_protein, &seqdb_args.m_DbName)));
            }
        }
        Ok(())
    };
    if let Err(e) = open(&mut datap) {
        // `ReportThis(eDPF_ErrCodeExplanation)` has the message only.
        _blast_seq_src_impl_set_init_error_str(retval, s_strdup(e.get_msg()));
    }

    // Initialize the BlastSeqSrc structure fields with user-defined function pointers and seqdb
    s_init_new_seq_db_src(retval, datap);
    retval
}

/// Initialize the sequence source structure from a database name.
pub fn seq_db_blast_seq_src_init_name(dbname: &string, is_prot: bool, first_seq: u32, last_seq: u32, mask_algo_id: i32, mask_type: ESubjectMaskingType) -> *mut BlastSeqSrc {
    let mut seqdb_args = CSeqDbSrcNewArgs { m_DbName: dbname.clone(), m_IsProtein: is_prot, m_FirstDbSeq: first_seq, m_FinalDbSeq: last_seq, m_MaskAlgoId: mask_algo_id, m_MaskType: mask_type };
    let bssn_info = BlastSeqSrcNewInfo { constructor: Some(s_seq_db_src_new), ctor_argument: (&raw mut seqdb_args).cast() };
    unsafe { blast_seq_src_new(&bssn_info) }
}

/// Initialize the sequence source structure from an open database.
pub fn seq_db_blast_seq_src_init(seqdb: Arc<CSeqDB>, mask_algo_id: i32, mask_type: ESubjectMaskingType) -> Result<*mut BlastSeqSrc, CException> {
    let is_protein = seqdb.get_sequence_type()? == ESeqType::eProtein;
    let mut data = TSeqDBData::new(Some(seqdb), mask_algo_id, mask_type, is_protein);
    let bssn_info = BlastSeqSrcNewInfo { constructor: Some(s_seq_db_src_shared_new), ctor_argument: (&raw mut data).cast() };
    Ok(unsafe { blast_seq_src_new(&bssn_info) })
}
