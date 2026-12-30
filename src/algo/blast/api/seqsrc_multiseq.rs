//! algo/blast/api/seqsrc_multiseq: BlastSeqSrc for subjects given as a vector of Seq-locs.
use super::blast_objmgr_tools::setup_subjects;
use super::sseqloc::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::eNa_strand_both;
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// Contains information about all sequences in a set.
struct CMultiSeqInfo {
    /// Are these sequences protein or nucleotide?
    m_ibIsProt: bool,
    /// Vector of sequence blocks
    m_ivSeqBlkVec: Vec<*mut BLAST_SequenceBlk>,
    /// Length of the longest sequence in this set
    m_iMaxLength: AtomicU32,
    /// Average length of sequences in this set
    m_iAvgLength: AtomicU32,
    /// Total length of sequences in this set
    m_iTotalLength: i64,
}

/// Sets up subjects, for translated ones with both strands; their own strand goes to `subject_strand`.
/// The original has this code here and in seqsrc_query_factory.cpp.
pub(super) unsafe fn s_setup_subjects(seq_vector: &Arc<TSeqLocVector>, program: EBlastProgramType, seqblk_vec: &mut Vec<*mut BLAST_SequenceBlk>, max_length: &mut u32) -> Result<(), CException> {
    // Fix subject location for tblast[nx].
    if blast_subject_is_translated(program) == 0 {
        return setup_subjects(seq_vector.clone(), program, seqblk_vec, max_length);
    }
    let mut temp_slv = TSeqLocVector::new();
    let mut strand_v = Vec::new();
    for iter in seq_vector.iter() {
        strand_v.push(iter.seqloc.get_strand()? as i16);
        let mut sl = (*iter.seqloc).clone();
        sl.set_strand(eNa_strand_both);
        temp_slv.push(SSeqLoc::with_mask(Arc::new(sl), iter.scope.clone(), iter.mask(), true));
    }
    setup_subjects(Arc::new(temp_slv), program, seqblk_vec, max_length)?;
    for (blk, strand) in seqblk_vec.iter().zip(strand_v) {
        (**blk).subject_strand = strand;
    }
    Ok(())
}

impl CMultiSeqInfo {
    unsafe fn new(seq_vector: &Arc<TSeqLocVector>, program: EBlastProgramType, dbscan_mode: bool) -> Result<Self, CException> {
        let mut r = CMultiSeqInfo { m_ibIsProt: blast_subject_is_protein(program) != 0, m_ivSeqBlkVec: vec![], m_iMaxLength: AtomicU32::new(0), m_iAvgLength: AtomicU32::new(0), m_iTotalLength: 0 };
        s_setup_subjects(seq_vector, program, &mut r.m_ivSeqBlkVec, r.m_iMaxLength.get_mut())?;

        if dbscan_mode {
            r.m_iTotalLength = r.m_ivSeqBlkVec.iter().map(|iter| (**iter).length as i64).sum();
        }
        Ok(r)
    }

    fn get_num_seqs(&self) -> u32 {
        self.m_ivSeqBlkVec.len() as u32
    }

    fn get_seq_blk(&self, index: i32) -> *mut BLAST_SequenceBlk {
        self.m_ivSeqBlkVec[index as usize]
    }
}

impl Drop for CMultiSeqInfo {
    fn drop(&mut self) {
        for itr in &mut self.m_ivSeqBlkVec {
            *itr = unsafe { blast_sequence_blk_free(*itr) };
        }
    }
}

/// `CRef<CMultiSeqInfo>`, empty if there was an error
type THandle = Option<Arc<CMultiSeqInfo>>;

unsafe fn s_seq_info<'a>(multiseq_handle: *mut c_void) -> &'a CMultiSeqInfo {
    (*multiseq_handle.cast::<THandle>()).as_deref().unwrap()
}

/// Retrieves the length of the longest sequence in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_multi_seq_get_max_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    let seq_info = s_seq_info(multiseq_handle);
    let mut retval = seq_info.m_iMaxLength.load(Relaxed) as i32;
    if retval > 0 {
        return retval;
    }
    retval = 0;
    for blk in &seq_info.m_ivSeqBlkVec {
        retval = retval.max((**blk).length);
    }
    seq_info.m_iMaxLength.store(retval as u32, Relaxed);
    retval
}

/// Retrieves the length of the shortest sequence in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_multi_seq_get_min_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    let mut retval = i32::MAX;
    for blk in &s_seq_info(multiseq_handle).m_ivSeqBlkVec {
        retval = retval.min((**blk).length);
    }
    retval.max(BLAST_SEQSRC_MINLENGTH)
}

/// Retrieves the average length of the sequences in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_multi_seq_get_avg_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    let seq_info = s_seq_info(multiseq_handle);
    let avg_length = seq_info.m_iAvgLength.load(Relaxed);
    if avg_length > 0 {
        return avg_length as i32;
    }
    let num_seqs = seq_info.get_num_seqs();
    if num_seqs == 0 {
        return 0;
    }
    let total_length: i64 = seq_info.m_ivSeqBlkVec.iter().map(|blk| (**blk).length as i64).sum();
    let avg_length = (total_length / num_seqs as i64) as u32;
    seq_info.m_iAvgLength.store(avg_length, Relaxed);
    avg_length as i32
}

/// Retrieves the number of sequences in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_multi_seq_get_num_seqs(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seq_info(multiseq_handle).get_num_seqs() as i32
}

/// Returns zero as this implementation does not support alternative statistics.
unsafe extern "C-unwind" fn s_multi_seq_get_num_seqs_stats(_: *mut c_void, _: *mut c_void) -> i32 {
    0
}

/// Returns 0 as the total length, indicating that this is NOT a database, unless in database scanning mode.
unsafe extern "C-unwind" fn s_multi_seq_get_tot_len(multiseq_handle: *mut c_void, _: *mut c_void) -> i64 {
    s_seq_info(multiseq_handle).m_iTotalLength
}

/// Returns 0 as the total statistical length, as this implementation does not use alternative statistics.
unsafe extern "C-unwind" fn s_multi_seq_get_tot_len_stats(_: *mut c_void, _: *mut c_void) -> i64 {
    0
}

/// Always returns an empty string.
unsafe extern "C-unwind" fn s_multi_seq_get_name(_: *mut c_void, _: *mut c_void) -> *const c_char {
    c"".as_ptr()
}

/// Answers whether this object is for protein or nucleotide sequences.
unsafe extern "C-unwind" fn s_multi_seq_get_is_prot(multiseq_handle: *mut c_void, _: *mut c_void) -> Boolean {
    s_seq_info(multiseq_handle).m_ibIsProt as Boolean
}

/// Copies a sequence block, and puts the sequence where the encoding has it.
pub(super) unsafe fn s_copy_seq_blk(args: *mut BlastSeqSrcGetSeqArg, seq_blk: *mut BLAST_SequenceBlk, index: i32) {
    blast_sequence_blk_copy(&raw mut (*args).seq, seq_blk);
    let seq = (*args).seq;
    // If this is a nucleotide sequence, and it is the traceback stage, we need the uncompressed buffer,
    // stored in the 'sequence_start' pointer. That buffer has an extra sentinel byte for blastn, but no
    // sentinel byte for translated programs.
    if (*args).encoding == eBlastEncodingNucleotide {
        (*seq).sequence = (*seq).sequence_start.add(1);
    } else if (*args).encoding == eBlastEncodingNcbi4na {
        (*seq).sequence = (*seq).sequence_start;
    }

    // these are not applicable to encode subject masks, instead seq_ranges should be utilized
    debug_assert!((*seq).lcase_mask.is_null());
    debug_assert!((*seq).lcase_mask_allocated == 0);

    (*seq).oid = index;
}

/// Retrieves the sequence for a given index, in a given encoding.
unsafe extern "C-unwind" fn s_multi_seq_get_sequence(multiseq_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
    let seq_info = s_seq_info(multiseq_handle);
    if seq_info.get_num_seqs() == 0 || args.is_null() {
        return BLAST_SEQSRC_ERROR as i16;
    }

    let index = (*args).oid;
    if index >= seq_info.get_num_seqs() as i32 {
        return BLAST_SEQSRC_EOF as i16;
    }
    s_copy_seq_blk(args, seq_info.get_seq_blk(index), index);
    BLAST_SEQSRC_SUCCESS as i16
}

/// Deallocates the uncompressed sequence buffer if necessary.
pub(super) unsafe extern "C-unwind" fn s_multi_seq_release_sequence(_: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) {
    debug_assert!(!args.is_null());
    if (*(*args).seq).sequence_start_allocated != 0 {
        sfree!((*(*args).seq).sequence_start);
    }
}

/// Retrieve length of a given sequence.
unsafe extern "C-unwind" fn s_multi_seq_get_seq_len(multiseq_handle: *mut c_void, args: *mut c_void) -> i32 {
    debug_assert!(!args.is_null());
    let index = *args.cast::<i32>();
    (*s_seq_info(multiseq_handle).get_seq_blk(index)).length
}

/// Mirrors the database iteration interface. Next chunk of indices retrieval is really just a check
/// that current index has not reached the end.
pub(super) unsafe fn s_get_next_chunk(num_seqs: u32, itr: *mut BlastSeqSrcIterator) -> i16 {
    debug_assert!(!itr.is_null());
    if (*itr).current_pos == u32::MAX {
        (*itr).current_pos = 0;
    }
    if (*itr).current_pos >= num_seqs {
        return BLAST_SEQSRC_EOF as i16;
    }
    BLAST_SEQSRC_SUCCESS as i16
}

/// Resets the internal bookmark iterator (N/A in this case)
pub(super) unsafe extern "C-unwind" fn s_multi_seq_reset_chunk_iter(_: *mut c_void) {}

/// Gets the next sequence index, given a BlastSeqSrc pointer.
unsafe extern "C-unwind" fn s_multi_seq_iterator_next(multiseq_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    s_iterator_next(s_seq_info(multiseq_handle).get_num_seqs(), itr)
}

pub(super) unsafe fn s_iterator_next(num_seqs: u32, itr: *mut BlastSeqSrcIterator) -> i32 {
    let status = s_get_next_chunk(num_seqs, itr) as i32;
    if status == BLAST_SEQSRC_EOF {
        return status;
    }
    let retval = (*itr).current_pos as i32;
    (*itr).current_pos += 1;
    retval
}

/// Encapsulates the arguments needed to initialize multi-sequence source.
struct SMultiSeqSrcNewArgs {
    /// Vector of sequences
    seq_vector: Arc<TSeqLocVector>,
    /// BLAST program
    program: EBlastProgramType,
    /// Database mode (not pairwise)
    dbscan_mode: bool,
}

/// Multi sequence source destructor: frees its internal data structure
unsafe extern "C-unwind" fn s_multi_seq_src_free(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if !seq_src.is_null() {
        drop(Box::from_raw(_blast_seq_src_impl_get_data_structure(seq_src).cast::<THandle>()));
    }
    null_mut()
}

/// Multi-sequence sequence source copier: creates a new reference to the CMultiSeqInfo object.
unsafe extern "C-unwind" fn s_multi_seq_src_copy(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if seq_src.is_null() {
        return null_mut();
    }
    let seq_info2: THandle = (*_blast_seq_src_impl_get_data_structure(seq_src).cast::<THandle>()).clone();
    _blast_seq_src_impl_set_data_structure(seq_src, Box::into_raw(Box::new(seq_info2)).cast());
    seq_src
}

/// `strdup(s.c_str())`
pub(super) fn s_strdup(s: &string) -> *mut c_char {
    let len = s.iter().position(|c| *c == 0).unwrap_or(s.len());
    unsafe {
        let r = libc::malloc(len + 1).cast::<u8>();
        core::ptr::copy_nonoverlapping(s.as_ptr(), r, len);
        *r.add(len) = 0;
        r.cast()
    }
}

/// Multi-sequence source constructor
unsafe extern "C-unwind" fn s_multi_seq_src_new(retval: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
    debug_assert!(!retval.is_null());
    debug_assert!(!args.is_null());

    let seqsrc_args = &*args.cast::<SMultiSeqSrcNewArgs>();
    let seq_info: THandle = match CMultiSeqInfo::new(&seqsrc_args.seq_vector, seqsrc_args.program, seqsrc_args.dbscan_mode) {
        Ok(info) => Some(Arc::new(info)),
        Err(e) => {
            _blast_seq_src_impl_set_init_error_str(retval, s_strdup(&e.what()));
            None
        }
    };

    // Initialize the BlastSeqSrc structure fields with user-defined function pointers and seq_info
    _blast_seq_src_impl_set_delete_fn_ptr(retval, Some(s_multi_seq_src_free));
    _blast_seq_src_impl_set_copy_fn_ptr(retval, Some(s_multi_seq_src_copy));
    _blast_seq_src_impl_set_data_structure(retval, Box::into_raw(Box::new(seq_info)).cast());
    _blast_seq_src_impl_set_get_num_seqs(retval, Some(s_multi_seq_get_num_seqs));
    _blast_seq_src_impl_set_get_num_seqs_stats(retval, Some(s_multi_seq_get_num_seqs_stats));
    _blast_seq_src_impl_set_get_max_seq_len(retval, Some(s_multi_seq_get_max_length));
    _blast_seq_src_impl_set_get_min_seq_len(retval, Some(s_multi_seq_get_min_length));
    _blast_seq_src_impl_set_get_avg_seq_len(retval, Some(s_multi_seq_get_avg_length));
    _blast_seq_src_impl_set_get_tot_len(retval, Some(s_multi_seq_get_tot_len));
    _blast_seq_src_impl_set_get_tot_len_stats(retval, Some(s_multi_seq_get_tot_len_stats));
    _blast_seq_src_impl_set_get_name(retval, Some(s_multi_seq_get_name));
    _blast_seq_src_impl_set_get_is_prot(retval, Some(s_multi_seq_get_is_prot));
    _blast_seq_src_impl_set_get_sequence(retval, Some(s_multi_seq_get_sequence));
    _blast_seq_src_impl_set_get_seq_len(retval, Some(s_multi_seq_get_seq_len));
    _blast_seq_src_impl_set_iter_next(retval, Some(s_multi_seq_iterator_next));
    _blast_seq_src_impl_set_reset_chunk_iterator(retval, Some(s_multi_seq_reset_chunk_iter));
    _blast_seq_src_impl_set_release_sequence(retval, Some(s_multi_seq_release_sequence));
    retval
}

/// Initialize the sequence source structure from a TSeqLocVector.
pub fn multi_seq_blast_seq_src_init(seq_vector: Arc<TSeqLocVector>, program: EBlastProgramType, dbscan_mode: bool) -> *mut BlastSeqSrc {
    let mut args = SMultiSeqSrcNewArgs { seq_vector, program, dbscan_mode };
    let bssn_info = BlastSeqSrcNewInfo { constructor: Some(s_multi_seq_src_new), ctor_argument: (&raw mut args).cast() };
    unsafe { blast_seq_src_new(&bssn_info) }
}
