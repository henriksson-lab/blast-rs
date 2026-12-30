//! algo/blast/api/seqsrc_query_factory: BlastSeqSrc for subjects given by a query factory.
//!
//! Functions that are the same as in seqsrc_multiseq.cpp are used from there.
use super::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use super::blast_exception::CBlastException;
use super::blast_setup::*;
use super::query_data::IQueryFactory;
use super::seqsrc_multiseq::*;
use super::sseqloc::TSeqLocVector;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// Contains information about all sequences in a set.
struct CQueryFactoryInfo {
    /// Are these sequences protein or nucleotide?
    m_IsProt: bool,
    /// Vector of sequence blocks
    m_SeqBlkVector: Vec<*mut BLAST_SequenceBlk>,
    /// Length of the longest sequence in this set
    m_MaxLength: u32,
    /// Length of the shortest sequence in this set
    m_MinLength: u32,
    /// Average length of sequences in this set
    m_AvgLength: AtomicU32,
    /// Number of sequences
    m_NumSeqs: u32,
}

impl CQueryFactoryInfo {
    unsafe fn x_new(program: EBlastProgramType) -> Self {
        CQueryFactoryInfo { m_IsProt: blast_subject_is_protein(program) != 0, m_SeqBlkVector: vec![], m_MaxLength: 0, m_MinLength: 1, m_AvgLength: AtomicU32::new(0), m_NumSeqs: 0 }
    }

    /// Constructor from a query factory
    unsafe fn from_query_factory(query_factory: &dyn IQueryFactory, program: EBlastProgramType) -> Result<Self, CException> {
        let mut r = Self::x_new(program);
        let query_data = query_factory.make_remote_query_data()?;
        let bss = query_data.get_bioseq_set()?;
        let query_source = CBlastQuerySourceBioseqSet::from_set(&bss, r.m_IsProt)?;

        setup_subjects_omf(&query_source, program, &mut r.m_SeqBlkVector, &mut r.m_MaxLength)?;
        r.m_NumSeqs = query_source.size();
        debug_assert!(!r.m_SeqBlkVector.is_empty());
        Ok(r)
    }

    /// Constructor from subject sequences
    unsafe fn from_seq_locs(subj_seqs: &Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<Self, CException> {
        let mut r = Self::x_new(program);
        r.m_NumSeqs = subj_seqs.len() as u32;
        s_setup_subjects(subj_seqs, program, &mut r.m_SeqBlkVector, &mut r.m_MaxLength)?;
        debug_assert!(!r.m_SeqBlkVector.is_empty());
        Ok(r)
    }

    /// `None` where the original throws `out_of_range`
    fn get_seq_blk(&self, index: u32) -> Option<*mut BLAST_SequenceBlk> {
        if index >= self.m_NumSeqs { None } else { Some(self.m_SeqBlkVector[index as usize]) }
    }
}

impl Drop for CQueryFactoryInfo {
    fn drop(&mut self) {
        for itr in &mut self.m_SeqBlkVector {
            *itr = unsafe { blast_sequence_blk_free(*itr) };
        }
    }
}

type THandle = Option<Arc<CQueryFactoryInfo>>;

unsafe fn s_seq_info<'a>(multiseq_handle: *mut c_void) -> &'a CQueryFactoryInfo {
    (*multiseq_handle.cast::<THandle>()).as_deref().unwrap()
}

/// Retrieves the length of the longest sequence in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_query_factory_get_max_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seq_info(multiseq_handle).m_MaxLength as i32
}

/// Retrieves the length of the shortest sequence in the BlastSeqSrc; always 1.
unsafe extern "C-unwind" fn s_query_factory_get_min_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seq_info(multiseq_handle).m_MinLength as i32
}

/// Retrieves the average length of the sequences in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_query_factory_get_avg_length(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    let seq_info = s_seq_info(multiseq_handle);
    if seq_info.m_AvgLength.load(Relaxed) == 0 {
        let num_seqs = seq_info.m_NumSeqs;
        debug_assert!(num_seqs > 0);
        let total_length: i64 = seq_info.m_SeqBlkVector[..num_seqs as usize].iter().map(|blk| (**blk).length as i64).sum();
        seq_info.m_AvgLength.store((total_length / num_seqs as i64) as u32, Relaxed);
    }
    seq_info.m_AvgLength.load(Relaxed) as i32
}

/// Retrieves the number of sequences in the BlastSeqSrc.
unsafe extern "C-unwind" fn s_query_factory_get_num_seqs(multiseq_handle: *mut c_void, _: *mut c_void) -> i32 {
    s_seq_info(multiseq_handle).m_NumSeqs as i32
}

/// Returns 0 as this implementation does not use alternative statistics.
unsafe extern "C-unwind" fn s_query_factory_get_num_seqs_stats(_: *mut c_void, _: *mut c_void) -> i32 {
    0
}

/// Returns 0 as the total length, indicating that this is NOT a database!
unsafe extern "C-unwind" fn s_query_factory_get_tot_len(_: *mut c_void, _: *mut c_void) -> i64 {
    0
}

/// Returns 0 as the total statistical length, as this implementation does not use alternative statistics.
unsafe extern "C-unwind" fn s_query_factory_get_tot_len_stats(_: *mut c_void, _: *mut c_void) -> i64 {
    0
}

/// Always returns an empty string.
unsafe extern "C-unwind" fn s_query_factory_get_name(_: *mut c_void, _: *mut c_void) -> *const c_char {
    c"".as_ptr()
}

/// Answers whether this object is for protein or nucleotide sequences.
unsafe extern "C-unwind" fn s_query_factory_get_is_prot(multiseq_handle: *mut c_void, _: *mut c_void) -> Boolean {
    s_seq_info(multiseq_handle).m_IsProt as Boolean
}

/// Retrieves the sequence for a given index, in a given encoding.
unsafe extern "C-unwind" fn s_query_factory_get_sequence(multiseq_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
    let seq_info = s_seq_info(multiseq_handle);
    debug_assert!(!args.is_null());
    if seq_info.m_NumSeqs == 0 || args.is_null() {
        return BLAST_SEQSRC_ERROR as i16;
    }

    let Some(seq_blk) = seq_info.get_seq_blk((*args).oid as u32) else {
        return BLAST_SEQSRC_EOF as i16;
    };
    s_copy_seq_blk(args, seq_blk, (*args).oid);
    BLAST_SEQSRC_SUCCESS as i16
}

/// Retrieve length of a given sequence.
unsafe extern "C-unwind" fn s_query_factory_get_seq_len(multiseq_handle: *mut c_void, args: *mut c_void) -> i32 {
    debug_assert!(!args.is_null());
    let index = *args.cast::<i32>();
    (*s_seq_info(multiseq_handle).get_seq_blk(index as u32).unwrap()).length
}

/// Gets the next sequence index, given a BlastSeqSrc pointer.
unsafe extern "C-unwind" fn s_query_factory_iterator_next(multiseq_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    s_iterator_next(s_seq_info(multiseq_handle).m_NumSeqs, itr)
}

/// Encapsulates the arguments needed to initialize the sequence source.
struct SQueryFactorySrcNewArgs {
    /// The query factory
    query_factory: Option<Arc<dyn IQueryFactory>>,
    /// The subject sequences
    subj_seqs: Arc<TSeqLocVector>,
    /// BLAST program
    program: EBlastProgramType,
}

/// Query factory sequence source destructor
unsafe extern "C-unwind" fn s_query_factory_src_free(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if !seq_src.is_null() {
        drop(Box::from_raw(_blast_seq_src_impl_get_data_structure(seq_src).cast::<THandle>()));
    }
    null_mut()
}

/// Query factory sequence source copier: creates a new reference to the CQueryFactoryInfo object.
unsafe extern "C-unwind" fn s_query_factory_src_copy(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if seq_src.is_null() {
        return null_mut();
    }
    let seq_info2: THandle = (*_blast_seq_src_impl_get_data_structure(seq_src).cast::<THandle>()).clone();
    _blast_seq_src_impl_set_data_structure(seq_src, Box::into_raw(Box::new(seq_info2)).cast());
    seq_src
}

/// Query factory source constructor
unsafe extern "C-unwind" fn s_query_factory_src_new(retval: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
    debug_assert!(!retval.is_null());
    debug_assert!(!args.is_null());

    let seqsrc_args = &*args.cast::<SQueryFactorySrcNewArgs>();
    let info = match &seqsrc_args.query_factory {
        Some(query_factory) => CQueryFactoryInfo::from_query_factory(&**query_factory, seqsrc_args.program),
        None => CQueryFactoryInfo::from_seq_locs(&seqsrc_args.subj_seqs, seqsrc_args.program),
    };
    let seq_info: THandle = match info {
        Ok(info) => Some(Arc::new(info)),
        Err(e) => {
            _blast_seq_src_impl_set_init_error_str(retval, s_strdup(&e.what()));
            None
        }
    };

    // Initialize the BlastSeqSrc structure fields with user-defined function pointers and seq_info
    _blast_seq_src_impl_set_delete_fn_ptr(retval, Some(s_query_factory_src_free));
    _blast_seq_src_impl_set_copy_fn_ptr(retval, Some(s_query_factory_src_copy));
    _blast_seq_src_impl_set_data_structure(retval, Box::into_raw(Box::new(seq_info)).cast());
    _blast_seq_src_impl_set_get_num_seqs(retval, Some(s_query_factory_get_num_seqs));
    _blast_seq_src_impl_set_get_num_seqs_stats(retval, Some(s_query_factory_get_num_seqs_stats));
    _blast_seq_src_impl_set_get_max_seq_len(retval, Some(s_query_factory_get_max_length));
    _blast_seq_src_impl_set_get_min_seq_len(retval, Some(s_query_factory_get_min_length));
    _blast_seq_src_impl_set_get_avg_seq_len(retval, Some(s_query_factory_get_avg_length));
    _blast_seq_src_impl_set_get_tot_len(retval, Some(s_query_factory_get_tot_len));
    _blast_seq_src_impl_set_get_tot_len_stats(retval, Some(s_query_factory_get_tot_len_stats));
    _blast_seq_src_impl_set_get_name(retval, Some(s_query_factory_get_name));
    _blast_seq_src_impl_set_get_is_prot(retval, Some(s_query_factory_get_is_prot));
    _blast_seq_src_impl_set_get_sequence(retval, Some(s_query_factory_get_sequence));
    _blast_seq_src_impl_set_get_seq_len(retval, Some(s_query_factory_get_seq_len));
    _blast_seq_src_impl_set_iter_next(retval, Some(s_query_factory_iterator_next));
    _blast_seq_src_impl_set_reset_chunk_iterator(retval, Some(s_multi_seq_reset_chunk_iter));
    _blast_seq_src_impl_set_release_sequence(retval, Some(s_multi_seq_release_sequence));
    retval
}

fn s_query_factory_blast_seq_src_init(query_factory: Option<Arc<dyn IQueryFactory>>, subj_seqs: Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<*mut BlastSeqSrc, CException> {
    if query_factory.is_none() && subj_seqs.is_empty() {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Must provide either a query factory or subject sequences");
    }

    let mut args = SQueryFactorySrcNewArgs { query_factory, subj_seqs, program };
    let bssn_info = BlastSeqSrcNewInfo { constructor: Some(s_query_factory_src_new), ctor_argument: (&raw mut args).cast() };
    Ok(unsafe { blast_seq_src_new(&bssn_info) })
}

/// Initialize the sequence source structure from a query factory.
pub fn query_factory_blast_seq_src_init(query_factory: Option<Arc<dyn IQueryFactory>>, program: EBlastProgramType) -> Result<*mut BlastSeqSrc, CException> {
    s_query_factory_blast_seq_src_init(query_factory, Arc::default(), program)
}

/// Initialize the sequence source structure from subject sequences.
pub fn query_factory_blast_seq_src_init_seq_locs(subj_seqs: Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<*mut BlastSeqSrc, CException> {
    s_query_factory_blast_seq_src_init(None, subj_seqs, program)
}
