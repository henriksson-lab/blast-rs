//! Port of `include/algo/blast/core/blast_seqsrc.h` and `src/algo/blast/core/blast_seqsrc.c` (NCBI BLAST+ 2.17.0).

use ncbi_toolkit::c_compat::qsort_slice;
use core::ffi::c_char;
use crate::algo::blast::core::c_array::{CArray, CText};
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_encoding::EBlastEncoding;
use crate::algo::blast::core::blast_seqsrc_impl::{BlastSeqSrcImpl, BlastSeqSrcIterator, eOidList};
use crate::algo::blast::core::ncbi_std::{Boolean, MAX, MIN, UINT4_MAX};

// ===== include/algo/blast/core/blast_seqsrc.h =====

/// Minimal gap allowed in range list
pub const BLAST_SEQSRC_MINGAP: i32 = 1024;

/// Extension for each new range added
pub const BLAST_SEQSRC_OVERHANG: i32 = 1024;

/// Default minimal sequence length
pub const BLAST_SEQSRC_MINLENGTH: i32 = 10;

/// Structure used as the argument to function SetRanges
#[repr(C)]
#[derive(Clone)]
pub struct BlastSeqSrcSetRangesArg {
    /// Oid in BLAST database, index in an array of sequences, etc [in]
    pub oid: i32,
    /// initial allocation
    pub capacity: i32,
    /// Number of actual ranges contained
    pub num_ranges: i32,
    /// Ranges in sorted order [in]
    pub ranges: CArray<i32>,
}

/// Structure used as the second argument to functions satisfying the
/// GetSeqBlkFnPtr signature, associated with index-based
/// implementations of the BlastSeqSrc interface. Index-based implementations
/// include BLAST databases or an array/vector of sequences.
#[repr(C)]
#[derive(Default)]
pub struct BlastSeqSrcGetSeqArg {
    /// Oid in BLAST database, index in an array of sequences, etc [in]
    pub oid: i32,
    /// Encoding of sequence, i.e.: eBlastEncodingProtein,
    /// eBlastEncodingNucleotide, etc [in]
    pub encoding: EBlastEncoding,
    /// This option allows the BLAST engine to communicate with the BlastSeqSrc
    /// that the offset ranges for a given OID should be reset and the entire
    /// sequence data should be fetched. The motivation for this option is to
    /// exploit CSeqDB's performance feature that allows to retrieve only
    /// pre-selected portions of the sequence data for the traceback stage.
    /// BlastSeqSrc implementations that do not have this feature can safely
    /// ignore this field.
    /// By default, this should be set to FALSE. [in]
    pub reset_ranges: Boolean,
    /// Check whether an OID is excluded due to overlapping filtering.
    /// The disease is rare, and the test for it is somewhat expensive,
    /// so it is deferred to the traceback stage.
    /// TRUE to enable this test. [in]
    pub check_oid_exclusion: Boolean,
    /// Sequence to return, if NULL, it should allocated by GetSeqBlkFnPtr
    /// (using BlastSeqBlkNew or BlastSetUp_SeqBlkNew), else its contents are
    /// freed (using BlastSequenceBlkClean) and the structure is reused [out]
    pub seq: Option<Box<BLAST_SequenceBlk>>,
    pub ranges: Option<Box<BlastSeqSrcSetRangesArg>>,
}

/// Return values from BlastSeqSrcGetSequence
/// Sequence excluded due to filtering
pub const BLAST_SEQSRC_EXCLUDED: i32 = -3;

/// Error while retrieving sequence
pub const BLAST_SEQSRC_ERROR: i32 = -2;

/// No more sequences available
pub const BLAST_SEQSRC_EOF: i32 = -1;

/// Successful sequence retrieval
pub const BLAST_SEQSRC_SUCCESS: i32 = 0;

// ===== src/algo/blast/core/blast_seqsrc.c =====

/// Complete type definition of Blast Sequence Source ADT.
pub struct BlastSeqSrc {
    /// The functions of the implementation, with the sequence data. There are none after an error.
    pub implementation: Option<Box<dyn BlastSeqSrcImpl>>,
    /// initialization error string
    pub init_error_str: Option<CText>,
}

impl BlastSeqSrc {
    /// `BlastSeqSrcNew()`, which calls a constructor of the implementation that fills in the structure
    pub fn new(implementation: Option<Box<dyn BlastSeqSrcImpl>>, init_error_str: Option<CText>) -> Box<Self> {
        Box::new(BlastSeqSrc { implementation, init_error_str })
    }

    pub fn get(&self) -> &dyn BlastSeqSrcImpl {
        self.implementation.as_deref().expect("the source could be opened")
    }

    pub fn get_mut(&mut self) -> &mut dyn BlastSeqSrcImpl {
        self.implementation.as_deref_mut().expect("the source could be opened")
    }
}

pub unsafe extern "C-unwind" fn blast_seq_src_copy(seq_src: *const BlastSeqSrc) -> Option<Box<BlastSeqSrc>> {
    let seq_src = seq_src.as_ref()?;
    Some(BlastSeqSrc::new(seq_src.implementation.as_ref().and_then(|data| data.copy()), seq_src.init_error_str.clone()))
}

pub unsafe extern "C-unwind" fn blast_seq_src_get_init_error(seq_src: *const BlastSeqSrc) -> Option<CText> {
    seq_src.as_ref()?.init_error_str.clone()
}

/// Set the number of threads for MT mode
/// @param nthreads the number of threads [in]
pub unsafe extern "C-unwind" fn blast_seq_src_set_number_of_threads(seq_src: *mut BlastSeqSrc, n_threads: i32) {
    if let Some(seq_src) = seq_src.as_mut() {
        seq_src.get_mut().set_number_of_threads(n_threads);
    }
}

/// Get the number of sequences contained in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_num_seqs(seq_src: *const BlastSeqSrc) -> i32 {
    (*seq_src).get().get_num_seqs()
}

/// Get the number of sequences used for calculation of expect values etc.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_num_seqs_stats(seq_src: *const BlastSeqSrc) -> i32 {
    (*seq_src).get().get_num_seqs_stats()
}

/// Get the length of the longest sequence in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_max_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    (*seq_src).get().get_max_seq_len()
}

/// Get the length of the longest sequence in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_min_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    (*seq_src).get().get_min_seq_len()
}

/// Get the average length of all sequences in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_avg_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    (*seq_src).get().get_avg_seq_len()
}

/// Get the total length of all sequences in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_tot_len(seq_src: *const BlastSeqSrc) -> i64 {
    (*seq_src).get().get_tot_len()
}

/// Get the total length of all sequences for calculation of expect value etc.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_tot_len_stats(seq_src: *const BlastSeqSrc) -> i64 {
    (*seq_src).get().get_tot_len_stats()
}

/// Get the Blast Sequence source name (e.g.: BLAST database name).
/// Here the full name (path and file name) should be returned.
/// If an alias file is present the return value should be the full name of
/// the alias file.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_name(seq_src: *const BlastSeqSrc) -> *const c_char {
    (*seq_src).get().get_name().as_ptr()
}

/// Find if the Blast Sequence Source contains protein or nucleotide sequences.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_is_prot(seq_src: *const BlastSeqSrc) -> Boolean {
    (*seq_src).get().get_is_prot()
}

/// Find if the Blast Sequence Source supports partial fetching
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_supports_partial_fetching(seq_src: *const BlastSeqSrc) -> Boolean {
    (*seq_src).get().get_supports_partial_fetching()
}

/// Setting the ranges for partial fetching
pub unsafe extern "C-unwind" fn blast_seq_src_set_seq_ranges(seq_src: *const BlastSeqSrc, arg: *mut BlastSeqSrcSetRangesArg) {
    (*seq_src.cast_mut()).get_mut().set_seq_range(&mut *arg);
}

/// Retrieve an individual sequence.
/// @param seq_src the BLAST sequence source [in]
/// @param getseq_arg arguments to aid retrieval of sequence data from the
/// BlastSeqSrc [in|out]
/// @return one of the BLAST_SEQSRC_* defined in blast_seqsrc.h
pub unsafe extern "C-unwind" fn blast_seq_src_get_sequence(seq_src: *const BlastSeqSrc, getseq_arg: *mut BlastSeqSrcGetSeqArg) -> i16 {
    (*seq_src.cast_mut()).get_mut().get_sequence(&mut *getseq_arg)
}

/// Retrieve sequence length (number of residues/bases)
/// @param seq_src the BLAST sequence source [in]
/// @param oid ordinal id of the sequence desired (should be Uint4) [in]
pub unsafe extern "C-unwind" fn blast_seq_src_get_seq_len(seq_src: *const BlastSeqSrc, oid: i32) -> i32 {
    (*seq_src.cast_mut()).get_mut().get_seq_len(oid)
}

/// Deallocate individual sequence.
/// @param seq_src the BLAST sequence source [in]
/// @param getseq_arg contains sequence to deallocate [in|out]
pub unsafe extern "C-unwind" fn blast_seq_src_release_sequence(seq_src: *const BlastSeqSrc, getseq_arg: *mut BlastSeqSrcGetSeqArg) {
    (*seq_src.cast_mut()).get_mut().release_sequence(&mut *getseq_arg);
}

/// BlastSeqSrcIterator API
pub extern "C-unwind" fn blast_seq_src_iterator_new() -> Box<BlastSeqSrcIterator> {
    blast_seq_src_iterator_new_ex(0)
}

pub const kBlastSeqSrcDefaultChunkSize: u32 = 1024;

pub extern "C-unwind" fn blast_seq_src_iterator_new_ex(mut chunk_sz: u32) -> Box<BlastSeqSrcIterator> {
    if chunk_sz == 0 {
        chunk_sz = kBlastSeqSrcDefaultChunkSize;
    }

    Box::new(BlastSeqSrcIterator {
        itr_type: eOidList,
        /* Should employ lazy initialization? */
        oid_list: CArray::with_defaults(chunk_sz as usize),
        oid_range: [0; 2],
        current_pos: UINT4_MAX, /* mark iterator as uninitialized */
        chunk_sz,
    })
}

/// Increments the BlastSeqSrcIterator.
/// @param itr the BlastSeqSrcIterator to increment.
/// @param seq_src the underlying BlastSeqSrc
/// @return one of the BLAST_SEQSRC_* defined in blast_seqsrc.h
pub unsafe extern "C-unwind" fn blast_seq_src_iterator_next(seq_src: *const BlastSeqSrc, itr: *mut BlastSeqSrcIterator) -> i32 {
    (*seq_src.cast_mut()).get_mut().iter_next(&mut *itr)
}

/// Reset the internal "bookmark" of the last chunk for iteration provided by
/// this object.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C-unwind" fn blast_seq_src_reset_chunk_iterator(seq_src: *mut BlastSeqSrc) {
    (*seq_src).get_mut().reset_chunk_iterator();
}

/// new setrangearg
pub extern "C-unwind" fn blast_seq_src_set_ranges_arg_new(num_ranges: i32) -> Box<BlastSeqSrcSetRangesArg> {
    Box::new(BlastSeqSrcSetRangesArg {
        oid: 0, /* the original leaves it */
        capacity: num_ranges,
        num_ranges: 0,
        ranges: CArray::with_defaults(2 * num_ranges as usize),
    })
}

/// add new range
/// @return 0 in case of success, otherwise 1
pub extern "C-unwind" fn blast_seq_src_set_ranges_arg_add_range(
    arg: &mut BlastSeqSrcSetRangesArg,
    mut begin: i32,
    mut end: i32,
    len: i32,
) -> i16 {
    if arg.num_ranges + 2 > arg.capacity {
        let new_size: i32 = arg.capacity * 2;
        arg.ranges.grow(new_size as usize * 2);
        arg.capacity = new_size;
    }
    begin = MAX(0, begin - BLAST_SEQSRC_OVERHANG);
    end = MIN(end + BLAST_SEQSRC_OVERHANG, len);
    arg.ranges[arg.num_ranges as usize] = begin;
    arg.ranges[arg.num_ranges as usize + 1] = end;
    arg.num_ranges += 2;
    0
}

pub fn begin_compare_hs_ps(x: &[i32; 2], y: &[i32; 2]) -> i32 {
    x[0] - y[0]
}

/// build BlastSeqSrcSetRangesArg from range list
pub extern "C-unwind" fn blast_seq_src_set_ranges_arg_build(arg: &mut BlastSeqSrcSetRangesArg) {
    let mut i: i32;
    let mut j: i32;
    arg.num_ranges /= 2;
    if arg.num_ranges <= 1 {
        return;
    }
    qsort_slice(&mut arg.ranges.as_chunks_mut::<2>().0[..arg.num_ranges as usize], begin_compare_hs_ps);
    i = 0;
    j = 1;
    while j < arg.num_ranges {
        let begin: i32 = arg.ranges[(j * 2) as usize];
        let end: i32 = arg.ranges[(j * 2 + 1) as usize];
        debug_assert!(begin >= arg.ranges[(2 * i) as usize]);
        if begin > arg.ranges[(2 * i + 1) as usize] + BLAST_SEQSRC_MINGAP {
            /* insert as a new range */
            i += 1;
            arg.ranges[(i * 2) as usize] = begin;
            arg.ranges[(i * 2 + 1) as usize] = end;
        } else if end > arg.ranges[(2 * i + 1) as usize] {
            /* merge into the previous range */
            arg.ranges[(i * 2 + 1) as usize] = end;
        }
        j += 1;
    }
    arg.num_ranges = i + 1;
}
