//! Port of `include/algo/blast/core/blast_seqsrc.h` and `src/algo/blast/core/blast_seqsrc.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use libc::{calloc, malloc, qsort, realloc, strdup};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, sfree};
use crate::algo::blast::core::blast_encoding::EBlastEncoding;
use crate::algo::blast::core::blast_seqsrc_impl::{AdvanceIteratorFnPtr, BlastSeqSrcConstructor, BlastSeqSrcCopier, BlastSeqSrcDestructor, BlastSeqSrcIterator, BlastSeqSrcNewInfo, GetBoolFnPtr, GetInt4FnPtr, GetInt8FnPtr, GetSeqBlkFnPtr, GetStrFnPtr, ReleaseSeqBlkFnPtr, ResetChunkIteratorFnPtr, SetInt4FnPtr, SetSeqRangeFnPtr};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, UINT4_MAX, blast_mem_dup};
use crate::c_compat::post_inc;

// ===== include/algo/blast/core/blast_seqsrc.h =====

/// Minimal gap allowed in range list
pub const BLAST_SEQSRC_MINGAP: i32 = 1024;

/// Extension for each new range added
pub const BLAST_SEQSRC_OVERHANG: i32 = 1024;

/// Default minimal sequence length
pub const BLAST_SEQSRC_MINLENGTH: i32 = 10;

/// Structure used as the argument to function SetRanges
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrcSetRangesArg {
    /// Oid in BLAST database, index in an array of sequences, etc [in]
    pub oid: i32,
    /// initial allocation
    pub capacity: i32,
    /// Number of actual ranges contained
    pub num_ranges: i32,
    /// Ranges in sorted order [in]
    pub ranges: *mut i32,
}

/// Structure used as the second argument to functions satisfying the
/// GetSeqBlkFnPtr signature, associated with index-based
/// implementations of the BlastSeqSrc interface. Index-based implementations
/// include BLAST databases or an array/vector of sequences.
#[repr(C)]
#[derive(Clone, Copy)]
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
    pub seq: *mut BLAST_SequenceBlk,
    pub ranges: *mut BlastSeqSrcSetRangesArg,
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
/// The members of this structure should only be accessed by BlastSeqSrc
/// implementations using the _BlastSeqSrcImpl_* functions.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrc {
    /// Constructor
    pub new_fn_ptr: BlastSeqSrcConstructor,
    /// Destructor
    pub delete_fn_ptr: BlastSeqSrcDestructor,
    /// Copier
    pub copy_fn_ptr: BlastSeqSrcCopier,
    /// Functions to set the number of threads in MT mode
    /// Set number of threads
    pub set_number_of_threads: SetInt4FnPtr,
    /// Functions to get information about database as a whole
    /// Get number of sequences in set
    pub get_num_seqs: GetInt4FnPtr,
    /// Number of sequences for statistical purposes.
    pub get_num_seqs_stats: GetInt4FnPtr,
    /// Get length of longest seq in set
    pub get_max_seq_len: GetInt4FnPtr,
    /// Get length of longest seq in set
    pub get_min_seq_len: GetInt4FnPtr,
    /// Get average length of sequences in
    /// the set
    pub get_avg_seq_len: GetInt4FnPtr,
    /// Get tot length of all seqs in set
    pub get_tot_len: GetInt8FnPtr,
    /// Total length of all seqs for statistical purposes.
    pub get_tot_len_stats: GetInt8FnPtr,
    /// Get the name of the database
    pub get_name: GetStrFnPtr,
    /// Find if database is a protein or
    /// nucleotide
    pub get_is_prot: GetBoolFnPtr,
    /// Functions that supports partial sequence fetching
    /// Find if database supports partial fetching
    pub get_supports_partial_fetching: GetBoolFnPtr,
    /// Setting ranges for partial fetching
    pub set_seq_range: SetSeqRangeFnPtr,
    /// Functions that deal with individual sequences
    /// Retrieve individual sequence
    pub get_sequence: GetSeqBlkFnPtr,
    /// Retrieve given sequence length
    pub get_seq_len: GetInt4FnPtr,
    /// Deallocate individual sequence
    /// (if applicable)
    pub release_sequence: ReleaseSeqBlkFnPtr,
    /// Functions to iterate over sequences in the database
    /// Gets next oid from the iterator
    pub iter_next: AdvanceIteratorFnPtr,
    /// Reset the implementation's
    /// chunk "bookmark"
    pub reset_chunk_iterator: ResetChunkIteratorFnPtr,
    /// ADT holding the sequence data
    pub data_structure: *mut c_void,
    /// initialization error string
    pub init_error_str: *mut c_char,
}

pub unsafe extern "C" fn blast_seq_src_new(bssn_info: *const BlastSeqSrcNewInfo) -> *mut BlastSeqSrc {
    let mut retval: *mut BlastSeqSrc = null_mut();

    if bssn_info.is_null() {
        return null_mut();
    }

    retval = calloc(1, size_of::<BlastSeqSrc>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    /* Save the constructor and invoke it */
    (*retval).new_fn_ptr = (*bssn_info).constructor;
    if (*retval).new_fn_ptr.is_some() {
        retval = ((*retval).new_fn_ptr.unwrap_unchecked())(retval, (*bssn_info).ctor_argument);
    } else {
        sfree!(retval);
    }

    retval
}

pub unsafe extern "C" fn blast_seq_src_free(mut seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    let mut destructor_fnptr: BlastSeqSrcDestructor = None;
    let mut retval: *mut BlastSeqSrc;

    if seq_src.is_null() {
        return null_mut();
    }

    if !(*seq_src).init_error_str.is_null() {
        sfree!((*seq_src).init_error_str);
    }

    /* This could leave a memory leak if destructor function pointer is not
     * initialized! It is the implementation's resposibility to provide this */
    destructor_fnptr = (*seq_src).delete_fn_ptr;
    if destructor_fnptr.is_none() {
        sfree!(seq_src);
        return null_mut();
    }

    retval = (destructor_fnptr.unwrap_unchecked())(seq_src);
    debug_assert!(retval.is_null());
    sfree!(seq_src);
    retval
}

pub unsafe extern "C" fn blast_seq_src_copy(seq_src: *const BlastSeqSrc) -> *mut BlastSeqSrc {
    let mut copy_fnptr: BlastSeqSrcCopier = None;
    let mut retval: *mut BlastSeqSrc = null_mut();

    if seq_src.is_null() {
        return null_mut();
    }

    retval = blast_mem_dup(seq_src.cast(), size_of::<BlastSeqSrc>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    /* If copy function is not provided, just return a copy of the structure */
    copy_fnptr = (*seq_src).copy_fn_ptr;
    if copy_fnptr.is_none() {
        return retval;
    }

    (copy_fnptr.unwrap_unchecked())(retval)
}

pub unsafe extern "C" fn blast_seq_src_get_init_error(seq_src: *const BlastSeqSrc) -> *mut c_char {
    if seq_src.is_null() || (*seq_src).init_error_str.is_null() {
        return null_mut();
    }

    strdup((*seq_src).init_error_str)
}

/// Set the number of threads for MT mode
/// @param nthreads the number of threads [in]
pub unsafe extern "C" fn blast_seq_src_set_number_of_threads(seq_src: *mut BlastSeqSrc, n_threads: i32) {
    if seq_src.is_null() || (*seq_src).set_number_of_threads.is_none() {
        return;
    }
    ((*seq_src).set_number_of_threads.unwrap_unchecked())((*seq_src).data_structure, n_threads);
}

/// Get the number of sequences contained in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_num_seqs(seq_src: *const BlastSeqSrc) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_num_seqs.is_some());
    ((*seq_src).get_num_seqs.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the number of sequences used for calculation of expect values etc.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_num_seqs_stats(seq_src: *const BlastSeqSrc) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_num_seqs_stats.is_some());
    ((*seq_src).get_num_seqs_stats.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the length of the longest sequence in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_max_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_max_seq_len.is_some());
    ((*seq_src).get_max_seq_len.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the length of the longest sequence in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_min_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    debug_assert!(!seq_src.is_null());
    /* TODO this function may not be available for all seq_src */
    if (*seq_src).get_min_seq_len.is_some() {
        ((*seq_src).get_min_seq_len.unwrap_unchecked())((*seq_src).data_structure, null_mut())
    } else {
        BLAST_SEQSRC_MINLENGTH
    }
}

/// Get the average length of all sequences in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_avg_seq_len(seq_src: *const BlastSeqSrc) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_avg_seq_len.is_some());
    ((*seq_src).get_avg_seq_len.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the total length of all sequences in the sequence source.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_tot_len(seq_src: *const BlastSeqSrc) -> i64 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_tot_len.is_some());
    ((*seq_src).get_tot_len.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the total length of all sequences for calculation of expect value etc.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_tot_len_stats(seq_src: *const BlastSeqSrc) -> i64 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_tot_len_stats.is_some());
    ((*seq_src).get_tot_len_stats.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Get the Blast Sequence source name (e.g.: BLAST database name).
/// Here the full name (path and file name) should be returned.
/// If an alias file is present the return value should be the full name of
/// the alias file.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_name(seq_src: *const BlastSeqSrc) -> *const c_char {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_name.is_some());
    ((*seq_src).get_name.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Find if the Blast Sequence Source contains protein or nucleotide sequences.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_is_prot(seq_src: *const BlastSeqSrc) -> Boolean {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_is_prot.is_some());
    ((*seq_src).get_is_prot.unwrap_unchecked())((*seq_src).data_structure, null_mut())
}

/// Find if the Blast Sequence Source supports partial fetching
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_get_supports_partial_fetching(seq_src: *const BlastSeqSrc) -> Boolean {
    debug_assert!(!seq_src.is_null());
    if (*seq_src).get_supports_partial_fetching.is_some() {
        return ((*seq_src).get_supports_partial_fetching.unwrap_unchecked())(
            (*seq_src).data_structure,
            null_mut(),
        );
    }
    FALSE
}

/// Setting the ranges for partial fetching
pub unsafe extern "C" fn blast_seq_src_set_seq_ranges(
    seq_src: *const BlastSeqSrc,
    arg: *mut BlastSeqSrcSetRangesArg,
) {
    debug_assert!(!seq_src.is_null());
    if (*seq_src).set_seq_range.is_some() {
        ((*seq_src).set_seq_range.unwrap_unchecked())((*seq_src).data_structure, arg);
    }
}

/// Retrieve an individual sequence.
/// @param seq_src the BLAST sequence source [in]
/// @param getseq_arg arguments to aid retrieval of sequence data from the
/// BlastSeqSrc [in|out]
/// @return one of the BLAST_SEQSRC_* defined in blast_seqsrc.h
pub unsafe extern "C" fn blast_seq_src_get_sequence(
    seq_src: *const BlastSeqSrc,
    getseq_arg: *mut BlastSeqSrcGetSeqArg,
) -> i16 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_sequence.is_some());
    debug_assert!(!getseq_arg.is_null());
    ((*seq_src).get_sequence.unwrap_unchecked())((*seq_src).data_structure, getseq_arg)
}

/// Retrieve sequence length (number of residues/bases)
/// @param seq_src the BLAST sequence source [in]
/// @param oid ordinal id of the sequence desired (should be Uint4) [in]
pub unsafe extern "C" fn blast_seq_src_get_seq_len(seq_src: *const BlastSeqSrc, oid: *mut c_void) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).get_seq_len.is_some());
    ((*seq_src).get_seq_len.unwrap_unchecked())((*seq_src).data_structure, oid)
}

/// Deallocate individual sequence.
/// @param seq_src the BLAST sequence source [in]
/// @param getseq_arg contains sequence to deallocate [in|out]
pub unsafe extern "C" fn blast_seq_src_release_sequence(
    seq_src: *const BlastSeqSrc,
    getseq_arg: *mut BlastSeqSrcGetSeqArg,
) {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).release_sequence.is_some());
    debug_assert!(!getseq_arg.is_null());
    ((*seq_src).release_sequence.unwrap_unchecked())((*seq_src).data_structure, getseq_arg);
}

/// BlastSeqSrcIterator API
pub unsafe extern "C" fn blast_seq_src_iterator_new() -> *mut BlastSeqSrcIterator {
    blast_seq_src_iterator_new_ex(0)
}

pub const kBlastSeqSrcDefaultChunkSize: u32 = 1024;

pub unsafe extern "C" fn blast_seq_src_iterator_new_ex(mut chunk_sz: u32) -> *mut BlastSeqSrcIterator {
    let mut itr: *mut BlastSeqSrcIterator = null_mut();

    if chunk_sz == 0 {
        chunk_sz = kBlastSeqSrcDefaultChunkSize;
    }

    itr = calloc(1, size_of::<BlastSeqSrcIterator>()).cast();
    if itr.is_null() {
        return null_mut();
    }

    /* Should employ lazy initialization? */
    (*itr).oid_list = malloc(chunk_sz as usize * size_of::<i32>()).cast();
    if (*itr).oid_list.is_null() {
        sfree!(itr);
        return null_mut();
    }

    (*itr).chunk_sz = chunk_sz;
    (*itr).current_pos = UINT4_MAX; /* mark iterator as uninitialized */

    itr
}

pub unsafe extern "C" fn blast_seq_src_iterator_free(
    mut itr: *mut BlastSeqSrcIterator,
) -> *mut BlastSeqSrcIterator {
    if itr.is_null() {
        return null_mut();
    }
    if !(*itr).oid_list.is_null() {
        sfree!((*itr).oid_list);
    }

    sfree!(itr);
    null_mut()
}

/// Increments the BlastSeqSrcIterator.
/// @param itr the BlastSeqSrcIterator to increment.
/// @param seq_src the underlying BlastSeqSrc
/// @return one of the BLAST_SEQSRC_* defined in blast_seqsrc.h
pub unsafe extern "C" fn blast_seq_src_iterator_next(
    seq_src: *const BlastSeqSrc,
    itr: *mut BlastSeqSrcIterator,
) -> i32 {
    debug_assert!(!seq_src.is_null());
    debug_assert!(!itr.is_null());
    debug_assert!((*seq_src).iter_next.is_some());

    ((*seq_src).iter_next.unwrap_unchecked())((*seq_src).data_structure, itr)
}

/// Reset the internal "bookmark" of the last chunk for iteration provided by
/// this object.
/// @param seq_src the BLAST sequence source [in]
pub unsafe extern "C" fn blast_seq_src_reset_chunk_iterator(seq_src: *mut BlastSeqSrc) {
    debug_assert!(!seq_src.is_null());
    debug_assert!((*seq_src).reset_chunk_iterator.is_some());
    ((*seq_src).reset_chunk_iterator.unwrap_unchecked())((*seq_src).data_structure);
}

/// new setrangearg
pub unsafe extern "C" fn blast_seq_src_set_ranges_arg_new(num_ranges: i32) -> *mut BlastSeqSrcSetRangesArg {
    let retv: *mut BlastSeqSrcSetRangesArg = malloc(size_of::<BlastSeqSrcSetRangesArg>()).cast();
    (*retv).capacity = num_ranges;
    (*retv).num_ranges = 0;
    (*retv).ranges = malloc((2 * num_ranges) as usize * size_of::<i32>()).cast();
    retv
}

/// free setrangearg
pub unsafe extern "C" fn blast_seq_src_set_ranges_arg_free(
    mut arg: *mut BlastSeqSrcSetRangesArg,
) -> *mut BlastSeqSrcSetRangesArg {
    if !arg.is_null() {
        if !(*arg).ranges.is_null() {
            sfree!((*arg).ranges);
        }
        sfree!(arg);
    }
    null_mut()
}

/// add new range
/// @return 0 in case of success, otherwise 1
pub unsafe extern "C" fn blast_seq_src_set_ranges_arg_add_range(
    arg: *mut BlastSeqSrcSetRangesArg,
    mut begin: i32,
    mut end: i32,
    len: i32,
) -> i16 {
    debug_assert!(!arg.is_null());
    if (*arg).num_ranges + 2 > (*arg).capacity {
        let new_size: i32 = (*arg).capacity * 2;
        (*arg).ranges = realloc((*arg).ranges.cast(), size_of::<i32>() * new_size as usize * 2).cast();
        if (*arg).ranges.is_null() {
            return 1;
        }
        (*arg).capacity = new_size;
    }
    begin = MAX(0, begin - BLAST_SEQSRC_OVERHANG);
    end = MIN(end + BLAST_SEQSRC_OVERHANG, len);
    *(*arg).ranges.offset(post_inc!((*arg).num_ranges) as isize) = begin;
    *(*arg).ranges.offset(post_inc!((*arg).num_ranges) as isize) = end;
    0
}

pub unsafe extern "C" fn begin_compare_hs_ps(x: *const c_void, y: *const c_void) -> i32 {
    let r1: *mut i32 = x.cast_mut().cast();
    let r2: *mut i32 = y.cast_mut().cast();
    *r1 - *r2
}

/// build BlastSeqSrcSetRangesArg from range list
pub unsafe extern "C" fn blast_seq_src_set_ranges_arg_build(arg: *mut BlastSeqSrcSetRangesArg) {
    let mut i: i32;
    let mut j: i32;
    debug_assert!(!arg.is_null());
    (*arg).num_ranges /= 2;
    if (*arg).num_ranges <= 1 {
        return;
    }
    qsort((*arg).ranges.cast(), (*arg).num_ranges as usize, 2 * size_of::<i32>(), Some(begin_compare_hs_ps));
    i = 0;
    j = 1;
    while j < (*arg).num_ranges {
        let begin: i32 = *(*arg).ranges.offset((j * 2) as isize);
        let end: i32 = *(*arg).ranges.offset((j * 2 + 1) as isize);
        debug_assert!(begin >= *(*arg).ranges.offset((2 * i) as isize));
        if begin > *(*arg).ranges.offset((2 * i + 1) as isize) + BLAST_SEQSRC_MINGAP {
            /* insert as a new range */
            i += 1;
            *(*arg).ranges.offset((i * 2) as isize) = begin;
            *(*arg).ranges.offset((i * 2 + 1) as isize) = end;
        } else if end > *(*arg).ranges.offset((2 * i + 1) as isize) {
            /* merge into the previous range */
            *(*arg).ranges.offset((i * 2 + 1) as isize) = end;
        }
        j += 1;
    }
    (*arg).num_ranges = i + 1;
}

/// Note there's no ; after these macros!
pub unsafe extern "C" fn _blast_seq_src_impl_get_new_fn_ptr(
    var: *const BlastSeqSrc,
) -> BlastSeqSrcConstructor {
    if !var.is_null() {
        return (*var).new_fn_ptr;
    } else {
        return None;
    }
}

/// Note there's no ; after these macros!
pub unsafe extern "C" fn _blast_seq_src_impl_set_new_fn_ptr(
    var: *mut BlastSeqSrc,
    arg: BlastSeqSrcConstructor,
) {
    if !var.is_null() {
        (*var).new_fn_ptr = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_delete_fn_ptr(
    var: *const BlastSeqSrc,
) -> BlastSeqSrcDestructor {
    if !var.is_null() {
        return (*var).delete_fn_ptr;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_delete_fn_ptr(
    var: *mut BlastSeqSrc,
    arg: BlastSeqSrcDestructor,
) {
    if !var.is_null() {
        (*var).delete_fn_ptr = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_copy_fn_ptr(var: *const BlastSeqSrc) -> BlastSeqSrcCopier {
    if !var.is_null() {
        return (*var).copy_fn_ptr;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_copy_fn_ptr(var: *mut BlastSeqSrc, arg: BlastSeqSrcCopier) {
    if !var.is_null() {
        (*var).copy_fn_ptr = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_data_structure(var: *const BlastSeqSrc) -> *mut c_void {
    if !var.is_null() {
        return (*var).data_structure;
    } else {
        return null_mut();
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_data_structure(var: *mut BlastSeqSrc, arg: *mut c_void) {
    if !var.is_null() {
        (*var).data_structure = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_init_error_str(var: *const BlastSeqSrc) -> *mut c_char {
    if !var.is_null() {
        return (*var).init_error_str;
    } else {
        return null_mut();
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_init_error_str(var: *mut BlastSeqSrc, arg: *mut c_char) {
    if !var.is_null() {
        (*var).init_error_str = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_set_number_of_threads(
    var: *const BlastSeqSrc,
) -> SetInt4FnPtr {
    if !var.is_null() {
        return (*var).set_number_of_threads;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_set_number_of_threads(
    var: *mut BlastSeqSrc,
    arg: SetInt4FnPtr,
) {
    if !var.is_null() {
        (*var).set_number_of_threads = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_num_seqs(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_num_seqs;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_num_seqs(var: *mut BlastSeqSrc, arg: GetInt4FnPtr) {
    if !var.is_null() {
        (*var).get_num_seqs = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_num_seqs_stats(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_num_seqs_stats;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_num_seqs_stats(
    var: *mut BlastSeqSrc,
    arg: GetInt4FnPtr,
) {
    if !var.is_null() {
        (*var).get_num_seqs_stats = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_max_seq_len(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_max_seq_len;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_max_seq_len(var: *mut BlastSeqSrc, arg: GetInt4FnPtr) {
    if !var.is_null() {
        (*var).get_max_seq_len = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_min_seq_len(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_min_seq_len;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_min_seq_len(var: *mut BlastSeqSrc, arg: GetInt4FnPtr) {
    if !var.is_null() {
        (*var).get_min_seq_len = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_avg_seq_len(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_avg_seq_len;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_avg_seq_len(var: *mut BlastSeqSrc, arg: GetInt4FnPtr) {
    if !var.is_null() {
        (*var).get_avg_seq_len = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_tot_len(var: *const BlastSeqSrc) -> GetInt8FnPtr {
    if !var.is_null() {
        return (*var).get_tot_len;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_tot_len(var: *mut BlastSeqSrc, arg: GetInt8FnPtr) {
    if !var.is_null() {
        (*var).get_tot_len = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_tot_len_stats(var: *const BlastSeqSrc) -> GetInt8FnPtr {
    if !var.is_null() {
        return (*var).get_tot_len_stats;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_tot_len_stats(var: *mut BlastSeqSrc, arg: GetInt8FnPtr) {
    if !var.is_null() {
        (*var).get_tot_len_stats = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_name(var: *const BlastSeqSrc) -> GetStrFnPtr {
    if !var.is_null() {
        return (*var).get_name;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_name(var: *mut BlastSeqSrc, arg: GetStrFnPtr) {
    if !var.is_null() {
        (*var).get_name = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_is_prot(var: *const BlastSeqSrc) -> GetBoolFnPtr {
    if !var.is_null() {
        return (*var).get_is_prot;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_is_prot(var: *mut BlastSeqSrc, arg: GetBoolFnPtr) {
    if !var.is_null() {
        (*var).get_is_prot = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_supports_partial_fetching(
    var: *const BlastSeqSrc,
) -> GetBoolFnPtr {
    if !var.is_null() {
        return (*var).get_supports_partial_fetching;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_supports_partial_fetching(
    var: *mut BlastSeqSrc,
    arg: GetBoolFnPtr,
) {
    if !var.is_null() {
        (*var).get_supports_partial_fetching = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_set_seq_range(var: *const BlastSeqSrc) -> SetSeqRangeFnPtr {
    if !var.is_null() {
        return (*var).set_seq_range;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_set_seq_range(var: *mut BlastSeqSrc, arg: SetSeqRangeFnPtr) {
    if !var.is_null() {
        (*var).set_seq_range = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_sequence(var: *const BlastSeqSrc) -> GetSeqBlkFnPtr {
    if !var.is_null() {
        return (*var).get_sequence;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_sequence(var: *mut BlastSeqSrc, arg: GetSeqBlkFnPtr) {
    if !var.is_null() {
        (*var).get_sequence = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_get_seq_len(var: *const BlastSeqSrc) -> GetInt4FnPtr {
    if !var.is_null() {
        return (*var).get_seq_len;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_get_seq_len(var: *mut BlastSeqSrc, arg: GetInt4FnPtr) {
    if !var.is_null() {
        (*var).get_seq_len = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_release_sequence(
    var: *const BlastSeqSrc,
) -> ReleaseSeqBlkFnPtr {
    if !var.is_null() {
        return (*var).release_sequence;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_release_sequence(
    var: *mut BlastSeqSrc,
    arg: ReleaseSeqBlkFnPtr,
) {
    if !var.is_null() {
        (*var).release_sequence = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_iter_next(var: *const BlastSeqSrc) -> AdvanceIteratorFnPtr {
    if !var.is_null() {
        return (*var).iter_next;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_iter_next(var: *mut BlastSeqSrc, arg: AdvanceIteratorFnPtr) {
    if !var.is_null() {
        (*var).iter_next = arg;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_get_reset_chunk_iterator(
    var: *const BlastSeqSrc,
) -> ResetChunkIteratorFnPtr {
    if !var.is_null() {
        return (*var).reset_chunk_iterator;
    } else {
        return None;
    }
}

pub unsafe extern "C" fn _blast_seq_src_impl_set_reset_chunk_iterator(
    var: *mut BlastSeqSrc,
    arg: ResetChunkIteratorFnPtr,
) {
    if !var.is_null() {
        (*var).reset_chunk_iterator = arg;
    }
}
