//! Port of `include/algo/blast/vdb/seqsrc_vdb.h` and `src/algo/blast/vdb/seqsrc_vdb.c` (NCBI BLAST+ 2.17.0): the BlastSeqSrc for SRA runs.
use super::common_priv::*;
use super::error_priv::*;
use super::vdb_priv::*;
use super::vdbsequtil::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::c_array::{free_box, text_ptr};
use crate::algo::blast::core::ncbi_std::*;
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use std::ffi::CString;

/// -1 for numbers that don't fit
fn s_overflow4(retval: u64) -> i32 {
    if retval > i32::MAX as u64 { VDBSRC_OVERFLOW_RV } else { retval as i32 }
}

/// Retrieves the number of sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_num_seqs(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = &*vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if vdb_data.isInitialized { vdb_data.numSeqs } else { 0 })
}

/// Retrieves the length of the longest sequence.
unsafe extern "C-unwind" fn s_vdbsrc_get_max_length(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = &*vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if vdb_data.isInitialized { vdbsrc_get_max_seq_len(vdb_data) } else { 0 })
}

/// Retrieves the average length of the sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_avg_length(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = &*vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if vdb_data.isInitialized { vdbsrc_get_avg_seq_len(vdb_data) } else { 0 })
}

/// Retrieves the total length of the sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_tot_len(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i64 {
    let vdb_data = &*vdb_data_handle.cast::<TVDBData>();
    let retval = if vdb_data.isInitialized { vdbsrc_get_tot_seq_len(vdb_data) } else { 0 };
    if retval > i64::MAX as u64 { VDBSRC_OVERFLOW_RV as i64 } else { retval as i64 }
}

/// Retrieves the names of the runs.
unsafe extern "C-unwind" fn s_vdbsrc_get_name(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> *const c_char {
    let vdb_data = &*vdb_data_handle.cast::<TVDBData>();
    if vdb_data.isInitialized { text_ptr(&vdb_data.names) } else { c"".as_ptr() }
}

/// Retrieves the sequence with the OID and in the encoding of `args`.
unsafe extern "C-unwind" fn s_vdbsrc_get_sequence(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
    let error = BLAST_SEQSRC_ERROR as i16;
    if vdb_data_handle.is_null() || args.is_null() {
        return error;
    }
    let vdb_data = &mut *vdb_data_handle.cast::<TVDBData>();
    let mut vdb_err_msg = kEmptyErrorMsg;
    let oid: oid_t = (*args).oid;
    let encoding = (*args).encoding;

    // Clean the sequence block
    if let Some(seq) = &mut (*args).seq {
        blast_sequence_blk_clean(seq);
    }

    // Set up the request
    let nucleotide = encoding == eBlastEncodingNucleotide;
    let read4na = encoding == eBlastEncodingNucleotide || encoding == eBlastEncodingNcbi4na;
    let req =
        TNuclDataRequest { read4na, copyData: read4na, hasSentinelBytes: nucleotide, convertDataToBlastna: nucleotide, readId: oid as i64 as u64 };
    let buffer_alloc = req.copyData;

    let byte_array = if req.read4na {
        if vdb_data.reader_4na.is_none() {
            vdbsrc_init4na_reader(vdb_data, &mut vdb_err_msg);
            if vdb_err_msg.isError {
                vdbsrc_reset_reader(vdb_data);
                return error;
            }
        }
        vdbsrc_get_seq4na_copy(vdb_data, &req, &mut vdb_err_msg)
    } else {
        if vdb_data.reader_2na.is_none() {
            return error;
        }
        vdbsrc_get_seq2na(vdb_data, &req, &mut vdb_err_msg)
    };
    let Some(mut byte_array) = byte_array else {
        return error;
    };

    let mut retval = error;
    // Set up the sequence block
    let buffer = byte_array.copy.take().map_or(SequenceBuffer::Lent(byte_array.data), SequenceBuffer::Allocated);
    blast_set_up_seq_blk_new(buffer, byte_array.basesTotal as i32, &mut (*args).seq);
    if let Some(seq) = &mut (*args).seq {
        (*seq).oid = oid;
        if buffer_alloc {
            // If there are no sentinel bytes, the sequence starts with the buffer
            if !req.hasSentinelBytes {
                (*seq).sequence = (*seq).sequence_start;
            }
        } else if !req.read4na {
            (*seq).bases_offset = 4 - byte_array.basesFirstByte;
            (*seq).length += (*seq).bases_offset as i32;
        }
        retval = BLAST_SEQSRC_SUCCESS as i16;
    }
    retval
}

/// Retrieves the length of the sequence with the given OID.
unsafe extern "C-unwind" fn s_vdbsrc_get_seq_len(vdb_data_handle: *mut c_void, oid: *mut c_void) -> i32 {
    if vdb_data_handle.is_null() || oid.is_null() {
        return 0;
    }
    s_overflow4(vdbsrc_get_seq_len(&mut *vdb_data_handle.cast::<TVDBData>(), *oid.cast::<i32>() as i64 as u64))
}

/// Deallocates the sequence buffer.
unsafe extern "C-unwind" fn s_vdbsrc_release_sequence(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) {
    let vdb_data = &mut *vdb_data_handle.cast::<TVDBData>();
    if let Some(seq) = &mut (*args).seq {
        seq.free_sequence_start();
    }
    if vdb_data.range_list.as_ref().is_some_and(|list| (*args).oid == list.oid) {
        vdb_data.range_list = None;
    }
}

/// Gets the next sequence for the iterator, whose data the 2na reader then has.
unsafe extern "C-unwind" fn s_vdbsrc_iterator_next(vdb_data_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    if vdb_data_handle.is_null() || itr.is_null() {
        return BLAST_SEQSRC_ERROR;
    }
    let vdb_data = &mut *vdb_data_handle.cast::<TVDBData>();
    if !vdb_data.isInitialized {
        return BLAST_SEQSRC_ERROR;
    }
    let mut vdb_err_msg = kEmptyErrorMsg;
    if vdb_data.reader_2na.is_none() {
        vdbsrc_init2na_reader(vdb_data, &mut vdb_err_msg);
        if vdb_err_msg.isError {
            vdbsrc_reset_reader(vdb_data);
            return BLAST_SEQSRC_ERROR;
        }
    }
    let Some(r2na) = &mut vdb_data.reader_2na else {
        return BLAST_SEQSRC_ERROR;
    };
    r2na.current_index += 1;
    if r2na.current_index >= r2na.max_index {
        r2na.max_index = 0;
        r2na.current_index = 0;
        let retval = vdbsrc_load2na_seq_to_buffer(vdb_data, &mut vdb_err_msg) as i32;
        if vdb_err_msg.isError || retval == BLAST_SEQSRC_EOF {
            return retval;
        }
    }
    let Some(r2na) = &vdb_data.reader_2na else {
        return BLAST_SEQSRC_ERROR;
    };
    // The original sets an error code for ids that don't fit, but returns the id
    let read_id = r2na.buffer[r2na.current_index as usize].read_id;
    (*itr).current_pos = read_id as u32;
    read_id as i32
}

/// Resets the internal chunk bookmark iterator: nothing to do.
extern "C-unwind" fn s_vdbsrc_reset_chunk_iterator(_vdb_data_handle: *mut c_void) {}

/// Number of sequences for statistics: not known
extern "C-unwind" fn s_vdbsrc_get_num_seqs_stats(_vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    0
}

/// Total length for statistics: not known
extern "C-unwind" fn s_vdbsrc_get_tot_len_stats(_vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i64 {
    0
}

/// Whether the sequences are proteins
unsafe extern "C-unwind" fn s_vdbsrc_get_is_prot(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> Boolean {
    vdbsrc_get_is_protein(&*vdb_data_handle.cast::<TVDBData>()) as Boolean
}

/// Copies the data of the source, for another thread.
unsafe extern "C-unwind" fn s_vdbsrc_src_copy(seq_src: &mut BlastSeqSrc) {
    let vdb_data = _blast_seq_src_impl_get_data_structure(seq_src).cast::<TVDBData>();
    let mut vdb_err_msg = kEmptyErrorMsg;
    let vdb_data_new = vdbsrc_copy_data(&*vdb_data, &mut vdb_err_msg);
    _blast_seq_src_impl_set_data_structure(seq_src, vdb_data_new.map_or(null_mut(), Box::into_raw).cast());
}

/// Frees the data of the source.
unsafe extern "C-unwind" fn s_vdbsrc_src_free(seq_src: &mut BlastSeqSrc) {
    free_box(_blast_seq_src_impl_get_data_structure(seq_src).cast::<TVDBData>());
}

/// Whether parts of sequences can be read: only for reference sequences
unsafe extern "C-unwind" fn s_vdbsrc_get_supports_partial_fetching(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> Boolean {
    (*vdb_data_handle.cast::<TVDBData>()).refSet.is_some() as Boolean
}

/// Sets the parts to read of a sequence.
unsafe extern "C-unwind" fn s_vdbsrc_set_seq_range(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcSetRangesArg) {
    let vdb_data = &mut *vdb_data_handle.cast::<TVDBData>();
    if args.is_null() {
        return;
    }
    let num_ranges = (*args).num_ranges;
    vdb_data.range_list =
        (num_ranges > 0).then(|| TVDBPartialFetchingRanges { oid: (*args).oid, ranges: (&(*args).ranges)[..2 * num_ranges as usize].to_vec() });
}

/// Fills in the functions and data of the source.
unsafe fn s_init_vdb_blast_seq_src_fields(seq_src: *mut BlastSeqSrc, vdb_data: Box<TVDBData>) {
    _blast_seq_src_impl_set_delete_fn_ptr(seq_src, Some(s_vdbsrc_src_free));
    _blast_seq_src_impl_set_copy_fn_ptr(seq_src, Some(s_vdbsrc_src_copy));
    _blast_seq_src_impl_set_data_structure(seq_src, Box::into_raw(vdb_data).cast());
    _blast_seq_src_impl_set_get_num_seqs(seq_src, Some(s_vdbsrc_get_num_seqs));
    _blast_seq_src_impl_set_get_num_seqs_stats(seq_src, Some(s_vdbsrc_get_num_seqs_stats));
    _blast_seq_src_impl_set_get_max_seq_len(seq_src, Some(s_vdbsrc_get_max_length));
    _blast_seq_src_impl_set_get_avg_seq_len(seq_src, Some(s_vdbsrc_get_avg_length));
    _blast_seq_src_impl_set_get_tot_len(seq_src, Some(s_vdbsrc_get_tot_len));
    _blast_seq_src_impl_set_get_tot_len_stats(seq_src, Some(s_vdbsrc_get_tot_len_stats));
    _blast_seq_src_impl_set_get_name(seq_src, Some(s_vdbsrc_get_name));
    _blast_seq_src_impl_set_get_is_prot(seq_src, Some(s_vdbsrc_get_is_prot));
    _blast_seq_src_impl_set_get_sequence(seq_src, Some(s_vdbsrc_get_sequence));
    _blast_seq_src_impl_set_get_seq_len(seq_src, Some(s_vdbsrc_get_seq_len));
    _blast_seq_src_impl_set_iter_next(seq_src, Some(s_vdbsrc_iterator_next));
    _blast_seq_src_impl_set_reset_chunk_iterator(seq_src, Some(s_vdbsrc_reset_chunk_iterator));
    _blast_seq_src_impl_set_release_sequence(seq_src, Some(s_vdbsrc_release_sequence));
    _blast_seq_src_impl_set_get_supports_partial_fetching(seq_src, Some(s_vdbsrc_get_supports_partial_fetching));
    _blast_seq_src_impl_set_set_seq_range(seq_src, Some(s_vdbsrc_set_seq_range));
}

/// Constructor of the source; `args` is a `TVDBNewArgs`.
unsafe extern "C-unwind" fn s_vdbsrc_src_new(mut seq_src: Box<BlastSeqSrc>, args: *mut c_void) -> Option<Box<BlastSeqSrc>> {
    let vdb_args = &mut *args.cast::<TVDBNewArgs>();
    let mut vdb_err_msg = kEmptyErrorMsg;
    let mut vdb_data = vdbsrc_new_data();
    if vdb_args.isCSRA {
        vdbsrc_init_csra_data(&mut vdb_data, vdb_args, &mut vdb_err_msg, true);
    } else {
        vdbsrc_init_data(&mut vdb_data, vdb_args, &mut vdb_err_msg, true);
    }
    if vdb_data.isInitialized {
        s_init_vdb_blast_seq_src_fields(&mut *seq_src, vdb_data);
    } else {
        _blast_seq_src_impl_set_init_error_str(&mut *seq_src, Some(vdbsrc_format_error_msg(&vdb_err_msg)));
    }
    Some(seq_src)
}

/// Initialize the VDB Blast Sequence Source structure.
pub fn sra_blast_seq_src_init(
    vdb_run_accessions: &[CString], is_protein: bool, excluded_runs: &mut [bool], status: &mut u32, is_csra: bool, include_filtered_reads: bool,
) -> Option<Box<BlastSeqSrc>> {
    let mut vdb_args = TVDBNewArgs {
        vdbRunAccessions: vdb_run_accessions,
        isProtein: is_protein,
        isRunExcluded: excluded_runs,
        status: 0,
        isCSRA: is_csra,
        includeFilteredReads: include_filtered_reads,
    };
    let bss_new_info = BlastSeqSrcNewInfo { constructor: Some(s_vdbsrc_src_new), ctor_argument: (&raw mut vdb_args).cast() };
    // Safety: the constructor gets its argument
    let seq_src = unsafe { blast_seq_src_new(&bss_new_info) };
    *status = vdb_args.status;
    seq_src
}
