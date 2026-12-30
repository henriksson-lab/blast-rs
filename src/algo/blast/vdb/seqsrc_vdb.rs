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
use crate::algo::blast::core::ncbi_std::*;
use core::ffi::{c_char, c_void};
use core::ptr::null_mut;

/// -1 for numbers that don't fit
fn s_overflow4(retval: u64) -> i32 {
    if retval > i32::MAX as u64 { VDBSRC_OVERFLOW_RV } else { retval as i32 }
}

/// Retrieves the number of sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_num_seqs(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if (*vdb_data).isInitialized != FALSE { (*vdb_data).numSeqs } else { 0 })
}

/// Retrieves the length of the longest sequence.
unsafe extern "C-unwind" fn s_vdbsrc_get_max_length(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if (*vdb_data).isInitialized != FALSE { vdbsrc_get_max_seq_len(vdb_data) } else { 0 })
}

/// Retrieves the average length of the sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_avg_length(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    s_overflow4(if (*vdb_data).isInitialized != FALSE { vdbsrc_get_avg_seq_len(vdb_data) } else { 0 })
}

/// Retrieves the total length of the sequences.
unsafe extern "C-unwind" fn s_vdbsrc_get_tot_len(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i64 {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    let retval = if (*vdb_data).isInitialized != FALSE { vdbsrc_get_tot_seq_len(vdb_data) } else { 0 };
    if retval > i64::MAX as u64 { VDBSRC_OVERFLOW_RV as i64 } else { retval as i64 }
}

/// Retrieves the names of the runs.
unsafe extern "C-unwind" fn s_vdbsrc_get_name(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> *const c_char {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    if (*vdb_data).isInitialized != FALSE { (*vdb_data).names } else { c"".as_ptr() }
}

/// Retrieves the sequence with the OID and in the encoding of `args`.
unsafe extern "C-unwind" fn s_vdbsrc_get_sequence(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
    let error = BLAST_SEQSRC_ERROR as i16;
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    if vdb_data_handle.is_null() || args.is_null() {
        return error;
    }
    let mut vdb_err_msg = kEmptyErrorMsg;
    let oid: oid_t = (*args).oid;
    let encoding = (*args).encoding;

    // Clean the sequence block
    if !(*args).seq.is_null() {
        blast_sequence_blk_clean((*args).seq);
    }

    // Set up the request
    let nucleotide = (encoding == eBlastEncodingNucleotide) as Boolean;
    let read4na = (encoding == eBlastEncodingNucleotide || encoding == eBlastEncodingNcbi4na) as Boolean;
    let mut req =
        TNuclDataRequest { read4na, copyData: read4na, hasSentinelBytes: nucleotide, convertDataToBlastna: nucleotide, readId: oid as i64 as u64 };
    let buffer_alloc = req.copyData;

    let mut byte_array = core::mem::zeroed();
    vdbsrc_init_byte_array_empty(&mut byte_array);
    if req.read4na != FALSE {
        if (*vdb_data).reader_4na.is_null() {
            vdbsrc_init4na_reader(vdb_data, &mut vdb_err_msg);
            if vdb_err_msg.isError != FALSE {
                vdbsrc_reset_reader(vdb_data);
                return error;
            }
        }
        if vdbsrc_get_seq4na_copy(vdb_data, &mut byte_array, &mut req, &mut vdb_err_msg) == FALSE {
            return error;
        }
    } else {
        if (*vdb_data).reader_2na.is_null() {
            return error;
        }
        if vdbsrc_get_seq2na(vdb_data, &mut byte_array, &mut req, &mut vdb_err_msg) == FALSE {
            return error;
        }
    }

    let mut retval = error;
    // Set up the sequence block
    let res_set_up_blk = blast_set_up_seq_blk_new(byte_array.data, byte_array.basesTotal as i32, &mut (*args).seq, buffer_alloc);
    if res_set_up_blk == 0 {
        let seq = (*args).seq;
        (*seq).oid = oid;
        if buffer_alloc != FALSE {
            // If there are no sentinel bytes, the sequence starts with the buffer
            if req.hasSentinelBytes == FALSE {
                (*seq).sequence = (*seq).sequence_start;
            }
        } else if req.read4na == FALSE {
            (*seq).bases_offset = 4 - byte_array.basesFirstByte;
            (*seq).length += (*seq).bases_offset as i32;
        }
        retval = BLAST_SEQSRC_SUCCESS as i16;
    }
    vdbsrc_release_error_msg(&mut vdb_err_msg);
    retval
}

/// Retrieves the length of the sequence with the given OID.
unsafe extern "C-unwind" fn s_vdbsrc_get_seq_len(vdb_data_handle: *mut c_void, oid: *mut c_void) -> i32 {
    if vdb_data_handle.is_null() || oid.is_null() {
        return 0;
    }
    s_overflow4(vdbsrc_get_seq_len(vdb_data_handle.cast(), *oid.cast::<i32>() as i64 as u64))
}

/// Deallocates the sequence buffer.
unsafe extern "C-unwind" fn s_vdbsrc_release_sequence(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    let seq = (*args).seq;
    if (*seq).sequence_start_allocated != FALSE {
        sfree!((*seq).sequence_start);
        (*seq).sequence_start_allocated = FALSE;
        (*seq).sequence_start = null_mut();
    }
    if (*seq).sequence_allocated != FALSE {
        sfree!((*seq).sequence);
        (*seq).sequence_allocated = FALSE;
        (*seq).sequence = null_mut();
    }
    if !(*vdb_data).range_list.is_null() && (*args).oid == (*(*vdb_data).range_list).oid {
        vdbsrc_reset_partial_fetching_list(vdb_data);
    }
}

/// Gets the next sequence for the iterator, whose data the 2na reader then has.
unsafe extern "C-unwind" fn s_vdbsrc_iterator_next(vdb_data_handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    if vdb_data_handle.is_null() || itr.is_null() || (*vdb_data).isInitialized == FALSE {
        return BLAST_SEQSRC_ERROR;
    }
    let mut vdb_err_msg = kEmptyErrorMsg;
    if (*vdb_data).reader_2na.is_null() {
        vdbsrc_init2na_reader(vdb_data, &mut vdb_err_msg);
        if vdb_err_msg.isError != FALSE {
            vdbsrc_reset_reader(vdb_data);
            return BLAST_SEQSRC_ERROR;
        }
    }
    let r2na = (*vdb_data).reader_2na;
    (*r2na).current_index += 1;
    if (*r2na).current_index >= (*r2na).max_index {
        (*r2na).max_index = 0;
        (*r2na).current_index = 0;
        let retval = vdbsrc_load2na_seq_to_buffer(vdb_data, &mut vdb_err_msg) as i32;
        if vdb_err_msg.isError != FALSE || retval == BLAST_SEQSRC_EOF {
            return retval;
        }
    }
    // The original sets an error code for ids that don't fit, but returns the id
    let read_id = (*(*r2na).buffer.add((*r2na).current_index as usize)).read_id;
    (*itr).current_pos = read_id as u32;
    read_id as i32
}

/// Resets the internal chunk bookmark iterator: nothing to do.
unsafe extern "C-unwind" fn s_vdbsrc_reset_chunk_iterator(_vdb_data_handle: *mut c_void) {}

/// Number of sequences for statistics: not known
unsafe extern "C-unwind" fn s_vdbsrc_get_num_seqs_stats(_vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i32 {
    0
}

/// Total length for statistics: not known
unsafe extern "C-unwind" fn s_vdbsrc_get_tot_len_stats(_vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> i64 {
    0
}

/// Whether the sequences are proteins
unsafe extern "C-unwind" fn s_vdbsrc_get_is_prot(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> Boolean {
    vdbsrc_get_is_protein(vdb_data_handle.cast()) as Boolean
}

/// Copies the data of the source, for another thread.
unsafe extern "C-unwind" fn s_vdbsrc_src_copy(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if seq_src.is_null() {
        return null_mut();
    }
    let vdb_data = _blast_seq_src_impl_get_data_structure(seq_src).cast::<TVDBData>();
    let mut vdb_err_msg = kEmptyErrorMsg;
    let vdb_data_new = vdbsrc_copy_data(vdb_data, &mut vdb_err_msg);
    _blast_seq_src_impl_set_data_structure(seq_src, vdb_data_new.cast());
    vdbsrc_release_error_msg(&mut vdb_err_msg);
    seq_src
}

/// Frees the data of the source.
unsafe extern "C-unwind" fn s_vdbsrc_src_free(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
    if !seq_src.is_null() {
        vdbsrc_free_data(_blast_seq_src_impl_get_data_structure(seq_src).cast());
    }
    null_mut()
}

/// Whether parts of sequences can be read: only for reference sequences
unsafe extern "C-unwind" fn s_vdbsrc_get_supports_partial_fetching(vdb_data_handle: *mut c_void, _dummy: *mut c_void) -> Boolean {
    !(*vdb_data_handle.cast::<TVDBData>()).refSet.is_null() as Boolean
}

/// Sets the parts to read of a sequence.
unsafe extern "C-unwind" fn s_vdbsrc_set_seq_range(vdb_data_handle: *mut c_void, args: *mut BlastSeqSrcSetRangesArg) {
    let vdb_data = vdb_data_handle.cast::<TVDBData>();
    if args.is_null() {
        return;
    }
    vdbsrc_fill_partial_fetching_list(vdb_data, (*args).num_ranges);
    let range_list = (*vdb_data).range_list;
    if !range_list.is_null() && !(*range_list).ranges.is_null() {
        core::ptr::copy_nonoverlapping((*args).ranges, (*range_list).ranges, 2 * (*args).num_ranges as usize);
        (*range_list).oid = (*args).oid;
    }
}

/// Fills in the functions and data of the source.
unsafe fn s_init_vdb_blast_seq_src_fields(seq_src: *mut BlastSeqSrc, vdb_data: *mut TVDBData) {
    _blast_seq_src_impl_set_delete_fn_ptr(seq_src, Some(s_vdbsrc_src_free));
    _blast_seq_src_impl_set_copy_fn_ptr(seq_src, Some(s_vdbsrc_src_copy));
    _blast_seq_src_impl_set_data_structure(seq_src, vdb_data.cast());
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
unsafe extern "C-unwind" fn s_vdbsrc_src_new(seq_src: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
    let vdb_args = args.cast::<TVDBNewArgs>();
    let mut vdb_err_msg = kEmptyErrorMsg;
    let vdb_data = vdbsrc_new_data(&mut vdb_err_msg);
    if vdb_err_msg.isError == FALSE {
        if (*vdb_args).isCSRA != FALSE {
            vdbsrc_init_csra_data(vdb_data, vdb_args, &mut vdb_err_msg, TRUE);
        } else {
            vdbsrc_init_data(vdb_data, vdb_args, &mut vdb_err_msg, TRUE);
        }
    }
    if (*vdb_data).isInitialized != FALSE {
        s_init_vdb_blast_seq_src_fields(seq_src, vdb_data);
    } else {
        let mut err_msg = null_mut();
        vdbsrc_format_error_msg(&mut err_msg, &vdb_err_msg);
        _blast_seq_src_impl_set_init_error_str(seq_src, err_msg);
        vdbsrc_free_data(vdb_data);
    }
    vdbsrc_release_error_msg(&mut vdb_err_msg);
    seq_src
}

/// Initialize the VDB Blast Sequence Source structure.
pub unsafe fn sra_blast_seq_src_init(
    vdb_run_accessions: *const *const c_char, num_runs: u32, is_protein: Boolean, excluded_runs: *mut Boolean, status: *mut u32, is_csra: Boolean,
    include_filtered_reads: Boolean,
) -> *mut BlastSeqSrc {
    let mut vdb_args = TVDBNewArgs {
        vdbRunAccessions: vdb_run_accessions,
        numRuns: num_runs,
        isProtein: is_protein,
        isRunExcluded: excluded_runs,
        status: 0,
        isCSRA: is_csra,
        includeFilteredReads: include_filtered_reads,
    };
    let bss_new_info = BlastSeqSrcNewInfo { constructor: Some(s_vdbsrc_src_new), ctor_argument: (&raw mut vdb_args).cast() };
    let seq_src = blast_seq_src_new(&bss_new_info);
    *status = vdb_args.status;
    seq_src
}
