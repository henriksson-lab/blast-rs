//! Port of `src/algo/blast/vdb/vdbsequtil.h` and `vdbsequtil.c` (NCBI BLAST+ 2.17.0): reading sequences and converting them.
//!
//! Buffers that the original doesn't free after an error are freed.
use crate::algo::blast::core::c_array::CArray;
use super::error_priv::*;
use super::vdb_blast::*;
use super::vdb_priv::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_util::FENCE_SENTRY;
use crate::algo::blast::core::ncbi_std::*;
use core::ffi::c_char;
use core::ptr::{copy_nonoverlapping, null_mut};

/// Structure describing the properties of a byte array holding a sequence.
pub struct TByteArray {
    /// Actual data (starting byte)
    pub data: *mut u8,
    /// Not in the original: `data` if it is a copy, else the library has it
    pub copy: Option<CArray<u8>>,
    /// Total data length in bytes
    pub size: u64,
    /// Number of bases per byte (compression ratio)
    pub basesPerByte: u8,
    /// Number of bases in the first byte
    pub basesFirstByte: u8,
    /// Number of bases in the last byte
    pub basesLastByte: u8,
    /// Total length of the sequence in bases
    pub basesTotal: u64,
}

/// Structure describing the properties of a sequence request.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TNuclDataRequest {
    /// Read as 4na if TRUE, 2na if FALSE
    pub read4na: Boolean,
    /// Add sentinel bytes at both ends
    pub hasSentinelBytes: Boolean,
    /// Convert 4na data to blastna
    pub convertDataToBlastna: Boolean,
    /// Copy the data to a new buffer
    pub copyData: Boolean,
    /// Read ID
    pub readId: u64,
}

/// Table to convert a byte of 2na data to its bases: "AAAA", "AAAC" ... "TTTT"
static SRASEQUTIL_2NA_BYTE_TO_STRING: [[u8; 4]; 256] = {
    let mut table = [[0; 4]; 256];
    let mut i = 0;
    while i < 256 {
        let mut j = 0;
        while j < 4 {
            table[i][j] = b"ACGT"[(i >> (6 - 2 * j)) & 3];
            j += 1;
        }
        i += 1;
    }
    table
};

/// Initialize an empty byte array.
pub unsafe fn vdbsrc_init_byte_array_empty(byte_array: *mut TByteArray) {
    debug_assert!(!byte_array.is_null());
    *byte_array = TByteArray { data: null_mut(), copy: None, size: 0, basesPerByte: 1, basesFirstByte: 0, basesLastByte: 0, basesTotal: 0 };
}

/// Initialize the byte array with the given data.
pub unsafe fn vdbsrc_init_byte_array_data(
    byte_array: *mut TByteArray, data: *mut u8, size: u64, bases_per_byte: u8, bases_first_byte: u8, bases_last_byte: u8, bases_total: u64,
) {
    debug_assert!(!byte_array.is_null());
    debug_assert!(!data.is_null());
    debug_assert!(size > 0);
    debug_assert!(bases_per_byte == 1 || bases_per_byte == 2 || bases_per_byte == 4);
    *byte_array = TByteArray {
        data,
        copy: None,
        size,
        basesPerByte: bases_per_byte,
        basesFirstByte: bases_first_byte,
        basesLastByte: bases_last_byte,
        basesTotal: bases_total,
    };
}

/// Read the sequence as 2na data, without copying it. The read must be the current one of the reader.
pub unsafe fn vdbsrc_get_seq2na(vdb_data: *mut TVDBData, data_seq: *mut TByteArray, req2na: *mut TNuclDataRequest, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let status = eVdbBlastNoErr;
    let r2na = (*vdb_data).reader_2na;
    let mut buf_size = 2u64;
    debug_assert!(!data_seq.is_null());
    debug_assert!((*r2na).current_index < (*r2na).max_index);

    let read = (*r2na).buffer.add((*r2na).current_index as usize);
    if (*req2na).readId != (*read).read_id {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_ID_MISMATCH);
        return FALSE;
    }

    let data_out = (*read).starting_byte.cast::<u8>();
    let offset_bits = (*read).offset_to_first_bit as u8;
    let size_bits = (*read).length_in_bases.wrapping_mul(2);
    // offsetBits must be even
    if offset_bits & 0x01 != 0 {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_READ_2NA_CACHE_ERROR);
        return FALSE;
    }

    let bases_first_byte = 4u8.wrapping_sub(offset_bits >> 1);
    // last bit's offset
    let offset_end = (offset_bits as u32).wrapping_add(size_bits).wrapping_sub(1);
    // 1 <= bitsInLastByte <= 8
    let bits_in_last_byte = 1 + (offset_end & 0x07) as u8;
    let bases_last_byte = bits_in_last_byte >> 1;

    // unsigned in the original too, so "> 0" is "!= 0"
    let middle = (*read).length_in_bases.wrapping_sub(bases_first_byte as u32).wrapping_sub(bases_last_byte as u32);
    if middle > 0 {
        buf_size += (middle / 4) as u64;
    }
    vdbsrc_init_byte_array_data(data_seq, data_out, buf_size, 4, bases_first_byte, bases_last_byte, (*read).length_in_bases as u64);
    TRUE
}

/// Convert 2na data to a string, to be freed by the caller.
pub unsafe fn vdbsrc_convert2na_to_string(data_seq: *mut TByteArray, str_data: *mut *mut c_char) -> Boolean {
    let mut i_byte_index = 0u32;
    let mut i_base_index = 0usize;
    let d = &*data_seq;
    if d.data.is_null() || d.size == 0 {
        return FALSE;
    }
    let size_str = d.size as u32 * 4 + 32;
    let str = libc::calloc(size_str as usize, 1).cast::<u8>();
    if str.is_null() {
        return FALSE;
    }
    *str_data = str.cast();
    let bases = |i: u32| SRASEQUTIL_2NA_BYTE_TO_STRING[*d.data.add(i as usize) as usize].as_ptr();
    // Convert the first (partial) byte to string
    if d.basesFirstByte != 4 {
        i_byte_index = 1;
        i_base_index = d.basesFirstByte as usize;
        copy_nonoverlapping(bases(0).add(4 - i_base_index), str, i_base_index);
    }
    // Convert the array of (full) bytes to string
    while (i_byte_index as u64) < d.size - 1 {
        copy_nonoverlapping(bases(i_byte_index), str.add(i_base_index), 4);
        i_base_index += 4;
        i_byte_index += 1;
    }
    // Convert the last (partial) byte to string
    copy_nonoverlapping(bases(i_byte_index), str.add(i_base_index), d.basesLastByte as usize);
    i_base_index += d.basesLastByte as usize;
    *str.add(i_base_index) = 0;
    TRUE
}

unsafe fn s_get_seq4na_chunk_seq(vdb_data: *mut TVDBData, data_seq: *mut TByteArray, req4na: *mut TNuclDataRequest, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let mut status = eVdbBlastNoErr;
    let sentinel = (*req4na).hasSentinelBytes != FALSE;
    let mut read_id = (*req4na).readId;
    debug_assert!((*req4na).read4na != FALSE);
    debug_assert!(!(*vdb_data).reader_4na.is_null());

    let Some(mut copy) = CArray::<u8>::zeroed(VDB_4NA_CHUNK_BUF_SIZE + if sentinel { 2 } else { 0 }) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
        return FALSE;
    };
    let data = copy.as_mut_ptr();
    if !(*vdb_data).refSet.is_null() {
        read_id |= REF_SEQ_ID_MASK;
    }

    let start_byte = if sentinel { data.add(1) } else { data };
    let seq_length = VdbBlast4naReaderRead((*vdb_data).reader_4na, &mut status, read_id, 0, start_byte, VDB_4NA_CHUNK_BUF_SIZE);
    if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_4NA_COPY_ERROR);
        return FALSE;
    }
    if seq_length == VDB_4NA_CHUNK_BUF_SIZE {
        let mut tmp = [0u8; 2];
        let tl = VdbBlast4naReaderRead((*vdb_data).reader_4na, &mut status, read_id, seq_length, tmp.as_mut_ptr(), 2);
        if tl > 0 {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_4NA_REF_SEQ_BUF_OVERFLOW);
            return FALSE;
        }
    }
    if status != eVdbBlastNoErr || seq_length == 0 {
        let code = if status == eVdbBlastErr && seq_length == 0 { eVDBSRC_ID_OUT_OF_RANGE } else { eVDBSRC_READ_4NA_COPY_ERROR };
        vdbsrc_init_error_msg(vdb_err_msg, status, code);
        return FALSE;
    }

    let mut size_out = seq_length;
    if sentinel {
        size_out += 2;
        *data = kNuclSentinel;
        *data.add(size_out - 1) = kNuclSentinel;
    }
    if (*req4na).convertDataToBlastna != FALSE {
        for i in 0..seq_length {
            *start_byte.add(i) = NCBI4NA_TO_BLASTNA[*start_byte.add(i) as usize];
        }
    }
    vdbsrc_init_byte_array_data(data_seq, data, size_out as u64, 1, 1, 1, seq_length as u64);
    (*data_seq).copy = Some(copy);
    TRUE
}

unsafe fn s_get_seq4na_chunk_seq_partial_fetching(
    vdb_data: *mut TVDBData, data_seq: *mut TByteArray, req4na: *mut TNuclDataRequest, vdb_err_msg: *mut TVDBErrMsg,
) -> Boolean {
    let mut status = eVdbBlastNoErr;
    let sentinel = (*req4na).hasSentinelBytes != FALSE;
    let mut read_id = (*req4na).readId;
    let pf_list = (*vdb_data).range_list;
    let num_ranges = (*pf_list).num_ranges as usize;
    debug_assert!((*req4na).read4na != FALSE);
    debug_assert!(!(*vdb_data).reader_4na.is_null());

    if !(*vdb_data).refSet.is_null() {
        read_id |= REF_SEQ_ID_MASK;
    }
    let seq_length = vdbsrc_get_seq_len(vdb_data, read_id);
    debug_assert!(seq_length != 0);

    let ranges = (*pf_list).ranges;
    let region_end = seq_length.min(*ranges.add(num_ranges * 2 - 1) as i64 as u64);
    let buffer_length = seq_length as usize + if sentinel { 2 } else { 0 };
    // Update the end of the last range
    *ranges.add(num_ranges * 2 - 1) = region_end as i32;

    let Some(mut copy) = CArray::<u8>::zeroed(buffer_length) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
        return FALSE;
    };
    let data = copy.as_mut_ptr();
    let seq_start = data.add(sentinel as usize);

    // Put fence sentries around all ranges first, since a range's data can overwrite those of the next
    for i in (0..num_ranges * 2).step_by(2) {
        let begin = *ranges.add(i);
        let end = *ranges.add(i + 1);
        if begin > 0 {
            *seq_start.offset(begin as isize - 1) = FENCE_SENTRY as u8;
        }
        if (end as i64 as u64) < seq_length {
            *seq_start.offset(end as isize) = FENCE_SENTRY as u8;
        }
    }

    for i in (0..num_ranges * 2).step_by(2) {
        let range_start = *ranges.add(i) as i64;
        let range_length = (*ranges.add(i + 1) as i64 - range_start) as u64;
        let buf_start = seq_start.offset(range_start as isize);
        let rl = VdbBlast4naReaderRead((*vdb_data).reader_4na, &mut status, read_id, range_start as usize, buf_start, range_length as usize) as u64;
        if (status != eVdbBlastNoErr && status != eVdbBlastCircularSequence) || rl == 0 {
            let code = if status == eVdbBlastErr && rl == 0 { eVDBSRC_ID_OUT_OF_RANGE } else { eVDBSRC_READ_4NA_COPY_ERROR };
            vdbsrc_init_error_msg(vdb_err_msg, status, code);
            return FALSE;
        }
        if rl != range_length {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_4NA_COPY_ERROR);
            return FALSE;
        }
        if (*req4na).convertDataToBlastna != FALSE {
            for i in 0..range_length as usize {
                *buf_start.add(i) = NCBI4NA_TO_BLASTNA[*buf_start.add(i) as usize];
            }
        }
    }

    if sentinel {
        *data = kNuclSentinel;
        *data.add(buffer_length - 1) = kNuclSentinel;
    }
    vdbsrc_init_byte_array_data(data_seq, data, buffer_length as u64, 1, 1, 1, seq_length);
    (*data_seq).copy = Some(copy);
    TRUE
}

unsafe fn s_get_seq4na(vdb_data: *mut TVDBData, data_seq: *mut TByteArray, req4na: *mut TNuclDataRequest, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let mut status = eVdbBlastNoErr;
    let mut seq_length = 0usize;
    debug_assert!((*req4na).read4na != FALSE);
    debug_assert!(!(*vdb_data).reader_4na.is_null());

    let data = VdbBlast4naReaderData((*vdb_data).reader_4na, &mut status, (*req4na).readId, &mut seq_length);
    if data.is_null() && status == eVdbBlastChunkedSequence {
        return s_get_seq4na_chunk_seq(vdb_data, data_seq, req4na, vdb_err_msg);
    }
    if status != eVdbBlastNoErr || seq_length == 0 {
        let code = if status == eVdbBlastInvalidId && seq_length == 0 {
            eVDBSRC_FILTERED_READ
        } else if status == eVdbBlastErr && seq_length == 0 {
            eVDBSRC_ID_OUT_OF_RANGE
        } else {
            eVDBSRC_READ_4NA_COPY_ERROR
        };
        vdbsrc_init_error_msg(vdb_err_msg, status, code);
        return FALSE;
    }

    let mut size_out = seq_length;
    if (*req4na).hasSentinelBytes != FALSE {
        size_out += 2;
    }
    let Some(mut copy) = CArray::<u8>::zeroed(size_out) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_VDBDATA);
        return FALSE;
    };
    let data_out = copy.as_mut_ptr();
    let mut start_byte = data_out;
    if (*req4na).hasSentinelBytes != FALSE {
        *data_out = kNuclSentinel;
        *data_out.add(size_out - 1) = kNuclSentinel;
        copy_nonoverlapping(data, data_out.add(1), seq_length);
        start_byte = data_out.add(1);
    }
    if (*req4na).convertDataToBlastna != FALSE {
        for i in 0..seq_length {
            *start_byte.add(i) = NCBI4NA_TO_BLASTNA[*data.add(i) as usize];
        }
    } else {
        copy_nonoverlapping(data, start_byte, seq_length);
    }
    vdbsrc_init_byte_array_data(data_seq, data_out, size_out as u64, 1, 1, 1, seq_length as u64);
    (*data_seq).copy = Some(copy);
    TRUE
}

/// Read the sequence as 4na data into a new buffer, to be freed by the caller.
pub unsafe fn vdbsrc_get_seq4na_copy(vdb_data: *mut TVDBData, data_seq: *mut TByteArray, req4na: *mut TNuclDataRequest, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let range_list = (*vdb_data).range_list;
    if (*vdb_data).refSet.is_null() {
        s_get_seq4na(vdb_data, data_seq, req4na, vdb_err_msg)
    } else if !range_list.is_null() && (*range_list).num_ranges > 0 && (*range_list).oid as i64 as u64 == (*req4na).readId {
        s_get_seq4na_chunk_seq_partial_fetching(vdb_data, data_seq, req4na, vdb_err_msg)
    } else {
        s_get_seq4na_chunk_seq(vdb_data, data_seq, req4na, vdb_err_msg)
    }
}

/// Convert 4na data to a string, to be freed by the caller.
///
/// The only caller asks for no sentinel bytes. With them the original writes past its buffer, so this doesn't take them.
pub unsafe fn vdbsrc_convert4na_to_string(data_seq: *mut TByteArray, req4na: *mut TNuclDataRequest, str_data: *mut *mut c_char) -> Boolean {
    let d = &*data_seq;
    if d.data.is_null() || d.size == 0 || d.basesPerByte != 1 {
        return FALSE;
    }
    assert!((*req4na).hasSentinelBytes == FALSE);
    let last_index = d.size as u32 as usize;
    let str = libc::calloc(last_index + 1, 1).cast::<c_char>();
    if str.is_null() {
        return FALSE;
    }
    *str_data = str;
    // Convert the array of bytes to string
    for i in 0..last_index {
        *str.add(i) = NCBI4NA_TO_IUPACNA[(*d.data.add(i) & 0x0F) as usize];
    }
    TRUE
}

/// Get the sequence with the given OID as a string, read as 4na data. To be freed by the caller.
pub unsafe fn vdbsrc_get4na_sequence_as_string(vdb_data: *mut TVDBData, oid: u64, seq_iupacna: *mut *mut c_char, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let mut req = TNuclDataRequest { read4na: TRUE, copyData: TRUE, hasSentinelBytes: FALSE, convertDataToBlastna: FALSE, readId: oid };
    debug_assert!(!seq_iupacna.is_null());

    if (*vdb_data).reader_4na.is_null() {
        vdbsrc_init4na_reader(vdb_data, vdb_err_msg);
    }
    if (*vdb_err_msg).isError != FALSE {
        return FALSE;
    }
    let mut data_seq = core::mem::zeroed();
    vdbsrc_init_byte_array_empty(&mut data_seq);
    if vdbsrc_get_seq4na_copy(vdb_data, &mut data_seq, &mut req, vdb_err_msg) == FALSE {
        return FALSE;
    }
    // Convert it to its string representation
    if vdbsrc_convert4na_to_string(&mut data_seq, &mut req, seq_iupacna) == FALSE {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_4NA_SEQ_STRING_ERROR);
        return FALSE;
    }
    TRUE
}

/// Get the sequence with the given OID as a string, read as 2na data. To be freed by the caller.
///
/// The 2na reader can only read in sequential order. The OID is a check that the caller's iteration is in step with that of the library.
pub unsafe fn vdbsrc_get2na_sequence_as_string(vdb_data: *mut TVDBData, oid: u64, seq_iupacna: *mut *mut c_char, vdb_err_msg: *mut TVDBErrMsg) -> Boolean {
    let mut req = TNuclDataRequest { read4na: FALSE, copyData: FALSE, hasSentinelBytes: FALSE, convertDataToBlastna: FALSE, readId: oid };
    debug_assert!(!seq_iupacna.is_null());
    let mut data_seq = core::mem::zeroed();
    vdbsrc_init_byte_array_empty(&mut data_seq);
    // The original compares the result with BLAST_SEQSRC_ERROR (-2), which it never is. The conversion then fails for want of data.
    vdbsrc_get_seq2na(vdb_data, &mut data_seq, &mut req, vdb_err_msg);
    if vdbsrc_convert2na_to_string(&mut data_seq, seq_iupacna) == FALSE {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_2NA_SEQ_STRING_ERROR);
        return FALSE;
    }
    TRUE
}
