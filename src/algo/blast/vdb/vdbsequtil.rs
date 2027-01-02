//! Port of `src/algo/blast/vdb/vdbsequtil.h` and `vdbsequtil.c` (NCBI BLAST+ 2.17.0): reading sequences and converting them.
use crate::algo::blast::core::c_array::CArray;
use super::error_priv::*;
use super::vdb_blast::*;
use super::vdb_priv::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_util::FENCE_SENTRY;
use ncbi_toolkit::corelib::string;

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
#[derive(Clone, Copy)]
pub struct TNuclDataRequest {
    /// Read as 4na if true, 2na if false
    pub read4na: bool,
    /// Add sentinel bytes at both ends
    pub hasSentinelBytes: bool,
    /// Convert 4na data to blastna
    pub convertDataToBlastna: bool,
    /// Copy the data to a new buffer
    pub copyData: bool,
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

/// A byte array with a copy of the sequence, one base in each byte.
fn s_byte_array_of_copy(mut copy: CArray<u8>, bases_total: u64) -> TByteArray {
    debug_assert!(!copy.is_empty());
    TByteArray { data: copy.as_mut_ptr(), size: copy.len() as u64, copy: Some(copy), basesPerByte: 1, basesFirstByte: 1, basesLastByte: 1, basesTotal: bases_total }
}

/// Read the sequence as 2na data, without copying it. The read must be the current one of the reader.
pub fn vdbsrc_get_seq2na(vdb_data: &TVDBData, req2na: &TNuclDataRequest, vdb_err_msg: &mut TVDBErrMsg) -> Option<TByteArray> {
    let r2na = vdb_data.reader_2na.as_ref().expect("the caller has set up the reader");
    let mut buf_size = 2u64;
    debug_assert!(r2na.current_index < r2na.max_index);

    let read = &r2na.buffer[r2na.current_index as usize];
    if req2na.readId != read.read_id {
        vdbsrc_init_error_msg(vdb_err_msg, eVdbBlastNoErr, eVDBSRC_READ_ID_MISMATCH);
        return None;
    }

    let data_out = read.starting_byte.cast::<u8>();
    let offset_bits = read.offset_to_first_bit as u8;
    let size_bits = read.length_in_bases.wrapping_mul(2);
    // offsetBits must be even
    if offset_bits & 0x01 != 0 {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_READ_2NA_CACHE_ERROR);
        return None;
    }

    let bases_first_byte = 4u8.wrapping_sub(offset_bits >> 1);
    // last bit's offset
    let offset_end = (offset_bits as u32).wrapping_add(size_bits).wrapping_sub(1);
    // 1 <= bitsInLastByte <= 8
    let bits_in_last_byte = 1 + (offset_end & 0x07) as u8;
    let bases_last_byte = bits_in_last_byte >> 1;

    // unsigned in the original too, so "> 0" is "!= 0"
    let middle = read.length_in_bases.wrapping_sub(bases_first_byte as u32).wrapping_sub(bases_last_byte as u32);
    if middle > 0 {
        buf_size += (middle / 4) as u64;
    }
    debug_assert!(!data_out.is_null());
    Some(TByteArray {
        data: data_out,
        copy: None,
        size: buf_size,
        basesPerByte: 4,
        basesFirstByte: bases_first_byte,
        basesLastByte: bases_last_byte,
        basesTotal: read.length_in_bases as u64,
    })
}

/// Convert 2na data to a string.
///
/// # Safety
/// There must be as much data as it says.
pub unsafe fn vdbsrc_convert2na_to_string(d: &TByteArray) -> Option<string> {
    if d.data.is_null() || d.size == 0 {
        return None;
    }
    let mut str = string::with_capacity((d.size as u32).wrapping_mul(4).wrapping_add(32) as usize);
    let bases = |i: u64| &SRASEQUTIL_2NA_BYTE_TO_STRING[unsafe { *d.data.add(i as usize) } as usize];
    let mut i_byte_index = 0;
    // Convert the first (partial) byte to string
    if d.basesFirstByte != 4 {
        i_byte_index = 1;
        str.extend_from_slice(&bases(0)[4 - d.basesFirstByte as usize..]);
    }
    // Convert the array of (full) bytes to string
    while i_byte_index < d.size - 1 {
        str.extend_from_slice(bases(i_byte_index));
        i_byte_index += 1;
    }
    // Convert the last (partial) byte to string
    str.extend_from_slice(&bases(i_byte_index)[..d.basesLastByte as usize]);
    Some(str)
}

fn s_to_blastna(bases: &mut [u8]) {
    for base in bases {
        *base = NCBI4NA_TO_BLASTNA[*base as usize];
    }
}

fn s_get_seq4na_chunk_seq(vdb_data: &TVDBData, req4na: &TNuclDataRequest, vdb_err_msg: &mut TVDBErrMsg) -> Option<TByteArray> {
    let mut status = eVdbBlastNoErr;
    let sentinel = req4na.hasSentinelBytes as usize;
    let mut read_id = req4na.readId;
    debug_assert!(req4na.read4na);
    let reader = vdb_data.reader_4na.as_ref().expect("the caller has set up the reader").get();

    let Some(mut copy) = CArray::<u8>::zeroed(VDB_4NA_CHUNK_BUF_SIZE + 2 * sentinel) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
        return None;
    };
    if vdb_data.refSet.is_some() {
        read_id |= REF_SEQ_ID_MASK;
    }

    // Safety: the buffer has this size after the sentinel
    let seq_length = unsafe { VdbBlast4naReaderRead(reader, &mut status, read_id, 0, copy[sentinel..].as_mut_ptr(), VDB_4NA_CHUNK_BUF_SIZE) };
    if status != eVdbBlastNoErr {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_4NA_COPY_ERROR);
        return None;
    }
    if seq_length == VDB_4NA_CHUNK_BUF_SIZE {
        let mut tmp = [0u8; 2];
        let tl = unsafe { VdbBlast4naReaderRead(reader, &mut status, read_id, seq_length, tmp.as_mut_ptr(), 2) };
        if tl > 0 {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_4NA_REF_SEQ_BUF_OVERFLOW);
            return None;
        }
    }
    if status != eVdbBlastNoErr || seq_length == 0 {
        let code = if status == eVdbBlastErr && seq_length == 0 { eVDBSRC_ID_OUT_OF_RANGE } else { eVDBSRC_READ_4NA_COPY_ERROR };
        vdbsrc_init_error_msg(vdb_err_msg, status, code);
        return None;
    }

    let size_out = seq_length + 2 * sentinel;
    if req4na.hasSentinelBytes {
        copy[0] = kNuclSentinel;
        copy[size_out - 1] = kNuclSentinel;
    }
    if req4na.convertDataToBlastna {
        s_to_blastna(&mut copy[sentinel..][..seq_length]);
    }
    let mut data_seq = s_byte_array_of_copy(copy, seq_length as u64);
    data_seq.size = size_out as u64;
    Some(data_seq)
}

fn s_get_seq4na_chunk_seq_partial_fetching(vdb_data: &mut TVDBData, req4na: &TNuclDataRequest, vdb_err_msg: &mut TVDBErrMsg) -> Option<TByteArray> {
    let mut status = eVdbBlastNoErr;
    let sentinel = req4na.hasSentinelBytes as usize;
    let mut read_id = req4na.readId;
    debug_assert!(req4na.read4na);

    if vdb_data.refSet.is_some() {
        read_id |= REF_SEQ_ID_MASK;
    }
    let seq_length = vdbsrc_get_seq_len(vdb_data, read_id);
    debug_assert!(seq_length != 0);

    let reader = vdb_data.reader_4na.as_ref().expect("the caller has set up the reader").get();
    let ranges = &mut vdb_data.range_list.as_mut()?.ranges;
    // Update the end of the last range
    let last = ranges.last_mut()?;
    *last = seq_length.min(*last as i64 as u64) as i32;

    let Some(mut copy) = CArray::<u8>::zeroed(seq_length as usize + 2 * sentinel) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_CHUNK_SEQ);
        return None;
    };
    let seq = &mut copy[sentinel..][..seq_length as usize];

    // Put fence sentries around all ranges first, since a range's data can overwrite those of the next
    for range in ranges.chunks_exact(2) {
        let (begin, end) = (range[0], range[1]);
        if begin > 0 {
            seq[begin as usize - 1] = FENCE_SENTRY as u8;
        }
        if (end as i64 as u64) < seq_length {
            seq[end as usize] = FENCE_SENTRY as u8;
        }
    }

    for range in ranges.chunks_exact(2) {
        let buf = &mut seq[range[0] as usize..range[1] as usize];
        // Safety: with the size of the buffer
        let rl = unsafe { VdbBlast4naReaderRead(reader, &mut status, read_id, range[0] as usize, buf.as_mut_ptr(), buf.len()) };
        if (status != eVdbBlastNoErr && status != eVdbBlastCircularSequence) || rl == 0 {
            let code = if status == eVdbBlastErr && rl == 0 { eVDBSRC_ID_OUT_OF_RANGE } else { eVDBSRC_READ_4NA_COPY_ERROR };
            vdbsrc_init_error_msg(vdb_err_msg, status, code);
            return None;
        }
        if rl != buf.len() {
            vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_READ_4NA_COPY_ERROR);
            return None;
        }
        if req4na.convertDataToBlastna {
            s_to_blastna(buf);
        }
    }

    if let [first, .., last] = &mut copy[..]
        && req4na.hasSentinelBytes
    {
        *first = kNuclSentinel;
        *last = kNuclSentinel;
    }
    Some(s_byte_array_of_copy(copy, seq_length))
}

fn s_get_seq4na(vdb_data: &TVDBData, req4na: &TNuclDataRequest, vdb_err_msg: &mut TVDBErrMsg) -> Option<TByteArray> {
    let mut status = eVdbBlastNoErr;
    let mut seq_length = 0usize;
    debug_assert!(req4na.read4na);
    let reader = vdb_data.reader_4na.as_ref().expect("the caller has set up the reader").get();

    let data = unsafe { VdbBlast4naReaderData(reader, &mut status, req4na.readId, &mut seq_length) };
    if data.is_null() && status == eVdbBlastChunkedSequence {
        return s_get_seq4na_chunk_seq(vdb_data, req4na, vdb_err_msg);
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
        return None;
    }
    // Safety: the library has this many bases there, until the next call for the reader
    let data = unsafe { core::slice::from_raw_parts(data, seq_length) };

    let sentinel = req4na.hasSentinelBytes as usize;
    let Some(mut copy) = CArray::<u8>::zeroed(seq_length + 2 * sentinel) else {
        vdbsrc_init_error_msg(vdb_err_msg, status, eVDBSRC_NO_MEM_FOR_VDBDATA);
        return None;
    };
    if req4na.hasSentinelBytes {
        copy[0] = kNuclSentinel;
        copy[seq_length + 1] = kNuclSentinel;
    }
    let bases = &mut copy[sentinel..][..seq_length];
    bases.copy_from_slice(data);
    if req4na.convertDataToBlastna {
        s_to_blastna(bases);
    }
    Some(s_byte_array_of_copy(copy, seq_length as u64))
}

/// Read the sequence as 4na data into a new buffer.
pub fn vdbsrc_get_seq4na_copy(vdb_data: &mut TVDBData, req4na: &TNuclDataRequest, vdb_err_msg: &mut TVDBErrMsg) -> Option<TByteArray> {
    if vdb_data.refSet.is_none() {
        s_get_seq4na(vdb_data, req4na, vdb_err_msg)
    } else if vdb_data.range_list.as_ref().is_some_and(|list| list.oid as i64 as u64 == req4na.readId) {
        s_get_seq4na_chunk_seq_partial_fetching(vdb_data, req4na, vdb_err_msg)
    } else {
        s_get_seq4na_chunk_seq(vdb_data, req4na, vdb_err_msg)
    }
}

/// Convert 4na data to a string.
///
/// The only caller asks for no sentinel bytes. With them the original writes past its buffer, so this doesn't take them.
pub fn vdbsrc_convert4na_to_string(d: &TByteArray, req4na: &TNuclDataRequest) -> Option<string> {
    let copy = d.copy.as_ref()?;
    if d.size == 0 || d.basesPerByte != 1 {
        return None;
    }
    assert!(!req4na.hasSentinelBytes);
    // Convert the array of bytes to string
    Some(copy[..d.size as u32 as usize].iter().map(|base| NCBI4NA_TO_IUPACNA[(base & 0x0F) as usize] as u8).collect())
}

/// Get the sequence with the given OID as a string, read as 4na data.
pub fn vdbsrc_get4na_sequence_as_string(vdb_data: &mut TVDBData, oid: u64, vdb_err_msg: &mut TVDBErrMsg) -> Option<string> {
    let req = TNuclDataRequest { read4na: true, copyData: true, hasSentinelBytes: false, convertDataToBlastna: false, readId: oid };

    if vdb_data.reader_4na.is_none() {
        vdbsrc_init4na_reader(vdb_data, vdb_err_msg);
    }
    if vdb_err_msg.isError {
        return None;
    }
    let data_seq = vdbsrc_get_seq4na_copy(vdb_data, &req, vdb_err_msg)?;
    // Convert it to its string representation
    let seq_iupacna = vdbsrc_convert4na_to_string(&data_seq, &req);
    if seq_iupacna.is_none() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_4NA_SEQ_STRING_ERROR);
    }
    seq_iupacna
}

/// Get the sequence with the given OID as a string, read as 2na data.
///
/// The 2na reader can only read in sequential order. The OID is a check that the caller's iteration is in step with that of the library.
pub fn vdbsrc_get2na_sequence_as_string(vdb_data: &TVDBData, oid: u64, vdb_err_msg: &mut TVDBErrMsg) -> Option<string> {
    let req = TNuclDataRequest { read4na: false, copyData: false, hasSentinelBytes: false, convertDataToBlastna: false, readId: oid };
    // The original compares the result with BLAST_SEQSRC_ERROR (-2), which it never is. The conversion then fails for want of data.
    // Safety: the data is that of the reader
    let seq_iupacna = vdbsrc_get_seq2na(vdb_data, &req, vdb_err_msg).and_then(|data_seq| unsafe { vdbsrc_convert2na_to_string(&data_seq) });
    if seq_iupacna.is_none() {
        vdbsrc_init_local_error_msg(vdb_err_msg, eVDBSRC_2NA_SEQ_STRING_ERROR);
    }
    seq_iupacna
}
