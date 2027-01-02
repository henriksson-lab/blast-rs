//! Port of `include/algo/blast/vdb/seqsrc_vdb.h` and `src/algo/blast/vdb/seqsrc_vdb.c` (NCBI BLAST+ 2.17.0): the BlastSeqSrc for SRA runs.
use std::sync::Mutex;
use crate::algo::blast::core::c_array::SeqBytes;
use crate::algo::blast::core::c_array::CText;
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
use std::ffi::{CStr, CString};

/// -1 for numbers that don't fit
fn s_overflow4(retval: u64) -> i32 {
    if retval > i32::MAX as u64 { VDBSRC_OVERFLOW_RV } else { retval as i32 }
}

/// The data, which the core's reads change, and the names of the runs, which it borrows
pub struct SVDBSource {
    names: Option<CText>,
    pub data: Mutex<TVDBData>,
}

impl From<Box<TVDBData>> for SVDBSource {
    fn from(data: Box<TVDBData>) -> Self {
        SVDBSource { names: if data.isInitialized { data.names.clone() } else { None }, data: Mutex::new(*data) }
    }
}

impl BlastSeqSrcImpl for SVDBSource {
    /// Retrieves the number of sequences.
    fn get_num_seqs(&self) -> i32 {
        let vdb_data = &*self.data.lock().unwrap_or_else(|e| e.into_inner());
        s_overflow4(if vdb_data.isInitialized { vdb_data.numSeqs } else { 0 })
    }

    /// Retrieves the length of the longest sequence.
    fn get_max_seq_len(&self) -> i32 {
        let vdb_data = &*self.data.lock().unwrap_or_else(|e| e.into_inner());
        s_overflow4(if vdb_data.isInitialized { vdbsrc_get_max_seq_len(vdb_data) } else { 0 })
    }

    /// Retrieves the average length of the sequences.
    fn get_avg_seq_len(&self) -> i32 {
        let vdb_data = &*self.data.lock().unwrap_or_else(|e| e.into_inner());
        s_overflow4(if vdb_data.isInitialized { vdbsrc_get_avg_seq_len(vdb_data) } else { 0 })
    }

    /// Retrieves the total length of the sequences.
    fn get_tot_len(&self) -> i64 {
        let vdb_data = &*self.data.lock().unwrap_or_else(|e| e.into_inner());
        let retval = if vdb_data.isInitialized { vdbsrc_get_tot_seq_len(vdb_data) } else { 0 };
        if retval > i64::MAX as u64 { VDBSRC_OVERFLOW_RV as i64 } else { retval as i64 }
    }

    /// Retrieves the names of the runs.
    fn get_name(&self) -> &CStr {
        self.names.as_deref().unwrap_or_default()
    }

    /// Retrieves the sequence with the OID and in the encoding of `args`.
    fn get_sequence(&self, args: &mut BlastSeqSrcGetSeqArg) -> i16 {
        let error = BLAST_SEQSRC_ERROR as i16;
        let vdb_data = &mut *self.data.lock().unwrap_or_else(|e| e.into_inner());
        let mut vdb_err_msg = kEmptyErrorMsg;
        let oid: oid_t = args.oid;
        let encoding = args.encoding;

        // Clean the sequence block
        if let Some(seq) = &mut args.seq {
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
        // Safety: the library keeps the data until the next sequence of this reader
        let lent = unsafe { SeqBytes::lent(byte_array.data, byte_array.size as usize) };
        let buffer = byte_array.copy.take().map_or(SequenceBuffer::Lent(lent), SequenceBuffer::Allocated);
        blast_set_up_seq_blk_new(buffer, byte_array.basesTotal as i32, &mut args.seq);
        if let Some(seq) = &mut args.seq {
            seq.oid = oid;
            if buffer_alloc {
                // If there are no sentinel bytes, the sequence starts with the buffer
                if !req.hasSentinelBytes {
                    seq.sequence = seq.sequence_start.clone();
                }
            } else if !req.read4na {
                seq.bases_offset = 4 - byte_array.basesFirstByte;
                seq.length += seq.bases_offset as i32;
            }
            retval = BLAST_SEQSRC_SUCCESS as i16;
        }
        retval
    }

    /// Retrieves the length of the sequence with the given OID.
    fn get_seq_len(&self, oid: i32) -> i32 {
        s_overflow4(vdbsrc_get_seq_len(&mut self.data.lock().unwrap_or_else(|e| e.into_inner()), oid as i64 as u64))
    }

    /// Deallocates the sequence buffer.
    fn release_sequence(&self, args: &mut BlastSeqSrcGetSeqArg) {
        let vdb_data = &mut *self.data.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(seq) = &mut args.seq {
            blast_sequence_blk_clean(seq);
        }
        if vdb_data.range_list.as_ref().is_some_and(|list| args.oid == list.oid) {
            vdb_data.range_list = None;
        }
    }

    /// Gets the next sequence for the iterator, whose data the 2na reader then has.
    fn iter_next(&self, itr: &mut BlastSeqSrcIterator) -> i32 {
        let vdb_data = &mut *self.data.lock().unwrap_or_else(|e| e.into_inner());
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
        itr.current_pos = read_id as u32;
        read_id as i32
    }

    /// Resets the internal chunk bookmark iterator: nothing to do.
    fn reset_chunk_iterator(&self) {}

    /// Number of sequences for statistics: not known
    fn get_num_seqs_stats(&self) -> i32 {
        0
    }

    /// Total length for statistics: not known
    fn get_tot_len_stats(&self) -> i64 {
        0
    }

    /// Whether the sequences are proteins
    fn get_is_prot(&self) -> Boolean {
        vdbsrc_get_is_protein(&self.data.lock().unwrap_or_else(|e| e.into_inner())) as Boolean
    }

    /// Copies the data of the source, for another thread.
    fn copy(&self) -> Option<Box<dyn BlastSeqSrcImpl>> {
        Some(Box::new(SVDBSource::from(vdbsrc_copy_data(&self.data.lock().unwrap_or_else(|e| e.into_inner()), &mut kEmptyErrorMsg.clone())?)))
    }

    /// Whether parts of sequences can be read: only for reference sequences
    fn get_supports_partial_fetching(&self) -> Boolean {
        self.data.lock().unwrap_or_else(|e| e.into_inner()).refSet.is_some() as Boolean
    }

    /// Sets the parts to read of a sequence.
    fn set_seq_range(&self, args: &mut BlastSeqSrcSetRangesArg) {
        let vdb_data = &mut *self.data.lock().unwrap_or_else(|e| e.into_inner());
        let num_ranges = args.num_ranges;
        vdb_data.range_list =
            (num_ranges > 0).then(|| TVDBPartialFetchingRanges { oid: args.oid, ranges: args.ranges[..2 * num_ranges as usize].to_vec() });
    }
}

/// Initialize the VDB Blast Sequence Source structure.
pub fn sra_blast_seq_src_init(
    vdb_run_accessions: &[CString], is_protein: bool, excluded_runs: &mut [bool], status: &mut u32, is_csra: bool, include_filtered_reads: bool,
) -> Box<BlastSeqSrc> {
    let mut vdb_args = TVDBNewArgs {
        vdbRunAccessions: vdb_run_accessions,
        isProtein: is_protein,
        isRunExcluded: excluded_runs,
        status: 0,
        isCSRA: is_csra,
        includeFilteredReads: include_filtered_reads,
    };
    let mut vdb_err_msg = kEmptyErrorMsg;
    let mut vdb_data = vdbsrc_new_data();
    if is_csra {
        vdbsrc_init_csra_data(&mut vdb_data, &mut vdb_args, &mut vdb_err_msg, true);
    } else {
        vdbsrc_init_data(&mut vdb_data, &mut vdb_args, &mut vdb_err_msg, true);
    }
    *status = vdb_args.status;
    if vdb_data.isInitialized {
        BlastSeqSrc::new(Some(Box::new(SVDBSource::from(vdb_data))), None)
    } else {
        BlastSeqSrc::new(None, Some(vdbsrc_format_error_msg(&vdb_err_msg)))
    }
}
