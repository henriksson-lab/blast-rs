//! algo/blast/api/seqsrc_seqdb: BlastSeqSrc for a BLAST database.
//!
//! As in the original, exceptions pass through the C core up to the caller of the search.
use super::seqsrc_object::*;
use super::uniform_search::s_unsupported_masking;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::{CSeqDBException, eMalloc};
use core::ffi::CStr;
use core::ptr::{null, null_mut};
use std::ffi::CString;
use std::sync::{Arc, OnceLock};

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
    /// The name of the database, after it was asked for
    name: OnceLock<CString>,
}
type TSeqDBData = SSeqDB_SeqSrc_Data;

impl SSeqDB_SeqSrc_Data {
    fn new(seqdb: Option<Arc<CSeqDB>>, mask_algo_id: i32, mask_type: ESubjectMaskingType, isProtein: bool) -> Self {
        SSeqDB_SeqSrc_Data { seqdb, mask_algo_id, mask_type, copied: false, isProtein, seq_ranges: TSequenceRanges::new(), name: OnceLock::new() }
    }

    /// Make a copy of this object, sharing the same SeqDB object.
    fn clone(&self) -> Self {
        Self::new(self.seqdb.clone(), self.mask_algo_id, self.mask_type, self.isProtein)
    }
}

impl SSeqDB_SeqSrc_Data {
    fn x_seqdb(&self) -> &CSeqDB {
        self.seqdb.as_deref().expect("the core doesn't use sources with errors")
    }

    /// Assigns next chunk of the database to the sequence source iterator.
    fn x_get_next_chunk(&self, itr: &mut CSeqSrcItr) -> Result<i32, CException> {
        let mut oid_list = vec![];
        loop {
            let [mut begin, mut end] = itr.oid_range;
            let chunk_type = self.x_seqdb().get_next_oid_chunk(&mut begin, &mut end, itr.chunk_sz as i32, &mut oid_list, None)?;
            itr.set_oid_range([begin, end]);

            if end <= begin {
                return Ok(BLAST_SEQSRC_EOF);
            }

            if chunk_type == EOidListType::eOidRange {
                itr.set_itr_type(eOidRange);
                itr.set_current_pos(begin as u32);
                return Ok(BLAST_SEQSRC_SUCCESS);
            }

            // An empty list: the next chunk (the original calls itself).
            if !oid_list.is_empty() {
                itr.set_oid_list(&oid_list);
                itr.set_current_pos(0);
                return Ok(BLAST_SEQSRC_SUCCESS);
            }
        }
    }
}

impl ISeqSrc for TSeqDBData {
    const kIsDatabase: bool = true;

    /// Creates a new reference to the CSeqDB object.
    fn copy(&self) -> Self {
        self.clone()
    }

    fn get_max_length(&self) -> i32 {
        self.x_seqdb().get_max_length()
    }

    fn get_min_length(&self) -> i32 {
        self.x_seqdb().get_min_length()
    }

    /// Sets the number of threads for MT mode
    fn set_number_of_threads(&self, n: i32) -> Result<(), CException> {
        self.x_seqdb().set_number_of_threads(n, false)
    }

    fn get_num_seqs(&self) -> i32 {
        self.x_seqdb().get_num_seqs()
    }

    /// Zero if there is no such number.
    fn get_num_seqs_stats(&self) -> i32 {
        self.x_seqdb().get_num_seqs_stats()
    }

    fn get_tot_len(&self) -> i64 {
        self.x_seqdb().get_total_length() as i64
    }

    /// Zero if there is no such length.
    fn get_tot_len_stats(&self) -> i64 {
        self.x_seqdb().get_total_length_stats() as i64
    }

    fn get_avg_length(&self) -> i32 {
        (self.get_tot_len() / self.get_num_seqs().max(1) as i64) as i32
    }

    /// Retrieves the name of the BLAST database.
    fn get_name(&self) -> &CStr {
        self.name.get_or_init(|| CString::new(self.x_seqdb().get_db_name_list().as_slice()).unwrap_or_default())
    }

    fn get_is_prot(&self) -> bool {
        self.isProtein
    }

    /// Determine if partial fetching should be enabled
    fn get_supports_partial_fetching(&self) -> bool {
        // If longest sequence is below this we quit
        const kMaxLengthCutoff: i32 = 5000;
        // If average length is below this amount we quit
        const kAvgLengthCutoff: i32 = 2048;
        !self.isProtein && self.get_max_length() >= kMaxLengthCutoff && self.get_avg_length() >= kAvgLengthCutoff
    }

    /// Set sequence ranges for partial fetching
    fn set_ranges(&self, oid: i32, ranges: &[[i32; 2]]) -> Result<(), CException> {
        self.x_seqdb().set_offset_ranges(oid, &ranges.iter().map(|r| (r[0], r[1])).collect(), false, false)
    }

    fn get_sequence(&mut self, args: &mut CSeqSrcArg) -> Result<i32, CException> {
        let datap = self;
        let seqdb = datap.seqdb.as_deref().expect("the core doesn't use sources with errors");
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
        args.clean_sequence();

        // This occurs if the pre-selection of partial sequence in the traceback stage was too small to
        // perform re-evaluation of statistics. Only occurs for nucleotide sequences.
        if args.reset_ranges != 0 && !datap.isProtein {
            args.free_ranges();
        }

        let mut buf: *const u8 = null();
        let len;
        if datap.copied {
            let mut copy: *mut u8 = null_mut();
            let masks = if datap.mask_type == eHardSubjMasking { Some(&mut datap.seq_ranges) } else { None };
            if let Some(ranges) = args.get_ranges()
                && !datap.isProtein
            {
                let mut partial_ranges = TSequenceRanges::new();
                for r in ranges {
                    partial_ranges.push_back(TOffsetPair { first: r[0] as u32, second: r[1] as u32 });
                }
                len = seqdb.get_ambig_partial_seq(oid, &mut copy, has_sentinel_byte as i32, eMalloc, &mut partial_ranges, masks)?;
            } else {
                len = seqdb.get_ambig_seq_alloc(oid, &mut copy, has_sentinel_byte as i32, eMalloc, masks)?;
            }
            buf = copy;
        } else {
            len = seqdb.get_sequence(oid, &mut buf)?;
        }

        if len <= 0 {
            return Ok(BLAST_SEQSRC_ERROR);
        }

        // The tables of the search have nothing for other values, and the original reads outside them.
        // Safety: the database gave a sequence of this length
        let residues = unsafe { core::slice::from_raw_parts(if datap.copied && has_sentinel_byte { buf.add(1) } else { buf }, len as usize) };
        if datap.isProtein && residues.iter().fold(0, |m, &r| r.max(m)) >= BLASTAA_SIZE as u8 {
            if datap.copied {
                // Safety: this is what `eMalloc` is for
                unsafe { libc::free(buf.cast_mut().cast()) };
            }
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: the database is damaged, a sequence has unknown residues");
        }

        // Safety: the database keeps the buffer until it's given back in `release_sequence()`, and a copy is the structure's
        unsafe { args.set_sequence(buf, len, datap.copied) };
        let copied = datap.copied;
        args.with_seq(|seq| {
            // If there is no sentinel byte, and buffer is allocated, i.e. this is the traceback stage of a
            // translated search, set "sequence" to the same position as "sequence_start".
            if copied && !has_sentinel_byte {
                seq.sequence = seq.sequence_start;
            }

            // For preliminary stage, even though sequence buffer is not allocated, we set
            // sequence_allocated to TRUE, so that it is released.
            if !copied {
                seq.sequence_allocated = TRUE;
            }

            seq.oid = oid;
        });

        // By the time seq_ranges is used, it has a padding element at both ends.
        // Safety: this object keeps the ranges until the next sequence
        if datap.mask_type != eNoSubjMasking && !unsafe { args.set_seq_ranges(&mut datap.seq_ranges, datap.mask_type) } {
            return Ok(BLAST_SEQSRC_ERROR);
        }

        Ok(BLAST_SEQSRC_SUCCESS)
    }

    /// Returns the memory allocated for the sequence buffer to the CSeqDB interface.
    fn release_sequence(&self, args: &mut CSeqSrcArg) {
        // Safety: `get_sequence()` set the pointers
        args.with_seq(|seq| unsafe {
            if seq.sequence_start_allocated != 0 {
                if self.copied {
                    sfree!(seq.sequence_start);
                }
                seq.sequence_start_allocated = FALSE;
                seq.sequence_start = null_mut();
            }
            if seq.sequence_allocated != 0 {
                if self.copied {
                    sfree!(seq.sequence);
                } else {
                    self.x_seqdb().ret_sequence(&mut seq.sequence.cast_const());
                }
                seq.sequence_allocated = FALSE;
                seq.sequence = null_mut();
            }
        });
        args.free_ranges();
    }

    fn get_seq_len(&self, oid: i32) -> Result<i32, CException> {
        self.x_seqdb().get_seq_length(oid)
    }

    /// Finds the next not searched ordinal id in the iterator over BLAST database.
    fn iterator_next(&self, itr: &mut CSeqSrcItr) -> Result<i32, CException> {
        // If internal iterator is uninitialized/invalid, retrieve the next chunk from the BlastSeqSrc
        if itr.current_pos == u32::MAX {
            let status = self.x_get_next_chunk(itr)?;
            if status == BLAST_SEQSRC_ERROR || status == BLAST_SEQSRC_EOF {
                return Ok(status);
            }
        }

        let current_pos = itr.current_pos;
        let (retval, last_pos);
        if itr.itr_type == eOidRange {
            retval = current_pos as i32;
            last_pos = itr.oid_range[1] as u32;
        } else if itr.itr_type == eOidList {
            retval = itr.get_oid_list()[current_pos as usize];
            last_pos = itr.chunk_sz;
        } else {
            eprintln!("Invalid iterator type: {}", itr.itr_type);
            ncbi_toolkit::corelib::ncbiexpt::abort();
        }

        // invalidate internal iteration at the end
        itr.set_current_pos(if current_pos + 1 >= last_pos { u32::MAX } else { current_pos + 1 });
        Ok(retval)
    }

    /// Resets CSeqDB's internal chunk bookmark
    fn reset_chunk_iterator(&self) {
        let seqdb = self.x_seqdb();
        seqdb.reset_internal_chunk_bookmark();
        seqdb.flush_offset_range_cache();
    }
}

/// Initialize the sequence source structure from a database name, for the ordinal ids from `first_seq` to `last_seq`.
pub fn seq_db_blast_seq_src_init_name(dbname: &string, is_prot: bool, first_seq: u32, last_seq: u32, mask_algo_id: i32, mask_type: ESubjectMaskingType) -> *mut BlastSeqSrc {
    let mut datap = TSeqDBData::new(None, mask_algo_id, mask_type, is_prot);

    let open = |datap: &mut TSeqDBData| -> Result<(), CException> {
        let seqdb = Arc::new(CSeqDB::new(dbname, if is_prot { ESeqType::eProtein } else { ESeqType::eNucleotide }, None, None)?);
        seqdb.set_iteration_range(first_seq as i32, last_seq as i32);
        datap.seqdb = Some(seqdb.clone());

        // Validate that the masking algorithm is supported
        if datap.mask_algo_id > 0 {
            let mut supported_algorithms = vec![];
            seqdb.get_available_mask_algorithms(&mut supported_algorithms)?;
            if !supported_algorithms.contains(&datap.mask_algo_id) {
                return Err(CException::new(file!(), line!(), "runtime_error", 0, s_unsupported_masking(datap.mask_algo_id, is_prot, dbname)));
            }
        }
        Ok(())
    };
    // `ReportThis(eDPF_ErrCodeExplanation)` has the message only.
    let error = open(&mut datap).err().map(|e| e.get_msg().clone());
    seq_src_new(datap, error)
}

/// Initialize the sequence source structure from an open database.
pub fn seq_db_blast_seq_src_init(seqdb: Arc<CSeqDB>, mask_algo_id: i32, mask_type: ESubjectMaskingType) -> Result<*mut BlastSeqSrc, CException> {
    let is_protein = seqdb.get_sequence_type()? == ESeqType::eProtein;
    Ok(seq_src_new(TSeqDBData::new(Some(seqdb), mask_algo_id, mask_type, is_protein), None))
}
