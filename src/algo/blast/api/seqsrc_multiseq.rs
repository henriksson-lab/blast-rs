//! algo/blast/api/seqsrc_multiseq: BlastSeqSrc for subjects given as a vector of Seq-locs.
use super::blast_objmgr_tools::setup_subjects;
use super::blast_aux::CBLAST_SequenceBlk;
use super::seqsrc_object::*;
use super::sseqloc::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::eNa_strand_both;
use core::ffi::c_char;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// Contains information about all sequences in a set.
struct CMultiSeqInfo {
    /// Are these sequences protein or nucleotide?
    m_ibIsProt: bool,
    /// Vector of sequence blocks
    m_ivSeqBlkVec: Vec<CBLAST_SequenceBlk>,
    /// Length of the longest sequence in this set
    m_iMaxLength: AtomicU32,
    /// Average length of sequences in this set
    m_iAvgLength: AtomicU32,
    /// Total length of sequences in this set
    m_iTotalLength: i64,
}

/// Sets up subjects, for translated ones with both strands; their own strand goes to `subject_strand`.
/// The original has this code here and in seqsrc_query_factory.cpp.
pub(super) fn s_setup_subjects(seq_vector: &Arc<TSeqLocVector>, program: EBlastProgramType, seqblk_vec: &mut Vec<CBLAST_SequenceBlk>, max_length: &mut u32) -> Result<(), CException> {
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
    for (blk, strand) in seqblk_vec.iter_mut().zip(strand_v) {
        blk.set_subject_strand(strand);
    }
    Ok(())
}

impl CMultiSeqInfo {
    fn new(seq_vector: &Arc<TSeqLocVector>, program: EBlastProgramType, dbscan_mode: bool) -> Result<Self, CException> {
        let mut r = CMultiSeqInfo { m_ibIsProt: blast_subject_is_protein(program) != 0, m_ivSeqBlkVec: vec![], m_iMaxLength: AtomicU32::new(0), m_iAvgLength: AtomicU32::new(0), m_iTotalLength: 0 };
        s_setup_subjects(seq_vector, program, &mut r.m_ivSeqBlkVec, r.m_iMaxLength.get_mut())?;

        if dbscan_mode {
            r.m_iTotalLength = r.m_ivSeqBlkVec.iter().map(|iter| iter.length() as i64).sum();
        }
        Ok(r)
    }

    fn get_num_seqs(&self) -> u32 {
        self.m_ivSeqBlkVec.len() as u32
    }

    fn get_seq_blk(&self, index: i32) -> &CBLAST_SequenceBlk {
        &self.m_ivSeqBlkVec[index as usize]
    }
}

/// `CRef<CMultiSeqInfo>`, empty if there was an error
type THandle = Option<Arc<CMultiSeqInfo>>;

fn s_seq_info(handle: &THandle) -> &CMultiSeqInfo {
    handle.as_deref().expect("the core doesn't use sources with errors")
}

impl ISeqSrc for THandle {
    /// Creates a new reference to the CMultiSeqInfo object.
    fn copy(&self) -> Self {
        self.clone()
    }

    fn get_max_length(&self) -> i32 {
        let seq_info = s_seq_info(self);
        let mut retval = seq_info.m_iMaxLength.load(Relaxed) as i32;
        if retval > 0 {
            return retval;
        }
        retval = 0;
        for blk in &seq_info.m_ivSeqBlkVec {
            retval = retval.max(blk.length());
        }
        seq_info.m_iMaxLength.store(retval as u32, Relaxed);
        retval
    }

    fn get_min_length(&self) -> i32 {
        let mut retval = i32::MAX;
        for blk in &s_seq_info(self).m_ivSeqBlkVec {
            retval = retval.min(blk.length());
        }
        retval.max(BLAST_SEQSRC_MINLENGTH)
    }

    fn get_avg_length(&self) -> i32 {
        let seq_info = s_seq_info(self);
        let avg_length = seq_info.m_iAvgLength.load(Relaxed);
        if avg_length > 0 {
            return avg_length as i32;
        }
        let num_seqs = seq_info.get_num_seqs();
        if num_seqs == 0 {
            return 0;
        }
        let total_length: i64 = seq_info.m_ivSeqBlkVec.iter().map(|blk| blk.length() as i64).sum();
        let avg_length = (total_length / num_seqs as i64) as u32;
        seq_info.m_iAvgLength.store(avg_length, Relaxed);
        avg_length as i32
    }

    fn get_num_seqs(&self) -> i32 {
        s_seq_info(self).get_num_seqs() as i32
    }

    /// Returns 0 as the total length, indicating that this is NOT a database, unless in database scanning mode.
    fn get_tot_len(&self) -> i64 {
        s_seq_info(self).m_iTotalLength
    }

    fn get_is_prot(&self) -> bool {
        s_seq_info(self).m_ibIsProt
    }

    fn get_sequence(&mut self, args: &mut CSeqSrcArg) -> Result<i32, CException> {
        let seq_info = s_seq_info(self);
        if seq_info.get_num_seqs() == 0 {
            return Ok(BLAST_SEQSRC_ERROR);
        }

        let index = args.oid;
        if index >= seq_info.get_num_seqs() as i32 {
            return Ok(BLAST_SEQSRC_EOF);
        }
        args.copy_seq_blk(seq_info.get_seq_blk(index));
        Ok(BLAST_SEQSRC_SUCCESS)
    }

    fn release_sequence(&self, args: &mut CSeqSrcArg) {
        args.free_sequence_start();
    }

    fn get_seq_len(&self, oid: i32) -> Result<i32, CException> {
        Ok(s_seq_info(self).get_seq_blk(oid).length())
    }

    fn iterator_next(&self, itr: &mut CSeqSrcItr) -> Result<i32, CException> {
        Ok(itr.next_index(s_seq_info(self).get_num_seqs()))
    }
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

/// Initialize the sequence source structure from a TSeqLocVector. `dbscan_mode`: database mode (not pairwise)
pub fn multi_seq_blast_seq_src_init(seq_vector: Arc<TSeqLocVector>, program: EBlastProgramType, dbscan_mode: bool) -> *mut BlastSeqSrc {
    match CMultiSeqInfo::new(&seq_vector, program, dbscan_mode) {
        Ok(info) => seq_src_new::<THandle>(Some(Arc::new(info)), None),
        Err(e) => seq_src_new::<THandle>(None, Some(e.what())),
    }
}
