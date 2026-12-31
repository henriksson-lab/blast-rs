//! algo/blast/api/seqsrc_query_factory: BlastSeqSrc for subjects given by a query factory.
//!
//! Set-up of subject sequences, which is the same as in seqsrc_multiseq.cpp, is used from there.
use super::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use super::blast_exception::CBlastException;
use super::blast_aux::CBLAST_SequenceBlk;
use super::blast_setup::*;
use super::query_data::IQueryFactory;
use super::seqsrc_multiseq::s_setup_subjects;
use super::seqsrc_object::*;
use super::sseqloc::TSeqLocVector;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_seqsrc::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

/// Contains information about all sequences in a set.
struct CQueryFactoryInfo {
    /// Are these sequences protein or nucleotide?
    m_IsProt: bool,
    /// Vector of sequence blocks
    m_SeqBlkVector: Vec<CBLAST_SequenceBlk>,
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
    fn x_new(program: EBlastProgramType) -> Self {
        CQueryFactoryInfo { m_IsProt: blast_subject_is_protein(program) != 0, m_SeqBlkVector: vec![], m_MaxLength: 0, m_MinLength: 1, m_AvgLength: AtomicU32::new(0), m_NumSeqs: 0 }
    }

    /// Constructor from a query factory
    fn from_query_factory(query_factory: &dyn IQueryFactory, program: EBlastProgramType) -> Result<Self, CException> {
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
    fn from_seq_locs(subj_seqs: &Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<Self, CException> {
        let mut r = Self::x_new(program);
        r.m_NumSeqs = subj_seqs.len() as u32;
        s_setup_subjects(subj_seqs, program, &mut r.m_SeqBlkVector, &mut r.m_MaxLength)?;
        debug_assert!(!r.m_SeqBlkVector.is_empty());
        Ok(r)
    }

    /// `None` where the original throws `out_of_range`
    fn get_seq_blk(&self, index: u32) -> Option<&CBLAST_SequenceBlk> {
        if index >= self.m_NumSeqs { None } else { Some(&self.m_SeqBlkVector[index as usize]) }
    }
}

type THandle = Option<Arc<CQueryFactoryInfo>>;

fn s_seq_info(handle: &THandle) -> &CQueryFactoryInfo {
    handle.as_deref().expect("the core doesn't use sources with errors")
}

impl ISeqSrc for THandle {
    /// Creates a new reference to the CQueryFactoryInfo object.
    fn copy(&self) -> Self {
        self.clone()
    }

    fn get_max_length(&self) -> i32 {
        s_seq_info(self).m_MaxLength as i32
    }

    /// Always 1
    fn get_min_length(&self) -> i32 {
        s_seq_info(self).m_MinLength as i32
    }

    fn get_avg_length(&self) -> i32 {
        let seq_info = s_seq_info(self);
        if seq_info.m_AvgLength.load(Relaxed) == 0 {
            let num_seqs = seq_info.m_NumSeqs;
            debug_assert!(num_seqs > 0);
            let total_length: i64 = seq_info.m_SeqBlkVector[..num_seqs as usize].iter().map(|blk| blk.length() as i64).sum();
            seq_info.m_AvgLength.store((total_length / num_seqs as i64) as u32, Relaxed);
        }
        seq_info.m_AvgLength.load(Relaxed) as i32
    }

    fn get_num_seqs(&self) -> i32 {
        s_seq_info(self).m_NumSeqs as i32
    }

    /// Returns 0 as the total length, indicating that this is NOT a database!
    fn get_tot_len(&self) -> i64 {
        0
    }

    fn get_is_prot(&self) -> bool {
        s_seq_info(self).m_IsProt
    }

    fn get_sequence(&mut self, args: &mut CSeqSrcArg) -> Result<i32, CException> {
        let seq_info = s_seq_info(self);
        if seq_info.m_NumSeqs == 0 {
            return Ok(BLAST_SEQSRC_ERROR);
        }

        let Some(seq_blk) = seq_info.get_seq_blk(args.oid as u32) else {
            return Ok(BLAST_SEQSRC_EOF);
        };
        args.copy_seq_blk(seq_blk);
        Ok(BLAST_SEQSRC_SUCCESS)
    }

    fn release_sequence(&self, args: &mut CSeqSrcArg) {
        args.free_sequence_start();
    }

    fn get_seq_len(&self, oid: i32) -> Result<i32, CException> {
        Ok(s_seq_info(self).get_seq_blk(oid as u32).expect("a sequence of the set").length())
    }

    fn iterator_next(&self, itr: &mut CSeqSrcItr) -> Result<i32, CException> {
        Ok(itr.next_index(s_seq_info(self).m_NumSeqs))
    }
}

fn s_query_factory_blast_seq_src_init(info: Result<CQueryFactoryInfo, CException>) -> *mut BlastSeqSrc {
    match info {
        Ok(info) => seq_src_new::<THandle>(Some(Arc::new(info)), None),
        Err(e) => seq_src_new::<THandle>(None, Some(e.what())),
    }
}

/// Initialize the sequence source structure from a query factory.
pub fn query_factory_blast_seq_src_init(query_factory: Option<Arc<dyn IQueryFactory>>, program: EBlastProgramType) -> Result<*mut BlastSeqSrc, CException> {
    let Some(query_factory) = query_factory else {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Must provide either a query factory or subject sequences");
    };
    Ok(s_query_factory_blast_seq_src_init(CQueryFactoryInfo::from_query_factory(&*query_factory, program)))
}

/// Initialize the sequence source structure from subject sequences.
pub fn query_factory_blast_seq_src_init_seq_locs(subj_seqs: Arc<TSeqLocVector>, program: EBlastProgramType) -> Result<*mut BlastSeqSrc, CException> {
    if subj_seqs.is_empty() {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Must provide either a query factory or subject sequences");
    }
    Ok(s_query_factory_blast_seq_src_init(CQueryFactoryInfo::from_seq_locs(&subj_seqs, program)))
}
