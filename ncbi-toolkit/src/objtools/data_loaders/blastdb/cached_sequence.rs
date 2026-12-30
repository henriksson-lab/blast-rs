//! objtools/data_loaders/blastdb/cached_sequence: a sequence of the database as a Seq-entry, with its
//! data in parts that are loaded later.
use super::blastdb_adapter::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::*;
use crate::objmgr::seq_map::{CChunk, IChunkLoader};
use crate::objtools::blast::seqdb_reader::r#impl::seqdbvol::extract_blast_defline;
use crate::objtools::blast::seqdb_reader::seqdb::ESeqType;
use std::sync::Arc;

/// Manages a chunk of sequence data.
pub struct CCachedSequence {
    /// The bioseq of the entry, `m_TSE`
    m_Bioseq: CBioseq,
    /// Length of our sequence
    m_Length: TSeqPos,
    /// BLAST database handle
    m_BlastDb: Arc<dyn IBlastDbAdapter>,
    /// Locates this sequence within m_BlastDb
    m_OID: i32,
    /// This indicates whether the sequence slices should be of fixed size or should they grow
    m_UseFixedSizeSlices: bool,
    m_SliceSize: TSeqPos,
}

impl CCachedSequence {
    /// Construct and pre-process a sequence
    pub fn new(db: Arc<dyn IBlastDbAdapter>, idh: &CSeq_id, oid: i32, use_fixed_size_slices: bool, slice_size: TSeqPos) -> Result<Self, CException> {
        let length = db.get_seq_length(oid)? as TSeqPos;
        let mut bioseq = deref(db.get_bioseq_no_data(oid, ZERO_GI, Some(idh))?)?;
        debug_assert!(bioseq.get_first_id().is_some());
        bioseq.inst.length = Some(length);
        bioseq.inst.mol = if db.get_sequence_type()? == ESeqType::eProtein { CSeq_inst::eMol_aa } else { CSeq_inst::eMol_na };
        Ok(CCachedSequence { m_Bioseq: bioseq, m_Length: length, m_BlastDb: db, m_OID: oid, m_UseFixedSizeSlices: use_fixed_size_slices, m_SliceSize: slice_size })
    }

    /// Add this sequence's identifiers to idmap
    pub fn register_ids(&self, mut add: impl FnMut(&CSeq_id, i32)) -> Result<(), CException> {
        let ids = s_extract_seq_ids(&self.m_Bioseq)?;
        for seqid in if ids.is_empty() { &self.m_Bioseq.id } else { &ids } {
            add(seqid, self.m_OID);
        }
        Ok(())
    }

    /// Performs the "split" of the sequence data; gives the entry and the parts to load.
    pub fn split_seq_data(mut self) -> Result<(CSeq_entry, Vec<Arc<CChunk>>), CException> {
        let mut chunks = vec![];
        if self.m_Length <= kFastSequenceLoadSize && self.m_SliceSize != kRmtSequenceSliceSize {
            // single sequence, added now; N/A for remote BLAST loader
            self.m_Bioseq.inst.repr = CSeq_inst::eRepr_raw;
            self.m_Bioseq.inst.seq_data = Some(self.m_BlastDb.get_sequence(self.m_OID, 0, self.m_Length as i32)?);
        } else if self.m_Length <= self.m_SliceSize {
            // single sequence chunk
            self.m_Bioseq.inst.repr = CSeq_inst::eRepr_raw;
            chunks.push(self.x_add_split_seq_chunk(0, self.m_Length));
        } else {
            let mut delta = vec![];
            let mut slice_size = self.m_SliceSize;
            let mut pos = 0;
            while pos < self.m_Length {
                let mut end = self.m_Length;
                if end - pos > slice_size {
                    end = pos + slice_size;
                }
                chunks.push(self.x_add_split_seq_chunk(pos, end));
                delta.push(CDelta_seq::e_Literal(CSeq_literal { length: end - pos, ..Default::default() }));
                pos = pos.saturating_add(slice_size);
                if !self.m_UseFixedSizeSlices {
                    slice_size *= kSliceGrowthFactor;
                }
            }
            self.m_Bioseq.inst.repr = CSeq_inst::eRepr_delta;
            self.m_Bioseq.inst.ext = Some(CSeq_ext::e_Delta(CDelta_ext(delta)));
        }
        Ok((CSeq_entry::e_Seq(self.m_Bioseq), chunks))
    }

    /// Create an 'empty' chunk that knows where its data is
    fn x_add_split_seq_chunk(&self, begin: TSeqPos, end: TSeqPos) -> Arc<CChunk> {
        Arc::new(CChunk::new(Box::new(SSeqDataChunk { m_BlastDb: self.m_BlastDb.clone(), oid: self.m_OID, begin, end })))
    }
}

/// `CreateSeqDataChunk`: loads a part of a sequence
struct SSeqDataChunk {
    m_BlastDb: Arc<dyn IBlastDbAdapter>,
    oid: i32,
    begin: TSeqPos,
    end: TSeqPos,
}

impl IChunkLoader for SSeqDataChunk {
    fn load(&self) -> Result<CSeq_data, CException> {
        self.m_BlastDb.get_sequence(self.oid, self.begin as i32, self.end as i32)
    }

    fn get_batch_loader(&self) -> Option<*const ()> {
        self.m_BlastDb.loads_in_batches().then_some(Arc::as_ptr(&self.m_BlastDb) as *const ())
    }

    fn get_place(&self) -> (i32, TSeqPos, TSeqPos) {
        (self.oid, self.begin, self.end)
    }

    fn get_chunks(&self, places: &[(i32, TSeqPos, TSeqPos)]) -> Result<Vec<CSeq_data>, CException> {
        let ranges: Vec<_> = places.iter().map(|&(oid, begin, end)| (oid, begin as i32, end as i32)).collect();
        self.m_BlastDb.get_sequence_batch(&ranges)
    }
}

/// Extracts all the Seq-ids of the deflines that are stored in the Bioseq
fn s_extract_seq_ids(bioseq: &CBioseq) -> Result<Vec<CSeq_id>, CException> {
    let blast_deflines = extract_blast_defline(bioseq.descr.as_ref())?;
    Ok(blast_deflines.map_or(vec![], |x| x.0.into_iter().flat_map(|one_defline| one_defline.seqid).collect()))
}
