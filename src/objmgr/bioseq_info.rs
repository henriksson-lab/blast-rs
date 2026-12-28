//! objmgr/impl/bioseq_info: a Bioseq in a scope, with the sets around it and the other sequences of
//! its top level entry (`CTSE_Info`).
use super::objmgr_exception::CObjMgrException;
use super::seq_map::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::*;
use std::any::Any;
use std::sync::atomic::{AtomicBool, Ordering::Release};
use std::sync::{Arc, OnceLock};

pub struct CBioseq_Info {
    m_Bioseq: *const CBioseq,
    /// from the inside out
    m_Parents: Vec<*const CBioseq_set>,
    /// all sequences of the entry
    m_TSE: Arc<Vec<*const CBioseq>>,
    m_Owner: Arc<dyn Any + Send + Sync>,
    m_Chunks: Vec<Arc<CChunk>>,
    m_SeqMap: OnceLock<Arc<CSeqMap>>,
    /// `HasResolvedBioseq`: a handle was made for it
    pub(super) m_Resolved: AtomicBool,
}

// The pointers are into m_Owner, which nobody changes.
unsafe impl Send for CBioseq_Info {}
unsafe impl Sync for CBioseq_Info {}

impl CBioseq_Info {
    /// All pointers must be into `owner`.
    pub(super) fn new(seq: *const CBioseq, parents: Vec<*const CBioseq_set>, tse: Arc<Vec<*const CBioseq>>, owner: Arc<dyn Any + Send + Sync>, chunks: Vec<Arc<CChunk>>) -> Self {
        CBioseq_Info {
            m_Bioseq: seq,
            m_Parents: parents,
            m_TSE: tse,
            m_Owner: owner,
            m_Chunks: chunks,
            m_SeqMap: OnceLock::new(),
            m_Resolved: AtomicBool::new(false),
        }
    }

    pub fn bioseq(&self) -> &CBioseq {
        unsafe { &*self.m_Bioseq }
    }

    pub fn parents(&self) -> impl Iterator<Item = &CBioseq_set> {
        self.m_Parents.iter().map(|x| unsafe { &**x })
    }

    pub fn get_seq_map(&self) -> Result<Arc<CSeqMap>, CException> {
        if let Some(map) = self.m_SeqMap.get() {
            return Ok(map.clone());
        }
        let map = CSeqMap::create_seq_map_for_bioseq(self.bioseq(), self.m_Owner.clone(), self.m_Chunks.clone())?;
        // CSeqMap::x_ResolveSegmentLength first looks in the sequence's own entry.
        for seg in &map.m_Segments {
            if seg.m_SegType == eSeqRef && seg.length() == kInvalidSeqPos {
                if let Some(seq) = self.find_matching_bioseq(map.x_get_ref_seqid(seg)?) {
                    if let Ok(length) = self.x_get_length_of(seq) {
                        seg.m_Length.store(length, Release);
                    }
                }
            }
        }
        Ok(self.m_SeqMap.get_or_init(|| Arc::new(map)).clone())
    }

    /// `CTSE_Info::FindMatchingBioseq`
    fn find_matching_bioseq(&self, id: &CSeq_id) -> Option<&CBioseq> {
        let seqs = || self.m_TSE.iter().map(|x| unsafe { &**x });
        if let Some(seq) = seqs().find(|seq| seq.id.iter().any(|x| x.compare(id) == e_YES)) {
            return Some(seq);
        }
        let tid = id.get_textseq_id()?;
        let acc = tid.accession.as_ref()?;
        if tid.version.is_some() {
            return None;
        }
        seqs().find(|seq| seq.id.iter().filter_map(|x| x.get_textseq_id()?.accession.as_ref()).any(|x| x.eq_ignore_ascii_case(acc)))
    }

    pub fn get_bioseq_length(&self) -> Result<TSeqPos, CException> {
        self.x_get_length_of(self.bioseq())
    }

    fn x_get_length_of(&self, seq: &CBioseq) -> Result<TSeqPos, CException> {
        match seq.inst.length {
            Some(length) => Ok(length),
            None => self.x_calc_bioseq_length(&seq.inst),
        }
    }

    fn x_calc_bioseq_length(&self, inst: &CSeq_inst) -> Result<TSeqPos, CException> {
        let mut ret: TSeqPos = 0;
        match &inst.ext {
            None => NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Info::x_CalcBioseqLength: failed: Seq-inst.ext is not set"),
            Some(CSeq_ext::e_Seg(seg)) => {
                for it in &seg.0 {
                    ret = ret.wrapping_add(self.x_calc_bioseq_length_loc(it)?);
                }
            }
            Some(CSeq_ext::e_Ref(r)) => ret = self.x_calc_bioseq_length_loc(&r.0)?,
            Some(CSeq_ext::e_Delta(delta)) => {
                for it in &delta.0 {
                    ret = ret.wrapping_add(match it {
                        CDelta_seq::e_Loc(loc) => self.x_calc_bioseq_length_loc(loc)?,
                        CDelta_seq::e_Literal(literal) => literal.length,
                        _ => NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Info::x_CalcBioseqLength: failed: bad Delta-seq type"),
                    });
                }
            }
            _ => NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Info::x_CalcBioseqLength: failed: bad Seg-ext type"),
        }
        Ok(ret)
    }

    fn x_calc_bioseq_length_loc(&self, seq_loc: &CSeq_loc) -> Result<TSeqPos, CException> {
        let sum = |locs: &[CSeq_loc]| -> Result<TSeqPos, CException> {
            let mut ret: TSeqPos = 0;
            for it in locs {
                ret = ret.wrapping_add(self.x_calc_bioseq_length_loc(it)?);
            }
            Ok(ret)
        };
        Ok(match seq_loc {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => 0,
            CSeq_loc::e_Whole(whole) => match self.find_matching_bioseq(whole) {
                Some(seq) => self.x_get_length_of(seq)?,
                None => NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Info::x_CalcBioseqLength: failed: external whole reference"),
            },
            CSeq_loc::e_Int(int) => int.get_length(),
            CSeq_loc::e_Pnt(_) => 1,
            CSeq_loc::e_Packed_int(ints) => ints.0.iter().fold(0, |ret, it| ret.wrapping_add(it.get_length())),
            CSeq_loc::e_Packed_pnt(pnts) => pnts.points.len() as TSeqPos,
            CSeq_loc::e_Mix(mix) => sum(&mix.0)?,
            CSeq_loc::e_Equiv(equiv) => sum(&equiv.0)?,
            _ => NCBI_THROW!(CObjMgrException, eOtherError, "CBioseq_Info::x_CalcBioseqLength: failed: bad Seq-loc type"),
        })
    }
}
