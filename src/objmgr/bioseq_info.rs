//! objmgr/impl/bioseq_info: a Bioseq in a scope, with the sets around it and the other sequences of
//! its top level entry (`CTSE_Info`).
use super::objmgr_exception::CObjMgrException;
use super::seq_map::*;
use super::tse_info::CTSE_Info;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use std::sync::atomic::{AtomicBool, Ordering::Release};
use std::sync::{Arc, OnceLock};

/// `CBioseq_Handle::EFeatureFetchPolicy`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EFeatureFetchPolicy {
    eFeatureFetchPolicy_default,
    eFeatureFetchPolicy_only_near,
    eFeatureFetchPolicy_allow_far,
}
pub use EFeatureFetchPolicy::*;

/// `CBioseq_Handle::ESequenceClass`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ESequenceClass {
    eSequenceClass_none,
    eSequenceClass_INSD,
    eSequenceClass_REFSEQ,
    eSequenceClass_TPA,
}
pub use ESequenceClass::*;

pub struct CBioseq_Info {
    m_Bioseq: *const CBioseq,
    /// from the inside out
    m_Parents: Vec<*const CBioseq_set>,
    m_TSE: Arc<CTSE_Info>,
    m_Chunks: Vec<Arc<CChunk>>,
    m_SeqMap: OnceLock<Arc<CSeqMap>>,
    /// `HasResolvedBioseq`: a handle was made for it
    pub(super) m_Resolved: AtomicBool,
}

// The pointers are into the owner of m_TSE, which nobody changes.
unsafe impl Send for CBioseq_Info {}
unsafe impl Sync for CBioseq_Info {}

impl CBioseq_Info {
    /// All pointers must be into the owner of `tse`.
    pub(super) fn new(seq: *const CBioseq, parents: Vec<*const CBioseq_set>, tse: Arc<CTSE_Info>, chunks: Vec<Arc<CChunk>>) -> Self {
        CBioseq_Info {
            m_Bioseq: seq,
            m_Parents: parents,
            m_TSE: tse,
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

    /// `GetFeatureFetchPolicy`
    pub(super) fn get_feature_fetch_policy(&self) -> EFeatureFetchPolicy {
        for desc in self.bioseq().descr.iter().flat_map(|x| &x.0) {
            let CSeqdesc::e_User(user) = desc else { continue };
            if !matches!(&user.type_, CObject_id::e_Str(s) if s == b"FeatureFetchPolicy") {
                continue;
            }
            for field in &user.data {
                if let (CObject_id::e_Str(label), CUser_field_C_Data::e_Str(str)) = (&field.label, &field.data)
                    && label == b"Policy"
                {
                    return match str.as_slice() {
                        b"OnlyNearFeatures" => eFeatureFetchPolicy_only_near,
                        b"AllowFarFeatures" => eFeatureFetchPolicy_allow_far,
                        _ => eFeatureFetchPolicy_default,
                    };
                }
            }
        }
        eFeatureFetchPolicy_default
    }

    /// `GetSequenceClass`
    pub(super) fn get_sequence_class(seq: &CBioseq) -> ESequenceClass {
        for it in &seq.id {
            match it {
                CSeq_id::e_Genbank(_) | CSeq_id::e_Embl(_) | CSeq_id::e_Ddbj(_) => return eSequenceClass_INSD,
                CSeq_id::e_Other(_) => return eSequenceClass_REFSEQ,
                CSeq_id::e_Tpg(_) | CSeq_id::e_Tpe(_) | CSeq_id::e_Tpd(_) => return eSequenceClass_TPA,
                _ => {}
            }
        }
        eSequenceClass_none
    }

    pub fn get_seq_map(&self) -> Result<Arc<CSeqMap>, CException> {
        if let Some(map) = self.m_SeqMap.get() {
            return Ok(map.clone());
        }
        let map = CSeqMap::create_seq_map_for_bioseq(self.bioseq(), self.m_TSE.m_Owner.clone(), self.m_Chunks.clone())?;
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

    /// `GetTSE_Info`
    pub fn get_tse_info(&self) -> &Arc<CTSE_Info> {
        &self.m_TSE
    }

    /// `CTSE_Info::FindMatchingBioseq`
    pub(super) fn find_matching_bioseq(&self, id: &CSeq_id) -> Option<&CBioseq> {
        self.m_TSE.find_matching_bioseq(id)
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
