//! objmgr/impl/bioseq_info: a Bioseq in a scope, with the sets around it and the other sequences of
//! its top level entry (`CTSE_Info`).
use super::data_source::x_unlock_tse;
use super::bioseq_base_info::{CBaseInfo_Ref, EBaseObject, s_desc_mask};
use super::objmgr_exception::CObjMgrException;
use super::seq_map::*;
use super::tse_info::CTSE_Info;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use std::borrow::Cow;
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
    /// Entries with annotations of this sequence that the loader has
    pub(super) m_BioseqAnnotRef_Info: OnceLock<Vec<Arc<CTSE_Info>>>,
    m_Complete: OnceLock<Box<CBioseq>>,
}

// The pointers are into the owner of m_TSE, which nobody changes.
unsafe impl Send for CBioseq_Info {}
unsafe impl Sync for CBioseq_Info {}

impl Drop for CBioseq_Info {
    fn drop(&mut self) {
        let annots = self.m_BioseqAnnotRef_Info.take();
        self.m_SeqMap.take();
        annots.iter().flatten().for_each(x_unlock_tse);
        drop(annots);
        x_unlock_tse(&self.m_TSE);
    }
}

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
            m_BioseqAnnotRef_Info: OnceLock::new(),
            m_Complete: OnceLock::new(),
        }
    }

    pub fn bioseq(&self) -> &CBioseq {
        unsafe { &*self.m_Bioseq }
    }

    pub fn parents(&self) -> impl Iterator<Item = &CBioseq_set> {
        self.m_Parents.iter().map(|x| unsafe { &**x })
    }

    /// The descriptions and annotations of the sequence itself (level 0), or of the sets around it
    pub(super) fn get_base_info(&self, level: usize) -> Option<CBaseInfo_Ref<'_>> {
        let object = match level {
            0 => EBaseObject::Seq(self.m_Bioseq),
            _ => EBaseObject::Set(*self.m_Parents.get(level - 1)?),
        };
        Some(CBaseInfo_Ref::new(&self.m_TSE, object))
    }

    pub(super) fn x_get_base_info(&self) -> CBaseInfo_Ref<'_> {
        CBaseInfo_Ref::new(&self.m_TSE, EBaseObject::Seq(self.m_Bioseq))
    }

    /// `CTSE_Info::FindMatchingBioseq`
    pub(crate) fn find_matching(tse: &Arc<CTSE_Info>, id: &CSeq_id) -> Result<Option<Self>, CException> {
        Ok(tse.find_matching_bioseq(id)?.map(|seq| Self::new(seq, tse.x_get_parents(seq), tse.clone(), vec![])))
    }

    /// `GetTaxId` of the first source, or else of the first organism; 0 if there is none
    pub(crate) fn get_tax_id(&self) -> Result<TTaxId, CException> {
        for choice in [CSeqdesc_E_Choice::e_Source, CSeqdesc_E_Choice::e_Org] {
            for level in (0..).map_while(|i| self.get_base_info(i)) {
                if let Some(desc) = level.x_get_first_desc(s_desc_mask(choice))?.and_then(|i| level.x_get_desc(i)) {
                    return Ok(match desc {
                        CSeqdesc::e_Source(src) => src.org.get_tax_id(),
                        CSeqdesc::e_Org(org) => org.get_tax_id(),
                        _ => 0,
                    });
                }
            }
        }
        Ok(0)
    }

    /// `GetCompleteBioseq`
    pub(super) fn get_complete_bioseq(&self) -> Result<&CBioseq, CException> {
        let info = self.x_get_base_info();
        let Some(base) = info.x_get_base() else { return Ok(self.bioseq()) };
        if self.m_Complete.get().is_none() {
            let mut seq = info.x_make_complete_bioseq(base, self.bioseq())?;
            self.x_set_seq_data(&mut seq, base)?;
            let _ = self.m_Complete.set(Box::new(seq));
        }
        Ok(self.m_Complete.get().unwrap())
    }

    /// `GetBioseqCore`: with the descriptions and annotations that are loaded
    pub(super) fn get_bioseq_core(&self) -> Cow<'_, CBioseq> {
        match self.x_get_base_info().x_get_base() {
            None => Cow::Borrowed(self.bioseq()),
            Some(base) => Cow::Owned(base.x_make_bioseq_core(self.bioseq())),
        }
    }

    /// Puts the data of chunks where the original has them: in the instance, or in the literals of a delta sequence
    fn x_set_seq_data(&self, seq: &mut CBioseq, base: &super::bioseq_base_info::CBioseq_Base_Info) -> Result<(), CException> {
        for (chunk, start, length) in base.x_get_seq_data() {
            let end = if length == kInvalidSeqPos { kInvalidSeqPos } else { start + length };
            match &mut seq.inst.ext {
                Some(CSeq_ext::e_Delta(delta)) => {
                    let mut pos: TSeqPos = 0;
                    for it in &mut delta.0 {
                        let len = match it {
                            CDelta_seq::e_Loc(loc) => self.x_calc_bioseq_length_loc(loc)?,
                            CDelta_seq::e_Literal(literal) => {
                                if pos >= start && pos < end && literal.length != 0 && literal.seq_data.is_none() {
                                    let data = chunk.x_get_seq_data(self.m_Bioseq, pos, literal.length)?;
                                    literal.seq_data = if matches!(data, CSeq_data::e_Gap(_)) { None } else { Some(data.clone()) };
                                }
                                literal.length
                            }
                            _ => 0,
                        };
                        pos = pos.wrapping_add(len);
                    }
                }
                _ => match chunk.x_get_seq_data(self.m_Bioseq, start, self.get_bioseq_length()?)? {
                    CSeq_data::e_Gap(_) => seq.inst.repr = CSeq_inst::eRepr_virtual,
                    data => seq.inst.seq_data = Some(data.clone()),
                },
            }
        }
        Ok(())
    }

    /// `GetFeatureFetchPolicy`
    pub(super) fn get_feature_fetch_policy(&self) -> Result<EFeatureFetchPolicy, CException> {
        let info = self.x_get_base_info();
        let user_mask = s_desc_mask(CSeqdesc_E_Choice::e_User);
        let mut it = info.x_get_first_desc(user_mask)?;
        while let Some(index) = it {
            let desc = info.x_get_desc(index);
            it = info.x_get_next_desc(index, user_mask)?;
            let Some(CSeqdesc::e_User(user)) = desc else { continue };
            if !matches!(&user.type_, CObject_id::e_Str(s) if s == b"FeatureFetchPolicy") {
                continue;
            }
            for field in &user.data {
                if let (CObject_id::e_Str(label), CUser_field_C_Data::e_Str(str)) = (&field.label, &field.data)
                    && label == b"Policy"
                {
                    return Ok(match str.as_slice() {
                        b"OnlyNearFeatures" => eFeatureFetchPolicy_only_near,
                        b"AllowFarFeatures" => eFeatureFetchPolicy_allow_far,
                        _ => eFeatureFetchPolicy_default,
                    });
                }
            }
        }
        Ok(eFeatureFetchPolicy_default)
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
        let mut map = CSeqMap::create_seq_map_for_bioseq(self.bioseq(), self.m_TSE.get_owner(), self.m_Chunks.clone())?;
        if let Some(base) = self.x_get_base_info().x_get_base() {
            for (chunk, pos, length) in base.x_get_seq_data() {
                map.set_region_in_chunk(self.bioseq(), &chunk, pos, length)?;
            }
        }
        // CSeqMap::x_ResolveSegmentLength first looks in the sequence's own entry.
        for seg in &map.m_Segments {
            if seg.m_SegType == eSeqRef && seg.length() == kInvalidSeqPos {
                if let Some(seq) = self.find_matching_bioseq(map.x_get_ref_seqid(seg)?)? {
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
    pub(super) fn find_matching_bioseq(&self, id: &CSeq_id) -> Result<Option<&CBioseq>, CException> {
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
            CSeq_loc::e_Whole(whole) => match self.find_matching_bioseq(whole)? {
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
