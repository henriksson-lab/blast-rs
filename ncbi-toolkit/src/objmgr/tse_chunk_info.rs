//! objmgr/tse_chunk_info: a part of an entry that is loaded later, with what is known to be in it.
//!
//! What is loaded goes to the lists of `CBioseq_Base_Info`, sequence data stays in the chunk. The index of annotations asks
//! for the contents (`x_UpdateAnnotIndexContents` is in `tse_info`). Left out: the costs of loading.
use super::shared_part::CGrowingList;
use super::annot_type_index::CAnnotType_Index;
use super::bioseq_base_info::TDescTypeMask;
use super::objmgr_exception::*;
use super::snp_annot_info::CTSE_SetObjectInfo;
use super::tse_info::{CAnnotName, CTSE_Info, EFeatIdType, TFeatId, eFeatId_id};
use super::tse_split_info::CTSE_Split_Info;
use crate::NCBI_THROW;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbimtx::CMutex;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::util::range::TSeqRange;
use std::any::Any;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, Ordering::*};
use std::sync::{Arc, Mutex, OnceLock, Weak};

pub type TChunkId = i32;
/// not a chunk, but main Seq-entry
pub const kMain_ChunkId: TChunkId = -1;
/// chunk with master WGS descr
pub const kMasterWGS_ChunkId: TChunkId = i32::MAX - 1;
/// main Seq-entry with delayed ext annot
pub const kDelayedMain_ChunkId: TChunkId = i32::MAX;

/// A sequence, a set by its local id, or the whole entry
pub type TPlace = (Option<CSeq_id_Handle>, i32);
pub const kTSE_Place_id: i32 = 0;

pub type TLocation = (CSeq_id_Handle, TSeqRange);
pub type TLocationSet = Vec<TLocation>;

/// `SAnnotTypeSelector`, for what is in chunks
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum SAnnotTypeSelector {
    /// alignments and graphs, which nothing here searches for
    Other,
    Seq_table,
    FeatType(i32),
    FeatSubtype(i32),
}

/// The type with this number
pub(super) fn s_get_feat_type(type_: i32) -> CSeqFeatData_E_Choice {
    (0..CSeqFeatData::eSubtype_max as i32).map(|x| CSeqFeatData::get_type_from_subtype(x as CSeqFeatData_ESubtype)).find(|x| *x as i32 == type_).unwrap_or(CSeqFeatData_E_Choice::e_not_set)
}

fn s_get_subtypes(type_: i32) -> impl Iterator<Item = i32> {
    CAnnotType_Index::get_feat_type_range(s_get_feat_type(type_)).map(|index| CAnnotType_Index::get_subtype_for_index(index) as i32)
}

/// Annotations of chunks, by type
pub type TAnnotTypes = BTreeMap<SAnnotTypeSelector, TLocationSet>;
type TFeatIdsMap = BTreeMap<SAnnotTypeSelector, Vec<TFeatId>>;

/// `CTSEChunkLoadListener`
pub trait CTSEChunkLoadListener: Send + Sync {
    fn loaded(&self, chunk: &CTSE_Chunk_Info) -> Result<(), CException>;
}

pub struct CTSE_Chunk_Info {
    m_ChunkId: TChunkId,
    m_TSE: OnceLock<Weak<CTSE_Info>>,

    pub(super) m_DescInfos: Vec<(TDescTypeMask, TPlace)>,
    pub(super) m_AssemblyInfos: Vec<CSeq_id_Handle>,
    pub(super) m_AnnotPlaces: Vec<TPlace>,
    pub(super) m_BioseqPlaces: Vec<i32>,
    pub(super) m_BioseqIds: Vec<CSeq_id_Handle>,
    pub(super) m_AnnotContents: BTreeMap<CAnnotName, TAnnotTypes>,
    pub(super) m_ExplicitFeatIds: bool,
    pub(super) m_FeatIds: TFeatIdsMap,
    pub(super) m_XrefIds: TFeatIdsMap,
    pub(super) m_Seq_data: TLocationSet,

    /// `m_LoadLock`
    m_Loaded: AtomicBool,
    m_LoadMutex: CMutex,
    m_LoadListener: Mutex<Option<Arc<dyn CTSEChunkLoadListener>>>,
    /// loaded sequence data, by sequence and position
    m_Sequence: CGrowingList<(usize, TSeqPos, CSeq_literal)>,
    /// whether there is a gap in it
    m_HasGapData: AtomicBool,
    /// what a derived class of the original has
    pub m_Extra: Option<Arc<dyn Any + Send + Sync>>,
}

/// The split info of an entry, with a share of the entry
pub struct CSplitInfo_Ref(Arc<CTSE_Info>);

impl std::ops::Deref for CSplitInfo_Ref {
    type Target = CTSE_Split_Info;

    fn deref(&self) -> &CTSE_Split_Info {
        self.0.x_get_split_info().expect("an entry with chunks")
    }
}

/// `CInitGuard` for loading: the chunk, which is borrowed or shared, is locked until this is dropped.
pub struct CChunkInitGuard<T: std::ops::Deref<Target = CTSE_Chunk_Info>>(T);

impl<T: std::ops::Deref<Target = CTSE_Chunk_Info>> CChunkInitGuard<T> {
    /// `GetLoadInitGuard`
    pub fn new(chunk: T) -> Self {
        chunk.m_LoadMutex.lock();
        CChunkInitGuard(chunk)
    }

    /// The chunk must be loaded by the owner of this.
    pub fn need_init(&self) -> bool {
        self.0.not_loaded()
    }
}

impl<T: std::ops::Deref<Target = CTSE_Chunk_Info>> Drop for CChunkInitGuard<T> {
    fn drop(&mut self) {
        self.0.m_LoadMutex.unlock();
    }
}

impl CTSE_Chunk_Info {
    pub fn new(id: TChunkId) -> Self {
        CTSE_Chunk_Info {
            m_ChunkId: id,
            m_TSE: OnceLock::new(),
            m_DescInfos: vec![],
            m_AssemblyInfos: vec![],
            m_AnnotPlaces: vec![],
            m_BioseqPlaces: vec![],
            m_BioseqIds: vec![],
            m_AnnotContents: BTreeMap::new(),
            m_ExplicitFeatIds: false,
            m_FeatIds: BTreeMap::new(),
            m_XrefIds: BTreeMap::new(),
            m_Seq_data: vec![],
            m_Loaded: AtomicBool::new(false),
            m_LoadMutex: CMutex::new(),
            m_LoadListener: Mutex::new(None),
            m_Sequence: CGrowingList::default(),
            m_HasGapData: AtomicBool::new(false),
            m_Extra: None,
        }
    }

    pub fn get_chunk_id(&self) -> TChunkId {
        self.m_ChunkId
    }

    fn x_attached(&self) -> bool {
        self.m_TSE.get().is_some()
    }

    /// The entry must still be there.
    pub fn get_split_info(&self) -> CSplitInfo_Ref {
        CSplitInfo_Ref(self.m_TSE.get().and_then(Weak::upgrade).expect("who uses a chunk keeps its entry"))
    }

    pub fn is_loaded(&self) -> bool {
        self.m_Loaded.load(Acquire)
    }

    pub fn not_loaded(&self) -> bool {
        !self.is_loaded()
    }

    /// `x_SplitAttach`, `x_TSEAttach`
    pub(super) fn x_split_attach(self: &Arc<Self>, split_info: &CTSE_Split_Info) -> Result<(), CException> {
        let _ = self.m_TSE.set(split_info.x_get_tse_weak());
        for (types, place) in &self.m_DescInfos {
            split_info.x_add_desc_info(*types, place, self.m_ChunkId)?;
        }
        for id in &self.m_AssemblyInfos {
            split_info.x_add_assembly_info(id, self.m_ChunkId)?;
        }
        for place in &self.m_AnnotPlaces {
            split_info.x_add_annot_place(place, self.m_ChunkId)?;
        }
        let mut annot_ids = BTreeSet::new();
        for (id, _) in self.m_AnnotContents.values().flat_map(|x| x.values()).flatten() {
            if !self.contains_bioseq(id) {
                annot_ids.insert(id.clone());
            }
        }
        split_info.x_set_contained_seq_ids(&self.m_BioseqIds, &annot_ids, self.m_ChunkId);
        for place in &self.m_BioseqPlaces {
            split_info.x_add_bioseq_place(*place, self.m_ChunkId)?;
        }
        split_info.x_add_seq_data(&self.m_Seq_data, self)
    }

    pub fn contains_bioseq(&self, id: &CSeq_id_Handle) -> bool {
        self.m_BioseqIds.contains(id)
    }

    /// `x_GetRecords`: loads the chunk if it has the sequence
    pub(super) fn x_get_records(&self, id: &CSeq_id_Handle) -> Result<(), CException> {
        if self.not_loaded() && self.contains_bioseq(id) {
            self.load()?;
        }
        Ok(())
    }

    pub fn load(&self) -> Result<(), CException> {
        if self.is_loaded() {
            return Ok(());
        }
        let init = CChunkInitGuard::new(self);
        if init.need_init() {
            let split_info = self.get_split_info();
            split_info.get_data_loader()?.get_chunk(&split_info.get_chunk(self.m_ChunkId)?)?;
            debug_assert!(self.is_loaded());
        }
        Ok(())
    }

    pub fn set_loaded(&self) -> Result<(), CException> {
        let listener = self.m_LoadListener.lock().unwrap_or_else(|e| e.into_inner()).take();
        if let Some(listener) = listener {
            listener.loaded(self)?;
        }
        self.m_Loaded.store(true, Release);
        Ok(())
    }

    pub fn set_load_listener(&self, listener: Arc<dyn CTSEChunkLoadListener>) -> Result<(), CException> {
        if self.is_loaded() {
            return listener.loaded(self);
        }
        *self.m_LoadListener.lock().unwrap_or_else(|e| e.into_inner()) = Some(listener);
        Ok(())
    }

    // the split information, before the chunk is attached

    pub fn x_add_desc_info(&mut self, type_mask: TDescTypeMask, place: TPlace) {
        self.m_DescInfos.push((type_mask, place));
    }

    pub fn x_add_assembly_info(&mut self, id: CSeq_id_Handle) {
        self.m_AssemblyInfos.push(id);
    }

    pub fn x_add_annot_place(&mut self, place: TPlace) {
        self.m_AnnotPlaces.push(place);
    }

    pub fn x_add_bioseq_place(&mut self, id: i32) {
        self.m_BioseqPlaces.push(id);
    }

    pub fn x_add_bioseq_id(&mut self, id: CSeq_id_Handle) {
        self.m_BioseqIds.push(id);
    }

    pub fn x_add_seq_data(&mut self, location: TLocationSet) {
        self.m_Seq_data.extend(location);
    }

    pub fn x_add_annot_type(&mut self, annot_name: &CAnnotName, annot_type: SAnnotTypeSelector, location: &[TLocation]) {
        self.m_AnnotContents.entry(annot_name.clone()).or_default().entry(annot_type).or_default().extend_from_slice(location);
    }

    pub fn x_add_feat_ids(&mut self) {
        self.m_ExplicitFeatIds = true;
    }

    pub fn x_add_feat_ids_of_type(&mut self, type_: SAnnotTypeSelector, ids: impl Iterator<Item = TFeatId>, id_type: EFeatIdType) {
        self.m_ExplicitFeatIds = true;
        let map = if id_type == eFeatId_id { &mut self.m_FeatIds } else { &mut self.m_XrefIds };
        map.entry(type_).or_default().extend(ids);
    }

    /// The feature subtypes that a selector stands for
    pub(super) fn x_get_subtypes(type_: SAnnotTypeSelector) -> Vec<i32> {
        match type_ {
            SAnnotTypeSelector::FeatSubtype(subtype) if subtype != CSeqFeatData::eSubtype_any as i32 => vec![subtype],
            // the type of `eSubtype_any` is `e_not_set`
            SAnnotTypeSelector::FeatSubtype(_) => s_get_subtypes(0).collect(),
            SAnnotTypeSelector::FeatType(type_) => s_get_subtypes(type_).collect(),
            _ => vec![],
        }
    }

    // loading of results

    fn x_check_loading(&self) {
        debug_assert!(self.x_attached() && self.not_loaded());
    }

    pub fn x_load_descr(&self, place: &TPlace, descr: Vec<CSeqdesc>) -> Result<(), CException> {
        self.x_check_loading();
        self.get_split_info().x_load_descr(place, descr)
    }

    pub fn x_load_annot(&self, place: &TPlace, annot: CSeq_annot) -> Result<(), CException> {
        self.x_check_loading();
        self.get_split_info().x_load_annot(place, annot)
    }

    pub fn x_load_bioseqs(&self, place: &TPlace, bioseqs: Vec<CBioseq>) -> Result<(), CException> {
        self.x_check_loading();
        self.get_split_info().x_load_bioseqs(place, bioseqs, self.m_ChunkId)
    }

    pub fn x_load_assembly(&self, seq_id: &CSeq_id_Handle, assembly: Vec<CSeq_align>) -> Result<(), CException> {
        self.x_check_loading();
        self.get_split_info().x_load_assembly(seq_id, assembly)
    }

    pub fn x_load_seq_entry(&self, entry: CSeq_entry, set_info: CTSE_SetObjectInfo) -> Result<(), CException> {
        self.x_check_loading();
        self.get_split_info().get_tse_info().set_seq_entry_with_info(Arc::new(entry), set_info)
    }

    /// `CTSE_Default_Assigner::LoadSequence`
    pub fn x_load_sequence(&self, place: &TPlace, mut pos: TSeqPos, sequence: Vec<CSeq_literal>) -> Result<(), CException> {
        self.x_check_loading();
        let Some(id) = &place.0 else {
            NCBI_THROW!(CObjMgrException, eOtherError, "Bioseq-set id where gi is expected");
        };
        let seq = self.get_split_info().x_get_bioseq(id)?.address();
        for literal in sequence {
            let length = literal.length;
            // `CSeqMap::x_SetSeq_data`
            if matches!(literal.seq_data, Some(CSeq_data::e_Gap(_))) {
                err_post(eDiag_Error, b"CSeqMap: gap Seq-data was split as real data");
                self.m_HasGapData.store(true, Release);
            }
            self.m_Sequence.push((seq, pos, literal));
            pos = pos.wrapping_add(length);
        }
        Ok(())
    }

    /// Whether the data of this segment is loaded and turned out to be a gap: the original makes it a segment of that type then.
    pub(super) fn x_is_gap(&self, seq: usize, pos: TSeqPos) -> bool {
        self.m_HasGapData.load(Acquire) && self.m_Sequence.iter().any(|x| x.0 == seq && x.1 == pos && matches!(x.2.seq_data, Some(CSeq_data::e_Gap(_))))
    }

    /// The data of a segment, which is loaded first if necessary. The checks are those of `CSeqMap::LoadSeq_data`, which the
    /// original makes when the chunk is loaded.
    pub(super) fn x_get_seq_data(&self, seq: usize, pos: TSeqPos, length: TSeqPos) -> Result<&CSeq_data, CException> {
        self.load()?;
        let Some((_, _, literal)) = self.m_Sequence.iter().find(|x| x.0 == seq && x.1 == pos) else {
            NCBI_THROW!(CSeqMapException, eNullPointer, "null object pointer");
        };
        if literal.length != length {
            NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "Invalid segment size");
        }
        match &literal.seq_data {
            Some(data) => Ok(data),
            None => NCBI_THROW!(CSeqMapException, eNullPointer, "null object pointer"),
        }
    }
}
