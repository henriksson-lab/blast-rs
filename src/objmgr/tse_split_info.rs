//! objmgr/tse_split_info, tse_assigner: the chunks of an entry, and which objects of the entry they belong to.
//!
//! There is one entry for each split info here, and `CTSE_Default_Assigner` is part of it.
use super::bioseq_base_info::*;
use super::data_loader::{CBlobIdKey, CDataLoader};
use super::objmgr_exception::CObjMgrException;
use super::tse_chunk_info::*;
use super::tse_info::{CTSE_Info, SEntry, SRoot, s_for_each_object, s_get_xref_tse, s_make_table_info};
use super::seq_table_info::CSeqTableInfo;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering::*};
use std::sync::{Arc, Mutex, MutexGuard, RwLock, RwLockReadGuard, Weak};

/// `CBioseqUpdater`: called for all sequences of an entry, also for those that are loaded later
pub trait CBioseqUpdater: Send + Sync {
    fn update(&self, seq: &CBioseq, info: &CBioseq_Base_Info) -> Result<(), CException>;
}

#[derive(Default)]
struct SContents {
    m_Bases: HashMap<EBaseObject, Box<CBioseq_Base_Info>>,
    /// by local id
    m_Bioseq_sets: BTreeMap<i32, usize>,
    /// `CTSE_Info::m_Bioseqs`
    m_Bioseqs: BTreeMap<CSeq_id_Handle, usize>,
    /// sequences from chunks, in the order they were loaded
    m_ChunkBioseqs: Vec<Arc<CBioseq>>,
    /// number of the next entry, see `s_get_xref_tse`
    m_EntryCount: usize,
}

/// with the number of the entry
type TChunkAnnot = (*const CSeq_annot, Option<Arc<CSeqTableInfo>>, usize);

pub struct CTSE_Split_Info {
    m_TSE: *const CTSE_Info,
    m_DataLoader: Weak<dyn CDataLoader>,
    m_SplitVersion: AtomicI32,
    m_BioseqChunkId: AtomicI32,
    m_Chunks: RwLock<BTreeMap<TChunkId, Arc<CTSE_Chunk_Info>>>,
    m_SeqIdToChunks: Mutex<BTreeMap<CSeq_id_Handle, BTreeSet<TChunkId>>>,
    m_ContainsBioseqs: AtomicBool,
    m_Contents: RwLock<SContents>,
    /// annotations from chunks, with the number of the entry they are in
    m_Annots: RwLock<Vec<TChunkAnnot>>,
    m_BioseqUpdater: Mutex<Option<Arc<dyn CBioseqUpdater>>>,
}

unsafe impl Send for CTSE_Split_Info {}
unsafe impl Sync for CTSE_Split_Info {}

const limit_chunks_request: usize = 200;

/// Loads chunks of one loader; `chunks` must be sorted
fn s_load_chunks(loader: &dyn CDataLoader, chunks: &[Arc<CTSE_Chunk_Info>]) -> Result<(), CException> {
    let mut guards = vec![];
    let mut load = vec![];
    for chunk in chunks {
        if chunk.is_loaded() {
            continue;
        }
        let guard = chunk.get_load_init_guard();
        if !guard.need_init() {
            continue;
        }
        load.push(chunk.clone());
        guards.push(guard);
        if guards.len() >= limit_chunks_request {
            loader.get_chunks(&load)?;
            guards.clear();
            load.clear();
        }
    }
    if !guards.is_empty() {
        loader.get_chunks(&load)?;
    }
    Ok(())
}

impl CTSE_Split_Info {
    /// This becomes a part of `tse`.
    pub(super) fn new(tse: &CTSE_Info, m_DataLoader: Weak<dyn CDataLoader>) -> Self {
        CTSE_Split_Info {
            m_TSE: tse,
            m_DataLoader,
            m_SplitVersion: AtomicI32::new(-1),
            m_BioseqChunkId: AtomicI32::new(-1),
            m_Chunks: RwLock::default(),
            m_SeqIdToChunks: Mutex::default(),
            m_ContainsBioseqs: AtomicBool::new(false),
            m_Contents: RwLock::default(),
            m_Annots: RwLock::default(),
            m_BioseqUpdater: Mutex::new(None),
        }
    }

    pub fn get_tse_info(&self) -> &CTSE_Info {
        unsafe { &*self.m_TSE }
    }

    pub fn get_data_loader(&self) -> Result<Arc<dyn CDataLoader>, CException> {
        match self.m_DataLoader.upgrade() {
            Some(loader) => Ok(loader),
            None => NCBI_THROW!(CObjMgrException, eOtherError, "the data loader of a split entry is gone"),
        }
    }

    pub fn get_split_version(&self) -> i32 {
        self.m_SplitVersion.load(Relaxed)
    }

    pub fn set_split_version(&self, version: i32) {
        self.m_SplitVersion.store(version, Relaxed);
    }

    fn x_contents(&self) -> RwLockReadGuard<'_, SContents> {
        self.m_Contents.read().unwrap_or_else(|e| e.into_inner())
    }

    fn x_chunks(&self) -> RwLockReadGuard<'_, BTreeMap<TChunkId, Arc<CTSE_Chunk_Info>>> {
        self.m_Chunks.read().unwrap_or_else(|e| e.into_inner())
    }

    fn x_seq_id_to_chunks(&self) -> MutexGuard<'_, BTreeMap<CSeq_id_Handle, BTreeSet<TChunkId>>> {
        self.m_SeqIdToChunks.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// `x_SetObject`: the entry itself was set
    pub(super) fn x_set_contents(&self, root: &SRoot) -> Result<(), CException> {
        let mut contents = SContents::default();
        s_for_each_object(root, &mut |object, parents, path| {
            if let Set(set) = object
                && let Some(CObject_id::e_Id(id)) = unsafe { &(*set).id }
            {
                contents.m_Bioseq_sets.insert(*id as i32, set as usize);
            }
            contents.m_EntryCount = contents.m_EntryCount.max(path.last().map_or(0, |x| x.m_Number) + 1);
            contents.m_Bases.insert(object, Box::new(CBioseq_Base_Info::new(object, parents.to_vec(), path.to_vec())));
        });
        for &seq in &root.m_Bioseqs {
            Self::x_set_bioseq_ids(&mut contents, seq)?;
        }
        *self.m_Contents.write().unwrap_or_else(|e| e.into_inner()) = contents;
        self.x_update_bioseqs(&root.m_Bioseqs)
    }

    /// `CTSE_Info::x_SetBioseqIds`
    fn x_set_bioseq_ids(contents: &mut SContents, seq: *const CBioseq) -> Result<(), CException> {
        let info = unsafe { &*seq };
        for id in &info.id {
            if let Some(other) = contents.m_Bioseqs.insert(CSeq_id_Handle::get_handle(id), seq as usize) {
                let other = unsafe { &*(other as *const CBioseq) };
                NCBI_THROW!(CObjMgrException, eAddDataError, s_duplicate_id_message(id, other, info));
            }
        }
        Ok(())
    }

    fn x_update_bioseqs(&self, seqs: &[*const CBioseq]) -> Result<(), CException> {
        let updater = self.m_BioseqUpdater.lock().unwrap_or_else(|e| e.into_inner()).clone();
        if let Some(updater) = updater {
            for &seq in seqs {
                if let Some(base) = self.x_get_base(Seq(seq)) {
                    updater.update(unsafe { &*seq }, base)?;
                }
            }
        }
        Ok(())
    }

    /// `x_SetBioseqUpdater`
    pub fn x_set_bioseq_updater(&self, updater: Arc<dyn CBioseqUpdater>) -> Result<(), CException> {
        *self.m_BioseqUpdater.lock().unwrap_or_else(|e| e.into_inner()) = Some(updater);
        // set<CBioseq_Info*>
        let seqs: BTreeSet<usize> = self.x_contents().m_Bioseqs.values().copied().collect();
        self.x_update_bioseqs(&seqs.into_iter().map(|x| x as *const CBioseq).collect::<Vec<_>>())
    }

    pub(super) fn x_get_base(&self, object: EBaseObject) -> Option<&CBioseq_Base_Info> {
        let base: *const CBioseq_Base_Info = &**self.x_contents().m_Bases.get(&object)?;
        // The contents are only replaced before the entry is loaded.
        Some(unsafe { &*base })
    }

    /// The sequences that were loaded in chunks, after the first `from`
    pub(super) fn x_get_chunk_bioseqs(&self, from: usize) -> Vec<(*const CBioseq, Vec<*const CBioseq_set>)> {
        let seqs: Vec<*const CBioseq> = self.x_contents().m_ChunkBioseqs.iter().skip(from).map(Arc::as_ptr).collect();
        seqs.into_iter().map(|seq| (seq, self.x_get_base(Seq(seq)).map_or(vec![], |x| x.m_Parents.clone()))).collect()
    }

    /// The annotations that were loaded in chunks, after the first `from`
    pub(super) fn x_get_chunk_annots(&self, from: usize) -> Vec<TChunkAnnot> {
        self.m_Annots.read().unwrap_or_else(|e| e.into_inner()).iter().skip(from).cloned().collect()
    }

    pub(super) fn x_get_annot_count(&self) -> usize {
        self.m_Annots.read().unwrap_or_else(|e| e.into_inner()).len()
    }

    pub(super) fn x_get_chunk_count(&self) -> usize {
        self.x_chunks().len()
    }

    /// Ids of all sequences that are there
    pub(super) fn x_get_loaded_ids(&self) -> Vec<CSeq_id_Handle> {
        self.x_contents().m_Bioseqs.keys().cloned().collect()
    }

    // assigner

    fn x_get_place(&self, place: &TPlace) -> Result<&CBioseq_Base_Info, CException> {
        let object = match place {
            (Some(id), _) => Seq(self.x_get_bioseq(id)?),
            (None, kTSE_Place_id) => match self.get_tse_info().x_get_base_object() {
                Some(object) => object,
                None => NCBI_THROW!(CObjMgrException, eOtherError, "the split entry has no contents"),
            },
            (None, id) => match self.x_contents().m_Bioseq_sets.get(id) {
                Some(set) => Set(*set as *const CBioseq_set),
                None => NCBI_THROW!(CObjMgrException, eRegisterError, "cannot find Bioseq-set by local id"),
            },
        };
        match self.x_get_base(object) {
            Some(base) => Ok(base),
            None => NCBI_THROW!(CObjMgrException, eOtherError, "the split entry has no contents"),
        }
    }

    pub(super) fn x_get_bioseq(&self, id: &CSeq_id_Handle) -> Result<&CBioseq, CException> {
        match self.x_find_bioseq(id) {
            Some(seq) => Ok(seq),
            None => NCBI_THROW!(CObjMgrException, eRegisterError, STR!("cannot find Bioseq by Seq-id ", id.get_seq_id().as_fasta_string())),
        }
    }

    /// The sequence with this id, if it is there
    pub(super) fn x_find_bioseq(&self, id: &CSeq_id_Handle) -> Option<&CBioseq> {
        let seq = *self.x_contents().m_Bioseqs.get(id)?;
        Some(unsafe { &*(seq as *const CBioseq) })
    }

    pub fn x_add_desc_info(&self, types: TDescTypeMask, place: &TPlace, chunk_id: TChunkId) -> Result<(), CException> {
        self.x_get_place(place)?.x_add_descr_chunk_id(types, chunk_id);
        Ok(())
    }

    pub(super) fn x_add_assembly_info(&self, id: &CSeq_id_Handle, chunk_id: TChunkId) -> Result<(), CException> {
        self.x_get_place(&(Some(id.clone()), 0))?.x_add_assembly_chunk_id(chunk_id);
        Ok(())
    }

    pub(super) fn x_add_annot_place(&self, place: &TPlace, chunk_id: TChunkId) -> Result<(), CException> {
        // an entry may consist of nothing but annotations, which has no object here
        if place.0.is_none() && place.1 == kTSE_Place_id && self.get_tse_info().x_get_base_object().is_none() {
            return Ok(());
        }
        self.x_get_place(place)?.x_add_annot_chunk_id(chunk_id);
        Ok(())
    }

    pub(super) fn x_add_bioseq_place(&self, place_id: i32, chunk_id: TChunkId) -> Result<(), CException> {
        if place_id == kTSE_Place_id {
            self.m_BioseqChunkId.store(chunk_id, Release);
        } else {
            self.x_get_place(&(None, place_id))?.x_add_bioseq_chunk_id(chunk_id);
        }
        Ok(())
    }

    pub(super) fn x_add_seq_data(&self, location: &TLocationSet, chunk: &Arc<CTSE_Chunk_Info>) -> Result<(), CException> {
        for (id, range) in location {
            let place = self.x_get_place(&(Some(id.clone()), 0))?;
            place.x_add_seq_data(chunk, range.get_from(), range.get_length());
        }
        Ok(())
    }

    pub(super) fn x_set_contained_seq_ids(&self, seq_ids: &[CSeq_id_Handle], annot_ids: &BTreeSet<CSeq_id_Handle>, chunk_id: TChunkId) {
        if !seq_ids.is_empty() {
            self.m_ContainsBioseqs.store(true, Release);
        }
        let mut map = self.x_seq_id_to_chunks();
        for id in seq_ids.iter().chain(annot_ids) {
            map.entry(id.clone()).or_default().insert(chunk_id);
        }
    }

    // chunks

    pub fn add_chunk(&self, chunk_info: Arc<CTSE_Chunk_Info>) -> Result<(), CException> {
        self.m_Chunks.write().unwrap_or_else(|e| e.into_inner()).insert(chunk_info.get_chunk_id(), chunk_info.clone());
        chunk_info.x_split_attach(self)
    }

    pub fn get_chunk(&self, chunk_id: TChunkId) -> Result<Arc<CTSE_Chunk_Info>, CException> {
        match self.x_chunks().get(&chunk_id) {
            Some(chunk) => Ok(chunk.clone()),
            None => NCBI_THROW!(CObjMgrException, eAddDataError, STR!("invalid chunk id: ", chunk_id.to_string())),
        }
    }

    pub fn get_chunks(&self) -> Vec<Arc<CTSE_Chunk_Info>> {
        self.x_chunks().values().cloned().collect()
    }

    pub(super) fn has_annots(&self) -> bool {
        self.x_chunks().values().any(|x| !x.m_AnnotContents.is_empty()) || !self.m_Annots.read().unwrap_or_else(|e| e.into_inner()).is_empty()
    }

    pub fn x_has_delayed_main_chunk(&self) -> bool {
        self.x_chunks().contains_key(&kDelayedMain_ChunkId)
    }

    pub fn x_needs_delayed_main_chunk(&self) -> bool {
        let chunks = self.x_chunks();
        let Some(delayed_chunk) = chunks.get(&kDelayedMain_ChunkId) else { return false };
        // no other chunk, except for that of the WGS master
        chunks.keys().all(|id| *id >= kMasterWGS_ChunkId) && delayed_chunk.not_loaded()
    }

    /// `x_LoadDelayedMainChunk`
    pub fn x_load_delayed_main_chunk(&self) -> Result<(), CException> {
        let chunk = self.x_chunks().last_key_value().filter(|x| *x.0 >= kMasterWGS_ChunkId).map(|x| x.1.clone());
        chunk.map_or(Ok(()), |x| x.load())
    }

    // loading requests

    /// `GetBioseqsIds`
    pub fn get_bioseqs_ids(&self) -> Vec<CSeq_id_Handle> {
        self.x_chunks().values().flat_map(|x| x.m_BioseqIds.iter().cloned()).collect()
    }

    pub fn contains_bioseq(&self, id: &CSeq_id_Handle) -> bool {
        self.m_ContainsBioseqs.load(Acquire) && self.x_get_chunks_with(id).iter().any(|x| x.contains_bioseq(id))
    }

    fn x_get_chunks_with(&self, id: &CSeq_id_Handle) -> Vec<Arc<CTSE_Chunk_Info>> {
        let ids = self.x_seq_id_to_chunks().get(id).cloned().unwrap_or_default();
        let chunks = self.x_chunks();
        ids.iter().filter_map(|id| chunks.get(id).cloned()).collect()
    }

    /// Ids of sequences in chunks for which `pred` is true
    pub(super) fn x_find_contained_ids(&self, pred: impl Fn(&CSeq_id_Handle) -> bool) -> Vec<CSeq_id_Handle> {
        if !self.m_ContainsBioseqs.load(Acquire) {
            return vec![];
        }
        let ids: Vec<CSeq_id_Handle> = self.x_seq_id_to_chunks().keys().filter(|x| pred(x)).cloned().collect();
        ids.into_iter().filter(|id| self.contains_bioseq(id)).collect()
    }

    pub(super) fn x_get_records(&self, id: &CSeq_id_Handle, bioseq: bool) -> Result<(), CException> {
        if bioseq && !self.m_ContainsBioseqs.load(Acquire) {
            return Ok(());
        }
        self.x_get_chunks_with(id).iter().try_for_each(|chunk| chunk.x_get_records(id))
    }

    pub(super) fn x_add_chunks_for_get_records(&self, chunks: &mut Vec<Arc<CTSE_Chunk_Info>>, id: &CSeq_id_Handle) {
        if self.m_ContainsBioseqs.load(Acquire) {
            chunks.extend(self.x_get_chunks_with(id).into_iter().filter(|x| x.not_loaded() && x.contains_bioseq(id)));
        }
    }

    pub fn x_load_chunk(&self, chunk_id: TChunkId) -> Result<(), CException> {
        self.get_chunk(chunk_id)?.load()
    }

    pub fn x_load_chunks(&self, chunk_ids: &[TChunkId]) -> Result<(), CException> {
        let sorted_ids: BTreeSet<TChunkId> = chunk_ids.iter().copied().collect();
        let chunks = sorted_ids.into_iter().map(|id| self.get_chunk(id)).collect::<Result<Vec<_>, _>>()?;
        if chunks.iter().all(|x| x.is_loaded()) {
            return Ok(());
        }
        s_load_chunks(&*self.get_data_loader()?, &chunks)
    }

    /// `x_LoadChunks(loader, chunks)`: chunks of any entries of the loader
    pub(super) fn x_load_chunks_of(loader: &dyn CDataLoader, mut chunks: Vec<Arc<CTSE_Chunk_Info>>) -> Result<(), CException> {
        // the original sorts by the ids of the entries
        chunks.sort_by_cached_key(|x| (x.get_split_info().get_tse_info().get_blob_id().cloned().map(CBlobIdKey), x.get_chunk_id()));
        chunks.dedup_by(|a, b| Arc::ptr_eq(a, b));
        s_load_chunks(loader, &chunks)
    }

    /// `x_UpdateCore`
    pub(super) fn x_update_core(&self) -> Result<(), CException> {
        match self.m_BioseqChunkId.load(Acquire) {
            id if id >= 0 => self.x_load_chunk(id),
            _ => Ok(()),
        }
    }

    // loading results

    pub(super) fn x_load_descr(&self, place: &TPlace, descr: Vec<CSeqdesc>) -> Result<(), CException> {
        self.x_get_place(place)?.x_real_load_descr(descr);
        Ok(())
    }

    /// They must live as long as this.
    fn x_register_annots<'a>(&self, annots: impl IntoIterator<Item = &'a CSeq_annot>, xref_tse: usize) -> Result<(), CException> {
        let annots = annots.into_iter().map(|x| Ok((x as *const _, s_make_table_info(x)?, xref_tse))).collect::<Result<Vec<_>, CException>>()?;
        self.m_Annots.write().unwrap_or_else(|e| e.into_inner()).extend(annots);
        Ok(())
    }

    pub(super) fn x_load_annot(&self, place: &TPlace, annot: CSeq_annot) -> Result<(), CException> {
        let base = self.x_get_place(place)?;
        let annot = Arc::new(annot);
        base.x_load_annot(annot.clone());
        self.x_register_annots([&*annot], s_get_xref_tse(&base.m_Path, matches!(base.m_Object, Set(_))))
    }

    /// `LoadChunkBioseqs`
    pub(super) fn x_load_bioseqs(&self, place: &TPlace, bioseqs: Vec<CBioseq>, chunk_id: TChunkId) -> Result<(), CException> {
        if place.0.is_none() && place.1 == kTSE_Place_id {
            let entry = bioseqs.into_iter().next().map_or(CSeq_entry::e_not_set, CSeq_entry::e_Seq);
            return self.get_tse_info().set_seq_entry(Arc::new(entry));
        }
        if place.0.is_some() {
            NCBI_THROW!(CObjMgrException, eOtherError, "Gi where Bioseq-set id is expected");
        }
        let base = self.x_get_place(place)?;
        let Set(set) = base.m_Object else {
            NCBI_THROW!(CObjMgrException, eOtherError, "Gi where Bioseq-set id is expected");
        };
        let parents: Vec<*const CBioseq_set> = std::iter::once(set).chain(base.m_Parents.iter().copied()).collect();
        let bioseqs: Vec<Arc<CBioseq>> = bioseqs.into_iter().map(Arc::new).collect();
        let mut annots = vec![];
        {
            let mut contents = self.m_Contents.write().unwrap_or_else(|e| e.into_inner());
            for seq in &bioseqs {
                let ptr = Arc::as_ptr(seq);
                Self::x_set_bioseq_ids(&mut contents, ptr)?;
                let mut path = base.m_Path.clone();
                path.push(SEntry { m_Number: contents.m_EntryCount, m_Class: None });
                contents.m_EntryCount += 1;
                annots.push(s_get_xref_tse(&path, false));
                contents.m_Bases.insert(Seq(ptr), Box::new(CBioseq_Base_Info::new(Seq(ptr), parents.clone(), path)));
                contents.m_ChunkBioseqs.push(seq.clone());
            }
        }
        base.x_set_chunk_bioseqs(&bioseqs, chunk_id);
        for (seq, xref_tse) in bioseqs.iter().zip(annots) {
            self.x_register_annots(seq.annot.iter().flatten(), xref_tse)?;
        }
        self.x_update_bioseqs(&bioseqs.iter().map(Arc::as_ptr).collect::<Vec<_>>());
        Ok(())
    }

    pub(super) fn x_load_assembly(&self, seq_id: &CSeq_id_Handle, assembly: Vec<CSeq_align>) -> Result<(), CException> {
        self.x_get_place(&(Some(seq_id.clone()), 0))?.x_load_assembly(assembly);
        Ok(())
    }
}

/// The error of `CTSE_Info::x_SetBioseqIds`: no duplicate bioseqs in the same TSE
pub(super) fn s_duplicate_id_message(id: &CSeq_id, other: &CBioseq, info: &CBioseq) -> string {
    let id_string = |info: &CBioseq| info.id.iter().map(|id| id.as_fasta_string()).collect::<Vec<_>>().join(&b" | "[..]);
    STR!("duplicate Bioseq id ", id.as_fasta_string(), " present in\n  seq1: ", id_string(other), "\n  seq2: ", id_string(info))
}
