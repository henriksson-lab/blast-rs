//! objmgr/tse_split_info, tse_assigner: the chunks of an entry, and which objects of the entry they belong to.
//!
//! There is one entry for each split info here, and `CTSE_Default_Assigner` is part of it.
use super::bioseq_base_info::*;
use super::data_loader::{CBlobIdKey, CDataLoader};
use super::objmgr_exception::CObjMgrException;
use super::shared_part::{CGrowingList, CPart};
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
    /// Numbers in `m_Bases`, by `EBaseObject::key`
    m_BaseNumbers: HashMap<(bool, usize), usize>,
    /// The same by local id
    m_Bioseq_sets: BTreeMap<i32, usize>,
    /// `CTSE_Info::m_Bioseqs`: the same
    m_Bioseqs: BTreeMap<CSeq_id_Handle, usize>,
    /// number of the next entry, see `s_get_xref_tse`
    m_EntryCount: usize,
}

/// with the number of the entry
type TChunkAnnot = (CPart<CSeq_annot>, Option<Arc<CSeqTableInfo>>, usize);

pub struct CTSE_Split_Info {
    /// This is a part of it.
    m_TSE: Weak<CTSE_Info>,
    m_DataLoader: Weak<dyn CDataLoader>,
    m_SplitVersion: AtomicI32,
    m_Chunks: RwLock<BTreeMap<TChunkId, Arc<CTSE_Chunk_Info>>>,
    m_SeqIdToChunks: Mutex<BTreeMap<CSeq_id_Handle, BTreeSet<TChunkId>>>,
    m_ContainsBioseqs: AtomicBool,
    m_Contents: RwLock<SContents>,
    m_Bases: CGrowingList<CBioseq_Base_Info>,
    /// annotations from chunks, with the number of the entry they are in
    m_Annots: RwLock<Vec<TChunkAnnot>>,
    m_BioseqUpdater: Mutex<Option<Arc<dyn CBioseqUpdater>>>,
}

const limit_chunks_request: usize = 200;

/// Loads chunks of one loader; `chunks` must be sorted
fn s_load_chunks(loader: &dyn CDataLoader, chunks: &[Arc<CTSE_Chunk_Info>]) -> Result<(), CException> {
    let mut guards = vec![];
    let mut load = vec![];
    for chunk in chunks {
        if chunk.is_loaded() {
            continue;
        }
        let guard = CChunkInitGuard::new(&**chunk);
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
    /// This becomes a part of `m_TSE`.
    pub(super) fn new(m_TSE: Weak<CTSE_Info>, m_DataLoader: Weak<dyn CDataLoader>) -> Self {
        CTSE_Split_Info {
            m_TSE,
            m_DataLoader,
            m_SplitVersion: AtomicI32::new(-1),
            m_Chunks: RwLock::default(),
            m_SeqIdToChunks: Mutex::default(),
            m_ContainsBioseqs: AtomicBool::new(false),
            m_Contents: RwLock::default(),
            m_Bases: CGrowingList::default(),
            m_Annots: RwLock::default(),
            m_BioseqUpdater: Mutex::new(None),
        }
    }

    pub fn get_tse_info(&self) -> Arc<CTSE_Info> {
        self.m_TSE.upgrade().expect("who uses a part of an entry keeps the entry")
    }

    pub(super) fn x_get_tse_weak(&self) -> Weak<CTSE_Info> {
        self.m_TSE.clone()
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
        let mut seqs = vec![];
        s_for_each_object(root, &mut |object, parents, path| {
            contents.m_EntryCount = contents.m_EntryCount.max(path.last().map_or(0, |x| x.m_Number) + 1);
            let number = self.x_add_base(&mut contents, CBioseq_Base_Info::new(object.clone(), parents.to_vec(), path.to_vec()));
            match object.get() {
                Seq(_) => seqs.push(number),
                Set(set) => {
                    if let Some(CObject_id::e_Id(id)) = &set.id {
                        contents.m_Bioseq_sets.insert(*id, number);
                    }
                }
            }
        });
        for &seq in &seqs {
            self.x_set_bioseq_ids(&mut contents, seq)?;
        }
        *self.m_Contents.write().unwrap_or_else(|e| e.into_inner()) = contents;
        self.x_update_bioseqs(&seqs)
    }

    fn x_add_base(&self, contents: &mut SContents, base: CBioseq_Base_Info) -> usize {
        let key = base.m_Object.get().key();
        let number = self.m_Bases.push(base);
        contents.m_BaseNumbers.insert(key, number);
        number
    }

    /// The base with this number, if it is that of a sequence
    fn x_get_seq_base(&self, number: usize) -> Option<(&CPart<CBioseq>, &CBioseq_Base_Info)> {
        let base = self.m_Bases.get(number)?;
        if let EBasePart::Seq(seq) = &base.m_Object { Some((seq, base)) } else { None }
    }

    /// `CTSE_Info::x_SetBioseqIds`
    fn x_set_bioseq_ids(&self, contents: &mut SContents, number: usize) -> Result<(), CException> {
        let Some((info, _)) = self.x_get_seq_base(number) else { return Ok(()) };
        for id in &info.id {
            if let Some((other, _)) = contents.m_Bioseqs.insert(CSeq_id_Handle::get_handle(id), number).and_then(|other| self.x_get_seq_base(other)) {
                NCBI_THROW!(CObjMgrException, eAddDataError, s_duplicate_id_message(id, other, info));
            }
        }
        Ok(())
    }

    fn x_update_bioseqs(&self, seqs: &[usize]) -> Result<(), CException> {
        let updater = self.m_BioseqUpdater.lock().unwrap_or_else(|e| e.into_inner()).clone();
        if let Some(updater) = updater {
            for (seq, base) in seqs.iter().filter_map(|seq| self.x_get_seq_base(*seq)) {
                updater.update(seq, base)?;
            }
        }
        Ok(())
    }

    /// `x_SetBioseqUpdater`
    pub fn x_set_bioseq_updater(&self, updater: Arc<dyn CBioseqUpdater>) -> Result<(), CException> {
        *self.m_BioseqUpdater.lock().unwrap_or_else(|e| e.into_inner()) = Some(updater);
        // set<CBioseq_Info*>
        let seqs: BTreeSet<usize> = self.x_contents().m_Bioseqs.values().copied().collect();
        self.x_update_bioseqs(&seqs.into_iter().collect::<Vec<_>>())
    }

    pub(super) fn x_get_base(&self, object: EBaseObject) -> Option<&CBioseq_Base_Info> {
        let number = *self.x_contents().m_BaseNumbers.get(&object.key())?;
        self.m_Bases.get(number)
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
        let base = match place {
            (Some(id), _) => {
                let seq = self.x_get_bioseq(id)?;
                self.x_get_base(Seq(&seq))
            },
            (None, kTSE_Place_id) => self.get_tse_info().x_get_base_object().and_then(|object| self.x_get_base(object)),
            (None, id) => match self.x_contents().m_Bioseq_sets.get(id) {
                Some(set) => self.m_Bases.get(*set),
                None => NCBI_THROW!(CObjMgrException, eRegisterError, "cannot find Bioseq-set by local id"),
            },
        };
        match base {
            Some(base) => Ok(base),
            None => NCBI_THROW!(CObjMgrException, eOtherError, "the split entry has no contents"),
        }
    }

    pub(super) fn x_get_bioseq(&self, id: &CSeq_id_Handle) -> Result<CPart<CBioseq>, CException> {
        match self.x_find_bioseq(id) {
            Some(seq) => Ok(seq),
            None => NCBI_THROW!(CObjMgrException, eRegisterError, STR!("cannot find Bioseq by Seq-id ", id.get_seq_id().as_fasta_string())),
        }
    }

    /// The sequence with this id, if it is there
    pub(super) fn x_find_bioseq(&self, id: &CSeq_id_Handle) -> Option<CPart<CBioseq>> {
        let seq = *self.x_contents().m_Bioseqs.get(id)?;
        self.x_get_seq_base(seq).map(|x| x.0.clone())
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
        // The chunk with the entry itself (`m_BioseqChunkId`) is loaded by those who ask for its sequences. Only `x_UpdateCore` needs its
        // number, for the entries' cores, which BLAST never asks for.
        if place_id != kTSE_Place_id {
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

    // loading results

    pub(super) fn x_load_descr(&self, place: &TPlace, descr: Vec<CSeqdesc>) -> Result<(), CException> {
        self.x_get_place(place)?.x_real_load_descr(descr);
        Ok(())
    }

    fn x_register_annots(&self, annots: impl IntoIterator<Item = CPart<CSeq_annot>>, xref_tse: usize) -> Result<(), CException> {
        let annots = annots.into_iter().map(|x| Ok((x.clone(), s_make_table_info(&x)?, xref_tse))).collect::<Result<Vec<_>, CException>>()?;
        self.m_Annots.write().unwrap_or_else(|e| e.into_inner()).extend(annots);
        Ok(())
    }

    pub(super) fn x_load_annot(&self, place: &TPlace, annot: CSeq_annot) -> Result<(), CException> {
        let base = self.x_get_place(place)?;
        let annot = CPart::new(Arc::new(annot));
        base.x_load_annot(annot.clone());
        self.x_register_annots([annot], s_get_xref_tse(&base.m_Path, matches!(base.m_Object, EBasePart::Set(_))))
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
        let EBasePart::Set(set) = &base.m_Object else {
            NCBI_THROW!(CObjMgrException, eOtherError, "Gi where Bioseq-set id is expected");
        };
        let parents: Vec<CPart<CBioseq_set>> = std::iter::once(set).chain(&base.m_Parents).cloned().collect();
        let bioseqs: Vec<CPart<CBioseq>> = bioseqs.into_iter().map(|seq| CPart::new(Arc::new(seq))).collect();
        let mut numbers = vec![];
        let mut annots = vec![];
        {
            let mut contents = self.m_Contents.write().unwrap_or_else(|e| e.into_inner());
            for seq in &bioseqs {
                let mut path = base.m_Path.clone();
                path.push(SEntry { m_Number: contents.m_EntryCount, m_Class: None });
                contents.m_EntryCount += 1;
                annots.push(s_get_xref_tse(&path, false));
                let number = self.x_add_base(&mut contents, CBioseq_Base_Info::new(EBasePart::Seq(seq.clone()), parents.clone(), path));
                self.x_set_bioseq_ids(&mut contents, number)?;
                numbers.push(number);
            }
        }
        base.x_set_chunk_bioseqs(&bioseqs, chunk_id);
        for (seq, xref_tse) in bioseqs.iter().zip(annots) {
            self.x_register_annots(seq.find(|seq| seq.annot.as_ref()).iter().flat_map(|x| x.elements()), xref_tse)?;
        }
        self.x_update_bioseqs(&numbers)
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
