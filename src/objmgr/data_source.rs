//! objmgr/impl/data_source, tse_handle (`CTSE_LoadLock`): the entries that a loader has loaded, which are shared by all scopes.
//!
//! Entries that nothing uses are kept until there are more than `OBJMGR_BLOB_CACHE` of them. The original puts an entry in
//! this list when its last `CTSE_Lock` goes. Here the scopes and readers tell when they let go of one, and what only something
//! else had (a list of features) gets there when the next entry is loaded. Entries that were added to a
//! scope and those of BLAST databases are not here but in the scope.
use super::data_loader::*;
use super::objmgr_exception::CObjMgrException;
use super::tse_info::CTSE_Info;
use super::tse_split_info::CTSE_Split_Info;
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::*;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, RwLock, Weak};

/// Things by the ids they have. Equal ids have the same key.
pub(super) struct SIdIndex<T> {
    by_id: HashMap<string, Vec<(CSeq_id, Arc<T>)>>,
    /// text ids by accession and by name
    by_acc: HashMap<string, Vec<(CSeq_id, Arc<T>)>>,
    by_name: HashMap<string, Vec<(CSeq_id, Arc<T>)>>,
}

impl<T> Default for SIdIndex<T> {
    fn default() -> Self {
        SIdIndex { by_id: HashMap::new(), by_acc: HashMap::new(), by_name: HashMap::new() }
    }
}

impl<T> Clone for SIdIndex<T> {
    fn clone(&self) -> Self {
        SIdIndex { by_id: self.by_id.clone(), by_acc: self.by_acc.clone(), by_name: self.by_name.clone() }
    }
}

/// `x_IsDefaultSwissprotRelease`
fn x_is_default_swissprot_release(release: &[u8]) -> bool {
    release == b"reviewed" || release == b"unreviewed"
}

pub(super) fn s_key(id: &CSeq_id) -> string {
    id.as_fasta_string().to_ascii_uppercase()
}

impl<T> SIdIndex<T> {
    pub(super) fn values(&self) -> impl Iterator<Item = &Arc<T>> {
        self.by_id.values().flatten().map(|(_, info)| info)
    }

    pub(super) fn add(&mut self, id: &CSeq_id, info: &Arc<T>) {
        self.by_id.entry(s_key(id)).or_default().push((id.clone(), info.clone()));
        if let Some(tid) = id.get_textseq_id() {
            if let Some(acc) = &tid.accession {
                self.by_acc.entry(acc.to_ascii_uppercase()).or_default().push((id.clone(), info.clone()));
            }
            if let Some(name) = &tid.name {
                self.by_name.entry(name.to_ascii_uppercase()).or_default().push((id.clone(), info.clone()));
            }
        }
    }

    /// `ids` are those that it was added with
    pub(super) fn remove<'a>(&mut self, ids: impl IntoIterator<Item = &'a CSeq_id>, info: &Arc<T>) {
        fn remove<T>(map: &mut HashMap<string, Vec<(CSeq_id, Arc<T>)>>, key: string, info: &Arc<T>) {
            if let Some(v) = map.get_mut(&key) {
                v.retain(|(_, x)| !Arc::ptr_eq(x, info));
                if v.is_empty() {
                    map.remove(&key);
                }
            }
        }
        for id in ids {
            remove(&mut self.by_id, s_key(id), info);
            if let Some(tid) = id.get_textseq_id() {
                if let Some(acc) = &tid.accession {
                    remove(&mut self.by_acc, acc.to_ascii_uppercase(), info);
                }
                if let Some(name) = &tid.name {
                    remove(&mut self.by_name, name.to_ascii_uppercase(), info);
                }
            }
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.by_id.is_empty()
    }

    /// All with exactly this id, in the order they were added
    pub(super) fn find(&self, idh: &CSeq_id) -> impl Iterator<Item = &Arc<T>> {
        self.by_id.get(&s_key(idh)).into_iter().flatten().filter(move |(id, _)| id.compare(idh) == e_YES).map(|(_, info)| info)
    }

    /// All with an id that is written the same way
    pub(super) fn find_key(&self, id: &CSeq_id) -> impl Iterator<Item = &Arc<T>> {
        self.by_id.get(&s_key(id)).into_iter().flatten().map(|(_, info)| info)
    }

    /// `GetMatchingHandles(eAllowWeakMatch)`: all with this id or one that matches it
    fn find_matching(&self, idh: &CSeq_id) -> Vec<&Arc<T>> {
        let mut ret: Vec<&Arc<T>> = self.find(idh).collect();
        if let Some(tid) = idh.get_textseq_id() {
            for (map, key) in [(&self.by_acc, &tid.accession), (&self.by_name, &tid.name)] {
                let Some(key) = key else { continue };
                let hits = map.get(&key.to_ascii_uppercase()).into_iter().flatten();
                ret.extend(hits.filter(|(id, _)| s_is_weak_match(idh, id)).map(|(_, info)| info));
            }
        }
        ret
    }

    /// `GetMatchingHandles(eAllowWeakMatch)`, `IsBetter`: the best matching id (not exactly equal)
    pub(super) fn get_best_match(&self, idh: &CSeq_id) -> Option<&CSeq_id> {
        let tid = idh.get_textseq_id()?;
        let mut ret: Option<(Option<i32>, &CSeq_id)> = None;
        let mut hit = |version: Option<i32>, id| {
            if ret.is_none_or(|(best, _)| version > best) {
                ret = Some((version, id));
            }
        };
        if let Some(acc) = &tid.accession {
            for (id, _) in self.by_acc.get(&acc.to_ascii_uppercase()).into_iter().flatten() {
                let version = id.get_textseq_id().and_then(|x| x.version);
                if tid.version.is_none() || version == tid.version {
                    hit(version, id);
                }
            }
        }
        if let Some(name) = &tid.name {
            for (id, _) in self.by_name.get(&name.to_ascii_uppercase()).into_iter().flatten() {
                let Some(tst) = id.get_textseq_id() else { continue };
                if tst.accession.is_some() && tid.accession.is_some() {
                    // both accessions are set: a match was found by accession, if there is one
                    continue;
                }
                if let Some(release) = &tid.release {
                    let ignore = tst.release.is_none() && matches!(id, CSeq_id::e_Swissprot(_)) && x_is_default_swissprot_release(release);
                    if !ignore && tst.release.as_ref() != Some(release) {
                        continue;
                    }
                }
                hit(tst.version, id);
            }
        }
        ret.map(|(_, id)| id)
    }
}

#[derive(Default)]
struct SBlobs {
    /// `m_Blob_Map`
    m_Map: BTreeMap<CBlobIdKey, Arc<CTSE_Info>>,
    /// `m_Blob_Cache`: those that are not used, the first one is the next to go
    m_Cache: Vec<Arc<CTSE_Info>>,
}

impl SBlobs {
    /// The part of `x_ReleaseLastTSELock` that drops entries
    fn x_drop_tses(&mut self, cache_size: usize, to_delete: &mut Vec<Arc<CTSE_Info>>) {
        while self.m_Cache.len() > cache_size {
            let tse = self.m_Cache.remove(0);
            if let Some(blob_id) = tse.get_blob_id() {
                self.m_Map.remove(&CBlobIdKey(blob_id.clone()));
            }
            to_delete.push(tse);
        }
    }
}

/// `CTSE_Lock::x_Unlock`: to be called by one that has a reference and lets go of it now
pub fn x_unlock_tse(tse: &Arc<CTSE_Info>) {
    if let Some(loader) = tse.x_get_data_loader()
        && let Some(ds) = loader.get_data_source()
    {
        ds.x_release_last_tse_lock(tse);
    }
}

pub struct CDataSource {
    m_Loader: OnceLock<Weak<dyn CDataLoader>>,
    m_Blobs: Mutex<SBlobs>,
    /// `m_TSE_seq`
    m_TSE_seq: RwLock<SIdIndex<CTSE_Info>>,
}

/// An entry that may have to be loaded: until this is dropped or `set_loaded` is called nobody else can do so.
pub struct CTSE_LoadLock<'a> {
    m_DataSource: &'a CDataSource,
    m_Info: Arc<CTSE_Info>,
    m_LoadLock: bool,
}

/// `s_GetCacheSize`
fn s_get_cache_size() -> Result<usize, CException> {
    static S_CACHE_SIZE: OnceLock<usize> = OnceLock::new();
    if let Some(size) = S_CACHE_SIZE.get() {
        return Ok(*size);
    }
    let value = g_get_config_string("OBJMGR", "BLOB_CACHE", "OBJMGR_BLOB_CACHE", "10");
    let size = match NStr::string_to_int(&value, 0, 10) {
        Ok(size) => size as u32 as usize,
        Err(e) => return Err(e),
    };
    Ok(*S_CACHE_SIZE.get_or_init(|| size))
}

/// `s_GetBulkChunks`
/// `catch ( CLoaderException& exc ) { exc.SetFailedCall(s_FormatCall(...)); throw; }`
pub(super) trait IFailedCall {
    fn failed_call(self, method_name: &str, seq_id: &CSeq_id) -> Self;
    fn failed_call_of_ids<'a>(self, method_name: &str, ids: impl IntoIterator<Item = &'a CSeq_id>) -> Self;
}

impl<T> IFailedCall for Result<T, CException> {
    fn failed_call(self, method_name: &str, seq_id: &CSeq_id) -> Self {
        self.map_err(|exc| if exc.is_a("CLoaderException") { exc.extra(STR!("in ", method_name, "(", seq_id.as_fasta_string(), ")")) } else { exc })
    }

    fn failed_call_of_ids<'a>(self, method_name: &str, ids: impl IntoIterator<Item = &'a CSeq_id>) -> Self {
        self.map_err(|exc| {
            if !exc.is_a("CLoaderException") {
                return exc;
            }
            // `s_Format`
            let mut call = STR!("in ", method_name, "(");
            let mut separator = b'(';
            for id in ids {
                call.push(separator);
                separator = b',';
                call.extend(id.as_fasta_string());
            }
            call.extend(b"))");
            exc.extra(call)
        })
    }
}

pub(super) fn s_get_bulk_chunks() -> bool {
    static S_VALUE: OnceLock<bool> = OnceLock::new();
    *S_VALUE.get_or_init(|| NStr::string_to_bool(&g_get_config_string("OBJMGR", "BULK_CHUNKS", "OBJMGR_BULK_CHUNKS", "true")).unwrap_or(true))
}

impl CDataSource {
    pub fn new() -> Self {
        CDataSource { m_Loader: OnceLock::new(), m_Blobs: Mutex::default(), m_TSE_seq: RwLock::default() }
    }

    /// Must be called before anything is loaded
    pub fn set_loader(&self, loader: Weak<dyn CDataLoader>) {
        let _ = self.m_Loader.set(loader);
    }

    fn x_blobs(&self) -> MutexGuard<'_, SBlobs> {
        self.m_Blobs.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// `GetTSE_LoadLock`
    pub fn get_tse_load_lock(&self, blob_id: &TBlobId) -> Result<CTSE_LoadLock<'_>, CException> {
        self.x_release_tses(s_get_cache_size()?);
        let info = {
            let mut blobs = self.x_blobs();
            let info = blobs.m_Map.entry(CBlobIdKey(blob_id.clone())).or_insert_with(|| {
                let Some(loader) = self.m_Loader.get() else { unreachable!() };
                CTSE_Info::from_blob(blob_id.clone(), loader.clone())
            });
            info.clone()
        };
        let mut ret = CTSE_LoadLock { m_DataSource: self, m_Info: info, m_LoadLock: false };
        if !ret.is_loaded() {
            ret.m_Info.m_LoadMutex.lock();
            ret.m_LoadLock = true;
            if ret.is_loaded() {
                ret.release_load_lock();
            }
        }
        Ok(ret)
    }

    /// `GetTSE_LoadLockIfLoaded`
    pub fn get_tse_load_lock_if_loaded(&self, blob_id: &TBlobId) -> Option<CTSE_LoadLock<'_>> {
        let info = self.x_blobs().m_Map.get(&CBlobIdKey(blob_id.clone())).filter(|x| x.x_is_loaded()).cloned()?;
        Some(CTSE_LoadLock { m_DataSource: self, m_Info: info, m_LoadLock: false })
    }

    /// `GetLoadedBlob_ids(fKnown_bioseqs)`: the entries that have the sequence, loaded or in a chunk
    pub fn get_loaded_blob_ids(&self, idh: &CSeq_id_Handle) -> Vec<TBlobId> {
        let index = self.m_TSE_seq.read().unwrap_or_else(|e| e.into_inner());
        let ids: BTreeSet<CBlobIdKey> =
            index.find_matching(idh.get_seq_id()).iter().filter_map(|tse| tse.get_blob_id().cloned().map(CBlobIdKey)).collect();
        ids.into_iter().map(|x| x.0).collect()
    }

    /// `x_ReleaseLastTSELock` for all entries that nothing uses any more
    fn x_release_tses(&self, cache_size: usize) {
        let mut to_delete = vec![];
        {
            let mut blobs = self.x_blobs();
            let SBlobs { m_Map, m_Cache } = &mut *blobs;
            // used again; one reference is in the map, one in the list, and the others in the index of ids
            let is_used = |tse: &Arc<CTSE_Info>, own: usize| Arc::strong_count(tse) > own + tse.x_get_index_count();
            m_Cache.retain(|tse| !is_used(tse, 2));
            let mut unused: Vec<_> =
                m_Map.values().filter(|tse| tse.x_is_loaded() && !m_Cache.iter().any(|x| Arc::ptr_eq(x, tse)) && !is_used(tse, 1)).cloned().collect();
            unused.sort_by_key(|tse| tse.get_load_index());
            m_Cache.extend(unused);
            blobs.x_drop_tses(cache_size, &mut to_delete);
        }
        for tse in to_delete {
            self.x_unindex_tse(&tse);
        }
    }

    /// `x_ReleaseLastTSELock`, if the reference of the caller is the last one
    fn x_release_last_tse_lock(&self, tse: &Arc<CTSE_Info>) {
        let mut to_delete = vec![];
        {
            let mut blobs = self.x_blobs();
            let Some(blob_id) = tse.get_blob_id().filter(|_| tse.x_is_loaded()) else { return };
            if !blobs.m_Map.get(&CBlobIdKey(blob_id.clone())).is_some_and(|x| Arc::ptr_eq(x, tse)) {
                // already released
                return;
            }
            let position = blobs.m_Cache.iter().position(|x| Arc::ptr_eq(x, tse));
            if Arc::strong_count(tse) > 2 + position.is_some() as usize + tse.x_get_index_count() {
                return;
            }
            if let Some(i) = position {
                blobs.m_Cache.remove(i);
            }
            // those that are used again
            blobs.m_Cache.retain(|x| Arc::strong_count(x) <= 2 + x.x_get_index_count());
            blobs.m_Cache.push(tse.clone());
            blobs.x_drop_tses(s_get_cache_size().unwrap_or(10), &mut to_delete);
        }
        for tse in to_delete {
            self.x_unindex_tse(&tse);
        }
    }

    /// `x_IndexSeqTSE` of all ids
    fn x_index_tse(&self, tse: &Arc<CTSE_Info>) {
        let ids = tse.get_bioseqs_ids();
        let mut index = self.m_TSE_seq.write().unwrap_or_else(|e| e.into_inner());
        ids.iter().for_each(|id| index.add(id.get_seq_id(), tse));
        tse.x_set_index_count(ids.iter().map(|id| s_count_index_entries(id.get_seq_id())).sum());
    }

    fn x_unindex_tse(&self, tse: &Arc<CTSE_Info>) {
        let ids = tse.get_bioseqs_ids();
        self.m_TSE_seq.write().unwrap_or_else(|e| e.into_inner()).remove(ids.iter().map(|id| id.get_seq_id()), tse);
    }

    /// `x_FindBestTSE`: among all that are loaded
    fn x_find_best_tse(&self, handle: &CSeq_id) -> Result<Option<Arc<CTSE_Info>>, CException> {
        // GetBestTSEs()
        let mut best_set: Vec<Arc<CTSE_Info>> = self.m_TSE_seq.read().unwrap_or_else(|e| e.into_inner()).find(handle).cloned().collect();
        let Some(best) = best_set.iter().map(|x| x.get_blob_order()).min() else { return Ok(None) };
        best_set.retain(|x| x.get_blob_order() == best);
        if best_set.len() == 1 {
            return Ok(best_set.pop());
        }
        let idh = CSeq_id_Handle::get_handle(handle);
        if let Some(loader) = self.m_Loader.get().and_then(|x| x.upgrade())
            && let Some(best) = loader.resolve_conflict(&idh, &best_set)?
        {
            return Ok(Some(best));
        }
        NCBI_THROW!(CObjMgrException, eFindConflict, STR!("Multiple seq-id matches found for ", handle.as_fasta_string()));
    }

    /// `x_GetSeqMatch(idh, locks)`: the entry, and the id that it has
    pub(super) fn x_get_seq_match(&self, idh: &CSeq_id, locks: &[Arc<CTSE_Info>]) -> Result<Option<(Arc<CTSE_Info>, CSeq_id)>, CException> {
        if let Some(tse) = self.x_find_best_tse(idh)? {
            return Ok(Some((tse, idh.clone())));
        }
        let hit = self.m_TSE_seq.read().unwrap_or_else(|e| e.into_inner()).get_best_match(idh).cloned();
        let Some(hit) = hit else { return Ok(None) };
        let handle = CSeq_id_Handle::get_handle(&hit);
        locks.iter().try_for_each(|tse| tse.x_get_records(&handle, true))?;
        Ok(self.x_find_best_tse(&hit)?.map(|tse| (tse, hit)))
    }

    /// `x_GetSeqMatch(idh)`: nothing is loaded
    pub(super) fn x_get_loaded_match(&self, idh: &CSeq_id) -> Result<Option<(Arc<CTSE_Info>, CSeq_id)>, CException> {
        match self.x_get_seq_match(idh, &[]) {
            Err(exc) if exc.is("CObjMgrException", CObjMgrException::eFindConflict as i32) => Ok(None),
            ret => ret,
        }
    }

    /// The last part of `BestResolve` and `GetBlobs`: the best of what was loaded for an id
    pub(super) fn x_resolve(&self, idh: &CSeq_id, locks: &[Arc<CTSE_Info>]) -> Result<Option<(Arc<CTSE_Info>, CSeq_id)>, CException> {
        let handle = CSeq_id_Handle::get_handle(idh);
        locks.iter().try_for_each(|tse| tse.x_get_records(&handle, true))?;
        self.x_get_seq_match(idh, locks)
    }

    /// The part of `GetBlobs` that loads chunks of several entries together
    pub(super) fn x_load_bulk_chunks(loader: &dyn CDataLoader, tse_sets: &[(&CSeq_id, Vec<Arc<CTSE_Info>>)]) -> Result<(), CException> {
        if !s_get_bulk_chunks() {
            return Ok(());
        }
        let mut chunks = vec![];
        for (idh, tse_set) in tse_sets {
            for split_info in tse_set.iter().filter_map(|x| x.x_get_split_info()) {
                let handle = CSeq_id_Handle::get_handle(idh);
                split_info.x_add_chunks_for_get_records(&mut chunks, &handle);
                for hit in split_info.x_find_contained_ids(|id| s_is_weak_match(idh, id.get_seq_id())) {
                    if hit != handle {
                        split_info.x_add_chunks_for_get_records(&mut chunks, &hit);
                    }
                }
            }
        }
        if chunks.is_empty() {
            return Ok(());
        }
        CTSE_Split_Info::x_load_chunks_of(loader, chunks)
    }
}

impl Default for CDataSource {
    fn default() -> Self {
        Self::new()
    }
}

/// How many references `SIdIndex::add` makes
fn s_count_index_entries(id: &CSeq_id) -> usize {
    1 + id.get_textseq_id().map_or(0, |tid| tid.accession.is_some() as usize + tid.name.is_some() as usize)
}

/// Whether `id` is one of the ids that `GetMatchingHandles(eAllowWeakMatch)` finds for `idh`
pub(super) fn s_is_weak_match(idh: &CSeq_id, id: &CSeq_id) -> bool {
    if idh.compare(id) == e_YES {
        return true;
    }
    let mut index = SIdIndex::default();
    index.add(id, &Arc::new(()));
    index.get_best_match(idh).is_some()
}

impl CTSE_LoadLock<'_> {
    /// `IsLoaded`
    pub fn is_loaded(&self) -> bool {
        self.m_Info.x_is_loaded()
    }

    pub fn get_tse_info(&self) -> &Arc<CTSE_Info> {
        &self.m_Info
    }

    /// `SetLoaded`: scopes can use it from now on
    pub fn set_loaded(&mut self) {
        debug_assert!(self.m_LoadLock && !self.is_loaded());
        self.m_DataSource.x_index_tse(&self.m_Info);
        self.m_Info.x_set_loaded();
        self.release_load_lock();
    }

    pub fn release_load_lock(&mut self) {
        if std::mem::take(&mut self.m_LoadLock) {
            unsafe { self.m_Info.m_LoadMutex.unlock() };
        }
    }
}

impl Drop for CTSE_LoadLock<'_> {
    fn drop(&mut self) {
        self.release_load_lock();
        self.m_DataSource.x_release_last_tse_lock(&self.m_Info);
    }
}
