//! objmgr/scope, scope_impl, scope_info, data_source, tse_info: finding sequences by their ids.
//!
//! What is kept of the lookup: sources are searched by priority; different answers from several
//! sources of the same priority are a conflict, and nothing is found; among entries of one source one
//! that was found before wins, then the first one added; an id keeps its answer until data is added; an id without a version finds the latest version. Left out: annotations
//! of the data loader for BLAST databases, which has none, editing, scopes within scopes (`AddScope`), and history of unresolved ids.
pub use super::bioseq_handle::CBioseq_Handle;
pub use super::bioseq_info::CBioseq_Info;
use super::annot_selector::SAnnotSelector;
use super::data_loader::{CDataLoader, SLoadedTSE};
use super::data_source::*;
use super::object_manager::*;
use super::objmgr_exception::CObjMgrException;
use super::seq_id_sort::CSortedSeq_ids;
use super::seq_map::*;
use super::snp_annot_info::CTSE_SetObjectInfo;
pub use super::tse_info::CTSE_Info;
use super::tse_info::collect_bioseqs;
use crate::{NCBI_THROW, STR};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::string;
use crate::objects::seq_id_handle::{CSeq_id_Handle, s_identity, s_is_same_id};
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::seqloc::seq_loc::{CSeq_loc_CI, eEmpty_Skip, eOrder_Positional};
use crate::objects::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::Ordering::Relaxed;
use std::sync::{Arc, Mutex, RwLock, RwLockReadGuard};

/// The sequences of a data source by their ids
#[derive(Default, Clone)]
struct SIndex {
    m_Bioseqs: SIdIndex<CBioseq_Info>,
    /// `m_TSE_BySeqId`: entries of a loader's data source
    m_TSE_BySeqId: SIdIndex<CTSE_Info>,
    /// `CTSE_ScopeInfo::m_BioseqById`: their sequences in this scope, by address of the entry and the sequence
    m_TSE_Bioseqs: HashMap<usize, HashMap<usize, Arc<CBioseq_Info>>>,
    /// `m_StaticBlobs`, those with annotations: entries that were added, not loaded
    annot_tses: Vec<Arc<CTSE_Info>>,
}

fn x_resolved(info: &CBioseq_Info) -> bool {
    info.m_Resolved.load(Relaxed)
}

/// For lookups in the data source itself, which does not know what the scope has resolved
fn x_any(_: &CBioseq_Info) -> bool {
    true
}

impl Drop for SIndex {
    fn drop(&mut self) {
        if self.m_TSE_BySeqId.is_empty() {
            return;
        }
        self.m_Bioseqs = SIdIndex::default();
        self.m_TSE_Bioseqs.clear();
        let mut tses: Vec<Arc<CTSE_Info>> = std::mem::take(&mut self.m_TSE_BySeqId).values().cloned().collect();
        tses.sort_by_key(|tse| tse.get_load_index());
        tses.dedup_by(|a, b| Arc::ptr_eq(a, b));
        tses.iter().for_each(x_unlock_tse);
    }
}

impl SIndex {
    fn add(&mut self, info: &Arc<CBioseq_Info>) {
        info.bioseq().id.iter().for_each(|id| self.m_Bioseqs.add(id, info));
    }

    /// `x_FindBestTSE`
    fn find_exact(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Option<Arc<CBioseq_Info>> {
        // x_IsBetter: First of all we check if we already resolve bioseq with this id.
        self.m_Bioseqs.find(idh).find(|info| preferred(info)).or_else(|| self.m_Bioseqs.find(idh).next()).cloned()
    }

    /// `x_GetSeqMatch`
    fn get_seq_match(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Option<Arc<CBioseq_Info>> {
        // Try to find the best matching id (not exactly equal)
        self.find_exact(idh, preferred).or_else(|| self.find_exact(self.m_Bioseqs.get_best_match(idh)?, preferred))
    }

    /// `x_FindBestTSEInIndex`
    fn find_best_tse(&self, idh: &CSeq_id) -> Option<Arc<CTSE_Info>> {
        let has_resolved_bioseq = |tse: &Arc<CTSE_Info>| {
            let bioseqs = self.m_TSE_Bioseqs.get(&(Arc::as_ptr(tse) as usize));
            bioseqs.is_some_and(|x| x.values().any(|info| x_resolved(info) && info.bioseq().id.iter().any(|id| s_is_same_id(id, idh))))
        };
        self.m_TSE_BySeqId.find(idh).min_by_key(|tse| (!has_resolved_bioseq(tse), tse.get_blob_order(), tse.get_load_index())).cloned()
    }

    /// `x_GetSeqMatch`: the entry, and the id that it has
    fn get_tse_match(&self, idh: &CSeq_id) -> Option<(Arc<CTSE_Info>, CSeq_id)> {
        if self.m_TSE_BySeqId.is_empty() {
            return None;
        }
        if let Some(tse) = self.find_best_tse(idh) {
            return Some((tse, idh.clone()));
        }
        let hit = self.m_TSE_BySeqId.get_best_match(idh)?;
        Some((self.find_best_tse(hit)?, hit.clone()))
    }

    /// The sequence that is this object
    fn find_object(&self, seq: &CBioseq) -> Option<Arc<CBioseq_Info>> {
        let id = seq.id.first()?;
        self.m_Bioseqs.find(id).find(|info| std::ptr::eq(info.bioseq(), seq)).cloned()
    }
}

/// `TTSE_LockMatchSet`: entries with annotations, and the ids to look for in them
pub type TTSE_LockMatchSet = Vec<(Arc<CTSE_Info>, CSeq_id_Handle)>;

/// `CDataSource` with its `CDataSource_ScopeInfo`
struct CDataSource_ScopeInfo {
    /// without a loader it is for entries added to the scope
    m_Loader: Option<Arc<dyn CDataLoader>>,
    /// `IsConst()`: for entries added as const objects
    m_IsConst: bool,
    m_Index: RwLock<SIndex>,
    /// The part of `CDataSource::m_InfoMap` that is for sequences of other data sources that were added as they are, by address
    m_InfoMap: Mutex<HashMap<usize, (Arc<CBioseq_Info>, usize)>>,
}

impl CDataSource_ScopeInfo {
    fn new(loader: Option<Arc<dyn CDataLoader>>) -> Self {
        CDataSource_ScopeInfo { m_Loader: loader, m_IsConst: false, m_Index: RwLock::default(), m_InfoMap: Mutex::default() }
    }

    fn can_be_edited(&self) -> bool {
        self.m_Loader.is_none() && !self.m_IsConst
    }

    fn x_read(&self) -> RwLockReadGuard<'_, SIndex> {
        self.m_Index.read().unwrap_or_else(|e| e.into_inner())
    }

    /// `x_GetSeqMatch`: nothing is loaded but parts of entries that are known
    fn x_get_seq_match(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        let tse_match = {
            let index = self.x_read();
            if let Some(info) = index.get_seq_match(idh, preferred) {
                return Ok(Some(info));
            }
            index.get_tse_match(idh)
        };
        tse_match.map_or(Ok(None), |(tse, id)| self.x_set_match(&tse, &id))
    }

    /// `x_SetMatch`: the sequence of an entry of the loader's data source
    fn x_set_match(&self, tse: &Arc<CTSE_Info>, id: &CSeq_id) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        let Some(seq) = tse.find_bioseq(&CSeq_id_Handle::get_handle(id))? else { return Ok(None) };
        Ok(Some(self.x_get_bioseq_info(tse, seq)))
    }

    /// `GetTSE_Lock`: the entry is part of the scope from now on; and the information about its sequence
    fn x_get_bioseq_info(&self, tse: &Arc<CTSE_Info>, seq: &CBioseq) -> Arc<CBioseq_Info> {
        let (tse_key, seq_key) = (Arc::as_ptr(tse) as usize, seq as *const CBioseq as usize);
        if let Some(info) = self.x_read().m_TSE_Bioseqs.get(&tse_key).and_then(|x| x.get(&seq_key)) {
            return info.clone();
        }
        let mut index = self.m_Index.write().unwrap_or_else(|e| e.into_inner());
        if !index.m_TSE_Bioseqs.contains_key(&tse_key) {
            tse.get_bioseqs_ids().iter().for_each(|id| index.m_TSE_BySeqId.add(id.get_seq_id(), tse));
        }
        let new_info = || Arc::new(CBioseq_Info::new(seq, tse.x_get_parents(seq), tse.clone(), vec![]));
        index.m_TSE_Bioseqs.entry(tse_key).or_default().entry(seq_key).or_insert_with(new_info).clone()
    }

    fn best_resolve(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        if let Some(info) = self.x_get_seq_match(idh, preferred)? {
            return Ok(Some(info));
        }
        let Some(loader) = &self.m_Loader else { return Ok(None) };
        // Try to load the sequence from the data source
        let mut locks = vec![];
        let records = match loader.get_records(idh).failed_call("GetRecords", idh) {
            // `CScope_Impl::x_FindBioseqInfo`
            Err(exc) if exc.is_a("CBlobStateException") => return Ok(None),
            records => records?,
        };
        for tse in records {
            match tse {
                SLoadedTSE::Entry { entry, chunks } => drop(self.add_tse(&entry, chunks, Default::default())?),
                SLoadedTSE::Tse(tse) => locks.push(tse),
            }
        }
        match loader.get_data_source() {
            Some(ds) => ds.x_resolve(idh, &locks)?.map_or(Ok(None), |(tse, id)| self.x_set_match(&tse, &id)),
            None => Ok(self.x_read().get_seq_match(idh, preferred)),
        }
    }

    /// `GetBlobs(match_map)` of a loader that loads several entries at once
    fn get_blobs(&self, loader: &Arc<dyn CDataLoader>, match_map: Vec<(&CSeq_id, &mut Option<Arc<CBioseq_Info>>)>) -> Result<(), CException> {
        let mut ids: Vec<CSeq_id> = vec![];
        let mut places = HashMap::new();
        for (id, _) in &match_map {
            places.entry(id.as_fasta_string()).or_insert_with(|| {
                ids.push((*id).clone());
                ids.len() - 1
            });
        }
        if ids.is_empty() {
            return Ok(());
        }
        let mut found = Vec::with_capacity(ids.len());
        if let Some(ds) = loader.get_data_source() {
            let mut tse_sets: Vec<(&CSeq_id, Vec<Arc<CTSE_Info>>)> = Vec::with_capacity(ids.len());
            const limit_blobs_request: usize = 200;
            for part in ids.chunks(limit_blobs_request) {
                for (id, tse_set) in part.iter().zip(loader.get_blobs(part).failed_call_of_ids("GetBlobs", part)?) {
                    tse_sets.push((id, tse_set.into_iter().filter_map(|x| if let SLoadedTSE::Tse(tse) = x { Some(tse) } else { None }).collect()));
                }
            }
            CDataSource::x_load_bulk_chunks(&**loader, &tse_sets)?;
            let mut matches = vec![];
            for (id, locks) in &tse_sets {
                matches.push(ds.x_resolve(id, locks)?);
            }
            for r#match in matches {
                found.push(r#match.map_or(Ok(None), |(tse, id)| self.x_set_match(&tse, &id))?);
            }
        } else {
            for (id, tse) in ids.iter().zip(loader.get_blobs(&ids).failed_call_of_ids("GetBlobs", &ids)?) {
                // x_GetSeqMatch(idh, locks): only in the entry for this id
                let mut index = SIndex::default();
                for tse in tse {
                    if let SLoadedTSE::Entry { entry, chunks } = tse {
                        self.add_tse(&entry, chunks, Default::default())?.iter().for_each(|info| index.add(info));
                    }
                }
                found.push(index.get_seq_match(id, x_any));
            }
        }
        for (id, r#match) in match_map {
            *r#match = found[places[&id.as_fasta_string()]].clone();
        }
        Ok(())
    }

    fn add_tse(&self, entry: &Arc<CSeq_entry>, chunks: Vec<Arc<CChunk>>, set_info: CTSE_SetObjectInfo) -> Result<Vec<Arc<CBioseq_Info>>, CException> {
        let mut seqs = vec![];
        collect_bioseqs(entry, &mut |seq| seqs.push(seq as *const CBioseq));
        let tse = CTSE_Info::from_entry(entry, seqs, set_info)?;
        self.x_add_static_tse(&tse);
        let ret = tse.x_get_bioseqs().into_iter().map(|(seq, parents)| self.add_bioseq(CBioseq_Info::new(seq, parents, tse.clone(), chunks.clone()))).collect();
        // x_ClearCacheOnNewData: this indexes the annotations
        if tse.has_annot() {
            drop(tse.get_annot_index()?);
        }
        Ok(ret)
    }

    /// `CDataSource::x_GetSeqMatch(idh)`: a sequence that is loaded, also if it isn't in this scope
    fn x_get_loaded_match(&self, idh: &CSeq_id) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        if let Some(info) = self.x_read().get_seq_match(idh, x_any) {
            return Ok(Some(info));
        }
        let Some(ds) = self.m_Loader.as_ref().and_then(|x| x.get_data_source()) else { return Ok(None) };
        let Some((tse, id)) = ds.x_get_loaded_match(idh)? else { return Ok(None) };
        // not in the scope
        let Some(seq) = tse.find_bioseq(&CSeq_id_Handle::get_handle(&id))? else { return Ok(None) };
        Ok(Some(Arc::new(CBioseq_Info::new(seq, tse.x_get_parents(seq), tse.clone(), vec![]))))
    }

    /// The sequence that is this object
    fn x_find_object(&self, seq: &CBioseq) -> Option<Arc<CBioseq_Info>> {
        let tse = {
            let index = self.x_read();
            if let Some(info) = index.find_object(seq) {
                return Some(info);
            }
            index.m_TSE_BySeqId.find(seq.id.first()?).find(|tse| tse.x_has_object(seq)).cloned()?
        };
        Some(self.x_get_bioseq_info(&tse, seq))
    }

    /// Whether the entry of this sequence is one of this data source
    fn x_has_info(&self, info: &Arc<CBioseq_Info>) -> bool {
        self.x_find_object(info.bioseq()).is_some_and(|x| Arc::ptr_eq(&x, info))
    }

    /// `CDataSource::GetTSESetWithBioseqAnnots`, the entries of the loader
    fn get_external_tses(&self, info: &Arc<CBioseq_Info>, sel: Option<&SAnnotSelector>) -> Result<Vec<Arc<CTSE_Info>>, CException> {
        if let Some(tses) = info.m_BioseqAnnotRef_Info.get() {
            return Ok(tses.clone());
        }
        let tses = self.m_Loader.as_ref().map_or(Ok(vec![]), |loader| {
            let ids = &info.bioseq().id;
            loader.get_external_annot_records(ids, sel).failed_call_of_ids("GetExternalAnnotRecordsNA", ids)
        })?;
        Ok(info.m_BioseqAnnotRef_Info.get_or_init(|| tses).clone())
    }

    /// `CDataSource::x_Map` of a sequence. The original tells the addresses of the information about it, here they are those
    /// of the entries it was added with.
    fn x_map(&self, object: &Arc<CBioseq_Info>, entry: &Arc<CSeq_entry>) -> Result<(), CException> {
        let obj = Arc::as_ptr(object) as usize;
        let mut map = self.m_InfoMap.lock().unwrap_or_else(|e| e.into_inner());
        let info = Arc::as_ptr(entry) as usize;
        if let Some((_, was)) = map.get(&obj) {
            NCBI_THROW!(CObjMgrException, eOtherError, STR!("CDataSource::x_Map(): object already mapped: N4ncbi7objects7CBioseqE obj: ", format!("{obj:#x}"),
                " N4ncbi7objects12CBioseq_InfoE info: ", format!("{info:#x}"), " was: ", format!("{was:#x}")));
        }
        map.insert(obj, (object.clone(), info));
        Ok(())
    }

    fn x_add_static_tse(&self, tse: &Arc<CTSE_Info>) {
        if self.m_Loader.is_none() && tse.has_annot() {
            self.m_Index.write().unwrap_or_else(|e| e.into_inner()).annot_tses.push(tse.clone());
        }
    }

    /// `x_AddTSEOrphanAnnots` for all entries of the loader or that were added, except `tse`
    fn get_tse_set_with_orphan_annots(
        &self, ids: &[CSeq_id_Handle], tse: Option<&Arc<CTSE_Info>>, sel: Option<&SAnnotSelector>, ret: &mut TTSE_LockMatchSet,
    ) -> Result<(), CException> {
        let mut annot_tses = self.m_Index.read().unwrap_or_else(|e| e.into_inner()).annot_tses.clone();
        if let Some(loader) = &self.m_Loader {
            for id in ids {
                for it in loader.get_orphan_annot_records(id, sel).failed_call_of_ids("GetOrphanAnnotRecordsNA(", ids.iter().map(|id| id.get_seq_id()))? {
                    if !annot_tses.iter().any(|x| Arc::ptr_eq(x, &it)) {
                        annot_tses.push(it);
                    }
                }
            }
        }
        for it in &annot_tses {
            // not orphan if it has the sequence
            if tse.is_some_and(|tse| Arc::ptr_eq(tse, it)) || ids.iter().any(|id| it.contains_matching_bioseq(id.get_seq_id())) {
                continue;
            }
            for id in ids {
                ret.extend(it.get_annot_ids(id.get_seq_id())?.into_iter().map(|id| (it.clone(), id)));
            }
        }
        Ok(())
    }

    fn add_bioseq(&self, info: CBioseq_Info) -> Arc<CBioseq_Info> {
        let info = Arc::new(info);
        self.m_Index.write().unwrap_or_else(|e| e.into_inner()).add(&info);
        info
    }
}

/// `CPriorityNode`: one data source, or the data sources of another scope
enum CPriorityNode {
    Leaf(Arc<CDataSource_ScopeInfo>),
    Tree(CPriorityTree),
}

/// Data sources in order of priority
#[derive(Default)]
struct CPriorityTree(BTreeMap<TPriority, Vec<CPriorityNode>>);

impl CPriorityTree {
    /// `CPriority_I`: all data sources, in order
    fn leaves(&self) -> Vec<&Arc<CDataSource_ScopeInfo>> {
        fn collect<'a>(tree: &'a CPriorityTree, out: &mut Vec<&'a Arc<CDataSource_ScopeInfo>>) {
            for node in tree.0.values().flatten() {
                match node {
                    CPriorityNode::Leaf(ds) => out.push(ds),
                    CPriorityNode::Tree(tree) => collect(tree, out),
                }
            }
        }
        let mut out = vec![];
        collect(self, &mut out);
        out
    }

    /// `CScope_Impl::x_GetDSInfo`: a loader has one `CDataSource_ScopeInfo` in a scope
    fn get_ds_info(&self, loader: &Arc<dyn CDataLoader>) -> Arc<CDataSource_ScopeInfo> {
        let same = |ds: &&Arc<CDataSource_ScopeInfo>| ds.m_Loader.as_ref().is_some_and(|x| Arc::ptr_eq(x, loader));
        self.leaves().into_iter().find(same).cloned().unwrap_or_else(|| Arc::new(CDataSource_ScopeInfo::new(Some(loader.clone()))))
    }

    /// `CPriorityTree(CScope_Impl& scope, const CPriorityTree& tree)`, where `scope` has the sources `dst`
    fn copy_to(&self, dst: &CPriorityTree) -> CPriorityTree {
        let copy = |node: &CPriorityNode| match node {
            CPriorityNode::Tree(tree) => CPriorityNode::Tree(tree.copy_to(dst)),
            CPriorityNode::Leaf(ds) => CPriorityNode::Leaf(match &ds.m_Loader {
                // shared -> use original DS
                Some(loader) => dst.get_ds_info(loader),
                // private -> copy DS content
                None => {
                    let index = ds.m_Index.read().unwrap_or_else(|e| e.into_inner()).clone();
                    Arc::new(CDataSource_ScopeInfo { m_Loader: None, m_IsConst: ds.m_IsConst, m_Index: RwLock::new(index), m_InfoMap: Mutex::new(ds.m_InfoMap.lock().unwrap_or_else(|e| e.into_inner()).clone()) })
                }
            }),
        };
        CPriorityTree(self.0.iter().map(|(priority, nodes)| (*priority, nodes.iter().map(copy).collect())).collect())
    }

    /// Removes the data sources of added entries
    fn erase_editable(&mut self) {
        self.0.values_mut().for_each(|nodes| {
            nodes.retain_mut(|node| match node {
                CPriorityNode::Leaf(ds) => ds.m_Loader.is_some(),
                CPriorityNode::Tree(tree) => {
                    tree.erase_editable();
                    !tree.0.is_empty()
                }
            })
        });
        self.0.retain(|_, nodes| !nodes.is_empty());
    }

    /// `x_FindBioseqInfo`: the sequence, and if its data source is for entries added to the scope.
    fn find_bioseq_info(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<(Arc<CBioseq_Info>, bool)>, CException> {
        for nodes in self.0.values() {
            // Search in all nodes of the same priority regardless of previous results
            let mut ret: Option<(Arc<CBioseq_Info>, bool)> = None;
            for node in nodes {
                let new_ret = match node {
                    CPriorityNode::Leaf(ds) => ds.best_resolve(idh, preferred)?.map(|info| (info, ds.can_be_edited())),
                    CPriorityNode::Tree(tree) => tree.find_bioseq_info(idh, preferred)?,
                };
                let Some(new_ret) = new_ret else { continue };
                if let Some((info, editable)) = &ret
                    && !Arc::ptr_eq(info, &new_ret.0)
                    && *editable == new_ret.1
                {
                    // conflict
                    return Ok(None);
                }
                if ret.is_none() || new_ret.1 {
                    ret = Some(new_ret);
                }
            }
            // Don't process lower priority nodes if something was found
            if ret.is_some() {
                return Ok(ret);
            }
        }
        Ok(None)
    }
}

struct CScope_Impl {
    /// Data sources in order of priority
    m_setDataSrc: RwLock<CPriorityTree>,
    /// The answers so far, by id
    m_Seq_idMap: RwLock<HashMap<string, Arc<CBioseq_Info>>>,
}

/// A scope is a handle: copies refer to the same set of sequences.
#[derive(Clone)]
pub struct CScope(Arc<CScope_Impl>);

impl CScope {
    /// `CScope(CObjectManager&)`
    pub fn new() -> Self {
        CScope(Arc::new(CScope_Impl { m_setDataSrc: RwLock::default(), m_Seq_idMap: RwLock::default() }))
    }

    /// The same scope, not only equal contents.
    pub fn ptr_eq(&self, other: &CScope) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }

    fn x_add_source(&self, loader: Arc<dyn CDataLoader>, priority: TPriority) {
        let mut srcs = self.0.m_setDataSrc.write().unwrap_or_else(|e| e.into_inner());
        let ds = srcs.get_ds_info(&loader);
        let nodes = srcs.0.entry(priority).or_default();
        // already there?
        if !nodes.iter().any(|n| matches!(n, CPriorityNode::Leaf(x) if Arc::ptr_eq(x, &ds))) {
            nodes.push(CPriorityNode::Leaf(ds));
        }
    }

    /// Add default data loaders from object manager
    pub fn add_defaults(&self, priority: TPriority) {
        for ds in CObjectManager::get_instance().acquire_default_data_sources() {
            self.x_add_source(ds.loader, if priority == CObjectManager::kPriority_Default { ds.priority } else { priority });
        }
    }

    /// Adds a loader that isn't registered in the object manager, so that only this scope has it.
    pub(crate) fn add_data_loader_object(&self, loader: Arc<dyn CDataLoader>, priority: TPriority) {
        self.x_add_source(loader, priority);
    }

    /// Add data loader by name.
    pub fn add_data_loader(&self, loader_name: &[u8], priority: TPriority) -> Result<(), CException> {
        let ds = CObjectManager::get_instance().acquire_data_loader(loader_name)?;
        self.x_add_source(ds.loader, if priority == CObjectManager::kPriority_Default { ds.priority } else { priority });
        Ok(())
    }

    /// Add the scope's datasources as a single group with the given priority. All data sources (data loaders and
    /// explicitly added data) with priorities lower than kPriority_NotSet are added.
    pub fn add_scope(&self, scope: &CScope, priority: TPriority) {
        let priority = if priority == CObjectManager::kPriority_Default { 9 } else { priority };
        let src = scope.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        let tree = if self.ptr_eq(scope) { src.copy_to(&src) } else { src.copy_to(&self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner())) };
        drop(src);
        self.0.m_setDataSrc.write().unwrap_or_else(|e| e.into_inner()).0.entry(priority).or_default().push(CPriorityNode::Tree(tree));
    }

    /// `GetEditDS`, or `GetConstDS`. The default priority stays -1 here, not `kPriority_Entry`, so that entries that were
    /// added come before the sources of `add_scope`.
    fn x_get_static_ds(&self, priority: TPriority, is_const: bool) -> Arc<CDataSource_ScopeInfo> {
        let mut srcs = self.0.m_setDataSrc.write().unwrap_or_else(|e| e.into_inner());
        let nodes = srcs.0.entry(priority).or_default();
        for node in nodes.iter() {
            if let CPriorityNode::Leaf(ds) = node
                && ds.m_Loader.is_none()
                && ds.m_IsConst == is_const
            {
                return ds.clone();
            }
        }
        let ds = Arc::new(CDataSource_ScopeInfo { m_IsConst: is_const, ..CDataSource_ScopeInfo::new(None) });
        nodes.push(CPriorityNode::Leaf(ds.clone()));
        ds
    }

    /// Add seq_entry, default priority is higher than for defaults or loaders. Returns the handles of
    /// its sequences, in order.
    pub fn add_top_level_seq_entry(&self, top_entry: &Arc<CSeq_entry>, priority: TPriority) -> Result<Vec<CBioseq_Handle>, CException> {
        self.add_top_level_seq_entry_with_info(top_entry, priority, Default::default())
    }

    /// The same with tables of variations, which the original has only in entries of data loaders
    pub fn add_top_level_seq_entry_with_info(&self, top_entry: &Arc<CSeq_entry>, priority: TPriority, set_info: CTSE_SetObjectInfo) -> Result<Vec<CBioseq_Handle>, CException> {
        let infos = self.x_get_static_ds(priority, false).add_tse(top_entry, vec![], set_info)?;
        Ok(infos.into_iter().map(|info| CBioseq_Handle::new(None, self.clone(), info)).collect())
    }

    /// `AddTopLevelSeqEntry` of an entry that was made with the complete `CBioseq` of `object`. Here it has a copy.
    pub fn add_top_level_seq_entry_of(&self, top_entry: &Arc<CSeq_entry>, object: &CBioseq_Handle, priority: TPriority) -> Result<Vec<CBioseq_Handle>, CException> {
        self.x_get_static_ds(priority, false).x_map(object.x_get_info_arc(), top_entry)?;
        self.add_top_level_seq_entry(top_entry, priority)
    }

    /// `x_GetBioseq_Lock(bioseq, eMissing_Null)`: looks for the object, not for its ids
    fn x_has_bioseq(&self, bioseq: &CBioseq) -> bool {
        self.x_find_object(bioseq).is_some()
    }

    /// Add bioseq, return bioseq handle: `AddBioseq(CBioseq&)`
    pub fn add_bioseq(&self, bioseq: &Arc<CBioseq>, priority: TPriority) -> Result<CBioseq_Handle, CException> {
        self.x_add_bioseq(bioseq, priority, false)
    }

    /// Add shared Bioseq as const, so that it cannot be modified by the object manager: `AddBioseq(const CBioseq&)`
    pub fn add_shared_bioseq(&self, bioseq: &Arc<CBioseq>, priority: TPriority) -> Result<CBioseq_Handle, CException> {
        self.x_add_bioseq(bioseq, priority, true)
    }

    fn x_add_bioseq(&self, bioseq: &Arc<CBioseq>, priority: TPriority, is_const: bool) -> Result<CBioseq_Handle, CException> {
        // first check if object already added to the scope
        if self.x_has_bioseq(bioseq) {
            NCBI_THROW!(CObjMgrException, eAddDataError, "Bioseq already added to the scope");
        }
        let tse = CTSE_Info::from_bioseq(bioseq)?;
        let ds = self.x_get_static_ds(priority, is_const);
        ds.x_add_static_tse(&tse);
        let info = ds.add_bioseq(CBioseq_Info::new(&**bioseq, vec![], tse.clone(), vec![]));
        info.m_Resolved.store(true, Relaxed);
        if tse.has_annot() {
            drop(tse.get_annot_index()?);
        }
        Ok(CBioseq_Handle::new(None, self.clone(), info))
    }

    fn x_seq_id_map(&self, idh: &CSeq_id) -> Option<Arc<CBioseq_Info>> {
        self.0.m_Seq_idMap.read().unwrap_or_else(|e| e.into_inner()).get(&s_identity(idh)).cloned()
    }

    /// Forgets the answers so far. New data and new data sources don't change them, even if there are now others with
    /// the same id (`x_ClearCacheOnNewData`, `x_ClearCacheOnNewDS`).
    fn x_clear_cache(&self) {
        self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// `x_GetBioseq_Info`
    fn x_get_bioseq_info(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        if let Some(info) = self.x_seq_id_map(idh) {
            return Ok(Some(info));
        }
        let info = self.x_find_bioseq_info(idh, preferred)?;
        if let Some(info) = &info {
            info.m_Resolved.store(true, Relaxed);
            self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).insert(s_identity(idh), info.clone());
        }
        Ok(info)
    }

    /// `x_FindBioseqInfo`
    fn x_find_bioseq_info(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        Ok(srcs.find_bioseq_info(idh, preferred)?.map(|x| x.0))
    }

    /// Get bioseq handle by seq-id; `None` for the original's empty handle.
    pub fn get_bioseq_handle(&self, id: &CSeq_id) -> Result<Option<CBioseq_Handle>, CException> {
        self.x_get_bioseq_handle(id, x_resolved)
    }

    fn x_get_bioseq_handle(&self, id: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<CBioseq_Handle>, CException> {
        if matches!(id, CSeq_id::e_not_set) {
            return Ok(None);
        }
        Ok(self.x_get_bioseq_info(id, preferred)?.map(|info| CBioseq_Handle::new(Some(id.clone()), self.clone(), info)))
    }

    /// `x_FindBioseq_Info(eGetBioseq_Loaded)`: nothing is loaded
    fn x_find_loaded(&self, idh: &CSeq_id) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        if let Some(info) = self.x_seq_id_map(idh) {
            return Ok(Some(info));
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            if let Some(info) = ds.x_get_seq_match(idh, x_resolved)? {
                return Ok(Some(info));
            }
        }
        Ok(None)
    }

    fn x_find_object(&self, seq: &CBioseq) -> Option<Arc<CBioseq_Info>> {
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        srcs.leaves().into_iter().find_map(|ds| ds.x_find_object(seq))
    }

    /// `GetBioseqHandleFromTSE`
    pub fn get_bioseq_handle_from_tse(&self, idh: &CSeq_id, tse: &Arc<CTSE_Info>) -> Result<Option<CBioseq_Handle>, CException> {
        let in_tse = |info: &Arc<CBioseq_Info>| Arc::ptr_eq(info.get_tse_info(), tse);
        let info = match self.x_find_loaded(idh)?.filter(in_tse) {
            Some(info) => Some(info),
            None => tse.find_matching_bioseq(idh)?.and_then(|seq| self.x_find_object(seq)),
        };
        Ok(info.map(|info| CBioseq_Handle::new(Some(idh.clone()), self.clone(), info)))
    }

    /// `x_GetSynonyms`, without weaker forms of the ids; those are found by `CTSE_Info::get_annot_ids`.
    fn x_get_synonyms(&self, info: &Arc<CBioseq_Info>) -> Vec<CSeq_id_Handle> {
        let mut ret: Vec<CSeq_id_Handle> = info.bioseq().id.iter().map(CSeq_id_Handle::get_handle).collect();
        ret.sort();
        ret.dedup();
        ret
    }

    /// `GetSynonyms(id)`: all ids of the sequence, in its order; none if it isn't found. Weaker forms of the ids, that the
    /// original has too, are left out.
    pub fn get_synonyms(&self, idh: &CSeq_id) -> Result<Option<Vec<CSeq_id>>, CException> {
        let Some(info) = self.x_get_bioseq_info(idh, x_resolved)? else { return Ok(None) };
        // x_AddSynonym: an id that was already found to be another sequence is not one
        let is_synonym = |id: &&CSeq_id| self.x_seq_id_map(id).is_none_or(|x| Arc::ptr_eq(&x, &info));
        Ok(Some(info.bioseq().id.iter().filter(is_synonym).cloned().collect()))
    }

    /// `GetBioseqHandle(loc)`: the sequence of a location, or the master of the segments that it is on
    pub fn get_bioseq_handle_for_loc(&self, loc: &CSeq_loc) -> Result<Option<CBioseq_Handle>, CException> {
        let citer = CSeq_loc_CI::new(loc, eEmpty_Skip, eOrder_Positional)?;
        let ids: BTreeSet<CSeq_id_Handle> = citer.m_Ranges.iter().map(|x| CSeq_id_Handle::get_handle(x.m_Id)).collect();
        // The original looks for the first one again and again
        let Some(first) = ids.first() else { return Ok(None) };
        let Some(bh) = self.get_bioseq_handle(first.get_seq_id())? else {
            if ids.len() == 1 {
                return Ok(None);
            }
            NCBI_THROW!(CObjMgrException, eFindFailed, "CScope_Impl::GetBioseqHandle: Seq-loc references multiple unresolvable seq-ids");
        };

        let tse = bh.get_tse_info().clone();
        let mut valid = true;
        if let Some(master) = tse.get_seg_set_master() {
            let segs = tse.get_master_seq_segments();
            let mut master = Some(unsafe { &*master });
            // Segmented set - check if all ids are parts of the segset, return master sequence.
            for id in &ids {
                if deref(segs.as_deref())?.find_seg(id).is_none() {
                    if ids.len() > 1 {
                        valid = false;
                    } else {
                        // Allow a single bioseq which is not a segment (it can be the master sequence or a standalone
                        // sequence).
                        master = None;
                    }
                    break;
                }
            }
            if valid && let Some(master) = master {
                return Ok(self.x_get_handle_of(master));
            }
        } else if ids.len() > 1 {
            // Multiple ids, not a segset.
            valid = false;
        }
        if !valid {
            NCBI_THROW!(CObjMgrException, eFindFailed, "CScope_Impl::GetBioseqHandle: Seq-loc references multiple seq-ids");
        }
        Ok(Some(bh))
    }

    /// `GetBioseqHandle(CBioseq_Info)`: the handle of a sequence that is part of an entry of this scope
    pub(super) fn x_get_handle_of(&self, seq: &CBioseq) -> Option<CBioseq_Handle> {
        Some(CBioseq_Handle::new(None, self.clone(), self.x_find_object(seq)?))
    }

    /// `GetBioseqHandle(id, eGetBioseq_Loaded)`
    pub fn get_loaded_bioseq_handle(&self, idh: &CSeq_id) -> Result<Option<CBioseq_Handle>, CException> {
        Ok(self.x_find_loaded(idh)?.map(|info| CBioseq_Handle::new(Some(idh.clone()), self.clone(), info)))
    }

    /// `GetSynonyms`, only those for which the entry has annotations. An id that was already found to be another sequence
    /// is not one.
    pub(super) fn get_synonyms_with_annots(&self, bh: &CBioseq_Handle, tse: &Arc<CTSE_Info>) -> Result<TTSE_LockMatchSet, CException> {
        let info = bh.x_get_info_arc();
        let mut ret = vec![];
        for id in self.x_get_synonyms(info) {
            for syn in tse.get_annot_ids(id.get_seq_id())? {
                if self.x_seq_id_map(syn.get_seq_id()).is_none_or(|x| Arc::ptr_eq(&x, info)) {
                    ret.push((tse.clone(), syn));
                }
            }
        }
        Ok(Self::x_sort_unique(ret))
    }

    /// `x_GetTSESetWithBioseqAnnots`: entries with annotations on a sequence. Weaker forms of its ids are looked for in each entry.
    pub(super) fn get_tse_set_with_annots(&self, bh: &CBioseq_Handle, sel: Option<&SAnnotSelector>) -> Result<TTSE_LockMatchSet, CException> {
        let info = bh.x_get_info_arc();
        let tse = info.get_tse_info();
        let mut lock: TTSE_LockMatchSet = vec![];
        let ids = self.x_get_synonyms(info);
        let mut add_tse_bioseq_annots = |tse: &Arc<CTSE_Info>| -> Result<(), CException> {
            ids.iter().try_for_each(|id| tse.x_get_records(id, false))?;
            for id in &ids {
                lock.extend(tse.get_annot_ids(id.get_seq_id())?.into_iter().map(|id| (tse.clone(), id)));
            }
            Ok(())
        };
        add_tse_bioseq_annots(tse)?;
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        let mut own = vec![];
        for ds in srcs.leaves() {
            let is_own = ds.x_has_info(info);
            if is_own {
                ds.get_external_tses(info, sel)?.iter().try_for_each(&mut add_tse_bioseq_annots)?;
            }
            own.push((ds, is_own));
        }
        for (ds, is_own) in own {
            ds.get_tse_set_with_orphan_annots(&ids, is_own.then_some(tse), sel, &mut lock)?;
        }
        Ok(Self::x_sort_unique(lock))
    }

    /// `GetTSESetWithAnnots(idh)`
    pub(super) fn get_tse_set_with_annots_by_id(&self, idh: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> Result<TTSE_LockMatchSet, CException> {
        if let Some(bh) = self.get_bioseq_handle(idh.get_seq_id())? {
            return self.get_tse_set_with_annots(&bh, sel);
        }
        let mut lock = vec![];
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            ds.get_tse_set_with_orphan_annots(std::slice::from_ref(idh), None, sel, &mut lock)?;
        }
        Ok(Self::x_sort_unique(lock))
    }

    fn x_sort_unique(mut lock: TTSE_LockMatchSet) -> TTSE_LockMatchSet {
        lock.sort_by(|a, b| a.0.get_load_index().cmp(&b.0.get_load_index()).then_with(|| a.1.cmp(&b.1)));
        lock.dedup_by(|a, b| Arc::ptr_eq(&a.0, &b.0) && a.1 == b.1);
        lock
    }

    /// Get bioseq handles for all ids. They are sorted, and the data sources are asked for up to 200 of them together.
    pub fn get_bioseq_handles(&self, ids: &[CSeq_id]) -> Result<Vec<Option<CBioseq_Handle>>, CException> {
        let mut sorted_seq_ids = CSortedSeq_ids::new(ids);
        let sorted_ids = sorted_seq_ids.get_sorted_ids();

        let count = sorted_ids.len();
        let mut ret = Vec::with_capacity(count);
        if count > 200 {
            // split batch into smaller pieces to avoid problems with GC
            let mut pos = 0;
            while pos < count {
                let mut cnt = count - pos;
                if cnt > 150 {
                    cnt = 100;
                }
                self.x_get_bioseq_handles_sorted(&sorted_ids[pos..pos + cnt], &mut ret)?;
                pos += cnt;
            }
        } else {
            self.x_get_bioseq_handles_sorted(&sorted_ids, &mut ret)?;
        }
        Ok(sorted_seq_ids.restore_order(&ret))
    }

    /// `x_GetBioseqHandlesSorted`: adds the handles of the ids to `ret`. The first data source that has a sequence
    /// is taken, without looking for conflicts. The original loads in the order of `CSeq_id_Handle::operator<`, which is
    /// by number for GIs and general ids with a number, with 0 at the end, and by address in memory for others. The order
    /// matters for `BL_ORD_ID`: the loader for BLAST databases remembers a sequence by its number in the volume, too.
    fn x_get_bioseq_handles_sorted(&self, ids: &[CSeq_id], ret: &mut Vec<Option<CBioseq_Handle>>) -> Result<(), CException> {
        // Keep locks to prevent cleanup of the loaded TSEs.
        let mut match_map: Vec<Option<Arc<CBioseq_Info>>> = ids.iter().map(|id| self.x_seq_id_map(id)).collect();
        let resolved: Vec<bool> = match_map.iter().map(Option::is_some).collect();
        if resolved.contains(&false) {
            let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
            // `m_Packed - 1`: 0 stands for what is not packed
            let packed = |id: &CSeq_id| match id {
                CSeq_id::e_Gi(gi) => (*gi as u64).wrapping_sub(1),
                CSeq_id::e_General(CDbtag { tag: CObject_id::e_Id(id), .. }) => (*id as u64).wrapping_sub(1),
                _ => u64::MAX,
            };
            for it in srcs.leaves() {
                let mut to_load: Vec<_> = ids.iter().zip(&mut match_map).filter(|(_, found)| found.is_none()).collect();
                to_load.sort_by_key(|(id, _)| packed(id));
                if let Some(loader) = it.m_Loader.as_ref().filter(|loader| loader.loads_in_batches()) {
                    it.get_blobs(loader, to_load)?;
                    continue;
                }
                for (id, found) in to_load {
                    *found = it.best_resolve(id, x_any)?;
                }
            }
        }
        for ((id, found), resolved) in ids.iter().zip(match_map).zip(resolved) {
            ret.push(found.map(|info| {
                if !resolved {
                    info.m_Resolved.store(true, Relaxed);
                    self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).insert(s_identity(&id), info.clone());
                }
                CBioseq_Handle::new(Some(id.clone()), self.clone(), info)
            }));
        }
        Ok(())
    }

    /// Get sequence length; kInvalidSeqPos if the sequence is not found. A loader is asked only for
    /// the length.
    pub fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        if let Some(info) = self.x_find_resolved(idh) {
            return info.get_bioseq_length();
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves().into_iter() {
            let found = ds.x_get_loaded_match(idh)?;
            let length = match (found, &ds.m_Loader) {
                (Some(info), _) => info.get_bioseq_length()?,
                (None, Some(loader)) => loader.get_sequence_length(idh).failed_call("GetSequenceLength", idh)?,
                (None, None) => kInvalidSeqPos,
            };
            if length != kInvalidSeqPos {
                return Ok(length);
            }
        }
        Ok(kInvalidSeqPos)
    }

    /// Get taxonomy id of bioseq by its Seq-id from the loaders.
    pub fn get_loader_tax_id(&self, idh: &CSeq_id) -> Result<Option<TTaxId>, CException> {
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for loader in srcs.leaves().into_iter().filter_map(|ds| ds.m_Loader.as_ref()) {
            let tax_id = loader.get_tax_id(idh).failed_call("GetTaxId", idh)?;
            if tax_id != -1 {
                return Ok(Some(tax_id));
            }
        }
        Ok(None)
    }

    /// `x_FindBioseq_Info(eGetBioseq_Resolved)`
    fn x_find_resolved(&self, idh: &CSeq_id) -> Option<Arc<CBioseq_Info>> {
        self.x_seq_id_map(idh)
    }

    /// Whether there is a loader that can be asked for ids without loading the sequence. Without one this makes no
    /// difference to the result, and the sequence is loaded.
    fn x_has_loader_with_ids(&self) -> bool {
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        srcs.leaves().into_iter().any(|ds| ds.m_Loader.as_ref().is_some_and(|x| x.knows_ids()))
    }

    /// `GetIds`: all ids of a sequence, none if it isn't found
    pub fn get_ids(&self, idh: &CSeq_id) -> Result<Vec<CSeq_id>, CException> {
        if let Some(info) = self.x_find_resolved(idh) {
            return Ok(info.bioseq().id.clone());
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            let found = ds.x_get_loaded_match(idh)?;
            let ids = match (found, &ds.m_Loader) {
                (Some(info), _) => info.bioseq().id.clone(),
                (None, Some(loader)) if loader.knows_ids() => loader.get_ids(idh).failed_call("GetIds", idh)?,
                (None, Some(_)) => ds.best_resolve(idh, x_any)?.map_or(vec![], |info| info.bioseq().id.clone()),
                (None, None) => vec![],
            };
            if !ids.is_empty() {
                return Ok(ids);
            }
        }
        Ok(vec![])
    }

    /// `GetGi`: 0 if the sequence isn't found or has none
    pub fn get_gi(&self, idh: &CSeq_id) -> Result<TGi, CException> {
        let x_get_gi = |ids: &[CSeq_id]| ids.iter().find_map(|id| if let CSeq_id::e_Gi(gi) = id { Some(*gi) } else { None }).unwrap_or(0);
        if !self.x_has_loader_with_ids() {
            return Ok(self.get_bioseq_handle(idh)?.map_or(0, |bh| x_get_gi(bh.get_ids())));
        }
        if let Some(info) = self.x_find_resolved(idh) {
            return Ok(x_get_gi(&info.bioseq().id));
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            let found = ds.x_get_loaded_match(idh)?;
            match (found, &ds.m_Loader) {
                (Some(info), _) => return Ok(x_get_gi(&info.bioseq().id)),
                (None, Some(loader)) if loader.knows_ids() => {
                    let ret = loader.get_gi_found(idh).failed_call("GetGi", idh)?;
                    if ret.sequence_found {
                        return Ok(ret.gi);
                    }
                }
                (None, Some(_)) => {
                    if let Some(info) = ds.best_resolve(idh, x_any)? {
                        return Ok(x_get_gi(&info.bioseq().id));
                    }
                }
                (None, None) => {}
            }
        }
        Ok(0)
    }

    /// `GetTaxId`: -1 if the sequence isn't found
    pub fn get_tax_id(&self, idh: &CSeq_id) -> Result<TTaxId, CException> {
        if let CSeq_id::e_General(CDbtag { db, tag: CObject_id::e_Id(id) }) = idh
            && db == b"TAXID"
        {
            return Ok(*id as TTaxId);
        }
        if let Some(info) = self.x_find_resolved(idh) {
            return info.get_tax_id();
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            let found = ds.x_get_loaded_match(idh)?;
            let tax_id = match (found, &ds.m_Loader) {
                (Some(info), _) => info.get_tax_id()?,
                (None, Some(loader)) => loader.get_tax_id(idh).failed_call("GetTaxId", idh)?,
                (None, None) => -1,
            };
            if tax_id != -1 {
                return Ok(tax_id);
            }
        }
        Ok(-1)
    }

    /// Get accession.version Seq-id of a sequence; none if it isn't found or has no accession.
    pub fn get_acc_ver(&self, idh: &CSeq_id) -> Result<Option<CSeq_id>, CException> {
        if is_acc_ver(idh) {
            return Ok(Some(idh.clone()));
        }
        if !self.x_has_loader_with_ids() {
            return Ok(self.get_bioseq_handle(idh)?.and_then(|bh| x_get_acc_ver(bh.get_ids())));
        }
        if let Some(info) = self.x_find_resolved(idh) {
            return Ok(x_get_acc_ver(&info.bioseq().id));
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            let found = ds.x_get_loaded_match(idh)?;
            match (found, &ds.m_Loader) {
                (Some(info), _) => return Ok(x_get_acc_ver(&info.bioseq().id)),
                (None, Some(loader)) if loader.knows_ids() => {
                    let ret = loader.get_acc_ver_found(idh).failed_call("GetAccVer", idh)?;
                    if ret.sequence_found {
                        return Ok(ret.acc_ver);
                    }
                }
                (None, Some(_)) => {
                    if let Some(info) = ds.best_resolve(idh, x_any)? {
                        return Ok(x_get_acc_ver(&info.bioseq().id));
                    }
                }
                (None, None) => {}
            }
        }
        Ok(None)
    }

    /// `IsSameBioseq(id1, id2, eGetBioseq_All)`
    pub fn is_same_bioseq(&self, id1: &CSeq_id, id2: &CSeq_id) -> Result<bool, CException> {
        if id1.compare(id2) == e_YES || s_is_same_id(id1, id2) {
            return Ok(true);
        }
        // the second one isn't looked for, and so not resolved, if there is no first one
        let Some(bh1) = self.x_get_bioseq_info(id1, x_resolved)? else { return Ok(false) };
        Ok(self.x_get_bioseq_info(id2, x_resolved)?.is_some_and(|bh2| Arc::ptr_eq(&bh1, &bh2)))
    }

    /// Clean all unused loaded entries from the scope's history. Handles keep theirs.
    pub fn reset_history(&self) {
        self.x_clear_cache();
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves().into_iter().filter(|ds| ds.m_Loader.is_some()) {
            *ds.m_Index.write().unwrap_or_else(|e| e.into_inner()) = SIndex::default();
        }
    }

    /// Clear all information in the scope except added data loaders.
    pub fn reset_data_and_history(&self) {
        self.reset_history();
        let mut srcs = self.0.m_setDataSrc.write().unwrap_or_else(|e| e.into_inner());
        srcs.erase_editable();
    }

    /// Remove single bioseq from the scope's history.
    pub fn remove_from_history(&self, seq_id: &CSeq_id) {
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves().into_iter().filter(|ds| ds.m_Loader.is_some()) {
            let mut index = ds.m_Index.write().unwrap_or_else(|e| e.into_inner());
            let info = match index.get_seq_match(seq_id, x_any) {
                Some(info) => {
                    index.m_Bioseqs.remove(&info.bioseq().id, &info);
                    Some(info)
                }
                None => index.get_tse_match(seq_id).and_then(|(tse, _)| {
                    // the whole entry goes
                    index.m_TSE_BySeqId.remove(tse.get_bioseqs_ids().iter().map(|x| x.get_seq_id()), &tse);
                    let infos = index.m_TSE_Bioseqs.remove(&(Arc::as_ptr(&tse) as usize))?;
                    self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).retain(|_, x| !Arc::ptr_eq(x.get_tse_info(), &tse));
                    infos.into_values().next()
                }),
            };
            if let Some(info) = info {
                self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).retain(|_, x| !Arc::ptr_eq(x, &info));
            }
        }
    }
}

/// `CScope::x_GetAccVer`
pub fn x_get_acc_ver(ids: &[CSeq_id]) -> Option<CSeq_id> {
    let mut ret = None;
    for id in ids {
        if id.get_textseq_id().is_some() {
            // found some text id, it can be returned
            ret = Some(id.clone());
            if is_acc_ver(id) {
                // found acc.ver, stop searching
                break;
            }
        }
    }
    ret
}

/// `CSeq_id_Handle::IsAccVer()`
fn is_acc_ver(id: &CSeq_id) -> bool {
    id.get_textseq_id().is_some_and(|text_id| text_id.accession.is_some() && text_id.version.is_some())
}
