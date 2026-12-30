//! objmgr/scope, scope_impl, scope_info, data_source, tse_info: finding sequences by their ids.
//!
//! What is kept of the lookup: sources are searched by priority; different answers from several
//! sources of the same priority are a conflict, and nothing is found; among entries of one source one
//! that was found before wins, then the first one added; an id keeps its answer until data is added; an id without a version finds the latest version. Left out: annotations
//! of the data loader for BLAST databases, which has none, editing, scopes within scopes (`AddScope`), history of unresolved ids, matching of local, general and
//! PDB ids that are not equal.
pub use super::bioseq_handle::CBioseq_Handle;
pub use super::bioseq_info::CBioseq_Info;
use super::data_loader::CDataLoader;
use super::object_manager::*;
use super::objmgr_exception::CObjMgrException;
use super::seq_id_sort::CSortedSeq_ids;
use super::seq_map::*;
pub use super::tse_info::CTSE_Info;
use crate::{NCBI_THROW, STR};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_id::e_YES;
use crate::objects::seqloc::seq_loc::{CSeq_loc_CI, eEmpty_Skip, eOrder_Positional};
use crate::objects::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::Ordering::Relaxed;
use std::sync::{Arc, RwLock};

/// The ids of a data source. Equal ids have the same key.
#[derive(Default, Clone)]
struct SIndex {
    by_id: HashMap<string, Vec<(CSeq_id, Arc<CBioseq_Info>)>>,
    /// text ids by accession and by name
    by_acc: HashMap<string, Vec<(CSeq_id, Arc<CBioseq_Info>)>>,
    by_name: HashMap<string, Vec<(CSeq_id, Arc<CBioseq_Info>)>>,
    /// `m_StaticBlobs`, those with annotations: entries that were added, not loaded
    annot_tses: Vec<Arc<CTSE_Info>>,
}

fn s_key(id: &CSeq_id) -> string {
    id.as_fasta_string().to_ascii_uppercase()
}

fn x_is_default_swissprot_release(release: &[u8]) -> bool {
    release == b"reviewed" || release == b"unreviewed"
}

fn x_resolved(info: &CBioseq_Info) -> bool {
    info.m_Resolved.load(Relaxed)
}

/// For lookups in the data source itself, which does not know what the scope has resolved
fn x_any(_: &CBioseq_Info) -> bool {
    true
}

impl SIndex {
    fn add(&mut self, info: &Arc<CBioseq_Info>) {
        for id in &info.bioseq().id {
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
    }

    fn remove(&mut self, info: &Arc<CBioseq_Info>) {
        for map in [&mut self.by_id, &mut self.by_acc, &mut self.by_name] {
            map.retain(|_, v| {
                v.retain(|(_, x)| !Arc::ptr_eq(x, info));
                !v.is_empty()
            });
        }
    }

    /// `x_FindBestTSE`
    fn find_exact(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Option<Arc<CBioseq_Info>> {
        // x_IsBetter: First of all we check if we already resolve bioseq with this id.
        let matches = || self.by_id.get(&s_key(idh)).into_iter().flatten().filter(|(id, _)| id.compare(idh) == e_YES).map(|(_, info)| info);
        matches().find(|info| preferred(info)).or_else(|| matches().next()).cloned()
    }

    /// `x_GetSeqMatch`
    fn get_seq_match(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Option<Arc<CBioseq_Info>> {
        if let Some(info) = self.find_exact(idh, preferred) {
            return Some(info);
        }
        // Try to find the best matching id (not exactly equal)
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
        ret.and_then(|(_, id)| self.find_exact(id, preferred))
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
}

impl CDataSource_ScopeInfo {
    fn new(loader: Option<Arc<dyn CDataLoader>>) -> Self {
        CDataSource_ScopeInfo { m_Loader: loader, m_IsConst: false, m_Index: RwLock::default() }
    }

    fn can_be_edited(&self) -> bool {
        self.m_Loader.is_none() && !self.m_IsConst
    }

    fn best_resolve(&self, idh: &CSeq_id, preferred: fn(&CBioseq_Info) -> bool) -> Result<Option<Arc<CBioseq_Info>>, CException> {
        let find = || self.m_Index.read().unwrap_or_else(|e| e.into_inner()).get_seq_match(idh, preferred);
        if let Some(info) = find() {
            return Ok(Some(info));
        }
        let Some(loader) = &self.m_Loader else { return Ok(None) };
        // Try to load the sequence from the data source
        let Some(tse) = loader.get_records(idh)? else { return Ok(None) };
        self.add_tse(&tse.entry, tse.chunks)?;
        Ok(find())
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
        for (id, tse) in ids.iter().zip(loader.get_blobs(&ids)?) {
            found.push(match tse {
                None => None,
                Some(tse) => {
                    // x_GetSeqMatch(idh, locks): only in the entry for this id
                    let mut index = SIndex::default();
                    self.add_tse(&tse.entry, tse.chunks)?.iter().for_each(|info| index.add(info));
                    index.get_seq_match(id, x_any)
                }
            });
        }
        for (id, r#match) in match_map {
            *r#match = found[places[&id.as_fasta_string()]].clone();
        }
        Ok(())
    }

    /// `CTSE_Info::x_SetBioseqIds` of all sequences of an entry
    fn x_check_ids(tse: &[*const CBioseq]) -> Result<(), CException> {
        let mut m_Bioseqs = std::collections::BTreeMap::new();
        for &seq in tse {
            let info = unsafe { &*seq };
            for id in &info.id {
                if let Some(other) = m_Bioseqs.insert(CSeq_id_Handle::get_handle(id), info) {
                    // No duplicate bioseqs in the same TSE
                    let id_string = |info: &CBioseq| info.id.iter().map(|id| id.as_fasta_string()).collect::<Vec<_>>().join(&b" | "[..]);
                    let msg = STR!("duplicate Bioseq id ", id.as_fasta_string(), " present in\n  seq1: ", id_string(other), "\n  seq2: ", id_string(info));
                    NCBI_THROW!(CObjMgrException, eAddDataError, msg);
                }
            }
        }
        Ok(())
    }

    fn add_tse(&self, entry: &Arc<CSeq_entry>, chunks: Vec<Arc<CChunk>>) -> Result<Vec<Arc<CBioseq_Info>>, CException> {
        fn collect(entry: &CSeq_entry, parents: &mut Vec<*const CBioseq_set>, out: &mut Vec<(*const CBioseq, Vec<*const CBioseq_set>)>) {
            match entry {
                CSeq_entry::e_Seq(seq) => out.push((seq as *const CBioseq, parents.iter().rev().copied().collect())),
                CSeq_entry::e_Set(set) => {
                    parents.push(set as *const CBioseq_set);
                    set.seq_set.iter().for_each(|x| collect(x, parents, out));
                    parents.pop();
                }
                CSeq_entry::e_not_set => {}
            }
        }
        let mut found = vec![];
        collect(entry, &mut vec![], &mut found);
        let seqs: Vec<_> = found.iter().map(|x| x.0).collect();
        Self::x_check_ids(&seqs)?;
        let tse = CTSE_Info::from_entry(entry, seqs);
        self.x_add_static_tse(&tse);
        Ok(found.into_iter().map(|(seq, parents)| self.add_bioseq(CBioseq_Info::new(seq, parents, tse.clone(), chunks.clone()))).collect())
    }

    fn x_add_static_tse(&self, tse: &Arc<CTSE_Info>) {
        if self.m_Loader.is_none() && tse.has_annot() {
            self.m_Index.write().unwrap_or_else(|e| e.into_inner()).annot_tses.push(tse.clone());
        }
    }

    fn x_has_info(&self, info: &Arc<CBioseq_Info>) -> bool {
        let Some(id) = info.bioseq().id.first() else { return false };
        let index = self.m_Index.read().unwrap_or_else(|e| e.into_inner());
        index.by_id.get(&s_key(id)).into_iter().flatten().any(|(_, x)| Arc::ptr_eq(x, info))
    }

    /// `x_AddTSEOrphanAnnots` for all entries that were added, except `tse`
    fn get_tse_set_with_orphan_annots(&self, ids: &[CSeq_id_Handle], tse: Option<&Arc<CTSE_Info>>, ret: &mut TTSE_LockMatchSet) -> Result<(), CException> {
        let annot_tses = self.m_Index.read().unwrap_or_else(|e| e.into_inner()).annot_tses.clone();
        for it in &annot_tses {
            // not orphan if it has the sequence
            if tse.is_some_and(|tse| Arc::ptr_eq(tse, it)) || ids.iter().any(|id| it.find_matching_bioseq(id.get_seq_id()).is_some()) {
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
                    Arc::new(CDataSource_ScopeInfo { m_Loader: None, m_IsConst: ds.m_IsConst, m_Index: RwLock::new(index) })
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
        let infos = self.x_get_static_ds(priority, false).add_tse(top_entry, vec![])?;
        Ok(infos.into_iter().map(|info| CBioseq_Handle::new(None, self.clone(), info)).collect())
    }

    /// `x_GetBioseq_Lock(bioseq, eMissing_Null)`: looks for the object, not for its ids
    fn x_has_bioseq(&self, bioseq: &CBioseq) -> bool {
        let Some(id) = bioseq.get_first_id() else { return false };
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        srcs.leaves().into_iter().any(|ds| {
            let index = ds.m_Index.read().unwrap_or_else(|e| e.into_inner());
            index.by_id.get(&s_key(id)).into_iter().flatten().any(|(_, info)| std::ptr::eq(info.bioseq(), bioseq))
        })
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
        CDataSource_ScopeInfo::x_check_ids(&[&**bioseq])?;
        let tse = CTSE_Info::from_bioseq(bioseq);
        let ds = self.x_get_static_ds(priority, is_const);
        ds.x_add_static_tse(&tse);
        let info = ds.add_bioseq(CBioseq_Info::new(&**bioseq, vec![], tse, vec![]));
        info.m_Resolved.store(true, Relaxed);
        Ok(CBioseq_Handle::new(None, self.clone(), info))
    }

    fn x_seq_id_map(&self, idh: &CSeq_id) -> Option<Arc<CBioseq_Info>> {
        self.0.m_Seq_idMap.read().unwrap_or_else(|e| e.into_inner()).get(&idh.as_fasta_string()).cloned()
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
            self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).insert(idh.as_fasta_string(), info.clone());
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
    fn x_find_loaded(&self, idh: &CSeq_id) -> Option<Arc<CBioseq_Info>> {
        self.x_seq_id_map(idh).or_else(|| {
            let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
            srcs.leaves().into_iter().find_map(|ds| ds.m_Index.read().unwrap_or_else(|e| e.into_inner()).get_seq_match(idh, x_resolved))
        })
    }

    /// `GetBioseqHandleFromTSE`
    pub fn get_bioseq_handle_from_tse(&self, idh: &CSeq_id, tse: &Arc<CTSE_Info>) -> Option<CBioseq_Handle> {
        let in_tse = |info: &Arc<CBioseq_Info>| Arc::ptr_eq(info.get_tse_info(), tse);
        let info = self.x_find_loaded(idh).filter(in_tse).or_else(|| {
            let seq = tse.find_matching_bioseq(idh)?;
            let key = s_key(seq.id.first()?);
            let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
            srcs.leaves().into_iter().find_map(|ds| {
                let index = ds.m_Index.read().unwrap_or_else(|e| e.into_inner());
                index.by_id.get(&key).into_iter().flatten().map(|x| &x.1).find(|info| std::ptr::eq(info.bioseq(), seq)).cloned()
            })
        })?;
        Some(CBioseq_Handle::new(Some(idh.clone()), self.clone(), info))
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
        let key = s_key(seq.id.first()?);
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        let info = srcs.leaves().into_iter().find_map(|ds| {
            let index = ds.m_Index.read().unwrap_or_else(|e| e.into_inner());
            index.by_id.get(&key).into_iter().flatten().map(|x| &x.1).find(|info| std::ptr::eq(info.bioseq(), seq)).cloned()
        })?;
        Some(CBioseq_Handle::new(None, self.clone(), info))
    }

    /// `GetBioseqHandle(id, eGetBioseq_Loaded)`
    pub fn get_loaded_bioseq_handle(&self, idh: &CSeq_id) -> Option<CBioseq_Handle> {
        self.x_find_loaded(idh).map(|info| CBioseq_Handle::new(Some(idh.clone()), self.clone(), info))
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
    pub(super) fn get_tse_set_with_annots(&self, bh: &CBioseq_Handle) -> Result<TTSE_LockMatchSet, CException> {
        let info = bh.x_get_info_arc();
        let tse = info.get_tse_info();
        let mut lock: TTSE_LockMatchSet = vec![];
        let ids = self.x_get_synonyms(info);
        // x_AddTSEBioseqAnnots
        for id in &ids {
            lock.extend(tse.get_annot_ids(id.get_seq_id())?.into_iter().map(|id| (tse.clone(), id)));
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            ds.get_tse_set_with_orphan_annots(&ids, ds.x_has_info(info).then_some(tse), &mut lock)?;
        }
        Ok(Self::x_sort_unique(lock))
    }

    /// `GetTSESetWithAnnots(idh)`
    pub(super) fn get_tse_set_with_annots_by_id(&self, idh: &CSeq_id_Handle) -> Result<TTSE_LockMatchSet, CException> {
        if let Some(bh) = self.get_bioseq_handle(idh.get_seq_id())? {
            return self.get_tse_set_with_annots(&bh);
        }
        let mut lock = vec![];
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves() {
            ds.get_tse_set_with_orphan_annots(std::slice::from_ref(idh), None, &mut lock)?;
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
                    self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).insert(id.as_fasta_string(), info.clone());
                }
                CBioseq_Handle::new(Some(id.clone()), self.clone(), info)
            }));
        }
        Ok(())
    }

    /// Get sequence length; kInvalidSeqPos if the sequence is not found. A loader is asked only for
    /// the length.
    pub fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        if let Some(info) = self.x_seq_id_map(idh) {
            return info.get_bioseq_length();
        }
        let srcs = self.0.m_setDataSrc.read().unwrap_or_else(|e| e.into_inner());
        for ds in srcs.leaves().into_iter() {
            let found = ds.m_Index.read().unwrap_or_else(|e| e.into_inner()).get_seq_match(idh, x_any);
            let length = match (found, &ds.m_Loader) {
                (Some(info), _) => info.get_bioseq_length()?,
                (None, Some(loader)) => loader.get_sequence_length(idh)?,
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
            let tax_id = loader.get_tax_id(idh)?;
            if tax_id != -1 {
                return Ok(Some(tax_id));
            }
        }
        Ok(None)
    }

    /// Get accession.version Seq-id of a sequence; none if it isn't found or has no accession.
    /// The original can ask a data loader for ids without loading the sequence, which then has the same ones.
    pub fn get_acc_ver(&self, idh: &CSeq_id) -> Result<Option<CSeq_id>, CException> {
        if is_acc_ver(idh) {
            return Ok(Some(idh.clone()));
        }
        let mut ret = None;
        if let Some(bh) = self.get_bioseq_handle(idh)? {
            for id in bh.get_ids() {
                if id.get_textseq_id().is_some() {
                    // found some text id, it can be returned
                    ret = Some(id.clone());
                    if is_acc_ver(id) {
                        // found acc.ver, stop searching
                        break;
                    }
                }
            }
        }
        Ok(ret)
    }

    /// `IsSameBioseq(id1, id2, eGetBioseq_All)`
    pub fn is_same_bioseq(&self, id1: &CSeq_id, id2: &CSeq_id) -> Result<bool, CException> {
        if id1.compare(id2) == e_YES {
            return Ok(true);
        }
        Ok(match (self.x_get_bioseq_info(id1, x_resolved)?, self.x_get_bioseq_info(id2, x_resolved)?) {
            (Some(a), Some(b)) => Arc::ptr_eq(&a, &b),
            _ => false,
        })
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
            if let Some(info) = index.get_seq_match(seq_id, x_any) {
                index.remove(&info);
                self.0.m_Seq_idMap.write().unwrap_or_else(|e| e.into_inner()).retain(|_, x| !Arc::ptr_eq(x, &info));
            }
        }
    }
}

/// `CSeq_id_Handle::IsAccVer()`
fn is_acc_ver(id: &CSeq_id) -> bool {
    id.get_textseq_id().is_some_and(|text_id| text_id.accession.is_some() && text_id.version.is_some())
}
