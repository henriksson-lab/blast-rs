//! objtools/data_loaders/genbank/request_result: what the loader knows already (ids, lengths, which entries a sequence is in,
//! and the entries), and the state of one request.
//!
//! Left out: what no part of BLAST asks for (labels, hashes, writers for a cache on disk, statistics, tracing with
//! `GENBANK_TRACE_LOAD`), and selecting named annotations: a selector here never names accessions, so
//! `IsIncludedAnyNamedAnnotAccession` is always false, the second part of the key of `s_KeyBlobIds` is always empty, and
//! entries with named annotations never match.
use super::blob_id::*;
use super::dispatcher::CReadDispatcher;
use super::r#impl::info_cache::*;
use super::processors::CProcessor_ExtAnnot;
use super::reader::CReaderAllocatedConnection;
use crate::corelib::ncbidiag::{eDiag_Error, eDiag_Warning, err_post, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::{CSeq_entry, CSeq_id};
use crate::objects::TSeqPos;
use crate::objects::{INVALID_TAX_ID, TTaxId};
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqsplit::CID2S_Seq_annot_Info;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::data_loader::{SAccVerFound, SGiFound, STypeFound};
use crate::objmgr::data_source::{CTSE_LoadLock, x_unlock_tse};
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::snp_annot_info::CTSE_SetObjectInfo;
use crate::objmgr::tse_chunk_info::{CChunkInitGuard, CTSE_Chunk_Info};
use crate::objmgr::tse_info::*;
use crate::objmgr::tse_split_info::CTSE_Split_Info;
use crate::{NCBI_THROW, STR};
use std::cell::{Cell, RefCell};
use std::collections::BTreeSet;
use std::ops::Deref;
use std::ptr::null;
use std::sync::Arc;

pub type TBlobState = i32;
pub type TBlobVersion = i32;
pub type TContentsMask = TBlobContentsMask;

const kBlobVersionNotSet: TBlobVersion = -1;

const kUnknownState: i32 = -256;

fn s_set_not_found(state: &mut i32) {
    if *state == kUnknownState {
        *state = 0;
    }
    *state |= fState_not_found | fState_no_data;
}

#[derive(Clone)]
pub struct CFixedSeq_ids {
    m_State: i32,
    m_Ref: Arc<Vec<CSeq_id_Handle>>,
}

impl Default for CFixedSeq_ids {
    fn default() -> Self {
        CFixedSeq_ids { m_State: kUnknownState, m_Ref: Default::default() }
    }
}

impl CFixedSeq_ids {
    pub fn from_state(state: i32) -> Self {
        Self::new(vec![], state)
    }

    pub fn new(list: Vec<CSeq_id_Handle>, state: i32) -> Self {
        let mut r = CFixedSeq_ids { m_State: state, m_Ref: Arc::new(list) };
        if r.get().is_empty() {
            s_set_not_found(&mut r.m_State);
        }
        r
    }

    pub fn get(&self) -> &[CSeq_id_Handle] {
        &self.m_Ref
    }

    pub fn get_state(&self) -> i32 {
        self.m_State
    }

    pub fn is_found(&self) -> bool {
        !self.get().is_empty() && self.get_state() & fState_not_found == 0
    }

    pub fn find_gi(&self) -> SGiFound {
        let mut ret = SGiFound::default();
        if self.is_found() {
            ret.sequence_found = true;
            if let Some(gi) = self.get().iter().find_map(|it| if let CSeq_id::e_Gi(gi) = it.get_seq_id() { Some(*gi) } else { None }) {
                ret.gi = gi;
            }
        }
        ret
    }

    pub fn find_acc_ver(&self) -> SAccVerFound {
        let mut ret = SAccVerFound::default();
        if self.is_found() {
            ret.sequence_found = true;
            ret.acc_ver = self.get().iter().find(|it| it.get_seq_id().get_textseq_id().is_some()).map(|it| it.get_seq_id().clone());
        }
        ret
    }
}

#[derive(Clone, Default)]
pub struct CBlob_Annot_Info {
    pub m_NamedAnnotNames: BTreeSet<string>,
    pub m_AnnotInfo: Vec<CID2S_Seq_annot_Info>,
}

impl CBlob_Annot_Info {
    /// The selector doesn't include named accessions, see above.
    pub fn matches(&self) -> bool {
        self.m_NamedAnnotNames.is_empty()
    }
}

/// An entry, and what it has of a sequence
#[derive(Clone)]
pub struct CBlob_Info {
    m_Blob_id: CBlob_id,
    m_Contents: TContentsMask,
    m_AnnotInfo: Option<Arc<CBlob_Annot_Info>>,
}

impl CBlob_Info {
    pub fn new(blob_id: CBlob_id, contents: TContentsMask) -> Self {
        CBlob_Info { m_Blob_id: blob_id, m_Contents: contents, m_AnnotInfo: None }
    }

    pub fn get_blob_id(&self) -> &CBlob_id {
        &self.m_Blob_id
    }

    pub fn get_contents_mask(&self) -> TContentsMask {
        self.m_Contents
    }

    pub fn matches(&self, mask: TContentsMask) -> bool {
        let common_mask = self.get_contents_mask() & mask;
        if common_mask == 0 {
            return false;
        }

        if CProcessor_ExtAnnot::is_ext_annot(self.get_blob_id()) {
            // not named accession, but external annots
            return true;
        }

        if common_mask & !(fBlobHasExtAnnot | fBlobHasNamedAnnot) != 0 {
            // not only external/NA annots
            return true;
        }

        // only external/NA annots, and it's necessary to check for annot types
        self.get_annot_info().is_none_or(|x| x.matches())
    }

    pub fn get_annot_info(&self) -> Option<&Arc<CBlob_Annot_Info>> {
        self.m_AnnotInfo.as_ref()
    }

    pub fn set_annot_info(&mut self, annot_info: CBlob_Annot_Info) {
        debug_assert!(self.m_AnnotInfo.is_none());
        self.m_AnnotInfo = Some(Arc::new(annot_info));
    }
}

#[derive(Clone)]
pub struct CFixedBlob_ids {
    m_State: i32,
    m_Ref: Arc<Vec<CBlob_Info>>,
}

impl Default for CFixedBlob_ids {
    fn default() -> Self {
        CFixedBlob_ids { m_State: kUnknownState, m_Ref: Default::default() }
    }
}

impl CFixedBlob_ids {
    pub fn from_state(state: i32) -> Self {
        Self::new(vec![], state)
    }

    pub fn new(list: Vec<CBlob_Info>, state: i32) -> Self {
        let mut r = CFixedBlob_ids { m_State: state, m_Ref: Arc::new(list) };
        if r.get().is_empty() {
            s_set_not_found(&mut r.m_State);
        }
        r
    }

    pub fn get(&self) -> &[CBlob_Info] {
        &self.m_Ref
    }

    pub fn get_state(&self) -> i32 {
        self.m_State
    }

    pub fn is_found(&self) -> bool {
        !self.get().is_empty() && self.get_state() & fState_not_found == 0
    }

    /// `Filter`. As in the original, the result forgets the state.
    pub fn filter(&self) -> Self {
        Self::new(self.get().iter().filter(|x| x.matches(fBlobHasExtAnnot | fBlobHasNamedAnnot)).cloned().collect(), kUnknownState)
    }
}

/// The data of a loaded entry in the cache; there is none by default
type TBlobData = Option<Arc<CTSE_Info>>;

pub struct CGBInfoManager {
    base: CInfoManager,
    m_CacheAcc: CInfoCache<CSeq_id_Handle, SAccVerFound>,
    m_CacheSeqIds: CInfoCache<CSeq_id_Handle, CFixedSeq_ids>,
    m_CacheGi: CInfoCache<CSeq_id_Handle, SGiFound>,
    m_CacheTaxId: CInfoCache<CSeq_id_Handle, TTaxId>,
    m_CacheLength: CInfoCache<CSeq_id_Handle, TSeqPos>,
    m_CacheType: CInfoCache<CSeq_id_Handle, STypeFound>,
    m_CacheBlobIds: CInfoCache<CSeq_id_Handle, CFixedBlob_ids>,
    m_CacheBlobState: CInfoCache<CBlob_id, TBlobState>,
    m_CacheBlobVersion: CInfoCache<CBlob_id, TBlobVersion>,
    m_CacheBlob: CInfoCache<CBlob_id, TBlobData>,
}

impl CGBInfoManager {
    pub fn new(gc_size: usize) -> Self {
        CGBInfoManager {
            base: CInfoManager::new(),
            m_CacheAcc: CInfoCache::new(gc_size),
            m_CacheSeqIds: CInfoCache::new(gc_size),
            m_CacheGi: CInfoCache::new(gc_size),
            m_CacheTaxId: CInfoCache::new(gc_size),
            m_CacheLength: CInfoCache::new(gc_size),
            m_CacheType: CInfoCache::new(gc_size),
            m_CacheBlobIds: CInfoCache::new(gc_size),
            m_CacheBlobState: CInfoCache::new(gc_size),
            m_CacheBlobVersion: CInfoCache::new(gc_size),
            m_CacheBlob: CInfoCache::new(0),
        }
    }
}

/// A class `CLoadLock...` with what all of them have, and the functions of `CReaderRequestResult` for its cache.
///
/// `new` takes the lock for loading, if it isn't loaded, `if_loaded` is the constructor with `eAlreadyLoaded`.
macro_rules! LOAD_LOCK {
    ($class:ident, $cache:ident, $key:ty, $data:ty, |$d:ident| $is_found:expr) => {
        pub struct $class(CInfoLock<$key, $data>);

        impl Deref for $class {
            type Target = CInfoLock<$key, $data>;
            fn deref(&self) -> &Self::Target {
                &self.0
            }
        }

        impl $class {
            pub fn new(result: &CReaderRequestResult, id: &$key) -> Self {
                let do_not_wait = if result.x_has_connection() { eDoNotWait } else { eAllowWaiting };
                $class(result.m_Manager.$cache.get_load_lock(&result.base, id, do_not_wait))
            }

            pub fn if_loaded(result: &CReaderRequestResult, id: &$key) -> Option<Self> {
                result.m_Manager.$cache.get_loaded(&result.base, id).map($class)
            }

            /// `IsLoaded...` of the result, without a lock
            pub fn is_loaded_in(result: &CReaderRequestResult, id: &$key) -> bool {
                result.m_Manager.$cache.is_loaded(&result.base, id)
            }

            /// `SetLoaded...` of the result
            pub fn set_loaded_in(result: &CReaderRequestResult, id: &$key, value: $data) -> bool {
                let exp_type = Self::get_exp_type(&value);
                let changed = result.m_Manager.$cache.set_loaded(&result.base, id, value, exp_type);
                changed && exp_type == eExpire_normal
            }

            pub fn is_found(data: &$data) -> bool {
                let $d = data;
                $is_found
            }

            pub fn get_exp_type(data: &$data) -> EExpirationType {
                if Self::is_found(data) { eExpire_normal } else { eExpire_fast }
            }

            /// `SetLoaded` with the time for this data
            pub fn set_loaded_data(&self, data: $data) -> bool {
                let exp_type = Self::get_exp_type(&data);
                self.set_loaded(data, exp_type)
            }
        }
    };
}

LOAD_LOCK!(CLoadLockSeqIds, m_CacheSeqIds, CSeq_id_Handle, CFixedSeq_ids, |data| data.is_found());
LOAD_LOCK!(CLoadLockTaxId, m_CacheTaxId, CSeq_id_Handle, TTaxId, |data| *data != INVALID_TAX_ID);
LOAD_LOCK!(CLoadLockLength, m_CacheLength, CSeq_id_Handle, TSeqPos, |data| *data != kInvalidSeqPos);
LOAD_LOCK!(CLoadLockType, m_CacheType, CSeq_id_Handle, STypeFound, |data| data.sequence_found);
LOAD_LOCK!(CLoadLockBlobIds, m_CacheBlobIds, CSeq_id_Handle, CFixedBlob_ids, |data| data.is_found());
LOAD_LOCK!(CLoadLockBlobState, m_CacheBlobState, CBlob_id, TBlobState, |data| data & fState_not_found == 0);
LOAD_LOCK!(CLoadLockBlobVersion, m_CacheBlobVersion, CBlob_id, TBlobVersion, |data| *data >= 0);
LOAD_LOCK!(CLoadLockAccOnly, m_CacheAcc, CSeq_id_Handle, SAccVerFound, |data| data.sequence_found);
LOAD_LOCK!(CLoadLockGiOnly, m_CacheGi, CSeq_id_Handle, SGiFound, |data| data.sequence_found);

/// `CLoadLockAcc`, which can also get its data from all ids of the sequence (`GetLoadLockAcc`)
pub struct CLoadLockAcc(CLoadLockAccOnly);
/// `CLoadLockGi`, `GetLoadLockGi`
pub struct CLoadLockGi(CLoadLockGiOnly);

macro_rules! LOAD_LOCK_FROM_IDS {
    ($class:ident, $only:ident, $data:ty, $find:ident) => {
        impl Deref for $class {
            type Target = $only;
            fn deref(&self) -> &$only {
                &self.0
            }
        }

        impl $class {
            pub fn new(result: &CReaderRequestResult, id: &CSeq_id_Handle) -> Self {
                let lock = $only::new(result, id);
                if !lock.is_loaded()
                    && let Some(ids_lock) = CLoadLockSeqIds::if_loaded(result, id)
                {
                    lock.set_loaded_for(ids_lock.get_data().$find(), ids_lock.get_expiration_time());
                }
                $class(lock)
            }

            pub fn set_loaded_in(result: &CReaderRequestResult, id: &CSeq_id_Handle, value: $data) -> bool {
                $only::set_loaded_in(result, id, value)
            }
        }
    };
}

LOAD_LOCK_FROM_IDS!(CLoadLockAcc, CLoadLockAccOnly, SAccVerFound, find_acc_ver);
LOAD_LOCK_FROM_IDS!(CLoadLockGi, CLoadLockGiOnly, SGiFound, find_gi);

impl CLoadLockBlobIds {
    /// `SetLoadedBlob_ids(sel, blob_ids)`
    pub fn set_loaded_blob_ids(&self, sel: Option<&SAnnotSelector>, blob_ids: CFixedBlob_ids) -> bool {
        self.set_loaded_data(if sel.is_none() { blob_ids } else { blob_ids.filter() })
    }

    pub fn set_no_blob_ids(&self, state: i32) -> bool {
        self.set_loaded_data(CFixedBlob_ids::from_state(state))
    }
}

/// An entry, or one of its parts, that may be loaded
pub struct CLoadLockBlob<'r> {
    base: CInfoLock<CBlob_id, TBlobData>,
    m_Result: &'r CReaderRequestResult<'r>,
    m_Blob_id: CBlob_id,
    /// after loading for chunk access
    m_TSE: TBlobData,
    m_Chunk: Option<Arc<CTSE_Chunk_Info>>,
}

impl<'r> CLoadLockBlob<'r> {
    pub fn new(result: &'r CReaderRequestResult<'r>, blob_id: &CBlob_id) -> Self {
        let mut r = CLoadLockBlob { base: result.x_get_load_lock_blob(blob_id), m_Result: result, m_Blob_id: blob_id.clone(), m_TSE: None, m_Chunk: None };
        r.x_obtain_tse_load_lock();
        r
    }

    pub fn with_chunk(result: &'r CReaderRequestResult<'r>, blob_id: &CBlob_id, chunk_id: TChunkId) -> Result<Self, CException> {
        let mut r = Self::new(result, blob_id);
        if chunk_id != kMain_ChunkId {
            r.select_chunk(chunk_id)?;
        }
        Ok(r)
    }

    /// test if main blob is loaded
    pub fn is_loaded_blob(&self) -> bool {
        self.base.is_loaded()
    }

    /// `GetTSE_LoadLock`
    pub fn get_tse(&mut self) -> Result<Arc<CTSE_Info>, CException> {
        if self.m_TSE.is_none() {
            self.x_obtain_tse_load_lock();
        }
        self.x_get_tse()
    }

    fn x_get_tse(&self) -> Result<Arc<CTSE_Info>, CException> {
        match &self.m_TSE {
            Some(tse) => Ok(tse.clone()),
            None => NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("blob is not loaded: ", self.m_Blob_id.to_string())),
        }
    }

    pub fn get_known_blob_version(&self) -> TBlobVersion {
        self.m_TSE.as_ref().map_or(kBlobVersionNotSet, |x| x.get_blob_version())
    }

    /// `GetSplitInfo().GetSplitVersion()`
    pub fn get_split_version(&self) -> Result<i32, CException> {
        Ok(self.x_get_tse()?.get_split_info()?.get_split_version())
    }

    pub fn needs_delayed_main_chunk(&self) -> bool {
        self.m_TSE.as_ref().and_then(|x| x.x_get_split_info()).is_some_and(|x| x.x_needs_delayed_main_chunk())
    }

    /// select current chunk
    pub fn select_chunk(&mut self, chunk_id: TChunkId) -> Result<(), CException> {
        self.m_Chunk = if chunk_id == kMain_ChunkId { None } else { Some(self.x_get_tse()?.get_split_info()?.get_chunk(chunk_id)?) };
        Ok(())
    }

    pub fn get_selected_chunk_id(&self) -> TChunkId {
        self.m_Chunk.as_ref().map_or(kMain_ChunkId, |x| x.get_chunk_id())
    }

    /// test current chunk
    pub fn is_loaded_chunk(&self) -> bool {
        self.m_Chunk.as_ref().map_or_else(|| self.is_loaded_blob(), |x| x.is_loaded())
    }

    /// test another chunk
    pub fn is_loaded_chunk_id(&self, chunk_id: TChunkId) -> Result<bool, CException> {
        if chunk_id == kMain_ChunkId {
            return Ok(self.is_loaded_blob());
        }
        if let Some(chunk) = self.m_Chunk.as_ref().filter(|x| x.get_chunk_id() == chunk_id) {
            return Ok(chunk.is_loaded());
        }
        Ok(self.x_get_tse()?.get_split_info()?.get_chunk(chunk_id)?.is_loaded())
    }

    fn x_obtain_tse_load_lock(&mut self) {
        if self.base.is_loaded() {
            self.m_TSE = self.base.get_data();
        } else {
            self.m_TSE = self.m_Result.m_Loader.get_tse_load_lock_if_loaded(&self.m_Blob_id).map(|x| x.get_tse_info().clone());
            if self.m_TSE.is_some() {
                self.base.set_loaded(self.m_TSE.clone(), eExpire_normal);
            }
        }
        if let Some(tse) = &self.m_TSE {
            self.m_Result.x_add_tse_load_lock(tse);
        }
    }
}

/// The right to load an entry, or one of its parts
pub struct CLoadLockSetter<'r> {
    /// before the chunk it is for
    m_ChunkLoadLock: Option<CChunkInitGuard<'static>>,
    m_Chunk: Option<Arc<CTSE_Chunk_Info>>,
    base: CInfoLock<CBlob_id, TBlobData>,
    m_Result: &'r CReaderRequestResult<'r>,
    m_TSE_LoadLock: Option<CTSE_LoadLock<'r>>,
    m_TSE: Arc<CTSE_Info>,
}

impl<'r> CLoadLockSetter<'r> {
    pub fn new(lock: &CLoadLockBlob<'r>) -> Result<Self, CException> {
        let result = lock.m_Result;
        if let Some(chunk) = &lock.m_Chunk {
            let guard = chunk.get_load_init_guard();
            // Safety: the chunk is kept, and its address doesn't change
            let guard = guard.need_init().then(|| unsafe { std::mem::transmute::<CChunkInitGuard<'_>, CChunkInitGuard<'static>>(guard) });
            let m_TSE = lock.x_get_tse()?;
            return Ok(CLoadLockSetter { m_ChunkLoadLock: guard, m_Chunk: Some(chunk.clone()), base: lock.base.clone(), m_Result: result, m_TSE_LoadLock: None, m_TSE });
        }
        // x_ObtainTSE_LoadLock
        let base = lock.base.clone();
        if let Some(tse) = lock.m_TSE.clone().or_else(|| if base.is_loaded() { base.get_data() } else { None }) {
            result.x_add_tse_load_lock(&tse);
            return Ok(CLoadLockSetter { m_ChunkLoadLock: None, m_Chunk: None, base, m_Result: result, m_TSE_LoadLock: None, m_TSE: tse });
        }
        let load_lock = result.m_Loader.get_tse_load_lock(&lock.m_Blob_id)?;
        let m_TSE = load_lock.get_tse_info().clone();
        if load_lock.is_loaded() {
            base.set_loaded(Some(m_TSE.clone()), eExpire_normal);
            result.x_add_tse_load_lock(&m_TSE);
        } else {
            if let Some(state) = CLoadLockBlobState::if_loaded(result, &lock.m_Blob_id) {
                m_TSE.set_blob_state(state.get_data());
            }
            if let Some(version) = CLoadLockBlobVersion::if_loaded(result, &lock.m_Blob_id) {
                m_TSE.set_blob_version(version.get_data());
            }
        }
        Ok(CLoadLockSetter { m_ChunkLoadLock: None, m_Chunk: None, base, m_Result: result, m_TSE_LoadLock: Some(load_lock), m_TSE })
    }

    pub fn is_loaded(&self) -> bool {
        match (&self.m_Chunk, &self.m_TSE_LoadLock) {
            (Some(chunk), _) => chunk.is_loaded(),
            (None, Some(lock)) => lock.is_loaded(),
            (None, None) => true,
        }
    }

    pub fn set_loaded(&mut self) -> Result<(), CException> {
        debug_assert!(!self.is_loaded());
        if let Some(chunk) = &self.m_Chunk {
            chunk.set_loaded()?;
            self.m_ChunkLoadLock = None;
        } else if let Some(lock) = &mut self.m_TSE_LoadLock {
            lock.set_loaded();
            self.base.set_loaded(Some(self.m_TSE.clone()), eExpire_normal);
            self.m_Result.x_add_tse_load_lock(&self.m_TSE);
        }
        Ok(())
    }

    /// `GetTSE_LoadLock`
    pub fn get_tse(&self) -> &Arc<CTSE_Info> {
        &self.m_TSE
    }

    pub fn get_tse_chunk_info(&self) -> Option<&Arc<CTSE_Chunk_Info>> {
        self.m_Chunk.as_ref()
    }

    pub fn get_split_info(&self) -> Result<&CTSE_Split_Info, CException> {
        self.m_TSE.get_split_info()
    }

    pub fn set_seq_entry(&self, entry: CSeq_entry, set_info: CTSE_SetObjectInfo) -> Result<(), CException> {
        debug_assert!(!self.is_loaded());
        match &self.m_Chunk {
            None => self.m_TSE.set_seq_entry_with_info(Arc::new(entry), set_info),
            Some(chunk) => chunk.x_load_seq_entry(entry, set_info),
        }
    }
}

impl Drop for CLoadLockSetter<'_> {
    fn drop(&mut self) {
        if !self.is_loaded() {
            err_post(eDiag_Error, b"Incomplete loading");
        }
    }
}

/// The virtual functions of `CReaderRequestResult`, for the loader that has the entries
pub trait IResultLoader {
    fn get_tse_load_lock(&self, blob_id: &CBlob_id) -> Result<CTSE_LoadLock<'_>, CException>;
    fn get_tse_load_lock_if_loaded(&self, blob_id: &CBlob_id) -> Option<CTSE_LoadLock<'_>>;
    fn get_loaded_blob_ids(&self, idh: &CSeq_id_Handle) -> Vec<CBlob_id>;
    fn get_id_expiration_timeout(&self) -> TExpirationTime;
    fn get_add_wgs_master_descr(&self) -> bool;
    fn get_ptis_error_action(&self) -> EGBErrorAction;
}

/// Goes after the locks of a result
#[derive(Default)]
struct CTSE_LockSet(RefCell<Vec<Arc<CTSE_Info>>>);

impl Drop for CTSE_LockSet {
    fn drop(&mut self) {
        self.0.take().iter().for_each(x_unlock_tse);
    }
}

pub struct CReaderRequestResult<'a> {
    /// The locks have its address.
    base: Box<CInfoRequestor>,
    m_Manager: Arc<CGBInfoManager>,
    m_ReadDispatcher: &'a CReadDispatcher,
    pub m_Loader: &'a dyn IResultLoader,
    m_TSE_LockSet: CTSE_LockSet,
    m_RequestedId: Option<CSeq_id_Handle>,
    pub(super) m_AllocatedConnection: Cell<*const CReaderAllocatedConnection<'static>>,
    m_RetryDelay: Cell<f64>,
}

impl<'a> CReaderRequestResult<'a> {
    pub fn new(requested_id: Option<CSeq_id_Handle>, loader: &'a dyn IResultLoader, dispatcher: &'a CReadDispatcher, manager: &Arc<CGBInfoManager>) -> Self {
        let start_time = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |x| x.as_secs() as TExpirationTime);
        // Safety: the manager, with all its caches, is kept by this
        let base = unsafe { CInfoRequestor::new(&manager.base, start_time, [loader.get_id_expiration_timeout(), 5]) };
        CReaderRequestResult {
            base: Box::new(base),
            m_Manager: manager.clone(),
            m_ReadDispatcher: dispatcher,
            m_Loader: loader,
            m_TSE_LockSet: Default::default(),
            m_RequestedId: requested_id,
            m_AllocatedConnection: Cell::new(null()),
            m_RetryDelay: Cell::new(0.0),
        }
    }

    pub fn get_requested_id(&self) -> Option<&CSeq_id_Handle> {
        self.m_RequestedId.as_ref()
    }

    pub fn get_dispatcher(&self) -> &'a CReadDispatcher {
        self.m_ReadDispatcher
    }

    fn x_has_connection(&self) -> bool {
        !self.m_AllocatedConnection.get().is_null()
    }

    /// `GetLoadLockBlob`
    fn x_get_load_lock_blob(&self, id: &CBlob_id) -> CInfoLock<CBlob_id, TBlobData> {
        let do_not_wait = if self.x_has_connection() { eDoNotWait } else { eAllowWaiting };
        self.m_Manager.m_CacheBlob.get_load_lock(&self.base, id, do_not_wait)
    }

    /// `SetLoadedAccFromSeqIds`
    pub fn set_loaded_acc_from_seq_ids(&self, id: &CSeq_id_Handle, ids: &CLoadLockSeqIds) -> bool {
        self.m_Manager.m_CacheAcc.set_loaded_for(&self.base, id, ids.get_data().find_acc_ver(), ids.get_expiration_time())
    }

    /// `SetLoadedGiFromSeqIds`
    pub fn set_loaded_gi_from_seq_ids(&self, id: &CSeq_id_Handle, ids: &CLoadLockSeqIds) -> bool {
        self.m_Manager.m_CacheGi.set_loaded_for(&self.base, id, ids.get_data().find_gi(), ids.get_expiration_time())
    }

    /// `SetLoadedBlobState`, `SetAndSaveBlobState`
    pub fn set_loaded_blob_state(&self, blob_id: &CBlob_id, state: TBlobState) {
        if self.m_Manager.m_CacheBlobState.set_loaded(&self.base, blob_id, state, CLoadLockBlobState::get_exp_type(&state)) {
            let blob = CLoadLockBlob::new(self, blob_id);
            if let Some(tse) = blob.m_TSE.as_ref().filter(|_| blob.is_loaded_blob()) {
                tse.set_blob_state(state);
            }
        }
    }

    /// `SetLoadedBlobVersion`, `SetAndSaveBlobVersion`
    pub fn set_loaded_blob_version(&self, blob_id: &CBlob_id, version: TBlobVersion) {
        if self.m_Manager.m_CacheBlobVersion.set_loaded(&self.base, blob_id, version, CLoadLockBlobVersion::get_exp_type(&version)) {
            let blob = CLoadLockBlob::new(self, blob_id);
            if let Some(tse) = blob.m_TSE.as_ref().filter(|_| blob.is_loaded_blob()) {
                if blob.get_known_blob_version() < 0 {
                    tse.set_blob_version(version);
                }
                let known = blob.get_known_blob_version();
                if known != version {
                    let msg = STR!("GBLoader:", blob_id.to_string(), format!(" set version {version}, but GetKnownBlobVersion() returns {known}"));
                    log_post(eDiag_Warning, &msg);
                }
            }
        }
    }

    /// `SetNoBlob`
    pub fn set_no_blob(&self, blob_id: &CBlob_id, blob_state: TBlobState) -> Result<bool, CException> {
        self.set_loaded_blob_state(blob_id, blob_state);
        let blob = CLoadLockBlob::new(self, blob_id);
        if !blob.is_loaded_blob() {
            CLoadLockSetter::new(&blob)?.set_loaded()?;
            return Ok(true);
        }
        Ok(false)
    }

    fn x_add_tse_load_lock(&self, lock: &Arc<CTSE_Info>) {
        let mut set = self.m_TSE_LockSet.0.borrow_mut();
        if !set.iter().any(|x| Arc::ptr_eq(x, lock)) {
            set.push(lock.clone());
        }
    }

    /// `SaveLocksTo`
    pub fn save_locks_to(&self, locks: &mut Vec<Arc<CTSE_Info>>) {
        for lock in self.m_TSE_LockSet.0.borrow().iter() {
            if !locks.iter().any(|x| Arc::ptr_eq(x, lock)) {
                locks.push(lock.clone());
            }
        }
    }

    pub fn clear_retry_delay(&self) {
        self.m_RetryDelay.set(0.0);
    }

    pub fn add_retry_delay(&self, delay: f64) {
        self.m_RetryDelay.set(self.m_RetryDelay.get() + delay);
    }

    pub fn get_retry_delay(&self) -> f64 {
        self.m_RetryDelay.get()
    }
}
