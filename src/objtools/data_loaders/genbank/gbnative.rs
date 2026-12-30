//! objtools/data_loaders/genbank/gbnative: the loader itself, which asks its readers for what it doesn't know yet.
//!
//! The only reader here is `id2`, so there are no plugins: `id1` and `cache`, which NCBI's programs also have, are explicit
//! errors, and with them all writers. Left out: what no part of BLAST calls (labels, hashes, states, versions, the requests for
//! many ids at once, `GetNamedAnnotAccessions`, `GetCDDAnnots`, `GetBlobById`, changing the cache), and data that isn't public.
//! Which kinds of data are asked for (`EChoice`) is known where the functions are called.
use super::blob_id::*;
use super::dispatcher::CReadDispatcher;
use super::gbloader::*;
use super::id2::reader_id2::CId2Reader;
use super::r#impl::info_cache::TExpirationTime;
use super::reader::*;
use super::request_result::*;
use super::wgsmaster::CWGSMasterSupport;
use crate::corelib::ncbi_config::{CConfig, TNode, TParamTree};
use crate::corelib::ncbi_param::g_get_config_string;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::{eDiag_Error, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_info::CBioseq_Info;
use crate::objmgr::data_loader::*;
use crate::objmgr::data_source::{CDataSource, CTSE_LoadLock};
use crate::objmgr::objmgr_exception::{CBlobStateException, CLoaderException};
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::tse_chunk_info::CTSE_Chunk_Info;
use crate::objmgr::tse_info::*;
use crate::{NCBI_THROW, STR};
use std::any::Any;
use std::cmp::{Ordering, Reverse};
use std::collections::BTreeMap;
use std::sync::{Arc, Weak};

const DEFAULT_DRV_ORDER: &str = "id2";
const DEFAULT_ID_GC_SIZE: usize = 10000;
/// 2 hours
const DEFAULT_ID_EXPIRATION_TIMEOUT: TExpirationTime = 2 * 3600;

/// `NCBI_ERRCODE_X` of `Corelib_PluginMgr`
const NCBI_ERRCODE_Corelib_PluginMgr: i32 = 113;

struct CPluginManagerException;
impl CPluginManagerException {
    const eResolveFailure: i32 = 0;
}

type R<T> = Result<T, CException>;

impl CBlobId for CBlob_id {
    fn to_string(&self) -> string {
        CBlob_id::to_string(self)
    }
    fn compare(&self, id: &dyn CBlobId) -> Ordering {
        self.cmp(s_get_real_blob_id(id))
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// `x_GetRealBlobId`
fn s_get_real_blob_id(id: &dyn CBlobId) -> &CBlob_id {
    id.as_any().downcast_ref().expect("an entry of this loader")
}

pub struct CGBDataLoader_Native {
    m_LoaderName: string,
    m_DataSource: CDataSource,
    m_InfoManager: Arc<CGBInfoManager>,
    m_Dispatcher: CReadDispatcher,
    m_IdExpirationTimeout: TExpirationTime,
    m_AlwaysLoadExternal: bool,
    m_AddWGSMasterDescr: bool,
    m_PTISErrorAction: EGBErrorAction,
}

fn s_bad_value(name: &str, param: &[u8]) -> string {
    STR!("Bad value of parameter ", name, ": \"", param, "\"")
}

/// A parameter that has to be right if it is set
fn s_get_param<T>(gb_params: Option<(&TParamTree, TNode)>, name: &str, parse: impl FnOnce(&[u8]) -> R<T>) -> R<Option<T>> {
    let param = CGBDataLoader::get_param(gb_params, name);
    if param.is_empty() {
        return Ok(None);
    }
    parse(&param).map(Some).map_err(|exc| exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eBadConfig, "eBadConfig", s_bad_value(name, &param)))
}

impl CGBDataLoader_Native {
    pub(super) fn new(loader_name: &string, params: &CGBLoaderParams) -> R<Arc<Self>> {
        let loader = Arc::new(Self::x_create_driver(loader_name, params)?);
        let weak: Weak<dyn CDataLoader> = Arc::downgrade(&(loader.clone() as Arc<dyn CDataLoader>));
        loader.m_DataSource.set_loader(weak);
        Ok(loader)
    }

    fn x_create_driver(loader_name: &string, params: &CGBLoaderParams) -> R<Self> {
        let app_params = CNcbiApplicationAPI::instance().map(|app| TParamTree::convert_reg_to_tree(app.get_config())).unwrap_or_default();
        let gb_params = CGBDataLoader::get_loader_params(&app_params).map(|node| (&app_params, node));

        let mut queue_size = DEFAULT_ID_GC_SIZE;
        let param = CGBDataLoader::get_param(gb_params, "ID_GC_SIZE");
        if !param.is_empty()
            && let Ok(size) = NStr::string_to_uint(&param, 0, 10)
        {
            queue_size = size as usize;
        }

        let timeout = s_get_param(gb_params, "ID_EXPIRATION_TIMEOUT", |x| NStr::string_to_uint(x, 0, 10))?.filter(|x| *x > 0);
        let m_AlwaysLoadExternal = s_get_param(gb_params, "ALWAYS_LOAD_EXTERNAL", NStr::string_to_bool)?.unwrap_or(false);
        // only the value is checked: nothing here asks for named accessions
        s_get_param(gb_params, "ALWAYS_LOAD_NAMED_ACC", NStr::string_to_bool)?;
        let m_AddWGSMasterDescr = s_get_param(gb_params, "ADD_WGS_MASTER", NStr::string_to_bool)?.unwrap_or(true);

        let param = CGBDataLoader::get_param(gb_params, "PTIS_ERROR_ACTION");
        let m_PTISErrorAction = match &param.to_ascii_lowercase()[..] {
            b"" | b"report" => eGBErrorAction_report,
            b"ignore" => eGBErrorAction_ignore,
            b"throw" => eGBErrorAction_throw,
            _ => NCBI_THROW!(CLoaderException, eBadConfig, s_bad_value("PTIS_ERROR_ACTION", &param)),
        };

        let mut loader = CGBDataLoader_Native {
            m_LoaderName: loader_name.clone(),
            m_DataSource: CDataSource::new(),
            m_InfoManager: Arc::new(CGBInfoManager::new(queue_size)),
            m_Dispatcher: CReadDispatcher::default(),
            m_IdExpirationTimeout: timeout.map_or(DEFAULT_ID_EXPIRATION_TIMEOUT, |x| x as TExpirationTime),
            m_AlwaysLoadExternal,
            m_AddWGSMasterDescr,
            m_PTISErrorAction,
        };

        // now we create readers & writers
        if let Some(reader) = &params.m_ReaderPtr {
            // explicit reader specified
            reader.open_initial_connection(false)?;
            loader.m_Dispatcher.insert_reader(1, reader.clone());
            return Ok(loader);
        }

        let mut preopen = params.m_Preopen;
        if preopen == ePreopenByConfig
            && let Ok(value) = NStr::string_to_bool(&CGBDataLoader::get_param(gb_params, "preopen"))
        {
            preopen = if value { ePreopenAlways } else { ePreopenNever };
        }

        let reader_name = if params.m_ReaderName.is_empty() { Self::get_reader_name(gb_params, params) } else { params.m_ReaderName.to_ascii_lowercase() };
        loader.x_create_readers(&reader_name, gb_params, preopen)?;
        Ok(loader)
    }

    /// `GetReaderWriterName`. A writer needs a cache, which would be an error before.
    fn get_reader_name(params: Option<(&TParamTree, TNode)>, loader_params: &CGBLoaderParams) -> string {
        let mut ret = CGBDataLoader::get_param(params, "ReaderName");
        if ret.is_empty() {
            ret = g_get_config_string("GENBANK", "READER_NAME", "GENBANK_READER_NAME", "");
        }
        if ret.is_empty() {
            ret = loader_params.m_LoaderMethod.clone();
        }
        if ret.is_empty() {
            ret = CGBDataLoader::x_get_loader_method(params);
        }
        if ret.is_empty() {
            ret = DEFAULT_DRV_ORDER.into();
        }
        ret.to_ascii_lowercase()
    }

    fn x_create_readers(&mut self, str: &[u8], params: Option<(&TParamTree, TNode)>, preopen: EPreopenConnection) -> R<()> {
        let mut reader_count = 0;
        for (i, name) in str.split(|c| *c == b';').enumerate() {
            if let Some(reader) = Self::x_create_reader(name, params)? {
                if preopen != ePreopenNever {
                    reader.open_initial_connection(preopen == ePreopenAlways)?;
                }
                self.m_Dispatcher.insert_reader(i, reader);
                reader_count += 1;
            }
        }
        if reader_count == 0 {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("no reader available from ", str));
        }
        Ok(())
    }

    /// `x_CreateReader`, `CPluginManager::CreateInstanceFromList`
    fn x_create_reader(name: &[u8], params: Option<(&TParamTree, TNode)>) -> R<Option<Arc<dyn CReader>>> {
        for drv_name in name.split(|c| *c == b':').filter(|x| !x.is_empty()) {
            // `FindNode`: also at the top
            let driver_params = params.and_then(|(tree, node)| Some((tree, tree.find_sub_node(node, drv_name).or_else(|| tree.find_sub_node(0, drv_name))?)));
            match Self::x_create_instance(drv_name, driver_params) {
                Ok(reader) => return Ok(Some(reader)),
                Err(e) => err_post_x(NCBI_ERRCODE_Corelib_PluginMgr, 1, eDiag_Error, &STR!(drv_name, " is not available ::", e.what())),
            }
        }
        // `s_ForceDriver`
        if name.last().is_some_and(|c| *c != b':') {
            NCBI_THROW!(CLoaderException, eLoaderFailed, STR!("no reader available from ", name));
        }
        Ok(None)
    }

    fn x_create_instance(driver: &[u8], params: Option<(&TParamTree, TNode)>) -> R<Arc<dyn CReader>> {
        match driver {
            b"id2" => Ok(Arc::new(CId2Reader::from_params(CConfig::new(params), "id2")?)),
            b"id1" | b"cache" => NCBI_THROW!(CLoaderException, eNotImplemented, STR!("The GenBank reader \"", driver, "\" is not supported in this version")),
            _ => NCBI_THROW!(CPluginManagerException, eResolveFailure, STR!("Cannot resolve class factory (unknown driver: ", driver, ").")),
        }
    }

    fn x_result(&self, requested_id: Option<&CSeq_id_Handle>) -> CReaderRequestResult<'_> {
        CReaderRequestResult::new(requested_id.cloned(), self, &self.m_Dispatcher, &self.m_InfoManager)
    }

    /// `GetBlobId(sih)`: if there is an entry with the sequence
    fn x_has_blob_id(&self, sih: &CSeq_id_Handle) -> R<bool> {
        if CReadDispatcher::cannot_process(sih) {
            return Ok(false);
        }
        let result = self.x_result(Some(sih));
        let blobs = CLoadLockBlobIds::new(&result, sih);
        self.m_Dispatcher.load_seq_id_blob_ids(&result, sih, None)?;
        Ok(blobs.get_data().get().iter().any(|x| x.matches(fBlobHasCore)))
    }

    fn x_get_records(&self, sih: &CSeq_id_Handle, mask: TBlobContentsMask, sel: Option<&SAnnotSelector>) -> R<Vec<Arc<CTSE_Info>>> {
        let mut locks: Vec<Arc<CTSE_Info>> = vec![];
        if mask == 0 || CReadDispatcher::cannot_process(sih) {
            return Ok(locks);
        }
        if mask & !fBlobHasOrphanAnnot == 0 {
            // no orphan annots in GenBank
            return Ok(locks);
        }

        let result = self.x_result(Some(sih));
        self.m_Dispatcher.load_blobs_of_id(&result, sih, mask, sel)?;
        let blobs = CLoadLockBlobIds::new(&result, sih);
        if !blobs.is_loaded() {
            return Ok(locks);
        }
        let blob_ids = blobs.get_data();
        if blob_ids.get_state() & fState_no_data != 0 {
            if mask & fBlobHasAllLocal == 0 || blob_ids.get_state() == fState_no_data {
                // only external annotations are requested, or default state - return empty lock set
                return Ok(locks);
            }
            NCBI_THROW!(CBlobStateException, eBlobStateError, STR!("blob state error for ", super::dispatcher::s_as_string(sih)));
        }

        for info in blob_ids.get() {
            let blob_id = info.get_blob_id();
            if info.matches(mask) {
                let mut blob = CLoadLockBlob::new(&result, blob_id);
                if !blob.is_loaded_blob() {
                    continue;
                }
                let lock = blob.get_tse()?;
                if lock.get_blob_state() & fState_no_data != 0 {
                    NCBI_THROW!(CBlobStateException, eBlobStateError, STR!("blob state error for ", blob_id.to_string()));
                }
                if !locks.iter().any(|x| Arc::ptr_eq(x, &lock)) {
                    locks.push(lock);
                }
            }
        }
        result.save_locks_to(&mut locks);
        Ok(locks)
    }
}

impl IResultLoader for CGBDataLoader_Native {
    fn get_tse_load_lock(&self, blob_id: &CBlob_id) -> R<CTSE_LoadLock<'_>> {
        self.m_DataSource.get_tse_load_lock(&(Arc::new(blob_id.clone()) as TBlobId))
    }

    fn get_tse_load_lock_if_loaded(&self, blob_id: &CBlob_id) -> Option<CTSE_LoadLock<'_>> {
        self.m_DataSource.get_tse_load_lock_if_loaded(&(Arc::new(blob_id.clone()) as TBlobId))
    }

    fn get_loaded_blob_ids(&self, idh: &CSeq_id_Handle) -> Vec<CBlob_id> {
        self.m_DataSource.get_loaded_blob_ids(idh).iter().map(|x| s_get_real_blob_id(&**x).clone()).collect()
    }

    fn get_id_expiration_timeout(&self) -> TExpirationTime {
        self.m_IdExpirationTimeout
    }

    fn get_add_wgs_master_descr(&self) -> bool {
        self.m_AddWGSMasterDescr
    }

    fn get_ptis_error_action(&self) -> EGBErrorAction {
        self.m_PTISErrorAction
    }
}

/// `SBetterId::GetScore`
fn s_get_score(id1: &CSeq_id_Handle) -> i32 {
    let seq_id = id1.get_seq_id();
    if let Some(text_id) = seq_id.get_textseq_id() {
        return match (&text_id.accession, text_id.version) {
            (Some(_), Some(_)) => 99,
            (Some(_), None) => 50,
            (None, _) => 0,
        };
    }
    match seq_id {
        CSeq_id::e_Gi(_) => 100,
        CSeq_id::e_not_set => -1,
        CSeq_id::e_General(_) => 10,
        CSeq_id::e_Local(_) => 0,
        _ => 1,
    }
}

impl CDataLoader for CGBDataLoader_Native {
    fn get_name(&self) -> string {
        self.m_LoaderName.clone()
    }

    fn get_data_source(&self) -> Option<&CDataSource> {
        Some(&self.m_DataSource)
    }

    fn loads_in_batches(&self) -> bool {
        true
    }

    fn knows_ids(&self) -> bool {
        true
    }

    fn get_records(&self, idh: &CSeq_id) -> R<Vec<SLoadedTSE>> {
        Ok(self.x_get_records(&CSeq_id_Handle::get_handle(idh), fBlobHasCore, None)?.into_iter().map(SLoadedTSE::Tse).collect())
    }

    fn get_blobs(&self, ids: &[CSeq_id]) -> R<Vec<Vec<SLoadedTSE>>> {
        let result = self.x_result(None);
        let handles: Vec<_> = ids.iter().map(CSeq_id_Handle::get_handle).collect();
        // The original has a map of the ids.
        let mut load_ids: Vec<_> = handles.iter().filter(|id| !CReadDispatcher::cannot_process(id)).cloned().collect();
        load_ids.sort();
        load_ids.dedup();
        self.m_Dispatcher.load_blob_set(&result, &load_ids)?;

        let mut ret = vec![];
        for id in &handles {
            let mut tse_set: Vec<Arc<CTSE_Info>> = vec![];
            if !CReadDispatcher::cannot_process(id) {
                for info in CLoadLockBlobIds::new(&result, id).get_data().get() {
                    if info.matches(fBlobHasCore) {
                        let tse = CLoadLockBlob::new(&result, info.get_blob_id()).get_tse()?;
                        if !tse_set.iter().any(|x| Arc::ptr_eq(x, &tse)) {
                            tse_set.push(tse);
                        }
                    }
                }
            }
            ret.push(tse_set.into_iter().map(SLoadedTSE::Tse).collect());
        }
        Ok(ret)
    }

    fn get_external_annot_records(&self, ids: &[CSeq_id], sel: Option<&SAnnotSelector>) -> R<Vec<Arc<CTSE_Info>>> {
        let mut ids: Vec<_> = ids.iter().map(CSeq_id_Handle::get_handle).collect();
        ids.sort_by_cached_key(|id| (Reverse(s_get_score(id)), id.clone()));
        for it in &ids {
            if self.x_has_blob_id(it)? {
                // correct id is found
                return self.x_get_records(it, fBlobHasExtAnnot | fBlobHasNamedAnnot, sel);
            } else if matches!(it.get_seq_id(), CSeq_id::e_Gi(_)) {
                // gi is not found, do not try any other Seq-id
                break;
            }
        }
        Ok(vec![])
    }

    fn get_orphan_annot_records(&self, idh: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> R<Vec<Arc<CTSE_Info>>> {
        // without the option it asks for orphan annotations only, and GenBank has none
        let mask = if self.m_AlwaysLoadExternal { fBlobHasExtAnnot } else { fBlobHasOrphanAnnot };
        self.x_get_records(idh, mask, sel)
    }

    fn resolve_conflict(&self, _id: &CSeq_id_Handle, tse_set: &[Arc<CTSE_Info>]) -> R<Option<Arc<CTSE_Info>>> {
        let is_dead = |x: &Arc<CTSE_Info>| x.get_blob_state() & fState_dead != 0;
        let mut best: Option<&Arc<CTSE_Info>> = None;
        for tse in tse_set {
            if best.is_none_or(|best| !is_dead(tse) && is_dead(best)) {
                best = Some(tse);
            }
        }
        Ok(best.cloned())
    }

    fn get_chunk(&self, chunk: &Arc<CTSE_Chunk_Info>) -> R<()> {
        let id = chunk.get_chunk_id();
        if id == kMasterWGS_ChunkId {
            return CWGSMasterSupport::load_wgs_master(self, chunk);
        }
        let result = self.x_result(None);
        self.m_Dispatcher.load_chunk(&result, &s_blob_id_of(chunk), id)
    }

    fn get_chunks(&self, chunks: &[Arc<CTSE_Chunk_Info>]) -> R<()> {
        let mut chunks_to_load: BTreeMap<CBlob_id, TChunkIds> = BTreeMap::new();
        for it in chunks {
            let chunk_id = it.get_chunk_id();
            if chunk_id == kMasterWGS_ChunkId {
                CWGSMasterSupport::load_wgs_master(self, it)?;
            } else {
                chunks_to_load.entry(s_blob_id_of(it)).or_default().push(chunk_id);
            }
        }
        let chunk_ids: TBlobChunkIds = chunks_to_load.into_iter().collect();
        let result = self.x_result(None);
        self.m_Dispatcher.load_blob_chunks(&result, &chunk_ids)
    }

    fn get_ids(&self, idh: &CSeq_id) -> R<Vec<CSeq_id>> {
        let idh = &CSeq_id_Handle::get_handle(idh);
        if CReadDispatcher::cannot_process(idh) {
            return Ok(vec![]);
        }
        let result = self.x_result(Some(idh));
        let lock = CLoadLockSeqIds::new(&result, idh);
        if !lock.is_loaded() {
            self.m_Dispatcher.load_seq_id_seq_ids(&result, idh)?;
        }
        Ok(lock.get_data().get().iter().map(|x| x.get_seq_id().clone()).collect())
    }

    fn get_acc_ver_found(&self, idh: &CSeq_id) -> R<SAccVerFound> {
        let idh = &CSeq_id_Handle::get_handle(idh);
        if CReadDispatcher::cannot_process(idh) {
            return Ok(SAccVerFound::default());
        }
        let result = self.x_result(Some(idh));
        let lock = CLoadLockAcc::new(&result, idh);
        if !lock.is_loaded() {
            self.m_Dispatcher.load_seq_id_acc_ver(&result, idh)?;
        }
        Ok(if lock.is_loaded() { lock.get_data() } else { SAccVerFound::default() })
    }

    fn get_gi_found(&self, idh: &CSeq_id) -> R<SGiFound> {
        let idh = &CSeq_id_Handle::get_handle(idh);
        if CReadDispatcher::cannot_process(idh) {
            return Ok(SGiFound::default());
        }
        let result = self.x_result(Some(idh));
        let lock = CLoadLockGi::new(&result, idh);
        if !lock.is_loaded() {
            self.m_Dispatcher.load_seq_id_gi(&result, idh)?;
        }
        Ok(if lock.is_loaded() { lock.get_data() } else { SGiFound::default() })
    }

    fn get_tax_id(&self, id: &CSeq_id) -> R<TTaxId> {
        let idh = &CSeq_id_Handle::get_handle(id);
        if CReadDispatcher::cannot_process(idh) {
            return Ok(INVALID_TAX_ID);
        }
        let taxid = {
            let result = self.x_result(Some(idh));
            let lock = CLoadLockTaxId::new(&result, idh);
            if !lock.is_loaded() {
                self.m_Dispatcher.load_seq_id_tax_id(&result, idh)?;
            }
            if lock.is_loaded() { lock.get_data() } else { INVALID_TAX_ID }
        };
        if taxid != INVALID_TAX_ID {
            return Ok(taxid);
        }
        // `CDataLoader::GetTaxId`: full sequence
        let locks = match self.x_get_records(idh, fBlobHasCore, None) {
            Err(exc) if exc.is_a("CBlobStateException") => vec![],
            locks => locks?,
        };
        for tse in &locks {
            if let Some(info) = CBioseq_Info::find_matching(tse, id)? {
                return info.get_tax_id();
            }
        }
        Ok(INVALID_TAX_ID)
    }

    fn get_sequence_length(&self, sih: &CSeq_id) -> R<TSeqPos> {
        let sih = &CSeq_id_Handle::get_handle(sih);
        if CReadDispatcher::cannot_process(sih) {
            return Ok(kInvalidSeqPos);
        }
        let result = self.x_result(Some(sih));
        let lock = CLoadLockLength::new(&result, sih);
        if !lock.is_loaded() {
            self.m_Dispatcher.load_sequence_length(&result, sih)?;
        }
        Ok(if lock.is_loaded() { lock.get_data() } else { 0 })
    }

    fn get_sequence_type(&self, idh: &CSeq_id) -> R<CSeq_inst_EMol> {
        // `CDataLoader::GetSequenceType` isn't called, as `GetSequenceTypeFound` is there.
        Ok(self.get_sequence_type_found(idh)?.type_)
    }

    fn get_sequence_type_found(&self, sih: &CSeq_id) -> R<STypeFound> {
        let sih = &CSeq_id_Handle::get_handle(sih);
        if CReadDispatcher::cannot_process(sih) {
            return Ok(STypeFound::default());
        }
        let result = self.x_result(Some(sih));
        let lock = CLoadLockType::new(&result, sih);
        if !lock.is_loaded() {
            self.m_Dispatcher.load_sequence_type(&result, sih)?;
        }
        Ok(if lock.is_loaded() { lock.get_data() } else { STypeFound::default() })
    }
}

/// `GetRealBlobId(chunk->GetBlobId())`
fn s_blob_id_of(chunk: &CTSE_Chunk_Info) -> CBlob_id {
    s_get_real_blob_id(&**chunk.get_split_info().get_tse_info().get_blob_id().expect("an entry of this loader")).clone()
}
