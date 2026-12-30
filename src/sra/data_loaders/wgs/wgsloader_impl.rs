//! sra/data_loaders/wgs/impl/wgsloader_impl: finds and loads the sequences of WGS projects.
//!
//! See `wgsloader` for what is left out; besides that debugging output (parameter `DEBUG`).
//! Where the original would use a null pointer, for a project that is gone or when nothing can find a protein, there is an error.
use super::wgsloader::SLoaderParams;
use crate::corelib::ncbi_param::{get_param_bool, get_param_int, g_get_config_string};
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::bioseq_base_info::{CBaseInfo_Ref, EBaseObject};
use crate::objmgr::data_loader::*;
use crate::objmgr::data_source::{CDataSource, CTSE_LoadLock};
use crate::objmgr::object_manager::CObjectManager;
use crate::objmgr::objmgr_exception::CBlobStateException;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::split_parser::CSplitParser;
use crate::objmgr::tse_chunk_info::CTSE_Chunk_Info;
use crate::objmgr::tse_info::*;
use crate::sra::readers::sra::sraread::CSraException;
use crate::sra::readers::sra::vdbcache::{CSlot, CVDBCacheWithExpiration, SSlot};
use crate::sra::readers::sra::vdbread::{CVDBMgr, TVDBRowId};
use crate::sra::readers::sra::wgsread::*;
use crate::sra::readers::sra::wgsresolver::*;
use crate::sra::readers::sra::wgsresolver_impl::{CWGSResolver_Ids, parse_wgs_prefix};
use crate::{NCBI_THROW, STR};
use std::any::Any;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::sync::{Arc, Condvar, Mutex};
use std::thread::JoinHandle;
use std::time::Duration;

type R<T> = Result<T, CException>;

/// longest WGS protein accession
const kMaxWGSProteinAccLen: usize = 3 + 7;
const kMinWGSPrefixLetters: usize = 4;
const kMaxWGSPrefixLetters: usize = 6;
const kWGSPrefixDigits: usize = 2;

const kLoader: &str = "WGS_LOADER";

fn s_get_unsigned_param(variable: &str, default_value: i32) -> R<u32> {
    Ok(get_param_int(kLoader, variable, "", default_value)? as u32)
}

/// `CWGSBlobId`
struct CWGSBlobId {
    m_WGSPrefix: string,
    /// '\0' - regular nucleotide, 'S' - scaffold, 'P' - protein
    m_SeqType: u8,
    m_RowId: TVDBRowId,
    m_Version: i32,
}

impl CBlobId for CWGSBlobId {
    fn to_string(&self) -> string {
        let mut out = STR!(self.m_WGSPrefix, "/");
        if self.m_SeqType != 0 {
            out.push(self.m_SeqType);
        }
        out.extend_from_slice(self.m_RowId.to_string().as_bytes());
        if self.m_Version != -1 {
            out = STR!(out, ".", self.m_Version.to_string());
        }
        out
    }

    fn compare(&self, id: &dyn CBlobId) -> Ordering {
        let wgs2 = id.as_any().downcast_ref::<Self>().expect("an id of the same loader");
        let key = |x: &Self| (x.m_SeqType, x.m_Version, x.m_RowId);
        self.m_WGSPrefix.to_ascii_lowercase().cmp(&wgs2.m_WGSPrefix.to_ascii_lowercase()).then_with(|| key(self).cmp(&key(wgs2)))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

fn s_get_blob_id(blob_id: &TBlobId) -> &CWGSBlobId {
    blob_id.as_any().downcast_ref::<CWGSBlobId>().expect("an id of this loader")
}

/// `CIndexUpdateThread`
struct CIndexUpdateThread {
    m_Stop: Arc<(Mutex<bool>, Condvar)>,
    m_Thread: Option<JoinHandle<()>>,
}

impl CIndexUpdateThread {
    fn new(update_delay: u32, resolver: Arc<dyn CWGSResolver>) -> Self {
        let m_Stop = Arc::new((Mutex::new(false), Condvar::new()));
        let stop = m_Stop.clone();
        let run = move || {
            let mut stopped = stop.0.lock().unwrap_or_else(|e| e.into_inner());
            loop {
                stopped = stop.1.wait_timeout_while(stopped, Duration::from_secs(update_delay as u64), |stopped| !*stopped).unwrap_or_else(|e| e.into_inner()).0;
                if *stopped {
                    return;
                }
                drop(stopped);
                // errors are only told when debugging
                let _ = resolver.update();
                stopped = stop.0.lock().unwrap_or_else(|e| e.into_inner());
            }
        };
        CIndexUpdateThread { m_Stop, m_Thread: std::thread::Builder::new().spawn(run).ok() }
    }
}

impl Drop for CIndexUpdateThread {
    fn drop(&mut self) {
        *self.m_Stop.0.lock().unwrap_or_else(|e| e.into_inner()) = true;
        self.m_Stop.1.notify_all();
        if let Some(thread) = self.m_Thread.take() {
            let _ = thread.join();
        }
    }
}

/// `CWGSResolver_DL`: asks the GenBank loader
struct CWGSResolver_DL {
    m_Loader: Arc<dyn CDataLoader>,
}

impl CWGSResolver_DL {
    fn create_resolver() -> R<Option<Arc<dyn CWGSResolver>>> {
        if !get_param_bool("WGS", "RESOLVER_GENBANK", "", true)? {
            return Ok(None);
        }
        Ok(CObjectManager::get_instance().find_data_loader(b"GBLOADER").map(|m_Loader| Arc::new(CWGSResolver_DL { m_Loader }) as Arc<dyn CWGSResolver>))
    }
}

impl CWGSResolver_Ids for CWGSResolver_DL {
    fn get_prefixes_id(&self, id: &CSeq_id) -> R<TWGSPrefixes> {
        Ok(self.m_Loader.get_ids(id)?.iter().map(parse_wgs_prefix).find(|prefix| !prefix.is_empty()).into_iter().collect())
    }
}

/// `CWGSFileInfo`: an open project
struct CWGSFileInfo {
    m_WGSPrefix: string,
    m_WGSDb: CWGSDb,
}

type SWGSFileInfoSlot = CSlot<CWGSFileInfo>;

/// `CWGSFileInfo::SAccFileInfo`: where a sequence is
#[derive(Clone)]
struct SAccFileInfo {
    file: Arc<CWGSFileInfo>,
    row_id: TVDBRowId,
    /// '\0' - regular nucleotide, 'S' - scaffold, 'P' - protein
    seq_type: u8,
    version: i32,
}

fn s_validate_acc(real_seq_id: Option<CSeq_id>, asked_text_id: &CTextseq_id) -> bool {
    let Some(real_text_id) = real_seq_id.as_ref().and_then(|id| id.get_textseq_id()) else { return false };
    let acc = |x: &CTextseq_id| x.accession.as_ref().map(|acc| acc.to_ascii_uppercase()).unwrap_or_default();
    acc(real_text_id) == acc(asked_text_id) && real_text_id.version.is_some() && (asked_text_id.version.is_none() || real_text_id.version == asked_text_id.version)
}

impl SAccFileInfo {
    fn is_contig(&self) -> bool {
        self.seq_type == 0
    }
    fn is_scaffold(&self) -> bool {
        self.seq_type == b'S'
    }
    fn is_protein(&self) -> bool {
        self.seq_type == b'P'
    }

    fn get_contig_iterator(&self) -> R<CWGSSeqIterator> {
        self.file.get_contig_iterator(self.row_id, self.version)
    }
    fn get_scaffold_iterator(&self) -> R<CWGSScaffoldIterator> {
        CWGSScaffoldIterator::new_row(&self.file.m_WGSDb, self.row_id)
    }
    fn get_protein_iterator(&self) -> R<CWGSProteinIterator> {
        CWGSProteinIterator::new_row(&self.file.m_WGSDb, self.row_id)
    }

    /// `GetRootFileInfo`: the sequence that a protein is a product of
    fn get_root_file_info(&self) -> R<Option<SAccFileInfo>> {
        if !self.is_protein() {
            return Ok(None);
        }
        // proteins can be located in nuc-prot set
        let cds_row_id = self.get_protein_iterator()?.get_best_product_feat_row_id()?;
        if cds_row_id == 0 {
            return Ok(None);
        }
        let cds_it = CWGSFeatureIterator::new_row(&self.file.m_WGSDb, cds_row_id)?;
        if !cds_it.is_valid() {
            return Ok(None);
        }
        let seq_type = match cds_it.get_loc_seq_type()? {
            NCBI_WGS_seqtype_contig => 0,
            NCBI_WGS_seqtype_scaffold => b'S',
            _ => return Ok(None),
        };
        // switch to contig or scaffold
        Ok(Some(SAccFileInfo { file: self.file.clone(), row_id: cds_it.get_loc_row_id()?, seq_type, version: -1 }))
    }

    /// `IsMigrated`
    fn is_migrated(&self, iter: &CWGSProteinIterator) -> R<bool> {
        if get_param_bool(kLoader, "KEEP_MIGRATED", "", false)? || !iter.has_gi()? {
            return Ok(false);
        }
        Ok(match self.file.m_WGSDb.get_project_gb_state() {
            NCBI_gb_state_eWGSGenBankReplaced | NCBI_gb_state_eWGSGenBankSuppressed => iter.get_gb_state_of_type(eGBStateAll)? == NCBI_gb_state_eWGSGenBankMigrated,
            _ => false,
        })
    }

    /// `ValidateAcc`, which sets the version
    fn validate_acc(&mut self, text_id: &CTextseq_id) -> R<bool> {
        if self.row_id == 0 {
            return Ok(false);
        }
        if self.is_scaffold() {
            let iter = self.get_scaffold_iterator()?;
            return Ok(iter.is_valid() && s_validate_acc(iter.get_acc_seq_id()?, text_id));
        }
        if self.is_protein() {
            let iter = self.get_protein_iterator()?;
            return Ok(iter.is_valid() && !self.is_migrated(&iter)? && s_validate_acc(iter.get_acc_seq_id()?, text_id));
        }
        let mut iter = self.get_contig_iterator()?;
        if !iter.is_valid() {
            return Ok(false);
        }
        if let Some(version) = text_id.version {
            self.version = version;
            if !iter.has_acc_version(version)? {
                return Ok(false);
            }
            iter.select_acc_version(version)?;
        } else {
            self.version = iter.get_latest_acc_version()?;
        }
        Ok(s_validate_acc(iter.get_acc_seq_id()?, text_id))
    }

    /// `ValidateGi`
    fn validate_gi(&mut self, gi: TGi) -> R<bool> {
        if self.row_id == 0 || self.is_scaffold() {
            return Ok(false);
        }
        if self.is_protein() {
            let iter = self.get_protein_iterator()?;
            return Ok(iter.is_valid() && !self.is_migrated(&iter)? && iter.get_gi()? == gi);
        }
        let iter = self.get_contig_iterator()?;
        if iter.is_valid() && iter.get_gi()? == gi {
            self.version = iter.get_latest_acc_version()?;
            return Ok(true);
        }
        Ok(false)
    }

    /// `CWGSBlobId(info)`
    fn get_blob_id(&self) -> TBlobId {
        Arc::new(CWGSBlobId { m_WGSPrefix: self.file.m_WGSPrefix.clone(), m_SeqType: self.seq_type, m_RowId: self.row_id, m_Version: self.version })
    }
}

/// `s_GBStateToOM`
fn s_gb_state_to_om(gb_state: NCBI_gb_state) -> TBlobState {
    match gb_state {
        NCBI_gb_state_eWGSGenBankSuppressed => fState_suppress_perm,
        NCBI_gb_state_eWGSGenBankReplaced | NCBI_gb_state_eWGSGenBankMigrated => fState_dead,
        NCBI_gb_state_eWGSGenBankWithdrawn => fState_withdrawn,
        _ => 0,
    }
}

impl CWGSFileInfo {
    /// `Open`
    fn new(impl_: &CWGSDataLoader_Impl, prefix: &string) -> R<Arc<Self>> {
        Self::x_initialize(impl_, prefix).map(Arc::new).map_err(|mut exc| {
            if exc.is_a("CSraException") {
                if !exc.m_param.windows(prefix.len().max(1)).any(|x| x == prefix.as_slice()) && !prefix.is_empty() {
                    exc.m_param = STR!(exc.m_param, " acc=", prefix);
                }
                exc
            } else {
                let msg = STR!("CWGSDataLoader: exception while opening WGS DB ", prefix);
                exc.rethrow(file!(), line!(), "CSraException", CSraException::eOtherError, "eOtherError", msg)
            }
        })
    }

    fn x_initialize(impl_: &CWGSDataLoader_Impl, prefix: &string) -> R<Self> {
        let m_WGSDb = CWGSDb_Impl::new(&impl_.m_Mgr, prefix, &impl_.m_WGSVolPath)?;
        let info = CWGSFileInfo { m_WGSPrefix: m_WGSDb.get_id_prefix_with_version().clone(), m_WGSDb };
        if impl_.m_AddWGSMasterDescr {
            info.x_init_master_descr()?;
        }
        Ok(info)
    }

    fn x_init_master_descr(&self) -> R<()> {
        // load master descriptors from VDB metadata (if any)
        if self.m_WGSDb.load_master_descr()? {
            return Ok(());
        }
        // then ask the GenBank loader
        let Some(id) = self.m_WGSDb.get_master_seq_id()? else { return Ok(()) };
        let Some(gb_loader) = CObjectManager::get_instance().find_data_loader(b"GBLOADER") else { return Ok(()) };
        // `GetRecordsNoBlobState`
        let locks = match gb_loader.get_records(&id) {
            Err(exc) if exc.is_a("CBlobStateException") => vec![],
            locks => locks?,
        };
        for lock in &locks {
            let SLoadedTSE::Tse(tse) = lock else { continue };
            let Some(seq) = tse.find_matching_bioseq(&id)? else { continue };
            let bs_info = CBaseInfo_Ref::new(tse, EBaseObject::Seq(seq));
            if bs_info.is_set_descr() {
                let descr: Vec<CSeqdesc> = bs_info.get_descr()?.into_iter().cloned().collect();
                self.m_WGSDb.set_master_descr(&descr);
            }
            break;
        }
        Ok(())
    }

    fn get_contig_iterator(&self, row_id: TVDBRowId, version: i32) -> R<CWGSSeqIterator> {
        let mut iter = CWGSSeqIterator::new_row(&self.m_WGSDb, row_id, fIncludeAll)?;
        iter.select_acc_version(version)?;
        Ok(iter)
    }

    /// `FindGi`
    fn find_gi(self: &Arc<Self>, gi: TGi) -> R<Option<SAccFileInfo>> {
        let Some((seq_type, row_id)) = get_gi_row(&self.m_WGSDb, gi)? else { return Ok(None) };
        let mut info = SAccFileInfo { file: self.clone(), row_id, seq_type: if seq_type == eProt { b'P' } else { 0 }, version: -1 };
        Ok(info.validate_gi(gi)?.then_some(info))
    }

    /// `FindProtAcc`
    fn find_prot_acc(self: &Arc<Self>, text_id: &CTextseq_id) -> R<Option<SAccFileInfo>> {
        let row_id = self.m_WGSDb.get_prot_acc_row_id(text_id.accession.as_deref().unwrap_or_default(), text_id.version.unwrap_or(-1))?;
        if row_id == 0 {
            return Ok(None);
        }
        let mut info = SAccFileInfo { file: self.clone(), row_id, seq_type: b'P', version: -1 };
        Ok(info.validate_acc(text_id)?.then_some(info))
    }

    /// `LoadBlob`
    fn load_blob(&self, blob_id: &CWGSBlobId, tse: &CTSE_Info) -> R<()> {
        let mut state = s_gb_state_to_om(self.m_WGSDb.get_project_gb_state());
        let mut entry = None;
        let mut split = (None, 0);
        match blob_id.m_SeqType {
            b'S' => {
                let it = CWGSScaffoldIterator::new_row(&self.m_WGSDb, blob_id.m_RowId)?;
                if it.is_valid() {
                    state = s_gb_state_to_om(it.get_gb_state_of_type(eGBStateAll)?);
                    entry = Some(it.get_seq_entry(fDefaultFlags)?);
                }
            }
            b'P' => {
                let it = CWGSProteinIterator::new_row(&self.m_WGSDb, blob_id.m_RowId)?;
                if it.is_valid() {
                    state = s_gb_state_to_om(it.get_gb_state_of_type(eGBStateAll)?);
                    if state & fState_withdrawn == 0 {
                        entry = Some(it.get_seq_entry(fDefaultFlags)?);
                    }
                }
            }
            _ => {
                let it = self.get_contig_iterator(blob_id.m_RowId, blob_id.m_Version)?;
                if it.is_valid() {
                    state = s_gb_state_to_om(it.get_gb_state_of_type(eGBStateAll)?);
                    if state & fState_withdrawn == 0 {
                        let mut flags = fDefaultFlags;
                        for (param, flag) in [("SPLIT_QUALITY_GRAPH", fSplitQualityGraph), ("SPLIT_SEQUENCE", fSplitSeqData), ("SPLIT_FEATURES", fSplitFeatures)] {
                            if !get_param_bool(kLoader, param, "", true)? {
                                flags &= !flag;
                            }
                        }
                        split = it.get_split_info_and_version(flags)?;
                        if split.0.is_none() {
                            entry = Some(it.get_seq_entry(flags)?);
                        }
                    }
                }
            }
        }
        if entry.is_none() && split.0.is_none() {
            state |= fState_no_data;
        }
        if state != 0 {
            tse.set_blob_state(state);
        }
        if let (Some(split_info), split_version) = split {
            tse.get_split_info()?.set_split_version(split_version);
            CSplitParser::attach(tse, split_info)?;
        } else if let Some(entry) = entry {
            tse.set_seq_entry(Arc::new(entry))?;
        }
        Ok(())
    }

    /// `LoadChunk`
    fn load_chunk(&self, blob_id: &CWGSBlobId, chunk_info: &CTSE_Chunk_Info) -> R<()> {
        if blob_id.m_SeqType == 0 {
            let it = self.get_contig_iterator(blob_id.m_RowId, blob_id.m_Version)?;
            let chunk = it.get_chunk_for_version(chunk_info.get_chunk_id(), chunk_info.get_split_info().get_split_version())?;
            CSplitParser::load(chunk_info, chunk)?;
            chunk_info.set_loaded()?;
        }
        Ok(())
    }
}

/// The resolver with the thread that updates it
type TResolver = (Arc<dyn CWGSResolver>, CIndexUpdateThread);

pub(super) struct CWGSDataLoader_Impl {
    m_Mgr: CVDBMgr,
    m_WGSVolPath: string,
    m_RetryCount: u32,
    m_FixedFiles: BTreeMap<string, Arc<SWGSFileInfoSlot>>,
    m_FoundFiles: CVDBCacheWithExpiration<CWGSFileInfo>,
    m_AddWGSMasterDescr: bool,
    m_ResolveGIs: bool,
    m_ResolveProtAccs: bool,
    /// None before it was made
    m_Resolver: Mutex<Option<Option<TResolver>>>,
}

impl CWGSDataLoader_Impl {
    pub(super) fn new(params: &SLoaderParams) -> R<Self> {
        let gc_size = s_get_unsigned_param("GC_SIZE", 100)? as usize;
        let mut r = CWGSDataLoader_Impl {
            m_Mgr: CVDBMgr::new()?,
            m_WGSVolPath: params.m_WGSVolPath.clone(),
            m_RetryCount: s_get_unsigned_param("RETRY_COUNT", 3)?,
            m_FixedFiles: BTreeMap::new(),
            m_FoundFiles: CVDBCacheWithExpiration::new(params.m_WGSFiles.len().max(gc_size), s_get_unsigned_param("FILE_REOPEN_TIME", 60 * 60)?, s_get_unsigned_param("FILE_RECHECK_TIME", 5 * 60)?)?,
            m_AddWGSMasterDescr: get_param_bool(kLoader, "MASTER_DESCR", "", true)?,
            m_ResolveGIs: get_param_bool(kLoader, "RESOLVE_GIS", "", true)?,
            m_ResolveProtAccs: get_param_bool(kLoader, "RESOLVE_PROT_ACCS", "", true)?,
            m_Resolver: Mutex::new(None),
        };
        if r.m_WGSVolPath.is_empty() && params.m_WGSFiles.is_empty() {
            r.m_WGSVolPath = g_get_config_string(kLoader, "VOL_PATH", "", "");
        }
        for it in &params.m_WGSFiles {
            let info_slot = r.m_FoundFiles.get_slot(it);
            let info = r.call_with_retry("OpenWGSFile", || r.open_wgs_file(&mut info_slot.lock(), it))?;
            if r.m_FixedFiles.contains_key(&info.m_WGSPrefix) {
                NCBI_THROW!(CSraException, eOtherError, STR!("Duplicated fixed WGS prefix: ", info.m_WGSPrefix));
            }
            r.m_FixedFiles.insert(info.m_WGSPrefix.clone(), info_slot);
        }
        Ok(r)
    }

    /// `CallWithRetry`
    fn call_with_retry<T>(&self, name: &str, mut call: impl FnMut() -> R<T>) -> R<T> {
        for t in 1..self.m_RetryCount {
            match call() {
                Ok(r) => return Ok(r),
                Err(exc) if exc.is_a("CBlobStateException") => return Err(exc),
                Err(exc) => {
                    let msg = STR!("CWGSDataLoader::", name, "() try ", t.to_string(), " exception: ");
                    log_post_exception_x(0, 0, eDiag_Warning, &msg, &exc);
                }
            }
            if t >= 2 {
                log_post(eDiag_Warning, b"CWGSDataLoader: waiting 1s before retry");
                std::thread::sleep(Duration::from_secs(1));
            }
        }
        call()
    }

    /// `OpenWGSFileOnce`
    fn open_wgs_file(&self, info_slot: &mut SSlot<CWGSFileInfo>, prefix: &string) -> R<Arc<CWGSFileInfo>> {
        let path = CWGSDb_Impl::normalize_path_or_accession(prefix, &self.m_WGSVolPath)?;
        info_slot.update_expiration(&self.m_FoundFiles, &path);
        let info = CWGSFileInfo::new(self, prefix)?;
        info_slot.set_object(info.clone());
        Ok(info)
    }

    /// `GetResolver`
    fn get_resolver(&self) -> R<Arc<dyn CWGSResolver>> {
        let mut guard = self.m_Resolver.lock().unwrap_or_else(|e| e.into_inner());
        if guard.is_none() {
            let mut resolver = create_resolver(&self.m_Mgr)?;
            if resolver.is_none() {
                resolver = CWGSResolver_DL::create_resolver()?;
            }
            let delay = s_get_unsigned_param("INDEX_UPDATE_TIME", 600)?;
            *guard = Some(resolver.map(|resolver| (resolver.clone(), CIndexUpdateThread::new(delay, resolver))));
        }
        match &*guard {
            Some(Some((resolver, _))) => Ok(resolver.clone()),
            _ => NCBI_THROW!(CSraException, eNotFoundDb, "CWGSDataLoader: no index of WGS projects"),
        }
    }

    /// `GetWGSFile`
    fn get_wgs_file(&self, prefix: &string) -> R<Option<Arc<CWGSFileInfo>>> {
        let info_slot = if self.m_FixedFiles.is_empty() {
            self.m_FoundFiles.get_slot(prefix)
        } else {
            // no dynamic WGS accessions
            match self.m_FixedFiles.get(prefix) {
                Some(slot) => slot.clone(),
                None => return Ok(None),
            }
        };
        let Some(info) = self.x_get_file_info(&info_slot, prefix)? else { return Ok(None) };
        // replaced projects may be left to GenBank
        Ok(if info.m_WGSDb.is_replaced() && !get_param_bool(kLoader, "KEEP_REPLACED", "", true)? { None } else { Some(info) })
    }

    fn x_get_file_info(&self, info_slot: &SWGSFileInfoSlot, prefix: &string) -> R<Option<Arc<CWGSFileInfo>>> {
        // delete stale file info after releasing mutex
        let mut _delete_info = None;
        let mut guard = info_slot.lock();
        if let Some(info) = guard.get_object() {
            if !guard.is_expired(&self.m_FoundFiles, prefix) {
                return Ok(Some(info));
            }
            _delete_info = guard.take_object();
        }
        match self.open_wgs_file(&mut guard, prefix) {
            // no such WGS table
            Err(exc) if [CSraException::eNotFoundDb, CSraException::eProtectedDb].iter().any(|code| exc.is("CSraException", *code)) => Ok(None),
            // problem in VDB or WGS reader
            info => Ok(Some(info?)),
        }
    }

    /// The place in one of the files that were given
    fn x_find_in_fixed_files(&self, find: impl Fn(&Arc<CWGSFileInfo>) -> R<Option<SAccFileInfo>>) -> R<Option<SAccFileInfo>> {
        for (prefix, slot) in &self.m_FixedFiles {
            let Some(file) = self.x_get_file_info(slot, prefix)? else {
                NCBI_THROW!(CSraException, eNotFoundDb, STR!("Cannot open VDB: ", prefix))
            };
            if let Some(ret) = find(&file)? {
                return Ok(Some(ret));
            }
        }
        Ok(None)
    }

    /// The place in one of the projects that the resolver found
    fn x_find_in_prefixes(&self, prefixes: &TWGSPrefixes, find: impl Fn(&Arc<CWGSFileInfo>) -> R<Option<SAccFileInfo>>) -> R<Option<SAccFileInfo>> {
        for it in prefixes {
            if let Some(file) = self.get_wgs_file(it)?
                && let Some(ret) = find(&file)?
            {
                return Ok(Some(ret));
            }
        }
        Ok(None)
    }

    /// `GetFileInfoByGi`
    fn get_file_info_by_gi(&self, gi: TGi) -> R<Option<SAccFileInfo>> {
        if !self.m_FixedFiles.is_empty() {
            return self.x_find_in_fixed_files(|file| file.find_gi(gi));
        }
        let prefixes = self.get_resolver()?.get_prefixes_gi(gi)?;
        self.x_find_in_prefixes(&prefixes, |file| file.find_gi(gi))
    }

    /// `GetFileInfoByProtAcc`
    fn get_file_info_by_prot_acc(&self, text_id: &CTextseq_id, acc: &string) -> R<Option<SAccFileInfo>> {
        if !self.m_FixedFiles.is_empty() {
            return self.x_find_in_fixed_files(|file| file.find_prot_acc(text_id));
        }
        let prefixes = self.get_resolver()?.get_prefixes_acc(acc)?;
        self.x_find_in_prefixes(&prefixes, |file| file.find_prot_acc(text_id))
    }

    /// `GetFileInfoByAcc`
    fn get_file_info_by_acc(&self, text_id: &CTextseq_id, acc: &string) -> R<Option<SAccFileInfo>> {
        let type_ = CSeq_id::identify_accession(acc, CSeq_id::fParse_RawText);
        match type_ & CSeq_id::eAcc_division_mask {
            // accepted accession
            CSeq_id::eAcc_wgs | CSeq_id::eAcc_wgs_intermed | CSeq_id::eAcc_tsa | CSeq_id::eAcc_targeted => {}
            // some EMBL WGS accession aren't identified as WGS, so we'll try lookup anyway
            CSeq_id::eAcc_other if type_ == CSeq_id::eAcc_embl_prot || (type_ == CSeq_id::eAcc_gb_prot && acc.len() == 10) => {}
            // rejected accession
            _ => return Ok(None),
        }
        // WGS accession: AAAA010123456, AAAA01S0123456 or AAAA01P0123456; or WGS protein accession: AAA12345, AAA1234567
        if type_ & CSeq_id::fAcc_prot != 0 && acc.len() <= kMaxWGSProteinAccLen {
            return if self.m_ResolveProtAccs { self.get_file_info_by_prot_acc(text_id, acc) } else { Ok(None) };
        }
        if acc.len() <= kMinWGSPrefixLetters + kWGSPrefixDigits {
            return Ok(None);
        }
        let prefix_letters = acc.iter().take(kMaxWGSPrefixLetters).take_while(|c| c.is_ascii_alphabetic()).count();
        let prefix_len = prefix_letters + kWGSPrefixDigits;
        if prefix_letters < kMinWGSPrefixLetters || !acc.get(prefix_letters..prefix_len).is_some_and(|x| x.iter().all(u8::is_ascii_digit)) {
            return Ok(None);
        }
        let mut row_pos = prefix_len;
        let mut seq_type = 0;
        if let Some(c @ (b'S' | b'P')) = acc.get(row_pos) {
            seq_type = *c;
            row_pos += 1;
        }
        let row_id = std::str::from_utf8(&acc[row_pos..]).ok().and_then(|x| x.parse::<u64>().ok()).unwrap_or(0) as TVDBRowId;
        if row_id == 0 {
            return Ok(None);
        }
        let Some(file) = self.get_wgs_file(&acc[..prefix_len].to_ascii_uppercase())? else { return Ok(None) };
        if file.m_WGSDb.get_id_row_digits() as usize != acc.len() - row_pos {
            return Ok(None);
        }
        let mut ret = SAccFileInfo { file, row_id, seq_type, version: -1 };
        Ok(ret.validate_acc(text_id)?.then_some(ret))
    }

    /// `GetFileInfoByGeneral`
    fn get_file_info_by_general(&self, dbtag: &CDbtag) -> R<Option<SAccFileInfo>> {
        // WGS:AAAA, WGS:AAAA01 or WGS:AAAAAA, WGS:AAAAAA01
        if ![8, 10, 12].contains(&dbtag.db.len()) {
            return Ok(None);
        }
        let is_tsa = match dbtag.db[..4].to_ascii_uppercase().as_slice() {
            b"WGS:" => false,
            b"TSA:" => true,
            _ => return Ok(None),
        };
        // remove "WGS:" or "TSA:"
        let mut wgs_acc = dbtag.db[4..].to_ascii_uppercase();
        if wgs_acc.last().is_some_and(u8::is_ascii_alphabetic) {
            // add default version digits
            wgs_acc.extend_from_slice(b"01");
        }
        let Some(file) = self.get_wgs_file(&wgs_acc)? else { return Ok(None) };
        let wgs_db = &file.m_WGSDb;
        if wgs_db.is_tsa() != is_tsa {
            // TSA or WGS type must match
            return Ok(None);
        }
        let tag = match &dbtag.tag {
            CObject_id::e_Str(str) => str.to_ascii_uppercase(),
            CObject_id::e_Id(id) => id.to_string().into_bytes(),
            CObject_id::e_not_set => NCBI_THROW!(CSraException, eInvalidArg, "CWGSDataLoader: a general id without a tag"),
        };
        let mut seq_type = 0;
        let mut row_id = wgs_db.get_contig_name_row_id(&tag)?;
        if row_id == 0 {
            seq_type = b'S';
            row_id = wgs_db.get_scaffold_name_row_id(&tag)?;
        }
        if row_id == 0 {
            seq_type = b'P';
            row_id = wgs_db.get_protein_name_row_id(&tag)?;
        }
        Ok((row_id != 0).then(|| SAccFileInfo { file: file.clone(), row_id, seq_type, version: -1 }))
    }

    /// `GetFileInfo(idh)`
    fn get_file_info(&self, idh: &CSeq_id_Handle) -> R<Option<SAccFileInfo>> {
        match idh.get_seq_id() {
            CSeq_id::e_Gi(gi) if self.m_ResolveGIs => self.get_file_info_by_gi(*gi),
            CSeq_id::e_General(dbtag) => self.get_file_info_by_general(dbtag),
            // the other kinds have no accession
            id => match id.get_textseq_id() {
                Some(text_id) => text_id.accession.as_ref().map_or(Ok(None), |acc| self.get_file_info_by_acc(text_id, acc)),
                None => Ok(None),
            },
        }
    }

    /// `GetFileInfo(blob_id)`
    fn get_blob_file_info(&self, blob_id: &CWGSBlobId) -> R<Arc<CWGSFileInfo>> {
        match self.get_wgs_file(&blob_id.m_WGSPrefix)? {
            Some(file) => Ok(file),
            None => NCBI_THROW!(CSraException, eNotFoundDb, STR!("Cannot open VDB: ", blob_id.m_WGSPrefix)),
        }
    }

    /// `GetBlobId`
    fn get_blob_id(&self, idh: &CSeq_id_Handle) -> R<Option<TBlobId>> {
        self.call_with_retry("GetBlobId", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(None) };
            Ok(Some(info.get_root_file_info()?.unwrap_or(info).get_blob_id()))
        })
    }

    /// `GetBlobById`
    fn get_blob_by_id(&self, data_source: &CDataSource, blob_id: &TBlobId) -> R<Arc<CTSE_Info>> {
        self.call_with_retry("GetBlobById", || {
            let mut load_lock: CTSE_LoadLock = data_source.get_tse_load_lock(blob_id)?;
            if !load_lock.is_loaded() {
                let wgs_id = s_get_blob_id(blob_id);
                self.get_blob_file_info(wgs_id)?.load_blob(wgs_id, load_lock.get_tse_info())?;
                load_lock.set_loaded();
            }
            Ok(load_lock.get_tse_info().clone())
        })
    }

    /// `GetRecords` with a choice that needs the sequence
    pub(super) fn get_records(&self, data_source: &CDataSource, idh: &CSeq_id_Handle) -> R<Vec<Arc<CTSE_Info>>> {
        self.call_with_retry("GetRecords", || {
            let Some(blob_id) = self.get_blob_id(idh)? else { return Ok(vec![]) };
            let lock = self.get_blob_by_id(data_source, &blob_id)?;
            if lock.get_blob_state() & fState_no_data != 0 && lock.get_blob_state() != fState_no_data {
                NCBI_THROW!(CBlobStateException, eBlobStateError, STR!("blob state error for ", idh.get_seq_id().as_fasta_string()));
            }
            Ok(vec![lock])
        })
    }

    /// `GetChunk`
    pub(super) fn get_chunk(&self, chunk_info: &CTSE_Chunk_Info) -> R<()> {
        let blob_id = s_get_blob_id(chunk_info.get_split_info().get_tse_info().get_blob_id().expect("an entry of this loader"));
        self.call_with_retry("GetChunk", || self.get_blob_file_info(blob_id)?.load_chunk(blob_id, chunk_info))
    }

    pub(super) fn get_ids(&self, idh: &CSeq_id_Handle) -> R<Vec<CSeq_id>> {
        self.call_with_retry("GetIds", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(vec![]) };
            match info.seq_type {
                b'S' => info.get_scaffold_iterator()?.get_ids(fDefaultFlags),
                b'P' => info.get_protein_iterator()?.get_ids(fDefaultFlags),
                _ => info.get_contig_iterator()?.get_ids(fDefaultFlags),
            }
        })
    }

    pub(super) fn get_acc_ver(&self, idh: &CSeq_id_Handle) -> R<SAccVerFound> {
        self.call_with_retry("GetAccVer", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(SAccVerFound::default()) };
            let mut acc_ver = None;
            match info.seq_type {
                b'S' => {
                    let it = info.get_scaffold_iterator()?;
                    if it.is_valid() {
                        acc_ver = it.get_acc_seq_id()?;
                    }
                }
                b'P' => {
                    let it = info.get_protein_iterator()?;
                    if it.is_valid() {
                        acc_ver = it.get_acc_seq_id()?;
                    }
                }
                _ => {
                    let it = info.get_contig_iterator()?;
                    if it.is_valid() {
                        acc_ver = it.get_acc_seq_id()?;
                    }
                }
            }
            Ok(SAccVerFound { sequence_found: true, acc_ver })
        })
    }

    pub(super) fn get_gi(&self, idh: &CSeq_id_Handle) -> R<SGiFound> {
        self.call_with_retry("GetGi", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(SGiFound::default()) };
            let mut ret = SGiFound { sequence_found: true, ..Default::default() };
            if info.is_contig() {
                let it = info.get_contig_iterator()?;
                if it.is_valid() && it.has_gi()? {
                    ret.gi = it.get_gi()?;
                }
            } else if info.is_protein() {
                let it = info.get_protein_iterator()?;
                if it.is_valid() && it.has_gi()? {
                    ret.gi = it.get_gi()?;
                }
            }
            Ok(ret)
        })
    }

    pub(super) fn get_tax_id(&self, idh: &CSeq_id_Handle) -> R<TTaxId> {
        self.call_with_retry("GetTaxId", || {
            // sequence is unknown
            let Some(info) = self.get_file_info(idh)? else { return Ok(INVALID_TAX_ID) };
            if info.file.m_WGSDb.has_common_tax_id() {
                return Ok(info.file.m_WGSDb.get_common_tax_id());
            }
            if info.is_contig() {
                return info.get_contig_iterator()?.get_tax_id();
            }
            if info.is_protein() {
                if let Some(root) = info.get_root_file_info()?
                    && root.is_contig()
                {
                    return root.get_contig_iterator()?.get_tax_id();
                }
                return info.get_protein_iterator()?.get_tax_id();
            }
            // taxid is not defined
            Ok(0)
        })
    }

    pub(super) fn get_sequence_length(&self, idh: &CSeq_id_Handle) -> R<TSeqPos> {
        self.call_with_retry("GetSequenceLength", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(kInvalidSeqPos) };
            match info.seq_type {
                b'S' => {
                    let it = info.get_scaffold_iterator()?;
                    if it.is_valid() { it.get_seq_length() } else { Ok(kInvalidSeqPos) }
                }
                b'P' => {
                    let it = info.get_protein_iterator()?;
                    if it.is_valid() { it.get_seq_length() } else { Ok(kInvalidSeqPos) }
                }
                _ => {
                    let it = info.get_contig_iterator()?;
                    if it.is_valid() { it.get_seq_length() } else { Ok(kInvalidSeqPos) }
                }
            }
        })
    }

    pub(super) fn get_sequence_type(&self, idh: &CSeq_id_Handle) -> R<STypeFound> {
        self.call_with_retry("GetSequenceType", || {
            let Some(info) = self.get_file_info(idh)? else { return Ok(STypeFound::default()) };
            let db = &info.file.m_WGSDb;
            let type_ = match info.seq_type {
                b'S' => db.get_scaffold_mol_type(),
                b'P' => db.get_protein_mol_type(),
                _ => db.get_contig_mol_type(),
            };
            Ok(STypeFound { sequence_found: true, type_ })
        })
    }
}
