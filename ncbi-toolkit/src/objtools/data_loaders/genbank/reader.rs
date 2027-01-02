//! objtools/data_loaders/genbank/reader: what loads data for the loader, with its connections, and an allocated connection.
//!
//! Left out: what no part of BLAST asks for (labels, hashes, the requests for many ids at once), saving what was loaded with a
//! writer (see `cache`), output for debugging, and data that isn't public (`SetIncludeHUP`).
use super::blob_id::*;
use super::processors::CProcessor_AnnotInfo;
use super::request_result::*;
use crate::STR;
use crate::corelib::ncbi_config::CConfig;
use crate::corelib::ncbidiag::{eDiag_Info, eDiag_Warning, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbimtx::{CMutex, CMutexGuard};
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::{INVALID_TAX_ID, TSeqPos};
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_info::CBioseq_Info;
use crate::objmgr::data_loader::STypeFound;
use crate::objmgr::objmgr_exception::CLoaderException;
use crate::objmgr::seq_map::kInvalidSeqPos;
use crate::objmgr::tse_info::{fState_no_data, fState_not_found};
use crate::util::incr_time::*;
use std::cell::Cell;
use std::collections::VecDeque;
use std::rc::Rc;
use std::sync::atomic::{AtomicI32, AtomicU32, Ordering::Relaxed};
use std::sync::{Condvar, Mutex, MutexGuard};
use std::thread::sleep;
use std::time::{Duration, Instant};

/// `NCBI_ERRCODE_X` of `Objtools_Reader`
const NCBI_ERRCODE_Objtools_Reader: i32 = 1410;

const DEFAULT_PREOPEN: bool = false;
const DEFAULT_RETRY_COUNT: i32 = 5;
const DEFAULT_WAIT_TIME_ERRORS: i32 = 2;

const s_WaitTimeParams: SAllParams = SAllParams {
    m_Initial: SParam { m_ParamName: "wait_time", m_ParamName2: None, m_DefaultValue: 1.0 },
    m_Maximal: SParam { m_ParamName: "wait_time_max", m_ParamName2: None, m_DefaultValue: 30.0 },
    m_Multiplier: SParam { m_ParamName: "wait_time_multiplier", m_ParamName2: None, m_DefaultValue: 1.5 },
    m_Increment: SParam { m_ParamName: "wait_time_increment", m_ParamName2: None, m_DefaultValue: 1.0 },
};

pub type TConn = u32;
pub type TChunkIds = Vec<TChunkId>;
pub type TBlobChunkIds = Vec<(CBlob_id, TChunkIds)>;

struct SConnSlot {
    m_Conn: TConn,
    m_LastUseTime: Option<Instant>,
    m_RetryDelay: f64,
}

/// The data of `CReader`
pub struct CReaderBase {
    m_MaxConnections: AtomicI32,
    m_PreopenConnection: bool,
    m_NextNewConnection: AtomicU32,
    m_FreeConnections: Mutex<VecDeque<SConnSlot>>,
    /// `CSemaphore`
    m_NumFreeConnections: (Mutex<usize>, Condvar),
    m_ConnectionsMutex: CMutex,
    m_MaximumRetryCount: i32,
    m_ConnectFailCount: AtomicI32,
    m_WaitTime: CIncreasingTime,
    m_NextConnectTime: Mutex<Option<Instant>>,
}

/// As `ostream` writes it
fn s_seconds(value: f64) -> string {
    NStr::double_to_string_posix(value, 6)
}

fn s_lock<T>(x: &Mutex<T>) -> MutexGuard<'_, T> {
    x.lock().unwrap_or_else(|e| e.into_inner())
}

impl CReaderBase {
    pub fn new() -> Self {
        CReaderBase {
            m_MaxConnections: AtomicI32::new(0),
            m_PreopenConnection: DEFAULT_PREOPEN,
            m_NextNewConnection: AtomicU32::new(0),
            m_FreeConnections: Mutex::default(),
            m_NumFreeConnections: Default::default(),
            m_ConnectionsMutex: CMutex::new(),
            m_MaximumRetryCount: 3,
            m_ConnectFailCount: AtomicI32::new(0),
            m_WaitTime: CIncreasingTime::new(&s_WaitTimeParams),
            m_NextConnectTime: Mutex::new(None),
        }
    }

    /// `InitParams`. Returns the number of connections for `set_maximum_connections`.
    pub fn init_params(&mut self, conf: CConfig, driver_name: &str, default_max_conn: i32) -> Result<i32, CException> {
        self.m_MaximumRetryCount = conf.get_int(driver_name, "retry", DEFAULT_RETRY_COUNT);
        self.m_PreopenConnection = conf.get_bool(driver_name, "preopen", DEFAULT_PREOPEN);
        // the original doesn't use this either
        conf.get_int(driver_name, "wait_time_errors", DEFAULT_WAIT_TIME_ERRORS);
        self.m_WaitTime.init(conf, &s_WaitTimeParams)?;
        let mut max_connections = conf.get_int(driver_name, "max_number_of_connections", -1);
        if max_connections == -1 {
            max_connections = conf.get_int(driver_name, "no_conn", default_max_conn);
        }
        Ok(if max_connections == 0 { default_max_conn } else { max_connections })
    }

    pub fn set_preopen_connection(&mut self, preopen: bool) {
        self.m_PreopenConnection = preopen;
    }

    pub fn get_retry_count(&self) -> i32 {
        self.m_MaximumRetryCount
    }

    fn x_release_slot(&self, slot: SConnSlot, front: bool) {
        let mut connections = s_lock(&self.m_FreeConnections);
        if front {
            connections.push_front(slot);
        } else {
            connections.push_back(slot);
        }
        drop(connections);
        *s_lock(&self.m_NumFreeConnections.0) += 1;
        self.m_NumFreeConnections.1.notify_one();
    }

    fn x_release_closed_connection(&self, conn: TConn) {
        let _guard = CMutexGuard::new(&self.m_ConnectionsMutex);
        self.x_release_slot(SConnSlot { m_Conn: conn, m_LastUseTime: None, m_RetryDelay: 0.0 }, false);
    }

    fn x_release_connection(&self, conn: TConn, retry_delay: f64) {
        let _guard = CMutexGuard::new(&self.m_ConnectionsMutex);
        self.x_release_slot(SConnSlot { m_Conn: conn, m_LastUseTime: Some(Instant::now()), m_RetryDelay: retry_delay }, true);
    }

    pub fn set_new_connection_delay_micro_sec(&self, micro_sec: u64) {
        let _guard = CMutexGuard::new(&self.m_ConnectionsMutex);
        *s_lock(&self.m_NextConnectTime) = Some(Instant::now() + Duration::from_micros(micro_sec));
    }

    pub fn wait_before_new_connection(&self) {
        let _guard = CMutexGuard::new(&self.m_ConnectionsMutex);
        let next_connect_time = *s_lock(&self.m_NextConnectTime);
        if let Some(next) = next_connect_time {
            let wait_seconds = next.saturating_duration_since(Instant::now()).as_secs_f64();
            if wait_seconds > 0.0 {
                log_post_x(NCBI_ERRCODE_Objtools_Reader, 6, eDiag_Warning, &STR!("CReader: waiting ", s_seconds(wait_seconds), "s before new connection"));
                sleep(Duration::from_secs_f64(wait_seconds));
            } else {
                *s_lock(&self.m_NextConnectTime) = None;
            }
        } else if self.m_ConnectFailCount.load(Relaxed) >= 2 {
            let wait_seconds = self.m_WaitTime.get_time(self.m_ConnectFailCount.load(Relaxed) - 2);
            if wait_seconds > 0.0 {
                log_post_x(NCBI_ERRCODE_Objtools_Reader, 7, eDiag_Warning, &STR!("CReader: waiting ", s_seconds(wait_seconds), "s before new connection"));
                sleep(Duration::from_secs_f64(wait_seconds));
            }
        }
    }

    pub fn x_report_disconnect(&self, reader: &str, server: &str, conn: TConn, failed: bool) {
        let msg = |text: &str| format!("{reader}({conn}): {server} GenBank connection {text}: reconnecting...");
        if failed {
            log_post_x(NCBI_ERRCODE_Objtools_Reader, 4, eDiag_Warning, msg("failed").as_bytes());
        } else {
            log_post_x(NCBI_ERRCODE_Objtools_Reader, 5, eDiag_Info, msg("too old").as_bytes());
        }
    }
}

impl Default for CReaderBase {
    fn default() -> Self {
        Self::new()
    }
}

/// What a function finds in the entries of a sequence: `value` gets the sequence
fn s_find_in_blobs<T>(
    result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, mask: TContentsMask, value: impl Fn(&CBioseq_Info) -> Result<T, CException>,
) -> Result<Option<T>, CException> {
    result.get_dispatcher().load_blobs_of_id(result, seq_id, mask, None)?;
    let blobs = CLoadLockBlobIds::new(result, seq_id);
    debug_assert!(blobs.is_loaded());
    for info in blobs.get_data().get() {
        if !info.matches(fBlobHasCore) {
            // skip this blob
            continue;
        }
        let mut blob = CLoadLockBlob::new(result, info.get_blob_id());
        debug_assert!(blob.is_loaded_blob());
        let lock = blob.get_tse()?;
        if let Some(info) = CBioseq_Info::find_matching(&lock, seq_id.get_seq_id())? {
            return Ok(Some(value(&info)?));
        }
    }
    Ok(None)
}

/// The functions of `CReader` that a derived class can also call when it has its own
impl CReaderBase {
    pub fn load_seq_id_gi(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        let lock = CLoadLockGi::new(result, seq_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        let ids_lock = CLoadLockSeqIds::new(result, seq_id);
        if !ids_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_seq_ids(result, seq_id)?;
            if !ids_lock.is_loaded() {
                return Ok(false);
            }
        }
        result.set_loaded_gi_from_seq_ids(seq_id, &ids_lock);
        Ok(true)
    }

    pub fn load_seq_id_acc_ver(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        let lock = CLoadLockAcc::new(result, seq_id);
        if lock.is_loaded() {
            return Ok(true);
        }
        let ids_lock = CLoadLockSeqIds::new(result, seq_id);
        if !ids_lock.is_loaded() {
            result.get_dispatcher().load_seq_id_seq_ids(result, seq_id)?;
            if !ids_lock.is_loaded() {
                return Ok(false);
            }
        }
        result.set_loaded_acc_from_seq_ids(seq_id, &ids_lock);
        Ok(true)
    }

    pub fn load_seq_id_tax_id(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        if CLoadLockTaxId::is_loaded_in(result, seq_id) {
            return Ok(true);
        }
        let taxid = s_find_in_blobs(result, seq_id, fBlobHasCore | fBlobHasDescr, |info| info.get_tax_id())?;
        CLoadLockTaxId::set_loaded_in(result, seq_id, taxid.unwrap_or(INVALID_TAX_ID));
        Ok(true)
    }

    pub fn load_sequence_length(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        if CLoadLockLength::is_loaded_in(result, seq_id) {
            return Ok(true);
        }
        let length: Option<TSeqPos> = s_find_in_blobs(result, seq_id, fBlobHasCore, |info| info.get_bioseq_length())?;
        CLoadLockLength::set_loaded_in(result, seq_id, length.unwrap_or(kInvalidSeqPos));
        Ok(true)
    }

    pub fn load_sequence_type(result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        if CLoadLockType::is_loaded_in(result, seq_id) {
            return Ok(true);
        }
        let type_ = s_find_in_blobs(result, seq_id, fBlobHasCore, |info| Ok(STypeFound { sequence_found: true, type_: info.bioseq().inst.mol }))?;
        CLoadLockType::set_loaded_in(result, seq_id, type_.unwrap_or_default());
        Ok(true)
    }
}

pub trait CReader: Send + Sync {
    fn base(&self) -> &CReaderBase;

    // these methods return true if they were able to call the service, and false if the reader can't load such data

    fn load_seq_id_blob_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, sel: Option<&SAnnotSelector>) -> Result<bool, CException>;
    fn load_seq_id_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException>;
    fn load_seq_id_gi(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        CReaderBase::load_seq_id_gi(result, seq_id)
    }
    fn load_seq_id_acc_ver(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        CReaderBase::load_seq_id_acc_ver(result, seq_id)
    }
    fn load_seq_id_tax_id(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        CReaderBase::load_seq_id_tax_id(result, seq_id)
    }
    fn load_sequence_length(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        CReaderBase::load_sequence_length(result, seq_id)
    }
    fn load_sequence_type(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle) -> Result<bool, CException> {
        CReaderBase::load_sequence_type(result, seq_id)
    }
    fn load_blob_state(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> Result<bool, CException>;
    fn load_blob_version(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> Result<bool, CException>;
    /// `LoadBlobs(result, seq_id, mask, sel)`
    fn load_blobs_of_id(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, mask: TContentsMask, sel: Option<&SAnnotSelector>) -> Result<bool, CException> {
        let ids = CLoadLockBlobIds::new(result, seq_id);
        if !ids.is_loaded() {
            if !self.load_seq_id_blob_ids(result, seq_id, sel)? && !ids.is_loaded() {
                return Ok(false);
            }
            if !ids.is_loaded() {
                return Ok(true);
            }
        }
        result.get_dispatcher().load_blobs(result, &ids, mask, sel)?;
        Ok(true)
    }

    /// `LoadBlobs(result, blobs, mask, sel)`
    fn load_blobs(&self, result: &CReaderRequestResult, blobs: &CLoadLockBlobIds, mask: TContentsMask, _sel: Option<&SAnnotSelector>) -> Result<bool, CException> {
        let mut loaded_count = 0;
        for info in blobs.get_data().get() {
            let blob_id = info.get_blob_id();
            if info.matches(mask) {
                let blob = CLoadLockBlob::new(result, blob_id);
                if blob.is_loaded_blob() {
                    continue;
                }

                // Only the cache has names of annotations without more about them.
                if info.get_annot_info().is_some() {
                    CProcessor_AnnotInfo::load_blob(result, info)?;
                    debug_assert!(blob.is_loaded_blob());
                    loaded_count += 1;
                    continue;
                }

                result.get_dispatcher().load_blob(result, blob_id, None)?;
                if blob.is_loaded_blob() {
                    loaded_count += 1;
                }
            }
        }
        Ok(loaded_count > 0)
    }
    fn load_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id) -> Result<bool, CException>;
    fn load_chunk(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_id: TChunkId) -> Result<bool, CException>;

    /// `LoadBlob(result, blob_info)`
    fn load_blob_info(&self, result: &CReaderRequestResult, blob_info: &CBlob_Info) -> Result<bool, CException> {
        let blob = CLoadLockBlob::new(result, blob_info.get_blob_id());
        if blob.is_loaded_blob() {
            return Ok(true);
        }
        if blob_info.get_annot_info().is_some() {
            CProcessor_AnnotInfo::load_blob(result, blob_info)?;
            return Ok(true);
        }
        self.load_blob(result, blob_info.get_blob_id())
    }

    fn load_chunks(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, chunk_ids: &[TChunkId]) -> Result<bool, CException> {
        let mut ret = false;
        for id in chunk_ids {
            ret |= self.load_chunk(result, blob_id, *id)?;
        }
        Ok(ret)
    }

    /// `LoadChunks(result, chunk_ids)`
    fn load_blob_chunks(&self, result: &CReaderRequestResult, chunk_ids: &TBlobChunkIds) -> Result<bool, CException> {
        let mut ret = false;
        for (blob_id, chunks) in chunk_ids {
            ret |= self.load_chunks(result, blob_id, chunks)?;
        }
        Ok(ret)
    }

    fn load_blob_set(&self, result: &CReaderRequestResult, seq_ids: &[CSeq_id_Handle]) -> Result<bool, CException> {
        let mut ret = false;
        for id in seq_ids {
            ret |= self.load_blobs_of_id(result, id, fBlobHasCore, None)?;
        }
        Ok(ret)
    }

    fn get_maximum_connections_limit(&self) -> i32 {
        1
    }

    fn get_retry_count(&self) -> i32 {
        self.base().get_retry_count()
    }

    fn may_be_skipped_on_errors(&self) -> bool {
        false
    }

    // allocate connection slot with key 'conn'
    fn x_add_connection_slot(&self, conn: TConn);
    /// disconnect and remove connection slot with key 'conn'
    fn x_remove_connection_slot(&self, conn: TConn);
    /// disconnect at connection slot with key 'conn'
    fn x_disconnect_at_slot(&self, conn: TConn, failed: bool);
    /// force connection at connection slot with key 'conn'
    fn x_connect_at_slot(&self, conn: TConn) -> Result<(), CException>;

    // the connections

    fn open_initial_connection(&self, force: bool) -> Result<(), CException> {
        if self.get_maximum_connections() > 0 && (force || self.base().m_PreopenConnection) {
            let mut attempt = 1;
            loop {
                let conn = self.x_alloc_connection(false)?;
                match self.open_connection(conn) {
                    Ok(()) => {
                        self.base().x_release_connection(conn, 0.0);
                        return Ok(());
                    }
                    Err(exc) => {
                        self.base().x_release_closed_connection(conn);
                        let is_loader = exc.is_a("CLoaderException");
                        if is_loader && exc.is("CLoaderException", CLoaderException::eNoConnection) {
                            // no connection can be opened
                            return Err(exc);
                        }
                        let msg = STR!("CReader: cannot open initial connection: ", exc.what());
                        log_post_x(NCBI_ERRCODE_Objtools_Reader, if is_loader { 1 } else { 2 }, eDiag_Warning, &msg);
                        if attempt >= self.get_retry_count() {
                            let msg = b"cannot open initial connection".to_vec();
                            return Err(exc.rethrow(file!(), line!(), "CLoaderException", CLoaderException::eNoConnection, "eNoConnection", msg));
                        }
                    }
                }
                attempt += 1;
            }
        }
        Ok(())
    }

    fn set_maximum_connections(&self, max: i32) {
        let max = max.min(self.get_maximum_connections_limit()).max(0);
        while self.get_maximum_connections() < max {
            self.x_add_connection();
        }
        // the original can also have less later
    }

    fn get_maximum_connections(&self) -> i32 {
        self.base().m_MaxConnections.load(Relaxed)
    }

    fn open_connection(&self, conn: TConn) -> Result<(), CException> {
        self.base().wait_before_new_connection();
        if let Err(e) = self.x_connect_at_slot(conn) {
            // ConnectFailed
            let _guard = CMutexGuard::new(&self.base().m_ConnectionsMutex);
            self.base().m_ConnectFailCount.fetch_add(1, Relaxed);
            return Err(e);
        }
        // ConnectSucceeds
        self.base().m_ConnectFailCount.store(0, Relaxed);
        Ok(())
    }

    fn x_add_connection(&self) {
        let base = self.base();
        let _guard = CMutexGuard::new(&base.m_ConnectionsMutex);
        let conn = base.m_NextNewConnection.fetch_add(1, Relaxed);
        self.x_add_connection_slot(conn);
        base.x_release_closed_connection(conn);
        base.m_MaxConnections.fetch_add(1, Relaxed);
    }

    /// `x_AllocConnection`; the one that wasn't used for the longest time if `oldest`
    fn x_alloc_connection(&self, oldest: bool) -> Result<TConn, CException> {
        if self.get_maximum_connections() <= 0 {
            crate::NCBI_THROW!(CLoaderException, eNoConnection, "connections limit is 0");
        }
        let base = self.base();
        {
            let (count, cond) = &base.m_NumFreeConnections;
            let mut count = s_lock(count);
            while *count == 0 {
                count = cond.wait(count).unwrap_or_else(|e| e.into_inner());
            }
            *count -= 1;
        }
        let _guard = CMutexGuard::new(&base.m_ConnectionsMutex);
        let slot = {
            let mut connections = s_lock(&base.m_FreeConnections);
            if oldest { connections.pop_back() } else { connections.pop_front() }.unwrap()
        };
        if let Some(last_use_time) = slot.m_LastUseTime {
            let age = last_use_time.elapsed().as_secs_f64();
            if age > 60.0 {
                // too old, disconnect
                self.x_disconnect_at_slot(slot.m_Conn, false);
            } else if age < slot.m_RetryDelay {
                let wait_seconds = slot.m_RetryDelay - age;
                log_post_x(NCBI_ERRCODE_Objtools_Reader, 8, eDiag_Warning, &STR!("CReader: waiting ", s_seconds(wait_seconds), "s before next command"));
                sleep(Duration::from_secs_f64(wait_seconds));
            }
        }
        Ok(slot.m_Conn)
    }

    fn x_abort_connection(&self, conn: TConn, failed: bool) {
        let _guard = CMutexGuard::new(&self.base().m_ConnectionsMutex);
        // The original makes a new slot if this fails, which it can't here.
        self.x_disconnect_at_slot(conn, failed);
        self.base().x_release_closed_connection(conn);
    }

    // `SetAndSave...`: the functions that do more than to set what is loaded

    fn set_and_save_no_blob(&self, result: &CReaderRequestResult, blob_id: &CBlob_id, blob_state: TBlobState) -> Result<(), CException> {
        result.set_no_blob(blob_id, blob_state | fState_not_found | fState_no_data)?;
        Ok(())
    }

    fn set_and_save_seq_id_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, seq_ids: CFixedSeq_ids) {
        if !seq_ids.is_found() {
            self.set_and_save_no_seq_id_blob_ids(result, seq_id, seq_ids.get_state());
        }
        CLoadLockSeqIds::set_loaded_in(result, seq_id, seq_ids);
    }

    fn set_and_save_no_seq_id_seq_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, state: i32) {
        self.set_and_save_seq_id_seq_ids(result, seq_id, CFixedSeq_ids::from_state(state | fState_not_found | fState_no_data));
    }

    fn set_and_save_no_seq_id_blob_ids(&self, result: &CReaderRequestResult, seq_id: &CSeq_id_Handle, state: TBlobState) {
        CLoadLockBlobIds::new(result, seq_id).set_no_blob_ids(state | fState_not_found | fState_no_data);
    }
}

/// The connection of a request. A later `CReaderAllocatedConnection` of the same request takes it from the one before.
pub(super) struct SAllocatedConnection {
    m_Conn: Cell<TConn>,
    /// Only compared
    m_Reader: *const (),
    m_IsOwned: Cell<bool>,
}

pub struct CReaderAllocatedConnection<'r> {
    m_Result: &'r CReaderRequestResult<'r>,
    m_Reader: &'r dyn CReader,
    m_Allocated: Rc<SAllocatedConnection>,
    m_Restart: Cell<bool>,
}

impl<'r> CReaderAllocatedConnection<'r> {
    pub fn new(result: &'r CReaderRequestResult<'r>, reader: &'r dyn CReader) -> Result<Self, CException> {
        let reader_ptr = std::ptr::from_ref(reader).cast();
        let previous = result.m_AllocatedConnection.borrow().clone();
        let conn = match previous {
            None => {
                let conn = reader.x_alloc_connection(false)?;
                result.clear_retry_delay();
                conn
            }
            Some(previous) => {
                if previous.m_Reader != reader_ptr {
                    crate::NCBI_THROW!(CLoaderException, eLoaderFailed, "Only one reader can allocate connection for a result");
                }
                // take ownership of the connection
                previous.m_IsOwned.set(false);
                previous.m_Conn.replace(0)
            }
        };
        let m_Allocated = Rc::new(SAllocatedConnection { m_Conn: Cell::new(conn), m_Reader: reader_ptr, m_IsOwned: Cell::new(true) });
        result.m_AllocatedConnection.replace(Some(m_Allocated.clone()));
        Ok(CReaderAllocatedConnection { m_Result: result, m_Reader: reader, m_Allocated, m_Restart: Cell::new(false) })
    }

    /// `operator TConn()`
    pub fn get(&self) -> TConn {
        self.m_Allocated.m_Conn.get()
    }

    pub fn restart(&self) {
        self.m_Restart.set(true);
    }

    /// Whether this still had the connection
    fn x_give_up(&self) -> bool {
        let is_owned = self.m_Allocated.m_IsOwned.replace(false);
        if is_owned {
            self.m_Result.m_AllocatedConnection.take();
        }
        is_owned
    }

    pub fn release(&self) {
        let retry_delay = self.m_Result.get_retry_delay();
        if self.x_give_up() {
            self.m_Reader.base().x_release_connection(self.get(), retry_delay.min(60.0));
        }
    }
}

impl Drop for CReaderAllocatedConnection<'_> {
    fn drop(&mut self) {
        if self.x_give_up() {
            self.m_Reader.x_abort_connection(self.get(), !self.m_Restart.get());
        }
    }
}
