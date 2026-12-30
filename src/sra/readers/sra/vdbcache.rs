//! sra/readers/sra/vdbcache: open files that are opened again after some time, or when the file has changed.
//!
//! Left out: changing the limits later.
use super::sraread::CSraException;
use super::vdbread::CVDBMgr;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbitime::{CDeadline, CTime};
use crate::corelib::string;
use crate::util::limited_size_map::limited_size_map;
use std::sync::{Arc, Mutex, MutexGuard};

/// `CExpirationInfo`
struct CExpirationInfo {
    m_ForceReopenDeadline: CDeadline,
    /// re-check deadline will be updated repeatedly
    m_RecheckDeadline: CDeadline,
    m_DereferencedPath: string,
    m_Timestamp: CTime,
}

impl CExpirationInfo {
    fn new<T>(cache: &CVDBCacheWithExpiration<T>, acc_or_path: &[u8]) -> Self {
        let (m_ForceReopenDeadline, m_RecheckDeadline) = (CDeadline::new(cache.m_ForceReopenSeconds), CDeadline::new(cache.m_RecheckSeconds));
        let m_DereferencedPath = Self::dereference_path(&cache.m_Mgr, acc_or_path);
        let m_Timestamp = Self::get_timestamp(&cache.m_Mgr, &m_DereferencedPath);
        CExpirationInfo { m_ForceReopenDeadline, m_RecheckDeadline, m_DereferencedPath, m_Timestamp }
    }

    fn dereference_path(mgr: &CVDBMgr, acc_or_path: &[u8]) -> string {
        match mgr.find_dereferenced_acc_path(acc_or_path) {
            // no such accession, or it is protected
            Err(exc) if exc.is("CSraException", CSraException::eNotFoundDb) || exc.is("CSraException", CSraException::eProtectedDb) => string::new(),
            Ok(path) if !path.is_empty() => path,
            // other errors are ignored
            _ => acc_or_path.to_vec(),
        }
    }

    fn get_timestamp(mgr: &CVDBMgr, path: &[u8]) -> CTime {
        if path.is_empty() { CTime::default() } else { mgr.get_timestamp(path).unwrap_or_default() }
    }

    fn is_expired<T>(&mut self, cache: &CVDBCacheWithExpiration<T>, acc_or_path: &[u8]) -> bool {
        if self.m_ForceReopenDeadline.is_expired() {
            return true;
        }
        if !self.m_RecheckDeadline.is_expired() {
            return false;
        }
        let new_path = Self::dereference_path(&cache.m_Mgr, acc_or_path);
        if new_path != self.m_DereferencedPath || Self::get_timestamp(&cache.m_Mgr, &new_path) != self.m_Timestamp {
            return true;
        }
        self.m_RecheckDeadline = CDeadline::new(cache.m_RecheckSeconds);
        false
    }
}

/// What `CSlot` keeps under its mutex
pub struct SSlot<T> {
    m_ExpirationInfo: Option<CExpirationInfo>,
    m_Object: Option<Arc<T>>,
}

impl<T> SSlot<T> {
    pub fn get_object(&self) -> Option<Arc<T>> {
        self.m_Object.clone()
    }

    pub fn set_object(&mut self, object: Arc<T>) {
        self.m_Object = Some(object);
    }

    /// `ResetObject`, and what was there
    pub fn take_object(&mut self) -> Option<Arc<T>> {
        self.m_Object.take()
    }

    pub fn is_expired(&mut self, cache: &CVDBCacheWithExpiration<T>, acc_or_path: &[u8]) -> bool {
        self.m_ExpirationInfo.as_mut().is_none_or(|info| info.is_expired(cache, acc_or_path))
    }

    pub fn update_expiration(&mut self, cache: &CVDBCacheWithExpiration<T>, acc_or_path: &[u8]) {
        self.m_ExpirationInfo = Some(CExpirationInfo::new(cache, acc_or_path));
    }
}

/// `CSlot`: a place for the object of an accession
pub struct CSlot<T>(Mutex<SSlot<T>>);

impl<T> CSlot<T> {
    pub fn lock(&self) -> MutexGuard<'_, SSlot<T>> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// `CVDBCacheWithExpiration`
pub struct CVDBCacheWithExpiration<T> {
    m_Mgr: CVDBMgr,
    m_CacheMap: Mutex<limited_size_map<string, Arc<CSlot<T>>>>,
    m_ForceReopenSeconds: u32,
    m_RecheckSeconds: u32,
}

impl<T> CVDBCacheWithExpiration<T> {
    pub fn new(size_limit: usize, force_reopen_seconds: u32, recheck_seconds: u32) -> Result<Self, CException> {
        Ok(CVDBCacheWithExpiration { m_Mgr: CVDBMgr::new()?, m_CacheMap: Mutex::new(limited_size_map::new(size_limit)), m_ForceReopenSeconds: force_reopen_seconds, m_RecheckSeconds: recheck_seconds })
    }

    pub fn get_slot(&self, acc_or_path: &string) -> Arc<CSlot<T>> {
        let mut map = self.m_CacheMap.lock().unwrap_or_else(|e| e.into_inner());
        map.get_or_insert_with(acc_or_path, || Arc::new(CSlot(Mutex::new(SSlot { m_ExpirationInfo: None, m_Object: None }))))
    }
}
