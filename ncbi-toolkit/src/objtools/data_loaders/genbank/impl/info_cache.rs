//! objtools/data_loaders/genbank/impl/info_cache: what was loaded already and until when it counts, with locks so that
//! only one thread loads a thing while others that want it wait.
//!
//! The virtual functions for the times of a requestor are its fields, as they don't change during a request. A cache's
//! mutex holds its index and queue, which the requestors that use infos share; `x_Check`, which does nothing outside of debug builds, is left out.
use crate::corelib::ncbimtx::CMutex;
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;
use std::sync::atomic::{AtomicU32, Ordering::*};
use std::sync::{Arc, Mutex, MutexGuard};

fn s_lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(|x| x.into_inner())
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EDoNotWait {
    eAllowWaiting,
    eDoNotWait,
}
pub use EDoNotWait::*;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EExpirationType {
    eExpire_normal,
    eExpire_fast,
}
pub use EExpirationType::*;

pub type TExpirationTime = u32;

/// Mutex for loading, with the requestor that has it
pub struct CLoadMutex {
    m_Mutex: CMutex,
    m_LoadingRequestor: Mutex<Option<Arc<SRequestor>>>,
}

impl CLoadMutex {
    fn is_loading(&self) -> bool {
        s_lock(&self.m_LoadingRequestor).is_some()
    }
}

pub struct CInfo_Base {
    m_ExpirationTime: AtomicU32,
    /// mutex for loading info; under the main mutex
    m_LoadMutex: Mutex<Option<Arc<CLoadMutex>>>,
}

impl CInfo_Base {
    fn new() -> Self {
        CInfo_Base { m_ExpirationTime: AtomicU32::new(0), m_LoadMutex: Mutex::new(None) }
    }

    fn is_loaded(&self, requestor: &SRequestor) -> bool {
        self.get_expiration_time() >= requestor.m_RequestTime
    }

    fn x_load_mutex(&self) -> Option<Arc<CLoadMutex>> {
        s_lock(&self.m_LoadMutex).clone()
    }

    pub fn get_expiration_time(&self) -> TExpirationTime {
        self.m_ExpirationTime.load(Acquire)
    }
}

/// One for each info that a requestor uses
pub struct CInfoRequestorLock {
    m_Requestor: Arc<SRequestor>,
    m_Info: Arc<CInfo_Base>,
    m_Mutex: RefCell<Option<Arc<CLoadMutex>>>,
}

impl CInfoRequestorLock {
    fn is_locked(&self) -> bool {
        self.m_Mutex.borrow().is_some()
    }

    fn is_loaded(&self) -> bool {
        self.m_Info.is_loaded(&self.m_Requestor)
    }

    fn set_loaded_for(&self, new_expiration_time: TExpirationTime) -> bool {
        let info = &self.m_Info;
        let changed = new_expiration_time > info.get_expiration_time();
        if changed {
            info.m_ExpirationTime.store(new_expiration_time, Release);
        }
        self.m_Requestor.m_Manager.release_load_lock(self);
        changed
    }
}

type TLoadMutexPool = Vec<Arc<CLoadMutex>>;

pub struct CInfoManager {
    /// `m_MainMutex`, with `m_LoadMutexPool`
    m_MainMutex: Mutex<TLoadMutexPool>,
    m_DeadlockMutex: Mutex<()>,
}

impl CInfoManager {
    pub fn new() -> Self {
        CInfoManager { m_MainMutex: Mutex::new(vec![]), m_DeadlockMutex: Mutex::new(()) }
    }

    fn get_main_mutex(&self) -> MutexGuard<'_, TLoadMutexPool> {
        s_lock(&self.m_MainMutex)
    }

    fn x_deadlock_mutex(&self) -> MutexGuard<'_, ()> {
        s_lock(&self.m_DeadlockMutex)
    }

    fn x_lock_info_mutex(&self, lock: &CInfoRequestorLock) {
        let mutex = lock.m_Info.x_load_mutex();
        if let Some(mutex) = &mutex {
            debug_assert!(!mutex.is_loading());
            mutex.m_Mutex.lock();
            *s_lock(&mutex.m_LoadingRequestor) = Some(lock.m_Requestor.clone());
        }
        *lock.m_Mutex.borrow_mut() = mutex;
    }

    fn x_unlock_info_mutex(&self, lock: &CInfoRequestorLock) {
        if let Some(mutex) = lock.m_Mutex.borrow_mut().take() {
            let requestor = s_lock(&mutex.m_LoadingRequestor).take();
            debug_assert!(requestor.is_some_and(|x| Arc::ptr_eq(&x, &lock.m_Requestor)));
            mutex.m_Mutex.unlock();
        }
    }

    fn x_assign_load_mutex(pool: &mut TLoadMutexPool) -> Arc<CLoadMutex> {
        pool.pop().unwrap_or_else(|| Arc::new(CLoadMutex { m_Mutex: CMutex::new(), m_LoadingRequestor: Mutex::new(None) }))
    }

    fn x_release_load_mutex(pool: &mut TLoadMutexPool, mutex: &mut Option<Arc<CLoadMutex>>) {
        if mutex.as_ref().is_some_and(|x| Arc::strong_count(x) == 1) {
            // last reference
            pool.extend(mutex.take());
        }
    }

    fn x_acquire_load_lock(&self, lock: &CInfoRequestorLock, do_not_wait: EDoNotWait) {
        if lock.is_locked() {
            return;
        }
        loop {
            let mut guard = self.get_main_mutex();
            if lock.is_loaded() {
                return;
            }
            let info = &lock.m_Info;
            if info.x_load_mutex().is_none() {
                *s_lock(&info.m_LoadMutex) = Some(Self::x_assign_load_mutex(&mut guard));
                self.x_lock_info_mutex(lock);
                return;
            }
            if do_not_wait == eDoNotWait || self.x_dead_lock(&lock.m_Requestor, info) {
                return;
            }
            if self.x_wait_for_other_loader(guard, lock) {
                return;
            }
        }
    }

    fn x_wait_for_other_loader(&self, guard: MutexGuard<TLoadMutexPool>, lock: &CInfoRequestorLock) -> bool {
        let info = &lock.m_Info;
        // keep mutex
        let mut mutex = info.x_load_mutex();
        let requestor = &lock.m_Requestor;
        // record which info we are waiting for
        {
            let _guard2 = self.x_deadlock_mutex();
            *s_lock(&requestor.m_WaitingForInfo) = Some(info.clone());
        }
        drop(guard);
        if let Some(mutex) = &mutex {
            mutex.m_Mutex.lock();
            mutex.m_Mutex.unlock();
        }
        let reset_waiting = || {
            let _guard2 = self.x_deadlock_mutex();
            *s_lock(&requestor.m_WaitingForInfo) = None;
        };
        if lock.is_loaded() {
            reset_waiting();
            return true;
        }
        let mut guard = self.get_main_mutex();
        reset_waiting();
        if mutex.as_ref().map(Arc::as_ptr) == info.x_load_mutex().as_ref().map(Arc::as_ptr) {
            // the mutex is still assigned to the info: if it isn't loading it was released without loading
            return mutex.is_some_and(|x| !x.is_loading());
        }
        // mutex was released from info, so we may be responsible for returning it into the pool
        Self::x_release_load_mutex(&mut guard, &mut mutex);
        false
    }

    /// Called with the main mutex locked
    fn x_dead_lock(&self, requestor: &Arc<SRequestor>, info: &Arc<CInfo_Base>) -> bool {
        let _guard = self.x_deadlock_mutex();
        let mut info = info.clone();
        loop {
            let Some(mutex) = info.x_load_mutex() else { return false };
            let Some(loading) = s_lock(&mutex.m_LoadingRequestor).clone() else { return false };
            if Arc::ptr_eq(&loading, requestor) {
                return true;
            }
            let Some(waiting_for) = s_lock(&loading.m_WaitingForInfo).clone() else { return false };
            info = waiting_for;
        }
    }

    fn x_release_load_lock(&self, pool: &mut TLoadMutexPool, lock: &CInfoRequestorLock) {
        if lock.is_locked() {
            self.x_unlock_info_mutex(lock);
            Self::x_release_load_mutex(pool, &mut s_lock(&lock.m_Info.m_LoadMutex));
        }
    }

    fn release_all_load_locks(&self, requestor: &CInfoRequestor) {
        let mut guard = self.get_main_mutex();
        for lock in requestor.m_LockMap.borrow().values() {
            self.x_release_load_lock(&mut guard, lock);
        }
    }

    fn release_load_lock(&self, lock: &CInfoRequestorLock) {
        let mut guard = self.get_main_mutex();
        self.x_release_load_lock(&mut guard, lock);
    }
}

impl Default for CInfoManager {
    fn default() -> Self {
        Self::new()
    }
}

/// The part of a requestor that its locks have as well
struct SRequestor {
    m_Manager: Arc<CInfoManager>,
    /// under the deadlock mutex
    m_WaitingForInfo: Mutex<Option<Arc<CInfo_Base>>>,
    m_RequestTime: TExpirationTime,
    /// `GetIdExpirationTimeout` for `eExpire_normal` and `eExpire_fast`
    m_ExpirationTimeout: [TExpirationTime; 2],
}

impl SRequestor {
    fn get_new_expiration_time(&self, type_: EExpirationType) -> TExpirationTime {
        self.m_RequestTime.wrapping_add(self.m_ExpirationTimeout[type_ as usize])
    }
}

pub struct CInfoRequestor {
    m_Shared: Arc<SRequestor>,
    /// By the address of the info, which the lock keeps
    m_LockMap: RefCell<HashMap<*const CInfo_Base, Rc<CInfoRequestorLock>>>,
    /// `m_CacheMap`: what tells a cache that this doesn't use an info any more
    m_ReleaseInfos: RefCell<Vec<Box<dyn FnOnce()>>>,
}

impl CInfoRequestor {
    pub fn new(manager: &Arc<CInfoManager>, request_time: TExpirationTime, expiration_timeout: [TExpirationTime; 2]) -> Self {
        CInfoRequestor {
            m_Shared: Arc::new(SRequestor {
                m_Manager: manager.clone(),
                m_WaitingForInfo: Mutex::new(None),
                m_RequestTime: request_time,
                m_ExpirationTimeout: expiration_timeout,
            }),
            m_LockMap: Default::default(),
            m_ReleaseInfos: Default::default(),
        }
    }

    pub fn get_request_time(&self) -> TExpirationTime {
        self.m_Shared.m_RequestTime
    }

    pub fn get_new_expiration_time(&self, type_: EExpirationType) -> TExpirationTime {
        self.m_Shared.get_new_expiration_time(type_)
    }

    pub fn release_all_load_locks(&self) {
        self.m_Shared.m_Manager.release_all_load_locks(self);
    }

    fn release_all_used_infos(&self) {
        for release in self.m_ReleaseInfos.take() {
            release();
        }
        self.m_LockMap.borrow_mut().clear();
    }
}

impl Drop for CInfoRequestor {
    fn drop(&mut self) {
        self.release_all_load_locks();
        self.release_all_used_infos();
    }
}

pub struct CInfo<K, D> {
    base: Arc<CInfo_Base>,
    m_Key: K,
    /// The original has one mutex for all data.
    m_Data: Mutex<D>,
    /// under the mutex of the cache, which is always locked first
    m_Use: Mutex<SInfoUse>,
}

#[derive(Default)]
struct SInfoUse {
    /// how many requestors use this info
    m_UseCounter: i32,
    /// pos in GC queue
    m_GCQueuePos: Option<u64>,
}

/// Not to be used after its requestor is gone
pub struct CInfoLock<K, D> {
    m_Lock: Rc<CInfoRequestorLock>,
    m_Info: Arc<CInfo<K, D>>,
}

impl<K, D> Clone for CInfoLock<K, D> {
    fn clone(&self) -> Self {
        CInfoLock { m_Lock: self.m_Lock.clone(), m_Info: self.m_Info.clone() }
    }
}

impl<K, D: Clone> CInfoLock<K, D> {
    pub fn is_locked(&self) -> bool {
        self.m_Lock.is_locked()
    }

    pub fn is_loaded(&self) -> bool {
        self.m_Lock.is_loaded()
    }

    pub fn get_expiration_time(&self) -> TExpirationTime {
        self.m_Info.base.get_expiration_time()
    }

    pub fn get_new_expiration_time(&self, type_: EExpirationType) -> TExpirationTime {
        self.m_Lock.m_Requestor.get_new_expiration_time(type_)
    }

    fn x_data(&self) -> MutexGuard<'_, D> {
        s_lock(&self.m_Info.m_Data)
    }

    pub fn get_data(&self) -> D {
        self.x_data().clone()
    }

    pub fn set_loaded(&self, data: D, type_: EExpirationType) -> bool {
        self.set_loaded_for(data, self.get_new_expiration_time(type_))
    }

    pub fn set_loaded_for(&self, data: D, expiration_time: TExpirationTime) -> bool {
        let mut guard = self.x_data();
        let changed = self.m_Lock.set_loaded_for(expiration_time);
        if changed {
            *guard = data;
        }
        changed
    }
}

struct SCacheData<K, D> {
    m_Index: BTreeMap<K, Arc<CInfo<K, D>>>,
    m_MaxGCQueueSize: usize,
    m_MinGCQueueSize: usize,
    /// By numbers that grow, so from the oldest
    m_GCQueue: BTreeMap<u64, Arc<CInfo<K, D>>>,
    m_NextGCQueuePos: u64,
}

impl<K: Ord, D> SCacheData<K, D> {
    fn x_forget_info(&mut self, info: &CInfo<K, D>) {
        self.m_Index.remove(&info.m_Key);
    }

    fn x_add_to_gc_queue(&mut self, info: &Arc<CInfo<K, D>>) {
        if self.m_MaxGCQueueSize == 0 {
            self.x_forget_info(info);
        } else {
            s_lock(&info.m_Use).m_GCQueuePos = Some(self.m_NextGCQueuePos);
            self.m_GCQueue.insert(self.m_NextGCQueuePos, info.clone());
            self.m_NextGCQueuePos += 1;
            if self.m_GCQueue.len() > self.m_MaxGCQueueSize {
                self.x_gc();
            }
        }
    }

    fn x_set_used(&mut self, info: &CInfo<K, D>) {
        let mut info_use = s_lock(&info.m_Use);
        info_use.m_UseCounter += 1;
        // x_RemoveFromGCQueue
        if info_use.m_UseCounter == 1
            && let Some(pos) = info_use.m_GCQueuePos.take()
        {
            self.m_GCQueue.remove(&pos);
        }
    }

    fn x_set_unused(&mut self, info: &Arc<CInfo<K, D>>) {
        let use_counter = {
            let mut info_use = s_lock(&info.m_Use);
            info_use.m_UseCounter -= 1;
            info_use.m_UseCounter
        };
        if use_counter == 0 {
            self.x_add_to_gc_queue(info);
        }
    }

    fn x_gc(&mut self) {
        while self.m_GCQueue.len() > self.m_MinGCQueueSize {
            let Some((_, info)) = self.m_GCQueue.pop_first() else { break };
            s_lock(&info.m_Use).m_GCQueuePos = None;
            self.x_forget_info(&info);
        }
    }
}

pub struct CInfoCache<K, D> {
    m_CacheMutex: Arc<Mutex<SCacheData<K, D>>>,
}

impl<K: Ord + Clone + 'static, D: Clone + Default + 'static> CInfoCache<K, D> {
    pub fn new(max_size: usize) -> Self {
        CInfoCache {
            m_CacheMutex: Arc::new(Mutex::new(SCacheData {
                m_Index: BTreeMap::new(),
                m_MaxGCQueueSize: max_size,
                m_MinGCQueueSize: (max_size as f64 * 0.9) as usize,
                m_GCQueue: BTreeMap::new(),
                m_NextGCQueuePos: 0,
            })),
        }
    }

    fn x_guard(&self) -> MutexGuard<'_, SCacheData<K, D>> {
        s_lock(&self.m_CacheMutex)
    }

    fn x_get_slot(guard: &mut SCacheData<K, D>, key: &K) -> Arc<CInfo<K, D>> {
        guard.m_Index.entry(key.clone()).or_insert_with(|| Arc::new(CInfo { base: Arc::new(CInfo_Base::new()), m_Key: key.clone(), m_Data: Mutex::default(), m_Use: Mutex::default() })).clone()
    }

    /// `x_SetInfo`, `CInfoRequestor::x_GetLock`
    fn x_set_info(&self, guard: &mut SCacheData<K, D>, requestor: &CInfoRequestor, info: Arc<CInfo<K, D>>) -> CInfoLock<K, D> {
        let mut lock_map = requestor.m_LockMap.borrow_mut();
        let lock = lock_map.entry(Arc::as_ptr(&info.base)).or_insert_with(|| {
            guard.x_set_used(&info);
            let (cache, used) = (self.m_CacheMutex.clone(), info.clone());
            requestor.m_ReleaseInfos.borrow_mut().push(Box::new(move || s_lock(&cache).x_set_unused(&used)));
            Rc::new(CInfoRequestorLock { m_Requestor: requestor.m_Shared.clone(), m_Info: info.base.clone(), m_Mutex: RefCell::new(None) })
        });
        CInfoLock { m_Lock: lock.clone(), m_Info: info }
    }

    pub fn is_loaded(&self, requestor: &CInfoRequestor, key: &K) -> bool {
        self.x_guard().m_Index.get(key).is_some_and(|x| x.base.is_loaded(&requestor.m_Shared))
    }

    /// Whether the info isn't loaded yet; it will be loaded by this requestor then
    pub fn mark_loading(&self, requestor: &CInfoRequestor, key: &K) -> bool {
        !self.get_load_lock(requestor, key, eAllowWaiting).is_loaded()
    }

    pub fn get_load_lock(&self, requestor: &CInfoRequestor, key: &K, do_not_wait: EDoNotWait) -> CInfoLock<K, D> {
        let lock = {
            let mut guard = self.x_guard();
            let slot = Self::x_get_slot(&mut guard, key);
            self.x_set_info(&mut guard, requestor, slot)
        };
        requestor.m_Shared.m_Manager.x_acquire_load_lock(&lock.m_Lock, do_not_wait);
        lock
    }

    pub fn set_loaded(&self, requestor: &CInfoRequestor, key: &K, value: D, type_: EExpirationType) -> bool {
        self.set_loaded_for(requestor, key, value, requestor.get_new_expiration_time(type_))
    }

    pub fn set_loaded_for(&self, requestor: &CInfoRequestor, key: &K, value: D, expiration_time: TExpirationTime) -> bool {
        let mut guard = self.x_guard();
        let slot = Self::x_get_slot(&mut guard, key);
        let lock = self.x_set_info(&mut guard, requestor, slot);
        lock.set_loaded_for(value, expiration_time)
    }

    pub fn get_loaded(&self, requestor: &CInfoRequestor, key: &K) -> Option<CInfoLock<K, D>> {
        let mut guard = self.x_guard();
        let info = guard.m_Index.get(key).filter(|x| x.base.is_loaded(&requestor.m_Shared)).cloned()?;
        Some(self.x_set_info(&mut guard, requestor, info))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn requestor(manager: &Arc<CInfoManager>, time: u32) -> CInfoRequestor {
        CInfoRequestor::new(manager, time, [100, 5])
    }

    #[test]
    fn expiration_and_queue() {
        let manager = Arc::new(CInfoManager::new());
        let cache: CInfoCache<i32, i32> = CInfoCache::new(10);
        let r = requestor(&manager, 1000);
        assert!(cache.mark_loading(&r, &1));
        assert!(cache.set_loaded(&r, &1, 11, eExpire_fast));
        assert!(!cache.set_loaded_for(&r, &1, 12, 1001));
        assert_eq!(cache.get_loaded(&r, &1).map(|x| x.get_data()), Some(11));
        drop(r);
        assert!(!cache.is_loaded(&requestor(&manager, 1006), &1));
        for i in 2..13 {
            let r = requestor(&manager, 1000);
            cache.set_loaded(&r, &i, i, eExpire_normal);
        }
        // 11 is more than 10, so all but 9 are removed; another one was added since
        let r = requestor(&manager, 1050);
        assert_eq!((1..13).filter(|i| cache.is_loaded(&r, i)).collect::<Vec<_>>(), (3..13).collect::<Vec<_>>());
        // size 0: kept while in use only
        let cache: CInfoCache<i32, i32> = CInfoCache::new(0);
        cache.set_loaded(&r, &1, 1, eExpire_normal);
        assert!(cache.is_loaded(&r, &1));
        drop(r);
        assert!(cache.x_guard().m_Index.is_empty());
    }

    #[test]
    fn threads_wait() {
        let manager = Arc::new(CInfoManager::new());
        let cache: CInfoCache<i32, i32> = CInfoCache::new(100);
        let loads = AtomicU32::new(0);
        std::thread::scope(|s| {
            for _ in 0..8 {
                s.spawn(|| {
                    for key in 0..200 {
                        let r = requestor(&manager, 1000);
                        let lock = cache.get_load_lock(&r, &key, eAllowWaiting);
                        if !lock.is_loaded() {
                            assert!(lock.is_locked());
                            loads.fetch_add(1, SeqCst);
                            std::thread::yield_now();
                            lock.set_loaded(key + 1, eExpire_normal);
                        }
                        assert_eq!(lock.get_data(), key + 1);
                    }
                });
            }
        });
        // an unlucky one may be forgotten and loaded again, as there is room for 100
        assert!(loads.load(SeqCst) >= 200);
        // two requestors that wait for each other: one gets no lock instead
        let (a, b) = (requestor(&manager, 5000), requestor(&manager, 5000));
        let la = cache.get_load_lock(&a, &1, eAllowWaiting);
        let lb = cache.get_load_lock(&b, &1, eDoNotWait);
        assert!(la.is_locked() && !lb.is_locked() && !lb.is_loaded());
        assert!(!cache.get_load_lock(&a, &1, eAllowWaiting).is_loaded());
    }
}
