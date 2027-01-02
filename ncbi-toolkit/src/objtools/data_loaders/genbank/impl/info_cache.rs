//! objtools/data_loaders/genbank/impl/info_cache: what was loaded already and until when it counts, with locks so that
//! only one thread loads a thing while others that want it wait.
//!
//! The virtual functions for the times of a requestor are its fields, as they don't change during a request. A cache's
//! mutex holds its index and queue; `x_Check`, which does nothing outside of debug builds, is left out.
use crate::corelib::ncbimtx::CMutex;
use std::cell::{Cell, RefCell, UnsafeCell};
use std::collections::{BTreeMap, HashMap};
use std::ptr::null;
use std::rc::Rc;
use std::sync::atomic::{AtomicPtr, AtomicU32, Ordering::*};
use std::sync::{Arc, Mutex, MutexGuard};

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
    m_LoadingRequestor: AtomicPtr<CInfoRequestor>,
}

impl CLoadMutex {
    fn is_loading(&self) -> bool {
        !self.m_LoadingRequestor.load(Acquire).is_null()
    }
}

pub struct CInfo_Base {
    /// how many requestors use this info; under the mutex of the cache
    m_UseCounter: Cell<i32>,
    m_ExpirationTime: AtomicU32,
    /// mutex for loading info; under the main mutex
    m_LoadMutex: UnsafeCell<Option<Arc<CLoadMutex>>>,
    /// pos in GC queue; under the mutex of the cache
    m_GCQueuePos: Cell<Option<u64>>,
}

impl CInfo_Base {
    fn new() -> Self {
        CInfo_Base { m_UseCounter: Cell::new(0), m_ExpirationTime: AtomicU32::new(0), m_LoadMutex: UnsafeCell::new(None), m_GCQueuePos: Cell::new(None) }
    }

    pub fn is_loaded(&self, requestor: &CInfoRequestor) -> bool {
        self.get_expiration_time() >= requestor.get_request_time()
    }

    pub fn get_expiration_time(&self) -> TExpirationTime {
        self.m_ExpirationTime.load(Acquire)
    }
}

/// One for each info that a requestor uses
pub struct CInfoRequestorLock {
    m_Requestor: *const CInfoRequestor,
    /// The use counter keeps it alive as long as the requestor.
    m_Info: *const CInfo_Base,
    m_Mutex: RefCell<Option<Arc<CLoadMutex>>>,
}

impl CInfoRequestorLock {
    fn get_info(&self) -> &CInfo_Base {
        unsafe { &*self.m_Info }
    }

    fn get_requestor(&self) -> &CInfoRequestor {
        unsafe { &*self.m_Requestor }
    }

    fn is_locked(&self) -> bool {
        self.m_Mutex.borrow().is_some()
    }

    fn is_loaded(&self) -> bool {
        self.get_info().is_loaded(self.get_requestor())
    }

    fn set_loaded_for(&self, new_expiration_time: TExpirationTime) -> bool {
        let info = self.get_info();
        let changed = new_expiration_time > info.get_expiration_time();
        if changed {
            info.m_ExpirationTime.store(new_expiration_time, Release);
        }
        self.get_requestor().get_manager().release_load_lock(self);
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
        self.m_MainMutex.lock().unwrap_or_else(|x| x.into_inner())
    }

    fn x_deadlock_mutex(&self) -> MutexGuard<'_, ()> {
        self.m_DeadlockMutex.lock().unwrap_or_else(|x| x.into_inner())
    }

    fn x_lock_info_mutex(&self, lock: &CInfoRequestorLock) {
        let mutex = unsafe { (*lock.get_info().m_LoadMutex.get()).clone() };
        if let Some(mutex) = &mutex {
            debug_assert!(!mutex.is_loading());
            mutex.m_Mutex.lock();
            mutex.m_LoadingRequestor.store(lock.m_Requestor as *mut _, Release);
        }
        *lock.m_Mutex.borrow_mut() = mutex;
    }

    fn x_unlock_info_mutex(&self, lock: &CInfoRequestorLock) {
        if let Some(mutex) = lock.m_Mutex.borrow_mut().take() {
            debug_assert!(std::ptr::eq(mutex.m_LoadingRequestor.load(Acquire), lock.m_Requestor));
            mutex.m_LoadingRequestor.store(std::ptr::null_mut(), Release);
            mutex.m_Mutex.unlock();
        }
    }

    fn x_assign_load_mutex(pool: &mut TLoadMutexPool) -> Arc<CLoadMutex> {
        pool.pop().unwrap_or_else(|| Arc::new(CLoadMutex { m_Mutex: CMutex::new(), m_LoadingRequestor: AtomicPtr::default() }))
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
            let info = lock.get_info();
            let load_mutex = unsafe { &mut *info.m_LoadMutex.get() };
            if load_mutex.is_none() {
                *load_mutex = Some(Self::x_assign_load_mutex(&mut guard));
                self.x_lock_info_mutex(lock);
                return;
            }
            if do_not_wait == eDoNotWait || self.x_dead_lock(lock.get_requestor(), info) {
                return;
            }
            if self.x_wait_for_other_loader(guard, lock) {
                return;
            }
        }
    }

    fn x_wait_for_other_loader(&self, guard: MutexGuard<TLoadMutexPool>, lock: &CInfoRequestorLock) -> bool {
        let info = lock.get_info();
        // keep mutex
        let mut mutex = unsafe { (*info.m_LoadMutex.get()).clone() };
        let requestor = lock.get_requestor();
        // record which info we are waiting for
        {
            let _guard2 = self.x_deadlock_mutex();
            unsafe { *requestor.m_WaitingForInfo.get() = info };
        }
        drop(guard);
        if let Some(mutex) = &mutex {
            mutex.m_Mutex.lock();
            mutex.m_Mutex.unlock();
        }
        let reset_waiting = || {
            let _guard2 = self.x_deadlock_mutex();
            unsafe { *requestor.m_WaitingForInfo.get() = null() };
        };
        if lock.is_loaded() {
            reset_waiting();
            return true;
        }
        let mut guard = self.get_main_mutex();
        reset_waiting();
        let info_mutex = unsafe { (*info.m_LoadMutex.get()).as_ref() };
        if mutex.as_ref().map(Arc::as_ptr) == info_mutex.map(Arc::as_ptr) {
            // the mutex is still assigned to the info: if it isn't loading it was released without loading
            return mutex.is_some_and(|x| !x.is_loading());
        }
        // mutex was released from info, so we may be responsible for returning it into the pool
        Self::x_release_load_mutex(&mut guard, &mut mutex);
        false
    }

    /// Called with the main mutex locked
    fn x_dead_lock(&self, requestor: &CInfoRequestor, info: &CInfo_Base) -> bool {
        let _guard = self.x_deadlock_mutex();
        let mut info_ptr: *const CInfo_Base = info;
        unsafe {
            loop {
                let Some(mutex) = &*(*info_ptr).m_LoadMutex.get() else { return false };
                let req = mutex.m_LoadingRequestor.load(Acquire) as *const CInfoRequestor;
                if req.is_null() {
                    return false;
                }
                if std::ptr::eq(req, requestor) {
                    return true;
                }
                info_ptr = *(*req).m_WaitingForInfo.get();
                if info_ptr.is_null() {
                    return false;
                }
            }
        }
    }

    fn x_release_load_lock(&self, pool: &mut TLoadMutexPool, lock: &CInfoRequestorLock) {
        if lock.is_locked() {
            self.x_unlock_info_mutex(lock);
            Self::x_release_load_mutex(pool, unsafe { &mut *lock.get_info().m_LoadMutex.get() });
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

/// `CInfoCache_Base`, for the release of infos of any type
trait IInfoCache {
    fn release_infos(&self, infos: &[*const CInfo_Base]);
}

/// Must stay where it is while it has locks.
pub struct CInfoRequestor {
    /// Lives longer, as do the caches.
    m_Manager: *const CInfoManager,
    m_LockMap: RefCell<HashMap<*const CInfo_Base, Rc<CInfoRequestorLock>>>,
    m_CacheMap: RefCell<HashMap<*const (), (*const dyn IInfoCache, Vec<*const CInfo_Base>)>>,
    /// under the deadlock mutex
    m_WaitingForInfo: UnsafeCell<*const CInfo_Base>,
    m_RequestTime: TExpirationTime,
    /// `GetIdExpirationTimeout` for `eExpire_normal` and `eExpire_fast`
    m_ExpirationTimeout: [TExpirationTime; 2],
}

impl CInfoRequestor {
    /// # Safety
    /// The manager and its caches must live longer than the requestor.
    pub unsafe fn new(manager: *const CInfoManager, request_time: TExpirationTime, expiration_timeout: [TExpirationTime; 2]) -> Self {
        CInfoRequestor {
            m_Manager: manager,
            m_LockMap: Default::default(),
            m_CacheMap: Default::default(),
            m_WaitingForInfo: UnsafeCell::new(null()),
            m_RequestTime: request_time,
            m_ExpirationTimeout: expiration_timeout,
        }
    }

    pub fn get_request_time(&self) -> TExpirationTime {
        self.m_RequestTime
    }

    pub fn get_new_expiration_time(&self, type_: EExpirationType) -> TExpirationTime {
        self.m_RequestTime.wrapping_add(self.m_ExpirationTimeout[type_ as usize])
    }

    fn get_manager(&self) -> &CInfoManager {
        unsafe { &*self.m_Manager }
    }

    pub fn release_all_load_locks(&self) {
        self.get_manager().release_all_load_locks(self);
    }

    fn release_all_used_infos(&self) {
        for (cache, infos) in std::mem::take(&mut *self.m_CacheMap.borrow_mut()).into_values() {
            unsafe { (*cache).release_infos(&infos) };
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

#[repr(C)]
pub struct CInfo<K, D> {
    base: CInfo_Base,
    m_Key: K,
    /// The original has one mutex for all data.
    m_Data: Mutex<D>,
}

unsafe impl<K: Send + Sync, D: Send> Send for CInfo<K, D> {}
unsafe impl<K: Send + Sync, D: Send> Sync for CInfo<K, D> {}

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
        self.m_Lock.get_requestor().get_new_expiration_time(type_)
    }

    fn x_data(&self) -> MutexGuard<'_, D> {
        self.m_Info.m_Data.lock().unwrap_or_else(|x| x.into_inner())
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
    fn x_remove_from_gc_queue(&mut self, info: &CInfo_Base) {
        if let Some(pos) = info.m_GCQueuePos.take() {
            self.m_GCQueue.remove(&pos);
        }
    }

    fn x_forget_info(&mut self, info: &CInfo<K, D>) {
        self.m_Index.remove(&info.m_Key);
    }

    fn x_add_to_gc_queue(&mut self, info: &Arc<CInfo<K, D>>) {
        if self.m_MaxGCQueueSize == 0 {
            self.x_forget_info(info);
        } else {
            info.base.m_GCQueuePos.set(Some(self.m_NextGCQueuePos));
            self.m_GCQueue.insert(self.m_NextGCQueuePos, info.clone());
            self.m_NextGCQueuePos += 1;
            if self.m_GCQueue.len() > self.m_MaxGCQueueSize {
                self.x_gc();
            }
        }
    }

    fn x_set_used(&mut self, info: &CInfo_Base) {
        info.m_UseCounter.set(info.m_UseCounter.get() + 1);
        if info.m_UseCounter.get() == 1 {
            self.x_remove_from_gc_queue(info);
        }
    }

    fn x_gc(&mut self) {
        while self.m_GCQueue.len() > self.m_MinGCQueueSize {
            let Some((_, info)) = self.m_GCQueue.pop_first() else { break };
            info.base.m_GCQueuePos.set(None);
            self.x_forget_info(&info);
        }
    }
}

pub struct CInfoCache<K, D> {
    m_CacheMutex: Mutex<SCacheData<K, D>>,
}

impl<K: Ord + Clone + 'static, D: Clone + Default + 'static> CInfoCache<K, D> {
    pub fn new(max_size: usize) -> Self {
        CInfoCache {
            m_CacheMutex: Mutex::new(SCacheData {
                m_Index: BTreeMap::new(),
                m_MaxGCQueueSize: max_size,
                m_MinGCQueueSize: (max_size as f64 * 0.9) as usize,
                m_GCQueue: BTreeMap::new(),
                m_NextGCQueuePos: 0,
            }),
        }
    }

    fn x_guard(&self) -> MutexGuard<'_, SCacheData<K, D>> {
        self.m_CacheMutex.lock().unwrap_or_else(|x| x.into_inner())
    }

    fn x_get_slot(guard: &mut SCacheData<K, D>, key: &K) -> Arc<CInfo<K, D>> {
        guard.m_Index.entry(key.clone()).or_insert_with(|| Arc::new(CInfo { base: CInfo_Base::new(), m_Key: key.clone(), m_Data: Mutex::default() })).clone()
    }

    /// `x_SetInfo`, `CInfoRequestor::x_GetLock`
    fn x_set_info(&self, guard: &mut SCacheData<K, D>, requestor: &CInfoRequestor, info: Arc<CInfo<K, D>>) -> CInfoLock<K, D> {
        let ptr: *const CInfo_Base = &info.base;
        let mut lock_map = requestor.m_LockMap.borrow_mut();
        let lock = lock_map.entry(ptr).or_insert_with(|| {
            guard.x_set_used(&info.base);
            let cache: *const Self = self;
            requestor.m_CacheMap.borrow_mut().entry(cache as *const ()).or_insert_with(|| (cache as *const dyn IInfoCache, vec![])).1.push(ptr);
            Rc::new(CInfoRequestorLock { m_Requestor: requestor, m_Info: ptr, m_Mutex: RefCell::new(None) })
        });
        CInfoLock { m_Lock: lock.clone(), m_Info: info }
    }

    pub fn is_loaded(&self, requestor: &CInfoRequestor, key: &K) -> bool {
        self.x_guard().m_Index.get(key).is_some_and(|x| x.base.is_loaded(requestor))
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
        requestor.get_manager().x_acquire_load_lock(&lock.m_Lock, do_not_wait);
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
        let info = guard.m_Index.get(key).filter(|x| x.base.is_loaded(requestor)).cloned()?;
        Some(self.x_set_info(&mut guard, requestor, info))
    }
}

impl<K: Ord + Clone + 'static, D: Clone + Default + 'static> IInfoCache for CInfoCache<K, D> {
    fn release_infos(&self, infos: &[*const CInfo_Base]) {
        let mut guard = self.x_guard();
        for &info in infos {
            // x_SetUnused
            let base = unsafe { &*info };
            base.m_UseCounter.set(base.m_UseCounter.get() - 1);
            if base.m_UseCounter.get() == 0 {
                // `CInfo` starts with its base
                let key = unsafe { (*(info as *const CInfo<K, D>)).m_Key.clone() };
                if let Some(info) = guard.m_Index.get(&key).cloned() {
                    guard.x_add_to_gc_queue(&info);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn requestor(manager: &CInfoManager, time: u32) -> Box<CInfoRequestor> {
        Box::new(unsafe { CInfoRequestor::new(manager, time, [100, 5]) })
    }

    #[test]
    fn expiration_and_queue() {
        let manager = CInfoManager::new();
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
        let manager = CInfoManager::new();
        let cache: CInfoCache<i32, i32> = CInfoCache::new(100);
        let loads = AtomicU32::new(0);
        struct SShared<'a>(&'a CInfoManager, &'a CInfoCache<i32, i32>, &'a AtomicU32);
        unsafe impl Sync for SShared<'_> {}
        let shared = SShared(&manager, &cache, &loads);
        std::thread::scope(|s| {
            for _ in 0..8 {
                s.spawn(|| {
                    let SShared(manager, cache, loads) = *&&shared;
                    for key in 0..200 {
                        let r = requestor(manager, 1000);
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
