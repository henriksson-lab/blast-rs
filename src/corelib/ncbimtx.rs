//! corelib/ncbimtx: `CMutex`, which its owner may lock again. `CFastMutex` is `std::sync::Mutex`.
use std::cell::UnsafeCell;

pub struct CMutex {
    m: Box<UnsafeCell<libc::pthread_mutex_t>>,
}

unsafe impl Send for CMutex {}
unsafe impl Sync for CMutex {}

impl CMutex {
    pub fn new() -> Self {
        unsafe {
            let m = Box::new(UnsafeCell::new(std::mem::zeroed()));
            let mut attr: libc::pthread_mutexattr_t = std::mem::zeroed();
            libc::pthread_mutexattr_init(&mut attr);
            libc::pthread_mutexattr_settype(&mut attr, libc::PTHREAD_MUTEX_RECURSIVE);
            assert_eq!(libc::pthread_mutex_init(m.get(), &attr), 0);
            libc::pthread_mutexattr_destroy(&mut attr);
            CMutex { m }
        }
    }

    pub fn lock(&self) {
        let r = unsafe { libc::pthread_mutex_lock(self.m.get()) };
        debug_assert_eq!(r, 0);
    }

    /// The calling thread must hold the lock.
    pub unsafe fn unlock(&self) {
        let r = libc::pthread_mutex_unlock(self.m.get());
        debug_assert_eq!(r, 0);
    }
}

impl Drop for CMutex {
    fn drop(&mut self) {
        unsafe { libc::pthread_mutex_destroy(self.m.get()) };
    }
}

/// `CMutexGuard`
pub struct CMutexGuard<'a>(&'a CMutex);

impl<'a> CMutexGuard<'a> {
    pub fn new(mutex: &'a CMutex) -> Self {
        mutex.lock();
        CMutexGuard(mutex)
    }
}

impl Drop for CMutexGuard<'_> {
    fn drop(&mut self) {
        unsafe { self.0.unlock() };
    }
}
