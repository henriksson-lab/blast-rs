//! corelib/ncbimtx: `CMutex`, which its owner may lock again. `CFastMutex` is `std::sync::Mutex`.
use std::sync::{Condvar, Mutex, PoisonError};

#[derive(Default)]
pub struct CMutex {
    m_State: Mutex<SOwner>,
    m_Free: Condvar,
}

#[derive(Default)]
struct SOwner {
    /// Of the owner
    thread: usize,
    /// How often the owner has it
    count: u32,
}

/// A number that no other thread has at the same time: an address in its memory
fn s_this_thread() -> usize {
    thread_local!(static sm_Here: u8 = const { 0 });
    sm_Here.with(|here| std::ptr::from_ref(here) as usize)
}

impl CMutex {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn lock(&self) {
        let me = s_this_thread();
        let mut state = self.m_State.lock().unwrap_or_else(PoisonError::into_inner);
        while state.count > 0 && state.thread != me {
            state = self.m_Free.wait(state).unwrap_or_else(PoisonError::into_inner);
        }
        state.thread = me;
        state.count += 1;
    }

    /// The calling thread must hold the lock.
    pub fn unlock(&self) {
        let mut state = self.m_State.lock().unwrap_or_else(PoisonError::into_inner);
        debug_assert!(state.count > 0 && state.thread == s_this_thread());
        state.count -= 1;
        if state.count == 0 {
            drop(state);
            self.m_Free.notify_one();
        }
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
        self.0.unlock();
    }
}
