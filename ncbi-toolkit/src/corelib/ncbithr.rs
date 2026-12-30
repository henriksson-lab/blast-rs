//! corelib/ncbithr: thread ids. Threads themselves are Rust's.
use std::cell::Cell;
use std::sync::Mutex;

type TID = u32;
const kMainThreadId: TID = !0;

thread_local! {
    static sx_ThreadId: Cell<TID> = const { Cell::new(0) };
}
static sm_MainThreadIdInitialized: Mutex<bool> = Mutex::new(false);
static s_ThreadCount: Mutex<TID> = Mutex::new(0);

fn sx_get_next_thread_id() -> TID {
    let mut c = s_ThreadCount.lock().unwrap_or_else(|e| e.into_inner());
    *c += 1;
    *c
}

pub struct CThread;

impl CThread {
    /// `x_InitializeThreadId`, for `CThread::Wrapper`: each new thread that is a `CThread` in the original calls this first.
    pub fn x_initialize_thread_id() {
        debug_assert!(sx_ThreadId.get() == 0);
        sx_ThreadId.set(sx_get_next_thread_id());
    }

    /// ID of the current thread; 0 for the main thread, which is the first one that asks.
    pub fn get_self() -> TID {
        let mut id = sx_ThreadId.get();
        if id == 0 {
            let mut initialized = sm_MainThreadIdInitialized.lock().unwrap_or_else(|e| e.into_inner());
            if !*initialized {
                *initialized = true;
                id = kMainThreadId;
            } else {
                id = sx_get_next_thread_id();
            }
            sx_ThreadId.set(id);
        }
        if id == kMainThreadId { 0 } else { id }
    }
}
