//! algo/blast/api/blast_mtlock: lock for the parts of the C core that threads share.
use ncbi_toolkit::connect::ncbi_core::*;
use ncbi_toolkit::corelib::ncbimtx::CMutex;
use core::ffi::c_void;

/// Locking callback function
unsafe extern "C-unwind" fn blast_lock_handler(user_data: *mut c_void, how: EMT_Lock) -> i32 {
    let lock = &*user_data.cast::<CMutex>();
    match how {
        eMT_Lock => lock.lock(),
        eMT_Unlock => lock.unlock(),
        _ => {}
    }
    1
}

/// Mutex clean up function
unsafe extern "C-unwind" fn blast_lock_cleanup(user_data: *mut c_void) {
    drop(Box::from_raw(user_data.cast::<CMutex>()));
}

/// Initialize a mutex locking mechanism for BLAST.
pub fn blast_cmt_lockinit() -> MT_LOCK {
    let mutex = Box::into_raw(Box::new(CMutex::new()));
    unsafe { mt_lock_create(mutex.cast(), Some(blast_lock_handler), Some(blast_lock_cleanup)) }
}
