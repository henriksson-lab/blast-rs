//! Port of `include/connect/ncbi_core.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;

// ===== include/connect/ncbi_core.h =====

/// Private to `src/connect/ncbi_core.c` in the original.
#[repr(C)]
pub struct MT_LOCK_tag {
    /// reference count
    pub count: u32,
    /// for "handler()" and "cleanup()"
    pub data: *mut c_void,
    /// locking function
    pub handler: FMT_LOCK_Handler,
    /// cleanup function
    pub cleanup: FMT_LOCK_Cleanup,
    /// used internally to make sure it's init'd
    pub magic: u32,
}

pub type MT_LOCK = *mut MT_LOCK_tag;

/// Set the lock/unlock callback function and its data for MT critical section.
/// @note
///  If the RW-lock functionality is not provided by the callback, then:
///  eMT_LockRead <==> eMT_Lock
pub type EMT_Lock = u32;
/// lock   critical section
pub const eMT_Lock: EMT_Lock = 0;
/// lock   critical section for reading
pub const eMT_LockRead: EMT_Lock = eMT_Lock + 1;
/// unlock critical section
pub const eMT_Unlock: EMT_Lock = eMT_LockRead + 1;
/// try to lock,             return immediately
pub const eMT_TryLock: EMT_Lock = eMT_Unlock + 1;
/// try to lock for reading, return immediately
pub const eMT_TryLockRead: EMT_Lock = eMT_TryLock + 1;

/// MT locking callback (operates like a [recursive] mutex or RW-lock).
/// @param data
///  See "data" in MT_LOCK_Create()
/// @param how
///  As passed to MT_LOCK_Do()
/// @return
///  Non-zero value if the requested operation was successful.
/// @note
///  The "-1" value is reserved for unset handler;  you also may want to return
///  "-1" if your locking function does no locking, and you don't consider it as
///  an error, but still want the caller to be aware of this "rightful
///  non-doing" as opposed to the "rightful doing".
/// @sa
///   MT_LOCK_Create, MT_LOCK_Delete
pub type FMT_LOCK_Handler = Option<unsafe extern "C" fn(*mut c_void, EMT_Lock) -> i32>;

/// MT lock cleanup callback.
/// @param data
///  See "data" in MT_LOCK_Create()
/// @sa
///  MT_LOCK_Create, MT_LOCK_Delete
pub type FMT_LOCK_Cleanup = Option<unsafe extern "C" fn(*mut c_void)>;

/// Port of MT_LOCK_Delete in `src/connect/ncbi_core.c`. The toolkit's default lock,
/// which is never deleted there, does not exist here.
pub unsafe extern "C" fn mt_lock_delete(mut lk: MT_LOCK) -> MT_LOCK {
    if !lk.is_null() {
        if let Some(handler) = (*lk).handler {
            handler((*lk).data, eMT_Lock);
        }
        (*lk).count -= 1;
        let count: u32 = (*lk).count;
        if let Some(handler) = (*lk).handler {
            handler((*lk).data, eMT_Unlock);
        }
        if count == 0 {
            if let Some(cleanup) = (*lk).cleanup {
                cleanup((*lk).data);
            }

            (*lk).magic += 1;
            libc::free(lk.cast());
            lk = core::ptr::null_mut();
        }
    }
    lk
}

/// Port of MT_LOCK_DoInternal in `src/connect/ncbi_core.c`.
pub unsafe extern "C" fn mt_lock_do_internal(lk: MT_LOCK, how: EMT_Lock) -> i32 {
    match (*lk).handler {
        Some(handler) => handler((*lk).data, how),
        None => -1, /* rightful non-doing */
    }
}

/// Magic number of `MT_LOCK_tag` in `src/connect/ncbi_core.c`
const kMT_LOCK_magic: u32 = 0x7A96283F;

/// Port of MT_LOCK_Create in `src/connect/ncbi_core.c`.
pub unsafe extern "C" fn mt_lock_create(data: *mut c_void, handler: FMT_LOCK_Handler, cleanup: FMT_LOCK_Cleanup) -> MT_LOCK {
    let lk: MT_LOCK = libc::malloc(size_of::<MT_LOCK_tag>()).cast();
    if !lk.is_null() {
        lk.write(MT_LOCK_tag { count: 1, data, handler, cleanup, magic: kMT_LOCK_magic });
    }
    lk
}
