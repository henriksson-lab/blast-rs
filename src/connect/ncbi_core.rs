//! Port of `include/connect/ncbi_core.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;

// ===== include/connect/ncbi_core.h =====

/// Opaque, as in C: only the toolkit sees inside.
#[repr(C)]
pub struct MT_LOCK_tag {
    _private: [u8; 0],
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
