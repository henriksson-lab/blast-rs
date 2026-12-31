//! Port of `include/connect/ncbi_core.h` (NCBI BLAST+ 2.17.0).

use crate::corelib::string;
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
pub type FMT_LOCK_Handler = Option<unsafe extern "C-unwind" fn(*mut c_void, EMT_Lock) -> i32>;

/// MT lock cleanup callback.
/// @param data
///  See "data" in MT_LOCK_Create()
/// @sa
///  MT_LOCK_Create, MT_LOCK_Delete
pub type FMT_LOCK_Cleanup = Option<unsafe extern "C-unwind" fn(*mut c_void)>;

/// Port of MT_LOCK_Delete in `src/connect/ncbi_core.c`. The toolkit's default lock,
/// which is never deleted there, does not exist here.
pub unsafe extern "C-unwind" fn mt_lock_delete(mut lk: MT_LOCK) -> MT_LOCK {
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
pub unsafe extern "C-unwind" fn mt_lock_do_internal(lk: MT_LOCK, how: EMT_Lock) -> i32 {
    match (*lk).handler {
        Some(handler) => handler((*lk).data, how),
        None => -1, /* rightful non-doing */
    }
}

/// Magic number of `MT_LOCK_tag` in `src/connect/ncbi_core.c`
const kMT_LOCK_magic: u32 = 0x7A96283F;

/// Port of MT_LOCK_Create in `src/connect/ncbi_core.c`.
pub unsafe extern "C-unwind" fn mt_lock_create(data: *mut c_void, handler: FMT_LOCK_Handler, cleanup: FMT_LOCK_Cleanup) -> MT_LOCK {
    let lk: MT_LOCK = libc::malloc(size_of::<MT_LOCK_tag>()).cast();
    if !lk.is_null() {
        lk.write(MT_LOCK_tag { count: 1, data, handler, cleanup, magic: kMT_LOCK_magic });
    }
    lk
}

/// I/O direction
pub type EIO_Event = i32;
pub const eIO_Open: EIO_Event = 0;
pub const eIO_Read: EIO_Event = 1;
pub const eIO_Write: EIO_Event = 2;
/// eIO_Read | eIO_Write (also, eCONN_OnFlush)
pub const eIO_ReadWrite: EIO_Event = 3;
pub const eIO_Close: EIO_Event = 4;

/// I/O read method
pub type EIO_ReadMethod = i32;
/// do eIO_ReadPlain but leave data in input queue
pub const eIO_ReadPeek: EIO_ReadMethod = 0;
/// read readily available data only, wait if none
pub const eIO_ReadPlain: EIO_ReadMethod = 1;
/// read exactly as much as requested
pub const eIO_ReadPersist: EIO_ReadMethod = 2;

/// I/O write method
pub type EIO_WriteMethod = i32;
pub const eIO_WriteNone: EIO_WriteMethod = 0;
pub const eIO_WritePlain: EIO_WriteMethod = 1;
pub const eIO_WritePersist: EIO_WriteMethod = 2;
pub const eIO_WriteOutOfBand: EIO_WriteMethod = 3;

/// I/O status
pub type EIO_Status = i32;
pub const eIO_Success: EIO_Status = 0;
pub const eIO_Timeout: EIO_Status = 1;
pub const eIO_Reserved: EIO_Status = 2;
pub const eIO_Interrupt: EIO_Status = 3;
pub const eIO_InvalidArg: EIO_Status = 4;
pub const eIO_NotSupported: EIO_Status = 5;
pub const eIO_Unknown: EIO_Status = 6;
pub const eIO_Closed: EIO_Status = 7;

pub fn io_status_str(status: EIO_Status) -> &'static str {
    ["Success", "Timeout", "", "Interrupt", "Invalid argument", "Not supported", "Unknown", "Closed"][status as usize]
}

pub type ELOG_Level = i32;
pub const eLOG_Trace: ELOG_Level = 0;
pub const eLOG_Note: ELOG_Level = 1;
pub const eLOG_Warning: ELOG_Level = 2;
pub const eLOG_Error: ELOG_Level = 3;
pub const eLOG_Critical: ELOG_Level = 4;
pub const eLOG_Fatal: ELOG_Level = 5;

/// Gets a value of the registry: 1 if found, 0 if it was cut, -1 if there is none
pub type FREG_Get = fn(section: &[u8], name: &[u8], value: &mut string, value_size: usize) -> i32;

/// `REG_Get()`, with the getter in place of the registry. The value has less than "value_size" characters; returns false if it was cut.
pub fn reg_get(get: FREG_Get, section: &[u8], name: &[u8], value: &mut string, value_size: usize, def_value: &[u8]) -> bool {
    if value_size == 0 {
        return false; /* failed */
    }
    value.clear();
    let mut rv = get(section, name, value, value_size);

    if (rv < 0 || value.is_empty()) && !def_value.is_empty() {
        let len = def_value.len().min(value_size - 1);
        rv = (len == def_value.len()) as i32;
        *value = def_value[..len].to_vec();
    }
    rv != 0
}
