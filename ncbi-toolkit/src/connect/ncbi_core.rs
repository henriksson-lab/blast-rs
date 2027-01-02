//! Port of `include/connect/ncbi_core.h` (NCBI BLAST+ 2.17.0).

use crate::corelib::string;

// ===== include/connect/ncbi_core.h =====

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
