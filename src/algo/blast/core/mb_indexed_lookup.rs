//! Port of `include/algo/blast/core/mb_indexed_lookup.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_ulong;
use crate::algo::blast::core::blast_extend::BlastInitHitList;

// ===== include/algo/blast/core/mb_indexed_lookup.h =====

pub const LAST_VOL_IDX_INIT: i32 = -1;

pub const LAST_VOL_IDX_NULL: i32 = -2;

pub type EOidState = u32;
pub const eNoResults: EOidState = 0;
pub const eHasResults: EOidState = eNoResults + 1;
pub const eNotIndexed: EOidState = eHasResults + 1;

/// Function pointer type to retrieve hits from an indexed database
pub type T_MB_IdbGetResults = Option<unsafe extern "C-unwind" fn(i32, i32, *mut BlastInitHitList) -> c_ulong>;

/// Function pointer type to check index seeds availability for oid.
pub type T_MB_IdbCheckOid = Option<unsafe extern "C-unwind" fn(i32, *mut i32) -> i32>;

/// Function pointer type to indicate end of preliminary search by the
/// thread to the indexing library.
pub type T_MB_IdxEndSearchIndication = Option<unsafe extern "C-unwind" fn(i32)>;
