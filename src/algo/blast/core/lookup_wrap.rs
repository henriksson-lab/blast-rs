//! Port of `include/algo/blast/core/lookup_wrap.h` and `src/algo/blast/core/lookup_wrap.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use crate::algo::blast::core::blast_options::ELookupTableType;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/lookup_wrap.h =====

/// Wrapper structure for different types of BLAST lookup tables
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LookupTableWrap {
    /// What kind of a lookup table it is?
    pub lut_type: ELookupTableType,
    /// Pointer to the actual lookup table structure
    pub lut: *mut c_void,
    /// function used to retrieve hits
    /// from an indexed database
    pub read_indexed_db: *mut c_void,
    /// function used to check if seeds
    /// for a given oid are present
    pub check_index_oid: *mut c_void,
    /// function used to report that
    /// a thread is done iterating over
    /// the database in preliminary
    /// search
    pub end_search_indication: *mut c_void,
    /// function used to look up an
    /// index->q_off pair
    pub lookup_callback: *mut c_void,
}

/// Function pointer type to check the presence of index->q_off pair
pub type T_Lookup_Callback = Option<unsafe extern "C" fn(*const LookupTableWrap, i32, i32) -> Boolean>;

/// Default size of offset arrays filled in a single ScanSubject call.
pub const OFFSET_ARRAY_SIZE: i32 = 4096;
