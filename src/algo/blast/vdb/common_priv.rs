//! Port of `src/algo/blast/vdb/common_priv.h` and `common_priv.c` (NCBI BLAST+ 2.17.0): constants used by the library.

/// Maximum allowed length of a spot name.
pub const VDBSRC_MAX_SPOT_NAME: i32 = 256;
/// Any read shorter than this threshold should be dropped.
pub const VDBSRC_MIN_READ_LENGTH: u32 = 8;
/// Maximum length of the name string for loaded SRA data.
pub const VDBSRC_MAX_SRA_NAME: i32 = 256;
/// Return value if overflow occurs
pub const VDBSRC_OVERFLOW_RV: i32 = -1;
/// Packed2naRead Default Buffer Size
pub const VDBSRC_CACHE_ITER_BUF_SIZE: usize = 1000;

/// OID type (must be a SIGNED integer type).
pub type oid_t = i32;
