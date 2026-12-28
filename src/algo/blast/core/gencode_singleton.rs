//! Port of `include/algo/blast/core/gencode_singleton.h` and `src/algo/blast/core/gencode_singleton.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_dynarray::SDynamicSGenCodeNodeArray;

// ===== src/algo/blast/core/gencode_singleton.c =====

/// The singleton instance
pub static mut g_theInstance: *mut SDynamicSGenCodeNodeArray = core::ptr::null_mut();
