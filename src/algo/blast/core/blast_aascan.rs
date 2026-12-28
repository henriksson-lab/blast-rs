//! Port of `include/algo/blast/core/blast_aascan.h` and `src/algo/blast/core/blast_aascan.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;

// ===== include/algo/blast/core/blast_aascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TAaScanSubjectFunction = Option<unsafe extern "C" fn(*const LookupTableWrap, *const BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32>;
