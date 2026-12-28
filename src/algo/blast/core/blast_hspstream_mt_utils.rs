//! Port of `src/algo/blast/core/blast_hspstream_mt_utils.c` and `src/algo/blast/core/blast_hspstream_mt_utils.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hspstream::BlastHSPStreamResultBatch;

// ===== src/algo/blast/core/blast_hspstream_mt_utils.h =====

/// Structure to extract the contents of the BlastHSPStream for MT traceback
/// processing
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPStreamResultsBatchArray {
    /// Array of batches, each corresponding to a single OID with BLAST hits
    pub array_of_batches: *mut *mut BlastHSPStreamResultBatch,
    /// number of batches populated in the array_of_batches element
    pub num_batches: u32,
    /// number of batches allocated in the array_of_batches element
    pub num_allocated: u32,
}
