//! Port of `include/algo/blast/core/blast_hspstream.h` and `src/algo/blast/core/blast_hspstream.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hits::{BlastHSPList, BlastHSPResults};
use crate::algo::blast::core::blast_hspfilter::{BlastHSPPipe, BlastHSPWriter};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::ncbi_std::Boolean;
use crate::connect::ncbi_core::MT_LOCK;

// ===== include/algo/blast/core/blast_hspstream.h =====

/// Auxiliary structure to allow sorting the results by score for the
/// composition-based statistics code
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SSortByScoreStruct {
    /// Should the results be sorted on the first read
    /// call?
    pub sort_on_read: Boolean,
    /// Index of the first query to try getting
    /// results from
    pub first_query_index: i32,
}

/// structure used to hold a collection of hits
/// retrieved from the HSPStream
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPStreamResultBatch {
    /// number of lists of HSPs returned
    pub num_hsplists: i32,
    /// array of HSP lists returned
    pub hsplist_array: *mut *mut BlastHSPList,
}

/// Default implementation of BlastHSPStream
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPStream {
    /// BLAST program type
    pub program: EBlastProgramType,
    /// number of HSPlists saved
    pub num_hsplists: i32,
    /// number of entries in sorted_hsplists
    pub num_hsplists_alloc: i32,
    /// list of all HSPlists from 'results'
    /// combined, sorted in order of
    /// decreasing subject OID
    pub sorted_hsplists: *mut *mut BlastHSPList,
    /// Structure for saving HSP lists
    pub results: *mut BlastHSPResults,
    /// Have the results already been sorted?
    /// Set to true after the first read call.
    pub results_sorted: Boolean,
    pub sort_by_score: *mut SSortByScoreStruct,
    /// Mutex for writing and reading results.
    pub x_lock: MT_LOCK,
    /// support for writer and pipes
    /// writer to be applied when writing
    pub writer: *mut BlastHSPWriter,
    /// Is writer already initialized?
    pub writer_initialized: Boolean,
    /// Is writer ever finalized?
    pub writer_finalized: Boolean,
    /// registered preliminary pipeline (unused
    /// for now)
    pub pre_pipe: *mut BlastHSPPipe,
    /// registered traceback pipeline
    pub tback_pipe: *mut BlastHSPPipe,
}

// ===== src/algo/blast/core/blast_hspstream.c =====

pub const kBlastHSPStream_Error: i32 = -1;

pub const kBlastHSPStream_Success: i32 = 0;

pub const kBlastHSPStream_Eof: i32 = 1;
