//! Port of `src/algo/blast/core/blast_hspstream_mt_utils.c` and `src/algo/blast/core/blast_hspstream_mt_utils.h` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, realloc};
use crate::algo::blast::core::blast_def::sfree;
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, BlastHSPStreamResultBatch, blast_hsp_stream_batch_read, blast_hsp_stream_result_batch_free, blast_hsp_stream_result_batch_init, blast_hsp_stream_result_batch_reset, kBlastHSPStream_Eof, kBlastHSPStream_Success};
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_MEMORY};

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

/// Reset and free the BlastHSPStreamResultBatch structures contained in the
/// object manipulated by this function
/// @param it object to operate on [in|out]
pub unsafe extern "C-unwind" fn s_blast_hsp_stream_results_batch_array_reset(
    it: *mut BlastHSPStreamResultsBatchArray,
) {
    let mut i: u32;
    if it.is_null() {
        return;
    }

    i = 0;
    while i < (*it).num_batches {
        *(*it).array_of_batches.add(i as usize) =
            blast_hsp_stream_result_batch_reset(*(*it).array_of_batches.add(i as usize));
        *(*it).array_of_batches.add(i as usize) =
            blast_hsp_stream_result_batch_free(*(*it).array_of_batches.add(i as usize));
        i += 1;
    }
    (*it).num_batches = 0;
}

/// Releases memory acquired in BlastHSPStreamToHSPStreamResultsBatch
pub unsafe extern "C-unwind" fn blast_hsp_stream_results_batch_array_free(
    mut it: *mut BlastHSPStreamResultsBatchArray,
) -> *mut BlastHSPStreamResultsBatchArray {
    if !it.is_null() {
        s_blast_hsp_stream_results_batch_array_reset(it);
        if !(*it).array_of_batches.is_null() {
            sfree!((*it).array_of_batches);
        }
        sfree!(it);
    }
    null_mut()
}

/// Allocate a new BlastHSPStreamResultsBatchArray with the specified capacity
/// @param num_elements capacity for the allocated structure [in]
pub unsafe extern "C-unwind" fn s_blast_hsp_stream_results_batch_array_new(
    mut num_elements: u32,
) -> *mut BlastHSPStreamResultsBatchArray {
    let mut retval: *mut BlastHSPStreamResultsBatchArray = null_mut();

    retval = calloc(1, size_of::<BlastHSPStreamResultsBatchArray>()).cast();
    if retval.is_null() {
        return blast_hsp_stream_results_batch_array_free(retval);
    }
    num_elements = if num_elements == 0 { 10 } else { num_elements };
    (*retval).array_of_batches =
        calloc(num_elements as usize, size_of::<*mut BlastHSPStreamResultBatch>()).cast();
    if (*retval).array_of_batches.is_null() {
        return blast_hsp_stream_results_batch_array_free(retval);
    }
    (*retval).num_batches = 0;
    (*retval).num_allocated = num_elements;
    retval
}

/// Creates a BlastHSPStreamResultsBatchArray with a single element.
/// Used to mimic BlastHSPStreamToHSPStreamResultsBatch when there is no
/// hsp_stream.
pub unsafe extern "C-unwind" fn blast_hsp_stream_results_batch_new() -> *mut BlastHSPStreamResultsBatchArray {
    s_blast_hsp_stream_results_batch_array_new(1)
}

/// Append a value to the array, reallocating it if necessary
/// @param batches array to append data to [in|out]
/// @param batch value to append to array [in]
/// @return 0 on success, otherwise non-zero
pub unsafe extern "C-unwind" fn s_blast_hsp_stream_results_batch_array_append(
    batches: *mut BlastHSPStreamResultsBatchArray,
    batch: *mut BlastHSPStreamResultBatch,
) -> i32 {
    let k_resize_factor: usize = 2;

    if batches.is_null() || batch.is_null() {
        return BLASTERR_INVALIDPARAM;
    }

    if (*batches).num_batches + 1 > (*batches).num_allocated {
        /* re-allocate */
        let reallocation: *mut *mut BlastHSPStreamResultBatch = realloc(
            (*batches).array_of_batches.cast(),
            k_resize_factor * (*batches).num_allocated as usize * size_of::<*mut BlastHSPStreamResultBatch>(),
        )
        .cast();
        if reallocation.is_null() {
            return BLASTERR_MEMORY;
        }
        (*batches).num_allocated = ((*batches).num_allocated as usize * k_resize_factor) as u32;
        (*batches).array_of_batches = reallocation;
    }
    *(*batches).array_of_batches.add((*batches).num_batches as usize) = batch;
    (*batches).num_batches += 1;
    0
}

pub unsafe extern "C-unwind" fn s_blast_hsp_stream_count_num_oids(hsp_stream: *const BlastHSPStream) -> u32 {
    let mut retval: u32 = 0;
    if !hsp_stream.is_null() && (*hsp_stream).num_hsplists > 0 {
        let mut current_oid: i32 = -1;
        let mut i: i32;
        i = (*hsp_stream).num_hsplists - 1;
        while i >= 0 {
            if current_oid != (**(*hsp_stream).sorted_hsplists.offset(i as isize)).oid {
                current_oid = (**(*hsp_stream).sorted_hsplists.offset(i as isize)).oid;
                retval += 1;
            }
            i -= 1;
        }
    }
    retval
}

/// Extracts all data from the BlastHSPStream into its output parameters.
/// @param hsp_stream The BlastHSPStream object [in]
/// @param batches Each batch contains the results for a single OID [in|out]
/// kBlastHSPStream_Success on successful conversion, otherwise an error code which explains the problem.
pub unsafe extern "C-unwind" fn blast_hsp_stream_to_hsp_stream_results_batch(
    hsp_stream: *mut BlastHSPStream,
    batches: *mut *mut BlastHSPStreamResultsBatchArray,
) -> i32 {
    let mut batch: *mut BlastHSPStreamResultBatch = null_mut();

    if batches.is_null() || hsp_stream.is_null() {
        return BLASTERR_INVALIDPARAM;
    }

    *batches = s_blast_hsp_stream_results_batch_array_new(s_blast_hsp_stream_count_num_oids(hsp_stream));
    if (*batches).is_null() {
        return BLASTERR_MEMORY;
    }

    batch = blast_hsp_stream_result_batch_init((*(*hsp_stream).results).num_queries);
    while blast_hsp_stream_batch_read(hsp_stream, batch) != kBlastHSPStream_Eof {
        if s_blast_hsp_stream_results_batch_array_append(*batches, batch) != 0 {
            s_blast_hsp_stream_results_batch_array_reset(*batches);
            *batches = blast_hsp_stream_results_batch_array_free(*batches);
            return BLASTERR_MEMORY;
        }
        batch = blast_hsp_stream_result_batch_init((*(*hsp_stream).results).num_queries);
    }
    batch = blast_hsp_stream_result_batch_free(batch);
    kBlastHSPStream_Success
}
