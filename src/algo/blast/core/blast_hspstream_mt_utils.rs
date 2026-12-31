//! Port of `src/algo/blast/core/blast_hspstream_mt_utils.c` and `src/algo/blast/core/blast_hspstream_mt_utils.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, BlastHSPStreamResultBatch, blast_hsp_stream_batch_read, blast_hsp_stream_result_batch_init, blast_hsp_stream_result_batch_reset, kBlastHSPStream_Eof};
use crate::algo::blast::core::blast_message::BLASTERR_INVALIDPARAM;

// ===== src/algo/blast/core/blast_hspstream_mt_utils.h =====

/// Structure to extract the contents of the BlastHSPStream for MT traceback
/// processing
pub struct BlastHSPStreamResultsBatchArray {
    /// array of batches
    pub array_of_batches: Vec<BlastHSPStreamResultBatch>,
}

/// Releases memory acquired in BlastHSPStreamToHSPStreamResultsBatch
///
/// # Safety
/// The lists of the batches have to be valid or null, and nothing else may use them.
pub unsafe fn blast_hsp_stream_results_batch_array_free(it: BlastHSPStreamResultsBatchArray) {
    for mut batch in it.array_of_batches {
        blast_hsp_stream_result_batch_reset(&mut batch);
    }
}

/// Allocate a new BlastHSPStreamResultsBatchArray with the specified capacity
/// @param num_elements capacity for the allocated structure [in]
pub fn s_blast_hsp_stream_results_batch_array_new(num_elements: u32) -> BlastHSPStreamResultsBatchArray {
    let num_elements = if num_elements == 0 { 10 } else { num_elements };
    BlastHSPStreamResultsBatchArray { array_of_batches: Vec::with_capacity(num_elements as usize) }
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
pub unsafe fn blast_hsp_stream_to_hsp_stream_results_batch(
    hsp_stream: *mut BlastHSPStream,
) -> Result<BlastHSPStreamResultsBatchArray, i32> {
    if hsp_stream.is_null() {
        return Err(BLASTERR_INVALIDPARAM);
    }

    let mut batches = s_blast_hsp_stream_results_batch_array_new(s_blast_hsp_stream_count_num_oids(hsp_stream));
    let num_queries = (*(*hsp_stream).results).num_queries;

    let mut batch = blast_hsp_stream_result_batch_init(num_queries);
    while blast_hsp_stream_batch_read(hsp_stream, &mut batch) != kBlastHSPStream_Eof {
        batches.array_of_batches.push(batch);
        batch = blast_hsp_stream_result_batch_init(num_queries);
    }
    Ok(batches)
}
