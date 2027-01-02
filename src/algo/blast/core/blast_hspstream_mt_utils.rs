//! Port of `src/algo/blast/core/blast_hspstream_mt_utils.c` and `src/algo/blast/core/blast_hspstream_mt_utils.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, BlastHSPStreamResultBatch, blast_hsp_stream_batch_read, blast_hsp_stream_result_batch_init, kBlastHSPStream_Eof};

// ===== src/algo/blast/core/blast_hspstream_mt_utils.h =====

/// Structure to extract the contents of the BlastHSPStream for MT traceback
/// processing
pub struct BlastHSPStreamResultsBatchArray {
    /// array of batches
    pub array_of_batches: Vec<BlastHSPStreamResultBatch>,
}

/// Allocate a new BlastHSPStreamResultsBatchArray with the specified capacity
/// @param num_elements capacity for the allocated structure [in]
pub fn s_blast_hsp_stream_results_batch_array_new(num_elements: u32) -> BlastHSPStreamResultsBatchArray {
    let num_elements = if num_elements == 0 { 10 } else { num_elements };
    BlastHSPStreamResultsBatchArray { array_of_batches: Vec::with_capacity(num_elements as usize) }
}

pub fn s_blast_hsp_stream_count_num_oids(hsp_stream: &BlastHSPStream) -> u32 {
    let mut retval: u32 = 0;
    if hsp_stream.num_hsplists > 0 {
        let mut current_oid: i32 = -1;
        let lists = hsp_stream.sorted_hsplists.as_ref().unwrap();
        for list in lists[..hsp_stream.num_hsplists as usize].iter().rev().flatten() {
            if current_oid != list.oid {
                current_oid = list.oid;
                retval += 1;
            }
        }
    }
    retval
}

/// Extracts all data from the BlastHSPStream into its output parameters.
/// @param hsp_stream The BlastHSPStream object [in]
/// @param batches Each batch contains the results for a single OID [in|out]
/// kBlastHSPStream_Success on successful conversion, otherwise an error code which explains the problem.
pub fn blast_hsp_stream_to_hsp_stream_results_batch(hsp_stream: &mut BlastHSPStream) -> BlastHSPStreamResultsBatchArray {
    let mut batches = s_blast_hsp_stream_results_batch_array_new(s_blast_hsp_stream_count_num_oids(hsp_stream));
    let num_queries = hsp_stream.results.num_queries;

    let mut batch = blast_hsp_stream_result_batch_init(num_queries);
    while blast_hsp_stream_batch_read(hsp_stream, &mut batch) != kBlastHSPStream_Eof {
        batches.array_of_batches.push(batch);
        batch = blast_hsp_stream_result_batch_init(num_queries);
    }
    batches
}
