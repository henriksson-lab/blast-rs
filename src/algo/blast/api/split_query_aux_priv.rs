//! algo/blast/api/split_query_aux_priv: auxiliary functions and classes to assist in query splitting.
//!
//! Left out: `s_PrintVector`, `operator<<` and the members of `CContextTranslator` for them, which only
//! print traces of debug builds.
use super::blast_aux::CSBlastProgress;
use super::blast_aux_priv::blast_setup_preliminary_search_ex;
use super::blast_options::CBlastOptions;
use super::effsearchspace_calc::CEffectiveSearchSpaceCalculator;
use super::query_data::{ILocalQueryData, IQueryFactory};
use super::setup_factory::{CRefInternalData, TBlastSeqSrc};
use super::split_query_blk::CSplitQueryBlk;
use crate::algo::blast::core::blast_def::CODON_LENGTH;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::blast_get_query_index_from_context;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_util::s_blast_progress_new;
use crate::algo::blast::core::split_query::kInvalidContext;
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistr::NStr;
use std::collections::BTreeSet;
use std::sync::Arc;

/// Size of the region that overlaps in between each query chunk
pub fn split_query_get_overlap_chunk_size(program: EBlastProgramType) -> Result<usize, CException> {
    // used for experimentation purposes
    let overlap_sz_str = get_env(b"OVERLAP_CHUNK_SIZE");
    if !NStr::is_blank(&overlap_sz_str) {
        return Ok(NStr::string_to_int(&overlap_sz_str, 0, 10)? as usize);
    }
    Ok(if unsafe { blast_query_is_translated(program) } != 0 { 297 } else { 100 })
}

/// Determines whether query needs to be split into chunks. It is a function of the program and the
/// number of queries: sizes are not considered here.
pub fn split_query_should_split(program: EBlastProgramType, _chunk_size: usize, _concatenated_query_length: usize, num_queries: usize) -> bool {
    // the traceback of mapping searches needs the entire query
    if program == eBlastTypeMapping {
        return false;
    }
    // do not split RPS-BLAST, PHI-BLAST, or blastx with several queries
    unsafe { !(blast_subject_is_pssm(program) != 0 || (program == eBlastTypeBlastx && num_queries > 1) || blast_program_is_phi_blast(program) != 0) }
}

/// Calculate the number of chunks that a query will be split into; adjusts `chunk_size`
pub fn split_query_calculate_num_chunks(program: EBlastProgramType, chunk_size: &mut usize, concatenated_query_length: usize, num_queries: usize) -> Result<u32, CException> {
    if !split_query_should_split(program, *chunk_size, concatenated_query_length, num_queries) {
        return Ok(1);
    }

    let overlap_size = split_query_get_overlap_chunk_size(program)?;
    let mut num_chunks = 0u32;
    let translated = unsafe { blast_query_is_translated(program) } != 0;

    // For translated queries the chunk size should be divisible by CODON_LENGTH
    if translated {
        *chunk_size -= *chunk_size % CODON_LENGTH as usize;
    }

    // Fix for small query size
    if *chunk_size > overlap_size {
        num_chunks = (concatenated_query_length / (*chunk_size - overlap_size)) as u32;
    }

    // Only one chunk, just return;
    if num_chunks <= 1 {
        *chunk_size = concatenated_query_length;
        return Ok(1);
    }

    // Re-adjust the chunk_size to make load even
    if !translated {
        *chunk_size = (concatenated_query_length + (num_chunks - 1) as usize * overlap_size) / num_chunks as usize;
        // Round up only if this will not decrease the number of chunks
        if (num_chunks as usize) < (*chunk_size).wrapping_sub(overlap_size) {
            *chunk_size += 1;
        }
    }
    Ok(num_chunks)
}

/// Sets the effective search space of the full query in the options, unless there is one already
pub fn split_query_set_effective_search_space(options: &Arc<CBlastOptions>, full_query_fact: &Arc<dyn IQueryFactory>, full_data: &CRefInternalData) -> Result<(), CException> {
    if options.get_effective_search_space() != 0 {
        return Ok(());
    }
    let full_data = full_data.borrow();

    let seqsrc = full_data.m_SeqSrc.as_ref().unwrap().get_pointer();
    let (num_seqs, total_length) = unsafe {
        let mut total_length = blast_seq_src_get_tot_len_stats(seqsrc);
        if total_length <= 0 {
            total_length = blast_seq_src_get_tot_len(seqsrc);
        }
        let mut num_seqs = blast_seq_src_get_num_seqs_stats(seqsrc);
        if num_seqs <= 0 {
            num_seqs = blast_seq_src_get_num_seqs(seqsrc);
        }
        (num_seqs, total_length)
    };
    let sbp = full_data.m_ScoreBlk.as_ref().unwrap().get_pointer();
    let calc = CEffectiveSearchSpaceCalculator::new(full_query_fact.clone(), options, num_seqs, total_length, sbp)?;

    let qinfo = full_data.m_QueryInfo;
    debug_assert!(!qinfo.is_null());
    let last_context = unsafe { (*qinfo).last_context } as usize;
    let eff_searchsp: Vec<i64> = (0..=last_context).map(|index| calc.get_eff_search_space_for_context(index)).collect();
    options.set_effective_search_space_vector(&eff_searchsp)
}

/// Function used by search class to retrieve a query factory for a given chunk
pub fn split_query_create_chunk_data(qf: &Arc<dyn IQueryFactory>, options: &Arc<CBlastOptions>, full_data: &CRefInternalData, num_threads: usize) -> Result<CRefInternalData, CException> {
    let full_data = full_data.borrow();
    unsafe {
        let seqsrc = blast_seq_src_copy(full_data.m_SeqSrc.as_ref().unwrap().get_pointer());
        let setup_data = blast_setup_preliminary_search_ex(qf, options, None, seqsrc, num_threads)?;
        blast_seq_src_reset_chunk_iterator(seqsrc);
        let mut chunk_data = setup_data.m_InternalData.borrow_mut();
        chunk_data.m_SeqSrc = Some(Arc::new(TBlastSeqSrc::new(seqsrc, Some(blast_seq_src_free))));

        debug_assert!(!setup_data.m_QuerySplitter.is_query_split());

        let progress = full_data.m_ProgressMonitor.as_ref().unwrap().get();
        if !progress.is_null() {
            chunk_data.m_FnInterrupt = full_data.m_FnInterrupt;
            let bp = s_blast_progress_new((*progress).user_data);
            chunk_data.m_ProgressMonitor = Some(Arc::new(CSBlastProgress::new(bp)));
        }
        drop(chunk_data);
        Ok(setup_data.m_InternalData)
    }
}

/// Auxiliary class to provide convenient and efficient access to conversions between contexts local
/// to query split chunks and the absolute (full, unsplit) query
pub struct CContextTranslator {
    /// Each element in this vector represents a chunk, and it contains the contexts numbers that
    /// correspond in the full concatenated query
    m_ContextsPerChunk: Vec<Vec<i32>>,
}

impl CContextTranslator {
    pub fn new(sqb: &CSplitQueryBlk) -> Result<Self, CException> {
        let m_ContextsPerChunk = (0..sqb.get_num_chunks()).map(|i| sqb.get_query_contexts(i)).collect::<Result<_, _>>()?;
        Ok(CContextTranslator { m_ContextsPerChunk })
    }

    /// Get the context number in the absolute (i.e.: unsplit) query
    pub fn get_absolute_context(&self, chunk_num: usize, context_in_chunk: i32) -> i32 {
        self.m_ContextsPerChunk[chunk_num][context_in_chunk as usize]
    }

    /// Get the context number in the split query chunk. This function is basically doing the reverse
    /// lookup that get_absolute_context does
    pub fn get_context_in_chunk(&self, chunk_num: usize, absolute_context: i32) -> i32 {
        self.m_ContextsPerChunk[chunk_num].iter().position(|c| *c == absolute_context).map_or(kInvalidContext, |i| i as i32)
    }

    /// Get the chunk number where context_in_chunk starts (i.e.: location of its first chunk).
    pub fn get_starting_chunk(&self, mut curr_chunk: usize, context_in_chunk: i32) -> i32 {
        let absolute_context = self.get_absolute_context(curr_chunk, context_in_chunk);
        if absolute_context == kInvalidContext {
            return kInvalidContext;
        }

        let mut retval = curr_chunk;
        while curr_chunk > 0 {
            curr_chunk -= 1;
            if self.get_context_in_chunk(curr_chunk, absolute_context) == kInvalidContext {
                break;
            }
            retval = curr_chunk;
        }
        retval as i32
    }
}

/// Auxiliary class to determine information about the query that was split into chunks.
pub struct CQueryDataPerChunk {
    /// Program type
    m_Program: EBlastProgramType,
    /// List of query indices per chunk
    m_QueryIndicesPerChunk: Vec<Vec<usize>>,
    /// Lengths of the queries
    m_QueryLengths: Vec<usize>,
    /// Lists the last chunk where the query can be found
    m_LastChunkForQueryCache: Vec<i32>,
}

const kUninitialized: i32 = -1;

impl CQueryDataPerChunk {
    pub fn new(sqb: &CSplitQueryBlk, program: EBlastProgramType, local_query_data: &dyn ILocalQueryData) -> Result<Self, CException> {
        let kNumChunks = sqb.get_num_chunks();
        let mut m_QueryIndicesPerChunk = Vec::with_capacity(kNumChunks);

        let mut global_query_indices = BTreeSet::new();
        for i in 0..kNumChunks {
            let query_indices = sqb.get_query_indices(i)?;
            global_query_indices.extend(query_indices.iter().copied());
            m_QueryIndicesPerChunk.push(query_indices);
        }

        let m_QueryLengths = global_query_indices.iter().map(|i| local_query_data.get_seq_length(*i)).collect::<Result<Vec<_>, _>>()?;
        let m_LastChunkForQueryCache = vec![kUninitialized; m_QueryLengths.len()];
        Ok(CQueryDataPerChunk { m_Program: program, m_QueryIndicesPerChunk, m_QueryLengths, m_LastChunkForQueryCache })
    }

    /// `GetQueryLength(size_t chunk_num, int context_in_chunk)`: get the length of the query
    pub fn get_query_length_in_chunk(&self, chunk_num: usize, context_in_chunk: i32) -> usize {
        let pos = self.x_context_in_chunk_to_query_index(context_in_chunk);
        self.get_query_length(self.m_QueryIndicesPerChunk[chunk_num][pos] as i32)
    }

    /// Get the length of the query
    pub fn get_query_length(&self, global_query_index: i32) -> usize {
        self.m_QueryLengths[global_query_index as usize]
    }

    /// get the last chunk where query identified with global_query_index is found
    pub fn get_last_chunk(&mut self, global_query_index: i32) -> i32 {
        let mut found = false;
        let mut retval = self.m_LastChunkForQueryCache[global_query_index as usize];
        if retval != kUninitialized {
            return retval;
        }

        for (i, indices) in self.m_QueryIndicesPerChunk.iter().enumerate() {
            if !indices.contains(&(global_query_index as usize)) {
                if found {
                    break;
                }
                continue;
            }
            found = true;
            retval = i as i32;
        }
        if !found {
            return -1;
        }
        self.m_LastChunkForQueryCache[global_query_index as usize] = retval;
        retval
    }

    /// `GetLastChunk(size_t chunk_num, int context_in_chunk)`: get the last chunk where query
    /// identified with these arguments is found
    pub fn get_last_chunk_in_chunk(&mut self, chunk_num: usize, context_in_chunk: i32) -> i32 {
        let pos = self.x_context_in_chunk_to_query_index(context_in_chunk);
        self.get_last_chunk(self.m_QueryIndicesPerChunk[chunk_num][pos] as i32)
    }

    /// Convert a context in a chunk to a query index (within the chunk)
    fn x_context_in_chunk_to_query_index(&self, context_in_chunk: i32) -> usize {
        let retval = unsafe { blast_get_query_index_from_context(context_in_chunk, self.m_Program) };
        debug_assert!(retval != -1);
        retval as usize
    }
}
