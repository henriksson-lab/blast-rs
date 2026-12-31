//! algo/blast/api/split_query_blk: which parts of the queries are in each chunk of a split query.
//!
//! Left out: `operator<<`, which only prints traces of debug builds.
use super::blast_exception::CBlastSystemException;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::split_query::*;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::util::range::CRange;

pub type TChunkRange = CRange<TSeqPos>;

pub struct CSplitQueryBlk {
    m_SplitQueryBlk: SSplitQueryBlk,
}

fn s_check(rv: i16, msg: &str) -> Result<(), CException> {
    s_found((rv == 0).then_some(()), msg)
}

fn s_found<T>(value: Option<T>, msg: &str) -> Result<T, CException> {
    value.ok_or_else(|| CException::new(file!(), line!(), "runtime_error", 0, msg.into()))
}

impl CSplitQueryBlk {
    /// Parametrized constructor. The original's default for `gapped_merge` is true.
    pub fn new(num_chunks: u32, gapped_merge: bool) -> Result<Self, CException> {
        let Some(m_SplitQueryBlk) = split_query_blk_new(num_chunks, gapped_merge as u8) else {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "SplitQueryBlkNew");
        };
        Ok(CSplitQueryBlk { m_SplitQueryBlk })
    }

    /// Returns the number of chunks in this split query
    pub fn get_num_chunks(&self) -> usize {
        self.m_SplitQueryBlk.num_chunks as usize
    }

    /// Returns the number of queries in a given chunk
    pub fn get_num_queries_for_chunk(&self, chunk_num: usize) -> Result<usize, CException> {
        s_found(split_query_blk_get_num_queries_for_chunk(&self.m_SplitQueryBlk, chunk_num as u32), "SplitQueryBlk_GetNumQueriesForChunk")
    }

    /// Get the indices of the queries contained in the requested chunk
    pub fn get_query_indices(&self, chunk_num: usize) -> Result<Vec<usize>, CException> {
        let query_indices = split_query_blk_get_query_indices_for_chunk(&self.m_SplitQueryBlk, chunk_num as u32);
        Ok(s_found(query_indices, "SplitQueryBlk_GetQueryIndicesForChunk")?.iter().map(|x| *x as usize).collect())
    }

    /// Get the contexts of the queries contained in the requested chunk
    pub fn get_query_contexts(&self, chunk_num: usize) -> Result<Vec<i32>, CException> {
        let query_contexts = split_query_blk_get_query_contexts_for_chunk(&self.m_SplitQueryBlk, chunk_num as u32);
        Ok(s_found(query_contexts, "SplitQueryBlk_GetQueryContextsForChunk")?.to_vec())
    }

    /// Get the context offsets (for correction inside the BlastHSPStreamMerge function)
    pub fn get_context_offsets(&self, chunk_num: usize) -> Result<Vec<usize>, CException> {
        let context_offsets = split_query_blk_get_context_offsets_for_chunk(&self.m_SplitQueryBlk, chunk_num as u32);
        Ok(s_found(context_offsets, "SplitQueryBlk_GetContextOffsetsForChunk")?.iter().map(|x| *x as usize).collect())
    }

    /// Get the boundaries of the chunk in the concatenated query
    pub fn get_chunk_bounds(&self, chunk_num: usize) -> Result<TChunkRange, CException> {
        let (start, end) = s_found(split_query_blk_get_chunk_bounds(&self.m_SplitQueryBlk, chunk_num as u32), "SplitQueryBlk_GetChunkBounds")?;
        Ok(TChunkRange::open(start as u32, end as u32))
    }

    /// Set the query chunk's bounds with respect to the full concatenated query
    pub fn set_chunk_bounds(&mut self, chunk_num: usize, chunk_range: &TChunkRange) -> Result<(), CException> {
        let rv = split_query_blk_set_chunk_bounds(&mut self.m_SplitQueryBlk, chunk_num as u32, chunk_range.get_from(), chunk_range.get_to_open());
        s_check(rv, "SplitQueryBlk_SetChunkBounds")
    }

    /// Add a query index to a given chunk
    pub fn add_query_to_chunk(&mut self, chunk_num: usize, query_index: i32) -> Result<(), CException> {
        let rv = split_query_blk_add_query_to_chunk(&mut self.m_SplitQueryBlk, query_index as u32, chunk_num as u32);
        s_check(rv, "Failed to add query to SplitQueryBlk")
    }

    /// Add a query context (i.e.: strand or frame) to a given chunk
    pub fn add_context_to_chunk(&mut self, chunk_num: usize, context_index: i32) -> Result<(), CException> {
        let rv = split_query_blk_add_context_to_chunk(&mut self.m_SplitQueryBlk, context_index, chunk_num as u32);
        s_check(rv, "Failed to add context to SplitQueryBlk")
    }

    /// Add a context offset (i.e.: correction needed in the BlastHSPStreamMerge function) to a given chunk
    pub fn add_context_offset_to_chunk(&mut self, chunk_num: usize, context_offset: i32) -> Result<(), CException> {
        let rv = split_query_blk_add_context_offset_to_chunk(&mut self.m_SplitQueryBlk, context_offset as u32, chunk_num as u32);
        s_check(rv, "Failed to add context offset to SplitQueryBlk")
    }

    /// Returns the structure managed by this object
    pub fn get_cstruct(&self) -> &SSplitQueryBlk {
        &self.m_SplitQueryBlk
    }

    /// Set the size (in bases/residues) of the overlap between chunks
    pub fn set_chunk_overlap_size(&mut self, size: usize) {
        split_query_blk_set_chunk_overlap_size(&mut self.m_SplitQueryBlk, size);
    }

    /// Return the overlap size (in bases/residues) used for each chunk
    pub fn get_chunk_overlap_size(&self) -> usize {
        let retval = split_query_blk_get_chunk_overlap_size(&self.m_SplitQueryBlk);
        if retval == 0 {
            err_post(eDiag_Warning, b"Query-splitting Chunk overlap size was not set");
        }
        retval
    }
}
