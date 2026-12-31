//! algo/blast/api/split_query_blk: which parts of the queries are in each chunk of a split query.
//!
//! Left out: `operator<<`, which only prints traces of debug builds.
use super::blast_exception::CBlastSystemException;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::ncbi_std::UINT4_MAX;
use crate::algo::blast::core::split_query::*;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::util::range::CRange;
use core::ptr::null_mut;
use libc::free;

/// Range describing a query chunk
pub type TChunkRange = CRange<TSeqPos>;

/// Wrapper class around SSplitQueryBlk structure
pub struct CSplitQueryBlk {
    m_SplitQueryBlk: *mut SSplitQueryBlk,
}

fn s_check(rv: i16, msg: &str) -> Result<(), CException> {
    if rv != 0 {
        return Err(CException::new(file!(), line!(), "runtime_error", 0, msg.into()));
    }
    Ok(())
}

/// The `len` elements of an array of the core, which is freed
unsafe fn s_take<T: Copy>(data: *mut T, len: usize) -> Vec<T> {
    if data.is_null() {
        return vec![];
    }
    let retval = core::slice::from_raw_parts(data, len).to_vec();
    free(data.cast());
    retval
}

/// The same for an array that ends with UINT4_MAX
unsafe fn s_take_terminated(data: *mut u32) -> Vec<usize> {
    let len = (0..).take_while(|&i| *data.add(i) != UINT4_MAX).count();
    s_take(data, len).into_iter().map(|x| x as usize).collect()
}

impl CSplitQueryBlk {
    /// Parametrized constructor. The original's default for `gapped_merge` is true.
    pub fn new(num_chunks: u32, gapped_merge: bool) -> Result<Self, CException> {
        let m_SplitQueryBlk = unsafe { split_query_blk_new(num_chunks, gapped_merge as u8) };
        if m_SplitQueryBlk.is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "SplitQueryBlkNew");
        }
        Ok(CSplitQueryBlk { m_SplitQueryBlk })
    }

    /// Returns the number of chunks in this split query
    pub fn get_num_chunks(&self) -> usize {
        unsafe { (*self.m_SplitQueryBlk).num_chunks as usize }
    }

    /// Returns the number of queries in a given chunk
    pub fn get_num_queries_for_chunk(&self, chunk_num: usize) -> Result<usize, CException> {
        let mut retval = 0;
        let rv = unsafe { split_query_blk_get_num_queries_for_chunk(self.m_SplitQueryBlk, chunk_num as u32, &mut retval) };
        s_check(rv, "SplitQueryBlk_GetNumQueriesForChunk")?;
        Ok(retval)
    }

    /// Get the indices of the queries contained in the requested chunk
    pub fn get_query_indices(&self, chunk_num: usize) -> Result<Vec<usize>, CException> {
        let mut query_indices: *mut u32 = null_mut();
        // Safety: the array ends with UINT4_MAX
        unsafe {
            let rv = split_query_blk_get_query_indices_for_chunk(self.m_SplitQueryBlk, chunk_num as u32, &mut query_indices);
            s_check(rv, "SplitQueryBlk_GetQueryIndicesForChunk")?;
            Ok(s_take_terminated(query_indices))
        }
    }

    /// Get the contexts of the queries contained in the requested chunk
    pub fn get_query_contexts(&self, chunk_num: usize) -> Result<Vec<i32>, CException> {
        let mut query_contexts: *mut i32 = null_mut();
        let mut num_contexts = 0u32;
        // Safety: the array has `num_contexts` elements
        unsafe {
            let rv = split_query_blk_get_query_contexts_for_chunk(self.m_SplitQueryBlk, chunk_num as u32, &mut query_contexts, &mut num_contexts);
            s_check(rv, "SplitQueryBlk_GetQueryContextsForChunk")?;
            Ok(s_take(query_contexts, num_contexts as usize))
        }
    }

    /// Get the context offsets (for correction inside the BlastHSPStreamMerge function)
    pub fn get_context_offsets(&self, chunk_num: usize) -> Result<Vec<usize>, CException> {
        let mut context_offsets: *mut u32 = null_mut();
        // Safety: the array ends with UINT4_MAX
        unsafe {
            let rv = split_query_blk_get_context_offsets_for_chunk(self.m_SplitQueryBlk, chunk_num as u32, &mut context_offsets);
            s_check(rv, "SplitQueryBlk_GetContextOffsetsForChunk")?;
            Ok(s_take_terminated(context_offsets))
        }
    }

    /// Get the boundaries of the chunk in the concatenated query
    pub fn get_chunk_bounds(&self, chunk_num: usize) -> Result<TChunkRange, CException> {
        let mut chunk_bounds = (0usize, 0usize);
        let rv = unsafe { split_query_blk_get_chunk_bounds(self.m_SplitQueryBlk, chunk_num as u32, &mut chunk_bounds.0, &mut chunk_bounds.1) };
        s_check(rv, "SplitQueryBlk_GetChunkBounds")?;
        Ok(TChunkRange::open(chunk_bounds.0 as u32, chunk_bounds.1 as u32))
    }

    /// Set the query chunk's bounds with respect to the full concatenated query
    pub fn set_chunk_bounds(&self, chunk_num: usize, chunk_range: &TChunkRange) -> Result<(), CException> {
        let rv = unsafe { split_query_blk_set_chunk_bounds(self.m_SplitQueryBlk, chunk_num as u32, chunk_range.get_from(), chunk_range.get_to_open()) };
        s_check(rv, "SplitQueryBlk_SetChunkBounds")
    }

    /// Add a query index to a given chunk
    pub fn add_query_to_chunk(&self, chunk_num: usize, query_index: i32) -> Result<(), CException> {
        let rv = unsafe { split_query_blk_add_query_to_chunk(self.m_SplitQueryBlk, query_index as u32, chunk_num as u32) };
        s_check(rv, "Failed to add query to SplitQueryBlk")
    }

    /// Add a query context (i.e.: strand or frame) to a given chunk
    pub fn add_context_to_chunk(&self, chunk_num: usize, context_index: i32) -> Result<(), CException> {
        let rv = unsafe { split_query_blk_add_context_to_chunk(self.m_SplitQueryBlk, context_index, chunk_num as u32) };
        s_check(rv, "Failed to add context to SplitQueryBlk")
    }

    /// Add a context offset (i.e.: correction needed in the BlastHSPStreamMerge function) to a given chunk
    pub fn add_context_offset_to_chunk(&self, chunk_num: usize, context_offset: i32) -> Result<(), CException> {
        let rv = unsafe { split_query_blk_add_context_offset_to_chunk(self.m_SplitQueryBlk, context_offset as u32, chunk_num as u32) };
        s_check(rv, "Failed to add context offset to SplitQueryBlk")
    }

    /// Returns the C structure managed by this object
    pub fn get_cstruct(&self) -> *mut SSplitQueryBlk {
        self.m_SplitQueryBlk
    }

    /// Set the size (in bases/residues) of the overlap between chunks
    pub fn set_chunk_overlap_size(&self, size: usize) -> Result<(), CException> {
        let rv = unsafe { split_query_blk_set_chunk_overlap_size(self.m_SplitQueryBlk, size) };
        s_check(rv, "Failed to set chunk overlap size in SplitQueryBlk")
    }

    /// Return the overlap size (in bases/residues) used for each chunk
    pub fn get_chunk_overlap_size(&self) -> usize {
        let retval = unsafe { split_query_blk_get_chunk_overlap_size(self.m_SplitQueryBlk) };
        if retval == 0 {
            err_post(eDiag_Warning, b"Query-splitting Chunk overlap size was not set");
        }
        retval
    }
}

impl Drop for CSplitQueryBlk {
    fn drop(&mut self) {
        self.m_SplitQueryBlk = unsafe { split_query_blk_free(self.m_SplitQueryBlk) };
    }
}
