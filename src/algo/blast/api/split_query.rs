//! algo/blast/api/split_query (`split_query.hpp`, `split_query_cxx.cpp`): splitting of queries into chunks.
//!
//! Left out: `operator<<`, which only prints traces of debug builds.
use super::blast_options::CBlastOptions;
use super::blast_setup::{blast_setup_get_strand, get_number_of_contexts};
use super::local_blast::split_query_get_chunk_size;
use super::objmgr_query_data::CObjMgr_QueryFactory;
use super::query_data::{ILocalQueryData, IQueryFactory};
use super::split_query_aux_priv::*;
use super::split_query_blk::{CSplitQueryBlk, TChunkRange};
use super::sseqloc::{CBlastQueryVector, CBlastSearchQuery};
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_def::{CODON_LENGTH, NUM_FRAMES, NUM_STRANDS};
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::ncbi_std::INT4_MAX;
use crate::algo::blast::core::split_query::kInvalidContext;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::seq::seqlocinfo::{TMaskedQueryRegions, TSeqLocInfoVector};
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objmgr::scope::CScope;
use std::sync::Arc;

/// Class responsible for splitting query sequences and providing data to the BLAST search class to
/// search a given chunk
pub struct CQuerySplitter {
    /// Source of query sequence data
    m_QueryFactory: Arc<dyn IQueryFactory>,
    /// BLAST options
    m_Options: Arc<CBlastOptions>,
    /// Number of chunks
    m_NumChunks: u32,
    /// The structure that will be used to combine results from different chunks
    m_SplitBlk: Option<Arc<CSplitQueryBlk>>,
    /// Vector of query factories, each element represents a chunk
    m_QueryChunkFactories: Vec<Arc<dyn IQueryFactory>>,
    /// The original query data
    m_LocalQueryData: Arc<dyn ILocalQueryData>,
    /// Total length of the concatenated query
    m_TotalQueryLength: usize,
    /// Size of the query chunk
    m_ChunkSize: usize,
    /// Scopes from the full query
    m_Scopes: Vec<CScope>,
    /// User specified masks from the full query
    m_UserSpecifiedMasks: TSeqLocInfoVector,
    /// Vector of query vectors, each element represents a chunk
    m_SplitQueriesInChunk: Vec<Option<CBlastQueryVector>>,
}

/// Auxiliary function to assign the split query's Seq-interval so that it's constrained within the
/// chunk boundaries
fn s_set_split_query_seq_interval(chunk: &TChunkRange, query_range: &TChunkRange, query_offset: i32, interval: &mut CSeq_interval) {
    debug_assert!(chunk.intersecting_with(query_range));
    let qstart = chunk.get_from().wrapping_sub(query_range.get_from()) as i32;
    let qend = chunk.get_to_open().wrapping_sub(query_range.get_to_open()) as i32;

    interval.from = (qstart.max(0) + query_offset) as u32;
    interval.to = if qend >= 0 { query_range.get_to_open() } else { chunk.get_to_open() } - query_range.get_from() + query_offset as u32;

    // Note subtraction, as Seq-intervals are assumed to be open/inclusive
    interval.to = interval.to.wrapping_sub(1);
}

/// Adds the necessary shift to the context to record the query contexts for the query chunks
fn s_add_shift(context: u32, shift: i32) -> u32 {
    debug_assert!((3..=5).contains(&context));
    match shift {
        0 => context,
        1 => {
            if context == 3 { 5 } else { context - 1 }
        }
        -1 => {
            if context == 5 { 3 } else { context + 1 }
        }
        _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
    }
}

/// Retrieve the shift for the negative strand
fn s_get_shift_for_translated_neg_strand(query_length: usize) -> i32 {
    match query_length % CODON_LENGTH as usize {
        1 => -1,
        2 => 1,
        _ => 0,
    }
}

/// Auxiliary function to determine if a context in the chunk belongs to the plus strand
unsafe fn s_is_plus_strand(qinfo: *const BlastQueryInfo, context_number: i32) -> bool {
    (*(*qinfo).contexts.add(context_number as usize)).frame >= 0
}

/// Get the length of the context absolute_context (i.e.: context in the full, non-split sequence) in chunk chunk_num
unsafe fn s_get_absolute_context_length(chunk_qinfo: &[*const BlastQueryInfo], chunk_num: i32, ctx_translator: &CContextTranslator, absolute_context: i32) -> usize {
    if chunk_num < 0 {
        return 0;
    }
    let pos = ctx_translator.get_context_in_chunk(chunk_num as usize, absolute_context);
    if pos != kInvalidContext {
        return (*(*chunk_qinfo[chunk_num as usize]).contexts.add(pos as usize)).query_length as usize;
    }
    0
}

/// The part of both functions that compute context offsets where the lengths of the chunks before count.
unsafe fn s_get_correction(chunk_qinfo: &[*const BlastQueryInfo], chunk_num: usize, ctx: i32, starting_chunk: i32, absolute_context: i32, ctx_translator: &CContextTranslator, global_qinfo: *const BlastQueryInfo, kOverlap: usize) -> usize {
    let mut c = chunk_num as i32;
    if s_is_plus_strand(chunk_qinfo[chunk_num], ctx) {
        // corrections for the contexts corresponding to the plus strand
        let mut correction = 0usize;
        while c != starting_chunk {
            let prev_len = s_get_absolute_context_length(chunk_qinfo, c - 1, ctx_translator, absolute_context);
            let curr_len = s_get_absolute_context_length(chunk_qinfo, c, ctx_translator, absolute_context);
            let overlap = kOverlap.min(curr_len);
            correction = correction.wrapping_add(prev_len - overlap.min(prev_len));
            c -= 1;
        }
        correction
    } else {
        // corrections for the contexts corresponding to the negative strand
        let mut subtrahend = 0usize;
        while c >= starting_chunk && c >= 0 {
            let prev_len = s_get_absolute_context_length(chunk_qinfo, c - 1, ctx_translator, absolute_context);
            let curr_len = s_get_absolute_context_length(chunk_qinfo, c, ctx_translator, absolute_context);
            let overlap = kOverlap.min(curr_len);
            subtrahend = subtrahend.wrapping_add(curr_len - overlap.min(prev_len));
            c -= 1;
        }
        ((*(*global_qinfo).contexts.add(absolute_context as usize)).query_length as usize).wrapping_sub(subtrahend)
    }
}

impl CQuerySplitter {
    pub fn new(query_factory: Arc<dyn IQueryFactory>, options: Arc<CBlastOptions>) -> Result<Self, CException> {
        let mut m_ChunkSize = split_query_get_chunk_size(options.get_program())?;
        let m_LocalQueryData = query_factory.make_local_query_data(&options)?;
        let m_TotalQueryLength = m_LocalQueryData.get_sum_of_sequence_lengths()?;
        let mut m_NumChunks = split_query_calculate_num_chunks(options.get_program_type(), &mut m_ChunkSize, m_TotalQueryLength, m_LocalQueryData.get_num_queries())?;
        // query splitting is not supported for ungapped alignments
        if !options.get_gapped_mode() {
            m_NumChunks = 1;
        }
        let mut retval = CQuerySplitter {
            m_QueryFactory: query_factory,
            m_Options: options,
            m_NumChunks,
            m_SplitBlk: None,
            m_QueryChunkFactories: vec![],
            m_LocalQueryData,
            m_TotalQueryLength,
            m_ChunkSize,
            m_Scopes: vec![],
            m_UserSpecifiedMasks: TSeqLocInfoVector::default(),
            m_SplitQueriesInChunk: vec![],
        };
        retval.x_extract_cscopes_and_masks()?;
        Ok(retval)
    }

    /// Returns the chunk size (in bases/residues)
    pub fn get_chunk_size(&self) -> usize {
        self.m_ChunkSize
    }

    /// Returns the number of chunks the query/queries will be split into
    pub fn get_number_of_chunks(&self) -> u32 {
        self.m_NumChunks
    }

    /// Determines whether the query sequence(s) are split or not
    pub fn is_query_split(&self) -> bool {
        self.get_number_of_chunks() > 1
    }

    /// Extract the scopes and user specified masks from the query factory
    fn x_extract_cscopes_and_masks(&mut self) -> Result<(), CException> {
        debug_assert!(self.m_Scopes.is_empty());
        debug_assert!(self.m_UserSpecifiedMasks.is_empty());

        let num_queries = self.m_LocalQueryData.get_num_queries();
        if let Some(objmgr_qf) = self.m_QueryFactory.as_obj_mgr() {
            // extract the scopes and masks ...
            self.m_Scopes = objmgr_qf.extract_scopes();
            self.m_UserSpecifiedMasks = objmgr_qf.extract_user_specified_masks()?;
            debug_assert!(self.m_Scopes.len() == num_queries);
        } else {
            // Without scopes, we can't split the query as we depend on them to fetch the sequence data
            self.m_NumChunks = 1;
            self.m_UserSpecifiedMasks = vec![TMaskedQueryRegions::default(); num_queries];
        }
        debug_assert!(self.m_UserSpecifiedMasks.len() == num_queries);
        Ok(())
    }

    /// Compute the ranges of the chunks and store them in the m_SplitBlk
    fn x_compute_chunk_ranges(&self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        let mut chunk_start = 0usize;
        let program = self.m_Options.get_program_type();
        let kOverlapSize = split_query_get_overlap_chunk_size(program)?;
        for chunk_num in 0..self.m_NumChunks as usize {
            let mut chunk_end = chunk_start.wrapping_add(self.m_ChunkSize);

            // if the chunk end is larger than the sequence ...
            // ... or this is the last chunk and it didn't reach the end of the sequence
            if chunk_end >= self.m_TotalQueryLength || (chunk_end < self.m_TotalQueryLength && chunk_num + 1 == self.m_NumChunks as usize) {
                // ... assign this chunk's end to the end of the sequence
                chunk_end = self.m_TotalQueryLength;
            }

            split_blk.set_chunk_bounds(chunk_num, &TChunkRange::open(chunk_start as u32, chunk_end as u32))?;

            chunk_start = chunk_start.wrapping_add(self.m_ChunkSize.wrapping_sub(kOverlapSize));
            if chunk_start > self.m_TotalQueryLength || chunk_end == self.m_TotalQueryLength {
                break;
            }
        }

        // For purposes of having an accurate overlap size when stitching back HSPs, the overlap size
        // for translated queries is in protein units
        let kOverlap = if blast_query_is_translated(program) != 0 { kOverlapSize / CODON_LENGTH as usize } else { kOverlapSize };
        split_blk.set_chunk_overlap_size(kOverlap);
        Ok(())
    }

    /// Computes the query indices which correspond to each chunk, and the query vectors of the chunks
    fn x_compute_query_indices_for_chunks(&mut self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        let query_data = &self.m_LocalQueryData;
        let kNumQueries = query_data.get_num_queries();
        let kProgram = self.m_Options.get_program_type();
        let kStrandOption = self.m_Options.get_strand_option();

        // Build vector of query ranges along the concatenated query
        let mut query_ranges = Vec::with_capacity(kNumQueries);
        query_ranges.push(TChunkRange::open(0, query_data.get_seq_length(0)? as u32));
        for i in 1..kNumQueries {
            let query_start = query_ranges[i - 1].get_to() + 1;
            let query_end = query_start + query_data.get_seq_length(i)? as u32;
            query_ranges.push(TChunkRange::open(query_start, query_end));
        }

        self.m_SplitQueriesInChunk = (0..self.m_NumChunks).map(|_| None).collect();

        for chunk_num in 0..self.m_NumChunks as usize {
            let chunk = split_blk.get_chunk_bounds(chunk_num)?;

            // FIXME: can be optimized to avoid examining those that have already been assigned to a given chunk
            for (qindex, query_range) in query_ranges.iter().enumerate() {
                if !chunk.intersecting_with(query_range) {
                    continue;
                }
                split_blk.add_query_to_chunk(chunk_num, qindex as i32)?;
                let queries_in_chunk = self.m_SplitQueriesInChunk[chunk_num].get_or_insert_with(CBlastQueryVector::new);

                // Build the split query seqloc for this query
                let query_seqloc = query_data.get_seq_loc(qindex)?;
                let mut split_query_loc = CSeq_interval::default();
                let q_sl_offset = match &*query_seqloc {
                    CSeq_loc::e_Int(int) => int.from as i32,
                    _ => 0,
                };
                s_set_split_query_seq_interval(&chunk, query_range, q_sl_offset.max(0), &mut split_query_loc);
                split_query_loc.id = deref(query_seqloc.get_id())?.clone();
                split_query_loc.strand = Some(blast_setup_get_strand(&query_seqloc, kProgram, kStrandOption)?);

                // retrieve the split mask corresponding to this chunk of the query
                let mut mask_query_loc = CSeq_interval::default();
                s_set_split_query_seq_interval(&chunk, query_range, 0, &mut mask_query_loc);
                let split_mask = self.m_UserSpecifiedMasks[qindex].restrict_to_seq_int(&mask_query_loc);

                // retrieve the scope to retrieve this query
                let scope = self.m_Scopes[qindex].clone();

                // our split query chunk :)
                let split_query = CBlastSearchQuery::with_mask(Arc::new(CSeq_loc::e_Int(split_query_loc)), scope, split_mask)?;
                queries_in_chunk.add_query(Arc::new(split_query));
            }
        }
        Ok(())
    }

    /// Computes the query contexts which correspond to each chunk
    fn x_compute_query_contexts_for_chunks(&self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        let kProgram = self.m_Options.get_program_type();
        let kNumContexts = get_number_of_contexts(kProgram)?;
        let kStrandOption = self.m_Options.get_strand_option();
        let translated = blast_query_is_translated(kProgram) != 0;
        let mut qdpc = if translated { Some(CQueryDataPerChunk::new(split_blk, kProgram, &*self.m_LocalQueryData)?) } else { None };

        for chunk_num in 0..self.m_NumChunks as usize {
            for query in split_blk.get_query_indices(chunk_num)? {
                let sl = self.m_LocalQueryData.get_seq_loc(query)?;
                let kStrand = blast_setup_get_strand(&sl, kProgram, kStrandOption)?;
                let first_context = kNumContexts.wrapping_mul(query as u32);

                if let Some(qdpc) = &mut qdpc {
                    let qlength = qdpc.get_query_length(query as i32);
                    let last_query_chunk = qdpc.get_last_chunk(query as i32);
                    debug_assert!(last_query_chunk != -1);
                    let shift = s_get_shift_for_translated_neg_strand(qlength);

                    for ctx in 0..kNumContexts {
                        // handle the plus strand...
                        let context = if (ctx % NUM_FRAMES as u32) < CODON_LENGTH as u32 {
                            if kStrand == eNa_strand_minus { kInvalidContext } else { (first_context + ctx) as i32 }
                        } else if kStrand == eNa_strand_plus {
                            // handle the negative strand
                            kInvalidContext
                        } else if chunk_num as i32 == last_query_chunk {
                            // last chunk doesn't have shift
                            (first_context + ctx) as i32
                        } else {
                            (first_context + s_add_shift(ctx, shift)) as i32
                        };
                        split_blk.add_context_to_chunk(chunk_num, context)?;
                    }
                } else if blast_query_is_nucleotide(kProgram) != 0 {
                    for ctx in 0..kNumContexts {
                        // handle the plus strand, or the negative strand
                        let other_strand = if ctx % NUM_STRANDS as u32 == 0 { eNa_strand_minus } else { eNa_strand_plus };
                        let context = if kStrand == other_strand { kInvalidContext } else { (first_context + ctx) as i32 };
                        split_blk.add_context_to_chunk(chunk_num, context)?;
                    }
                } else if blast_query_is_protein(kProgram) != 0 {
                    split_blk.add_context_to_chunk(chunk_num, first_context as i32)?;
                } else {
                    ncbi_toolkit::corelib::ncbiexpt::abort();
                }
            }
        }
        Ok(())
    }

    /// Compute the context offsets for each of the chunks
    fn x_compute_context_offsets_for_chunks(&self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        if blast_query_is_translated(self.m_Options.get_program_type()) != 0 {
            self.x_compute_context_offsets_translated_queries(split_blk)
        } else {
            self.x_compute_context_offsets_non_translated_queries(split_blk)
        }
    }

    // Record the correction needed to synchronize with the complete query all the HSPs that are found
    // when this query chunk is searched
    fn x_compute_context_offsets_non_translated_queries(&self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        debug_assert!(!self.m_QueryChunkFactories.is_empty());
        let kProgram = self.m_Options.get_program_type();
        let global_qinfo = self.m_LocalQueryData.get_query_info()?;
        let kOverlap = split_query_get_overlap_chunk_size(kProgram)?;
        let ctx_translator = CContextTranslator::new(split_blk)?;
        let mut chunk_qinfo: Vec<*const BlastQueryInfo> = vec![core::ptr::null(); self.m_NumChunks as usize];

        for chunk_num in 0..self.m_NumChunks as usize {
            let chunk_qd = self.m_QueryChunkFactories[chunk_num].make_local_query_data(&self.m_Options)?;
            // BlastQueryInfo is the property of the query data, which its factory keeps
            chunk_qinfo[chunk_num] = chunk_qd.get_query_info()?;
            let (first_context, last_context) = unsafe { ((*chunk_qinfo[chunk_num]).first_context, (*chunk_qinfo[chunk_num]).last_context) };

            // In case the first context differs from 0, for consistency with the other data returned by this class...
            for _ in 0..first_context {
                split_blk.add_context_offset_to_chunk(chunk_num, INT4_MAX)?;
            }

            for ctx in first_context..=last_context {
                let starting_chunk = ctx_translator.get_starting_chunk(chunk_num, ctx);
                let absolute_context = ctx_translator.get_absolute_context(chunk_num, ctx);
                if absolute_context == kInvalidContext || starting_chunk == kInvalidContext {
                    split_blk.add_context_offset_to_chunk(chunk_num, INT4_MAX)?;
                    continue;
                }
                let correction = unsafe { s_get_correction(&chunk_qinfo, chunk_num, ctx, starting_chunk, absolute_context, &ctx_translator, global_qinfo, kOverlap) };
                split_blk.add_context_offset_to_chunk(chunk_num, correction as i32)?;
            }
        }
        Ok(())
    }

    fn x_compute_context_offsets_translated_queries(&self, split_blk: &mut CSplitQueryBlk) -> Result<(), CException> {
        debug_assert!(!self.m_QueryChunkFactories.is_empty());
        let kProgram = self.m_Options.get_program_type();
        let global_qinfo = self.m_LocalQueryData.get_query_info()?;
        let kOverlap = split_query_get_overlap_chunk_size(kProgram)? / CODON_LENGTH as usize;
        let ctx_translator = CContextTranslator::new(split_blk)?;
        let mut qdpc = CQueryDataPerChunk::new(split_blk, kProgram, &*self.m_LocalQueryData)?;
        let mut chunk_qinfo: Vec<*const BlastQueryInfo> = vec![core::ptr::null(); self.m_NumChunks as usize];
        let codon = CODON_LENGTH as usize;
        let last_offset = |split_blk: &CSplitQueryBlk, chunk_num| split_blk.get_context_offsets(chunk_num).map(|o| *o.last().unwrap());

        for chunk_num in 0..self.m_NumChunks as usize {
            let chunk_qd = self.m_QueryChunkFactories[chunk_num].make_local_query_data(&self.m_Options)?;
            // BlastQueryInfo is the property of the query data, which its factory keeps
            chunk_qinfo[chunk_num] = chunk_qd.get_query_info()?;
            let (first_context, last_context) = unsafe { ((*chunk_qinfo[chunk_num]).first_context, (*chunk_qinfo[chunk_num]).last_context) };

            // In case the first context differs from 0, for consistency with the other data returned by this class...
            for _ in 0..first_context {
                split_blk.add_context_offset_to_chunk(chunk_num, INT4_MAX)?;
            }

            for ctx in first_context..=last_context {
                let starting_chunk = ctx_translator.get_starting_chunk(chunk_num, ctx);
                let absolute_context = ctx_translator.get_absolute_context(chunk_num, ctx);
                let last_query_chunk = qdpc.get_last_chunk_in_chunk(chunk_num, ctx);
                if absolute_context == kInvalidContext || starting_chunk == kInvalidContext {
                    split_blk.add_context_offset_to_chunk(chunk_num, INT4_MAX)?;
                    continue;
                }

                let plus = unsafe { s_is_plus_strand(chunk_qinfo[chunk_num], ctx) };
                let frame_index = ctx % NUM_FRAMES as i32;
                let length_remainder = qdpc.get_query_length_in_chunk(chunk_num, ctx) % codon;

                let correction = if !plus && chunk_num as i32 == last_query_chunk && frame_index >= 3 {
                    // The corrections for the contexts corresponding to the negative strand in the last
                    // chunk are all 0
                    0
                } else if plus && (frame_index == 1 || frame_index == 2) {
                    // The corrections for the contexts corresponding to the plus strand are always the same
                    last_offset(split_blk, chunk_num)?
                } else if length_remainder == 0 && frame_index != 0 && frame_index != 3 {
                    // If the query length is divisible by CODON_LENGTH, the corrections for all contexts
                    // corresponding to a given strand are the same
                    last_offset(split_blk, chunk_num)?
                } else if length_remainder == 1 && !plus && frame_index == 4 {
                    // If the query length % CODON_LENGTH == 1, the corrections for the first two contexts of
                    // the negative strand are the same, and the correction for the last context is one more
                    last_offset(split_blk, chunk_num)?
                } else if length_remainder == 1 && !plus && frame_index == 5 {
                    last_offset(split_blk, chunk_num)? + 1
                } else if length_remainder == 2 && !plus && frame_index == 4 {
                    // If the query length % CODON_LENGTH == 2, the corrections for the last two contexts of
                    // the negative strand are the same, which is one more than the first context
                    last_offset(split_blk, chunk_num)? + 1
                } else if length_remainder == 2 && !plus && frame_index == 5 {
                    last_offset(split_blk, chunk_num)?
                } else {
                    unsafe { s_get_correction(&chunk_qinfo, chunk_num, ctx, starting_chunk, absolute_context, &ctx_translator, global_qinfo, kOverlap) }
                };
                split_blk.add_context_offset_to_chunk(chunk_num, correction as i32)?;
            }
        }
        Ok(())
    }

    /// Split the query (if applicable)
    pub fn split(&mut self) -> Result<Arc<CSplitQueryBlk>, CException> {
        if let Some(split_blk) = &self.m_SplitBlk {
            return Ok(split_blk.clone());
        }

        let mut split_blk = CSplitQueryBlk::new(self.m_NumChunks, self.m_Options.get_gapped_mode())?;

        if self.m_NumChunks == 1 {
            self.m_QueryChunkFactories.push(self.m_QueryFactory.clone());
        } else {
            self.x_compute_chunk_ranges(&mut split_blk)?;
            self.x_compute_query_indices_for_chunks(&mut split_blk)?;
            self.x_compute_query_contexts_for_chunks(&mut split_blk)?;
            for queries in std::mem::take(&mut self.m_SplitQueriesInChunk) {
                self.m_QueryChunkFactories.push(Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(deref(queries)?))?));
            }
            self.x_compute_context_offsets_for_chunks(&mut split_blk)?;
        }
        let split_blk = Arc::new(split_blk);
        self.m_SplitBlk = Some(split_blk.clone());
        Ok(split_blk)
    }

    /// Returns a IQueryFactory suitable for the requested chunk
    pub fn get_query_factory_for_chunk(&mut self, chunk_num: u32) -> Result<Arc<dyn IQueryFactory>, CException> {
        if chunk_num >= self.m_NumChunks {
            let msg = STR!("Invalid query chunk number: ", (chunk_num as i32).to_string(), " out of ", (self.m_NumChunks as i32).to_string());
            return Err(CException::new(file!(), line!(), "out_of_range", 0, msg));
        }
        if self.m_SplitBlk.is_none() {
            self.split()?;
        }
        Ok(self.m_QueryChunkFactories[chunk_num as usize].clone())
    }
}
