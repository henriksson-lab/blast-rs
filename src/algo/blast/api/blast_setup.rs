//! algo/blast/api/blast_setup.hpp and blast_setup_cxx.cpp: conversion of sequences, locations and
//! masks to the structures of the C core.
//!
//! Left out, as only NCBI's unit tests call it: `FindBlastDbPath`.
use super::blast_aux::*;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::blast_options::CBlastOptions;
use super::blast_types::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_filter::*;
use crate::algo::blast::core::blast_message::eBlastSevWarning;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_setup::{blast_seq_loc_restrict_to_interval, blast_setup_validate};
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::gencode_singleton::*;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, TRUE};
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplicationAPI;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDir, CDirEntry, CFile};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::seq::CSeq_data_E_Choice;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{TOffsetPair, TSequenceRanges};
use ncbi_toolkit::util::util_misc::g_find_data_file;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::cell::Cell;
use core::ffi::{CStr, c_char};
use core::ptr::null_mut;
use libc::{calloc, free, malloc, strdup};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// `AutoPtr<Uint1, CDeleter<Uint1> >`: owner of memory allocated with malloc
pub struct TAutoUint1Ptr(Cell<*mut u8>);

unsafe impl Send for TAutoUint1Ptr {}

impl TAutoUint1Ptr {
    pub fn new(p: *mut u8) -> Self {
        TAutoUint1Ptr(Cell::new(p))
    }

    pub fn get(&self) -> *mut u8 {
        self.0.get()
    }

    /// Gives up the ownership.
    pub fn release(&self) -> *mut u8 {
        self.0.replace(null_mut())
    }
}

impl Drop for TAutoUint1Ptr {
    fn drop(&mut self) {
        unsafe { free(self.get().cast()) };
    }
}

/// Structure to store sequence data and its length for use in the CORE of BLAST
/// (it's a malloc'ed array of Uint1 and its length)
pub struct SBlastSequence {
    /// Sequence data
    pub data: TAutoUint1Ptr,
    /// Length of the buffer above (not necessarily sequence length!)
    pub length: TSeqPos,
}

impl Default for SBlastSequence {
    fn default() -> Self {
        SBlastSequence { data: TAutoUint1Ptr::new(null_mut()), length: 0 }
    }
}

impl SBlastSequence {
    /// Allocates a sequence buffer of the specified length, filled with zeros
    pub fn new(buf_len: TSeqPos) -> Result<Self, CException> {
        let data = TAutoUint1Ptr::new(unsafe { calloc(buf_len as usize, 1) }.cast());
        if data.get().is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, STR!("Failed to allocate ", (buf_len as i32).to_string(), " bytes"));
        }
        Ok(SBlastSequence { data, length: buf_len })
    }

    /// Takes ownership of `d`, which was allocated with malloc.
    pub unsafe fn from_raw(d: *mut u8, l: TSeqPos) -> Self {
        SBlastSequence { data: TAutoUint1Ptr::new(d), length: l }
    }
}

/// Allows specification of whether sentinel bytes should be used or not
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ESentinelType {
    /// Use sentinel bytes
    eSentinels,
    /// Do not use sentinel bytes
    eNoSentinels,
}
pub use ESentinelType::*;

/// Lightweight wrapper around an indexed sequence container. These sequences
/// are then used to set up internal BLAST data structures for sequence data
pub trait IBlastQuerySource {
    /// Return strand for a sequence
    fn get_strand(&self, index: i32) -> Result<ENa_strand, CException>;
    /// Return the number of elements in the sequence container
    fn size(&self) -> TSeqPos;
    /// Returns true if the container is empty, else false
    fn empty(&self) -> bool {
        self.size() == 0
    }
    /// Return the filtered (masked) regions for a sequence
    fn get_mask(&self, index: i32) -> Result<Option<Arc<CSeq_loc>>, CException>;
    /// Return the filtered (masked) regions for a sequence, one element for each frame's interval
    fn get_masked_regions(&self, index: i32) -> Result<TMaskedQueryRegions, CException>;
    /// Return the CSeq_loc associated with a sequence
    fn get_seq_loc(&self, index: i32) -> Result<Arc<CSeq_loc>, CException>;
    /// Return the sequence identifier associated with a sequence
    fn get_seq_id(&self, index: i32) -> Result<Option<&CSeq_id>, CException>;
    /// Retrieve the genetic code associated with a sequence
    fn get_genetic_code_id(&self, index: i32) -> Result<u32, CException>;
    /// Return the sequence data for a sequence; `warnings` gets warnings about invalid residues, if any.
    fn get_blast_sequence(
        &self,
        index: i32,
        encoding: EBlastEncoding,
        strand: ENa_strand,
        sentinel: ESentinelType,
        warnings: Option<&mut string>,
    ) -> Result<SBlastSequence, CException>;
    /// Return the length of a sequence
    fn get_length(&self, index: i32) -> Result<TSeqPos, CException>;
    /// Return the title of a sequence, empty if not available
    fn get_title(&self, index: i32) -> Result<string, CException>;
    /// Check if a query sequence is the first of a pair
    fn is_first_of_a_pair(&self, index: i32) -> Result<bool, CException> {
        Ok(self.get_segment_info(index)? == eFirstSegment as i32)
    }
    /// Get segment information, such as first or last segment of a multi-segment read
    fn get_segment_info(&self, index: i32) -> Result<i32, CException>;
}

/// Lightweight wrapper around sequence data which provides a CSeqVector-like interface to the data
pub trait IBlastSeqVector {
    /// Sets the encoding for the sequence data.
    /// Two encodings are really necessary: ncbistdaa and ncbi4na, both use 1 byte per residue/base
    fn set_coding(&mut self, coding: CSeq_data_E_Choice) -> Result<(), CException>;
    /// Returns the length of the sequence data (in the case of nucleotides, only one strand).
    /// Error if the size is 0.
    fn size(&self) -> Result<TSeqPos, CException> {
        let retval = self.x_size();
        if retval == 0 {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Sequence contains no data");
        }
        Ok(retval)
    }
    /// `operator[]`: allows index-based access to the sequence data
    fn at(&self, pos: TSeqPos) -> Result<u8, CException>;
    /// Retrieve strand data in one chunk; `buf` has room for the sequence length.
    unsafe fn get_strand_data(&mut self, strand: ENa_strand, buf: *mut u8) -> Result<(), CException> {
        if is_forward(strand) {
            self.x_set_plus_strand()?;
        } else {
            self.x_set_minus_strand()?;
        }
        for pos in 0..self.x_size() {
            unsafe { *buf.add(pos as usize) = self.at(pos)? };
        }
        Ok(())
    }
    /// For nucleotide sequences this instructs the implementation to convert its representation
    /// to be that of the plus strand
    fn set_plus_strand(&mut self) -> Result<(), CException> {
        self.x_set_plus_strand()?;
        *self.m_strand() = eNa_strand_plus;
        Ok(())
    }
    /// The same for the minus strand
    fn set_minus_strand(&mut self) -> Result<(), CException> {
        self.x_set_minus_strand()?;
        *self.m_strand() = eNa_strand_minus;
        Ok(())
    }
    /// Accessor for the strand currently set
    fn get_strand(&self) -> ENa_strand;
    /// Returns the compressed nucleotide data for the plus strand, still occupying one base per byte.
    fn get_compressed_plus_strand(&mut self) -> Result<SBlastSequence, CException>;

    /// Method which retrieves the size of the sequence vector, as described in `size()`
    fn x_size(&self) -> TSeqPos;
    fn x_set_plus_strand(&mut self) -> Result<(), CException>;
    fn x_set_minus_strand(&mut self) -> Result<(), CException>;
    /// Maintains the state of the strand currently saved by the implementation of this class
    fn m_strand(&mut self) -> &mut ENa_strand;
}

/// Now allows query concatenation
unsafe fn s_query_info_set_context(qinfo: *mut BlastQueryInfo, index: u32, length: u32) {
    debug_assert!(index <= (*qinfo).last_context as u32);
    let ctx = (*qinfo).contexts.add(index as usize);

    if index != 0 {
        let prev = ctx.sub(1);
        let prev_loc = (*prev).query_offset as u32;
        let prev_len = (*prev).query_length as u32;

        let shift = if prev_len != 0 { prev_len.wrapping_add(1) } else { 0 };

        (*ctx).query_offset = prev_loc.wrapping_add(shift) as i32;
        (*ctx).query_length = length as i32;
        if length == 0 {
            (*ctx).is_valid = FALSE;
        }
    } else {
        // First context
        (*ctx).query_offset = 0;
        (*ctx).query_length = length as i32;
        if length == 0 {
            (*ctx).is_valid = FALSE;
        }
    }
}

/// Internal function to choose between the strand specified in a CSeq_loc
/// (which specified the query strand) and the strand obtained
/// from the CBlastOptions
fn s_blast_setup_get_strand(seqloc_strand: ENa_strand, program: EBlastProgramType, strand_opt: ENa_strand) -> ENa_strand {
    if unsafe { blast_query_is_protein(program) } != 0 {
        return eNa_strand_unknown;
    }

    // Only if the strand specified by the options is NOT both or unknown,
    // it takes precedence over what is specified by the query's strand
    let mut retval = if strand_opt == eNa_strand_both || strand_opt == eNa_strand_unknown { seqloc_strand } else { strand_opt };
    if unsafe { blast_query_is_nucleotide(program) } != 0 && retval == eNa_strand_unknown {
        retval = eNa_strand_both;
    }
    retval
}

/// Choose between a Seq-loc specified query strand and the strand obtained from the CBlastOptions
pub fn blast_setup_get_strand(query_seqloc: &CSeq_loc, program: EBlastProgramType, strand_opt: ENa_strand) -> Result<ENa_strand, CException> {
    Ok(s_blast_setup_get_strand(query_seqloc.get_strand()?, program, strand_opt))
}

fn s_is_na(prog: EBlastProgramType) -> bool {
    prog == eBlastTypeBlastn || prog == eBlastTypeMapping
}

/// Adjust first context depending on the first query strand
unsafe fn s_adjust_first_context(
    query_info: *mut BlastQueryInfo,
    prog: EBlastProgramType,
    strand_opt: ENa_strand,
    queries: &dyn IBlastQuerySource,
) -> Result<(), CException> {
    debug_assert!(!query_info.is_null());

    let translate = blast_query_is_translated(prog) != 0;

    debug_assert!(s_is_na(prog) || translate);

    let strand = s_blast_setup_get_strand(queries.get_strand(0)?, prog, strand_opt);
    debug_assert!(strand != eNa_strand_unknown);

    // Adjust the first context if the requested strand is the minus strand
    if strand == eNa_strand_minus {
        (*query_info).first_context = if translate { 3 } else { 1 };
    }
    Ok(())
}

/// Allocates the query information structure and fills the context offsets, in case of multiple
/// queries, frames or strands. (OMF stands for Object Manager Free, as in the original.)
pub unsafe fn setup_query_info_omf(
    queries: &dyn IBlastQuerySource,
    prog: EBlastProgramType,
    strand_opt: ENa_strand,
    qinfo: *mut *mut BlastQueryInfo,
) -> Result<(), CException> {
    debug_assert!(!qinfo.is_null());
    let query_info = CBlastQueryInfo::new(blast_query_info_new(prog, queries.size() as i32));
    if query_info.get().is_null() {
        NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query info");
    }

    let k_num_contexts = get_number_of_contexts(prog)?;
    let is_na = s_is_na(prog);
    let translate = blast_query_is_translated(prog) != 0;

    if is_na || translate {
        s_adjust_first_context(query_info.get(), prog, strand_opt, queries)?;
    }

    let mut ctx_index: u32 = 0; // index into BlastQueryInfo::contexts array
    // Longest and shortest query length, to be saved in the query information structure.
    let mut max_length: u32 = 0;
    let mut min_length: u32 = INT4_MAX as u32;

    for j in 0..queries.size() as i32 {
        // Ignore exceptions in this function as they will be caught in SetupQueries_OMF
        let length = queries.get_length(j).unwrap_or(0);

        let strand = s_blast_setup_get_strand(queries.get_strand(j)?, prog, strand_opt);

        if translate {
            for i in 0..k_num_contexts {
                let prot_length = blast_get_translated_protein_length(length as usize, i) as u32;
                max_length = max_length.max(prot_length);
                min_length = min_length.min(prot_length);

                match strand {
                    eNa_strand_plus => {
                        s_query_info_set_context(query_info.get(), ctx_index + i, if i < 3 { prot_length } else { 0 });
                        min_length = 0;
                    }
                    eNa_strand_minus => {
                        s_query_info_set_context(query_info.get(), ctx_index + i, if i < 3 { 0 } else { prot_length });
                        min_length = 0;
                    }
                    eNa_strand_both | eNa_strand_unknown => s_query_info_set_context(query_info.get(), ctx_index + i, prot_length),
                    _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
                }
            }
        } else {
            max_length = max_length.max(length);
            min_length = min_length.min(length);

            if is_na {
                match strand {
                    eNa_strand_plus => {
                        s_query_info_set_context(query_info.get(), ctx_index, length);
                        s_query_info_set_context(query_info.get(), ctx_index + 1, 0);
                        min_length = 0;
                    }
                    eNa_strand_minus => {
                        s_query_info_set_context(query_info.get(), ctx_index, 0);
                        s_query_info_set_context(query_info.get(), ctx_index + 1, length);
                        min_length = 0;
                    }
                    eNa_strand_both | eNa_strand_unknown => {
                        s_query_info_set_context(query_info.get(), ctx_index, length);
                        s_query_info_set_context(query_info.get(), ctx_index + 1, length);
                    }
                    _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
                }
            } else {
                // protein
                s_query_info_set_context(query_info.get(), ctx_index, length);
            }
        }

        if blast_program_is_mapping(prog) != 0 {
            debug_assert!(!translate);
            // set flag to indicate paired reads
            let seg_flags = queries.get_segment_info(j)?;
            let contexts = (*query_info.get()).contexts;
            (*contexts.add(ctx_index as usize)).segment_flags = seg_flags;
            (*contexts.add(ctx_index as usize + 1)).segment_flags = seg_flags;
        }

        ctx_index += k_num_contexts;
    }
    (*query_info.get()).max_length = max_length;
    (*query_info.get()).min_length = min_length;

    *qinfo = query_info.release();
    Ok(())
}

/// The contexts of a strand: first one and end
fn s_compute_start_end_contexts(strand: ENa_strand, num_contexts: i32) -> (i32, i32) {
    match strand {
        eNa_strand_minus => (num_contexts / 2, num_contexts),
        eNa_strand_plus => (0, num_contexts / 2),
        eNa_strand_both => (0, num_contexts),
        _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
    }
}

/// Adds the masked regions of a query to `mask`, which takes ownership of them.
unsafe fn s_add_mask(
    prog: EBlastProgramType,
    mask: *mut BlastMaskLoc,
    query_index: i32,
    seqloc_frames: &mut CBlastQueryFilteredFrames,
    strand: ENa_strand,
    query_length: TSeqPos,
) -> Result<(), CException> {
    debug_assert!(query_index < (*mask).total_size);
    let num_contexts = get_number_of_contexts(prog)?;
    let first = (*mask).seqloc_array.add(query_index as usize * num_contexts as usize);

    if blast_query_is_translated(prog) != 0 {
        debug_assert!(seqloc_frames.query_has_multiple_frames()?);

        let (starting_context, ending_context) = s_compute_start_end_contexts(strand, num_contexts as i32);

        let dna_length = query_length;

        seqloc_frames.use_protein_coords(dna_length);

        for i in starting_context..ending_context {
            let frame = blast_context_to_frame(eBlastTypeBlastx, i as u32) as i32;
            *first.add(i as usize) = *seqloc_frames.at(frame)?;
            seqloc_frames.release(frame);
        }
    } else if blast_query_is_nucleotide(prog) != 0 && blast_program_is_phi_blast(prog) == 0 {
        let posframe = eFramePlus1;
        let negframe = eFrameMinus1;

        match strand {
            eNa_strand_plus => {
                *first = *seqloc_frames.at(posframe)?;
                seqloc_frames.release(posframe);
            }
            eNa_strand_minus => {
                *first.add(1) = *seqloc_frames.at(negframe)?;
                seqloc_frames.release(negframe);
            }
            eNa_strand_both => {
                *first = *seqloc_frames.at(posframe)?;
                *first.add(1) = *seqloc_frames.at(negframe)?;
                seqloc_frames.release(posframe);
                seqloc_frames.release(negframe);
            }
            _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
        }
    } else {
        *(*mask).seqloc_array.add(query_index as usize) = *seqloc_frames.at(0)?;
        seqloc_frames.release(0);
    }
    Ok(())
}

unsafe fn s_restrict_seq_locs_multiframe(
    frame_to_bsl: &mut CBlastQueryFilteredFrames,
    queries: &dyn IBlastQuerySource,
    query_index: i32,
    qinfo: *const BlastQueryInfo,
) -> Result<(), CException> {
    let frames = frame_to_bsl.list_frames().clone();

    let k_num_frames = frame_to_bsl.get_num_frames();
    debug_assert!(k_num_frames != 0);
    let first_ctx = k_num_frames as i32 * query_index;
    let last_ctx = k_num_frames as i32 * (query_index + 1);

    for seqloc_frame in frames {
        let bsl = frame_to_bsl.at(seqloc_frame)?;

        for ci in first_ctx..=last_ctx {
            let ctx = (*qinfo).contexts.add(ci as usize);
            debug_assert!((*ctx).query_index == query_index);

            if (*ctx).frame as i32 == seqloc_frame {
                let qseqloc = queries.get_seq_loc(query_index)?;

                blast_seq_loc_restrict_to_interval(
                    bsl,
                    qseqloc.get_start(eExtreme_Positional)? as i32,
                    qseqloc.get_stop(eExtreme_Positional)? as i32,
                );
                break;
            }
        }
    }
    Ok(())
}

unsafe fn s_get_restricted_blast_seq_locs(
    queries: &dyn IBlastQuerySource,
    query_index: i32,
    qinfo: *const BlastQueryInfo,
    program: EBlastProgramType,
) -> Result<CBlastQueryFilteredFrames, CException> {
    let mqr = queries.get_masked_regions(query_index)?;

    let mut frame_to_bsl = CBlastQueryFilteredFrames::from_regions(program, &mqr)?;

    if !frame_to_bsl.empty() {
        if frame_to_bsl.query_has_multiple_frames()? {
            s_restrict_seq_locs_multiframe(&mut frame_to_bsl, queries, query_index, qinfo)?;
        } else {
            let qseqloc = queries.get_seq_loc(query_index)?;
            blast_seq_loc_restrict_to_interval(
                frame_to_bsl.at(0)?,
                qseqloc.get_start(eExtreme_Positional)? as i32,
                qseqloc.get_stop(eExtreme_Positional)? as i32,
            );
        }
    }
    Ok(frame_to_bsl)
}

/// Mark the contexts corresponding to the query with query_index as invalid
unsafe fn s_invalidate_query_contexts(qinfo: *mut BlastQueryInfo, query_index: i32) {
    debug_assert!(!qinfo.is_null());
    for i in (*qinfo).first_context..=(*qinfo).last_context {
        let ctx = (*qinfo).contexts.add(i as usize);
        if (*ctx).query_index == query_index {
            (*ctx).is_valid = FALSE;
        }
    }
}

/// The part of `setup_queries_omf` for one query; an error becomes a warning for it.
unsafe fn x_setup_query(
    queries: &dyn IBlastQuerySource,
    index: i32,
    ctx_index: u32,
    qinfo: *mut BlastQueryInfo,
    prog: EBlastProgramType,
    strand_opt: ENa_strand,
    encoding: EBlastEncoding,
    buf: *mut u8,
    mask: *mut BlastMaskLoc,
    messages: &mut TQueryMessages,
) -> Result<(), CException> {
    let is_na = s_is_na(prog);
    let translate = blast_query_is_translated(prog) != 0;
    let k_num_contexts = get_number_of_contexts(prog)?;

    let mut strand = s_blast_setup_get_strand(queries.get_strand(index)?, prog, strand_opt);
    if (is_na || translate) && strand == eNa_strand_unknown {
        strand = eNa_strand_both;
    }

    let mut frame_to_bsl = s_get_restricted_blast_seq_locs(queries, index, qinfo, prog)?;

    // Set the id if this is possible
    if let Some(id) = queries.get_seq_id(index)? {
        let k_title = queries.get_title(index)?;
        let mut query_id = id.get_seq_id_string(false);
        if !k_title.is_empty() {
            query_id.push(b' ');
            query_id.extend(k_title);
        }
        // Consider cutting off a long title
        if query_id.len() > 35 {
            query_id.truncate(25);
            query_id.extend(b".. ");
        }
        messages.set_query_id(query_id);
    }

    if translate {
        debug_assert!(strand == eNa_strand_both || strand == eNa_strand_plus || strand == eNa_strand_minus);
        debug_assert!(blast_query_is_translated(prog) != 0);

        let genetic_code_id = queries.get_genetic_code_id(index)?;
        let mut gc = gen_code_singleton_find(genetic_code_id);
        if gc.is_null() {
            let gc_str = find_genetic_code(genetic_code_id as i32)?;
            gen_code_singleton_add(genetic_code_id, gc_str.as_ref().map_or(core::ptr::null(), |x| x.as_ptr()));
            gc = gen_code_singleton_find(genetic_code_id);
            debug_assert!(!gc.is_null());
        }

        // Get both strands of the original nucleotide sequence with sentinels
        let sequence = queries.get_blast_sequence(index, encoding, strand, eSentinels, None)?;

        let na_length = queries.get_length(index)? as i32;
        let mut seqbuf_rev: *mut u8 = null_mut(); // negative strand
        if strand == eNa_strand_both {
            seqbuf_rev = sequence.data.get().offset(na_length as isize + 1);
        } else if strand == eNa_strand_minus {
            seqbuf_rev = sequence.data.get();
        }

        // Populate the sequence buffer
        for i in 0..k_num_contexts {
            let ctx = (*qinfo).contexts.add((ctx_index + i) as usize);
            if (*ctx).query_length <= 0 {
                continue;
            }

            let offset = (*ctx).query_offset;
            blast_get_translation(sequence.data.get().add(1), seqbuf_rev, na_length, (*ctx).frame as i16, buf.offset(offset as isize), gc);
        }
    } else if is_na {
        debug_assert!(strand == eNa_strand_both || strand == eNa_strand_plus || strand == eNa_strand_minus);

        let sequence = queries.get_blast_sequence(index, encoding, strand, eSentinels, None)?;

        let idx = if strand == eNa_strand_minus { ctx_index + 1 } else { ctx_index };

        let offset = (*(*qinfo).contexts.add(idx as usize)).query_offset;
        core::ptr::copy_nonoverlapping(sequence.data.get(), buf.offset(offset as isize), sequence.length as usize);
    } else {
        let mut warnings = string::new();
        let sequence = queries.get_blast_sequence(index, encoding, eNa_strand_unknown, eSentinels, Some(&mut warnings))?;

        let offset = (*(*qinfo).contexts.add(ctx_index as usize)).query_offset;
        core::ptr::copy_nonoverlapping(sequence.data.get(), buf.offset(offset as isize), sequence.length as usize);
        if !warnings.is_empty() {
            messages.push(Arc::new(CSearchMessage::new(eBlastSevWarning, index, warnings)));
        }
    }

    let qlen = blast_query_info_get_query_length(qinfo, prog, index) as TSeqPos;

    // s_AddMask releases the elements of frame_to_bsl that it uses; the rest are freed by frame_to_bsl.
    s_add_mask(prog, mask, index, &mut frame_to_bsl, strand, qlen)
}

/// Populates BLAST_SequenceBlk with sequence data for use in CORE BLAST
pub unsafe fn setup_queries_omf(
    queries: &dyn IBlastQuerySource,
    qinfo: *mut BlastQueryInfo,
    seqblk: *mut *mut BLAST_SequenceBlk,
    prog: EBlastProgramType,
    strand_opt: ENa_strand,
    messages: &mut TSearchMessages,
) -> Result<(), CException> {
    debug_assert!(!seqblk.is_null());
    debug_assert!(!queries.empty());
    if messages.len() != queries.size() as usize {
        messages.resize(queries.size() as usize, TQueryMessages::default());
    }

    let encoding = get_query_encoding(prog);

    let buflen = query_info_get_seq_buf_len(qinfo) as i32;
    let buf = TAutoUint1Ptr::new(calloc((buflen + 1) as usize, 1).cast());

    if buf.get().is_null() {
        NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query sequence buffer");
    }

    let mut ctx_index: u32 = 0; // index into context_offsets array
    let k_num_contexts = get_number_of_contexts(prog)?;

    let mask = CBlastMaskLoc::new(blast_mask_loc_new((*qinfo).num_queries * k_num_contexts as i32));

    for index in 0..queries.size() as i32 {
        let msg = &mut messages[index as usize];
        if let Err(e) = x_setup_query(queries, index, ctx_index, qinfo, prog, strand_opt, encoding, buf.get(), mask.get(), msg) {
            // FIXME: is that so?
            msg.push(Arc::new(CSearchMessage::new(eBlastSevWarning, index, e.get_msg().clone())));
            s_invalidate_query_contexts(qinfo, index);
        }

        ctx_index += k_num_contexts;
    }

    if blast_seq_blk_new(seqblk) < 0 {
        NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Query sequence block");
    }

    // Validate that at least one query context is valid
    if blast_setup_validate(qinfo, core::ptr::null()) != 0 && messages.has_messages() {
        NCBI_THROW!(CBlastException, eSetup, messages.to_string());
    }

    blast_seq_blk_set_sequence(*seqblk, buf.release(), buflen - 2);

    (**seqblk).lcase_mask = mask.release();
    (**seqblk).lcase_mask_allocated = TRUE;
    Ok(())
}

fn s_seq_loc2_masked_subj_ranges(
    slp: Option<&CSeq_loc>,
    range: &CSeq_loc,
    total_length: i32,
    output: &mut TSequenceRanges,
) -> Result<(), CException> {
    output.clear();
    debug_assert!(matches!(range, CSeq_loc::e_Int(_) | CSeq_loc::e_Whole(_)));
    let (offset, length) = match range {
        CSeq_loc::e_Int(range) => (range.from, range.to.wrapping_sub(range.from).wrapping_add(1)),
        _ => (0, total_length as TSeqPos),
    };

    let mut add = |from: TSeqPos, to: TSeqPos| {
        let p = TOffsetPair { first: if from > offset { from - offset } else { 0 }, second: to.wrapping_sub(offset).min(length.wrapping_sub(1)) };
        if to >= offset && p.first < length {
            output.push_back(p);
        }
    };

    match slp {
        None | Some(CSeq_loc::e_not_set | CSeq_loc::e_Empty(_) | CSeq_loc::e_Null(_)) => {}
        Some(CSeq_loc::e_Int(i)) => add(i.from, i.to),
        Some(CSeq_loc::e_Packed_int(p)) => p.0.iter().for_each(|itr| add(itr.from, itr.to)),
        Some(CSeq_loc::e_Mix(mix)) => {
            for itr in &mix.0 {
                match itr {
                    CSeq_loc::e_Int(i) => add(i.from, i.to),
                    CSeq_loc::e_Pnt(p) => add(p.point, p.point),
                    _ => {}
                }
            }
        }
        _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported CSeq_loc type"),
    }
    Ok(())
}

/// Sets up internal subject data structure for the BLAST search. The blocks belong to the caller.
pub unsafe fn setup_subjects_omf(
    subjects: &dyn IBlastQuerySource,
    prog: EBlastProgramType,
    seqblk_vec: &mut Vec<*mut BLAST_SequenceBlk>,
    max_subjlen: &mut u32,
) -> Result<(), CException> {
    debug_assert!(!subjects.empty());

    // Nucleotide subject sequences are stored in ncbi2na format, but the
    // uncompressed format (ncbi4na/blastna) is also kept to re-evaluate with the ambiguities
    let subj_is_na = blast_subject_is_nucleotide(prog) != 0;

    let mut sentinels = eSentinels;
    if prog == eBlastTypeTblastn || prog == eBlastTypePsiTblastn || prog == eBlastTypeTblastx {
        sentinels = eNoSentinels;
    }

    let encoding = get_subject_encoding(prog);

    // TODO: Should strand selection on the subject sequences be allowed?
    *max_subjlen = 0;

    for i in 0..subjects.size() as i32 {
        let blk = CBLAST_SequenceBlk::default();

        let r = if blast_seq_blk_new(blk.as_ptr()) < 0 {
            Err(CException::new(file!(), line!(), "CBlastSystemException", CBlastSystemException::eOutOfMemory, b"Subject sequence block".to_vec()))
        } else {
            subjects.get_blast_sequence(i, encoding, eNa_strand_plus, sentinels, None)
        };
        let sequence = match r {
            Ok(sequence) => sequence,
            Err(e) if e.is("CBlastException", CBlastException::eInvalidArgument) => {
                seqblk_vec.push(blk.release());
                let mut warning = string::new();
                if let Some(id) = subjects.get_seq_id(i)? {
                    warning = id.get_seq_id_string(false);
                    warning.push(b' ');
                }
                warning.extend(subjects.get_title(i)?);
                if !warning.is_empty() {
                    warning.extend(b": ");
                }
                warning.extend(b"Subject sequence contains no data");
                err_post(eDiag_Warning, &warning);
                continue;
            }
            Err(e) => {
                let msg = e.get_msg().clone();
                return Err(e.rethrow_same(file!(), line!(), msg));
            }
        };
        let subj = blk.get();

        if blast_subject_is_translated(prog) != 0 {
            let genetic_code_id = subjects.get_genetic_code_id(i)?;
            let mut gc = gen_code_singleton_find(genetic_code_id);
            // the test is this way round in the original
            if !gc.is_null() {
                let gc_str = find_genetic_code(genetic_code_id as i32)?;
                gen_code_singleton_add(genetic_code_id, gc_str.as_ref().map_or(core::ptr::null(), |x| x.as_ptr()));
                gc = gen_code_singleton_find(genetic_code_id);
                debug_assert!(!gc.is_null());
                (*subj).gen_code_string = gc;
            }
        }

        // Set the lower case mask, if it exists
        (*subj).num_seq_ranges = 0;
        if let Some(masks) = subjects.get_mask(i)? {
            let range = subjects.get_seq_loc(i)?;
            let length = subjects.get_length(i)? as i32;
            // N.B.: only soft masking of subject sequences is supported
            let mut masked_ranges = TSequenceRanges::new();
            s_seq_loc2_masked_subj_ranges(Some(&masks), &range, length, &mut masked_ranges)?;
            if !masked_ranges.empty() {
                (*subj).length = length;
                blast_seq_blk_set_seq_ranges(
                    subj,
                    masked_ranges.get_data().cast(),
                    masked_ranges.size() as u32 + 1,
                    TRUE,
                    eSoftSubjMasking,
                );
            }
        }
        (*subj).lcase_mask = null_mut(); // unused for subjects
        (*subj).lcase_mask_allocated = FALSE; // unused for subjects

        if subj_is_na {
            blast_seq_blk_set_sequence(
                subj,
                sequence.data.release(),
                if sentinels == eSentinels { sequence.length.wrapping_sub(2) } else { sequence.length } as i32,
            );

            // Get the compressed sequence
            match subjects.get_blast_sequence(i, eBlastEncodingNcbi2na, eNa_strand_plus, eNoSentinels, None) {
                Ok(compressed_seq) => {
                    blast_seq_blk_set_compressed_sequence(subj, compressed_seq.data.release());
                }
                Err(e) => return Err(e.rethrow_same(file!(), line!(), b"Failed to get compressed nucleotide sequence".to_vec())),
            }
        } else {
            blast_seq_blk_set_sequence(subj, sequence.data.release(), sequence.length.wrapping_sub(2) as i32);
        }

        seqblk_vec.push(blk.release());
        *max_subjlen = (*max_subjlen).max(subjects.get_length(i)?);
    }
    Ok(())
}

/// Tests if a number represents a valid residue
#[inline]
fn s_is_valid_residue(res: u8) -> bool {
    (res as i32) < BLASTAA_SIZE
}

fn s_malloc(buflen: TSeqPos, bytes: &str) -> Result<TAutoUint1Ptr, CException> {
    let buf = unsafe { malloc(buflen as usize) }.cast::<u8>();
    if buf.is_null() {
        NCBI_THROW!(CBlastSystemException, eOutOfMemory, STR!("Failed to allocate ", (buflen as i32).to_string(), bytes));
    }
    Ok(TAutoUint1Ptr::new(buf))
}

/// Protein sequence, with sentinels
unsafe fn get_sequence_protein(sv: &mut dyn IBlastSeqVector, warnings: Option<&mut string>) -> Result<SBlastSequence, CException> {
    let mut replaced_residues: Vec<TSeqPos> = Vec::new(); // Substituted residue positions
    let mut invalid_residues: Vec<TSeqPos> = Vec::new(); // Invalid residue positions
    const kMaxResiduesToWarnAbout: usize = 20;

    sv.set_coding(CSeq_data_E_Choice::e_Ncbistdaa)?;
    let buflen = calculate_seq_buffer_length(sv.size()?, eBlastEncodingProtein, eNa_strand_unknown, eSentinels)?;
    debug_assert!(buflen != 0);
    let safe_buf = s_malloc(buflen, "bytes")?;
    let mut buf_var = safe_buf.get();
    *buf_var = get_sentinel_byte(eBlastEncodingProtein)?;
    buf_var = buf_var.add(1);
    for i in 0..sv.size()? {
        let res = sv.at(i)?;
        if res == AMINOACID_TO_NCBISTDAA[b'O' as usize] {
            replaced_residues.push(i);
            *buf_var = AMINOACID_TO_NCBISTDAA[b'X' as usize];
            buf_var = buf_var.add(1);
        } else if !s_is_valid_residue(res) {
            invalid_residues.push(i);
        } else {
            *buf_var = res;
            buf_var = buf_var.add(1);
        }
    }
    let list = |to: &mut string, residues: &[TSeqPos]| {
        for (i, pos) in residues.iter().take(kMaxResiduesToWarnAbout).enumerate() {
            to.extend(STR!(if i > 0 { ", " } else { "" }, (*pos as i32).to_string()));
        }
        if residues.len() > kMaxResiduesToWarnAbout {
            to.extend(STR!(",... (only first ", kMaxResiduesToWarnAbout.to_string(), " shown)"));
        }
    };
    if !invalid_residues.is_empty() {
        let mut error: string = b"Invalid residues found at positions ".to_vec();
        list(&mut error, &invalid_residues);
        NCBI_THROW!(CBlastException, eInvalidCharacter, error);
    }

    *buf_var = get_sentinel_byte(eBlastEncodingProtein)?;
    if let Some(warnings) = warnings
        && !replaced_residues.is_empty()
    {
        warnings.extend(b"One or more O characters replaced by X for alignment score calculations at positions ");
        list(warnings, &replaced_residues);
    }
    Ok(SBlastSequence { data: safe_buf, length: buflen })
}

fn get_sequence_compressed_nucleotide(sv: &mut dyn IBlastSeqVector) -> Result<SBlastSequence, CException> {
    sv.set_coding(CSeq_data_E_Choice::e_Ncbi4na)?;
    compress_ncbi2na(&sv.get_compressed_plus_strand()?)
}

unsafe fn get_sequence_single_nucleotide_strand(
    sv: &mut dyn IBlastSeqVector,
    encoding: EBlastEncoding,
    strand: ENa_strand,
    sentinel: ESentinelType,
) -> Result<SBlastSequence, CException> {
    debug_assert!(strand == eNa_strand_plus || strand == eNa_strand_minus);

    let size = sv.size()?; // size of original sequence

    // We assume that this packs one base per byte in the requested encoding
    sv.set_coding(CSeq_data_E_Choice::e_Ncbi4na)?;
    let buflen = calculate_seq_buffer_length(size, encoding, strand, sentinel)?;
    debug_assert!(buflen != 0);
    let safe_buf = s_malloc(buflen, " bytes")?;
    let mut buffer = safe_buf.get();
    if sentinel == eSentinels {
        *buffer = get_sentinel_byte(encoding)?;
        buffer = buffer.add(1);
    }

    sv.get_strand_data(strand, buffer)?;
    if encoding == eBlastEncodingNucleotide {
        for i in 0..size as usize {
            *buffer.add(i) = NCBI4NA_TO_BLASTNA[*buffer.add(i) as usize];
        }
    }
    buffer = buffer.add(size as usize);

    if sentinel == eSentinels {
        *buffer = get_sentinel_byte(encoding)?;
    }

    Ok(SBlastSequence { data: safe_buf, length: buflen })
}

unsafe fn get_sequence_nucleotide_both_strands(
    sv: &mut dyn IBlastSeqVector,
    encoding: EBlastEncoding,
    sentinel: ESentinelType,
) -> Result<SBlastSequence, CException> {
    let plus = get_sequence_single_nucleotide_strand(sv, encoding, eNa_strand_plus, eNoSentinels)?;
    let minus = get_sequence_single_nucleotide_strand(sv, encoding, eNa_strand_minus, eNoSentinels)?;

    // Stitch the two together
    let buflen = calculate_seq_buffer_length(sv.size()?, encoding, eNa_strand_both, sentinel)?;
    let retval = SBlastSequence { data: s_malloc(buflen, "bytes")?, length: buflen };
    let mut buf_ptr = retval.data.get();

    if sentinel == eSentinels {
        *buf_ptr = get_sentinel_byte(encoding)?;
        buf_ptr = buf_ptr.add(1);
    }
    core::ptr::copy_nonoverlapping(plus.data.get(), buf_ptr, plus.length as usize);
    buf_ptr = buf_ptr.add(plus.length as usize);
    if sentinel == eSentinels {
        *buf_ptr = get_sentinel_byte(encoding)?;
        buf_ptr = buf_ptr.add(1);
    }
    core::ptr::copy_nonoverlapping(minus.data.get(), buf_ptr, minus.length as usize);
    buf_ptr = buf_ptr.add(minus.length as usize);
    if sentinel == eSentinels {
        *buf_ptr = get_sentinel_byte(encoding)?;
    }
    Ok(retval)
}

/// Object manager free version of `GetSequence`: retrieves a sequence using the object that wraps it.
pub fn get_sequence_omf(
    sv: &mut dyn IBlastSeqVector,
    encoding: EBlastEncoding,
    strand: ENa_strand,
    sentinel: ESentinelType,
    warnings: Option<&mut string>,
) -> Result<SBlastSequence, CException> {
    unsafe {
        match encoding {
            eBlastEncodingProtein => get_sequence_protein(sv, warnings),
            // eBlastEncodingNucleotide is used for nucleotide blastn queries
            eBlastEncodingNcbi4na | eBlastEncodingNucleotide => {
                if strand == eNa_strand_both {
                    get_sequence_nucleotide_both_strands(sv, encoding, sentinel)
                } else {
                    get_sequence_single_nucleotide_strand(sv, encoding, strand, sentinel)
                }
            }
            eBlastEncodingNcbi2na => {
                debug_assert!(sentinel == eNoSentinels);
                get_sequence_compressed_nucleotide(sv)
            }
            _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported encoding"),
        }
    }
}

/// Returns the encoding for the sequence data used in BLAST for the query
pub fn get_query_encoding(program: EBlastProgramType) -> EBlastEncoding {
    match program {
        eBlastTypeBlastn | eBlastTypePhiBlastn | eBlastTypeMapping => eBlastEncodingNucleotide,
        eBlastTypeBlastp | eBlastTypeTblastn | eBlastTypePsiTblastn | eBlastTypeRpsBlast | eBlastTypePsiBlast | eBlastTypePhiBlastp => {
            eBlastEncodingProtein
        }
        eBlastTypeBlastx | eBlastTypeTblastx | eBlastTypeRpsTblastn => eBlastEncodingNcbi4na,
        _ => ncbi_toolkit::corelib::ncbiexpt::abort(), // should never happen
    }
}

/// Returns the encoding for the sequence data used in BLAST2Sequences for the subject
pub fn get_subject_encoding(program: EBlastProgramType) -> EBlastEncoding {
    match program {
        eBlastTypeBlastn | eBlastTypeMapping => eBlastEncodingNucleotide,
        eBlastTypeBlastp | eBlastTypeBlastx | eBlastTypePsiBlast | eBlastTypePhiBlastp => eBlastEncodingProtein,
        eBlastTypeTblastn | eBlastTypePsiTblastn | eBlastTypeTblastx => eBlastEncodingNcbi4na,
        _ => ncbi_toolkit::corelib::ncbiexpt::abort(), // should never happen
    }
}

/// Compresses sequence data on vector to buffer, which should have been allocated and have the
/// right size: four bases per byte, and in the last byte the number of bases it has.
pub fn compress_ncbi2na(source: &SBlastSequence) -> Result<SBlastSequence, CException> {
    debug_assert!(!source.data.get().is_null());

    // Allocate the return value
    let retval = SBlastSequence::new(calculate_seq_buffer_length(source.length, eBlastEncodingNcbi2na, eNa_strand_plus, eNoSentinels)?)?;
    let k_ratio = COMPRESSION_RATIO as TSeqPos;
    let k_mask = NCBI2NA_MASK as u8;
    unsafe {
        let mut source_ptr = source.data.get();
        let dst = retval.data.get();

        // Populate the compressed sequence up to the last byte
        let mut ci: TSeqPos = 0; // loop index for compressed sequence
        let mut i: TSeqPos = 0; // loop index of original sequence
        while ci < retval.length.wrapping_sub(1) {
            let a = (*source_ptr & k_mask) << 6;
            let b = (*source_ptr.add(1) & k_mask) << 4;
            let c = (*source_ptr.add(2) & k_mask) << 2;
            let d = *source_ptr.add(3) & k_mask;
            source_ptr = source_ptr.add(4);
            *dst.add(ci as usize) = a | b | c | d;
            ci += 1;
            i += k_ratio;
        }

        // Set the last byte in the compressed sequence
        *dst.add(ci as usize) = 0;
        while i < source.length {
            let bit_shift = match i % k_ratio {
                0 => 6,
                1 => 4,
                2 => 2,
                _ => ncbi_toolkit::corelib::ncbiexpt::abort(), // should never happen
            };
            *dst.add(ci as usize) |= (*source_ptr & k_mask) << bit_shift;
            source_ptr = source_ptr.add(1);
            i += 1;
        }
        // Set the number of bases in the last 2 bits of the last byte in the compressed sequence
        *dst.add(ci as usize) |= (source.length % k_ratio) as u8;
    }
    Ok(retval)
}

/// Calculates the length of the buffer to allocate given the desired encoding,
/// strand (if applicable) and use of sentinel bytes around sequence.
pub fn calculate_seq_buffer_length(
    sequence_length: TSeqPos,
    encoding: EBlastEncoding,
    strand: ENa_strand,
    sentinel: ESentinelType,
) -> Result<TSeqPos, CException> {
    if sequence_length == 0 {
        return Ok(0);
    }

    Ok(match encoding {
        // Strand and sentinels are irrelevant in this encoding.
        // Strand is always plus and sentinels cannot be represented
        eBlastEncodingNcbi2na => {
            debug_assert!(sentinel == eNoSentinels);
            debug_assert!(strand == eNa_strand_plus);
            sequence_length / COMPRESSION_RATIO as TSeqPos + 1
        }
        eBlastEncodingNcbi4na | eBlastEncodingNucleotide => {
            let retval = if strand == eNa_strand_both { sequence_length.wrapping_mul(2) } else { sequence_length };
            if sentinel != eSentinels {
                retval
            } else if strand == eNa_strand_both {
                retval.wrapping_add(3)
            } else {
                retval.wrapping_add(2)
            }
        }
        eBlastEncodingProtein => {
            debug_assert!(sentinel == eSentinels);
            debug_assert!(strand == eNa_strand_unknown);
            sequence_length.wrapping_add(2)
        }
        _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported encoding"),
    })
}

/// Convenience function to centralize the knowledge of which sentinel bytes we use for supported
/// encodings. Note that only eBlastEncodingProtein, eBlastEncodingNucleotide, and
/// eBlastEncodingNcbi4na support sentinel bytes, any other values for encoding will cause an error.
pub fn get_sentinel_byte(encoding: EBlastEncoding) -> Result<u8, CException> {
    Ok(match encoding {
        eBlastEncodingProtein => kProtSentinel,
        eBlastEncodingNcbi4na | eBlastEncodingNucleotide => kNuclSentinel,
        _ => NCBI_THROW!(CBlastException, eNotSupported, "Unsupported encoding"),
    })
}

/// Get the path to the matrix, without the actual matrix name.
unsafe fn s_get_c_string_of_matrix_path(mut full_path: string, matrix_name: &[u8]) -> *mut c_char {
    // The following line erases the actual name of the file, so that the function returns only the path
    full_path.truncate(full_path.len() - matrix_name.len());
    full_path.push(0);
    strdup(full_path.as_ptr().cast())
}

/// Returns the path (including a trailing path separator) to the location where the BLAST matrices
/// can be found, malloc'ed; null if there is no such file. For use as `GET_MATRIX_PATH`.
pub unsafe extern "C-unwind" fn blast_find_matrix_path(matrix_name: *const c_char, is_prot: Boolean) -> *mut c_char {
    if matrix_name.is_null() {
        return null_mut();
    }
    let matrix_name = CStr::from_ptr(matrix_name).to_bytes();
    let mtx = matrix_name.to_ascii_uppercase();
    let sep = [CDirEntry::get_path_separator()];

    // Look for matrix file in the application data directories; an error ends the search.
    for name in [&mtx[..], matrix_name] {
        match g_find_data_file(name) {
            Ok(full_path) if !full_path.is_empty() => return s_get_c_string_of_matrix_path(full_path, name),
            Ok(_) => {}
            Err(_) => return null_mut(),
        }
    }

    // Obtain the matrix path from the ncbi configuration file
    if CNcbiApplicationAPI::instance().is_none() {
        return null_mut();
    }

    let blastmat_env = get_env(b"BLASTMAT");
    if CDir::exists(&blastmat_env) {
        let sub: &[u8] = if is_prot != 0 { b"aa" } else { b"nt" };
        for dir in [STR!(blastmat_env, sep), STR!(blastmat_env, sep, sub, sep)] {
            for name in [&mtx[..], matrix_name] {
                let full_path = STR!(dir, name);
                if CFile::new(&full_path).exists() {
                    return s_get_c_string_of_matrix_path(full_path, name);
                }
            }
        }
    }

    // Try to look in the local directory "data"
    for name in [&mtx[..], matrix_name] {
        let full_path = STR!("data", sep, name);
        if CFile::new(&full_path).exists() {
            return s_get_c_string_of_matrix_path(full_path, name);
        }
    }
    null_mut()
}

/// Returns the number of contexts for a given BLAST program
pub fn get_number_of_contexts(p: EBlastProgramType) -> Result<u32, CException> {
    let retval = unsafe { blast_get_number_of_contexts(p) };
    if retval == 0 {
        let debug_value = p as i32;
        let prog_name = blast_program_name_from_type(p);
        NCBI_THROW!(
            CBlastException,
            eNotSupported,
            STR!("Cannot get number of contexts for invalid program type: ", prog_name, " (", debug_value.to_string(), ")")
        );
    }
    Ok(retval)
}

/// Wrapper around SetupQueries
pub unsafe fn safe_setup_queries(
    queries: &dyn IBlastQuerySource,
    options: &CBlastOptions,
    query_info: *mut BlastQueryInfo,
    messages: &mut TSearchMessages,
) -> Result<*mut BLAST_SequenceBlk, CException> {
    debug_assert!(!query_info.is_null());
    debug_assert!(!queries.empty());

    let retval = CBLAST_SequenceBlk::default();
    setup_queries_omf(queries, query_info, retval.as_ptr(), options.get_program_type(), options.get_strand_option(), messages)?;
    Ok(retval.release())
}

/// Wrapper around SetupQueryInfo
pub unsafe fn safe_setup_query_info(queries: &dyn IBlastQuerySource, options: &CBlastOptions) -> Result<*mut BlastQueryInfo, CException> {
    debug_assert!(!queries.empty());

    let retval = CBlastQueryInfo::default();
    setup_query_info_omf(queries, options.get_program_type(), options.get_strand_option(), retval.as_ptr())?;

    if retval.get().is_null() {
        NCBI_THROW!(CBlastException, eInvalidArgument, "blast::SetupQueryInfo failed");
    }
    Ok(retval.release())
}

/// Collection of BlastSeqLoc lists for filtering processing, one for each frame.
pub struct CBlastQueryFilteredFrames {
    /// The type of search being done.
    m_Program: EBlastProgramType,
    /// Frame and BlastSeqLoc information.
    m_Seqlocs: BTreeMap<i32, *mut BlastSeqLoc>,
    /// Tails of the lists above, to append in constant time. Not owned.
    m_SeqlocTails: BTreeMap<i32, *mut BlastSeqLoc>,
    /// Frame information.
    m_Frames: BTreeSet<i32>,
    /// True if this program needs coordinate translation.
    m_TranslateCoords: bool,
}

impl CBlastQueryFilteredFrames {
    fn x_needs_trans(program: EBlastProgramType) -> bool {
        matches!(program, eBlastTypeBlastx | eBlastTypeTblastx | eBlastTypeRpsTblastn)
    }

    /// Construct container for frame values and BlastSeqLocs for the specified search program.
    pub fn new(program: EBlastProgramType) -> Self {
        CBlastQueryFilteredFrames {
            m_Program: program,
            m_Seqlocs: BTreeMap::new(),
            m_SeqlocTails: BTreeMap::new(),
            m_Frames: BTreeSet::new(),
            m_TranslateCoords: Self::x_needs_trans(program),
        }
    }

    /// Construct container for frame values and BlastSeqLocs from a TMaskedQueryRegions vector.
    pub fn from_regions(program: EBlastProgramType, mqr: &TMaskedQueryRegions) -> Result<Self, CException> {
        let mut r = Self::new(program);
        for itr in mqr.iter() {
            let intv = itr.get_interval();
            let frame = itr.get_frame();
            r.add_seq_loc(intv, frame)?;

            if unsafe { blast_query_is_translated(program) } != 0 {
                // The masks of the first frame stand for all three of the strand.
                if frame == eFramePlus1 {
                    r.add_seq_loc(intv, eFramePlus2)?;
                    r.add_seq_loc(intv, eFramePlus3)?;
                } else if frame == eFrameMinus1 {
                    r.add_seq_loc(intv, eFrameMinus2)?;
                    r.add_seq_loc(intv, eFrameMinus3)?;
                }
            }
        }
        Ok(r)
    }

    /// Get the number of frames for the current program
    pub fn get_num_frames(&self) -> usize {
        unsafe { blast_get_number_of_contexts(self.m_Program) as usize }
    }

    /// Release the BlastSeqLoc for the specified frame: someone else owns it now.
    pub fn release(&mut self, frame: i32) {
        self.m_Seqlocs.remove(&frame);
        self.m_SeqlocTails.remove(&frame);
    }

    /// Adjust all frames to use protein coordinates.
    pub fn use_protein_coords(&mut self, dna_length: TSeqPos) {
        if !self.m_TranslateCoords {
            return;
        }
        self.m_TranslateCoords = false;

        for (&frame, &bsl) in &self.m_Seqlocs {
            let k_frame_length = (dna_length.wrapping_sub(frame.unsigned_abs() - 1) / CODON_LENGTH as u32) as i32;
            unsafe {
                let mut itr = bsl;
                while !itr.is_null() {
                    let ssr = (*itr).ssr;
                    let (mut from, mut to);

                    if frame < 0 {
                        from = (dna_length as i32 + frame - (*ssr).right) / CODON_LENGTH;
                        to = (dna_length as i32 + frame - (*ssr).left) / CODON_LENGTH;
                    } else {
                        from = ((*ssr).left - frame + 1) / CODON_LENGTH;
                        to = ((*ssr).right - frame + 1) / CODON_LENGTH;
                    }

                    if from < 0 {
                        from = 0;
                    }
                    if to < 0 {
                        to = 0;
                    }
                    if from >= k_frame_length {
                        from = k_frame_length - 1;
                    }
                    if to >= k_frame_length {
                        to = k_frame_length - 1;
                    }

                    debug_assert!(from >= 0 && to >= 0);
                    debug_assert!(from < k_frame_length && to < k_frame_length);

                    (*ssr).left = from;
                    (*ssr).right = to;
                    itr = (*itr).next;
                }
            }
        }
    }

    /// Return the set of frames that have masks. The set is computed only once, unless it's empty.
    pub fn list_frames(&mut self) -> &BTreeSet<i32> {
        if self.m_Frames.is_empty() {
            self.m_Frames.extend(self.m_Seqlocs.iter().filter(|x| !x.1.is_null()).map(|x| *x.0));
        }
        &self.m_Frames
    }

    /// Returns true if this object manages no data
    pub fn empty(&mut self) -> bool {
        self.list_frames().is_empty()
    }

    /// Verify the specified frame value.
    fn x_verify_frame(&self, frame: i32) -> Result<(), CException> {
        let okay = match self.m_Program {
            eBlastTypeBlastp | eBlastTypeTblastn | eBlastTypePsiTblastn | eBlastTypeRpsBlast | eBlastTypePsiBlast | eBlastTypePhiBlastp => frame == 0,
            eBlastTypeBlastn | eBlastTypeMapping => frame == eFramePlus1 || frame == eFrameMinus1,
            eBlastTypeBlastx | eBlastTypeTblastx | eBlastTypeRpsTblastn => matches!(frame, 1 | 2 | 3 | -1 | -2 | -3),
            _ => false,
        };
        if !okay {
            NCBI_THROW!(CBlastException, eNotSupported, "Frame and program values are incompatible.");
        }
        Ok(())
    }

    /// Check whether the query is multiframe for this type of search.
    pub fn query_has_multiple_frames(&self) -> Result<bool, CException> {
        Ok(match self.m_Program {
            eBlastTypeBlastp | eBlastTypeTblastn | eBlastTypePsiTblastn | eBlastTypeRpsBlast | eBlastTypePhiBlastp | eBlastTypePsiBlast => false,
            eBlastTypeBlastn | eBlastTypeBlastx | eBlastTypeTblastx | eBlastTypeRpsTblastn | eBlastTypeMapping => true,
            _ => NCBI_THROW!(CBlastException, eNotSupported, "IsMulti: unsupported program"),
        })
    }

    fn x_append(&mut self, frame: i32, intv: &CSeq_interval) {
        let tail = self.m_SeqlocTails.entry(frame).or_insert(null_mut());
        let head = if tail.is_null() { self.m_Seqlocs.entry(frame).or_insert(null_mut()) } else { &mut *tail };
        let node = unsafe { blast_seq_loc_new(head, intv.from as i32, intv.to as i32) };
        self.m_SeqlocTails.insert(frame, node);
    }

    /// Add a masked interval to the specified frame. The data is copied.
    pub fn add_seq_loc(&mut self, intv: &CSeq_interval, frame: i32) -> Result<(), CException> {
        debug_assert!(self.m_Frames.is_empty());

        if frame == 0 && (self.m_Program == eBlastTypeBlastn || self.m_Program == eBlastTypeMapping) {
            self.x_verify_frame(eFramePlus1)?;
            self.x_verify_frame(eFrameMinus1)?;
            for f in [eFramePlus1, eFrameMinus1] {
                self.x_append(f, intv);
            }
        } else {
            self.x_verify_frame(frame)?;
            self.x_append(frame, intv);
        }
        Ok(())
    }

    /// `operator[]`: access the BlastSeqLocs for a given frame. The list still belongs to this object.
    pub fn at(&mut self, frame: i32) -> Result<&mut *mut BlastSeqLoc, CException> {
        // Asking for a frame verifies that it is a correct value for the type of search you are doing.
        self.x_verify_frame(frame)?;
        Ok(self.m_Seqlocs.entry(frame).or_insert(null_mut()))
    }
}

impl Drop for CBlastQueryFilteredFrames {
    fn drop(&mut self) {
        for bsl in self.m_Seqlocs.values() {
            if !bsl.is_null() {
                unsafe { blast_seq_loc_free(*bsl) };
            }
        }
    }
}
