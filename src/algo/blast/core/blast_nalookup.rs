//! Port of `include/algo/blast/core/blast_nalookup.h` and `src/algo/blast/core/blast_nalookup.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, free, malloc, memcpy, memset, strstr};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc, COMPRESSION_RATIO, sfree};
use crate::algo::blast::core::blast_encoding::eBlastEncodingProtein;
use crate::algo::blast::core::blast_filter::{blast_seq_loc_free, blast_seq_loc_new};
use crate::algo::blast::core::blast_lookup::{BackboneCell, PV_ARRAY_BTS, PV_ARRAY_BYTES, PV_ARRAY_MASK, PV_SET, PV_TEST, TNaLookupHashFunction, backbone_cell_free, blast_hash_lookup_index_query_exact_matches, blast_lookup_index_query_exact_matches};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_options::{ELookupTableType, LookupTableOptions, QuerySetUpOptions, eMBLookupTable, eNaHashLookupTable, eNaLookupTable, eSmallNaLookupTable, s_blast_filter_options_mask_at_hash};
use crate::algo::blast::core::blast_program::blast_program_is_mapping;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_EOF, BlastSeqSrc, BlastSeqSrcGetSeqArg, blast_seq_src_copy, blast_seq_src_free, blast_seq_src_get_num_seqs, blast_seq_src_get_sequence, blast_seq_src_iterator_free, blast_seq_src_iterator_new_ex, blast_seq_src_iterator_next, blast_seq_src_release_sequence, blast_seq_src_reset_chunk_iterator};
use crate::algo::blast::core::blast_seqsrc_impl::BlastSeqSrcIterator;
use crate::algo::blast::core::blast_util::{blast_compress_blastna_sequence, blast_sequence_blk_free};
use crate::algo::blast::core::lookup_util::ilog2;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, TRUE};
use ncbi_toolkit::c_compat::{post_inc, pre_inc};

// ===== include/algo/blast/core/blast_nalookup.h =====

/// Lookup table structure for blastn searches with small queries
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSmallNaLookupTable {
    /// part of index to mask off, that is, top
    /// (wordsize*charsize) bits should be discarded.
    pub mask: i32,
    /// Length in bases of the full word match
    /// required to trigger extension
    pub word_length: i32,
    /// Length in bases of a word indexed by the
    /// lookup table
    pub lut_word_length: i32,
    /// number of bases between successive words
    pub scan_step: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// length of the longest chain on the backbone
    pub longest_chain: i32,
    /// backbone structure used when scanning for
    /// hits
    pub final_backbone: *mut i16,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: *mut i16,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// function for extending hits
    pub extend_callback: *mut c_void,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: *mut BlastSeqLoc,
}

/// ----------------------- Standard lookup table -------------------------
/// maximum number of hits in one lookup
/// table cell
pub const NA_HITS_PER_CELL: i32 = 3;

/// structure defining one cell of the compacted lookup table
#[repr(C)]
#[derive(Clone, Copy)]
pub struct NaLookupBackboneCell {
    /// number of hits stored for this cell
    pub num_used: i32,
    /// UNION that specifies either entries stored right
    /// on the backbone if fewer than NA_HITS_PER_CELL
    /// are present or a pointer to where the hits are
    /// stored (off-backbone).
    pub payload: NaLookupBackboneCell_payload,
}

/// Unnamed union inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub union NaLookupBackboneCell_payload {
    /// integer offset into the overflow array
    /// where the list of hits for this cell begins
    pub overflow_cursor: i32,
    /// if the number of hits for this
    /// cell is NA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell
    pub entries: [i32; NA_HITS_PER_CELL as usize],
}

/// The basic lookup table structure for blastn searches
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastNaLookupTable {
    /// part of index to mask off, that is, top
    /// (wordsize*charsize) bits should be discarded.
    pub mask: i32,
    /// Length in bases of the full word match
    /// required to trigger extension
    pub word_length: i32,
    /// Length in bases of a word indexed by the
    /// lookup table
    pub lut_word_length: i32,
    /// number of bases between successive words
    pub scan_step: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// length of the longest chain on the backbone
    pub longest_chain: i32,
    /// the "thick" backbone. after
    /// queries are indexed, compact the
    /// backbone to put at most
    /// NA_HITS_PER_CELL hits on the
    /// backbone, otherwise point to
    /// some overflow storage
    pub thick_backbone: *mut NaLookupBackboneCell,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: *mut i32,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: *mut u32,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// function for extending hits
    pub extend_callback: *mut c_void,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: *mut BlastSeqLoc,
}

/// General types of discontiguous word templates
pub type EDiscWordType = u32;
pub const eMBWordCoding: EDiscWordType = 0;
pub const eMBWordOptimal: EDiscWordType = 1;
pub const eMBWordTwoTemplates: EDiscWordType = 2;

/// Enumeration of all discontiguous word templates; the enumerated values
/// encode the weight, template length and type information
///
/// <PRE>
///  Optimal word templates:
/// Number of 1's in a template is word size (weight);
/// total number of 1's and 0's - template length.
///   1,110,110,110,110,111      - 12 of 16
///   1,110,010,110,110,111      - 11 of 16
/// 111,010,110,010,110,111      - 12 of 18
/// 111,010,010,110,010,111      - 11 of 18
/// 111,010,010,110,010,010,111  - 12 of 21
/// 111,010,010,100,010,010,111  - 11 of 21
///  Coding word templates:
///    111,110,110,110,110,1     - 12 of 16
///    110,110,110,110,110,1     - 11 of 16
/// 10,110,110,110,110,110,1     - 12 of 18
/// 10,110,110,010,110,110,1     - 11 of 18
/// 10,010,110,110,110,010,110,1 - 12 of 21
/// 10,010,110,010,110,010,110,1 - 11 of 21
/// </PRE>
///
/// Sequence data processed by these templates is assumed to be arranged
/// from left to right
///
/// Index values are calculated by masking the respective pieces of sequence so
/// only bits corresponding to a contiguous string of 1's in a template are
/// left, then shifting the masked value to a correct position in the final
/// 22- or 24-bit lookup table index, which is the sum of such shifts.
pub type EDiscTemplateType = u32;
pub const eDiscTemplateContiguous: EDiscTemplateType = 0;
pub const eDiscTemplate_11_16_Coding: EDiscTemplateType = 1;
pub const eDiscTemplate_11_16_Optimal: EDiscTemplateType = 2;
pub const eDiscTemplate_12_16_Coding: EDiscTemplateType = 3;
pub const eDiscTemplate_12_16_Optimal: EDiscTemplateType = 4;
pub const eDiscTemplate_11_18_Coding: EDiscTemplateType = 5;
pub const eDiscTemplate_11_18_Optimal: EDiscTemplateType = 6;
pub const eDiscTemplate_12_18_Coding: EDiscTemplateType = 7;
pub const eDiscTemplate_12_18_Optimal: EDiscTemplateType = 8;
pub const eDiscTemplate_11_21_Coding: EDiscTemplateType = 9;
pub const eDiscTemplate_11_21_Optimal: EDiscTemplateType = 10;
pub const eDiscTemplate_12_21_Coding: EDiscTemplateType = 11;
pub const eDiscTemplate_12_21_Optimal: EDiscTemplateType = 12;

/// The lookup table structure used for Mega BLAST
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastMBLookupTable {
    /// number of exact letter matches that will trigger
    /// an ungapped extension
    pub word_length: i32,
    /// number of letters in a lookup table word
    pub lut_word_length: i32,
    /// = 4^(lut_word_length)
    pub hashsize: i64,
    /// Are discontiguous words used?
    pub discontiguous: Boolean,
    /// Length of the discontiguous word template
    pub template_length: i32,
    /// Type of the discontiguous
    /// word template
    pub template_type: EDiscTemplateType,
    /// Use two templates simultaneously
    pub two_templates: Boolean,
    /// Type of the second
    /// discontiguous word template
    pub second_template_type: EDiscTemplateType,
    /// is lookup table created with a stride
    pub stride: Boolean,
    /// Step size for scanning the database
    pub scan_step: i32,
    /// Array of positions
    pub hashtable: *mut i32,
    /// Array of positions for second template
    pub hashtable2: *mut i32,
    /// Extra positions stored here
    pub next_pos: *mut i32,
    /// Extra positions for the second template
    pub next_pos2: *mut i32,
    /// Presence vector, used for quick presence
    /// check
    pub pv_array: *mut u32,
    /// The exponent of 2 by which pv_array is smaller than
    /// the backbone
    pub pv_array_bts: i32,
    /// Largest number of query positions for a given
    /// word
    pub longest_chain: i32,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// function for extending hits
    pub extend_callback: *mut c_void,
    /// Number of positions added to the l.t.
    pub num_unique_pos_added: i32,
    /// Number of words added to the l.t.
    pub num_words_added: i32,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: *mut BlastSeqLoc,
}

/// Forms a lookup table index for the 11-of-16 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_16_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00003c00) >> 4
        | (lo & 0x000f0000) >> 6
        | (lo & 0x03c00000) >> 8
        | (lo & 0xf0000000) >> 10) as i32
}

/// Forms a lookup table index for the 11-of-16 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_16_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    (lo & 0x0000003f
        | (lo & 0x00000f00) >> 2
        | (lo & 0x0003c000) >> 4
        | (lo & 0x00300000) >> 6
        | (lo & 0xfc000000) >> 10) as i32
}

/// Forms a lookup table index for the 11-of-18 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_18_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00003c00) >> 4
        | (lo & 0x00030000) >> 6
        | (lo & 0x03c00000) >> 10
        | (lo & 0xf0000000) >> 12
        | (hi & 0x0000000c) << 18) as i32
}

/// Forms a lookup table index for the 11-of-18 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_18_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x0000003f
        | (lo & 0x00000300) >> 2
        | (lo & 0x0003c000) >> 6
        | (lo & 0x00300000) >> 8
        | (lo & 0x0c000000) >> 12
        | (lo & 0xc0000000) >> 14
        | (hi & 0x0000000f) << 18) as i32
}

/// Forms a lookup table index for the 11-of-21 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_21_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00000c00) >> 4
        | (lo & 0x000f0000) >> 8
        | (lo & 0x00c00000) >> 10
        | (lo & 0xf0000000) >> 14
        | (hi & 0x0000000c) << 16
        | (hi & 0x00000300) << 12) as i32
}

/// Forms a lookup table index for the 11-of-21 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_11_21_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x0000003f
        | (lo & 0x00000300) >> 2
        | (lo & 0x0000c000) >> 6
        | (lo & 0x00c00000) >> 12
        | (lo & 0x0c000000) >> 14
        | (hi & 0x00000003) << 14
        | (hi & 0x000003f0) << 12) as i32
}

/// Forms a lookup table index for the 12-of-16 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_16_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00003c00) >> 4
        | (lo & 0x000f0000) >> 6
        | (lo & 0xffc00000) >> 8) as i32
}

/// Forms a lookup table index for the 12-of-16 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_16_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    (lo & 0x0000003f
        | (lo & 0x00000f00) >> 2
        | (lo & 0x0003c000) >> 4
        | (lo & 0x00f00000) >> 6
        | (lo & 0xfc000000) >> 8) as i32
}

/// Forms a lookup table index for the 12-of-18 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_18_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00003c00) >> 4
        | (lo & 0x000f0000) >> 6
        | (lo & 0x03c00000) >> 8
        | (lo & 0xf0000000) >> 10
        | (hi & 0x0000000c) << 20) as i32
}

/// Forms a lookup table index for the 12-of-18 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_18_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x0000003f
        | (lo & 0x00000f00) >> 2
        | (lo & 0x0000c000) >> 4
        | (lo & 0x00f00000) >> 8
        | (lo & 0x0c000000) >> 10
        | (lo & 0xc0000000) >> 12
        | (hi & 0x0000000f) << 20) as i32
}

/// Forms a lookup table index for the 12-of-21 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_21_coding(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x00000003
        | (lo & 0x000000f0) >> 2
        | (lo & 0x00000c00) >> 4
        | (lo & 0x000f0000) >> 8
        | (lo & 0x03c00000) >> 10
        | (lo & 0xf0000000) >> 12
        | (hi & 0x0000000c) << 18
        | (hi & 0x00000300) << 14) as i32
}

/// Forms a lookup table index for the 12-of-21 optimal template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 24-bit lookup table index
#[inline]
pub unsafe extern "C-unwind" fn discontig_index_12_21_optimal(accum: u64) -> i32 {
    let lo: u32 = accum as u32;
    let hi: u32 = (accum >> 32) as u32;
    (lo & 0x0000003f
        | (lo & 0x00000300) >> 2
        | (lo & 0x0000c000) >> 6
        | (lo & 0x00f00000) >> 10
        | (lo & 0x0c000000) >> 12
        | (hi & 0x00000003) << 16
        | (hi & 0x000003f0) << 14) as i32
}

/// Given an accumulator containing packed bases, compute the discontiguous
///  word index specified by template_type. Only the low-order (2 *
///  template_length) bits of the accumulator are used; the base most recently
///  added to the accumulator is in the two lowest bits.
///
/// @param accum The accumulator [in]
/// @param template_type What type of discontiguous word template to use [in]
/// @return The lookup table index of the discontiguous word
#[inline]
pub unsafe extern "C-unwind" fn compute_discontiguous_index(accum: u64, template_type: EDiscTemplateType) -> i32 {
    let index: i32;

    match template_type {
        eDiscTemplate_11_16_Coding => {
            index = discontig_index_11_16_coding(accum);
        }
        eDiscTemplate_12_16_Coding => {
            index = discontig_index_12_16_coding(accum);
        }
        eDiscTemplate_11_16_Optimal => {
            index = discontig_index_11_16_optimal(accum);
        }
        eDiscTemplate_12_16_Optimal => {
            index = discontig_index_12_16_optimal(accum);
        }
        eDiscTemplate_11_18_Coding => {
            index = discontig_index_11_18_coding(accum);
        }
        eDiscTemplate_12_18_Coding => {
            index = discontig_index_12_18_coding(accum);
        }
        eDiscTemplate_11_18_Optimal => {
            index = discontig_index_11_18_optimal(accum);
        }
        eDiscTemplate_12_18_Optimal => {
            index = discontig_index_12_18_optimal(accum);
        }
        eDiscTemplate_11_21_Coding => {
            index = discontig_index_11_21_coding(accum);
        }
        eDiscTemplate_12_21_Coding => {
            index = discontig_index_12_21_coding(accum);
        }
        eDiscTemplate_11_21_Optimal => {
            index = discontig_index_11_21_optimal(accum);
        }
        eDiscTemplate_12_21_Optimal => {
            index = discontig_index_12_21_optimal(accum);
        }
        _ => {
            index = 0;
        }
    }

    index
}

/// Structure defining one cell of the compacted lookup table
#[repr(C)]
#[derive(Clone, Copy)]
pub struct NaHashLookupBackboneCell {
    /// number of words stored under the same hash value
    pub num_words: i8,
    /// number of offsets for each word if there are
    /// fewer than 3
    pub num_offsets: [i8; 3],
    /// words stored under this hash value
    pub words: [u32; 3],
    /// offset locations for each word
    pub offsets: [i32; 9],
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastNaHashLookupTable {
    /// part of index to mask off, that is, top
    /// (wordsize*charsize) bits should be discarded.
    pub mask: i32,
    /// Length in bases of the full word match
    /// required to trigger extension
    pub word_length: i32,
    /// Length in bases of a word indexed by the
    /// lookup table
    pub lut_word_length: i32,
    /// number of bases between successive words
    pub scan_step: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// length of the longest chain on the backbone
    pub longest_chain: i32,
    /// the "thick" backbone. after
    /// queries are indexed, compact the
    /// backbone to put at most
    /// NA_HITS_PER_CELL hits on the
    /// backbone, otherwise point to
    /// some overflow storage
    pub thick_backbone: *mut NaHashLookupBackboneCell,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: *mut i32,
    /// Number of elements in the overflow array
    pub offsets_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: *mut u32,
    /// power of 2 by which to divide a word to access
    /// PV_ARRAY_TYPE element in pv array
    pub pv_array_bts: i32,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// hash function to be used for hash table
    pub hash_callback: *mut c_void,
    /// masked locations, only non-NULL for
    /// soft-masking.
    pub masked_locations: *mut BlastSeqLoc,
}

/// Maximum number of words and offsets that can be strored in thich backbone
pub const NA_WORDS_PER_HASH: i32 = 3;

pub const NA_OFFSETS_PER_HASH: i32 = 9;

// ===== src/algo/blast/core/blast_nalookup.c =====

/// bitfield used to detect ambiguities in uncompressed
///  nucleotide letters
pub const BLAST2NA_MASK: i32 = 0xfc;

/// number of bits in a compressed nucleotide letter
pub const BITS_PER_NUC: i32 = 2;

/// choose the type of nucleotide lookup table to be used
/// for a blast search
/// @param lookup_options Options for lookup table creation [in]
/// @param approx_table_entries An upper bound on the number of words
///        that must be added to the lookup table [in]
/// @param lut_width The number of nucleotides in one lookup table word [out]
/// @param query_length Number of letters in the query [in]
/// @return the lookup table type chosen
pub unsafe extern "C-unwind" fn blast_choose_na_lookup_table(
    lookup_options: *const LookupTableOptions,
    approx_table_entries: i32,
    max_q_off: i32,
    lut_width: *mut i32,
) -> ELookupTableType {
    let mut lut_type: ELookupTableType;

    /* Choose the width of the lookup table. The width may be any number
    <= the word size, but the most efficient width is a compromise
    between small values (which have better cache performance and
    allow a larger scanning stride) and large values (which have fewer
    accesses and allow fewer word extensions) The number of entries
    where one table width becomes better than another is probably
    machine-dependent */
    debug_assert!((*lookup_options).word_size >= 4);

    /* Discontiguous megablast must always use a megablast table */
    if (*lookup_options).mb_template_length > 0 {
        *lut_width = (*lookup_options).word_size;
        return eMBLookupTable;
    }

    /* always use megablast lookup table and word size 16 for mapping */
    if blast_program_is_mapping((*lookup_options).program_number) != 0
        && (*lookup_options).word_size >= 16
        && (*lookup_options).db_filter != 0
    {
        *lut_width = 16;
        return eNaHashLookupTable;
    }

    match (*lookup_options).word_size {
        4 | 5 | 6 => {
            lut_type = eSmallNaLookupTable;
            *lut_width = (*lookup_options).word_size;
        }
        7 => {
            lut_type = eSmallNaLookupTable;
            if approx_table_entries < 250 {
                *lut_width = 6;
            } else {
                *lut_width = 7;
            }
        }
        8 => {
            lut_type = eSmallNaLookupTable;
            if approx_table_entries < 8500 {
                *lut_width = 7;
            } else {
                *lut_width = 8;
            }
        }
        9 => {
            if approx_table_entries < 1250 {
                *lut_width = 7;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 21000 {
                *lut_width = 8;
                lut_type = eSmallNaLookupTable;
            } else {
                *lut_width = 9;
                lut_type = eMBLookupTable;
            }
        }
        10 => {
            if approx_table_entries < 1250 {
                *lut_width = 7;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 8500 {
                *lut_width = 8;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 18000 {
                *lut_width = 9;
                lut_type = eMBLookupTable;
            } else {
                *lut_width = 10;
                lut_type = eMBLookupTable;
            }
        }
        11 => {
            if approx_table_entries < 12000 {
                *lut_width = 8;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 180000 {
                *lut_width = 10;
                lut_type = eMBLookupTable;
            } else {
                *lut_width = 11;
                lut_type = eMBLookupTable;
            }
        }
        12 => {
            if approx_table_entries < 8500 {
                *lut_width = 8;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 18000 {
                *lut_width = 9;
                lut_type = eMBLookupTable;
            } else if approx_table_entries < 60000 {
                *lut_width = 10;
                lut_type = eMBLookupTable;
            } else if approx_table_entries < 900000 {
                *lut_width = 11;
                lut_type = eMBLookupTable;
            } else {
                *lut_width = 12;
                lut_type = eMBLookupTable;
            }
        }
        _ => {
            if approx_table_entries < 8500 {
                *lut_width = 8;
                lut_type = eSmallNaLookupTable;
            } else if approx_table_entries < 300000 {
                *lut_width = 11;
                lut_type = eMBLookupTable;
            } else {
                *lut_width = 12;
                lut_type = eMBLookupTable;
            }
        }
    }

    /* we only use the ordinary blastn table for cases where
    the number of words to index, or the maximum query offset,
    exceeds the range of the 15-bit values used in the
    small blastn lookup table */
    if lut_type == eSmallNaLookupTable && (approx_table_entries >= 32767 || max_q_off >= 32768) {
        lut_type = eNaLookupTable;
    }
    lut_type
}

/// Pack the data structures comprising a small nucleotide lookup table
/// into their final form
/// @param thin_backbone structure containing indexed query offsets [in][out]
/// @param lookup the lookup table [in]
/// @param query the query sequence [in][out]
/// @return zero if packing process succeeded
pub unsafe extern "C-unwind" fn s_blast_small_na_lookup_finalize(
    thin_backbone: *mut *mut i32,
    lookup: *mut BlastSmallNaLookupTable,
    query: *mut BLAST_SequenceBlk,
) -> i32 {
    let mut i: i32;
    let mut overflow_cells_needed: i32 = 2;
    let mut overflow_cursor: i32 = 2;
    let mut longest_chain: i32 = 0;

    /* find out how many cells need the overflow array. The
    backbone holds at most one hit per cell, so any cells
    that need more than that must go into the overflow array
    (along with a trailing null). */
    i = 0;
    while i < (*lookup).backbone_size {
        if !(*thin_backbone.offset(i as isize)).is_null() {
            let num_hits: i32 = *(*thin_backbone.offset(i as isize)).add(1);
            if num_hits > 1 {
                overflow_cells_needed += num_hits + 1;
            }
            longest_chain = MAX(longest_chain, num_hits);
        }
        i += 1;
    }

    /* there is a hard limit to the number of query offsets
    allowed in the overflow array. Although unlikely, it
    is technically possible to index a query sequence that
    has so many trailing nulls in the overflow array that
    the limit gets exceeded */
    if overflow_cells_needed >= 32768 {
        i = 0;
        while i < (*lookup).backbone_size {
            sfree!(*thin_backbone.offset(i as isize));
            i += 1;
        }
        return -1;
    }

    /* compute a compressed representation of the query, used
    for computing ungapped extensions */
    blast_compress_blastna_sequence(query);

    /* allocate the new lookup table */
    (*lookup).final_backbone = malloc((*lookup).backbone_size as usize * size_of::<i16>()).cast();
    debug_assert!(!(*lookup).final_backbone.is_null());

    (*lookup).longest_chain = longest_chain;

    /* allocate the overflow array */
    if overflow_cells_needed > 0 {
        (*lookup).overflow = malloc(overflow_cells_needed as usize * size_of::<i16>()).cast();
        debug_assert!(!(*lookup).overflow.is_null());
    }

    /* for each position in the lookup table backbone, */
    i = 0;
    while i < (*lookup).backbone_size {
        let mut j: i32;
        let num_hits: i32;

        /* skip if there are no hits in cell i */
        if (*thin_backbone.offset(i as isize)).is_null() {
            *(*lookup).final_backbone.offset(i as isize) = -1;
            i += 1;
            continue;
        }
        num_hits = *(*thin_backbone.offset(i as isize)).add(1);

        if num_hits == 1 {
            /* if there is only one hit, it goes into the backbone */
            *(*lookup).final_backbone.offset(i as isize) = *(*thin_backbone.offset(i as isize)).add(2) as i16;
        } else {
            /* for more than one hit, the backbone stores
            -(overflow offset where hits occur). Since a
            cell value of -1 is reserved to mean 'empty cell',
            the value stored begins at -2 */
            *(*lookup).final_backbone.offset(i as isize) = -overflow_cursor as i16;
            j = 0;
            while j < num_hits {
                *(*lookup).overflow.offset(post_inc!(overflow_cursor) as isize) =
                    *(*thin_backbone.offset(i as isize)).offset((j + 2) as isize) as i16;
                j += 1;
            }

            /* we don't have the room to store the number of hits,
            so append a null to the end of the list to signal
            that the current chain is finished */
            *(*lookup).overflow.offset(post_inc!(overflow_cursor) as isize) = -1;
        }

        /* done with this chain */
        sfree!(*thin_backbone.offset(i as isize));
        i += 1;
    }

    (*lookup).overflow_size = overflow_cursor;

    0
}

/// Changes the list of locations into a list of
/// the intervals between locations (the inverse).
/// @param locations input list [in]
/// @param length (query) sequence length [in]
/// @return inverted BlastSeqLoc
pub unsafe extern "C-unwind" fn s_seq_loc_list_invert(
    mut locations: *const BlastSeqLoc,
    length: i32,
) -> *mut BlastSeqLoc {
    let mut retval: *mut BlastSeqLoc = null_mut();
    let mut tail: *mut BlastSeqLoc = null_mut(); /* Tail of the list. */
    let mut start: i32;
    let mut stop: i32;

    debug_assert!(!locations.is_null());

    start = 0;
    stop = MAX(0, (*(*locations).ssr).left - 1);

    if stop - start > 2 {
        tail = blast_seq_loc_new(&raw mut retval, start, stop);
    }

    while !locations.is_null() {
        start = (*(*locations).ssr).right + 1;
        locations = (*locations).next;

        if !locations.is_null() {
            stop = (*(*locations).ssr).left - 1;
        } else {
            stop = length - 1;
        }

        if retval.is_null() {
            tail = blast_seq_loc_new(&raw mut retval, start, stop);
        } else {
            tail = blast_seq_loc_new(&raw mut tail, start, stop);
        }
    }
    retval
}

/// Determine whether mask at hash is enabled from the QuerySetUpOptions
pub unsafe extern "C-unwind" fn s_has_mask_at_hash_enabled(query_options: *const QuerySetUpOptions) -> Boolean {
    if query_options.is_null() {
        return FALSE;
    }
    if s_blast_filter_options_mask_at_hash((*query_options).filtering_options) != 0 {
        return TRUE;
    }
    if !(*query_options).filter_string.is_null()
        && !strstr((*query_options).filter_string, c"m".as_ptr()).is_null()
    {
        return TRUE;
    }
    FALSE
}

/// Create a new small nucleotide lookup table.
/// @param query The query sequence block (if concatenated sequence, the
///        individual strands/sequences must be separated by a 0x0f byte)[in]
/// @param locations The locations to be included in the lookup table,
///        e.g. [0,length-1] for full sequence. NULL means no sequence. [in]
/// @param lut Pointer to the lookup table to be created [out]
/// @param opt Options for lookup table creation [in]
/// @param query_options query options used to get filtering options [in]
/// @param lut_width The number of nucleotides in one lookup table word [in]
/// @return 0 if successful, nonzero on failure
pub unsafe extern "C-unwind" fn blast_small_na_lookup_table_new(
    query: *mut BLAST_SequenceBlk,
    locations: *mut BlastSeqLoc,
    lut: *mut *mut BlastSmallNaLookupTable,
    opt: *const LookupTableOptions,
    _query_options: *const QuerySetUpOptions,
    lut_width: i32,
) -> i32 {
    let mut status: i32 = 0;
    let mut thin_backbone: *mut *mut i32;
    let mut lookup: *mut BlastSmallNaLookupTable = calloc(1, size_of::<BlastSmallNaLookupTable>()).cast();

    debug_assert!(!lookup.is_null());

    (*lookup).word_length = (*opt).word_size;
    (*lookup).lut_word_length = lut_width;
    (*lookup).backbone_size = 1i32 << BITS_PER_NUC * (*lookup).lut_word_length;
    (*lookup).mask = (*lookup).backbone_size - 1;
    (*lookup).overflow = null_mut();
    (*lookup).scan_step = (*lookup).word_length - (*lookup).lut_word_length + 1;

    thin_backbone = calloc((*lookup).backbone_size as usize, size_of::<*mut i32>()).cast();
    debug_assert!(!thin_backbone.is_null());

    blast_lookup_index_query_exact_matches(
        thin_backbone,
        (*lookup).word_length,
        BITS_PER_NUC,
        (*lookup).lut_word_length,
        query,
        locations,
    );
    if !locations.is_null() && (*lookup).word_length > (*lookup).lut_word_length {
        /* because we use compressed query, we must always check masked location*/
        (*lookup).masked_locations = s_seq_loc_list_invert(locations, (*query).length);
    }

    status = s_blast_small_na_lookup_finalize(thin_backbone, lookup, query);
    if status != 0 {
        lookup = blast_small_na_lookup_table_destruct(lookup);
    }

    sfree!(thin_backbone);
    *lut = lookup;
    status
}

pub unsafe extern "C-unwind" fn blast_small_na_lookup_table_destruct(
    mut lookup: *mut BlastSmallNaLookupTable,
) -> *mut BlastSmallNaLookupTable {
    sfree!((*lookup).final_backbone);
    sfree!((*lookup).overflow);
    if !(*lookup).masked_locations.is_null() {
        (*lookup).masked_locations = blast_seq_loc_free((*lookup).masked_locations);
    }
    sfree!(lookup);
    null_mut()
}

/// Pack the data structures comprising a nucleotide lookup table
/// into their final form
/// @param thin_backbone structure containing indexed query offsets [in][out]
/// @param lookup the lookup table [in]
pub unsafe extern "C-unwind" fn s_blast_na_lookup_finalize(
    thin_backbone: *mut *mut i32,
    lookup: *mut BlastNaLookupTable,
) {
    let mut i: i32;
    let mut overflow_cells_needed: i32 = 0;
    let mut overflow_cursor: i32 = 0;
    let mut longest_chain: i32 = 0;
    let pv: *mut u32;

    /* allocate the new lookup table */
    (*lookup).thick_backbone =
        calloc((*lookup).backbone_size as usize, size_of::<NaLookupBackboneCell>()).cast();
    debug_assert!(!(*lookup).thick_backbone.is_null());

    /* allocate the pv_array */
    (*lookup).pv = calloc((((*lookup).backbone_size >> PV_ARRAY_BTS) + 1) as usize, size_of::<u32>()).cast();
    pv = (*lookup).pv;
    debug_assert!(!pv.is_null());

    /* find out how many cells need the overflow array */
    i = 0;
    while i < (*lookup).backbone_size {
        if !(*thin_backbone.offset(i as isize)).is_null() {
            let num_hits: i32 = *(*thin_backbone.offset(i as isize)).add(1);
            if num_hits > NA_HITS_PER_CELL {
                overflow_cells_needed += num_hits;
            }
            longest_chain = MAX(longest_chain, num_hits);
        }
        i += 1;
    }

    (*lookup).longest_chain = longest_chain;

    /* allocate the overflow array */
    if overflow_cells_needed > 0 {
        (*lookup).overflow = calloc(overflow_cells_needed as usize, size_of::<i32>()).cast();
        debug_assert!(!(*lookup).overflow.is_null());
    }

    /* for each position in the lookup table backbone, */
    i = 0;
    while i < (*lookup).backbone_size {
        let mut j: i32;
        let num_hits: i32;

        /* skip if there are no hits in cell i */
        if (*thin_backbone.offset(i as isize)).is_null() {
            i += 1;
            continue;
        }
        num_hits = *(*thin_backbone.offset(i as isize)).add(1);
        (*(*lookup).thick_backbone.offset(i as isize)).num_used = num_hits;

        *pv.offset((i >> PV_ARRAY_BTS) as isize) |= 1u32 << (i & PV_ARRAY_MASK);

        /* if there are few enough hits, copy them into
        the thick_backbone cell; otherwise copy all
        hits to the overflow array */
        if num_hits <= NA_HITS_PER_CELL {
            j = 0;
            while j < num_hits {
                (*(*lookup).thick_backbone.offset(i as isize)).payload.entries[j as usize] =
                    *(*thin_backbone.offset(i as isize)).offset((j + 2) as isize);
                j += 1;
            }
        } else {
            (*(*lookup).thick_backbone.offset(i as isize)).payload.overflow_cursor = overflow_cursor;
            j = 0;
            while j < num_hits {
                *(*lookup).overflow.offset(overflow_cursor as isize) =
                    *(*thin_backbone.offset(i as isize)).offset((j + 2) as isize);
                overflow_cursor += 1;
                j += 1;
            }
        }

        /* done with this chain */
        sfree!(*thin_backbone.offset(i as isize));
        i += 1;
    }

    (*lookup).overflow_size = overflow_cursor;
}

/// Create a new nucleotide lookup table.
/// @param query The query sequence block (if concatenated sequence, the
///        individual strands/sequences must be separated by a 0x0f byte)[in]
/// @param locations The locations to be included in the lookup table,
///        e.g. [0,length-1] for full sequence. NULL means no sequence. [in]
/// @param lut Pointer to the lookup table to be created [out]
/// @param opt Options for lookup table creation [in]
/// @param query_options query options used to get filtering options [in]
/// @param lut_width The number of nucleotides in one lookup table word [in]
/// @return 0 if successful, nonzero on failure
pub unsafe extern "C-unwind" fn blast_na_lookup_table_new(
    query: *mut BLAST_SequenceBlk,
    locations: *mut BlastSeqLoc,
    lut: *mut *mut BlastNaLookupTable,
    opt: *const LookupTableOptions,
    query_options: *const QuerySetUpOptions,
    lut_width: i32,
) -> i32 {
    let mut thin_backbone: *mut *mut i32;
    *lut = calloc(1, size_of::<BlastNaLookupTable>()).cast();
    let lookup: *mut BlastNaLookupTable = *lut;

    debug_assert!(!lookup.is_null());

    (*lookup).word_length = (*opt).word_size;
    (*lookup).lut_word_length = lut_width;
    (*lookup).backbone_size = 1i32 << BITS_PER_NUC * (*lookup).lut_word_length;
    (*lookup).mask = (*lookup).backbone_size - 1;
    (*lookup).overflow = null_mut();
    (*lookup).scan_step = (*lookup).word_length - (*lookup).lut_word_length + 1;

    thin_backbone = calloc((*lookup).backbone_size as usize, size_of::<*mut i32>()).cast();
    debug_assert!(!thin_backbone.is_null());

    blast_lookup_index_query_exact_matches(
        thin_backbone,
        (*lookup).word_length,
        BITS_PER_NUC,
        (*lookup).lut_word_length,
        query,
        locations,
    );
    if !locations.is_null()
        && (*lookup).word_length > (*lookup).lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        (*lookup).masked_locations = s_seq_loc_list_invert(locations, (*query).length);
    }
    s_blast_na_lookup_finalize(thin_backbone, lookup);
    sfree!(thin_backbone);
    0
}

pub unsafe extern "C-unwind" fn blast_na_lookup_table_destruct(
    mut lookup: *mut BlastNaLookupTable,
) -> *mut BlastNaLookupTable {
    sfree!((*lookup).thick_backbone);
    sfree!((*lookup).overflow);
    if !(*lookup).masked_locations.is_null() {
        (*lookup).masked_locations = blast_seq_loc_free((*lookup).masked_locations);
    }
    sfree!((*lookup).pv);
    sfree!(lookup);
    null_mut()
}

/// Convert weight, template length and template type from input options into
/// an MBTemplateType enum
pub unsafe extern "C-unwind" fn s_get_disc_template_type(
    weight: i32,
    length: u8,
    type_: EDiscWordType,
) -> EDiscTemplateType {
    if weight == 11 {
        if length == 16 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_11_16_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_11_16_Optimal;
            }
        } else if length == 18 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_11_18_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_11_18_Optimal;
            }
        } else if length == 21 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_11_21_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_11_21_Optimal;
            }
        }
    } else if weight == 12 {
        if length == 16 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_12_16_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_12_16_Optimal;
            }
        } else if length == 18 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_12_18_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_12_18_Optimal;
            }
        } else if length == 21 {
            if type_ == eMBWordCoding || type_ == eMBWordTwoTemplates {
                return eDiscTemplate_12_21_Coding;
            } else if type_ == eMBWordOptimal {
                return eDiscTemplate_12_21_Optimal;
            }
        }
    }
    return eDiscTemplateContiguous; /* All unsupported cases default to 0 */
}

/// Fills in the hashtable and next_pos fields of BlastMBLookupTable*
/// for the discontiguous case.
///
/// @param query the query sequence [in]
/// @param location locations on the query to be indexed in table [in]
/// @param mb_lt the (already allocated) megablast lookup
///              table structure [in|out]
/// @param lookup_options specifies the word_size and template options [in]
/// @return zero on success, negative number on failure.
pub unsafe extern "C-unwind" fn s_fill_disc_mb_table(
    query: *mut BLAST_SequenceBlk,
    location: *mut BlastSeqLoc,
    mb_lt: *mut BlastMBLookupTable,
    lookup_options: *const LookupTableOptions,
) -> i16 {
    let mut loc: *mut BlastSeqLoc;
    let template_type: EDiscTemplateType;
    let mut second_template_type: EDiscTemplateType = eDiscTemplateContiguous;
    let k_two_templates: Boolean =
        ((*lookup_options).mb_template_type == eMBWordTwoTemplates as i32) as Boolean;
    let mut pv_array: *mut u32 = null_mut();
    let pv_array_bts: i32;
    let mut index: i32;
    let template_length: i32;
    /* The calculation of the longest chain can be cpu intensive for
    long queries or sets of queries. So we use a helper_array to
    keep track of this, but compress it by kCompressionFactor so
    it stays in cache.  Hence we only end up with a conservative
    (high) estimate for longest_chain, but this does not seem to
    affect the overall performance of the rest of the program. */
    let mut longest_chain: u32;
    let mut helper_array: *mut u32 = null_mut(); /* Helps to estimate longest chain. */
    let mut helper_array2: *mut u32 = null_mut(); /* Helps to estimate longest chain. */
    let k_compression_factor: i32 = 2048; /* compress helper_array by this much */

    debug_assert!(!mb_lt.is_null());
    debug_assert!((*lookup_options).mb_template_length > 0);

    (*mb_lt).next_pos = calloc(((*query).length + 1) as usize, size_of::<i32>()).cast();
    if (*mb_lt).next_pos.is_null() {
        return -1;
    }

    helper_array =
        calloc(((*mb_lt).hashsize / k_compression_factor as i64) as usize, size_of::<u32>()).cast();
    if helper_array.is_null() {
        if !(*mb_lt).next_pos.is_null() {
            free((*mb_lt).next_pos.cast());
        }
        return -1;
    }

    template_type = s_get_disc_template_type(
        (*lookup_options).word_size,
        (*lookup_options).mb_template_length as u8,
        (*lookup_options).mb_template_type as EDiscWordType,
    );

    debug_assert!(template_type != eDiscTemplateContiguous);

    (*mb_lt).template_type = template_type;
    (*mb_lt).two_templates = k_two_templates;
    /* For now leave only one possibility for the second template.
    Note that the intention here is to select both the coding
    and the optimal templates for one combination of word size
    and template length. */
    if k_two_templates != 0 {
        /* Use the temporaray to avoid annoying ICC warning. */
        let temp_int: i32 = (template_type + 1) as i32;
        (*mb_lt).second_template_type = temp_int as EDiscTemplateType;
        second_template_type = (*mb_lt).second_template_type;

        (*mb_lt).hashtable2 = calloc((*mb_lt).hashsize as usize, size_of::<i32>()).cast();
        (*mb_lt).next_pos2 = calloc(((*query).length + 1) as usize, size_of::<i32>()).cast();
        helper_array2 =
            calloc(((*mb_lt).hashsize / k_compression_factor as i64) as usize, size_of::<u32>()).cast();
        if (*mb_lt).hashtable2.is_null() || (*mb_lt).next_pos2.is_null() || helper_array2.is_null() {
            return -1;
        }
    }

    (*mb_lt).discontiguous = TRUE;
    (*mb_lt).template_length = (*lookup_options).mb_template_length;
    template_length = (*lookup_options).mb_template_length;
    pv_array = (*mb_lt).pv_array;
    pv_array_bts = (*mb_lt).pv_array_bts;

    loc = location;
    while !loc.is_null() {
        let from: i32;
        let to: i32;
        let mut accum: u64 = 0;
        let mut ecode1: i32 = 0;
        let mut ecode2: i32 = 0;
        let mut pos: *mut u8;
        let mut seq: *mut u8;
        let mut val: u8;

        /* A word is added to the table after the last base
        in the word is read in. At that point, the start
        offset of the word is (template_length-1) positions
        behind. This index is also incremented, because
        lookup table indices are 1-based (offset 0 is reserved). */
        from = (*(*loc).ssr).left - (template_length - 2);
        to = (*(*loc).ssr).right - (template_length - 2);
        seq = (*query).sequence_start.offset((*(*loc).ssr).left as isize);
        pos = seq.offset(template_length as isize);

        index = from;
        while index <= to {
            val = *pre_inc!(seq);
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                accum = 0;
                pos = seq.offset(template_length as isize);
                index += 1;
                continue;
            }

            /* get next base */
            accum = accum << BITS_PER_NUC | val as u64;
            if seq < pos {
                index += 1;
                continue;
            }
            /* compute the hashtable index for the first template
            and add 'index' at that position */
            ecode1 = compute_discontiguous_index(accum, template_type);
            if *(*mb_lt).hashtable.offset(ecode1 as isize) == 0 {
                PV_SET(pv_array, ecode1 as i64, pv_array_bts);
            } else {
                *helper_array.offset((ecode1 / k_compression_factor) as isize) += 1;
            }
            *(*mb_lt).next_pos.offset(index as isize) = *(*mb_lt).hashtable.offset(ecode1 as isize);
            *(*mb_lt).hashtable.offset(ecode1 as isize) = index;

            if k_two_templates == 0 {
                index += 1;
                continue;
            }

            /* repeat for the second template, if applicable */
            ecode2 = compute_discontiguous_index(accum, second_template_type);
            if *(*mb_lt).hashtable2.offset(ecode2 as isize) == 0 {
                PV_SET(pv_array, ecode2 as i64, pv_array_bts);
            } else {
                *helper_array2.offset((ecode2 / k_compression_factor) as isize) += 1;
            }
            *(*mb_lt).next_pos2.offset(index as isize) = *(*mb_lt).hashtable2.offset(ecode2 as isize);
            *(*mb_lt).hashtable2.offset(ecode2 as isize) = index;
            index += 1;
        }
        loc = (*loc).next;
    }

    longest_chain = 2;
    index = 0;
    while (index as i64) < (*mb_lt).hashsize / k_compression_factor as i64 {
        longest_chain = MAX(longest_chain, *helper_array.offset(index as isize));
        index += 1;
    }
    /* +1 because helper_array is not incremented for the first position of a
    word */
    (*mb_lt).longest_chain = (longest_chain + 1) as i32;
    sfree!(helper_array);

    if k_two_templates != 0 {
        longest_chain = 2;
        index = 0;
        while (index as i64) < (*mb_lt).hashsize / k_compression_factor as i64 {
            longest_chain = MAX(longest_chain, *helper_array2.offset(index as isize));
            index += 1;
        }
        /* +1 because helper_array2 is not incremented for the first position of a
        word */
        (*mb_lt).longest_chain = ((*mb_lt).longest_chain as u32 + (longest_chain + 1)) as i32;
        sfree!(helper_array2);
    }
    0
}

pub unsafe extern "C-unwind" fn s_fill_pv(
    query: *mut BLAST_SequenceBlk,
    location: *mut BlastSeqLoc,
    mb_lt: *mut BlastMBLookupTable,
    _lookup_options: *const LookupTableOptions,
) -> i16 {
    let mut loc: *mut BlastSeqLoc;
    /* 12-mers (or perhaps 8-mers) are used to build the lookup table
    and this is what kLutWordLength specifies. */
    let k_lut_word_length: i32 = (*mb_lt).lut_word_length;
    let k_lut_mask: i64 = (*mb_lt).hashsize - 1;
    /* The user probably specified a much larger word size (like 28)
    and this is what full_word_size is. */
    let full_word_size: i32 = (*mb_lt).word_length;
    let mut index: i32;
    let pv_array: *mut u32;
    let pv_array_bts: i32;

    debug_assert!(!mb_lt.is_null());

    pv_array = (*mb_lt).pv_array;
    pv_array_bts = (*mb_lt).pv_array_bts;

    loc = location;
    while !loc.is_null() {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let mut from: i32 = (*(*loc).ssr).left;
        let to: i32 = (*(*loc).ssr).right - k_lut_word_length;
        let mut ecode: i64 = 0;
        let last_offset: i32;
        let mut pos: *mut u8;
        let mut seq: *mut u8;
        let mut val: u8;
        //      int counter = 1; /* collect this many adjacent words */
        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if full_word_size > (*(*loc).ssr).right - (*(*loc).ssr).left + 1 {
            loc = (*loc).next;
            continue;
        }

        seq = (*query).sequence_start.offset(from as isize);
        pos = seq.offset(k_lut_word_length as isize);

        /* Also add 1 to all indices, because lookup table indices count
        from 1. */
        from -= k_lut_word_length - 2;
        last_offset = to + 2;

        index = from;
        while index <= last_offset {
            val = *pre_inc!(seq);
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq.offset(k_lut_word_length as isize);
                index += 1;
                continue;
            }

            /* get next base */
            ecode = (ecode << BITS_PER_NUC & k_lut_mask) + val as i64;
            if seq < pos {
                index += 1;
                continue;
            }

            PV_SET(pv_array, ecode, pv_array_bts);
            index += 1;
        }
        loc = (*loc).next;
    }

    0
}

/// Remove words that appear in polyA tails from the lookup table: string of As,
/// string of Ts, and As and Ts with one error.
pub unsafe extern "C-unwind" fn s_remove_poly_a_words(mb_lt: *mut BlastMBLookupTable) -> i16 {
    let word_size: i32 = (*mb_lt).lut_word_length;
    let mut word: i64;
    let mut i: i32;
    let mut k: i32;

    /* remove As and Ts */
    *(*mb_lt).hashtable.add(0) = 0;
    *(*mb_lt).hashtable.offset(((1i32 << 2 * word_size) - 1) as isize) = 0;

    if word_size < 16 {
        return 0;
    }

    debug_assert!(word_size == 16);

    /* remove As with a single error */
    i = 1;
    while i < 4 {
        word = i as i64;
        k = 0;
        while k < word_size {
            *(*mb_lt).hashtable.offset((word << k * 2) as isize) = 0;
            k += 1;
        }
        i += 1;
    }

    /* remove Ts with a single error */
    i = 0;
    while i < 3 {
        k = 0;
        while k < word_size {
            word = ((0xffffffff ^ (3i32 << k * 2) as u32 | (i << k * 2) as u32) & 0xffffffff) as i64;
            *(*mb_lt).hashtable.offset(word as isize) = 0;
            k += 1;
        }
        i += 1;
    }

    0
}

/// Fills in the hashtable and next_pos fields of BlastMBLookupTable*
/// for the contiguous case.
///
/// @param query the query sequence [in]
/// @param location locations on the query to be indexed in table [in]
/// @param mb_lt the (already allocated) megablast lookup table structure [in|out]
/// @return zero on success, negative number on failure.
pub unsafe extern "C-unwind" fn s_fill_contig_mb_table(
    query: *mut BLAST_SequenceBlk,
    location: *mut BlastSeqLoc,
    mb_lt: *mut BlastMBLookupTable,
    lookup_options: *const LookupTableOptions,
    counts: *mut u8,
) -> i16 {
    let mut loc: *mut BlastSeqLoc;
    /* 12-mers (or perhaps 8-mers) are used to build the lookup table
    and this is what kLutWordLength specifies. */
    let k_lut_word_length: i32 = (*mb_lt).lut_word_length;
    let k_lut_mask: i64 = (*mb_lt).hashsize - 1;
    /* The user probably specified a much larger word size (like 28)
    and this is what full_word_size is. */
    let full_word_size: i32 = (*mb_lt).word_length;
    let mut index: i32;
    let pv_array: *mut u32;
    let pv_array_bts: i32;
    /* The calculation of the longest chain can be cpu intensive for
    long queries or sets of queries. So we use a helper_array to
    keep track of this, but compress it by kCompressionFactor so
    it stays in cache.  Hence we only end up with a conservative
    (high) estimate for longest_chain, but this does not seem to
    affect the overall performance of the rest of the program. */
    let k_compression_factor: i32 = 2048; /* compress helper_array by this much */
    let mut longest_chain: u32;
    let mut helper_array: *mut u32;
    let k_db_filter: Boolean = (*lookup_options).db_filter;

    debug_assert!(!mb_lt.is_null());

    (*mb_lt).next_pos = calloc(((*query).length + 1) as usize, size_of::<i32>()).cast();
    if (*mb_lt).next_pos.is_null() {
        return -1;
    }

    pv_array = (*mb_lt).pv_array;
    pv_array_bts = (*mb_lt).pv_array_bts;

    helper_array =
        calloc(((*mb_lt).hashsize / k_compression_factor as i64) as usize, size_of::<u32>()).cast();
    if helper_array.is_null() {
        return -1;
    }

    /* if filtering by database word counts, then reset the pv array to avoid
    too many bits set for database scanning */
    if k_db_filter != 0 {
        memset(
            pv_array.cast(),
            0,
            (((*mb_lt).hashsize >> (*mb_lt).pv_array_bts) * PV_ARRAY_BYTES as i64) as usize,
        );
    }

    loc = location;
    while !loc.is_null() {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let mut from: i32 = (*(*loc).ssr).left;
        let to: i32 = (*(*loc).ssr).right - k_lut_word_length;
        let mut ecode: i64 = 0;
        let last_offset: i32;
        let mut pos: *mut u8;
        let mut seq: *mut u8;
        let mut val: u8;
        let max_word_count: u8 = (*lookup_options).max_db_word_count;
        //      int counter = 1; /* collect this many adjacent words */
        let mut shift: i32 = 0;
        let mut pos_shift: i32 = 0;
        if (*lookup_options).stride > 0 {
            shift = ((*lookup_options).stride - 1) as i32;
            pos_shift = k_lut_word_length + 1;
        }

        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if full_word_size > (*(*loc).ssr).right - (*(*loc).ssr).left + 1 {
            loc = (*loc).next;
            continue;
        }

        seq = (*query).sequence_start.offset(from as isize);
        pos = seq.offset(k_lut_word_length as isize);

        /* Also add 1 to all indices, because lookup table indices count
        from 1. */
        from -= k_lut_word_length - 2;
        last_offset = to + 2;

        index = from;
        while index <= last_offset {
            val = *pre_inc!(seq);
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq.offset(k_lut_word_length as isize);
                index += 1;
                continue;
            }

            /* get next base */
            ecode = (ecode << BITS_PER_NUC & k_lut_mask) + val as i64;
            if seq < pos {
                index += 1;
                continue;
            }

            /* if filtering by database word count, then do not add words
            with too many counts */
            if k_db_filter != 0 {
                if ecode & 1 == 0 {
                    if *counts.offset((ecode / 2) as isize) as i32 >> 4 >= max_word_count as i32 {
                        index += 1;
                        continue;
                    }
                } else {
                    if *counts.offset((ecode / 2) as isize) & 0xf >= max_word_count {
                        index += 1;
                        continue;
                    }
                }
            }

            /* collect 1 word and skip lookup_options->stride */
            /*
            if (!counter) {
            pos = seq + lookup_options->stride;
            counter = 1;

            continue;
            }
            if (lookup_options->stride) {
            counter--;
            }
            */
            if *(*mb_lt).hashtable.offset(ecode as isize) == 0 {
                PV_SET(pv_array, ecode, pv_array_bts);
            } else {
                *helper_array.offset((ecode / k_compression_factor as i64) as isize) += 1;
            }
            *(*mb_lt).next_pos.offset(index as isize) = *(*mb_lt).hashtable.offset(ecode as isize);
            *(*mb_lt).hashtable.offset(ecode as isize) = index;

            /* skip shift words */
            index += shift;
            seq = seq.offset(shift as isize);
            pos = seq.offset(pos_shift as isize);
            index += 1;
        }
        loc = (*loc).next;
    }

    if blast_program_is_mapping((*lookup_options).program_number) != 0 {
        s_remove_poly_a_words(mb_lt);
    }

    longest_chain = 2;
    index = 0;
    while (index as i64) < (*mb_lt).hashsize / k_compression_factor as i64 {
        longest_chain = MAX(longest_chain, *helper_array.offset(index as isize));
        index += 1;
    }

    (*mb_lt).longest_chain = longest_chain as i32;
    sfree!(helper_array);
    0
}

/// Scan a subject sequecne and update words counters, for 16-base words with
///  scan step of 1. The counters are 4-bit and counting is done up to 10.
///
/// @param sequence Subject sequence [in]
/// @param mb_lt Megablast lookup table [in|out]
/// @param counts Word counters [in|out]
pub unsafe extern "C-unwind" fn s_mb_count_words_in_subject_16_1(
    sequence: *const BLAST_SequenceBlk,
    mb_lt: *mut BlastMBLookupTable,
    counts: *mut u8,
    max_word_count: u8,
) -> i16 {
    let s: *mut u8;
    let mut i: i32;
    let mask: i64 = (*mb_lt).hashsize - 1;
    let mut word: i64;
    let mut index: i64;
    let mut w: i64;
    let k_num_words: i32 = (*sequence).length - (*mb_lt).lut_word_length;

    let pv: *mut u32 = (*mb_lt).pv_array;
    let pv_array_bts: i32 = (*mb_lt).pv_array_bts;
    let mut shift: i32;

    if sequence.is_null() || counts.is_null() || mb_lt.is_null() || pv.is_null() {
        return -1;
    }

    debug_assert!((*mb_lt).lut_word_length == 16);

    /* scan the words in the sequence */
    shift = 8;
    s = (*sequence).sequence;
    w = (*s.add(0) as i64) << 24 | (*s.add(1) as i64) << 16 | (*s.add(2) as i64) << 8 | *s.add(3) as i64;
    i = 0;
    while i < k_num_words {
        if i % COMPRESSION_RATIO == 0 {
            shift = 8;
            w = w << 8 | *s.offset((i / COMPRESSION_RATIO + 4) as isize) as i64;
        } else {
            shift -= 2;
            debug_assert!(shift > 0);
        }

        word = w >> shift & mask;

        /* skip words that do not appear in the query */
        if PV_TEST(pv, word, pv_array_bts) == 0 {
            i += 1;
            continue;
        }

        /* update the counter */
        index = word / 2;
        if word & 1 != 0 {
            if *counts.offset(index as isize) & 0xf < max_word_count {
                *counts.offset(index as isize) += 1;
            }
        } else {
            if *counts.offset(index as isize) as i32 >> 4 < max_word_count as i32 {
                *counts.offset(index as isize) = (*counts.offset(index as isize) as i32 + (1 << 4)) as u8;
            }
        }
        i += 1;
    }

    0
}

/// Scan database sequences and count query words that appear in the database.
///  Then reset pv_array bits that correspond to words that do not appear in
///  in the database, or appear 10 or more times
///
/// @param seq_src Source for subject sequences [in]
/// @param mb_lt Megablast lookuptable [in|out]
pub unsafe extern "C-unwind" fn s_scan_subject_for_word_counts(
    seq_src: *mut BlastSeqSrc,
    mb_lt: *mut BlastMBLookupTable,
    counts: *mut u8,
    max_word_count: u8,
) -> i16 {
    let itr: *mut BlastSeqSrcIterator;
    let mut seq_arg: BlastSeqSrcGetSeqArg = core::mem::zeroed();
    let pv: *mut u32 = (*mb_lt).pv_array;

    if seq_src.is_null() || pv.is_null() || counts.is_null() {
        return -1;
    }

    memset((&raw mut seq_arg).cast(), 0, size_of::<BlastSeqSrcGetSeqArg>());
    seq_arg.encoding = eBlastEncodingProtein;

    /* scan subject sequences and update the counters for each */
    blast_seq_src_reset_chunk_iterator(seq_src);
    itr = blast_seq_src_iterator_new_ex(MAX(blast_seq_src_get_num_seqs(seq_src) / 100, 1) as u32);
    while {
        seq_arg.oid = blast_seq_src_iterator_next(seq_src, itr);
        seq_arg.oid != BLAST_SEQSRC_EOF
    } {
        blast_seq_src_get_sequence(seq_src, &raw mut seq_arg);
        s_mb_count_words_in_subject_16_1(seq_arg.seq, mb_lt, counts, max_word_count);
        blast_seq_src_release_sequence(seq_src, &raw mut seq_arg);
    }

    blast_sequence_blk_free(seq_arg.seq);
    blast_seq_src_iterator_free(itr);

    0
}

/// Documentation in mb_lookup.h
pub unsafe extern "C-unwind" fn blast_mb_lookup_table_new(
    query: *mut BLAST_SequenceBlk,
    location: *mut BlastSeqLoc,
    mb_lt_ptr: *mut *mut BlastMBLookupTable,
    lookup_options: *const LookupTableOptions,
    query_options: *const QuerySetUpOptions,
    approx_table_entries: i32,
    lut_width: i32,
    seqsrc: *mut BlastSeqSrc,
) -> i16 {
    let mut pv_size: i32;
    let mut status: i16 = 0;
    let mb_lt: *mut BlastMBLookupTable;
    let k_target_pv_size: i32 = 131072;
    let k_small_query_cutoff: i32 = 15000;
    let k_large_query_cutoff: i32 = 800000;
    let mut counts: *mut u8 = null_mut(); /* array of word counts */

    *mb_lt_ptr = null_mut();

    if location.is_null() || query.is_null() {
        /* Empty sequence location provided */
        return -1;
    }

    mb_lt = calloc(1, size_of::<BlastMBLookupTable>()).cast();
    if mb_lt.is_null() {
        return -1;
    }

    debug_assert!(lut_width >= 9);
    (*mb_lt).word_length = (*lookup_options).word_size;
    /*   mb_lt->skip = lookup_options->skip; */
    (*mb_lt).stride = ((*lookup_options).stride > 0) as Boolean;
    (*mb_lt).lut_word_length = lut_width;
    (*mb_lt).hashsize = (1u64 << BITS_PER_NUC * (*mb_lt).lut_word_length) as i64;

    (*mb_lt).hashtable = calloc((*mb_lt).hashsize as usize, size_of::<i32>()).cast();
    if (*mb_lt).hashtable.is_null() {
        blast_mb_lookup_table_destruct(mb_lt);
        return -1;
    }

    if !location.is_null()
        && (*mb_lt).word_length > (*mb_lt).lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        (*mb_lt).masked_locations = s_seq_loc_list_invert(location, (*query).length);
    }

    /* Allocate the PV array. To fit in the external cache of
    latter-day microprocessors, the PV array cannot have one
    bit for for every lookup table entry. Instead we choose
    a size that should fit in cache and make a single bit
    of the PV array handle multiple hashtable entries if
    necessary.

    If the query is too small or too large, the compression
    should be higher. Small queries don't reuse the PV array,
    and large queries saturate it. In either case, cache
    is better used on something else */
    if (*mb_lt).lut_word_length <= 12 {
        if (*mb_lt).hashsize <= (8 * k_target_pv_size) as i64 {
            pv_size = ((*mb_lt).hashsize >> PV_ARRAY_BTS) as i32;
        } else {
            pv_size = k_target_pv_size / PV_ARRAY_BYTES;
        }
    } else {
        /* use 8M-byte pv array for large lut word (only size 16 implemented
        currently) */
        pv_size = k_target_pv_size * 64 / PV_ARRAY_BYTES;
    }

    if (*lookup_options).db_filter == 0
        && (approx_table_entries <= k_small_query_cutoff || approx_table_entries >= k_large_query_cutoff)
    {
        pv_size = pv_size / 2;
    }

    (*mb_lt).pv_array_bts = ilog2((*mb_lt).hashsize / pv_size as i64);
    (*mb_lt).pv_array = calloc(PV_ARRAY_BYTES as usize, pv_size as usize).cast();
    if (*mb_lt).pv_array.is_null() {
        blast_mb_lookup_table_destruct(mb_lt);
        return -1;
    }

    /* allocate word counters, to save memory we are using 4 bits per word */
    if (*lookup_options).db_filter != 0 {
        counts = calloc(((*mb_lt).hashsize / 2) as usize, size_of::<u8>()).cast();
        if counts.is_null() {
            blast_mb_lookup_table_destruct(mb_lt);
            return -1;
        }
    }

    if (*lookup_options).db_filter != 0 {
        s_fill_pv(query, location, mb_lt, lookup_options);
        s_scan_subject_for_word_counts(seqsrc, mb_lt, counts, (*lookup_options).max_db_word_count);
    }

    if (*lookup_options).mb_template_length > 0 {
        /* discontiguous megablast */
        (*mb_lt).scan_step = 1;
        status = s_fill_disc_mb_table(query, location, mb_lt, lookup_options);
    } else {
        /* contiguous megablast */
        (*mb_lt).scan_step = (*mb_lt).word_length - (*mb_lt).lut_word_length + 1;
        status = s_fill_contig_mb_table(query, location, mb_lt, lookup_options, counts);

        if status != 0 {
            blast_mb_lookup_table_destruct(mb_lt);
            return -1;
        }
    }

    if (*lookup_options).db_filter != 0 && !counts.is_null() {
        free(counts.cast());
    }

    if status > 0 {
        blast_mb_lookup_table_destruct(mb_lt);
        return status;
    }

    *mb_lt_ptr = mb_lt;
    0
}

pub unsafe extern "C-unwind" fn blast_mb_lookup_table_destruct(
    mut mb_lt: *mut BlastMBLookupTable,
) -> *mut BlastMBLookupTable {
    if mb_lt.is_null() {
        return null_mut();
    }

    sfree!((*mb_lt).hashtable);
    sfree!((*mb_lt).next_pos);
    sfree!((*mb_lt).hashtable2);
    sfree!((*mb_lt).next_pos2);
    sfree!((*mb_lt).pv_array);
    if !(*mb_lt).masked_locations.is_null() {
        (*mb_lt).masked_locations = blast_seq_loc_free((*mb_lt).masked_locations);
    }
    sfree!(mb_lt);
    mb_lt
}

/// Hash function: Fowler-Noll-Vo (FNV) hash
/// http://www.isthe.com/chongo/tech/comp/fnv/index.html
pub unsafe extern "C-unwind" fn fnv_hash(seq: *mut u8, mask: u32) -> u32 {
    let fnv_prime: u32 = 16777619;
    let fnv_offset_basis: u32 = 2166136261;
    let mut i: i32;
    let mut hash: u32;

    hash = fnv_offset_basis;
    i = 0;
    while i < 4 {
        hash = hash.wrapping_mul(fnv_prime);
        hash ^= *seq.offset(i as isize) as u32;
        i += 1;
    }

    hash & mask
}

pub unsafe extern "C-unwind" fn s_na_hash_lookup_fill_pv(
    query: *mut BLAST_SequenceBlk,
    locations: *mut BlastSeqLoc,
    lookup: *mut BlastNaHashLookupTable,
) -> i16 {
    let mut loc: *mut BlastSeqLoc;
    let word_length: i32;
    let lut_word_length: i32;
    let mut pv: *mut u32 = null_mut();
    let pv_array_bts: i32 = (*lookup).pv_array_bts;

    debug_assert!(!lookup.is_null());

    word_length = (*lookup).word_length;
    lut_word_length = (*lookup).lut_word_length;
    pv = (*lookup).pv;
    debug_assert!(!pv.is_null());

    loc = locations;
    while !loc.is_null() {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let from: i32 = (*(*loc).ssr).left;
        let to: i32 = (*(*loc).ssr).right;
        let mut ecode: u32 = 0;
        let mut pos: *mut u8;
        let mut seq: *mut u8;
        let end: *mut u8;
        let mut base: u8;

        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if word_length > (*(*loc).ssr).right - (*(*loc).ssr).left + 1 {
            loc = (*loc).next;
            continue;
        }

        seq = (*query).sequence.offset(from as isize);
        pos = seq.offset(lut_word_length as isize).sub(1);
        end = (*query).sequence.offset(to as isize).add(1);

        while seq < end {
            base = *seq;
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if base as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq.offset(lut_word_length as isize);
                seq = seq.add(1);
                continue;
            }

            /* get next base */
            ecode = ecode << BITS_PER_NUC | base as u32;
            if seq < pos {
                seq = seq.add(1);
                continue;
            }

            PV_SET(pv, ecode as i64, pv_array_bts);
            seq = seq.add(1);
        }
        loc = (*loc).next;
    }

    0
}

/// Get number of set bits (adapted
/// from http://graphics.stanford.edu/~seander/bithacks.html)
/// @param v Bit vector [in]
/// @return Number of set bits
pub unsafe extern "C-unwind" fn s_popcount(mut v: u32) -> u32 {
    if v == 0 {
        return 0; // early bailout for sparse vectors
    }
    v = v - (v >> 1 & 0x55555555);
    v = (v & 0x33333333) + (v >> 2 & 0x33333333);
    v = v + (v >> 4) & 0xF0F0F0F;
    v = v.wrapping_mul(0x1010101);

    return v >> 24; // count
}

/// Sparse array of Uint1 implemented with a bitfield. The implementation
/// assumes that indices present are known beforehand and the array is used
/// only to access values with certain indices
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSparseUint1Array {
    /// bitfield with bits set for present indices
    pub bitfield: *mut u32,
    /// array of values for present indices
    pub values: *mut u8,
    /// cumulative number of bits set
    pub counts: *mut i32,
    /// number of values present in the array
    pub num_elements: u32,
    /// length of the bitfield
    pub length: u32,
}

pub unsafe extern "C-unwind" fn blast_sparse_uint1_array_free(
    array: *mut BlastSparseUint1Array,
) -> *mut BlastSparseUint1Array {
    if array.is_null() {
        return null_mut();
    }

    if !(*array).values.is_null() {
        free((*array).values.cast());
    }

    if !(*array).counts.is_null() {
        free((*array).counts.cast());
    }

    free(array.cast());

    null_mut()
}

pub unsafe extern "C-unwind" fn blast_sparse_uint1_array_new(
    bitfield: *mut u32,
    len: i64,
) -> *mut BlastSparseUint1Array {
    let mut i: i32;
    let retval: *mut BlastSparseUint1Array = calloc(1, size_of::<BlastSparseUint1Array>()).cast();

    if retval.is_null() || bitfield.is_null() {
        return null_mut();
    }

    (*retval).bitfield = bitfield;
    (*retval).length = (len >> PV_ARRAY_BTS) as u32;
    (*retval).counts = calloc((*retval).length as usize, size_of::<i32>()).cast();
    if (*retval).counts.is_null() {
        blast_sparse_uint1_array_free(retval);
        return null_mut();
    }

    *(*retval).counts.add(0) = s_popcount(*(*retval).bitfield.add(0)) as i32;
    i = 1;
    while (i as u32) < (*retval).length {
        *(*retval).counts.offset(i as isize) = (*(*retval).counts.offset((i - 1) as isize) as u32
            + s_popcount(*(*retval).bitfield.offset(i as isize)))
            as i32;
        i += 1;
    }

    let num_elements: i32 = *(*retval).counts.add(((*retval).length - 1) as usize);
    (*retval).num_elements = num_elements as u32;
    (*retval).values = calloc(num_elements as usize, size_of::<u8>()).cast();
    if (*retval).values.is_null() {
        blast_sparse_uint1_array_free(retval);
        return null_mut();
    }

    retval
}

/// Get index into array->values for a given vector index
pub unsafe extern "C-unwind" fn blast_sparse_uint1_array_get_index(
    array: *mut BlastSparseUint1Array,
    index: i64,
) -> i32 {
    /* index into bitfield */
    let idx: i32 = (index >> PV_ARRAY_BTS) as i32;

    /* bit number within a bitfield cell (mod 32) */
    let bit_number: i32 = (index & PV_ARRAY_MASK as i64) as i32;

    /* number of bits set before a specified bit */
    let mut bit_count: i32 = 0;

    if array.is_null() || idx as u32 >= (*array).length {
        return -1;
    }

    /* get number of bits set up to idx */
    bit_count = if idx > 0 { *(*array).counts.offset((idx - 1) as isize) } else { 0 };
    debug_assert!(*(*array).bitfield.offset(idx as isize) & (1i32 << bit_number) as u32 != 0);

    /* add number of bits set up to bit number in the cell */
    bit_count = (bit_count as u32
        + s_popcount(*(*array).bitfield.offset(idx as isize) & (1i32 << bit_number).wrapping_sub(1) as u32))
        as i32;
    bit_count += 1;

    debug_assert!(bit_count > 0);
    bit_count - 1
}

/// Get a pointer to a non zero element in the  sparse vector
pub unsafe extern "C-unwind" fn blast_sparse_uint1_array_get_element(
    array: *mut BlastSparseUint1Array,
    index: i64,
) -> *mut u8 {
    let sparse_index: i32;

    if array.is_null() {
        return null_mut();
    }

    sparse_index = blast_sparse_uint1_array_get_index(array, index);
    debug_assert!((sparse_index as u32) < (*array).num_elements);
    if sparse_index < 0 || sparse_index as u32 > (*array).num_elements {
        return null_mut();
    }

    (*array).values.offset(sparse_index as isize)
}

/// Scan a subject sequecne and update words counters, for 16-base words with
///  scan step of 1. The counters are 4-bit and counting is done up to 10.
///
/// @param sequence Subject sequence [in]
/// @param lookup Hashed lookup table [in|out]
/// @param counts Word counters [in|out]
pub unsafe extern "C-unwind" fn s_na_hash_lookup_count_words_in_subject_16_1(
    sequence: *const BLAST_SequenceBlk,
    lookup: *mut BlastNaHashLookupTable,
    counts: *mut BlastSparseUint1Array,
    max_word_count: u8,
) -> i16 {
    let s: *mut u8;
    let mut i: i32;
    let mask: i64 = ((1u64 << 16 * BITS_PER_NUC) - 1) as i64;
    let mut word: i64;
    let mut w: i64;
    let k_num_words: i32 = (*sequence).length - (*lookup).lut_word_length;

    let pv: *mut u32 = (*lookup).pv;
    let pv_array_bts: i32 = (*lookup).pv_array_bts;
    let mut shift: i32;
    let mut pelem: *mut u8;

    if sequence.is_null() || counts.is_null() || lookup.is_null() || pv.is_null() {
        return -1;
    }

    debug_assert!((*lookup).lut_word_length == 16);
    if (*sequence).length < (*lookup).lut_word_length {
        return -1;
    }

    /* scan the words in the sequence */
    shift = 8;
    s = (*sequence).sequence;
    w = (*s.add(0) as i64) << 24 | (*s.add(1) as i64) << 16 | (*s.add(2) as i64) << 8 | *s.add(3) as i64;
    i = 0;
    while i < k_num_words {
        if i % COMPRESSION_RATIO == 0 {
            shift = 8;
            w = w << 8 | *s.offset((i / COMPRESSION_RATIO + 4) as isize) as i64;
        } else {
            shift -= 2;
            debug_assert!(shift > 0);
        }

        word = w >> shift & mask;

        /* skip words that do not appear in the query */
        if PV_TEST(pv, word, pv_array_bts) == 0 {
            i += 1;
            continue;
        }

        /* update the counter */
        pelem = blast_sparse_uint1_array_get_element(counts, word);
        if *pelem < max_word_count {
            *pelem += 1;
        }
        i += 1;
    }

    0
}

/// Thread local data for database word counting phase of lookup table
/// generation (for Magic-BLAST)
#[repr(C)]
#[derive(Clone, Copy)]
pub struct NaHashLookupThreadData {
    pub seq_arg: *mut BlastSeqSrcGetSeqArg,
    pub itr: *mut *mut BlastSeqSrcIterator,
    pub seq_src: *mut *mut BlastSeqSrc,
    pub word_counts: *mut *mut BlastSparseUint1Array,
    pub num_threads: i32,
}

pub unsafe extern "C-unwind" fn na_hash_lookup_thread_data_free(
    th: *mut NaHashLookupThreadData,
) -> *mut NaHashLookupThreadData {
    if th.is_null() {
        return null_mut();
    }

    if !(*th).seq_arg.is_null() {
        let mut i: i32;
        i = 0;
        while i < (*th).num_threads {
            blast_sequence_blk_free((*(*th).seq_arg.offset(i as isize)).seq);
            i += 1;
        }
        free((*th).seq_arg.cast());
    }

    if !(*th).itr.is_null() {
        let mut i: i32;
        i = 0;
        while i < (*th).num_threads {
            blast_seq_src_iterator_free(*(*th).itr.offset(i as isize));
            i += 1;
        }
        free((*th).itr.cast());
    }

    if !(*th).seq_src.is_null() {
        let mut i: i32;
        i = 0;
        while i < (*th).num_threads {
            blast_seq_src_free(*(*th).seq_src.offset(i as isize));
            i += 1;
        }
        free((*th).seq_src.cast());
    }

    if !(*th).word_counts.is_null() {
        let mut i: i32;
        i = 1;
        while i < (*th).num_threads {
            if !(*(*th).word_counts.offset(i as isize)).is_null() {
                if !(**(*th).word_counts.offset(i as isize)).values.is_null() {
                    free((**(*th).word_counts.offset(i as isize)).values.cast());
                }
                free((*(*th).word_counts.offset(i as isize)).cast());
            }
            i += 1;
        }
        blast_sparse_uint1_array_free(*(*th).word_counts.add(0));
        free((*th).word_counts.cast());
    }

    free(th.cast());

    null_mut()
}

pub unsafe extern "C-unwind" fn na_hash_lookup_thread_data_new(
    num_threads: i32,
    lookup: *mut BlastNaHashLookupTable,
    seq_src: *mut BlastSeqSrc,
) -> *mut NaHashLookupThreadData {
    let mut i: i32;

    if num_threads < 1 || lookup.is_null() || seq_src.is_null() {
        return null_mut();
    }

    let retval: *mut NaHashLookupThreadData = calloc(1, size_of::<NaHashLookupThreadData>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).seq_arg = calloc(num_threads as usize, size_of::<BlastSeqSrcGetSeqArg>()).cast();
    if (*retval).seq_arg.is_null() {
        na_hash_lookup_thread_data_free(retval);
        return null_mut();
    }

    (*retval).itr = calloc(num_threads as usize, size_of::<*mut BlastSeqSrcIterator>()).cast();
    if (*retval).itr.is_null() {
        na_hash_lookup_thread_data_free(retval);
        return null_mut();
    }

    (*retval).seq_src = calloc(num_threads as usize, size_of::<*mut BlastSeqSrc>()).cast();
    if (*retval).seq_src.is_null() {
        na_hash_lookup_thread_data_free(retval);
        return null_mut();
    }

    (*retval).word_counts = calloc(num_threads as usize, size_of::<*mut BlastSparseUint1Array>()).cast();
    if (*retval).word_counts.is_null() {
        na_hash_lookup_thread_data_free(retval);
        return null_mut();
    }

    i = 0;
    while i < num_threads {
        (*(*retval).seq_arg.offset(i as isize)).encoding = eBlastEncodingProtein;

        *(*retval).seq_src.offset(i as isize) = blast_seq_src_copy(seq_src);
        if (*(*retval).seq_src.offset(i as isize)).is_null() {
            na_hash_lookup_thread_data_free(retval);
            return null_mut();
        }

        /* each thread must have its own iterator, the small batch seems to
        work better for work balansing between threads */
        *(*retval).itr.offset(i as isize) = blast_seq_src_iterator_new_ex(1);
        if (*(*retval).itr.offset(i as isize)).is_null() {
            na_hash_lookup_thread_data_free(retval);
            return null_mut();
        }

        if i == 0 {
            *(*retval).word_counts.offset(i as isize) =
                blast_sparse_uint1_array_new((*lookup).pv, 1i64 << 2 * (*lookup).lut_word_length);

            if (*(*retval).word_counts.offset(i as isize)).is_null() {
                na_hash_lookup_thread_data_free(retval);
                return null_mut();
            }
        } else {
            /* Make shallow copies of the counts array. We do not copy data
            that are read only to save memory. */
            *(*retval).word_counts.offset(i as isize) = malloc(size_of::<BlastSparseUint1Array>()).cast();
            if (*(*retval).word_counts.offset(i as isize)).is_null() {
                na_hash_lookup_thread_data_free(retval);
                return null_mut();
            }
            memcpy(
                (*(*retval).word_counts.offset(i as isize)).cast(),
                (*(*retval).word_counts.add(0)).cast(),
                size_of::<BlastSparseUint1Array>(),
            );

            (**(*retval).word_counts.offset(i as isize)).values =
                calloc((**(*retval).word_counts.offset(i as isize)).num_elements as usize, size_of::<u8>())
                    .cast();

            if (**(*retval).word_counts.offset(i as isize)).values.is_null() {
                na_hash_lookup_thread_data_free(retval);
                return null_mut();
            }
        }
        i += 1;
    }

    (*retval).num_threads = num_threads;

    retval
}

/// Scan database sequences and count query words that appear in the database.
///  Then reset pv_array bits that correspond to words that do not appear in
///  in the database, or appear 10 or more times
///
/// @param seq_src Source for subject sequences [in]
/// @param lookup Hashed lookuptable [in|out]
/// @param num_threads Number of threads to use [in]
pub unsafe extern "C-unwind" fn s_na_hash_lookup_scan_subject_for_word_counts(
    seq_src: *mut BlastSeqSrc,
    lookup: *mut BlastNaHashLookupTable,
    in_num_threads: u32,
    max_word_count: u8,
) -> i16 {
    let mut i: i64;
    let mut k: i32;
    let mut b: i32;
    let num_db_seqs: i32;
    let th_batch: i32;
    let mut th_data: *mut NaHashLookupThreadData = null_mut();
    let num_threads: u32;

    if seq_src.is_null() || lookup.is_null() || (*lookup).pv.is_null() {
        return -1;
    }

    debug_assert!((*lookup).lut_word_length == 16);

    /* pv array must be one bit per word */
    debug_assert!((*lookup).pv_array_bts == 5);

    num_db_seqs = blast_seq_src_get_num_seqs(seq_src);
    num_threads = MIN(in_num_threads, num_db_seqs as u32);
    th_batch = (blast_seq_src_get_num_seqs(seq_src) as u32 / num_threads) as i32;

    th_data = na_hash_lookup_thread_data_new(num_threads as i32, lookup, seq_src);
    if th_data.is_null() {
        return -1;
    }

    /* reset database iterator */
    blast_seq_src_reset_chunk_iterator(seq_src);

    /* scan subject sequences and update the counters for each */
    i = 0;
    while i < num_threads as i64 {
        let mut j: i32;
        j = 0;
        while j < th_batch {
            {
                (*(*th_data).seq_arg.offset(i as isize)).oid = blast_seq_src_iterator_next(
                    *(*th_data).seq_src.offset(i as isize),
                    *(*th_data).itr.offset(i as isize),
                );

                if (*(*th_data).seq_arg.offset(i as isize)).oid != BLAST_SEQSRC_EOF {
                    blast_seq_src_get_sequence(
                        *(*th_data).seq_src.offset(i as isize),
                        (*th_data).seq_arg.offset(i as isize),
                    );
                }
            }

            if (*(*th_data).seq_arg.offset(i as isize)).oid != BLAST_SEQSRC_EOF {
                s_na_hash_lookup_count_words_in_subject_16_1(
                    (*(*th_data).seq_arg.offset(i as isize)).seq,
                    lookup,
                    *(*th_data).word_counts.offset(i as isize),
                    max_word_count,
                );
                blast_seq_src_release_sequence(
                    *(*th_data).seq_src.offset(i as isize),
                    (*th_data).seq_arg.offset(i as isize),
                );
            }
            j += 1;
        }
        i += 1;
    }

    /* scan the last sequences */
    while {
        (*(*th_data).seq_arg.add(0)).oid = blast_seq_src_iterator_next(seq_src, *(*th_data).itr.add(0));
        (*(*th_data).seq_arg.add(0)).oid != BLAST_SEQSRC_EOF
    } {
        blast_seq_src_get_sequence(seq_src, (*th_data).seq_arg.add(0));
        s_na_hash_lookup_count_words_in_subject_16_1(
            (*(*th_data).seq_arg.add(0)).seq,
            lookup,
            *(*th_data).word_counts.add(0),
            max_word_count,
        );
        blast_seq_src_release_sequence(seq_src, (*th_data).seq_arg.add(0));
    }

    /* aggregate counts */
    i = 0;
    while i < (**(*th_data).word_counts.add(0)).num_elements as i64 {
        k = 1;
        while (k as u32) < num_threads {
            *(**(*th_data).word_counts.add(0)).values.offset(i as isize) = MIN(
                *(**(*th_data).word_counts.add(0)).values.offset(i as isize) as i32
                    + *(**(*th_data).word_counts.offset(k as isize)).values.offset(i as isize) as i32,
                max_word_count as i32,
            ) as u8;
            k += 1;
        }
        i += 1;
    }

    /* iterate over word counts and clear bits for words that appear too
    often or not at all */
    i = 0;
    b = 1;
    k = 0;
    while i < (**(*th_data).word_counts.add(0)).length as i64 {
        /* skip bit field array elements with all bits cleared */
        if *(**(*th_data).word_counts.add(0)).bitfield.offset(i as isize) == 0 {
            i += 1;
            b = 1;
            continue;
        }

        if *(**(*th_data).word_counts.add(0)).bitfield.offset(i as isize) & b as u32 != 0 {
            debug_assert!((k as u32) < (**(*th_data).word_counts.add(0)).num_elements);

            /* clear bit if word count is too low or too large */
            if *(**(*th_data).word_counts.add(0)).values.offset(k as isize) == 0
                || *(**(*th_data).word_counts.add(0)).values.offset(k as isize) >= max_word_count
            {
                *(**(*th_data).word_counts.add(0)).bitfield.offset(i as isize) &= !b as u32;
            }
            k += 1;
        }
        b <<= 1;
        if b == 0 {
            i += 1;
            b = 1;
        }
    }

    na_hash_lookup_thread_data_free(th_data);

    0
}

pub unsafe extern "C-unwind" fn s_na_hash_lookup_remove_poly_a_words(lookup: *mut BlastNaHashLookupTable) -> i16 {
    let mut word: i64;
    let word_size: i32;
    let mut i: i32;
    let mut k: i32;
    let mut pv: *mut u32 = null_mut();
    let pv_array_bts: i32;

    if lookup.is_null() {
        return -1;
    }

    debug_assert!((*lookup).lut_word_length == 16);

    /* a bit must represent a single word */
    debug_assert!((*lookup).pv_array_bts == 5);

    pv = (*lookup).pv;
    pv_array_bts = (*lookup).pv_array_bts;
    word_size = (*lookup).lut_word_length;

    /* remove As and Ts */
    *pv.add(0) &= !1u32;
    *pv.add((0xffffffffu32 >> pv_array_bts) as usize) &= !(1u32 << (0xffffffff & PV_ARRAY_MASK as u32));

    /* remove As with a single error */
    i = 1;
    while i < 4 {
        word = i as i64;
        k = 0;
        while k < word_size {
            *pv.offset((word >> pv_array_bts) as isize) &= !(1u32 << (word & PV_ARRAY_MASK as i64));
            k += 1;
        }
        i += 1;
    }

    /* remove Ts with a single error */
    i = 0;
    while i < 3 {
        k = 0;
        while k < word_size {
            word = ((0xffffffff ^ (3i32 << k * 2) as u32 | (i << k * 2) as u32) & 0xffffffff) as i64;

            *pv.offset((word >> pv_array_bts) as isize) &= !(1u32 << (word & PV_ARRAY_MASK as i64));
            k += 1;
        }
        i += 1;
    }

    0
}

/// Pack the data structures comprising a nucleotide lookup table
/// into their final form
/// @param thin_backbone structure containing indexed query offsets [in][out]
/// @param lookup the lookup table [in]
pub unsafe extern "C-unwind" fn s_blast_na_hash_lookup_finalize(
    thin_backbone: *mut BackboneCell,
    offsets: *mut i32,
    lookup: *mut BlastNaHashLookupTable,
) {
    let mut i: i32;
    let mut overflow_cells_needed: i32 = 0;
    let mut overflow_cursor: i32 = 0;
    let mut longest_chain: i32 = 0;
    let pv: *mut u32;
    let pv_array_bts: i32 = (*lookup).pv_array_bts;
    let k_num_words: i64 = 1i64 << 2 * (*lookup).lut_word_length;

    debug_assert!((*lookup).lut_word_length == 16);

    if (*lookup).pv.is_null() {
        (*lookup).pv = calloc((k_num_words >> (*lookup).pv_array_bts) as usize, size_of::<u32>()).cast();
        debug_assert!(!(*lookup).pv.is_null());
    } else {
        /* reset PV array, it might have been set earlier to count database
        words, and a few bits may need to be reset */
        memset(
            (*lookup).pv.cast(),
            0,
            ((k_num_words >> (*lookup).pv_array_bts) as u64 * size_of::<u32>() as u64) as usize,
        );
    }
    pv = (*lookup).pv;
    debug_assert!(!pv.is_null());

    /* allocate the new lookup table */
    (*lookup).thick_backbone =
        calloc((*lookup).backbone_size as usize, size_of::<NaHashLookupBackboneCell>()).cast();
    debug_assert!(!(*lookup).thick_backbone.is_null());

    /* find out how many cells are needed for the overflow array */
    i = 0;
    while i < (*lookup).backbone_size {
        let mut b: *mut BackboneCell = thin_backbone.offset(i as isize);
        let mut num_hits: i32 = 0;
        let mut num_words: i32 = 0;
        if (*b).num_offsets > 0 {
            while !b.is_null() {
                num_hits += (*b).num_offsets;
                num_words += 1;
                b = (*b).next;
            }
        }

        if num_words > NA_WORDS_PER_HASH || num_hits > NA_OFFSETS_PER_HASH {
            /* +1 because we store unhashed word to resolve hash collisions
            +1 for number of offsets */
            overflow_cells_needed += num_hits + num_words * 2;
        }
        longest_chain = MAX(longest_chain, num_hits);
        i += 1;
    }

    (*lookup).longest_chain = longest_chain;

    /* allocate the overflow array */
    if overflow_cells_needed > 0 {
        (*lookup).overflow = calloc(overflow_cells_needed as usize, size_of::<i32>()).cast();
        debug_assert!(!(*lookup).overflow.is_null());
    }

    /* for each position in the lookup table backbone, */
    i = 0;
    while i < (*lookup).backbone_size {
        let mut num_words: i32 = 0;
        let mut num_offsets: i32 = 0;
        let cell: *mut NaHashLookupBackboneCell = (*lookup).thick_backbone.offset(i as isize);
        let head: *mut BackboneCell = thin_backbone.offset(i as isize);
        let mut b: *mut BackboneCell = null_mut();
        let mut is_overflow: Boolean = FALSE;

        if (*head).num_offsets == 0 {
            i += 1;
            continue;
        }

        /* for each cell with the same hash value in the thin backbone
        count number of words and offsets stored */
        b = head;
        while !b.is_null() {
            num_words += 1;
            num_offsets += (*b).num_offsets;
            b = (*b).next;
        }
        (*cell).num_words = num_words as i8;

        /* if the thin cell stores at most 3 words and 9 offsets, store them
        all in the thick backbone */
        if num_words <= NA_WORDS_PER_HASH && num_offsets <= NA_OFFSETS_PER_HASH {
            let mut k: i32 = 0;
            let mut n: i32 = 0;

            b = head;
            while !b.is_null() {
                let mut j: i32;
                (*cell).words[k as usize] = (*b).word;
                (*cell).num_offsets[k as usize] = (*b).num_offsets as i8;

                PV_SET(pv, (*b).word as i64, pv_array_bts);

                j = (*b).offset;
                while j != 0 {
                    debug_assert!(n <= NA_OFFSETS_PER_HASH);
                    /* offsets array stores 1-based offsets */
                    (*cell).offsets[post_inc!(n) as usize] = j - 1;
                    j = *offsets.offset(j as isize);
                }
                b = (*b).next;
                k += 1;
            }
        } else {
            /* otherwise, store them in the overflow array */
            if num_words <= NA_WORDS_PER_HASH {
                let mut k: i32 = 0;
                b = head;
                while !b.is_null() {
                    (*cell).words[k as usize] = (*b).word;
                    b = (*b).next;
                    k += 1;
                }
                is_overflow = TRUE;
            } else {
                is_overflow = TRUE;
            }
        }

        /* add words and offsets to overflow array: word, number of offsets,
        offsets */
        if is_overflow != 0 {
            (*cell).offsets[0] = overflow_cursor;
            b = head;
            while !b.is_null() {
                let mut j: i32;
                *(*lookup).overflow.offset(post_inc!(overflow_cursor) as isize) =
                    *(&raw mut (*b).word).cast();
                *(*lookup).overflow.offset(post_inc!(overflow_cursor) as isize) = (*b).num_offsets;

                j = (*b).offset;
                while j != 0 {
                    /* offsets array stores 1-based offsets */
                    *(*lookup).overflow.offset(post_inc!(overflow_cursor) as isize) = j - 1;
                    j = *offsets.offset(j as isize);
                }

                debug_assert!(overflow_cursor <= overflow_cells_needed);
                PV_SET(pv, (*b).word as i64, pv_array_bts);
                b = (*b).next;
            }
        }

        /* done with this chain */
        backbone_cell_free((*thin_backbone.offset(i as isize)).next);
        i += 1;
    }
    (*lookup).offsets_size = overflow_cursor;
}

/// Free a nucleotide lookup table.
///  @param lookup The lookup table structure to be freed
///  @return NULL
pub unsafe extern "C-unwind" fn blast_na_hash_lookup_table_destruct(
    mut lookup: *mut BlastNaHashLookupTable,
) -> *mut BlastNaHashLookupTable {
    sfree!((*lookup).thick_backbone);
    sfree!((*lookup).overflow);
    if !(*lookup).masked_locations.is_null() {
        (*lookup).masked_locations = blast_seq_loc_free((*lookup).masked_locations);
    }
    if !(*lookup).pv.is_null() {
        sfree!((*lookup).pv);
    }
    sfree!(lookup);

    null_mut()
}

pub unsafe extern "C-unwind" fn blast_na_hash_lookup_table_new(
    query: *mut BLAST_SequenceBlk,
    locations: *mut BlastSeqLoc,
    lut: *mut *mut BlastNaHashLookupTable,
    opt: *const LookupTableOptions,
    query_options: *const QuerySetUpOptions,
    seqsrc: *mut BlastSeqSrc,
    num_threads: u32,
) -> i32 {
    let mut thin_backbone: *mut BackboneCell = null_mut();
    let mut offsets: *mut i32 = null_mut();
    *lut = calloc(1, size_of::<BlastNaHashLookupTable>()).cast();
    let lookup: *mut BlastNaHashLookupTable = *lut;
    /* Number of possible 16-base words */
    let k_num_words: i64 = 1i64 << 32;
    let mut num_hash_bits: i32 = 8;
    let mut i: i32;
    let mut num_unique_words: i32 = 0;

    debug_assert!(!lookup.is_null());

    if (*opt).db_filter != 0 && seqsrc.is_null() {
        return -1;
    }

    (*lookup).word_length = (*opt).word_size;
    (*lookup).lut_word_length = 16;
    (*lookup).overflow = null_mut();
    (*lookup).hash_callback = fnv_hash as *const () as *mut c_void;

    if (*opt).db_filter != 0 {
        /* with database filtering some query words are not put in the lookup
        table and neighboring query words would be missed with larger scan
        step */
        (*lookup).scan_step = 1;
    } else {
        (*lookup).scan_step = (*lookup).word_length - (*lookup).lut_word_length + 1;
    }

    /* PV array does not use hashing */
    (*lookup).pv_array_bts = PV_ARRAY_BTS;
    (*lookup).pv = calloc((k_num_words >> (*lookup).pv_array_bts) as usize, size_of::<u32>()).cast();
    if (*lookup).pv.is_null() {
        return BLASTERR_MEMORY;
    }

    s_na_hash_lookup_fill_pv(query, locations, lookup);
    s_na_hash_lookup_remove_poly_a_words(lookup);

    /* count words in the database */
    if (*opt).db_filter != 0 {
        s_na_hash_lookup_scan_subject_for_word_counts(seqsrc, lookup, num_threads, (*opt).max_db_word_count);
    }

    /* find number of unique query words */
    i = 0;
    while (i as i64) < k_num_words >> (*lookup).pv_array_bts {
        num_unique_words = (num_unique_words as u32 + s_popcount(*(*lookup).pv.offset(i as isize))) as i32;
        i += 1;
    }

    /* find number of bits to use for hash function */
    while num_hash_bits < 32 && 1i64 << num_hash_bits < num_unique_words as i64 {
        num_hash_bits += 1;
    }

    (*lookup).backbone_size = 1i32 << num_hash_bits;
    (*lookup).mask = (*lookup).backbone_size - 1;

    thin_backbone = calloc((*lookup).backbone_size as usize, size_of::<BackboneCell>()).cast();
    if thin_backbone.is_null() {
        return BLASTERR_MEMORY;
    }

    /* it will store 1-based offsets, hence length + 1 */
    offsets = calloc(((*query).length + 1) as usize, size_of::<i32>()).cast();
    if offsets.is_null() {
        return BLASTERR_MEMORY;
    }

    blast_hash_lookup_index_query_exact_matches(
        thin_backbone,
        offsets,
        (*lookup).word_length,
        BITS_PER_NUC,
        (*lookup).lut_word_length,
        query,
        locations,
        core::mem::transmute::<*mut c_void, TNaLookupHashFunction>((*lookup).hash_callback),
        (*lookup).mask as u32,
        (*lookup).pv,
    );

    if !locations.is_null()
        && (*lookup).word_length > (*lookup).lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        (*lookup).masked_locations = s_seq_loc_list_invert(locations, (*query).length);
    }
    s_blast_na_hash_lookup_finalize(thin_backbone, offsets, lookup);
    sfree!(thin_backbone);
    sfree!(offsets);

    0
}
