//! Port of `include/algo/blast/core/blast_nalookup.h` and `src/algo/blast/core/blast_nalookup.c` (NCBI BLAST+ 2.17.0).

use std::sync::Arc;
use std::iter::successors;
use crate::algo::blast::core::na_ungapped::TNaExtendFunction;
use crate::algo::blast::core::blast_nascan::TNaScanSubjectFunction;
use crate::algo::blast::core::c_array::{CArray, Zeros};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc, COMPRESSION_RATIO, end_of, ranges};
use crate::algo::blast::core::blast_encoding::eBlastEncodingProtein;
use crate::algo::blast::core::blast_filter::blast_seq_loc_new;
use crate::algo::blast::core::blast_lookup::{BackboneCell, PV_ARRAY_BTS, PV_ARRAY_BYTES, PV_ARRAY_MASK, PV_SET, TNaLookupHashFunction, blast_hash_lookup_index_query_exact_matches, blast_lookup_index_query_exact_matches};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_options::{ELookupTableType, LookupTableOptions, QuerySetUpOptions, eMBLookupTable, eNaHashLookupTable, eNaLookupTable, eSmallNaLookupTable, s_blast_filter_options_mask_at_hash};
use crate::algo::blast::core::blast_program::blast_program_is_mapping;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_EOF, BlastSeqSrc, BlastSeqSrcGetSeqArg, blast_seq_src_copy, blast_seq_src_get_num_seqs, blast_seq_src_get_sequence, blast_seq_src_iterator_new_ex, blast_seq_src_iterator_next, blast_seq_src_release_sequence, blast_seq_src_reset_chunk_iterator};
use crate::algo::blast::core::blast_seqsrc_impl::BlastSeqSrcIterator;
use crate::algo::blast::core::blast_util::{blast_compress_blastna_sequence};
use crate::algo::blast::core::lookup_util::ilog2;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, TRUE};

// ===== include/algo/blast/core/blast_nalookup.h =====

/// Lookup table structure for blastn searches with small queries
#[repr(C)]
#[derive(Default)]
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
    pub final_backbone: Option<CArray<i16>>,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: Option<CArray<i16>>,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// function for scanning subject sequences
    pub scansub_callback: TNaScanSubjectFunction,
    /// function for extending hits
    pub extend_callback: TNaExtendFunction,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: Option<Box<BlastSeqLoc>>,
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
    /// if the number of hits for this
    /// cell is NA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell. Otherwise the first entry is the
    /// offset into the overflow array
    /// where the list of hits for this cell begins
    pub entries: [i32; NA_HITS_PER_CELL as usize],
}

// SAFETY: numbers
unsafe impl Zeros for NaLookupBackboneCell {}

/// The basic lookup table structure for blastn searches
#[repr(C)]
#[derive(Default)]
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
    pub thick_backbone: Option<CArray<NaLookupBackboneCell>>,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: Option<CArray<i32>>,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: Option<CArray<u32>>,
    /// function for scanning subject sequences
    pub scansub_callback: TNaScanSubjectFunction,
    /// function for extending hits
    pub extend_callback: TNaExtendFunction,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: Option<Box<BlastSeqLoc>>,
}

impl BlastNaLookupTable {
    /// The hits of a cell, which live in the backbone or in the overflow array
    #[inline]
    pub fn hits(&self, index: i32) -> &[i32] {
        let cell = &self.thick_backbone.as_deref().unwrap_or_default()[index as usize];
        if cell.num_used <= NA_HITS_PER_CELL {
            &cell.entries[..cell.num_used as usize]
        } else {
            &self.overflow.as_deref().unwrap_or_default()[cell.entries[0] as usize..][..cell.num_used as usize]
        }
    }

    /// The number after the hits of a cell, if there is one
    pub fn after_hits(&self, index: i32) -> Option<i32> {
        let backbone = self.thick_backbone.as_deref().unwrap_or_default();
        let cell = &backbone[index as usize];
        if cell.num_used < NA_HITS_PER_CELL {
            Some(cell.entries[cell.num_used as usize])
        } else if cell.num_used == NA_HITS_PER_CELL {
            backbone.get(index as usize + 1).map(|next| next.num_used)
        } else {
            self.overflow.as_deref().unwrap_or_default().get((cell.entries[0] + cell.num_used) as usize).copied()
        }
    }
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
#[derive(Default)]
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
    pub hashtable: Option<CArray<i32>>,
    /// Array of positions for second template
    pub hashtable2: Option<CArray<i32>>,
    /// Extra positions stored here
    pub next_pos: Option<CArray<i32>>,
    /// Extra positions for the second template
    pub next_pos2: Option<CArray<i32>>,
    /// Presence vector, used for quick presence
    /// check
    pub pv_array: Option<CArray<u32>>,
    /// The exponent of 2 by which pv_array is smaller than
    /// the backbone
    pub pv_array_bts: i32,
    /// Largest number of query positions for a given
    /// word
    pub longest_chain: i32,
    /// function for scanning subject sequences
    pub scansub_callback: TNaScanSubjectFunction,
    /// function for extending hits
    pub extend_callback: TNaExtendFunction,
    /// Number of positions added to the l.t.
    pub num_unique_pos_added: i32,
    /// Number of words added to the l.t.
    pub num_words_added: i32,
    /// masked locations, only non-NULL for soft-masking.
    pub masked_locations: Option<Box<BlastSeqLoc>>,
}

/// Forms a lookup table index for the 11-of-16 coding template in
///  discontiguous megablast
/// @param accum accumulator containing the 2-bit bases that will
///              be used to create the index. Bases most recently
///              added to the accumulator are in the low-order bits
/// @return The 22-bit lookup table index
#[inline]
pub extern "C-unwind" fn discontig_index_11_16_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_11_16_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_11_18_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_11_18_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_11_21_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_11_21_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_16_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_16_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_18_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_18_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_21_coding(accum: u64) -> i32 {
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
pub extern "C-unwind" fn discontig_index_12_21_optimal(accum: u64) -> i32 {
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
pub extern "C-unwind" fn compute_discontiguous_index(accum: u64, template_type: EDiscTemplateType) -> i32 {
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

// SAFETY: numbers
unsafe impl Zeros for NaHashLookupBackboneCell {}

#[repr(C)]
#[derive(Default)]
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
    pub thick_backbone: Option<CArray<NaHashLookupBackboneCell>>,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: Option<CArray<i32>>,
    /// Number of elements in the overflow array
    pub offsets_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: Option<CArray<u32>>,
    /// power of 2 by which to divide a word to access
    /// PV_ARRAY_TYPE element in pv array
    pub pv_array_bts: i32,
    /// function for scanning subject sequences
    pub scansub_callback: TNaScanSubjectFunction,
    /// hash function to be used for hash table
    pub hash_callback: TNaLookupHashFunction,
    /// masked locations, only non-NULL for
    /// soft-masking.
    pub masked_locations: Option<Box<BlastSeqLoc>>,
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
pub extern "C-unwind" fn blast_choose_na_lookup_table(
    lookup_options: &LookupTableOptions,
    approx_table_entries: i32,
    max_q_off: i32,
    lut_width: &mut i32,
) -> ELookupTableType {
    let mut lut_type: ELookupTableType;

    /* Choose the width of the lookup table. The width may be any number
    <= the word size, but the most efficient width is a compromise
    between small values (which have better cache performance and
    allow a larger scanning stride) and large values (which have fewer
    accesses and allow fewer word extensions) The number of entries
    where one table width becomes better than another is probably
    machine-dependent */
    debug_assert!(lookup_options.word_size >= 4);

    /* Discontiguous megablast must always use a megablast table */
    if lookup_options.mb_template_length > 0 {
        *lut_width = lookup_options.word_size;
        return eMBLookupTable;
    }

    /* always use megablast lookup table and word size 16 for mapping */
    if blast_program_is_mapping(lookup_options.program_number) != 0
        && lookup_options.word_size >= 16
        && lookup_options.db_filter != 0
    {
        *lut_width = 16;
        return eNaHashLookupTable;
    }

    match lookup_options.word_size {
        4 | 5 | 6 => {
            lut_type = eSmallNaLookupTable;
            *lut_width = lookup_options.word_size;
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
pub fn s_blast_small_na_lookup_finalize(
    thin_backbone: Vec<Vec<i32>>,
    lookup: &mut BlastSmallNaLookupTable,
    query: &mut BLAST_SequenceBlk,
) -> i32 {
    let mut overflow_cells_needed: i32 = 2;
    let mut overflow_cursor: i32 = 2;
    let mut longest_chain: i32 = 0;

    /* find out how many cells need the overflow array. The
    backbone holds at most one hit per cell, so any cells
    that need more than that must go into the overflow array
    (along with a trailing null). */
    for chain in &thin_backbone {
        let num_hits: i32 = chain.len() as i32;
        if num_hits > 1 {
            overflow_cells_needed += num_hits + 1;
        }
        longest_chain = MAX(longest_chain, num_hits);
    }

    /* there is a hard limit to the number of query offsets
    allowed in the overflow array. Although unlikely, it
    is technically possible to index a query sequence that
    has so many trailing nulls in the overflow array that
    the limit gets exceeded */
    if overflow_cells_needed >= 32768 {
        return -1;
    }

    /* compute a compressed representation of the query, used
    for computing ungapped extensions */
    blast_compress_blastna_sequence(query);

    lookup.longest_chain = longest_chain;

    /* allocate the new lookup table. Cells without hits have -1 */
    let final_backbone = lookup.final_backbone.insert(CArray::new(-1, lookup.backbone_size as usize));

    /* allocate the overflow array */
    let overflow = lookup.overflow.insert(CArray::new(0, overflow_cells_needed as usize));

    /* for each position in the lookup table backbone, */
    for (cell, chain) in final_backbone.iter_mut().zip(thin_backbone) {
        match *chain {
            /* skip if there are no hits in the cell */
            [] => {}
            /* if there is only one hit, it goes into the backbone */
            [hit] => *cell = hit as i16,
            _ => {
                /* for more than one hit, the backbone stores
                -(overflow offset where hits occur). Since a
                cell value of -1 is reserved to mean 'empty cell',
                the value stored begins at -2 */
                *cell = -overflow_cursor as i16;
                for (to, &hit) in overflow[overflow_cursor as usize..].iter_mut().zip(&chain) {
                    *to = hit as i16;
                }
                overflow_cursor += chain.len() as i32;

                /* we don't have the room to store the number of hits,
                so append a null to the end of the list to signal
                that the current chain is finished */
                overflow[overflow_cursor as usize] = -1;
                overflow_cursor += 1;
            }
        }
    }

    lookup.overflow_size = overflow_cursor;

    0
}

/// Changes the list of locations into a list of
/// the intervals between locations (the inverse).
/// @param locations input list [in]
/// @param length (query) sequence length [in]
/// @return inverted BlastSeqLoc
pub extern "C-unwind" fn s_seq_loc_list_invert(
    locations: Option<&BlastSeqLoc>,
    length: i32,
) -> Option<Box<BlastSeqLoc>> {
    let mut retval = None;
    let mut tail = &mut retval; /* Tail of the list. */
    let mut start: i32;
    let mut stop: i32;

    debug_assert!(locations.is_some());

    start = 0;
    stop = ranges(locations).next().map_or(0, |ssr| MAX(0, ssr.left - 1));

    if stop - start > 2 {
        blast_seq_loc_new(tail, start, stop);
    }

    let mut ssrs = ranges(locations).peekable();
    while let Some(ssr) = ssrs.next() {
        start = ssr.right + 1;

        if let Some(ssr) = ssrs.peek() {
            stop = ssr.left - 1;
        } else {
            stop = length - 1;
        }

        tail = end_of(tail);
        blast_seq_loc_new(tail, start, stop);
    }
    retval
}

/// Determine whether mask at hash is enabled from the QuerySetUpOptions
pub extern "C-unwind" fn s_has_mask_at_hash_enabled(query_options: Option<&QuerySetUpOptions>) -> Boolean {
    let Some(query_options) = query_options else {
        return FALSE;
    };
    if s_blast_filter_options_mask_at_hash(query_options.filtering_options.as_deref()) != 0 {
        return TRUE;
    }
    if query_options.filter_string.as_ref().is_some_and(|s| s.to_bytes().contains(&b'm')) {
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
pub fn blast_small_na_lookup_table_new(
    query: &mut BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    lut: &mut Option<Box<BlastSmallNaLookupTable>>,
    opt: &LookupTableOptions,
    _query_options: &QuerySetUpOptions,
    lut_width: i32,
) -> i32 {
    let mut lookup = Box::new(BlastSmallNaLookupTable::default());

    lookup.word_length = opt.word_size;
    lookup.lut_word_length = lut_width;
    lookup.backbone_size = 1i32 << BITS_PER_NUC * lookup.lut_word_length;
    lookup.mask = lookup.backbone_size - 1;
    lookup.scan_step = lookup.word_length - lookup.lut_word_length + 1;

    let mut thin_backbone = vec![vec![]; lookup.backbone_size as usize];

    blast_lookup_index_query_exact_matches(
        &mut thin_backbone,
        lookup.word_length,
        BITS_PER_NUC,
        lookup.lut_word_length,
        &*query,
        locations,
    );
    if locations.is_some() && lookup.word_length > lookup.lut_word_length {
        /* because we use compressed query, we must always check masked location*/
        lookup.masked_locations = s_seq_loc_list_invert(locations, query.length);
    }

    let status: i32 = s_blast_small_na_lookup_finalize(thin_backbone, &mut lookup, query);
    *lut = (status == 0).then_some(lookup);
    status
}

/// Pack the data structures comprising a nucleotide lookup table
/// into their final form
/// @param thin_backbone structure containing indexed query offsets [in][out]
/// @param lookup the lookup table [in]
pub fn s_blast_na_lookup_finalize(thin_backbone: Vec<Vec<i32>>, lookup: &mut BlastNaLookupTable) {
    let mut overflow_cells_needed: i32 = 0;
    let mut overflow_cursor: i32 = 0;
    let mut longest_chain: i32 = 0;

    /* allocate the new lookup table */
    lookup.thick_backbone = CArray::zeroed(lookup.backbone_size as usize);
    let thick_backbone = lookup.thick_backbone.as_deref_mut().expect("there is enough memory");

    /* allocate the pv_array */
    lookup.pv = CArray::zeroed(((lookup.backbone_size >> PV_ARRAY_BTS) + 1) as usize);
    let pv = lookup.pv.as_deref_mut().expect("there is enough memory");

    /* find out how many cells need the overflow array */
    for chain in &thin_backbone {
        let num_hits: i32 = chain.len() as i32;
        if num_hits > NA_HITS_PER_CELL {
            overflow_cells_needed += num_hits;
        }
        longest_chain = MAX(longest_chain, num_hits);
    }

    lookup.longest_chain = longest_chain;

    /* allocate the overflow array */
    if overflow_cells_needed > 0 {
        lookup.overflow = CArray::zeroed(overflow_cells_needed as usize);
    }
    let overflow = lookup.overflow.as_deref_mut().unwrap_or_default();

    /* for each position in the lookup table backbone, */
    for (i, (cell, chain)) in thick_backbone.iter_mut().zip(thin_backbone).enumerate() {
        /* skip if there are no hits in cell i */
        if chain.is_empty() {
            continue;
        }
        let num_hits: i32 = chain.len() as i32;
        cell.num_used = num_hits;

        pv[i >> PV_ARRAY_BTS] |= 1u32 << (i as i32 & PV_ARRAY_MASK);

        /* if there are few enough hits, copy them into
        the thick_backbone cell; otherwise copy all
        hits to the overflow array */
        if num_hits <= NA_HITS_PER_CELL {
            cell.entries[..chain.len()].copy_from_slice(&chain);
        } else {
            cell.entries[0] = overflow_cursor;
            overflow[overflow_cursor as usize..][..chain.len()].copy_from_slice(&chain);
            overflow_cursor += num_hits;
        }
    }

    lookup.overflow_size = overflow_cursor;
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
pub fn blast_na_lookup_table_new(
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    lut: &mut Option<Box<BlastNaLookupTable>>,
    opt: &LookupTableOptions,
    query_options: Option<&QuerySetUpOptions>,
    lut_width: i32,
) -> i32 {
    let lookup = lut.insert(Box::new(BlastNaLookupTable::default()));

    lookup.word_length = opt.word_size;
    lookup.lut_word_length = lut_width;
    lookup.backbone_size = 1i32 << BITS_PER_NUC * lookup.lut_word_length;
    lookup.mask = lookup.backbone_size - 1;
    lookup.scan_step = lookup.word_length - lookup.lut_word_length + 1;

    let mut thin_backbone = vec![vec![]; lookup.backbone_size as usize];

    blast_lookup_index_query_exact_matches(
        &mut thin_backbone,
        lookup.word_length,
        BITS_PER_NUC,
        lookup.lut_word_length,
        query,
        locations,
    );
    if locations.is_some()
        && lookup.word_length > lookup.lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        lookup.masked_locations = s_seq_loc_list_invert(locations, query.length);
    }
    s_blast_na_lookup_finalize(thin_backbone, lookup);
    0
}

/// Convert weight, template length and template type from input options into
/// an MBTemplateType enum
pub extern "C-unwind" fn s_get_disc_template_type(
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
pub fn s_fill_disc_mb_table(
    query: &BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
    mb_lt: &mut BlastMBLookupTable,
    lookup_options: &LookupTableOptions,
) -> i16 {
    let mut loc: Option<&BlastSeqLoc>;
    let template_type: EDiscTemplateType;
    let mut second_template_type: EDiscTemplateType = eDiscTemplateContiguous;
    let k_two_templates: Boolean =
        (lookup_options.mb_template_type == eMBWordTwoTemplates as i32) as Boolean;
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
    let k_compression_factor: i32 = 2048; /* compress helper_array by this much */

    debug_assert!(lookup_options.mb_template_length > 0);

    mb_lt.next_pos = CArray::zeroed((query.length + 1) as usize);
    if mb_lt.next_pos.is_none() {
        return -1;
    }

    /* Helps to estimate longest chain. */
    let mut helper_array = vec![0u32; (mb_lt.hashsize / k_compression_factor as i64) as usize];
    let mut helper_array2 = vec![]; /* Helps to estimate longest chain. */

    template_type = s_get_disc_template_type(
        lookup_options.word_size,
        lookup_options.mb_template_length as u8,
        lookup_options.mb_template_type as EDiscWordType,
    );

    debug_assert!(template_type != eDiscTemplateContiguous);

    mb_lt.template_type = template_type;
    mb_lt.two_templates = k_two_templates;
    /* For now leave only one possibility for the second template.
    Note that the intention here is to select both the coding
    and the optimal templates for one combination of word size
    and template length. */
    if k_two_templates != 0 {
        /* Use the temporaray to avoid annoying ICC warning. */
        let temp_int: i32 = (template_type + 1) as i32;
        mb_lt.second_template_type = temp_int as EDiscTemplateType;
        second_template_type = mb_lt.second_template_type;

        mb_lt.hashtable2 = CArray::zeroed(mb_lt.hashsize as usize);
        mb_lt.next_pos2 = CArray::zeroed((query.length + 1) as usize);
        helper_array2 = vec![0u32; helper_array.len()];
        if mb_lt.hashtable2.is_none() || mb_lt.next_pos2.is_none() {
            return -1;
        }
    }

    mb_lt.discontiguous = TRUE;
    mb_lt.template_length = lookup_options.mb_template_length;
    template_length = lookup_options.mb_template_length;
    pv_array_bts = mb_lt.pv_array_bts;
    let (Some(hashtable), Some(next_pos), Some(pv_array)) =
        (mb_lt.hashtable.as_deref_mut(), mb_lt.next_pos.as_deref_mut(), mb_lt.pv_array.as_deref_mut())
    else {
        return -1;
    };
    /* empty with one template */
    let hashtable2 = mb_lt.hashtable2.as_deref_mut().unwrap_or_default();
    let next_pos2 = mb_lt.next_pos2.as_deref_mut().unwrap_or_default();

    loc = location;
    while let Some(here) = loc {
        let from: i32;
        let to: i32;
        let mut accum: u64 = 0;
        let mut ecode1: i32 = 0;
        let mut ecode2: i32 = 0;
        /* places in the sequence */
        let mut pos: usize;
        let mut seq: usize;
        let mut val: u8;

        /* A word is added to the table after the last base
        in the word is read in. At that point, the start
        offset of the word is (template_length-1) positions
        behind. This index is also incremented, because
        lookup table indices are 1-based (offset 0 is reserved). */
        from = here.ssr.left - (template_length - 2);
        to = here.ssr.right - (template_length - 2);
        seq = here.ssr.left as usize;
        pos = seq + template_length as usize;

        index = from;
        while index <= to {
            seq += 1;
            val = query.sequence_start[seq];
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                accum = 0;
                pos = seq + template_length as usize;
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
            if hashtable[ecode1 as usize] == 0 {
                PV_SET(pv_array, ecode1 as i64, pv_array_bts);
            } else {
                helper_array[(ecode1 / k_compression_factor) as usize] += 1;
            }
            next_pos[index as usize] = hashtable[ecode1 as usize];
            hashtable[ecode1 as usize] = index;

            if k_two_templates == 0 {
                index += 1;
                continue;
            }

            /* repeat for the second template, if applicable */
            ecode2 = compute_discontiguous_index(accum, second_template_type);
            if hashtable2[ecode2 as usize] == 0 {
                PV_SET(pv_array, ecode2 as i64, pv_array_bts);
            } else {
                helper_array2[(ecode2 / k_compression_factor) as usize] += 1;
            }
            next_pos2[index as usize] = hashtable2[ecode2 as usize];
            hashtable2[ecode2 as usize] = index;
            index += 1;
        }
        loc = here.next.as_deref();
    }

    longest_chain = helper_array.into_iter().fold(2, MAX);
    /* +1 because helper_array is not incremented for the first position of a
    word */
    mb_lt.longest_chain = (longest_chain + 1) as i32;

    if k_two_templates != 0 {
        longest_chain = helper_array2.into_iter().fold(2, MAX);
        /* +1 because helper_array2 is not incremented for the first position of a
        word */
        mb_lt.longest_chain = (mb_lt.longest_chain as u32 + (longest_chain + 1)) as i32;
    }
    0
}

pub fn s_fill_pv(
    query: &BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
    mb_lt: &mut BlastMBLookupTable,
    _lookup_options: &LookupTableOptions,
) -> i16 {
    let mut loc: Option<&BlastSeqLoc>;
    /* 12-mers (or perhaps 8-mers) are used to build the lookup table
    and this is what kLutWordLength specifies. */
    let k_lut_word_length: i32 = mb_lt.lut_word_length;
    let k_lut_mask: i64 = mb_lt.hashsize - 1;
    /* The user probably specified a much larger word size (like 28)
    and this is what full_word_size is. */
    let full_word_size: i32 = mb_lt.word_length;
    let mut index: i32;
    let pv_array_bts: i32;

    let Some(pv_array) = mb_lt.pv_array.as_deref_mut() else {
        return -1;
    };
    pv_array_bts = mb_lt.pv_array_bts;

    loc = location;
    while let Some(here) = loc {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let mut from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right - k_lut_word_length;
        let mut ecode: i64 = 0;
        let last_offset: i32;
        /* places in the sequence */
        let mut pos: usize;
        let mut seq: usize;
        let mut val: u8;
        //      int counter = 1; /* collect this many adjacent words */
        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if full_word_size > here.ssr.right - here.ssr.left + 1 {
            loc = here.next.as_deref();
            continue;
        }

        seq = from as usize;
        pos = seq + k_lut_word_length as usize;

        /* Also add 1 to all indices, because lookup table indices count
        from 1. */
        from -= k_lut_word_length - 2;
        last_offset = to + 2;

        index = from;
        while index <= last_offset {
            seq += 1;
            val = query.sequence_start[seq];
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq + k_lut_word_length as usize;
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
        loc = here.next.as_deref();
    }

    0
}

/// Remove words that appear in polyA tails from the lookup table: string of As,
/// string of Ts, and As and Ts with one error.
pub extern "C-unwind" fn s_remove_poly_a_words(mb_lt: &mut BlastMBLookupTable) -> i16 {
    let word_size: i32 = mb_lt.lut_word_length;
    let mut word: i64;
    let mut i: i32;
    let mut k: i32;

    let Some(hashtable) = mb_lt.hashtable.as_deref_mut() else {
        return -1;
    };

    /* remove As and Ts */
    hashtable[0] = 0;
    /* as the original, which has no table of words of 16 here */
    hashtable[((1i32 << 2 * word_size) - 1) as usize] = 0;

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
            hashtable[(word << k * 2) as usize] = 0;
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
            hashtable[word as usize] = 0;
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
pub fn s_fill_contig_mb_table(
    query: &BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
    mb_lt: &mut BlastMBLookupTable,
    lookup_options: &LookupTableOptions,
    counts: &[u8],
) -> i16 {
    let mut loc: Option<&BlastSeqLoc>;
    /* 12-mers (or perhaps 8-mers) are used to build the lookup table
    and this is what kLutWordLength specifies. */
    let k_lut_word_length: i32 = mb_lt.lut_word_length;
    let k_lut_mask: i64 = mb_lt.hashsize - 1;
    /* The user probably specified a much larger word size (like 28)
    and this is what full_word_size is. */
    let full_word_size: i32 = mb_lt.word_length;
    let mut index: i32;
    let pv_array_bts: i32;
    /* The calculation of the longest chain can be cpu intensive for
    long queries or sets of queries. So we use a helper_array to
    keep track of this, but compress it by kCompressionFactor so
    it stays in cache.  Hence we only end up with a conservative
    (high) estimate for longest_chain, but this does not seem to
    affect the overall performance of the rest of the program. */
    let k_compression_factor: i32 = 2048; /* compress helper_array by this much */
    let longest_chain: u32;
    let k_db_filter: Boolean = lookup_options.db_filter;


    mb_lt.next_pos = CArray::zeroed((query.length + 1) as usize);
    let (Some(next_pos), Some(hashtable), Some(pv_array)) =
        (mb_lt.next_pos.as_deref_mut(), mb_lt.hashtable.as_deref_mut(), mb_lt.pv_array.as_deref_mut())
    else {
        return -1;
    };

    pv_array_bts = mb_lt.pv_array_bts;

    let mut helper_array = vec![0u32; (mb_lt.hashsize / k_compression_factor as i64) as usize];

    /* if filtering by database word counts, then reset the pv array to avoid
    too many bits set for database scanning */
    if k_db_filter != 0 {
        pv_array[..(mb_lt.hashsize >> mb_lt.pv_array_bts) as usize].fill(0);
    }

    loc = location;
    while let Some(here) = loc {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let mut from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right - k_lut_word_length;
        let mut ecode: i64 = 0;
        let last_offset: i32;
        /* places in the sequence */
        let mut pos: usize;
        let mut seq: usize;
        let mut val: u8;
        let max_word_count: u8 = lookup_options.max_db_word_count;
        //      int counter = 1; /* collect this many adjacent words */
        let mut shift: i32 = 0;
        let mut pos_shift: i32 = 0;
        if lookup_options.stride > 0 {
            shift = (lookup_options.stride - 1) as i32;
            pos_shift = k_lut_word_length + 1;
        }

        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if full_word_size > here.ssr.right - here.ssr.left + 1 {
            loc = here.next.as_deref();
            continue;
        }

        seq = from as usize;
        pos = seq + k_lut_word_length as usize;

        /* Also add 1 to all indices, because lookup table indices count
        from 1. */
        from -= k_lut_word_length - 2;
        last_offset = to + 2;

        index = from;
        while index <= last_offset {
            seq += 1;
            val = query.sequence_start[seq];
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if val as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq + k_lut_word_length as usize;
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
                    if counts[(ecode / 2) as usize] as i32 >> 4 >= max_word_count as i32 {
                        index += 1;
                        continue;
                    }
                } else {
                    if counts[(ecode / 2) as usize] & 0xf >= max_word_count {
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
            if hashtable[ecode as usize] == 0 {
                PV_SET(pv_array, ecode, pv_array_bts);
            } else {
                helper_array[(ecode / k_compression_factor as i64) as usize] += 1;
            }
            next_pos[index as usize] = hashtable[ecode as usize];
            hashtable[ecode as usize] = index;

            /* skip shift words */
            index += shift;
            seq += shift as usize;
            pos = seq + pos_shift as usize;
            index += 1;
        }
        loc = here.next.as_deref();
    }

    if blast_program_is_mapping(lookup_options.program_number) != 0 {
        s_remove_poly_a_words(mb_lt);
    }

    longest_chain = helper_array.into_iter().fold(2, MAX);

    mb_lt.longest_chain = longest_chain as i32;
    0
}

/// Scan a subject sequecne and update words counters, for 16-base words with
///  scan step of 1. The counters are 4-bit and counting is done up to 10.
///
/// @param sequence Subject sequence [in]
/// @param mb_lt Megablast lookup table [in|out]
/// @param counts Word counters [in|out]
pub fn s_mb_count_words_in_subject_16_1(
    sequence: &BLAST_SequenceBlk,
    mb_lt: &BlastMBLookupTable,
    counts: &mut [u8],
    max_word_count: u8,
) -> i16 {
    let s: &[u8];
    let mut i: i32;
    let mask: i64 = mb_lt.hashsize - 1;
    let mut word: i64;
    let mut index: i64;
    let mut w: i64;
    let k_num_words: i32 = sequence.length - mb_lt.lut_word_length;

    let Some(pv) = mb_lt.pv_array.as_deref() else {
        return -1;
    };
    let pv_array_bts: i32 = mb_lt.pv_array_bts;
    let mut shift: i32;

    debug_assert!(mb_lt.lut_word_length == 16);

    /* the original reads the first bytes also if there are fewer */
    if k_num_words <= 0 {
        return 0;
    }

    /* scan the words in the sequence */
    shift = 8;
    s = &sequence.sequence;
    w = (s[0] as i64) << 24 | (s[1] as i64) << 16 | (s[2] as i64) << 8 | s[3] as i64;
    i = 0;
    while i < k_num_words {
        if i % COMPRESSION_RATIO == 0 {
            shift = 8;
            w = w << 8 | s[(i / COMPRESSION_RATIO + 4) as usize] as i64;
        } else {
            shift -= 2;
            debug_assert!(shift > 0);
        }

        word = w >> shift & mask;

        /* skip words that do not appear in the query */
        if pv[(word >> pv_array_bts) as usize] & 1u32 << (word & PV_ARRAY_MASK as i64) == 0 {
            i += 1;
            continue;
        }

        /* update the counter */
        index = word / 2;
        if word & 1 != 0 {
            if counts[index as usize] & 0xf < max_word_count {
                counts[index as usize] += 1;
            }
        } else {
            if counts[index as usize] as i32 >> 4 < max_word_count as i32 {
                counts[index as usize] = (counts[index as usize] as i32 + (1 << 4)) as u8;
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
pub fn s_scan_subject_for_word_counts(
    seq_src: Option<&BlastSeqSrc>,
    mb_lt: &BlastMBLookupTable,
    counts: &mut [u8],
    max_word_count: u8,
) -> i16 {
    let mut itr: Box<BlastSeqSrcIterator>;
    let mut seq_arg = BlastSeqSrcGetSeqArg::default();

    let Some(seq_src) = seq_src else {
        return -1;
    };
    if mb_lt.pv_array.is_none() {
        return -1;
    }

    seq_arg.encoding = eBlastEncodingProtein;

    /* scan subject sequences and update the counters for each */
    blast_seq_src_reset_chunk_iterator(seq_src);
    itr = blast_seq_src_iterator_new_ex(MAX(blast_seq_src_get_num_seqs(seq_src) / 100, 1) as u32);
    while {
        seq_arg.oid = blast_seq_src_iterator_next(seq_src, &mut *itr);
        seq_arg.oid != BLAST_SEQSRC_EOF
    } {
        blast_seq_src_get_sequence(seq_src, &mut seq_arg);
        s_mb_count_words_in_subject_16_1(seq_arg.seq.as_deref().unwrap(), mb_lt, counts, max_word_count);
        blast_seq_src_release_sequence(seq_src, &mut seq_arg);
    }

    0
}

/// Documentation in mb_lookup.h
pub fn blast_mb_lookup_table_new(
    query: &BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
    mb_lt_ptr: &mut Option<Box<BlastMBLookupTable>>,
    lookup_options: &LookupTableOptions,
    query_options: Option<&QuerySetUpOptions>,
    approx_table_entries: i32,
    lut_width: i32,
    seqsrc: Option<&BlastSeqSrc>,
) -> i16 {
    let mut pv_size: i32;
    let mut status: i16 = 0;
    let k_target_pv_size: i32 = 131072;
    let k_small_query_cutoff: i32 = 15000;
    let k_large_query_cutoff: i32 = 800000;
    let mut counts = None; /* array of word counts */

    *mb_lt_ptr = None;

    if location.is_none() {
        /* Empty sequence location provided */
        return -1;
    }

    let mut mb_lt = Box::new(BlastMBLookupTable::default());

    debug_assert!(lut_width >= 9);
    mb_lt.word_length = lookup_options.word_size;
    /*   mb_lt->skip = lookup_options->skip; */
    mb_lt.stride = (lookup_options.stride > 0) as Boolean;
    mb_lt.lut_word_length = lut_width;
    mb_lt.hashsize = (1u64 << BITS_PER_NUC * mb_lt.lut_word_length) as i64;

    mb_lt.hashtable = CArray::zeroed(mb_lt.hashsize as usize);
    if mb_lt.hashtable.is_none() {
        return -1;
    }

    if location.is_some()
        && mb_lt.word_length > mb_lt.lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        mb_lt.masked_locations = s_seq_loc_list_invert(location, query.length);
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
    if mb_lt.lut_word_length <= 12 {
        if mb_lt.hashsize <= (8 * k_target_pv_size) as i64 {
            pv_size = (mb_lt.hashsize >> PV_ARRAY_BTS) as i32;
        } else {
            pv_size = k_target_pv_size / PV_ARRAY_BYTES;
        }
    } else {
        /* use 8M-byte pv array for large lut word (only size 16 implemented
        currently) */
        pv_size = k_target_pv_size * 64 / PV_ARRAY_BYTES;
    }

    if lookup_options.db_filter == 0
        && (approx_table_entries <= k_small_query_cutoff || approx_table_entries >= k_large_query_cutoff)
    {
        pv_size = pv_size / 2;
    }

    mb_lt.pv_array_bts = ilog2(mb_lt.hashsize / pv_size as i64);
    mb_lt.pv_array = CArray::zeroed(pv_size as usize);
    if mb_lt.pv_array.is_none() {
        return -1;
    }

    /* allocate word counters, to save memory we are using 4 bits per word */
    if lookup_options.db_filter != 0 {
        counts = CArray::zeroed((mb_lt.hashsize / 2) as usize);
        if counts.is_none() {
            return -1;
        }
    }

    if lookup_options.db_filter != 0 {
        s_fill_pv(query, location, &mut mb_lt, lookup_options);
        s_scan_subject_for_word_counts(seqsrc, &mb_lt, counts.as_deref_mut().unwrap_or_default(), lookup_options.max_db_word_count);
    }

    if lookup_options.mb_template_length > 0 {
        /* discontiguous megablast */
        mb_lt.scan_step = 1;
        status = s_fill_disc_mb_table(query, location, &mut mb_lt, lookup_options);
    } else {
        /* contiguous megablast */
        mb_lt.scan_step = mb_lt.word_length - mb_lt.lut_word_length + 1;
        status = s_fill_contig_mb_table(query, location, &mut mb_lt, lookup_options, counts.as_deref().unwrap_or_default());

        if status != 0 {
            return -1;
        }
    }

    /* the original goes on without the table for discontiguous words, which is negative */
    if status != 0 {
        return status;
    }

    *mb_lt_ptr = Some(mb_lt);
    0
}

/// Hash function: Fowler-Noll-Vo (FNV) hash
/// http://www.isthe.com/chongo/tech/comp/fnv/index.html
pub fn fnv_hash(seq: &[u8; 4], mask: u32) -> u32 {
    let mut i: usize;
    let fnv_prime: u32 = 16777619;
    let fnv_offset_basis: u32 = 2166136261;
    let mut hash: u32;

    hash = fnv_offset_basis;
    i = 0;
    while i < 4 {
        hash = hash.wrapping_mul(fnv_prime);
        hash ^= seq[i] as u32;
        i += 1;
    }

    hash & mask
}

pub fn s_na_hash_lookup_fill_pv(
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    lookup: &mut BlastNaHashLookupTable,
) -> i16 {
    let mut loc: Option<&BlastSeqLoc>;
    let word_length: i32;
    let lut_word_length: i32;
    let Some(pv) = lookup.pv.as_deref_mut() else {
        return -1;
    };
    let pv_array_bts: i32 = lookup.pv_array_bts;

    word_length = lookup.word_length;
    lut_word_length = lookup.lut_word_length;

    loc = locations;
    while let Some(here) = loc {
        /* We want index to be always pointing to the start of the word.
        Since sequence pointer points to the end of the word, subtract
        word length from the loop boundaries.  */
        let from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right;
        let mut ecode: u32 = 0;
        /* places in the sequence */
        let mut pos: usize;
        let mut seq: usize;
        let end: usize;
        let mut base: u8;

        /* case of unmasked region >=  kLutWordLength but < full_word_size,
        so no hits should be generated. */
        if word_length > here.ssr.right - here.ssr.left + 1 {
            loc = here.next.as_deref();
            continue;
        }

        seq = from as usize;
        pos = seq + lut_word_length as usize - 1;
        end = to as usize + 1;

        while seq < end {
            base = query.sequence[seq];
            /* if an ambiguity is encountered, do not add
            any words that would contain it */
            if base as i32 & BLAST2NA_MASK != 0 {
                ecode = 0;
                pos = seq + lut_word_length as usize;
                seq += 1;
                continue;
            }

            /* get next base */
            ecode = ecode << BITS_PER_NUC | base as u32;
            if seq < pos {
                seq += 1;
                continue;
            }

            PV_SET(pv, ecode as i64, pv_array_bts);
            seq += 1;
        }
        loc = here.next.as_deref();
    }

    0
}

/// Get number of set bits (adapted
/// from http://graphics.stanford.edu/~seander/bithacks.html)
/// @param v Bit vector [in]
/// @return Number of set bits
pub extern "C-unwind" fn s_popcount(mut v: u32) -> u32 {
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
pub struct BlastSparseUint1Array<'a> {
    /// bitfield with bits set for present indices
    pub bitfield: &'a [u32],
    /// array of values for present indices
    pub values: Vec<u8>,
    /// cumulative number of bits set; the same for all threads
    pub counts: Arc<[i32]>,
    /// number of values present in the array
    pub num_elements: u32,
    /// length of the bitfield
    pub length: u32,
}

/// `bitfield` has `len` bits
pub fn blast_sparse_uint1_array_new(bitfield: Option<&[u32]>, len: i64) -> Option<BlastSparseUint1Array<'_>> {
    let bitfield = bitfield?;
    let length = (len >> PV_ARRAY_BTS) as u32;
    let mut count: u32 = 0;
    let counts: Arc<[i32]> = bitfield[..length as usize]
        .iter()
        .map(|&bits| {
            count += s_popcount(bits);
            count as i32
        })
        .collect();

    let num_elements: i32 = counts[length as usize - 1];
    Some(BlastSparseUint1Array {
        bitfield,
        values: vec![0; num_elements as usize],
        counts,
        num_elements: num_elements as u32,
        length,
    })
}

/// Get index into array->values for a given vector index
pub fn blast_sparse_uint1_array_get_index(
    array: &BlastSparseUint1Array,
    index: i64,
) -> i32 {
    /* index into bitfield */
    let idx: i32 = (index >> PV_ARRAY_BTS) as i32;

    /* bit number within a bitfield cell (mod 32) */
    let bit_number: i32 = (index & PV_ARRAY_MASK as i64) as i32;

    /* number of bits set before a specified bit */
    let mut bit_count: i32 = 0;

    if idx as u32 >= array.length {
        return -1;
    }

    /* get number of bits set up to idx */
    bit_count = if idx > 0 { array.counts[(idx - 1) as usize] } else { 0 };
    debug_assert!(array.bitfield[idx as usize] & (1i32 << bit_number) as u32 != 0);

    /* add number of bits set up to bit number in the cell */
    bit_count = (bit_count as u32
        + s_popcount(array.bitfield[idx as usize] & (1i32 << bit_number).wrapping_sub(1) as u32))
        as i32;
    bit_count += 1;

    debug_assert!(bit_count > 0);
    bit_count - 1
}

/// Get a pointer to a non zero element in the  sparse vector
pub fn blast_sparse_uint1_array_get_element<'a>(array: &'a mut BlastSparseUint1Array<'_>, index: i64) -> Option<&'a mut u8> {
    let sparse_index: i32 = blast_sparse_uint1_array_get_index(array, index);
    debug_assert!((sparse_index as u32) < array.num_elements);
    /* none if negative */
    array.values.get_mut(sparse_index as usize)
}

/// Scan a subject sequecne and update words counters, for 16-base words with
///  scan step of 1. The counters are 4-bit and counting is done up to 10.
///
/// @param sequence Subject sequence [in]
/// @param lookup Hashed lookup table [in|out]
/// @param counts Word counters [in|out]
pub fn s_na_hash_lookup_count_words_in_subject_16_1(
    sequence: &BLAST_SequenceBlk,
    lookup: &BlastNaHashLookupTable,
    counts: &mut BlastSparseUint1Array,
    max_word_count: u8,
) -> i16 {
    let s: &[u8];
    let mut i: i32;
    let mask: i64 = ((1u64 << 16 * BITS_PER_NUC) - 1) as i64;
    let mut word: i64;
    let mut w: i64;
    let k_num_words: i32 = sequence.length - lookup.lut_word_length;

    let Some(pv) = lookup.pv.as_deref() else {
        return -1;
    };
    let pv_array_bts: i32 = lookup.pv_array_bts;
    let mut shift: i32;
    let mut pelem: &mut u8;

    debug_assert!(lookup.lut_word_length == 16);
    if sequence.length < lookup.lut_word_length {
        return -1;
    }

    /* scan the words in the sequence */
    shift = 8;
    s = &sequence.sequence;
    w = (s[0] as i64) << 24 | (s[1] as i64) << 16 | (s[2] as i64) << 8 | s[3] as i64;
    i = 0;
    while i < k_num_words {
        if i % COMPRESSION_RATIO == 0 {
            shift = 8;
            w = w << 8 | s[(i / COMPRESSION_RATIO + 4) as usize] as i64;
        } else {
            shift -= 2;
            debug_assert!(shift > 0);
        }

        word = w >> shift & mask;

        /* skip words that do not appear in the query */
        if pv[(word >> pv_array_bts) as usize] & 1u32 << (word & PV_ARRAY_MASK as i64) == 0 {
            i += 1;
            continue;
        }

        /* update the counter */
        pelem = blast_sparse_uint1_array_get_element(counts, word).expect("the word is in the query");
        if *pelem < max_word_count {
            *pelem += 1;
        }
        i += 1;
    }

    0
}

/// Thread local data for database word counting phase of lookup table
/// generation (for Magic-BLAST)
pub struct NaHashLookupThreadData<'a> {
    pub seq_arg: Vec<BlastSeqSrcGetSeqArg>,
    pub itr: Vec<Box<BlastSeqSrcIterator>>,
    pub seq_src: Vec<Box<BlastSeqSrc>>,
    pub word_counts: Vec<BlastSparseUint1Array<'a>>,
}

pub fn na_hash_lookup_thread_data_new<'a>(
    num_threads: i32,
    lookup: &'a BlastNaHashLookupTable,
    seq_src: Option<&BlastSeqSrc>,
) -> Option<NaHashLookupThreadData<'a>> {
    if num_threads < 1 || seq_src.is_none() {
        return None;
    }

    let mut retval = NaHashLookupThreadData { seq_arg: vec![], itr: vec![], seq_src: vec![], word_counts: vec![] };
    for i in 0..num_threads {
        retval.seq_arg.push(BlastSeqSrcGetSeqArg { encoding: eBlastEncodingProtein, ..Default::default() });

        retval.seq_src.push(blast_seq_src_copy(seq_src)?);

        /* each thread must have its own iterator, the small batch seems to
        work better for work balansing between threads */
        retval.itr.push(blast_seq_src_iterator_new_ex(1));

        let word_counts = if i == 0 {
            blast_sparse_uint1_array_new(lookup.pv.as_deref(), 1i64 << 2 * lookup.lut_word_length)?
        } else {
            /* Make shallow copies of the counts array. We do not copy data
            that are read only to save memory. */
            let first = &retval.word_counts[0];
            BlastSparseUint1Array {
                bitfield: first.bitfield,
                values: vec![0; first.num_elements as usize],
                counts: first.counts.clone(),
                num_elements: first.num_elements,
                length: first.length,
            }
        };
        retval.word_counts.push(word_counts);
    }

    Some(retval)
}

/// Scan database sequences and count query words that appear in the database.
///  Then reset pv_array bits that correspond to words that do not appear in
///  in the database, or appear 10 or more times
///
/// @param seq_src Source for subject sequences [in]
/// @param lookup Hashed lookuptable [in|out]
/// @param num_threads Number of threads to use [in]
pub fn s_na_hash_lookup_scan_subject_for_word_counts(
    seq_src: Option<&BlastSeqSrc>,
    lookup: &mut BlastNaHashLookupTable,
    in_num_threads: u32,
    max_word_count: u8,
) -> i16 {
    let mut i: i64;
    let mut k: i32;
    let mut b: i32;
    let num_db_seqs: i32;
    let th_batch: i32;
    let num_threads: u32;

    let Some(seq_src) = seq_src else {
        return -1;
    };
    if lookup.pv.is_none() {
        return -1;
    }

    debug_assert!(lookup.lut_word_length == 16);

    /* pv array must be one bit per word */
    debug_assert!(lookup.pv_array_bts == 5);

    num_db_seqs = blast_seq_src_get_num_seqs(seq_src);
    num_threads = MIN(in_num_threads, num_db_seqs as u32);
    th_batch = (blast_seq_src_get_num_seqs(seq_src) as u32 / num_threads) as i32;

    let Some(mut th_data) = na_hash_lookup_thread_data_new(num_threads as i32, lookup, Some(seq_src)) else {
        return -1;
    };

    /* reset database iterator */
    blast_seq_src_reset_chunk_iterator(seq_src);

    /* scan subject sequences and update the counters for each */
    i = 0;
    while i < num_threads as i64 {
        let mut j: i32;
        j = 0;
        while j < th_batch {
            {
                th_data.seq_arg[i as usize].oid = blast_seq_src_iterator_next(
                    &*th_data.seq_src[i as usize],
                    &mut *th_data.itr[i as usize],
                );

                if th_data.seq_arg[i as usize].oid != BLAST_SEQSRC_EOF {
                    blast_seq_src_get_sequence(
                        &*th_data.seq_src[i as usize],
                        &mut th_data.seq_arg[i as usize],
                    );
                }
            }

            if th_data.seq_arg[i as usize].oid != BLAST_SEQSRC_EOF {
                s_na_hash_lookup_count_words_in_subject_16_1(
                    th_data.seq_arg[i as usize].seq.as_deref().unwrap(),
                    lookup,
                    &mut th_data.word_counts[i as usize],
                    max_word_count,
                );
                blast_seq_src_release_sequence(
                    &*th_data.seq_src[i as usize],
                    &mut th_data.seq_arg[i as usize],
                );
            }
            j += 1;
        }
        i += 1;
    }

    /* scan the last sequences */
    while {
        th_data.seq_arg[0].oid = blast_seq_src_iterator_next(seq_src, &mut *th_data.itr[0]);
        th_data.seq_arg[0].oid != BLAST_SEQSRC_EOF
    } {
        blast_seq_src_get_sequence(seq_src, &mut th_data.seq_arg[0]);
        s_na_hash_lookup_count_words_in_subject_16_1(
            th_data.seq_arg[0].seq.as_deref().unwrap(),
            lookup,
            &mut th_data.word_counts[0],
            max_word_count,
        );
        blast_seq_src_release_sequence(seq_src, &mut th_data.seq_arg[0]);
    }

    /* aggregate counts */
    i = 0;
    while i < th_data.word_counts[0].num_elements as i64 {
        k = 1;
        while (k as u32) < num_threads {
            th_data.word_counts[0].values[i as usize] = MIN(
                th_data.word_counts[0].values[i as usize] as i32
                    + th_data.word_counts[k as usize].values[i as usize] as i32,
                max_word_count as i32,
            ) as u8;
            k += 1;
        }
        i += 1;
    }

    let BlastSparseUint1Array { values, num_elements, length, .. } = th_data.word_counts.swap_remove(0);
    let bitfield: &mut [u32] = lookup.pv.as_deref_mut().unwrap_or_default();

    /* iterate over word counts and clear bits for words that appear too
    often or not at all */
    i = 0;
    b = 1;
    k = 0;
    while i < length as i64 {
        /* skip bit field array elements with all bits cleared */
        if bitfield[i as usize] == 0 {
            i += 1;
            b = 1;
            continue;
        }

        if bitfield[i as usize] & b as u32 != 0 {
            debug_assert!((k as u32) < num_elements);

            /* clear bit if word count is too low or too large */
            if values[k as usize] == 0 || values[k as usize] >= max_word_count {
                bitfield[i as usize] &= !b as u32;
            }
            k += 1;
        }
        b <<= 1;
        if b == 0 {
            i += 1;
            b = 1;
        }
    }

    0
}

pub extern "C-unwind" fn s_na_hash_lookup_remove_poly_a_words(lookup: &mut BlastNaHashLookupTable) -> i16 {
    let mut word: i64;
    let word_size: i32;
    let mut i: i32;
    let mut k: i32;
    let pv_array_bts: i32;

    debug_assert!(lookup.lut_word_length == 16);

    /* a bit must represent a single word */
    debug_assert!(lookup.pv_array_bts == 5);

    let Some(pv) = lookup.pv.as_deref_mut() else {
        return -1;
    };
    pv_array_bts = lookup.pv_array_bts;
    word_size = lookup.lut_word_length;

    /* remove As and Ts */
    pv[0] &= !1u32;
    pv[(0xffffffffu32 >> pv_array_bts) as usize] &= !(1u32 << (0xffffffff & PV_ARRAY_MASK as u32));

    /* remove As with a single error */
    i = 1;
    while i < 4 {
        word = i as i64;
        k = 0;
        while k < word_size {
            pv[(word >> pv_array_bts) as usize] &= !(1u32 << (word & PV_ARRAY_MASK as i64));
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

            pv[(word >> pv_array_bts) as usize] &= !(1u32 << (word & PV_ARRAY_MASK as i64));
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
pub fn s_blast_na_hash_lookup_finalize(
    thin_backbone: &mut [BackboneCell],
    offsets: &[i32],
    lookup: &mut BlastNaHashLookupTable,
) {
    let mut overflow_cells_needed: i32 = 0;
    let mut overflow_cursor: i32 = 0;
    let mut longest_chain: i32 = 0;
    let pv_array_bts: i32 = lookup.pv_array_bts;
    let k_num_words: i64 = 1i64 << 2 * lookup.lut_word_length;

    debug_assert!(lookup.lut_word_length == 16);

    if let Some(pv) = &mut lookup.pv {
        /* reset PV array, it might have been set earlier to count database
        words, and a few bits may need to be reset */
        pv.fill(0);
    } else {
        lookup.pv = CArray::zeroed((k_num_words >> lookup.pv_array_bts) as usize);
    }
    let pv = lookup.pv.as_deref_mut().expect("there is enough memory");

    /* allocate the new lookup table */
    lookup.thick_backbone = CArray::zeroed(lookup.backbone_size as usize);
    let thick_backbone = lookup.thick_backbone.as_deref_mut().expect("there is enough memory");

    /* the cells with the same hash value. One without offsets is empty, and the only one */
    fn chain(head: &BackboneCell) -> impl Iterator<Item = &BackboneCell> {
        successors(Some(head), |b| b.next.as_deref()).filter(|b| b.num_offsets > 0)
    }
    /* the offsets of a word. The list has 1-based ones */
    let hits = |b: &BackboneCell| successors(Some(b.offset), |&j| Some(offsets[j as usize])).take_while(|&j| j != 0).map(|j| j - 1);

    /* find out how many cells are needed for the overflow array */
    for head in &*thin_backbone {
        let num_hits: i32 = chain(head).map(|b| b.num_offsets).sum();
        let num_words: i32 = chain(head).count() as i32;

        if num_words > NA_WORDS_PER_HASH || num_hits > NA_OFFSETS_PER_HASH {
            /* +1 because we store unhashed word to resolve hash collisions
            +1 for number of offsets */
            overflow_cells_needed += num_hits + num_words * 2;
        }
        longest_chain = MAX(longest_chain, num_hits);
    }

    lookup.longest_chain = longest_chain;

    /* allocate the overflow array */
    if overflow_cells_needed > 0 {
        lookup.overflow = CArray::zeroed(overflow_cells_needed as usize);
    }
    let overflow = lookup.overflow.as_deref_mut().unwrap_or_default();

    /* for each position in the lookup table backbone, */
    for (cell, head) in thick_backbone.iter_mut().zip(thin_backbone) {
        if head.num_offsets == 0 {
            continue;
        }

        /* for each cell with the same hash value in the thin backbone
        count number of words and offsets stored */
        let num_words: i32 = chain(head).count() as i32;
        let num_offsets: i32 = chain(head).map(|b| b.num_offsets).sum();
        cell.num_words = num_words as i8;

        /* if the thin cell stores at most 3 words and 9 offsets, store them
        all in the thick backbone */
        if num_words <= NA_WORDS_PER_HASH && num_offsets <= NA_OFFSETS_PER_HASH {
            let mut n: usize = 0;

            for (k, b) in chain(head).enumerate() {
                cell.words[k] = b.word;
                cell.num_offsets[k] = b.num_offsets as i8;

                PV_SET(pv, b.word as i64, pv_array_bts);

                for hit in hits(b) {
                    cell.offsets[n] = hit;
                    n += 1;
                }
            }
        } else {
            /* otherwise, store them in the overflow array */
            if num_words <= NA_WORDS_PER_HASH {
                for (word, b) in cell.words.iter_mut().zip(chain(head)) {
                    *word = b.word;
                }
            }

            /* add words and offsets to overflow array: word, number of offsets,
            offsets */
            cell.offsets[0] = overflow_cursor;
            for b in chain(head) {
                for x in [b.word as i32, b.num_offsets].into_iter().chain(hits(b)) {
                    overflow[overflow_cursor as usize] = x;
                    overflow_cursor += 1;
                }

                debug_assert!(overflow_cursor <= overflow_cells_needed);
                PV_SET(pv, b.word as i64, pv_array_bts);
            }
        }

        /* done with this chain */
        head.next = None;
    }
    lookup.offsets_size = overflow_cursor;
}

pub fn blast_na_hash_lookup_table_new(
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    lut: &mut Option<Box<BlastNaHashLookupTable>>,
    opt: &LookupTableOptions,
    query_options: Option<&QuerySetUpOptions>,
    seqsrc: Option<&BlastSeqSrc>,
    num_threads: u32,
) -> i32 {
    let lookup = lut.insert(Box::new(BlastNaHashLookupTable::default()));
    /* Number of possible 16-base words */
    let k_num_words: i64 = 1i64 << 32;
    let mut num_hash_bits: i32 = 8;

    if opt.db_filter != 0 && seqsrc.is_none() {
        return -1;
    }

    lookup.word_length = opt.word_size;
    lookup.lut_word_length = 16;
    lookup.hash_callback = Some(fnv_hash);

    if opt.db_filter != 0 {
        /* with database filtering some query words are not put in the lookup
        table and neighboring query words would be missed with larger scan
        step */
        lookup.scan_step = 1;
    } else {
        lookup.scan_step = lookup.word_length - lookup.lut_word_length + 1;
    }

    /* PV array does not use hashing */
    lookup.pv_array_bts = PV_ARRAY_BTS;
    lookup.pv = CArray::zeroed((k_num_words >> lookup.pv_array_bts) as usize);
    if lookup.pv.is_none() {
        return BLASTERR_MEMORY;
    }

    s_na_hash_lookup_fill_pv(query, locations, lookup);
    s_na_hash_lookup_remove_poly_a_words(lookup);

    /* count words in the database */
    if opt.db_filter != 0 {
        s_na_hash_lookup_scan_subject_for_word_counts(seqsrc, lookup, num_threads, opt.max_db_word_count);
    }

    /* find number of unique query words */
    let num_unique_words: i32 = lookup.pv.iter().flat_map(|pv| &**pv).map(|&bits| s_popcount(bits)).sum::<u32>() as i32;

    /* find number of bits to use for hash function */
    while num_hash_bits < 32 && 1i64 << num_hash_bits < num_unique_words as i64 {
        num_hash_bits += 1;
    }

    lookup.backbone_size = 1i32 << num_hash_bits;
    lookup.mask = lookup.backbone_size - 1;

    let Some(mut thin_backbone) = CArray::<BackboneCell>::zeroed(lookup.backbone_size as usize) else {
        return BLASTERR_MEMORY;
    };

    /* it will store 1-based offsets, hence length + 1 */
    let Some(mut offsets) = CArray::zeroed(((*query).length + 1) as usize) else {
        return BLASTERR_MEMORY;
    };

    blast_hash_lookup_index_query_exact_matches(
        &mut thin_backbone,
        &mut offsets,
        lookup.word_length,
        BITS_PER_NUC,
        lookup.lut_word_length,
        query,
        locations,
        lookup.hash_callback,
        lookup.mask as u32,
        lookup.pv.as_deref(),
    );

    if locations.is_some()
        && lookup.word_length > lookup.lut_word_length
        && s_has_mask_at_hash_enabled(query_options) != 0
    {
        lookup.masked_locations = s_seq_loc_list_invert(locations, (*query).length);
    }
    s_blast_na_hash_lookup_finalize(&mut thin_backbone, &offsets, lookup);

    0
}
