//! Port of `include/algo/blast/core/blast_nalookup.h` and `src/algo/blast/core/blast_nalookup.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use crate::algo::blast::core::blast_def::BlastSeqLoc;
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, BlastSeqSrcGetSeqArg};
use crate::algo::blast::core::blast_seqsrc_impl::BlastSeqSrcIterator;
use crate::algo::blast::core::ncbi_std::Boolean;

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
