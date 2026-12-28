//! Port of `include/algo/blast/core/blast_aalookup.h` and `src/algo/blast/core/blast_aalookup.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use crate::algo::blast::core::blast_def::BlastOffsetPair;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_aalookup.h =====

/// --------------- protein blast defines -----------------------------
/// maximum number of hits in one lookup
/// table cell
pub const AA_HITS_PER_CELL: i32 = 3;

/// structure defining one cell of the compacted lookup table
#[repr(C)]
#[derive(Clone, Copy)]
pub struct AaLookupBackboneCell {
    /// number of hits stored for this cell
    pub num_used: i32,
    /// union that specifies either entries stored right on
    /// the backbone if fewer than AA_HITS_PER_CELL are
    /// present or a pointer to where the hits are stored
    /// (off-backbone).
    pub payload: AaLookupBackboneCell_payload,
}

/// Unnamed union inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub union AaLookupBackboneCell_payload {
    /// integer offset into the overflow array
    /// where the list of hits for this cell begins
    pub overflow_cursor: i32,
    /// if the number of hits for this
    /// cell is AA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell
    pub entries: [i32; AA_HITS_PER_CELL as usize],
}

/// structure defining one cell of the small (i.e., use short) lookup table
#[repr(C)]
#[derive(Clone, Copy)]
pub struct AaLookupSmallboneCell {
    /// number of hits stored for this cell
    pub num_used: u16,
    /// union that specifies either entries stored right on
    /// the backbone if fewer than AA_HITS_PER_CELL are
    /// present or a pointer to where the hits are stored
    /// (off-backbone).
    pub payload: AaLookupSmallboneCell_payload,
}

/// Unnamed union inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub union AaLookupSmallboneCell_payload {
    /// integer offset into the overflow array
    /// where the list of hits for this cell begins
    pub overflow_cursor: i32,
    /// if the number of hits for this
    /// cell is AA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell
    pub entries: [u16; AA_HITS_PER_CELL as usize],
}

/// types of cells
pub type EBoneType = u32;
pub const eBackbone: EBoneType = 0;
pub const eSmallbone: EBoneType = 1;

/// The basic lookup table structure for blastp searches
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastAaLookupTable {
    /// the score threshold for neighboring words
    pub threshold: i32,
    /// part of index to mask off, that is, top
    /// (wordsize*charsize) bits should be discarded.
    pub mask: i32,
    /// number of bits for a base/residue
    pub charsize: i32,
    /// Length in letters of the full word match
    /// required to trigger extension
    pub word_length: i32,
    /// Length in bases of a word indexed by the
    /// lookup table
    pub lut_word_length: i32,
    /// number of letters in the alphabet
    pub alphabet_size: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// length of the longest chain on the backbone
    pub longest_chain: i32,
    /// the "thin" backbone. for each index cell,
    /// maintain a pointer to a dynamically-allocated
    /// chain of hits.
    pub thin_backbone: *mut *mut i32,
    /// type of bone used:
    /// 0:  normal backbone (using Int4)
    /// 1:  small backbone  (using Uint2)
    /// will be determined in Finalize call
    pub bone_type: EBoneType,
    /// may point to BackboneCell, SmallboneCell,
    /// or TinyboneCell.
    /// the "thick" backbone. after
    /// queries are indexed, compact the
    /// backbone to put at most
    /// AA_HITS_PER_CELL hits on the
    /// backbone, otherwise point to
    /// some overflow storage
    pub thick_backbone: *mut c_void,
    /// may point to Int4 or Uint2,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: *mut c_void,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: *mut u32,
    /// if TRUE, lookup table construction will assume
    /// that the underlying score matrix is position-
    /// specific
    pub use_pssm: Boolean,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// the number of neighboring words found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub neighbor_matches: i32,
    /// the number of exact matches found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub exact_matches: i32,
}

/// number of query offsets to store in a backbone cell
pub const COMPRESSED_HITS_PER_BACKBONE_CELL: i32 = 4;

pub const COMPRESSED_HITS_CELL_MASK: i32 = 0x03;

/// number of query offsets to store in an overflow cell
pub const COMPRESSED_HITS_PER_OVERFLOW_CELL: i32 = 4;

/// number of cells in one bank of cells
pub const COMPRESSED_OVERFLOW_CELLS_IN_BANK: i32 = 209710;

/// The maximum number of banks (usually less than 10 are
/// needed; memory will run out before this is insufficient)
pub const COMPRESSED_OVERFLOW_MAX_BANKS: i32 = 1024;

/// cell in list for holding query offsets
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CompressedOverflowCell {
    /// pointer to next cell
    pub next: *mut CompressedOverflowCell,
    /// the query offsets stored in the cell
    pub query_offsets: [i32; COMPRESSED_HITS_PER_OVERFLOW_CELL as usize],
}

/// "alternative" structure of CompressedLookupBackboneCell storage
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CompressedMixedOffsets {
    /// the query offsets stored locally
    pub query_offsets: [i32; (COMPRESSED_HITS_PER_BACKBONE_CELL-2) as usize],
    /// head of linked list of cells of query offsets
    /// stored off the backbone
    pub head: *mut CompressedOverflowCell,
}

/// structure for hashtable of indexed query offsets
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CompressedLookupBackboneCell {
    pub num_used: i32,
    pub query_offset: i32,
    /// structure for holding the list of query offsets
    pub payload: CompressedLookupBackboneCell_payload,
}

/// Unnamed union inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub union CompressedLookupBackboneCell_payload {
    /// storage for query offsets local to the backbone cell
    pub query_offsets: [i32; COMPRESSED_HITS_PER_BACKBONE_CELL as usize],
    /// storage for remote query offsets
    pub overflow_list: CompressedMixedOffsets,
}

/// The lookup table structure for protein searches
/// using a compressed alphabet
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCompressedAaLookupTable {
    /// the score threshold for neighboring words
    pub threshold: i32,
    /// Length in letters of the full word match
    /// required to trigger extension
    pub word_length: i32,
    /// number of letters in the alphabet
    pub alphabet_size: i32,
    /// letters in the compressed alphabet
    pub compressed_alphabet_size: i32,
    /// 2^32 / compressed_alphabet_size
    pub reciprocal_alphabet_size: i32,
    /// length of the longest chain on the backbone
    pub longest_chain: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// hashtable for storing
    /// indexed query offsets
    pub backbone: *mut CompressedLookupBackboneCell,
    /// array of batches of query
    /// offsets that are too numerous to
    /// fit in backbone cells
    pub overflow_banks: *mut *mut CompressedOverflowCell,
    /// occupied cells in the current bank
    pub curr_overflow_cell: i32,
    /// current bank to fill-up
    pub curr_overflow_bank: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: *mut u32,
    /// bit-to-shift value for PV array indicies
    pub pv_array_bts: i32,
    /// translation table (protein->compressed)
    pub compress_table: *mut u8,
    /// scaled version of compress_table
    pub scaled_compress_table: *mut i32,
    /// function for scanning subject sequences
    pub scansub_callback: *mut c_void,
    /// the number of neighboring words found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub neighbor_matches: i32,
    /// the number of exact matches found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub exact_matches: i32,
}

/// ----------------------- rpsblast defines -----------------------------
/// maximum number of hits in an RPS backbone
/// cell; this may be redundant (have the same
/// value as AA_HITS_PER_CELL) but must be
/// separate to guarantee binary compatibility
/// with existing RPS blast databases
pub const RPS_HITS_PER_CELL: i32 = 3;

/// structure defining one cell of the RPS lookup table
#[repr(C)]
#[derive(Clone, Copy)]
pub struct RPSBackboneCell {
    /// number of hits in this cell
    pub num_used: i32,
    /// if the number of hits in this cell
    /// is RPS_HITS_PER_CELL or less, all
    /// hits go into this array. Otherwise,
    /// the first hit in the list goes into
    /// element 0 of the array, and element 1
    /// contains the byte offset into the
    /// overflow array where the list of the
    /// remaining hits begins
    pub entries: [i32; RPS_HITS_PER_CELL as usize],
}

/// The number of regions into which the concatenated RPS blast
/// database is split via bucket sorting
pub const RPS_BUCKET_SIZE: i32 = 2048;

/// structure used for bucket sorting offsets retrieved
/// from the RPS blast lookup table.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct RPSBucket {
    /// number of offset pairs currently in bucket
    pub num_filled: i32,
    /// max number of offset pairs bucket can hold
    pub num_alloc: i32,
    /// list of offset pairs
    pub offset_pairs: *mut BlastOffsetPair,
}

/// The basic lookup table structure for RPS blast searches
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSLookupTable {
    /// number of full bytes in a full word
    pub wordsize: i32,
    /// part of index to mask off, that is,
    /// top (wordsize*charsize) bits should be
    /// discarded.
    pub mask: i32,
    /// number of letters in the alphabet
    pub alphabet_size: i32,
    /// number of bits for a base/residue
    pub charsize: i32,
    /// number of cells in the backbone
    pub backbone_size: i32,
    /// the lookup table used for RPS blast
    pub rps_backbone: *mut RPSBackboneCell,
    /// Pointer to memory-mapped RPS Blast profile file
    pub rps_pssm: *mut *mut i32,
    /// array of start offsets for each RPS DB seq.
    pub rps_seq_offsets: *mut i32,
    /// Number of profiles in RPS database.
    pub num_profiles: i32,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: *mut i32,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: *mut u32,
    /// number of buckets used to sort offsets
    /// retrieved from the lookup table
    pub num_buckets: i32,
    /// list of buckets
    pub bucket_array: *mut RPSBucket,
}

// ===== src/algo/blast/core/blast_aalookup.c =====

/// Structure containing information needed for adding neighboring words.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct NeighborInfo {
    /// Lookup table
    pub lookup: *mut BlastAaLookupTable,
    /// the word whose neighbors we are computing
    pub query_word: *mut u8,
    /// the computed neighboring word
    pub subject_word: *mut u8,
    /// number of letters in the alphabet
    pub alphabet_size: i32,
    /// number of residues in a word
    pub wordsize: i32,
    /// number of bits in a residue
    pub charsize: i32,
    /// the substitution matrix
    pub matrix: *mut *mut i32,
    /// maximum possible score for each row of the matrix
    pub row_max: *mut i32,
    /// list of offsets where the word occurs in the query
    pub offset_list: *mut i32,
    /// the score threshold for neighboring words
    pub threshold: i32,
    /// bias all stored offsets for multiple queries
    pub query_bias: i32,
}

/// Structure containing information needed for adding neighboring words
/// (specific to compressed lookup table)
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CompressedNeighborInfo {
    /// Lookup table
    pub lookup: *mut BlastCompressedAaLookupTable,
    /// the word whose neighbors we are computing
    pub query_word: *mut u8,
    /// the computed neighboring word
    pub subject_word: *mut u8,
    /// for use with compressed alphabet
    pub compressed_alphabet_size: i32,
    /// number of residues in a word
    pub wordsize: i32,
    /// the substitution matrix
    pub matrix: *mut *mut i32,
    /// maximum possible score for each
    /// row of the matrix
    pub row_max: [i32; BLASTAA_SIZE as usize],
    /// a single query offset to index
    pub query_offset: i32,
    /// the score threshold for neighboring words
    pub threshold: i32,
    /// version of substitution
    /// matrix whose rows are
    /// sorted by score
    pub matrix_sorted: [[i32; BLASTAA_SIZE as usize]; BLASTAA_SIZE as usize],
    /// matrix with
    /// the letters permuted identically
    /// to that of matrixSorted
    pub matrix_sorted_char: [[u8; BLASTAA_SIZE as usize]; BLASTAA_SIZE as usize],
}

/// Structure used as a helper for sorting matrix according to substitution
/// score
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LetterAndScoreDifferencePair {
    /// score difference from row maximum
    pub diff: i32,
    /// given protein letter
    pub letter: u8,
}
