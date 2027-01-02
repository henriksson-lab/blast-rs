//! Port of `include/algo/blast/core/blast_aalookup.h` and `src/algo/blast/core/blast_aalookup.c` (NCBI BLAST+ 2.17.0).

use ncbi_toolkit::c_compat::{qsort_slice};
use std::mem::take;
use std::sync::Mutex;
use crate::algo::blast::core::blast_aascan::TAaScanSubjectFunction;
use crate::algo::blast::core::c_array::{CArray, Shared, Zeros};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, BlastSeqLoc};
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_ARRAY_MASK, PV_SET, blast_lookup_add_word_hit, blast_lookup_index_query_exact_matches};
use crate::algo::blast::core::blast_options::{BLAST_WORDSIZE_PROT, LookupTableOptions};
use crate::algo::blast::core::blast_rps::{BlastRPSInfo, BlastRPSLookupFileHeader, BlastRPSProfileHeader, RPS_MAGIC_NUM, RPS_MAGIC_NUM_28};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, ScoreRow, s_compressed_alphabet_new};
use crate::algo::blast::core::lookup_util::{iexp, ilog2};
use crate::algo::blast::core::ncbi_std::{Boolean, MAX};
use ncbi_toolkit::c_compat::pow;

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
pub struct AaLookupBackboneCell_payload {
    /// if the number of hits for this
    /// cell is AA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell; else `overflow_cursor()`
    pub entries: [i32; AA_HITS_PER_CELL as usize],
}

impl AaLookupBackboneCell_payload {
    /// integer offset into the overflow array
    /// where the list of hits for this cell begins
    #[inline(always)]
    pub fn overflow_cursor(&self) -> i32 {
        self.entries[0]
    }

    pub fn set_overflow_cursor(&mut self, cursor: i32) {
        self.entries[0] = cursor;
    }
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
#[repr(C, align(4))]
#[derive(Clone, Copy)]
pub struct AaLookupSmallboneCell_payload {
    /// if the number of hits for this
    /// cell is AA_HITS_PER_CELL or less,
    /// the hits are all stored directly in
    /// the cell; else `overflow_cursor()`
    pub entries: [u16; AA_HITS_PER_CELL as usize],
}

impl AaLookupSmallboneCell_payload {
    /// integer offset into the overflow array
    /// where the list of hits for this cell begins; a number of 32 bits in the first two entries
    #[inline(always)]
    pub fn overflow_cursor(&self) -> i32 {
        let ([a, b], [c, d]) = (self.entries[0].to_ne_bytes(), self.entries[1].to_ne_bytes());
        i32::from_ne_bytes([a, b, c, d])
    }

    pub fn set_overflow_cursor(&mut self, cursor: i32) {
        let [a, b, c, d] = cursor.to_ne_bytes();
        (self.entries[0], self.entries[1]) = (u16::from_ne_bytes([a, b]), u16::from_ne_bytes([c, d]));
    }
}

// SAFETY: numbers
unsafe impl Zeros for AaLookupBackboneCell {}
unsafe impl Zeros for AaLookupSmallboneCell {}
unsafe impl Zeros for u16 {}

/// types of cells
pub type EBoneType = u32;
pub const eBackbone: EBoneType = 0;
pub const eSmallbone: EBoneType = 1;

/// The "thick" backbone and the overflow array, for each type of bone. In memory it is as in C: the type, and two pointers
#[repr(C, u32)]
pub enum AaLookupBones {
    /// normal backbone (using Int4)
    Backbone(Option<CArray<AaLookupBackboneCell>>, Option<CArray<i32>>) = eBackbone,
    /// small backbone  (using Uint2)
    Smallbone(Option<CArray<AaLookupSmallboneCell>>, Option<CArray<u16>>) = eSmallbone,
}

impl Default for AaLookupBones {
    fn default() -> Self {
        AaLookupBones::Backbone(None, None)
    }
}

/// The basic lookup table structure for blastp searches
#[repr(C)]
#[derive(Default)]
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
    pub thin_backbone: Option<CArray<Vec<i32>>>,
    /// type of bone used, which
    /// will be determined in Finalize call, with
    /// the "thick" backbone. after
    /// queries are indexed, compact the
    /// backbone to put at most
    /// AA_HITS_PER_CELL hits on the
    /// backbone, otherwise point to
    /// some overflow storage,
    /// the overflow array for the compacted
    /// lookup table
    bones: AaLookupBones,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: Option<CArray<u32>>,
    /// if TRUE, lookup table construction will assume
    /// that the underlying score matrix is position-
    /// specific
    pub use_pssm: Boolean,
    /// function for scanning subject sequences
    pub scansub_callback: TAaScanSubjectFunction,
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

/// In place of the number of a cell, if there is none
pub const NO_OVERFLOW_CELL: i32 = -1;

/// cell in list for holding query offsets
#[derive(Clone, Copy)]
pub struct CompressedOverflowCell {
    /// number of the next cell
    pub next: i32,
    /// the query offsets stored in the cell
    pub query_offsets: [i32; COMPRESSED_HITS_PER_OVERFLOW_CELL as usize],
}

/// Where a backbone cell has the head of its linked list of cells of query offsets stored off the backbone, if there are
/// more than fit in the cell
pub const COMPRESSED_OVERFLOW_HEAD: usize = (COMPRESSED_HITS_PER_BACKBONE_CELL - 2) as usize;

/// structure for hashtable of indexed query offsets
#[derive(Clone, Copy)]
pub struct CompressedLookupBackboneCell {
    pub num_used: i32,
    pub query_offset: i32,
    /// query offsets local to the backbone cell. If there are too many, the one at `COMPRESSED_OVERFLOW_HEAD` is the
    /// number of an overflow cell
    pub query_offsets: [i32; COMPRESSED_HITS_PER_BACKBONE_CELL as usize],
}

// SAFETY: numbers
unsafe impl Zeros for CompressedLookupBackboneCell {}

/// The lookup table structure for protein searches
/// using a compressed alphabet
#[derive(Default)]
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
    pub backbone: Option<CArray<CompressedLookupBackboneCell>>,
    /// query offsets that are too numerous to
    /// fit in backbone cells
    pub overflow: Vec<CompressedOverflowCell>,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: Option<CArray<u32>>,
    /// bit-to-shift value for PV array indicies
    pub pv_array_bts: i32,
    /// translation table (protein->compressed)
    pub compress_table: Option<CArray<u8>>,
    /// scaled version of compress_table, with a place for each byte, so that no letter has to be checked; those outside of
    /// the alphabet are like letters that have no place in the compressed one
    pub scaled_compress_table: Option<Box<[i32; 256]>>,
    /// function for scanning subject sequences
    pub scansub_callback: TAaScanSubjectFunction,
    /// the number of neighboring words found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub neighbor_matches: i32,
    /// the number of exact matches found while
    /// indexing the queries, used for informational/
    /// debugging purposes
    pub exact_matches: i32,
}

/// Convert a word to use a compressed alphabet. The letters
/// in the word are reversed compared to the original order
/// @param wordsize Number of consecutive letters in a word [in]
/// @param compressed_alphabet_size Number of letters in compressed
///                                     alphabet [in]
/// @param word Sequence in "regular" AA alphabet [in]
/// @param skip If a letter is encountered that cannot be
///            compressed, the offset from word[] where
///            index computation can begin again [out]
/// @param lookup Translation tables etc [in]
/// @return Index calculated from scratch [out]
#[inline]
pub fn s_compute_compressed_index(
    wordsize: i32,
    word: &[u8],
    compressed_alphabet_size: i32,
    skip: &mut i32,
    lookup: &BlastCompressedAaLookupTable,
) -> i32 {
    let mut i: i32;
    let mut index: i32 = 0;
    let scaled_compress_table = lookup.scaled_compress_table.as_deref().expect("the table is finished");

    *skip = 0;
    i = 0;
    while i < wordsize {
        let mut ch: i32 = scaled_compress_table[word[i as usize] as usize];

        if ch < 0 {
            *skip = i + 2;
            ch = 0;
        }
        index = index / compressed_alphabet_size + ch;
        i += 1;
    }

    index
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

impl From<[i32; 1 + RPS_HITS_PER_CELL as usize]> for RPSBackboneCell {
    #[inline(always)]
    fn from([num_used, entry_0, entry_1, entry_2]: [i32; 1 + RPS_HITS_PER_CELL as usize]) -> Self {
        RPSBackboneCell { num_used, entries: [entry_0, entry_1, entry_2] }
    }
}

/// The number of regions into which the concatenated RPS blast
/// database is split via bucket sorting
pub const RPS_BUCKET_SIZE: i32 = 2048;

/// structure used for bucket sorting offsets retrieved
/// from the RPS blast lookup table.
#[repr(C)]
pub struct RPSBucket {
    /// number of offset pairs currently in bucket
    pub num_filled: i32,
    /// max number of offset pairs bucket can hold
    pub num_alloc: i32,
    /// list of offset pairs
    pub offset_pairs: CArray<BlastOffsetPair>,
}

/// As RPSLookupTableNew() makes them
impl Default for RPSBucket {
    fn default() -> Self {
        let num_alloc: i32 = 1000;
        RPSBucket { num_filled: 0, num_alloc, offset_pairs: CArray::with_defaults(num_alloc as usize) }
    }
}

/// The basic lookup table structure for RPS blast searches
#[repr(C)]
#[derive(Default)]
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
    /// (each of them is a `RPSBackboneCell`)
    pub rps_backbone: Shared<[i32; 1 + RPS_HITS_PER_CELL as usize]>,
    /// Pointer to memory-mapped RPS Blast profile file
    pub rps_pssm: Shared<ScoreRow>,
    /// the profile file, with the array of start offsets for each RPS DB seq.
    pub rps_profiles: Option<BlastRPSProfileHeader>,
    /// Number of profiles in RPS database.
    pub num_profiles: i32,
    /// the overflow array for the compacted
    /// lookup table
    pub overflow: Shared<i32>,
    /// Number of elements in the overflow array
    pub overflow_size: i32,
    /// Presence vector bitfield; bit positions that
    /// are set indicate that the corresponding thick
    /// backbone cell contains hits
    pub pv: Option<CArray<u32>>,
    /// number of buckets used to sort offsets
    /// retrieved from the lookup table
    pub num_buckets: i32,
    /// list of buckets
    pub bucket_array: Mutex<Vec<RPSBucket>>,
}

// ===== src/algo/blast/core/blast_aalookup.c =====

/// Structure containing information needed for adding neighboring words.
pub struct NeighborInfo<'a> {
    /// Lookup table
    pub lookup: &'a mut BlastAaLookupTable,
    /// the word whose neighbors we are computing
    pub query_word: &'a [u8],
    /// the computed neighboring word
    pub subject_word: &'a mut [u8],
    /// number of letters in the alphabet
    pub alphabet_size: i32,
    /// number of residues in a word
    pub wordsize: i32,
    /// number of bits in a residue
    pub charsize: i32,
    /// the substitution matrix
    pub matrix: &'a [ScoreRow],
    /// maximum possible score for each row of the matrix
    pub row_max: &'a [i32],
    /// list of offsets where the word occurs in the query
    pub offset_list: &'a [i32],
    /// the score threshold for neighboring words
    pub threshold: i32,
    /// bias all stored offsets for multiple queries
    pub query_bias: i32,
}

/// Create a new RPS blast lookup table.
/// @param rps_info pointer to structure with RPS setup information [in]
/// @param lut handle to lookup table [in/modified]
/// @return 0 if successful, nonzero on failure
pub fn rps_lookup_table_new(
    info: &BlastRPSInfo,
    lut: &mut Option<Box<BlastRPSLookupTable>>,
) -> i16 {
    let mut i: i32;
    let lookup = lut.insert(Box::new(BlastRPSLookupTable::default()));
    let num_pssm_rows: i32;


    /* Fill in the lookup table information. */
    let Some(lookup_header) = BlastRPSLookupFileHeader::of(&info.lookup_header) else {
        return -1;
    };
    if lookup_header.magic_number != RPS_MAGIC_NUM && lookup_header.magic_number != RPS_MAGIC_NUM_28 {
        return -1;
    }

    /* set the alphabet size. Use hardwired numbers, since we cannot rely on
    #define'd constants matching up to the sizes implicit in disk files */
    if lookup_header.magic_number == RPS_MAGIC_NUM {
        lookup.alphabet_size = 26;
    } else {
        lookup.alphabet_size = 28;
    }

    lookup.wordsize = BLAST_WORDSIZE_PROT;
    lookup.charsize = ilog2(lookup.alphabet_size as i64) + 1;
    lookup.backbone_size = 1i32 << lookup.wordsize * lookup.charsize;
    lookup.mask = lookup.backbone_size - 1;
    /* the file is damaged if they are not in it */
    let start_of_backbone = lookup_header.start_of_backbone as usize;
    if start_of_backbone % size_of::<i32>() != 0 || start_of_backbone / size_of::<i32>() > info.lookup_header.len() {
        return -1;
    }
    let backbone_cells = (lookup.backbone_size + 1) as usize;
    let backbone = info.lookup_header.after(start_of_backbone / size_of::<i32>());
    lookup.rps_backbone = backbone.groups();
    if lookup.rps_backbone.len() < backbone_cells {
        return -1;
    }
    lookup.overflow = backbone.after(backbone_cells * size_of::<RPSBackboneCell>() / size_of::<i32>());
    lookup.overflow_size = lookup_header.overflow_hits;

    /* fill in the pv_array */
    let pv = lookup.pv.insert(CArray::new(0, (lookup.backbone_size >> PV_ARRAY_BTS) as usize));

    i = 0;
    while i < lookup.backbone_size {
        if lookup.rps_backbone[i as usize][0] > 0 {
            pv[(i >> PV_ARRAY_BTS) as usize] |= 1u32 << (i & PV_ARRAY_MASK);
        }
        i += 1;
    }

    /* Fill in the PSSM information */
    let Some(profile_header) = &info.profile_header else {
        return -2;
    };
    if profile_header.magic_number != RPS_MAGIC_NUM && profile_header.magic_number != RPS_MAGIC_NUM_28 {
        return -2;
    }

    lookup.num_profiles = profile_header.num_profiles;
    num_pssm_rows = profile_header.start_offsets()[lookup.num_profiles as usize];
    let Some(rps_pssm) = profile_header.rows(lookup.alphabet_size) else {
        return -2;
    };
    lookup.rps_pssm = rps_pssm;
    lookup.rps_profiles = Some(profile_header.clone());

    /* divide the concatenated database into regions of size RPS_BUCKET_SIZE.
    bucket_array will then be used to organize offsets retrieved from the
    lookup table in order to increase cache reuse */
    lookup.num_buckets = num_pssm_rows / RPS_BUCKET_SIZE + 1;
    lookup.bucket_array = Mutex::new((0..lookup.num_buckets).map(|_| RPSBucket::default()).collect());

    0
}

/// Create a new protein lookup table.
/// @param opt pointer to lookup table options structure [in]
/// @param lut handle to lookup table structure [in/modified]
/// @return 0 if successful, nonzero on failure
pub extern "C-unwind" fn blast_aa_lookup_table_new(
    opt: &LookupTableOptions,
    lut: &mut Option<Box<BlastAaLookupTable>>,
) -> i32 {
    let mut i: i32;
    let lookup = lut.insert(Box::new(BlastAaLookupTable::default()));

    lookup.charsize = ilog2(BLASTAA_SIZE as i64) + 1;
    lookup.word_length = opt.word_size;

    i = 0;
    while i < lookup.word_length {
        lookup.backbone_size |= BLASTAA_SIZE - 1 << i * lookup.charsize;
        i += 1;
    }
    lookup.backbone_size += 1;

    lookup.mask = (1i32 << opt.word_size * lookup.charsize) - 1;
    lookup.alphabet_size = BLASTAA_SIZE;
    lookup.threshold = opt.threshold as i32;
    lookup.thin_backbone = Some(CArray::with_defaults(lookup.backbone_size as usize));
    0
}

/// The two kinds of cells in the "thick" backbone of `BlastAaLookupTable`
pub trait AaLookupBone: Sized {
    const TYPE: EBoneType;
    /// Elements of the overflow array
    type Offset: Copy;

    /// The backbone and the overflow array, if they are of this kind
    fn of(bones: &AaLookupBones) -> Option<(&[Self], &[Self::Offset])>;
    fn of_mut(bones: &mut AaLookupBones) -> Option<(&mut [Self], &mut [Self::Offset])>;
    fn bones(thick_backbone: CArray<Self>, overflow: Option<CArray<Self::Offset>>) -> AaLookupBones;

    /// Number of hits of the cell
    fn num_used(&self) -> i32;
    /// The hits, if there are at most `AA_HITS_PER_CELL`
    fn entries(&self) -> &[Self::Offset; AA_HITS_PER_CELL as usize];
    /// Where they are in the overflow array, if there are more
    fn overflow_cursor(&self) -> i32;
    /// One of them as it is in the list of hits
    fn query_offset(offset: Self::Offset) -> u32;
}

impl AaLookupBone for AaLookupBackboneCell {
    const TYPE: EBoneType = eBackbone;
    type Offset = i32;

    fn of(bones: &AaLookupBones) -> Option<(&[Self], &[i32])> {
        match bones {
            AaLookupBones::Backbone(cells, overflow) => Some((cells.as_deref().unwrap_or_default(), overflow.as_deref().unwrap_or_default())),
            _ => None,
        }
    }

    fn of_mut(bones: &mut AaLookupBones) -> Option<(&mut [Self], &mut [i32])> {
        match bones {
            AaLookupBones::Backbone(cells, overflow) => Some((cells.as_deref_mut().unwrap_or_default(), overflow.as_deref_mut().unwrap_or_default())),
            _ => None,
        }
    }

    fn bones(thick_backbone: CArray<Self>, overflow: Option<CArray<i32>>) -> AaLookupBones {
        AaLookupBones::Backbone(Some(thick_backbone), overflow)
    }

    #[inline(always)]
    fn num_used(&self) -> i32 {
        self.num_used
    }

    #[inline(always)]
    fn entries(&self) -> &[i32; AA_HITS_PER_CELL as usize] {
        &self.payload.entries
    }

    #[inline(always)]
    fn overflow_cursor(&self) -> i32 {
        self.payload.overflow_cursor()
    }

    #[inline(always)]
    fn query_offset(offset: i32) -> u32 {
        offset as u32
    }
}

impl AaLookupBone for AaLookupSmallboneCell {
    const TYPE: EBoneType = eSmallbone;
    type Offset = u16;

    fn of(bones: &AaLookupBones) -> Option<(&[Self], &[u16])> {
        match bones {
            AaLookupBones::Smallbone(cells, overflow) => Some((cells.as_deref().unwrap_or_default(), overflow.as_deref().unwrap_or_default())),
            _ => None,
        }
    }

    fn of_mut(bones: &mut AaLookupBones) -> Option<(&mut [Self], &mut [u16])> {
        match bones {
            AaLookupBones::Smallbone(cells, overflow) => Some((cells.as_deref_mut().unwrap_or_default(), overflow.as_deref_mut().unwrap_or_default())),
            _ => None,
        }
    }

    fn bones(thick_backbone: CArray<Self>, overflow: Option<CArray<u16>>) -> AaLookupBones {
        AaLookupBones::Smallbone(Some(thick_backbone), overflow)
    }

    #[inline(always)]
    fn num_used(&self) -> i32 {
        self.num_used as i32
    }

    #[inline(always)]
    fn entries(&self) -> &[u16; AA_HITS_PER_CELL as usize] {
        &self.payload.entries
    }

    #[inline(always)]
    fn overflow_cursor(&self) -> i32 {
        self.payload.overflow_cursor()
    }

    #[inline(always)]
    fn query_offset(offset: u16) -> u32 {
        offset as u32
    }
}

impl BlastAaLookupTable {
    pub fn bone_type(&self) -> EBoneType {
        match self.bones {
            AaLookupBones::Backbone(..) => eBackbone,
            AaLookupBones::Smallbone(..) => eSmallbone,
        }
    }

    /// The backbone and the overflow array of a finished table with cells of this kind
    pub fn bones<T: AaLookupBone>(&self) -> (&[T], &[T::Offset]) {
        T::of(&self.bones).expect("another kind of cells")
    }

    pub fn bones_mut<T: AaLookupBone>(&mut self) -> (&mut [T], &mut [T::Offset]) {
        T::of_mut(&mut self.bones).expect("another kind of cells")
    }

    /// The same as they are in the structure, also if the original made it
    pub fn bones_enum(&self) -> &AaLookupBones {
        &self.bones
    }
}

/// Pack the data structures comprising a protein lookup table
/// into their final form
///
/// @param lookup the lookup table [in]
/// @return Zero.
pub extern "C-unwind" fn blast_aa_lookup_finalize(
    lookup: &mut BlastAaLookupTable,
    bone_type: EBoneType,
) -> i32 {
    let mut overflow_cells_needed: i32 = 0;
    let mut overflow_cursor: i32 = 0;
    let mut longest_chain: i32 = 0;

    /* each chain is freed when it is copied, and the backbone in the end */
    let mut thin_backbone = lookup.thin_backbone.take().expect("the table isn't finished yet");

    /* find out how many cells need the overflow array */
    for chain in &*thin_backbone {
        let num_hits: i32 = chain.len() as i32;
        if num_hits > AA_HITS_PER_CELL {
            overflow_cells_needed += num_hits;
        }
        if num_hits > longest_chain {
            longest_chain = num_hits;
        }
    }
    lookup.overflow_size = overflow_cells_needed;
    lookup.longest_chain = longest_chain;

    /* bone-dependent lookup table filling-up */

    /* allocate the pv_array */
    let pv = lookup.pv.insert(CArray::new(0, ((lookup.backbone_size >> PV_ARRAY_BTS) + 1) as usize));

    /* backbone using Int4 as storage unit */
    if bone_type == eBackbone {
        /* allocate new lookup table */
        let mut thick_backbone = CArray::<AaLookupBackboneCell>::zeroed(lookup.backbone_size as usize).expect("there is enough memory");
        /* allocate the overflow array */
        let mut overflow = (overflow_cells_needed > 0).then(|| CArray::<i32>::new(0, overflow_cells_needed as usize));
        /* fill the lookup table */
        for (i, (cell, chain)) in thick_backbone.iter_mut().zip(&mut *thin_backbone).enumerate() {
            /* if there are hits there, */
            let chain = take(chain);
            if !chain.is_empty() {
                /* set the corresponding bit in the pv_array */
                pv[i >> PV_ARRAY_BTS] |= 1u32 << (i as i32 & PV_ARRAY_MASK);
                cell.num_used = chain.len() as i32;
                /* if there are three or fewer hits, */
                let dest: &mut [i32] = if chain.len() as i32 <= AA_HITS_PER_CELL {
                    /* copy them into the thick_backbone cell */
                    &mut cell.payload.entries
                } else {
                    /* more than three hits; copy to overflow array */
                    cell.payload.set_overflow_cursor(overflow_cursor);
                    overflow_cursor += chain.len() as i32;
                    &mut overflow.as_deref_mut().unwrap_or_default()[(overflow_cursor - chain.len() as i32) as usize..]
                };
                dest[..chain.len()].copy_from_slice(&chain);
            }
        } /* end for */
        lookup.bones = AaLookupBone::bones(thick_backbone, overflow);
    } else {
        /* end of original scheme*/
        /* Smallbone, using Uint2 as storage unit */
        /* allocate new lookup table */
        let mut thick_backbone = CArray::<AaLookupSmallboneCell>::zeroed(lookup.backbone_size as usize).expect("there is enough memory");
        /* allocate the overflow array */
        let mut overflow = (overflow_cells_needed > 0).then(|| CArray::<u16>::new(0, overflow_cells_needed as usize));
        /* fill the lookup table */
        for (i, (cell, chain)) in thick_backbone.iter_mut().zip(&mut *thin_backbone).enumerate() {
            /* if there are hits there, */
            let chain = take(chain);
            if !chain.is_empty() {
                /* set the corresponding bit in the pv_array */
                pv[i >> PV_ARRAY_BTS] |= 1u32 << (i as i32 & PV_ARRAY_MASK);
                cell.num_used = chain.len() as u16;
                /* if there are three or fewer hits, */
                let dest: &mut [u16] = if chain.len() as i32 <= AA_HITS_PER_CELL {
                    /* copy them into the thick_backbone cell */
                    &mut cell.payload.entries
                } else {
                    /* more than three hits; copy to overflow array */
                    cell.payload.set_overflow_cursor(overflow_cursor);
                    overflow_cursor += chain.len() as i32;
                    &mut overflow.as_deref_mut().unwrap_or_default()[(overflow_cursor - chain.len() as i32) as usize..]
                };
                for (to, &hit) in dest.iter_mut().zip(&chain) {
                    *to = hit as u16;
                }
            }
        } /* end for */
        lookup.bones = AaLookupBone::bones(thick_backbone, overflow);
    } /* end of the small backbone */

    0
}

/// Index a protein query.
///
/// @param lookup the lookup table [in/modified]
/// @param matrix the substitution matrix [in]
/// @param query the array of queries to index
/// @param unmasked_regions a BlastSeqLoc* which points to a (list of)
///                        integer pair(s) which specify the unmasked region(s)
///                        of the query [in]
/// @param query_bias number added to each offset put into lookup table
///              (only used for RPS blast database creation, otherwise 0) [in]
pub fn blast_aa_lookup_index_query(
    lookup: &mut BlastAaLookupTable,
    matrix: &[ScoreRow],
    query: Option<&BLAST_SequenceBlk>,
    location: Option<&BlastSeqLoc>,
    query_bias: i32,
) {
    if lookup.use_pssm != 0 {
        s_add_pssm_neighboring_words(lookup, matrix, query_bias, location);
    } else {
        s_add_neighboring_words(lookup, matrix, query.unwrap(), query_bias, location);
    }
}

pub fn s_add_neighboring_words(
    lookup: &mut BlastAaLookupTable,
    matrix: &[ScoreRow],
    query: &BLAST_SequenceBlk,
    query_bias: i32,
    location: Option<&BlastSeqLoc>,
) {
    let mut i: i32;
    let mut j: i32;
    let mut row_max: [i32; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize];

    debug_assert!(lookup.alphabet_size <= BLASTAA_SIZE);

    /* Determine the maximum possible score for each row of the score matrix */
    i = 0;
    while i < lookup.alphabet_size {
        row_max[i as usize] = matrix[i as usize][0];
        j = 1;
        while j < lookup.alphabet_size {
            row_max[i as usize] = MAX(row_max[i as usize], matrix[i as usize][j as usize]);
            j += 1;
        }
        i += 1;
    }

    /* create an empty backbone */
    let mut exact_backbone = vec![vec![]; lookup.backbone_size as usize];

    /* find all the exact matches, grouping together all offsets of identical
    query words. The query bias is not used here, since the next stage
    will need real offsets into the query sequence */
    blast_lookup_index_query_exact_matches(
        &mut exact_backbone,
        lookup.word_length,
        lookup.charsize,
        lookup.word_length,
        query,
        location,
    );

    /* walk though the list of exact matches previously computed. Find
    neighboring words for entire lists at a time */
    for offset_list in exact_backbone {
        if !offset_list.is_empty() {
            s_add_word_hits(lookup, matrix, &query.sequence, &offset_list, query_bias, &row_max);
        }
    }
}

pub fn s_add_word_hits(
    lookup: &mut BlastAaLookupTable,
    matrix: &[ScoreRow],
    query: &[u8],
    offset_list: &[i32],
    query_bias: i32,
    row_max: &[i32],
) {
    let w: &[u8];
    let mut s: [u8; 32] = [0; 32]; /* larger than any possible wordsize */
    let mut score: i32;
    let mut i: i32;

    /* All of the offsets in the list refer to the same query word. Thus,
    neighboring words only have to be found for the first offset in the
    list (since all other offsets would have the same neighbors) */
    w = &query[offset_list[0] as usize..][..lookup.word_length as usize];

    /* Compute the self-score of this word */
    score = matrix[w[0] as usize][w[0] as usize];
    i = 1;
    while i < lookup.word_length {
        score += matrix[w[i as usize] as usize][w[i as usize] as usize];
        i += 1;
    }

    /* If the self-score is above the threshold, then the neighboring
    computation will automatically add the word to the lookup table.
    Otherwise, either the score is too low or neighboring is not done at
    all, so that all of these exact matches must be explicitly added to
    the lookup table */
    if lookup.threshold == 0 || score < lookup.threshold {
        for &offset in offset_list {
            blast_lookup_add_word_hit(
                lookup.thin_backbone.as_deref_mut().unwrap_or_default(),
                lookup.word_length,
                lookup.charsize,
                w,
                query_bias + offset,
            );
        }
    } else {
    }

    /* check if neighboring words need to be found */
    if lookup.threshold == 0 {
        return;
    }

    /* compute the largest possible score that any neighboring word can have;
    this maximum will gradually be replaced by exact scores as subject
    words are built up */
    score = row_max[w[0] as usize];
    i = 1;
    while i < lookup.word_length {
        score += row_max[w[i as usize] as usize];
        i += 1;
    }

    /* Set up the structure of information to be used during the recursion */
    let mut info = NeighborInfo {
        query_word: w,
        subject_word: &mut s,
        alphabet_size: lookup.alphabet_size,
        wordsize: lookup.word_length,
        charsize: lookup.charsize,
        matrix,
        row_max,
        offset_list,
        threshold: lookup.threshold,
        query_bias,
        lookup,
    };

    s_add_word_hits_core(&mut info, score, 0);
}

pub fn s_add_word_hits_core(info: &mut NeighborInfo<'_>, mut score: i32, current_pos: i32) {
    let threshold: i32 = info.threshold;

    /* remove the maximum score of letters that align with the query letter
    at position 'current_pos'. Later code will align the entire alphabet
    with this letter, and compute the exact score each time. Also point to
    the row of the score matrix corresponding to the query letter at
    current_pos */
    let letter = info.query_word[current_pos as usize] as usize;
    score -= info.row_max[letter];
    let row: &[i32] = &info.matrix[letter][..info.alphabet_size as usize];

    if current_pos == info.wordsize - 1 {
        /* The recursion has bottomed out, and we can produce complete
        subject words. Pass the entire alphabet through the last position
        in the subject word, then save the list of query offsets in all
        positions corresponding to subject words that yield a high enough
        score */
        let query_bias: i32 = info.query_bias;
        let wordsize: i32 = info.wordsize;
        let charsize: i32 = info.charsize;
        let lookup = &mut *info.lookup;

        for (i, &x) in row.iter().enumerate() {
            if score + x >= threshold {
                info.subject_word[current_pos as usize] = i as u8;
                for &offset in info.offset_list {
                    blast_lookup_add_word_hit(
                        lookup.thin_backbone.as_deref_mut().unwrap_or_default(),
                        wordsize,
                        charsize,
                        info.subject_word,
                        query_bias + offset,
                    );
                }
            }
        }
        return;
    }

    /* Otherwise, pass the entire alphabet through position current_pos of
    the subject word, and recurse on all words that could possibly exceed
    the threshold later */
    for (i, &x) in row.iter().enumerate() {
        if score + x >= threshold {
            info.subject_word[current_pos as usize] = i as u8;
            s_add_word_hits_core(info, score + x, current_pos + 1);
        }
    }
}

pub fn s_add_pssm_neighboring_words(
    lookup: &mut BlastAaLookupTable,
    matrix: &[ScoreRow],
    query_bias: i32,
    location: Option<&BlastSeqLoc>,
) {
    let mut offset: i32;
    let mut i: i32;
    let mut j: i32;
    let mut loc: Option<&BlastSeqLoc>;
    let wordsize: i32 = lookup.word_length;

    /* for PSSMs, we only have to track the maximum score of 'wordsize'
    matrix columns */
    let mut row_max = vec![0i32; lookup.word_length as usize];

    loc = location;
    while let Some(here) = loc {
        let from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right - wordsize + 1;

        /* prepare to start another run of adjacent query words. Find the
        maximum possible score for the first wordsize-1 rows of the PSSM */
        if to >= from {
            i = 0;
            while i < wordsize - 1 {
                let row: &ScoreRow = &matrix[(from + i) as usize];
                row_max[i as usize] = row[0];
                j = 1;
                while j < lookup.alphabet_size {
                    row_max[i as usize] =
                        MAX(row_max[i as usize], row[j as usize]);
                    j += 1;
                }
                i += 1;
            }
        }

        offset = from;
        while offset <= to {
            /* find the maximum score of the next PSSM row */
            let row: &ScoreRow = &matrix[(offset + wordsize - 1) as usize];
            row_max[(wordsize - 1) as usize] = row[0];
            i = 1;
            while i < lookup.alphabet_size {
                row_max[(wordsize - 1) as usize] = MAX(
                    row_max[(wordsize - 1) as usize],
                    row[i as usize],
                );
                i += 1;
            }

            /* find all neighboring words */
            s_add_pssm_word_hits(lookup, &matrix[offset as usize..], offset + query_bias, &row_max);

            /* shift the list of maximum scores over by one, to make room for
            the next maximum in the next loop iteration */
            row_max.copy_within(1.., 0);
            offset += 1;
        }
        loc = here.next.as_deref();
    }
}

pub fn s_add_pssm_word_hits(
    lookup: &mut BlastAaLookupTable,
    matrix: &[ScoreRow],
    offset: i32,
    row_max: &[i32],
) {
    let mut s: [u8; 32] = [0; 32]; /* larger than any possible wordsize */

    /* Set up the structure of information to be used during the recursion */
    let mut info = NeighborInfo {
        query_word: &[],
        subject_word: &mut s,
        alphabet_size: lookup.alphabet_size,
        wordsize: lookup.word_length,
        charsize: lookup.charsize,
        matrix,
        row_max,
        offset_list: &[],
        threshold: lookup.threshold,
        query_bias: offset,
        lookup,
    };

    /* compute the largest possible score that any neighboring word can have;
    this maximum will gradually be replaced by exact scores as subject
    words are built up */
    let score: i32 = row_max.iter().sum();

    s_add_pssm_word_hits_core(&mut info, score, 0);
}

pub fn s_add_pssm_word_hits_core(
    info: &mut NeighborInfo<'_>,
    mut score: i32,
    current_pos: i32,
) {
    let threshold: i32 = info.threshold;

    /* remove the maximum score of letters that align with the query letter
    at position 'current_pos'. Later code will align the entire alphabet
    with this letter, and compute the exact score each time. Also point to
    the row of the score matrix corresponding to the query letter at
    current_pos */
    score -= info.row_max[current_pos as usize];
    let row: &[i32] = &info.matrix[current_pos as usize][..info.alphabet_size as usize];

    if current_pos == info.wordsize - 1 {
        /* The recursion has bottomed out, and we can produce complete
        subject words. Pass the entire alphabet through the last position
        in the subject word, then save the query offset in all lookup
        table positions corresponding to subject words that yield a high
        enough score */
        let offset: i32 = info.query_bias;
        let wordsize: i32 = info.wordsize;
        let charsize: i32 = info.charsize;
        let lookup = &mut *info.lookup;

        for (i, &x) in row.iter().enumerate() {
            if score + x >= threshold {
                info.subject_word[current_pos as usize] = i as u8;
                blast_lookup_add_word_hit(
                    lookup.thin_backbone.as_deref_mut().unwrap_or_default(),
                    wordsize,
                    charsize,
                    info.subject_word,
                    offset,
                );
            }
        }
        return;
    }

    /* Otherwise, pass the entire alphabet through position current_pos of
    the subject word, and recurse on all words that could possibly exceed
    the threshold later */
    for (i, &x) in row.iter().enumerate() {
        if score + x >= threshold {
            info.subject_word[current_pos as usize] = i as u8;
            s_add_pssm_word_hits_core(info, score + x, current_pos + 1);
        }
    }
}

/// Add a vacant cell, which is the end of a list.
/// @param[in] lookup compressed protein lookup table
/// @return number of reserved cell
pub fn s_compressed_list_get_new_cell(lookup: &mut BlastCompressedAaLookupTable) -> i32 {
    let cell = lookup.overflow.len() as i32;
    lookup.overflow.push(CompressedOverflowCell { next: NO_OVERFLOW_CELL, query_offsets: [0; _] });
    cell
}

/// Add a single query offset to the compressed
/// alphabet protein lookup table
/// @param lookup The lookup table [in]
/// @param index The hashtable index into which the query offset goes [in]
/// @param query_offset Query offset to add [in]
pub fn s_compressed_lookup_add_word_hit(
    lookup: &mut BlastCompressedAaLookupTable,
    index: i32,
    query_offset: i32,
) {
    let backbone_cell = &mut lookup.backbone.as_deref_mut().unwrap_or_default()[index as usize];
    let num_entries: i32 = backbone_cell.num_used;
    backbone_cell.num_used += 1;

    match num_entries {
        0 => {
            backbone_cell.query_offset = query_offset;
        }
        1 | 2 | 3 | 4 => {
            backbone_cell.query_offsets[(num_entries - 1) as usize] = query_offset;
        }
        5 => {
            /* make backbone point to a new, one-cell long list */
            let [_, _, offset_2, offset_3] = backbone_cell.query_offsets;
            backbone_cell.query_offsets[COMPRESSED_OVERFLOW_HEAD] = lookup.overflow.len() as i32;

            /* fetch next vacant cell; this cell is always the end of the list */
            let new_cell = s_compressed_list_get_new_cell(lookup) as usize;

            /* store the last elements of the original backbone cell, and this new offset too */
            lookup.overflow[new_cell].query_offsets[..3].copy_from_slice(&[offset_2, offset_3, query_offset]);
        }
        _ => {
            /* continue with existing overflow list */
            /* find the index into the current overflow cell; we
            do not store the current index in every cell, to
            save space */
            let cell_index: i32 = num_entries - 3 & COMPRESSED_HITS_CELL_MASK;
            let mut head: i32 = backbone_cell.query_offsets[COMPRESSED_OVERFLOW_HEAD];

            if cell_index == 0 {
                /* can't be empty => it's full  */
                /* shuffle the numbers */
                let next = head;
                head = lookup.overflow.len() as i32;
                backbone_cell.query_offsets[COMPRESSED_OVERFLOW_HEAD] = head;

                /* fetch next vacant cell */
                let new_cell = s_compressed_list_get_new_cell(lookup) as usize;
                lookup.overflow[new_cell].next = next;
            }

            /* head always is a cell with free space */
            lookup.overflow[head as usize].query_offsets[cell_index as usize] = query_offset;
        }
    }
}

/// Add a single query offset to the compressed lookup table.
/// The index is computed using the letters in w[], which is
/// assumed to already be converted to the compressed alphabet
/// @param lookup Pointer to the lookup table. [in][out]
/// @param w Word to add [in]
/// @param query_offset The offset in the query where the word occurs [in]
pub fn s_compressed_lookup_add_encoded(
    lookup: &mut BlastCompressedAaLookupTable,
    w: &[u8],
    query_offset: i32,
) {
    let index: i32;

    static w7p1: [i32; 10] = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90];
    static w7p2: [i32; 10] = [0, 100, 200, 300, 400, 500, 600, 700, 800, 900];
    static w7p3: [i32; 10] = [0, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000];
    static w7p4: [i32; 10] = [0, 10000, 20000, 30000, 40000, 50000, 60000, 70000, 80000, 90000];
    static w7p5: [i32; 10] = [0, 100000, 200000, 300000, 400000, 500000, 600000, 700000, 800000, 900000];
    static w7p6: [i32; 10] =
        [0, 1000000, 2000000, 3000000, 4000000, 5000000, 6000000, 7000000, 8000000, 9000000];

    static w6p1: [i32; 15] = [0, 15, 30, 45, 60, 75, 90, 105, 120, 135, 150, 165, 180, 195, 210];
    static w6p2: [i32; 15] =
        [0, 225, 450, 675, 900, 1125, 1350, 1575, 1800, 2025, 2250, 2475, 2700, 2925, 3150];
    static w6p3: [i32; 15] =
        [0, 3375, 6750, 10125, 13500, 16875, 20250, 23625, 27000, 30375, 33750, 37125, 40500, 43875, 47250];
    static w6p4: [i32; 15] = [
        0, 50625, 101250, 151875, 202500, 253125, 303750, 354375, 405000, 455625, 506250, 556875, 607500,
        658125, 708750,
    ];
    static w6p5: [i32; 15] = [
        0, 759375, 1518750, 2278125, 3037500, 3796875, 4556250, 5315625, 6075000, 6834375, 7593750, 8353125,
        9112500, 9871875, 10631250,
    ];

    match lookup.word_length {
        5 => {
            index = w[0] as i32
                + w6p1[w[1] as usize]
                + w6p2[w[2] as usize]
                + w6p3[w[3] as usize]
                + w6p4[w[4] as usize];
        }
        6 => {
            index = w[0] as i32
                + w6p1[w[1] as usize]
                + w6p2[w[2] as usize]
                + w6p3[w[3] as usize]
                + w6p4[w[4] as usize]
                + w6p5[w[5] as usize];
        }
        7 => {
            index = w[0] as i32
                + w7p1[w[1] as usize]
                + w7p2[w[2] as usize]
                + w7p3[w[3] as usize]
                + w7p4[w[4] as usize]
                + w7p5[w[5] as usize]
                + w7p6[w[6] as usize];
        }
        _ => {
            index = 0;
        }
    }

    s_compressed_lookup_add_word_hit(lookup, index, query_offset);
}

/// Add a single query offset to the compressed lookup table.
/// The index is computed using the letters in w[], which is
/// assumed to be in the standard alphabet (i.e. not compressed)
/// @param lookup Pointer to the lookup table. [in][out]
/// @param w word to add [in]
/// @param query_offset the offset in the query where the word occurs [in]
pub fn s_compressed_lookup_add_unencoded(
    lookup: &mut BlastCompressedAaLookupTable,
    w: &[u8],
    query_offset: i32,
) {
    let mut skip: i32 = 0;
    let index: i32 = s_compute_compressed_index(
        lookup.word_length,
        w,
        lookup.compressed_alphabet_size,
        &mut skip,
        lookup,
    );
    if skip == 0 {
        s_compressed_lookup_add_word_hit(lookup, index, query_offset);
    }
}

/// Structure containing information needed for adding neighboring words
/// (specific to compressed lookup table)
pub struct CompressedNeighborInfo<'a> {
    /// Lookup table
    pub lookup: &'a mut BlastCompressedAaLookupTable,
    /// the word whose neighbors we are computing
    pub query_word: &'a [u8],
    /// the computed neighboring word
    pub subject_word: [u8; 32], /* larger than any possible wordsize */
    /// for use with compressed alphabet
    pub compressed_alphabet_size: i32,
    /// number of residues in a word
    pub wordsize: i32,
    /// the substitution matrix
    pub matrix: &'a [ScoreRow],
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
#[derive(Clone, Copy, Default)]
pub struct LetterAndScoreDifferencePair {
    /// score difference from row maximum
    pub diff: i32,
    /// given protein letter
    pub letter: u8,
}

/// callback for the "sort"
pub fn score_difference_sort(a: &LetterAndScoreDifferencePair, b: &LetterAndScoreDifferencePair) -> i32 {
    a.diff - b.diff
}

/// Prepare "score sorted" version of the substitution matrix"
/// @param info Pointer to the NeighborInfo structure.
pub fn s_load_sorted_matrix(info: &mut CompressedNeighborInfo) {
    let mut sort_table: [LetterAndScoreDifferencePair; BLASTAA_SIZE as usize] =
        [LetterAndScoreDifferencePair::default(); BLASTAA_SIZE as usize];
    let mut i: i32;
    let mut long_char: i32;
    let mut short_char: i32;

    long_char = 0;
    while long_char < BLASTAA_SIZE {
        short_char = 0;
        while short_char < info.compressed_alphabet_size {
            sort_table[short_char as usize].diff = info.row_max[long_char as usize]
                - info.matrix[long_char as usize][short_char as usize];
            sort_table[short_char as usize].letter = short_char as u8;
            short_char += 1;
        }

        qsort_slice(&mut sort_table[..(*info).compressed_alphabet_size as usize], score_difference_sort);

        i = 0;
        while i < info.compressed_alphabet_size {
            let letter: u8 = sort_table[i as usize].letter;

            info.matrix_sorted[long_char as usize][i as usize] =
                info.matrix[long_char as usize][letter as usize];
            info.matrix_sorted_char[long_char as usize][i as usize] = letter;
            i += 1;
        }
        long_char += 1;
    }
}

/// Very similar to s_AddWordHitsCore
/// @param info Pointer to the NeighborInfo structure.
/// @param score The partial sum of the score.
/// @param current_pos The current offset.
pub fn s_compressed_add_word_hits_core(
    info: &mut CompressedNeighborInfo,
    mut score: i32,
    current_pos: i32,
) {
    let mut i: usize;
    let curr_query_char: usize = info.query_word[current_pos as usize] as usize;
    let alphabet_size: usize = info.compressed_alphabet_size as usize;

    /* remove the maximum score of letters that align with the query letter
    at position 'current_pos'. Later code will align the entire alphabet
    with this letter, and compute the exact score each time. Also point to
    the row of the score matrix corresponding to the query letter at
    current_pos */
    score -= info.row_max[curr_query_char];

    if current_pos == info.wordsize - 1 {
        /* The recursion has bottomed out, and we can produce complete
        subject words. Pass (a portion of) the alphabet through the
        last position in the subject word, then saving the query offset
        in the lookup table position corresponding to subject word i */
        let row_sorted = &info.matrix_sorted[curr_query_char][..alphabet_size];
        let char_sorted = &info.matrix_sorted_char[curr_query_char][..alphabet_size];

        for (&x, &letter) in row_sorted.iter().zip(char_sorted) {
            if score + x < info.threshold {
                break;
            }
            info.subject_word[current_pos as usize] = letter;
            s_compressed_lookup_add_encoded(info.lookup, &info.subject_word, info.query_offset);
        }
        return;
    }

    /* Otherwise, pass (a portion of) the alphabet through position
    current_pos of the subject word, and recurse on all words that
    could possibly exceed the threshold later */
    i = 0;
    while i < alphabet_size && score + info.matrix_sorted[curr_query_char][i] >= info.threshold {
        info.subject_word[current_pos as usize] = info.matrix_sorted_char[curr_query_char][i];
        s_compressed_add_word_hits_core(info, score + info.matrix_sorted[curr_query_char][i], current_pos + 1);
        i += 1;
    }
}

/// Add neighboring words to the lookup table (compressed alphabet).
/// @param info Pointer to the NeighborInfo structure.
/// @param query Pointer to the query sequence.
/// @param query_offset offset where the word occurs in the query
pub fn s_compressed_add_word_hits<'a>(
    info: &mut CompressedNeighborInfo<'a>,
    query: &'a [u8],
    query_offset: i32,
) {
    let w: &'a [u8] = &query[query_offset as usize..];
    let mut score: i32;
    let mut i: i32;
    let lookup = &mut *info.lookup;

    /* Compute the self-score of the query word */
    score = 0;
    i = 0;
    while i < lookup.word_length {
        let c: i32 = lookup.compress_table.as_deref().unwrap_or_default()[w[i as usize] as usize] as i32;

        if c >= lookup.compressed_alphabet_size {
            /* "non-20 aa": skip it*/
            return;
        }

        score += info.matrix[w[i as usize] as usize][c as usize];
        i += 1;
    }

    /* If the self-score is above the threshold, then the neighboring
    computation will automatically add the word to the lookup table.
    Otherwise, either the score is too low or neighboring is not done at
    all, so that all of these exact matches must be explicitly added to
    the lookup table */
    if lookup.threshold == 0 || score < lookup.threshold {
        s_compressed_lookup_add_unencoded(lookup, w, query_offset);
    } else {
    }

    /* check if neighboring words need to be found */
    if lookup.threshold == 0 {
        return;
    }

    /* Set up the structure of information to be used during the recursion */
    info.query_word = w;
    info.subject_word = [0; 32];
    info.query_offset = query_offset;

    /* compute the largest possible score that any neighboring word can have;
    this maximum will gradually be replaced by exact scores as subject
    words are built up */
    score = info.row_max[w[0] as usize];
    i = 1;
    while i < lookup.word_length {
        score += info.row_max[w[i as usize] as usize];
        i += 1;
    }

    s_compressed_add_word_hits_core(info, score, 0);
}

/// Index a query sequence; i.e. fill a lookup table with the offsets
/// of query words
///
/// @param lookup The lookup table [in/modified]
/// @param compressed_matrix The substitution matrix [in]
/// @param query The query sequence [in]
/// @param location List of ranges of query offsets to examine
///                 for indexing [in]
pub fn s_compressed_add_neighboring_words(
    lookup: &mut BlastCompressedAaLookupTable,
    compressed_matrix: &[ScoreRow],
    query: &BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
) {
    let mut i: i32;
    let mut j: i32;
    let mut row_max = [0i32; BLASTAA_SIZE as usize];
    let mut loc: Option<&BlastSeqLoc>;
    let mut offset: i32;

    debug_assert!(lookup.alphabet_size <= BLASTAA_SIZE);

    /* Determine the maximum possible score for each
    row of the score matrix */
    i = 0;
    while i < lookup.alphabet_size {
        row_max[i as usize] = compressed_matrix[i as usize][0];
        j = 1;
        while j < lookup.compressed_alphabet_size {
            row_max[i as usize] =
                MAX(row_max[i as usize], compressed_matrix[i as usize][j as usize]);
            j += 1;
        }
        i += 1;
    }

    /* Set up the structure of information to be used during the recursion */
    let mut info = CompressedNeighborInfo {
        compressed_alphabet_size: lookup.compressed_alphabet_size,
        wordsize: lookup.word_length,
        matrix: compressed_matrix,
        threshold: lookup.threshold,
        row_max,
        query_word: &[],
        subject_word: [0; _],
        query_offset: 0,
        matrix_sorted: [[0; _]; _],
        matrix_sorted_char: [[0; _]; _],
        lookup,
    };

    s_load_sorted_matrix(&mut info);

    /* Walk through the query and index all the words */
    loc = location;
    while let Some(here) = loc {
        let from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right - info.wordsize + 1;

        offset = from;
        while offset <= to {
            s_compressed_add_word_hits(&mut info, &query.sequence, offset);
            offset += 1;
        }
        loc = here.next.as_deref();
    }
}

/// Complete the construction of a compressed protein lookup table
/// @param lookup The lookup table [in][out]
/// @return Always 0
pub fn s_compressed_lookup_finalize(lookup: &mut BlastCompressedAaLookupTable) -> i32 {
    let mut i: i32;
    let mut longest_chain: i32 = 0;
    let mut count: i32;
    let mut pv_array_bts: i32;
    let k_target_pv_bytes: i32 = 262144;

    /* count the number of nonempty cells in the backbone */
    let backbone = lookup.backbone.as_deref().unwrap_or_default();
    count = backbone.iter().filter(|cell| cell.num_used != 0).count() as i32;

    /* fprintf(stderr, "SIZE: %ld %ld\n", (long) count, (long) (0.05 * lookup->backbone_size));
     */
    /* Compress the PV array if it would be large. Compress it
    more if the backbone is sparsely populated. Do not compress
    if the PV array is small enough already or the backbone is
    mostly full */
    pv_array_bts = PV_ARRAY_BTS;
    if (count as f64) <= 0.01 * lookup.backbone_size as f64 {
        pv_array_bts += ilog2((lookup.backbone_size / (8 * k_target_pv_bytes)) as i64);
    }

    let pv = lookup.pv.insert(CArray::new(0, ((lookup.backbone_size >> pv_array_bts) + 1) as usize));
    lookup.pv_array_bts = pv_array_bts;

    /* compute the longest chain size and initialize the PV array */
    i = 0;
    while i < lookup.backbone_size {
        count = backbone[i as usize].num_used;

        if count > 0 {
            /* set the corresponding bit in the pv_array */
            PV_SET(pv, i as i64, pv_array_bts);
            longest_chain = MAX(count, longest_chain);
        }
        i += 1;
    }

    lookup.longest_chain = longest_chain;

    0
}

/// Create a new compressed protein lookup table.
/// @param query The query sequence block (if concatenated sequence, the
///        individual strands/sequences must be separated by a sentinel byte)[in]
/// @param locations The locations to be included in the lookup table,
///        e.g. [0,length-1] for full sequence. NULL means no sequence. [in]
/// @param lut Pointer to the lookup table to be created [out]
/// @param opt Options for lookup table creation [in]
/// @param sbp pointer to score matrix information [in]
/// @return 0 if successful, nonzero on failure
pub fn blast_compressed_aa_lookup_table_new(
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    lut: &mut Option<Box<BlastCompressedAaLookupTable>>,
    opt: &LookupTableOptions,
    sbp: &BlastScoreBlk,
) -> i32 {
    let k_matrix_scale: f64 = 100.0;
    let word_size: i32 = opt.word_size;
    let table_scale: i32;
    let lookup = lut.insert(Box::new(BlastCompressedAaLookupTable::default()));

    debug_assert!(word_size == 5 || word_size == 6 || word_size == 7);

    /* set word size and threshold information. The reciprocals
    below are 2^32 / (compressed alphabet size) */
    lookup.word_length = word_size;
    lookup.threshold = (k_matrix_scale * opt.threshold) as i32;
    lookup.alphabet_size = BLASTAA_SIZE;
    if word_size == 6 || word_size == 5 {
        lookup.compressed_alphabet_size = 15;
        lookup.reciprocal_alphabet_size = 286331154;
    } else {
        lookup.compressed_alphabet_size = 10;
        lookup.reciprocal_alphabet_size = 429496730;
    }

    /* compute a custom score matrix, for use only
    with lookup table creation. The matrix dimensions
    are BLASTAA_SIZE x compressed_alphabet_size, and
    the score entries are scaled up by kMatrixScale */
    let Some(new_alphabet) = s_compressed_alphabet_new(sbp, lookup.compressed_alphabet_size, k_matrix_scale) else {
        return -1;
    };

    /* allocate the backbone and overflow array */
    lookup.backbone_size = pow(lookup.compressed_alphabet_size as f64, word_size as f64) as i32 + 1;
    lookup.backbone = CArray::zeroed(lookup.backbone_size as usize);
    debug_assert!(lookup.backbone.is_some());

    /* copy the mapping from protein to compressed
    representation; also save a scaled version of the
    mapping, for use in the scanning phase */
    table_scale = iexp(lookup.compressed_alphabet_size, word_size - 1);
    lookup.compress_table = Some(CArray::from(&new_alphabet.compress_table[..]));
    let scaled = lookup.scaled_compress_table.insert(Box::new([-1; 256]));
    for (to, &letter) in scaled.iter_mut().zip(&new_alphabet.compress_table[..]) {
        *to = if letter as i32 >= lookup.compressed_alphabet_size { -1 } else { table_scale * letter as i32 };
    }

    /* index the query and finish up */
    s_compressed_add_neighboring_words(lookup, &new_alphabet.matrix.as_ref().unwrap().data, query, locations);
    s_compressed_lookup_finalize(lookup);
    0
}

