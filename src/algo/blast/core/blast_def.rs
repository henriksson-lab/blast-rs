//! Port of `include/algo/blast/core/blast_def.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_dynarray::GenCodeString;
use crate::algo::blast::core::c_array::{CArray, CText, SeqBytes};
use core::ffi::c_void;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};

// ===== include/algo/blast/core/blast_def.h =====

pub const CODON_LENGTH: i32 = 3;

pub const DEFAULT_LONGEST_INTRON: i32 = 122;

pub const COMPRESSION_RATIO: i32 = 4;

pub const NUM_FRAMES: i32 = 6;

pub const NUM_STRANDS: i32 = 2;

pub const GENCODE_STRLEN: i32 = 64;

/// Compare two values, for use in sorting functions.
#[inline(always)]
pub fn BLAST_CMP<T: PartialOrd>(a: T, b: T) -> i32 {
    if a > b { 1 } else if a < b { -1 } else { 0 }
}

/// Structure holding a pair of offsets. Used for storing offsets for the
/// initial seeds. In most programs the offsets are query offset and subject
/// offset of an initial word match. For PHI BLAST, the offsets are start and
/// end of the pattern occurrence in subject, with no query information,
/// because all pattern occurrences in subjects are aligned to all pattern
/// occurrences in query.
///
/// A union in the original. Here it has the first member, and the second is made from the same two numbers.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastOffsetPair {
    /// Query/subject offset pair
    pub qs_offsets: BlastOffsetPair_qs_offsets,
}

impl BlastOffsetPair {
    /// The offsets in query and subject
    #[inline(always)]
    pub fn qs(&self) -> &BlastOffsetPair_qs_offsets {
        &self.qs_offsets
    }

    /// As `qs()`
    #[inline(always)]
    pub fn qs_mut(&mut self) -> &mut BlastOffsetPair_qs_offsets {
        &mut self.qs_offsets
    }

    /// The offsets of a word in query and subject
    #[inline(always)]
    pub fn of(q_off: u32, s_off: u32) -> Self {
        BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off, s_off } }
    }

    /// The offsets of a pattern in the subject, for `phi()`
    #[inline(always)]
    pub fn of_pattern(s_start: u32, s_end: u32) -> Self {
        Self::of(s_start, s_end)
    }

    /// The offsets of a pattern in the subject (PHI BLAST only)
    #[inline(always)]
    pub fn phi(&self) -> BlastOffsetPair_phi_offsets {
        BlastOffsetPair_phi_offsets { s_start: self.qs_offsets.q_off, s_end: self.qs_offsets.s_off }
    }
}

impl Default for BlastOffsetPair {
    fn default() -> Self {
        BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: 0, s_off: 0 } }
    }
}

/// Unnamed struct inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastOffsetPair_qs_offsets {
    /// Query offset
    pub q_off: u32,
    /// Subject offset
    pub s_off: u32,
}
/// Unnamed struct inside the C type.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastOffsetPair_phi_offsets {
    /// Start offset of pattern in subject
    pub s_start: u32,
    /// End offset of pattern in subject
    pub s_end: u32,
}

/// A structure containing two integers, used e.g. for locations for the
/// lookup table.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct SSeqRange {
    /// left endpoint of range (zero based)
    pub left: i32,
    /// right endpoint of range (zero based)
    pub right: i32,
}

/// Determine if two ranges intersect
/// @param a first range to compare [in]
/// @param b second range to compare [in]
/// @return TRUE if they intersect, otherwise FALSE
#[inline]
pub extern "C-unwind" fn s_seq_range_intersects_with(a: Option<&SSeqRange>, b: Option<&SSeqRange>) -> Boolean {
    let (Some(a), Some(b)) = (a, b) else {
        return FALSE;
    };

    if b.right < a.left || b.left > a.right {
        return FALSE;
    }

    TRUE
}

/// Used to hold a set of positions, mostly used for filtering.
/// oid holds the index of the query sequence.
#[repr(C)]
pub struct BlastSeqLoc {
    /// next in linked list
    pub next: Option<Box<BlastSeqLoc>>,
    /// location data on the sequence.
    pub ssr: Box<SSeqRange>,
}

impl BlastSeqLoc {
    pub fn new(left: i32, right: i32) -> Box<Self> {
        Box::new(BlastSeqLoc { next: None, ssr: Box::new(SSeqRange { left, right }) })
    }
}

/// One after the other, as a list can be long
impl Drop for BlastSeqLoc {
    fn drop(&mut self) {
        let mut rest = self.next.take();
        while let Some(mut loc) = rest {
            rest = loc.next.take();
        }
    }
}

/// The ranges of a list
pub fn ranges(list: Option<&BlastSeqLoc>) -> impl Iterator<Item = &SSeqRange> {
    core::iter::successors(list, |loc| loc.next.as_deref()).map(|loc| &*loc.ssr)
}

/// The same for changes
pub fn ranges_mut(mut list: Option<&mut BlastSeqLoc>) -> impl Iterator<Item = &mut SSeqRange> {
    core::iter::from_fn(move || {
        let loc = list.take()?;
        list = loc.next.as_deref_mut();
        Some(&mut *loc.ssr)
    })
}

/// Where the next element of a list goes
pub fn end_of(mut list: &mut Option<Box<BlastSeqLoc>>) -> &mut Option<Box<BlastSeqLoc>> {
    while list.is_some() {
        list = &mut list.as_mut().unwrap().next;
    }
    list
}

/// Structure for keeping the query masking information
#[repr(C)]
pub struct BlastMaskLoc {
    /// Total size of the BlastSeqLoc array below. This is always the number
    /// of queries times the number of contexts. Note that in the case of
    /// translated query searches, these locations must be provided in protein
    /// coordinates to BLAST_MainSetUp.
    /// @sa BLAST_GetNumberOfContexts
    /// @sa BlastMaskLocDNAToProtein
    pub total_size: i32,
    /// Array of masked locations.
    /// Every query is allocated the number of contexts associated with the
    /// program. In the case of nucleotide searches, the strand(s) to search
    /// dictatate which elements of the array for a given query are filled. For
    /// translated searches, this should also be the same (by design) but the
    /// C toolkit API does NOT implement this, it rather fills all elements
    /// for all queries with masked locations in protein coordinates (if any).
    /// The C++ API does follow the convention which populates each element, only
    /// if so dictated by the strand(s) to search for each query.
    /// @sa BLAST_GetNumberOfContexts
    pub seqloc_array: Option<CArray<Option<Box<BlastSeqLoc>>>>,
}

impl BlastMaskLoc {
    /// The masks of each context
    pub fn locs(&self) -> &[Option<Box<BlastSeqLoc>>] {
        self.seqloc_array.as_deref().unwrap_or_default()
    }

    /// The same for changes
    pub fn locs_mut(&mut self) -> &mut [Option<Box<BlastSeqLoc>>] {
        self.seqloc_array.as_deref_mut().unwrap_or_default()
    }
}

/// Define the possible subject masking types
pub type ESubjectMaskingType = u32;
pub const eNoSubjMasking: ESubjectMaskingType = 0;
pub const eSoftSubjMasking: ESubjectMaskingType = eNoSubjMasking + 1;
pub const eHardSubjMasking: ESubjectMaskingType = eSoftSubjMasking + 1;

/// Structure to hold a sequence. In the original a flag for each array says if it's the structure's own
#[derive(Default)]
pub struct BLAST_SequenceBlk {
    /// Sequence used for search (could be translation), up to the end of its memory.
    pub sequence: SeqBytes,
    /// Start of sequence, usually one byte before
    /// sequence as that byte is a NULL sentinel byte.
    pub sequence_start: SeqBytes,
    /// Length of sequence.
    pub length: i32,
    /// Frame of the query, needed for translated searches
    pub frame: i16,
    /// Strand of the subject sequence for translated searches.
    /// Uses the same values as ENa_strand.
    pub subject_strand: i16,
    /// The ordinal id of the current sequence
    pub oid: i32,
    /// Query sequence without masking, if that is another one. See `nomask()`
    pub unmasked: Option<SeqBytes>,
    /// Mixed-frame protein representation of a
    /// nucleotide sequence for out-of-frame alignment
    pub oof_sequence: SeqBytes,
    /// 4-to-1 compressed version of sequence, which begins with 3 bytes more: the original has a pointer to what follows them too
    pub compressed_nuc_seq_start: SeqBytes,
    /// Locations to be masked from operations on
    /// this sequence: lookup table for query;
    /// scanning for subject.
    pub lcase_mask: Option<Box<BlastMaskLoc>>,
    /// Used for indexing only: the chunk number within the
    /// subject sequence.
    pub chunk: i32,
    /// for nucleotide subject sequences (tblast[nx]),
    /// the genetic code used to create a translated
    /// protein sequence (None if not applicable).
    /// @sa gencode_singleton.h
    pub gen_code_string: Option<GenCodeString>,
    /// Data member needed for masking subjects from a BLAST database:
    /// ranges of the sequence to search
    pub seq_ranges: Vec<SSeqRange>,
    /// type of subject masking
    pub mask_type: ESubjectMaskingType,
    /// Bases offset in first byte for SRA seq
    pub bases_offset: u8,
}

/// Information about a single pattern occurence in the query.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct SPHIPatternInfo {
    /// Starting offset of this pattern occurrence.
    pub offset: i32,
    /// Length of this pattern occurrence.
    pub length: i32,
}

/// In PHI BLAST, structure containing information about all pattern
/// occurrences in query.
#[repr(C)]
#[derive(Clone)]
pub struct SPHIQueryInfo {
    /// Number of pattern occurrences in query.
    pub num_patterns: i32,
    /// Array of pattern occurrence information
    /// structures.
    pub occurrences: CArray<SPHIPatternInfo>,
    /// Allocated size of the occurrences array.
    pub allocated_size: i32,
    /// Estimated probability of the pattern
    pub probability: f64,
    /// Pattern used, saved here for formatting purposes.
    pub pattern: Option<CText>,
}

/// Information about target translations.
pub struct SBlastTargetTranslation {
    /// Program being run.
    pub program_number: EBlastProgramType,
    /// Genetic code string for translation.
    pub gen_code_string: GenCodeString,
    /// two dimensional array for translations.
    pub translations: CArray<Option<CArray<u8>>>,
    /// specifies that nucleotide sequence is too long to translated.
    pub partial: Boolean,
    /// how many frames, one dimension of translation_buffer.
    pub num_frames: i32,
    /// start and stop of translated sequences.
    pub range: Option<CArray<i32>>,
    /// The sequence to translate.
    pub sequence: SeqBytes,
    /// Its length.
    pub subject_length: i32,
}

/// Enumeration for the stages in the BLAST search
pub type EBlastStage = u32;
/// None specified
pub const eNone: EBlastStage = 0x0;
/// Preliminary stage
pub const ePrelimSearch: EBlastStage = 0x1 << 0;
/// Traceback stage
pub const eTracebackSearch: EBlastStage = 0x1 << 1;
/// Both preliminary and traceback stages
pub const eBoth: EBlastStage = ePrelimSearch | eTracebackSearch;

/// Progress monitoring structure. This is updated by the engine to provided to
/// the user as an argument to the user-supplied callback function
/// (TInterruptFnPtr). This function then can assess whether the search
/// should proceed or exit prematurely.
/// @sa TInterruptFnPtr
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SBlastProgress {
    /// Stage of the BLAST search currently in
    /// progress
    pub stage: EBlastStage,
    /// Pointer to user-provided data
    pub user_data: *mut c_void,
}

// SAFETY: the library never looks at the user's data. Who gives a callback to a search with threads made it for all of them, as in the
// original
unsafe impl Send for SBlastProgress {}
unsafe impl Sync for SBlastProgress {}

/// Prototype for function pointer to determine whether the BLAST search
/// should proceed or be interrupted. If this function returns true, all
/// processing must stop and the search must discard all interim results
/// @note In order to avoid undue overhead, this function should not perform any
/// time consuming operations and should always return (i.e.: it should never
/// block)
pub type TInterruptFnPtr = Option<extern "C-unwind" fn(Option<&mut SBlastProgress>) -> Boolean>;
