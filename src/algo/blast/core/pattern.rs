//! Port of `include/algo/blast/core/pattern.h` and `src/algo/blast/core/pattern.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;

// ===== include/algo/blast/core/pattern.h =====

/// Default size for buffers
pub const PHI_BUF_SIZE: i32 = 100;

/// Size of ASCII alphabet
pub const PHI_ASCII_SIZE: i32 = 256;

/// Number of bits packed in a word
pub const PHI_BITS_PACKED_PER_WORD: i32 = 30;

/// Maximal word size
pub const PHI_MAX_WORD_SIZE: i32 = 11;

/// Threshold pattern length.
pub const PHI_MAX_PATTERN_LENGTH: i32 = PHI_BITS_PACKED_PER_WORD * PHI_MAX_WORD_SIZE;

/// Maximal number of words in pattern
pub const PHI_MAX_WORDS_IN_PATTERN: i32 = 100;

/// Maximal size of an array of pattern hits.
/// @todo FIXME This limit can be avoided by using
/// dynamically allocated arrays!
pub const PHI_MAX_HIT: i32 = 20000;

/// Options for running the pattern search.
pub type EPatternProgram = u32;
/// Use only those query occurrences that are specified in the input
/// pattern file. @todo Not implemented.
pub const eSeed: EPatternProgram = 1;
/// Only find pattern occurrences in database, but do not perform
/// alignments. @todo Not implemented.
pub const ePattern: EPatternProgram = eSeed + 1;
/// Search a BLAST database using pattern occurrences as seeds
pub const ePatSeed: EPatternProgram = ePattern + 1;
/// Only find pattern occurrences in query, but do not search the
/// database. @todo Not implemented.
pub const ePatMatch: EPatternProgram = ePatSeed + 1;

/// Type of pattern: fits in single word, several words, or is very long.
pub type EPatternType = u32;
/// Does pattern consist of a single word?
pub const eOneWord: EPatternType = 0;
/// Does pattern consist of a multiple words?
pub const eMultiWord: EPatternType = eOneWord + 1;
/// Is pattern too long for a simple multi-word processing?
pub const eVeryLong: EPatternType = eMultiWord + 1;

/// Structure containing auxiliary items needed for a DNA search with a pattern
/// that fits in a single word.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SDNAShortPatternItems {
    /// Prefix position array for DNA patterns
    pub dn_awhich_prefix_pos_ptr: *mut u32,
    /// Suffix position array for DNA patterns
    pub dn_awhich_suffix_pos_ptr: *mut u32,
    /// Where prefix of DNA 4-mer matches pattern
    pub dn_awhich_prefix_positions: [u32; PHI_ASCII_SIZE as usize],
    /// Where suffix of DNA 4-mer matches pattern
    pub dn_awhich_suffix_positions: [u32; PHI_ASCII_SIZE as usize],
}

/// Auxiliary items needed for a PHI BLAST search with a pattern that fits in a
/// single word.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SShortPatternItems {
    /// Bit mask representation of input pattern
    /// for patterns that fit in a word
    pub match_mask: i32,
    /// Array of positions where pattern lettern should
    /// match, for a single word of the pattern.
    pub which_position_ptr: *mut i32,
    /// Additional items for a DNA search.
    pub dna_items: *mut SDNAShortPatternItems,
}

/// Auxiliary items needed for a PHI BLAST search with pattern that contains
/// pieces longer than a word.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SExtraLongPatternItems {
    /// When pattern has more than 7 words, keep track of how many places of
    /// pattern in each word of the representation;
    pub num_places_in_word: [i32; PHI_MAX_WORDS_IN_PATTERN as usize],
    /// Spaces until next word due to wildcard
    pub spacing: [i32; PHI_MAX_WORDS_IN_PATTERN as usize],
    /// Number of places in pattern representation
    /// as computed in input_pattern
    pub highest_place: i32,
    /// Which word in an extra long pattern
    /// has the lowest probability of a match
    pub which_most_specific: i32,
}

/// Auxiliary items needed for a DNA pattern search with pattern containing
/// multiple words.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SDNALongPatternItems {
    /// Where prefix of DNA 4-mer matches pattern, for multiple-word patterns
    pub dn_aprefix_sll: [[u32; PHI_ASCII_SIZE as usize]; PHI_MAX_WORDS_IN_PATTERN as usize],
    /// Where suffix of DNA 4-mer matches pattern, for multiple-word patterns
    pub dn_asuffix_sll: [[u32; PHI_ASCII_SIZE as usize]; PHI_MAX_WORDS_IN_PATTERN as usize],
}

/// Auxiliary items needed for a PHI BLAST search with pattern containing
/// multiple words.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SLongPatternItems {
    /// Number of words need to hold bit representation
    /// of pattern
    pub num_words: i32,
    /// Bit mask representation of input pattern
    /// for long patterns
    pub match_mask_l: [i32; PHI_BUF_SIZE as usize],
    /// Which positions can a character occur in for long patterns
    pub bit_pattern_by_letter: [[i32; PHI_MAX_WORD_SIZE as usize]; PHI_ASCII_SIZE as usize],
    /// For each letter in the alphabet and each word in the masked
    /// pattern representation, holds a bit pattern saying for which
    /// positions the letter will match. Similar to whichPositionsByCharacter
    /// for many-word patterns.
    pub sll: [[i32; PHI_ASCII_SIZE as usize]; PHI_MAX_WORDS_IN_PATTERN as usize],
    /// Masked input pattern
    pub input_pattern_masked: [i32; PHI_MAX_PATTERN_LENGTH as usize],
    /// Additional items necessary for a DNA
    /// pattern.
    pub dna_items: *mut SDNALongPatternItems,
    /// Additional items necessary if
    /// pattern contains pieces longer
    /// than a word.
    pub extra_long_items: *mut SExtraLongPatternItems,
}

/// Structure containing all auxiliary information needed in a pattern
/// search.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SPHIPatternSearchBlk {
    /// Indicates if the whole pattern fits in 1 word, each of several parts of
    /// the pattern fit in a word, or some parts of the pattern are too long to
    /// fit in a word.
    pub flag_pattern_length: EPatternType,
    /// Probability of this letter combination
    pub pattern_probability: f64,
    /// Minimum length of string to match this
    /// pattern
    pub min_pattern_match_length: i32,
    /// Items necessary when pattern fits
    /// in one word.
    pub one_word_items: *mut SShortPatternItems,
    /// Additional items, when pattern
    /// requires multiple words.
    pub multi_word_items: *mut SLongPatternItems,
    /// Number of patterns actually found during the
    /// database search.
    pub num_patterns_db: i32,
    /// Pattern used, saved here for error reporting.
    pub pattern: *mut c_char,
}
