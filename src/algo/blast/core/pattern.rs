//! Port of `include/algo/blast/core/pattern.h` and `src/algo/blast/core/pattern.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{CStr, c_char};
use core::ptr::null_mut;
use libc::{calloc, realloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc, SPHIPatternInfo, SPHIQueryInfo, sfree};
use crate::algo::blast::core::blast_program::{EBlastProgramType, eBlastTypePhiBlastn, eBlastTypePhiBlastp};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, blast_query_info_get_query_length};
use crate::algo::blast::core::ncbi_std::{Boolean, INT4_MAX, MIN, blast_mem_dup};
use ncbi_toolkit::c_compat::post_inc;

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

pub unsafe extern "C-unwind" fn _phi_get_right_one_bits(
    s: i32,
    mask: i32,
    right_one: *mut i32,
    right_mask_only: *mut i32,
) {
    let k_checking_matches: i32 = s & mask; /*look for 1 bits in same position*/
    let mut right_index: i32; /*loop index looking for 1 in kCheckingMatches*/
    let mut left_index: i32; /*rightmost bit that is 1 in the mask only*/

    left_index = -1;

    right_index = 0;
    while right_index < PHI_BITS_PACKED_PER_WORD {
        if (k_checking_matches >> right_index) % 2 == 1 {
            break;
        }
        if (mask >> right_index) % 2 == 1 {
            left_index = right_index;
        }
        right_index += 1;
    }
    /* If there was no break from the loop, s and mask have no 1 bits in same
    position, so rightOne should be 0. */
    if right_index == PHI_BITS_PACKED_PER_WORD {
        right_index = 0;
    }

    *right_one = right_index;
    *right_mask_only = left_index;
}

/// Looks for 1 bits in the same position of s and mask
/// Let R be the rightmost position where s and mask both have a 1.
/// Let L < R be the rightmost position where mask has a 1, if any,
/// or -1 otherwise.
/// @param s Some number [in]
/// @param mask Mask [in]
/// @return (R - L).
pub unsafe extern "C-unwind" fn s_len_of(s: i32, mask: i32) -> i32 {
    let mut right_one: i32 = 0; /*loop index looking for 1 in kCheckingMatches*/
    let mut right_mask_only: i32 = 0; /*rightmost bit that is 1 in the mask only*/

    _phi_get_right_one_bits(s, mask, &raw mut right_one, &raw mut right_mask_only);

    right_one - right_mask_only
}

pub unsafe extern "C-unwind" fn _phi_blast_find_hits_short(
    hit_array: *mut i32,
    seq: *const u8,
    len1: i32,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    let mut i: i32; /*loop index on sequence*/
    /*indicates where pattern aligns
    with seq; e.g., if value is 9 = 0101 then
    last 3 chars of seq match first 3 positions in pattern
    and last 1 char of seq matches 1 position of pattern*/
    let mut prefix_matched_bit_pattern: i32 = 0;
    let mut num_matches: i32 = 0; /*number of matches found*/
    /*mask of input pattern positions after which
    a match can be declared*/
    let mask: i32;
    let mask_shift_plus1: i32; /*mask shifted left 1 plus 1 */
    let pattern_items: *const SShortPatternItems = (*pattern_blk).one_word_items;

    mask = (*pattern_items).match_mask;
    mask_shift_plus1 = (mask << 1) + 1;
    i = 0;
    while i < len1 {
        /*shift the positions matched by 1 and try to match up against
        the next character, also allow next character to match the
        first position*/
        prefix_matched_bit_pattern = (prefix_matched_bit_pattern << 1 | mask_shift_plus1)
            & *(*pattern_items).which_position_ptr.add(*seq.offset(i as isize) as usize);
        if prefix_matched_bit_pattern & mask != 0 {
            /*first part of pair is index of place in seq where match
            ends; second part is where match starts*/
            *hit_array.offset(post_inc!(num_matches) as isize) = i;
            *hit_array.offset(post_inc!(num_matches) as isize) =
                i - s_len_of(prefix_matched_bit_pattern, mask) + 1;
            if num_matches == PHI_MAX_HIT {
                /* @todo FIXME: Pass back an error message saying that
                numMatches matches are saved, others discarded. */
                break;
            }
        }
        i += 1;
    }
    num_matches
}

/// Find hits when sequence is DNA and pattern is short returns twice the number
/// of hits.
/// @param hitArray Array of hits to pass back [out]
/// @param seq The input sequence [in]
/// @param pos Starting position [in]
/// @param len Length of sequence seq [in]
/// @param pattern_blk Carries variables that keep track of search
///                      parameters. [in]
/// @return Number of hits found.
pub unsafe extern "C-unwind" fn s_find_hits_short_dna(
    hit_array: *mut i32,
    mut seq: *const u8,
    mut pos: i32,
    len: i32,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    /*indicates where pattern aligns
    with sequence*/
    let mut prefix_matched_bit_pattern: u32;
    let mut tmp: u32; /*intermediate result of masked comparisons*/
    let mut i: i32; /*index on seq*/
    let end: i32; /*count of number of 4-mer iterations needed*/
    let remain: i32; /*0,1,2,3 DNA letters left over*/
    let mut j: i32; /*index on suffixRemnant*/
    let mut twice_num_hits: i32 = 0; /*twice the number of hits*/
    let pattern_items: *const SShortPatternItems = (*pattern_blk).one_word_items;
    let k_match_mask: i32 = (*pattern_items).match_mask;
    /* Mask to match agaist */
    let k_mask2: u32 = (k_match_mask * PHI_BITS_PACKED_PER_WORD + 15) as u32;
    let k_mask_shift_plus1: i32 = (k_match_mask << 1) + 1; /* kMask2 shifted plus 1*/

    if pos != 0 {
        pos = 4 - pos;
        prefix_matched_bit_pattern = (k_match_mask * ((1i32 << pos + 1) - 1) * 2 + (1i32 << pos + 1) - 1)
            as u32
            & *(*(*pattern_items).dna_items).dn_awhich_suffix_pos_ptr.add(*seq.add(0) as usize);
        seq = seq.add(1);
        end = (len - pos) / 4;
        remain = (len - pos) % 4;
    } else {
        prefix_matched_bit_pattern = k_mask_shift_plus1 as u32;
        end = len / 4;
        remain = len % 4;
    }
    i = 0;
    while i < end {
        tmp = prefix_matched_bit_pattern
            & *(*(*pattern_items).dna_items).dn_awhich_prefix_pos_ptr.add(*seq.offset(i as isize) as usize);
        if tmp != 0 {
            j = 0;
            while j < 4 {
                if tmp & k_match_mask as u32 != 0 {
                    *hit_array.offset(post_inc!(twice_num_hits) as isize) = i * 4 + j + pos;
                    *hit_array.offset(post_inc!(twice_num_hits) as isize) =
                        i * 4 + j + pos - s_len_of((tmp & k_match_mask as u32) as i32, k_match_mask) + 1;
                }
                tmp = tmp << 1;
                j += 1;
            }
        }
        prefix_matched_bit_pattern = (prefix_matched_bit_pattern << 4 | k_mask2)
            & *(*(*pattern_items).dna_items).dn_awhich_suffix_pos_ptr.add(*seq.offset(i as isize) as usize);
        i += 1;
    }
    /* In the last byte check bits only up to 'remain' */
    tmp = prefix_matched_bit_pattern
        & *(*(*pattern_items).dna_items).dn_awhich_prefix_pos_ptr.add(*seq.offset(i as isize) as usize);
    if tmp != 0 {
        j = 0;
        while j < remain {
            if tmp & k_match_mask as u32 != 0 {
                *hit_array.offset(post_inc!(twice_num_hits) as isize) = i * 4 + j + pos;
                *hit_array.offset(post_inc!(twice_num_hits) as isize) =
                    i * 4 + j + pos - s_len_of((tmp & k_match_mask as u32) as i32, k_match_mask) + 1;
            }
            tmp = tmp << 1;
            j += 1;
        }
    }
    twice_num_hits
}

/// Top level routine to find hits when pattern has a short description.
/// @param hitArray Array of hits to pass back [out]
/// @param seq Input sequence [in]
/// @param start Position to start at in seq [in]
/// @param len Length of seq [in]
/// @param is_dna 1 if and only if seq is a DNA sequence [in]
/// @param pattern_blk Carries variables that keep track of search
///                      parameters. [in]
/// @return Number of matches found.
pub unsafe extern "C-unwind" fn s_find_hits_short_head(
    hit_array: *mut i32,
    seq: *const u8,
    start: i32,
    len: i32,
    is_dna: u8,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    if is_dna != 0 {
        return s_find_hits_short_dna(
            hit_array,
            seq.offset((start / 4) as isize),
            start % 4,
            len,
            pattern_blk,
        );
    }
    _phi_blast_find_hits_short(hit_array, seq.offset(start as isize), len, pattern_blk)
}

pub unsafe extern "C-unwind" fn _phi_pattern_words_left_shift(a: *mut i32, mut b: u8, num_words: i32) {
    let mut x: i32;
    let mut i: i32; /*index on words*/
    /* Overflow threshold */
    let k_overflow_threshold: i32 = 1i32 << PHI_BITS_PACKED_PER_WORD;

    i = 0;
    while i < num_words {
        x = (*a.offset(i as isize) << 1) + b as i32;
        if x >= k_overflow_threshold {
            *a.offset(i as isize) = x - k_overflow_threshold;
            b = 1;
        } else {
            *a.offset(i as isize) = x;
            b = 0;
        }
        i += 1;
    }
}

pub unsafe extern "C-unwind" fn _phi_pattern_words_bitwise_or(a: *mut i32, b: *mut i32, num_words: i32) {
    let mut i: i32; /*index over words*/
    i = 0;
    while i < num_words {
        *a.offset(i as isize) = *a.offset(i as isize) | *b.offset(i as isize);
        i += 1;
    }
}

pub unsafe extern "C-unwind" fn _phi_pattern_words_bitwise_and(
    result: *mut i32,
    a: *mut i32,
    b: *mut i32,
    num_words: i32,
) -> i32 {
    let mut i: i32; /*index over words*/
    let mut return_value: i32 = 0;

    i = 0;
    while i < num_words {
        *result.offset(i as isize) = *a.offset(i as isize) & *b.offset(i as isize);
        if *result.offset(i as isize) != 0 {
            return_value = 1;
        }
        i += 1;
    }
    return_value
}

/// Returns the difference between the offset F of a first 1-bit in a word
/// sequence and the first offset G < F of a 1-bit in the pattern mask. If
/// such G does not exist, it is set to -1.
/// @param s Input sequence [in]
/// @param mask Array of word masks [in]
/// @param numWords Number of words in s. [in]
/// @return F - G, see explanation above.
pub unsafe extern "C-unwind" fn s_len_of_l(s: *mut i32, mask: *mut i32, num_words: i32) -> i32 {
    let mut bit_index: i32; /*loop index over bits in a word*/
    let mut word_index: i32; /*loop index over words*/
    let mut first_one_in_mask: i32;

    first_one_in_mask = -1;
    word_index = 0;
    while word_index < num_words {
        bit_index = 0;
        while bit_index < PHI_BITS_PACKED_PER_WORD {
            if (*s.offset(word_index as isize) >> bit_index) % 2 == 1 {
                return word_index * PHI_BITS_PACKED_PER_WORD + bit_index - first_one_in_mask;
            }
            if (*mask.offset(word_index as isize) >> bit_index) % 2 == 1 {
                first_one_in_mask = word_index * PHI_BITS_PACKED_PER_WORD + bit_index;
            }
            bit_index += 1;
        }
        word_index += 1;
    }
    /* This point should never be reached. */
    -1
}

/// Finds places where pattern matches seq and returns them as
/// pairs of positions in consecutive entries of hitArray;
/// similar to _PHIBlastFindHitsShort
/// @param hitArray Array of hits to return [out]
/// @param seq Input sequence [in]
/// @param len1 Length of seq [in]
/// @param pattern_blk carries all the pattern variables
/// @return twice the number of hits.
pub unsafe extern "C-unwind" fn s_find_hits_long(
    hit_array: *mut i32,
    seq: *const u8,
    len1: i32,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    let mut word_index: i32; /*index on words in mask*/
    let mut i: i32; /*loop index on seq */
    /*see similar variable in
    _PHIBlastFindHitsShort*/
    let mut prefix_matched_bit_pattern: *mut i32;
    let mut twice_num_hits: i32 = 0; /*counter for hitArray*/
    /*local copy of match_maskL version of pattern
    indicates after which positions a match can be declared*/
    let mut mask: *mut i32;
    /*Array of words to hold the result of the
    final test for a match*/
    let mut match_result: *mut i32;
    let pattern_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
    let num_words: i32 = (*pattern_items).num_words;

    match_result = calloc(num_words as usize, size_of::<i32>()).cast();
    mask = calloc(num_words as usize, size_of::<i32>()).cast();
    prefix_matched_bit_pattern = calloc(num_words as usize, size_of::<i32>()).cast();
    word_index = 0;
    while word_index < num_words {
        *mask.offset(word_index as isize) = (*pattern_items).match_mask_l[word_index as usize];
        *prefix_matched_bit_pattern.offset(word_index as isize) = 0;
        word_index += 1;
    }
    /* This is a multiword version of the algorithm in _PHIBlastFindHitsShort */
    _phi_pattern_words_left_shift(mask, 1, num_words);
    i = 0;
    while i < len1 {
        _phi_pattern_words_left_shift(prefix_matched_bit_pattern, 0, num_words);
        _phi_pattern_words_bitwise_or(prefix_matched_bit_pattern, mask, num_words);
        _phi_pattern_words_bitwise_and(
            prefix_matched_bit_pattern,
            prefix_matched_bit_pattern,
            (&raw mut (*pattern_items).bit_pattern_by_letter[*seq.offset(i as isize) as usize]).cast(),
            num_words,
        );
        if _phi_pattern_words_bitwise_and(
            match_result,
            prefix_matched_bit_pattern,
            (&raw mut (*pattern_items).match_mask_l).cast(),
            num_words,
        ) != 0
        {
            *hit_array.offset(post_inc!(twice_num_hits) as isize) = i;
            *hit_array.offset(post_inc!(twice_num_hits) as isize) =
                i - s_len_of_l(match_result, (&raw mut (*pattern_items).match_mask_l).cast(), num_words) + 1;
        }
        i += 1;
    }
    sfree!(prefix_matched_bit_pattern);
    sfree!(match_result);
    sfree!(mask);
    twice_num_hits
}

/// Find matches when pattern is very long,
/// @param hitArray Array to pass back pairs of start and end positions for
///                 hits [out]
/// @param seq Input sequence [in]
/// @param len Length of seq [in]
/// @param is_dna Is sequence DNA or protein? [in]
/// @param pattern_blk carries all the pattern variables [in]
/// @return Twice the number of hits found.
pub unsafe extern "C-unwind" fn s_find_hits_very_long(
    hit_array: *mut i32,
    seq: *const u8,
    len: i32,
    is_dna: Boolean,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    let mut twice_num_hits: i32; /*twice the number of matches*/
    /*twice the number of hits in one call to
    _PHIBlastFindHitsShort */
    let mut twice_hits_one_call: i32;
    let mut word_index: i32; /*index over words in pattern*/
    let mut start: i32; /*start position in sequence for calls to _PHIBlastFindHitsShort */
    let mut hit_array1: [i32; PHI_MAX_HIT as usize] = [0; PHI_MAX_HIT as usize]; /*used to get hits against different words*/
    let mut next_pos_in_hit_array: i32; /*next available position in hitArray1 */
    let mut hit_index1: i32;
    let mut hit_index2: i32; /*indices over hitArray1*/
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
    // The word that is searched for goes into copies: C has it in `pattern_blk`, which all threads share, and so loses hits (BLAST-B066)
    let mut own_word: SShortPatternItems = *(*pattern_blk).one_word_items;
    let mut own_dna: SDNAShortPatternItems;
    if !own_word.dna_items.is_null() {
        own_dna = *own_word.dna_items;
        own_word.dna_items = &raw mut own_dna;
    }
    let word_items: *mut SShortPatternItems = &raw mut own_word;
    let own_blk = SPHIPatternSearchBlk { one_word_items: word_items, ..*pattern_blk };
    let pattern_blk: *const SPHIPatternSearchBlk = &raw const own_blk;
    let extra_items: *mut SExtraLongPatternItems = (*multiword_items).extra_long_items;
    let most_specific_word: i32 = (*extra_items).which_most_specific;

    (*word_items).which_position_ptr = (&raw mut (*multiword_items).sll[most_specific_word as usize]).cast();
    (*word_items).match_mask = (*multiword_items).match_mask_l[most_specific_word as usize];
    if is_dna != 0 {
        (*(*word_items).dna_items).dn_awhich_prefix_pos_ptr =
            (&raw mut (*(*multiword_items).dna_items).dn_aprefix_sll[most_specific_word as usize]).cast();
        (*(*word_items).dna_items).dn_awhich_suffix_pos_ptr =
            (&raw mut (*(*multiword_items).dna_items).dn_asuffix_sll[most_specific_word as usize]).cast();
    }
    /*find matches to most specific word of pattern*/
    twice_num_hits = s_find_hits_short_head(hit_array, seq, 0, len, is_dna, pattern_blk);
    if twice_num_hits < 2 {
        return 0;
    }
    /*extend matches word by word*/
    word_index = most_specific_word + 1;
    while word_index < (*multiword_items).num_words {
        (*word_items).which_position_ptr = (&raw mut (*multiword_items).sll[word_index as usize]).cast();
        (*word_items).match_mask = (*multiword_items).match_mask_l[word_index as usize];
        if is_dna != 0 {
            (*(*word_items).dna_items).dn_awhich_prefix_pos_ptr =
                (&raw mut (*(*multiword_items).dna_items).dn_aprefix_sll[word_index as usize]).cast();
            (*(*word_items).dna_items).dn_awhich_suffix_pos_ptr =
                (&raw mut (*(*multiword_items).dna_items).dn_asuffix_sll[word_index as usize]).cast();
        }
        next_pos_in_hit_array = 0;
        hit_index2 = 0;
        while hit_index2 < twice_num_hits {
            twice_hits_one_call = s_find_hits_short_head(
                &raw mut hit_array1[next_pos_in_hit_array as usize],
                seq,
                *hit_array.offset(hit_index2 as isize) + 1,
                MIN(
                    len - *hit_array.offset(hit_index2 as isize) - 1,
                    (*extra_items).spacing[(word_index - 1) as usize]
                        + (*extra_items).num_places_in_word[word_index as usize],
                ),
                is_dna,
                pattern_blk,
            );
            hit_index1 = 0;
            while hit_index1 < twice_hits_one_call {
                hit_array1[(next_pos_in_hit_array + hit_index1) as usize] = *hit_array
                    .offset(hit_index2 as isize)
                    + hit_array1[(next_pos_in_hit_array + hit_index1) as usize]
                    + 1;
                hit_array1[(next_pos_in_hit_array + hit_index1 + 1) as usize] =
                    *hit_array.offset((hit_index2 + 1) as isize);
                hit_index1 += 2;
            }
            next_pos_in_hit_array += twice_hits_one_call;
            hit_index2 += 2;
        }
        twice_num_hits = next_pos_in_hit_array;
        if twice_num_hits < 2 {
            return 0;
        }
        /*copy back matches that extend */
        hit_index2 = 0;
        while hit_index2 < next_pos_in_hit_array {
            *hit_array.offset(hit_index2 as isize) = hit_array1[hit_index2 as usize];
            hit_index2 += 1;
        }
        word_index += 1;
    }
    /*extend each match back one word at a time*/
    word_index = most_specific_word - 1;
    while word_index >= 0 {
        (*word_items).which_position_ptr = (&raw mut (*multiword_items).sll[word_index as usize]).cast();
        (*word_items).match_mask = (*multiword_items).match_mask_l[word_index as usize];
        if is_dna != 0 {
            (*(*word_items).dna_items).dn_awhich_prefix_pos_ptr =
                (&raw mut (*(*multiword_items).dna_items).dn_aprefix_sll[word_index as usize]).cast();
            (*(*word_items).dna_items).dn_awhich_suffix_pos_ptr =
                (&raw mut (*(*multiword_items).dna_items).dn_asuffix_sll[word_index as usize]).cast();
        }
        next_pos_in_hit_array = 0;
        hit_index2 = 0;
        while hit_index2 < twice_num_hits {
            start = *hit_array.offset((hit_index2 + 1) as isize)
                - (*extra_items).spacing[word_index as usize]
                - (*extra_items).num_places_in_word[word_index as usize];
            if start < 0 {
                start = 0;
            }
            twice_hits_one_call = s_find_hits_short_head(
                &raw mut hit_array1[next_pos_in_hit_array as usize],
                seq,
                start,
                *hit_array.offset((hit_index2 + 1) as isize) - start,
                is_dna,
                pattern_blk,
            );
            hit_index1 = 0;
            while hit_index1 < twice_hits_one_call {
                hit_array1[(next_pos_in_hit_array + hit_index1) as usize] =
                    *hit_array.offset(hit_index2 as isize);
                hit_array1[(next_pos_in_hit_array + hit_index1 + 1) as usize] =
                    start + hit_array1[(next_pos_in_hit_array + hit_index1 + 1) as usize];
                hit_index1 += 2;
            }
            next_pos_in_hit_array += twice_hits_one_call;
            hit_index2 += 2;
        }
        twice_num_hits = next_pos_in_hit_array;
        if twice_num_hits < 2 {
            return 0;
        }
        /*copy back matches that extend*/
        hit_index2 = 0;
        while hit_index2 < next_pos_in_hit_array {
            *hit_array.offset(hit_index2 as isize) = hit_array1[hit_index2 as usize];
            hit_index2 += 1;
        }
        word_index -= 1;
    }
    twice_num_hits
}

/// Find the places where the pattern matches seq;
/// 3 different methods are used depending on the length of the pattern.
/// @param hitArray Stores the results as pairs of positions in consecutive
///                 entries [out]
/// @param seq Sequence [in]
/// @param len Length of the sequence [in]
/// @param is_dna Indicates whether seq is made of DNA or protein letters [in]
/// @param patternSearch Pattern information [in]
/// @return Twice the number of hits (length of hitArray filled in)
pub unsafe extern "C-unwind" fn find_pattern_hits(
    hit_array: *mut i32,
    seq: *const u8,
    len: i32,
    is_dna: Boolean,
    pattern_blk: *const SPHIPatternSearchBlk,
) -> i32 {
    if (*pattern_blk).flag_pattern_length == eOneWord {
        return s_find_hits_short_head(hit_array, seq, 0, len, is_dna, pattern_blk);
    }
    if (*pattern_blk).flag_pattern_length == eMultiWord {
        return s_find_hits_long(hit_array, seq, len, pattern_blk);
    }
    s_find_hits_very_long(hit_array, seq, len, is_dna, pattern_blk)
}

pub unsafe extern "C-unwind" fn sphi_query_info_new() -> *mut SPHIQueryInfo {
    let pattern_info: *mut SPHIQueryInfo;
    /* Minimal allocation size for the array
    of pattern occurrences. */
    let k_min_phi_lookup_size: i32 = 8;

    pattern_info = calloc(1, size_of::<SPHIQueryInfo>()).cast();
    if pattern_info.is_null() {
        return null_mut();
    }
    (*pattern_info).allocated_size = k_min_phi_lookup_size;
    (*pattern_info).occurrences = calloc(k_min_phi_lookup_size as usize, size_of::<SPHIPatternInfo>()).cast();
    if (*pattern_info).occurrences.is_null() {
        return null_mut();
    }
    pattern_info
}

/// Frees the pattern information structure.
/// @param pat_info Structure to free. [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn sphi_query_info_free(mut pat_info: *mut SPHIQueryInfo) -> *mut SPHIQueryInfo {
    if !pat_info.is_null() {
        sfree!((*pat_info).occurrences);
        sfree!((*pat_info).pattern);
        sfree!(pat_info);
    }
    null_mut()
}

/// Copies the SPHIQueryInfo structure.
/// @param pat_info Structure to copy [in]
/// @return New structure.
pub unsafe extern "C-unwind" fn sphi_query_info_copy(pat_info: *const SPHIQueryInfo) -> *mut SPHIQueryInfo {
    let mut retval: *mut SPHIQueryInfo = null_mut();

    if pat_info.is_null() {
        return retval;
    }

    retval = blast_mem_dup(pat_info.cast(), size_of::<SPHIQueryInfo>()).cast();
    (*retval).pattern = blast_mem_dup((*pat_info).pattern.cast(), 1 + CStr::from_ptr((*pat_info).pattern).count_bytes()).cast();
    (*retval).occurrences = blast_mem_dup(
        (*pat_info).occurrences.cast(),
        (*pat_info).num_patterns as usize * size_of::<SPHIPatternInfo>(),
    )
    .cast();
    retval
}

/// Adds a new pattern hit to the PHI BLAST pseudo lookup table.
/// @param pattern_info The query pattern information structure. [in] [out]
/// @param offset Offset in query at which pattern was found. [in]
/// @param length Length of the pattern at this offset. [in]
pub unsafe extern "C-unwind" fn s_phi_blast_add_pattern_hit(
    pattern_info: *mut SPHIQueryInfo,
    offset: i32,
    length: i32,
) -> i16 {
    let occurrence_array: *mut SPHIPatternInfo;
    let pat_index: i32 = (*pattern_info).num_patterns;

    if pat_index >= (*pattern_info).allocated_size {
        occurrence_array = realloc(
            (*pattern_info).occurrences.cast(),
            (2 * (*pattern_info).allocated_size) as usize * size_of::<SPHIPatternInfo>(),
        )
        .cast();
        if occurrence_array.is_null() {
            return -1;
        }
        (*pattern_info).occurrences = occurrence_array;
        (*pattern_info).allocated_size *= 2;
    }

    (*(*pattern_info).occurrences.offset(pat_index as isize)).offset = offset;
    (*(*pattern_info).occurrences.offset(pat_index as isize)).length = length;
    (*pattern_info).num_patterns += 1;

    0
}

/// Finds all pattern hits in a given query and saves them in the
/// previously allocated SPHIQueryInfo structure.
/// @param pattern_blk Structure containing pattern structure. [in]
/// @param query Query sequence(s) [in]
/// @param location Segments in the query sequence where to look for
///                 pattern [in]
/// @param is_dna Is this a nucleotide sequence? [in]
/// @param query_info Used to store pattern occurrences and get length
///                     of query (for error checking) [out]
/// @return a negative number is an unknown error, INT4_MAX indicates the
///       pattern (illegally) covered the entire query, other non-negative numbers
///       indicate the nubmer of pattern occurrences found.
pub unsafe extern "C-unwind" fn phi_get_pattern_occurrences(
    pattern_blk: *const SPHIPatternSearchBlk,
    query: *const BLAST_SequenceBlk,
    location: Option<&BlastSeqLoc>,
    is_dna: Boolean,
    query_info: *mut BlastQueryInfo,
) -> i32 {
    let mut loc: Option<&BlastSeqLoc>;
    let mut hit_array: *mut i32;
    let program: EBlastProgramType =
        (if is_dna != 0 { eBlastTypePhiBlastn as i32 } else { eBlastTypePhiBlastp as i32 })
            as EBlastProgramType;
    let pattern_info: *mut SPHIQueryInfo = (*query_info).pattern_info;

    debug_assert!(!pattern_info.is_null());

    hit_array = calloc((2 * (*query).length) as usize, size_of::<i32>()).cast();

    loc = location;
    while let Some(here) = loc {
        let mut i: i32;
        let twice_num_hits: i32;
        let from: i32;
        let to: i32;
        let loc_length: i32;
        let sequence: *mut u8;

        from = here.ssr.left;
        to = here.ssr.right;
        loc_length = to - from + 1;
        sequence = (*query).sequence.offset(from as isize);

        twice_num_hits = find_pattern_hits(hit_array, sequence, loc_length, is_dna, pattern_blk);

        i = 0;
        while i < twice_num_hits {
            if *hit_array.offset((i + 1) as isize) + from == 0
                && *hit_array.offset(i as isize) - *hit_array.offset((i + 1) as isize) + 1
                    == blast_query_info_get_query_length(&*query_info, program, 0)
            {
                return INT4_MAX;
            }
            s_phi_blast_add_pattern_hit(
                pattern_info,
                *hit_array.offset((i + 1) as isize) + from,
                *hit_array.offset(i as isize) - *hit_array.offset((i + 1) as isize) + 1,
            );
            i += 2;
        }
        loc = here.next.as_deref();
    }

    sfree!(hit_array);

    (*pattern_info).num_patterns
}
