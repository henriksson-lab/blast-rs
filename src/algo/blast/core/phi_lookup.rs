//! Port of `include/algo/blast/core/phi_lookup.h` and `src/algo/blast/core/phi_lookup.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_long};
use core::ptr::null_mut;
use libc::{atoi, calloc, malloc, memset, snprintf, sscanf, strlen, toupper};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, sfree};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SIZE, IUPACNA_TO_NCBI4NA};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevWarning, kBlastMessageNoContext};
use crate::algo::blast::core::blast_options::{ePhiLookupTable, ePhiNaLookupTable};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_ResFreq, blast_res_freq_free, blast_res_freq_new, blast_res_freq_std_comp};
use crate::algo::blast::core::blast_util::NCBI2NA_UNPACK_BASE;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_std::Boolean;
use crate::algo::blast::core::pattern::{PHI_ASCII_SIZE, PHI_BITS_PACKED_PER_WORD, PHI_MAX_HIT, PHI_MAX_PATTERN_LENGTH, SDNALongPatternItems, SDNAShortPatternItems, SExtraLongPatternItems, SLongPatternItems, SPHIPatternSearchBlk, SShortPatternItems, eMultiWord, eOneWord, eVeryLong, find_pattern_hits};
use ncbi_toolkit::c_compat::{post_dec, post_inc, pre_inc};

// ===== src/algo/blast/core/phi_lookup.c =====

/// Mask for all 1 bits up to an alphabet size. Declared in pattern_priv.h
pub const kMaskAaAlphabetBits: i32 = (1 << BLASTAA_SIZE) - 1;

/// Set up matches for words that encode 4 DNA characters; figure out
/// for each of 256 possible DNA 4-mers, where a prefix matches the pattern
/// and where a suffix matches the pattern. Masks are used to do the
/// calculations with bit arithmetic.
/// @param S Array of words [in]
/// @param mask Has 1 bits for whatever lengths of string the pattern can
///             match [in]
/// @param mask2 Has 4 1 bits corresponding to the last 4 positions of a
///              match [in]
/// @param prefixPos Saved prefix position [out]
/// @param suffixPos Saved suffix position [out]
pub unsafe extern "C-unwind" fn s_find_prefix_and_suffix_pos(
    s: *mut i32,
    mask: i32,
    mask2: i32,
    prefix_pos: *mut u32,
    suffix_pos: *mut u32,
) {
    let mut i: i32; /*index over possible DNA encoded words, 4 bases per word*/
    let mut tmp: i32; /*holds different mask combinations*/
    /*mask shifted left 1 plus 1; guarantees 1
    1 character match effectively */
    let mask_left_plus_one: i32;
    let mut a1: u8;
    let mut a2: u8;
    let mut a3: u8;
    let mut a4: u8; /*four bases packed into an integer*/

    mask_left_plus_one = (mask << 1) + 1;
    i = 0;
    while i < PHI_ASCII_SIZE {
        /*find out the 4 bases packed in integer i*/
        a1 = NCBI2NA_UNPACK_BASE(i, 3) as u8;
        a2 = NCBI2NA_UNPACK_BASE(i, 2) as u8;
        a3 = NCBI2NA_UNPACK_BASE(i, 1) as u8;
        a4 = NCBI2NA_UNPACK_BASE(i, 0) as u8;
        /*what positions match a prefix of a4 followed by a3*/
        tmp = (*s.add(a4 as usize) >> 1 | mask) & *s.add(a3 as usize);
        /*what positions match a prefix of a4 followed by a3 followed by a2*/
        tmp = (tmp >> 1 | mask) & *s.add(a2 as usize);
        /*what positions match a prefix of a4, a3, a2,a1*/
        *prefix_pos.offset(i as isize) = (mask2 & (tmp >> 1 | mask) & *s.add(a1 as usize)) as u32;

        /*what positions match a suffix of a2, a1*/
        tmp = (*s.add(a1 as usize) << 1 | mask_left_plus_one) & *s.add(a2 as usize);
        /* what positions match a suffix of a3, a2, a1*/
        tmp = (tmp << 1 | mask_left_plus_one) & *s.add(a3 as usize);
        /*what positions match a suffix of a4, a3, a2, a1*/
        *suffix_pos.offset(i as isize) =
            (((tmp << 1 | mask_left_plus_one) & *s.add(a4 as usize)) << 1 | mask_left_plus_one) as u32;
        i += 1;
    }
}

/// Initialize mask and other arrays for DNA patterns.
/// @param pattern_blk The SPHIPatternSearchBlk structure to initialize [in][out]
pub unsafe extern "C-unwind" fn s_init_dna_pattern(pattern_blk: *mut SPHIPatternSearchBlk) {
    let mut mask1: i32; /*mask for one word in a set position*/
    let mut composite_mask: i32; /*superimposed mask1 in 4 adjacent positions*/
    let mut word_index: i32; /*index over words in pattern*/

    if (*pattern_blk).flag_pattern_length != eOneWord {
        let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
        let dna_items: *mut SDNALongPatternItems = (*multiword_items).dna_items;
        word_index = 0;
        while word_index < (*multiword_items).num_words {
            mask1 = (*multiword_items).match_mask_l[word_index as usize];
            composite_mask = mask1 + (mask1 >> 1) + (mask1 >> 2) + (mask1 >> 3);
            s_find_prefix_and_suffix_pos(
                (&raw mut (*multiword_items).sll[word_index as usize]).cast(),
                (*multiword_items).match_mask_l[word_index as usize],
                composite_mask,
                (&raw mut (*dna_items).dn_aprefix_sll[word_index as usize]).cast(),
                (&raw mut (*dna_items).dn_asuffix_sll[word_index as usize]).cast(),
            );
            word_index += 1;
        }
    } else {
        let word_items: *mut SShortPatternItems = (*pattern_blk).one_word_items;
        let dna_items: *mut SDNAShortPatternItems = (*word_items).dna_items;
        let match_mask: i32 = (*word_items).match_mask;

        composite_mask = match_mask + (match_mask >> 1) + (match_mask >> 2) + (match_mask >> 3);
        (*dna_items).dn_awhich_prefix_pos_ptr = (&raw mut (*dna_items).dn_awhich_prefix_positions).cast();
        (*dna_items).dn_awhich_suffix_pos_ptr = (&raw mut (*dna_items).dn_awhich_suffix_positions).cast();
        s_find_prefix_and_suffix_pos(
            (*word_items).which_position_ptr,
            (*word_items).match_mask,
            composite_mask,
            (&raw mut (*dna_items).dn_awhich_prefix_positions).cast(),
            (&raw mut (*dna_items).dn_awhich_suffix_positions).cast(),
        );
    }
}

/// Determine the length of the pattern after it has been expanded
/// for efficient searching. The expansion process concatenates all
/// the patterns formed by enumerating every combination of variable-
/// size regions. For example, A-x(2,5)-B-C expands to a concatenation
/// of patterns of length 5, 6, 7 and 8. If the sum of concatenated
/// pattern lengths exceeds PHI_MAX_PATTERN_LENGTH, the pattern is
/// treated as very long.
/// @param inputPatternMasked Masked input pattern [in]
/// @param inputPattern Input pattern [in]
/// @param length Length of inputPattern [in]
/// @param maxLength Limit on how long inputPattern can get [in]
/// @return the length of the expanded pattern, or -1 if the pattern
///        is treated as very long
pub unsafe extern "C-unwind" fn s_expand_pattern(
    input_pattern_masked: *mut i32,
    input_pattern: *mut u8,
    length: i32,
    max_length: i32,
) -> i32 {
    let mut i: i32;
    let mut j: i32; /*pattern indices*/
    let mut num_pos: i32; /*number of positions index*/
    let mut k: i32;
    let mut t: i32; /*loop indices*/
    let mut rec_return_value1: i32;
    /*values returned from
    recursive calls*/
    let mut rec_return_value2: i32;
    let mut this_place_masked: i32; /*value of one place in inputPatternMasked*/
    /*used as a local representation of
    part of inputPatternMasked*/
    let mut temp_pattern_mask: [i32; PHI_MAX_PATTERN_LENGTH as usize] = [0; PHI_MAX_PATTERN_LENGTH as usize];
    /*used as a local representation of part of
    inputPattern*/
    let mut temp_pattern: [u8; PHI_MAX_PATTERN_LENGTH as usize] = [0; PHI_MAX_PATTERN_LENGTH as usize];

    i = 0;
    while i < length {
        this_place_masked = -*input_pattern_masked.offset(i as isize);
        if this_place_masked > 0 {
            /*represented variable wildcard*/
            *input_pattern_masked.offset(i as isize) = kMaskAaAlphabetBits;
            j = 0;
            while j < length {
                /*use this to keep track of pattern*/
                temp_pattern_mask[j as usize] = *input_pattern_masked.offset(j as isize);
                temp_pattern[j as usize] = *input_pattern.offset(j as isize);
                j += 1;
            }
            rec_return_value1 = s_expand_pattern(input_pattern_masked, input_pattern, length, max_length);
            rec_return_value2 = rec_return_value1;
            if rec_return_value1 == -1 {
                return -1;
            }
            num_pos = 0;
            while num_pos <= this_place_masked {
                if num_pos == 1 {
                    num_pos += 1;
                    continue;
                }
                k = 0;
                while k < length {
                    if k == i {
                        t = 0;
                        while t < num_pos {
                            *input_pattern_masked.offset(post_inc!(rec_return_value1) as isize) =
                                kMaskAaAlphabetBits;
                            if rec_return_value1 >= max_length {
                                return -1;
                            }
                            t += 1;
                        }
                    } else {
                        *input_pattern_masked.offset(rec_return_value1 as isize) =
                            temp_pattern_mask[k as usize];
                        *input_pattern.offset(post_inc!(rec_return_value1) as isize) =
                            temp_pattern[k as usize];
                        if rec_return_value1 >= max_length {
                            return -1;
                        }
                    }
                    if rec_return_value1 >= max_length {
                        return -1;
                    }
                    k += 1;
                }
                rec_return_value1 = s_expand_pattern(
                    input_pattern_masked.offset(rec_return_value2 as isize),
                    input_pattern.offset(rec_return_value2 as isize),
                    length + num_pos - 1,
                    max_length - rec_return_value2,
                );
                if rec_return_value1 == -1 {
                    return -1;
                }
                rec_return_value2 += rec_return_value1;
                rec_return_value1 = rec_return_value2;
                num_pos += 1;
            }
            return rec_return_value1;
        }
        i += 1;
    }
    length
}

/// Pack the next length bytes of inputPattern into a bit vector
/// where the bit is 1 if and only if the byte is non-0.
/// @param inputPattern Input pattern [in]
/// @param length How many bytes to pack? [in]
/// @return packed bit vector.
pub unsafe extern "C-unwind" fn s_pack_pattern(input_pattern: *mut u8, length: i32) -> i32 {
    let mut i: i32; /*loop index*/
    let mut return_value: i32 = 0; /*value to return*/
    i = 0;
    while i < length {
        if *input_pattern.offset(i as isize) != 0 {
            return_value += 1i32 << i;
        }
        i += 1;
    }
    return_value
}

/// Pack the bit representation of the inputPattern into
/// the array pattern_blk->match_maskL. Also packs
/// pattern_blk->bitPatternByLetter.
/// @param numPlaces Number of positions in inputPattern [in]
/// @param inputPattern Input pattern [in]
/// @param pattern_blk The structure containing pattern search
///                      information. [in] [out]
pub unsafe extern "C-unwind" fn s_pack_long_pattern(
    num_places: i32,
    input_pattern: *mut u8,
    pattern_blk: *mut SPHIPatternSearchBlk,
) {
    let mut char_index: i32; /*index over characters in alphabet*/
    let mut bit_pattern: i32; /*bit pattern for one word to pack*/
    let mut i: i32; /*loop index over places*/
    let mut word_index: i32; /*loop counter over words to pack into*/
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;

    (*multiword_items).num_words = (num_places - 1) / PHI_BITS_PACKED_PER_WORD + 1;

    word_index = 0;
    while word_index < (*multiword_items).num_words {
        bit_pattern = 0;
        i = 0;
        while i < PHI_BITS_PACKED_PER_WORD {
            if *input_pattern.offset((word_index * PHI_BITS_PACKED_PER_WORD + i) as isize) != 0 {
                bit_pattern += 1i32 << i;
            }
            i += 1;
        }
        (*multiword_items).match_mask_l[word_index as usize] = bit_pattern;
        word_index += 1;
    }
    char_index = 0;
    while char_index < BLASTAA_SIZE {
        word_index = 0;
        while word_index < (*multiword_items).num_words {
            bit_pattern = 0;
            i = 0;
            while i < PHI_BITS_PACKED_PER_WORD {
                if 1i32 << char_index
                    & (*multiword_items).input_pattern_masked
                        [(word_index * PHI_BITS_PACKED_PER_WORD + i) as usize]
                    != 0
                {
                    bit_pattern = bit_pattern | 1i32 << i;
                }
                i += 1;
            }
            (*multiword_items).bit_pattern_by_letter[char_index as usize][word_index as usize] = bit_pattern;
            word_index += 1;
        }
        char_index += 1;
    }
}

/// Return the number of 1 bits in the base 2 representation of a number a.
/// @param a Value to count bits in [in]
pub unsafe extern "C-unwind" fn s_num_of_one(mut a: i32) -> i32 {
    let mut return_value: i32;
    return_value = 0;
    while a > 0 {
        if a % 2 == 1 {
            return_value += 1;
        }
        a = a >> 1;
    }
    return_value
}

/// Sets up fields in SPHIPatternSearchBlk structure when pattern is very long.
/// @param inputPatternMasked Array of pattern bit masks [in]
/// @param numPlacesInPattern Number of bit masks for the pattern [in]
/// @param pattern_blk Structure to do the setup for [in] [out]
pub unsafe extern "C-unwind" fn s_pack_very_long_pattern(
    input_pattern_masked: *mut i32,
    num_places_in_pattern: i32,
    pattern_blk: *mut SPHIPatternSearchBlk,
) {
    let mut place_index: i32; /*index over places in pattern rep.*/
    let mut word_index: i32; /*index over words*/
    let mut place_in_word: i32;
    let mut place_in_word2: i32; /*index for places in a single word*/
    let mut char_index: i32; /*index over characters in alphabet*/
    /*mask of matching characters for one word in
    pattern representation*/
    let mut one_word_mask: i32;
    let mut pattern_word_probability: f64;
    let mut most_specific: f64; /*lowest probability of a word in the pattern*/
    let mut one_word_sll: *mut i32; /*holds pattern_blk->SLL for one word*/
    let multiword_items: *mut SLongPatternItems = (*pattern_blk).multi_word_items;
    let extra_items: *mut SExtraLongPatternItems;

    /* Allocate the extra long pattern items structure. */
    extra_items = calloc(1, size_of::<SExtraLongPatternItems>()).cast();
    (*multiword_items).extra_long_items = extra_items;

    most_specific = 1.0;
    (*extra_items).which_most_specific = 0;
    pattern_word_probability = 1.0;
    place_index = 0;
    word_index = 0;
    place_in_word = 0;
    while place_index <= num_places_in_pattern {
        if place_index == num_places_in_pattern
            || *input_pattern_masked.offset(place_index as isize) < 0
            || place_in_word == PHI_BITS_PACKED_PER_WORD
        {
            (*multiword_items).match_mask_l[word_index as usize] = 1i32 << place_in_word - 1;
            one_word_sll = (&raw mut (*multiword_items).sll[word_index as usize]).cast();
            char_index = 0;
            while char_index < BLASTAA_SIZE {
                one_word_mask = 0;
                place_in_word2 = 0;
                while place_in_word2 < place_in_word {
                    if 1i32 << char_index
                        & *input_pattern_masked
                            .offset((place_index - place_in_word + place_in_word2) as isize)
                        != 0
                    {
                        one_word_mask |= 1i32 << place_in_word2;
                    }
                    place_in_word2 += 1;
                }
                *one_word_sll.offset(char_index as isize) = one_word_mask;
                char_index += 1;
            }
            (*extra_items).num_places_in_word[word_index as usize] = place_in_word;
            if pattern_word_probability < most_specific {
                most_specific = pattern_word_probability;
                (*extra_items).which_most_specific = word_index;
            }
            if place_index == num_places_in_pattern {
                (*extra_items).spacing[post_inc!(word_index) as usize] = 0;
            } else if *input_pattern_masked.offset(place_index as isize) < 0 {
                (*extra_items).spacing[post_inc!(word_index) as usize] =
                    -*input_pattern_masked.offset(place_index as isize);
            } else {
                place_index -= 1;
                (*extra_items).spacing[post_inc!(word_index) as usize] = 0;
            }
            place_in_word = -1;
            pattern_word_probability = 1.0;
        } else {
            pattern_word_probability *=
                s_num_of_one(*input_pattern_masked.offset(place_index as isize)) as f64 / BLASTAA_SIZE as f64;
        }
        place_index += 1;
        place_in_word += 1;
    }
    (*multiword_items).num_words = word_index;
}

/// Allocates the SPHIPatternSearchBlk structure.
pub unsafe extern "C-unwind" fn s_pattern_search_items_init() -> *mut SPHIPatternSearchBlk {
    let retval: *mut SPHIPatternSearchBlk = calloc(1, size_of::<SPHIPatternSearchBlk>()).cast();
    (*retval).one_word_items = calloc(1, size_of::<SShortPatternItems>()).cast();
    (*retval).multi_word_items = calloc(1, size_of::<SLongPatternItems>()).cast();

    (*retval).flag_pattern_length = eOneWord;
    (*retval).pattern_probability = 1.0;
    (*retval).min_pattern_match_length = 0;

    retval
}

/// Convert the string representation of a PHIblast pattern to uppercase
/// @param pattern_in The input patter [in]
/// @param pattern_out The converted pattern [out]
/// @param length Length of the pattern [in]
pub unsafe extern "C-unwind" fn s_make_pattern_upper_case(
    pattern_in: *mut c_char,
    pattern_out: *mut c_char,
    length: i32,
) {
    let mut index: i32 = 0;

    debug_assert!(!pattern_in.is_null() && !pattern_out.is_null() && length > 0);

    index = 0;
    while index < length {
        if *pattern_in.offset(index as isize) >= b'a' as c_char
            && *pattern_in.offset(index as isize) <= b'z' as c_char
        {
            *pattern_out.offset(index as isize) =
                toupper(*pattern_in.offset(index as isize) as i32) as c_char;
        } else {
            *pattern_out.offset(index as isize) = *pattern_in.offset(index as isize);
        }
        index += 1;
    }
}

/// Initialize the pattern items structure, serving as a "pseudo" lookup table
/// in a PHI BLAST search.
/// @param pattern String describing the pattern to search for [in]
/// @param is_dna boolean describing whether the strings are DNA or protein [in]
/// @param sbp Scoring block with statistical parameters [in]
/// @param pattern_blk The initialized structure [out]
/// @param error_msg Error message, if any.
/// @return 0 on success, -1 on failure.
pub unsafe extern "C-unwind" fn sphi_pattern_search_blk_new(
    pattern_in: *mut c_char,
    is_dna: Boolean,
    sbp: *mut BlastScoreBlk,
    pattern_blk_out: *mut *mut SPHIPatternSearchBlk,
    error_msg: *mut *mut Blast_Message,
) -> i16 {
    /* Threshold for product of variable-length
    wildcards*/
    let k_wildcard_threshold: i32 = 30;
    let mut pos_index: i32; /*index for position in pattern*/
    /*index over string describing the pattern, or over
    characters in alphabet*/
    let mut char_index: i32;
    let mut second_index: i32; /*second index into pattern*/
    /*number of consec. positions with identical
    specification */
    let mut num_identical: i32;
    let mut char_set_mask: u32; /*index over masks for specific characters*/
    let mut current_set_mask: i32;
    /*mask for current and previous character
    positions*/
    let mut prev_set_mask: i32;
    /*integer representing a bit pattern for a
    set of characters*/
    let mut this_mask: i32;
    let mut min_wildcard: i32 = 0;
    /*used for variable number of wildcard
    positions*/
    let mut max_wildcard: i32 = 0;
    let mut temp_pos_index: i32 = 0; /*temporary copy of posIndex*/
    /*local copy of parts of
    inputPatternMasked */
    let mut temp_input_pattern_masked: [i32; PHI_MAX_PATTERN_LENGTH as usize] =
        [0; PHI_MAX_PATTERN_LENGTH as usize];
    let mut next_char: c_char; /*character occurring in pattern*/
    /*local variable to hold for each position whether
    it is last in pattern (1) or not (0) */
    let mut local_pattern: [u8; PHI_MAX_PATTERN_LENGTH as usize] = [0; PHI_MAX_PATTERN_LENGTH as usize];
    /*probability of a set of characters allowed in
    one position*/
    let mut position_probability: f64;
    /*product of wildcard lengths for consecutive
    character positions that overlap*/
    let mut current_wildcard_product: i32;
    let mut wildcard_product: i32; /* Maximal product of wildcard lengths. */
    /* Which positions can a character occur in for short patterns*/
    let mut which_positions_by_character: *mut i32 = null_mut();
    let pattern_blk: *mut SPHIPatternSearchBlk;
    let one_word_items: *mut SShortPatternItems;
    let multiword_items: *mut SLongPatternItems;
    let k_order: *const u8 =
        if is_dna != 0 { IUPACNA_TO_NCBI4NA.as_ptr() } else { AMINOACID_TO_NCBISTDAA.as_ptr() };
    let mut rfp: *mut Blast_ResFreq = null_mut();
    let mut pattern: *mut c_char = null_mut(); /* copy of pattern made upper-case. */
    let mut pattern_length: i32 = 0; /* length of above. */

    pattern_blk = s_pattern_search_items_init();
    *pattern_blk_out = pattern_blk;
    one_word_items = (*pattern_blk).one_word_items;
    multiword_items = (*pattern_blk).multi_word_items;

    rfp = blast_res_freq_new(sbp);
    blast_res_freq_std_comp(sbp, rfp);

    wildcard_product = 1;
    current_wildcard_product = 1;
    current_set_mask = 0;

    pattern_length = strlen(pattern_in) as i32;
    if pattern_length >= PHI_MAX_PATTERN_LENGTH {
        if !error_msg.is_null() {
            let mut message: [c_char; 1024] = [0; 1024];
            snprintf(
                message.as_mut_ptr(),
                size_of_val(&message),
                c"Pattern is too long (%ld but only %ld supported)".as_ptr(),
                pattern_length as c_long,
                PHI_MAX_PATTERN_LENGTH as c_long,
            );
            blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, message.as_mut_ptr());
        }
        return -1;
    }

    pattern = calloc((pattern_length + 1) as usize, size_of::<c_char>()).cast();
    s_make_pattern_upper_case(pattern_in, pattern, pattern_length);
    (*pattern_blk).pattern = pattern; /* Save the copy here */

    memset(local_pattern.as_mut_ptr().cast(), 0, PHI_MAX_PATTERN_LENGTH as usize * size_of::<u8>());

    /* Parse the pattern */
    char_index = 0;
    pos_index = 0;
    while char_index < pattern_length {
        next_char = *pattern.offset(char_index as isize);
        if next_char == 0 || next_char == b'\r' as c_char || next_char == b'\n' as c_char {
            break;
        }
        if next_char == b'-' as c_char
            || next_char == b'.' as c_char
            || next_char == b'>' as c_char
            || next_char == b' ' as c_char
            || next_char == b'<' as c_char
        {
            char_index += 1;
            continue; /*spacers that mean nothing*/
        }
        if next_char != b'[' as c_char && next_char != b'{' as c_char {
            /*not the start of a set of characters*/
            if next_char == b'x' as c_char || next_char == b'X' as c_char {
                /*wild-card character matches anything*/
                /* Next line checks to see if wild card is for multiple
                positions */
                if *pattern.offset((char_index + 1) as isize) == b'(' as c_char {
                    char_index += 1;
                    second_index = char_index;
                    /* Find end of description of how many positions are
                    wildcarded will look like x(2) or x(2,5) */
                    while *pattern.offset(second_index as isize) != b',' as c_char
                        && *pattern.offset(second_index as isize) != b')' as c_char
                    {
                        second_index += 1;
                    }
                    if *pattern.offset(second_index as isize) == b')' as c_char {
                        /* Fixed number of positions wildcarded*/
                        char_index -= 1;
                        /* Wildcard, so all characters are allowed*/
                        char_set_mask = kMaskAaAlphabetBits as u32;
                        position_probability = 1.0;
                    } else {
                        /*variable number of positions wildcarded*/
                        sscanf(
                            pattern.offset(pre_inc!(char_index) as isize),
                            c"%d,%d".as_ptr(),
                            &raw mut min_wildcard,
                            &raw mut max_wildcard,
                        );
                        max_wildcard = max_wildcard - min_wildcard;
                        current_wildcard_product *= max_wildcard + 1;
                        if current_wildcard_product > wildcard_product {
                            wildcard_product = current_wildcard_product;
                        }
                        (*pattern_blk).min_pattern_match_length += min_wildcard;
                        while post_dec!(min_wildcard) > 0 {
                            /*use one position each for the minimum number of
                            wildcard spaces required */
                            (*multiword_items).input_pattern_masked[post_inc!(pos_index) as usize] =
                                kMaskAaAlphabetBits;
                            if pos_index >= PHI_MAX_PATTERN_LENGTH {
                                blast_message_write(
                                    error_msg,
                                    eBlastSevWarning,
                                    kBlastMessageNoContext,
                                    c"Pattern too long".as_ptr(),
                                );
                                return -1;
                            }
                        }
                        if max_wildcard != 0 {
                            /* Negative masking used to indicate variability
                            in number of wildcard spaces; e.g., if pattern
                            looks like x(3,5) then variability is 2 and there
                            will be three wildcard positions with mask
                            kMaskAaAlphabetBits followed by a single position
                            with mask -2. */
                            (*multiword_items).input_pattern_masked[post_inc!(pos_index) as usize] =
                                -max_wildcard;
                            (*pattern_blk).pattern_probability *= max_wildcard as f64;
                        }
                        /* Now skip over wildcard description with the i index */
                        while *pattern.offset(pre_inc!(char_index) as isize) != b')' as c_char {}
                        char_index += 1;
                        continue;
                    }
                } else {
                    /*wild card is for one position only*/
                    char_set_mask = kMaskAaAlphabetBits as u32;
                    position_probability = 1.0;
                }
            } else {
                if next_char == b'U' as c_char {
                    /*look for special U character*/
                    char_set_mask = (kMaskAaAlphabetBits * 2 + 1) as u32;
                    position_probability = 1.0;
                } else {
                    /*exactly one character matches*/
                    prev_set_mask = current_set_mask;
                    char_set_mask = (1i32 << *k_order.add(next_char as u8 as usize)) as u32;
                    current_set_mask = char_set_mask as i32;
                    if prev_set_mask & current_set_mask == 0 {
                        /* Character sets don't overlap */
                        current_wildcard_product = 1;
                    }
                    position_probability = *(*rfp).prob.add(*k_order.add(next_char as u8 as usize) as usize);
                }
            }
        } else {
            if next_char == b'[' as c_char {
                /*start of a set of characters allowed*/
                char_set_mask = 0;
                position_probability = 0.0;
                /*For each character in the set add it to the mask and
                add its probability to positionProbability*/
                while {
                    next_char = *pattern.offset(pre_inc!(char_index) as isize);
                    next_char != b']' as c_char
                } {
                    /*end of set*/
                    if next_char < b'A' as c_char || next_char > b'Z' as c_char || next_char == 0 {
                        blast_message_write(
                            error_msg,
                            eBlastSevWarning,
                            kBlastMessageNoContext,
                            c"pattern description has a non-alphabeticcharacter inside a bracket".as_ptr(),
                        );

                        return -1;
                    }
                    char_set_mask = char_set_mask | (1i32 << *k_order.add(next_char as u8 as usize)) as u32;
                    position_probability += *(*rfp).prob.add(*k_order.add(next_char as u8 as usize) as usize);
                }
                prev_set_mask = current_set_mask;
                current_set_mask = char_set_mask as i32;
                if prev_set_mask & current_set_mask == 0 {
                    /* Character sets don't overlap */
                    current_wildcard_product = 1;
                }
            } else {
                /*start of a set of characters forbidden*/
                /*For each character forbidden remove it to the mask and
                subtract its probability from positionProbability*/
                char_set_mask = kMaskAaAlphabetBits as u32;
                position_probability = 1.0;
                while {
                    next_char = *pattern.offset(pre_inc!(char_index) as isize);
                    next_char != b'}' as c_char
                } {
                    /*end of set*/
                    char_set_mask = char_set_mask
                        - (char_set_mask & (1i32 << *k_order.add(next_char as u8 as usize)) as u32);
                    position_probability -= *(*rfp).prob.add(*k_order.add(next_char as u8 as usize) as usize);
                }
                prev_set_mask = current_set_mask;
                current_set_mask = char_set_mask as i32;
                if prev_set_mask & current_set_mask == 0 {
                    /* Character sets don't overlap */
                    current_wildcard_product = 1;
                }
            }
        }
        /*handle a number of positions that are the same */
        if *pattern.offset((char_index + 1) as isize) == b'(' as c_char {
            /*read opening paren*/
            char_index += 1;
            num_identical = atoi(pattern.offset(pre_inc!(char_index) as isize)); /*get number of positions*/
            (*pattern_blk).min_pattern_match_length += num_identical;
            while *pattern.offset(pre_inc!(char_index) as isize) != b')' as c_char {} /*skip over piece in pattern*/
            while post_dec!(num_identical) > 0 {
                /*set up mask for these positions*/
                (*multiword_items).input_pattern_masked[post_inc!(pos_index) as usize] = char_set_mask as i32;
                (*pattern_blk).pattern_probability *= position_probability;
            }
        } else {
            /*specification is for one posiion only*/
            (*multiword_items).input_pattern_masked[post_inc!(pos_index) as usize] = char_set_mask as i32;
            (*pattern_blk).min_pattern_match_length += 1;
            (*pattern_blk).pattern_probability *= position_probability;
        }
        if pos_index >= PHI_MAX_PATTERN_LENGTH {
            blast_message_write(
                error_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"Pattern is too long".as_ptr(),
            );
            return -1;
        }
        char_index += 1;
    }

    /* Free the residue frequencies structure - it's no longer needed */
    rfp = blast_res_freq_free(rfp);

    /* Pattern should not end in a variable region */
    while (*multiword_items).input_pattern_masked[(pos_index - 1) as usize] < 0 {
        pos_index -= 1;
    }

    /* The first pattern region should also be of fixed size */
    char_index = 0;
    while char_index < pos_index {
        if (*multiword_items).input_pattern_masked[char_index as usize] != kMaskAaAlphabetBits {
            break;
        }
        char_index += 1;
    }
    if (*multiword_items).input_pattern_masked[char_index as usize] < 0 {
        second_index = char_index + 1;
        while second_index < pos_index {
            if (*multiword_items).input_pattern_masked[second_index as usize] > 0 {
                break;
            }
            second_index += 1;
        }
        while second_index < pos_index {
            (*multiword_items).input_pattern_masked[char_index as usize] =
                (*multiword_items).input_pattern_masked[second_index as usize];
            second_index += 1;
            char_index += 1;
        }
        pos_index = char_index;
    }

    local_pattern[(pos_index - 1) as usize] = 1;
    if (*pattern_blk).pattern_probability > 1.0 {
        (*pattern_blk).pattern_probability = 1.0;
    }

    char_index = 0;
    while char_index < pos_index {
        temp_input_pattern_masked[char_index as usize] =
            (*multiword_items).input_pattern_masked[char_index as usize];
        temp_pos_index = pos_index;
        char_index += 1;
    }
    pos_index = s_expand_pattern(
        (&raw mut (*multiword_items).input_pattern_masked).cast(),
        local_pattern.as_mut_ptr(),
        pos_index,
        PHI_MAX_PATTERN_LENGTH,
    );
    if pos_index == -1 || pos_index > PHI_BITS_PACKED_PER_WORD && is_dna != 0 {
        (*pattern_blk).flag_pattern_length = eVeryLong;
        s_pack_very_long_pattern(temp_input_pattern_masked.as_mut_ptr(), temp_pos_index, pattern_blk);
        char_index = 0;
        while char_index < temp_pos_index {
            (*multiword_items).input_pattern_masked[char_index as usize] =
                temp_input_pattern_masked[char_index as usize];
            char_index += 1;
        }
        (*(*multiword_items).extra_long_items).highest_place = temp_pos_index;
        if is_dna != 0 {
            s_init_dna_pattern(pattern_blk);
        }
        return 0;
    }
    if pos_index > PHI_BITS_PACKED_PER_WORD {
        (*pattern_blk).flag_pattern_length = eMultiWord;
        s_pack_long_pattern(pos_index, local_pattern.as_mut_ptr(), pattern_blk);
        return 0;
    }
    /*make a bit mask out of local pattern of length posIndex*/
    (*one_word_items).match_mask = s_pack_pattern(local_pattern.as_mut_ptr(), pos_index);

    which_positions_by_character = malloc(PHI_ASCII_SIZE as usize * size_of::<i32>()).cast();

    /*store for each character a bit mask of which positions
    that character can occur in*/
    char_index = 0;
    while char_index < BLASTAA_SIZE {
        this_mask = 0;
        char_set_mask = 0;
        while char_set_mask < pos_index as u32 {
            if 1i32 << char_index & (*multiword_items).input_pattern_masked[char_set_mask as usize] != 0 {
                this_mask |= 1i32 << char_set_mask;
            }
            char_set_mask += 1;
        }
        *which_positions_by_character.offset(char_index as isize) = this_mask;
        char_index += 1;
    }
    (*one_word_items).which_position_ptr = which_positions_by_character;
    if is_dna != 0 {
        s_init_dna_pattern(pattern_blk);
    }

    if wildcard_product > k_wildcard_threshold {
        blast_message_write(
            error_msg,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"Due to variable wildcards pattern is likely to occur too many times in a single sequence\n"
                .as_ptr(),
        );
    }

    return 0; /*return number of places for pattern representation*/
}

/// Deallocate memory for the PHI BLAST lookup table.
/// @param pattern_blk The structure to deallocate [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn sphi_pattern_search_blk_free(
    mut lut: *mut SPHIPatternSearchBlk,
) -> *mut SPHIPatternSearchBlk {
    if lut.is_null() {
        return null_mut();
    }

    if !(*lut).multi_word_items.is_null() {
        sfree!((*(*lut).multi_word_items).extra_long_items);
        sfree!((*(*lut).multi_word_items).dna_items);
        sfree!((*lut).multi_word_items);
    }
    if !(*lut).one_word_items.is_null() {
        if (*lut).flag_pattern_length != eVeryLong {
            /* For eVeryLong these are just pointers to another array. */
            sfree!((*(*lut).one_word_items).dna_items);
            sfree!((*(*lut).one_word_items).which_position_ptr);
        }
        sfree!((*lut).one_word_items);
    }

    sfree!((*lut).pattern);

    sfree!(lut);
    null_mut()
}

/// Implementation of the ScanSubject function for PHI BLAST.
/// @param lookup_wrap PHI BLAST lookup table [in]
/// @param query_blk Query sequence [in]
/// @param subject_blk Subject sequence [in]
/// @param offset_ptr Next offset in subject - set to end of sequence [out]
/// @param offset_pairs Starts and stops for pattern occurrences in subject [out]
/// @param array_size Not used.
/// @return Number of pattern occurrences found.
pub unsafe extern "C-unwind" fn phi_blast_scan_subject(
    lookup_wrap: *const LookupTableWrap,
    _query_blk: *const BLAST_SequenceBlk,
    subject_blk: *const BLAST_SequenceBlk,
    offset_ptr: *mut i32,
    offset_pairs: *mut BlastOffsetPair,
    _array_size: i32,
) -> i32 {
    let subject: *mut u8;
    let pattern_blk: *mut SPHIPatternSearchBlk;
    let mut index: i32;
    let mut count: i32 = 0;
    let twice_num_hits: i32;
    let mut hit_array: [i32; PHI_MAX_HIT as usize] = [0; PHI_MAX_HIT as usize];
    let k_is_dna: Boolean = ((*lookup_wrap).lut_type == ePhiNaLookupTable) as Boolean;

    debug_assert!((*lookup_wrap).lut_type == ePhiNaLookupTable || (*lookup_wrap).lut_type == ePhiLookupTable);

    pattern_blk = (*lookup_wrap).lut.cast();

    subject = (*subject_blk).sequence;
    /* It must be guaranteed that all pattern matches for a given
     * subject sequence are processed in one call to this function.
     */
    *offset_ptr = (*subject_blk).length;

    twice_num_hits =
        find_pattern_hits(hit_array.as_mut_ptr(), subject, (*subject_blk).length, k_is_dna, pattern_blk);

    index = 0;
    while index < twice_num_hits {
        (*offset_pairs.offset(count as isize)).phi_offsets.s_start = hit_array[(index + 1) as usize] as u32;
        (*offset_pairs.offset(count as isize)).phi_offsets.s_end = hit_array[index as usize] as u32;
        count += 1;
        index += 2;
    }
    count
}
