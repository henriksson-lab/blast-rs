//! Port of `include/algo/blast/core/phi_lookup.h` and `src/algo/blast/core/phi_lookup.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SIZE, IUPACNA_TO_NCBI4NA};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevWarning, kBlastMessageNoContext};
use crate::algo::blast::core::blast_options::{ePhiLookupTable, ePhiNaLookupTable};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_res_freq_free, blast_res_freq_new, blast_res_freq_std_comp};
use crate::algo::blast::core::blast_util::NCBI2NA_UNPACK_BASE;
use crate::algo::blast::core::c_array::{CText, TextRef};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_std::Boolean;
use crate::algo::blast::core::pattern::{PHI_ASCII_SIZE, PHI_BITS_PACKED_PER_WORD, PHI_BUF_SIZE, PHI_MAX_HIT, PHI_MAX_PATTERN_LENGTH, PHI_MAX_WORD_SIZE, PHI_MAX_WORDS_IN_PATTERN, SExtraLongPatternItems, SLongPatternItems, SPHIPatternSearchBlk, SShortPatternItems, eMultiWord, eOneWord, eVeryLong, find_pattern_hits};
use ncbi_toolkit::STR;
use ncbi_toolkit::c_number::{atoi, sscanf_int};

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
pub fn s_find_prefix_and_suffix_pos(
    s: &[i32; PHI_ASCII_SIZE as usize],
    mask: i32,
    mask2: i32,
    prefix_pos: &mut [u32; PHI_ASCII_SIZE as usize],
    suffix_pos: &mut [u32; PHI_ASCII_SIZE as usize],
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
        tmp = (s[a4 as usize] >> 1 | mask) & s[a3 as usize];
        /*what positions match a prefix of a4 followed by a3 followed by a2*/
        tmp = (tmp >> 1 | mask) & s[a2 as usize];
        /*what positions match a prefix of a4, a3, a2,a1*/
        prefix_pos[i as usize] = (mask2 & (tmp >> 1 | mask) & s[a1 as usize]) as u32;

        /*what positions match a suffix of a2, a1*/
        tmp = (s[a1 as usize] << 1 | mask_left_plus_one) & s[a2 as usize];
        /* what positions match a suffix of a3, a2, a1*/
        tmp = (tmp << 1 | mask_left_plus_one) & s[a3 as usize];
        /*what positions match a suffix of a4, a3, a2, a1*/
        suffix_pos[i as usize] =
            (((tmp << 1 | mask_left_plus_one) & s[a4 as usize]) << 1 | mask_left_plus_one) as u32;
        i += 1;
    }
}

/// Initialize mask and other arrays for DNA patterns.
/// @param pattern_blk The SPHIPatternSearchBlk structure to initialize [in][out]
pub extern "C-unwind" fn s_init_dna_pattern(pattern_blk: &mut SPHIPatternSearchBlk) {
    /*superimposed mask of one word in 4 adjacent positions*/
    let composite_mask = |mask: i32| mask + (mask >> 1) + (mask >> 2) + (mask >> 3);

    if pattern_blk.flag_pattern_length != eOneWord {
        let multiword_items = pattern_blk.multi_word_items.as_deref_mut().unwrap();
        let dna_items = multiword_items.dna_items.as_deref_mut().unwrap();
        for word_index in 0..multiword_items.num_words as usize {
            let mask1 = multiword_items.match_mask_l[word_index]; /*mask for one word in a set position*/
            s_find_prefix_and_suffix_pos(
                &multiword_items.sll[word_index],
                mask1,
                composite_mask(mask1),
                &mut dna_items.dn_aprefix_sll[word_index],
                &mut dna_items.dn_asuffix_sll[word_index],
            );
        }
    } else {
        /* C also sets the pointers to the two arrays, which aren't used here */
        let word_items = pattern_blk.one_word_items.as_deref_mut().unwrap();
        let dna_items = word_items.dna_items.as_deref_mut().unwrap();
        s_find_prefix_and_suffix_pos(
            word_items.which_position_ptr.as_deref().unwrap(),
            word_items.match_mask,
            composite_mask(word_items.match_mask),
            &mut dna_items.dn_awhich_prefix_positions,
            &mut dna_items.dn_awhich_suffix_positions,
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
pub fn s_expand_pattern(
    input_pattern_masked: &mut [i32],
    input_pattern: &mut [u8],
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
        this_place_masked = -input_pattern_masked[i as usize];
        if this_place_masked > 0 {
            /*represented variable wildcard*/
            input_pattern_masked[i as usize] = kMaskAaAlphabetBits;
            j = 0;
            while j < length {
                /*use this to keep track of pattern*/
                temp_pattern_mask[j as usize] = input_pattern_masked[j as usize];
                temp_pattern[j as usize] = input_pattern[j as usize];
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
                            input_pattern_masked[rec_return_value1 as usize] = kMaskAaAlphabetBits;
                            rec_return_value1 += 1;
                            if rec_return_value1 >= max_length {
                                return -1;
                            }
                            t += 1;
                        }
                    } else {
                        input_pattern_masked[rec_return_value1 as usize] =
                            temp_pattern_mask[k as usize];
                        input_pattern[rec_return_value1 as usize] = temp_pattern[k as usize];
                        rec_return_value1 += 1;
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
                    &mut input_pattern_masked[rec_return_value2 as usize..],
                    &mut input_pattern[rec_return_value2 as usize..],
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
pub fn s_pack_pattern(input_pattern: &[u8]) -> i32 {
    input_pattern.iter().enumerate().filter(|(_, c)| **c != 0).map(|(i, _)| 1i32 << i).sum()
}

/// Pack the bit representation of the inputPattern into
/// the array pattern_blk->match_maskL. Also packs
/// pattern_blk->bitPatternByLetter.
/// @param numPlaces Number of positions in inputPattern [in]
/// @param inputPattern Input pattern [in]
/// @param pattern_blk The structure containing pattern search
///                      information. [in] [out]
pub fn s_pack_long_pattern(num_places: i32, input_pattern: &[u8], pattern_blk: &mut SPHIPatternSearchBlk) {
    let multiword_items = pattern_blk.multi_word_items.as_deref_mut().unwrap();

    multiword_items.num_words = (num_places - 1) / PHI_BITS_PACKED_PER_WORD + 1;
    let words = 0..multiword_items.num_words as usize;

    for word_index in words.clone() {
        let first = word_index * PHI_BITS_PACKED_PER_WORD as usize;
        multiword_items.match_mask_l[word_index] = s_pack_pattern(&input_pattern[first..][..PHI_BITS_PACKED_PER_WORD as usize]);
    }
    for char_index in 0..BLASTAA_SIZE as usize {
        for word_index in words.clone() {
            let mut bit_pattern = 0; /*bit pattern for one word to pack*/
            for i in 0..PHI_BITS_PACKED_PER_WORD as usize {
                if 1i32 << char_index & multiword_items.input_pattern_masked[word_index * PHI_BITS_PACKED_PER_WORD as usize + i] != 0 {
                    bit_pattern |= 1i32 << i;
                }
            }
            multiword_items.bit_pattern_by_letter[char_index][word_index] = bit_pattern;
        }
    }
}

/// Return the number of 1 bits in the base 2 representation of a number a.
/// @param a Value to count bits in [in]
pub extern "C-unwind" fn s_num_of_one(mut a: i32) -> i32 {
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
pub fn s_pack_very_long_pattern(
    input_pattern_masked: &[i32],
    num_places_in_pattern: i32,
    pattern_blk: &mut SPHIPatternSearchBlk,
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
    let multiword_items = pattern_blk.multi_word_items.as_deref_mut().unwrap();

    /* Allocate the extra long pattern items structure. */
    let extra_items = multiword_items.extra_long_items.insert(Box::new(SExtraLongPatternItems {
        num_places_in_word: [0; PHI_MAX_WORDS_IN_PATTERN as usize],
        spacing: [0; PHI_MAX_WORDS_IN_PATTERN as usize],
        highest_place: 0,
        which_most_specific: 0,
    }));

    most_specific = 1.0;
    extra_items.which_most_specific = 0;
    pattern_word_probability = 1.0;
    place_index = 0;
    word_index = 0;
    place_in_word = 0;
    while place_index <= num_places_in_pattern {
        if place_index == num_places_in_pattern
            || input_pattern_masked[place_index as usize] < 0
            || place_in_word == PHI_BITS_PACKED_PER_WORD
        {
            multiword_items.match_mask_l[word_index as usize] = 1i32.wrapping_shl((place_in_word - 1) as u32);
            let one_word_sll = &mut multiword_items.sll[word_index as usize]; /*holds pattern_blk->SLL for one word*/
            char_index = 0;
            while char_index < BLASTAA_SIZE {
                one_word_mask = 0;
                place_in_word2 = 0;
                while place_in_word2 < place_in_word {
                    if 1i32 << char_index
                        & input_pattern_masked[(place_index - place_in_word + place_in_word2) as usize]
                        != 0
                    {
                        one_word_mask |= 1i32 << place_in_word2;
                    }
                    place_in_word2 += 1;
                }
                one_word_sll[char_index as usize] = one_word_mask;
                char_index += 1;
            }
            extra_items.num_places_in_word[word_index as usize] = place_in_word;
            if pattern_word_probability < most_specific {
                most_specific = pattern_word_probability;
                extra_items.which_most_specific = word_index;
            }
            extra_items.spacing[word_index as usize] = if place_index == num_places_in_pattern {
                0
            } else if input_pattern_masked[place_index as usize] < 0 {
                -input_pattern_masked[place_index as usize]
            } else {
                place_index -= 1;
                0
            };
            word_index += 1;
            place_in_word = -1;
            pattern_word_probability = 1.0;
        } else {
            pattern_word_probability *=
                s_num_of_one(input_pattern_masked[place_index as usize]) as f64 / BLASTAA_SIZE as f64;
        }
        place_index += 1;
        place_in_word += 1;
    }
    multiword_items.num_words = word_index;
}

/// Allocates the SPHIPatternSearchBlk structure.
pub fn s_pattern_search_items_init() -> Box<SPHIPatternSearchBlk> {
    Box::new(SPHIPatternSearchBlk {
        flag_pattern_length: eOneWord,
        pattern_probability: 1.0,
        min_pattern_match_length: 0,
        one_word_items: Some(Box::new(SShortPatternItems { match_mask: 0, which_position_ptr: None, dna_items: None })),
        multi_word_items: Some(Box::new(SLongPatternItems {
            num_words: 0,
            match_mask_l: [0; PHI_BUF_SIZE as usize],
            bit_pattern_by_letter: [[0; PHI_MAX_WORD_SIZE as usize]; PHI_ASCII_SIZE as usize],
            sll: [[0; PHI_ASCII_SIZE as usize]; PHI_MAX_WORDS_IN_PATTERN as usize],
            input_pattern_masked: [0; PHI_MAX_PATTERN_LENGTH as usize],
            dna_items: None,
            extra_long_items: None,
        })),
        num_patterns_db: 0,
        pattern: None,
    })
}

/// Convert the string representation of a PHIblast pattern to uppercase
/// @param pattern_in The input patter [in]
/// @param pattern_out The converted pattern [out]
/// @param length Length of the pattern [in]
pub fn s_make_pattern_upper_case(pattern_in: &[u8]) -> Vec<u8> {
    pattern_in.to_ascii_uppercase()
}

/// `sscanf(text, "%d,%d", &min, &max)`: what isn't there stays as it is
fn scan_range(text: &[u8], min: &mut i32, max: &mut i32) {
    let Some(n) = sscanf_int(text) else { return };
    *min = n as i32;
    let blanks = text.iter().take_while(|c| matches!(c, b' ' | b'\t'..=b'\r')).count();
    let digits = text[blanks + 1..].iter().take_while(|c| c.is_ascii_digit()).count();
    if let Some(b',') = text.get(blanks + 1 + digits) {
        *max = sscanf_int(&text[blanks + 2 + digits..]).map_or(*max, |n| n as i32);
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
pub unsafe fn sphi_pattern_search_blk_new(
    pattern_in: TextRef,
    is_dna: Boolean,
    sbp: *const BlastScoreBlk,
    pattern_blk_out: &mut Option<Box<SPHIPatternSearchBlk>>,
    error_msg: Option<&mut Vec<Blast_Message>>,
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
    let mut min_wildcard: i32 = 0;
    /*used for variable number of wildcard
    positions*/
    let mut max_wildcard: i32 = 0;
    let mut temp_pos_index: i32 = 0; /*temporary copy of posIndex*/
    /*local copy of parts of
    inputPatternMasked */
    let mut temp_input_pattern_masked: [i32; PHI_MAX_PATTERN_LENGTH as usize] =
        [0; PHI_MAX_PATTERN_LENGTH as usize];
    let mut next_char: u8; /*character occurring in pattern*/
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
    let k_order = if is_dna != 0 { &IUPACNA_TO_NCBI4NA } else { &AMINOACID_TO_NCBISTDAA };
    /* C reads before the table for a letter above 127 (BLAST-B051) */
    let k_order = |letter: u8| k_order.get(letter as usize).copied().unwrap_or(0);
    /* C reads on after the end if a bracket isn't closed (BLAST-B068) */
    let k_not_closed = c"Pattern has a bracket that is not closed";

    let pattern_blk = &mut **pattern_blk_out.insert(s_pattern_search_items_init());
    let multiword_items = pattern_blk.multi_word_items.as_deref_mut().unwrap();

    let mut prob = [0.0; PHI_ASCII_SIZE as usize];
    {
        let rfp = blast_res_freq_new(sbp);
        blast_res_freq_std_comp(sbp, rfp);
        let size = (*sbp).alphabet_size as usize;
        prob[..size].copy_from_slice(core::slice::from_raw_parts((*rfp).prob, size));
        /* Free the residue frequencies structure - it's no longer needed */
        blast_res_freq_free(rfp);
    }

    wildcard_product = 1;
    current_wildcard_product = 1;
    current_set_mask = 0;

    let pattern_length = pattern_in.get().count_bytes() as i32;
    if pattern_length >= PHI_MAX_PATTERN_LENGTH {
        let text = STR!("Pattern is too long (", pattern_length.to_string(), " but only ", PHI_MAX_PATTERN_LENGTH.to_string(), " supported)");
        blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, &CText::within(text, 1024));
        return -1;
    }

    let pattern = s_make_pattern_upper_case(pattern_in.get().to_bytes());
    pattern_blk.pattern = Some(pattern[..].into()); /* Save the copy here */
    let at = |i: i32| pattern.get(i as usize).copied().unwrap_or(0);
    /* where the next `end` is after `i` */
    let find = |i: i32, end: u8| pattern.get(i as usize + 1..)?.iter().position(|&c| c == end).map(|n| i + 1 + n as i32);

    /* Parse the pattern */
    char_index = 0;
    pos_index = 0;
    while char_index < pattern_length {
        next_char = at(char_index);
        if next_char == 0 || next_char == b'\r' || next_char == b'\n' {
            break;
        }
        if next_char == b'-'
            || next_char == b'.'
            || next_char == b'>'
            || next_char == b' '
            || next_char == b'<'
        {
            char_index += 1;
            continue; /*spacers that mean nothing*/
        }
        if next_char != b'[' && next_char != b'{' {
            /*not the start of a set of characters*/
            if next_char == b'x' || next_char == b'X' {
                /*wild-card character matches anything*/
                /* Next line checks to see if wild card is for multiple
                positions */
                if at(char_index + 1) == b'(' {
                    char_index += 1;
                    second_index = char_index;
                    /* Find end of description of how many positions are
                    wildcarded will look like x(2) or x(2,5) */
                    while at(second_index) != b',' && at(second_index) != b')' && at(second_index) != 0 {
                        second_index += 1;
                    }
                    if at(second_index) == 0 {
                        blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, k_not_closed);
                        return -1;
                    }
                    if at(second_index) == b')' {
                        /* Fixed number of positions wildcarded*/
                        char_index -= 1;
                        /* Wildcard, so all characters are allowed*/
                        char_set_mask = kMaskAaAlphabetBits as u32;
                        position_probability = 1.0;
                    } else {
                        /*variable number of positions wildcarded*/
                        char_index += 1;
                        scan_range(&pattern[char_index as usize..], &mut min_wildcard, &mut max_wildcard);
                        max_wildcard = max_wildcard.wrapping_sub(min_wildcard);
                        current_wildcard_product = current_wildcard_product.wrapping_mul(max_wildcard.wrapping_add(1));
                        if current_wildcard_product > wildcard_product {
                            wildcard_product = current_wildcard_product;
                        }
                        pattern_blk.min_pattern_match_length = pattern_blk.min_pattern_match_length.wrapping_add(min_wildcard);
                        for _ in 0..min_wildcard {
                            /*use one position each for the minimum number of
                            wildcard spaces required */
                            multiword_items.input_pattern_masked[pos_index as usize] = kMaskAaAlphabetBits;
                            pos_index += 1;
                            if pos_index >= PHI_MAX_PATTERN_LENGTH {
                                blast_message_write(
                                    error_msg,
                                    eBlastSevWarning,
                                    kBlastMessageNoContext,
                                    c"Pattern too long",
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
                            multiword_items.input_pattern_masked[pos_index as usize] = -max_wildcard;
                            pos_index += 1;
                            pattern_blk.pattern_probability *= max_wildcard as f64;
                        }
                        /* Now skip over wildcard description with the i index */
                        let Some(end) = find(char_index, b')') else {
                            blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, k_not_closed);
                            return -1;
                        };
                        char_index = end;
                        char_index += 1;
                        continue;
                    }
                } else {
                    /*wild card is for one position only*/
                    char_set_mask = kMaskAaAlphabetBits as u32;
                    position_probability = 1.0;
                }
            } else {
                if next_char == b'U' {
                    /*look for special U character*/
                    char_set_mask = (kMaskAaAlphabetBits * 2 + 1) as u32;
                    position_probability = 1.0;
                } else {
                    /*exactly one character matches*/
                    prev_set_mask = current_set_mask;
                    char_set_mask = (1i32 << k_order(next_char)) as u32;
                    current_set_mask = char_set_mask as i32;
                    if prev_set_mask & current_set_mask == 0 {
                        /* Character sets don't overlap */
                        current_wildcard_product = 1;
                    }
                    position_probability = prob[k_order(next_char) as usize];
                }
            }
        } else {
            if next_char == b'[' {
                /*start of a set of characters allowed*/
                char_set_mask = 0;
                position_probability = 0.0;
                /*For each character in the set add it to the mask and
                add its probability to positionProbability*/
                while {
                    next_char = { char_index += 1; at(char_index) };
                    next_char != b']'
                } {
                    /*end of set*/
                    if next_char < b'A' || next_char > b'Z' || next_char == 0 {
                        blast_message_write(
                            error_msg,
                            eBlastSevWarning,
                            kBlastMessageNoContext,
                            c"pattern description has a non-alphabeticcharacter inside a bracket",
                        );

                        return -1;
                    }
                    char_set_mask = char_set_mask | (1i32 << k_order(next_char)) as u32;
                    position_probability += prob[k_order(next_char) as usize];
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
                    next_char = { char_index += 1; at(char_index) };
                    next_char != b'}'
                } {
                    if next_char == 0 {
                        blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, k_not_closed);
                        return -1;
                    }
                    /*end of set*/
                    char_set_mask = char_set_mask
                        - (char_set_mask & (1i32 << k_order(next_char)) as u32);
                    position_probability -= prob[k_order(next_char) as usize];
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
        if at(char_index + 1) == b'(' {
            /*read opening paren*/
            char_index += 1;
            char_index += 1;
            num_identical = atoi(pattern.get(char_index as usize..).unwrap_or_default()); /*get number of positions*/
            pattern_blk.min_pattern_match_length = pattern_blk.min_pattern_match_length.wrapping_add(num_identical);
            let Some(end) = find(char_index, b')') else {
                blast_message_write(error_msg, eBlastSevWarning, kBlastMessageNoContext, k_not_closed);
                return -1;
            };
            char_index = end; /*skip over piece in pattern*/
            for _ in 0..num_identical {
                if pos_index == PHI_MAX_PATTERN_LENGTH {
                    break; // the message is below; C writes after the end (BLAST-B069)
                }
                /*set up mask for these positions*/
                multiword_items.input_pattern_masked[pos_index as usize] = char_set_mask as i32;
                pos_index += 1;
                pattern_blk.pattern_probability *= position_probability;
            }
        } else {
            /*specification is for one posiion only*/
            multiword_items.input_pattern_masked[pos_index as usize] = char_set_mask as i32;
            pos_index += 1;
            pattern_blk.min_pattern_match_length += 1;
            pattern_blk.pattern_probability *= position_probability;
        }
        if pos_index >= PHI_MAX_PATTERN_LENGTH {
            blast_message_write(
                error_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"Pattern is too long",
            );
            return -1;
        }
        char_index += 1;
    }

    /* Pattern should not end in a variable region */
    while pos_index > 0 && multiword_items.input_pattern_masked[(pos_index - 1) as usize] < 0 {
        pos_index -= 1;
    }

    /* The first pattern region should also be of fixed size */
    char_index = 0;
    while char_index < pos_index {
        if multiword_items.input_pattern_masked[char_index as usize] != kMaskAaAlphabetBits {
            break;
        }
        char_index += 1;
    }
    if multiword_items.input_pattern_masked[char_index as usize] < 0 {
        second_index = char_index + 1;
        while second_index < pos_index {
            if multiword_items.input_pattern_masked[second_index as usize] > 0 {
                break;
            }
            second_index += 1;
        }
        while second_index < pos_index {
            multiword_items.input_pattern_masked[char_index as usize] =
                multiword_items.input_pattern_masked[second_index as usize];
            second_index += 1;
            char_index += 1;
        }
        pos_index = char_index;
    }

    if pos_index > 0 { // C writes before the array for a pattern without letters
        local_pattern[(pos_index - 1) as usize] = 1;
    }
    if pattern_blk.pattern_probability > 1.0 {
        pattern_blk.pattern_probability = 1.0;
    }

    char_index = 0;
    while char_index < pos_index {
        temp_input_pattern_masked[char_index as usize] =
            multiword_items.input_pattern_masked[char_index as usize];
        temp_pos_index = pos_index;
        char_index += 1;
    }
    pos_index = s_expand_pattern(
        &mut multiword_items.input_pattern_masked,
        &mut local_pattern,
        pos_index,
        PHI_MAX_PATTERN_LENGTH,
    );
    if pos_index == -1 || pos_index > PHI_BITS_PACKED_PER_WORD && is_dna != 0 {
        pattern_blk.flag_pattern_length = eVeryLong;
        s_pack_very_long_pattern(&temp_input_pattern_masked, temp_pos_index, pattern_blk);
        let multiword_items = pattern_blk.multi_word_items.as_deref_mut().unwrap();
        multiword_items.input_pattern_masked[..temp_pos_index as usize].copy_from_slice(&temp_input_pattern_masked[..temp_pos_index as usize]);
        multiword_items.extra_long_items.as_deref_mut().unwrap().highest_place = temp_pos_index;
        if is_dna != 0 {
            s_init_dna_pattern(pattern_blk);
        }
        return 0;
    }
    if pos_index > PHI_BITS_PACKED_PER_WORD {
        pattern_blk.flag_pattern_length = eMultiWord;
        s_pack_long_pattern(pos_index, &local_pattern, pattern_blk);
        return 0;
    }

    /* Which positions can a character occur in for short patterns*/
    let mut which_positions_by_character = Box::new([0i32; PHI_ASCII_SIZE as usize]);
    /*store for each character a bit mask of which positions
    that character can occur in*/
    for (char_index, this_mask) in which_positions_by_character[..BLASTAA_SIZE as usize].iter_mut().enumerate() {
        for (place, set) in multiword_items.input_pattern_masked[..pos_index as usize].iter().enumerate() {
            if 1i32 << char_index & set != 0 {
                *this_mask |= 1i32 << place;
            }
        }
    }
    let one_word_items = pattern_blk.one_word_items.as_deref_mut().unwrap();
    /*make a bit mask out of local pattern of length posIndex*/
    one_word_items.match_mask = s_pack_pattern(&local_pattern[..pos_index as usize]);
    one_word_items.which_position_ptr = Some(which_positions_by_character);
    if is_dna != 0 {
        s_init_dna_pattern(pattern_blk);
    }

    if wildcard_product > k_wildcard_threshold {
        blast_message_write(
            error_msg,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"Due to variable wildcards pattern is likely to occur too many times in a single sequence\n",
        );
    }

    return 0; /*return number of places for pattern representation*/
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
    let mut hit_array: [i32; PHI_MAX_HIT as usize] = [0; PHI_MAX_HIT as usize];
    let k_is_dna: Boolean = ((*lookup_wrap).lut_type == ePhiNaLookupTable) as Boolean;

    debug_assert!((*lookup_wrap).lut_type == ePhiNaLookupTable || (*lookup_wrap).lut_type == ePhiLookupTable);

    let pattern_blk = &*(*lookup_wrap).lut.cast::<SPHIPatternSearchBlk>();

    let length = (*subject_blk).length;
    let bytes = if k_is_dna != 0 { (length + 3) / 4 } else { length };
    let subject = core::slice::from_raw_parts((*subject_blk).sequence, bytes as usize);
    /* It must be guaranteed that all pattern matches for a given
     * subject sequence are processed in one call to this function.
     */
    *offset_ptr = length;

    let twice_num_hits = find_pattern_hits(&mut hit_array, subject, length, k_is_dna, pattern_blk);

    for (count, hit) in hit_array[..twice_num_hits as usize].chunks_exact(2).enumerate() {
        (*offset_pairs.add(count)).phi_offsets.s_start = hit[1] as u32;
        (*offset_pairs.add(count)).phi_offsets.s_end = hit[0] as u32;
    }
    twice_num_hits / 2
}
