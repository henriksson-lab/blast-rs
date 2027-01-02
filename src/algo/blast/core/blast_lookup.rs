//! Port of `include/algo/blast/core/blast_lookup.h` and `src/algo/blast/core/blast_lookup.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc};
use crate::algo::blast::core::c_array::Zeros;

// ===== include/algo/blast/core/blast_lookup.h =====

/// number of BYTES in 'native' type.
pub const PV_ARRAY_BYTES: i32 = 4;

/// bits-to-shift from lookup_index to pv_array index.
pub const PV_ARRAY_BTS: i32 = 5;

/// amount to mask off.
pub const PV_ARRAY_MASK: i32 = 31;

/// Set the bit at position 'index' in the PV array bitfield within 'lookup'
#[inline(always)]
pub unsafe fn PV_SET(lookup: *mut u32, index: i64, shift: i32) {
    *lookup.offset((index >> shift) as isize) |= 1u32 << (index & PV_ARRAY_MASK as i64);
}

/// Test the bit at position 'index' in the PV array bitfield within 'lookup'
#[inline(always)]
pub unsafe fn PV_TEST(lookup: *mut u32, index: i64, shift: i32) -> u32 {
    *lookup.offset((index >> shift) as isize) & (1u32 << (index & PV_ARRAY_MASK as i64))
}

/// Given a word, compute its index value from scratch.
///
/// @param wordsize length of the word, in residues [in]
/// @param charsize length of one residue, in bits [in]
/// @param word pointer to the beginning of the word [in]
/// @return the computed index value
#[inline]
pub unsafe extern "C-unwind" fn compute_table_index(wordsize: i32, charsize: i32, word: *const u8) -> i32 {
    let mut i: i32;
    let mut index: i32 = 0;

    i = 0;
    while i < wordsize {
        index = index << charsize | *word.offset(i as isize) as i32;
        i += 1;
    }

    index
}

/// Given a word, compute its index value, reusing a previously
///  computed index value.
///
/// @param wordsize length of the word - 1, in residues [in]
/// @param charsize length of one residue, in bits [in]
/// @param mask value used to mask the index so that only the bottom wordsize * charsize bits remain [in]
/// @param word pointer to the beginning of the word [in]
/// @param index the current value of the index [in]
/// @return the computed index value
#[inline]
pub unsafe extern "C-unwind" fn compute_table_index_incremental(
    wordsize: i32,
    charsize: i32,
    mask: i32,
    word: *const u8,
    index: i32,
) -> i32 {
    (index << charsize | *word.offset((wordsize - 1) as isize) as i32) & mask
}

/// Thin backbone cell for nucleotide lookup table with hashed words
#[repr(C)]
#[derive(Default)]
pub struct BackboneCell {
    pub word: u32,
    pub offset: i32,
    pub num_offsets: i32,
    pub next: Option<Box<BackboneCell>>,
}

// SAFETY: numbers, and no next one
unsafe impl Zeros for BackboneCell {}

/// Hash function type for the lookup table
pub type TNaLookupHashFunction = Option<unsafe extern "C-unwind" fn(*const u8, u32) -> u32>;

/// Add a single query offset to a generic lookup table
///
/// @param backbone The current list of hashtable cells [in][out]
/// @param wordsize Number of letters in a word [in]
/// @param charsize Number of bits in one letter [in]
/// @param seq pointer to the beginning of the word [in]
/// @param query_offset the offset in the query where the word occurs [in]
///
/// A chain knows its length, which the original stores in its first two elements
pub unsafe fn blast_lookup_add_word_hit(
    backbone: &mut [Vec<i32>],
    wordsize: i32,
    charsize: i32,
    seq: *const u8,
    query_offset: i32,
) {
    /* compute the backbone cell to update */
    let index: i32 = compute_table_index(wordsize, charsize, seq);

    /* add the hit */
    backbone[index as usize].push(query_offset);
}

/// Add all applicable query offsets to a generic lookup table
///
/// @param backbone The current list of hashtable cells [in][out]
/// @param word_length Number of letters in a word [in]
/// @param charsize Number of bits in one letter [in]
/// @param lut_word_length Width of the lookup table in letters
///                      (must be <= word_length) [in]
/// @param query The query sequence [in]
/// @param locations What locations on the query sequence to index? [in]
pub unsafe fn blast_lookup_index_query_exact_matches(
    backbone: &mut [Vec<i32>],
    word_length: i32,
    charsize: i32,
    lut_word_length: i32,
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
) {
    let mut loc: Option<&BlastSeqLoc>;
    let mut offset: i32;
    let mut seq: *const u8;
    let mut word_target: *const u8;
    let invalid_mask: u8 = (0xffi32 << charsize) as u8;

    loc = locations;
    while let Some(here) = loc {
        let from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right;

        /* if this location is too small to fit a complete word, skip the
        location */
        if word_length > to - from + 1 {
            loc = here.next.as_deref();
            continue;
        }

        /* Indexing proceeds from the start point to the last offset
        such that a full lookup table word can be created. word_target
        points to the letter beyond which indexing is allowed */
        seq = query.sequence.as_ptr().offset(from as isize);
        word_target = seq.offset(lut_word_length as isize);

        offset = from;
        while offset <= to {
            if seq >= word_target {
                blast_lookup_add_word_hit(
                    backbone,
                    lut_word_length,
                    charsize,
                    seq.offset(-(lut_word_length as isize)),
                    offset - lut_word_length,
                );
            }

            /* if the current word contains an ambiguity, skip all the
            words that would contain that ambiguity */
            if *seq & invalid_mask != 0 {
                word_target = seq.offset(lut_word_length as isize).add(1);
            }
            offset += 1;
            seq = seq.add(1);
        }

        /* handle the last word, without loading *seq */
        if seq >= word_target {
            blast_lookup_add_word_hit(
                backbone,
                lut_word_length,
                charsize,
                seq.offset(-(lut_word_length as isize)),
                offset - lut_word_length,
            );
        }
        loc = here.next.as_deref();
    }
}

pub extern "C-unwind" fn backbone_cell_new(word: u32, offset: i32) -> Box<BackboneCell> {
    let mut cell = Box::new(BackboneCell::default());
    backbone_cell_init(&mut cell, word, offset);
    cell
}

/// Initialize an olready allocated cell for a given word and offset
/// @param cell Pointer to allocated cell [in|out]
/// @param word Nucleotide word in 2na [in]
/// @param offset Offset for the word [in]
pub extern "C-unwind" fn backbone_cell_init(cell: &mut BackboneCell, word: u32, offset: i32) -> i32 {
    cell.word = word;
    cell.offset = offset;
    cell.num_offsets = 1;

    0
}

pub unsafe fn s_add_word_hit(
    backbone: &mut [BackboneCell],
    offsets: &mut [i32],
    wordsize: i32,
    charsize: i32,
    seq: *const u8,
    mut offset: i32,
    hash_func: TNaLookupHashFunction,
    mask: u32,
    pv_array: *mut u32,
) -> i16 {
    let mut large_index: u32;
    let index: i64;
    let mut i: i32;

    /* convert a sequence from 4NA to 2NA */
    large_index = 0;
    i = 0;
    while i < wordsize {
        large_index = large_index << charsize | *seq.offset(i as isize) as u32;
        i += 1;
    }

    /* if filtering by database word count, then do not add words
    that do not appear in the database or appear to many times */
    if !pv_array.is_null()
        && *pv_array.add((large_index >> PV_ARRAY_BTS) as usize)
            & 1u32 << (large_index & PV_ARRAY_MASK as u32)
            == 0
    {
        return 0;
    }

    index = (hash_func.unwrap_unchecked())((&raw mut large_index).cast(), mask) as i64;

    /* offset zero indicates end of offset list, so we are storing offset + 1
    values */
    offset += 1;

    /* if the hash table entry is emtpy, initialize a new cell */
    let mut b = &mut backbone[index as usize];
    if b.num_offsets == 0 {
        backbone_cell_init(b, large_index, offset);
    } else {
        /* otherwise check if the word was already added */
        while b.next.is_some() && b.word != large_index {
            b = b.next.as_deref_mut().unwrap();
        }

        /* if word was already added, add the new offset to an existing cell */
        if b.word == large_index {
            /* word offsets are all sored in a linear array where next offset =
            offsets[current offset] until offset is zero (similarily to
            next_pos array in MBLookupTable) */
            debug_assert!(offsets[offset as usize] == 0);
            offsets[offset as usize] = b.offset;
            b.offset = offset;
            b.num_offsets += 1;
        } else {
            /* otherwise creare a new cell */
            b.next = Some(backbone_cell_new(large_index, offset));
        }
    }

    0
}

/// Add all applicable query offsets to a hashed lookup table
///
/// @param backbone The current list of hashtable cells [in][out]
/// @param word_length Number of letters in a word [in]
/// @param charsize Number of bits in one letter [in]
/// @param lut_word_length Width of the lookup table in letters
///                      (must be <= word_length) [in]
/// @param query The query sequence [in]
/// @param locations What locations on the query sequence to index? [in]
/// @param hash_func Hash function for words in 2na [in]
/// @param pv_array A bit fields with bits set for words that are to be included
///                 in the lookup table. Must be 1 bit per word. [in]
pub unsafe fn blast_hash_lookup_index_query_exact_matches(
    backbone: &mut [BackboneCell],
    offsets: &mut [i32],
    word_length: i32,
    charsize: i32,
    lut_word_length: i32,
    query: &BLAST_SequenceBlk,
    locations: Option<&BlastSeqLoc>,
    hash_func: TNaLookupHashFunction,
    mask: u32,
    pv_array: *mut u32,
) {
    let mut loc: Option<&BlastSeqLoc>;
    let mut offset: i32;
    let mut seq: *const u8;
    let mut word_target: *const u8;
    let invalid_mask: u8 = (0xffi32 << charsize) as u8;

    loc = locations;
    while let Some(here) = loc {
        let from: i32 = here.ssr.left;
        let to: i32 = here.ssr.right;

        /* if this location is too small to fit a complete word, skip the
        location */
        if word_length > to - from + 1 {
            loc = here.next.as_deref();
            continue;
        }

        /* Indexing proceeds from the start point to the last offset
        such that a full lookup table word can be created. word_target
        points to the letter beyond which indexing is allowed */
        seq = query.sequence.as_ptr().offset(from as isize);
        word_target = seq.offset(lut_word_length as isize);

        offset = from;
        while offset <= to {
            if seq >= word_target {
                s_add_word_hit(
                    backbone,
                    offsets,
                    lut_word_length,
                    charsize,
                    seq.offset(-(lut_word_length as isize)),
                    offset - lut_word_length,
                    hash_func,
                    mask,
                    pv_array,
                );
            }

            /* if the current word contains an ambiguity, skip all the
            words that would contain that ambiguity */
            if *seq & invalid_mask != 0 {
                word_target = seq.offset(lut_word_length as isize).add(1);
            }
            offset += 1;
            seq = seq.add(1);
        }

        /* handle the last word, without loading *seq */
        if seq >= word_target {
            s_add_word_hit(
                backbone,
                offsets,
                lut_word_length,
                charsize,
                seq.offset(-(lut_word_length as isize)),
                offset - lut_word_length,
                hash_func,
                mask,
                pv_array,
            );
        }
        loc = here.next.as_deref();
    }
}
