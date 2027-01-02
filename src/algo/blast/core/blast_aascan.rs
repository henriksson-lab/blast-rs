//! Port of `include/algo/blast/core/blast_aascan.h` and `src/algo/blast/core/blast_aascan.c` (NCBI BLAST+ 2.17.0).

use std::ptr::null;
use std::slice::from_raw_parts;
use crate::algo::blast::core::c_array::array_ptr;
use crate::algo::blast::core::blast_aalookup::{AA_HITS_PER_CELL, AaLookupBackboneCell, AaLookupSmallboneCell, BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable, COMPRESSED_HITS_CELL_MASK, COMPRESSED_HITS_PER_BACKBONE_CELL, COMPRESSED_HITS_PER_OVERFLOW_CELL, COMPRESSED_OVERFLOW_HEAD, CompressedLookupBackboneCell, CompressedOverflowCell, NO_OVERFLOW_CELL, RPSBackboneCell, RPSBucket, RPS_BUCKET_SIZE, RPS_HITS_PER_CELL, eBackbone, eSmallbone, s_compute_compressed_index};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_ARRAY_MASK, PV_TEST, compute_table_index, compute_table_index_incremental};
use crate::algo::blast::core::blast_options::{eAaLookupTable, eCompressedAaLookupTable, eRPSLookupTable};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::masksubj::s_determine_scanning_offsets;

// ===== include/algo/blast/core/blast_aascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TAaScanSubjectFunction = Option<unsafe extern "C-unwind" fn(&LookupTableWrap, &BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32>;

/// Scans the subject sequence from "offset" to the end of the sequence.
/// Copies at most array_size hits.
/// Returns the number of hits found.
/// If there isn't enough room to copy all the hits, return early, and update
/// "offset".
///
/// @param lookup_wrap the lookup table [in]
/// @param subject the subject sequence [in]
/// @param offset_pairs Array to which hits will be copied [out]
/// @param array_size length of the offset arrays [in]
/// @return The number of hits found.
pub unsafe extern "C-unwind" fn s_blast_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    array_size: i32,
    s_range: *mut i32,
) -> i32 {
    let mut index: i32;
    let mut s: *const u8 = null();
    let mut s_first: *const u8 = null();
    let mut s_last: *const u8 = null();
    /* number of hits found for a given subject
    offset */
    let mut numhits: i32 = 0;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let pv: *mut u32;
    let lookup: &BlastAaLookupTable;
    let bbc: *const AaLookupBackboneCell;
    let ovfl: *const i32;
    let word_length: i32;

    debug_assert!(lookup_wrap.lut_type() == eAaLookupTable);
    lookup = lookup_wrap.table();
    debug_assert!((*lookup).bone_type() == eBackbone);
    pv = array_ptr(&(*lookup).pv);
    let (thick_backbone, overflow) = (*lookup).bones();
    bbc = thick_backbone.as_ptr();
    ovfl = overflow.as_ptr();
    word_length = (*lookup).word_length;
    let charsize = (*lookup).charsize;
    let mask = (*lookup).mask;
    /// Words that are looked up before their hits are copied
    const BLOCK: usize = 128;

    while s_determine_scanning_offsets(subject, word_length, word_length, s_range) != 0 {
        s_first = (*subject).sequence.as_ptr().offset(*s_range.add(1) as isize);
        s_last = (*subject).sequence.as_ptr().offset(*s_range.add(2) as isize);

        /* prime the index */
        index = compute_table_index(word_length - 1, charsize, from_raw_parts(s_first, (word_length - 1) as usize));

        s = s_first;
        /* Not as in the original: first the words with hits are collected without a branch for each word, which often
        would be mispredicted, and then their hits are copied. */
        while s <= s_last {
            let block: *const u8 = s;
            let mut words: [(i32, u32); BLOCK] = [(0, 0); BLOCK];
            let mut num_words: usize = 0;
            let count = (s_last.offset_from(s) + 1).min(BLOCK as isize) as usize;
            let mut k: usize = 0;
            while k < count {
                /* compute the index value */
                index = compute_table_index_incremental(word_length, charsize, mask, block.add(k), index);
                *words.get_unchecked_mut(num_words) = (index, k as u32);
                num_words += (*pv.offset((index >> PV_ARRAY_BTS) as isize) >> (index & PV_ARRAY_MASK) & 1) as usize;
                k += 1;
            }

            k = 0;
            while k < num_words {
                let (index, offset) = *words.get_unchecked(k);
                s = block.add(offset as usize);
                numhits = (*bbc.offset(index as isize)).num_used;

                debug_assert!(numhits != 0);

                /* ...and there is enough space in the destination array, */
                if numhits <= array_size - totalhits {
                    /* ...then copy the hits to the destination */
                    let s_off = s.offset_from((*subject).sequence.as_ptr()) as u32;
                    let dest = offset_pairs.offset(totalhits as isize);
                    if numhits <= AA_HITS_PER_CELL && AA_HITS_PER_CELL <= array_size - totalhits {
                        /* hits live in thick_backbone; all places of the cell are copied, whether used or not */
                        let src: *const i32 = (&raw const (*bbc.offset(index as isize)).payload.entries).cast();
                        let mut i: usize = 0;
                        while i < AA_HITS_PER_CELL as usize {
                            (*dest.add(i)).qs_offsets.q_off = *src.add(i) as u32;
                            (*dest.add(i)).qs_offsets.s_off = s_off;
                            i += 1;
                        }
                    } else {
                        let src: *const i32 = if numhits <= AA_HITS_PER_CELL {
                            (&raw const (*bbc.offset(index as isize)).payload.entries).cast()
                        } else {
                            /* hits live in overflow array */
                            ovfl.offset((*bbc.offset(index as isize)).payload.overflow_cursor as isize)
                        };
                        let mut i: usize = 0;
                        while i < numhits as usize {
                            (*dest.add(i)).qs_offsets.q_off = *src.add(i) as u32;
                            (*dest.add(i)).qs_offsets.s_off = s_off;
                            i += 1;
                        }
                    }
                    totalhits += numhits;
                } else {
                    /* not enough space in the destination array; return early */
                    *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
                    return totalhits;
                }
                k += 1;
            }
            s = block.add(count);
        } /* end for */
        *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
    } /* end while */

    /* if we get here, we fell off the end of the sequence */
    totalhits
}

/// same function for small lookup table
pub unsafe extern "C-unwind" fn s_blast_small_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    array_size: i32,
    s_range: *mut i32,
) -> i32 {
    let mut index: i32;
    let mut s: *const u8 = null();
    let mut s_first: *const u8 = null();
    let mut s_last: *const u8 = null();
    /* number of hits found for a given subject
    offset */
    let mut numhits: i32 = 0;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let pv: *mut u32;
    let lookup: &BlastAaLookupTable;
    let bbc: *const AaLookupSmallboneCell;
    let ovfl: *const u16;
    let word_length: i32;

    debug_assert!(lookup_wrap.lut_type() == eAaLookupTable);
    lookup = lookup_wrap.table();
    debug_assert!((*lookup).bone_type() == eSmallbone);
    pv = array_ptr(&(*lookup).pv);
    let (thick_backbone, overflow) = (*lookup).bones();
    bbc = thick_backbone.as_ptr();
    ovfl = overflow.as_ptr();
    word_length = (*lookup).word_length;
    let charsize = (*lookup).charsize;
    let mask = (*lookup).mask;
    /// Words that are looked up before their hits are copied
    const BLOCK: usize = 128;

    while s_determine_scanning_offsets(subject, word_length, word_length, s_range) != 0 {
        s_first = (*subject).sequence.as_ptr().offset(*s_range.add(1) as isize);
        s_last = (*subject).sequence.as_ptr().offset(*s_range.add(2) as isize);

        /* prime the index */
        index = compute_table_index(word_length - 1, charsize, from_raw_parts(s_first, (word_length - 1) as usize));

        s = s_first;
        /* Not as in the original: first the words with hits are collected without a branch for each word, which often
        would be mispredicted, and then their hits are copied. */
        while s <= s_last {
            let block: *const u8 = s;
            let mut words: [(i32, u32); BLOCK] = [(0, 0); BLOCK];
            let mut num_words: usize = 0;
            let count = (s_last.offset_from(s) + 1).min(BLOCK as isize) as usize;
            let mut k: usize = 0;
            while k < count {
                /* compute the index value */
                index = compute_table_index_incremental(word_length, charsize, mask, block.add(k), index);
                *words.get_unchecked_mut(num_words) = (index, k as u32);
                num_words += (*pv.offset((index >> PV_ARRAY_BTS) as isize) >> (index & PV_ARRAY_MASK) & 1) as usize;
                k += 1;
            }

            k = 0;
            while k < num_words {
                let (index, offset) = *words.get_unchecked(k);
                s = block.add(offset as usize);
                numhits = (*bbc.offset(index as isize)).num_used as i32;

                debug_assert!(numhits != 0);

                /* ...and there is enough space in the destination array, */
                if numhits <= array_size - totalhits {
                    /* ...then copy the hits to the destination */
                    let s_off = s.offset_from((*subject).sequence.as_ptr()) as u32;
                    let dest = offset_pairs.offset(totalhits as isize);
                    if numhits <= AA_HITS_PER_CELL && AA_HITS_PER_CELL <= array_size - totalhits {
                        /* hits live in thick_backbone; all places of the cell are copied, whether used or not */
                        let src: *const u16 = (&raw const (*bbc.offset(index as isize)).payload.entries).cast();
                        let mut i: usize = 0;
                        while i < AA_HITS_PER_CELL as usize {
                            (*dest.add(i)).qs_offsets.q_off = *src.add(i) as u32;
                            (*dest.add(i)).qs_offsets.s_off = s_off;
                            i += 1;
                        }
                    } else {
                        let src: *const u16 = if numhits <= AA_HITS_PER_CELL {
                            (&raw const (*bbc.offset(index as isize)).payload.entries).cast()
                        } else {
                            /* hits live in overflow array */
                            ovfl.offset((*bbc.offset(index as isize)).payload.overflow_cursor as isize)
                        };
                        let mut i: usize = 0;
                        while i < numhits as usize {
                            (*dest.add(i)).qs_offsets.q_off = *src.add(i) as u32;
                            (*dest.add(i)).qs_offsets.s_off = s_off;
                            i += 1;
                        }
                    }
                    totalhits += numhits;
                } else {
                    /* not enough space in the destination array; return early */
                    *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
                    return totalhits;
                }
                k += 1;
            }
            s = block.add(count);
        } /* end for */
        *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
    } /* end while */
    /* if we get here, we fell off the end of the sequence */
    totalhits
}

/// Scans the subject sequence from "offset" to the end of the sequence,
/// assuming a compressed protein alphabet
/// Copies at most array_size hits.
/// Returns the number of hits found.
/// If there isn't enough room to copy all the hits, return early, and update
/// "offset".
///
/// @param lookup_wrap the lookup table [in]
/// @param subject the subject sequence [in]
/// @param offset the offset in the subject at which to begin scanning [in/out]
/// @param offset_pairs Array to which hits will be copied [out]
/// @param array_size length of the offset arrays [in]
/// @return The number of hits found.
pub unsafe extern "C-unwind" fn s_blast_compressed_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    array_size: i32,
    s_range: *mut i32,
) -> i32 {
    let mut index: i32 = 0;
    let mut preshift: i32; /* used for 2-stage index calculation */
    let mut s: *const u8 = null();
    let mut s_first: *const u8 = null();
    let mut s_last: *const u8 = null();
    let mut numhits: i32 = 0; /* number of hits found for one subject offset */
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let mut pv: *mut u32;
    let mut pv_array_bts: i32;
    let lookup: &BlastCompressedAaLookupTable;

    let word_length: i32;
    let mut recip: i32; /* reciprocal of compressed word size */
    let mut scaled_compress_table: *mut i32;
    let mut skip: i32 = 0; /* skip counter - how many letters left to skip*/
    let mut next_char: u8; /* prefetch variable */
    let mut compressed_char: i32; /* translated letter */
    let mut compressed_alphabet_size: i32;

    debug_assert!(lookup_wrap.lut_type() == eCompressedAaLookupTable);
    lookup = lookup_wrap.table();
    word_length = (*lookup).word_length;
    /// Words that are looked up before their hits are copied
    const BLOCK: usize = 128;

    while s_determine_scanning_offsets(subject, word_length, word_length, s_range) != 0 {
        s_first = (*subject).sequence.as_ptr().offset(*s_range.add(1) as isize);
        s_last = (*subject).sequence.as_ptr().offset(*s_range.add(2) as isize);

        compressed_alphabet_size = (*lookup).compressed_alphabet_size;
        scaled_compress_table = array_ptr(&(*lookup).scaled_compress_table);
        recip = (*lookup).reciprocal_alphabet_size;
        pv = array_ptr(&(*lookup).pv);
        pv_array_bts = (*lookup).pv_array_bts;

        /* prime the index */
        s = s_first;
        while s <= s_last {
            index = s_compute_compressed_index(
                word_length - 1,
                from_raw_parts(s, (word_length - 1) as usize),
                compressed_alphabet_size,
                &mut skip,
                &*lookup,
            );
            if skip == 0 {
                break;
            }
            s = s.add(1);
        }

        next_char = (if s <= s_last { *s.offset((word_length - 1) as isize) as i32 } else { 0 }) as u8;
        preshift = (index as i64 * recip as i64 >> 32) as i32;

        /* main scanning loop */
        while s <= s_last {
            /* compute the index value */
            compressed_char = *scaled_compress_table.add(next_char as usize);
            next_char = *s.offset(word_length as isize);

            if compressed_char < 0 {
                /* flush (rare) "bad" character(s) */
                preshift = 0;
                s = s.add(1);
                skip = word_length - 1;
                while skip != 0 && s <= s_last {
                    compressed_char = *scaled_compress_table.add(next_char as usize);
                    next_char = *s.offset(word_length as isize);

                    if compressed_char < 0 {
                        /* not again! */
                        skip = word_length - 1;
                        preshift = 0;
                        s = s.add(1);
                        continue;
                    }

                    index = preshift + compressed_char;
                    preshift = (index as i64 * recip as i64 >> 32) as i32;
                    skip -= 1;
                    s = s.add(1);
                }

                s = s.sub(1); /*undo the following increment*/
                s = s.add(1);
                continue;
            }

            /* Not as in the original: first the words with hits are collected without a branch for each word, which
            often would be mispredicted, and then their hits are copied. */
            let block: *const u8 = s;
            let mut words: [(i32, u32); BLOCK] = [(0, 0); BLOCK];
            let mut num_words: usize = 0;
            let count = (s_last.offset_from(s) + 1).min(BLOCK as isize) as usize;
            let mut k: usize = 0;
            loop {
                /* we have to remove the oldest letter from the
                index and add in the next letter. The latter is easy,
                but since the compressed alphabet size is not a
                power of two the former requires a remainder and
                multiply, assuming the old letter is in the high part
                of the index. For this reason, we reverse the order
                of the letters and keep the oldest in the low part
                of index, so that a single divide (implemented via
                reciprocal multiplication) does the removal.
                Index calculation done in two steps to let the CPU do
                out-of-order execution. */
                index = preshift + compressed_char;
                preshift = (index as i64 * recip as i64 >> 32) as i32;

                *words.get_unchecked_mut(num_words) = (index, k as u32);
                num_words += (PV_TEST(pv, index as i64, pv_array_bts) != 0) as usize;
                k += 1;
                if k == count {
                    break;
                }
                compressed_char = *scaled_compress_table.add(next_char as usize);
                if compressed_char < 0 {
                    /* left to the next round */
                    break;
                }
                next_char = *block.add(k).offset(word_length as isize);
            }

            for &(index, offset) in words.get_unchecked(..num_words) {
                s = block.add(offset as usize);
                let s_off: i32 = s.offset_from((*subject).sequence.as_ptr()) as i32;

                let backbone_cell: &CompressedLookupBackboneCell = &*array_ptr(&(*lookup).backbone).offset(index as isize);

                numhits = backbone_cell.num_used;

                /* and there is enough space in the destination array */
                if numhits != 0 {
                    if numhits <= array_size - totalhits {
                        /* copy the hits to the destination */
                        let mut i: i32;
                        let mut dest: *mut BlastOffsetPair = offset_pairs.offset(totalhits as isize);

                        (*dest.add(0)).qs_offsets.q_off = backbone_cell.query_offset as u32;
                        (*dest.add(0)).qs_offsets.s_off = s_off as u32;

                        if numhits <= COMPRESSED_HITS_PER_BACKBONE_CELL + 1 {
                            dest = dest.add(1);
                            /* hits all live in the backbone */
                            i = 0;
                            while i < numhits - 1 {
                                (*dest.offset(i as isize)).qs_offsets.q_off =
                                    backbone_cell.query_offsets[i as usize] as u32;
                                (*dest.offset(i as isize)).qs_offsets.s_off = s_off as u32;
                                i += 1;
                            }
                        } else {
                            /* hits are in the backbone cell and in the overflow list */
                            let overflow: *const CompressedOverflowCell = (*lookup).overflow.as_ptr();
                            let mut curr_cell: i32 = backbone_cell.query_offsets[COMPRESSED_OVERFLOW_HEAD];

                            /* the number of hits in the linked list of cells has
                            1 added to it; the extra hit was spilled from the
                            backbone when the list was first created */
                            let first_cell_entries: i32 = numhits - 3 & COMPRESSED_HITS_CELL_MASK;

                            /* copy hits from backbone */
                            (*dest.add(1)).qs_offsets.q_off =
                                backbone_cell.query_offsets[0] as u32;
                            (*dest.add(1)).qs_offsets.s_off = s_off as u32;
                            (*dest.add(2)).qs_offsets.q_off =
                                backbone_cell.query_offsets[1] as u32;
                            (*dest.add(2)).qs_offsets.s_off = s_off as u32;

                            /* handle the overflow list */
                            /* first cell can be partially filled */
                            dest = dest.add(3);
                            i = 0;
                            while i < first_cell_entries {
                                (*dest.offset(i as isize)).qs_offsets.q_off =
                                    (*overflow.add(curr_cell as usize)).query_offsets[i as usize] as u32;
                                (*dest.offset(i as isize)).qs_offsets.s_off = s_off as u32;
                                i += 1;
                            }

                            /* handle the rest of the list */
                            if first_cell_entries != 0 {
                                curr_cell = (*overflow.add(curr_cell as usize)).next;
                            }
                            while curr_cell != NO_OVERFLOW_CELL {
                                dest = dest.offset(i as isize);
                                i = 0;
                                while i < COMPRESSED_HITS_PER_OVERFLOW_CELL {
                                    (*dest.offset(i as isize)).qs_offsets.q_off =
                                        (*overflow.add(curr_cell as usize)).query_offsets[i as usize] as u32;
                                    (*dest.offset(i as isize)).qs_offsets.s_off = s_off as u32;
                                    i += 1;
                                }
                                curr_cell = (*overflow.add(curr_cell as usize)).next; /* prefetch */
                            }
                        }

                        totalhits += numhits;
                    } else {
                        /* not enough space in the destination array */
                        *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
                        return totalhits;
                    }
                }
            }
            s = block.add(k);
        } /* end for */
        *s_range.add(1) = s.offset_from((*subject).sequence.as_ptr()) as i32;
    } /* end while */

    /* if we get here, we fell off the end of the sequence */
    totalhits
}

/// Add one query-subject pair to the list of such pairs retrieved
///  from the RPS blast lookup table.
/// @param b the List in which the current pair will be placed [in/out]
/// @param q_off query offset [in]
/// @param s_off subject offset [in]
pub unsafe extern "C-unwind" fn s_add_to_rps_bucket(b: &mut RPSBucket, q_off: u32, s_off: u32) {
    let mut offset_pairs: *mut BlastOffsetPair = b.offset_pairs.raw();
    let i: i32 = b.num_filled;
    if i == b.num_alloc {
        b.num_alloc *= 2;
        b.offset_pairs.grow(b.num_alloc as usize);
        offset_pairs = b.offset_pairs.raw();
    }
    (*offset_pairs.offset(i as isize)).qs_offsets.q_off = q_off;
    (*offset_pairs.offset(i as isize)).qs_offsets.s_off = s_off;
    b.num_filled += 1;
}

/// Scans the RPS query sequence from "offset" to the end of the sequence.
/// Copies at most array_size hits.
/// Returns the number of hits found.
/// If there isn't enough room to copy all the hits, return early, and update
/// "offset".
///
/// @param lookup_wrap the lookup table [in]
/// @param sequence the subject sequence [in]
/// @param offset the offset in the subject at which to begin scanning [in/out]
/// @return The number of hits found.
pub unsafe extern "C-unwind" fn blast_rps_scan_subject(
    lookup_wrap: &LookupTableWrap,
    sequence: &BLAST_SequenceBlk,
    offset: &mut i32,
) -> i32 {
    let mut index: i32;
    let table_correction: i32;
    let mut s: *const u8 = null();
    let abs_start: *const u8 = sequence.sequence.as_ptr();
    let mut s_first: *const u8 = null();
    let mut s_last: *const u8 = null();
    /* number of hits found for a given subject
    offset */
    let mut numhits: i32 = 0;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let lookup: &BlastRPSLookupTable;
    let mut cell: *mut RPSBackboneCell;
    let bucket_array: *mut RPSBucket;
    let pv: *mut u32;
    /* Buffer a large number of hits at once. The number of hits is
    independent of the search, because the structures that will contain
    them grow dynamically. A large number is needed because cache reuse
    requires that many hits to the same neighborhood of the concatenated
    database are available at any given time */
    let max_hits: i32 = 4000000;

    debug_assert!(lookup_wrap.lut_type() == eRPSLookupTable);
    lookup = lookup_wrap.table();
    bucket_array = array_ptr(&(*lookup).bucket_array);

    /* empty the previous collection of hits */
    index = 0;
    while index < (*lookup).num_buckets {
        (*bucket_array.offset(index as isize)).num_filled = 0;
        index += 1;
    }

    s_first = abs_start.offset(*offset as isize);
    s_last = abs_start.offset(sequence.length as isize).offset(-((*lookup).wordsize as isize));
    pv = array_ptr(&(*lookup).pv);

    /* Calling code expects the returned sequence offsets to refer to the
    *first letter* in a word. The legacy RPS blast lookup table stores
    offsets to the *last* letter in each word, and so a correction is
    needed */
    table_correction = (*lookup).wordsize - 1;

    /* prime the index */
    index = compute_table_index((*lookup).wordsize - 1, (*lookup).charsize, from_raw_parts(s_first, ((*lookup).wordsize - 1) as usize));

    s = s_first;
    while s <= s_last {
        /* compute the index value */
        index =
            compute_table_index_incremental((*lookup).wordsize, (*lookup).charsize, (*lookup).mask, s, index);

        /* if there are hits... */
        if *pv.offset((index >> PV_ARRAY_BTS) as isize) & 1u32 << (index & PV_ARRAY_MASK) != 0 {
            cell = (*lookup).rps_backbone.offset(index as isize);
            numhits = (*cell).num_used;

            debug_assert!(numhits != 0);

            if numhits <= max_hits - totalhits {
                let src: *mut i32;
                let mut i: i32;
                let mut q_off: u32;
                let s_off: u32 = s.offset_from(abs_start) as u32;
                if numhits <= RPS_HITS_PER_CELL {
                    i = 0;
                    while i < numhits {
                        q_off = ((*cell).entries[i as usize] - table_correction) as u32;
                        s_add_to_rps_bucket(
                            &mut *bucket_array.add((q_off / RPS_BUCKET_SIZE as u32) as usize),
                            q_off,
                            s_off,
                        );
                        i += 1;
                    }
                } else {
                    /* hits (past the first) live in overflow array */
                    src = (*lookup).overflow.add((*cell).entries[1] as usize / size_of::<i32>());
                    q_off = ((*cell).entries[0] - table_correction) as u32;
                    s_add_to_rps_bucket(
                        &mut *bucket_array.add((q_off / RPS_BUCKET_SIZE as u32) as usize),
                        q_off,
                        s_off,
                    );
                    i = 0;
                    while i < numhits - 1 {
                        q_off = (*src.offset(i as isize) - table_correction) as u32;
                        s_add_to_rps_bucket(
                            &mut *bucket_array.add((q_off / RPS_BUCKET_SIZE as u32) as usize),
                            q_off,
                            s_off,
                        );
                        i += 1;
                    }
                }

                totalhits += numhits;
            } else {
                /* not enough space in the destination array; return early */
                break;
            }
        }
        s = s.add(1);
    }

    /* if we get here, we fell off the end of the sequence */
    *offset = s.offset_from(abs_start) as i32;

    totalhits
}

/// Choose the most appropriate function to scan through
/// protein subject sequences
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn blast_choose_protein_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    if lookup_wrap.lut_type() == eAaLookupTable {
        let lut = lookup_wrap.table_mut::<BlastAaLookupTable>();
        /* normal backbone */
        if lut.bone_type() == eBackbone {
            (*lut).scansub_callback = Some(s_blast_aa_scan_subject);
        } else {
            /* small bone*/
            (*lut).scansub_callback = Some(s_blast_small_aa_scan_subject);
        }
    } else if lookup_wrap.lut_type() == eCompressedAaLookupTable {
        let lut = lookup_wrap.table_mut::<BlastCompressedAaLookupTable>();
        (*lut).scansub_callback = Some(s_blast_compressed_aa_scan_subject);
    }
}
