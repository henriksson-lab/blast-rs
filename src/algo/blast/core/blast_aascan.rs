//! Port of `include/algo/blast/core/blast_aascan.h` and `src/algo/blast/core/blast_aascan.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_aalookup::{AA_HITS_PER_CELL, AaLookupBackboneCell, AaLookupBone, AaLookupSmallboneCell, BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable, COMPRESSED_HITS_CELL_MASK, COMPRESSED_HITS_PER_BACKBONE_CELL, COMPRESSED_HITS_PER_OVERFLOW_CELL, COMPRESSED_OVERFLOW_HEAD, CompressedLookupBackboneCell, CompressedOverflowCell, NO_OVERFLOW_CELL, RPSBackboneCell, RPSBucket, RPS_BUCKET_SIZE, RPS_HITS_PER_CELL, eBackbone, s_compute_compressed_index};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, BlastOffsetPair_qs_offsets};
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_ARRAY_MASK, compute_table_index};
use crate::algo::blast::core::blast_options::{eAaLookupTable, eCompressedAaLookupTable, eRPSLookupTable};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::masksubj::s_determine_scanning_offsets;

// ===== include/algo/blast/core/blast_aascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TAaScanSubjectFunction = Option<fn(&LookupTableWrap, &BLAST_SequenceBlk, &mut [BlastOffsetPair], i32, &mut [i32; 3]) -> i32>;

/// Words that are looked up before their hits are copied
const BLOCK: usize = 128;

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
pub fn s_blast_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    scan_bones::<AaLookupBackboneCell>(lookup_wrap, subject, offset_pairs, array_size, s_range)
}

/// same function for small lookup table
pub fn s_blast_small_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    scan_bones::<AaLookupSmallboneCell>(lookup_wrap, subject, offset_pairs, array_size, s_range)
}

/// The words with hits among those that end with `letters`, and their number. A function of its own, so that the loop has
/// all registers.
#[inline(never)]
fn collect_words(letters: &[u8], charsize: i32, mask: i32, pv: &[u32], index: &mut i32, words: &mut [(i32, u32); BLOCK]) -> usize {
    let mut num_words: usize = 0;
    let mut word: i32 = *index;

    for (k, &letter) in letters.iter().enumerate() {
        /* compute the index value */
        word = (word << charsize | letter as i32) & mask;
        words[num_words % BLOCK] = (word, k as u32);
        /* PV_TEST() without its sign extension */
        num_words += (pv[(word as u32 >> PV_ARRAY_BTS) as usize] >> (word & PV_ARRAY_MASK) & 1) as usize;
    }
    *index = word;
    num_words
}

/// Both functions above, which the original has twice
fn scan_bones<T: AaLookupBone>(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    let mut index: i32;
    /* offsets into the sequence, where the original has pointers */
    let mut s: usize;
    let letters: &[u8] = &subject.sequence;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */

    debug_assert!(lookup_wrap.lut_type() == eAaLookupTable);
    let lookup: &BlastAaLookupTable = lookup_wrap.table();
    let pv: &[u32] = lookup.pv.as_deref().unwrap_or_default();
    let (bbc, ovfl) = lookup.bones::<T>();
    let word_length = lookup.word_length;
    let (charsize, mask) = (lookup.charsize, lookup.mask);

    let mut words: [(i32, u32); BLOCK] = [(0, 0); BLOCK];

    while s_determine_scanning_offsets(subject, word_length, word_length, s_range) != 0 {
        let s_first = s_range[1] as usize;
        let s_last = s_range[2] as usize;
        /* The word finder for two hits has one word looked up also if the subject is shorter. The original then reads what
        follows in memory; no hit can come of it, as there is no second one. */
        if letters.len() < s_first + word_length as usize {
            s_range[1] = s_last as i32 + 1;
            continue;
        }

        /* prime the index */
        index = compute_table_index(word_length - 1, charsize, &letters[s_first..]);

        s = s_first;
        /* Not as in the original: first the words with hits are collected without a branch for each word, which often
        would be mispredicted, and then their hits are copied. */
        while s <= s_last {
            let count = (s_last - s + 1).min(BLOCK);
            let num_words = collect_words(&letters[s + word_length as usize - 1..][..count], charsize, mask, pv, &mut index, &mut words);

            for &(index, offset) in &words[..num_words] {
                let s_off = s as u32 + offset;
                let cell = &bbc[index as usize];
                /* number of hits found for a given subject
                offset */
                let numhits = cell.num_used();

                debug_assert!(numhits != 0);

                /* ...and there is enough space in the destination array, */
                if numhits <= array_size - totalhits {
                    /* ...then copy the hits to the destination */
                    let hit = |q_off: &T::Offset| BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: T::query_offset(*q_off), s_off } };
                    let dest = &mut offset_pairs[totalhits as usize..array_size as usize];
                    if numhits <= AA_HITS_PER_CELL && AA_HITS_PER_CELL <= array_size - totalhits {
                        /* hits live in thick_backbone; all places of the cell are copied, whether used or not */
                        dest[..AA_HITS_PER_CELL as usize].copy_from_slice(&cell.entries().each_ref().map(hit));
                    } else {
                        let src = if numhits <= AA_HITS_PER_CELL {
                            &cell.entries()[..numhits as usize]
                        } else {
                            /* hits live in overflow array */
                            &ovfl[cell.overflow_cursor() as usize..][..numhits as usize]
                        };
                        for (to, q_off) in dest.iter_mut().zip(src) {
                            *to = hit(q_off);
                        }
                    }
                    totalhits += numhits;
                } else {
                    /* not enough space in the destination array; return early */
                    s_range[1] = s_off as i32;
                    return totalhits;
                }
            }
            s += count;
        } /* end for */
        s_range[1] = s as i32;
    } /* end while */

    /* if we get here, we fell off the end of the sequence */
    totalhits
}

/// The words with hits among those that end with `letters`, up to the first "bad" letter; the number of words looked up and
/// the number of those with hits. A function of its own, so that the loop has all registers.
#[inline(never)]
fn collect_compressed(
    letters: &[u8],
    scaled_compress_table: &[i32; 256],
    recip: i32,
    pv: &[u32],
    pv_array_bts: i32,
    preshift: &mut i32,
    words: &mut [(i32, u32); BLOCK],
) -> (usize, usize) {
    let mut num_words: usize = 0;
    let mut shifted: i32 = *preshift;
    let mut looked_up = letters.len();

    for (k, &letter) in letters.iter().enumerate() {
        let compressed_char = scaled_compress_table[letter as usize];
        if compressed_char < 0 {
            /* left to the next round */
            looked_up = k;
            break;
        }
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
        let index = shifted + compressed_char;
        shifted = (index as i64 * recip as i64 >> 32) as i32;

        words[num_words % BLOCK] = (index, k as u32);
        /* PV_TEST() without its sign extension, for which the next word would wait */
        num_words += (pv[(index as u32 >> pv_array_bts) as usize] >> (index & PV_ARRAY_MASK) & 1) as usize;
    }
    *preshift = shifted;
    (looked_up, num_words)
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
pub fn s_blast_compressed_aa_scan_subject(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    let mut index: i32 = 0;
    let mut preshift: i32; /* used for 2-stage index calculation */
    /* offsets into the sequence, where the original has pointers */
    let mut s: usize;
    let letters: &[u8] = &subject.sequence;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let mut skip: i32 = 0; /* skip counter - how many letters left to skip*/
    let mut next_char: u8; /* prefetch variable */
    let mut compressed_char: i32; /* translated letter */

    debug_assert!(lookup_wrap.lut_type() == eCompressedAaLookupTable);
    let lookup: &BlastCompressedAaLookupTable = lookup_wrap.table();
    let word_length = lookup.word_length;
    let compressed_alphabet_size = lookup.compressed_alphabet_size;
    let scaled_compress_table = lookup.scaled_compress_table.as_deref().expect("the table is finished");
    let recip = lookup.reciprocal_alphabet_size; /* reciprocal of compressed word size */
    let pv: &[u32] = lookup.pv.as_deref().unwrap_or_default();
    let pv_array_bts = lookup.pv_array_bts;
    let backbone: &[CompressedLookupBackboneCell] = lookup.backbone.as_deref().unwrap_or_default();
    let overflow: &[CompressedOverflowCell] = &lookup.overflow;
    /* The letter after the word at `s`. After the last word of the sequence, the original reads the zero that follows,
    which isn't used. */
    let after = |s: usize| letters.get(s + word_length as usize).copied().unwrap_or(0);

    let mut words: [(i32, u32); BLOCK] = [(0, 0); BLOCK];

    while s_determine_scanning_offsets(subject, word_length, word_length, s_range) != 0 {
        let s_first = s_range[1] as usize;
        let s_last = s_range[2] as usize;
        /* The word finder for two hits has one word looked up also if the subject is shorter. The original then reads what
        follows in memory; no hit can come of it, as there is no second one. */
        if letters.len() < s_first + word_length as usize {
            s_range[1] = s_last as i32 + 1;
            continue;
        }

        /* prime the index */
        s = s_first;
        while s <= s_last {
            index = s_compute_compressed_index(
                word_length - 1,
                &letters[s..][..word_length as usize - 1],
                compressed_alphabet_size,
                &mut skip,
                lookup,
            );
            if skip == 0 {
                break;
            }
            s += 1;
        }

        next_char = if s <= s_last { letters[s + word_length as usize - 1] } else { 0 };
        preshift = (index as i64 * recip as i64 >> 32) as i32;

        /* main scanning loop */
        while s <= s_last {
            /* compute the index value */
            compressed_char = scaled_compress_table[next_char as usize];
            next_char = after(s);

            if compressed_char < 0 {
                /* flush (rare) "bad" character(s) */
                preshift = 0;
                s += 1;
                skip = word_length - 1;
                while skip != 0 && s <= s_last {
                    compressed_char = scaled_compress_table[next_char as usize];
                    next_char = after(s);

                    if compressed_char < 0 {
                        /* not again! */
                        skip = word_length - 1;
                        preshift = 0;
                        s += 1;
                        continue;
                    }

                    index = preshift + compressed_char;
                    preshift = (index as i64 * recip as i64 >> 32) as i32;
                    skip -= 1;
                    s += 1;
                }
                continue;
            }

            /* Not as in the original: first the words with hits are collected without a branch for each word, which
            often would be mispredicted, and then their hits are copied. */
            let count = (s_last - s + 1).min(BLOCK);
            let (k, num_words) = collect_compressed(&letters[s + word_length as usize - 1..][..count], scaled_compress_table, recip, pv, pv_array_bts, &mut preshift, &mut words);
            next_char = after(s + k - 1);

            for &(index, offset) in &words[..num_words] {
                let s_off = s as u32 + offset;
                let backbone_cell = &backbone[index as usize];
                let numhits = backbone_cell.num_used; /* number of hits found for one subject offset */

                /* and there is enough space in the destination array */
                if numhits != 0 {
                    if numhits <= array_size - totalhits {
                        /* copy the hits to the destination */
                        let (dest, rest) = offset_pairs[totalhits as usize..][..numhits as usize].split_first_mut().unwrap();
                        let hit = |q_off: i32| BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: q_off as u32, s_off } };
                        *dest = hit(backbone_cell.query_offset);

                        if numhits <= COMPRESSED_HITS_PER_BACKBONE_CELL + 1 {
                            /* hits all live in the backbone */
                            for (to, &q_off) in rest.iter_mut().zip(&backbone_cell.query_offsets) {
                                *to = hit(q_off);
                            }
                        } else {
                            /* hits are in the backbone cell and in the overflow list */
                            let mut curr_cell: i32 = backbone_cell.query_offsets[COMPRESSED_OVERFLOW_HEAD];

                            /* the number of hits in the linked list of cells has
                            1 added to it; the extra hit was spilled from the
                            backbone when the list was first created */
                            let first_cell_entries = (numhits - 3 & COMPRESSED_HITS_CELL_MASK) as usize;

                            /* copy hits from backbone */
                            rest[0] = hit(backbone_cell.query_offsets[0]);
                            rest[1] = hit(backbone_cell.query_offsets[1]);

                            /* handle the overflow list */
                            /* first cell can be partially filled */
                            let (first, mut rest) = rest[2..].split_at_mut(first_cell_entries);
                            if first_cell_entries != 0 {
                                let cell = &overflow[curr_cell as usize];
                                for (to, &q_off) in first.iter_mut().zip(&cell.query_offsets) {
                                    *to = hit(q_off);
                                }
                                curr_cell = cell.next;
                            }

                            /* handle the rest of the list */
                            while curr_cell != NO_OVERFLOW_CELL {
                                let cell = &overflow[curr_cell as usize];
                                let dest;
                                (dest, rest) = rest.split_at_mut(COMPRESSED_HITS_PER_OVERFLOW_CELL as usize);
                                for (to, &q_off) in dest.iter_mut().zip(&cell.query_offsets) {
                                    *to = hit(q_off);
                                }
                                curr_cell = cell.next;
                            }
                        }

                        totalhits += numhits;
                    } else {
                        /* not enough space in the destination array */
                        s_range[1] = s_off as i32;
                        return totalhits;
                    }
                }
            }
            s += k;
        } /* end for */
        s_range[1] = s as i32;
    } /* end while */

    /* if we get here, we fell off the end of the sequence */
    totalhits
}

/// Add one query-subject pair to the list of such pairs retrieved
///  from the RPS blast lookup table.
/// @param b the List in which the current pair will be placed [in/out]
/// @param q_off query offset [in]
/// @param s_off subject offset [in]
pub extern "C-unwind" fn s_add_to_rps_bucket(b: &mut RPSBucket, q_off: u32, s_off: u32) {
    let i: i32 = b.num_filled;
    if i == b.num_alloc {
        b.num_alloc *= 2;
        b.offset_pairs.grow(b.num_alloc as usize);
    }
    b.offset_pairs[i as usize].qs_offsets = BlastOffsetPair_qs_offsets { q_off, s_off };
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
pub extern "C-unwind" fn blast_rps_scan_subject(
    lookup_wrap: &LookupTableWrap,
    sequence: &BLAST_SequenceBlk,
    offset: &mut i32,
) -> i32 {
    let mut index: i32;
    let table_correction: i32;
    /* offsets into the sequence, where the original has pointers */
    let mut s: i32;
    let letters: &[u8] = &sequence.sequence;
    let s_first: i32;
    let s_last: i32;
    /* number of hits found for a given subject
    offset */
    let mut numhits: i32 = 0;
    let mut totalhits: i32 = 0; /* cumulative number of hits found */
    let mut cell: RPSBackboneCell;
    /* Buffer a large number of hits at once. The number of hits is
    independent of the search, because the structures that will contain
    them grow dynamically. A large number is needed because cache reuse
    requires that many hits to the same neighborhood of the concatenated
    database are available at any given time */
    let max_hits: i32 = 4000000;

    debug_assert!(lookup_wrap.lut_type() == eRPSLookupTable);
    let lookup: &BlastRPSLookupTable = lookup_wrap.table();
    let bucket_array: &mut [RPSBucket] = &mut lookup.bucket_array.lock().unwrap();

    /* empty the previous collection of hits */
    index = 0;
    while index < lookup.num_buckets {
        bucket_array[index as usize].num_filled = 0;
        index += 1;
    }

    s_first = *offset;
    s_last = sequence.length - lookup.wordsize;
    let pv: &[u32] = lookup.pv.as_deref().unwrap_or_default();

    /* Calling code expects the returned sequence offsets to refer to the
    *first letter* in a word. The legacy RPS blast lookup table stores
    offsets to the *last* letter in each word, and so a correction is
    needed */
    table_correction = lookup.wordsize - 1;

    /* prime the index */
    index = compute_table_index(lookup.wordsize - 1, lookup.charsize, &letters[s_first as usize..][..lookup.wordsize as usize - 1]);

    s = s_first;
    while s <= s_last {
        /* compute the index value */
        index = (index << lookup.charsize | letters[(s + table_correction) as usize] as i32) & lookup.mask;

        /* if there are hits... */
        if pv[(index >> PV_ARRAY_BTS) as usize] & 1u32 << (index & PV_ARRAY_MASK) != 0 {
            cell = lookup.rps_backbone[index as usize].into();
            numhits = cell.num_used;

            debug_assert!(numhits != 0);

            if numhits <= max_hits - totalhits {
                let mut i: i32;
                let mut q_off: u32;
                let s_off: u32 = s as u32;
                if numhits <= RPS_HITS_PER_CELL {
                    i = 0;
                    while i < numhits {
                        q_off = (cell.entries[i as usize] - table_correction) as u32;
                        s_add_to_rps_bucket(
                            &mut bucket_array[(q_off / RPS_BUCKET_SIZE as u32) as usize],
                            q_off,
                            s_off,
                        );
                        i += 1;
                    }
                } else {
                    /* hits (past the first) live in overflow array */
                    let src = &lookup.overflow[cell.entries[1] as usize / size_of::<i32>()..][..numhits as usize - 1];
                    q_off = (cell.entries[0] - table_correction) as u32;
                    s_add_to_rps_bucket(
                        &mut bucket_array[(q_off / RPS_BUCKET_SIZE as u32) as usize],
                        q_off,
                        s_off,
                    );
                    i = 0;
                    while i < numhits - 1 {
                        q_off = (src[i as usize] - table_correction) as u32;
                        s_add_to_rps_bucket(
                            &mut bucket_array[(q_off / RPS_BUCKET_SIZE as u32) as usize],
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
        s += 1;
    }

    /* if we get here, we fell off the end of the sequence */
    *offset = s;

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
