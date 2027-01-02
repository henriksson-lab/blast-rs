//! Port of `include/algo/blast/core/blast_nascan.h` and `src/algo/blast/core/blast_nascan.c` (NCBI BLAST+ 2.17.0).

#![allow(unused_comparisons)] // of the original's assertions
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, COMPRESSION_RATIO, eNoSubjMasking};
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_TEST, TNaLookupHashFunction};
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaHashLookupTable, BlastNaLookupTable, BlastSmallNaLookupTable, EDiscTemplateType, NA_OFFSETS_PER_HASH, NA_WORDS_PER_HASH, NaHashLookupBackboneCell, compute_discontiguous_index, eDiscTemplate_11_18_Coding, eDiscTemplate_11_21_Coding};
use crate::algo::blast::core::blast_options::{eMBLookupTable, eNaHashLookupTable, eNaLookupTable, eSmallNaLookupTable};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;

// ===== include/algo/blast/core/blast_nascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TNaScanSubjectFunction = Option<fn(&LookupTableWrap, &BLAST_SequenceBlk, &mut [BlastOffsetPair], i32, &mut [i32; 2]) -> i32>;

// ===== src/algo/blast/core/blast_nascan.c =====

/// A loop that C enters at a label: one round from `$entry`, and then whole ones, for which that is a constant. `break` leaves the loop.
macro_rules! UNROLLED_LOOP {
    ($scan:lifetime, $entry:ident, $body:block) => {
        $scan: {
            if $entry != 0 {
                let mut is_over = true;
                #[allow(clippy::never_loop)]
                loop {
                    $body
                    is_over = false;
                    break;
                }
                if is_over {
                    break $scan;
                }
            }
            let $entry: i32 = 0;
            loop {
                $body
            }
        }
    };
}

/// A byte of the compressed subject. The words at the end of a sequence are read with a byte more, which is shifted out.
#[inline(always)]
pub fn s_byte(bases: &[u8], at: i32) -> u8 {
    bases.get(at as usize).copied().unwrap_or(0)
}

/// Up to four of these bytes, the first one in the highest bits
#[inline(always)]
fn s_bytes<const N: usize>(bases: &[u8], at: i32) -> u32 {
    #[cold]
    #[inline(never)]
    fn at_end<const N: usize>(bases: &[u8], at: i32) -> [u8; N] {
        core::array::from_fn(|i| s_byte(bases, at + i as i32))
    }

    let bytes: [u8; N] = match bases.get(at as usize..).and_then(|b| b.first_chunk()) {
        Some(bytes) => *bytes,
        None => at_end(bases, at),
    };
    bytes.iter().fold(0, |word, &byte| word << 8 | byte as u32)
}

/// Retrieve the number of query offsets associated with this subject word.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @return The number of query offsets associated with this subject word.
#[inline]
pub fn s_blast_lookup_get_num_hits(lookup: &BlastNaLookupTable, index: i32) -> i32 {
    let pv: &[u32] = lookup.pv.as_deref().unwrap_or_default();
    if PV_TEST(pv, index as i64, PV_ARRAY_BTS) != 0 {
        return lookup.thick_backbone.as_deref().unwrap_or_default()[index as usize].num_used;
    } else {
        return 0;
    }
}

/// Copy query offsets from the lookup table to the array of offset pairs.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @param offset_pairs A pointer into the destination array. [out]
/// @param s_off The subject offset to be associated with the retrieved query offset(s). [in]
#[inline]
pub fn s_blast_lookup_retrieve(
    lookup: &BlastNaLookupTable,
    index: i32,
    offset_pairs: &mut [BlastOffsetPair],
    s_off: i32,
) {
    /* Copy the (query,subject) offset pairs to the destination. */
    let hits = lookup.hits(index);
    for (pair, &q_off) in offset_pairs[..hits.len()].iter_mut().zip(hits) {
        *pair = BlastOffsetPair::of(q_off as u32, s_off as u32);
    }
}

/// Scan the compressed subject sequence, returning 8-letter word hits
/// with stride 4. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_na_scan_subject_8_4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mut s: i32;
    let s_end: i32;
    let lookup: &BlastNaLookupTable;
    let mut num_hits: i32;
    let mut total_hits: i32 = 0;

    debug_assert!(lookup_wrap.lut_type() == eNaLookupTable);
    lookup = lookup_wrap.table();

    debug_assert!((*lookup).lut_word_length == 8);

    let bases: &[u8] = &subject.sequence;
    s = scan_range[0] / COMPRESSION_RATIO;
    s_end = scan_range[1] / COMPRESSION_RATIO;

    while s <= s_end {
        let index: i32 = s_bytes::<2>(bases, s) as i32;

        num_hits = s_blast_lookup_get_num_hits(&*lookup, index);
        if num_hits == 0 {
            s += 1;
            continue;
        }
        if num_hits > max_hits - total_hits {
            break;
        }

        s_blast_lookup_retrieve(
            &*lookup,
            index,
            &mut offset_pairs[total_hits as usize..],
            s * COMPRESSION_RATIO,
        );
        total_hits += num_hits;
        s += 1;
    }
    scan_range[0] = s * COMPRESSION_RATIO;

    total_hits
}

/// Scan the compressed subject sequence, returning 4-to-8 letter word hits
/// at arbitrary stride. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_na_scan_subject_any(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup: &BlastNaLookupTable;
    let mut s: i32;
    let mut num_hits: i32;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut scan_step: i32;
    let mask: i32;
    let lut_word_length: i32;

    debug_assert!(lookup_wrap.lut_type() == eNaLookupTable);
    lookup = lookup_wrap.table();

    let bases: &[u8] = &subject.sequence;
    mask = (*lookup).mask;
    scan_step = (*lookup).scan_step;
    lut_word_length = (*lookup).lut_word_length;

    debug_assert!((*lookup).scan_step > 0);

    if lut_word_length > 5 {
        /* perform scanning for lookup tables of width 6, 7, and 8. These
        widths require two bytes of the compressed subject sequence, and
        possibly a third if the word is not aligned on a 4-base boundary */
        if scan_step % COMPRESSION_RATIO == 0 && subject.mask_type == eNoSubjMasking {
            /* for strides that are a multiple of 4, words are always aligned
            and two bytes of the subject sequence will always hold a
            complete word (plus possible extra bases that must be shifted
            away). s_end below always points to the second-to-last byte of
            subject, so we will never fetch the byte beyond the end of
            subject */
            let s_end: i32 = scan_range[1] / COMPRESSION_RATIO;
            let shift: i32 = 2 * (8 - lut_word_length);
            s = scan_range[0] / COMPRESSION_RATIO;
            scan_step = scan_step / COMPRESSION_RATIO;

            while s <= s_end {
                index = s_bytes::<2>(bases, s) as i32;
                index = index >> shift;

                num_hits = s_blast_lookup_get_num_hits(&*lookup, index);
                if num_hits == 0 {
                    s += scan_step;
                    continue;
                }
                if num_hits > max_hits - total_hits {
                    break;
                }

                s_blast_lookup_retrieve(
                    &*lookup,
                    index,
                    &mut offset_pairs[total_hits as usize..],
                    s * COMPRESSION_RATIO,
                );
                total_hits += num_hits;
                s += scan_step;
            }
            scan_range[0] = s * COMPRESSION_RATIO;
        } else {
            /* when the stride is not a multiple of 4, extra bases may occur
            both before and after every word read from the subject
            sequence. The portion of each 12-base region that contains the
            actual word depends on the offset of the word and the lookup
            table width, and must be recalculated for each 12-base region

            Unlike the aligned stride case, the scanning can walk off the
            subject array for lut_word_length = 6 or 7 (length 8 may also
            do this, but only if the subject is a multiple of 4 bases in
            size, and in that case there is a sentinel byte). We avoid
            this by first handling all the cases where 12-base regions
            fit, then handling the last few offsets separately */
            while scan_range[0] <= scan_range[1] {
                let shift: i32 = 2 * (12 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
                s = scan_range[0] / COMPRESSION_RATIO;

                index = s_bytes::<3>(bases, s) as i32;
                index = index >> shift & mask;

                num_hits = s_blast_lookup_get_num_hits(&*lookup, index);

                if num_hits == 0 {
                    scan_range[0] += scan_step;
                    continue;
                }
                if num_hits > max_hits - total_hits {
                    break;
                }

                s_blast_lookup_retrieve(
                    &*lookup,
                    index,
                    &mut offset_pairs[total_hits as usize..],
                    scan_range[0],
                );
                total_hits += num_hits;
                scan_range[0] += scan_step;
            }
        }
    } else {
        /* perform scanning for lookup tables of width 4 and 5. Here the
        stride will never be a multiple of 4 (these tables are only used
        for very small word sizes). The last word is always two bytes from
        the end of the sequence, unless the table width is 4 and subject is
        a multiple of 4 bases; in that case there is a sentinel byte, so
        the following does not need to be corrected when scanning near the
        end of the subject sequence */
        while scan_range[0] <= scan_range[1] {
            let shift: i32 = 2 * (8 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
            s = scan_range[0] / COMPRESSION_RATIO;

            index = s_bytes::<2>(bases, s) as i32;
            index = index >> shift & mask;

            num_hits = s_blast_lookup_get_num_hits(&*lookup, index);

            if num_hits == 0 {
                scan_range[0] += scan_step;
                continue;
            }
            if num_hits > max_hits - total_hits {
                break;
            }

            s_blast_lookup_retrieve(
                &*lookup,
                index,
                &mut offset_pairs[total_hits as usize..],
                scan_range[0],
            );
            total_hits += num_hits;
            scan_range[0] += scan_step;
        }
    }

    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a standard blastn lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn s_na_choose_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    debug_assert!(lookup_wrap.lut_type() == eNaLookupTable);
    let lookup = lookup_wrap.table_mut::<BlastNaLookupTable>();


    if (*lookup).lut_word_length == 8 && (*lookup).scan_step == 4 {
        (*lookup).scansub_callback = Some(s_blast_na_scan_subject_8_4);
    } else {
        (*lookup).scansub_callback = Some(s_blast_na_scan_subject_any);
    }
}

/// Copy query offsets from a BlastSmallNaLookupTable
/// @param offset_pairs A pointer into the destination array. [out]
/// @param index The index value of the word to retrieve. [in]
/// @param s_off The subject offset to be associated with the retrieved query offset(s). [in]
/// @param total_hits The total number of query offsets save thus far [in]
/// @param overflow Packed list of query offsets [in]
/// @return Number of hits saved
#[inline(always)]
pub fn s_blast_small_na_retrieve_hits(offset_pairs: &mut [BlastOffsetPair], mut index: i32, s_off: i32, total_hits: i32, overflow: &[i16]) -> i32 {
    if index >= 0 {
        offset_pairs[total_hits as usize] = BlastOffsetPair::of(index as u32, s_off as u32);
        return 1;
    } else {
        let mut num_hits: i32 = 0;
        let mut src_off: i32 = -index;
        index = overflow[src_off as usize] as i32;
        src_off += 1;
        loop {
            offset_pairs[(total_hits + num_hits) as usize] = BlastOffsetPair::of(index as u32, s_off as u32);
            num_hits += 1;
            index = overflow[src_off as usize] as i32;
            src_off += 1;
            if !(index >= 0) {
                break;
            }
        }

        return num_hits;
    }
}

macro_rules! SMALL_NA_ACCESS_HITS {
    ($x:expr, $scan:lifetime, $index:ident, $total_hits:ident, $max_hits:ident, $scan_range:ident, $offset_pairs:ident, $overflow:ident) => {
        if $index != -1 {
            if $total_hits > $max_hits {
                $scan_range[0] += $x;
                break $scan;
            }
            $total_hits += s_blast_small_na_retrieve_hits($offset_pairs,
                                                $index, $scan_range[0] + $x,
                                                $total_hits,
                                                $overflow);
        }
    };
}

/// Scan the compressed subject sequence, returning 8-letter word hits
/// with stride 4. Assumes a small-query nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_8_4(lookup_wrap: &LookupTableWrap, subject: &BLAST_SequenceBlk, offset_pairs: &mut [BlastOffsetPair], mut max_hits: i32, scan_range: &mut [i32; 2]) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    const kLutWordLength: i32 = 8;
    const kLutWordMask: i32 = (1 << (2 * kLutWordLength)) - 1;
    let num_words: i32 = (scan_range[1] - scan_range[0]) / 4 + 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 8] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut init_index: i32;
    let mut index: i32;

    debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
    debug_assert!((*lookup).lut_word_length == 8);
    debug_assert!((*lookup).scan_step == 4);
    max_hits -= (*lookup).longest_chain;

    init_index = s_byte(bases, s) as i32;

    'scan: {
        /* The step at C label byte_<n>. */
        macro_rules! byte {
            ($n:literal, $x:literal) => {
                init_index = init_index << 8 | s_byte(bases, s + $n + 1) as i32;
                if $n == 7 { /* C advances s before the last lookup */
                    s += 8;
                }
                index = backbone[(init_index & kLutWordMask) as usize] as i32;
                SMALL_NA_ACCESS_HITS!($x, 'scan, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            };
        }

        /* C jumps into the unrolled loop here (switch + goto byte_<n>). Rust
           cannot, so the first, partial pass is written out on its own. */
        let entry: i32 = num_words % 8;
        if entry > 0 {
            let skip: i32 = 8 - entry;
            s -= skip;
            scan_range[0] -= skip * 4;
            if skip <= 1 { byte!(1, 4); }
            if skip <= 2 { byte!(2, 8); }
            if skip <= 3 { byte!(3, 12); }
            if skip <= 4 { byte!(4, 16); }
            if skip <= 5 { byte!(5, 20); }
            if skip <= 6 { byte!(6, 24); }
            byte!(7, 28);
            scan_range[0] += 32;
        }

        while scan_range[0] <= scan_range[1] {
            byte!(0, 0);
            byte!(1, 4);
            byte!(2, 8);
            byte!(3, 12);
            byte!(4, 16);
            byte!(5, 20);
            byte!(6, 24);
            byte!(7, 28);
            scan_range[0] += 32;
        }
    }

    total_hits
}

/// Scan the compressed subject sequence, returning 4-to-8-letter word hits
/// with arbitrary stride. Assumes a small-query nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_any(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let bases: &[u8] = &subject.sequence;
    let mut s: i32;
    let mut s_off: i32;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut scan_step: i32 = (*lookup).scan_step;
    let mask: i32 = (*lookup).mask;
    let lut_word_length: i32 = (*lookup).lut_word_length;
    let backbone: &[i16] = lookup.final_backbone.as_deref().unwrap_or_default();
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();

    debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
    debug_assert!(scan_step > 0);
    max_hits -= (*lookup).longest_chain;

    if lut_word_length > 5 {
        /* perform scanning for lookup tables of width 6, 7, and 8. These
        widths require two bytes of the compressed subject sequence, and
        possibly a third if the word is not aligned on a 4-base boundary */
        if scan_step % COMPRESSION_RATIO == 0 && subject.mask_type == eNoSubjMasking {
            /* for strides that are a multiple of 4, words are always aligned
            and two bytes of the subject sequence will always hold a
            complete word (plus possible extra bases that must be shifted
            away). s_end below always points to the second-to-last byte of
            subject, so we will never fetch the byte beyond the end of
            subject */
            let s_end: i32 = scan_range[1] / COMPRESSION_RATIO;
            let shift: i32 = 2 * (8 - lut_word_length);
            s = scan_range[0] / COMPRESSION_RATIO;
            scan_step = scan_step / COMPRESSION_RATIO;

            while s <= s_end {
                index = s_bytes::<2>(bases, s) as i32;
                index = backbone[(index >> shift) as usize] as i32;
                if index != -1 {
                    if total_hits > max_hits {
                        break;
                    }

                    s_off = s * COMPRESSION_RATIO;
                    total_hits +=
                        s_blast_small_na_retrieve_hits(offset_pairs, index, s_off, total_hits, overflow);
                }
                s += scan_step;
            }
            scan_range[0] = s * COMPRESSION_RATIO;
        } else {
            /* when the stride is not a multiple of 4, extra bases may occur
            both before and after every word read from the subject
            sequence. The portion of each 12-base region that contains the
            actual word depends on the offset of the word and the lookup
            table width, and must be recalculated for each 12-base region

            Unlike the aligned stride case, the scanning can walk off the
            subject array for lut_word_length = 6 or 7 (length 8 may also
            do this, but only if the subject is a multiple of 4 bases in
            size, and in that case there is a sentinel byte). We avoid
            this by first handling all the cases where 12-base regions
            fit, then handling the last few offsets separately */
            'l2: while scan_range[0] <= scan_range[1] {
                let shift: i32 = 2 * (12 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
                s = scan_range[0] / COMPRESSION_RATIO;

                index = s_bytes::<3>(bases, s) as i32;
                index = backbone[(index >> shift & mask) as usize] as i32;
                SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
                scan_range[0] += scan_step;
            }
        }
    } else {
        /* perform scanning for lookup tables of width 4 and 5. Here the
        stride will never be a multiple of 4 (these tables are only used
        for very small word sizes). The last word is always two bytes from
        the end of the sequence, unless the table width is 4 and subject is
        a multiple of 4 bases; in that case there is a sentinel byte, so
        the following does not need to be corrected when scanning near the
        end of the subject sequence */
        'l3: while scan_range[0] <= scan_range[1] {
            let shift: i32 = 2 * (8 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
            s = scan_range[0] / COMPRESSION_RATIO;

            index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(index >> shift & mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l3, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
    }

    total_hits
}

/// Scan the compressed subject sequence, returning 4-letter word hits
/// with stride 1. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_4_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 4;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 4] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 4);
        debug_assert!((*lookup).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_byte(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_byte(bases, s) as i32;
            index = backbone[init_index as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            init_index = init_index << 8 | s_byte(bases, s + 1) as i32;
            index = backbone[(init_index >> 6 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index >> 4 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        s += 1;
        index = backbone[(init_index >> 2 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 1;
    });

    total_hits
}

/// Scan the compressed subject sequence, returning 5-letter word hits
/// with stride 1. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_5_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 5;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 5] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 5);
        debug_assert!((*lookup).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 6) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index >> 4 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index >> 2 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        s += 1;
        index = backbone[(init_index & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 6-letter word hits
/// with stride 1. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_6_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 6;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 6] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 6);
        debug_assert!((*lookup).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 4) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index >> 2 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        init_index = init_index << 8 | s_byte(bases, s + 2) as i32;
        s += 1;
        index = backbone[(init_index >> 6 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 6-letter word hits
/// with stride 2. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_6_2(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 6;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 6] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 6);
        debug_assert!((*lookup).scan_step == 2);

        if scan_range[0] % COMPRESSION_RATIO == 2 {
            init_index = s_bytes::<2>(bases, s) as i32;
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('l1, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 4) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 2;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        s += 1;
        index = backbone[(init_index & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 2;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 7-letter word hits
/// with stride 1. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_7_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 7] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 2) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = backbone[(init_index & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            init_index = init_index << 8 | s_byte(bases, s + 2) as i32;
            index = backbone[(init_index >> 6 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        s += 1;
        index = backbone[(init_index >> 4 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 7-letter word hits
/// with stride 2. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_7_2(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 7] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 2);

        if scan_range[0] % COMPRESSION_RATIO == 2 {
            init_index = s_bytes::<2>(bases, s) as i32;
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('l1, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 2) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 2;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        init_index = init_index << 8 | s_byte(bases, s + 2) as i32;
        s += 1;
        index = backbone[(init_index >> 6 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 2;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 7-letter word hits
/// with stride 3. Assumes a standard nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_7_3(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 7] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 3);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                s -= 2;
                entry = 3;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                s -= 1;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<2>(bases, s) as i32;
            index = backbone[(init_index >> 2 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 3;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            init_index = init_index << 8 | s_byte(bases, s + 2) as i32;
            index = backbone[(init_index >> 4 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 3;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            init_index = init_index << 8 | s_byte(bases, s + 3) as i32;
            index = backbone[(init_index >> 6 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += 3;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        s += 3;
        index = backbone[(init_index & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += 3;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 8-letter word hits
/// with stride of one plus a multiple of four. Assumes a standard
/// nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_8_1_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 8] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                entry = 1;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<2>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[index as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<3>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[(index >> 6 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<3>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[(index >> 4 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = s_bytes::<3>(bases, s) as i32;
        s += scan_step_byte + 1;
        index = backbone[(index >> 2 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 8-letter word hits
/// with stride of two plus a multiple of four. Assumes a standard
/// nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_8_2_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 8] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 2);

        if scan_range[0] % COMPRESSION_RATIO == 2 {
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('l1, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<2>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[index as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = s_bytes::<3>(bases, s) as i32;
        s += scan_step_byte + 1;
        index = backbone[(index >> 4 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 8-letter word hits
/// with stride of three plus a multiple of four. Assumes a standard
/// nucleotide lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_small_na_scan_subject_8_3_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastSmallNaLookupTable>();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let backbone: &[i16; 1 << 2 * 8] = lookup.final_backbone.as_deref().unwrap_or_default().first_chunk().expect("a cell for each word");
    let overflow: &[i16] = lookup.overflow.as_deref().unwrap_or_default();
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 3);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                s -= 2;
                entry = 3;
                break 'enter;
            }
            2 => {
                s -= 1;
                entry = 2;
                break 'enter;
            }
            3 => {
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('l2, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<2>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[index as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<3>(bases, s) as i32;
            s += scan_step_byte;
            index = backbone[(index >> 2 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = (s_byte(bases, s + 1) as i32) << 16 | (s_byte(bases, s + 2) as i32) << 8 | s_byte(bases, s + 3) as i32;
            s += scan_step_byte;
            index = backbone[(index >> 4 & k_lut_word_mask) as usize] as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = (s_byte(bases, s + 2) as i32) << 16 | (s_byte(bases, s + 3) as i32) << 8 | s_byte(bases, s + 4) as i32;
        s += scan_step_byte + 3;
        index = backbone[(index >> 6 & k_lut_word_mask) as usize] as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a small-query blastn lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn s_small_na_choose_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    /* the specialized scanning routines below account for
    anything the nucleotide lookup table construction
    currently chooses. If a specialized routine is not
    available, revert to a slower general-purpose routine.

    Note that when the stride is a multiple of 4, the
    general-purpose routine is about as efficient as
    possible, except when the stride is exactly 4; in
    that case there is a specialized routine for word
    size 8 (the most common) */
    debug_assert!(lookup_wrap.lut_type() == eSmallNaLookupTable);
    let lookup = lookup_wrap.table_mut::<BlastSmallNaLookupTable>();
    let scan_step: i32 = (*lookup).scan_step;


    match (*lookup).lut_word_length {
        4 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_4_1);
            } else {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_any);
            }
        }
        5 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_5_1);
            } else {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_any);
            }
        }
        6 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_6_1);
            } else if scan_step == 2 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_6_2);
            } else {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_any);
            }
        }
        7 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_7_1);
            } else if scan_step == 2 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_7_2);
            } else if scan_step == 3 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_7_3);
            } else {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_any);
            }
        }
        8 => {
            if scan_step == 4 {
                (*lookup).scansub_callback = Some(s_blast_small_na_scan_subject_8_4);
            } else {
                match scan_step % COMPRESSION_RATIO {
                    0 => {
                        (*lookup).scansub_callback =
                            Some(s_blast_small_na_scan_subject_any);
                    }
                    1 => {
                        (*lookup).scansub_callback =
                            Some(s_blast_small_na_scan_subject_8_1_mod4);
                    }
                    2 => {
                        (*lookup).scansub_callback =
                            Some(s_blast_small_na_scan_subject_8_2_mod4);
                    }
                    3 => {
                        (*lookup).scansub_callback =
                            Some(s_blast_small_na_scan_subject_8_3_mod4);
                    }
                    _ => {}
                }
            }
        }
        _ => {}
    }
}

/// The arrays of a megablast lookup table, which the scanners get once: to find each in the table takes time
#[derive(Clone, Copy)]
pub struct MBLookupArrays<'a> {
    pv_array: &'a [u32],
    pv_array_bts: i32,
    hashtable: &'a [i32],
    hashtable2: &'a [i32],
    next_pos: &'a [i32],
    next_pos2: &'a [i32],
}

impl<'a> From<&'a BlastMBLookupTable> for MBLookupArrays<'a> {
    fn from(lookup: &'a BlastMBLookupTable) -> Self {
        MBLookupArrays {
            pv_array: lookup.pv_array.as_deref().unwrap_or_default(),
            pv_array_bts: lookup.pv_array_bts,
            hashtable: lookup.hashtable.as_deref().unwrap_or_default(),
            hashtable2: lookup.hashtable2.as_deref().unwrap_or_default(),
            next_pos: lookup.next_pos.as_deref().unwrap_or_default(),
            next_pos2: lookup.next_pos2.as_deref().unwrap_or_default(),
        }
    }
}

/// Determine if this subject word occurs in the query.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @return 1 if there are hits, 0 otherwise.
#[inline]
pub fn s_blast_mb_lookup_has_hits(lookup: &MBLookupArrays, index: i64) -> i32 {
    if PV_TEST(lookup.pv_array, index, lookup.pv_array_bts) != 0 {
        return 1;
    } else {
        return 0;
    }
}

/// Copy query offsets from the lookup table to the array of offset pairs.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @param offset_pairs A pointer into the destination array. [out]
/// @param s_off The subject offset to be associated with the retrieved query offset(s). [in]
/// @return The number of hits copied.
#[inline]
pub fn s_blast_mb_lookup_retrieve(
    lookup: &MBLookupArrays,
    index: i64,
    offset_pairs: &mut [BlastOffsetPair],
    s_off: i32,
) -> i32 {
    let next_pos: &[i32] = lookup.next_pos;
    let mut i: i32 = 0;
    let mut q_off: i32 = lookup.hashtable[index as usize];

    while q_off != 0 {
        offset_pairs[i as usize] = BlastOffsetPair::of((q_off - 1) as u32, s_off as u32);
        i += 1;
        q_off = next_pos[q_off as usize];
    }
    i
}

/// Like s_BlastMBLookupRetrieve, except the second hashtable is accessed.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @param offset_pairs A pointer into the destination array. [out]
/// @param s_off The subject offset to be associated with the retrieved query offset(s). [in]
/// @return The number of hits copied.
#[inline]
pub fn s_blast_mb_lookup_retrieve2(
    lookup: &MBLookupArrays,
    index: i64,
    offset_pairs: &mut [BlastOffsetPair],
    s_off: i32,
) -> i32 {
    let next_pos: &[i32] = lookup.next_pos2;
    let mut i: i32 = 0;
    let mut q_off: i32 = lookup.hashtable2[index as usize];

    while q_off != 0 {
        offset_pairs[i as usize] = BlastOffsetPair::of((q_off - 1) as u32, s_off as u32);
        i += 1;
        q_off = next_pos[q_off as usize];
    }
    i
}

macro_rules! MB_ACCESS_HITS {
    ($arrays:ident, $index:ident, $total_hits:ident, $max_hits:ident, $offset_pairs:ident, $scan_range:ident) => {
        if s_blast_mb_lookup_has_hits(&$arrays, $index as i64) != 0 {
            if $total_hits >= $max_hits {
                break;
            }
            $total_hits += s_blast_mb_lookup_retrieve(
                &$arrays, $index as i64, &mut $offset_pairs[$total_hits as usize..], $scan_range[0],
            );
        }
    };
}

macro_rules! MB_ACCESS_HITS2 {
    ($arrays:ident, $index:ident, $index2:ident, $total_hits:ident, $max_hits:ident, $offset_pairs:ident, $scan_range:ident) => {
        if $total_hits >= $max_hits {
            break;
        }
        if s_blast_mb_lookup_has_hits(&$arrays, $index as i64) != 0 {
            $total_hits += s_blast_mb_lookup_retrieve(
                &$arrays, $index as i64, &mut $offset_pairs[$total_hits as usize..], $scan_range[0],
            );
        }
        if s_blast_mb_lookup_has_hits(&$arrays, $index2 as i64) != 0 {
            $total_hits += s_blast_mb_lookup_retrieve2(
                &$arrays, $index2 as i64, &mut $offset_pairs[$total_hits as usize..], $scan_range[0],
            );
        }
    };
}

/// Scan the compressed subject sequence, returning 9-to-12 letter word hits
/// with arbitrary stride. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_any(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let mut s: i32;
    let bases: &[u8] = &subject.sequence;
    let mut s_off: i32;
    let mut index: i64;
    let mask: i64 = (*mb_lt).hashsize - 1;
    let mut total_hits: i32 = 0;
    let lut_word_length: i32 = (*mb_lt).lut_word_length;
    let mut scan_step: i32 = (*mb_lt).scan_step;

    debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
    debug_assert!(
        lut_word_length == 9
            || lut_word_length == 10
            || lut_word_length == 11
            || lut_word_length == 12
            || lut_word_length == 16
    );

    /* Since the test for number of hits here is done after adding them,
    subtract the longest chain length from the allowed offset array size. */
    max_hits -= (*mb_lt).longest_chain;

    if scan_step % COMPRESSION_RATIO == 0 && subject.mask_type == eNoSubjMasking {
        /* for strides that are a multiple of 4, words are
        always aligned and three bytes of the subject sequence
        will always hold a complete word (plus possible extra bases
        that must be shifted away). s_end below always points to
        the third-to-last byte of the subject sequence, so we will
        never fetch the byte beyond the end of subject */
        let s_end: i32 = scan_range[1] / COMPRESSION_RATIO;
        let shift: i32 = 2 * (12 - lut_word_length);
        s = scan_range[0] / COMPRESSION_RATIO;
        scan_step = scan_step / COMPRESSION_RATIO;

        while s <= s_end {
            index = (s_bytes::<3>(bases, s) as i32) as i64;
            index = index >> shift;

            if s_blast_mb_lookup_has_hits(&arrays, index) != 0 {
                if total_hits >= max_hits {
                    break;
                }
                s_off = s * COMPRESSION_RATIO;
                total_hits +=
                    s_blast_mb_lookup_retrieve(&arrays, index, &mut offset_pairs[total_hits as usize..], s_off);
            }
            s += scan_step;
        }
        scan_range[0] = s * COMPRESSION_RATIO;
    } else if lut_word_length == 16 && scan_step == 1 {
        /* scan for lookup table width 16 and stride 1 */
        let mut w: i64;
        let mut shift: i32;

        s = scan_range[0] / COMPRESSION_RATIO;
        w = s_bytes::<4>(bases, s) as i64;
        if scan_range[0] % COMPRESSION_RATIO != 0 {
            w = w << 8 | s_byte(bases, s + 4) as i64;
        }
        shift = 2 * (COMPRESSION_RATIO - scan_range[0] % COMPRESSION_RATIO);
        while scan_range[0] <= scan_range[1] {
            if scan_range[0] % COMPRESSION_RATIO == 0 {
                s = scan_range[0] / COMPRESSION_RATIO;
                w = w << 8 | s_byte(bases, s + 4) as i64;
                shift = 8;
            }

            index = w >> shift & mask;

            shift -= 2;
            debug_assert!(shift >= 0);
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
    } else if lut_word_length == 16 {
        /* scan for lookup table width 16 and any stride */
        while scan_range[0] <= scan_range[1] {
            let shift: i32 = 2 * (COMPRESSION_RATIO - scan_range[0] % COMPRESSION_RATIO);
            s = scan_range[0] / COMPRESSION_RATIO;
            let w: i64 = (s_bytes::<4>(bases, s) as i64) << 8 | s_byte(bases, s + 4) as i64;

            index = w >> shift & mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
    } else if lut_word_length > 9 {
        debug_assert!(lut_word_length <= 12);

        /* when the stride is not a multiple of 4, extra bases
        may occur both before and after every word read from
        the subject sequence. The portion of each 16-base
        region that contains the actual word depends on the
        offset of the word and the lookup table width, and
        must be recalculated for each 16-base region

        Unlike the aligned stride case, the scanning can
        walk off the subject array for lut_word_length = 10 or 11
        (length 12 may also do this, but only if the subject is a
        multiple of 4 bases in size, and in that case there is
        a sentinel byte). We avoid this by first handling all
        the cases where 16-base regions fit, then handling the
        last few offsets separately */
        while scan_range[0] <= scan_range[1] {
            let shift: i32 = 2 * (16 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
            s = scan_range[0] / COMPRESSION_RATIO;

            index = (s_bytes::<4>(bases, s) as i32) as i64;
            index = index >> shift & mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
    } else {
        /* perform scanning for a lookup table of width 9 with
        stride not a multiple of 4. The last word is always
        three bytes from the end of the sequence, so the
        following does not need to be corrected when scanning
        near the end of the subject sequence */
        while scan_range[0] <= scan_range[1] {
            let shift: i32 = 2 * (12 - (scan_range[0] % COMPRESSION_RATIO + lut_word_length));
            s = scan_range[0] / COMPRESSION_RATIO;

            index = (s_bytes::<3>(bases, s) as i32) as i64;
            index = index >> shift & mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
    }

    total_hits
}

/// Scan the compressed subject sequence, returning 9-letter word hits
/// with stride 1. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_9_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 9;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 9);
        debug_assert!((*mb_lt).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<3>(bases, s) as i32;
            index = init_index >> 6;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = init_index >> 4 & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = init_index >> 2 & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = init_index & k_lut_word_mask;
        s += 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 9-letter word hits
/// with stride 2. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_9_2(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 9;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 9);
        debug_assert!((*mb_lt).scan_step == 2);

        if scan_range[0] % COMPRESSION_RATIO == 2 {
            init_index = s_bytes::<3>(bases, s) as i32;
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<3>(bases, s) as i32;
            index = init_index >> 6;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 2;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = init_index >> 2 & k_lut_word_mask;
        s += 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 2;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 10-letter word hits
/// with stride 1. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_10_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<3>(bases, s) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = init_index >> 2 & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = init_index & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        init_index = init_index << 8 | s_byte(bases, s + 3) as i32;
        index = init_index >> 6 & k_lut_word_mask;
        s += 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 10-letter word hits
/// with stride 2. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_10_2(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 2);

        if scan_range[0] % COMPRESSION_RATIO == 2 {
            init_index = s_bytes::<3>(bases, s) as i32;
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<3>(bases, s) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 2;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = init_index & k_lut_word_mask;
        s += 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 2;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 10-letter word hits
/// with stride 3. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_10_3(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 3);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                init_index = s_bytes::<2>(bases, s) as i32;
                s -= 2;
                entry = 3;
                break 'enter;
            }
            2 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                s -= 1;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = s_bytes::<3>(bases, s) as i32;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            init_index = s_bytes::<3>(bases, s) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 3;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            init_index = init_index << 8 | s_byte(bases, s + 3) as i32;
            index = init_index >> 6 & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 3;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = init_index & k_lut_word_mask;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 3;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        init_index = init_index << 8 | s_byte(bases, s + 4) as i32;
        index = init_index >> 2 & k_lut_word_mask;
        s += 3;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 3;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 11-letter word hits
/// with stride one plus a multiple of four. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_11_1_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 1);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                entry = 1;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<3>(bases, s) as i32;
            index = index >> 2;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<3>(bases, s) as i32;
            index = index & k_lut_word_mask;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<4>(bases, s) as i32;
            index = index >> 6 & k_lut_word_mask;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index =
            s_bytes::<4>(bases, s) as i32;
        index = index >> 4 & k_lut_word_mask;
        s += scan_step_byte + 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 11-letter word hits
/// with stride two plus a multiple of four. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_11_2_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let top_shift: i32;
    let bottom_shift: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 2);

        if scan_range[0] % 2 == 0 {
            top_shift = 2;
            bottom_shift = 6;
        } else {
            top_shift = 0;
            bottom_shift = 4;
        }

        if scan_range[0] % COMPRESSION_RATIO == 2 || scan_range[0] % COMPRESSION_RATIO == 3 {
            entry = 1;
            break 'enter;
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<3>(bases, s) as i32;
            index = index >> top_shift & k_lut_word_mask;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index =
            s_bytes::<4>(bases, s) as i32;
        index = index >> bottom_shift & k_lut_word_mask;
        s += scan_step_byte + 1;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 11-letter word hits
/// with stride three plus a multiple of four. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_scan_subject_11_3_mod4(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 3);

        match scan_range[0] % COMPRESSION_RATIO {
            1 => {
                s -= 2;
                entry = 3;
                break 'enter;
            }
            2 => {
                s -= 1;
                entry = 2;
                break 'enter;
            }
            3 => {
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = s_bytes::<3>(bases, s) as i32;
            index = index >> 2;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = s_bytes::<4>(bases, s) as i32;
            index = index >> 4 & k_lut_word_mask;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = (s_byte(bases, s + 1) as i32) << 24
                | (s_byte(bases, s + 2) as i32) << 16
                | (s_byte(bases, s + 3) as i32) << 8
                | s_byte(bases, s + 4) as i32;
            index = index >> 6 & k_lut_word_mask;
            s += scan_step_byte;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += scan_step;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = (s_byte(bases, s + 2) as i32) << 16 | (s_byte(bases, s + 3) as i32) << 8 | s_byte(bases, s + 4) as i32;
        index = index & k_lut_word_mask;
        s += scan_step_byte + 3;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += scan_step;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 11- or 12-letter
/// discontiguous words with stride 1. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_disc_word_scan_subject_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let mut accum: u64 = 0;
    let template_type: EDiscTemplateType = (*mb_lt).template_type;
    let template_length: i32 = (*mb_lt).template_length;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = scan_range[0] - scan_range[0] % COMPRESSION_RATIO;
        while index < scan_range[0] + template_length {
            accum = accum << 8 | s_byte(bases, s) as u64;
            s += 1;
            index += COMPRESSION_RATIO;
        }

        /* note that the part of the loop we jump to will
        depend on the number of extra bases (0-3) in the
        accumulator, and not on the value of scan_range[0] */
        match index - (scan_range[0] + template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                /* this branch of the main loop adds another
                byte from s[], which is not needed in the
                initial value of the accumulator */
                accum = accum >> 8;
                s -= 1;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = compute_discontiguous_index(accum, template_type);
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            accum = accum << 8 | s_byte(bases, s) as u64;
            s += 1;
            index = compute_discontiguous_index(accum >> 6, template_type);
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = compute_discontiguous_index(accum >> 4, template_type);
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = compute_discontiguous_index(accum >> 2, template_type);
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning 11- or 12-letter
/// discontiguous words with stride 1 and two separate templates.
/// Assumes a megablast lookup table, and that the two templates have
/// the same wordsize and length
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_disc_word_scan_subject_two_templates_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let mut index2: i32;
    let mut accum: u64 = 0;
    let template_type: EDiscTemplateType = (*mb_lt).template_type;
    let second_template_type: EDiscTemplateType = (*mb_lt).second_template_type;
    let template_length: i32 = (*mb_lt).template_length;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = scan_range[0] - scan_range[0] % COMPRESSION_RATIO;
        while index < scan_range[0] + template_length {
            accum = accum << 8 | s_byte(bases, s) as u64;
            s += 1;
            index += COMPRESSION_RATIO;
        }

        /* note that the part of the loop we jump to will
        depend on the number of extra bases (0-3) in the
        accumulator, and not on the value of scan_range[0] */
        match index - (scan_range[0] + template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                /* this branch of the main loop adds another
                byte from s[], which is not needed in the
                initial value of the accumulator */
                accum = accum >> 8;
                s -= 1;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = compute_discontiguous_index(accum, template_type);
            index2 = compute_discontiguous_index(accum, second_template_type);
            MB_ACCESS_HITS2!(arrays, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            accum = accum << 8 | s_byte(bases, s) as u64;
            s += 1;
            index = compute_discontiguous_index(accum >> 6, template_type);
            index2 = compute_discontiguous_index(accum >> 6, second_template_type);
            MB_ACCESS_HITS2!(arrays, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = compute_discontiguous_index(accum >> 4, template_type);
            index2 = compute_discontiguous_index(accum >> 4, second_template_type);
            MB_ACCESS_HITS2!(arrays, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = compute_discontiguous_index(accum >> 2, template_type);
        index2 = compute_discontiguous_index(accum >> 2, second_template_type);
        MB_ACCESS_HITS2!(arrays, index, index2, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning discontiguous
/// words corresponding to the 11-of-18 coding template and stride 1.
/// Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_disc_word_scan_subject_11_18_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let k_template_length: i32 = 18;
    let mut lo: u32 = 0;
    let mut hi: u32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!((*mb_lt).template_length == 18);
        debug_assert!((*mb_lt).template_type == eDiscTemplate_11_18_Coding);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = scan_range[0] - scan_range[0] % COMPRESSION_RATIO;
        while index < scan_range[0] + k_template_length {
            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | s_byte(bases, s) as u32;
            s += 1;
            index += COMPRESSION_RATIO;
        }

        match index - (scan_range[0] + k_template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                s -= 1;
                lo = lo >> 8 | hi << 24;
                hi = hi >> 8;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = (lo & 0x00000003
                | (lo & 0x000000f0) >> 2
                | (lo & 0x00003c00) >> 4
                | (lo & 0x00030000) >> 6
                | (lo & 0x03c00000) >> 10
                | (lo & 0xf0000000) >> 12
                | (hi & 0x0000000c) << 18) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | s_byte(bases, s) as u32;
            s += 1;

            index = ((lo & 0x000000c0) >> 6
                | (lo & 0x00003c00) >> 8
                | (lo & 0x000f0000) >> 10
                | (lo & 0x00c00000) >> 12
                | (lo & 0xf0000000) >> 16
                | (hi & 0x0000003c) << 14
                | (hi & 0x00000300) << 12) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = ((lo & 0x00000030) >> 4
                | (lo & 0x00000f00) >> 6
                | (lo & 0x0003c000) >> 8
                | (lo & 0x00300000) >> 10
                | (lo & 0x3c000000) >> 14
                | (hi & 0x0000000f) << 16
                | (hi & 0x000000c0) << 14) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = ((lo & 0x0000000c) >> 2
            | (lo & 0x000003c0) >> 4
            | (lo & 0x0000f000) >> 6
            | (lo & 0x000c0000) >> 8
            | (lo & 0x0f000000) >> 12
            | (lo & 0xc0000000) >> 14
            | (hi & 0x00000003) << 18
            | (hi & 0x00000030) << 16) as i32;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Scan the compressed subject sequence, returning discontiguous
/// words corresponding to the 11-of-21 coding template and stride 1.
/// Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_mb_disc_word_scan_subject_11_21_1(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let mb_lt = lookup_wrap.table::<BlastMBLookupTable>();
    let arrays = MBLookupArrays::from(mb_lt);
    let bases: &[u8] = &subject.sequence;
    let mut s: i32 = scan_range[0] / COMPRESSION_RATIO;
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let k_template_length: i32 = 21;
    let mut lo: u32 = 0;
    let mut hi: u32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!((*mb_lt).template_length == 21);
        debug_assert!((*mb_lt).template_type == eDiscTemplate_11_21_Coding);
        max_hits -= (*mb_lt).longest_chain;

        index = scan_range[0] - scan_range[0] % COMPRESSION_RATIO;
        while index < scan_range[0] + k_template_length {
            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | s_byte(bases, s) as u32;
            s += 1;
            index += COMPRESSION_RATIO;
        }

        match index - (scan_range[0] + k_template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                s -= 1;
                lo = lo >> 8 | hi << 24;
                hi = hi >> 8;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    UNROLLED_LOOP!('scan, entry, {
        if entry == 0 && !(scan_range[0] <= scan_range[1]) {
            break;
        }
        if entry <= 0 {
            index = (lo & 0x00000003
                | (lo & 0x000000f0) >> 2
                | (lo & 0x00000c00) >> 4
                | (lo & 0x000f0000) >> 8
                | (lo & 0x00c00000) >> 10
                | (lo & 0xf0000000) >> 14
                | (hi & 0x0000000c) << 16
                | (hi & 0x00000300) << 12) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 1 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | s_byte(bases, s) as u32;
            s += 1;

            index = ((lo & 0x000000c0) >> 6
                | (lo & 0x00003c00) >> 8
                | (lo & 0x00030000) >> 10
                | (lo & 0x03c00000) >> 14
                | (lo & 0x30000000) >> 16
                | (hi & 0x0000003c) << 12
                | (hi & 0x00000300) << 10
                | (hi & 0x0000c000) << 6) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if entry <= 2 {
            if scan_range[0] > scan_range[1] {
                break;
            }

            index = ((lo & 0x00000030) >> 4
                | (lo & 0x00000f00) >> 6
                | (lo & 0x0000c000) >> 8
                | (lo & 0x00f00000) >> 12
                | (lo & 0x0c000000) >> 14
                | (hi & 0x0000000f) << 14
                | (hi & 0x000000c0) << 12
                | (hi & 0x00003000) << 8) as i32;
            MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
            scan_range[0] += 1;
        }
        if scan_range[0] > scan_range[1] {
            break;
        }

        index = ((lo & 0x0000000c) >> 2
            | (lo & 0x000003c0) >> 4
            | (lo & 0x00003000) >> 6
            | (lo & 0x003c0000) >> 10
            | (lo & 0x03000000) >> 12
            | (lo & 0xc0000000) >> 16
            | (hi & 0x00000003) << 16
            | (hi & 0x00000030) << 14
            | (hi & 0x00000c00) << 10) as i32;
        MB_ACCESS_HITS!(arrays, index, total_hits, max_hits, offset_pairs, scan_range);
        scan_range[0] += 1;
    });
    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a megablast lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn s_mb_choose_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    /* the specialized scanning routines below account for
    anything the nucleotide lookup table construction
    currently chooses. If a specialized routine is not
    available, revert to a slower general-purpose routine.

    Note that when the stride is a multiple of 4, the
    general-purpose routine is about as efficient as
    possible */
    debug_assert!(lookup_wrap.lut_type() == eMBLookupTable);
    let mb_lt = lookup_wrap.table_mut::<BlastMBLookupTable>();


    if (*mb_lt).discontiguous != 0 {
        if (*mb_lt).two_templates != 0 {
            (*mb_lt).scansub_callback =
                Some(s_mb_disc_word_scan_subject_two_templates_1);
        } else if (*mb_lt).template_type == eDiscTemplate_11_18_Coding {
            (*mb_lt).scansub_callback = Some(s_mb_disc_word_scan_subject_11_18_1);
        } else if (*mb_lt).template_type == eDiscTemplate_11_21_Coding {
            (*mb_lt).scansub_callback = Some(s_mb_disc_word_scan_subject_11_21_1);
        } else {
            (*mb_lt).scansub_callback = Some(s_mb_disc_word_scan_subject_1);
        }
    } else {
        let scan_step: i32 = (*mb_lt).scan_step;

        match (*mb_lt).lut_word_length {
            9 => {
                if scan_step == 1 {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_9_1);
                }
                if scan_step == 2 {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_9_2);
                } else {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_any);
                }
            }
            10 => {
                if scan_step == 1 {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_10_1);
                } else if scan_step == 2 {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_10_2);
                } else if scan_step == 3 {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_10_3);
                } else {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_any);
                }
            }
            11 => match scan_step % COMPRESSION_RATIO {
                0 => {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_any);
                }
                1 => {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_11_1_mod4);
                }
                2 => {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_11_2_mod4);
                }
                3 => {
                    (*mb_lt).scansub_callback = Some(s_mb_scan_subject_11_3_mod4);
                }
                _ => {}
            },
            12 | 16 => {
                /* lookup tables of width 12 are only used
                for very large queries, and the latency of
                cache misses dominates the runtime in that
                case. Thus the extra arithmetic in the generic
                routine isn't performance-critical */
                (*mb_lt).scansub_callback = Some(s_mb_scan_subject_any);
            }
            _ => {}
        }
    }
}

/// Diagnostics for scanning with NaHashLookupTable
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct SNaHashLookupScanDiags {
    pub not_pv: i32,
    pub not_backbone: i32,
    pub hits: i32,
    pub h_num_words: [i32; 5],
    pub missed: i32,
    pub present: i32,
}

pub fn s_blast_na_hash_lookup_retieve_hits(
    lookup: &BlastNaHashLookupTable,
    index: u32,
    s_off: i32,
    offset_pairs: &mut [BlastOffsetPair],
    _diags: &SNaHashLookupScanDiags,
) -> i32 {
    let hashed_index: i64;
    let pv_array_bts: i32 = lookup.pv_array_bts;
    let k_mask: u32 = lookup.mask as u32;
    let mut num_hits: i32 = 0;
    let hash_func: TNaLookupHashFunction =
        lookup.hash_callback;

    /* test word in pv array */
    if PV_TEST(lookup.pv.as_deref().unwrap_or_default(), index as i64, pv_array_bts) == 0 {
        return 0;
    }

    /* access words in lookup table */
    hashed_index = hash_func.expect("there is a hash function")(&index.to_ne_bytes(), k_mask) as i64;
    let cell: &NaHashLookupBackboneCell = &lookup.thick_backbone.as_deref().unwrap_or_default()[hashed_index as usize];
    if cell.num_words > 0 {
        let mut cursor: i32 = -1;

        /* if words are in thick backbone */
        if (cell.num_words as i32) <= NA_WORDS_PER_HASH {
            let mut i: i32;
            i = 0;
            while i < cell.num_words as i32 {
                if cell.words[i as usize] == index {
                    /* if offsets are in thick backbone, access them */
                    if cell.num_offsets[i as usize] > 0 {
                        /* get offsets */
                        let mut j: i32;
                        let mut start: i32 = 0;

                        j = 0;
                        while j < i {
                            start += cell.num_offsets[j as usize] as i32;
                            j += 1;
                        }

                        j = 0;
                        while j < cell.num_offsets[i as usize] as i32 {
                            debug_assert!(start + j <= NA_OFFSETS_PER_HASH);
                            offset_pairs[num_hits as usize] =
                                BlastOffsetPair::of(cell.offsets[(start + j) as usize] as u32, s_off as u32);

                            num_hits += 1;
                            j += 1;
                        }
                    } else {
                        /* otherwise get pointer to the overflow array */
                        cursor = cell.offsets[0];
                    }
                    break;
                }
                i += 1;
            }
        } else {
            /* otherwise get pointer to the overflow array */
            cursor = cell.offsets[0];
        }

        /* aceess overflow array */
        if cursor >= 0 {
            let mut k: i32 = 0;
            let mut overflow: &[i32] = &lookup.overflow.as_deref().unwrap_or_default()[cell.offsets[0] as usize..];

            /* cursor points to beginning of data for a given hashed
            word; the data are: word, number of offsets, offsets,
            next word, ... */
            k = 0;
            while k < cell.num_words as i32 {
                let word: u32 = overflow[0] as u32;
                let num_offsets: i32 = overflow[1];
                let mut i: i32;

                if word != index {
                    overflow = &overflow[(num_offsets + 2) as usize..];
                    k += 1;
                    continue;
                }

                overflow = &overflow[2..];
                i = 0;
                while i < num_offsets {
                    debug_assert!(overflow[i as usize] >= 0);
                    offset_pairs[(num_hits + i) as usize] =
                        BlastOffsetPair::of(overflow[i as usize] as u32, s_off as u32);
                    i += 1;
                }
                num_hits += i;
                break;
                k += 1;
            }
        }
    }

    num_hits
}

/// Scan the compressed subject sequence, returning 9-to-12 letter word hits
/// with arbitrary stride. Assumes a megablast lookup table
/// @param lookup_wrap Pointer to the (wrapper to) lookup table [in]
/// @param subject The (compressed) sequence to be scanned for words [in]
/// @param offset_pairs Array of query and subject positions where words are
///                found [out]
/// @param max_hits The allocated size of the above array - how many offsets
///        can be returned [in]
/// @param scan_range The starting and ending pos to be scanned [in]
///        on exit, scan_range[0] is updated to be the stopping pos [out]
pub fn s_blast_na_hash_scan_subject_any(
    lookup_wrap: &LookupTableWrap,
    subject: &BLAST_SequenceBlk,
    offset_pairs: &mut [BlastOffsetPair],
    mut max_hits: i32,
    scan_range: &mut [i32; 2],
) -> i32 {
    let lookup = lookup_wrap.table::<BlastNaHashLookupTable>();
    let mut s: i32;
    let bases: &[u8] = &subject.sequence;
    let mask: i64 = ((1u64 << 32) - 1) as i64;
    let mut total_hits: i32 = 0;
    let lut_word_length: i32 = (*lookup).lut_word_length;
    let scan_step: i32 = (*lookup).scan_step;
    let diags = SNaHashLookupScanDiags::default();

    debug_assert!(lookup_wrap.lut_type() == eNaHashLookupTable);
    debug_assert!(lut_word_length == 16);

    /* Since the test for number of hits here is done after adding them,
    subtract the longest chain length from the allowed offset array size. */
    max_hits -= (*lookup).longest_chain;

    if lut_word_length == 16 && scan_step == 1 {
        /* scan for lookup table width 16 and stride 1 */
        let mut w: i64;
        let mut shift: i32;
        let mut index: u32;

        s = scan_range[0] / COMPRESSION_RATIO;
        w = s_bytes::<4>(bases, s) as i64;
        if scan_range[0] % COMPRESSION_RATIO != 0 {
            w = w << 8 | s_byte(bases, s + 4) as i64;
        }
        shift = 2 * (COMPRESSION_RATIO - scan_range[0] % COMPRESSION_RATIO);
        while scan_range[0] <= scan_range[1] {
            if scan_range[0] % COMPRESSION_RATIO == 0 {
                s = scan_range[0] / COMPRESSION_RATIO;
                w = w << 8 | s_byte(bases, s + 4) as i64;
                shift = 8;
            }

            index = (w >> shift & mask) as u32;

            shift -= 2;
            debug_assert!(shift >= 0);

            if total_hits >= max_hits {
                break;
            }

            total_hits += s_blast_na_hash_lookup_retieve_hits(
                &*lookup,
                index,
                scan_range[0],
                &mut offset_pairs[total_hits as usize..],
                &diags,
            );
            scan_range[0] += scan_step;
        }
    } else if lut_word_length == 16 {
        let mut w: i64;
        let mut shift: i32;
        let mut index: u32;

        while scan_range[0] <= scan_range[1] {
            s = scan_range[0] / COMPRESSION_RATIO;
            w = s_bytes::<4>(bases, s) as i64;
            if scan_range[0] % COMPRESSION_RATIO != 0 {
                w = w << 8 | s_byte(bases, s + 4) as i64;
                shift = 2 * (COMPRESSION_RATIO - scan_range[0] % COMPRESSION_RATIO);
                index = (w >> shift & mask) as u32;
            } else {
                index = w as u32;
            }

            if total_hits >= max_hits {
                break;
            }

            total_hits += s_blast_na_hash_lookup_retieve_hits(
                &*lookup,
                index,
                scan_range[0],
                &mut offset_pairs[total_hits as usize..],
                &diags,
            );
            scan_range[0] += scan_step;
        }
    } else {
        /* scanning modes with different strides are not implemented */
        debug_assert!(false);

        return -1;
    }

    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a standard blastn lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn s_na_hash_choose_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    debug_assert!(lookup_wrap.lut_type() == eNaHashLookupTable);
    let lookup = lookup_wrap.table_mut::<BlastNaHashLookupTable>();


    (*lookup).scansub_callback = Some(s_blast_na_hash_scan_subject_any);
}

/// Choose the most appropriate function to scan through
/// nucleotide subject sequences
/// @param lookup_wrap Structure containing lookup table [in][out]
pub extern "C-unwind" fn blast_choose_nucleotide_scan_subject(lookup_wrap: &mut LookupTableWrap) {
    if lookup_wrap.lut_type() == eNaLookupTable {
        s_na_choose_scan_subject(lookup_wrap);
    } else if lookup_wrap.lut_type() == eSmallNaLookupTable {
        s_small_na_choose_scan_subject(lookup_wrap);
    } else if lookup_wrap.lut_type() == eNaHashLookupTable {
        s_na_hash_choose_scan_subject(lookup_wrap);
    } else {
        s_mb_choose_scan_subject(lookup_wrap);
    }
}

pub fn blast_choose_nucleotide_scan_subject_any(
    lookup_wrap: &LookupTableWrap,
) -> TNaScanSubjectFunction {
    if lookup_wrap.lut_type() == eNaLookupTable {
        return Some(s_blast_na_scan_subject_any);
    }

    if lookup_wrap.lut_type() == eSmallNaLookupTable {
        return Some(s_blast_small_na_scan_subject_any);
    }

    if lookup_wrap.lut_type() == eNaHashLookupTable {
        return Some(s_blast_na_hash_scan_subject_any);
    }

    Some(s_mb_scan_subject_any)
}
