//! Port of `include/algo/blast/core/blast_nascan.h` and `src/algo/blast/core/blast_nascan.c` (NCBI BLAST+ 2.17.0).

#![allow(unused_comparisons)] // of the original's assertions
use core::ffi::{c_long, c_void};
use crate::algo::blast::core::c_array::array_ptr;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, COMPRESSION_RATIO, eNoSubjMasking};
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_ARRAY_MASK, PV_TEST, TNaLookupHashFunction};
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaHashLookupTable, BlastNaLookupTable, BlastSmallNaLookupTable, EDiscTemplateType, NA_HITS_PER_CELL, NA_OFFSETS_PER_HASH, NA_WORDS_PER_HASH, NaHashLookupBackboneCell, compute_discontiguous_index, eDiscTemplate_11_18_Coding, eDiscTemplate_11_21_Coding};
use crate::algo::blast::core::blast_options::{eMBLookupTable, eNaHashLookupTable, eNaLookupTable, eSmallNaLookupTable};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_std::INT4_MAX;
use ncbi_toolkit::c_compat::post_inc;

// ===== include/algo/blast/core/blast_nascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TNaScanSubjectFunction = Option<unsafe extern "C-unwind" fn(*const LookupTableWrap, *const BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32>;

// ===== src/algo/blast/core/blast_nascan.c =====

/// Retrieve the number of query offsets associated with this subject word.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @return The number of query offsets associated with this subject word.
#[inline]
pub unsafe extern "C-unwind" fn s_blast_lookup_get_num_hits(lookup: *mut BlastNaLookupTable, index: i32) -> i32 {
    let pv: *mut u32 = array_ptr(&(*lookup).pv);
    if *pv.offset((index >> PV_ARRAY_BTS) as isize) & 1u32 << (index & PV_ARRAY_MASK) != 0 {
        return (*array_ptr(&(*lookup).thick_backbone).offset(index as isize)).num_used;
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
pub unsafe extern "C-unwind" fn s_blast_lookup_retrieve(
    lookup: *mut BlastNaLookupTable,
    index: i32,
    offset_pairs: *mut BlastOffsetPair,
    s_off: i32,
) {
    let lookup_pos: *mut i32;
    let num_hits: i32 = (*array_ptr(&(*lookup).thick_backbone).offset(index as isize)).num_used;
    let mut i: i32;

    /* determine if hits live in the backbone or the overflow array */
    if num_hits <= NA_HITS_PER_CELL {
        lookup_pos = (&raw mut (*array_ptr(&(*lookup).thick_backbone).offset(index as isize)).payload.entries).cast();
    } else {
        lookup_pos = array_ptr(&(*lookup).overflow)
            .offset((*array_ptr(&(*lookup).thick_backbone).offset(index as isize)).payload.overflow_cursor as isize);
    }

    /* Copy the (query,subject) offset pairs to the destination. */
    i = 0;
    while i < num_hits {
        (*offset_pairs.offset(i as isize)).qs_offsets.q_off = *lookup_pos.offset(i as isize) as u32;
        (*offset_pairs.offset(i as isize)).qs_offsets.s_off = s_off as u32;
        i += 1;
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
pub unsafe extern "C-unwind" fn s_blast_na_scan_subject_8_4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mut s: *mut u8;
    let abs_start: *mut u8;
    let s_end: *mut u8;
    let lookup: *mut BlastNaLookupTable;
    let mut num_hits: i32;
    let mut total_hits: i32 = 0;

    debug_assert!((*lookup_wrap).lut_type == eNaLookupTable);
    lookup = (*lookup_wrap).lut.cast();

    debug_assert!((*lookup).lut_word_length == 8);

    abs_start = (*subject).sequence;
    s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    s_end = abs_start.offset((*scan_range.add(1) / COMPRESSION_RATIO) as isize);

    while s <= s_end {
        let index: i32 = (*s.add(0) as i32) << 8 | *s.add(1) as i32;

        num_hits = s_blast_lookup_get_num_hits(lookup, index);
        if num_hits == 0 {
            s = s.add(1);
            continue;
        }
        if num_hits > max_hits - total_hits {
            break;
        }

        s_blast_lookup_retrieve(
            lookup,
            index,
            offset_pairs.offset(total_hits as isize),
            (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32,
        );
        total_hits += num_hits;
        s = s.add(1);
    }
    *scan_range.add(0) = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;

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
pub unsafe extern "C-unwind" fn s_blast_na_scan_subject_any(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastNaLookupTable;
    let mut s: *mut u8;
    let abs_start: *mut u8;
    let mut num_hits: i32;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut scan_step: i32;
    let mask: i32;
    let lut_word_length: i32;

    debug_assert!((*lookup_wrap).lut_type == eNaLookupTable);
    lookup = (*lookup_wrap).lut.cast();

    abs_start = (*subject).sequence;
    mask = (*lookup).mask;
    scan_step = (*lookup).scan_step;
    lut_word_length = (*lookup).lut_word_length;

    debug_assert!((*lookup).scan_step > 0);

    if lut_word_length > 5 {
        /* perform scanning for lookup tables of width 6, 7, and 8. These
        widths require two bytes of the compressed subject sequence, and
        possibly a third if the word is not aligned on a 4-base boundary */
        if scan_step % COMPRESSION_RATIO == 0 && (*subject).mask_type == eNoSubjMasking {
            /* for strides that are a multiple of 4, words are always aligned
            and two bytes of the subject sequence will always hold a
            complete word (plus possible extra bases that must be shifted
            away). s_end below always points to the second-to-last byte of
            subject, so we will never fetch the byte beyond the end of
            subject */
            let s_end: *mut u8 = abs_start.offset((*scan_range.add(1) / COMPRESSION_RATIO) as isize);
            let shift: i32 = 2 * (8 - lut_word_length);
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
            scan_step = scan_step / COMPRESSION_RATIO;

            while s <= s_end {
                index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                index = index >> shift;

                num_hits = s_blast_lookup_get_num_hits(lookup, index);
                if num_hits == 0 {
                    s = s.offset(scan_step as isize);
                    continue;
                }
                if num_hits > max_hits - total_hits {
                    break;
                }

                s_blast_lookup_retrieve(
                    lookup,
                    index,
                    offset_pairs.offset(total_hits as isize),
                    (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32,
                );
                total_hits += num_hits;
                s = s.offset(scan_step as isize);
            }
            *scan_range.add(0) = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;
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
            while *scan_range.add(0) <= *scan_range.add(1) {
                let shift: i32 = 2 * (12 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
                s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

                index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                index = index >> shift & mask;

                num_hits = s_blast_lookup_get_num_hits(lookup, index);

                if num_hits == 0 {
                    *scan_range.add(0) += scan_step;
                    continue;
                }
                if num_hits > max_hits - total_hits {
                    break;
                }

                s_blast_lookup_retrieve(
                    lookup,
                    index,
                    offset_pairs.offset(total_hits as isize),
                    *scan_range.add(0),
                );
                total_hits += num_hits;
                *scan_range.add(0) += scan_step;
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
        while *scan_range.add(0) <= *scan_range.add(1) {
            let shift: i32 = 2 * (8 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

            index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = index >> shift & mask;

            num_hits = s_blast_lookup_get_num_hits(lookup, index);

            if num_hits == 0 {
                *scan_range.add(0) += scan_step;
                continue;
            }
            if num_hits > max_hits - total_hits {
                break;
            }

            s_blast_lookup_retrieve(
                lookup,
                index,
                offset_pairs.offset(total_hits as isize),
                *scan_range.add(0),
            );
            total_hits += num_hits;
            *scan_range.add(0) += scan_step;
        }
    }

    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a standard blastn lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub unsafe extern "C-unwind" fn s_na_choose_scan_subject(lookup_wrap: *mut LookupTableWrap) {
    let lookup: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();

    debug_assert!((*lookup_wrap).lut_type == eNaLookupTable);

    if (*lookup).lut_word_length == 8 && (*lookup).scan_step == 4 {
        (*lookup).scansub_callback = s_blast_na_scan_subject_8_4 as *const () as *mut c_void;
    } else {
        (*lookup).scansub_callback = s_blast_na_scan_subject_any as *const () as *mut c_void;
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
pub unsafe extern "C-unwind" fn s_blast_small_na_retrieve_hits(offset_pairs: *mut BlastOffsetPair, mut index: i32, s_off: i32, total_hits: i32, overflow: *mut i16) -> i32 {
    if index >= 0 {
        (*offset_pairs.offset(total_hits as isize)).qs_offsets.q_off = index as u32;
        (*offset_pairs.offset(total_hits as isize)).qs_offsets.s_off = s_off as u32;
        return 1;
    } else {
        let mut num_hits: i32 = 0;
        let mut src_off: i32 = -index;
        index = *overflow.offset(src_off as isize) as i32;
        src_off = src_off.unchecked_add(1);
        loop {
            (*offset_pairs.offset(total_hits.unchecked_add(num_hits) as isize)).qs_offsets.q_off = index as u32;
            (*offset_pairs.offset(total_hits.unchecked_add(num_hits) as isize)).qs_offsets.s_off = s_off as u32;
            num_hits = num_hits.unchecked_add(1);
            index = *overflow.offset(src_off as isize) as i32;
            src_off = src_off.unchecked_add(1);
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
                *$scan_range.add(0) += $x;
                break $scan;
            }
            $total_hits += s_blast_small_na_retrieve_hits($offset_pairs,
                                                $index, *$scan_range.add(0) + $x,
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_8_4(lookup_wrap: *const LookupTableWrap, subject: *const BLAST_SequenceBlk, offset_pairs: *mut BlastOffsetPair, mut max_hits: i32, scan_range: *mut i32) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    const kLutWordLength: i32 = 8;
    const kLutWordMask: i32 = (1 << (2 * kLutWordLength)) - 1;
    let num_words: i32 = (*scan_range.add(1) - *scan_range.add(0)) / 4 + 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut init_index: i32;
    let mut index: i32;

    debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
    debug_assert!((*lookup).lut_word_length == 8);
    debug_assert!((*lookup).scan_step == 4);
    max_hits -= (*lookup).longest_chain;

    init_index = *s.add(0) as i32;

    'scan: {
        /* The step at C label byte_<n>. */
        macro_rules! byte {
            ($n:literal, $x:literal) => {
                init_index = init_index << 8 | *s.wrapping_add($n + 1) as i32;
                if $n == 7 { /* C advances s before the last lookup */
                    s = s.wrapping_add(8);
                }
                index = *backbone.offset((init_index & kLutWordMask) as isize) as i32;
                SMALL_NA_ACCESS_HITS!($x, 'scan, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            };
        }

        /* C jumps into the unrolled loop here (switch + goto byte_<n>). Rust
           cannot, so the first, partial pass is written out on its own. */
        let entry: i32 = num_words % 8;
        if entry > 0 {
            let skip: i32 = 8 - entry;
            s = s.wrapping_sub(skip as usize);
            *scan_range.add(0) -= skip * 4;
            if skip <= 1 { byte!(1, 4); }
            if skip <= 2 { byte!(2, 8); }
            if skip <= 3 { byte!(3, 12); }
            if skip <= 4 { byte!(4, 16); }
            if skip <= 5 { byte!(5, 20); }
            if skip <= 6 { byte!(6, 24); }
            byte!(7, 28);
            *scan_range.add(0) += 32;
        }

        while *scan_range.add(0) <= *scan_range.add(1) {
            byte!(0, 0);
            byte!(1, 4);
            byte!(2, 8);
            byte!(3, 12);
            byte!(4, 16);
            byte!(5, 20);
            byte!(6, 24);
            byte!(7, 28);
            *scan_range.add(0) += 32;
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_any(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let abs_start: *mut u8 = (*subject).sequence;
    let mut s: *mut u8;
    let mut s_off: i32;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut scan_step: i32 = (*lookup).scan_step;
    let mask: i32 = (*lookup).mask;
    let lut_word_length: i32 = (*lookup).lut_word_length;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);

    debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
    debug_assert!(scan_step > 0);
    max_hits -= (*lookup).longest_chain;

    if lut_word_length > 5 {
        /* perform scanning for lookup tables of width 6, 7, and 8. These
        widths require two bytes of the compressed subject sequence, and
        possibly a third if the word is not aligned on a 4-base boundary */
        if scan_step % COMPRESSION_RATIO == 0 && (*subject).mask_type == eNoSubjMasking {
            /* for strides that are a multiple of 4, words are always aligned
            and two bytes of the subject sequence will always hold a
            complete word (plus possible extra bases that must be shifted
            away). s_end below always points to the second-to-last byte of
            subject, so we will never fetch the byte beyond the end of
            subject */
            let s_end: *mut u8 = abs_start.offset((*scan_range.add(1) / COMPRESSION_RATIO) as isize);
            let shift: i32 = 2 * (8 - lut_word_length);
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
            scan_step = scan_step / COMPRESSION_RATIO;

            while s <= s_end {
                index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                index = *backbone.offset((index >> shift) as isize) as i32;
                if index != -1 {
                    if total_hits > max_hits {
                        break;
                    }

                    s_off = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;
                    total_hits +=
                        s_blast_small_na_retrieve_hits(offset_pairs, index, s_off, total_hits, overflow);
                }
                s = s.offset(scan_step as isize);
            }
            *scan_range.add(0) = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;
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
            'l2: while *scan_range.add(0) <= *scan_range.add(1) {
                let shift: i32 = 2 * (12 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
                s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

                index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                index = *backbone.offset((index >> shift & mask) as isize) as i32;
                SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
                *scan_range.add(0) += scan_step;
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
        'l3: while *scan_range.add(0) <= *scan_range.add(1) {
            let shift: i32 = 2 * (8 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

            index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((index >> shift & mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l3, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_4_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 4;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 4);
        debug_assert!((*lookup).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = *s.add(0) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = *s.add(0) as i32;
            index = *backbone.offset(init_index as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            init_index = init_index << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 6 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index >> 4 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        s = s.add(1);
        index = *backbone.offset((init_index >> 2 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 1;
        entry = 0;
    }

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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_5_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 5;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 5);
        debug_assert!((*lookup).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 6) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index >> 4 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index >> 2 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        s = s.add(1);
        index = *backbone.offset((init_index & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_6_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 6;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 6);
        debug_assert!((*lookup).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 4) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index >> 2 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        init_index = init_index << 8 | *s.add(2) as i32;
        s = s.add(1);
        index = *backbone.offset((init_index >> 6 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_6_2(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 6;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 6);
        debug_assert!((*lookup).scan_step == 2);

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            entry = 1;
            break 'enter;
        }
    }
    'l1: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 4) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 2;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        s = s.add(1);
        index = *backbone.offset((init_index & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 2;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_7_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 2) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = *backbone.offset((init_index & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            init_index = init_index << 8 | *s.add(2) as i32;
            index = *backbone.offset((init_index >> 6 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        s = s.add(1);
        index = *backbone.offset((init_index >> 4 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_7_2(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 2);

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            entry = 1;
            break 'enter;
        }
    }
    'l1: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 2) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 2;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        init_index = init_index << 8 | *s.add(2) as i32;
        s = s.add(1);
        index = *backbone.offset((init_index >> 6 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 2;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_7_3(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 7;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    let mut init_index: i32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 7);
        debug_assert!((*lookup).scan_step == 3);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                s = s.sub(2);
                entry = 3;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                s = s.sub(1);
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            index = *backbone.offset((init_index >> 2 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 3;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            init_index = init_index << 8 | *s.add(2) as i32;
            index = *backbone.offset((init_index >> 4 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 3;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            init_index = init_index << 8 | *s.add(3) as i32;
            index = *backbone.offset((init_index >> 6 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += 3;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        s = s.add(3);
        index = *backbone.offset((init_index & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += 3;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_8_1_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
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
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset(index as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset((index >> 6 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset((index >> 4 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
        s = s.offset((scan_step_byte + 1) as isize);
        index = *backbone.offset((index >> 2 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_8_2_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 2);

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 {
            entry = 1;
            break 'enter;
        }
    }
    'l1: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset(index as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
        s = s.offset((scan_step_byte + 1) as isize);
        index = *backbone.offset((index >> 4 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l1, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_blast_small_na_scan_subject_8_3_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 8;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let scan_step: i32 = (*lookup).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = array_ptr(&(*lookup).final_backbone);
    let overflow: *mut i16 = array_ptr(&(*lookup).overflow);
    let mut index: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*lookup).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);
        debug_assert!((*lookup).lut_word_length == 8);
        debug_assert!((*lookup).scan_step % COMPRESSION_RATIO == 3);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                s = s.sub(2);
                entry = 3;
                break 'enter;
            }
            2 => {
                s = s.sub(1);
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
    'l2: loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset(index as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset((index >> 2 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(1) as i32) << 16 | (*s.add(2) as i32) << 8 | *s.add(3) as i32;
            s = s.offset(scan_step_byte as isize);
            index = *backbone.offset((index >> 4 & k_lut_word_mask) as isize) as i32;
            SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = (*s.add(2) as i32) << 16 | (*s.add(3) as i32) << 8 | *s.add(4) as i32;
        s = s.offset((scan_step_byte + 3) as isize);
        index = *backbone.offset((index >> 6 & k_lut_word_mask) as isize) as i32;
        SMALL_NA_ACCESS_HITS!(0, 'l2, index, total_hits, max_hits, scan_range, offset_pairs, overflow);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a small-query blastn lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub unsafe extern "C-unwind" fn s_small_na_choose_scan_subject(lookup_wrap: *mut LookupTableWrap) {
    /* the specialized scanning routines below account for
    anything the nucleotide lookup table construction
    currently chooses. If a specialized routine is not
    available, revert to a slower general-purpose routine.

    Note that when the stride is a multiple of 4, the
    general-purpose routine is about as efficient as
    possible, except when the stride is exactly 4; in
    that case there is a specialized routine for word
    size 8 (the most common) */
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let scan_step: i32 = (*lookup).scan_step;

    debug_assert!((*lookup_wrap).lut_type == eSmallNaLookupTable);

    match (*lookup).lut_word_length {
        4 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_4_1 as *const () as *mut c_void;
            } else {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_any as *const () as *mut c_void;
            }
        }
        5 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_5_1 as *const () as *mut c_void;
            } else {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_any as *const () as *mut c_void;
            }
        }
        6 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_6_1 as *const () as *mut c_void;
            } else if scan_step == 2 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_6_2 as *const () as *mut c_void;
            } else {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_any as *const () as *mut c_void;
            }
        }
        7 => {
            if scan_step == 1 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_7_1 as *const () as *mut c_void;
            } else if scan_step == 2 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_7_2 as *const () as *mut c_void;
            } else if scan_step == 3 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_7_3 as *const () as *mut c_void;
            } else {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_any as *const () as *mut c_void;
            }
        }
        8 => {
            if scan_step == 4 {
                (*lookup).scansub_callback = s_blast_small_na_scan_subject_8_4 as *const () as *mut c_void;
            } else {
                match scan_step % COMPRESSION_RATIO {
                    0 => {
                        (*lookup).scansub_callback =
                            s_blast_small_na_scan_subject_any as *const () as *mut c_void;
                    }
                    1 => {
                        (*lookup).scansub_callback =
                            s_blast_small_na_scan_subject_8_1_mod4 as *const () as *mut c_void;
                    }
                    2 => {
                        (*lookup).scansub_callback =
                            s_blast_small_na_scan_subject_8_2_mod4 as *const () as *mut c_void;
                    }
                    3 => {
                        (*lookup).scansub_callback =
                            s_blast_small_na_scan_subject_8_3_mod4 as *const () as *mut c_void;
                    }
                    _ => {}
                }
            }
        }
        _ => {}
    }
}

/// Determine if this subject word occurs in the query.
/// @param lookup The lookup table to read from. [in]
/// @param index The index value of the word to retrieve. [in]
/// @return 1 if there are hits, 0 otherwise.
#[inline]
pub unsafe extern "C-unwind" fn s_blast_mb_lookup_has_hits(lookup: *mut BlastMBLookupTable, index: i64) -> i32 {
    let pv: *mut u32 = array_ptr(&(*lookup).pv_array);
    let pv_array_bts: i32 = (*lookup).pv_array_bts;

    if PV_TEST(pv, index, pv_array_bts) != 0 {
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
pub unsafe extern "C-unwind" fn s_blast_mb_lookup_retrieve(
    lookup: *mut BlastMBLookupTable,
    index: i64,
    offset_pairs: *mut BlastOffsetPair,
    s_off: i32,
) -> i32 {
    let mut i: i32 = 0;
    let mut q_off: i32 = *array_ptr(&(*lookup).hashtable).offset(index as isize);

    while q_off != 0 {
        (*offset_pairs.offset(i as isize)).qs_offsets.q_off = (q_off - 1) as u32;
        (*offset_pairs.offset(post_inc!(i) as isize)).qs_offsets.s_off = s_off as u32;
        q_off = *array_ptr(&(*lookup).next_pos).offset(q_off as isize);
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
pub unsafe extern "C-unwind" fn s_blast_mb_lookup_retrieve2(
    lookup: *mut BlastMBLookupTable,
    index: i64,
    offset_pairs: *mut BlastOffsetPair,
    s_off: i32,
) -> i32 {
    let mut i: i32 = 0;
    let mut q_off: i32 = *array_ptr(&(*lookup).hashtable2).offset(index as isize);

    while q_off != 0 {
        (*offset_pairs.offset(i as isize)).qs_offsets.q_off = (q_off - 1) as u32;
        (*offset_pairs.offset(post_inc!(i) as isize)).qs_offsets.s_off = s_off as u32;
        q_off = *array_ptr(&(*lookup).next_pos2).offset(q_off as isize);
    }
    i
}

macro_rules! MB_ACCESS_HITS {
    ($mb_lt:ident, $index:ident, $total_hits:ident, $max_hits:ident, $offset_pairs:ident, $scan_range:ident) => {
        if s_blast_mb_lookup_has_hits($mb_lt, $index as i64) != 0 {
            if $total_hits >= $max_hits {
                break;
            }
            $total_hits += s_blast_mb_lookup_retrieve(
                $mb_lt, $index as i64, $offset_pairs.offset($total_hits as isize), *$scan_range.add(0),
            );
        }
    };
}

macro_rules! MB_ACCESS_HITS2 {
    ($mb_lt:ident, $index:ident, $index2:ident, $total_hits:ident, $max_hits:ident, $offset_pairs:ident, $scan_range:ident) => {
        if $total_hits >= $max_hits {
            break;
        }
        if s_blast_mb_lookup_has_hits($mb_lt, $index as i64) != 0 {
            $total_hits += s_blast_mb_lookup_retrieve(
                $mb_lt, $index as i64, $offset_pairs.offset($total_hits as isize), *$scan_range.add(0),
            );
        }
        if s_blast_mb_lookup_has_hits($mb_lt, $index2 as i64) != 0 {
            $total_hits += s_blast_mb_lookup_retrieve2(
                $mb_lt, $index2 as i64, $offset_pairs.offset($total_hits as isize), *$scan_range.add(0),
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_any(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8;
    let abs_start: *mut u8 = (*subject).sequence;
    let mut s_off: i32;
    let mut index: i64;
    let mask: i64 = (*mb_lt).hashsize - 1;
    let mut total_hits: i32 = 0;
    let lut_word_length: i32 = (*mb_lt).lut_word_length;
    let mut scan_step: i32 = (*mb_lt).scan_step;

    debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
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

    if scan_step % COMPRESSION_RATIO == 0 && (*subject).mask_type == eNoSubjMasking {
        /* for strides that are a multiple of 4, words are
        always aligned and three bytes of the subject sequence
        will always hold a complete word (plus possible extra bases
        that must be shifted away). s_end below always points to
        the third-to-last byte of the subject sequence, so we will
        never fetch the byte beyond the end of subject */
        let s_end: *mut u8 = abs_start.offset((*scan_range.add(1) / COMPRESSION_RATIO) as isize);
        let shift: i32 = 2 * (12 - lut_word_length);
        s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
        scan_step = scan_step / COMPRESSION_RATIO;

        while s <= s_end {
            index = ((*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32) as i64;
            index = index >> shift;

            if s_blast_mb_lookup_has_hits(mb_lt, index) != 0 {
                if total_hits >= max_hits {
                    break;
                }
                s_off = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;
                total_hits +=
                    s_blast_mb_lookup_retrieve(mb_lt, index, offset_pairs.offset(total_hits as isize), s_off);
            }
            s = s.offset(scan_step as isize);
        }
        *scan_range.add(0) = (s.offset_from(abs_start) as c_long * COMPRESSION_RATIO as c_long) as i32;
    } else if lut_word_length == 16 && scan_step == 1 {
        /* scan for lookup table width 16 and stride 1 */
        let mut w: i64;
        let mut shift: i32;

        s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
        w = (*s.add(0) as i64) << 24 | (*s.add(1) as i64) << 16 | (*s.add(2) as i64) << 8 | *s.add(3) as i64;
        if *scan_range.add(0) % COMPRESSION_RATIO != 0 {
            w = w << 8 | *s.add(4) as i64;
        }
        shift = 2 * (COMPRESSION_RATIO - *scan_range.add(0) % COMPRESSION_RATIO);
        while *scan_range.add(0) <= *scan_range.add(1) {
            if *scan_range.add(0) % COMPRESSION_RATIO == 0 {
                s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
                w = w << 8 | *s.add(4) as i64;
                shift = 8;
            }

            index = w >> shift & mask;

            shift -= 2;
            debug_assert!(shift >= 0);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
    } else if lut_word_length == 16 {
        /* scan for lookup table width 16 and any stride */
        while *scan_range.add(0) <= *scan_range.add(1) {
            let shift: i32 = 2 * (COMPRESSION_RATIO - *scan_range.add(0) % COMPRESSION_RATIO);
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
            let w: i64 = (*s.add(0) as i64) << 32
                | (*s.add(1) as i64) << 24
                | (*s.add(2) as i64) << 16
                | (*s.add(3) as i64) << 8
                | *s.add(4) as i64;

            index = w >> shift & mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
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
        while *scan_range.add(0) <= *scan_range.add(1) {
            let shift: i32 = 2 * (16 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

            index = ((*s.add(0) as i32) << 24
                | (*s.add(1) as i32) << 16
                | (*s.add(2) as i32) << 8
                | *s.add(3) as i32) as i64;
            index = index >> shift & mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
    } else {
        /* perform scanning for a lookup table of width 9 with
        stride not a multiple of 4. The last word is always
        three bytes from the end of the sequence, so the
        following does not need to be corrected when scanning
        near the end of the subject sequence */
        while *scan_range.add(0) <= *scan_range.add(1) {
            let shift: i32 = 2 * (12 - (*scan_range.add(0) % COMPRESSION_RATIO + lut_word_length));
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);

            index = ((*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32) as i64;
            index = index >> shift & mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_9_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 9;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 9);
        debug_assert!((*mb_lt).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = init_index >> 6;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = init_index >> 4 & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = init_index >> 2 & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = init_index & k_lut_word_mask;
        s = s.add(1);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_9_2(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 9;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 9);
        debug_assert!((*mb_lt).scan_step == 2);

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            entry = 1;
            break 'enter;
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = init_index >> 6;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 2;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = init_index >> 2 & k_lut_word_mask;
        s = s.add(1);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 2;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_10_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 1;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 3;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = init_index >> 2 & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = init_index & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        init_index = init_index << 8 | *s.add(3) as i32;
        index = init_index >> 6 & k_lut_word_mask;
        s = s.add(1);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_10_2(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 2);

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            entry = 1;
            break 'enter;
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 2;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = init_index & k_lut_word_mask;
        s = s.add(1);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 2;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_10_3(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 10;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut init_index: i32 = 0;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 10);
        debug_assert!((*mb_lt).scan_step == 3);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                init_index = (*s.add(0) as i32) << 8 | *s.add(1) as i32;
                s = s.sub(2);
                entry = 3;
                break 'enter;
            }
            2 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                s = s.sub(1);
                entry = 2;
                break 'enter;
            }
            3 => {
                init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            init_index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = init_index >> 4;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 3;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            init_index = init_index << 8 | *s.add(3) as i32;
            index = init_index >> 6 & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 3;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = init_index & k_lut_word_mask;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 3;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        init_index = init_index << 8 | *s.add(4) as i32;
        index = init_index >> 2 & k_lut_word_mask;
        s = s.add(3);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 3;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_11_1_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 1);

        match *scan_range.add(0) % COMPRESSION_RATIO {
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
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = index >> 2;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = index & k_lut_word_mask;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 24
                | (*s.add(1) as i32) << 16
                | (*s.add(2) as i32) << 8
                | *s.add(3) as i32;
            index = index >> 6 & k_lut_word_mask;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index =
            (*s.add(0) as i32) << 24 | (*s.add(1) as i32) << 16 | (*s.add(2) as i32) << 8 | *s.add(3) as i32;
        index = index >> 4 & k_lut_word_mask;
        s = s.offset((scan_step_byte + 1) as isize);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_11_2_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    let top_shift: i32;
    let bottom_shift: i32;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 2);

        if *scan_range.add(0) % 2 == 0 {
            top_shift = 2;
            bottom_shift = 6;
        } else {
            top_shift = 0;
            bottom_shift = 4;
        }

        if *scan_range.add(0) % COMPRESSION_RATIO == 2 || *scan_range.add(0) % COMPRESSION_RATIO == 3 {
            entry = 1;
            break 'enter;
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = index >> top_shift & k_lut_word_mask;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index =
            (*s.add(0) as i32) << 24 | (*s.add(1) as i32) << 16 | (*s.add(2) as i32) << 8 | *s.add(3) as i32;
        index = index >> bottom_shift & k_lut_word_mask;
        s = s.offset((scan_step_byte + 1) as isize);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_scan_subject_11_3_mod4(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let k_lut_word_length: i32 = 11;
    let k_lut_word_mask: i32 = (1i32 << 2 * k_lut_word_length) - 1;
    let mut index: i32;
    let mut total_hits: i32 = 0;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let scan_step: i32 = (*mb_lt).scan_step;
    let scan_step_byte: i32 = scan_step / COMPRESSION_RATIO;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        max_hits -= (*mb_lt).longest_chain;
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!(scan_step % COMPRESSION_RATIO == 3);

        match *scan_range.add(0) % COMPRESSION_RATIO {
            1 => {
                s = s.sub(2);
                entry = 3;
                break 'enter;
            }
            2 => {
                s = s.sub(1);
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
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = (*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32;
            index = index >> 2;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(0) as i32) << 24
                | (*s.add(1) as i32) << 16
                | (*s.add(2) as i32) << 8
                | *s.add(3) as i32;
            index = index >> 4 & k_lut_word_mask;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = (*s.add(1) as i32) << 24
                | (*s.add(2) as i32) << 16
                | (*s.add(3) as i32) << 8
                | *s.add(4) as i32;
            index = index >> 6 & k_lut_word_mask;
            s = s.offset(scan_step_byte as isize);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += scan_step;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = (*s.add(2) as i32) << 16 | (*s.add(3) as i32) << 8 | *s.add(4) as i32;
        index = index & k_lut_word_mask;
        s = s.offset((scan_step_byte + 3) as isize);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += scan_step;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_disc_word_scan_subject_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let mut accum: u64 = 0;
    let template_type: EDiscTemplateType = (*mb_lt).template_type;
    let template_length: i32 = (*mb_lt).template_length;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = *scan_range.add(0) - *scan_range.add(0) % COMPRESSION_RATIO;
        while index < *scan_range.add(0) + template_length {
            accum = accum << 8 | *post_inc!(s) as u64;
            index += COMPRESSION_RATIO;
        }

        /* note that the part of the loop we jump to will
        depend on the number of extra bases (0-3) in the
        accumulator, and not on the value of scan_range[0] */
        match index - (*scan_range.add(0) + template_length) {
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
                s = s.sub(1);
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = compute_discontiguous_index(accum, template_type);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            accum = accum << 8 | *post_inc!(s) as u64;
            index = compute_discontiguous_index(accum >> 6, template_type);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = compute_discontiguous_index(accum >> 4, template_type);
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = compute_discontiguous_index(accum >> 2, template_type);
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_disc_word_scan_subject_two_templates_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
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
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = *scan_range.add(0) - *scan_range.add(0) % COMPRESSION_RATIO;
        while index < *scan_range.add(0) + template_length {
            accum = accum << 8 | *post_inc!(s) as u64;
            index += COMPRESSION_RATIO;
        }

        /* note that the part of the loop we jump to will
        depend on the number of extra bases (0-3) in the
        accumulator, and not on the value of scan_range[0] */
        match index - (*scan_range.add(0) + template_length) {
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
                s = s.sub(1);
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
            break;
        }
        if entry <= 0 {
            index = compute_discontiguous_index(accum, template_type);
            index2 = compute_discontiguous_index(accum, second_template_type);
            MB_ACCESS_HITS2!(mb_lt, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            accum = accum << 8 | *post_inc!(s) as u64;
            index = compute_discontiguous_index(accum >> 6, template_type);
            index2 = compute_discontiguous_index(accum >> 6, second_template_type);
            MB_ACCESS_HITS2!(mb_lt, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = compute_discontiguous_index(accum >> 4, template_type);
            index2 = compute_discontiguous_index(accum >> 4, second_template_type);
            MB_ACCESS_HITS2!(mb_lt, index, index2, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
            break;
        }

        index = compute_discontiguous_index(accum >> 2, template_type);
        index2 = compute_discontiguous_index(accum >> 2, second_template_type);
        MB_ACCESS_HITS2!(mb_lt, index, index2, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_disc_word_scan_subject_11_18_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let k_template_length: i32 = 18;
    let mut lo: u32 = 0;
    let mut hi: u32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!((*mb_lt).template_length == 18);
        debug_assert!((*mb_lt).template_type == eDiscTemplate_11_18_Coding);
        max_hits -= (*mb_lt).longest_chain;

        /* fill the accumulator */
        index = *scan_range.add(0) - *scan_range.add(0) % COMPRESSION_RATIO;
        while index < *scan_range.add(0) + k_template_length {
            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | *post_inc!(s) as u32;
            index += COMPRESSION_RATIO;
        }

        match index - (*scan_range.add(0) + k_template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                s = s.sub(1);
                lo = lo >> 8 | hi << 24;
                hi = hi >> 8;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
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
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | *post_inc!(s) as u32;

            index = ((lo & 0x000000c0) >> 6
                | (lo & 0x00003c00) >> 8
                | (lo & 0x000f0000) >> 10
                | (lo & 0x00c00000) >> 12
                | (lo & 0xf0000000) >> 16
                | (hi & 0x0000003c) << 14
                | (hi & 0x00000300) << 12) as i32;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            index = ((lo & 0x00000030) >> 4
                | (lo & 0x00000f00) >> 6
                | (lo & 0x0003c000) >> 8
                | (lo & 0x00300000) >> 10
                | (lo & 0x3c000000) >> 14
                | (hi & 0x0000000f) << 16
                | (hi & 0x000000c0) << 14) as i32;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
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
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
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
pub unsafe extern "C-unwind" fn s_mb_disc_word_scan_subject_11_21_1(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let mut index: i32;
    let k_template_length: i32 = 21;
    let mut lo: u32 = 0;
    let mut hi: u32 = 0;
    /* C jumps into the unrolled loop; `entry` is the label to start from */
    let mut entry: i32 = 0;
    'enter: {
        debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);
        debug_assert!((*mb_lt).lut_word_length == 11);
        debug_assert!((*mb_lt).template_length == 21);
        debug_assert!((*mb_lt).template_type == eDiscTemplate_11_21_Coding);
        max_hits -= (*mb_lt).longest_chain;

        index = *scan_range.add(0) - *scan_range.add(0) % COMPRESSION_RATIO;
        while index < *scan_range.add(0) + k_template_length {
            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | *post_inc!(s) as u32;
            index += COMPRESSION_RATIO;
        }

        match index - (*scan_range.add(0) + k_template_length) {
            1 => {
                entry = 3;
                break 'enter;
            }
            2 => {
                entry = 2;
                break 'enter;
            }
            3 => {
                s = s.sub(1);
                lo = lo >> 8 | hi << 24;
                hi = hi >> 8;
                entry = 1;
                break 'enter;
            }
            _ => {}
        }
    }
    loop {
        if entry == 0 && !(*scan_range.add(0) <= *scan_range.add(1)) {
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
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 1 {
            if *scan_range.add(0) > *scan_range.add(1) {
                break;
            }

            hi = hi << 8 | lo >> 24;
            lo = lo << 8 | *post_inc!(s) as u32;

            index = ((lo & 0x000000c0) >> 6
                | (lo & 0x00003c00) >> 8
                | (lo & 0x00030000) >> 10
                | (lo & 0x03c00000) >> 14
                | (lo & 0x30000000) >> 16
                | (hi & 0x0000003c) << 12
                | (hi & 0x00000300) << 10
                | (hi & 0x0000c000) << 6) as i32;
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if entry <= 2 {
            if *scan_range.add(0) > *scan_range.add(1) {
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
            MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
            *scan_range.add(0) += 1;
        }
        if *scan_range.add(0) > *scan_range.add(1) {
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
        MB_ACCESS_HITS!(mb_lt, index, total_hits, max_hits, offset_pairs, scan_range);
        *scan_range.add(0) += 1;
        entry = 0;
    }
    total_hits
}

/// Choose the most appropriate function to scan through
/// subject sequences, assuming a megablast lookup table
/// @param lookup_wrap Structure containing lookup table [in][out]
pub unsafe extern "C-unwind" fn s_mb_choose_scan_subject(lookup_wrap: *mut LookupTableWrap) {
    /* the specialized scanning routines below account for
    anything the nucleotide lookup table construction
    currently chooses. If a specialized routine is not
    available, revert to a slower general-purpose routine.

    Note that when the stride is a multiple of 4, the
    general-purpose routine is about as efficient as
    possible */
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();

    debug_assert!((*lookup_wrap).lut_type == eMBLookupTable);

    if (*mb_lt).discontiguous != 0 {
        if (*mb_lt).two_templates != 0 {
            (*mb_lt).scansub_callback =
                s_mb_disc_word_scan_subject_two_templates_1 as *const () as *mut c_void;
        } else if (*mb_lt).template_type == eDiscTemplate_11_18_Coding {
            (*mb_lt).scansub_callback = s_mb_disc_word_scan_subject_11_18_1 as *const () as *mut c_void;
        } else if (*mb_lt).template_type == eDiscTemplate_11_21_Coding {
            (*mb_lt).scansub_callback = s_mb_disc_word_scan_subject_11_21_1 as *const () as *mut c_void;
        } else {
            (*mb_lt).scansub_callback = s_mb_disc_word_scan_subject_1 as *const () as *mut c_void;
        }
    } else {
        let scan_step: i32 = (*mb_lt).scan_step;

        match (*mb_lt).lut_word_length {
            9 => {
                if scan_step == 1 {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_9_1 as *const () as *mut c_void;
                }
                if scan_step == 2 {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_9_2 as *const () as *mut c_void;
                } else {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_any as *const () as *mut c_void;
                }
            }
            10 => {
                if scan_step == 1 {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_10_1 as *const () as *mut c_void;
                } else if scan_step == 2 {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_10_2 as *const () as *mut c_void;
                } else if scan_step == 3 {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_10_3 as *const () as *mut c_void;
                } else {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_any as *const () as *mut c_void;
                }
            }
            11 => match scan_step % COMPRESSION_RATIO {
                0 => {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_any as *const () as *mut c_void;
                }
                1 => {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_11_1_mod4 as *const () as *mut c_void;
                }
                2 => {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_11_2_mod4 as *const () as *mut c_void;
                }
                3 => {
                    (*mb_lt).scansub_callback = s_mb_scan_subject_11_3_mod4 as *const () as *mut c_void;
                }
                _ => {}
            },
            12 | 16 => {
                /* lookup tables of width 12 are only used
                for very large queries, and the latency of
                cache misses dominates the runtime in that
                case. Thus the extra arithmetic in the generic
                routine isn't performance-critical */
                (*mb_lt).scansub_callback = s_mb_scan_subject_any as *const () as *mut c_void;
            }
            _ => {}
        }
    }
}

/// Diagnostics for scanning with NaHashLookupTable
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SNaHashLookupScanDiags {
    pub not_pv: i32,
    pub not_backbone: i32,
    pub hits: i32,
    pub h_num_words: [i32; 5],
    pub missed: i32,
    pub present: i32,
}

pub unsafe extern "C-unwind" fn s_blast_na_hash_lookup_retieve_hits(
    lookup: *mut BlastNaHashLookupTable,
    mut index: u32,
    s_off: i32,
    offset_pairs: *mut BlastOffsetPair,
    _diags: *mut SNaHashLookupScanDiags,
) -> i32 {
    let hashed_index: i64;
    let pv_array_bts: i32 = (*lookup).pv_array_bts;
    let k_mask: u32 = (*lookup).mask as u32;
    let mut num_hits: i32 = 0;
    let hash_func: TNaLookupHashFunction =
        core::mem::transmute::<*mut c_void, TNaLookupHashFunction>((*lookup).hash_callback);

    /* test word in pv array */
    if PV_TEST(array_ptr(&(*lookup).pv), index as i64, pv_array_bts) == 0 {
        return 0;
    }

    /* access words in lookup table */
    hashed_index = (hash_func.unwrap_unchecked())((&raw mut index).cast(), k_mask) as i64;
    if (*array_ptr(&(*lookup).thick_backbone).offset(hashed_index as isize)).num_words > 0 {
        let cell: *mut NaHashLookupBackboneCell = array_ptr(&(*lookup).thick_backbone).offset(hashed_index as isize);
        let mut cursor: i32 = -1;

        /* if words are in thick backbone */
        if ((*cell).num_words as i32) <= NA_WORDS_PER_HASH {
            let mut i: i32;
            i = 0;
            while i < (*cell).num_words as i32 {
                if (*cell).words[i as usize] == index {
                    /* if offsets are in thick backbone, access them */
                    if (*cell).num_offsets[i as usize] > 0 {
                        /* get offsets */
                        let mut j: i32;
                        let mut start: i32 = 0;

                        j = 0;
                        while j < i {
                            start += (*cell).num_offsets[j as usize] as i32;
                            j += 1;
                        }

                        j = 0;
                        while j < (*cell).num_offsets[i as usize] as i32 {
                            debug_assert!(start + j <= NA_OFFSETS_PER_HASH);
                            (*offset_pairs.offset(num_hits as isize)).qs_offsets.q_off =
                                (*cell).offsets[(start + j) as usize] as u32;

                            (*offset_pairs.offset(num_hits as isize)).qs_offsets.s_off = s_off as u32;

                            debug_assert!((*offset_pairs.offset(num_hits as isize)).qs_offsets.q_off >= 0);

                            num_hits += 1;
                            j += 1;
                        }
                    } else {
                        /* otherwise get pointer to the overflow array */
                        cursor = (*cell).offsets[0];
                    }
                    break;
                }
                i += 1;
            }
        } else {
            /* otherwise get pointer to the overflow array */
            cursor = (*cell).offsets[0];
        }

        /* aceess overflow array */
        if cursor >= 0 {
            let mut k: i32 = 0;
            let mut overflow: *mut i32 = array_ptr(&(*lookup).overflow).offset((*cell).offsets[0] as isize);

            /* cursor points to beginning of data for a given hashed
            word; the data are: word, number of offsets, offsets,
            next word, ... */
            k = 0;
            while k < (*cell).num_words as i32 {
                let word: u32 = *overflow.cast();
                let num_offsets: i32 = *overflow.add(1);
                let mut i: i32;

                if word != index {
                    overflow = overflow.offset((num_offsets + 2) as isize);
                    k += 1;
                    continue;
                }

                overflow = overflow.add(2);
                i = 0;
                while i < num_offsets {
                    (*offset_pairs.offset((num_hits + i) as isize)).qs_offsets.q_off =
                        *overflow.offset(i as isize) as u32;

                    (*offset_pairs.offset((num_hits + i) as isize)).qs_offsets.s_off = s_off as u32;

                    debug_assert!(
                        (*offset_pairs.offset((num_hits + i) as isize)).qs_offsets.q_off <= INT4_MAX as u32
                    );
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
pub unsafe extern "C-unwind" fn s_blast_na_hash_scan_subject_any(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    offset_pairs: *mut BlastOffsetPair,
    mut max_hits: i32,
    scan_range: *mut i32,
) -> i32 {
    let lookup: *mut BlastNaHashLookupTable = (*lookup_wrap).lut.cast();
    let mut s: *mut u8;
    let abs_start: *mut u8 = (*subject).sequence;
    let mask: i64 = ((1u64 << 32) - 1) as i64;
    let mut total_hits: i32 = 0;
    let lut_word_length: i32 = (*lookup).lut_word_length;
    let scan_step: i32 = (*lookup).scan_step;
    let mut diags: SNaHashLookupScanDiags = core::mem::zeroed();

    debug_assert!((*lookup_wrap).lut_type == eNaHashLookupTable);
    debug_assert!(lut_word_length == 16);

    /* Since the test for number of hits here is done after adding them,
    subtract the longest chain length from the allowed offset array size. */
    max_hits -= (*lookup).longest_chain;

    if lut_word_length == 16 && scan_step == 1 {
        /* scan for lookup table width 16 and stride 1 */
        let mut w: i64;
        let mut shift: i32;
        let mut index: u32;

        s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
        w = (*s.add(0) as i64) << 24 | (*s.add(1) as i64) << 16 | (*s.add(2) as i64) << 8 | *s.add(3) as i64;
        if *scan_range.add(0) % COMPRESSION_RATIO != 0 {
            w = w << 8 | *s.add(4) as i64;
        }
        shift = 2 * (COMPRESSION_RATIO - *scan_range.add(0) % COMPRESSION_RATIO);
        while *scan_range.add(0) <= *scan_range.add(1) {
            if *scan_range.add(0) % COMPRESSION_RATIO == 0 {
                s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
                w = w << 8 | *s.add(4) as i64;
                shift = 8;
            }

            index = (w >> shift & mask) as u32;

            shift -= 2;
            debug_assert!(shift >= 0);

            if total_hits >= max_hits {
                break;
            }

            total_hits += s_blast_na_hash_lookup_retieve_hits(
                lookup,
                index,
                *scan_range.add(0),
                offset_pairs.offset(total_hits as isize),
                &raw mut diags,
            );
            *scan_range.add(0) += scan_step;
        }
    } else if lut_word_length == 16 {
        let mut w: i64;
        let mut shift: i32;
        let mut index: u32;

        while *scan_range.add(0) <= *scan_range.add(1) {
            s = abs_start.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
            w = (*s.add(0) as i64) << 24
                | (*s.add(1) as i64) << 16
                | (*s.add(2) as i64) << 8
                | *s.add(3) as i64;
            if *scan_range.add(0) % COMPRESSION_RATIO != 0 {
                w = w << 8 | *s.add(4) as i64;
                shift = 2 * (COMPRESSION_RATIO - *scan_range.add(0) % COMPRESSION_RATIO);
                index = (w >> shift & mask) as u32;
            } else {
                index = w as u32;
            }

            if total_hits >= max_hits {
                break;
            }

            total_hits += s_blast_na_hash_lookup_retieve_hits(
                lookup,
                index,
                *scan_range.add(0),
                offset_pairs.offset(total_hits as isize),
                &raw mut diags,
            );
            *scan_range.add(0) += scan_step;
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
pub unsafe extern "C-unwind" fn s_na_hash_choose_scan_subject(lookup_wrap: *mut LookupTableWrap) {
    let lookup: *mut BlastNaHashLookupTable = (*lookup_wrap).lut.cast();

    debug_assert!((*lookup_wrap).lut_type == eNaHashLookupTable);

    (*lookup).scansub_callback = s_blast_na_hash_scan_subject_any as *const () as *mut c_void;
}

/// Choose the most appropriate function to scan through
/// nucleotide subject sequences
/// @param lookup_wrap Structure containing lookup table [in][out]
pub unsafe extern "C-unwind" fn blast_choose_nucleotide_scan_subject(lookup_wrap: *mut LookupTableWrap) {
    if (*lookup_wrap).lut_type == eNaLookupTable {
        s_na_choose_scan_subject(lookup_wrap);
    } else if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        s_small_na_choose_scan_subject(lookup_wrap);
    } else if (*lookup_wrap).lut_type == eNaHashLookupTable {
        s_na_hash_choose_scan_subject(lookup_wrap);
    } else {
        s_mb_choose_scan_subject(lookup_wrap);
    }
}

pub unsafe extern "C-unwind" fn blast_choose_nucleotide_scan_subject_any(
    lookup_wrap: *mut LookupTableWrap,
) -> *mut c_void {
    if (*lookup_wrap).lut_type == eNaLookupTable {
        return s_blast_na_scan_subject_any as *const () as *mut c_void;
    }

    if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        return s_blast_small_na_scan_subject_any as *const () as *mut c_void;
    }

    if (*lookup_wrap).lut_type == eNaHashLookupTable {
        return s_blast_na_hash_scan_subject_any as *const () as *mut c_void;
    }

    s_mb_scan_subject_any as *const () as *mut c_void
}
