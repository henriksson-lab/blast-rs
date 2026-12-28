//! Port of `include/algo/blast/core/blast_nascan.h` and `src/algo/blast/core/blast_nascan.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::blast_def::COMPRESSION_RATIO;
use crate::algo::blast::core::blast_nalookup::BlastSmallNaLookupTable;
use crate::algo::blast::core::blast_options::eSmallNaLookupTable;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;

// ===== include/algo/blast/core/blast_nascan.h =====

/// Generic prototype for nucleotide subject scanning routines
pub type TNaScanSubjectFunction = Option<unsafe extern "C" fn(*const LookupTableWrap, *const BLAST_SequenceBlk, *mut BlastOffsetPair, i32, *mut i32) -> i32>;

// ===== src/algo/blast/core/blast_nascan.c =====

/// Copy query offsets from a BlastSmallNaLookupTable
/// @param offset_pairs A pointer into the destination array. [out]
/// @param index The index value of the word to retrieve. [in]
/// @param s_off The subject offset to be associated with the retrieved query offset(s). [in]
/// @param total_hits The total number of query offsets save thus far [in]
/// @param overflow Packed list of query offsets [in]
/// @return Number of hits saved
#[inline(always)]
pub unsafe extern "C" fn s_blast_small_na_retrieve_hits(offset_pairs: *mut BlastOffsetPair, mut index: i32, s_off: i32, total_hits: i32, overflow: *mut i16) -> i32 {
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
pub unsafe extern "C" fn s_blast_small_na_scan_subject_8_4(lookup_wrap: *const LookupTableWrap, subject: *const BLAST_SequenceBlk, offset_pairs: *mut BlastOffsetPair, mut max_hits: i32, scan_range: *mut i32) -> i32 {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    const kLutWordLength: i32 = 8;
    const kLutWordMask: i32 = (1 << (2 * kLutWordLength)) - 1;
    let num_words: i32 = (*scan_range.add(1) - *scan_range.add(0)) / 4 + 1;
    let mut s: *mut u8 = (*subject).sequence.offset((*scan_range.add(0) / COMPRESSION_RATIO) as isize);
    let mut total_hits: i32 = 0;
    let backbone: *mut i16 = (*lookup).final_backbone;
    let overflow: *mut i16 = (*lookup).overflow;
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

// access the megablast lookup table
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

// access the megablast lookup table, two templates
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
