//! Port of `include/algo/blast/core/na_ungapped.h` and `src/algo/blast/core/na_ungapped.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_long, c_void};
use core::ptr::{null, null_mut};
use libc::{calloc, malloc, memset, realloc};
use ncbi_toolkit::c_compat::getenv;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, BlastSeqLoc, COMPRESSION_RATIO, eNoSubjMasking, sfree};
use crate::algo::blast::core::blast_diagnostics::{BlastGappedStats, BlastUngappedStats, blast_ungapped_stats_update};
use crate::algo::blast::core::blast_extend::{BLAST_DiagHash, BLAST_DiagTable, BlastInitHSP, BlastInitHitList, BlastUngappedData, Blast_ExtendWord, DIAGHASH_NUM_BUCKETS, DiagHashCell, DiagStruct, blast_extend_word_exit, blast_init_hit_list_sort_by_score, blast_save_initial_hit};
use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, blast_hsp_init, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_mapping_info_new, blast_hsp_num_max};
use crate::algo::blast::core::blast_lookup::{PV_ARRAY_BTS, PV_ARRAY_MASK, PV_TEST};
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaHashLookupTable, BlastNaLookupTable, BlastSmallNaLookupTable, NA_HITS_PER_CELL};
use crate::algo::blast::core::blast_nascan::{TNaScanSubjectFunction, blast_choose_nucleotide_scan_subject_any};
use crate::algo::blast::core::blast_options::{eMBLookupTable, eNaHashLookupTable, eSmallNaLookupTable};
use crate::algo::blast::core::blast_parameters::{BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters, BlastUngappedCutoffs, eDiagHash};
use crate::algo::blast::core::blast_program::eBlastTypeBlastn;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, b_search_context_info};
use crate::algo::blast::core::blast_util::NCBI2NA_UNPACK_BASE;
use crate::algo::blast::core::index_ungapped::{IR_DIAG, IR_KEY, IR_LOCATE, ir_diag_hash, ir_hash_create, ir_hash_destroy, ir_hash_entry};
use crate::algo::blast::core::jumper::{SUBJECT_INDEX_WORD_LENGTH, SubjectIndex, blast_na_extend_jumper, jumper_find_edits, jumper_find_splice_signals, jumper_gapped_alignment_compressed_with_traceback, jumper_good_align, jumper_prelim_edit_block_to_gap_edit_script, subject_index_free, subject_index_new};
use crate::algo::blast::core::lookup_wrap::{LookupTableWrap, T_Lookup_Callback};
use crate::algo::blast::core::masksubj::s_determine_scanning_offsets;
use crate::algo::blast::core::mb_indexed_lookup::{LAST_VOL_IDX_NULL, T_MB_IdbCheckOid, T_MB_IdbGetResults, eNotIndexed};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MIN, MAX, MIN, TRUE};
use ncbi_toolkit::c_compat::{post_inc, pre_dec, pre_inc};

// ===== include/algo/blast/core/na_ungapped.h =====

/// Signature of function used to compute ungapped alignments
pub type TNaExtendFunction = Option<unsafe extern "C-unwind" fn(*const BlastOffsetPair, i32, *const BlastInitialWordParameters, *mut LookupTableWrap, *mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut *mut i32, *mut BlastQueryInfo, *mut Blast_ExtendWord, *mut BlastInitHitList, i32) -> i32>;

/// The extension routines take s_range as Uint4 but the C typedef says Int4.
macro_rules! na_extend_fn {
    ($f:expr) => {
        core::mem::transmute::<*const (), TNaExtendFunction>($f)
    };
}

/// A structure to hold several lists of word hits for groups of queries
#[repr(C)]
#[derive(Clone, Copy)]
pub struct MapperWordHits {
    /// lists of word hits
    pub pair_arrays: *mut *mut BlastOffsetPair,
    /// number of hits in the list
    pub num: *mut i32,
    /// number of pair_arrays
    pub num_arrays: i32,
    /// size of each array
    pub array_size: i32,
    /// diagnal for the last word hit for each
    /// query context
    pub last_diag: *mut i32,
    /// subject position for the last word hit
    /// for each query context
    pub last_pos: *mut i32,
    /// divisor used to find pair_arrays index
    /// based on query offset
    pub divisor: i32,
}

// ===== src/algo/blast/core/na_ungapped.c =====

/// Check to see if an index->q_pos pair exists in MB lookup table
/// @param lookup_wrap The lookup table wrap structure [in]
/// @param index The index to the lookup table [in]
/// @param q_pos The offset of query to be looked up [in]
/// @return TRUE if the pair is found to exist in the lookup table
pub unsafe extern "C-unwind" fn s_mb_lookup(
    lookup_wrap: *const LookupTableWrap,
    mut index: i32,
    mut q_pos: i32,
) -> Boolean {
    let mb_lt: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
    let pv: *mut u32 = (*mb_lt).pv_array;
    let mut q_off: i32;

    index &= ((*mb_lt).hashsize - 1) as i32;
    q_pos += 1;

    if PV_TEST(pv, index as i64, (*mb_lt).pv_array_bts) == 0 {
        return FALSE;
    }

    q_off = *(*mb_lt).hashtable.offset(index as isize);
    while q_off != 0 {
        if q_off == q_pos {
            return TRUE;
        }
        q_off = *(*mb_lt).next_pos.offset(q_off as isize);
    }

    FALSE
}

/// Check to see if an index->q_pos pair exists in SmallNa lookup table
/// @param lookup_wrap The lookup table wrap structure [in]
/// @param index The index to the lookup table [in]
/// @param q_pos The offset of query to be looked up [in]
/// @return TRUE if the pair is found to exist in the lookup table
pub unsafe extern "C-unwind" fn s_small_na_lookup(
    lookup_wrap: *const LookupTableWrap,
    mut index: i32,
    q_pos: i32,
) -> Boolean {
    let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let overflow: *mut i16 = (*lookup).overflow;
    let mut src_off: i32;

    index = *(*lookup).final_backbone.offset((index & (*lookup).mask) as isize) as i32;

    if index == q_pos {
        return TRUE;
    }
    if index == -1 || index >= 0 {
        return FALSE;
    }

    src_off = -index;
    index = *overflow.offset(post_inc!(src_off) as isize) as i32;
    loop {
        if index == q_pos {
            return TRUE;
        }
        index = *overflow.offset(post_inc!(src_off) as isize) as i32;
        if !(index >= 0) {
            break;
        }
    }

    FALSE
}

/// Check to see if an index->q_pos pair exists in Na lookup table
/// @param lookup_wrap The lookup table wrap structure [in]
/// @param index The index to the lookup table [in]
/// @param q_pos The offset of query to be looked up [in]
/// @return TRUE if the pair is found to exist in the lookup table
pub unsafe extern "C-unwind" fn s_na_lookup(
    lookup_wrap: *const LookupTableWrap,
    mut index: i32,
    q_pos: i32,
) -> Boolean {
    let lookup: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
    let pv: *mut u32 = (*lookup).pv;
    let num_hits: i32;
    let mut i: i32;
    let lookup_pos: *mut i32;

    index &= (*lookup).mask;

    if *pv.offset((index >> PV_ARRAY_BTS) as isize) & 1u32 << (index & PV_ARRAY_MASK) == 0 {
        return FALSE;
    }

    num_hits = (*(*lookup).thick_backbone.offset(index as isize)).num_used;

    lookup_pos = if num_hits <= NA_HITS_PER_CELL {
        (&raw mut (*(*lookup).thick_backbone.offset(index as isize)).payload.entries).cast::<i32>()
    } else {
        (*lookup)
            .overflow
            .offset((*(*lookup).thick_backbone.offset(index as isize)).payload.overflow_cursor as isize)
    };

    i = 0;
    while i < num_hits {
        if *lookup_pos.offset(i as isize) == q_pos {
            return TRUE;
        }
        i += 1;
    }

    FALSE
}

/// Perform ungapped extension of a word hit, using a score
///  matrix and extending one base at a time
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param matrix The scoring matrix [in]
/// @param q_off The offset of a word in query [in]
/// @param s_off The offset of a word in subject [in]
/// @param X The drop-off parameter for the ungapped extension [in]
/// @param ungapped_data The ungapped extension information [out]
pub unsafe extern "C-unwind" fn s_nucl_ungapped_extend_exact(
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    q_off: i32,
    s_off: i32,
    x: i32,
    ungapped_data: *mut BlastUngappedData,
) {
    let mut q: *mut u8;
    let mut sum: i32;
    let mut score: i32;
    let mut ch: u8;
    let subject0: *mut u8;
    let sf: *mut u8;
    let mut q_beg: *mut u8;
    let mut q_end: *mut u8;
    let mut s: *mut u8;
    let start: *mut u8;
    let mut remainder: i16;
    let mut base: i16;
    let q_avail: i32;
    let s_avail: i32;

    base = (3 - s_off % 4) as i16;

    subject0 = (*subject).sequence;
    q_avail = (*query).length - q_off;
    s_avail = (*subject).length - s_off;

    q_end = (*query).sequence.offset(q_off as isize);
    q_beg = q_end;
    q = q_beg;
    s = subject0.offset((s_off / COMPRESSION_RATIO) as isize);
    if q_off < s_off {
        start = subject0.offset(((s_off - q_off) / COMPRESSION_RATIO) as isize);
        remainder = (3 - (s_off - q_off) % COMPRESSION_RATIO) as i16;
    } else {
        start = subject0;
        remainder = 3;
    }

    score = 0;
    sum = 0;

    /*
    There is a trick in the loop below that you can't see from the code.
    X is negative and when sum becomes more negative than X we break out of
    the loop.  The reason that X is guaranteed to become negative is because
    there is a sentinel at the beginning of the query sequence, so if you hit
    that you get a big negative value.
    */
    /* extend to the left */
    while s > start || s == start && base < remainder {
        if base == 3 {
            s = s.sub(1);
            base = 0;
        } else {
            base += 1;
        }
        ch = *s;
        if ({
            sum += *(*matrix.add(*pre_dec!(q) as usize))
                .offset(NCBI2NA_UNPACK_BASE(ch as i32, base as i32) as isize);
            sum
        }) > 0
        {
            q_beg = q;
            score += sum;
            sum = 0;
        } else if sum < x {
            break;
        }
    }

    (*ungapped_data).q_start = q_beg.offset_from((*query).sequence) as i32;
    (*ungapped_data).s_start = s_off - (q_off - (*ungapped_data).q_start);

    if q_avail < s_avail {
        sf = subject0.offset(((s_off + q_avail) / COMPRESSION_RATIO) as isize);
        remainder = (3 - (s_off + q_avail) % COMPRESSION_RATIO) as i16;
    } else {
        sf = subject0.offset(((*subject).length / COMPRESSION_RATIO) as isize);
        remainder = (3 - (*subject).length % COMPRESSION_RATIO) as i16;
    }

    /* extend to the right */
    q = (*query).sequence.offset(q_off as isize);
    s = subject0.offset((s_off / COMPRESSION_RATIO) as isize);
    sum = 0;
    base = (3 - s_off % COMPRESSION_RATIO) as i16;

    /* X_current is used to break out of loop if score goes negative */
    let mut x_current: i32 = x;
    while s < sf || s == sf && base > remainder {
        ch = *s;
        if ({
            sum += *(*matrix.add(*post_inc!(q) as usize))
                .offset(NCBI2NA_UNPACK_BASE(ch as i32, base as i32) as isize);
            sum
        }) > 0
        {
            q_end = q;
            score += sum;
            x_current = if -score > x { -score } else { x };
            sum = 0;
        } else if sum < x_current {
            break;
        }
        if base == 0 {
            base = 3;
            s = s.add(1);
        } else {
            base -= 1;
        }
    }

    (*ungapped_data).length = q_end.offset_from(q_beg) as i32;
    (*ungapped_data).score = score;
}

/// Perform ungapped extension of a word hit. Use an approximate method
/// and revert to rigorous ungapped alignment if the approximate score
/// is high enough
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param matrix The scoring matrix [in]
/// @param q_off The offset of a word in query [in]
/// @param s_match_end The first offset in the subject sequence that
///              is not known to exactly match the query sequence [in]
/// @param s_off The offset of a word in subject [in]
/// @param X The drop-off parameter for the ungapped extension [in]
/// @param ungapped_data The ungapped extension information [out]
/// @param score_table Array containing precompute sums of
///                    match and mismatch scores [in]
/// @param reduced_cutoff Score beyond which a rigorous extension is used [in]
pub unsafe extern "C-unwind" fn s_nucl_ungapped_extend(
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    q_off: i32,
    s_match_end: i32,
    s_off: i32,
    x: i32,
    ungapped_data: *mut BlastUngappedData,
    score_table: *const i32,
    reduced_cutoff: i32,
) {
    let q_start: *mut u8 = (*query).sequence;
    let s_start: *mut u8 = (*subject).sequence;
    let mut q: *mut u8;
    let mut s: *mut u8;
    let mut sum: i32;
    let mut score: i32;
    let mut i: i32;
    let mut len: i32;
    let mut new_q: *mut u8;
    let q_ext: i32;
    let s_ext: i32;

    /* The left extension begins behind (q_ext,s_ext); this is the first
    4-base boundary after s_off. */
    len = (COMPRESSION_RATIO - s_off % COMPRESSION_RATIO) % COMPRESSION_RATIO;
    q_ext = q_off + len;
    s_ext = s_off + len;
    q = q_start.offset(q_ext as isize);
    s = s_start.offset((s_ext / COMPRESSION_RATIO) as isize);
    len = MIN(q_ext, s_ext) / COMPRESSION_RATIO;

    score = 0;
    sum = 0;
    new_q = q;

    i = 0;
    while i < len {
        let s_byte: u8 = *s.sub(1);
        let q_byte: u8 =
            ((*q.sub(4) as i32) << 6 | (*q.sub(3) as i32) << 4 | (*q.sub(2) as i32) << 2 | *q.sub(1) as i32)
                as u8;

        sum += *score_table.add((q_byte ^ s_byte) as usize);
        if sum > 0 {
            new_q = q.sub(4);
            score += sum;
            sum = 0;
        }
        if sum < x {
            break;
        }
        s = s.sub(1);
        q = q.sub(4);
        i += 1;
    }

    /* record the start point of the extension */
    (*ungapped_data).q_start = new_q.offset_from(q_start) as i32;
    (*ungapped_data).s_start = s_ext - (q_ext - (*ungapped_data).q_start);

    /* the right extension begins at the first bases not examined by the
    previous loop */
    q = q_start.offset(q_ext as isize);
    s = s_start.offset((s_ext / COMPRESSION_RATIO) as isize);
    len = MIN((*query).length - q_ext, (*subject).length - s_ext) / COMPRESSION_RATIO;
    sum = 0;
    new_q = q;

    i = 0;
    while i < len {
        let s_byte: u8 = *s.add(0);
        let q_byte: u8 =
            ((*q.add(0) as i32) << 6 | (*q.add(1) as i32) << 4 | (*q.add(2) as i32) << 2 | *q.add(3) as i32)
                as u8;

        sum += *score_table.add((q_byte ^ s_byte) as usize);
        if sum > 0 {
            new_q = q.add(3);
            score += sum;
            sum = 0;
        }
        if sum < x {
            break;
        }
        s = s.add(1);
        q = q.add(4);
        i += 1;
    }

    if score >= reduced_cutoff {
        /* the current score is high enough; throw away the alignment and
        recompute it rigorously */
        s_nucl_ungapped_extend_exact(query, subject, matrix, q_off, s_off, x, ungapped_data);
    } else {
        /* record the length and score of the extension. Make sure the
        alignment extends at least to s_match_end */
        (*ungapped_data).score = score;
        (*ungapped_data).length = MAX(
            (s_match_end - (*ungapped_data).s_start) as c_long,
            new_q.offset_from(q_start) as c_long - (*ungapped_data).q_start as c_long + 1,
        ) as i32;
    }
}

/// Attempt to retrieve information associated with diagonal diag.
/// @param table The hash table [in]
/// @param diag The diagonal to be retrieved [in]
/// @param level The offset of the last hit on the specified diagonal [out]
/// @param hit_saved Whether or not the last hit on the specified diagonal was saved [out]
/// @param hit_length length of the last hit on the specified diagonal [out]
/// @return 1 if successful, 0 if no hit was found on the specified diagonal.
#[inline]
pub unsafe extern "C-unwind" fn s_blast_diag_hash_retrieve(
    table: *mut BLAST_DiagHash,
    diag: i32,
    level: *mut i32,
    hit_len: *mut i32,
    hit_saved: *mut i32,
) -> i32 {
    /* see http://lxr.linux.no/source/include/linux/hash.h */
    /* mod operator will be strength-reduced to an and by the compiler */
    let bucket: u32 = (diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32;
    let mut index: u32 = *(*table).backbone.add(bucket as usize);

    while index != 0 {
        if (*(*table).chain.add(index as usize)).diag == diag {
            *level = (*(*table).chain.add(index as usize)).level();
            *hit_len = (*(*table).chain.add(index as usize)).hit_len;
            *hit_saved = (*(*table).chain.add(index as usize)).hit_saved() as i32;
            return 1;
        }

        index = (*(*table).chain.add(index as usize)).next;
    }
    0
}

/// Attempt to store information associated with diagonal diag.
/// Cleans up defunct entries along the way or allocates more space if necessary.
/// @param table The hash table [in]
/// @param diag The diagonal to be stored [in]
/// @param level The offset of the hit to be stored [in]
/// @param len The length of the hit to be stored [in]
/// @param hit_saved Whether or not this hit was stored [in]
/// @param s_end Needed to clean up defunct entries [in]
/// @param window_size Needed to clean up defunct entries [in]
/// @return 1 if successful, 0 if memory allocation failed.
#[inline]
pub unsafe extern "C-unwind" fn s_blast_diag_hash_insert(
    table: *mut BLAST_DiagHash,
    diag: i32,
    level: i32,
    len: i32,
    hit_saved: i32,
    s_off: i32,
    window_size: i32,
) -> i32 {
    let bucket: u32 = (diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32;
    let mut index: u32 = *(*table).backbone.add(bucket as usize);
    let mut cell: *mut DiagHashCell = null_mut();

    while index != 0 {
        /* if we find what we're looking for, save into it */
        if (*(*table).chain.add(index as usize)).diag == diag {
            (*(*table).chain.add(index as usize)).set_level(level);
            (*(*table).chain.add(index as usize)).hit_len = len;
            (*(*table).chain.add(index as usize)).set_hit_saved(hit_saved as u32);
            return 1;
        } else {
            /* otherwise, if this hit is stale, save into it. */
            /* if this hit is stale, save into it. */
            if s_off - (*(*table).chain.add(index as usize)).level() > window_size {
                (*(*table).chain.add(index as usize)).diag = diag;
                (*(*table).chain.add(index as usize)).set_level(level);
                (*(*table).chain.add(index as usize)).hit_len = len;
                (*(*table).chain.add(index as usize)).set_hit_saved(hit_saved as u32);
                return 1;
            }
        }
        index = (*(*table).chain.add(index as usize)).next;
    }

    /* if we got this far, we were unable to replace any existing entries. */
    /* if there's no more room, allocate more */
    if (*table).occupancy == (*table).capacity {
        (*table).capacity *= 2;
        (*table).chain =
            realloc((*table).chain.cast(), (*table).capacity as usize * size_of::<DiagHashCell>()).cast();
        if (*table).chain.is_null() {
            return 0;
        }
    }

    cell = (*table).chain.add((*table).occupancy as usize);
    (*cell).diag = diag;
    (*cell).set_level(level);
    (*cell).hit_len = len;
    (*cell).set_hit_saved(hit_saved as u32);
    (*cell).next = *(*table).backbone.add(bucket as usize);
    *(*table).backbone.add(bucket as usize) = (*table).occupancy;
    (*table).occupancy += 1;

    1
}

/// Test to see if seed->q_off exists in lookup table
/// @param lookup_wrap The lookup table wrap structure [in]
/// @param subject Subject sequence data [in]
/// @s_off The starting offset of the seed [in]
/// @lut_word_length The length of the lookup word [in]
#[inline]
pub unsafe extern "C-unwind" fn s_is_seed_masked(
    lookup_wrap: *const LookupTableWrap,
    subject: *const BLAST_SequenceBlk,
    s_off: i32,
    lut_word_length: i32,
    q_pos: i32,
) -> Boolean {
    let s: *mut u8 = (*subject).sequence.offset((s_off / COMPRESSION_RATIO) as isize);
    let shift: i32 = 2 * (16 - s_off % COMPRESSION_RATIO - lut_word_length);
    let index: i32;
    match shift {
        8 | 10 | 12 | 14 => {
            index = ((*s.add(0) as i32) << 24 | (*s.add(1) as i32) << 16 | (*s.add(2) as i32) << 8) >> shift;
        }
        16 | 18 | 20 | 22 => {
            index = ((*s.add(0) as i32) << 24 | (*s.add(1) as i32) << 16) >> shift;
        }
        24 => {
            index = *s.add(0) as i32;
        }
        _ => {
            index = ((*s.add(0) as i32) << 24
                | (*s.add(1) as i32) << 16
                | (*s.add(2) as i32) << 8
                | *s.add(3) as i32)
                >> shift;
        }
    }
    ((core::mem::transmute::<*mut c_void, T_Lookup_Callback>((*lookup_wrap).lookup_callback)
        .unwrap_unchecked())(lookup_wrap, index, q_pos)
        == 0) as Boolean
}

/// Check the mini-extended word against masked query regions, and do right
/// extension if necessary.
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param q_off Query offset [in][out]
/// @param s_off Subject offset [in][out]
/// @param locations of the masked query regions [in]
/// @param query_info of the masked query regions [in]
/// @param s_range the open bound of subject region [in]
/// @param word_length length of word [in]
/// @param lut_word_length length of lookup table word [in]
/// @param check_double check to see if it is a double word [in]
/// @param extended if successful, the actual bases extended [out]
/// @return 0,1,2  for non-word, single word, and double word
pub unsafe extern "C-unwind" fn s_type_of_word(
    _query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    q_off: *mut i32,
    s_off: *mut i32,
    locations: Option<&BlastSeqLoc>,
    query_info: *mut BlastQueryInfo,
    s_range: u32,
    word_length: u32,
    lut_word_length: u32,
    lookup_wrap: *const LookupTableWrap,
    check_double: Boolean,
    extended: *mut i32,
) -> i32 {
    let context: i32;
    let q_range: i32;
    let mut ext_to: i32;
    let mut ext_max: i32;
    let mut q_end: i32 = (*q_off as u32 + word_length) as i32;
    let mut s_end: i32 = (*s_off as u32 + word_length) as i32;
    let mut s_pos: i32;
    let mut q_pos: i32;

    *extended = 0;

    /* No need to check if mini-extension is not performed.
    It turns out that we may skip checking for double-hit in 2-hit
    algo case as well -- they will come in as 2 hits naturally*/
    if word_length == lut_word_length {
        return 1;
    }

    /* Find the query context boundary */
    context = b_search_context_info(q_end, &*query_info);
    q_range = (*query_info).contexts()[context as usize].query_offset
        + (*query_info).contexts()[context as usize].query_length;

    /* check query mask at two ends */
    if locations.is_some() {
        /* check for right end first */
        if s_is_seed_masked(
            lookup_wrap,
            subject,
            (s_end as u32 - lut_word_length) as i32,
            lut_word_length as i32,
            (q_end as u32 - lut_word_length) as i32,
        ) != 0
        {
            return 0;
        }

        /* search for valid left end and reposition q_off */
        while TRUE != 0 {
            if s_is_seed_masked(lookup_wrap, subject, *s_off, lut_word_length as i32, *q_off) == 0 {
                break;
            }
            *s_off += 1;
            *q_off += 1;
        }
    }

    ext_to = (word_length - (q_end - *q_off) as u32) as i32;
    ext_max = MIN((q_range - q_end) as u32, s_range - s_end as u32) as i32;

    /* shift to the right, and check query mask inside */
    if ext_to != 0 || locations.is_some() {
        if ext_to > ext_max {
            return 0;
        }
        q_end += ext_to;
        s_end += ext_to;

        s_pos = (s_end as u32 - lut_word_length) as i32;
        q_pos = (q_end as u32 - lut_word_length) as i32;
        while s_pos > *s_off {
            if s_is_seed_masked(lookup_wrap, subject, s_pos, lut_word_length as i32, q_pos) != 0 {
                return 0;
            }
            s_pos = ((s_pos as u32).wrapping_sub(lut_word_length)) as i32;
            q_pos = ((q_pos as u32).wrapping_sub(lut_word_length)) as i32;
        }

        *extended = ext_to;
    }

    /* if we get here, single word check is passed */
    if check_double == 0 {
        return 1;
    }

    /* do right extension to double word
    Note: unlike the single word check, here we need to determine the
    precise value of maximal possible *extend */
    ext_to = (ext_to as u32 + word_length) as i32;
    ext_max = MIN(ext_max, ext_to);

    /* try seed by seed */
    s_pos = s_end;
    q_pos = q_end;
    while *extended as u32 + lut_word_length <= ext_max as u32 {
        if s_is_seed_masked(lookup_wrap, subject, s_pos, lut_word_length as i32, q_pos) != 0 {
            break;
        }
        s_pos = (s_pos as u32 + lut_word_length) as i32;
        q_pos = (q_pos as u32 + lut_word_length) as i32;
        *extended = (*extended as u32 + lut_word_length) as i32;
    }

    /* try base by base */
    s_pos = (s_pos as u32 - (lut_word_length - 1)) as i32;
    q_pos = (q_pos as u32 - (lut_word_length - 1)) as i32;
    while *extended < ext_max {
        if s_is_seed_masked(lookup_wrap, subject, s_pos, lut_word_length as i32, q_pos) != 0 {
            return 1;
        }
        *extended += 1;
        s_pos += 1;
        q_pos += 1;
    }

    if ext_max == ext_to { 2 } else { 1 }
}

/// Perform ungapped extension given an offset pair, and save the initial
/// hit information if the hit qualifies. This function assumes that the
/// exact match has already been extended to the word size parameter. It also
/// supports a two-hit version, where extension is performed only after two hits
/// are detected within a window.
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param q_off The offset in the query sequence [in]
/// @param s_off The offset in the subject sequence [in]
/// @param query_mask Structure containing query mask ranges [in]
/// @param query_info Structure containing query context ranges [in]
/// @param s_range Subject range [in]
/// @param word_length The length of the hit [in]
/// @param word_lut_length The length of the lookup table word [in]
/// @param word_params The parameters related to initial word extension [in]
/// @param matrix the substitution matrix for ungapped extension [in]
/// @param diag_table Structure containing diagonal table with word extension
///                   information [in]
/// @param init_hitlist The structure containing information about all
///                     initial hits [in] [out]
/// @return 1 if hit was extended, 0 if not
pub unsafe extern "C-unwind" fn s_blastn_diag_table_extend_initial_hit(
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    mut q_off: i32,
    mut s_off: i32,
    query_mask: Option<&BlastSeqLoc>,
    query_info: *mut BlastQueryInfo,
    s_range: i32,
    word_length: i32,
    lut_word_length: i32,
    lut: *const LookupTableWrap,
    word_params: *const BlastInitialWordParameters,
    matrix: *mut *mut i32,
    diag_table: *mut BLAST_DiagTable,
    init_hitlist: *mut BlastInitHitList,
    check_masks: Boolean,
) -> i32 {
    let diag: i32;
    let real_diag: i32;
    let mut s_end: i32;
    let s_off_pos: i32;
    let mut s_end_pos: i32;
    let mut word_type: i32 = 0;
    let mut extended: i32 = 0;
    let ungapped_data: *mut BlastUngappedData;
    let mut dummy_ungapped_data: BlastUngappedData = core::mem::zeroed();
    let window_size: i32 = (*(*word_params).options).window_size;
    let mut hit_ready: i32 = 1;
    let last_hit: i32;
    let hit_saved: i32;
    let hit_level_array: *mut DiagStruct;
    let mut cutoffs: *const BlastUngappedCutoffs = null();
    let two_hits: Boolean = (window_size > 0) as Boolean;
    let mut off_found: Boolean = FALSE;
    let mut delta: i32 = MIN((*(*word_params).options).scan_range, window_size - word_length);

    hit_level_array = (*diag_table).hit_level_array;
    debug_assert!(!hit_level_array.is_null());

    diag = s_off + (*diag_table).diag_array_length - q_off;
    real_diag = diag & (*diag_table).diag_mask;
    last_hit = (*hit_level_array.offset(real_diag as isize)).last_hit();
    hit_saved = (*hit_level_array.offset(real_diag as isize)).flag() as i32;
    s_end = s_off + word_length;
    s_off_pos = s_off + (*diag_table).offset;
    s_end_pos = s_end + (*diag_table).offset;

    /* hit within the explored area should be rejected*/
    if s_off_pos < last_hit {
        return 0;
    }

    if two_hits != 0 && (hit_saved != 0 || s_end_pos > last_hit + window_size) {
        /* check the masks for the word; also check to see if this
        first hit qualifies for a double-word */
        word_type = s_type_of_word(
            query,
            subject,
            &raw mut q_off,
            &raw mut s_off,
            query_mask,
            query_info,
            s_range as u32,
            word_length as u32,
            lut_word_length as u32,
            lut,
            TRUE,
            &raw mut extended,
        );
        if word_type == 0 {
            return 0;
        }
        /* update the right end*/
        s_end += extended;
        s_end_pos += extended;

        /* for single word, also try off diagonals */
        if word_type == 1 {
            /* try off-diagonals */
            let orig_diag: i32 = real_diag + (*diag_table).diag_array_length;
            let s_a: i32 = s_off_pos + word_length - window_size;
            let s_b: i32 = s_end_pos - 2 * word_length;
            let mut delta_: i32;
            if delta < 0 {
                delta = 0;
            }
            delta_ = 1;
            while delta_ <= delta {
                let mut off_diag: i32 = orig_diag + delta_ & (*diag_table).diag_mask;
                let mut off_s_end: i32 = (*hit_level_array.offset(off_diag as isize)).last_hit();
                let mut off_s_l: i32 = *(*diag_table).hit_len_array.offset(off_diag as isize) as i32;
                if off_s_l != 0 && off_s_end - delta_ >= s_a && off_s_end - off_s_l <= s_b {
                    off_found = TRUE;
                    break;
                }
                off_diag = orig_diag - delta_ & (*diag_table).diag_mask;
                off_s_end = (*hit_level_array.offset(off_diag as isize)).last_hit();
                off_s_l = *(*diag_table).hit_len_array.offset(off_diag as isize) as i32;
                if off_s_l != 0 && off_s_end >= s_a && off_s_end - off_s_l + delta_ <= s_b {
                    off_found = TRUE;
                    break;
                }
                delta_ += 1;
            }
            if off_found == 0 {
                /* This is a new hit */
                hit_ready = 0;
            }
        }
    } else if check_masks != 0 {
        /* check the masks for the word */
        if s_type_of_word(
            query,
            subject,
            &raw mut q_off,
            &raw mut s_off,
            query_mask,
            query_info,
            s_range as u32,
            word_length as u32,
            lut_word_length as u32,
            lut,
            FALSE,
            &raw mut extended,
        ) == 0
        {
            return 0;
        }
        /* update the right end*/
        s_end += extended;
        s_end_pos += extended;
    }

    if hit_ready != 0 {
        if (*word_params).ungapped_extension != 0 {
            let context: i32 = b_search_context_info(q_off, &*query_info);
            cutoffs = (*word_params).cutoffs.as_ptr().offset(context as isize);
            ungapped_data = &raw mut dummy_ungapped_data;

            /*
             * Skip use of the scoring table and go straight to the matrix
             * based extension if matrix_only_scoring is set.  Used by
             * app rmblastn.
             * -RMH-
             */
            if (*(*word_params).options).program_number == eBlastTypeBlastn
                && ((*word_params).matrix_only_scoring != 0 || word_length < 11)
            {
                s_nucl_ungapped_extend_exact(
                    query,
                    subject,
                    matrix,
                    q_off,
                    s_off,
                    -(*cutoffs).x_dropoff,
                    ungapped_data,
                );
            } else {
                s_nucl_ungapped_extend(
                    query,
                    subject,
                    matrix,
                    q_off,
                    s_end,
                    s_off,
                    -(*cutoffs).x_dropoff,
                    ungapped_data,
                    (&raw const (*word_params).nucl_score_table).cast(),
                    (*cutoffs).reduced_nucl_cutoff_score,
                );
            }

            if off_found != 0 || (*ungapped_data).score >= (*cutoffs).cutoff_score {
                let final_data: *mut BlastUngappedData = malloc(size_of::<BlastUngappedData>()).cast();
                *final_data = *ungapped_data;
                blast_save_initial_hit(init_hitlist, q_off, s_off, final_data);
                s_end_pos = (*ungapped_data).length + (*ungapped_data).s_start + (*diag_table).offset;
            } else {
                hit_ready = 0;
            }
        } else {
            ungapped_data = null_mut();
            blast_save_initial_hit(init_hitlist, q_off, s_off, ungapped_data);
        }
    }

    (*hit_level_array.offset(real_diag as isize)).set_last_hit(s_end_pos);
    (*hit_level_array.offset(real_diag as isize)).set_flag(hit_ready as u32);
    if two_hits != 0 {
        *(*diag_table).hit_len_array.offset(real_diag as isize) =
            (if hit_ready != 0 { 0 } else { s_end_pos - s_off_pos }) as u8;
    }

    hit_ready
}

/// Perform ungapped extension given an offset pair, and save the initial
/// hit information if the hit qualifies. This function assumes that the
/// exact match has already been extended to the word size parameter. It also
/// supports a two-hit version, where extension is performed only after two hits
/// are detected within a window.
/// @param query The query sequence [in]
/// @param subject The subject sequence [in]
/// @param q_off The offset in the query sequence [in]
/// @param s_off The offset in the subject sequence [in]
/// @param query_mask Structure containing query mask ranges [in]
/// @param query_info Structure containing query context ranges [in]
/// @param s_range Subject range [in]
/// @param word_length The length of the hit [in]
/// @param word_lut_length The length of the lookup table word [in]
/// @param word_params The parameters related to initial word extension [in]
/// @param matrix the substitution matrix for ungapped extension [in]
/// @param hash_table Structure containing initial hits [in] [out]
/// @param init_hitlist The structure containing information about all
///                     initial hits [in] [out]
/// @return 1 if hit was extended, 0 if not
pub unsafe extern "C-unwind" fn s_blastn_diag_hash_extend_initial_hit(
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    mut q_off: i32,
    mut s_off: i32,
    query_mask: Option<&BlastSeqLoc>,
    query_info: *mut BlastQueryInfo,
    s_range: i32,
    word_length: i32,
    lut_word_length: i32,
    lut: *const LookupTableWrap,
    word_params: *const BlastInitialWordParameters,
    matrix: *mut *mut i32,
    hash_table: *mut BLAST_DiagHash,
    init_hitlist: *mut BlastInitHitList,
    check_masks: Boolean,
) -> i32 {
    let diag: i32;
    let mut s_end: i32;
    let s_off_pos: i32;
    let mut s_end_pos: i32;
    let mut s_l: i32 = 0;
    let mut word_type: i32 = 0;
    let mut extended: i32 = 0;
    let ungapped_data: *mut BlastUngappedData;
    let mut dummy_ungapped_data: BlastUngappedData = core::mem::zeroed();
    let window_size: i32 = (*(*word_params).options).window_size;
    let mut hit_ready: i32 = 1;
    let mut last_hit: i32 = 0;
    let mut hit_saved: i32 = 0;
    let mut cutoffs: *const BlastUngappedCutoffs = null();
    let two_hits: Boolean = (window_size > 0) as Boolean;
    let mut off_found: Boolean = FALSE;
    let mut delta: i32 = MIN((*(*word_params).options).scan_range, window_size - word_length);
    let rc: i32;

    diag = s_off - q_off;
    s_end = s_off + word_length;
    s_off_pos = s_off + (*hash_table).offset;
    s_end_pos = s_end + (*hash_table).offset;

    rc = s_blast_diag_hash_retrieve(hash_table, diag, &raw mut last_hit, &raw mut s_l, &raw mut hit_saved);

    /* if there is no record in hashtable, we set last_hit to be a very negative number */
    if rc == 0 {
        last_hit = 0;
    }

    /* hit within the explored area should be rejected*/
    if s_off_pos < last_hit {
        return 0;
    }

    if two_hits != 0 && (hit_saved != 0 || s_end_pos > last_hit + window_size) {
        /* check the masks for the word; also check to see if this
        first hit qualifies for a double-hit */
        word_type = s_type_of_word(
            query,
            subject,
            &raw mut q_off,
            &raw mut s_off,
            query_mask,
            query_info,
            s_range as u32,
            word_length as u32,
            lut_word_length as u32,
            lut,
            TRUE,
            &raw mut extended,
        );
        if word_type == 0 {
            return 0;
        }
        /* update the right end*/
        s_end += extended;
        s_end_pos += extended;

        /* for single word, also try off diagonals */
        if word_type == 1 {
            /* try off-diagonal */
            let s_a: i32 = s_off_pos + word_length - window_size;
            let s_b: i32 = s_end_pos - 2 * word_length;
            let mut delta_: i32;
            if delta < 0 {
                delta = 0;
            }
            delta_ = 1;
            while delta_ <= delta {
                let mut off_s_end: i32 = 0;
                let mut off_s_l: i32 = 0;
                let mut off_hit_saved: i32 = 0;
                let mut off_rc: i32 = s_blast_diag_hash_retrieve(
                    hash_table,
                    diag + delta_,
                    &raw mut off_s_end,
                    &raw mut off_s_l,
                    &raw mut off_hit_saved,
                );
                if off_rc != 0 && off_s_l != 0 && off_s_end - delta_ >= s_a && off_s_end - off_s_l <= s_b {
                    off_found = TRUE;
                    break;
                }
                off_rc = s_blast_diag_hash_retrieve(
                    hash_table,
                    diag - delta_,
                    &raw mut off_s_end,
                    &raw mut off_s_l,
                    &raw mut off_hit_saved,
                );
                if off_rc != 0 && off_s_l != 0 && off_s_end >= s_a && off_s_end - off_s_l + delta_ <= s_b {
                    off_found = TRUE;
                    break;
                }
                delta_ += 1;
            }
            if off_found == 0 {
                /* This is a new hit */
                hit_ready = 0;
            }
        }
    } else if check_masks != 0 {
        /* check the masks for the word */
        if s_type_of_word(
            query,
            subject,
            &raw mut q_off,
            &raw mut s_off,
            query_mask,
            query_info,
            s_range as u32,
            word_length as u32,
            lut_word_length as u32,
            lut,
            FALSE,
            &raw mut extended,
        ) == 0
        {
            return 0;
        }
        /* update the right end*/
        s_end += extended;
        s_end_pos += extended;
    }

    if hit_ready != 0 {
        if (*word_params).ungapped_extension != 0 {
            /* Perform ungapped extension */
            let context: i32 = b_search_context_info(q_off, &*query_info);
            cutoffs = (*word_params).cutoffs.as_ptr().offset(context as isize);
            ungapped_data = &raw mut dummy_ungapped_data;

            /*
             * Skip use of the scoring table and go straight to the matrix
             * based extension if matrix_only_scoring is set.  Used by
             * app rmblastn.
             * -RMH-
             */
            if (*(*word_params).options).program_number == eBlastTypeBlastn
                && ((*word_params).matrix_only_scoring != 0 || word_length < 11)
            {
                s_nucl_ungapped_extend_exact(
                    query,
                    subject,
                    matrix,
                    q_off,
                    s_off,
                    -(*cutoffs).x_dropoff,
                    ungapped_data,
                );
            } else {
                s_nucl_ungapped_extend(
                    query,
                    subject,
                    matrix,
                    q_off,
                    s_end,
                    s_off,
                    -(*cutoffs).x_dropoff,
                    ungapped_data,
                    (&raw const (*word_params).nucl_score_table).cast(),
                    (*cutoffs).reduced_nucl_cutoff_score,
                );
            }

            if off_found != 0 || (*ungapped_data).score >= (*cutoffs).cutoff_score {
                let final_data: *mut BlastUngappedData = malloc(size_of::<BlastUngappedData>()).cast();
                *final_data = *ungapped_data;
                blast_save_initial_hit(init_hitlist, q_off, s_off, final_data);
                s_end_pos = (*ungapped_data).length + (*ungapped_data).s_start + (*hash_table).offset;
            } else {
                hit_ready = 0;
            }
        } else {
            ungapped_data = null_mut();
            blast_save_initial_hit(init_hitlist, q_off, s_off, ungapped_data);
        }
    }

    s_blast_diag_hash_insert(
        hash_table,
        diag,
        s_end_pos,
        if hit_ready != 0 { 0 } else { s_end_pos - s_off_pos },
        hit_ready,
        s_off_pos,
        window_size + delta + 1,
    );

    hit_ready
}

/// Perform ungapped extensions on the hits retrieved from
/// blastn/megablast lookup tables, skipping the mini-extension process
/// @param offset_pairs Array of query and subject offsets. [in]
/// @param num_hits Size of the above arrays [in]
/// @param word_params Parameters for word extension [in]
/// @param lookup_wrap Lookup table wrapper structure [in]
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param matrix Scoring matrix for ungapped extension [in]
/// @param query_info Structure containing query context ranges [in]
/// @param ewp Word extension structure containing information about the
///            extent of already processed hits on each diagonal [in]
/// @param init_hitlist Structure to keep the extended hits.
///                     Must be allocated outside of this function [in] [out]
/// @param s_range The subject range [in]
/// @return Number of hits extended.
pub unsafe extern "C-unwind" fn s_blast_na_extend_direct(
    offset_pairs: *const BlastOffsetPair,
    num_hits: i32,
    word_params: *const BlastInitialWordParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    query_info: *mut BlastQueryInfo,
    ewp: *mut Blast_ExtendWord,
    init_hitlist: *mut BlastInitHitList,
    s_range: u32,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let word_length: i32;
    let mut check_masks: Boolean = TRUE;

    if (*lookup_wrap).lut_type == eMBLookupTable {
        let lut: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        word_length = if (*lut).discontiguous != 0 { (*lut).template_length } else { (*lut).word_length };
        debug_assert!(word_length == (*lut).lut_word_length || (*lut).discontiguous != 0);
        check_masks = ((*lut).stride == 0) as Boolean;
    } else if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        let lut: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
    } else {
        let lut: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
    }

    if (*word_params).container_type == eDiagHash {
        while index < num_hits {
            let s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
            let q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;

            hits_extended += s_blastn_diag_hash_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                None,
                query_info,
                s_range as i32,
                word_length,
                word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).hash_table,
                init_hitlist,
                check_masks,
            );
            index += 1;
        }
    } else {
        while index < num_hits {
            let s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
            let q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;

            hits_extended += s_blastn_diag_table_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                None,
                query_info,
                s_range as i32,
                word_length,
                word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).diag_table,
                init_hitlist,
                check_masks,
            );
            index += 1;
        }
    }
    hits_extended
}

/// Perform exact match extensions on the hits retrieved from
/// blastn/megablast lookup tables, assuming an arbitrary number of bases
/// in a lookup and arbitrary start offset of each hit. Also
/// update the diagonal structure.
/// @param offset_pairs Array of query and subject offsets [in]
/// @param num_hits Size of the above arrays [in]
/// @param word_params Parameters for word extension [in]
/// @param lookup_wrap Lookup table wrapper structure [in]
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param matrix Scoring matrix for ungapped extension [in]
/// @param query_info Structure containing query context ranges [in]
/// @param ewp Word extension structure containing information about the
///            extent of already processed hits on each diagonal [in]
/// @param init_hitlist Structure to keep the extended hits.
///                     Must be allocated outside of this function [in] [out]
/// @param s_range The subject range [in]
/// @return Number of hits extended.
pub unsafe extern "C-unwind" fn s_blast_na_extend(
    offset_pairs: *const BlastOffsetPair,
    num_hits: i32,
    word_params: *const BlastInitialWordParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    query_info: *mut BlastQueryInfo,
    ewp: *mut Blast_ExtendWord,
    init_hitlist: *mut BlastInitHitList,
    s_range: u32,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let word_length: i32;
    let lut_word_length: i32;
    let ext_to: i32;
    let mut masked_locations: Option<&BlastSeqLoc> = None;
    let mut check_masks: Boolean = TRUE;

    if (*lookup_wrap).lut_type == eMBLookupTable {
        let lut: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
        masked_locations = (&(*lut).masked_locations).as_deref();
        check_masks = ((*lut).stride == 0) as Boolean;
    } else {
        let lut: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
        masked_locations = (&(*lut).masked_locations).as_deref();
    }
    ext_to = word_length - lut_word_length;

    /* We trust that the bases of the hit itself are exact matches,
    and look only for exact matches before and after the hit.

    Most of the time, the lookup table width is close to the word size
    so only a few bases need examining. Also, most of the time (for
    random sequences) extensions will fail almost immediately (the
    first base examined will not match about 3/4 of the time). Thus it
    is critical to reduce as much as possible all work that is not the
    actual examination of sequence data */
    while index < num_hits {
        let mut s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
        let mut q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;

        /* begin with the left extension; the initialization is slightly
        faster. Point to the first base of the lookup table hit and
        work backwards */
        let mut ext_left: i32 = 0;
        let mut s_off: i32 = s_offset;
        let mut q: *mut u8 = (*query).sequence.offset(q_offset as isize);
        let mut s: *mut u8 = (*subject).sequence.offset((s_off / COMPRESSION_RATIO) as isize);

        while ext_left < MIN(ext_to, s_offset) {
            s_off -= 1;
            q = q.sub(1);
            if s_off % COMPRESSION_RATIO == 3 {
                s = s.sub(1);
            }
            if ((*s as i32) << 2 * (s_off % COMPRESSION_RATIO)) as u8 as i32 >> 6 != *q as i32 {
                break;
            }
            ext_left += 1;
        }

        /* do the right extension if the left extension did not find all
        the bases required. Begin at the first base beyond the lookup
        table hit and move forwards */
        if ext_left < ext_to {
            let mut ext_right: i32 = 0;
            s_off = s_offset + lut_word_length;
            if (s_off + ext_to - ext_left) as u32 > s_range {
                index += 1;
                continue;
            }
            q = (*query).sequence.offset(q_offset as isize).offset(lut_word_length as isize);
            s = (*subject).sequence.offset((s_off / COMPRESSION_RATIO) as isize);

            while ext_right < ext_to - ext_left {
                if ((*s as i32) << 2 * (s_off % COMPRESSION_RATIO)) as u8 as i32 >> 6 != *q as i32 {
                    break;
                }
                s_off += 1;
                q = q.add(1);
                if s_off % COMPRESSION_RATIO == 0 {
                    s = s.add(1);
                }
                ext_right += 1;
            }

            /* check if enough extra matches were found */
            if ext_left + ext_right < ext_to {
                index += 1;
                continue;
            }
        }

        q_offset -= ext_left;
        s_offset -= ext_left;
        /* check the diagonal on which the hit lies. The boundaries
        extend from the first match of the hit to one beyond the last
        match */
        if (*word_params).container_type == eDiagHash {
            hits_extended += s_blastn_diag_hash_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                masked_locations,
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).hash_table,
                init_hitlist,
                check_masks,
            );
        } else {
            hits_extended += s_blastn_diag_table_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                masked_locations,
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).diag_table,
                init_hitlist,
                check_masks,
            );
        }
        index += 1;
    }
    hits_extended
}

/// Perform exact match extensions on the hits retrieved from
/// blastn/megablast lookup tables, assuming the number of bases in a lookup
/// table word, and the start offset of each hit, is a multiple
/// of 4. Also update the diagonal structure.
/// @param offset_pairs Array of query and subject offsets. [in]
/// @param num_hits Size of the above arrays [in]
/// @param word_params Parameters for word extension [in]
/// @param lookup_wrap Lookup table wrapper structure [in]
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param matrix Scoring matrix for ungapped extension [in]
/// @param query_info Structure containing query context ranges [in]
/// @param ewp Word extension structure containing information about the
///            extent of already processed hits on each diagonal [in]
/// @param init_hitlist Structure to keep the extended hits.
///                     Must be allocated outside of this function [in] [out]
/// @param s_range The subject range [in]
/// @return Number of hits extended.
pub unsafe extern "C-unwind" fn s_blast_na_extend_aligned(
    offset_pairs: *const BlastOffsetPair,
    num_hits: i32,
    word_params: *const BlastInitialWordParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    query_info: *mut BlastQueryInfo,
    ewp: *mut Blast_ExtendWord,
    init_hitlist: *mut BlastInitHitList,
    s_range: u32,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let word_length: i32;
    let lut_word_length: i32;
    let ext_to: i32;
    let mut masked_locations: Option<&BlastSeqLoc> = None;
    let mut check_masks: Boolean = TRUE;

    if (*lookup_wrap).lut_type == eMBLookupTable {
        let lut: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
        masked_locations = (&(*lut).masked_locations).as_deref();
        check_masks = ((*lut).stride == 0) as Boolean;
    } else {
        let lut: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
        masked_locations = (&(*lut).masked_locations).as_deref();
    }
    ext_to = word_length - lut_word_length;

    /* We trust that the bases of the hit itself are exact matches,
    and look only for exact matches before and after the hit.

    Most of the time, the lookup table width is close to the word size
    so only a few bases need examining. Also, most of the time (for
    random sequences) extensions will fail almost immediately (the
    first base examined will not match about 3/4 of the time). Thus it
    is critical to reduce as much as possible all work that is not the
    actual examination of sequence data */
    while index < num_hits {
        let mut s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
        let mut q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;

        /* begin with the left extension; the initialization is slightly
        faster. q below points to the first base of the lookup table hit
        and s points to the first four bases of the hit (which is
        guaranteed to be aligned on a byte boundary) */
        let mut ext_left: i32 = 0;
        let mut ext_max: i32 = MIN(ext_to, s_offset);
        let mut q: *mut u8 = (*query).sequence.offset(q_offset as isize);
        let mut s: *mut u8 = (*subject).sequence.offset((s_offset / COMPRESSION_RATIO) as isize);

        while ext_left < ext_max {
            let byte: u8 = *s.sub(1);

            if byte & 3 != *q.sub(1) || pre_inc!(ext_left) == ext_max {
                break;
            }
            if byte as i32 >> 2 & 3 != *q.sub(2) as i32 || pre_inc!(ext_left) == ext_max {
                break;
            }
            if byte as i32 >> 4 & 3 != *q.sub(3) as i32 || pre_inc!(ext_left) == ext_max {
                break;
            }
            if byte as i32 >> 6 != *q.sub(4) as i32 {
                break;
            }
            s = s.sub(1);
            q = q.sub(4);
            ext_left += 1;
        }

        /* do the right extension if the left extension did not find all the
        bases required. Begin at the first base past the lookup table hit
        and move forwards */
        if ext_left < ext_to {
            let mut ext_right: i32 = 0;
            ext_max = ext_to - ext_left;
            if (s_offset + lut_word_length + ext_max) as u32 > s_range {
                index += 1;
                continue;
            }
            q = (*query).sequence.offset(q_offset as isize).offset(lut_word_length as isize);
            s = (*subject).sequence.offset(((s_offset + lut_word_length) / COMPRESSION_RATIO) as isize);

            while ext_right < ext_max {
                let byte: u8 = *s.add(0);

                if byte as i32 >> 6 != *q.add(0) as i32 || pre_inc!(ext_right) == ext_max {
                    break;
                }
                if byte as i32 >> 4 & 3 != *q.add(1) as i32 || pre_inc!(ext_right) == ext_max {
                    break;
                }
                if byte as i32 >> 2 & 3 != *q.add(2) as i32 || pre_inc!(ext_right) == ext_max {
                    break;
                }
                if byte & 3 != *q.add(3) {
                    break;
                }
                s = s.add(1);
                q = q.add(4);
                ext_right += 1;
            }

            /* check if enough extra matches were found */
            if ext_left + ext_right < ext_to {
                index += 1;
                continue;
            }
        }

        q_offset -= ext_left;
        s_offset -= ext_left;

        /* check the diagonal on which the hit lies. The boundaries extend
        from the first match of the hit to one beyond the last match */
        if (*word_params).container_type == eDiagHash {
            hits_extended += s_blastn_diag_hash_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                masked_locations,
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).hash_table,
                init_hitlist,
                check_masks,
            );
        } else {
            hits_extended += s_blastn_diag_table_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                masked_locations,
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).diag_table,
                init_hitlist,
                check_masks,
            );
        }
        index += 1;
    }
    hits_extended
}

/// Entry i of this list gives the number of pairs of
/// bits that are zero in the bit pattern of i, looking
/// from right to left
pub static s_ExactMatchExtendLeft: [u8; 256] = [
4, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
3, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
2, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 
];

/// Entry i of this list gives the number of pairs of
/// bits that are zero in the bit pattern of i, looking
/// from left to right
pub static s_ExactMatchExtendRight: [u8; 256] = [
4, 3, 3, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 
1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, /* C zero-fills the rest */
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// Perform exact match extensions on the hits retrieved from
/// small-query lookup tables. Assumes the number of bases in a lookup
/// table word and the start offset of each hit is a multiple
/// of 4, and also that the word size is within 4 bases of the lookup
/// table width
/// @param offset_pairs Array of query and subject offsets. [in]
/// @param num_hits Size of the above arrays [in]
/// @param word_params Parameters for word extension [in]
/// @param lookup_wrap Lookup table wrapper structure [in]
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param matrix Scoring matrix for ungapped extension [in]
/// @param query_info Structure containing query context ranges [in]
/// @param ewp Word extension structure containing information about the
///            extent of already processed hits on each diagonal [in]
/// @param init_hitlist Structure to keep the extended hits.
///                     Must be allocated outside of this function [in] [out]
/// @param s_range The subject range [in]
/// @return Number of hits extended.
pub unsafe extern "C-unwind" fn s_blast_small_na_extend_aligned_one_byte(
    offset_pairs: *const BlastOffsetPair,
    num_hits: i32,
    word_params: *const BlastInitialWordParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    query_info: *mut BlastQueryInfo,
    ewp: *mut Blast_ExtendWord,
    init_hitlist: *mut BlastInitHitList,
    s_range: u32,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let lut: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let word_length: i32 = (*lut).word_length;
    let lut_word_length: i32 = (*lut).lut_word_length;
    let ext_to: i32 = word_length - lut_word_length;
    let q: *mut u8 = (*query).compressed_nuc_seq;
    let s: *mut u8 = (*subject).sequence;

    while index < num_hits {
        let mut s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
        let mut q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;
        let mut ext_left: i32 = 0;

        let context: i32 = b_search_context_info(q_offset, &*query_info);
        let q_start: i32 = (*query_info).contexts()[context as usize].query_offset;
        let q_range: i32 = q_start + (*query_info).contexts()[context as usize].query_length;

        /* the seed is assumed to start on a multiple of 4 bases
        in the subject sequence. Look for up to 4 exact matches
        to the left. The index into q[] below can
        technically be negative, but the compressed version
        of the query has extra pad bytes before q[0] */
        if s_offset > 0 && q_offset > 0 {
            let q_byte: u8 = *q.offset((q_offset - 4) as isize);
            let s_byte: u8 = *s.offset((s_offset / COMPRESSION_RATIO - 1) as isize);
            ext_left = s_ExactMatchExtendLeft[(q_byte ^ s_byte) as usize] as i32;
            ext_left = MIN(MIN(ext_left, ext_to), q_offset - q_start);
        }

        /* look for up to 4 exact matches to the right of the seed */
        if ext_left < ext_to && q_offset + lut_word_length < (*query).length {
            let q_byte: u8 = *q.offset((q_offset + lut_word_length) as isize);
            let s_byte: u8 = *s.offset(((s_offset + lut_word_length) / COMPRESSION_RATIO) as isize);
            let mut ext_right: i32 = s_ExactMatchExtendRight[(q_byte ^ s_byte) as usize] as i32;
            ext_right = MIN(
                MIN(ext_right as u32, s_range - (s_offset + lut_word_length) as u32),
                (q_range - (q_offset + lut_word_length)) as u32,
            ) as i32;
            if ext_left + ext_right < ext_to {
                index += 1;
                continue;
            }
        }

        q_offset -= ext_left;
        s_offset -= ext_left;

        if (*word_params).container_type == eDiagHash {
            hits_extended += s_blastn_diag_hash_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                (&(*lut).masked_locations).as_deref(),
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).hash_table,
                init_hitlist,
                TRUE,
            );
        } else {
            hits_extended += s_blastn_diag_table_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                (&(*lut).masked_locations).as_deref(),
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).diag_table,
                init_hitlist,
                TRUE,
            );
        }
        index += 1;
    }
    hits_extended
}

/// Perform exact match extensions on the hits retrieved from
/// small-query blastn lookup tables, assuming an arbitrary number of bases
/// in a lookup and arbitrary start offset of each hit. Also
/// update the diagonal structure.
/// @param offset_pairs Array of query and subject offsets [in]
/// @param num_hits Size of the above arrays [in]
/// @param word_params Parameters for word extension [in]
/// @param lookup_wrap Lookup table wrapper structure [in]
/// @param query Query sequence data [in]
/// @param subject Subject sequence data [in]
/// @param matrix Scoring matrix for ungapped extension [in]
/// @param query_info Structure containing query context ranges [in]
/// @param ewp Word extension structure containing information about the
///            extent of already processed hits on each diagonal [in]
/// @param init_hitlist Structure to keep the extended hits.
///                     Must be allocated outside of this function [in] [out]
/// @param s_range The subject range [in]
/// @return Number of hits extended.
pub unsafe extern "C-unwind" fn s_blast_small_na_extend(
    offset_pairs: *const BlastOffsetPair,
    num_hits: i32,
    word_params: *const BlastInitialWordParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    matrix: *mut *mut i32,
    query_info: *mut BlastQueryInfo,
    ewp: *mut Blast_ExtendWord,
    init_hitlist: *mut BlastInitHitList,
    s_range: u32,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let lut: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
    let word_length: i32 = (*lut).word_length;
    let lut_word_length: i32 = (*lut).lut_word_length;
    let q: *mut u8 = (*query).compressed_nuc_seq;
    let s: *mut u8 = (*subject).sequence;

    while index < num_hits {
        let mut s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
        let mut q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;
        let mut s_off: i32;
        let mut q_off: i32;
        let mut ext_left: i32 = 0;
        let mut ext_right: i32 = 0;
        let context: i32 = b_search_context_info(q_offset, &*query_info);
        let q_start: i32 = (*query_info).contexts()[context as usize].query_offset;
        let q_range: i32 = q_start + (*query_info).contexts()[context as usize].query_length;
        let mut ext_max: i32 = MIN(MIN(word_length - lut_word_length, s_offset), q_offset - q_start);

        /* Start the extension at the first multiple of 4 bases in
        the subject sequence to the right of the seed.
        Collect exact matches in groups of four, until a
        mismatch is encountered or the expected number of
        matches is found. The index into q[] below can
        technically be negative, but the compressed version
        of the query has extra pad bytes before q[0] */
        let rsdl: i32 = COMPRESSION_RATIO - s_offset % COMPRESSION_RATIO;
        s_offset += rsdl;
        q_offset += rsdl;
        ext_max += rsdl;

        s_off = s_offset;
        q_off = q_offset;

        while ext_left < ext_max {
            let q_byte: u8 = *q.offset((q_off - 4) as isize);
            let s_byte: u8 = *s.offset((s_off / COMPRESSION_RATIO - 1) as isize);
            let bases: u8 = s_ExactMatchExtendLeft[(q_byte ^ s_byte) as usize];
            ext_left += bases as i32;
            if bases < 4 {
                break;
            }
            q_off -= 4;
            s_off -= 4;
        }
        ext_left = MIN(ext_left, ext_max);

        /* extend to the right. The extension begins at the first
        base not examined by the left extension */
        s_off = s_offset;
        q_off = q_offset;
        ext_max = MIN(MIN((word_length - ext_left) as u32, s_range - s_off as u32), (q_range - q_off) as u32)
            as i32;
        while ext_right < ext_max {
            let q_byte: u8 = *q.offset(q_off as isize);
            let s_byte: u8 = *s.offset((s_off / COMPRESSION_RATIO) as isize);
            let bases: u8 = s_ExactMatchExtendRight[(q_byte ^ s_byte) as usize];
            ext_right += bases as i32;
            if bases < 4 {
                break;
            }
            q_off += 4;
            s_off += 4;
        }
        ext_right = MIN(ext_right, ext_max);

        if ext_left + ext_right < word_length {
            index += 1;
            continue;
        }

        q_offset -= ext_left;
        s_offset -= ext_left;

        if (*word_params).container_type == eDiagHash {
            hits_extended += s_blastn_diag_hash_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                (&(*lut).masked_locations).as_deref(),
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).hash_table,
                init_hitlist,
                TRUE,
            );
        } else {
            hits_extended += s_blastn_diag_table_extend_initial_hit(
                query,
                subject,
                q_offset,
                s_offset,
                (&(*lut).masked_locations).as_deref(),
                query_info,
                s_range as i32,
                word_length,
                lut_word_length,
                lookup_wrap,
                word_params,
                matrix,
                (*ewp).diag_table,
                init_hitlist,
                TRUE,
            );
        }
        index += 1;
    }
    hits_extended
}

/// Description in na_ungapped.h
pub unsafe extern "C-unwind" fn blast_na_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    lookup_wrap: *mut LookupTableWrap,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    ewp: *mut Blast_ExtendWord,
    offset_pairs: *mut BlastOffsetPair,
    max_hits: i32,
    init_hitlist: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut hitsfound: i32;
    let mut total_hits: i32 = 0;
    let mut hits_extended: i32 = 0;
    let mut scansub: TNaScanSubjectFunction = None;
    let mut extend: TNaExtendFunction = None;
    let mut scan_range: [i32; 3] = [0; 3];
    let word_length: i32;
    let lut_word_length: i32;

    if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lookup).word_length;
        lut_word_length = (*lookup).lut_word_length;
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
        extend = core::mem::transmute::<*mut c_void, TNaExtendFunction>((*lookup).extend_callback);
    } else if (*lookup_wrap).lut_type == eMBLookupTable {
        let lookup: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        if (*lookup).discontiguous != 0 {
            word_length = (*lookup).template_length;
            lut_word_length = (*lookup).template_length;
        } else {
            word_length = (*lookup).word_length;
            lut_word_length = (*lookup).lut_word_length;
        }
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
        extend = core::mem::transmute::<*mut c_void, TNaExtendFunction>((*lookup).extend_callback);
    } else {
        let lookup: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lookup).word_length;
        lut_word_length = (*lookup).lut_word_length;
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
        extend = core::mem::transmute::<*mut c_void, TNaExtendFunction>((*lookup).extend_callback);
    }

    scan_range[0] = 0; /* subject seq mask index */
    scan_range[1] = 0; /* start pos of scan */
    scan_range[2] = (*subject).length - lut_word_length; /*end pos (inclusive) of scan*/

    /* if sequence is masked, fall back to generic scanner and extender */
    if (*subject).mask_type != eNoSubjMasking {
        if (*lookup_wrap).lut_type == eMBLookupTable
            && (*(*lookup_wrap).lut.cast::<BlastMBLookupTable>()).discontiguous != 0
        {
            /* discontiguous scan subs assumes any (non-aligned starting offset */
        } else {
            scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>(
                blast_choose_nucleotide_scan_subject_any(lookup_wrap),
            );
            // There is one copy of the function, so that the comparison is meaningful.
            #[allow(unpredictable_function_pointer_comparisons)]
            if extend != na_extend_fn!(s_blast_na_extend_direct as *const ()) {
                extend = if (*lookup_wrap).lut_type == eSmallNaLookupTable {
                    na_extend_fn!(s_blast_small_na_extend as *const ())
                } else {
                    na_extend_fn!(s_blast_na_extend as *const ())
                };
            }
        }
        /* generic scanner permits any (non-aligned) starting offset */
        scan_range[1] = (*(*subject).seq_ranges.add(0)).left + word_length - lut_word_length;
        scan_range[2] = (*(*subject).seq_ranges.add(0)).right - lut_word_length;
    }

    debug_assert!(scansub.is_some());
    debug_assert!(extend.is_some());

    while s_determine_scanning_offsets(subject, word_length, lut_word_length, scan_range.as_mut_ptr()) != 0 {
        hitsfound = (scansub.unwrap_unchecked())(
            lookup_wrap,
            subject,
            offset_pairs,
            max_hits,
            &raw mut scan_range[1],
        );

        if hitsfound == 0 {
            continue;
        }

        total_hits += hitsfound;
        hits_extended += (extend.unwrap_unchecked())(
            offset_pairs,
            hitsfound,
            word_params,
            lookup_wrap,
            query,
            subject,
            matrix,
            query_info,
            ewp,
            init_hitlist,
            scan_range[2] + lut_word_length,
        );
    }

    blast_extend_word_exit(ewp, (*subject).length);

    blast_ungapped_stats_update(ungapped_stats, total_hits, hits_extended, (*init_hitlist).total);

    if (*word_params).ungapped_extension != 0 {
        blast_init_hit_list_sort_by_score(init_hitlist);
    }

    0
}

pub unsafe extern "C-unwind" fn mb_indexed_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    lookup_wrap: *mut LookupTableWrap,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    ewp: *mut Blast_ExtendWord,
    offset_pairs: *mut BlastOffsetPair,
    max_hits: i32,
    init_hitlist: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut hsp: *mut BlastInitHSP;
    let mut new_hsp: *mut BlastInitHSP;
    let hsp_end: *mut BlastInitHSP;
    let mut dummy_ungapped_data: BlastUngappedData = core::mem::zeroed();
    let mut ungapped_data: *mut BlastUngappedData = null_mut();
    let mut hash: *mut ir_diag_hash = null_mut();
    let mut e: *mut ir_hash_entry = null_mut();
    let word_size: u32;
    let mut q_off: u32;
    let mut s_off: u32;
    let mut diag: u32;
    let mut key: u32;
    let oid: i32 = (*subject).oid;
    let chunk: i32 = (*subject).chunk;
    let mut context: i32;
    let mut cutoffs: *const BlastUngappedCutoffs;
    let check_oid: T_MB_IdbCheckOid =
        core::mem::transmute::<*mut c_void, T_MB_IdbCheckOid>((*lookup_wrap).check_index_oid);
    let get_results: T_MB_IdbGetResults =
        core::mem::transmute::<*mut c_void, T_MB_IdbGetResults>((*lookup_wrap).read_indexed_db);
    let mut last_vol_idx: i32 = LAST_VOL_IDX_NULL;

    /* In the case oid belongs to the non-indexed part of the
    database, route the call to the original word finder.
    */
    if (check_oid.unwrap_unchecked())(oid, &raw mut last_vol_idx) == eNotIndexed as i32 {
        return blast_na_word_finder(
            subject,
            query,
            query_info,
            lookup_wrap,
            matrix,
            word_params,
            ewp,
            offset_pairs,
            max_hits,
            init_hitlist,
            ungapped_stats,
        );
    }

    debug_assert!(get_results.is_some());
    /*lookup_wrap->lut, */
    word_size = (get_results.unwrap_unchecked())(oid, chunk, init_hitlist) as u32;

    if word_size > 0 && (*word_params).ungapped_extension != 0 {
        hash = ir_hash_create();
        hsp = (*init_hitlist).init_hsp_array;
        new_hsp = hsp;
        hsp_end = hsp.offset((*init_hitlist).total as isize);

        while hsp < hsp_end {
            q_off = (*hsp).offsets.qs_offsets.q_off;
            s_off = (*hsp).offsets.qs_offsets.s_off;
            diag = IR_DIAG(q_off, s_off);
            key = IR_KEY(diag);
            e = IR_LOCATE(hash, diag, key);
            if !e.is_null() {
                if q_off + word_size - 1 > (*e).diag_data.qend {
                    context = b_search_context_info(q_off as i32, &*query_info);
                    cutoffs = (*word_params).cutoffs.as_ptr().offset(context as isize);
                    s_nucl_ungapped_extend(
                        query,
                        subject,
                        matrix,
                        q_off as i32,
                        (s_off + word_size) as i32,
                        s_off as i32,
                        -(*cutoffs).x_dropoff,
                        &raw mut dummy_ungapped_data,
                        (&raw const (*word_params).nucl_score_table).cast(),
                        (*cutoffs).reduced_nucl_cutoff_score,
                    );

                    if dummy_ungapped_data.score >= (*cutoffs).cutoff_score {
                        ungapped_data = malloc(size_of::<BlastUngappedData>()).cast();
                        *ungapped_data = dummy_ungapped_data;
                        if new_hsp != hsp {
                            *new_hsp = *hsp;
                        }
                        (*new_hsp).ungapped_data = ungapped_data;
                        new_hsp = new_hsp.add(1);
                    }

                    if (*e).diag_data.diag != diag {
                        (*e).diag_data.diag = diag;
                    }
                    (*e).diag_data.qend =
                        (dummy_ungapped_data.q_start + dummy_ungapped_data.length - 1) as u32;
                }
            } else {
                if new_hsp != hsp {
                    *new_hsp = *hsp;
                }
                new_hsp = new_hsp.add(1);
            }
            hsp = hsp.add(1);
        }

        (*init_hitlist).total = new_hsp.offset_from((*init_hitlist).init_hsp_array) as i32;
        hash = ir_hash_destroy(hash);
    }

    if (*word_params).ungapped_extension != 0 {
        blast_init_hit_list_sort_by_score(init_hitlist);
    }

    0
}

/// Choose the best routine to use for creating ungapped alignments
/// @param lookup_wrap Lookup table that influences routine choice [in][out]
pub unsafe extern "C-unwind" fn blast_choose_na_extend(lookup_wrap: *mut LookupTableWrap) {
    if (*lookup_wrap).lut_type == eMBLookupTable {
        let lut: *mut BlastMBLookupTable;
        (*lookup_wrap).lookup_callback = s_mb_lookup as *const () as *mut c_void;
        lut = (*lookup_wrap).lut.cast();

        if (*lut).lut_word_length == (*lut).word_length || (*lut).discontiguous != 0 {
            (*lut).extend_callback = s_blast_na_extend_direct as *const () as *mut c_void;
        } else if (*lut).lut_word_length % COMPRESSION_RATIO == 0 && (*lut).scan_step % COMPRESSION_RATIO == 0
        {
            (*lut).extend_callback = s_blast_na_extend_aligned as *const () as *mut c_void;
        } else {
            (*lut).extend_callback = s_blast_na_extend as *const () as *mut c_void;
        }
    } else if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        let lut: *mut BlastSmallNaLookupTable;
        (*lookup_wrap).lookup_callback = s_small_na_lookup as *const () as *mut c_void;
        lut = (*lookup_wrap).lut.cast();

        if (*lut).lut_word_length == (*lut).word_length {
            (*lut).extend_callback = s_blast_na_extend_direct as *const () as *mut c_void;
        } else if (*lut).lut_word_length % COMPRESSION_RATIO == 0
            && (*lut).scan_step % COMPRESSION_RATIO == 0
            && (*lut).word_length - (*lut).lut_word_length <= 4
        {
            (*lut).extend_callback = s_blast_small_na_extend_aligned_one_byte as *const () as *mut c_void;
        } else {
            (*lut).extend_callback = s_blast_small_na_extend as *const () as *mut c_void;
        }
    } else if (*lookup_wrap).lut_type == eNaHashLookupTable {
        (*lookup_wrap).lookup_callback = null_mut();
    } else {
        let lut: *mut BlastNaLookupTable;
        (*lookup_wrap).lookup_callback = s_na_lookup as *const () as *mut c_void;
        lut = (*lookup_wrap).lut.cast();

        if (*lut).lut_word_length == (*lut).word_length {
            (*lut).extend_callback = s_blast_na_extend_direct as *const () as *mut c_void;
        } else if (*lut).lut_word_length % COMPRESSION_RATIO == 0 && (*lut).scan_step % COMPRESSION_RATIO == 0
        {
            (*lut).extend_callback = s_blast_na_extend_aligned as *const () as *mut c_void;
        } else {
            (*lut).extend_callback = s_blast_na_extend as *const () as *mut c_void;
        }
    }
}

pub unsafe extern "C-unwind" fn mapper_word_hits_free(mut wh: *mut MapperWordHits) -> *mut MapperWordHits {
    if !wh.is_null() {
        if !(*wh).pair_arrays.is_null() {
            if !(*(*wh).pair_arrays.add(0)).is_null() {
                sfree!(*(*wh).pair_arrays.add(0));
            }
            sfree!((*wh).pair_arrays);
        }

        if !(*wh).num.is_null() {
            sfree!((*wh).num);
        }

        if !(*wh).last_diag.is_null() {
            sfree!((*wh).last_diag);
        }

        if !(*wh).last_pos.is_null() {
            sfree!((*wh).last_pos);
        }

        sfree!(wh);
    }

    null_mut()
}

pub unsafe extern "C-unwind" fn mapper_word_hits_new(
    query: *const BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> *mut MapperWordHits {
    let mut wh: *mut MapperWordHits = null_mut();
    let num_arrays: i32;
    let array_size: i32;
    let mut i: i32;

    num_arrays = MAX((*query_info).num_queries / 100, 1);
    array_size = 1000;

    wh = calloc(1, size_of::<MapperWordHits>()).cast();
    if wh.is_null() {
        return null_mut();
    }

    (*wh).pair_arrays = calloc(num_arrays as usize, size_of::<*mut BlastOffsetPair>()).cast();
    if (*wh).pair_arrays.is_null() {
        mapper_word_hits_free(wh);
        return null_mut();
    }

    *(*wh).pair_arrays.add(0) =
        malloc((num_arrays * array_size) as usize * size_of::<BlastOffsetPair>()).cast();
    if (*(*wh).pair_arrays.add(0)).is_null() {
        mapper_word_hits_free(wh);
        return null_mut();
    }

    i = 1;
    while i < num_arrays {
        *(*wh).pair_arrays.offset(i as isize) = (*(*wh).pair_arrays.add(0)).offset((i * array_size) as isize);
        i += 1;
    }

    (*wh).num = calloc(num_arrays as usize, size_of::<i32>()).cast();
    if (*wh).num.is_null() {
        mapper_word_hits_free(wh);
        return null_mut();
    }

    (*wh).num_arrays = num_arrays;
    (*wh).array_size = array_size;
    (*wh).divisor = (*query).length / (*wh).num_arrays + 1;

    (*wh).last_diag = calloc(((*query_info).last_context() + 1) as usize, size_of::<i32>()).cast();
    if wh.is_null() {
        mapper_word_hits_free(wh);
        return null_mut();
    }

    (*wh).last_pos = malloc(((*query_info).last_context() + 1) as usize * size_of::<i32>()).cast();
    if wh.is_null() {
        mapper_word_hits_free(wh);
        return null_mut();
    }
    i = 0;
    while i < (*query_info).num_queries {
        *(*wh).last_pos.offset(i as isize) = INT4_MIN;
        i += 1;
    }

    wh
}

pub unsafe extern "C-unwind" fn jumper_na_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    lookup_wrap: *mut LookupTableWrap,
    word_params: *const BlastInitialWordParameters,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    offset_pairs: *mut BlastOffsetPair,
    word_hits: *mut MapperWordHits,
    max_hits: i32,
    gap_align: *mut BlastGapAlignStruct,
    _init_hitlist: *mut BlastInitHitList,
    hsp_list_ptr: *mut *mut BlastHSPList,
    ungapped_stats: *mut BlastUngappedStats,
    gapped_stats: *mut BlastGappedStats,
) -> i16 {
    let mut hitsfound: i32;
    let mut total_hits: i32 = 0;
    let mut hits_extended: i32 = 0;
    let mut scansub: TNaScanSubjectFunction = None;
    let mut scan_range: [i32; 3] = [0; 3];
    let word_length: i32;
    let lut_word_length: i32;
    let mut hsp_list: *mut BlastHSPList = null_mut();
    let read_is_query: Boolean = ((*query_info).max_length < (*subject).length as u32) as Boolean;
    let mut s_index: *mut SubjectIndex = null_mut();
    let mut i: i32;

    if (*hsp_list_ptr).is_null() {
        hsp_list = blast_hsp_list_new(blast_hsp_num_max(TRUE, (*hit_params).options));
        *hsp_list_ptr = hsp_list;
    } else {
        hsp_list = *hsp_list_ptr;
    }

    if !word_hits.is_null() {
        memset((*word_hits).num.cast(), 0, (*word_hits).num_arrays as usize * size_of::<i32>());
    }

    if (*lookup_wrap).lut_type == eSmallNaLookupTable {
        let lookup: *mut BlastSmallNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lookup).word_length;
        lut_word_length = (*lookup).lut_word_length;
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
    } else if (*lookup_wrap).lut_type == eMBLookupTable {
        let lookup: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        if (*lookup).discontiguous != 0 {
            word_length = (*lookup).template_length;
            lut_word_length = (*lookup).template_length;
        } else {
            word_length = (*lookup).word_length;
            lut_word_length = (*lookup).lut_word_length;
        }
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
    } else if (*lookup_wrap).lut_type == eNaHashLookupTable {
        let lookup: *mut BlastNaHashLookupTable = (*lookup_wrap).lut.cast();

        word_length = (*lookup).word_length;
        lut_word_length = (*lookup).lut_word_length;
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
    } else {
        let lookup: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lookup).word_length;
        lut_word_length = (*lookup).lut_word_length;
        scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>((*lookup).scansub_callback);
    }

    scan_range[0] = 0; /* subject seq mask index */
    scan_range[1] = 0; /* start pos of scan */
    scan_range[2] = (*subject).length - lut_word_length; /*end pos (inclusive) of scan*/

    /* if sequence is masked, fall back to generic scanner and extender */
    if (*subject).mask_type != eNoSubjMasking {
        if (*lookup_wrap).lut_type == eMBLookupTable
            && (*(*lookup_wrap).lut.cast::<BlastMBLookupTable>()).discontiguous != 0
        {
            /* discontiguous scan subs assumes any (non-aligned starting offset */
        } else {
            scansub = core::mem::transmute::<*mut c_void, TNaScanSubjectFunction>(
                blast_choose_nucleotide_scan_subject_any(lookup_wrap),
            );
        }
        /* generic scanner permits any (non-aligned) starting offset */
        scan_range[1] = (*(*subject).seq_ranges.add(0)).left + word_length - lut_word_length;
        scan_range[2] = (*(*subject).seq_ranges.add(0)).right - lut_word_length;
    }

    debug_assert!(scansub.is_some());

    if !word_hits.is_null() {
        memset((*word_hits).last_pos.cast(), 0, ((*query_info).last_context() + 1) as usize * size_of::<i32>());
    }

    if getenv("MAPPER_USE_SMALL_WORDS").is_some() {
        s_index = subject_index_new(subject, 10000, SUBJECT_INDEX_WORD_LENGTH);
    }
    while s_determine_scanning_offsets(subject, word_length, lut_word_length, scan_range.as_mut_ptr()) != 0 {
        hitsfound = (scansub.unwrap_unchecked())(
            lookup_wrap,
            subject,
            offset_pairs,
            max_hits,
            &raw mut scan_range[1],
        );

        if hitsfound >= 0 {
            /* if the extended word hits structure is allocated */
            if !word_hits.is_null() {
                /* Distribute each word hit into lists that correspond to
                a group of queries, ensuring that most word hits for each
                query are extended in the same batch. */
                i = 0;
                while i < hitsfound {
                    let q_off: i32 = (*offset_pairs.offset(i as isize)).qs_offsets.q_off as i32;
                    let s_off: i32 = (*offset_pairs.offset(i as isize)).qs_offsets.s_off as i32;
                    let index: i32 = q_off / (*word_hits).divisor;

                    let context: i32 = b_search_context_info(q_off, &*query_info);
                    let diag: i32 = s_off - q_off;
                    let last_d: i32 = *(*word_hits).last_diag.offset(context as isize);
                    let last_p: i32 = *(*word_hits).last_pos.offset(context as isize);

                    *(*word_hits).last_diag.offset(context as isize) = diag;
                    *(*word_hits).last_pos.offset(context as isize) = s_off;

                    /* Discard word hits on the same diagnol and with adjacent
                    positions, allowing up to 2 mismatches, as the last one
                    saved. All these word hits will produce the same
                    alignment. There is another check for this situation
                    before extension, but doing it here helps keeping
                    numer of word hits managable. The other check is still
                    necessary, because depending on extension more
                    word hits can be discarded. */
                    if last_p != 0 && last_d == diag && s_off - last_p < lut_word_length + 1 {
                        i += 1;
                        continue;
                    }
                    debug_assert!(index < (*word_hits).num_arrays);

                    /* if the word hit list for the current word hit is full,
                    then extend hits from this list */
                    if *(*word_hits).num.offset(index as isize) >= (*word_hits).array_size {
                        hits_extended += blast_na_extend_jumper(
                            *(*word_hits).pair_arrays.offset(index as isize),
                            *(*word_hits).num.offset(index as isize),
                            word_params,
                            score_params,
                            hit_params,
                            lookup_wrap,
                            query,
                            subject,
                            query_info,
                            gap_align,
                            hsp_list,
                            (scan_range[2] + lut_word_length) as u32,
                            s_index,
                        );

                        *(*word_hits).num.offset(index as isize) = 0;
                    }

                    /* add new word hit */
                    *(*(*word_hits).pair_arrays.offset(index as isize))
                        .offset(post_inc!(*(*word_hits).num.offset(index as isize)) as isize) =
                        *offset_pairs.offset(i as isize);
                    i += 1;
                }
            } else {
                /* otherwise extend collected word hits */
                total_hits += hitsfound;
                hits_extended += blast_na_extend_jumper(
                    offset_pairs,
                    hitsfound,
                    word_params,
                    score_params,
                    hit_params,
                    lookup_wrap,
                    query,
                    subject,
                    query_info,
                    gap_align,
                    hsp_list,
                    (scan_range[2] + lut_word_length) as u32,
                    s_index,
                );
            }
        }

        if read_is_query == 0 {
            break;
        }
    }

    if !word_hits.is_null() {
        /* extend word hits from all lists */
        i = 0;
        while i < (*word_hits).num_arrays {
            if *(*word_hits).num.offset(i as isize) > 0 {
                hits_extended += blast_na_extend_jumper(
                    *(*word_hits).pair_arrays.offset(i as isize),
                    *(*word_hits).num.offset(i as isize),
                    word_params,
                    score_params,
                    hit_params,
                    lookup_wrap,
                    query,
                    subject,
                    query_info,
                    gap_align,
                    hsp_list,
                    (scan_range[2] + lut_word_length) as u32,
                    s_index,
                );
            }
            *(*word_hits).num.offset(i as isize) = 0;
            i += 1;
        }
    }

    blast_ungapped_stats_update(ungapped_stats, total_hits, 0, 0);

    if !gapped_stats.is_null() {
        (*gapped_stats).extensions = hits_extended;
        /* this is needed for adaptive batch size */
        (*ungapped_stats).good_init_extends = hits_extended;
    }

    if !s_index.is_null() {
        s_index = subject_index_free(s_index);
    }

    0
}

/// read is a qurey, reference is a subject
pub unsafe extern "C-unwind" fn short_read_indexed_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    lookup_wrap: *mut LookupTableWrap,
    word_params: *const BlastInitialWordParameters,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    offset_pairs: *mut BlastOffsetPair,
    word_hits: *mut MapperWordHits,
    max_hits: i32,
    gap_align: *mut BlastGapAlignStruct,
    init_hitlist: *mut BlastInitHitList,
    hsp_list: *mut *mut BlastHSPList,
    ungapped_stats: *mut BlastUngappedStats,
    gapped_stats: *mut BlastGappedStats,
) -> i16 {
    /* *new_hsp,*/
    let mut hsp: *mut BlastInitHSP;
    let hsp_end: *mut BlastInitHSP;
    let mut hash: *mut ir_diag_hash = null_mut();
    let mut e: *mut ir_hash_entry = null_mut();
    let word_size: u32;
    let mut q_off: u32;
    let mut s_off: u32;
    let mut diag: u32;
    let mut key: u32;
    let oid: i32 = (*subject).oid;
    let chunk: i32 = (*subject).chunk;
    let check_oid: T_MB_IdbCheckOid =
        core::mem::transmute::<*mut c_void, T_MB_IdbCheckOid>((*lookup_wrap).check_index_oid);
    let get_results: T_MB_IdbGetResults =
        core::mem::transmute::<*mut c_void, T_MB_IdbGetResults>((*lookup_wrap).read_indexed_db);
    let mut last_vol_idx: i32 = LAST_VOL_IDX_NULL;

    /* In the case oid belongs to the non-indexed part of the
    database, route the call to the original word finder.
    */
    if (check_oid.unwrap_unchecked())(oid, &raw mut last_vol_idx) == eNotIndexed as i32 {
        return jumper_na_word_finder(
            subject,
            query,
            query_info,
            lookup_wrap,
            word_params,
            score_params,
            hit_params,
            offset_pairs,
            word_hits,
            max_hits,
            gap_align,
            init_hitlist,
            hsp_list,
            ungapped_stats,
            gapped_stats,
        );
    }

    debug_assert!(get_results.is_some());
    word_size = (get_results.unwrap_unchecked())(oid, chunk, init_hitlist) as u32;

    if (*hsp_list).is_null() {
        *hsp_list = blast_hsp_list_new(blast_hsp_num_max(TRUE, (*hit_params).options));
    }

    if word_size > 0 {
        hash = ir_hash_create();
        hsp = (*init_hitlist).init_hsp_array;
        hsp_end = hsp.offset((*init_hitlist).total as isize);

        while hsp < hsp_end {
            q_off = (*hsp).offsets.qs_offsets.q_off;
            s_off = (*hsp).offsets.qs_offsets.s_off;

            diag = IR_DIAG(q_off, s_off);
            key = IR_KEY(diag);
            e = IR_LOCATE(hash, diag, key);

            if !e.is_null() {
                let context: i32 = b_search_context_info(q_off as i32, &*query_info);
                let query_start: i32 = (*query_info).contexts()[context as usize].query_offset;
                let query_len: i32 = (*query_info).contexts()[context as usize].query_length;
                let query_seq: *mut u8 = (*query).sequence.offset(query_start as isize);

                if q_off + word_size - 1 > (*e).diag_data.qend {
                    let mut num_identical: i32 = 0;
                    let mut right_ungapped_ext_len: i32 = 0;
                    (*gapped_stats).extensions += 1;

                    jumper_gapped_alignment_compressed_with_traceback(
                        query_seq,
                        (*subject).sequence,
                        query_len,
                        (*subject).length,
                        (q_off - query_start as u32) as i32,
                        s_off as i32,
                        gap_align,
                        score_params,
                        &raw mut num_identical,
                        &raw mut right_ungapped_ext_len,
                    );

                    if jumper_good_align(
                        gap_align,
                        hit_params,
                        num_identical,
                        &(*query_info).contexts()[context as usize],
                    ) != 0
                    {
                        let mut new_hsp: *mut BlastHSP = core::ptr::null_mut();
                        let mut status: i32;

                        (*gap_align).edit_script = match &(*gap_align).jumper {
                            Some(jumper) => jumper_prelim_edit_block_to_gap_edit_script(&jumper.left_prelim_block, &jumper.right_prelim_block),
                            None => None,
                        };

                        status = blast_hsp_init(
                            (*gap_align).query_start,
                            (*gap_align).query_stop,
                            (*gap_align).subject_start,
                            (*gap_align).subject_stop,
                            (q_off - query_start as u32) as i32,
                            s_off as i32,
                            context,
                            (*query_info).contexts()[context as usize].frame as i16,
                            (*subject).frame,
                            (*gap_align).score,
                            Some(&mut (*gap_align).edit_script),
                            &raw mut new_hsp,
                        ) as i32;
                        if new_hsp.is_null() {
                            return -1;
                        }
                        (*new_hsp).map_info = blast_hsp_mapping_info_new();
                        if (*new_hsp).map_info.is_null() {
                            return -1;
                        }
                        (*new_hsp).num_ident = num_identical;
                        (*new_hsp).evalue = 0.0;
                        (*(*new_hsp).map_info).edits =
                            jumper_find_edits(query_seq, (*subject).sequence, gap_align);

                        if (*(*hit_params).options).splice != 0 {
                            jumper_find_splice_signals(
                                new_hsp,
                                query_len,
                                (*subject).sequence,
                                (*subject).length,
                            );
                        }

                        status = blast_hsp_list_save_hsp(*hsp_list, new_hsp) as i32;
                        if status != 0 {
                            break;
                        }
                    }

                    if (*e).diag_data.diag != diag {
                        (*e).diag_data.diag = diag;
                    }
                    (*e).diag_data.qend = q_off + right_ungapped_ext_len as u32 - 1;
                }
            }
            /*
            else {
            if( new_hsp != hsp ) *new_hsp = *hsp;
            ++new_hsp;
            }
            */
            hsp = hsp.add(1);
        }

        hash = ir_hash_destroy(hash);
    }

    0
}
