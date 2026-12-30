//! Port of `include/algo/blast/core/phi_extend.h` and `src/algo/blast/core/phi_extend.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair};
use crate::algo::blast::core::blast_diagnostics::{BlastUngappedStats, blast_ungapped_stats_update};
use crate::algo::blast::core::blast_extend::{BlastInitHitList, Blast_ExtendWord, blast_save_initial_hit};
use crate::algo::blast::core::blast_parameters::BlastInitialWordParameters;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::phi_lookup::phi_blast_scan_subject;

/// Saves a pattern hit in a BlastInitHitList.
/// @param offset_pair Pattern start and stop in subject [in]
/// @param init_hitlist Initial hit list structure to save the hit in. [in] [out]
pub unsafe extern "C-unwind" fn s_phi_save_initial_hit(
    init_hitlist: *mut BlastInitHitList,
    offset_pair: *mut BlastOffsetPair,
) -> i16 {
    /* BlastOffsetPair is a union of two structures representing a pair of
    offsets. Use common function BLAST_SaveInitialHit, with correct order of
    offsets to be saved. */
    blast_save_initial_hit(
        init_hitlist,
        (*offset_pair).phi_offsets.s_start as i32,
        (*offset_pair).phi_offsets.s_end as i32,
        null_mut(),
    ) as i16
}

/// WordFinder type function for PHI BLAST.
/// @param subject Subject sequence [in]
/// @param query Query sequence [in]
/// @param query_info Concatenated query information [in]
/// @param lookup_wrap Wrapper for the lookup table with pattern information [in]
/// @param matrix Scoring matrix (not used)
/// @param word_params Initial word parameters (not used)
/// @param ewp Word extension structure (not used)
/// @param offset_pairs Allocated array of offset pairs for storing subject
///                     pattern hits in  [in] [out]
/// @param max_hits Maximal number of hits allowed in the offset_pairs
///                 array. Not used - array is always allocated to fit all
///                 pattern hits.
/// @param init_hitlist Structure for saving initial hits. [in]
/// @param ungapped_stats Structure for saving hit counts [in] [out]
/// @return always zero
pub unsafe extern "C-unwind" fn phi_blast_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    _query_info: *mut BlastQueryInfo,
    lookup_wrap: *mut LookupTableWrap,
    _matrix: *mut *mut i32,
    _word_params: *const BlastInitialWordParameters,
    _ewp: *mut Blast_ExtendWord,
    offset_pairs: *mut BlastOffsetPair,
    max_hits: i32,
    init_hitlist: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut hits: i32 = 0;
    let mut totalhits: i32 = 0;
    let mut first_offset: i32 = 0;
    let last_offset: i32 = (*subject).length;

    while first_offset < last_offset {
        let mut hit_index: i32;
        /* scan the subject sequence for hits */
        hits = phi_blast_scan_subject(
            lookup_wrap,
            query,
            subject,
            &raw mut first_offset,
            offset_pairs,
            max_hits,
        );

        totalhits += hits;

        /* Save all database pattern hits. */
        hit_index = 0;
        while hit_index < hits {
            s_phi_save_initial_hit(init_hitlist, offset_pairs.offset(hit_index as isize));
            hit_index += 1;
        } /* End loop over hits. */
    } /* end while */

    blast_ungapped_stats_update(ungapped_stats, totalhits, 0, 0);
    0
}
