//! Port of `include/algo/blast/core/aa_ungapped.h` and `src/algo/blast/core/aa_ungapped.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use crate::algo::blast::core::c_array::{array_ptr, ptr_mut};
use crate::algo::blast::core::blast_aalookup::{BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable, RPSBucket};
use crate::algo::blast::core::blast_aascan::{TAaScanSubjectFunction, blast_rps_scan_subject};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, NUM_FRAMES};
use crate::algo::blast::core::blast_diagnostics::{BlastUngappedStats, blast_ungapped_stats_update};
use crate::algo::blast::core::blast_extend::{BLAST_DiagTable, BlastInitHitList, Blast_ExtendWord, DiagStruct, blast_extend_word_exit, blast_init_hit_list_sort_by_score, blast_save_init_hsp};
use crate::algo::blast::core::blast_options::eAaLookupTable;
use crate::algo::blast::core::blast_parameters::{BlastInitialWordParameters, BlastUngappedCutoffs};
use crate::algo::blast::core::blast_program::eBlastTypeRpsTblastn;
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, b_search_context_info};
use crate::algo::blast::core::blast_util::blast_frame_to_context;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, TRUE};

/// Scan a subject sequence for word hits (blastp)
///
/// @param subject the subject sequence [in]
/// @param query the query sequence [in]
/// @param query_info concatenated query information [in]
/// @param lookup the lookup table [in]
/// @param matrix the substitution matrix [in]
/// @param word_params word parameters, needed for cutoff and dropoff [in]
/// @param ewp extend parameters, needed for diagonal tracking [in]
/// @param offset_pairs Array for storing query and subject offsets. [in]
/// @param offset_array_size the number of elements in each offset array [in]
/// @param init_hitlist hsps resulting from the ungapped extension [out]
/// @param ungapped_stats Various hit counts. Not filled if NULL [out]
pub unsafe extern "C-unwind" fn blast_aa_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    lut_wrap: *mut LookupTableWrap,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    ewp: *mut Blast_ExtendWord,
    offset_pairs: *mut BlastOffsetPair,
    offset_array_size: i32,
    init_hitlist: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut status: i16 = 0;

    if (&(*ewp).diag_table).as_ref().unwrap().multiple_hits != 0 {
        status = s_blast_aa_word_finder_two_hit(
            subject,
            query,
            lut_wrap,
            ewp,
            matrix,
            word_params,
            query_info,
            offset_pairs,
            offset_array_size,
            init_hitlist,
            ungapped_stats,
        );
    } else {
        status = s_blast_aa_word_finder_one_hit(
            subject,
            query,
            lut_wrap,
            ewp,
            matrix,
            word_params,
            query_info,
            offset_pairs,
            offset_array_size,
            init_hitlist,
            ungapped_stats,
        );
    }

    blast_init_hit_list_sort_by_score(init_hitlist);
    status
}

/// Scan a subject sequence for word hits (rpsblast and rpstblastn)
///
/// @param subject the subject sequence [in]
/// @param query the query sequence [in]
/// @param query_info concatenated query information [in]
/// @param lookup the lookup table [in]
/// @param matrix the substitution matrix [in]
/// @param word_params word parameters, needed for cutoff and dropoff [in]
/// @param ewp extend parameters, needed for diagonal tracking [in]
/// @param offset_pairs Array for storing query and subject offsets. [in]
/// @param offset_array_size the number of elements in each offset array [in]
/// @param init_hitlist hsps resulting from the ungapped extension [out]
/// @param ungapped_stats Various hit counts. Not filled if NULL [out]
pub unsafe extern "C-unwind" fn blast_rps_word_finder(
    subject: *mut BLAST_SequenceBlk,
    query: *mut BLAST_SequenceBlk,
    _query_info: *mut BlastQueryInfo,
    lut_wrap: *mut LookupTableWrap,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    ewp: *mut Blast_ExtendWord,
    _offset_pairs: *mut BlastOffsetPair,
    _offset_array_size: i32,
    init_hitlist: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut status: i16 = 0;
    let cutoffs: *const BlastUngappedCutoffs;
    let mut context: i32 = (*subject).oid;

    /* for rpsblast, query contains the concatenated database
    and subject contains one query sequence (or one frame
    of a translated nucleotide sequence). This means the cutoff
    and X-drop value is the same for all hits */
    if (*subject).frame != 0 {
        context =
            (*subject).oid * NUM_FRAMES + blast_frame_to_context((*subject).frame, eBlastTypeRpsTblastn);
    }
    cutoffs = (*word_params).cutoffs.as_ptr().offset(context as isize);

    if (&(*ewp).diag_table).as_ref().unwrap().multiple_hits != 0 {
        status = s_blast_rps_word_finder_two_hit(
            subject,
            query,
            lut_wrap,
            ewp,
            matrix,
            (*cutoffs).cutoff_score,
            (*cutoffs).x_dropoff,
            init_hitlist,
            ungapped_stats,
        );
    } else {
        status = s_blast_rps_word_finder_one_hit(
            subject,
            query,
            lut_wrap,
            ewp,
            matrix,
            (*cutoffs).cutoff_score,
            (*cutoffs).x_dropoff,
            init_hitlist,
            ungapped_stats,
        );
    }

    blast_init_hit_list_sort_by_score(init_hitlist);
    status
}

pub unsafe extern "C-unwind" fn s_blast_rps_word_finder_two_hit(
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    lookup_wrap: *const LookupTableWrap,
    ewp: *mut Blast_ExtendWord,
    matrix: *mut *mut i32,
    cutoff: i32,
    dropoff: i32,
    ungapped_hsps: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let lookup: *mut BlastRPSLookupTable;
    let wordsize: i32;
    let mut i: i32;
    let mut j: i32;
    let mut hits: i32 = 0;
    let mut totalhits: i32 = 0;
    let mut first_offset: i32 = 0;
    let last_offset: i32;
    let mut score: i32;
    let mut hsp_q: i32 = 0;
    let mut hsp_s: i32 = 0;
    let mut hsp_len: i32 = 0;
    let window: i32;
    let mut last_hit: i32;
    let mut s_last_off: i32 = 0;
    let mut diff: i32;
    let diag_offset: i32;
    let mut diag_coord: i32;
    let diag_mask: i32;
    let diag_array: *mut DiagStruct;
    let mut right_extend: Boolean = 0;
    let mut hits_extended: i32 = 0;
    let diag: *mut BLAST_DiagTable = ptr_mut(&mut (*ewp).diag_table);

    debug_assert!(!diag.is_null());

    diag_offset = (*diag).offset;
    diag_array = (*diag).levels();

    debug_assert!(!diag_array.is_null());

    diag_mask = (*diag).diag_mask;
    window = (*diag).window;

    lookup = (*lookup_wrap).lut.cast();
    wordsize = (*lookup).wordsize;
    last_offset = (*subject).length - wordsize;

    while first_offset <= last_offset {
        /* scan the subject sequence for hits */
        hits = blast_rps_scan_subject(lookup_wrap, subject, &raw mut first_offset);

        totalhits += hits;
        /* for each region of the concatenated database */
        i = 0;
        while i < (*lookup).num_buckets {
            let curr_bucket: *mut RPSBucket = array_ptr(&(*lookup).bucket_array).offset(i as isize);
            let offset_pairs: *mut BlastOffsetPair = (*curr_bucket).offset_pairs.raw();
            hits = (*curr_bucket).num_filled;

            /* handle each hit in the neighborhood. Because the neighborhood
            is small and there should be many hits there, proceeding one
            bucket at a time provides maximum reuse of data structures. A
            side benefit is that ungapped extensions also cluster together
            in the concatenated database, reusing PSSM data as well. */
            j = 0;
            while j < hits {
                let query_offset: u32 = (*offset_pairs.offset(j as isize)).qs_offsets.q_off;
                let subject_offset: u32 = (*offset_pairs.offset(j as isize)).qs_offsets.s_off;

                /* calculate the diagonal associated with this query-subject
                pair */
                diag_coord = (query_offset.wrapping_sub(subject_offset) & diag_mask as u32) as i32;

                /* If the reset bit is set, an extension just happened. */
                if (*diag_array.offset(diag_coord as isize)).flag() != 0 {
                    /* If we've already extended past this hit, skip it. */
                    if ((subject_offset + diag_offset as u32) as i32)
                        < (*diag_array.offset(diag_coord as isize)).last_hit()
                    {
                        j += 1;
                        continue;
                    } else {
                        /* Otherwise, start a new hit. */
                        (*diag_array.offset(diag_coord as isize))
                            .set_last_hit((subject_offset + diag_offset as u32) as i32);
                        (*diag_array.offset(diag_coord as isize)).set_flag(0);
                    }
                } else {
                    /* If the reset bit is cleared, try to start an extension. */
                    /* find the distance to the last hit on this diagonal */
                    last_hit = (*diag_array.offset(diag_coord as isize)).last_hit() - diag_offset;
                    diff = (subject_offset.wrapping_sub(last_hit as u32)) as i32;

                    if diff >= window {
                        /* We are beyond the window for this diagonal; start
                        a new hit */
                        (*diag_array.offset(diag_coord as isize))
                            .set_last_hit((subject_offset + diag_offset as u32) as i32);
                        j += 1;
                        continue;
                    }

                    /* If the difference is less than the wordsize (i.e.
                    last hit and this hit overlap), give up */
                    if diff < wordsize {
                        j += 1;
                        continue;
                    }

                    /* Extend this pair of hits. The extension to the left
                    must reach the end of the first word in order for
                    extension to the right to proceed. */
                    score = s_blast_aa_extend_two_hit(
                        matrix,
                        subject,
                        query,
                        last_hit + wordsize,
                        subject_offset as i32,
                        query_offset as i32,
                        dropoff,
                        &raw mut hsp_q,
                        &raw mut hsp_s,
                        &raw mut hsp_len,
                        TRUE,
                        wordsize,
                        &raw mut right_extend,
                        &raw mut s_last_off,
                    );

                    hits_extended += 1;

                    /* if the hsp meets the score threshold, report it */
                    if score >= cutoff {
                        blast_save_init_hsp(
                            &mut *ungapped_hsps,
                            hsp_q,
                            hsp_s,
                            query_offset as i32,
                            subject_offset as i32,
                            hsp_len,
                            score,
                        );
                    }

                    /* If an extension to the right happened, reset the last
                    hit so that future hits to this diagonal must start
                    over. */
                    if right_extend != 0 {
                        (*diag_array.offset(diag_coord as isize)).set_flag(1);
                        (*diag_array.offset(diag_coord as isize))
                            .set_last_hit(s_last_off - (wordsize - 1) + diag_offset);
                    } else {
                        /* Otherwise, make the present hit into the previous hit
                        for this diagonal */
                        (*diag_array.offset(diag_coord as isize))
                            .set_last_hit((subject_offset + diag_offset as u32) as i32);
                    }
                } /* end else */
                j += 1;
            } /* end for - done with this batch of hits */
            i += 1;
        }
        /* end for - done with this bucket, call
        scansubject again */
    }
    /* end while - done with the entire sequence.
     */

    /* increment the offset in the diagonal array */
    blast_extend_word_exit(ewp, (*subject).length);

    blast_ungapped_stats_update(ungapped_stats, totalhits, hits_extended, (*ungapped_hsps).total);
    0
}

pub unsafe extern "C-unwind" fn s_blast_aa_word_finder_two_hit(
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    lookup_wrap: *const LookupTableWrap,
    ewp: *mut Blast_ExtendWord,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    query_info: *mut BlastQueryInfo,
    offset_pairs: *mut BlastOffsetPair,
    array_size: i32,
    ungapped_hsps: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut use_pssm: Boolean = FALSE;
    let wordsize: i32;
    let mut i: i32;
    let mut hits: i32 = 0;
    let mut totalhits: i32 = 0;
    let mut score: i32;
    let mut hsp_q: i32 = 0;
    let mut hsp_s: i32 = 0;
    let mut hsp_len: i32 = 0;
    let window: i32;
    let mut last_hit: i32;
    let mut s_last_off: i32 = 0;
    let mut diff: i32;
    let diag_offset: i32;
    let mut diag_coord: i32;
    let diag_mask: i32;
    let diag_array: *mut DiagStruct;
    let mut right_extend: Boolean = 0;
    let mut hits_extended: i32 = 0;
    let mut curr_context: i32;
    let mut cutoffs: *const BlastUngappedCutoffs;
    let diag: *mut BLAST_DiagTable = ptr_mut(&mut (*ewp).diag_table);
    let scansub: TAaScanSubjectFunction;
    let mut scan_range: [i32; 3] = [0; 3];

    debug_assert!(!diag.is_null());

    diag_offset = (*diag).offset;
    diag_array = (*diag).levels();

    debug_assert!(!diag_array.is_null());

    diag_mask = (*diag).diag_mask;
    window = (*diag).window;

    if (*lookup_wrap).lut_type == eAaLookupTable {
        let lookup: *mut BlastAaLookupTable = (*lookup_wrap).lut.cast();
        scansub = core::mem::transmute::<*mut c_void, TAaScanSubjectFunction>((*lookup).scansub_callback);
        wordsize = (*lookup).word_length;
        use_pssm = (*lookup).use_pssm;
    } else {
        let lookup: *mut BlastCompressedAaLookupTable = (*lookup_wrap).lut.cast();
        scansub = core::mem::transmute::<*mut c_void, TAaScanSubjectFunction>((*lookup).scansub_callback);
        wordsize = (*lookup).word_length;
    }

    scan_range[0] = 0;
    scan_range[1] = (*(*subject).seq_ranges.add(0)).left;
    scan_range[2] = (*(*subject).seq_ranges.add(0)).right - wordsize;

    if scan_range[2] < scan_range[1] {
        scan_range[2] = scan_range[1];
    }

    while scan_range[1] <= scan_range[2] {
        /* scan the subject sequence for hits */
        hits = (scansub.unwrap_unchecked())(
            lookup_wrap,
            subject,
            offset_pairs,
            array_size,
            scan_range.as_mut_ptr(),
        );

        totalhits += hits;
        /* for each hit, */
        i = 0;
        while i < hits {
            let query_offset: u32 = (*offset_pairs.offset(i as isize)).qs_offsets.q_off;
            let subject_offset: u32 = (*offset_pairs.offset(i as isize)).qs_offsets.s_off;

            /* calculate the diagonal associated with this query-subject pair
             */
            diag_coord = (query_offset.wrapping_sub(subject_offset) & diag_mask as u32) as i32;

            /* If the reset bit is set, an extension just happened. */
            if (*diag_array.offset(diag_coord as isize)).flag() != 0 {
                /* If we've already extended past this hit, skip it. */
                if ((subject_offset + diag_offset as u32) as i32)
                    < (*diag_array.offset(diag_coord as isize)).last_hit()
                {
                    i += 1;
                    continue;
                } else {
                    /* Otherwise, start a new hit. */
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit((subject_offset + diag_offset as u32) as i32);
                    (*diag_array.offset(diag_coord as isize)).set_flag(0);
                }
            } else {
                /* If the reset bit is cleared, try to start an extension. */
                /* find the distance to the last hit on this diagonal */
                last_hit = (*diag_array.offset(diag_coord as isize)).last_hit() - diag_offset;
                diff = (subject_offset.wrapping_sub(last_hit as u32)) as i32;

                if diff >= window {
                    /* We are beyond the window for this diagonal; start a
                    new hit */
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit((subject_offset + diag_offset as u32) as i32);
                    i += 1;
                    continue;
                }

                /* If the difference is less than the wordsize (i.e. last
                hit and this hit overlap), give up */
                if diff < wordsize {
                    i += 1;
                    continue;
                }

                /* Extend this pair of hits. The extension to the left must
                reach the end of the first word in order for extension to
                the right to proceed.

                To use the cutoff and X-drop values appropriate for this
                extension, the query context must first be found */
                curr_context = b_search_context_info(query_offset as i32, &*query_info);

                /* Check if the last hit hits current query. Because last_hit
                is never reset, it may contain a hit to the previous
                concatenated query */
                if (query_offset - diff as u32)
                    // b_search_context_info() gives one of the contexts; a check for each hit would cost time
                    < (*(*query_info).contexts_ptr().offset(curr_context as isize)).query_offset as u32
                {
                    /* there was no last hit for this diagnol; start a new hit */
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit((subject_offset + diag_offset as u32) as i32);
                    i += 1;
                    continue;
                }

                cutoffs = (*word_params).cutoffs.as_ptr().offset(curr_context as isize);
                score = s_blast_aa_extend_two_hit(
                    matrix,
                    subject,
                    query,
                    last_hit + wordsize,
                    subject_offset as i32,
                    query_offset as i32,
                    (*cutoffs).x_dropoff,
                    &raw mut hsp_q,
                    &raw mut hsp_s,
                    &raw mut hsp_len,
                    use_pssm,
                    wordsize,
                    &raw mut right_extend,
                    &raw mut s_last_off,
                );

                hits_extended += 1;

                /* if the hsp meets the score threshold, report it */
                if score >= (*cutoffs).cutoff_score {
                    blast_save_init_hsp(
                        &mut *ungapped_hsps,
                        hsp_q,
                        hsp_s,
                        query_offset as i32,
                        subject_offset as i32,
                        hsp_len,
                        score,
                    );
                }

                /* If an extension to the right happened, reset the last hit
                so that future hits to this diagonal must start over. */
                if right_extend != 0 {
                    (*diag_array.offset(diag_coord as isize)).set_flag(1);
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit(s_last_off - (wordsize - 1) + diag_offset);
                } else {
                    /* Otherwise, make the present hit into the previous hit for
                    this diagonal */
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit((subject_offset + diag_offset as u32) as i32);
                }
            } /* end else */
            i += 1;
        }
        /* end for - done with this batch of hits,
        call scansubject again. */
    }
    /* end while - done with the entire sequence.
     */

    /* increment the offset in the diagonal array */
    blast_extend_word_exit(ewp, (*subject).length);

    blast_ungapped_stats_update(ungapped_stats, totalhits, hits_extended, (*ungapped_hsps).total);
    0
}

pub unsafe extern "C-unwind" fn s_blast_rps_word_finder_one_hit(
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    lookup_wrap: *const LookupTableWrap,
    ewp: *mut Blast_ExtendWord,
    matrix: *mut *mut i32,
    cutoff: i32,
    dropoff: i32,
    ungapped_hsps: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut lookup: *mut BlastRPSLookupTable = null_mut();
    let wordsize: i32;
    let mut hits: i32 = 0;
    let mut totalhits: i32 = 0;
    let mut first_offset: i32 = 0;
    let last_offset: i32;
    let mut hsp_q: i32 = 0;
    let mut hsp_s: i32 = 0;
    let mut hsp_len: i32 = 0;
    let mut s_last_off: i32 = 0;
    let mut i: i32;
    let mut j: i32;
    let mut score: i32;
    let diag_offset: i32;
    let mut diag_coord: i32;
    let diag_mask: i32;
    let mut diff: i32;
    let diag_array: *mut DiagStruct;
    let mut hits_extended: i32 = 0;
    let diag: *mut BLAST_DiagTable = ptr_mut(&mut (*ewp).diag_table);

    debug_assert!(!diag.is_null());

    diag_offset = (*diag).offset;
    diag_array = (*diag).levels();
    debug_assert!(!diag_array.is_null());

    diag_mask = (*diag).diag_mask;

    lookup = (*lookup_wrap).lut.cast();
    wordsize = (*lookup).wordsize;
    last_offset = (*subject).length - wordsize;

    while first_offset <= last_offset {
        /* scan the subject sequence for hits */
        hits = blast_rps_scan_subject(lookup_wrap, subject, &raw mut first_offset);

        totalhits += hits;
        i = 0;
        while i < (*lookup).num_buckets {
            let curr_bucket: *mut RPSBucket = array_ptr(&(*lookup).bucket_array).offset(i as isize);
            let offset_pairs: *mut BlastOffsetPair = (*curr_bucket).offset_pairs.raw();
            hits = (*curr_bucket).num_filled;

            /* handle each hit in the neighborhood. Because the neighborhood
            is small and there should be many hits there, proceeding one
            bucket at a time provides maximum reuse of data structures. A
            side benefit is that ungapped extensions also cluster together
            in the concatenated database, reusing PSSM data as well. */
            j = 0;
            while j < hits {
                let query_offset: u32 = (*offset_pairs.offset(j as isize)).qs_offsets.q_off;
                let subject_offset: u32 = (*offset_pairs.offset(j as isize)).qs_offsets.s_off;
                diag_coord = (subject_offset.wrapping_sub(query_offset) & diag_mask as u32) as i32;
                diff = (subject_offset.wrapping_sub(((*diag_array.offset(diag_coord as isize)).last_hit() - diag_offset) as u32))
                    as i32;

                /* do an extension, but only if we have not already extended
                this far */
                if diff >= 0 {
                    hits_extended += 1;
                    score = s_blast_aa_extend_one_hit(
                        matrix,
                        subject,
                        query,
                        subject_offset as i32,
                        query_offset as i32,
                        dropoff,
                        &raw mut hsp_q,
                        &raw mut hsp_s,
                        &raw mut hsp_len,
                        wordsize,
                        TRUE,
                        &raw mut s_last_off,
                    );

                    /* if the hsp meets the score threshold, report it */
                    if score >= cutoff {
                        blast_save_init_hsp(
                            &mut *ungapped_hsps,
                            hsp_q,
                            hsp_s,
                            query_offset as i32,
                            subject_offset as i32,
                            hsp_len,
                            score,
                        );
                    }
                    (*diag_array.offset(diag_coord as isize))
                        .set_last_hit(s_last_off - (wordsize - 1) + diag_offset);
                }
                j += 1;
            } /* end for (one bucket) */
            i += 1;
        } /* end for (all buckets) */
    } /* end while */

    /* increment the offset in the diagonal array (no windows used) */
    blast_extend_word_exit(ewp, (*subject).length);

    blast_ungapped_stats_update(ungapped_stats, totalhits, hits_extended, (*ungapped_hsps).total);
    0
}

pub unsafe extern "C-unwind" fn s_blast_aa_word_finder_one_hit(
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    lookup_wrap: *const LookupTableWrap,
    ewp: *mut Blast_ExtendWord,
    matrix: *mut *mut i32,
    word_params: *const BlastInitialWordParameters,
    query_info: *mut BlastQueryInfo,
    offset_pairs: *mut BlastOffsetPair,
    array_size: i32,
    ungapped_hsps: *mut BlastInitHitList,
    ungapped_stats: *mut BlastUngappedStats,
) -> i16 {
    let mut use_pssm: Boolean = FALSE;
    let wordsize: i32;
    let mut hits: i32 = 0;
    let mut totalhits: i32 = 0;
    let mut hsp_q: i32 = 0;
    let mut hsp_s: i32 = 0;
    let mut hsp_len: i32 = 0;
    let mut s_last_off: i32 = 0;
    let mut i: i32;
    let mut score: i32;
    let diag_offset: i32;
    let mut diag_coord: i32;
    let diag_mask: i32;
    let mut diff: i32;
    let diag_array: *mut DiagStruct;
    let mut hits_extended: i32 = 0;
    let diag: *mut BLAST_DiagTable = ptr_mut(&mut (*ewp).diag_table);
    let scansub: TAaScanSubjectFunction;
    let mut scan_range: [i32; 3] = [0; 3];

    debug_assert!(!diag.is_null());

    diag_offset = (*diag).offset;
    diag_array = (*diag).levels();
    debug_assert!(!diag_array.is_null());

    diag_mask = (*diag).diag_mask;

    if (*lookup_wrap).lut_type == eAaLookupTable {
        let lookup: *mut BlastAaLookupTable = (*lookup_wrap).lut.cast();
        scansub = core::mem::transmute::<*mut c_void, TAaScanSubjectFunction>((*lookup).scansub_callback);
        wordsize = (*lookup).word_length;
        use_pssm = (*lookup).use_pssm;
    } else {
        let lookup: *mut BlastCompressedAaLookupTable = (*lookup_wrap).lut.cast();
        scansub = core::mem::transmute::<*mut c_void, TAaScanSubjectFunction>((*lookup).scansub_callback);
        wordsize = (*lookup).word_length;
    }

    scan_range[0] = 0;
    scan_range[1] = (*(*subject).seq_ranges.add(0)).left;
    scan_range[2] = (*(*subject).seq_ranges.add(0)).right - wordsize;

    while scan_range[1] <= scan_range[2] {
        /* scan the subject sequence for hits */
        hits = (scansub.unwrap_unchecked())(
            lookup_wrap,
            subject,
            offset_pairs,
            array_size,
            scan_range.as_mut_ptr(),
        );

        totalhits += hits;
        /* for each hit, */
        i = 0;
        while i < hits {
            let query_offset: u32 = (*offset_pairs.offset(i as isize)).qs_offsets.q_off;
            let subject_offset: u32 = (*offset_pairs.offset(i as isize)).qs_offsets.s_off;
            diag_coord = (subject_offset.wrapping_sub(query_offset) & diag_mask as u32) as i32;
            diff = (subject_offset.wrapping_sub(((*diag_array.offset(diag_coord as isize)).last_hit() - diag_offset) as u32))
                as i32;

            /* do an extension, but only if we have not already extended this
            far */
            if diff >= 0 {
                let curr_context: i32 = b_search_context_info(query_offset as i32, &*query_info);
                let cutoffs: *const BlastUngappedCutoffs = (*word_params).cutoffs.as_ptr().offset(curr_context as isize);
                score = s_blast_aa_extend_one_hit(
                    matrix,
                    subject,
                    query,
                    subject_offset as i32,
                    query_offset as i32,
                    (*cutoffs).x_dropoff,
                    &raw mut hsp_q,
                    &raw mut hsp_s,
                    &raw mut hsp_len,
                    wordsize,
                    use_pssm,
                    &raw mut s_last_off,
                );

                /* if the hsp meets the score threshold, report it */
                if score >= (*cutoffs).cutoff_score {
                    blast_save_init_hsp(
                        &mut *ungapped_hsps,
                        hsp_q,
                        hsp_s,
                        query_offset as i32,
                        subject_offset as i32,
                        hsp_len,
                        score,
                    );
                }
                (*diag_array.offset(diag_coord as isize))
                    .set_last_hit(s_last_off - (wordsize - 1) + diag_offset);
                hits_extended += 1;
            }
            i += 1;
        } /* end for */
    } /* end while */

    /* increment the offset in the diagonal array (no windows used) */
    blast_extend_word_exit(ewp, (*subject).length);

    blast_ungapped_stats_update(ungapped_stats, totalhits, hits_extended, (*ungapped_hsps).total);
    0
}

/// Beginning at s_off and q_off in the subject and query, respectively,
/// extend to the right until the cumulative score becomes negative or
/// drops by at least 'dropoff', or the end of at least one sequence
/// is reached.
///
/// @param matrix the substitution matrix [in]
/// @param subject subject sequence [in]
/// @param query query sequence [in]
/// @param s_off subject offset [in]
/// @param q_off query offset [in]
/// @param dropoff the X dropoff parameter [in]
/// @param length the length of the computed extension [out]
/// @param maxscore the score derived from a previous left extension [in]
/// @param s_last_off the rightmost subject offset examined [out]
/// @return The score of the extension
pub unsafe extern "C-unwind" fn s_blast_aa_extend_right(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    length: *mut i32,
    mut maxscore: i32,
    s_last_off: *mut i32,
) -> i32 {
    let mut i: i32;
    let n: i32;
    let mut best_i: i32 = -1;
    let mut score: i32 = maxscore;

    let s: *mut u8;
    let q: *mut u8;
    n = MIN((*subject).length - s_off, (*query).length - q_off);

    s = (*subject).sequence.offset(s_off as isize);
    q = (*query).sequence.offset(q_off as isize);

    i = 0;
    while i < n {
        score += *(*matrix.add(*q.offset(i as isize) as usize)).add(*s.offset(i as isize) as usize);

        if score > maxscore {
            maxscore = score;
            best_i = i;
        }

        /* The comparison below is really >= and is different than the old
        code (e.g., blast.c:BlastWordExtend_prelim). In the old code the
        loop continued as long as sum > X (X being negative).  The loop
        control here is different and we *break out* when the if statement
        below is true. */
        if score <= 0 || maxscore - score >= dropoff {
            break;
        }
        i += 1;
    }

    *length = best_i + 1;
    *s_last_off = s_off + i;
    maxscore
}

/// Beginning at s_off and q_off in the subject and query, respectively,
/// extend to the left until the cumulative score drops by at least
/// 'dropoff', or the end of at least one sequence is reached.
///
/// @param matrix the substitution matrix [in]
/// @param subject subject sequence [in]
/// @param query query sequence [in]
/// @param s_off subject offset [in]
/// @param q_off query offset [in]
/// @param dropoff the X dropoff parameter [in]
/// @param length the length of the computed extension [out]
/// @param maxscore the best running score from a previous extension;
///                 the running score of the current extension must exceed
///                 this value if the extension is to be of nonzero size [in]
/// @return The score of the extension
pub unsafe extern "C-unwind" fn s_blast_aa_extend_left(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    length: *mut i32,
    mut maxscore: i32,
) -> i32 {
    let mut i: i32;
    let n: i32;
    let mut best_i: i32;
    let mut score: i32 = maxscore;

    let s: *mut u8;
    let q: *mut u8;

    n = MIN(s_off, q_off);
    best_i = n + 1;

    s = (*subject).sequence.offset(s_off as isize).offset(-(n as isize));
    q = (*query).sequence.offset(q_off as isize).offset(-(n as isize));

    i = n;
    while i >= 0 {
        score += *(*matrix.add(*q.offset(i as isize) as usize)).add(*s.offset(i as isize) as usize);

        if score > maxscore {
            maxscore = score;
            best_i = i;
        }
        /* The comparison below is really >= and is different than the old
        code (e.g., blast.c:BlastWordExtend_prelim). In the old code the
        loop continued as long as sum > X (X being negative).  The loop
        control here is different and we *break out* when the if statement
        below is true. */
        if maxscore - score >= dropoff {
            break;
        }
        i -= 1;
    }

    *length = n - best_i + 1;
    maxscore
}

/// Identical to BlastAaExtendRight, except the score matrix
/// is position-specific
///
/// @param matrix the substitution matrix representing query sequence [in]
/// @param subject subject sequence [in]
/// @param query_size number of rows in the scoring matrix [in]
/// @param s_off subject offset [in]
/// @param q_off query offset [in]
/// @param dropoff the X dropoff parameter [in]
/// @param length the length of the extension [out]
/// @param maxscore the score derived from a previous left extension [in]
/// @param s_last_off the rightmost subject offset examined [out]
/// @return The score of the extension
pub unsafe extern "C-unwind" fn s_blast_pssm_extend_right(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    query_size: i32,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    length: *mut i32,
    mut maxscore: i32,
    s_last_off: *mut i32,
) -> i32 {
    let mut i: i32;
    let n: i32;
    let mut best_i: i32 = -1;
    let mut score: i32 = maxscore;
    let s: *mut u8;

    n = MIN((*subject).length - s_off, query_size - q_off);
    s = (*subject).sequence.offset(s_off as isize);

    i = 0;
    while i < n {
        score += *(*matrix.offset((q_off + i) as isize)).add(*s.offset(i as isize) as usize);

        if score > maxscore {
            maxscore = score;
            best_i = i;
        }

        /* The comparison below is really >= and is different than the old
        code (e.g., blast.c:BlastWordExtend_prelim). In the old code the
        loop continued as long as sum > X (X being negative).  The loop
        control here is different and we *break out* when the if statement
        below is true. */
        if score <= 0 || maxscore - score >= dropoff {
            break;
        }
        i += 1;
    }

    *length = best_i + 1;
    *s_last_off = s_off + i;
    maxscore
}

/// Identical to BlastAaExtendLeft, except the query is
/// represented by a position-specific score matrix.
///
/// @param matrix the substitution matrix representing the query [in]
/// @param subject subject sequence [in]
/// @param s_off subject offset [in]
/// @param q_off query offset [in]
/// @param dropoff the X dropoff parameter [in]
/// @param length the length of the extension [out]
/// @param maxscore the score so far (probably from initial word hit) [in]
/// @return The score of the extension
pub unsafe extern "C-unwind" fn s_blast_pssm_extend_left(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    length: *mut i32,
    mut maxscore: i32,
) -> i32 {
    let mut i: i32;
    let n: i32;
    let mut best_i: i32;
    let mut score: i32 = maxscore;
    let s: *mut u8;

    n = MIN(s_off, q_off);
    best_i = n + 1;
    s = (*subject).sequence.offset(s_off as isize).offset(-(n as isize));

    i = n;
    while i >= 0 {
        score += *(*matrix.offset((q_off - n + i) as isize)).add(*s.offset(i as isize) as usize);

        if score > maxscore {
            maxscore = score;
            best_i = i;
        }
        /* The comparison below is really >= and is different than the old
        code (e.g., blast.c:BlastWordExtend_prelim). In the old code the
        loop continued as long as sum > X (X being negative).  The loop
        control here is different and we *break out* when the if statement
        below is true. */
        if maxscore - score >= dropoff {
            break;
        }
        i -= 1;
    }

    *length = n - best_i + 1;
    maxscore
}

pub unsafe extern "C-unwind" fn s_blast_aa_extend_one_hit(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    hsp_q: *mut i32,
    hsp_s: *mut i32,
    hsp_len: *mut i32,
    word_size: i32,
    use_pssm: Boolean,
    s_last_off: *mut i32,
) -> i32 {
    let mut score: i32 = 0;
    let left_score: i32;
    let total_score: i32;
    let mut sum: i32 = 0;
    let mut left_disp: i32 = 0;
    let mut right_disp: i32 = 0;
    let mut q_left_off: i32 = q_off;
    let mut q_right_off: i32 = q_off + word_size;
    let mut q_best_left_off: i32 = q_off;
    let s_left_off: i32;
    let s_right_off: i32;
    let mut init_hit_width: i32 = 0;
    let mut i: i32; /* loop variable. */
    let q: *mut u8 = (*query).sequence;
    let s: *mut u8 = (*subject).sequence;

    i = 0;
    while i < word_size {
        if use_pssm != 0 {
            sum += *(*matrix.offset((q_off + i) as isize)).add(*s.offset((s_off + i) as isize) as usize);
        } else {
            sum += *(*matrix.add(*q.offset((q_off + i) as isize) as usize))
                .add(*s.offset((s_off + i) as isize) as usize);
        }

        if sum > score {
            score = sum;
            q_best_left_off = q_left_off;
            q_right_off = q_off + i;
        } else if sum <= 0 {
            sum = 0;
            q_left_off = q_off + i + 1;
        }
        i += 1;
    }

    init_hit_width = q_right_off - q_left_off + 1;

    q_left_off = q_best_left_off;

    s_left_off = q_left_off + (s_off - q_off);
    s_right_off = q_right_off + (s_off - q_off);

    if use_pssm != 0 {
        left_score = s_blast_pssm_extend_left(
            matrix,
            subject,
            s_left_off - 1,
            q_left_off - 1,
            dropoff,
            &raw mut left_disp,
            score,
        );

        total_score = s_blast_pssm_extend_right(
            matrix,
            subject,
            (*query).length,
            s_right_off + 1,
            q_right_off + 1,
            dropoff,
            &raw mut right_disp,
            left_score,
            s_last_off,
        );
    } else {
        left_score = s_blast_aa_extend_left(
            matrix,
            subject,
            query,
            s_left_off - 1,
            q_left_off - 1,
            dropoff,
            &raw mut left_disp,
            score,
        );

        total_score = s_blast_aa_extend_right(
            matrix,
            subject,
            query,
            s_right_off + 1,
            q_right_off + 1,
            dropoff,
            &raw mut right_disp,
            left_score,
            s_last_off,
        );
    }

    *hsp_q = q_left_off - left_disp;
    *hsp_s = s_left_off - left_disp;
    *hsp_len = left_disp + right_disp + init_hit_width;

    total_score
}

pub unsafe extern "C-unwind" fn s_blast_aa_extend_two_hit(
    matrix: *mut *mut i32,
    subject: *const BLAST_SequenceBlk,
    query: *const BLAST_SequenceBlk,
    s_left_off: i32,
    mut s_right_off: i32,
    mut q_right_off: i32,
    dropoff: i32,
    hsp_q: *mut i32,
    hsp_s: *mut i32,
    hsp_len: *mut i32,
    use_pssm: Boolean,
    word_size: i32,
    right_extend: *mut Boolean,
    s_last_off: *mut i32,
) -> i32 {
    let mut left_d: i32 = 0;
    let mut right_d: i32 = 0; /* left and right displacements */
    let mut left_score: i32 = 0;
    let mut right_score: i32 = 0; /* left and right scores */
    let mut i: i32;
    let mut score: i32 = 0;
    let s: *mut u8 = (*subject).sequence;
    let q: *mut u8 = (*query).sequence;

    /* find one beyond the position (up to word_size-1 letters to the right)
    that gives the largest starting score */
    /* Use "one beyond" to make the numbering consistent with how it's done
    for BlastAaExtendOneHit and the "Extend" functions called here. */
    i = 0;
    while i < word_size {
        if use_pssm != 0 {
            score += *(*matrix.offset((q_right_off + i) as isize))
                .add(*s.offset((s_right_off + i) as isize) as usize);
        } else {
            score += *(*matrix.add(*q.offset((q_right_off + i) as isize) as usize))
                .add(*s.offset((s_right_off + i) as isize) as usize);
        }

        if score > left_score {
            left_score = score;
            /* Position is one beyond the end of the
            word. */
            right_d = i + 1;
        }
        i += 1;
    }
    q_right_off += right_d;
    s_right_off += right_d;

    right_d = 0;
    *right_extend = FALSE;
    *s_last_off = s_right_off;

    /* first, try to extend left, from the second hit to the first hit. */
    if use_pssm != 0 {
        left_score = s_blast_pssm_extend_left(
            matrix,
            subject,
            s_right_off - 1,
            q_right_off - 1,
            dropoff,
            &raw mut left_d,
            0,
        );
    } else {
        left_score = s_blast_aa_extend_left(
            matrix,
            subject,
            query,
            s_right_off - 1,
            q_right_off - 1,
            dropoff,
            &raw mut left_d,
            0,
        );
    }

    /* Extend to the right only if left extension reached the first hit. */
    if left_d >= s_right_off - s_left_off {
        *right_extend = TRUE;
        if use_pssm != 0 {
            right_score = s_blast_pssm_extend_right(
                matrix,
                subject,
                (*query).length,
                s_right_off,
                q_right_off,
                dropoff,
                &raw mut right_d,
                left_score,
                s_last_off,
            );
        } else {
            right_score = s_blast_aa_extend_right(
                matrix,
                subject,
                query,
                s_right_off,
                q_right_off,
                dropoff,
                &raw mut right_d,
                left_score,
                s_last_off,
            );
        }
    }

    *hsp_q = q_right_off - left_d;
    *hsp_s = s_right_off - left_d;
    *hsp_len = left_d + right_d;
    MAX(left_score, right_score)
}
