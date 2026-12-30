//! Port of `include/algo/blast/composition_adjustment/smith_waterman.h` and `src/algo/blast/composition_adjustment/smith_waterman.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, free, malloc, realloc};
use crate::algo::blast::composition_adjustment::composition_constants::COMPO_SCORE_MIN;
use crate::algo::blast::core::ncbi_std::{FALSE, TRUE};

// ===== include/algo/blast/composition_adjustment/smith_waterman.h =====

/// An instance of Blast_ForbiddenRanges is used by the Smith-Waterman
/// algorithm to represent ranges in the database that are not to be
/// aligned.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ForbiddenRanges {
    /// True if there are no forbidden ranges
    pub is_empty: i32,
    /// how many forbidden ranges at each
    /// database position
    pub num_forbidden: *mut i32,
    /// forbidden ranges for each database
    /// position
    pub ranges: *mut *mut i32,
    /// length of the query sequence
    pub capacity: i32,
}

// ===== src/algo/blast/composition_adjustment/smith_waterman.c =====

/// A structure used internally by the Smith-Waterman algorithm to
/// represent gaps
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SwGapInfo {
    /// score if opening a gap
    pub no_gap: i32,
    /// score if continuing a gap
    pub gap_exists: i32,
}

/// Compute the score and right-hand endpoints of the locally optimal
/// Smith-Waterman alignment. Called by Blast_SmithWatermanScoreOnly
/// when there are no forbidden ranges.  nonempty.  See
/// Blast_SmithWatermanScoreOnly for the meaning of the parameters to
/// this routine.
pub unsafe extern "C-unwind" fn b_lbasic_smith_waterman_score_only(
    score: *mut i32,
    match_seq_end: *mut i32,
    query_end: *mut i32,
    match_seq: *const u8,
    match_seq_length: i32,
    query: *const u8,
    query_length: i32,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    position_specific: i32,
) -> i32 {
    let mut best_score: i32; /* best score seen so far */
    let mut new_score: i32; /* score of next entry */
    let mut best_match_seq_pos: i32;
    /* position ending best score in
    matchSeq and query sequences */
    let mut best_query_pos: i32;
    /* keeps one row of the
    Smith-Waterman matrix overwrite
    old row with new row */
    let score_vector: *mut SwGapInfo;
    let mut matrix_row: *mut i32; /* one row of score matrix */
    let new_gap_cost: i32; /* cost to have a gap of one character */
    /* score one row and column up with
    no gaps */
    let mut prev_score_no_gap_match_seq: i32;
    /* score if a gap already started in
    matchSeq */
    let mut prev_score_gap_match_seq: i32;
    let mut continue_gap_score: i32; /* score for continuing a gap in matchSeq */
    let mut match_seq_pos: i32;
    let mut query_pos: i32; /* positions in matchSeq and query */

    score_vector = malloc(match_seq_length as usize * size_of::<SwGapInfo>()).cast();
    if score_vector.is_null() {
        return -1;
    }
    best_match_seq_pos = 0;
    best_query_pos = 0;
    best_score = 0;
    new_gap_cost = gap_open + gap_extend;
    match_seq_pos = 0;
    while match_seq_pos < match_seq_length {
        (*score_vector.offset(match_seq_pos as isize)).no_gap = 0;
        (*score_vector.offset(match_seq_pos as isize)).gap_exists = -gap_open;
        match_seq_pos += 1;
    }
    query_pos = 0;
    while query_pos < query_length {
        if position_specific != 0 {
            matrix_row = *matrix.offset(query_pos as isize);
        } else {
            matrix_row = *matrix.add(*query.offset(query_pos as isize) as usize);
        }
        new_score = 0;
        prev_score_no_gap_match_seq = 0;
        prev_score_gap_match_seq = -gap_open;
        match_seq_pos = 0;
        while match_seq_pos < match_seq_length {
            /* testing scores with a gap in matchSeq, either starting a
             * new gap or extending an existing gap*/
            new_score = new_score - new_gap_cost;
            if new_score
                > ({
                    prev_score_gap_match_seq = prev_score_gap_match_seq - gap_extend;
                    prev_score_gap_match_seq
                })
            {
                prev_score_gap_match_seq = new_score;
            }
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap*/
            new_score = (*score_vector.offset(match_seq_pos as isize)).no_gap - new_gap_cost;
            if new_score
                > ({
                    continue_gap_score =
                        (*score_vector.offset(match_seq_pos as isize)).gap_exists - gap_extend;
                    continue_gap_score
                })
            {
                continue_gap_score = new_score;
            }
            /* compute new score extending one position in matchSeq
             * and query */
            new_score = prev_score_no_gap_match_seq
                + *matrix_row.add(*match_seq.offset(match_seq_pos as isize) as usize);
            if new_score < 0 {
                new_score = 0; /*Smith-Waterman locality condition*/
            }
            /*test two alternatives*/
            if new_score < prev_score_gap_match_seq {
                new_score = prev_score_gap_match_seq;
            }
            if new_score < continue_gap_score {
                new_score = continue_gap_score;
            }
            prev_score_no_gap_match_seq = (*score_vector.offset(match_seq_pos as isize)).no_gap;
            (*score_vector.offset(match_seq_pos as isize)).no_gap = new_score;
            (*score_vector.offset(match_seq_pos as isize)).gap_exists = continue_gap_score;
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            match_seq_pos += 1;
        }
        query_pos += 1;
    }
    free(score_vector.cast());
    if best_score < 0 {
        best_score = 0;
    }
    *match_seq_end = best_match_seq_pos;
    *query_end = best_query_pos;
    *score = best_score;

    0
}

/// Find the left-hand endpoints of the locally optimal Smith-Waterman
/// alignment. Called by Blast_SmithWatermanFindStart when there are no
/// forbidden ranges.  See Blast_SmithWatermanFindStartfor the meaning
/// of the parameters to this routine.
pub unsafe extern "C-unwind" fn bl_smith_waterman_find_start(
    score_out: *mut i32,
    match_seq_start: *mut i32,
    query_start: *mut i32,
    match_seq: *const u8,
    match_seq_length: i32,
    query: *const u8,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    position_specific: i32,
) -> i32 {
    let mut best_score: i32; /* best score seen so far*/
    let mut new_score: i32; /* score of next entry*/
    let mut best_match_seq_pos: i32;
    /*position starting best score in
    matchSeq and database sequences */
    let mut best_query_pos: i32;
    /* keeps one row of the Smith-Waterman
    matrix overwrite old row with new row */
    let score_vector: *mut SwGapInfo;
    let mut matrix_row: *mut i32; /* one row of score matrix */
    let new_gap_cost: i32; /* cost to have a gap of one character */
    /* score one row and column up
    with no gaps*/
    let mut prev_score_no_gap_match_seq: i32;
    /* score if a gap already started in
    matchSeq */
    let mut prev_score_gap_match_seq: i32;
    let mut continue_gap_score: i32; /* score for continuing a gap in query */
    let mut match_seq_pos: i32;
    let mut query_pos: i32; /* positions in matchSeq and query */

    score_vector = malloc(match_seq_length as usize * size_of::<SwGapInfo>()).cast();
    if score_vector.is_null() {
        return -1;
    }
    best_match_seq_pos = 0;
    best_query_pos = 0;
    best_score = 0;
    new_gap_cost = gap_open + gap_extend;
    match_seq_pos = 0;
    while match_seq_pos < match_seq_length {
        (*score_vector.offset(match_seq_pos as isize)).no_gap = 0;
        (*score_vector.offset(match_seq_pos as isize)).gap_exists = -gap_open;
        match_seq_pos += 1;
    }
    query_pos = query_end;
    while query_pos >= 0 {
        if position_specific != 0 {
            matrix_row = *matrix.offset(query_pos as isize);
        } else {
            matrix_row = *matrix.add(*query.offset(query_pos as isize) as usize);
        }
        new_score = 0;
        prev_score_no_gap_match_seq = 0;
        prev_score_gap_match_seq = -gap_open;
        match_seq_pos = match_seq_end;
        while match_seq_pos >= 0 {
            /* testing scores with a gap in matchSeq, either starting
             * a new gap or extending an existing gap */
            new_score = new_score - new_gap_cost;
            if new_score
                > ({
                    prev_score_gap_match_seq = prev_score_gap_match_seq - gap_extend;
                    prev_score_gap_match_seq
                })
            {
                prev_score_gap_match_seq = new_score;
            }
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap */
            new_score = (*score_vector.offset(match_seq_pos as isize)).no_gap - new_gap_cost;
            if new_score
                > ({
                    continue_gap_score =
                        (*score_vector.offset(match_seq_pos as isize)).gap_exists - gap_extend;
                    continue_gap_score
                })
            {
                continue_gap_score = new_score;
            }
            /* compute new score extending one position in matchSeq
             * and query */
            new_score = prev_score_no_gap_match_seq
                + *matrix_row.add(*match_seq.offset(match_seq_pos as isize) as usize);
            if new_score < 0 {
                new_score = 0; /* Smith-Waterman locality condition */
            }
            /* test two alternatives */
            if new_score < prev_score_gap_match_seq {
                new_score = prev_score_gap_match_seq;
            }
            if new_score < continue_gap_score {
                new_score = continue_gap_score;
            }
            prev_score_no_gap_match_seq = (*score_vector.offset(match_seq_pos as isize)).no_gap;
            (*score_vector.offset(match_seq_pos as isize)).no_gap = new_score;
            (*score_vector.offset(match_seq_pos as isize)).gap_exists = continue_gap_score;
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            if best_score >= score_in {
                break;
            }
            match_seq_pos -= 1;
        }
        if best_score >= score_in {
            break;
        }
        query_pos -= 1;
    }
    free(score_vector.cast());
    if best_score < 0 {
        best_score = 0;
    }
    *match_seq_start = best_match_seq_pos;
    *query_start = best_query_pos;
    *score_out = best_score;

    0
}

/// Compute the score and right-hand endpoints of the locally optimal
/// Smith-Waterman alignment, subject to the restriction that some
/// ranges are forbidden.  Called by Blast_SmithWatermanScoreOnly when
/// forbiddenRanges is nonempty.  See Blast_SmithWatermanScoreOnly for
/// the meaning of the parameters to this routine.
pub unsafe extern "C-unwind" fn b_lspecial_smith_waterman_score_only(
    score: *mut i32,
    match_seq_end: *mut i32,
    query_end: *mut i32,
    match_seq: *const u8,
    match_seq_length: i32,
    query: *const u8,
    query_length: i32,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    num_forbidden: *const i32,
    forbidden_ranges: *mut *mut i32,
    position_specific: i32,
) -> i32 {
    let mut best_score: i32; /* best score seen so far */
    let mut new_score: i32; /* score of next entry*/
    let mut best_match_seq_pos: i32;
    /*position ending best score in
    matchSeq and database sequences */
    let mut best_query_pos: i32;
    /* keeps one row of the Smith-Waterman
    matrix overwrite old row with new row */
    let score_vector: *mut SwGapInfo;
    let mut matrix_row: *mut i32; /* one row of score matrix */
    let new_gap_cost: i32; /* cost to have a gap of one character */
    /* score one row and column up
    with no gaps*/
    let mut prev_score_no_gap_match_seq: i32;
    /* score if a gap already started in
    matchSeq */
    let mut prev_score_gap_match_seq: i32;
    let mut continue_gap_score: i32; /* score for continuing a gap in query */
    let mut match_seq_pos: i32;
    let mut query_pos: i32; /* positions in matchSeq and query */
    let mut forbidden: i32; /* is this position forbidden? */
    let mut f: i32; /* index over forbidden positions */

    score_vector = malloc(match_seq_length as usize * size_of::<SwGapInfo>()).cast();
    if score_vector.is_null() {
        return -1;
    }
    best_match_seq_pos = 0;
    best_query_pos = 0;
    best_score = 0;
    new_gap_cost = gap_open + gap_extend;
    match_seq_pos = 0;
    while match_seq_pos < match_seq_length {
        (*score_vector.offset(match_seq_pos as isize)).no_gap = 0;
        (*score_vector.offset(match_seq_pos as isize)).gap_exists = -gap_open;
        match_seq_pos += 1;
    }
    query_pos = 0;
    while query_pos < query_length {
        if position_specific != 0 {
            matrix_row = *matrix.offset(query_pos as isize);
        } else {
            matrix_row = *matrix.add(*query.offset(query_pos as isize) as usize);
        }
        new_score = 0;
        prev_score_no_gap_match_seq = 0;
        prev_score_gap_match_seq = -gap_open;
        match_seq_pos = 0;
        while match_seq_pos < match_seq_length {
            /* testing scores with a gap in matchSeq, either starting
             * a new gap or extending an existing gap */
            new_score = new_score - new_gap_cost;
            if new_score
                > ({
                    prev_score_gap_match_seq = prev_score_gap_match_seq - gap_extend;
                    prev_score_gap_match_seq
                })
            {
                prev_score_gap_match_seq = new_score;
            }
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap */
            new_score = (*score_vector.offset(match_seq_pos as isize)).no_gap - new_gap_cost;
            if new_score
                > ({
                    continue_gap_score =
                        (*score_vector.offset(match_seq_pos as isize)).gap_exists - gap_extend;
                    continue_gap_score
                })
            {
                continue_gap_score = new_score;
            }
            /* compute new score extending one position in matchSeq
             * and query */
            forbidden = FALSE as i32;
            f = 0;
            while f < *num_forbidden.offset(query_pos as isize) {
                if match_seq_pos >= *(*forbidden_ranges.offset(query_pos as isize)).offset((2 * f) as isize)
                    && match_seq_pos
                        <= *(*forbidden_ranges.offset(query_pos as isize)).offset((2 * f + 1) as isize)
                {
                    forbidden = TRUE as i32;
                    break;
                }
                f += 1;
            }
            if forbidden != 0 {
                new_score = COMPO_SCORE_MIN;
            } else {
                new_score = prev_score_no_gap_match_seq
                    + *matrix_row.add(*match_seq.offset(match_seq_pos as isize) as usize);
            }
            if new_score < 0 {
                new_score = 0; /* Smith-Waterman locality condition */
            }
            /* test two alternatives */
            if new_score < prev_score_gap_match_seq {
                new_score = prev_score_gap_match_seq;
            }
            if new_score < continue_gap_score {
                new_score = continue_gap_score;
            }
            prev_score_no_gap_match_seq = (*score_vector.offset(match_seq_pos as isize)).no_gap;
            (*score_vector.offset(match_seq_pos as isize)).no_gap = new_score;
            (*score_vector.offset(match_seq_pos as isize)).gap_exists = continue_gap_score;
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            match_seq_pos += 1;
        }
        query_pos += 1;
    }
    free(score_vector.cast());
    if best_score < 0 {
        best_score = 0;
    }
    *match_seq_end = best_match_seq_pos;
    *query_end = best_query_pos;
    *score = best_score;

    0
}

/// Find the left-hand endpoints of the locally optimal Smith-Waterman
/// alignment, subject to the restriction that certain ranges may not
/// be aligned. Called by Blast_SmithWatermanFindStart if
/// forbiddenRanges is nonempty.  See Blast_SmithWatermanFindStartfor
/// the meaning of the parameters to this routine.
pub unsafe extern "C-unwind" fn b_lspecial_smith_waterman_find_start(
    score_out: *mut i32,
    match_seq_start: *mut i32,
    query_start: *mut i32,
    match_seq: *const u8,
    match_seq_length: i32,
    query: *const u8,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    num_forbidden: *const i32,
    forbidden_ranges: *mut *mut i32,
    position_specific: i32,
) -> i32 {
    let mut best_score: i32; /* best score seen so far */
    let mut new_score: i32; /* score of next entry */
    let mut best_match_seq_pos: i32;
    /* position starting best score in
    matchSeq and database sequences */
    let mut best_query_pos: i32;
    /* keeps one row of the
    Smith-Waterman matrix; overwrite
    old row with new row*/
    let score_vector: *mut SwGapInfo;
    let mut matrix_row: *mut i32; /* one row of score matrix */
    let new_gap_cost: i32; /* cost to have a gap of one character */
    /* score one row and column up
    with no gaps*/
    let mut prev_score_no_gap_match_seq: i32;
    /* score if a gap already started in
    matchSeq */
    let mut prev_score_gap_match_seq: i32;
    let mut continue_gap_score: i32; /* score for continuing a gap in query */
    let mut match_seq_pos: i32;
    let mut query_pos: i32; /* positions in matchSeq and query */
    let mut forbidden: i32; /* is this position forbidden? */
    let mut f: i32; /* index over forbidden positions */

    score_vector = malloc(match_seq_length as usize * size_of::<SwGapInfo>()).cast();
    if score_vector.is_null() {
        return -1;
    }
    best_match_seq_pos = 0;
    best_query_pos = 0;
    best_score = 0;
    new_gap_cost = gap_open + gap_extend;
    match_seq_pos = 0;
    while match_seq_pos < match_seq_length {
        (*score_vector.offset(match_seq_pos as isize)).no_gap = 0;
        (*score_vector.offset(match_seq_pos as isize)).gap_exists = -gap_open;
        match_seq_pos += 1;
    }
    query_pos = query_end;
    while query_pos >= 0 {
        if position_specific != 0 {
            matrix_row = *matrix.offset(query_pos as isize);
        } else {
            matrix_row = *matrix.add(*query.offset(query_pos as isize) as usize);
        }
        new_score = 0;
        prev_score_no_gap_match_seq = 0;
        prev_score_gap_match_seq = -gap_open;
        match_seq_pos = match_seq_end;
        while match_seq_pos >= 0 {
            /* testing scores with a gap in matchSeq, either starting a
             * new gap or extending an existing gap*/
            new_score = new_score - new_gap_cost;
            if new_score
                > ({
                    prev_score_gap_match_seq = prev_score_gap_match_seq - gap_extend;
                    prev_score_gap_match_seq
                })
            {
                prev_score_gap_match_seq = new_score;
            }
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap*/
            new_score = (*score_vector.offset(match_seq_pos as isize)).no_gap - new_gap_cost;
            if new_score
                > ({
                    continue_gap_score =
                        (*score_vector.offset(match_seq_pos as isize)).gap_exists - gap_extend;
                    continue_gap_score
                })
            {
                continue_gap_score = new_score;
            }
            /* compute new score extending one position in matchSeq
             * and query */
            forbidden = FALSE as i32;
            f = 0;
            while f < *num_forbidden.offset(query_pos as isize) {
                if match_seq_pos >= *(*forbidden_ranges.offset(query_pos as isize)).offset((2 * f) as isize)
                    && match_seq_pos
                        <= *(*forbidden_ranges.offset(query_pos as isize)).offset((2 * f + 1) as isize)
                {
                    forbidden = TRUE as i32;
                    break;
                }
                f += 1;
            }
            if forbidden != 0 {
                new_score = COMPO_SCORE_MIN;
            } else {
                new_score = prev_score_no_gap_match_seq
                    + *matrix_row.add(*match_seq.offset(match_seq_pos as isize) as usize);
            }
            if new_score < 0 {
                new_score = 0; /* Smith-Waterman locality condition */
            }
            /* test two alternatives */
            if new_score < prev_score_gap_match_seq {
                new_score = prev_score_gap_match_seq;
            }
            if new_score < continue_gap_score {
                new_score = continue_gap_score;
            }
            prev_score_no_gap_match_seq = (*score_vector.offset(match_seq_pos as isize)).no_gap;
            (*score_vector.offset(match_seq_pos as isize)).no_gap = new_score;
            (*score_vector.offset(match_seq_pos as isize)).gap_exists = continue_gap_score;
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            if best_score >= score_in {
                break;
            }
            match_seq_pos -= 1;
        }
        if best_score >= score_in {
            break;
        }
        query_pos -= 1;
    }
    free(score_vector.cast());
    if best_score < 0 {
        best_score = 0;
    }
    *match_seq_start = best_match_seq_pos;
    *query_start = best_query_pos;
    *score_out = best_score;

    0
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_forbidden_ranges_release(self_: *mut Blast_ForbiddenRanges) {
    let mut f: i32;
    if !(*self_).ranges.is_null() {
        f = 0;
        while f < (*self_).capacity {
            free((*(*self_).ranges.offset(f as isize)).cast());
            f += 1;
        }
    }
    free((*self_).ranges.cast());
    (*self_).ranges = null_mut();
    free((*self_).num_forbidden.cast());
    (*self_).num_forbidden = null_mut();
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_forbidden_ranges_initialize(
    self_: *mut Blast_ForbiddenRanges,
    capacity: i32,
) -> i32 {
    let mut f: i32;
    'error_return: {
        (*self_).capacity = capacity;
        (*self_).num_forbidden = null_mut();
        (*self_).ranges = null_mut();
        (*self_).is_empty = TRUE as i32;

        (*self_).num_forbidden = calloc(capacity as usize, size_of::<i32>()).cast();
        if (*self_).num_forbidden.is_null() {
            break 'error_return;
        }
        (*self_).ranges = calloc(capacity as usize, size_of::<*mut i32>()).cast();
        if (*self_).ranges.is_null() {
            break 'error_return;
        }
        f = 0;
        while f < capacity {
            *(*self_).num_forbidden.offset(f as isize) = 0;
            *(*self_).ranges.offset(f as isize) = malloc(2 * size_of::<i32>()).cast();
            if (*(*self_).ranges.offset(f as isize)).is_null() {
                break 'error_return;
            }
            *(*(*self_).ranges.offset(f as isize)).add(0) = 0;
            *(*(*self_).ranges.offset(f as isize)).add(1) = 0;
            f += 1;
        }
        return 0;
    }
    blast_forbidden_ranges_release(self_);
    -1
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_forbidden_ranges_clear(self_: *mut Blast_ForbiddenRanges) {
    let mut f: i32;
    f = 0;
    while f < (*self_).capacity {
        *(*self_).num_forbidden.offset(f as isize) = 0;
        f += 1;
    }
    (*self_).is_empty = TRUE as i32;
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_forbidden_ranges_push(
    self_: *mut Blast_ForbiddenRanges,
    query_start: i32,
    query_end: i32,
    match_start: i32,
    match_end: i32,
) -> i32 {
    let mut f: i32;
    f = query_start;
    while f < query_end {
        let last: i32 = 2 * *(*self_).num_forbidden.offset(f as isize);
        if 0 != last {
            /* we must resize the array */
            let new_ranges: *mut i32 =
                realloc((*(*self_).ranges.offset(f as isize)).cast(), (last + 2) as usize * size_of::<i32>())
                    .cast();
            if new_ranges.is_null() {
                return -1;
            }
            *(*self_).ranges.offset(f as isize) = new_ranges;
        }
        *(*(*self_).ranges.offset(f as isize)).offset(last as isize) = match_start;
        *(*(*self_).ranges.offset(f as isize)).offset((last + 1) as isize) = match_end;

        *(*self_).num_forbidden.offset(f as isize) += 1;
        f += 1;
    }
    (*self_).is_empty = FALSE as i32;

    0
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_smith_waterman_score_only(
    score: *mut i32,
    match_seq_end: *mut i32,
    query_end: *mut i32,
    subject_data: *const u8,
    subject_length: i32,
    query_data: *const u8,
    query_length: i32,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    position_specific: i32,
    forbidden_ranges: *const Blast_ForbiddenRanges,
) -> i32 {
    if (*forbidden_ranges).is_empty != 0 {
        return b_lbasic_smith_waterman_score_only(
            score,
            match_seq_end,
            query_end,
            subject_data,
            subject_length,
            query_data,
            query_length,
            matrix,
            gap_open,
            gap_extend,
            position_specific,
        );
    } else {
        return b_lspecial_smith_waterman_score_only(
            score,
            match_seq_end,
            query_end,
            subject_data,
            subject_length,
            query_data,
            query_length,
            matrix,
            gap_open,
            gap_extend,
            (*forbidden_ranges).num_forbidden,
            (*forbidden_ranges).ranges,
            position_specific,
        );
    }
}

/// Documented in smith_waterman.h.
pub unsafe extern "C-unwind" fn blast_smith_waterman_find_start(
    score_out: *mut i32,
    match_seq_start: *mut i32,
    query_start: *mut i32,
    subject_data: *const u8,
    subject_length: i32,
    query_data: *const u8,
    matrix: *mut *mut i32,
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    position_specific: i32,
    forbidden_ranges: *const Blast_ForbiddenRanges,
) -> i32 {
    if (*forbidden_ranges).is_empty != 0 {
        return bl_smith_waterman_find_start(
            score_out,
            match_seq_start,
            query_start,
            subject_data,
            subject_length,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            match_seq_end,
            query_end,
            score_in,
            position_specific,
        );
    } else {
        return b_lspecial_smith_waterman_find_start(
            score_out,
            match_seq_start,
            query_start,
            subject_data,
            subject_length,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            match_seq_end,
            query_end,
            score_in,
            (*forbidden_ranges).num_forbidden,
            (*forbidden_ranges).ranges,
            position_specific,
        );
    }
}
