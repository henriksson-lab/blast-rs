//! Port of `include/algo/blast/composition_adjustment/smith_waterman.h` and `src/algo/blast/composition_adjustment/smith_waterman.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::composition_adjustment::composition_constants::COMPO_SCORE_MIN;
use crate::algo::blast::core::ncbi_std::MAX;

// ===== include/algo/blast/composition_adjustment/smith_waterman.h =====

/// An instance of Blast_ForbiddenRanges is used by the Smith-Waterman
/// algorithm to represent ranges in the database that are not to be
/// aligned.
pub struct Blast_ForbiddenRanges {
    /// True if there are no forbidden ranges
    pub is_empty: bool,
    /// forbidden ranges, first and last position in the subject, for each query
    /// position
    pub ranges: Vec<Vec<[i32; 2]>>,
}

// ===== src/algo/blast/composition_adjustment/smith_waterman.c =====

/// A structure used internally by the Smith-Waterman algorithm to
/// represent gaps
#[derive(Clone, Copy)]
pub struct SwGapInfo {
    /// score if opening a gap
    pub no_gap: i32,
    /// score if continuing a gap
    pub gap_exists: i32,
}

/// The scores of a position of the query, with room for each value of 5 bits
#[inline]
fn s_matrix_row(matrix: &[&mut [i32]], query: &[u8], query_pos: usize, position_specific: bool) -> [i32; 32] {
    let row = &matrix[if position_specific { query_pos } else { query[query_pos] as usize }];
    let mut matrix_row = [COMPO_SCORE_MIN; 32];
    matrix_row[..row.len()].copy_from_slice(row);
    matrix_row
}

/// The body of the two functions `*ScoreOnly`, which differ in the forbidden ranges. The three
/// results are the score and the ends in the subject and in the query.
#[inline(always)]
fn s_score_only(
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    position_specific: bool,
    is_forbidden: impl Fn(usize, usize) -> bool,
) -> (i32, i32, i32) {
    let mut best_score: i32 = 0; /* best score seen so far */
    /* position of the best score in
    matchSeq and query sequences */
    let mut best_match_seq_pos: usize = 0;
    let mut best_query_pos: usize = 0;
    /* keeps one row of the
    Smith-Waterman matrix overwrite
    old row with new row */
    let mut score_vector = vec![SwGapInfo { no_gap: 0, gap_exists: -gap_open }; match_seq.len()];
    let new_gap_cost: i32 = gap_open + gap_extend; /* cost to have a gap of one character */
    for query_pos in 0..query.len() {
        let matrix_row = s_matrix_row(matrix, query, query_pos, position_specific);
        let mut new_score: i32 = 0; /* score of next entry */
        /* score one row and column up with
        no gaps */
        let mut prev_score_no_gap_match_seq: i32 = 0;
        /* score if a gap already started in
        matchSeq */
        let mut prev_score_gap_match_seq: i32 = -gap_open;
        for (match_seq_pos, (&residue, scores)) in match_seq.iter().zip(&mut score_vector).enumerate() {
            /* testing scores with a gap in matchSeq, either starting a
             * new gap or extending an existing gap*/
            new_score -= new_gap_cost;
            prev_score_gap_match_seq = MAX(new_score, prev_score_gap_match_seq - gap_extend);
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap*/
            let continue_gap_score = MAX(scores.no_gap - new_gap_cost, scores.gap_exists - gap_extend);
            /* compute new score extending one position in matchSeq
             * and query */
            new_score = if is_forbidden(query_pos, match_seq_pos) {
                COMPO_SCORE_MIN
            } else {
                prev_score_no_gap_match_seq + matrix_row[(residue & 31) as usize]
            };
            /*Smith-Waterman locality condition, and test two alternatives*/
            new_score = MAX(MAX(MAX(new_score, 0), prev_score_gap_match_seq), continue_gap_score);
            prev_score_no_gap_match_seq = scores.no_gap;
            *scores = SwGapInfo { no_gap: new_score, gap_exists: continue_gap_score };
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
        }
    }
    (best_score, best_match_seq_pos as i32, best_query_pos as i32)
}

/// The body of the two functions `*FindStart`, see `s_score_only`. It goes from the ends to the
/// start and stops at `score_in`.
#[inline(always)]
fn s_find_start(
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    position_specific: bool,
    is_forbidden: impl Fn(usize, usize) -> bool,
) -> (i32, i32, i32) {
    let mut best_score: i32 = 0; /* best score seen so far */
    /* position of the best score in
    matchSeq and query sequences */
    let mut best_match_seq_pos: usize = 0;
    let mut best_query_pos: usize = 0;
    /* keeps one row of the
    Smith-Waterman matrix overwrite
    old row with new row */
    let mut score_vector = vec![SwGapInfo { no_gap: 0, gap_exists: -gap_open }; match_seq.len()];
    let new_gap_cost: i32 = gap_open + gap_extend; /* cost to have a gap of one character */
    let match_seq = match_seq.get(..=match_seq_end as usize).unwrap_or(match_seq);
    'query_pos: for query_pos in (0..query.len().min(query_end as usize + 1)).rev() {
        let matrix_row = s_matrix_row(matrix, query, query_pos, position_specific);
        let mut new_score: i32 = 0; /* score of next entry */
        /* score one row and column up with
        no gaps */
        let mut prev_score_no_gap_match_seq: i32 = 0;
        /* score if a gap already started in
        matchSeq */
        let mut prev_score_gap_match_seq: i32 = -gap_open;
        for (match_seq_pos, (&residue, scores)) in match_seq.iter().zip(&mut score_vector).enumerate().rev() {
            /* testing scores with a gap in matchSeq, either starting a
             * new gap or extending an existing gap*/
            new_score -= new_gap_cost;
            prev_score_gap_match_seq = MAX(new_score, prev_score_gap_match_seq - gap_extend);
            /* testing scores with a gap in query, either starting a
             * new gap or extending an existing gap*/
            let continue_gap_score = MAX(scores.no_gap - new_gap_cost, scores.gap_exists - gap_extend);
            /* compute new score extending one position in matchSeq
             * and query */
            new_score = if is_forbidden(query_pos, match_seq_pos) {
                COMPO_SCORE_MIN
            } else {
                prev_score_no_gap_match_seq + matrix_row[(residue & 31) as usize]
            };
            /*Smith-Waterman locality condition, and test two alternatives*/
            new_score = MAX(MAX(MAX(new_score, 0), prev_score_gap_match_seq), continue_gap_score);
            prev_score_no_gap_match_seq = scores.no_gap;
            *scores = SwGapInfo { no_gap: new_score, gap_exists: continue_gap_score };
            if new_score > best_score {
                best_score = new_score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            if best_score >= score_in {
                break 'query_pos;
            }
        }
    }
    (best_score, best_match_seq_pos as i32, best_query_pos as i32)
}

/// Compute the score and right-hand endpoints of the locally optimal
/// Smith-Waterman alignment. Called by Blast_SmithWatermanScoreOnly
/// when there are no forbidden ranges.  nonempty.  See
/// Blast_SmithWatermanScoreOnly for the meaning of the parameters to
/// this routine.
pub fn b_lbasic_smith_waterman_score_only(
    score: &mut i32,
    match_seq_end: &mut i32,
    query_end: &mut i32,
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    position_specific: bool,
) -> i32 {
    (*score, *match_seq_end, *query_end) =
        s_score_only(match_seq, query, matrix, gap_open, gap_extend, position_specific, |_, _| false);
    0
}

/// Find the left-hand endpoints of the locally optimal Smith-Waterman
/// alignment. Called by Blast_SmithWatermanFindStart when there are no
/// forbidden ranges.  See Blast_SmithWatermanFindStartfor the meaning
/// of the parameters to this routine.
pub fn bl_smith_waterman_find_start(
    score_out: &mut i32,
    match_seq_start: &mut i32,
    query_start: &mut i32,
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    position_specific: bool,
) -> i32 {
    (*score_out, *match_seq_start, *query_start) = s_find_start(
        match_seq,
        query,
        matrix,
        gap_open,
        gap_extend,
        match_seq_end,
        query_end,
        score_in,
        position_specific,
        |_, _| false,
    );
    0
}

/// Compute the score and right-hand endpoints of the locally optimal
/// Smith-Waterman alignment, subject to the restriction that some
/// ranges are forbidden.  Called by Blast_SmithWatermanScoreOnly when
/// forbiddenRanges is nonempty.  See Blast_SmithWatermanScoreOnly for
/// the meaning of the parameters to this routine.
pub fn b_lspecial_smith_waterman_score_only(
    score: &mut i32,
    match_seq_end: &mut i32,
    query_end: &mut i32,
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    forbidden_ranges: &[Vec<[i32; 2]>],
    position_specific: bool,
) -> i32 {
    (*score, *match_seq_end, *query_end) =
        s_score_only(match_seq, query, matrix, gap_open, gap_extend, position_specific, |query_pos, match_pos| {
            s_is_forbidden(&forbidden_ranges[query_pos], match_pos)
        });
    0
}

/// Is this position in one of the ranges?
#[inline]
fn s_is_forbidden(ranges: &[[i32; 2]], match_seq_pos: usize) -> bool {
    ranges.iter().any(|&[first, last]| match_seq_pos as i32 >= first && match_seq_pos as i32 <= last)
}

/// Find the left-hand endpoints of the locally optimal Smith-Waterman
/// alignment, subject to the restriction that certain ranges may not
/// be aligned. Called by Blast_SmithWatermanFindStart if
/// forbiddenRanges is nonempty.  See Blast_SmithWatermanFindStartfor
/// the meaning of the parameters to this routine.
pub fn b_lspecial_smith_waterman_find_start(
    score_out: &mut i32,
    match_seq_start: &mut i32,
    query_start: &mut i32,
    match_seq: &[u8],
    query: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    forbidden_ranges: &[Vec<[i32; 2]>],
    position_specific: bool,
) -> i32 {
    (*score_out, *match_seq_start, *query_start) = s_find_start(
        match_seq,
        query,
        matrix,
        gap_open,
        gap_extend,
        match_seq_end,
        query_end,
        score_in,
        position_specific,
        |query_pos, match_pos| s_is_forbidden(&forbidden_ranges[query_pos], match_pos),
    );
    0
}

/// Documented in smith_waterman.h.
pub fn blast_forbidden_ranges_initialize(capacity: i32) -> Blast_ForbiddenRanges {
    Blast_ForbiddenRanges { is_empty: true, ranges: vec![vec![]; capacity as usize] }
}

/// Documented in smith_waterman.h.
pub fn blast_forbidden_ranges_clear(self_: &mut Blast_ForbiddenRanges) {
    self_.ranges.iter_mut().for_each(Vec::clear);
    self_.is_empty = true;
}

/// Documented in smith_waterman.h.
pub fn blast_forbidden_ranges_push(
    self_: &mut Blast_ForbiddenRanges,
    query_start: i32,
    query_end: i32,
    match_start: i32,
    match_end: i32,
) -> i32 {
    for f in query_start..query_end {
        self_.ranges[f as usize].push([match_start, match_end]);
    }
    self_.is_empty = false;

    0
}

/// Documented in smith_waterman.h.
pub fn blast_smith_waterman_score_only(
    score: &mut i32,
    match_seq_end: &mut i32,
    query_end: &mut i32,
    subject_data: &[u8],
    query_data: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    position_specific: bool,
    forbidden_ranges: &Blast_ForbiddenRanges,
) -> i32 {
    if forbidden_ranges.is_empty {
        b_lbasic_smith_waterman_score_only(
            score,
            match_seq_end,
            query_end,
            subject_data,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            position_specific,
        )
    } else {
        b_lspecial_smith_waterman_score_only(
            score,
            match_seq_end,
            query_end,
            subject_data,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            &forbidden_ranges.ranges,
            position_specific,
        )
    }
}

/// Documented in smith_waterman.h.
pub fn blast_smith_waterman_find_start(
    score_out: &mut i32,
    match_seq_start: &mut i32,
    query_start: &mut i32,
    subject_data: &[u8],
    query_data: &[u8],
    matrix: &[&mut [i32]],
    gap_open: i32,
    gap_extend: i32,
    match_seq_end: i32,
    query_end: i32,
    score_in: i32,
    position_specific: bool,
    forbidden_ranges: &Blast_ForbiddenRanges,
) -> i32 {
    if forbidden_ranges.is_empty {
        bl_smith_waterman_find_start(
            score_out,
            match_seq_start,
            query_start,
            subject_data,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            match_seq_end,
            query_end,
            score_in,
            position_specific,
        )
    } else {
        b_lspecial_smith_waterman_find_start(
            score_out,
            match_seq_start,
            query_start,
            subject_data,
            query_data,
            matrix,
            gap_open,
            gap_extend,
            match_seq_end,
            query_end,
            score_in,
            &forbidden_ranges.ranges,
            position_specific,
        )
    }
}
