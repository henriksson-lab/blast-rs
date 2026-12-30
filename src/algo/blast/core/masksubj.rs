//! Port of `src/algo/blast/core/masksubj.inl` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};

/// @brief Determines the scanner's offsets taking the database masking
/// restrictions into account (if any). This function should be called from the
/// WordFinder routines only.
///
/// @param subject The subject sequence [in]
/// @param word_length the real word length [in]
/// @param lut_word_length the lookup table word length [in]
/// @param range the structure to record seq mask index, start and
///              end of scanning pos, and start and end of current mask [in][out]
///
/// @return TRUE if the scanning should proceed, FALSE otherwise
#[inline]
pub unsafe extern "C-unwind" fn s_determine_scanning_offsets(
    subject: *const BLAST_SequenceBlk,
    word_length: i32,
    lut_word_length: i32,
    range: *mut i32,
) -> Boolean {
    debug_assert!(!(*subject).seq_ranges.is_null());
    debug_assert!((*subject).num_seq_ranges >= 1);
    while *range.add(1) > *range.add(2) {
        *range.add(0) += 1;
        if *range.add(0) >= (*subject).num_seq_ranges as i32 {
            return FALSE;
        }
        *range.add(1) =
            (*(*subject).seq_ranges.offset(*range.add(0) as isize)).left + word_length - lut_word_length;
        *range.add(2) = (*(*subject).seq_ranges.offset(*range.add(0) as isize)).right - lut_word_length;
    }
    TRUE
}
