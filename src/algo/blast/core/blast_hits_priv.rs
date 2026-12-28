//! Port of `src/algo/blast/core/blast_hits_priv.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};

/// TRUE if c is between a and b; f between d and e.  Determines if the
/// coordinates are already in an HSP that has been evaluated.
#[inline(always)]
pub fn CONTAINED_IN_HSP(a: i32, b: i32, c: i32, d: i32, e: i32, f: i32) -> Boolean {
    if (a <= c && b >= c) && (d <= f && e >= f) { TRUE } else { FALSE }
}
