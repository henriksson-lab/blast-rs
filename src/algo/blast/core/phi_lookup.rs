//! Port of `include/algo/blast/core/phi_lookup.h` and `src/algo/blast/core/phi_lookup.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;

// ===== src/algo/blast/core/phi_lookup.c =====

/// Mask for all 1 bits up to an alphabet size. Declared in pattern_priv.h
pub const kMaskAaAlphabetBits: i32 = (1 << BLASTAA_SIZE) - 1;
