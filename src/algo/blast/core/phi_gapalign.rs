//! Port of `include/algo/blast/core/phi_gapalign.h` and `src/algo/blast/core/phi_gapalign.c` (NCBI BLAST+ 2.17.0).


// ===== src/algo/blast/core/phi_gapalign.c =====

/// @todo FIXME Figure out what these mean and document.
pub type EDiagonalState = u32;
pub const eDiagonalInsert: EDiagonalState = 1;
pub const eDiagonalDelete: EDiagonalState = 2;
pub const eInsertCode: EDiagonalState = 10;
pub const eDeleteCode: EDiagonalState = 20;

/// Maximal possible size of the hits array for one word of pattern.
pub const MAX_HITS_IN_WORD: i32 = 64;
