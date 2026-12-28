//! Port of `include/algo/blast/composition_adjustment/composition_constants.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::INT2_MIN;

// ===== include/algo/blast/composition_adjustment/composition_constants.h =====

/// Minimum score in a matrix
pub const COMPO_SCORE_MIN: i32 = INT2_MIN;

/// Number of standard amino acids
pub const COMPO_NUM_TRUE_AA: i32 = 20;

/// The largest alphabet supported by this code (the code supports 26
/// or 28 character amino acid alphabets). Used to specify the size of
/// structures that are statically allocated.
pub const COMPO_LARGEST_ALPHABET: i32 = 28;

/// An collection of constants that specify all permissible
/// modes of composition adjustment
pub type ECompoAdjustModes = u32;
/// Don't use composition based statistics
pub const eNoCompositionBasedStats: ECompoAdjustModes = 0;
/// Composition-based statistics as in NAR 29:2994-3005, 2001
pub const eCompositionBasedStats: ECompoAdjustModes = 1;
/// Composition-based score adjustment as in Bioinformatics 21:902-911,
/// 2005, conditioned on sequence properties. Cannot be applied to PSSMs.
pub const eCompositionMatrixAdjust: ECompoAdjustModes = 2;
/// Composition-based score adjustment as in Bioinformatics 21:902-911,
/// 2005, unconditionally. Cannot be applied to PSSMs.
pub const eCompoForceFullMatrixAdjust: ECompoAdjustModes = 3;
pub const eNumCompoAdjustModes: ECompoAdjustModes = eCompoForceFullMatrixAdjust + 1;

/// An collection of constants that specify all rules that may
///  be used to generate a compositionally adjusted matrix.
pub type EMatrixAdjustRule = i32;
pub const eDontAdjustMatrix: EMatrixAdjustRule = -1;
pub const eCompoScaleOldMatrix: EMatrixAdjustRule = 0;
pub const eUnconstrainedRelEntropy: EMatrixAdjustRule = 1;
pub const eRelEntropyOldMatrixNewContext: EMatrixAdjustRule = 2;
pub const eRelEntropyOldMatrixOldContext: EMatrixAdjustRule = 3;
pub const eUserSpecifiedRelEntropy: EMatrixAdjustRule = 4;
