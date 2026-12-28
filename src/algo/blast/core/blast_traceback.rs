//! Port of `include/algo/blast/core/blast_traceback.h` and `src/algo/blast/core/blast_traceback.c` (NCBI BLAST+ 2.17.0).


// ===== src/algo/blast/core/blast_traceback.c =====

/// Window size used to scan HSP for highest score region, where gapped
/// extension starts.
pub const HSP_MAX_WINDOW: i32 = 11;

/// Factor to multiply the Karlin-Altschul K parameter by for RPS BLAST, to make
/// e-values more conservative.
pub const RPS_K_MULT: f64 = 1.2;
