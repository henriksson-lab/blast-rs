//! Port of `include/util/tables/raw_scoremat.h` and `src/util/tables/raw_scoremat.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;

// ===== include/util/tables/raw_scoremat.h =====

/// data types
pub type TNCBIScore = i32;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SNCBIPackedScoreMatrix {
    /// order of residues
    pub symbols: *const c_char,
    /// strlen(symbols) x strlen(symbols)
    pub scores: *const TNCBIScore,
    /// score for unknown residues
    pub defscore: TNCBIScore,
}

/// Recommended approach: unpack and index directly.
pub const NCBI_FSM_DIM: i32 = 128;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct SNCBIFullScoreMatrix {
    pub s: [[TNCBIScore; NCBI_FSM_DIM as usize]; NCBI_FSM_DIM as usize],
}

// SAFETY: only ever points at immutable statics.
unsafe impl Sync for SNCBIPackedScoreMatrix {}

// ===== src/util/tables/raw_scoremat.c =====

pub static kNCBIstdaa: [c_char; 29] = [45, 65, 66, 67, 68, 69, 70, 71, 72, 73, 75, 76, 77, 78, 80, 81, 82, 83, 84, 86, 87, 88, 89, 90, 85, 42, 79, 74, 0] /* "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ" */;
