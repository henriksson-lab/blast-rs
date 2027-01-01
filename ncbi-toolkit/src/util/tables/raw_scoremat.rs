//! Port of `include/util/tables/raw_scoremat.h` and `src/util/tables/raw_scoremat.c` (NCBI BLAST+ 2.17.0).

use core::ffi::CStr;
use crate::util::tables::sm_blosum45::NCBISM_Blosum45;
use crate::util::tables::sm_blosum50::NCBISM_Blosum50;
use crate::util::tables::sm_blosum62::NCBISM_Blosum62;
use crate::util::tables::sm_blosum80::NCBISM_Blosum80;
use crate::util::tables::sm_blosum90::NCBISM_Blosum90;
use crate::util::tables::sm_identity::NCBISM_Identity;
use crate::util::tables::sm_pam250::NCBISM_Pam250;
use crate::util::tables::sm_pam30::NCBISM_Pam30;
use crate::util::tables::sm_pam70::NCBISM_Pam70;

// ===== include/util/tables/raw_scoremat.h =====

/// data types
pub type TNCBIScore = i32;

#[derive(Clone, Copy)]
pub struct SNCBIPackedScoreMatrix {
    /// order of residues
    pub symbols: &'static [u8],
    /// strlen(symbols) x strlen(symbols)
    pub scores: &'static [TNCBIScore],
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

// ===== src/util/tables/raw_scoremat.c =====

pub static kNCBIstdaa: [u8; 29] = [45, 65, 66, 67, 68, 69, 70, 71, 72, 73, 75, 76, 77, 78, 80, 81, 82, 83, 84, 86, 87, 88, 89, 90, 85, 42, 79, 74, 0] /* "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ" */;

/// Map a standard residue code into an index suitable for a particular
/// packed score matrix.  Calling this function is not as fast as working
/// with unpacked matrices, but avoids the overhead of producing them.
/// @param sm
///   Packed score matrix of interest.
/// @param aa
///   Standard amino acid code; may be either NCBIstdaa or case-insensitive
///   NCBIeaa (which are conveniently disjoint), modulo gaps in coverage.
///   (The standard built-in matrices don't cover O or U.)
/// @return
///   The corresponding index into sm, or None if it doesn't cover AA.
pub fn ncbism_get_index(sm: &SNCBIPackedScoreMatrix, aa: i32) -> Option<usize> {
    let aa = match kNCBIstdaa.get(aa as usize) {
        Some(&letter) => letter,
        None => (aa as u8).to_ascii_uppercase(),
    };
    sm.symbols.iter().position(|&s| s == aa)
}

/// Look up an entry in a packed score matrix.  Calling this function is
/// not as fast as working with unpacked matrices, but avoids the overhead
/// of producing them.
/// @param sm
///   Packed score matrix of interest.
/// @param aa1, aa2
///   Standard amino acid code; may be either NCBIstdaa or case-insensitive
///   NCBIeaa (which are conveniently disjoint), modulo gaps in coverage.
///   (The standard built-in matrices don't cover O or U.)
/// @return
///   The corresponding score (or the matrix's default if it doesn't cover
///   both residues).
pub fn ncbism_get_score(sm: &SNCBIPackedScoreMatrix, aa1: i32, aa2: i32) -> TNCBIScore {
    match (ncbism_get_index(sm, aa1), ncbism_get_index(sm, aa2)) {
        (Some(i1), Some(i2)) => sm.scores[i1 * sm.symbols.len() + i2],
        _ => sm.defscore,
    }
}

/// Expand a packed score matrix into an unpacked one, which callers can
/// proceed to index directly by standard residue values (NCBIstdaa or
/// case-insensitive NCBIeaa, which are conveniently disjoint) modulo gaps
/// in coverage, for which the unpacked matrix will hold the packed one's
/// default score. (The standard built-in matrices don't cover O or U.)
/// @param sm
///   Packed score matrix to expand.
/// @param fsm
///   Storage for the resulting full score matrix.
pub fn ncbism_unpack(psm: &SNCBIPackedScoreMatrix, fsm: &mut SNCBIFullScoreMatrix) {
    let sym = psm.symbols;
    let letters = || b'a'..=b'z';
    fsm.s = [[psm.defscore; NCBI_FSM_DIM as usize]; NCBI_FSM_DIM as usize];
    for (&aa1, scores) in sym.iter().zip(psm.scores.chunks(sym.len())) {
        let row = &mut fsm.s[aa1 as usize];
        for (&aa2, &score) in sym.iter().zip(scores) {
            row[aa2 as usize] = score;
        }
        for (aa2, &letter) in kNCBIstdaa.iter().enumerate() {
            row[aa2] = row[letter as usize];
        }
        for aa2 in letters() {
            row[aa2 as usize] = row[aa2.to_ascii_uppercase() as usize];
        }
    }
    // As in the original, which gives the number of scores where the number of bytes is asked for,
    // these rows get the first quarter only: that for NCBIstdaa
    const COPIED: usize = NCBI_FSM_DIM as usize / size_of::<TNCBIScore>();
    let rows = kNCBIstdaa.iter().enumerate().map(|(aa1, &letter)| (aa1, letter));
    for (aa1, letter) in rows.chain(letters().map(|aa1| (aa1 as usize, aa1.to_ascii_uppercase()))) {
        let row = fsm.s[letter as usize];
        fsm.s[aa1][..COPIED].copy_from_slice(&row[..COPIED]);
    }
}

pub fn s_ncbism_starts_with<'a>(str: &'a [u8], pfx: &str) -> Option<&'a [u8]> {
    let (start, rest) = str.split_at_checked(pfx.len())?;
    start.eq_ignore_ascii_case(pfx.as_bytes()).then_some(rest)
}

pub fn ncbism_get_standard_matrix(name: &CStr) -> Option<&'static SNCBIPackedScoreMatrix> {
    let name = name.to_bytes();
    match name.first()? {
        b'B' | b'b' => match s_ncbism_starts_with(name, "blosum")? {
            b"45" => Some(&NCBISM_Blosum45),
            b"50" => Some(&NCBISM_Blosum50),
            b"62" => Some(&NCBISM_Blosum62),
            b"80" => Some(&NCBISM_Blosum80),
            b"90" => Some(&NCBISM_Blosum90),
            _ => None,
        },
        b'P' | b'p' => match s_ncbism_starts_with(name, "pam")? {
            b"250" => Some(&NCBISM_Pam250),
            b"30" => Some(&NCBISM_Pam30),
            b"70" => Some(&NCBISM_Pam70),
            _ => None,
        },
        b'I' | b'i' => s_ncbism_starts_with(name, "identity").map(|_| &NCBISM_Identity),
        _ => None,
    }
}
