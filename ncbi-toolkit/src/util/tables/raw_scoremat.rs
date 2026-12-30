//! Port of `include/util/tables/raw_scoremat.h` and `src/util/tables/raw_scoremat.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use core::ptr::null;
use libc::{islower, memcpy, strchr, strcmp, strlen, tolower, toupper};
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
///   The corresponding index into sm, or -1 if it doesn't cover AA.
pub unsafe extern "C-unwind" fn ncbism_get_index(sm: *const SNCBIPackedScoreMatrix, mut aa: i32) -> i32 {
    let p: *const c_char;

    /* Translate to NCBIeaa */
    if aa >= 0 && (aa as usize) < size_of_val(&kNCBIstdaa) {
        aa = kNCBIstdaa[aa as usize] as i32;
    } else if islower(aa as u8 as i32) != 0 {
        aa = toupper(aa as u8 as i32);
    }

    p = strchr((*sm).symbols, aa);
    if !p.is_null() { p.offset_from((*sm).symbols) as i32 } else { -1 }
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
pub unsafe extern "C-unwind" fn ncbism_get_score(
    sm: *const SNCBIPackedScoreMatrix,
    aa1: i32,
    aa2: i32,
) -> TNCBIScore {
    let i1: i32;
    let i2: i32;
    i1 = ncbism_get_index(sm, aa1);
    i2 = ncbism_get_index(sm, aa2);
    if i1 >= 0 && i2 >= 0 {
        return *(*sm).scores.add(i1 as usize * strlen((*sm).symbols) + i2 as usize);
    } else {
        return (*sm).defscore;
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
pub unsafe extern "C-unwind" fn ncbism_unpack(psm: *const SNCBIPackedScoreMatrix, fsm: *mut SNCBIFullScoreMatrix) {
    let sym: *const c_char;
    let dim: i32;
    let mut i: i32;
    let mut j: i32;
    let mut aa1: i32;
    let mut aa2: i32;

    sym = (*psm).symbols;
    dim = strlen(sym) as i32;
    /* fill with default */
    i = 0;
    while i < NCBI_FSM_DIM {
        (*fsm).s[0][i as usize] = (*psm).defscore;
        i += 1;
    }
    i = 1;
    while i < NCBI_FSM_DIM {
        memcpy(
            (&raw mut (*fsm).s[i as usize]).cast::<i32>().cast(),
            (&raw mut (*fsm).s[0]).cast::<i32>().cast(),
            NCBI_FSM_DIM as usize * size_of::<TNCBIScore>(),
        );
        i += 1;
    }
    i = 0;
    while i < dim {
        aa1 = *sym.offset(i as isize) as i32;
        /* get core (NCBIeaa x NCBIeaa) */
        j = 0;
        while j < dim {
            aa2 = *sym.offset(j as isize) as i32;
            (*fsm).s[aa1 as usize][aa2 as usize] = *(*psm).scores.offset((i * dim + j) as isize);
            j += 1;
        }
        /* extend horizontally */
        aa2 = 0;
        while (aa2 as usize) < size_of_val(&kNCBIstdaa) {
            (*fsm).s[aa1 as usize][aa2 as usize] = (*fsm).s[aa1 as usize][kNCBIstdaa[aa2 as usize] as usize];
            aa2 += 1;
        }
        aa2 = i32::from(b'a');
        while aa2 <= i32::from(b'z') {
            (*fsm).s[aa1 as usize][aa2 as usize] = (*fsm).s[aa1 as usize][toupper(aa2 as u8 as i32) as usize];
            aa2 += 1;
        }
        i += 1;
    }
    /* extend vertically */
    aa1 = 0;
    while (aa1 as usize) < size_of_val(&kNCBIstdaa) {
        memcpy(
            (&raw mut (*fsm).s[aa1 as usize]).cast::<i32>().cast(),
            (&raw mut (*fsm).s[kNCBIstdaa[aa1 as usize] as usize]).cast::<i32>().cast(),
            NCBI_FSM_DIM as usize,
        );
        aa1 += 1;
    }
    aa1 = i32::from(b'a');
    while aa1 <= i32::from(b'z') {
        memcpy(
            (&raw mut (*fsm).s[aa1 as usize]).cast::<i32>().cast(),
            (&raw mut (*fsm).s[toupper(aa1 as u8 as i32) as usize]).cast::<i32>().cast(),
            NCBI_FSM_DIM as usize,
        );
        aa1 += 1;
    }
}

pub unsafe extern "C-unwind" fn s_ncbism_starts_with(mut str: *const c_char, mut pfx: *const c_char) -> i32 {
    while *pfx != 0 {
        if tolower(*str as u8 as i32) != *pfx as i32 {
            return 0;
        }
        str = str.add(1);
        pfx = pfx.add(1);
    }
    1
}

pub unsafe extern "C-unwind" fn ncbism_get_standard_matrix(name: *const c_char) -> *const SNCBIPackedScoreMatrix {
    'sw1: {
        /* C cases fall through: enter at `case` and run on until a break */
        let case: i32 = match *name.add(0) as u8 {
            b'B' | b'b' => 0,
            b'P' | b'p' => 1,
            b'I' | b'i' => 2,
            _ => 3,
        };
        if case <= 0 {
            if s_ncbism_starts_with(name, c"blosum".as_ptr()) == 0 {
                return null();
            }
            match *name.add(6) as u8 {
                b'4' => {
                    return if strcmp(name.add(6), c"45".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Blosum45
                    };
                }
                b'5' => {
                    return if strcmp(name.add(6), c"50".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Blosum50
                    };
                }
                b'6' => {
                    return if strcmp(name.add(6), c"62".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Blosum62
                    };
                }
                b'8' => {
                    return if strcmp(name.add(6), c"80".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Blosum80
                    };
                }
                b'9' => {
                    return if strcmp(name.add(6), c"90".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Blosum90
                    };
                }
                _ => {
                    return null();
                }
            }
        }
        if case <= 1 {
            if s_ncbism_starts_with(name, c"pam".as_ptr()) == 0 {
                return null();
            }
            match *name.add(3) as u8 {
                b'2' => {
                    return if strcmp(name.add(3), c"250".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Pam250
                    };
                }
                b'3' => {
                    return if strcmp(name.add(3), c"30".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Pam30
                    };
                }
                b'7' => {
                    return if strcmp(name.add(3), c"70".as_ptr()) != 0 {
                        null()
                    } else {
                        &raw const NCBISM_Pam70
                    };
                }
                _ => {}
            }
        }
        if case <= 2 {
            if s_ncbism_starts_with(name, c"identity".as_ptr()) == 0 {
                return null();
            }
            return &raw const NCBISM_Identity;
        }
        return null();
    }
}
