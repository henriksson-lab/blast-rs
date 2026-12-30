//! Port of `include/algo/blast/core/blast_program.h` and `src/algo/blast/core/blast_program.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, TRUE};

// ===== include/algo/blast/core/blast_program.h =====

/// This bit is on if the query is protein
pub const PROTEIN_QUERY_MASK: i32 = 0x1<<0;

/// This bit is on if the subject is protein
pub const PROTEIN_SUBJECT_MASK: i32 = 0x1<<1;

/// This bit is on if the query is nucleotide
pub const NUCLEOTIDE_QUERY_MASK: i32 = 0x1<<2;

/// This bit is on if the subject is nucleotide
pub const NUCLEOTIDE_SUBJECT_MASK: i32 = 0x1<<3;

/// This bit is on if the query is translated
pub const TRANSLATED_QUERY_MASK: i32 = 0x1<<4;

/// This bit is on if the subject is translated
pub const TRANSLATED_SUBJECT_MASK: i32 = 0x1<<5;

/// This bit is on if the query is a PSSM (PSI-BLAST)
pub const PSSM_QUERY_MASK: i32 = 0x1<<6;

/// This bit is on if the subject is a PSSM (RPS-BLAST)
pub const PSSM_SUBJECT_MASK: i32 = 0x1<<7;

/// This bit is on if the query includes a pattern (PHI-BLAST)
pub const PATTERN_QUERY_MASK: i32 = 0x1<<8;

/// This bit is on for fast mapping of short reads
pub const MAPPING_MASK: i32 = 0x1<<9;

/// Defines the engine's notion of the different applications of the BLAST
/// algorithm
pub type EBlastProgramType = u32;
pub const eBlastTypeBlastp: EBlastProgramType = (PROTEIN_QUERY_MASK as u32) | (PROTEIN_SUBJECT_MASK as u32);
pub const eBlastTypeBlastn: EBlastProgramType = (NUCLEOTIDE_QUERY_MASK as u32) | (NUCLEOTIDE_SUBJECT_MASK as u32);
pub const eBlastTypeBlastx: EBlastProgramType = (NUCLEOTIDE_QUERY_MASK as u32) | (PROTEIN_SUBJECT_MASK as u32) | (TRANSLATED_QUERY_MASK as u32);
pub const eBlastTypeTblastn: EBlastProgramType = (PROTEIN_QUERY_MASK as u32) | (NUCLEOTIDE_SUBJECT_MASK as u32) | (TRANSLATED_SUBJECT_MASK as u32);
pub const eBlastTypeTblastx: EBlastProgramType = (NUCLEOTIDE_QUERY_MASK as u32) | (NUCLEOTIDE_SUBJECT_MASK as u32) | (TRANSLATED_QUERY_MASK as u32) | (TRANSLATED_SUBJECT_MASK as u32);
pub const eBlastTypePsiBlast: EBlastProgramType = (PSSM_QUERY_MASK as u32) | eBlastTypeBlastp;
pub const eBlastTypePsiTblastn: EBlastProgramType = (PSSM_QUERY_MASK as u32) | eBlastTypeTblastn;
pub const eBlastTypeRpsBlast: EBlastProgramType = (PSSM_SUBJECT_MASK as u32) | eBlastTypeBlastp;
pub const eBlastTypeRpsTblastn: EBlastProgramType = (PSSM_SUBJECT_MASK as u32) | eBlastTypeBlastx;
pub const eBlastTypePhiBlastp: EBlastProgramType = (PATTERN_QUERY_MASK as u32) | eBlastTypeBlastp;
pub const eBlastTypePhiBlastn: EBlastProgramType = (PATTERN_QUERY_MASK as u32) | eBlastTypeBlastn;
pub const eBlastTypeMapping: EBlastProgramType = eBlastTypeBlastn | (MAPPING_MASK as u32);
pub const eBlastTypeUndefined: EBlastProgramType = 0x0;

/// Convert an arbitrary integer to true/false
macro_rules! SAFE_CAST_INT_TO_BOOLEAN {
    ($p:expr) => {
        if $p != 0 { TRUE } else { FALSE }
    };
}

/// Classify query sequence
pub unsafe extern "C-unwind" fn blast_query_is_protein(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PROTEIN_QUERY_MASK as u32)
}

/// Returns true if the query is nucleotide
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_query_is_nucleotide(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & NUCLEOTIDE_QUERY_MASK as u32)
}

/// Returns true if the query is PSSM
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_query_is_pssm(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PSSM_QUERY_MASK as u32)
}

/// Classify subject sequence
pub unsafe extern "C-unwind" fn blast_subject_is_protein(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PROTEIN_SUBJECT_MASK as u32)
}

/// Returns true if the subject is nucleotide
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_subject_is_nucleotide(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & NUCLEOTIDE_SUBJECT_MASK as u32)
}

/// Returns true if the subject is PSSM
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_subject_is_pssm(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PSSM_SUBJECT_MASK as u32)
}

/// Handle translated searches
pub unsafe extern "C-unwind" fn blast_query_is_translated(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & TRANSLATED_QUERY_MASK as u32)
}

/// Returns true if the subject is translated
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_subject_is_translated(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & TRANSLATED_SUBJECT_MASK as u32)
}

/// Handle special programs
pub unsafe extern "C-unwind" fn blast_program_is_psi_blast(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PSSM_QUERY_MASK as u32)
}

/// Returns true if program is PHI-BLAST (i.e.: involves a pattern)
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_program_is_phi_blast(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PATTERN_QUERY_MASK as u32)
}

/// Returns true if program is RPS-BLAST (i.e.: involves a PSSM as subject)
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_program_is_rps_blast(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PSSM_SUBJECT_MASK as u32)
}

pub unsafe extern "C-unwind" fn blast_program_is_mapping(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & MAPPING_MASK as u32)
}

pub unsafe extern "C-unwind" fn blast_query_is_pattern(p: EBlastProgramType) -> Boolean {
    SAFE_CAST_INT_TO_BOOLEAN!(p & PATTERN_QUERY_MASK as u32)
}

pub unsafe extern "C-unwind" fn blast_program_is_nucleotide(p: EBlastProgramType) -> Boolean {
    (blast_query_is_nucleotide(p) != 0 && blast_subject_is_nucleotide(p) != 0 &&
        blast_query_is_translated(p) == 0 && blast_subject_is_translated(p) == 0) as Boolean
}

/// Returns true if program is not undefined
/// @param p program type [in]
pub unsafe extern "C-unwind" fn blast_program_is_valid(p: EBlastProgramType) -> Boolean {
    match p {
        eBlastTypeBlastp
        | eBlastTypeBlastn
        | eBlastTypeBlastx
        | eBlastTypeTblastn
        | eBlastTypeTblastx
        | eBlastTypePsiBlast
        | eBlastTypePsiTblastn
        | eBlastTypeRpsBlast
        | eBlastTypeRpsTblastn
        | eBlastTypePhiBlastp
        | eBlastTypePhiBlastn
        | eBlastTypeMapping => TRUE,
        _ => FALSE,
    }
}
