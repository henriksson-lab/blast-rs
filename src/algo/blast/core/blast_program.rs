//! Port of `include/algo/blast/core/blast_program.h` and `src/algo/blast/core/blast_program.c` (NCBI BLAST+ 2.17.0).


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
