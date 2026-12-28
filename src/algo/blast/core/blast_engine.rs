//! Port of `include/algo/blast/core/blast_engine.h` and `src/algo/blast/core/blast_engine.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, SSeqRange};
use crate::algo::blast::core::blast_diagnostics::{BlastGappedStats, BlastUngappedStats};
use crate::algo::blast::core::blast_extend::{BlastInitHitList, Blast_ExtendWord};
use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_hits::BlastHSPList;
use crate::algo::blast::core::blast_parameters::{BlastExtensionParameters, BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::BlastQueryInfo;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::na_ungapped::MapperWordHits;
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_engine.h =====

/// Gapped extension function pointer type
pub type BlastGetGappedScoreType = Option<unsafe extern "C" fn(EBlastProgramType, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut BLAST_SequenceBlk, *mut BlastGapAlignStruct, *const BlastScoringParameters, *const BlastExtensionParameters, *const BlastHitSavingParameters, *const BlastInitialWordParameters, *mut BlastInitHitList, *mut *mut BlastHSPList, *mut BlastGappedStats, *mut Boolean) -> i16>;

/// Word finder function pointer type
pub type BlastWordFinderType = Option<unsafe extern "C" fn(*mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut LookupTableWrap, *mut *mut i32, *const BlastInitialWordParameters, *mut Blast_ExtendWord, *mut BlastOffsetPair, i32, *mut BlastInitHitList, *mut BlastUngappedStats) -> i16>;

/// Short read mapper function pointer type
pub type JumperGappedType = Option<unsafe extern "C" fn(*mut BLAST_SequenceBlk, *mut BLAST_SequenceBlk, *mut BlastQueryInfo, *mut LookupTableWrap, *const BlastInitialWordParameters, *const BlastScoringParameters, *const BlastHitSavingParameters, *mut BlastOffsetPair, *mut MapperWordHits, i32, *mut BlastGapAlignStruct, *mut BlastInitHitList, *mut *mut BlastHSPList, *mut BlastUngappedStats, *mut BlastGappedStats) -> i16>;

// ===== src/algo/blast/core/blast_engine.c =====

pub const kBlastMajorVersion: i32 = 2;

pub const kBlastMinorVersion: i32 = 17;

pub const kBlastPatchVersion: i32 = 0;

/// Structure to be passed to s_BlastSearchEngineCore, containing pointers
/// to various preallocated structures and arrays.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastCoreAuxStruct {
    /// Structure for keeping track of diagonal
    /// information for initial word matches
    pub ewp: *mut Blast_ExtendWord,
    /// Word finder function pointer
    pub word_finder: BlastWordFinderType,
    /// Gapped extension function
    /// pointer
    pub get_gapped_score: BlastGetGappedScoreType,
    /// Word finder and gapped extension
    /// for mapping short reads
    pub jumper_gapped: JumperGappedType,
    /// Placeholder for HSPs after
    /// ungapped extension
    pub init_hitlist: *mut BlastInitHitList,
    /// Array of offset pairs for initial seeds.
    pub offset_pairs: *mut BlastOffsetPair,
    pub mapper_wordhits: *mut MapperWordHits,
    /// Placeholder for translated subject
    /// sequences
    pub translation_buffer: *mut u8,
    /// Translation table for forward strand
    pub translation_table: *mut u8,
    /// Translation table for reverse
    /// strand
    pub translation_table_rc: *mut u8,
}

/// Structure used for subject sequence split
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectSplitStruct {
    /// backup of original sequence
    pub sequence: *mut u8,
    /// full sequence range
    pub full_range: SSeqRange,
    /// backup of original sequence range
    pub seq_ranges: *mut SSeqRange,
    /// backup of original number of items in seq_ranges
    pub num_seq_ranges: i32,
    /// number of seq_range allocated for subject
    pub allocated: i32,
    /// sequence ranges for hard masking
    pub hard_ranges: *mut SSeqRange,
    /// number of hard masking ranges
    pub num_hard_ranges: i32,
    /// the current hard masking range index
    pub hm_index: i32,
    /// sequence ranges for soft masking
    pub soft_ranges: *mut SSeqRange,
    /// number of soft masking ranges
    pub num_soft_ranges: i32,
    /// the current soft masking range index
    pub sm_index: i32,
    /// the offset of current chunk
    pub offset: i32,
    /// the offset of next chunk
    pub next: i32,
}

pub const SUBJECT_SPLIT_DONE: i16 = 0;

pub const SUBJECT_SPLIT_OK: i16 = 1;

pub const SUBJECT_SPLIT_NO_RANGE: i16 = 2;
