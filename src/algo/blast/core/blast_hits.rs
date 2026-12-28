//! Port of `include/algo/blast/core/blast_hits.h` and `src/algo/blast/core/blast_hits.c` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::gapinfo::GapEditScript;
use crate::algo::blast::core::jumper::{JumperEditsBlock, SequenceOverhangs};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_hits.h =====

/// Keeps prelim_hitlist_size and HitSavingOptions
/// together, mostly for use by hspstream.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SBlastHitsParameters {
    /// number of hits saved during preliminary
    /// part of search.
    pub prelim_hitlist_size: i32,
    /// number of HSPs to save per db sequence.
    pub hsp_num_max: i32,
}

/// One sequence segment within an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeg {
    /// Translation frame
    pub frame: i16,
    /// Start of hsp
    pub offset: i32,
    /// End of hsp
    pub end: i32,
    /// Where the gapped extension started.
    pub gapped_start: i32,
}

/// In PHI BLAST: information about pattern match in a given HSP.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SPHIHspInfo {
    /// Index of query pattern occurrence for this HSP.
    pub index: i32,
    /// Length of this pattern occurrence in subject.
    pub length: i32,
}

/// Mapping information for an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPMappingInfo {
    /// Information about mismatches and gaps, used
    /// for mapping short reads
    pub edits: *mut JumperEditsBlock,
    /// Two subject bases before the alignment in the four
    /// least significant bits and flags in most significat
    /// bits (for RNA-seq mapping)
    pub left_edge: u8,
    /// < Same as above for subject bases after the alignment
    /// (for RNA-seq mapping)
    pub right_edge: u8,
    /// Additional information about this HSP
    pub flags: i32,
    /// Unaligned subject subsequence
    pub subject_overhangs: *mut SequenceOverhangs,
}

/// Structure holding all information about an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSP {
    /// This HSP's raw score
    pub score: i32,
    /// Number of identical base pairs in this HSP
    pub num_ident: i32,
    /// Bit score, calculated from score
    pub bit_score: f64,
    /// This HSP's e-value
    pub evalue: f64,
    /// Query sequence info.
    pub query: BlastSeg,
    /// Subject sequence info.
    pub subject: BlastSeg,
    /// Context number of query
    pub context: i32,
    /// ALL gapped alignment is here
    pub gap_info: *mut GapEditScript,
    /// How many HSP's are linked together for sum
    /// statistics evaluation? If unset (0), this HSP is
    /// not part of a linked set, i.e. value 0 is treated
    /// the same way as 1.
    pub num: i32,
    /// which mode of composition
    /// adjustment was used; relevant
    /// only for blastp and tblastn
    pub comp_adjustment_method: i16,
    /// In PHI BLAST, information about this pattern
    /// match.
    pub pat_info: *mut SPHIHspInfo,
    pub num_positives: i32,
    pub map_info: *mut BlastHSPMappingInfo,
}

/// The structure to hold all HSPs for a given sequence after the gapped
///  alignment.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPList {
    /// The ordinal id of the subject sequence this HSP list is for
    pub oid: i32,
    /// Index of the query which this HSPList corresponds to.
    /// Set to 0 if not applicable
    pub query_index: i32,
    /// Array of pointers to individual HSPs
    pub hsp_array: *mut *mut BlastHSP,
    /// Number of HSPs saved
    pub hspcnt: i32,
    /// The allocated size of the hsp_array
    pub allocated: i32,
    /// The maximal number of HSPs allowed to be saved
    pub hsp_max: i32,
    /// Is reallocation of the hsp_array allowed?
    pub do_not_reallocate: Boolean,
    /// Smallest e-value for HSPs in this list. Filled after
    /// e-values are calculated. Necessary because HSPs are
    /// sorted by score, but highest scoring HSP may not have
    /// the lowest e-value if sum statistics is used.
    pub best_evalue: f64,
}

/// The structure to contain all BLAST results for one query sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHitList {
    /// Filled size of the HSP lists array
    pub hsplist_count: i32,
    /// Maximal allowed size of the HSP lists array
    pub hsplist_max: i32,
    /// Highest of the best e-values among the HSP
    /// lists
    pub worst_evalue: f64,
    /// The lowest of the best scores among the HSP lists
    pub low_score: i32,
    /// Is this hit list already heapified?
    pub heapified: Boolean,
    /// Array of HSP lists for individual
    /// database hits
    pub hsplist_array: *mut *mut BlastHSPList,
    /// Number of allocated HSP list arrays.
    pub hsplist_current: i32,
    /// Number of similar hits for the query (for mapping)
    pub num_hits: i32,
}

/// The structure to contain all BLAST results, for multiple queries
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPResults {
    /// Number of query sequences
    pub num_queries: i32,
    /// Array of results for individual
    /// query sequences
    pub hitlist_array: *mut *mut BlastHitList,
}

/// By how much should the chunks of a subject sequence overlap if it is
/// too long and has to be split
pub const DBSEQ_CHUNK_OVERLAP: i32 = 100;

// ===== src/algo/blast/core/blast_hits.c =====

/// Maximal diagonal distance between HSP starting offsets, within which HSPs
/// from search of different chunks of subject sequence are considered for
/// merging.
pub const OVERLAP_DIAG_CLOSE: i32 = 10;

/// Auxiliary structure for sorting HSPs
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SHspWrap {
    /// The HSPList to which this HSP belongs
    pub hsplist: *mut BlastHSPList,
    /// HSP described by this structure
    pub hsp: *mut BlastHSP,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPwOid {
    pub hsp: *mut BlastHSP,
    pub oid: i32,
}
