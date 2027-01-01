//! Port of `include/algo/blast/core/blast_options.h` and `src/algo/blast/core/blast_options.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use std::ffi::CString;
use crate::algo::blast::composition_adjustment::composition_constants::{eCompositionBasedStats, eNoCompositionBasedStats};
use crate::algo::blast::core::blast_def::{EBlastStage, ePrelimSearch};
use crate::algo::blast::core::blast_filter::blast_filtering_options_from_string;
use crate::algo::blast::core::blast_hits::DBSEQ_CHUNK_OVERLAP;
use crate::algo::blast::core::blast_message::{BLASTERR_INVALIDPARAM, BLASTERR_OPTION_PROGRAM_INVALID, BLASTERR_OPTION_VALUE_INVALID, Blast_Message, blast_message_write, eBlastSevError, eBlastSevWarning, kBlastMessageNoContext};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_mapping, blast_program_is_nucleotide, blast_program_is_phi_blast, blast_program_is_rps_blast, blast_query_is_pattern, blast_query_is_pssm, blast_query_is_translated, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePhiBlastn, eBlastTypePhiBlastp, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastn, eBlastTypeTblastx};
use crate::algo::blast::core::blast_seg::{kSegHicut, kSegLocut, kSegWindow};
use crate::algo::blast::core::blast_stat::{blast_check_reward_penalty_scores, blast_karlin_blk_gapped_load_from_tables, blast_print_allowed_values, blast_print_matrix_message};
use crate::algo::blast::core::blast_util::blast_str_to_upper;
use crate::algo::blast::core::c_array::{CArray, CText, TextRef, text_ptr};
use crate::algo::blast::core::hspfilter_besthit::{kBestHit_OverhangMax, kBestHit_OverhangMin, kBestHit_ScoreEdgeMax, kBestHit_ScoreEdgeMin};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, INT4_MAX, MAX, TRUE};

// ===== include/algo/blast/core/blast_options.h =====

/// "window" between hits to trigger an extension.
/// default window (all protein searches)
pub const BLAST_WINDOW_SIZE_PROT: i32 = 40;

/// default window size (blastn)
pub const BLAST_WINDOW_SIZE_NUCL: i32 = 0;

/// default window size
/// (contiguous megablast)
pub const BLAST_WINDOW_SIZE_MEGABLAST: i32 = 0;

/// default window size
/// (discontiguous megablast)
pub const BLAST_WINDOW_SIZE_DISC: i32 = 40;

/// default scan range (blastn)
pub const BLAST_SCAN_RANGE_NUCL: i32 = 0;

/// length of word to trigger an extension.
/// default word size (all protein searches)
pub const BLAST_WORDSIZE_PROT: i32 = 3;

/// default word size (blastn)
pub const BLAST_WORDSIZE_NUCL: i32 = 11;

/// default word size (contiguous
/// megablast; for discontig megablast
/// the word size is explicitly
/// overridden)
pub const BLAST_WORDSIZE_MEGABLAST: i32 = 28;

/// default word size for mapping rna-seq
/// to a genome
pub const BLAST_WORDSIZE_MAPPER: i32 = 18;

/// Default matrix name: BLOSUM62
pub const BLAST_DEFAULT_MATRIX: &core::ffi::CStr = c"BLOSUM62";

/// cost for the existence of a gap.
/// default gap open penalty (all
/// protein searches)
pub const BLAST_GAP_OPEN_PROT: i32 = 11;

/// default gap open penalty (blastn)
pub const BLAST_GAP_OPEN_NUCL: i32 = 5;

/// default gap open penalty (megablast
/// with greedy gapped alignment)
pub const BLAST_GAP_OPEN_MEGABLAST: i32 = 0;

pub const BLAST_GAP_OPEN_MAPPER: i32 = 0;

/// cost to extend a gap.
/// default gap open penalty (all
/// protein searches)
pub const BLAST_GAP_EXTN_PROT: i32 = 1;

/// default gap open penalty (blastn)
pub const BLAST_GAP_EXTN_NUCL: i32 = 2;

/// default gap open penalty (megablast)
/// with greedy gapped alignment)
pub const BLAST_GAP_EXTN_MEGABLAST: i32 = 0;

pub const BLAST_GAP_EXTN_MAPPER: i32 = 4;

/// neighboring word score thresholds; a threshold of zero
///  means that only query and subject words that match exactly
///  will go into the BLAST lookup table when it is generated
/// default neighboring threshold
/// (blastp and for rpsblast at RPS-BLAST
/// database creation time)
pub const BLAST_WORD_THRESHOLD_BLASTP: i32 = 11;

pub const BLAST_WORD_THRESHOLD_BLASTP_FAST: i32 = 20;

pub const BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_6: i32 = 21;

pub const BLAST_WORD_THRESHOLD_BLASTP_WD_SZ_7: f64 = 20.25;

/// default threshold (blastn)
pub const BLAST_WORD_THRESHOLD_BLASTN: i32 = 0;

/// default threshold (blastx)
pub const BLAST_WORD_THRESHOLD_BLASTX: i32 = 12;

/// default neighboring threshold
/// (tblastn/rpstblastn)
pub const BLAST_WORD_THRESHOLD_TBLASTN: i32 = 13;

/// default threshold (tblastx)
pub const BLAST_WORD_THRESHOLD_TBLASTX: i32 = 13;

/// default threshold (megablast)
pub const BLAST_WORD_THRESHOLD_MEGABLAST: i32 = 0;

/// default dropoff for ungapped extension; ungapped extensions
///  will stop when the score for the extension has dropped from
///  the current best score by at least this much
/// ungapped dropoff score for all
/// searches except blastn
pub const BLAST_UNGAPPED_X_DROPOFF_PROT: i32 = 7;

/// ungapped dropoff score for
/// blastn (and megablast)
pub const BLAST_UNGAPPED_X_DROPOFF_NUCL: i32 = 20;

/// default dropoff for preliminary gapped extensions
/// default dropoff (all protein-
/// based gapped extensions)
pub const BLAST_GAP_X_DROPOFF_PROT: i32 = 15;

/// default dropoff for non-greedy
/// nucleotide gapped extensions
pub const BLAST_GAP_X_DROPOFF_NUCL: i32 = 30;

/// default dropoff for greedy
/// nucleotide gapped extensions
pub const BLAST_GAP_X_DROPOFF_GREEDY: i32 = 25;

/// default dropoff for tblastx
pub const BLAST_GAP_X_DROPOFF_TBLASTX: i32 = 0;

/// default bit score that will trigger gapped extension
/// default bit score that will trigger
/// a gapped extension for all protein-
/// based searches
pub const BLAST_GAP_TRIGGER_PROT: f64 = 22.0;

/// default bit score that will trigger
/// a gapped extension for blastn
pub const BLAST_GAP_TRIGGER_NUCL: f64 = 27.0;

/// default dropoff for the final gapped extension with traceback
/// default dropoff (all protein-
/// based gapped extensions)
pub const BLAST_GAP_X_DROPOFF_FINAL_PROT: i32 = 25;

/// default dropoff for nucleotide
/// gapped extensions)
pub const BLAST_GAP_X_DROPOFF_FINAL_NUCL: i32 = 100;

/// default dropoff for tblastx
pub const BLAST_GAP_X_DROPOFF_FINAL_TBLASTX: i32 = 0;

/// default reward and penalty (only applies to blastn/megablast)
/// default nucleotide mismatch score
pub const BLAST_PENALTY: i32 = -3;

/// default nucleotide match score
pub const BLAST_REWARD: i32 = 1;

pub const BLAST_PENALTY_MAPPER: i32 = -4;

pub const BLAST_REWARD_MAPPER: i32 = 1;

/// Default parameters for saving hits
/// by default, alignments whose expect
/// value exceeds this number are discarded
pub const BLAST_EXPECT_VALUE: f64 = 10.0;

/// Number of database sequences to save hits
/// for
pub const BLAST_HITLIST_SIZE: i32 = 500;

/// Defaults for PSI-BLAST and DELTA-BLAST options
/// Inclusion threshold for PSI BLAST
pub const PSI_INCLUSION_ETHRESH: f64 = 0.002;

/// Pseudo-count constant for PSI-BLAST
pub const PSI_PSEUDO_COUNT_CONST: i32 = 0;

/// Inclusion threshold for DELTA-BLAST
pub const DELTA_INCLUSION_ETHRESH: f64 = 0.05;

/// Default genetic code for query and/or database
/// Use the standard genetic code for converting
/// groups of three nucleotide bases to protein
/// letters
pub const BLAST_GENETIC_CODE: i32 = 1;

/// Default max frequency for a database word. Words with higher frequency
/// will be masked in the lookup table.
pub const MAX_DB_WORD_COUNT_MAPPER: i32 = 30;

/// Default maximum insert size: distance on the subject between reads that
/// belong to a pair, for spliced and non-spliced alignments
pub const MAGICBLAST_MAX_INSERT_SIZE_SPLICED: i32 = 1000000;

pub const MAGICBLAST_MAX_INSERT_SIZE_NONSPLICED: i32 = 100000;

/// Types of the lookup table
pub type ELookupTableType = u32;
/// megablast lookup table (includes both
/// contiguous and discontiguous megablast)
pub const eMBLookupTable: ELookupTableType = 0;
/// lookup table for blastn with small query
pub const eSmallNaLookupTable: ELookupTableType = eMBLookupTable + 1;
/// blastn lookup table
pub const eNaLookupTable: ELookupTableType = eSmallNaLookupTable + 1;
/// standard protein (blastp) lookup table
pub const eAaLookupTable: ELookupTableType = eNaLookupTable + 1;
/// compressed alphabet (blastp) lookup table
pub const eCompressedAaLookupTable: ELookupTableType = eAaLookupTable + 1;
/// protein lookup table specialized for phi-blast
pub const ePhiLookupTable: ELookupTableType = eCompressedAaLookupTable + 1;
/// nucleotide lookup table for phi-blast
pub const ePhiNaLookupTable: ELookupTableType = ePhiLookupTable + 1;
/// RPS lookup table (rpsblast and rpstblastn)
pub const eRPSLookupTable: ELookupTableType = ePhiNaLookupTable + 1;
/// use database index as a lookup structure
pub const eIndexedMBLookupTable: ELookupTableType = eRPSLookupTable + 1;
/// use when some volumes are searched with index and
/// some are not
pub const eMixedMBLookupTable: ELookupTableType = eIndexedMBLookupTable + 1;
/// used for 16-base words
pub const eNaHashLookupTable: ELookupTableType = eMixedMBLookupTable + 1;

/// Options needed to construct a lookup table
/// Also needed: query sequence and query length.
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct LookupTableOptions {
    /// Score threshold for putting words in a lookup table
    /// (fractional values are allowed, and could be
    /// important if there is scaling involved)
    pub threshold: f64,
    /// What kind of lookup table to construct?
    pub lut_type: ELookupTableType,
    /// Determines the size of the lookup table
    pub word_size: i32,
    /// Length of the discontiguous words
    pub mb_template_length: i32,
    /// Type of a discontiguous word template
    pub mb_template_type: i32,
    /// PHI-BLAST pattern
    pub phi_pattern: Option<CText>,
    /// indicates blastn, blastp, etc.
    pub program_number: EBlastProgramType,
    /// number of words to skip after collecting each word
    pub stride: u32,
    /// scan the database and include only words that appear
    /// in the database between 1 and 9 times
    /// (currently implemented only for MB lookuptable
    /// and lookup table word size 16)
    pub db_filter: Boolean,
    /// words with larger frequency in the database
    /// will be masked in the lookup table, if the
    /// db_filter optoion is on
    pub max_db_word_count: u8,
}

/// Options for dust algorithm, applies only to nucl.-nucl. comparisons.
///  value of less than zero means default value will be applied.
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct SDustOptions {
    pub level: i32,
    pub window: i32,
    /// min distance to link segments.
    pub linker: i32,
}

/// Options for SEG algorithm, applies only to protein-protein comparisons.
///  value of less than zero means default value will be applied.
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct SSegOptions {
    /// initial window to trigger further work.
    pub window: i32,
    pub locut: f64,
    pub hicut: f64,
}

pub const kDefaultRepeatFilterDb: &core::ffi::CStr = c"repeat/repeat_9606";

/// Filtering options for organsim specific repeats filtering.
/// Currently this consist of only the db name but could be expanded
/// in the future to include other types of filtering or other options.
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct SRepeatFilterOptions {
    /// Nucleotide database for mini BLAST search.
    pub database: Option<CText>,
}

/// Filtering options for organism-specific filtering with Window
/// Masker.  The taxid and filename are alternative means of choosing
/// which Window Masker database to use.
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct SWindowMaskerOptions {
    /// Select masking database for this TaxID.
    pub taxid: i32,
    /// Use winmasker database at this location.
    pub database: Option<CText>,
}

/// Filtering options for mapping next-generation sequences
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct SReadQualityOptions {
    /// Fraction of ambiguous bases
    pub frac_ambig: f64,
    /// Dimer entropy
    pub entropy: i32,
}

/// All filtering options
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct SBlastFilterOptions {
    /// mask query only for lookup table creation
    pub mask_at_hash: Boolean,
    /// low-complexity filtering for nucleotides.
    pub dust_options: Option<Box<SDustOptions>>,
    /// low-complexity filtering for proteins sequences
    /// (includes translated nucleotides).
    pub seg_options: Option<Box<SSegOptions>>,
    /// for organism specific repeat filtering.
    pub repeat_filter_options: Option<Box<SRepeatFilterOptions>>,
    /// organism specific filtering with window masker.
    pub window_masker_options: Option<Box<SWindowMaskerOptions>>,
    /// quality filtering for mapping next-generation sequences
    pub read_quality_options: Option<Box<SReadQualityOptions>>,
}

/// Options required for setting up the query sequence
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct QuerySetUpOptions {
    /// structured options for all filtering
    /// offered from algo/blast/core for BLAST.
    pub filtering_options: Option<Box<SBlastFilterOptions>>,
    /// DEPRECATED, filtering options above.
    pub filter_string: Option<CText>,
    /// In blastn: which strand to search: 1 = forward;
    /// 2 = reverse; 3 = both
    pub strand_option: u8,
    /// Genetic code to use for translation,
    /// [t]blastx only
    pub genetic_code: i32,
}

/// Options needed for initial word finding and processing
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastInitialWordOptions {
    /// Score in bits for starting gapped extension
    pub gap_trigger: f64,
    /// Maximal allowed distance between 2 hits in case 2
    /// hits are required to trigger the extension
    pub window_size: i32,
    /// Maximal number of gaps allowed between 2 hits
    pub scan_range: i32,
    /// X-dropoff value (in bits) for the ungapped
    /// extension
    pub x_dropoff: f64,
    /// indicates blastn, blastp, etc.
    pub program_number: EBlastProgramType,
}

/// The algorithm to be used for preliminary
///  gapped extensions
pub type EBlastPrelimGapExt = u32;
/// standard affine gapping
pub const eDynProgScoreOnly: EBlastPrelimGapExt = 0;
/// Greedy extension (megaBlast)
pub const eGreedyScoreOnly: EBlastPrelimGapExt = eDynProgScoreOnly + 1;
/// Jumper extension (mapping)
pub const eJumperWithTraceback: EBlastPrelimGapExt = eGreedyScoreOnly + 1;
/// Score-only smith-waterman
pub const eSmithWatermanScoreOnly: EBlastPrelimGapExt = eJumperWithTraceback + 1;

/// The algorithm to be used for final gapped
///  extensions with traceback
pub type EBlastTbackExt = u32;
/// standard affine gapping
pub const eDynProgTbck: EBlastTbackExt = 0;
/// Greedy extension (megaBlast)
pub const eGreedyTbck: EBlastTbackExt = eDynProgTbck + 1;
/// Smith-waterman finds optimal scores, then
/// ALIGN_EX to find alignment.
pub const eSmithWatermanTbck: EBlastTbackExt = eGreedyTbck + 1;
/// Smith-waterman to find all alignments
pub const eSmithWatermanTbckFull: EBlastTbackExt = eSmithWatermanTbck + 1;

/// Options used for gapped extension
///  These include:
///  a. Penalties for various types of gapping;
///  b. Drop-off values for the extension algorithms tree exploration;
///  c. Parameters identifying what kind of extension algorithm(s) should
///     be used.
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastExtensionOptions {
    /// X-dropoff value for gapped extension (in bits)
    pub gap_x_dropoff: f64,
    /// X-dropoff value for the final gapped
    /// extension (in bits)
    pub gap_x_dropoff_final: f64,
    /// type of preliminary gapped extension (normally) for calculating
    /// score.
    pub e_prelim_gap_ext: EBlastPrelimGapExt,
    /// type of traceback extension.
    pub e_tback_ext: EBlastTbackExt,
    /// mode of compositional adjustment to use;
    /// if zero then compositional adjustment is
    /// not used
    pub composition_based_stats: i32,
    /// Indicates unified P values to be used in blastp or tblastn
    pub unified_p: i32,
    /// Maximum number of mismatches allowed for Jumper
    pub max_mismatches: i32,
    /// Widnow for counting mismatches for Jumper
    pub mismatch_window: i32,
    /// Use chaining for fast approximate gapped extension
    pub chaining: Boolean,
    /// indicates blastn, blastp, etc.
    pub program_number: EBlastProgramType,
}

/// Options for the Best Hit HSP collection algorithm
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastHSPBestHitOptions {
    pub overhang: f64,
    pub score_edge: f64,
}

/// Options for the HSP culling algorithm
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastHSPCullingOptions {
    /// Maximum number of hits per area of query.
    pub max_hits: i32,
}

#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastHSPSubjectBestHitOptions {
    pub max_range_diff: u32,
}

/// Structure containing the HSP filtering/writing options
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct BlastHSPFilteringOptions {
    /// Best Hit algorithm
    pub best_hit: Option<Box<BlastHSPBestHitOptions>>,
    /// < when to apply the best hit algorithm
    pub best_hit_stage: EBlastStage,
    /// culling algorithm
    pub culling_opts: Option<Box<BlastHSPCullingOptions>>,
    /// < when to apply the culling algorithm
    pub culling_stage: EBlastStage,
    /// Subject Culling
    pub subject_besthit_opts: Option<Box<BlastHSPSubjectBestHitOptions>>,
}

/// Options used when evaluating and saving hits
///  These include:
///  a. Restrictions on the number of hits to be saved;
///  b. Restrictions on the quality and positions of hits to be saved;
///  c. Parameters used to evaluate the quality of hits.
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct BlastHitSavingOptions {
    /// The expect value cut-off threshold for an HSP, or
    /// a combined hit if sum statistics is used
    pub expect_value: f64,
    /// The (raw) score cut-off threshold
    pub cutoff_score: i32,
    /// Coefficients x100 for the raw score cut-off
    /// threshold as a function of query length:
    /// x[0] + x[1] * query_length
    pub cutoff_score_fun: [i32; 2],
    /// The percent identity cut-off threshold
    pub percent_identity: f64,
    /// Maximum number of mismatches and gaps
    pub max_edit_distance: i32,
    /// Maximal number of database sequences to return
    /// results for
    pub hitlist_size: i32,
    /// Maximal number of HSPs to save for one database
    /// sequence
    pub hsp_num_max: i32,
    /// Maximal total number of HSPs to keep
    pub total_hsp_limit: i32,
    /// If the query range of an HSP is contained in
    /// at least this many higher-scoring HSPs, throw
    /// away the HSP as redundant (turned off if zero)
    pub culling_limit: i32,
    /// Only keep the highest scoring HSP when more than
    /// one HSP overlaps the same region of the query by
    /// more than or equal to mask_level %. -RMH-
    pub mask_level: i32,
    /// Merge all these in a structure for clarity?
    /// Force sum statistics to be used to combine HSPs,
    /// TRUE by default for all ungapped searches and translated
    /// gapped searches (except RPS-BLAST)
    pub do_sum_stats: Boolean,
    /// The longest distance between HSPs allowed for
    /// combining via sum statistics with uneven gaps
    pub longest_intron: i32,
    /// /
    /// optional minimum alignment length; alignments
    /// not at least this long are discarded
    pub min_hit_length: i32,
    /// How many diagonals separate a hit from a substantial alignment
    /// before it's not blocked out. Must be > 0 to be used.
    pub min_diag_separation: i32,
    /// indicates blastn, blastp, etc.
    pub program_number: EBlastProgramType,
    /// Contains options to configure the HSP filtering/writering structures
    /// If not set, the default HSP filtering strategy is used.
    pub hsp_filt_opt: Option<Box<BlastHSPFilteringOptions>>,
    /// Low-score option.  Do not pass ungapped alignments on for later processing if
    /// the hitlist is already full of other alignments unless the ungapped aligment
    /// is above the fraction X of the least significant database match.
    /// zero should turn this off.
    pub low_score_perc: f64,
    /// Min query coverage hsp percentage
    pub query_cov_hsp_perc: f64,
    /// Used by default hsp filtering strategy, num of best hsps to keep per subject
    /// seq for each query. Note that hsp_num_max should be used only to reduce memory footprint,
    /// it does not guarantee best hsp per query due to query concatenation
    /// Queries are paired reads, for mapping
    pub max_hsps_per_subject: i32,
    /// Splice HSPs for each query (for mapping RNA-Seq to a genome)
    pub paired: Boolean,
    pub splice: Boolean,
}

/// Scoring options block
///  Used to produce the BlastScoreBlk structure
///  This structure may be needed for lookup table construction (proteins only),
///  and for evaluating alignments.
#[repr(C)]
#[derive(Clone, Default, PartialEq)]
pub struct BlastScoringOptions {
    /// Name of the matrix containing all scores: needed for
    /// finding neighboring words
    pub matrix: Option<CText>,
    /// Directory path to where matrices are stored.
    pub matrix_path: Option<CText>,
    /// Reward for a match
    pub reward: i16,
    /// Penalty for a mismatch
    pub penalty: i16,
    /// gap-free search if FALSE
    pub gapped_calculation: Boolean,
    /// Use cross_match-like complexity
    /// adjustment on raw scores. -RMH-
    pub complexity_adjusted_scoring: Boolean,
    /// Extra penalty for starting a gap
    pub gap_open: i32,
    /// Penalty for each gap residue
    pub gap_extend: i32,
    /// only blastx and tblastn (When query & subj are diff)
    /// Should out-of-frame gapping be used in a translated
    /// search?
    pub is_ooframe: Boolean,
    /// Penalty for shifting a frame in out-of-frame
    /// gapping
    pub shift_pen: i32,
    /// indicates blastn, blastp, etc.
    pub program_number: EBlastProgramType,
}

/// Options for setting up effective lengths and search spaces.
/// The values are those the user has specified to override the real sizes.
#[repr(C)]
#[derive(Clone, Default)]
pub struct BlastEffectiveLengthsOptions {
    /// Database length to be used for statistical
    /// calculations
    pub db_length: i64,
    /// Number of database sequences to be used for
    /// statistical calculations
    pub dbseq_num: i32,
    /// Number of elements in searchsp_eff, this must be
    /// equal to the number of contexts in the search
    pub num_searchspaces: i32,
    /// Search space to be used for statistical
    /// calculations (one such per query context)
    pub searchsp_eff: Option<CArray<i64>>,
}

/// Options used in protein BLAST only (PSI, PHI, RPS and translated BLAST)
///  Some of these possibly should be transfered elsewhere
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct PSIBlastOptions {
    /// Pseudocount constant. Needed for the computing the PSSM residue
    /// frequencies
    pub pseudo_count: i32,
    /// Minimum evalue for inclusion in PSSM calculation. Needed for the
    /// conversion of Seq-align into a multiple sequence alignment and for
    /// composition based statistics
    pub inclusion_ethresh: f64,
    /// If set to TRUE, use the best alignment when multiple HSPs are found
    /// in a query-subject alignment (i.e.: HSP with the lowest e-value), else
    /// use all HSPs in a query-subject alignment. This option does not apply to
    /// the PSSM engine, it applies to the processing of pairwise sequence
    /// alignments to build a multiple sequence alignment structure
    /// @sa CPsiBlastInputData (to be implemented)
    pub use_best_alignment: Boolean,
    /// Compatibility option for the NCBI's structure group (note
    /// nsg_ prefix, stands for NCBI's structure group). When set to true, the
    /// PSSM engine will function in the same way the C toolkit PSSM engine did
    /// in the structure group's cddumper application. This option should be
    /// set to FALSE by default as it enables the following behavior in the
    /// PSSM engine:
    /// <pre>
    /// 1) Ignores the query sequence (on certain stages of PSSM creation only)
    /// 2) Skips validation of multiple sequence alignment data
    /// 3) Disables assertions and validation in _PSICheckSequenceWeights
    /// 4) If no aligned sequences are provided in the multiple sequence
    /// alignment, NULL PSSM frequency ratios are returned and the PSSM is built
    /// based on the underlying substitution matrix.
    /// </pre>
    /// Do not set this to TRUE unless you know what you are doing.
    pub nsg_compatibility_mode: Boolean,
    /// Scaling factor as used in IMPALA to do the matrix rescaling. Default
    /// value of 1.0 means not to use it. Makemat/formatrpsdb set this value to
    /// 100 by default, Kappa_RedoAlignmentCore uses 32. Provided so that the
    /// NCBI structure group can create scaled PSSMs as the output of the PSSM
    /// engine. Do not change this unless you know what you are doing.
    pub impala_scaling_factor: f64,
    /// This turns off a validation for the multiple sequence alignment in the
    /// PSSM engine for unaligned positions. Needed when a multiple sequence
    /// alignment is provided on the command line (e.g.: -in_msa option).
    pub ignore_unaligned_positions: Boolean,
}

/// Options used to create the ReadDBFILE structure
///  Include database name and various information for restricting the database
///  to a subset.
#[repr(C)]
#[derive(Clone, Copy, Default, PartialEq)]
pub struct BlastDatabaseOptions {
    /// Genetic code to use for translation,
    /// tblast[nx] only
    pub genetic_code: i32,
}

/// Types of filtering options.
pub type EFilterOptions = u32;
/// low-complexity for proteins.
pub const eSeg: EFilterOptions = 0;
/// low-complexity for nucleotides.
pub const eDust: EFilterOptions = eSeg + 1;
/// Repeat filtering for nucleotides.
pub const eRepeats: EFilterOptions = eDust + 1;
/// Repeat and dust filtering for nucleotides.
pub const eDustRepeats: EFilterOptions = eRepeats + 1;
/// no filtering at all.
pub const eEmpty: EFilterOptions = eDustRepeats + 1;

pub const DEFAULT_SUBJECT_BESTHIT_PROT_MAX_RANGE_DIFF: i32 = 3;

pub const DEFAULT_SUBJECT_BESTHIT_NUCL_MAX_RANGE_DIFF: i32 = 3;

// ===== src/algo/blast/core/blast_options.c =====

pub const kPSSM_NoImpalaScaling: f64 = 1.0;

/// Declared in blast_def.h as extern const.
pub const kDustLevel: i32 = 20;

pub const kDustWindow: i32 = 64;

pub const kDustLinker: i32 = 1;

/// Allocates memory for SDustOptions, fills in defaults.
/// @param dust_options options that are being returned [in|out]
/// @return zero on sucess
pub extern "C-unwind" fn s_dust_options_new(dust_options: &mut Option<Box<SDustOptions>>) -> i16 {
    *dust_options = Some(Box::new(SDustOptions { level: kDustLevel, window: kDustWindow, linker: kDustLinker }));

    0
}

/// Allocates memory for SSegOptions, fills in defaults. [in|out]
/// @param seg_options options that are being returned [in|out]
/// @return zero on sucess
pub extern "C-unwind" fn s_seg_options_new(seg_options: &mut Option<Box<SSegOptions>>) -> i16 {
    *seg_options = Some(Box::new(SSegOptions { window: kSegWindow, locut: kSegLocut, hicut: kSegHicut }));

    0
}

/// Allocates memory for SWindowMaskerOptions, fills in defaults.
/// @param winmask_options options that are being returned [in|out]
/// @return zero on sucess
pub extern "C-unwind" fn s_window_masker_options_new(winmask_options: &mut Option<Box<SWindowMaskerOptions>>) -> i16 {
    *winmask_options = Some(Box::new(SWindowMaskerOptions { taxid: 0, database: None }));
    0
}

/// Allocates memory for SRepeatFilterOptions, fills in defaults.
/// @param repeat_options options that are being returned [in|out]
/// @return zero on sucess
pub extern "C-unwind" fn s_repeat_filter_options_new(repeat_options: &mut Option<Box<SRepeatFilterOptions>>) -> i16 {
    *repeat_options = Some(Box::new(SRepeatFilterOptions { database: Some(kDefaultRepeatFilterDb.into()) }));

    0
}

/// Resets name of db for repeat filtering.
/// @param repeat_options already allocated options constaining field to be reset [in|out]
/// @param dbname name of the database(s) [in]
/// @return zero on sucess
pub extern "C-unwind" fn s_repeat_filter_options_reset_db(
    repeat_options: &mut Option<Box<SRepeatFilterOptions>>,
    db: Option<TextRef>,
) -> i16 {
    let mut status: i16 = 0;

    if repeat_options.is_none() {
        status = s_repeat_filter_options_new(repeat_options);
    }

    if let Some(repeat_options) = repeat_options {
        repeat_options.database = db.map(|db| db.get().into());
    }

    status
}

/// Resets name of db for window masker filtering.
/// @param winmask_options options block constaining field to be reset [in|out]
/// @param dbname name of the database(s) [in]
/// @return zero on sucess
pub extern "C-unwind" fn s_window_masker_options_reset_db(
    winmask_options: &mut Option<Box<SWindowMaskerOptions>>,
    db: Option<TextRef>,
) -> i16 {
    let mut status: i16 = 0;

    if winmask_options.is_none() {
        status = s_window_masker_options_new(winmask_options);
    }

    if let Some(winmask_options) = winmask_options {
        winmask_options.database = db.map(|db| db.get().into());
    }

    status
}

/// Allocates memory for SReadQualityOptions, fills in defaults.
/// @param read_quality_ptions options that are being returned [in|out]
/// @return zero on sucess
pub extern "C-unwind" fn s_read_quality_options_new(
    read_quality_options: &mut Option<Box<SReadQualityOptions>>,
) -> i16 {
    *read_quality_options = Some(Box::new(SReadQualityOptions { frac_ambig: 0.5, entropy: 16 }));

    0
}

/// Allocates memory for SBlastFilterOptions and
/// @param filter_options options that are being returned [in|out]
/// @param type specify either dust or seg (now) with EFilterOptions [in]
/// @return zero on sucess
pub extern "C-unwind" fn s_blast_filter_options_new(
    filter_options: &mut Option<Box<SBlastFilterOptions>>,
    type_: EFilterOptions,
) -> i16 {
    let mut options = Box::<SBlastFilterOptions>::default();

    if type_ == eSeg {
        s_seg_options_new(&mut options.seg_options);
    }
    if type_ == eDust || type_ == eDustRepeats {
        s_dust_options_new(&mut options.dust_options);
    }
    if type_ == eRepeats || type_ == eDustRepeats {
        s_repeat_filter_options_new(&mut options.repeat_filter_options);
    }
    *filter_options = Some(options);

    0
}

/// Merges together two sets of dust options, choosing the most non-default one.
///
/// @param opt1 first set to be merged [in]
/// @param opt2 second set to be merged [in]
/// @return the merged options.
pub extern "C-unwind" fn s_merge_dust_options(
    opt1: Option<&SDustOptions>,
    opt2: Option<&SDustOptions>,
) -> Option<Box<SDustOptions>> {
    let mut options: Option<Box<SDustOptions>> = None;

    if opt1.is_none() && opt2.is_none() {
        return None;
    }

    s_dust_options_new(&mut options);
    let retval = options.as_deref_mut()?;

    match (opt1, opt2) {
        (Some(opt1), None) => {
            retval.level = opt1.level;
            retval.window = opt1.window;
            retval.linker = opt1.linker;
        }
        (None, Some(opt2)) => {
            retval.level = opt2.level;
            retval.window = opt2.window;
            retval.linker = opt2.linker;
        }
        (Some(opt1), Some(opt2)) => {
            retval.level = if opt1.level != kDustLevel { opt1.level } else { opt2.level };
            retval.window = if opt1.window != kDustWindow { opt1.window } else { opt2.window };
            retval.linker = if opt1.linker != kDustLinker { opt1.linker } else { opt2.linker };
        }
        (None, None) => {}
    }

    options
}

/// Merges together two sets of SEG options, choosing the most non-default one.
///
/// @param opt1 first set to be merged [in]
/// @param opt2 second set to be merged [in]
/// @return the merged options.
pub extern "C-unwind" fn s_merge_seg_options(
    opt1: Option<&SSegOptions>,
    opt2: Option<&SSegOptions>,
) -> Option<Box<SSegOptions>> {
    let mut options: Option<Box<SSegOptions>> = None;

    if opt1.is_none() && opt2.is_none() {
        return None;
    }

    s_seg_options_new(&mut options);
    let retval = options.as_deref_mut()?;

    match (opt1, opt2) {
        (Some(opt1), None) => {
            retval.window = opt1.window;
            retval.locut = opt1.locut;
            retval.hicut = opt1.hicut;
        }
        (None, Some(opt2)) => {
            retval.window = opt2.window;
            retval.locut = opt2.locut;
            retval.hicut = opt2.hicut;
        }
        (Some(opt1), Some(opt2)) => {
            retval.window = if opt1.window != kSegWindow { opt1.window } else { opt2.window };
            retval.locut = if opt1.locut != kSegLocut { opt1.locut } else { opt2.locut };
            retval.hicut = if opt1.hicut != kSegHicut { opt1.hicut } else { opt2.hicut };
        }
        (None, None) => {}
    }

    options
}

/// Merges together two sets of repeat filter options, choosing the most non-default one.
///
/// @param opt1 first set to be merged [in]
/// @param opt2 second set to be merged [in]
/// @return the merged options.
pub extern "C-unwind" fn s_merge_repeat_options(
    opt1: Option<&SRepeatFilterOptions>,
    opt2: Option<&SRepeatFilterOptions>,
) -> Option<Box<SRepeatFilterOptions>> {
    let mut retval: Option<Box<SRepeatFilterOptions>> = None;

    /* TODO : handle different db's. */
    let src = opt2.or(opt1)?;

    s_repeat_filter_options_new(&mut retval);
    s_repeat_filter_options_reset_db(&mut retval, src.database.as_ref().map(CText::as_text));
    retval
}

/// Merges together two sets of window masker options, choosing the most non-default one.
///
/// @param opt1 first set to be merged [in]
/// @param opt2 second set to be merged [in]
/// @return the merged options.
pub extern "C-unwind" fn s_merge_window_masker_options(
    opt1: Option<&SWindowMaskerOptions>,
    opt2: Option<&SWindowMaskerOptions>,
) -> Option<Box<SWindowMaskerOptions>> {
    let mut retval: Option<Box<SWindowMaskerOptions>> = None;

    let have1 = opt1.filter(|o| o.database.is_some() || o.taxid != 0);
    let have2 = opt2.filter(|o| o.database.is_some() || o.taxid != 0);

    // If we have data structures with some kind of content, prefer
    // structure 2 as repeat filter options do.
    let src = have2.or(have1)?;

    s_window_masker_options_new(&mut retval);
    s_window_masker_options_reset_db(&mut retval, src.database.as_ref().map(CText::as_text));
    if let Some(retval) = &mut retval {
        retval.taxid = src.taxid;
    }

    retval
}

/// Merges two sets of options together, taking the non-default one as preferred.  if
/// both are non-default then one or the other is taken.
/// @param combined object that is returned [in|out]
/// @param opt1 first set of options [in]
/// @param opt2 second set of options [in]
/// @return zero on success.
pub extern "C-unwind" fn s_blast_filter_options_merge(
    combined: &mut Option<Box<SBlastFilterOptions>>,
    opt1: Option<&SBlastFilterOptions>,
    opt2: Option<&SBlastFilterOptions>,
) -> i16 {
    *combined = None;

    if opt1.is_none() && opt2.is_none() {
        return 0;
    }

    let status: i16 = s_blast_filter_options_new(combined, eEmpty);
    let Some(retval) = combined else {
        return status;
    };

    if opt1.is_some_and(|o| o.mask_at_hash != 0) || opt2.is_some_and(|o| o.mask_at_hash != 0) {
        retval.mask_at_hash = TRUE;
    }

    retval.dust_options = s_merge_dust_options(
        opt1.and_then(|o| o.dust_options.as_deref()),
        opt2.and_then(|o| o.dust_options.as_deref()),
    );
    retval.seg_options = s_merge_seg_options(
        opt1.and_then(|o| o.seg_options.as_deref()),
        opt2.and_then(|o| o.seg_options.as_deref()),
    );
    retval.repeat_filter_options = s_merge_repeat_options(
        opt1.and_then(|o| o.repeat_filter_options.as_deref()),
        opt2.and_then(|o| o.repeat_filter_options.as_deref()),
    );
    retval.window_masker_options = s_merge_window_masker_options(
        opt1.and_then(|o| o.window_masker_options.as_deref()),
        opt2.and_then(|o| o.window_masker_options.as_deref()),
    );

    0
}

/// Queries whether no masking is required
/// @param filter_options the object to be queried [in]
/// @return TRUE if no filtering is required or argument is NULL, FALSE
/// otherwise
pub extern "C-unwind" fn s_blast_filter_options_no_filtering(
    filter_options: Option<&SBlastFilterOptions>,
) -> Boolean {
    let Some(filter_options) = filter_options else {
        return TRUE;
    };

    (filter_options.dust_options.is_none()
        && filter_options.seg_options.is_none()
        && filter_options.repeat_filter_options.is_none()
        && filter_options.window_masker_options.is_none()) as Boolean
}

/// Queries whether masking should be done only for the lookup table or for the entire search.
/// @param filter_options the object to be queried [in]
/// @return TRUE or FALSE, FALSE if filter_options is NULL.
pub extern "C-unwind" fn s_blast_filter_options_mask_at_hash(
    filter_options: Option<&SBlastFilterOptions>,
) -> Boolean {
    filter_options.map_or(FALSE, |o| o.mask_at_hash)
}

/// Validates filter options to ensure that program and options are consistent
/// and that options have valid values.
/// @param program_number Program number (blastn, blastp, etc.) [in]
/// @param filter_options options to add to [in]
/// @param blast_message error or warning (optional) [out]
/// @return zero on success
pub fn s_blast_filter_options_validate(
    program_number: EBlastProgramType,
    filter_options: Option<&SBlastFilterOptions>,
    blast_message: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let status: i16 = 0;

    let Some(filter_options) = filter_options else {
        blast_message_write(
            blast_message,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"SBlastFilterOptionsValidate: NULL filter_options",
        );
        return BLASTERR_INVALIDPARAM as i16;
    };

    if let Some(repeat_filter_options) = &filter_options.repeat_filter_options {
        if program_number != eBlastTypeBlastn && program_number != eBlastTypeMapping {
            if blast_message.is_some() {
                blast_message_write(
                    blast_message,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"SBlastFilterOptionsValidate: Repeat filtering only supported with blastn",
                );
            }
            return BLASTERR_OPTION_PROGRAM_INVALID as i16;
        }
        if repeat_filter_options.database.as_ref().is_none_or(|db| db.is_empty()) {
            if blast_message.is_some() {
                blast_message_write(
                    blast_message,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"SBlastFilterOptionsValidate: No repeat database specified for repeat filtering",
                );
            }
            return BLASTERR_INVALIDPARAM as i16;
        }
    }

    if filter_options.dust_options.is_some() {
        if program_number != eBlastTypeBlastn && program_number != eBlastTypeMapping {
            if blast_message.is_some() {
                blast_message_write(
                    blast_message,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"SBlastFilterOptionsValidate: Dust filtering only supported with blastn",
                );
            }
            return BLASTERR_OPTION_PROGRAM_INVALID as i16;
        }
    }

    if filter_options.seg_options.is_some() {
        if program_number == eBlastTypeBlastn && program_number != eBlastTypeMapping {
            if blast_message.is_some() {
                blast_message_write(
                    blast_message,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"SBlastFilterOptionsValidate: SEG filtering is not supported with blastn",
                );
            }
            return BLASTERR_OPTION_PROGRAM_INVALID as i16;
        }
    }

    status
}

/// Allocate memory for QuerySetUpOptions and fill with default values.
/// @param options The options that have are being returned [out]
pub extern "C-unwind" fn blast_query_set_up_options_new(options: &mut Option<Box<QuerySetUpOptions>>) -> i16 {
    let mut status: i16 = 0;

    let mut new = Box::<QuerySetUpOptions>::default();

    new.genetic_code = BLAST_GENETIC_CODE;

    /* @todo the code below should be deprecated */
    status = s_blast_filter_options_new(&mut new.filtering_options, eEmpty);

    *options = Some(new);

    status
}

/// Fill non-default contents of the QuerySetUpOptions.
/// @param options The options structure [in] [out]
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param filter_string Parsable string of filtering options [in]
/// @param strand_option which strand to search [in]
pub extern "C-unwind" fn blast_fill_query_set_up_options(
    options: &mut QuerySetUpOptions,
    program: EBlastProgramType,
    filter_string: Option<TextRef>,
    strand_option: u8,
) -> i16 {
    let mut status: i16 = 0;

    if strand_option != 0
        && (program == eBlastTypeBlastn
            || program == eBlastTypePhiBlastn
            || program == eBlastTypeBlastx
            || program == eBlastTypeTblastx
            || program == eBlastTypeMapping)
    {
        options.strand_option = strand_option;
    }

    if filter_string.is_some() {
        /* Free whatever filter string has been set before. */
        options.filter_string = None;
        /* Free whatever filtering options have been set. */
        options.filtering_options = None;
        /* Parse the filter_string for options, do not save the string. */
        status = blast_filtering_options_from_string(
            program,
            filter_string,
            &mut options.filtering_options,
            None,
        );
    }
    status
}

/// Allocate memory for BlastInitialWordOptions and fill with default values.
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param options The options that have are being returned [out]
pub extern "C-unwind" fn blast_initial_word_options_new(
    program: EBlastProgramType,
    options: &mut Option<Box<BlastInitialWordOptions>>,
) -> i16 {
    let mut new = Box::<BlastInitialWordOptions>::default();

    if blast_program_is_nucleotide(program) == 0 {
        /*program != eBlastTypeBlastn &&
        program != eBlastTypePhiBlastn */
        /* protein-protein options. */
        new.window_size = BLAST_WINDOW_SIZE_PROT;
        new.x_dropoff = BLAST_UNGAPPED_X_DROPOFF_PROT as f64;
        new.gap_trigger = BLAST_GAP_TRIGGER_PROT;
    } else {
        new.window_size = BLAST_WINDOW_SIZE_NUCL;
        new.scan_range = BLAST_SCAN_RANGE_NUCL;
        new.gap_trigger = BLAST_GAP_TRIGGER_NUCL;
        new.x_dropoff = BLAST_UNGAPPED_X_DROPOFF_NUCL as f64;
    }

    new.program_number = program;

    *options = Some(new);

    0
}

/// Validate correctness of the initial word options.
/// @param program_number Type of BLAST program [in]
/// @param options Initial word options [in]
/// @param blast_msg Describes any validation problems found [out]
/// @return Validation status
pub fn blast_initial_word_options_validate(
    program_number: EBlastProgramType,
    options: &BlastInitialWordOptions,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    /* PHI-BLAST has no ungapped extension phase.  Megablast may not have it,
    but generally does now. */
    if program_number != eBlastTypeBlastn
        && program_number != eBlastTypeMapping
        && blast_program_is_phi_blast(program_number) == 0
        && options.x_dropoff <= 0.0
    {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"x_dropoff must be greater than zero",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if program_number == eBlastTypeBlastn && options.scan_range != 0 && options.window_size == 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"off_diagonal_range is only useful in 2-hit algorithm",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    0
}

/// Fill non-default values in the BlastInitialWordOptions structure.
/// @param options The options structure [in] [out]
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param window_size Size of a largest window between 2 words for the two-hit
///                    version [in]
/// @param xdrop_ungapped The value of the X-dropoff for ungapped extensions [in]
pub extern "C-unwind" fn blast_fill_initial_word_options(
    options: &mut BlastInitialWordOptions,
    _program: EBlastProgramType,
    window_size: i32,
    xdrop_ungapped: f64,
) -> i16 {
    if window_size != 0 {
        options.window_size = window_size;
    }
    if xdrop_ungapped != 0.0 {
        options.x_dropoff = xdrop_ungapped;
    }

    0
}

/// Allocate memory for BlastExtensionOptions and fill with default values.
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param options The options that are being returned [out]
/// @param gapped The search is gapped [in]
pub extern "C-unwind" fn blast_extension_options_new(
    program: EBlastProgramType,
    options: &mut Option<Box<BlastExtensionOptions>>,
    gapped: Boolean,
) -> i16 {
    let mut new = Box::<BlastExtensionOptions>::default();

    if blast_program_is_nucleotide(program) == 0 {
        /* program != eBlastTypeBlastn &&
        program != eBlastTypePhiBlastn*/
        /* protein-protein options. */
        new.gap_x_dropoff = BLAST_GAP_X_DROPOFF_PROT as f64;
        new.gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_PROT as f64;
    } else {
        new.gap_x_dropoff = BLAST_GAP_X_DROPOFF_NUCL as f64;
        new.gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_NUCL as f64;
    }

    new.e_prelim_gap_ext = eDynProgScoreOnly;
    new.e_tback_ext = eDynProgTbck;
    new.composition_based_stats = eNoCompositionBasedStats as i32;

    /* @todo how to determine this for PSI-BLAST bootstrap run (i.e. when
     * program is blastp? */
    if gapped != 0 && (blast_query_is_pssm(program) != 0 && blast_subject_is_translated(program) == 0) {
        new.composition_based_stats = eCompositionBasedStats as i32;
    }

    new.max_mismatches = 5;
    new.mismatch_window = 10;
    new.program_number = program;

    *options = Some(new);

    0
}

/// Fill non-default values in the BlastExtensionOptions structure.
/// @param options The options structure [in] [out]
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param greedy In how many stages of the search greedy alignment is
///               used (values 0, 1, 2)? FIXME [in]
/// @param x_dropoff X-dropoff parameter value for preliminary gapped
///                  extensions [in]
/// @param x_dropoff_final X-dropoff parameter value for final gapped
///                        extensions with traceback [in]
/// @todo the greedy parameter to this function is tied to the blast_driver's
/// command line argument for greedy... couldn't this be EBlastPrelimGapExt?
pub extern "C-unwind" fn blast_fill_extension_options(
    options: &mut BlastExtensionOptions,
    program: EBlastProgramType,
    greedy: i32,
    x_dropoff: f64,
    x_dropoff_final: f64,
) -> i16 {
    if blast_program_is_nucleotide(program) != 0 {
        /*program == eBlastTypeBlastn || program == eBlastTypePhiBlastn*/
        if greedy != 0 {
            options.gap_x_dropoff = BLAST_GAP_X_DROPOFF_GREEDY as f64;
            options.gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_NUCL as f64;
            options.e_prelim_gap_ext = eGreedyScoreOnly;
            options.e_tback_ext = eGreedyTbck;
        } else {
            options.gap_x_dropoff = BLAST_GAP_X_DROPOFF_NUCL as f64;
            options.gap_x_dropoff_final = BLAST_GAP_X_DROPOFF_FINAL_NUCL as f64;
            options.e_prelim_gap_ext = eDynProgScoreOnly;
            options.e_tback_ext = eDynProgTbck;
        }
    }

    if blast_query_is_pssm(program) != 0 && blast_subject_is_translated(program) == 0 {
        options.composition_based_stats = eCompositionBasedStats as i32;
    }

    if x_dropoff != 0.0 {
        options.gap_x_dropoff = x_dropoff;
    }
    if x_dropoff_final != 0.0 {
        options.gap_x_dropoff_final = x_dropoff_final;
    } else {
        /* Final X-dropoff can't be smaller than preliminary X-dropoff */
        options.gap_x_dropoff_final = MAX(options.gap_x_dropoff_final, x_dropoff);
    }

    0
}

/// Validate contents of BlastExtensionOptions.
/// @param program_number Type of BLAST program [in]
/// @param options Options to be validated [in]
/// @param blast_msg Describes any validation problems found [out]
pub fn blast_extension_options_validate(
    program_number: EBlastProgramType,
    options: &BlastExtensionOptions,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    if program_number != eBlastTypeBlastn
        && program_number != eBlastTypeMapping
        && (options.e_prelim_gap_ext == eGreedyScoreOnly || options.e_tback_ext == eGreedyTbck)
    {
        blast_message_write(
            blast_msg,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"Greedy extension only supported for BLASTN",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    if options.e_prelim_gap_ext == eSmithWatermanScoreOnly
        && options.e_tback_ext != eSmithWatermanTbckFull
        || options.e_prelim_gap_ext != eSmithWatermanScoreOnly
            && options.e_tback_ext == eSmithWatermanTbckFull
    {
        blast_message_write(
            blast_msg,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"Score-only and traceback Smith-Waterman must both be specified",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    0
}

/// Allocate memory for BlastScoringOptions and fill with default values.
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param options The options that are being returned [out]
pub extern "C-unwind" fn blast_scoring_options_new(
    program_number: EBlastProgramType,
    options: &mut Option<Box<BlastScoringOptions>>,
) -> i16 {
    let mut new = Box::<BlastScoringOptions>::default();

    if blast_program_is_nucleotide(program_number) == 0 {
        /*program_number != eBlastTypeBlastn &&
        program_number != eBlastTypePhiBlastn*/
        /*protein-protein options.*/
        new.shift_pen = INT2_MAX;
        new.is_ooframe = FALSE;
        new.gap_open = BLAST_GAP_OPEN_PROT;
        new.gap_extend = BLAST_GAP_EXTN_PROT;
        new.matrix = Some(BLAST_DEFAULT_MATRIX.into());
    } else {
        /* nucleotide-nucleotide options. */
        new.penalty = BLAST_PENALTY as i16;
        new.reward = BLAST_REWARD as i16;
        /* This is correct except when greedy extension is used. In that case
        these values would have to be reset. */
        new.gap_open = BLAST_GAP_OPEN_NUCL;
        new.gap_extend = BLAST_GAP_EXTN_NUCL;
    }
    if program_number != eBlastTypeTblastx {
        new.gapped_calculation = TRUE;
    }
    new.program_number = program_number;
    /* By default cross_match-like complexity adjusted scoring is
    turned off.  RMBlastN is currently the only program to use this. -RMH */
    new.complexity_adjusted_scoring = FALSE;

    *options = Some(new);

    0
}

/// Fill non-default values in the BlastScoringOptions structure.
/// @param options The options structure [in] [out]
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param greedy_extension Is greedy extension algorithm used? [in]
/// @param penalty Mismatch penalty score (blastn only) [in]
/// @param reward Match reward score (blastn only) [in]
/// @param matrix Name of the BLAST matrix (all except blastn) [in]
/// @param gap_open Extra cost for opening a gap [in]
/// @param gap_extend Cost of a gap [in]
pub extern "C-unwind" fn blast_fill_scoring_options(
    options: &mut BlastScoringOptions,
    program_number: EBlastProgramType,
    greedy_extension: Boolean,
    penalty: i32,
    reward: i32,
    matrix: Option<TextRef>,
    gap_open: i32,
    gap_extend: i32,
) -> i16 {
    if blast_program_is_nucleotide(program_number) == 0 {
        /*program_number != eBlastTypeBlastn &&
        program_number != eBlastTypePhiBlastn*/
        /* protein-protein options. */
        /* If matrix name is not provided, keep the default "BLOSUM62" value filled in
        BlastScoringOptionsNew, otherwise reset it. */
        if matrix.is_some() {
            blast_scoring_options_set_matrix(options, matrix);
        }
    } else {
        /* nucleotide-nucleotide options. */
        if penalty != 0 {
            options.penalty = penalty as i16;
        }
        if reward != 0 {
            options.reward = reward as i16;
        }

        if greedy_extension != 0 {
            options.gap_open = BLAST_GAP_OPEN_MEGABLAST;
            options.gap_extend = BLAST_GAP_EXTN_MEGABLAST;
        } else {
            options.gap_open = BLAST_GAP_OPEN_NUCL;
            options.gap_extend = BLAST_GAP_EXTN_NUCL;
        }
    }
    if gap_open >= 0 {
        options.gap_open = gap_open;
    }
    if gap_extend >= 0 {
        options.gap_extend = gap_extend;
    }

    options.program_number = program_number;

    0
}

/// Validate contents of BlastScoringOptions.
/// @param program_number Type of BLAST program [in]
/// @param options Options to be validated [in]
/// @param blast_msg Describes any validation problems found [out]
pub fn blast_scoring_options_validate(
    program_number: EBlastProgramType,
    options: &BlastScoringOptions,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    if program_number == eBlastTypeTblastx && options.gapped_calculation != 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Gapped search is not allowed for tblastx",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    if blast_program_is_nucleotide(program_number) != 0 {
        /*program_number == eBlastTypeBlastn || program_number == eBlastTypePhiBlastn*/
        // A penalty/reward of 0/0 is a signal that this is rmblastn
        // which allows specification of penalties as positive integers.
        if !(options.penalty == 0 && options.reward == 0) {
            if options.penalty >= 0 {
                blast_message_write(
                    blast_msg,
                    eBlastSevWarning,
                    kBlastMessageNoContext,
                    c"BLASTN penalty must be negative",
                );
                return BLASTERR_OPTION_VALUE_INVALID as i16;
            }

            /* !!! this is temporary until there is jumper or mapping options handle */
            if false
                && options.gapped_calculation != 0
                && blast_program_is_mapping(program_number) == 0
                && blast_check_reward_penalty_scores(options.reward as i32, options.penalty as i32) == 0
            {
                blast_message_write(
                    blast_msg,
                    eBlastSevWarning,
                    kBlastMessageNoContext,
                    c"BLASTN reward/penalty combination not supported for gapped search",
                );
                return BLASTERR_OPTION_VALUE_INVALID as i16;
            }
        }

        if options.gapped_calculation != 0 && options.gap_open > 0 && options.gap_extend == 0 {
            blast_message_write(
                blast_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"BLASTN gap extension penalty cannot be 0",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    } else {
        if options.gapped_calculation != 0 && blast_program_is_rps_blast(program_number) == 0 {
            let std_matrix_only: Boolean =
                (program_number != eBlastTypeBlastp && program_number != eBlastTypeTblastn) as Boolean;
            let matrix = text_ptr(&options.matrix);
            // SAFETY: the name of the matrix is a string or null, and the messages are strings from malloc()
            let message = unsafe {
                let status: i16 = blast_karlin_blk_gapped_load_from_tables(
                    null_mut(),
                    options.gap_open,
                    options.gap_extend,
                    matrix,
                    std_matrix_only,
                );
                CText::from_raw(if status == 1 {
                    blast_print_matrix_message(matrix, std_matrix_only)
                } else if status == 2 {
                    blast_print_allowed_values(matrix, options.gap_open, options.gap_extend)
                } else {
                    null_mut()
                })
            };
            if let Some(buffer) = message {
                blast_message_write(blast_msg, eBlastSevError, kBlastMessageNoContext, &buffer);
                return BLASTERR_OPTION_VALUE_INVALID as i16;
            }
        }
    }

    if program_number != eBlastTypeBlastx && program_number != eBlastTypeTblastn && options.is_ooframe != 0
    {
        blast_message_write(
            blast_msg,
            eBlastSevWarning,
            kBlastMessageNoContext,
            c"Out-of-frame only permitted for blastx and tblastn",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    0
}

/// Resets matrix name option. Automatically converts the name to upper case.
/// @param opts Options structure to update. [in] [out]
/// @param matrix_name New matrix name. If NULL, old matrix name is left
///                    as is. [in]
pub extern "C-unwind" fn blast_scoring_options_set_matrix(
    opts: &mut BlastScoringOptions,
    matrix_name: Option<TextRef>,
) -> i16 {
    if let Some(matrix_name) = matrix_name {
        /* Make it all upper case */
        opts.matrix = Some(matrix_name.get().to_bytes().to_ascii_uppercase()[..].into());
    }
    0
}

/// Allocate memory for BlastEffectiveLengthsOptions* and fill with
/// default values.
/// @param options The options that are being returned [out]
pub extern "C-unwind" fn blast_effective_lengths_options_new(
    options: &mut Option<Box<BlastEffectiveLengthsOptions>>,
) -> i16 {
    let new = Box::<BlastEffectiveLengthsOptions>::default();

    *options = Some(new);

    0
}

/// Return true if the search spaces is set for any of the queries in the
/// search
/// @param options The options to examine [in]
pub extern "C-unwind" fn blast_effective_lengths_options_is_search_space_set(
    options: Option<&BlastEffectiveLengthsOptions>,
) -> Boolean {
    options.and_then(|o| o.searchsp_eff.as_ref()).is_some_and(|spaces| spaces.iter().any(|&x| x != 0)) as Boolean
}

/// Fill the non-default values in the BlastEffectiveLengthsOptions structure.
/// @param options The options [in] [out]
/// @param dbseq_num Number of sequences in the database (if zero real value will be used) [in]
/// @param db_length Total length of the database (if zero real value will be used) [in]
/// @param *searchsp_eff Array of effective search spaces (the real value
///                   will be used for elements that are 0). If array
///                   contains one element, all contexts use this value.
///                   If array has multiple elements, the number must match
///                   the number of contexts in the search [in]
/// @param num_searchsp The number of elements in searchsp_eff [in]
pub fn blast_fill_effective_lengths_options(
    options: &mut BlastEffectiveLengthsOptions,
    dbseq_num: i32,
    db_length: i64,
    searchsp_eff: &[i64],
) -> i16 {
    if searchsp_eff.len() as i32 > options.num_searchspaces {
        options.num_searchspaces = searchsp_eff.len() as i32;
        options.searchsp_eff = Some(searchsp_eff.into());
    } else if let Some(spaces) = &mut options.searchsp_eff {
        for (to, &from) in spaces.iter_mut().zip(searchsp_eff) {
            *to = from;
        }
    }

    options.dbseq_num = dbseq_num;
    options.db_length = db_length;

    0
}

/// Allocate memory for lookup table options and fill with default values.
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param options The options that are being returned [out]
pub extern "C-unwind" fn lookup_table_options_new(
    program_number: EBlastProgramType,
    options: &mut Option<Box<LookupTableOptions>>,
) -> i16 {
    let mut new = Box::<LookupTableOptions>::default();

    'sw1: {
        /* C cases fall through: enter at `case` and run on until a break */
        let case: i32 = match program_number {
            eBlastTypeMapping => 0,
            eBlastTypeBlastn => 1,
            eBlastTypeRpsBlast | eBlastTypeRpsTblastn => 2,
            eBlastTypePhiBlastn => 3,
            eBlastTypePhiBlastp => 4,
            _ => 5,
        };
        if case <= 0 {
            new.max_db_word_count = MAX_DB_WORD_COUNT_MAPPER as u8;
        }
        if case <= 1 {
            /* Blastn default is megablast. */
            new.word_size = BLAST_WORDSIZE_MEGABLAST;
            new.lut_type = eMBLookupTable;
            break 'sw1;
        }
        if case <= 2 {
            new.word_size = BLAST_WORDSIZE_PROT;
            new.lut_type = eRPSLookupTable;

            if program_number == eBlastTypeRpsBlast {
                new.threshold = BLAST_WORD_THRESHOLD_BLASTP as f64;
            } else {
                new.threshold = BLAST_WORD_THRESHOLD_TBLASTN as f64;
            }
            break 'sw1;
        }
        if case <= 3 {
            new.lut_type = ePhiNaLookupTable;
            break 'sw1;
        }
        if case <= 4 {
            new.lut_type = ePhiLookupTable;
            break 'sw1;
        }
        new.word_size = BLAST_WORDSIZE_PROT;
        new.lut_type = eAaLookupTable;

        if program_number == eBlastTypeBlastp {
            new.threshold = BLAST_WORD_THRESHOLD_BLASTP as f64;
        } else if program_number == eBlastTypeBlastx {
            new.threshold = BLAST_WORD_THRESHOLD_BLASTX as f64;
        } else if program_number == eBlastTypeTblastn {
            new.threshold = BLAST_WORD_THRESHOLD_TBLASTN as f64;
        } else if program_number == eBlastTypeTblastx {
            new.threshold = BLAST_WORD_THRESHOLD_TBLASTX as f64;
        }
    }

    new.program_number = program_number;
    new.stride = 0;

    *options = Some(new);

    0
}

/// Allocate memory for lookup table options and fill with default values.
/// @param options The options [in] [out]
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param is_megablast Megablast (instead of blastn) if TRUE [in]
/// @param threshold Threshold value for finding neighboring words
/// (fractional values are allowed, though unless
/// the engine scales up alignment scores a fractional
/// threshold will be rounded down) [in]
/// @param word_size Number of matched residues in an initial word [in]
pub extern "C-unwind" fn blast_fill_lookup_table_options(
    options: &mut LookupTableOptions,
    program_number: EBlastProgramType,
    is_megablast: Boolean,
    threshold: f64,
    word_size: i32,
) -> i16 {
    if program_number == eBlastTypeBlastn {
        if is_megablast != 0 {
            options.lut_type = eMBLookupTable;
            options.word_size = BLAST_WORDSIZE_MEGABLAST;
        } else {
            options.lut_type = eNaLookupTable;
            options.word_size = BLAST_WORDSIZE_NUCL;
        }
    } else if program_number == eBlastTypeMapping {
        options.lut_type = eNaHashLookupTable;
        options.word_size = BLAST_WORDSIZE_MAPPER;
        options.max_db_word_count = MAX_DB_WORD_COUNT_MAPPER as u8;
    } else {
        options.lut_type = eAaLookupTable;
    }

    /* if the supplied threshold is negative, disable neighboring words */
    if threshold < 0.0 {
        options.threshold = 0.0;
    }

    /* if the supplied threshold is > 0, use it otherwise, use the default */
    if threshold > 0.0 {
        options.threshold = threshold;
    }

    if blast_program_is_rps_blast(program_number) != 0 {
        options.lut_type = eRPSLookupTable;
    }
    if word_size != 0 {
        options.word_size = word_size;
    }
    if (program_number == eBlastTypeTblastn
        || program_number == eBlastTypeBlastp
        || program_number == eBlastTypeBlastx)
        && word_size > 5
    {
        options.lut_type = eCompressedAaLookupTable;
    }

    0
}

/// Get thresholds for word-finding suggested by Stephen Altschul.
///
/// @param program_number Type of blast program: blastn, blastp, blastx,
///                      tblastn, tblastx) [in]
/// @param matrixName matrix, e.g., BLOSUM62 [in]
/// @param threshold returns suggested value [in|out]
/// @return zero on success
pub extern "C-unwind" fn blast_get_suggested_threshold(
    program_number: EBlastProgramType,
    matrix_name: Option<TextRef>,
    threshold: &mut f64,
) -> i16 {
    let k_b62_threshold: f64 = 11.0;

    if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
        return 0;
    }

    let Some(matrix_name) = matrix_name else {
        return BLASTERR_INVALIDPARAM as i16;
    };

    if matrix_name.is("BLOSUM62") {
        *threshold = k_b62_threshold;
    } else if matrix_name.is("BLOSUM45") {
        *threshold = 14.0;
    } else if matrix_name.is("BLOSUM62_20") {
        *threshold = 100.0;
    } else if matrix_name.is("BLOSUM80") {
        *threshold = 12.0;
    } else if matrix_name.is("PAM30") {
        *threshold = 16.0;
    } else if matrix_name.is("PAM70") {
        *threshold = 14.0;
    } else if matrix_name.is("IDENTITY") {
        *threshold = 27.0;
    } else {
        *threshold = k_b62_threshold;
    }

    if blast_subject_is_translated(program_number) == TRUE {
        *threshold += 2.0; /* Covers tblastn, tblastx, psi-tblastn rpstblastn. */
    } else if blast_query_is_translated(program_number) == TRUE {
        *threshold += 1.0;
    }

    0
}

/// Get window sizes for two hit algorithm suggested by Stephen Altschul.
///
/// @param program_number Type of blast program: blastn, blastp, blastx,
///                      tblastn, tblastx) [in]
/// @param matrixName matrix, e.g., BLOSUM62 [in]
/// @param window_size returns suggested value [in|out]
/// @return zero on success
pub extern "C-unwind" fn blast_get_suggested_window_size(
    program_number: EBlastProgramType,
    matrix_name: Option<TextRef>,
    window_size: &mut i32,
) -> i16 {
    let k_b62_windowsize: i32 = 40;

    if program_number == eBlastTypeBlastn || program_number == eBlastTypeMapping {
        return 0;
    }

    let Some(matrix_name) = matrix_name else {
        return BLASTERR_INVALIDPARAM as i16;
    };

    if matrix_name.is("BLOSUM62") {
        *window_size = k_b62_windowsize;
    } else if matrix_name.is("BLOSUM45") {
        *window_size = 60;
    } else if matrix_name.is("BLOSUM80") {
        *window_size = 25;
    } else if matrix_name.is("PAM30") {
        *window_size = 15;
    } else if matrix_name.is("PAM70") {
        *window_size = 20;
    } else {
        *window_size = k_b62_windowsize;
    }

    0
}

/// Validate options for the discontiguous word megablast
/// Word size must be 11 or 12; template length 16, 18 or 21;
/// template type 0, 1 or 2.
/// @param word_size Word size option [in]
/// @param template_length Discontiguous template length [in]
/// @param template_type Discontiguous template type [in]
/// @param blast_msg Used for storing error messages [in][out]
/// @return TRUE if options combination valid.
pub fn s_disc_word_options_validate(
    word_size: i32,
    template_length: u8,
    template_type: u8,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> Boolean {
    if template_length == 0 {
        return TRUE;
    }

    if word_size != 11 && word_size != 12 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Invalid discontiguous template parameters: word size must be either 11 or 12",
        );
        return FALSE;
    }

    if template_length != 16 && template_length != 18 && template_length != 21 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Invalid discontiguous template parameters: template length must be 16, 18, or 21",
        );
        return FALSE;
    }

    if template_type > 2 {
        /* should never fail coming from the C++ APIs as we represent these as
         * strings */
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Invalid discontiguous template parameters: template type must be 0, 1, or 2",
        );
        return FALSE;
    }

    TRUE
}

/// Validate LookupTableOptions.
/// @param program_number BLAST program [in]
/// @param options The options that have are being returned [in]
/// @param blast_msg Describes any validation problems found [out]
pub fn lookup_table_options_validate(
    program_number: EBlastProgramType,
    options: &LookupTableOptions,
    mut blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let k_phi_blast: Boolean = blast_program_is_phi_blast(program_number);

    if options.phi_pattern.is_some() && k_phi_blast == 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"PHI pattern can be specified only for blastp and blastn",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    /* For PHI BLAST, the subsequent word size tests are not needed. */
    if k_phi_blast != 0 {
        return 0;
    }

    if program_number != eBlastTypeBlastn
        && program_number != eBlastTypeMapping
        && blast_program_is_rps_blast(program_number) == 0
        && options.threshold <= 0.0
    {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Non-zero threshold required",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if options.word_size <= 0 {
        if blast_program_is_rps_blast(program_number) == 0 {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Word-size must be greater than zero",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    } else if blast_program_is_nucleotide(program_number) != 0
        && blast_query_is_pattern(program_number) == 0
        && options.word_size < 4
    {
        /*program_number == eBlastTypeBlastn*/
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Word-size must be 4 or greater for nucleotide comparison",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    } else if program_number == eBlastTypeBlastn && options.word_size > DBSEQ_CHUNK_OVERLAP {
        let buffer = CString::new(format!("Word-size must be less than or equal to {DBSEQ_CHUNK_OVERLAP}")).unwrap_or_default();
        blast_message_write(blast_msg, eBlastSevError, kBlastMessageNoContext, &buffer);
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    } else if program_number != eBlastTypeBlastn
        && program_number != eBlastTypeMapping
        && options.word_size > 4
    {
        if program_number == eBlastTypeBlastp
            || program_number == eBlastTypeTblastn
            || program_number == eBlastTypeBlastx
        {
            if options.word_size > 7 {
                blast_message_write(
                    blast_msg,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"Word-size must be less than 8 for a tblastn, blastp or blastx search",
                );
                return BLASTERR_OPTION_VALUE_INVALID as i16;
            }
        } else if program_number == eBlastTypePsiBlast && options.word_size > 4 {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Word-size must be less than 5 for psiblast",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        } else {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Word-size must be less than 6 for protein comparison",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    if program_number != eBlastTypeBlastn
        && program_number != eBlastTypeMapping
        && options.lut_type == eMBLookupTable
    {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Megablast lookup table only supported with blastn",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    if program_number == eBlastTypeBlastp
        || program_number == eBlastTypeTblastn
        || program_number == eBlastTypeBlastx
    {
        if options.word_size > 5 && options.lut_type != eCompressedAaLookupTable {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Blastp, Blastx or Tblastn with word size > 5 requires a compressed alphabet lookup table",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        } else if options.lut_type == eCompressedAaLookupTable
            && options.word_size != 5
            && options.word_size != 6
            && options.word_size != 7
        {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Compressed alphabet lookup table requires word size 5, 6 or 7",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    if blast_program_is_nucleotide(program_number) != 0
        && blast_query_is_pattern(program_number) == 0
        && options.mb_template_length > 0
    {
        /*program_number == eBlastTypeBlastn &&*/
        if s_disc_word_options_validate(
            options.word_size,
            options.mb_template_length as u8,
            options.mb_template_type as u8,
            blast_msg.as_deref_mut(),
        ) == 0
        {
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        } else if options.lut_type != eMBLookupTable {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Invalid lookup table type for discontiguous Mega BLAST",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    if blast_program_is_nucleotide(program_number) == 0 && options.db_filter != 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"The limit_lookup option can only be used for nucleotide searches",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if options.db_filter != 0 && options.word_size < 16 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"The limit_lookup option can only be used with word size >= 16",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    0
}

/// Allocate memory for BlastHitSavingOptions.
/// @param program Program number (blastn, blastp, etc.) [in]
/// @param options The options that are being returned [out]
/// @param gapped_calculation is this search gapped? [in]
pub extern "C-unwind" fn blast_hit_saving_options_new(
    program_number: EBlastProgramType,
    options: &mut Option<Box<BlastHitSavingOptions>>,
    gapped_calculation: Boolean,
) -> i16 {
    let mut new = Box::<BlastHitSavingOptions>::default();

    new.hitlist_size = BLAST_HITLIST_SIZE;
    new.expect_value = BLAST_EXPECT_VALUE;
    new.program_number = program_number;

    // Initialize mask_level parameter -RMH-
    new.mask_level = 101;

    /* By default, sum statistics is used for all translated searches
     * (except RPS BLAST), and for all ungapped searches.
     */
    if program_number == eBlastTypeRpsTblastn {
        new.do_sum_stats = FALSE;
    } else if gapped_calculation == 0
        || blast_query_is_translated(program_number) != 0
        || blast_subject_is_translated(program_number) != 0
    {
        new.do_sum_stats = TRUE;
    } else {
        new.do_sum_stats = FALSE;
    }

    new.max_edit_distance = INT4_MAX;

    *options = Some(new);

    0
}

/// Allocate memory for BlastHitSavingOptions.
/// @param options The options [in] [out]
/// @param evalue The expected value threshold [in]
/// @param hitlist_size How many database sequences to save per query? [in]
/// @param is_gapped is this a gapped alignment? [in]
/// @param culling_limit Number of higher-scoring HSPs that must contain
///                      the query range of an HSP before that HSP is declared
///                      to be redundant (ignored if zero) [in]
/// @param min_diag_separation Delete HSPs whose endpoints are at most this
///                       many diagonals from a higher-scoring HSP. If zero,
///                       delete HSPs whose query and subject ranges are
///                       enveloped by those of a higher-scoring HSP [in]
pub extern "C-unwind" fn blast_fill_hit_saving_options(
    options: &mut BlastHitSavingOptions,
    evalue: f64,
    hitlist_size: i32,
    _is_gapped: Boolean,
    culling_limit: i32,
    min_diag_separation: i32,
) -> i16 {
    if hitlist_size != 0 {
        options.hitlist_size = hitlist_size;
    }
    if evalue != 0.0 {
        options.expect_value = evalue;
    }
    if min_diag_separation != 0 {
        options.min_diag_separation = min_diag_separation;
    }
    options.culling_limit = culling_limit;
    options.hsp_filt_opt = None;
    options.max_edit_distance = INT4_MAX;

    0
}

/// Validate BlastHitSavingOptions
/// @param program_number BLAST program [in]
/// @param options The options that have are being returned [in]
/// @param blast_msg Describes any validation problems found [out]
pub fn blast_hit_saving_options_validate(
    program_number: EBlastProgramType,
    options: &BlastHitSavingOptions,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    if options.hitlist_size < 1 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"No hits are being saved",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if options.expect_value <= 0.0 && options.cutoff_score <= 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"expect value or cutoff score must be greater than zero",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if options.longest_intron != 0
        && program_number != eBlastTypeTblastn
        && program_number != eBlastTypePsiTblastn
        && program_number != eBlastTypeBlastx
        && program_number != eBlastTypeMapping
    {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Uneven gap linking of HSPs is allowed for blastx, tblastn, and psitblastn only",
        );
        return BLASTERR_OPTION_PROGRAM_INVALID as i16;
    }

    if options.culling_limit < 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"culling limit must be greater than or equal to zero",
        );
        return BLASTERR_OPTION_VALUE_INVALID as i16;
    }

    if let Some(hsp_filt_opt) = &options.hsp_filt_opt {
        if blast_hsp_filtering_options_validate(hsp_filt_opt) != 0 {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"HSP Filtering options invalid",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    0
}

/// Initialize default options for PSI BLAST
/// @param psi_options pointer to pointer where structure will be allocated [in]
/// @return 1 in case of memory allocation failure or if psi_options is NULL, 0
/// in case of success
pub extern "C-unwind" fn psi_blast_options_new(psi_options: &mut Option<Box<PSIBlastOptions>>) -> i16 {
    *psi_options = Some(Box::new(PSIBlastOptions {
        inclusion_ethresh: PSI_INCLUSION_ETHRESH,
        pseudo_count: PSI_PSEUDO_COUNT_CONST,
        use_best_alignment: TRUE,

        nsg_compatibility_mode: FALSE,
        impala_scaling_factor: kPSSM_NoImpalaScaling,
        ignore_unaligned_positions: FALSE,
    }));

    0
}

/// Validates the PSI BLAST options so that they have sane values.
/// @param psi_options structure to validate [in]
/// @param blast_msg Describes any validation problems found [out]
/// @return 0 on success 1 on failure
pub fn psi_blast_options_validate(
    psi_options: Option<&PSIBlastOptions>,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let mut retval: i16 = 1; /* assume failure */

    let Some(psi_options) = psi_options else {
        return retval;
    };

    if psi_options.pseudo_count < 0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Pseudo count must be greater than or equal to 0",
        );
        return retval;
    }

    if psi_options.inclusion_ethresh <= 0.0 {
        blast_message_write(
            blast_msg,
            eBlastSevError,
            kBlastMessageNoContext,
            c"Inclusion threshold must be greater than 0",
        );
        return retval;
    }

    retval = 0;
    retval
}

/// Allocates the BlastDatabase options structure and sets the default
/// database genetic code value (BLAST_GENETIC_CODE). Genetic code string in
/// ncbistdaa must be populated by client code
pub extern "C-unwind" fn blast_database_options_new(db_options: &mut Option<Box<BlastDatabaseOptions>>) -> i16 {
    *db_options = Some(Box::new(BlastDatabaseOptions { genetic_code: BLAST_GENETIC_CODE }));

    0
}

/// Initialize all the BLAST search options structures with the default
/// values.
/// @param blast_program Type of blast program: blastn, blastp, blastx,
///                      tblastn, tblastx) [in]
/// @param lookup_options Lookup table options [out]
/// @param query_setup_options Query options [out]
/// @param word_options Initial word processing options [out]
/// @param ext_options Extension options [out]
/// @param hit_options Hit saving options [out]
/// @param score_options Scoring options [out]
/// @param eff_len_options Effective length options [out]
/// @param protein_options Protein BLAST options [out]
/// @param db_options BLAST database options [out]
pub extern "C-unwind" fn blast_init_default_options(
    program_number: EBlastProgramType,
    lookup_options: &mut Option<Box<LookupTableOptions>>,
    query_setup_options: &mut Option<Box<QuerySetUpOptions>>,
    word_options: &mut Option<Box<BlastInitialWordOptions>>,
    ext_options: &mut Option<Box<BlastExtensionOptions>>,
    hit_options: &mut Option<Box<BlastHitSavingOptions>>,
    score_options: &mut Option<Box<BlastScoringOptions>>,
    eff_len_options: &mut Option<Box<BlastEffectiveLengthsOptions>>,
    psi_options: &mut Option<Box<PSIBlastOptions>>,
    db_options: &mut Option<Box<BlastDatabaseOptions>>,
) -> i16 {
    let mut status: i16;

    status = lookup_table_options_new(program_number, lookup_options);
    if status != 0 {
        return status;
    }

    status = blast_query_set_up_options_new(query_setup_options);
    if status != 0 {
        return status;
    }

    status = blast_initial_word_options_new(program_number, word_options);
    if status != 0 {
        return status;
    }

    status = blast_scoring_options_new(program_number, score_options);
    if status != 0 {
        return status;
    }

    let gapped_calculation: Boolean = score_options.as_ref().map_or(FALSE, |o| o.gapped_calculation);
    status = blast_extension_options_new(program_number, ext_options, gapped_calculation);
    if status != 0 {
        return status;
    }

    status = blast_hit_saving_options_new(program_number, hit_options, gapped_calculation);
    if status != 0 {
        return status;
    }

    status = blast_effective_lengths_options_new(eff_len_options);
    if status != 0 {
        return status;
    }

    status = psi_blast_options_new(psi_options);
    if status != 0 {
        return status;
    }

    status = blast_database_options_new(db_options);
    if status != 0 {
        return status;
    }

    0
}

/// Checks that the extension and scoring options are consistent with each other
/// @param program_number identifies the program [in]
/// @param ext_options the extension options [in]
/// @param score_options the scoring options [in]
/// @param blast_msg returns a message on errors. [in|out]
/// @return zero on success, an error code otherwise.
pub fn s_blast_extension_scoring_options_validate(
    program_number: EBlastProgramType,
    ext_options: &BlastExtensionOptions,
    score_options: &BlastScoringOptions,
    blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    if program_number == eBlastTypeBlastn {
        if score_options.gap_open == 0 && score_options.gap_extend == 0 {
            if ext_options.e_prelim_gap_ext != eGreedyScoreOnly
                && ext_options.e_tback_ext != eGreedyTbck
            {
                blast_message_write(
                    blast_msg,
                    eBlastSevWarning,
                    kBlastMessageNoContext,
                    c"Greedy extension must be used if gap existence and extension options are zero",
                );
                return BLASTERR_OPTION_VALUE_INVALID as i16;
            }
        }
    }

    if program_number == eBlastTypeMapping {
        if ext_options.e_prelim_gap_ext != eJumperWithTraceback {
            blast_message_write(
                blast_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"Jumper extension must be used for mapping",
            );

            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    if ext_options.composition_based_stats != eNoCompositionBasedStats as i32 {
        if blast_query_is_pssm(program_number) == 0
            && program_number != eBlastTypeTblastn
            && program_number != eBlastTypeBlastp
            && program_number != eBlastTypeBlastx
            && program_number != eBlastTypeRpsBlast
            && program_number != eBlastTypeRpsTblastn
            && program_number != eBlastTypePsiBlast
        {
            blast_message_write(
                blast_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"Compositional adjustments are only supported with blastp, blastx, or tblastn",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
        if score_options.gapped_calculation == 0 {
            blast_message_write(
                blast_msg,
                eBlastSevWarning,
                kBlastMessageNoContext,
                c"Compositional adjustments are only supported for gapped searches",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    0
}

/// Validate all options
pub fn blast_validate_options(
    program_number: EBlastProgramType,
    ext_options: &BlastExtensionOptions,
    score_options: &BlastScoringOptions,
    lookup_options: &LookupTableOptions,
    word_options: &BlastInitialWordOptions,
    hit_options: &BlastHitSavingOptions,
    mut blast_msg: Option<&mut Vec<Blast_Message>>,
) -> i16 {
    let mut status: i16 = 0;

    status = blast_extension_options_validate(program_number, ext_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }
    status = blast_scoring_options_validate(program_number, score_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }
    status = lookup_table_options_validate(program_number, lookup_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }
    status = blast_initial_word_options_validate(program_number, word_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }
    status = blast_hit_saving_options_validate(program_number, hit_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }
    status =
        s_blast_extension_scoring_options_validate(program_number, ext_options, score_options, blast_msg.as_deref_mut());
    if status != 0 {
        return status;
    }

    /* Word sizes larger than 5 are not suported for IDENTITY scoring matrix.
    Identity matrix is only supported for blastp and tblastn. */
    if program_number == eBlastTypeBlastp || program_number == eBlastTypeTblastn {
        // SAFETY: the name of the matrix is a string or null, and so is the copy
        let matrix = unsafe { CText::from_raw(blast_str_to_upper(text_ptr(&score_options.matrix))) };
        let is_identity: Boolean = matrix.is_some_and(|m| *m == *c"IDENTITY") as Boolean;

        if lookup_options.word_size > 5 && is_identity != 0 {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Word size larger than 5 is not supported for the identity scoring matrix",
            );

            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    if program_number == eBlastTypeRpsBlast || program_number == eBlastTypeRpsTblastn {
        if hit_options.culling_limit != 0 || hit_options.hsp_filt_opt.is_some() {
            blast_message_write(
                blast_msg,
                eBlastSevError,
                kBlastMessageNoContext,
                c"Culling or best hit filtering is not supported",
            );
            return BLASTERR_OPTION_VALUE_INVALID as i16;
        }
    }

    status
}

pub extern "C-unwind" fn blast_hsp_best_hit_options_new(
    overhang: f64,
    score_edge: f64,
) -> Box<BlastHSPBestHitOptions> {
    Box::new(BlastHSPBestHitOptions { overhang, score_edge })
}

/// Validate the best hit algorithm parameters (if any) in the
/// @param opts BlastHSPFilteringOptions structure
/// @return 0 on success, else non-zero
pub extern "C-unwind" fn blast_hsp_best_hit_options_validate(opts: &BlastHSPFilteringOptions) -> i16 {
    let retval: i16 = 0; /* assume success */
    let Some(best_hit) = &opts.best_hit else {
        return retval;
    };

    if best_hit.overhang <= kBestHit_OverhangMin || best_hit.overhang >= kBestHit_OverhangMax {
        return -1;
    }

    if best_hit.score_edge <= kBestHit_ScoreEdgeMin || best_hit.score_edge >= kBestHit_ScoreEdgeMax {
        return -1;
    }

    retval
}

pub extern "C-unwind" fn blast_hsp_culling_options_new(max: i32) -> Box<BlastHSPCullingOptions> {
    Box::new(BlastHSPCullingOptions { max_hits: max })
}

/// Validate culling options.
/// @param opts BlastHSPFilteringOptions structure
/// @return 0 on success, else non-zero
pub extern "C-unwind" fn blast_hsp_culling_options_validate(opts: &BlastHSPFilteringOptions) -> i16 {
    let retval: i16 = 0;
    let Some(culling_opts) = &opts.culling_opts else {
        return retval;
    };

    if culling_opts.max_hits < 0 {
        return -1;
    }

    retval
}

pub extern "C-unwind" fn blast_hsp_filtering_options_new() -> Box<BlastHSPFilteringOptions> {
    Box::default()
}

/// Add the best hit options. Responsibility for best_hit is taken over by the
/// BlastHSPFilteringOptions
/// @param filt_opts HSP filtering options [in]
/// @param best_hit Best Hit algorithm options. Ownership of this is taken by
/// the BlastHSPFilteringOptions structure [in|out]
pub extern "C-unwind" fn blast_hsp_filtering_options_add_best_hit(
    filt_opts: &mut BlastHSPFilteringOptions,
    best_hit: &mut Option<Box<BlastHSPBestHitOptions>>,
    stage: EBlastStage,
) -> i16 {
    if best_hit.is_none() {
        return 1;
    }

    filt_opts.best_hit = best_hit.take();
    filt_opts.best_hit_stage = stage;

    0
}

/// Validates the BlastHSPFilteringOptions structure
pub extern "C-unwind" fn blast_hsp_filtering_options_add_culling(
    filt_opts: &mut BlastHSPFilteringOptions,
    culling: &mut Option<Box<BlastHSPCullingOptions>>,
    stage: EBlastStage,
) -> i16 {
    if culling.is_none() {
        return 1;
    }

    filt_opts.culling_opts = culling.take();
    filt_opts.culling_stage = stage;

    0
}

/// Validates the BlastHSPFilteringOptions structure
pub extern "C-unwind" fn blast_hsp_filtering_options_validate(opts: &BlastHSPFilteringOptions) -> i16 {
    let mut retval: i16 = 0; /* assume success */
    let mut writer_found: Boolean = FALSE;

    retval = blast_hsp_best_hit_options_validate(opts);
    if retval != 0 {
        return retval;
    }
    if opts.best_hit_stage & ePrelimSearch != 0 {
        writer_found = TRUE;
    }

    retval = blast_hsp_culling_options_validate(opts);
    if retval != 0 {
        return retval;
    }
    if opts.culling_stage & ePrelimSearch != 0 && writer_found != 0 {
        return 1;
    }

    retval
}

pub extern "C-unwind" fn blast_hsp_subject_best_hit_options_new(
    is_protein: Boolean,
) -> Box<BlastHSPSubjectBestHitOptions> {
    let max_range_diff = if is_protein != 0 {
        DEFAULT_SUBJECT_BESTHIT_PROT_MAX_RANGE_DIFF as u32
    } else {
        DEFAULT_SUBJECT_BESTHIT_NUCL_MAX_RANGE_DIFF as u32
    };
    Box::new(BlastHSPSubjectBestHitOptions { max_range_diff })
}

/// Validate subject besthit options.
/// @param opts BlastHSPFilteringOptions structure
/// @return 0 on success, else non-zero
pub extern "C-unwind" fn blast_hsp_subject_best_hit_options_validate(
    _opts: &BlastHSPFilteringOptions,
) -> i16 {
    0
}

pub extern "C-unwind" fn blast_hsp_filtering_options_add_subject_best_hit(
    filt_opts: &mut BlastHSPFilteringOptions,
    subject_besthit: &mut Option<Box<BlastHSPSubjectBestHitOptions>>,
) -> i16 {
    if subject_besthit.is_none() {
        return 1;
    }

    filt_opts.subject_besthit_opts = subject_besthit.take();

    0
}
