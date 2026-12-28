//! Port of `include/algo/blast/core/blast_options.h` and `src/algo/blast/core/blast_options.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::core::blast_def::EBlastStage;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::ncbi_std::Boolean;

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
#[derive(Clone, Copy)]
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
    pub phi_pattern: *mut c_char,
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
#[derive(Clone, Copy)]
pub struct SDustOptions {
    pub level: i32,
    pub window: i32,
    /// min distance to link segments.
    pub linker: i32,
}

/// Options for SEG algorithm, applies only to protein-protein comparisons.
///  value of less than zero means default value will be applied.
#[repr(C)]
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
pub struct SRepeatFilterOptions {
    /// Nucleotide database for mini BLAST search.
    pub database: *mut c_char,
}

/// Filtering options for organism-specific filtering with Window
/// Masker.  The taxid and filename are alternative means of choosing
/// which Window Masker database to use.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SWindowMaskerOptions {
    /// Select masking database for this TaxID.
    pub taxid: i32,
    /// Use winmasker database at this location.
    pub database: *const c_char,
}

/// Filtering options for mapping next-generation sequences
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SReadQualityOptions {
    /// Fraction of ambiguous bases
    pub frac_ambig: f64,
    /// Dimer entropy
    pub entropy: i32,
}

/// All filtering options
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SBlastFilterOptions {
    /// mask query only for lookup table creation
    pub mask_at_hash: Boolean,
    /// low-complexity filtering for nucleotides.
    pub dust_options: *mut SDustOptions,
    /// low-complexity filtering for proteins sequences
    /// (includes translated nucleotides).
    pub seg_options: *mut SSegOptions,
    /// for organism specific repeat filtering.
    pub repeat_filter_options: *mut SRepeatFilterOptions,
    /// organism specific filtering with window masker.
    pub window_masker_options: *mut SWindowMaskerOptions,
    /// quality filtering for mapping next-generation sequences
    pub read_quality_options: *mut SReadQualityOptions,
}

/// Options required for setting up the query sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct QuerySetUpOptions {
    /// structured options for all filtering
    /// offered from algo/blast/core for BLAST.
    pub filtering_options: *mut SBlastFilterOptions,
    /// DEPRECATED, filtering options above.
    pub filter_string: *mut c_char,
    /// In blastn: which strand to search: 1 = forward;
    /// 2 = reverse; 3 = both
    pub strand_option: u8,
    /// Genetic code to use for translation,
    /// [t]blastx only
    pub genetic_code: i32,
}

/// Options needed for initial word finding and processing
#[repr(C)]
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
pub struct BlastHSPBestHitOptions {
    pub overhang: f64,
    pub score_edge: f64,
}

/// Options for the HSP culling algorithm
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPCullingOptions {
    /// Maximum number of hits per area of query.
    pub max_hits: i32,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPSubjectBestHitOptions {
    pub max_range_diff: u32,
}

/// Structure containing the HSP filtering/writing options
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastHSPFilteringOptions {
    /// Best Hit algorithm
    pub best_hit: *mut BlastHSPBestHitOptions,
    /// < when to apply the best hit algorithm
    pub best_hit_stage: EBlastStage,
    /// culling algorithm
    pub culling_opts: *mut BlastHSPCullingOptions,
    /// < when to apply the culling algorithm
    pub culling_stage: EBlastStage,
    /// Subject Culling
    pub subject_besthit_opts: *mut BlastHSPSubjectBestHitOptions,
}

/// Options used when evaluating and saving hits
///  These include:
///  a. Restrictions on the number of hits to be saved;
///  b. Restrictions on the quality and positions of hits to be saved;
///  c. Parameters used to evaluate the quality of hits.
#[repr(C)]
#[derive(Clone, Copy)]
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
    pub hsp_filt_opt: *mut BlastHSPFilteringOptions,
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
#[derive(Clone, Copy)]
pub struct BlastScoringOptions {
    /// Name of the matrix containing all scores: needed for
    /// finding neighboring words
    pub matrix: *mut c_char,
    /// Directory path to where matrices are stored.
    pub matrix_path: *mut c_char,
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
#[derive(Clone, Copy)]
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
    pub searchsp_eff: *mut i64,
}

/// Options used in protein BLAST only (PSI, PHI, RPS and translated BLAST)
///  Some of these possibly should be transfered elsewhere
#[repr(C)]
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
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
