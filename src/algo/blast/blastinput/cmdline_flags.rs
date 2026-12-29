//! algo/blast/blastinput/cmdline_flags: names and default values of the command line options.
use crate::algo::blast::core::hspfilter_besthit::{kBestHit_OverhangDflt, kBestHit_ScoreEdgeDflt};

/// Query sequence(s)
pub const kArgQuery: &str = "query";
/// Default value for query sequence input
pub const kDfltArgQuery: &str = "-";
/// Output file name
pub const kArgOutput: &str = "out";
/// BLAST database name
pub const kArgDb: &str = "db";
/// Subject input file to search
pub const kArgSubject: &str = "subject";
/// Effective length of BLAST database
pub const kArgDbSize: &str = "dbsize";
/// BLAST database molecule type
pub const kArgDbType: &str = "dbtype";
/// gi list file name to restrict BLAST database
pub const kArgGiList: &str = "gilist";
/// Title for the BLAST database
pub const kArgDbTitle: &str = "title";
/// seqid list file name to restrict BLAST database
pub const kArgSeqIdList: &str = "seqidlist";
/// argument for seqid list to exclude from a BLAST database search
pub const kArgNegativeGiList: &str = "negative_gilist";
/// argument for gi list to exclude from a BLAST database search
pub const kArgNegativeSeqidList: &str = "negative_seqidlist";
pub const kArgDbSoftMask: &str = "db_soft_mask";
pub const kArgDbHardMask: &str = "db_hard_mask";
/// IPG list file name to restrict BLAST database
pub const kArgIpgList: &str = "ipglist";
/// argument for IPG list to exclude from a BLAST database search
pub const kArgNegativeIpgList: &str = "negative_ipglist";
/// Task to perform
pub const kTask: &str = "task";
/// Query genetic code
pub const kArgQueryGeneticCode: &str = "query_gencode";
/// Database genetic code
pub const kArgDbGeneticCode: &str = "db_gencode";
/// Argument to determine whether searches should be run locally or remotely
pub const kArgRemote: &str = "remote";
/// Argument to determine the number of threads to use when running BLAST
pub const kArgNumThreads: &str = "num_threads";
/// Default number of threads for IgBLAST command line tools
pub const kDfltIgBlastNumThreads: usize = 4;
/// Argument for scoring matrix
pub const kArgMatrixName: &str = "matrix";
pub const kArgComplexityAdj: &str = "complexity_adjust";
pub const kArgMaskLevel: &str = "mask_level";
pub const kDfltArgMaskLevel: &str = "-1";
/// Argument for expectation value cutoff
pub const kArgEvalue: &str = "evalue";
/// Argument for minimum raw gapped score for preliminary gapped and traceback stages
pub const kArgMinRawGappedScore: &str = "min_raw_gapped_score";
/// Argument to specify the maximum number of target sequences to keep (a.k.a.: hitlist size) If not set in the command line, this value is the maximum of the number of alignments/descriptions to show in the traditional BLAST report
pub const kArgMaxTargetSequences: &str = "max_target_seqs";
/// Default maximum number of target sequences, to be used only on the web
pub const kDfltArgMaxTargetSequences: u32 = 100;
/// Argument to select the gap opening penalty
pub const kArgGapOpen: &str = "gapopen";
/// Argument to select the gap extending penalty
pub const kArgGapExtend: &str = "gapextend";
/// Argument to select the nucleotide mismatch penalty
pub const kArgMismatch: &str = "penalty";
/// Argument to select the nucleotide match reward
pub const kArgMatch: &str = "reward";
/// Argument to select the ungapped X dropoff value
pub const kArgUngappedXDropoff: &str = "xdrop_ungap";
/// Argument to select the gapped X dropoff value
pub const kArgGappedXDropoff: &str = "xdrop_gap";
/// Argument to select the final gapped X dropoff value
pub const kArgFinalGappedXDropoff: &str = "xdrop_gap_final";
/// Argument to select the window size in the 2-hit wordfinder algorithm
pub const kArgWindowSize: &str = "window_size";
/// Argument to select the off-diagonal scan range in the 2-hit wordfinder algorithm
pub const kArgOffDiagonalRange: &str = "off_diagonal_range";
pub const kDfltOffDiagonalRange: i32 = 0;
/// Argument to select the wordfinder's word size
pub const kArgWordSize: &str = "word_size";
/// Argument to specify the minimum word score such that the word is added to the lookup table
pub const kArgWordScoreThreshold: &str = "threshold";
/// Argument to specify the effective length of the search space
pub const kArgEffSearchSpace: &str = "searchsp";
/// Argument to specify that Smith-Waterman algorithm should be used to compute locally optimal alignments
pub const kArgUseSWTraceback: &str = "use_sw_tback";
/// Argument to specify whether lowercase masking in the query sequence(s) should be interpreted as masking
pub const kArgUseLCaseMasking: &str = "lcase_masking";
/// Default argument to specify whether lowercase masking should be used
pub const kDfltArgUseLCaseMasking: bool = false;
/// Argument to select the query strand(s) to search
pub const kArgStrand: &str = "strand";
/// Default value for strand selection
pub const kDfltArgStrand: &str = "both";
/// Argument to specify a location to restrict the query sequence(s)
pub const kArgQueryLocation: &str = "query_loc";
/// Argument to specify a location to restrict the subject sequence(s)
pub const kArgSubjectLocation: &str = "subject_loc";
/// Argument to specify if the query and subject sequences defline should be parsed
pub const kArgParseDeflines: &str = "parse_deflines";
/// Default argument to specify whether sequences deflines should be parsed
pub const kDfltArgParseDeflines: bool = false;
/// Argument to specify the maximum length of an intron when linking multiple distinct alignments (applicable to translated queries only)
pub const kArgMaxIntronLength: &str = "max_intron_length";
/// Default value for maximum intron length
pub const kDfltArgMaxIntronLength: i32 = 0;
/// Argument to specify the culling limit
pub const kArgCullingLimit: &str = "culling_limit";
/// Default argument to specify the culling limit
pub const kDfltArgCullingLimit: i32 = 0;
/// Argument to specify the overhang parameter to the best hit algorithm
pub const kArgBestHitOverhang: &str = "best_hit_overhang";
/// Default argument for the overhang parameter to the best hit algorithm
pub const kDfltArgBestHitOverhang: f64 = kBestHit_OverhangDflt;
/// Argument to specify the score edge parameter to the best hit algorithm
pub const kArgBestHitScoreEdge: &str = "best_hit_score_edge";
/// Default argument for the score edge parameter to the best hit algorithm
pub const kDfltArgBestHitScoreEdge: f64 = kBestHit_ScoreEdgeDflt;
/// Argument to specify the culling limit
pub const kArgSubjectBestHit: &str = "subject_besthit";
/// Argument to specify the frame shift penality
pub const kArgFrameShiftPenalty: &str = "frame_shift_penalty";
/// Argument to specify number of bits to initiate gapping
pub const kArgGapTrigger: &str = "gap_trigger";
/// Argument to specify whether the search should be ungapped only
pub const kArgUngapped: &str = "ungapped";
/// Argument to specify the composition based statistics mode to sue
pub const kArgCompBasedStats: &str = "comp_based_stats";
/// Default argument for composition based statistics
pub const kDfltArgCompBasedStats: &str = "2";
pub const kDfltArgCompBasedStatsDelta: &str = "1";
pub const kDfltArgCompBasedStatsRPS: &str = "1";
/// Default argument to specify no filtering
pub const kDfltArgNoFiltering: &str = "no";
/// Default argument to specify filtering
pub const kDfltArgApplyFiltering: &str = "yes";
/// Argument to specify SEG filtering on query sequence(s)
pub const kArgSegFiltering: &str = "seg";
/// Default arguments to apply SEG filtering on query sequence(s)
/// `kSegWindow`, `kSegLocut` and `kSegHicut`
pub const kDfltArgSegFiltering: &str = "12 2.2 2.5";
/// Argument to specify DUST filtering on query sequence(s)
pub const kArgDustFiltering: &str = "dust";
/// Default arguments to apply DUST filtering on query sequence(s)
/// `kDustLevel`, `kDustWindow` and `kDustLinker`
pub const kDfltArgDustFiltering: &str = "20 64 1";
/// Argument to specify a filtering database (i.e.: one containing repetitive elements)
pub const kArgFilteringDb: &str = "filtering_db";
/// Argument to specify a taxid for Window Masker.
pub const kArgWindowMaskerTaxId: &str = "window_masker_taxid";
/// Argument to specify a path to a Window Masker database.
pub const kArgWindowMaskerDatabase: &str = "window_masker_db";
/// Argument to specify to mask query during lookup table creation
pub const kArgLookupTableMaskingOnly: &str = "soft_masking";
/// Default argument mask a protein query during lookup table construction
pub const kDfltArgLookupTableMaskingOnlyProt: &str = "false";
/// Default argument mask a nucleotide query during lookup table construction
pub const kDfltArgLookupTableMaskingOnlyNucl: &str = "true";
/// Argument to select the number of iterations to perform in PSI-BLAST
pub const kArgPSINumIterations: &str = "num_iterations";
pub const kDfltArgPSINumIterations: u32 = 1;
/// Argument to specify a 'checkpoint' file to recover the PSSM from
pub const kArgPSIInputChkPntFile: &str = "in_pssm";
/// Argument to specify a 'checkpoint' file to write the PSSM
pub const kArgPSIOutputChkPntFile: &str = "out_pssm";
/// Argument to specify the file name for saving the ASCII representation of the PSSM
pub const kArgAsciiPssmOutputFile: &str = "out_ascii_pssm";
/// Argument to specify a multiple sequence alignment file to create a PSSM from
pub const kArgMSAInputFile: &str = "in_msa";
/// Argument to specify whether the template sequence (usually the query) should be ignored for the purposes of PSSM computation
pub const kArgIgnoreMsaMaster: &str = "ignore_msa_master";
/// Argument to specify the index (1-based) of the sequence in the multiple sequence alignment to use as a master sequence
pub const kArgMSAMasterIndex: &str = "msa_master_idx";
/// Argument to specify the pseudo-count value used when constructing PSSM
pub const kArgPSIPseudocount: &str = "pseudocount";
/// Argument to specify the evalue inclusion threshold for considering aligned sequences for PSSM constructions
pub const kArgPSIInclusionEThreshold: &str = "inclusion_ethresh";
/// Argument to specify whether the PSSM after the last psiblast database search should be saved
pub const kArgSaveLastPssm: &str = "save_pssm_after_last_round";
/// Argument to specify whether to save PSSM after each psiblast iteration
pub const kArgSaveAllPssms: &str = "save_each_pssm";
/// Argument to specify a PHI-BLAST pattern file
pub const kArgPHIPatternFile: &str = "phi_pattern";
/// Argument to specify the germline subject file for igblast
pub const kArgGLSubject: &str = "germline_sequence_";
/// Argument to specify the germline database name for igblast
pub const kArgGLDatabase: &str = "germline_db_";
/// Argument to specify the C region gene database
pub const kArgCRegionDatabase: &str = "c_region_db";
/// Argument to specify the number of alignments for germline database
pub const kArgGLNumAlign: &str = "num_alignments_";
/// Argument to specify the number of alignments for c gene db
pub const kArgCRegionNumAlign: &str = "num_alignments_C";
/// Argument to specify the germline database chaintype name for igblast
pub const kArgGLChainType: &str = "auxiliary_data";
/// Argument to specify custom internal data file
pub const kArgCustomInternalData: &str = "custom_internal_data";
/// Argument to specify d gene frame definition data file
pub const kArgDFrameDefinitionFile: &str = "d_frame_data";
/// Argument to specify the germline origin for igblast
pub const kArgGLOrigin: &str = "organism";
/// Argument to specify the Ig domain system
pub const kArgGLDomainSystem: &str = "domain_system";
/// Arugment to specify if Igblast alignment should restrict to V seg
pub const kArgGLFocusV: &str = "focus_on_V_segment";
/// Arugment to specify if Igblast alignment should be extends at 5' end
pub const kArgExtendAlign5end: &str = "extend_align5end";
/// Arugment to specify if Igblast alignment should be extends at 3' end
pub const kArgExtendAlign3end: &str = "extend_align3end";
/// Arugment to to detect overlap at vdj junction
pub const kArgDetectOverlap: &str = "allow_vdj_overlap";
/// Argument to specify minimal required V length
pub const kArgMinVLength: &str = "min_V_length";
/// Argument to specify minimal required J gene length
pub const kArgMinJLength: &str = "min_J_length";
/// Argument to specify number of clonotype to show
pub const kArgNumClonotype: &str = "num_clonotype";
/// Argument to specify number of clonotype file
pub const kArgClonotypeFile: &str = "clonotype_out";
/// Arugment to specify if Igblast alignment should be translated to protein
pub const kArgTranslate: &str = "show_translation";
/// Arugment to specify if Igblast min D gene match
pub const kArgMinDMatch: &str = "min_D_match";
/// Argument to specify mismatch penalty for D gene search
pub const kArgDPenalty: &str = "D_penalty";
/// Argument to specify mismatch penalty for V gene search
pub const kArgVPenalty: &str = "V_penalty";
/// Argument to specify mismatch penalty for J gene search
pub const kArgJPenalty: &str = "J_penalty";
/// Argument to specify IgBlast sequence type
pub const kArgIgSeqType: &str = "ig_seqtype";
/// Argument to specify the maximum number of HPSs to save per subject for each query
pub const kArgMaxHSPsPerSubject: &str = "max_hsps";
/// Argument to turn on sum statistics
pub const kArgSumStats: &str = "sum_stats";
/// Argument to specify the target percent identity
pub const kArgPercentIdentity: &str = "perc_identity";
/// Argument to specify non-greedy dynamic programming extension
pub const kArgNoGreedyExtension: &str = "no_greedy";
/// Argument to specify the discontinuous megablast template type
pub const kArgDMBTemplateType: &str = "template_type";
/// Argument to specify the discontinuous megablast template length
pub const kArgDMBTemplateLength: &str = "template_length";
/// Argument to specify if non-concordant pairs should be displayed
pub const kArgNoDiscordant: &str = "no_discordant";
/// Argument to specify forward/reverse strand specificity
pub const kArgFwdRev: &str = "fr";
/// Argument to specify reverse/forward strand specificity
pub const kArgRevFwd: &str = "rf";
/// Argument to specify forward-only strand specificity
pub const kArgFwdOnly: &str = "f";
/// Argument to specify reverse-only strand specificity
pub const kArgRevOnly: &str = "r";
/// Argument to specify only strand specific results
pub const kArgOnlyStrandSpecific: &str = "only_strand_specific";
/// Argument to specify the search strategy file to read and use for a BLAST search
pub const kArgInputSearchStrategy: &str = "import_search_strategy";
/// Argument to specify the file name to save the search strategy used for a BLAST search
pub const kArgOutputSearchStrategy: &str = "export_search_strategy";
/// Flag to force using or not using megablast database index.
pub const kArgUseIndex: &str = "use_index";
/// Megablast database index name.
pub const kArgIndexName: &str = "index_name";
/// Use old style megablast index.
pub const kArgOldStyleIndex: &str = "old_style_index";
/// Default value for use old style megablast index.
pub const kDfltArgOldStyleIndex: &str = "true";
/// Default value for megablast database index flag.
pub const kDfltArgUseIndex: bool = false;
/// Entrez query.
pub const kArgEntrezQuery: &str = "entrez_query";
/// Argument to specify domain database name for DELTA-BLAST
pub const kArgRpsDb: &str = "rpsdb";
/// Default value for domain database name
pub const kDfltArgRpsDb: &str = "cdd_delta";
/// Argument to specify inclusion e-value threshold for conserved domains
pub const kArgDomainInclusionEThreshold: &str = "domain_inclusion_ethresh";
/// Argument to specify whether show domain hits in DELTA-BLAST
pub const kArgShowDomainHits: &str = "show_domain_hits";
/// KBLASTP arguments Specifies Jaccard distance (threshold)
pub const kArgJDistance: &str = "thresh";
/// Jaccard default value
pub const kDfltArgJDistance: &str = "0.1";
/// Specifies minimal number of LSH matches
pub const kArgMinHits: &str = "min_hits";
/// LSH matches default value.
pub const kDfltArgMinHits: &str = "0";
/// Number of sequences to attempt BLAST on.
pub const kArgCandidateSeqs: &str = "candidates";
pub const kDfltArgCandidateSeqs: &str = "1000";
/// Argument to blast_formatter to request RID
pub const kArgRid: &str = "rid";
/// Argument to blast_formatter to request BLAST archive file name
pub const kArgArchive: &str = "archive";
/// Argument to specify min query coverage percentage for each hsp
pub const kArgQueryCovHspPerc: &str = "qcov_hsp_perc";
/// Argument to specify line length for displaying alignments
pub const kArgLineLength: &str = "line_length";
/// Argument to specify taxonomy ids for filtering
pub const kArgTaxIdList: &str = "taxids";
/// Argument to specify file with taxonomy ids for filtering
pub const kArgTaxIdListFile: &str = "taxidlist";
/// Argument to specify negative taxonomy ids filtering
pub const kArgNegativeTaxIdList: &str = "negative_taxids";
/// Argument to specify file with taxonomy ids for Negative filtering
pub const kArgNegativeTaxIdListFile: &str = "negative_taxidlist";
/// Argument to not to resolve TaxId to descendant
pub const kArgNoTaxIdExpansion: &str = "no_taxid_expansion";
/// Argument to specify whether mapped reads are paired
pub const kArgPaired: &str = "paired";
/// Argument to specify cutoff score for accepting a spliced alignment
pub const kArgScore: &str = "score";
/// Argument to specify filtering lookup tables words by frequency in the searched database
pub const kArgLimitLookup: &str = "limit_lookup";
/// Argument to specify whether to search for spliced alignments
pub const kArgSplice: &str = "splice";
/// Argument to sepcify the stride when creating a lookup table
pub const kArgLookupStride: &str = "lookup_stride";
/// Argument to specify input format
pub const kArgInputFormat: &str = "infmt";
/// Argyment to specify whether quality filtering is to be done
pub const kArgQualityFilter: &str = "validate_seqs";
/// Mates for the query sequences if given in a separate file
pub const kArgQueryMate: &str = "query_mate";
/// Reference type: genome or transcriptome
pub const kArgRefType: &str = "reftype";
/// Argument to specify that the output will be compressed with gzip
pub const kArgOutputGzip: &str = "gzo";
/// Argument to specify SRA accessions
pub const kArgSraAccession: &str = "sra";
/// Argument to specify a file with a list of SRA accessions
pub const kArgSraAccessionBatch: &str = "sra_batch";
/// Argument to specify not trimming of '.1' and '.2' at the end of read ids in SAM format for paired reads
pub const kArgNoReadIdTrim: &str = "no_query_id_trim";
/// Argument to trun off printing of unaligned reads
pub const kArgNoUnaligned: &str = "no_unaligned";
/// Argument to enable SRA caching in local files
pub const kArgEnableSraCache: &str = "sra_cache";
/// Argument to specify a cutoff edit distance fot an alignment
pub const kArgMaxEditDist: &str = "max_edit_dist";
/// Argument to specify a maximum number of times a word can be repeated in a database
pub const kArgMaxDbWordCount: &str = "max_db_word_count";
/// Argument to specify printing SAN MD tag
pub const kArgPrintMdTag: &str = "md_tag";
/// Argument to output unaligned reads in a separate file
pub const kArgUnalignedOutput: &str = "out_unaligned";
/// Argument to specify format for reporting unaligned reads
pub const kArgUnalignedFormat: &str = "unaligned_fmt";
/// Argument to specify user tag for alignments (magicblast)
pub const kArgUserTag: &str = "tag";
/// Argument to specify mt mode (split by db or split by queries)
pub const kArgMTMode: &str = "mt_mode";
