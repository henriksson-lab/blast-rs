//! algo/blast/blastinput/blast_args: interface for converting blast-related command line arguments into blast options.
//!
//! A class that is derived from another with options has that other as its `base`, which the program's arguments have a
//! reference to as well. `CDebugArgs` has no options, as in NCBI's release builds.
use super::blast_input::CInputException;
use super::blast_input_aux::*;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::{CBlastOptions, EAPILocality};
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle};
use crate::algo::blast::api::blast_aux::{CPSIBlastOptions, CPSIDiagnosticsRequest};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::msa_pssm_input::CPsiBlastInputClustalW;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::pssm_engine::CPssmEngine;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::api::version::blast_version_print;
use crate::algo::blast::composition_adjustment::composition_constants::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_nalookup::*;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::blast_psi::psi_diagnostics_request_new_ex;
use crate::algo::blast::core::blast_stat::blast_get_protein_gap_existence_extend_params;
use crate::algo::blast::core::hspfilter_besthit::*;
use crate::algo::blast::igblast::igblast::CIgBlastOptions;
use crate::algo::winmask::seq_masker_istat_factory::{CSeqMaskerIstatFactory, EStatType};
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplicationAPI;
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::util::compress::stream_util::{EMethod, SStreamReader, compress_ostream, decompress_istream};
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*, *};
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDir, CDirEntry, CFile, CTmpFile, EIfExists, eFollowLinks};
use ncbi_toolkit::corelib::ncbistr::{CStringException, NStr};
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstream, CNcbiIstreamRef, CNcbiOstream, ncbi_getline};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::{CObjectManager, EIsDefault};
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::format_flags::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::itax4blast::ITaxonomy4Blast;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::{CSeqDBFileGiList, CSeqDBGiList, EIdType, seq_db_resolve_db_path};
use ncbi_toolkit::objtools::blast::seqdb_reader::tax4blastsqlite::CTaxonomy4BlastSQLite;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use ncbi_toolkit::objtools::data_loaders::blastdb::bdbloader::CBlastDbDataLoader;
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use ncbi_toolkit::serial::objistrxml::CObjectIStreamXml;
use ncbi_toolkit::util::format_guess::{CFormatGuess, EFormat};
use ncbi_toolkit::util::line_reader::{CStreamLineReader, EEOLStyle, ILineReader};
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ptr::null_mut;
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::ffi::{CStr, CString};
use std::os::unix::ffi::OsStrExt;
use std::rc::Rc;
use std::sync::Arc;

pub const kMinNumThreads: usize = 1;

/// `args[name]`, as a condition
fn is(args: &CArgs, name: &str) -> Result<bool, CException> {
    Ok(args.get(name)?.has_value())
}

/// `s.c_str()`
fn c_str(s: &[u8]) -> CString {
    CString::new(s.split(|&c| c == 0).next().unwrap_or_default()).expect("no NUL")
}

fn out_of_range(line: u32, msg: &str) -> CException {
    CException::new(file!(), line, "out_of_range", 0, msg.into())
}

/// What `dynamic_cast` finds out about the arguments
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EArgsClass {
    eOther,
    eMbIndexArgs,
    eBlastDatabaseArgs,
}

/// The file as the source of a stream, which is decompressed if the name ends with ".gz"
fn s_as_input_file_gz(arg: &CArgValue) -> Result<CNcbiIstreamRef, CException> {
    let stream = arg.as_input_file()?;
    if NStr::ends_with_nocase(arg.as_string()?, b".gz") { Ok(decompress_istream(SStreamReader(stream), EMethod::eGZipFile)?.into()) } else { Ok(stream) }
}

/// Interface definition for extracting algorithm options from command line arguments in Application implementations.
pub trait IBlastCmdLineArgs {
    /// Sets the command line descriptions in the CArgDescriptions object relevant to the subclass
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException>;

    /// Extracts BLAST algorithmic options from the command line arguments into the CBlastOptions object. Default
    /// implementation does nothing.
    fn extract_algorithm_options(&mut self, _cmd_line_args: &CArgs, _options: &CBlastOptions) -> Result<(), CException> {
        Ok(())
    }

    fn get_class(&self) -> EArgsClass {
        EArgsClass::eOther
    }
}

/// Argument class to retrieve input and output streams for a command line program.
#[derive(Default)]
pub struct CStdCmdLineArgs {
    /// Application's input stream
    m_InputStream: Option<CNcbiIstreamRef>,
    /// ASN.1 specification of query sequences when read from a saved search strategy
    m_QueryTmpInputFile: Option<CTmpFile>,
    /// Application's output stream
    m_OutputStream: Option<CNcbiOstream>,
    /// If true input file will be unzipped if the file name ends with ".gz", and output can be compressed
    m_GzipEnabled: bool,
    /// Output stream to report unaligned sequences/reads
    m_UnalignedOutputStream: Option<CNcbiOstream>,
    /// If true, option to specify SRA runs will be presented as possible query input
    m_SRAaccessionEnabled: bool,
}

impl CStdCmdLineArgs {
    /// Get the input stream for a command line application.
    pub fn get_input_stream(&self) -> CNcbiIstreamRef {
        self.m_InputStream.clone().expect("the input stream is there")
    }

    /// Get the output stream for a command line application.
    pub fn get_output_stream(&self) -> CNcbiOstream {
        self.m_OutputStream.clone().expect("the output stream is there")
    }

    /// Set the input stream from a temporary input file (used when importing a search strategy)
    pub fn set_input_stream(&mut self, mut input_file: CTmpFile) -> Result<(), CException> {
        self.m_InputStream = Some(input_file.as_input_file(EIfExists::eIfExists_Throw)?.into());
        self.m_QueryTmpInputFile = Some(input_file);
        Ok(())
    }

    /// Set automatic decompression of the input file is file name is recognized
    pub fn set_gzip_enabled(&mut self, g: bool) {
        self.m_GzipEnabled = g;
    }

    /// Is there a separate output stream for unaligned sequences/reads (for magicblast)
    pub fn has_unaligned_output_stream(&self) -> bool {
        self.m_UnalignedOutputStream.is_some()
    }

    /// Get output stream for unaligned sequences/reads (for magicblast)
    pub fn get_unaligned_output_stream(&self) -> Option<CNcbiOstream> {
        self.m_UnalignedOutputStream.clone()
    }

    /// Enables SRA accessions as the queries.
    pub fn set_sra_accession_enabled(&mut self, enabled: bool) {
        self.m_SRAaccessionEnabled = enabled;
    }
}

impl IBlastCmdLineArgs for CStdCmdLineArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Input query options");

        // query filename
        arg_desc.add_default_key(kArgQuery, "input_file", "Input file name", eInputFile, kDfltArgQuery)?;
        // for now it's either -query or -sra
        if self.m_SRAaccessionEnabled {
            arg_desc.add_optional_key(kArgSraAccession, "accession", "Comma-separated SRA accessions", eString)?;
            arg_desc.set_dependency(kArgSraAccession, eExcludes, kArgQuery);
        }

        arg_desc.set_current_group("General search options");

        // report output file
        arg_desc.add_default_key(kArgOutput, "output_file", "Output file name", eOutputFile, "-")?;
        arg_desc.set_constraint(kArgOutput, CArgAllowMaximumFileNameLength::new())?;

        if self.m_GzipEnabled {
            arg_desc.add_flag(kArgOutputGzip, "Output will be compressed", true)?;
        }

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        if args.is_set(kArgQuery) && self.m_InputStream.is_none() {
            let query = args.get(kArgQuery)?;
            self.m_InputStream = Some(if self.m_GzipEnabled { s_as_input_file_gz(query)? } else { query.as_input_file()? });
        }

        let gzip = args.is_set(kArgOutputGzip);
        let output = |name: &str| -> Result<CNcbiOstream, CException> {
            let stream = args.get(name)?.as_output_file(0)?;
            Ok(if gzip { compress_ostream(stream) } else { stream })
        };
        self.m_OutputStream = Some(output(kArgOutput)?);

        // stream for unaligned reads in magicblast
        if args.is_set(kArgUnalignedOutput) {
            self.m_UnalignedOutputStream = Some(output(kArgUnalignedOutput)?);
        }
        Ok(())
    }
}

/// Argument class to populate an application's name and description
pub struct CProgramDescriptionArgs {
    /// Application's name
    m_ProgName: &'static str,
    /// Application's description
    m_ProgDesc: &'static str,
}

impl CProgramDescriptionArgs {
    pub fn new(program_name: &'static str, program_desc: &'static str) -> Self {
        CProgramDescriptionArgs { m_ProgName: program_name, m_ProgDesc: program_desc }
    }
}

impl IBlastCmdLineArgs for CProgramDescriptionArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        // program description
        arg_desc.set_usage_context(self.m_ProgName, STR!(self.m_ProgDesc, " ", blast_version_print()), 78);
        Ok(())
    }
}

/// Argument class to specify the supported tasks a given program
pub struct CTaskCmdLineArgs {
    /// Set of supported tasks by this command line argument
    m_SupportedTasks: BTreeSet<String>,
    /// Default task for this command line argument
    m_DefaultTask: &'static str,
}

impl CTaskCmdLineArgs {
    pub fn new(supported_tasks: BTreeSet<String>, default_task: &'static str) -> Self {
        debug_assert!(!supported_tasks.is_empty());
        debug_assert!(default_task.is_empty() || supported_tasks.contains(default_task));
        CTaskCmdLineArgs { m_SupportedTasks: supported_tasks, m_DefaultTask: default_task }
    }

    /// The names from `CBlastOptionsFactory::GetTasks`
    pub fn tasks(tasks: BTreeSet<string>) -> BTreeSet<String> {
        tasks.into_iter().map(|t| String::from_utf8(t).expect("names of tasks are ASCII")).collect()
    }
}

impl IBlastCmdLineArgs for CTaskCmdLineArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        if !self.m_DefaultTask.is_empty() {
            arg_desc.add_default_key(kTask, "task_name", "Task to execute", eString, self.m_DefaultTask)?;
        } else {
            arg_desc.add_key(kTask, "task_name", "Task to execute", eString, 0)?;
        }
        arg_desc.set_constraint(kTask, CArgAllowStringSet::new(self.m_SupportedTasks.clone())?)?;
        arg_desc.set_current_group("");
        Ok(())
    }
}

/// Argument class to retrieve and set the window size BLAST algorithm option
pub struct CWindowSizeArg;

impl IBlastCmdLineArgs for CWindowSizeArg {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Extension options");
        // 2-hit wordfinder window size
        arg_desc.add_optional_key(kArgWindowSize, "int_value", "Multiple hits window size, use 0 to specify 1-hit algorithm", eInteger)?;
        arg_desc.set_constraint(kArgWindowSize, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgWindowSize)? {
            opt.set_window_size(args.get(kArgWindowSize)?.as_integer()?)?;
        } else {
            let mut window = -1;
            unsafe { blast_get_suggested_window_size(opt.get_program_type(), opt.get_matrix_name().map_or(std::ptr::null(), CStr::as_ptr), &mut window) };
            if window != -1 {
                opt.set_window_size(window)?;
            }
        }
        Ok(())
    }
}

/// Argument class to retrieve and set the off-diagonal range used in 2-hit algorithm
pub struct COffDiagonalRangeArg;

impl IBlastCmdLineArgs for COffDiagonalRangeArg {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Extension options");
        // 2-hit wordfinder off diagonal range
        arg_desc.add_default_key(
            kArgOffDiagonalRange,
            "int_value",
            "Number of off-diagonals to search for the 2nd hit, use 0 to turn off",
            eInteger,
            kDfltOffDiagonalRange.to_string(),
        )?;
        arg_desc.set_constraint(kArgOffDiagonalRange, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgOffDiagonalRange)? {
            opt.set_off_diagonal_range(args.get(kArgOffDiagonalRange)?.as_integer()?)?;
        } else {
            opt.set_off_diagonal_range(0)?;
        }
        Ok(())
    }
}

/// Argument class to retrieve and set the word threshold BLAST algorithm option
pub struct CWordThresholdArg;

fn s_is_default_word_threshold(program: EProgram, threshold: f64) -> bool {
    let word_threshold = threshold as i32;
    !((program == eBlastp && word_threshold != BLAST_WORD_THRESHOLD_BLASTP)
        || (program == eBlastx && word_threshold != BLAST_WORD_THRESHOLD_BLASTX)
        || (program == eTblastn && word_threshold != BLAST_WORD_THRESHOLD_TBLASTN))
}

impl IBlastCmdLineArgs for CWordThresholdArg {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // lookup table word score threshold
        arg_desc.add_optional_key(
            kArgWordScoreThreshold,
            "float_value",
            "Minimum word score such that the word is added to the BLAST lookup table",
            eDouble,
        )?;
        arg_desc.set_constraint(kArgWordScoreThreshold, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgWordScoreThreshold)? {
            opt.set_word_threshold(args.get(kArgWordScoreThreshold)?.as_double()?)?;
        } else if s_is_default_word_threshold(opt.get_program(), opt.get_word_threshold()) {
            let mut threshold = -1.0;
            unsafe { blast_get_suggested_threshold(opt.get_program_type(), opt.get_matrix_name().map_or(std::ptr::null(), CStr::as_ptr), &mut threshold) };
            if threshold != -1.0 {
                opt.set_word_threshold(threshold)?;
            }
        }
        Ok(())
    }
}

/// Argument class to retrieve and set options specific to the RMBlastN algorithm
pub struct CRMBlastNArg;

impl IBlastCmdLineArgs for CRMBlastNArg {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        arg_desc.add_default_key(kArgMatrixName, "matrix_name", "Scoring matrix name", eString, "")?;
        arg_desc.add_flag(kArgComplexityAdj, "Use complexity adjusted scoring", true)?;
        arg_desc.add_default_key(
            kArgMaskLevel,
            "int_value",
            "Masklevel - percentage overlap allowed per query domain [0-101]",
            eInteger,
            kDfltArgMaskLevel,
        )?;
        arg_desc.set_constraint(kArgMaskLevel, CArgAllowValuesLessThanOrEqual::new(101))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgMatrixName)? {
            opt.set_matrix_name(Some(&c_str(args.get(kArgMatrixName)?.as_string()?)))?;
        }
        opt.set_complexity_adj_mode(is(args, kArgComplexityAdj)?)?;
        if is(args, kArgMaskLevel)? {
            opt.set_mask_level(args.get(kArgMaskLevel)?.as_integer()?)?;
        }
        if is(args, kArgMinRawGappedScore)? {
            opt.set_cutoff_score(args.get(kArgMinRawGappedScore)?.as_integer()?)?;
        } else if is(args, kArgUngappedXDropoff)? {
            opt.set_cutoff_score(args.get(kArgUngappedXDropoff)?.as_integer()?)?;
        }
        Ok(())
    }
}

/// Argument class to retrieve and set the scoring matrix name BLAST algorithm option
pub struct CMatrixNameArg;

impl IBlastCmdLineArgs for CMatrixNameArg {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        arg_desc.add_optional_key(kArgMatrixName, "matrix_name", "Scoring matrix name (normally BLOSUM62)", eString)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgMatrixName)? {
            opt.set_matrix_name(Some(&c_str(args.get(kArgMatrixName)?.as_string()?)))?;
        }
        Ok(())
    }
}

/// Argument class for general search BLAST algorithm options: evalue, gap penalties, query filter string, ungapped
/// x-drop, initial and final gapped x-drop, word size, percent identity, and effective search space.
pub struct CGenericSearchArgs {
    /// true if the query is protein
    m_QueryIsProtein: bool,
    /// true if the search is RPS-BLAST
    m_IsRpsBlast: bool,
    /// true if the percent identity option should be shown
    m_ShowPercentIdentity: bool,
    /// true if the search is tblastx
    m_IsTblastx: bool,
    /// true if the search is igblast
    m_IsIgBlast: bool,
    /// true if the search doesn't need to show sum_stats option
    m_SuppressSumStats: bool,
    /// true if the search is blastn
    m_IsBlastn: bool,
}

impl CGenericSearchArgs {
    pub fn new(query_is_protein: bool, is_rpsblast: bool, show_perc_identity: bool, is_tblastx: bool, is_igblast: bool, suppress_sum_stats: bool) -> Self {
        CGenericSearchArgs {
            m_QueryIsProtein: query_is_protein,
            m_IsRpsBlast: is_rpsblast,
            m_ShowPercentIdentity: show_perc_identity,
            m_IsTblastx: is_tblastx,
            m_IsIgBlast: is_igblast,
            m_SuppressSumStats: suppress_sum_stats,
            m_IsBlastn: false,
        }
    }

    pub fn from_program(program: EBlastProgramType) -> Result<Self, CException> {
        if program != eBlastTypeBlastn {
            NCBI_THROW!(CInputException, eInvalidInput, "Invalid program");
        }
        Ok(CGenericSearchArgs { m_IsBlastn: true, ..Self::new(false, false, true, false, false, true) })
    }
}

impl IBlastCmdLineArgs for CGenericSearchArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");

        // evalue cutoff
        if !self.m_IsIgBlast {
            let des = STR!("Expectation value (E) threshold for saving hits. Default = 10", if self.m_IsBlastn { " (1000 for blastn-short)" } else { "" });
            arg_desc.add_optional_key(kArgEvalue, "evalue", des, eDouble)?;
        } else {
            // igblastp, igblastn
            let default = if self.m_QueryIsProtein { "1" } else { "20" };
            arg_desc.add_default_key(kArgEvalue, "evalue", "Expectation value (E) threshold for saving hits ", eDouble, default)?;
        }

        // word size
        // Default values: blastn=11, megablast=28, others=3
        if !self.m_IsRpsBlast {
            let description = if self.m_QueryIsProtein {
                "Word size for wordfinder algorithm"
            } else {
                "Word size for wordfinder algorithm (length of best perfect match)"
            };
            arg_desc.add_optional_key(kArgWordSize, "int_value", description, eInteger)?;
            arg_desc.set_constraint(kArgWordSize, CArgAllowValuesGreaterThanOrEqual::new(if self.m_QueryIsProtein { 2 } else { 4 }))?;
        }

        if !self.m_IsRpsBlast && !self.m_IsTblastx {
            // gap open penalty
            arg_desc.add_optional_key(kArgGapOpen, "open_penalty", "Cost to open a gap", eInteger)?;
            // gap extend penalty
            arg_desc.add_optional_key(kArgGapExtend, "extend_penalty", "Cost to extend a gap", eInteger)?;
        }

        if self.m_ShowPercentIdentity && !self.m_IsIgBlast {
            arg_desc.set_current_group("Restrict search or results");
            arg_desc.add_optional_key(kArgPercentIdentity, "float_value", "Percent identity", eDouble)?;
            arg_desc.set_constraint(kArgPercentIdentity, CArgAllow_Doubles::new(0.0, 100.0))?;
        }

        if !self.m_IsIgBlast {
            arg_desc.set_current_group("Restrict search or results");
            arg_desc.add_optional_key(kArgQueryCovHspPerc, "float_value", "Percent query coverage per hsp", eDouble)?;
            arg_desc.set_constraint(kArgQueryCovHspPerc, CArgAllow_Doubles::new(0.0, 100.0))?;

            arg_desc.add_optional_key(kArgMaxHSPsPerSubject, "int_value", "Set maximum number of HSPs per subject sequence to save for each query", eInteger)?;
            arg_desc.set_constraint(kArgMaxHSPsPerSubject, CArgAllowValuesGreaterThanOrEqual::new(1))?;

            arg_desc.set_current_group("Extension options");
            // ungapped X-drop
            // Default values: blastn=20, megablast=10, others=7
            arg_desc.add_optional_key(kArgUngappedXDropoff, "float_value", "X-dropoff value (in bits) for ungapped extensions", eDouble)?;

            // Tblastx is ungapped only.
            if !self.m_IsTblastx {
                // initial gapped X-drop
                // Default values: blastn=30, megablast=20, tblastx=0, others=15
                arg_desc.add_optional_key(kArgGappedXDropoff, "float_value", "X-dropoff value (in bits) for preliminary gapped extensions", eDouble)?;

                // final gapped X-drop
                // Default values: blastn/megablast=50, tblastx=0, others=25
                arg_desc.add_optional_key(kArgFinalGappedXDropoff, "float_value", "X-dropoff value (in bits) for final gapped alignment", eDouble)?;
            }
        }
        arg_desc.set_current_group("Statistical options");
        // effective search space
        // Default value is the real size
        arg_desc.add_optional_key(kArgEffSearchSpace, "int_value", "Effective length of the search space", eInt8)?;
        arg_desc.set_constraint(kArgEffSearchSpace, CArgAllowValuesGreaterThanOrEqual::new(0))?;

        if !self.m_SuppressSumStats {
            arg_desc.add_optional_key(kArgSumStats, "bool_value", "Use sum statistics", eBoolean)?;
        }

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if args.is_set(kArgEvalue) {
            opt.set_evalue_threshold(args.get(kArgEvalue)?.as_double()?)?;
        }

        let (mut gap_open, mut gap_extend) = (0, 0);
        let has_matrix = args.is_set(kArgMatrixName);
        if has_matrix {
            let name = c_str(args.get(kArgMatrixName)?.as_string()?);
            unsafe { blast_get_protein_gap_existence_extend_params(name.as_ptr(), &mut gap_open, &mut gap_extend) };
        }

        if args.is_set(kArgGapOpen) {
            opt.set_gap_opening_cost(args.get(kArgGapOpen)?.as_integer()?)?;
        } else if has_matrix {
            opt.set_gap_opening_cost(gap_open)?;
        }

        if args.is_set(kArgGapExtend) {
            opt.set_gap_extension_cost(args.get(kArgGapExtend)?.as_integer()?)?;
        } else if has_matrix {
            opt.set_gap_extension_cost(gap_extend)?;
        }

        if args.is_set(kArgUngappedXDropoff) {
            opt.set_x_dropoff(args.get(kArgUngappedXDropoff)?.as_double()?)?;
        }
        if args.is_set(kArgGappedXDropoff) {
            opt.set_gap_x_dropoff(args.get(kArgGappedXDropoff)?.as_double()?)?;
        }
        if args.is_set(kArgFinalGappedXDropoff) {
            opt.set_gap_x_dropoff_final(args.get(kArgFinalGappedXDropoff)?.as_double()?)?;
        }

        if args.is_set(kArgWordSize) {
            let word_size = args.get(kArgWordSize)?.as_integer()?;
            if self.m_QueryIsProtein && word_size > 4 {
                opt.set_lookup_table_type(eCompressedAaLookupTable)?;
                opt.set_word_threshold(19.3)?;
                if word_size > 5 {
                    opt.set_word_threshold(21.0)?;
                }
                if word_size > 6 {
                    opt.set_word_threshold(20.25)?;
                }
            }
            opt.set_word_size(word_size)?;
        }

        if args.is_set(kArgEffSearchSpace) {
            unsafe { libc::setenv(c"OLD_FSC".as_ptr(), c"true".as_ptr(), 1) };
            opt.set_effective_search_space(args.get(kArgEffSearchSpace)?.as_int8()?)?;
        }

        if args.is_set(kArgPercentIdentity) {
            opt.set_percent_identity(args.get(kArgPercentIdentity)?.as_double()?)?;
        }
        if args.is_set(kArgQueryCovHspPerc) {
            opt.set_query_cov_hsp_perc(args.get(kArgQueryCovHspPerc)?.as_double()?)?;
        }
        if args.is_set(kArgMaxHSPsPerSubject) {
            opt.set_max_hsps_per_subject(args.get(kArgMaxHSPsPerSubject)?.as_integer()?)?;
        }
        if args.is_set(kArgSumStats) {
            opt.set_sum_statistics_mode(args.get(kArgSumStats)?.as_boolean()?)?;
        }
        Ok(())
    }
}

/// Argument class for collecting filtering options
pub struct CFilteringArgs {
    /// true if the query is protein
    m_QueryIsProtein: bool,
    /// Should filtering be applied by default?
    m_FilterByDefault: bool,
}

impl CFilteringArgs {
    pub fn new(query_is_protein: bool, filter_by_default: bool) -> Self {
        CFilteringArgs { m_QueryIsProtein: query_is_protein, m_FilterByDefault: filter_by_default }
    }

    /// Auxiliary method to tokenize the filtering string.
    fn x_tokenize_filtering_args(filtering_args: &[u8]) -> Result<Vec<string>, CException> {
        let mut output = Vec::new();
        NStr::split(filtering_args, b" ", &mut output, 0)?;
        if output.len() != 3 {
            NCBI_THROW!(CInputException, eInvalidInput, "Invalid number of arguments to filtering option");
        }
        Ok(output)
    }

    /// The first part of `ExtractAlgorithmOptions`, in a try block in the original
    fn x_extract_query_filters(&self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if self.m_QueryIsProtein && is(args, kArgSegFiltering)? {
            let seg_opts = args.get(kArgSegFiltering)?.as_string()?;
            if seg_opts == kDfltArgNoFiltering.as_bytes() {
                opt.set_seg_filtering(false)?;
            } else if seg_opts == kDfltArgApplyFiltering.as_bytes() {
                opt.set_seg_filtering(true)?;
            } else {
                let tokens = Self::x_tokenize_filtering_args(seg_opts)?;
                opt.set_seg_filtering_window(NStr::string_to_int(&tokens[0], 0, 10)?)?;
                opt.set_seg_filtering_locut(NStr::string_to_double(&tokens[1], 0)?)?;
                opt.set_seg_filtering_hicut(NStr::string_to_double(&tokens[2], 0)?)?;
            }
        }
        if !self.m_QueryIsProtein && is(args, kArgDustFiltering)? {
            let dust_opts = args.get(kArgDustFiltering)?.as_string()?;
            if dust_opts == kDfltArgNoFiltering.as_bytes() {
                opt.set_dust_filtering(false)?;
            } else if dust_opts == kDfltArgApplyFiltering.as_bytes() {
                opt.set_dust_filtering(true)?;
            } else {
                let tokens = Self::x_tokenize_filtering_args(dust_opts)?;
                opt.set_dust_filtering_level(NStr::string_to_int(&tokens[0], 0, 10)?)?;
                opt.set_dust_filtering_window(NStr::string_to_int(&tokens[1], 0, 10)?)?;
                opt.set_dust_filtering_linker(NStr::string_to_int(&tokens[2], 0, 10)?)?;
            }
        }
        Ok(())
    }
}

impl IBlastCmdLineArgs for CFilteringArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Query filtering options");

        if self.m_QueryIsProtein {
            arg_desc.add_default_key(
                kArgSegFiltering,
                "SEG_options",
                STR!("Filter query sequence with SEG (Format: '", kDfltArgApplyFiltering, "', 'window locut hicut', or '", kDfltArgNoFiltering, "' to disable)"),
                eString,
                if self.m_FilterByDefault { kDfltArgSegFiltering } else { kDfltArgNoFiltering },
            )?;
            arg_desc.add_default_key(kArgLookupTableMaskingOnly, "soft_masking", "Apply filtering locations as soft masks", eBoolean, kDfltArgLookupTableMaskingOnlyProt)?;
        } else {
            arg_desc.add_optional_key(
                kArgDustFiltering,
                "DUST_options",
                STR!(
                    "Filter query sequence with DUST (Format: '",
                    kDfltArgApplyFiltering,
                    "', 'level window linker', or '",
                    kDfltArgNoFiltering,
                    "' to disable) Default = '20 64 1' ('",
                    kDfltArgNoFiltering,
                    "' for blastn-short)"
                ),
                eString,
            )?;
            arg_desc.add_optional_key(kArgFilteringDb, "filtering_database", "BLAST database containing filtering elements (i.e.: repeats)", eString)?;

            arg_desc.add_optional_key(kArgWindowMaskerTaxId, "window_masker_taxid", "Enable WindowMasker filtering using a Taxonomic ID", eInteger)?;

            arg_desc.add_optional_key(kArgWindowMaskerDatabase, "window_masker_db", "Enable WindowMasker filtering using this repeats database.", eString)?;
            arg_desc.set_dependency(kArgWindowMaskerDatabase, eExcludes, kArgRemote);

            arg_desc.add_default_key(kArgLookupTableMaskingOnly, "soft_masking", "Apply filtering locations as soft masks", eBoolean, kDfltArgLookupTableMaskingOnlyNucl)?;
        }

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgLookupTableMaskingOnly)? {
            opt.set_mask_at_hash(args.get(kArgLookupTableMaskingOnly)?.as_boolean()?)?;
        }

        if let Err(e) = self.x_extract_query_filters(args, opt) {
            if !e.is_a("CStringException") {
                return Err(e);
            }
            // other string exceptions are ignored in the original
            if e.m_err_code == CStringException::eConvert {
                NCBI_THROW!(CInputException, eInvalidInput, "Invalid input for filtering parameters");
            }
        }

        let mut filter_dbs = 0;
        if args.is_set(kArgFilteringDb) {
            opt.set_repeat_filtering_db(Some(&c_str(args.get(kArgFilteringDb)?.as_string()?)))?;
            filter_dbs += 1;
        }
        if args.is_set(kArgWindowMaskerTaxId) {
            opt.set_window_masker_tax_id(args.get(kArgWindowMaskerTaxId)?.as_integer()?)?;
            filter_dbs += 1;
        }
        if args.is_set(kArgWindowMaskerDatabase) {
            let stat_file = args.get(kArgWindowMaskerDatabase)?.as_string()?;
            let type_ = CSeqMaskerIstatFactory::discover_stat_type(stat_file)?;
            if type_ != EStatType::eOBinary && type_ != EStatType::eBinary {
                NCBI_THROW!(CInputException, eInvalidInput, "Only optimized binary windowmasker stat files are supported");
            }
            opt.set_window_masker_database(Some(&c_str(stat_file)))?;
            filter_dbs += 1;
        }
        if filter_dbs > 1 {
            let msg = STR!("Please specify at most one of ", kArgFilteringDb, ", ", kArgWindowMaskerTaxId, ", or ", kArgWindowMaskerDatabase, ".");
            NCBI_THROW!(CInputException, eInvalidInput, msg);
        }
        Ok(())
    }
}

/// Defines values for match and mismatch in nucleotide comparisons as well as non-greedy extension
pub struct CNuclArgs;

impl IBlastCmdLineArgs for CNuclArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");

        // blastn mismatch penalty
        arg_desc.add_optional_key(kArgMismatch, "penalty", "Penalty for a nucleotide mismatch", eInteger)?;
        arg_desc.set_constraint(kArgMismatch, CArgAllowValuesLessThanOrEqual::new(0))?;

        // blastn match reward
        arg_desc.add_optional_key(kArgMatch, "reward", "Reward for a nucleotide match", eInteger)?;
        arg_desc.set_constraint(kArgMatch, CArgAllowValuesGreaterThanOrEqual::new(0))?;

        arg_desc.set_current_group("Extension options");
        arg_desc.add_flag(kArgNoGreedyExtension, "Use non-greedy dynamic programming extension", true)?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, options: &CBlastOptions) -> Result<(), CException> {
        if args.is_set(kArgMismatch) {
            options.set_mismatch_penalty(args.get(kArgMismatch)?.as_integer()?)?;
        }
        if args.is_set(kArgMatch) {
            options.set_match_reward(args.get(kArgMatch)?.as_integer()?)?;
        }
        if args.is_set(kArgNoGreedyExtension) {
            options.set_gap_extn_algorithm(eDynProgScoreOnly)?;
            options.set_gap_traceback_algorithm(eDynProgTbck)?;
        }
        Ok(())
    }
}

/// Value to specify coding template type
pub const kTemplType_Coding: &str = "coding";
/// Value to specify optimal template type
pub const kTemplType_Optimal: &str = "optimal";
/// Value to specify coding+optimal template type
pub const kTemplType_CodingAndOptimal: &str = "coding_and_optimal";

/// Argument class to retrieve discontiguous megablast arguments
pub struct CDiscontiguousMegablastArgs;

impl IBlastCmdLineArgs for CDiscontiguousMegablastArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Extension options");
        // FIXME: this can be applied to any program, but since it was only offered in megablast, we're putting it here
        arg_desc.add_optional_key(kArgMinRawGappedScore, "int_value", "Minimum raw gapped score to keep an alignment in the preliminary gapped and traceback stages", eInteger)?;

        arg_desc.set_current_group("Discontiguous MegaBLAST options");

        arg_desc.add_optional_key(kArgDMBTemplateType, "type", "Discontiguous MegaBLAST template type", eString)?;
        arg_desc.set_constraint(kArgDMBTemplateType, CArgAllow_Strings::new(&[kTemplType_Coding, kTemplType_Optimal, kTemplType_CodingAndOptimal]))?;
        arg_desc.set_dependency(kArgDMBTemplateType, eRequires, kArgDMBTemplateLength);

        arg_desc.add_optional_key(kArgDMBTemplateLength, "int_value", "Discontiguous MegaBLAST template length", eInteger)?;
        arg_desc.set_constraint(kArgDMBTemplateLength, CArgAllowIntegerSet::new(BTreeSet::from([16, 18, 21]))?)?;
        arg_desc.set_dependency(kArgDMBTemplateLength, eRequires, kArgDMBTemplateType);

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, options: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgMinRawGappedScore)? {
            options.set_cutoff_score(args.get(kArgMinRawGappedScore)?.as_integer()?)?;
        }
        if is(args, kArgDMBTemplateType)? {
            let type_ = args.get(kArgDMBTemplateType)?.as_string()?;
            let temp_type: EDiscWordType = if type_ == kTemplType_Coding.as_bytes() {
                eMBWordCoding
            } else if type_ == kTemplType_Optimal.as_bytes() {
                eMBWordOptimal
            } else if type_ == kTemplType_CodingAndOptimal.as_bytes() {
                eMBWordTwoTemplates
            } else {
                ncbi_toolkit::corelib::ncbiexpt::abort()
            };
            options.set_mb_template_type(temp_type as u8)?;
        }
        if is(args, kArgDMBTemplateLength)? {
            options.set_mb_template_length(args.get(kArgDMBTemplateLength)?.as_integer()? as u8)?;
        }
        Ok(())
    }
}

/// Argument class for collecting composition based statistics options
pub struct CCompositionBasedStatsArgs {
    /// Are options 2 and 3 supported
    m_Is2and3Supported: bool,
    /// Default option
    m_DefaultOpt: &'static str,
    /// Non standard description for option zero
    m_ZeroOptDescr: &'static str,
}

impl CCompositionBasedStatsArgs {
    pub fn new(is_2and3supported: bool, default_option: &'static str, zero_option_descr: &'static str) -> Self {
        CCompositionBasedStatsArgs { m_Is2and3Supported: is_2and3supported, m_DefaultOpt: default_option, m_ZeroOptDescr: zero_option_descr }
    }
}

impl Default for CCompositionBasedStatsArgs {
    fn default() -> Self {
        Self::new(true, kDfltArgCompBasedStats, "")
    }
}

/// Auxiliary function to set the composition based statistics and smith waterman options
fn s_set_composition_based_stats(opt: &CBlastOptions, comp_stat_string: &[u8], smith_waterman_value: bool, ungapped: Option<bool>) -> Result<(), CException> {
    let at = |i: usize| comp_stat_string.get(i).copied().unwrap_or(0);
    let program = opt.get_program();
    if [eBlastp, eTblastn, ePSIBlast, ePSITblastn, eRPSBlast, eRPSTblastn, eBlastx, eDeltaBlast].contains(&program) {
        let is_rps = program == eRPSBlast || program == eRPSTblastn;
        let mut compo_mode = match at(0) {
            b'0' | b'F' | b'f' => eNoCompositionBasedStats,
            b'1' => eCompositionBasedStats,
            b'D' | b'd' => {
                if is_rps {
                    eNoCompositionBasedStats
                } else if program == eDeltaBlast {
                    eCompositionBasedStats
                } else {
                    eCompositionMatrixAdjust
                }
            }
            b'2' => eCompositionMatrixAdjust,
            b'3' => eCompoForceFullMatrixAdjust,
            b'T' | b't' => {
                if is_rps || program == eDeltaBlast {
                    eCompositionBasedStats
                } else {
                    eCompositionMatrixAdjust
                }
            }
            _ => eNoCompositionBasedStats,
        };

        if program == ePSITblastn {
            compo_mode = eNoCompositionBasedStats;
        }

        if ungapped == Some(true) && compo_mode != eNoCompositionBasedStats {
            NCBI_THROW!(
                CInputException,
                eInvalidInput,
                "Composition-adjusted searched are not supported with an ungapped search, please add -comp_based_stats F or do a gapped search"
            );
        }

        opt.set_composition_based_stats(compo_mode)?;
        if program == eBlastp && compo_mode != eNoCompositionBasedStats && at(1).eq_ignore_ascii_case(&b'u') {
            opt.set_unified_p(1)?;
        }
        opt.set_smith_waterman_mode(smith_waterman_value)?;
    }
    Ok(())
}

impl IBlastCmdLineArgs for CCompositionBasedStatsArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // composition based statistics, keep in sync with ECompoAdjustModes documentation in composition_constants.h

        let zero_opt = if !self.m_ZeroOptDescr.is_empty() {
            STR!("    0 or F or f: ", self.m_ZeroOptDescr, "\n")
        } else {
            "    0 or F or f: No composition-based statistics\n".into()
        };
        let one_opt_insrt = if self.m_Is2and3Supported { "" } else { " or T or t" };
        let more_opts = if self.m_Is2and3Supported {
            "    2 or T or t : Composition-based score adjustment as in Bioinformatics 21:902-911,\n    2005, conditioned on sequence properties\n    3: Composition-based score adjustment as in Bioinformatics 21:902-911,\n    2005, unconditionally\n"
        } else {
            ""
        };
        let legend = STR!(
            "Use composition-based statistics:\n    D or d: default (equivalent to ",
            self.m_DefaultOpt,
            " )\n",
            zero_opt,
            "    1",
            one_opt_insrt,
            ": Composition-based statistics as in NAR 29:2994-3005, 2001\n",
            more_opts
        );
        arg_desc.add_default_key(kArgCompBasedStats, "compo", legend, eString, self.m_DefaultOpt)?;

        arg_desc.set_current_group("Miscellaneous options");
        // Use Smith-Waterman algorithm in traceback stage
        // FIXME: available only for gapped blastp/tblastn, and with composition-based statistics
        arg_desc.add_flag(kArgUseSWTraceback, "Compute locally optimal Smith-Waterman alignments?", true)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgCompBasedStats)? {
            let ungapped = if args.exist(kArgUngapped) { Some(is(args, kArgUngapped)?) } else { None };
            s_set_composition_based_stats(opt, args.get(kArgCompBasedStats)?.as_string()?, is(args, kArgUseSWTraceback)?, ungapped)?;
        }
        Ok(())
    }
}

/// Argument class for collecting gapped options
pub struct CGappedArgs;

impl IBlastCmdLineArgs for CGappedArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        // perform gapped search
        arg_desc.set_current_group("Extension options");
        arg_desc.add_flag(kArgUngapped, "Perform ungapped alignment only?", true)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, options: &CBlastOptions) -> Result<(), CException> {
        options.set_gapped_mode(!is(args, kArgUngapped)?)
    }
}

/// Argument class for collecting the largest intron size
pub struct CLargestIntronSizeArgs;

impl IBlastCmdLineArgs for CLargestIntronSizeArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // largest intron length
        arg_desc.add_default_key(
            kArgMaxIntronLength,
            "length",
            "Length of the largest intron allowed in a translated nucleotide sequence when linking multiple distinct alignments",
            eInteger,
            kDfltArgMaxIntronLength.to_string(),
        )?;
        arg_desc.set_constraint(kArgMaxIntronLength, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgMaxIntronLength)? {
            opt.set_longest_intron_length(args.get(kArgMaxIntronLength)?.as_integer()?)?;
        }
        Ok(())
    }
}

/// Argument class for collecting the frame shift penalty for out-of-frame searches
pub struct CFrameShiftArgs;

impl IBlastCmdLineArgs for CFrameShiftArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        // applicable in blastx/tblastn, off by default
        arg_desc.add_optional_key(
            kArgFrameShiftPenalty,
            "frameshift",
            "Frame shift penalty (for use with out-of-frame gapped alignment in blastx or tblastn, default ignored)",
            eInteger,
        )?;
        arg_desc.set_constraint(kArgFrameShiftPenalty, CArgAllowValuesGreaterThanOrEqual::new(1))?;
        arg_desc.set_dependency(kArgFrameShiftPenalty, eExcludes, kArgUngapped);
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgFrameShiftPenalty)? {
            if is(args, kArgCompBasedStats)? {
                let cbs = args.get(kArgCompBasedStats)?.as_string()?.first().copied().unwrap_or(0);
                if !matches!(cbs, b'0' | b'F' | b'f') {
                    NCBI_THROW!(
                        CInputException,
                        eInvalidInput,
                        "Composition-adjusted searches are not supported with Out-Of-Frame option, please add -comp_based_stats F "
                    );
                }
            }
            opt.set_out_of_frame_mode(true)?;
            opt.set_frame_shift_penalty(args.get(kArgFrameShiftPenalty)?.as_integer()?)?;
        }
        Ok(())
    }
}

/// Auxiliary class to validate the genetic code input
struct CArgAllowGeneticCodeInteger;

impl CArgAllow for CArgAllowGeneticCodeInteger {
    /// Overloaded method from CArgAllow
    fn verify(&self, value: &[u8]) -> Result<bool, CException> {
        let val = NStr::string_to_int(value, 0, 10)?;
        Ok(matches!(val, 1..=6 | 9..=16 | 21..=31 | 33))
    }
    fn get_usage(&self) -> string {
        "values between: 1-6, 9-16, 21-31, 33".into()
    }
}

/// Argument class for collecting the genetic codes: which one
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ETarget {
    /// Query genetic code
    eQuery,
    /// Database genetic code
    eDatabase,
}

/// Argument class to retrieve and set the genetic code for all sequences
pub struct CGeneticCodeArgs {
    /// Genetic code target
    m_Target: ETarget,
}

impl CGeneticCodeArgs {
    pub fn new(t: ETarget) -> Self {
        CGeneticCodeArgs { m_Target: t }
    }
}

impl IBlastCmdLineArgs for CGeneticCodeArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        let (name, comment) = if self.m_Target == ETarget::eQuery {
            arg_desc.set_current_group("Input query options");
            // query genetic code
            (
                kArgQueryGeneticCode,
                "Genetic code to use to translate query (see https://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=cgencodes for details)\n",
            )
        } else {
            arg_desc.set_current_group("General search options");
            // DB genetic code
            (kArgDbGeneticCode, "Genetic code to use to translate database/subjects (see user manual for details)\n")
        };
        arg_desc.add_default_key(name, "int_value", comment, eInteger, BLAST_GENETIC_CODE.to_string())?;
        arg_desc.set_constraint(name, CArgAllowGeneticCodeInteger)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        let program = opt.get_program();
        if self.m_Target == ETarget::eQuery && is(args, kArgQueryGeneticCode)? {
            opt.set_query_genetic_code(args.get(kArgQueryGeneticCode)?.as_integer()?)?;
        }
        if self.m_Target == ETarget::eDatabase && is(args, kArgDbGeneticCode)? && (program == eTblastn || program == eTblastx) {
            opt.set_db_genetic_code(args.get(kArgDbGeneticCode)?.as_integer()?)?;
        }
        Ok(())
    }
}

/// Argument class to retrieve the gap trigger option
pub struct CGapTriggerArgs {
    /// true if the query is protein
    m_QueryIsProtein: bool,
}

impl CGapTriggerArgs {
    pub fn new(query_is_protein: bool) -> Self {
        CGapTriggerArgs { m_QueryIsProtein: query_is_protein }
    }
}

impl IBlastCmdLineArgs for CGapTriggerArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Extension options");
        let default_value = if self.m_QueryIsProtein { BLAST_GAP_TRIGGER_PROT } else { BLAST_GAP_TRIGGER_NUCL };
        arg_desc.add_default_key(kArgGapTrigger, "float_value", "Number of bits to trigger gapping", eDouble, NStr::double_to_string(default_value))?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgGapTrigger)? {
            opt.set_gap_trigger(args.get(kArgGapTrigger)?.as_double()?)?;
        }
        Ok(())
    }
}

/// Argument class to collect PSSM engine options
pub struct CPssmEngineArgs {
    /// Are these arguments for Delta Blast
    m_IsDeltaBlast: bool,
}

impl CPssmEngineArgs {
    pub fn new(is_deltablast: bool) -> Self {
        CPssmEngineArgs { m_IsDeltaBlast: is_deltablast }
    }
}

impl IBlastCmdLineArgs for CPssmEngineArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("PSSM engine options");

        // Pseudo count
        arg_desc.add_default_key(kArgPSIPseudocount, "pseudocount", "Pseudo-count value used when constructing PSSM", eInteger, PSI_PSEUDO_COUNT_CONST.to_string())?;

        if self.m_IsDeltaBlast {
            arg_desc.add_default_key(
                kArgDomainInclusionEThreshold,
                "ethresh",
                "E-value inclusion threshold for alignments with conserved domains",
                eDouble,
                NStr::double_to_string(DELTA_INCLUSION_ETHRESH),
            )?;
        }

        // Evalue inclusion threshold
        arg_desc.add_default_key(
            kArgPSIInclusionEThreshold,
            "ethresh",
            "E-value inclusion threshold for pairwise alignments",
            eDouble,
            NStr::double_to_string(PSI_INCLUSION_ETHRESH),
        )?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgPSIPseudocount)? {
            opt.set_pseudo_count(args.get(kArgPSIPseudocount)?.as_integer()?)?;
        }
        if is(args, kArgPSIInclusionEThreshold)? {
            opt.set_inclusion_threshold(args.get(kArgPSIInclusionEThreshold)?.as_double()?)?;
        }
        if args.is_set(kArgDomainInclusionEThreshold) {
            opt.set_domain_inclusion_threshold(args.get(kArgDomainInclusionEThreshold)?.as_double()?)?;
        }
        Ok(())
    }
}

/// Argument class to import/export the search strategy
pub struct CSearchStrategyArgs;

impl CSearchStrategyArgs {
    /// Get the input stream for the search strategy
    pub fn get_import_stream(&self, args: &CArgs) -> Result<Option<CNcbiIstreamRef>, CException> {
        if args.is_set(kArgInputSearchStrategy) { args.get(kArgInputSearchStrategy)?.as_input_file().map(Some) } else { Ok(None) }
    }

    /// Get the output stream for the search strategy
    pub fn get_export_stream(&self, args: &CArgs) -> Result<Option<CNcbiOstream>, CException> {
        if args.is_set(kArgOutputSearchStrategy) { args.get(kArgOutputSearchStrategy)?.as_output_file(0).map(Some) } else { Ok(None) }
    }
}

impl IBlastCmdLineArgs for CSearchStrategyArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Search strategy options");
        arg_desc.add_optional_key(kArgInputSearchStrategy, "filename", "Search strategy to use", eInputFile)?;
        arg_desc.add_optional_key(kArgOutputSearchStrategy, "filename", "File name to record the search strategy used", eOutputFile)?;
        arg_desc.set_dependency(kArgInputSearchStrategy, eExcludes, kArgOutputSearchStrategy);
        arg_desc.set_current_group("");
        Ok(())
    }
}

/// Type of the target database of PSI-BLAST
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ETargetDatabase {
    /// Traditional, iterated PSI-BLAST
    eProteinDb,
    /// PSI-Tblastn, non-iterated
    eNucleotideDb,
}
use ETargetDatabase::*;

/// Argument class to collect options specific to PSI-BLAST
pub struct CPsiBlastArgs {
    /// Molecule of the database
    m_DbTarget: ETargetDatabase,
    /// number of iterations to perform
    m_NumIterations: usize,
    /// checkpoint output file
    m_CheckPointOutput: Option<CAutoOutputFileReset>,
    /// ASCII matrix output file
    m_AsciiMatrixOutput: Option<CAutoOutputFileReset>,
    /// PSSM
    m_Pssm: Option<Arc<CPssmWithParameters>>,
    /// Are the aruments set up for Delta Blast
    m_IsDeltaBlast: bool,
    /// Save PSSM after the last database search
    m_SaveLastPssm: bool,
}

impl CPsiBlastArgs {
    pub fn new(db_target: ETargetDatabase, is_deltablast: bool) -> Self {
        CPsiBlastArgs {
            m_DbTarget: db_target,
            m_NumIterations: 1,
            m_CheckPointOutput: None,
            m_AsciiMatrixOutput: None,
            m_Pssm: None,
            m_IsDeltaBlast: is_deltablast,
            m_SaveLastPssm: false,
        }
    }

    /// Retrieve the number of iterations to perform
    pub fn get_number_of_iterations(&self) -> usize {
        self.m_NumIterations
    }
    /// Set the number of iterations to perform
    pub fn set_number_of_iterations(&mut self, num_iters: u32) {
        self.m_NumIterations = num_iters as usize;
    }
    /// Returns true if checkpoint PSSM is required to be printed
    pub fn requires_check_point_output(&self) -> bool {
        self.m_CheckPointOutput.is_some()
    }
    /// Get the checkpoint file output stream, or none if it was not requested
    pub fn get_check_point_output_stream(&mut self) -> Option<CNcbiOstream> {
        self.m_CheckPointOutput.as_mut().map(|o| o.get_stream())
    }
    /// Returns true if ASCII PSSM is required to be printed
    pub fn requires_ascii_pssm_output(&self) -> bool {
        self.m_AsciiMatrixOutput.is_some()
    }
    /// Get the ASCII matrix output stream, or none if it was not requested
    pub fn get_ascii_matrix_output_stream(&mut self) -> Option<CNcbiOstream> {
        self.m_AsciiMatrixOutput.as_mut().map(|o| o.get_stream())
    }
    /// Get the PSSM read from checkpoint file
    pub fn get_input_pssm(&self) -> Option<Arc<CPssmWithParameters>> {
        self.m_Pssm.clone()
    }
    /// Set the PSSM read from saved search strategy
    pub fn set_input_pssm(&mut self, pssm: Option<Arc<CPssmWithParameters>>) {
        self.m_Pssm = pssm;
    }
    /// Should PSSM after last database search be saved
    pub fn get_save_last_pssm(&self) -> bool {
        self.m_SaveLastPssm
    }
    /// Set the on/off switch for saving PSSM after the last database search
    pub fn set_save_last_pssm(&mut self, b: bool) {
        self.m_SaveLastPssm = b;
    }

    /// Auxiliary function to create a PSSM from a multiple sequence alignment file
    fn x_create_pssm_from_msa(mut input_stream: CNcbiIstreamRef, opt: &CBlastOptions, save_ascii_pssm: bool, msa_master_idx: u32, ignore_pssm_tmplt_seq: bool) -> Result<Arc<CPssmWithParameters>, CException> {
        let psiblast_opts = unsafe {
            let mut p = null_mut();
            psi_blast_options_new(&mut p);
            CPSIBlastOptions::new(p)
        };
        let diags = CPSIDiagnosticsRequest::new(unsafe { psi_diagnostics_request_new_ex(save_ascii_pssm as u8) });
        let (psiblast_opts, diags) = unsafe {
            (*psiblast_opts.get()).nsg_compatibility_mode = ignore_pssm_tmplt_seq as u8;
            (*psiblast_opts.get(), *diags.get())
        };
        let mut pssm_input =
            CPsiBlastInputClustalW::new(&mut input_stream, &psiblast_opts, opt.get_matrix_name().as_deref(), Some(&diags), None, opt.get_gap_opening_cost(), opt.get_gap_extension_cost(), msa_master_idx)?;
        Ok(Arc::new(CPssmEngine::from_data(&mut pssm_input)?.run()?))
    }

    fn x_read_pssm(mut in_: CNcbiIstreamRef) -> Result<CPssmWithParameters, CException> {
        let format = CFormatGuess::format(&mut in_);
        let data = in_.read_rest();
        match format {
            EFormat::eBinaryASN => CObjectIStreamAsnBinary::new(&data, eFNP_Default).read(),
            EFormat::eTextASN => CObjectIStreamAsn::new(&data, eFNP_Default).read(),
            EFormat::eXml => CObjectIStreamXml::new(&data, eFNP_Default).read(),
            _ => NCBI_THROW!(CInputException, eInvalidInput, "Unsupported format for PSSM"),
        }
    }
}

impl IBlastCmdLineArgs for CPsiBlastArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        if self.m_DbTarget == eNucleotideDb {
            arg_desc.set_current_group("PSI-TBLASTN options");

            // PSI-tblastn checkpoint
            arg_desc.add_optional_key(kArgPSIInputChkPntFile, "psi_chkpt_file", "PSI-TBLASTN checkpoint file", eInputFile)?;
            arg_desc.set_dependency(kArgPSIInputChkPntFile, eExcludes, kArgRemote);
        } else {
            arg_desc.set_current_group("PSI-BLAST options");

            // Number of iterations
            arg_desc.add_default_key(
                kArgPSINumIterations,
                "int_value",
                "Number of iterations to perform (0 means run until convergence)",
                eInteger,
                kDfltArgPSINumIterations.to_string(),
            )?;
            arg_desc.set_constraint(kArgPSINumIterations, CArgAllowValuesGreaterThanOrEqual::new(0))?;
            arg_desc.set_dependency(kArgPSINumIterations, eExcludes, kArgRemote);

            // checkpoint file
            arg_desc.add_optional_key(kArgPSIOutputChkPntFile, "checkpoint_file", "File name to store checkpoint file", eOutputFile)?;
            // ASCII matrix file
            arg_desc.add_optional_key(kArgAsciiPssmOutputFile, "ascii_mtx_file", "File name to store ASCII version of PSSM", eOutputFile)?;

            arg_desc.add_flag(kArgSaveLastPssm, "Save PSSM after the last database search", true)?;
            arg_desc.add_flag(kArgSaveAllPssms, "Save PSSM after each iteration (file name is given in -save_pssm or -save_ascii_pssm options)", true)?;

            if !self.m_IsDeltaBlast {
                let msa_exclusions = [kArgPSIInputChkPntFile, kArgQuery, kArgQueryLocation, kArgPHIPatternFile];
                arg_desc.set_current_group("PSSM engine options");

                // MSA restart file
                arg_desc.add_optional_key(kArgMSAInputFile, "align_restart", "File name of multiple sequence alignment to restart PSI-BLAST", eInputFile)?;
                for exclusion in msa_exclusions {
                    arg_desc.set_dependency(kArgMSAInputFile, eExcludes, exclusion);
                }

                arg_desc.add_optional_key(
                    kArgMSAMasterIndex,
                    "index",
                    "Ordinal number (1-based index) of the sequence to use as a master in the multiple sequence alignment. If not provided, the first sequence in the multiple sequence alignment will be used",
                    eInteger,
                )?;
                arg_desc.set_constraint(kArgMSAMasterIndex, CArgAllowValuesGreaterThanOrEqual::new(1))?;
                for exclusion in msa_exclusions {
                    arg_desc.set_dependency(kArgMSAMasterIndex, eExcludes, exclusion);
                }
                arg_desc.set_dependency(kArgMSAMasterIndex, eRequires, kArgMSAInputFile);
                arg_desc.set_dependency(kArgMSAMasterIndex, eExcludes, kArgIgnoreMsaMaster);

                arg_desc.add_flag(kArgIgnoreMsaMaster, "Ignore the master sequence when creating PSSM", true)?;
                for exclusion in msa_exclusions {
                    arg_desc.set_dependency(kArgIgnoreMsaMaster, eExcludes, exclusion);
                }
                arg_desc.set_dependency(kArgIgnoreMsaMaster, eRequires, kArgMSAInputFile);

                // PSI-BLAST checkpoint
                arg_desc.add_optional_key(kArgPSIInputChkPntFile, "psi_chkpt_file", "PSI-BLAST checkpoint file", eInputFile)?;
                arg_desc.set_dependency(kArgPSIInputChkPntFile, eExcludes, kArgRemote);
            }
        }

        if !self.m_IsDeltaBlast {
            arg_desc.set_dependency(kArgPSIInputChkPntFile, eExcludes, kArgQuery);
            arg_desc.set_dependency(kArgPSIInputChkPntFile, eExcludes, kArgQueryLocation);
        }
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if self.m_DbTarget == eProteinDb {
            if is(args, kArgPSINumIterations)? && self.m_NumIterations == 1 {
                self.m_NumIterations = args.get(kArgPSINumIterations)?.as_integer()? as usize;
            }

            for name in [kArgSaveLastPssm, kArgSaveAllPssms] {
                if args.is_set(name) && !args.is_set(kArgPSIOutputChkPntFile) && !args.is_set(kArgAsciiPssmOutputFile) {
                    NCBI_THROW!(CInputException, eInvalidInput, STR!(name, " option requires ", kArgPSIOutputChkPntFile, " or ", kArgAsciiPssmOutputFile));
                }
            }

            let kSaveAllPssms = args.is_set(kArgSaveAllPssms);
            if args.is_set(kArgPSIOutputChkPntFile) {
                self.m_CheckPointOutput = Some(CAutoOutputFileReset::new(args.get(kArgPSIOutputChkPntFile)?.as_string()?, kSaveAllPssms));
            }
            let kSaveAsciiPssm = is(args, kArgAsciiPssmOutputFile)?;
            if kSaveAsciiPssm {
                self.m_AsciiMatrixOutput = Some(CAutoOutputFileReset::new(args.get(kArgAsciiPssmOutputFile)?.as_string()?, kSaveAllPssms));
            }
            if args.is_set(kArgMSAInputFile) {
                let in_ = args.get(kArgMSAInputFile)?.as_input_file()?;
                let mut msa_master_idx = 0;
                if is(args, kArgMSAMasterIndex)? {
                    msa_master_idx = args.get(kArgMSAMasterIndex)?.as_integer()? as u32 - 1;
                }
                self.m_Pssm = Some(Self::x_create_pssm_from_msa(in_, opt, kSaveAsciiPssm, msa_master_idx, is(args, kArgIgnoreMsaMaster)?)?);
            }
            if !self.m_IsDeltaBlast {
                opt.set_ignore_msa_master(is(args, kArgIgnoreMsaMaster)?)?;
            }

            if args.is_set(kArgSaveLastPssm) {
                self.m_SaveLastPssm = true;
            }
        }

        if args.is_set(kArgPSIInputChkPntFile) {
            let arg = args.get(kArgPSIInputChkPntFile)?;
            debug_assert!(self.m_Pssm.is_none());
            match Self::x_read_pssm(arg.as_input_file()?) {
                Ok(pssm) => self.m_Pssm = Some(Arc::new(pssm)),
                Err(e) if e.is_a("CSerialException") => {
                    NCBI_THROW!(CInputException, eInvalidInput, STR!("Unrecognized format for PSSM in ", arg.as_string()?, " (must be PssmWithParameters)"))
                }
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

/// Argument class to collect options specific to PHI-BLAST
pub struct CPhiBlastArgs;

impl IBlastCmdLineArgs for CPhiBlastArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("PHI-BLAST options");
        arg_desc.add_optional_key(kArgPHIPatternFile, "file", "File name containing pattern to search", eInputFile)?;
        arg_desc.set_dependency(kArgPHIPatternFile, eExcludes, kArgPSIInputChkPntFile);
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if args.is_set(kArgPHIPatternFile) {
            let mut in_ = args.get(kArgPHIPatternFile)?.as_input_file()?;
            let mut pattern = string::new();
            let mut line = string::new();
            loop {
                ncbi_getline(&mut in_, &mut line, b'\n');
                // `getline` with a buffer of 4096 characters fails for longer lines
                if in_.fail() || line.len() > 4095 {
                    break;
                }
                if let Some(nul) = line.iter().position(|&c| c == 0) {
                    line.truncate(nul);
                }
                let ltype = &line[..line.len().min(2)];
                if ltype == b"ID" || ltype == b"PA" {
                    let Some(rest) = line.get(4..) else {
                        return Err(out_of_range(line!(), "basic_string"));
                    };
                    if ltype == b"PA" {
                        pattern = rest.to_vec();
                    }
                }
            }

            if pattern.is_empty() {
                NCBI_THROW!(CInputException, eInvalidInput, "PHI pattern not read");
            }
            let is_dna = unsafe { blast_query_is_nucleotide(opt.get_program_type()) } != 0;
            opt.set_phi_pattern(Some(&c_str(&pattern)), is_dna)?;
        }
        Ok(())
    }
}

/// Argument class to collect options specific to KBLASTP
pub struct CKBlastpArgs {
    /// Jaccard distance
    m_JDistance: f64,
    /// Minimal number of hits
    m_MinHits: i32,
    /// Number of candidate sequences to process with BLAST
    m_CandidateSeqs: i32,
}

impl CKBlastpArgs {
    pub fn new() -> Self {
        CKBlastpArgs { m_JDistance: 0.10, m_MinHits: 0, m_CandidateSeqs: 1000 }
    }
    /// Get the Jaccard distance
    pub fn get_jaccard_distance(&self) -> f64 {
        self.m_JDistance
    }
    /// Get the minimum number of LSH hits (0 if none are required)
    pub fn get_min_hits(&self) -> i32 {
        self.m_MinHits
    }
    /// Get number of candidates to try BLAST on
    pub fn get_candidate_seqs(&self) -> i32 {
        self.m_CandidateSeqs
    }
}

impl IBlastCmdLineArgs for CKBlastpArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("KBLASTP options");
        arg_desc.add_default_key(kArgJDistance, "threshold", "Jaccard Distance", eDouble, kDfltArgJDistance)?;
        arg_desc.add_default_key(kArgMinHits, "minhits", "minimal number of LSH matches", eInteger, kDfltArgMinHits)?;
        arg_desc.add_default_key(kArgCandidateSeqs, "candidates", "Number of candidate sequences to process with BLAST", eInteger, kDfltArgCandidateSeqs)
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        if args.exist(kArgJDistance) {
            self.m_JDistance = args.get(kArgJDistance)?.as_double()?;
        }
        if args.exist(kArgMinHits) {
            self.m_MinHits = args.get(kArgMinHits)?.as_integer()?;
        }
        if args.exist(kArgCandidateSeqs) {
            self.m_CandidateSeqs = args.get(kArgCandidateSeqs)?.as_integer()?;
        }
        Ok(())
    }
}

/// Argument class to collect options specific to DELTA-BLAST
#[derive(Default)]
pub struct CDeltaBlastArgs {
    /// Conserved Domain Database
    m_DomainDb: Option<Arc<CSearchDatabase>>,
    /// Is printing CDD hits requested
    m_ShowDomainHits: bool,
}

impl CDeltaBlastArgs {
    /// Get domain database
    pub fn get_domain_database(&self) -> Option<Arc<CSearchDatabase>> {
        self.m_DomainDb.clone()
    }
    /// Get show domain hits option value
    pub fn get_show_domain_hits(&self) -> bool {
        self.m_ShowDomainHits
    }
}

impl IBlastCmdLineArgs for CDeltaBlastArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("DELTA-BLAST options");
        arg_desc.add_default_key(kArgRpsDb, "database_name", "BLAST domain database name", eString, kDfltArgRpsDb)?;
        arg_desc.add_flag(kArgShowDomainHits, "Show domain hits", true)?;
        arg_desc.set_dependency(kArgShowDomainHits, eExcludes, kArgRemote);
        arg_desc.set_dependency(kArgShowDomainHits, eExcludes, kArgSubject);
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        self.m_DomainDb = Some(Arc::new(CSearchDatabase::new(args.get(kArgRpsDb)?.as_string()?, EMoleculeType::eBlastDbIsProtein)));
        if args.exist(kArgShowDomainHits) {
            self.m_ShowDomainHits = is(args, kArgShowDomainHits)?;
        }
        Ok(())
    }
}

/// Argument class to collect options specific to igBLAST
pub struct CIgBlastArgs {
    /// Is this a protein search?
    m_IsProtein: bool,
    /// Igblast options to fill
    m_IgOptions: Option<Rc<CIgBlastOptions>>,
    /// scope to get sequences
    m_Scope: Option<CScope>,
}

impl CIgBlastArgs {
    pub fn new(is_protein: bool) -> Self {
        CIgBlastArgs { m_IsProtein: is_protein, m_IgOptions: None, m_Scope: None }
    }

    pub fn get_ig_blast_options(&self) -> Option<Rc<CIgBlastOptions>> {
        self.m_IgOptions.clone()
    }

    pub fn add_ig_sequence_scope(&self, scope: &CScope) {
        if let Some(m_Scope) = &self.m_Scope {
            // Add the scope with a lower priority to avoid conflicts
            scope.add_scope(m_Scope, CBlastDatabaseArgs::kSubjectsDataLoaderPriority);
        }
    }
}

fn s_register_om_data_loader(db_handle: Arc<CSeqDB>) -> Result<string, CException> {
    // the blast formatter requires that the database coexist in the same scope with the query sequences
    let om = CObjectManager::get_instance();
    CBlastDbDataLoader::register_in_object_manager_db(om, db_handle.clone(), true, EIsDefault::eDefault, CBlastDatabaseArgs::kSubjectsDataLoaderPriority)?;
    CBlastDbDataLoader::get_loader_name_from_db(&db_handle)
}

impl IBlastCmdLineArgs for CIgBlastArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Ig-BLAST options");
        const suffix: [&str; 3] = ["V", "D", "J"];
        const df_num_align: [i32; 3] = [3, 3, 3];
        let num_genes = if self.m_IsProtein { 1 } else { 3 };

        for gene in 0..num_genes {
            // Subject sequence input: TODO disabled for now, in the original too
            // Germline database file name
            let arg_db = STR!(kArgGLDatabase, suffix[gene]);
            arg_desc.add_optional_key(&arg_db, "germline_database_name", "Germline database name", eString)?;
            // Number of alignments to show
            let arg_na = STR!(kArgGLNumAlign, suffix[gene]);
            arg_desc.add_default_key(&arg_na, "int_value", "Number of Germline sequences to show alignments for", eInteger, df_num_align[gene].to_string())?;
            // Seqidlist
            arg_desc.add_optional_key(STR!(arg_db, "_seqidlist"), "filename", "Restrict search of germline database to list of SeqIds's", eString)?;
        }

        if !self.m_IsProtein {
            arg_desc.add_default_key(kArgCRegionNumAlign, "int_value", "Number of Germline sequences to show alignments for", eInteger, "2")?;
            arg_desc.add_optional_key(kArgCRegionDatabase, "constant_region_database_name", "C region database name", eString)?;
            arg_desc.add_optional_key(kArgCustomInternalData, "filename", "custom internal data file for V region annotation", eString)?;
            arg_desc.add_optional_key(kArgDFrameDefinitionFile, "filename", "D gene frame definition file", eString)?;
            arg_desc.add_optional_key(
                kArgGLChainType,
                "filename",
                "File containing the coding frame start positions for sequences in germline J database",
                eString,
            )?;

            arg_desc.add_optional_key(kArgMinDMatch, "min_D_match", "Required minimal consecutive nucleotide base matches for D genes ", eInteger)?;
            arg_desc.set_constraint(kArgMinDMatch, CArgAllowValuesGreaterThanOrEqual::new(5))?;

            arg_desc.add_default_key(kArgVPenalty, "V_penalty", "Penalty for a nucleotide mismatch in V gene", eInteger, "-1")?;
            arg_desc.set_constraint(kArgVPenalty, CArgAllowValuesBetween::new(-4, 0, false))?;

            arg_desc.add_default_key(kArgDPenalty, "D_penalty", "Penalty for a nucleotide mismatch in D gene", eInteger, "-2")?;
            arg_desc.set_constraint(kArgDPenalty, CArgAllowValuesBetween::new(-5, 0, false))?;

            arg_desc.add_default_key(kArgJPenalty, "J_penalty", "Penalty for a nucleotide mismatch in J gene", eInteger, "-2")?;
            arg_desc.set_constraint(kArgJPenalty, CArgAllowValuesBetween::new(-4, 0, false))?;

            arg_desc.add_default_key(kArgNumClonotype, "num_clonotype", "Number of top clonotypes to show ", eInteger, "100")?;
            arg_desc.set_constraint(kArgNumClonotype, CArgAllowValuesGreaterThanOrEqual::new(0))?;

            arg_desc.add_optional_key(kArgClonotypeFile, "clonotype_out", "Output file name for clonotype info", eOutputFile)?;

            arg_desc.add_flag(
                kArgDetectOverlap,
                "Allow V(D)J genes to overlap.  This option is active only when D_penalty and J_penalty are set to -4 and -3, respectively",
                true,
            )?;
        }

        arg_desc.add_default_key(
            kArgGLOrigin,
            "germline_origin",
            "The organism for your query sequence. Supported organisms include human, mouse, rat, rabbit and rhesus_monkey for Ig and human and mouse for TCR. Custom organism is also supported but you need to supply your own germline annotations (see IgBLAST web site for details)",
            eString,
            "human",
        )?;

        arg_desc.add_default_key(kArgGLDomainSystem, "domain_system", "Domain system to be used for segment annotation", eString, "imgt")?;
        arg_desc.set_constraint(kArgGLDomainSystem, CArgAllow_Strings::new(&["kabat", "imgt"]))?;

        arg_desc.add_default_key(kArgIgSeqType, "sequence_type", "Specify Ig or T cell receptor sequence", eString, "Ig")?;
        arg_desc.set_constraint(kArgIgSeqType, CArgAllow_Strings::new(&["Ig", "TCR"]))?;

        arg_desc.add_flag(
            kArgGLFocusV,
            "Should the search only be for V segment (effective only for non-germline database search using -db option)?",
            true,
        )?;

        arg_desc.add_flag(kArgExtendAlign5end, "Extend V gene alignment at 5' end", true)?;

        arg_desc.add_flag(kArgExtendAlign3end, "Extend J gene alignment at 3' end", true)?;

        arg_desc.add_default_key(kArgMinVLength, "Min_V_Length", "Minimal required V gene length", eInteger, "9")?;
        arg_desc.set_constraint(kArgMinVLength, CArgAllowValuesGreaterThanOrEqual::new(9))?;

        if !self.m_IsProtein {
            arg_desc.add_default_key(kArgMinJLength, "Min_J_Length", "Minimal required J gene length", eInteger, "0")?;
            arg_desc.set_constraint(kArgMinJLength, CArgAllowValuesGreaterThanOrEqual::new(0))?;
        }

        if !self.m_IsProtein {
            arg_desc.add_flag(kArgTranslate, "Show translated alignments", true)?;
        }

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opts: &CBlastOptions) -> Result<(), CException> {
        // `args.Exist(name) ? args[name] : false`, and `args.Exist(name) && args[name]`
        let set = |name: &str| -> Result<bool, CException> { if args.exist(name) { is(args, name) } else { Ok(false) } };

        let mut paths: [string; 3] = Default::default();
        paths[0] = CDirEntry::normalize_path(&CDir::get_cwd(), eFollowLinks)?;
        paths[1] = CDirEntry::normalize_path(&get_env(b"IGDATA"), eFollowLinks)?;
        if let Some(app) = CNcbiApplicationAPI::instance() {
            let registry = app.get_config();
            paths[2] = CDirEntry::normalize_path(&registry.get(b"BLAST", b"IGDATA"), eFollowLinks)?;
        } else if cfg!(target_os = "macos") {
            paths[2] = b"/usr/local/ncbi/igblast/data".to_vec();
        } else {
            paths[2] = paths[0].clone();
        }

        let mut ig = CIgBlastOptions::default();

        let mol_type = if unsafe { blast_subject_is_nucleotide(opts.get_program_type()) } != 0 { EMoleculeType::eBlastDbIsNucleotide } else { EMoleculeType::eBlastDbIsProtein };

        ig.m_IsProtein = mol_type == EMoleculeType::eBlastDbIsProtein;
        ig.m_Origin = args.get(kArgGLOrigin)?.as_string()?.clone();
        ig.m_DomainSystem = args.get(kArgGLDomainSystem)?.as_string()?.clone();
        ig.m_FocusV = set(kArgGLFocusV)?;
        ig.m_ExtendAlign5end = set(kArgExtendAlign5end)?;
        ig.m_ExtendAlign3end = set(kArgExtendAlign3end)?;
        ig.m_DetectOverlap = set(kArgDetectOverlap)?;
        ig.m_MinVLength = args.get(kArgMinVLength)?.as_integer()?;
        ig.m_MinJLength = if set(kArgMinJLength)? { args.get(kArgMinJLength)?.as_integer()? } else { 0 };
        ig.m_Translate = set(kArgTranslate)?;

        if !self.m_IsProtein {
            let aux_file = if set(kArgGLChainType)? { args.get(kArgGLChainType)?.as_string()?.clone() } else { STR!(&ig.m_Origin, "_gl.aux") };
            ig.m_AuxFilename = aux_file.clone();
            for path in &paths {
                let aux_path = CDirEntry::concat_path(path, &aux_file);
                if CFile::new(&CDirEntry::entry_path(&aux_path)).exists() {
                    ig.m_AuxFilename = aux_path;
                    break;
                }
            }

            if set(kArgCustomInternalData)? {
                ig.m_CustomInternalData = args.get(kArgCustomInternalData)?.as_string()?.clone();
            }

            if set(kArgDFrameDefinitionFile)? {
                ig.m_DFrameFileName = args.get(kArgDFrameDefinitionFile)?.as_string()?.clone();
            }
        }

        debug_assert!(self.m_IsProtein == ig.m_IsProtein);

        let m_Scope = self.m_Scope.insert(CScope::new());

        // default germline database name for annotation
        for path in &paths {
            let int_data = CDirEntry::concat_path(path, b"internal_data");
            if CDir::exists(&CDirEntry::entry_path(&int_data)) {
                ig.m_IgDataPath = int_data;
                break;
            }
        }

        ig.m_SequenceType = b"Ig".to_vec();
        if set(kArgIgSeqType)? {
            ig.m_SequenceType = args.get(kArgIgSeqType)?.as_string()?.clone();
        }

        let df_db_name = CDirEntry::concat_path(
            &CDirEntry::concat_path(&ig.m_IgDataPath, &ig.m_Origin),
            &STR!(&ig.m_Origin, if ig.m_SequenceType == b"TCR" { "_TR" } else { "" }, "_V"),
        );
        let db = CSearchDatabase::new(&df_db_name, mol_type);
        ig.m_Db[3] = Some(Rc::new(CLocalDbAdapter::from_database(&db)));
        if db.get_seq_db().is_err() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("Germline annotation database ", df_db_name, " could not be found in [internal_data] directory"));
        }

        ig.m_Min_D_match = 5;
        if set(kArgMinDMatch)? {
            ig.m_Min_D_match = args.get(kArgMinDMatch)?.as_integer()?;
        }

        if set(kArgVPenalty)? {
            ig.m_V_penalty = args.get(kArgVPenalty)?.as_integer()?;
        }

        if set(kArgDPenalty)? {
            ig.m_D_penalty = args.get(kArgDPenalty)?.as_integer()?;
        }

        if set(kArgJPenalty)? {
            ig.m_J_penalty = args.get(kArgJPenalty)?.as_integer()?;
        }

        let opts_hndl = Arc::new(CBlastOptionsFactory::create(if ig.m_IsProtein { eBlastp } else { eBlastn }, EAPILocality::eLocal)?);

        const suffix: [&str; 3] = ["V", "D", "J"];
        let num_genes = if self.m_IsProtein { 1 } else { 3 };
        for gene in 0..num_genes {
            let arg_sub = format!("{kArgGLSubject}{}", suffix[gene]);
            let arg_db = format!("{kArgGLDatabase}{}", suffix[gene]);
            let arg_na = format!("{kArgGLNumAlign}{}", suffix[gene]);

            ig.m_NumAlign[gene] = args.get(&arg_na)?.as_integer()?;

            if set(&arg_sub)? {
                let subj_input_stream = args.get(&arg_sub)?.as_input_file()?;
                let subj_range = TSeqRange::default();

                let parse_deflines = if args.exist(kArgParseDeflines) { args.get(kArgParseDeflines)?.as_boolean()? } else { kDfltArgParseDeflines };
                let use_lcase_masks = if args.exist(kArgUseLCaseMasking) { is(args, kArgUseLCaseMasking)? } else { kDfltArgUseLCaseMasking };
                let (scope, subjects) = read_sequences_to_blast(subj_input_stream, ig.m_IsProtein, subj_range, parse_deflines, use_lcase_masks, false)?;
                m_Scope.add_scope(&scope, CBlastDatabaseArgs::kSubjectsDataLoaderPriority);
                let sub_seqs: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(subjects))?);
                ig.m_Db[gene] = Some(Rc::new(CLocalDbAdapter::from_subjects(Some(sub_seqs), Some(opts_hndl.clone()), false)?));
            } else {
                let gl_db_name = STR!(&ig.m_Origin, "_gl_", suffix[gene]);
                let db_name = if set(&arg_db)? { args.get(&arg_db)?.as_string()?.clone() } else { gl_db_name };
                let mut db = CSearchDatabase::new(&db_name, mol_type);

                let arg_seqidlist = arg_db + "_seqidlist";
                if set(&arg_seqidlist)? {
                    let fn_ = unsafe { seq_db_resolve_db_path(args.get(&arg_seqidlist)?.as_string()?)? };
                    db.set_gi_list(Some(Arc::new(CSeqDBFileGiList::new(&fn_, EIdType::eSiList)?.into())))?;
                }

                ig.m_Db[gene] = Some(Rc::new(CLocalDbAdapter::from_database(&db)));
                m_Scope.add_data_loader(&s_register_om_data_loader(db.get_seq_db()?)?, CObjectManager::kPriority_Default)?;
            }
        }

        if set(kArgCRegionDatabase)? {
            ig.m_NumAlign[3] = args.get(kArgCRegionNumAlign)?.as_integer()?;
            let db = CSearchDatabase::new(args.get(kArgCRegionDatabase)?.as_string()?, mol_type);
            ig.m_Db[4] = Some(Rc::new(CLocalDbAdapter::from_database(&db)));
            m_Scope.add_data_loader(&s_register_om_data_loader(db.get_seq_db()?)?, CObjectManager::kPriority_Default)?;
        } else {
            ig.m_Db[4] = None;
        }
        self.m_IgOptions = Some(Rc::new(ig));
        Ok(())
    }
}

/// Argument class for the options of the mapping of reads
pub struct CMappingArgs;

impl IBlastCmdLineArgs for CMappingArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Mapping options");
        arg_desc.add_default_key(
            kArgScore,
            "num",
            "Cutoff score for accepting alignments. Can be expressed as a number or a function of read length: L,b,a for a * length + b.\n\
             Zero means that the cutoff score will be equal to:\n\
             read length,      if read length <= 20,\n\
             20,               if read length <= 30,\n\
             read length - 10, if read length <= 50,\n\
             40,               otherwise.",
            eString,
            "0",
        )?;
        arg_desc.add_optional_key(kArgMaxEditDist, "num", "Cutoff edit distance for accepting an alignment\nDefault = unlimited", eInteger)?;
        arg_desc.add_default_key(kArgSplice, "TF", "Search for spliced alignments", eBoolean, "true")?;
        arg_desc.add_default_key(kArgRefType, "type", "Type of the reference: genome or transcriptome", eString, "genome")?;
        arg_desc.set_constraint(kArgRefType, CArgAllow_Strings::new(&["genome", "transcriptome"]))?;

        arg_desc.set_current_group("Query filtering options");
        arg_desc.add_default_key(kArgLimitLookup, "TF", "Remove word seeds with high frequency in the searched database", eBoolean, "true")?;
        arg_desc.add_default_key(
            kArgMaxDbWordCount,
            "num",
            "Words that appear more than this number of times in the database will be masked in the lookup table",
            eInteger,
            MAX_DB_WORD_COUNT_MAPPER.to_string(),
        )?;
        arg_desc.set_constraint(kArgMaxDbWordCount, CArgAllowValuesBetween::new(2, 255, true))?;
        arg_desc.add_default_key(kArgLookupStride, "num", "Number of words to skip after collecting one while creating a lookup table", eInteger, "0")?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        if args.is_set(kArgScore) {
            let s = args.get(kArgScore)?.as_string()?;
            // score cutoff may be defined as a liner function of query length: L,0.0,0.6 ...
            if s.first() == Some(&b'L') {
                let mut tokens = Vec::new();
                NStr::split(s, b",", &mut tokens, 0)?;
                if tokens.len() < 3 {
                    NCBI_THROW!(CInputException, eInvalidInput, STR!("Incorrectly formatted score function: ", s, ". It should be of the form 'L,b,a' for ax + b,a, b must be numbers"));
                }
                match tokens[1..].iter().map(|t| NStr::string_to_double(t, 0)).collect::<Result<Vec<f64>, _>>() {
                    Ok(coeffs) => opt.set_cutoff_score_coeffs(&coeffs)?,
                    Err(_) => {
                        NCBI_THROW!(CInputException, eInvalidInput, STR!("Incorrectly formatted score function: ", s, ". It should be of the form 'L,b,a' for ax + b, a, b must be real numbers"))
                    }
                }
            } else {
                // ... or a numerical constant
                if NStr::string_to_int(s, 0, 10).and_then(|i| opt.set_cutoff_score(i)).is_err() {
                    let msg = STR!(
                        "Incorrectly formatted score threshold: ",
                        s,
                        ". It must be either an integer or a linear function in the form: L,b,a for ax + b, a and b must be real numbers"
                    );
                    NCBI_THROW!(CInputException, eInvalidInput, msg);
                }
            }
        }

        if args.is_set(kArgMaxEditDist) {
            opt.set_max_edit_distance(args.get(kArgMaxEditDist)?.as_integer()?)?;
        }

        if args.is_set(kArgSplice) {
            opt.set_splice_alignments(args.get(kArgSplice)?.as_boolean()?)?;
        }

        let mut ref_type = b"genome".to_vec();
        if args.is_set(kArgRefType) {
            ref_type = args.get(kArgRefType)?.as_string()?.clone();
        }

        if args.is_set(kArgLimitLookup) {
            opt.set_lookup_db_filter(args.get(kArgLimitLookup)?.as_boolean()?)?;
        } else {
            opt.set_lookup_db_filter(ref_type == b"genome")?;
        }

        if args.is_set(kArgMaxDbWordCount) {
            opt.set_max_db_word_count(args.get(kArgMaxDbWordCount)?.as_integer()? as u8)?;
        }

        if args.is_set(kArgLookupStride) {
            opt.set_lookup_table_stride(args.get(kArgLookupStride)?.as_integer()? as u32)?;
        }
        Ok(())
    }
}

/// Argument class to collect query options
pub struct CQueryOptionsArgs {
    /// Strand(s) to search
    m_Strand: ENa_strand,
    /// range to restrict the query sequence(s)
    m_Range: TSeqRange,
    /// use lowercase masking in FASTA input
    m_UseLCaseMask: bool,
    /// Should the deflines be parsed?
    m_ParseDeflines: bool,
    /// only false for blast[xn], and tblastx; true in case of PSI-BLAST
    m_QueryCannotBeNucl: bool,
}

impl CQueryOptionsArgs {
    pub fn new(query_cannot_be_nucl: bool) -> Self {
        CQueryOptionsArgs {
            m_Strand: eNa_strand_unknown,
            m_Range: TSeqRange::default(),
            m_UseLCaseMask: kDfltArgUseLCaseMasking,
            m_ParseDeflines: kDfltArgParseDeflines,
            m_QueryCannotBeNucl: query_cannot_be_nucl,
        }
    }
    /// Get query sequence range restriction
    pub fn get_range(&self) -> TSeqRange {
        self.m_Range
    }
    /// Set query sequence range restriction
    pub fn set_range(&mut self, range: TSeqRange) {
        self.m_Range = range;
    }
    /// Get strand to search in query sequence(s)
    pub fn get_strand(&self) -> ENa_strand {
        self.m_Strand
    }
    /// Use lowercase masking in FASTA input?
    pub fn use_lowercase_masks(&self) -> bool {
        self.m_UseLCaseMask
    }
    /// Should the defline be parsed?
    pub fn get_parse_deflines(&self) -> bool {
        self.m_ParseDeflines
    }
    /// Is the query sequence protein?
    pub fn query_is_protein(&self) -> bool {
        self.m_QueryCannotBeNucl
    }
}

impl IBlastCmdLineArgs for CQueryOptionsArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Query filtering options");
        // lowercase masking
        arg_desc.add_flag(kArgUseLCaseMasking, "Use lower case filtering in query and subject sequence(s)?", true)?;

        arg_desc.set_current_group("Input query options");
        // query location
        arg_desc.add_optional_key(kArgQueryLocation, "range", "Location on the query sequence in 1-based offsets (Format: start-stop)", eString)?;

        if !self.m_QueryCannotBeNucl {
            // search strands
            arg_desc.add_default_key(kArgStrand, "strand", "Query strand(s) to search against database/subject", eString, kDfltArgStrand)?;
            arg_desc.set_constraint(kArgStrand, CArgAllow_Strings::new(&[kDfltArgStrand, "plus", "minus"]))?;
        }

        arg_desc.set_current_group("Miscellaneous options");
        // believe query ID
        arg_desc.add_flag(kArgParseDeflines, "Should the query and subject defline(s) be parsed?", true)?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        // Get the strand
        self.m_Strand = eNa_strand_unknown;
        if unsafe { blast_query_is_protein(opt.get_program_type()) } == 0 {
            self.m_Strand = if args.is_set(kArgStrand) {
                match &args.get(kArgStrand)?.as_string()?[..] {
                    b"both" => eNa_strand_both,
                    b"plus" => eNa_strand_plus,
                    b"minus" => eNa_strand_minus,
                    _ => ncbi_toolkit::corelib::ncbiexpt::abort(),
                }
            } else {
                eNa_strand_both
            };
        }

        // set the sequence range
        if args.is_set(kArgQueryLocation) {
            self.m_Range = parse_sequence_range(args.get(kArgQueryLocation)?.as_string()?, Some("Invalid specification of query location"))?;
        }

        self.m_UseLCaseMask = args.is_set(kArgUseLCaseMasking);
        self.m_ParseDeflines = args.is_set(kArgParseDeflines);
        Ok(())
    }
}

/// Argument class to collect database/subject arguments
pub struct CBlastDatabaseArgs {
    /// Description of the BLAST database
    m_SearchDb: Option<Arc<CSearchDatabase>>,
    /// Determines whether the database's molecule type should be requested in the command line, true in case of PSI-BLAST
    m_RequestMoleculeType: bool,
    /// true if the search is RPS-BLAST
    m_IsRpsBlast: bool,
    /// true if the search is Ig-BLAST
    m_IsIgBlast: bool,
    /// Is the database/subject(s) protein?
    m_IsProtein: bool,
    /// true for short read mapper
    m_IsMapper: bool,
    /// true for Kmer Blast
    m_IsKBlast: bool,
    /// The subject sequences
    m_Subjects: Option<Arc<dyn IQueryFactory>>,
    /// CScope object in which all subject sequences read are kept
    m_Scope: Option<CScope>,
    /// true if it's supported
    m_SupportsDatabaseMasking: bool,
    /// true if IPG filtering is supported
    m_SupportIPGFiltering: bool,
    /// `CBlastVDatabaseArgs` of blast/vdb/blastn_vdb_args, a subclass in the original: fewer arguments
    m_IsVDatabase: bool,
}

/// `CNcbiIfstream`: a file that can't be opened reads as an empty one
fn s_open(filename: &[u8]) -> CNcbiIstream {
    match std::fs::File::open(std::ffi::OsStr::from_bytes(filename)) {
        Ok(f) => CNcbiIstream::new(Box::new(f)),
        Err(_) => CNcbiIstream::from_string(string::new()),
    }
}

/// `s_GetTaxIDList`
fn s_get_tax_id_list(in_: &string, is_file: bool, is_negative_list: bool, sdb: &mut CSearchDatabase, is_target_only: bool) -> Result<(), CException> {
    let mut ids: Vec<string> = Vec::new();
    if is_file {
        let filename = unsafe { seq_db_resolve_db_path(in_)? };
        if filename.is_empty() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!("File is not acessible: ", in_));
        }
        let mut reader = CStreamLineReader::new(s_open(&filename), EEOLStyle::eEOL_unknown);
        while !reader.at_eof() {
            reader.advance();
            ids.push(reader.get_current_line().to_vec());
        }
    } else {
        NStr::split(in_, b",", &mut ids, NStr::fSplit_Tokenize)?;
    }

    let mut tb: Option<CTaxonomy4BlastSQLite> = None;
    if !is_target_only {
        match CTaxonomy4BlastSQLite::new(&string::new()) {
            Ok(t) => tb = Some(t),
            Err(_) => ncbi_toolkit::corelib::ncbidiag::log_post(
                eDiag_Warning,
                b"The -taxids command line option requires additional data files. Please see the section 'Taxonomic filtering for BLAST databases' in https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.",
            ),
        }
    }

    let mut tax_ids = BTreeSet::new();
    let mut add = |id: &string| -> Result<(), CException> {
        if NStr::is_blank(id) {
            return Ok(());
        }
        let taxid = NStr::string_to_int(id, NStr::fAllowLeadingSpaces | NStr::fAllowTrailingSpaces, 10)?;
        if is_target_only {
            tax_ids.insert(taxid);
        } else if let Some(tb) = &mut tb {
            tax_ids.insert(taxid);
            let mut desc = Vec::new();
            tb.get_leaf_node_taxids(taxid, &mut desc)?;
            tax_ids.extend(desc);
        }
        Ok(())
    };
    for id in &ids {
        if add(id).is_err() {
            NCBI_THROW!(CInputException, eInvalidInput, "Invalid taxidlist file ");
        }
    }

    let taxid_list = CSeqDBGiList::new();
    taxid_list.add_tax_ids(&tax_ids);
    if is_negative_list { sdb.set_negative_gi_list(Some(Arc::new(taxid_list))) } else { sdb.set_gi_list(Some(Arc::new(taxid_list))) }
}

impl CBlastDatabaseArgs {
    /// The default priority for subjects, should be used for subjects/databases
    pub const kSubjectsDataLoaderPriority: i32 = 10;

    /// Auxiliary function to determine if the database/subject sequence has been set
    pub fn has_been_set(args: &CArgs) -> bool {
        args.is_set(kArgDb) || args.is_set(kArgSubject)
    }

    pub fn new(request_mol_type: bool, is_rpsblast: bool, is_igblast: bool, is_mapper: bool, is_kblast: bool) -> Self {
        CBlastDatabaseArgs {
            m_SearchDb: None,
            m_RequestMoleculeType: request_mol_type,
            m_IsRpsBlast: is_rpsblast,
            m_IsIgBlast: is_igblast,
            m_IsProtein: true,
            m_IsMapper: is_mapper,
            m_IsKBlast: is_kblast,
            m_Subjects: None,
            m_Scope: None,
            m_SupportsDatabaseMasking: false,
            m_SupportIPGFiltering: false,
            m_IsVDatabase: false,
        }
    }

    /// `CBlastVDatabaseArgs`: for SRA runs and WGS projects
    pub fn new_v_database() -> Self {
        CBlastDatabaseArgs { m_IsVDatabase: true, ..Self::new(false, false, false, false, false) }
    }

    /// Turns on/off database masking support
    pub fn set_database_masking_support(&mut self, val: bool) {
        self.m_SupportsDatabaseMasking = val;
    }
    /// Is the database/subject protein?
    pub fn is_protein(&self) -> bool {
        self.m_IsProtein
    }
    /// Get the BLAST database name; empty in case of a search against subject sequences
    pub fn get_database_name(&self) -> string {
        self.m_SearchDb.as_ref().map(|db| db.get_database_name().clone()).unwrap_or_default()
    }
    /// Retrieve the search database information
    pub fn get_search_database(&self) -> Option<Arc<CSearchDatabase>> {
        self.m_SearchDb.clone()
    }
    /// Set the search database information. This use case is needed for recovering a search strategy
    pub fn set_search_database(&mut self, search_db: Arc<CSearchDatabase>) {
        self.m_IsProtein = search_db.is_protein();
        self.m_SearchDb = Some(search_db);
    }
    /// Sets the subject sequences. This use case is needed for recovering a search strategy
    pub fn set_subjects(&mut self, subjects: Arc<dyn IQueryFactory>, scope: CScope, is_protein: bool) {
        self.m_Subjects = Some(subjects);
        self.m_Scope = Some(scope);
        self.m_IsProtein = is_protein;
    }
    /// Retrieve subject sequences, if provided. `scope`: the scope to which to add the subjects
    pub fn get_subjects(&self, scope: Option<&CScope>) -> Option<Arc<dyn IQueryFactory>> {
        if self.m_Subjects.is_some()
            && let Some(scope) = scope
        {
            // m_Scope contains the subject(s) read
            // Add the scope with a lower priority to avoid conflicts
            scope.add_scope(self.m_Scope.as_ref().expect("a scope with the subjects"), Self::kSubjectsDataLoaderPriority);
        }
        self.m_Subjects.clone()
    }
    /// Enable IPG filtering option
    pub fn set_ipg_filtering_support(&mut self, val: bool) {
        self.m_SupportIPGFiltering = val;
    }
}

impl IBlastCmdLineArgs for CBlastDatabaseArgs {
    fn get_class(&self) -> EArgsClass {
        EArgsClass::eBlastDatabaseArgs
    }

    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        if self.m_IsVDatabase {
            arg_desc.add_optional_key(kArgDb, "database_name", "SRA or WGS database name", eString)?;
            arg_desc.set_current_group("Statistical options");
            arg_desc.add_optional_key(kArgDbSize, "num_letters", "Effective length of the database ", eInt8)?;
            arg_desc.set_current_group("");
            return Ok(());
        }
        // database filename
        let comment = if self.m_IsIgBlast { "Optional additional database name" } else { "BLAST database name" };
        arg_desc.add_optional_key(kArgDb, "database_name", comment, eString)?;
        arg_desc.set_current_group("");

        if self.m_RequestMoleculeType {
            arg_desc.add_key(kArgDbType, "database_type", "BLAST database molecule type", eString, 0)?;
            arg_desc.set_constraint(kArgDbType, CArgAllow_Strings::new(&["prot", "nucl"]))?;
        }

        let mut database_args = vec![
            kArgDb,
            kArgGiList,
            kArgSeqIdList,
            kArgNegativeGiList,
            kArgNegativeSeqidList,
            kArgTaxIdList,
            kArgTaxIdListFile,
            kArgNegativeTaxIdList,
            kArgNegativeTaxIdListFile,
            kArgNoTaxIdExpansion,
        ];
        if self.m_SupportIPGFiltering {
            database_args.extend([kArgIpgList, kArgNegativeIpgList]);
        }
        if self.m_SupportsDatabaseMasking {
            database_args.extend([kArgDbSoftMask, kArgDbHardMask]);
        }

        // DB size
        if !self.m_IsMapper {
            arg_desc.set_current_group("Statistical options");
            arg_desc.add_optional_key(kArgDbSize, "num_letters", "Effective length of the database ", eInt8)?;
        }

        arg_desc.set_current_group("Restrict search or results");
        // GI list
        if !self.m_IsRpsBlast && !self.m_IsIgBlast {
            arg_desc.add_optional_key(kArgGiList, "filename", "Restrict search of database to list of GIs", eString)?;
            // SeqId list
            arg_desc.add_optional_key(kArgSeqIdList, "filename", "Restrict search of database to list of SeqIDs", eString)?;
            // Negative GI list
            arg_desc.add_optional_key(kArgNegativeGiList, "filename", "Restrict search of database to everything except the specified GIs", eString)?;
            // Negative SeqId list
            arg_desc.add_optional_key(kArgNegativeSeqidList, "filename", "Restrict search of database to everything except the specified SeqIDs", eString)?;
            // Tax ID list
            arg_desc.add_optional_key(
                kArgTaxIdList,
                "taxids",
                "Restrict search of database to include only the specified taxonomy IDs and their descendants (multiple IDs delimited by ',')",
                eString,
            )?;
            arg_desc.add_optional_key(
                kArgNegativeTaxIdList,
                "taxids",
                "Restrict search of database to everything except the specified taxonomy IDs and their descendants (multiple IDs delimited by ',')",
                eString,
            )?;
            // Tax ID list file
            arg_desc.add_optional_key(
                kArgTaxIdListFile,
                "filename",
                "Restrict search of database to include only the specified taxonomy IDs and their descendants ",
                eString,
            )?;
            arg_desc.add_optional_key(
                kArgNegativeTaxIdListFile,
                "filename",
                "Restrict search of database to everything except the specified taxonomy IDs and their descendants ",
                eString,
            )?;
            // Disable Taxid Expansion
            arg_desc.add_flag(kArgNoTaxIdExpansion, "Do not expand the taxonomy IDs provided to their descendant taxonomy IDs ", true)?;

            for name in [kArgSubject, kArgSubjectLocation, kArgWindowMaskerTaxId, kArgGiList, kArgSeqIdList, kArgNegativeGiList, kArgNegativeSeqidList] {
                arg_desc.set_dependency(kArgNoTaxIdExpansion, eExcludes, name);
            }

            if self.m_SupportIPGFiltering {
                // IPG list
                arg_desc.add_optional_key(kArgIpgList, "filename", "Restrict search of database to list of IPGs", eString)?;
                // Negative IPG list
                arg_desc.add_optional_key(kArgNegativeIpgList, "filename", "Restrict search of database to everything except the specified IPGs", eString)?;
            }

            // N.B.: all restricting options are mutually exclusive
            let kBlastDBFilteringOptions =
                [kArgGiList, kArgSeqIdList, kArgTaxIdList, kArgTaxIdListFile, kArgNegativeGiList, kArgNegativeSeqidList, kArgNegativeTaxIdList, kArgNegativeTaxIdListFile];
            for (i, a) in kBlastDBFilteringOptions.iter().enumerate() {
                for b in &kBlastDBFilteringOptions[i + 1..] {
                    arg_desc.set_dependency(a, eExcludes, b);
                }
            }
            // For now, disable pairing -remote with either -gilist or -negative_gilist as this is not implemented in
            // the BLAST server
            for s in kBlastDBFilteringOptions {
                arg_desc.set_dependency(kArgRemote, eExcludes, s);
            }
        }

        // Entrez Query
        if !self.m_IsMapper {
            arg_desc.add_optional_key(kArgEntrezQuery, "entrez_query", "Restrict search with the given Entrez query", eString)?;
            // For now, make the entrez query and remote options mutually inclusive
            arg_desc.set_dependency(kArgEntrezQuery, eRequires, kArgRemote);
        }

        // Masking of database
        if self.m_SupportsDatabaseMasking {
            arg_desc.add_optional_key(kArgDbSoftMask, "filtering_algorithm", "Filtering algorithm ID to apply to the BLAST database as soft masking", eString)?;
            arg_desc.set_dependency(kArgDbSoftMask, eExcludes, kArgDbHardMask);

            arg_desc.add_optional_key(kArgDbHardMask, "filtering_algorithm", "Filtering algorithm ID to apply to the BLAST database as hard masking", eString)?;
        }

        // There is no RPS-BLAST 2 sequences
        if !self.m_IsRpsBlast && !self.m_IsKBlast && !self.m_IsIgBlast {
            arg_desc.set_current_group("BLAST-2-Sequences options");
            // subject sequence input (for bl2seq)
            arg_desc.add_optional_key(kArgSubject, "subject_input_file", "Subject sequence(s) to search", eInputFile)?;
            for dbarg in &database_args {
                arg_desc.set_dependency(kArgSubject, eExcludes, dbarg);
            }

            // subject location
            arg_desc.add_optional_key(kArgSubjectLocation, "range", "Location on the subject sequence in 1-based offsets (Format: start-stop)", eString)?;
            for dbarg in &database_args {
                arg_desc.set_dependency(kArgSubjectLocation, eExcludes, dbarg);
            }
            // Because Blast4-subject does not support Seq-locs, specifying a subject range does not work for remote
            // searches
            arg_desc.set_dependency(kArgSubjectLocation, eExcludes, kArgRemote);
        }

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opts: &CBlastOptions) -> Result<(), CException> {
        let mol_type = if unsafe { blast_subject_is_nucleotide(opts.get_program_type()) } != 0 { EMoleculeType::eBlastDbIsNucleotide } else { EMoleculeType::eBlastDbIsProtein };
        self.m_IsProtein = mol_type == EMoleculeType::eBlastDbIsProtein;

        if args.is_set(kArgDb) {
            // a string of space characters only means a user error
            let local_dblist = NStr::truncate_spaces(args.get(kArgDb)?.as_string()?).to_vec();
            let mut db = CSearchDatabase::new(&local_dblist, mol_type);

            let file_list = |name: &str, idtype: EIdType| -> Result<Option<Arc<CSeqDBGiList>>, CException> {
                let fn_ = unsafe { seq_db_resolve_db_path(args.get(name)?.as_string()?)? };
                Ok(Some(Arc::new(CSeqDBFileGiList::new(&fn_, idtype)?)))
            };
            let no_expansion = || args.get(kArgNoTaxIdExpansion)?.as_boolean();
            if args.is_set(kArgGiList) {
                db.set_gi_list(file_list(kArgGiList, EIdType::eGiList)?)?;
            } else if args.is_set(kArgNegativeGiList) {
                db.set_negative_gi_list(file_list(kArgNegativeGiList, EIdType::eGiList)?)?;
            } else if args.is_set(kArgSeqIdList) {
                db.set_gi_list(file_list(kArgSeqIdList, EIdType::eSiList)?)?;
            } else if args.is_set(kArgNegativeSeqidList) {
                db.set_negative_gi_list(file_list(kArgNegativeSeqidList, EIdType::eSiList)?)?;
            } else if args.is_set(kArgTaxIdList) {
                s_get_tax_id_list(args.get(kArgTaxIdList)?.as_string()?, false, false, &mut db, no_expansion()?)?;
            } else if args.is_set(kArgTaxIdListFile) {
                s_get_tax_id_list(args.get(kArgTaxIdListFile)?.as_string()?, true, false, &mut db, no_expansion()?)?;
            } else if args.is_set(kArgNegativeTaxIdList) {
                s_get_tax_id_list(args.get(kArgNegativeTaxIdList)?.as_string()?, false, true, &mut db, no_expansion()?)?;
            } else if args.is_set(kArgNegativeTaxIdListFile) {
                s_get_tax_id_list(args.get(kArgNegativeTaxIdListFile)?.as_string()?, true, true, &mut db, no_expansion()?)?;
            } else if args.is_set(kArgIpgList) {
                db.set_gi_list(file_list(kArgIpgList, EIdType::ePigList)?)?;
            } else if args.is_set(kArgNegativeIpgList) {
                db.set_negative_gi_list(file_list(kArgNegativeIpgList, EIdType::ePigList)?)?;
            }

            if args.is_set(kArgEntrezQuery) {
                db.set_entrez_query_limitation(args.get(kArgEntrezQuery)?.as_string()?);
            }

            if args.is_set(kArgDbSoftMask) {
                db.set_filtering_algorithm_string(args.get(kArgDbSoftMask)?.as_string()?, eSoftSubjMasking)?;
            } else if args.is_set(kArgDbHardMask) {
                db.set_filtering_algorithm_string(args.get(kArgDbHardMask)?.as_string()?, eHardSubjMasking)?;
            }
            self.m_SearchDb = Some(Arc::new(db));
        } else if args.is_set(kArgSubject) {
            let subject = args.get(kArgSubject)?;
            let subj_input_stream = if self.m_IsMapper { s_as_input_file_gz(subject)? } else { subject.as_input_file()? };

            let mut subj_range = TSeqRange::default();
            if args.is_set(kArgSubjectLocation) {
                subj_range = parse_sequence_range(args.get(kArgSubjectLocation)?.as_string()?, Some("Invalid specification of subject location"))?;
            }

            let parse_deflines = if args.exist(kArgParseDeflines) { args.get(kArgParseDeflines)?.as_boolean()? } else { kDfltArgParseDeflines };
            let use_lcase_masks = if args.exist(kArgUseLCaseMasking) { is(args, kArgUseLCaseMasking)? } else { kDfltArgUseLCaseMasking };
            let (scope, subjects) = read_sequences_to_blast(subj_input_stream, self.is_protein(), subj_range, parse_deflines, use_lcase_masks, self.m_IsMapper)?;
            self.m_Scope = Some(scope);
            self.m_Subjects = Some(Arc::new(CObjMgr_QueryFactory::from_query_vector(Arc::new(subjects))?));
        } else if !self.m_IsIgBlast {
            // IgBlast permits use of germline database
            NCBI_THROW!(CInputException, eInvalidInput, "Either a BLAST database or subject sequence(s) must be specified");
        }

        if opts.get_effective_search_space() != 0 {
            // no need to set any other options, as this trumps them
            return Ok(());
        }

        if args.is_set(kArgDbSize) {
            opts.set_db_length(args.get(kArgDbSize)?.as_int8()?)?;
        }
        Ok(())
    }
}

/// `CMapperQueryOptionsArgs::EInputFormat`: Input formats
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EMapperInputFormat {
    eFasta = 0,
    eFastc,
    eFastq,
    eASN1text,
    eASN1bin,
    eSra,
}

/// Argument class to collect query options for Magic-BLAST
pub struct CMapperQueryOptionsArgs {
    pub base: TArgs<CQueryOptionsArgs>,
    m_IsPaired: bool,
    m_InputFormat: EMapperInputFormat,
    m_SraAccessions: Vec<string>,
    m_MateInputStream: Option<CNcbiIstreamRef>,
    m_EnableSraCache: bool,
}

impl Default for CMapperQueryOptionsArgs {
    fn default() -> Self {
        CMapperQueryOptionsArgs {
            base: Rc::new(RefCell::new(CQueryOptionsArgs::new(false))),
            m_IsPaired: false,
            m_InputFormat: EMapperInputFormat::eFasta,
            m_SraAccessions: vec![],
            m_MateInputStream: None,
            m_EnableSraCache: false,
        }
    }
}

impl CMapperQueryOptionsArgs {
    /// Are query sequences paired
    pub fn is_paired(&self) -> bool {
        self.m_IsPaired
    }
    /// Are queries provided in Fastc format
    pub fn get_input_format(&self) -> EMapperInputFormat {
        self.m_InputFormat
    }
    /// Does the mate input stream exits
    pub fn has_mate_input_stream(&self) -> bool {
        self.m_MateInputStream.is_some()
    }
    /// Get input stream for query mates
    pub fn get_mate_input_stream(&self) -> Option<CNcbiIstreamRef> {
        self.m_MateInputStream.clone()
    }
    /// Get a list of SRA accessions
    pub fn get_sra_accessions(&self) -> &Vec<string> {
        &self.m_SraAccessions
    }
    /// Is SRA caching in local files enabled
    pub fn is_sra_cache_enabled(&self) -> bool {
        self.m_EnableSraCache
    }
}

impl IBlastCmdLineArgs for CMapperQueryOptionsArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Query filtering options");
        // lowercase masking
        arg_desc.add_flag(kArgUseLCaseMasking, "Use lower case filtering in subject sequence(s)?", true)?;
        arg_desc.add_default_key(kArgQualityFilter, "TF", "Reject low quality sequences ", eBoolean, "true")?;

        arg_desc.set_current_group("Input query options");
        arg_desc.add_default_key(kArgInputFormat, "format", "Input format for sequences", eString, "fasta")?;
        arg_desc.set_constraint(kArgInputFormat, CArgAllow_Strings::new(&["fasta", "fastc", "fastq", "asn1", "asn1b"]))?;
        arg_desc.add_flag(kArgPaired, "Input query sequences are paired", true)?;
        arg_desc.add_optional_key(kArgQueryMate, "infile", "FASTA file with mates for query sequences (if given in another file)", eInputFile)?;
        arg_desc.set_dependency(kArgQueryMate, eRequires, kArgQuery);

        arg_desc.add_optional_key(kArgSraAccession, "accession", "Comma-separated SRA accessions", eString)?;
        arg_desc.set_dependency(kArgSraAccession, eExcludes, kArgQuery);
        arg_desc.set_dependency(kArgSraAccession, eExcludes, kArgInputFormat);

        arg_desc.add_optional_key(kArgSraAccessionBatch, "file", "File with a list of SRA accessions, one per line", eInputFile)?;
        arg_desc.set_dependency(kArgSraAccessionBatch, eExcludes, kArgSraAccession);
        arg_desc.set_dependency(kArgSraAccessionBatch, eExcludes, kArgQuery);
        arg_desc.set_dependency(kArgSraAccessionBatch, eExcludes, kArgInputFormat);

        arg_desc.set_current_group("Miscellaneous options");
        arg_desc.add_default_key(kArgParseDeflines, "TF", "Should the query and subject defline(s) be parsed?", eBoolean, "true")?;

        arg_desc.add_flag(kArgEnableSraCache, "Enable SRA caching in local files", true)?;
        arg_desc.set_dependency(kArgEnableSraCache, eRequires, kArgSraAccession);

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        self.base.borrow_mut().extract_algorithm_options(args, opt)?;

        if args.is_set(kArgPaired) {
            opt.set_paired(true)?;
            self.m_IsPaired = true;
        }

        if args.is_set(kArgInputFormat) {
            let format = args.get(kArgInputFormat)?.as_string()?;
            self.m_InputFormat = match &format[..] {
                b"fasta" => EMapperInputFormat::eFasta,
                b"fastc" => EMapperInputFormat::eFastc,
                b"fastq" => EMapperInputFormat::eFastq,
                b"asn1" => EMapperInputFormat::eASN1text,
                b"asn1b" => EMapperInputFormat::eASN1bin,
                _ => NCBI_THROW!(CInputException, eInvalidInput, STR!("Unexpected input format: ", format)),
            };
        }

        if self.m_InputFormat == EMapperInputFormat::eFastc {
            // FASTC format always has pairs in a single file
            opt.set_paired(true)?;
            self.m_IsPaired = true;
        }

        if args.is_set(kArgQualityFilter) {
            opt.set_read_quality_filtering(args.get(kArgQualityFilter)?.as_boolean()?)?;
        }

        if args.is_set(kArgQueryMate) {
            // create a decompress stream is the file is compressed (the primary query file is handeled by CStdCmdLieArgs
            // object)
            self.m_MateInputStream = Some(s_as_input_file_gz(args.get(kArgQueryMate)?)?);

            // queries have pairs in the mate stream
            opt.set_paired(true)?;
            self.m_IsPaired = true;
        }

        if args.is_set(kArgSraAccession) || args.is_set(kArgSraAccessionBatch) {
            if is(args, kArgSraAccession)? {
                // accessions given in the command-line
                NStr::split(args.get(kArgSraAccession)?.as_string()?, b",", &mut self.m_SraAccessions, 0)?;
            } else {
                // accessions given in a file
                let data = args.get(kArgSraAccessionBatch)?.as_input_file()?.read_rest();
                self.m_SraAccessions.extend(data.split(|c| matches!(c, b' ' | b'\t'..=b'\r')).filter(|w| !w.is_empty()).map(|w| w.to_vec()));
            }

            if self.m_SraAccessions.is_empty() {
                NCBI_THROW!(CInputException, eInvalidInput, "No SRA accessions provided");
            }

            self.m_InputFormat = EMapperInputFormat::eSra;
            // assume SRA input is paired, that information for each read is in SRA database, this option will trigger
            // checking for pairs
            opt.set_paired(true)?;
            self.m_IsPaired = true;
        }

        if args.is_set(kArgEnableSraCache) {
            self.m_EnableSraCache = true;
        }
        Ok(())
    }
}

/// Defines supported output formats
pub type EOutputFormat = i32;
/// Standard pairwise alignments
pub const ePairwise: EOutputFormat = 0;
/// Query anchored showing identities
pub const eQueryAnchoredIdentities: EOutputFormat = 1;
/// Query anchored no identities
pub const eQueryAnchoredNoIdentities: EOutputFormat = 2;
/// Flat query anchored showing identities
pub const eFlatQueryAnchoredIdentities: EOutputFormat = 3;
/// Flat query anchored no identities
pub const eFlatQueryAnchoredNoIdentities: EOutputFormat = 4;
/// XML output
pub const eXml: EOutputFormat = 5;
/// Tabular output
pub const eTabular: EOutputFormat = 6;
/// Tabular output with comments
pub const eTabularWithComments: EOutputFormat = 7;
/// ASN.1 text output
pub const eAsnText: EOutputFormat = 8;
/// ASN.1 binary output
pub const eAsnBinary: EOutputFormat = 9;
/// Comma-separated values
pub const eCommaSeparatedValues: EOutputFormat = 10;
/// BLAST archive format
pub const eArchiveFormat: EOutputFormat = 11;
/// JSON seq-align
pub const eJsonSeqalign: EOutputFormat = 12;
/// JSON XInclude
pub const eJson: EOutputFormat = 13;
/// XML2 XInclude
pub const eXml2: EOutputFormat = 14;
/// JSON single file
pub const eJson_S: EOutputFormat = 15;
/// XML2 single file
pub const eXml2_S: EOutputFormat = 16;
/// SAM format
pub const eSAM: EOutputFormat = 17;
pub const eTaxFormat: EOutputFormat = 18;
/// igblast AIRR rearrangement, 19
pub const eAirrRearrangement: EOutputFormat = 19;
pub const eCommaSeparatedValuesWithHeader: EOutputFormat = 20;
/// FASTA
pub const eFasta: EOutputFormat = 21;
/// Sentinel value for error checking
pub const eEndValue: EOutputFormat = 22;

/// Defines the special formats a program supports
pub type EFormatFlags = i32;
pub const eDefaultFlag: EFormatFlags = 0;
pub const eIsVDB: EFormatFlags = 0x01;
pub const eIsSAM: EFormatFlags = 0x02;
pub const eIsVDB_SAM: EFormatFlags = eIsVDB | eIsSAM;
pub const eIsAirrRearrangement: EFormatFlags = 0x04;

/// Argument class to collect formatting options, use this to create a CBlastFormat object.
pub struct CFormattingArgs {
    /// Choice of formatting output
    m_OutputFormat: EOutputFormat,
    /// Display NCBI GIs?
    m_ShowGis: bool,
    /// Number of 1-line descr. to show
    m_NumDescriptions: u32,
    /// Number of alignments to show
    m_NumAlignments: u32,
    /// Default value for num descriptions
    m_DfltNumDescriptions: u32,
    /// Default value for num alignments
    m_DfltNumAlignments: u32,
    /// Display HTML output?
    m_Html: bool,
    /// IgBlast has a different default num_alignments
    m_IsIgBlast: bool,
    /// The format specification for custom output, e.g.: tabular or comma-separated value (populated if applicable)
    m_CustomOutputFormatSpec: string,
    m_LineLength: usize,
    m_FormatFlags: EFormatFlags,
    m_HitsSortOption: i32,
    m_HspsSortOption: i32,
    m_CustomDelim: string,
    /// Of a `CMapperFormattingArgs`, whose `ArchiveFormatRequested` always says no
    m_IsMapper: bool,
}

/// Validates that values provided for custom output format: the delimiter must not be one that a field uses itself
fn s_validate_custom_delim(custom_fmt_spec: &[u8], custom_delim: &[u8]) -> Result<(), CException> {
    let custom_fmt_spec = NStr::truncate_spaces(custom_fmt_spec);
    if custom_fmt_spec.is_empty() {
        return Ok(());
    }

    const kFieldsWithSemicolSeparator: &[&str] = &["sallseqid", "staxids", "sscinames", "scomnames", "sblastnames", "sskingdoms"]; // sep = ";"
    const kFramesField: &[&str] = &["frames"]; // sep = "/"
    const kAllTitlesField: &[&str] = &["salltitles"]; // sep = "<>"

    let fields = match custom_delim {
        b";" => kFieldsWithSemicolSeparator,
        b"/" => kFramesField,
        b"<>" => kAllTitlesField,
        _ => &[],
    };
    if let Some(checkfield) = fields.iter().find(|f| NStr::contains(custom_fmt_spec, f.as_bytes())) {
        let msg = STR!(
            "Your custom record separator (",
            custom_delim,
            ") is also used by the format specifier (",
            checkfield,
            ") to separate multiple entries. Please use a different record separator (delim keyword)."
        );
        NCBI_THROW!(CInputException, eInvalidInput, msg);
    }
    Ok(())
}

impl CFormattingArgs {
    pub fn new(is_igblast: bool, flag: EFormatFlags) -> Self {
        CFormattingArgs {
            m_OutputFormat: ePairwise,
            m_ShowGis: false,
            m_NumDescriptions: 0,
            m_NumAlignments: 0,
            m_DfltNumDescriptions: if is_igblast { 10 } else { kDfltArgNumDescriptions as u32 },
            m_DfltNumAlignments: if is_igblast { 10 } else { kDfltArgNumAlignments as u32 },
            m_Html: false,
            m_IsIgBlast: is_igblast,
            m_CustomOutputFormatSpec: string::new(),
            m_LineLength: kDfltLineLength,
            m_FormatFlags: flag,
            m_HitsSortOption: -1,
            m_HspsSortOption: -1,
            m_CustomDelim: string::new(),
            m_IsMapper: false,
        }
    }

    /// Parses the output format command line option value, returns the validated output format choice and any
    /// additional output format specifiers. `custom_delim` stays as it is if it isn't empty and the option has none.
    pub fn parse_formatting_string(&self, args: &CArgs, custom_delim: &mut string) -> Result<(EOutputFormat, string), CException> {
        let mut custom_fmt_spec = string::new();
        if !is(args, kArgOutputFormat)? {
            return Ok((self.m_OutputFormat, custom_fmt_spec));
        }
        let mut fmt_choice = NStr::truncate_spaces(args.get(kArgOutputFormat)?.as_string()?);
        if let Some(pos) = fmt_choice.iter().position(|&c| c == b' ') {
            custom_fmt_spec = fmt_choice[pos + 1..].to_vec();
            fmt_choice = &fmt_choice[..pos];
        }
        if custom_fmt_spec.starts_with(b"delim") {
            let mut tokens = Vec::new();
            NStr::split(&custom_fmt_spec, b" ", &mut tokens, 0)?;
            if let Some(token) = tokens.first() {
                let (_, delim, is_valid) = NStr::split_in_two(token, b"=");
                *custom_delim = delim.to_vec();
                if !is_valid {
                    NCBI_THROW!(CInputException, eInvalidInput, "Delimiter format is invalid. Valid format is delim=<delimiter value>");
                }
                custom_fmt_spec = NStr::replace(&custom_fmt_spec, token, b"");
                custom_fmt_spec = NStr::truncate_spaces(&custom_fmt_spec).to_vec();
            }
        }
        let val = match NStr::string_to_int(fmt_choice, 0, 10) {
            Ok(v) => v,
            // probably a conversion error
            Err(_) => NCBI_THROW!(CInputException, eInvalidInput, STR!("'", fmt_choice, "' is not a valid output format")),
        };
        if val < 0 || val >= eEndValue {
            return Err(out_of_range(line!(), "Formatting choice is out of range"));
        }
        if self.m_IsIgBlast && ![3, 4, 7, eAirrRearrangement].contains(&val) {
            return Err(out_of_range(line!(), "Formatting choice is not valid"));
        }
        let fmt_type = val;
        if ![eTabular, eTabularWithComments, eCommaSeparatedValues, eCommaSeparatedValuesWithHeader, eSAM].contains(&fmt_type) {
            custom_fmt_spec.clear();
        }
        if custom_delim.is_empty() {
            match fmt_type {
                eTabular | eTabularWithComments => custom_delim.push(b'\t'),
                eCommaSeparatedValues | eCommaSeparatedValuesWithHeader => custom_delim.push(b','),
                // ignore all other cases
                _ => {}
            }
        }
        Ok((fmt_type, custom_fmt_spec))
    }

    /// Get the choice of formatted output
    pub fn get_formatted_output_choice(&self) -> EOutputFormat {
        self.m_OutputFormat
    }
    /// Returns true if the desired output format is structured (needed to determine whether to print or not
    /// database information (e.g., in Seq-align output))
    pub fn has_structured_output_format(&self) -> bool {
        [eXml, eAsnText, eAsnBinary, eXml2, eJson, eXml2_S, eJson_S, eJsonSeqalign, eSAM].contains(&self.m_OutputFormat)
    }
    /// Display the NCBI GIs in formatted output?
    pub fn show_gis(&self) -> bool {
        self.m_ShowGis
    }
    /// Number of one-line descriptions to show in traditional BLAST output
    pub fn get_num_descriptions(&self) -> u32 {
        self.m_NumDescriptions
    }
    /// Number of alignments to show in traditional BLAST output
    pub fn get_num_alignments(&self) -> u32 {
        self.m_NumAlignments
    }
    /// Display HTML output?
    pub fn display_html_output(&self) -> bool {
        self.m_Html
    }
    /// Retrieve for string that specifies the custom output format for tabular and comma-separated value
    pub fn get_custom_output_format_spec(&self) -> &string {
        &self.m_CustomOutputFormatSpec
    }
    /// Returns true if the output format is the BLAST archive format
    pub fn archive_format_requested(&self, args: &CArgs) -> Result<bool, CException> {
        Ok(!self.m_IsMapper && self.parse_formatting_string(args, &mut string::new())?.0 == eArchiveFormat)
    }
    pub fn get_line_length(&self) -> usize {
        self.m_LineLength
    }
    pub fn get_hits_sort_option(&self) -> i32 {
        self.m_HitsSortOption
    }
    pub fn get_hsps_sort_option(&self) -> i32 {
        self.m_HspsSortOption
    }
    pub fn get_custom_delimiter(&self) -> &string {
        &self.m_CustomDelim
    }
}

impl IBlastCmdLineArgs for CFormattingArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Formatting options");

        let is_sam = self.m_FormatFlags & eIsSAM != 0;
        let mut dft_outfmt = kDfltArgOutputFormat;
        // alignment view
        let kOutputFormatDescription = if self.m_IsIgBlast {
            // Igblast shows extra column of gaps
            dft_outfmt = 3;
            STR!(
                "alignment view options:\n  3 = Flat query-anchored, show identities,\n  4 = Flat query-anchored, no identities,\n  7 = Tabular with comment lines\n  19 = Rearrangement summary report (AIRR format)\n\nOptions 7 can be additionally configured to produce\na custom format specified by space delimited format specifiers.\nThe supported format specifiers are:\n",
                describe_tabular_output_format_specifiers(true),
                "\n"
            )
        } else {
            STR!(
                "alignment view options:\n  0 = Pairwise,\n  1 = Query-anchored showing identities,\n  2 = Query-anchored no identities,\n  3 = Flat query-anchored showing identities,\n  4 = Flat query-anchored no identities,\n  5 = BLAST XML,\n  6 = Tabular,\n  7 = Tabular with comment lines,\n  8 = Seqalign (Text ASN.1),\n  9 = Seqalign (Binary ASN.1),\n 10 = Comma-separated values,\n 11 = BLAST archive (ASN.1),\n 12 = Seqalign (JSON),\n 13 = Multiple-file BLAST JSON,\n 14 = Multiple-file BLAST XML2,\n 15 = Single-file BLAST JSON,\n 16 = Single-file BLAST XML2",
                if is_sam { ",\n 17 = Sequence Alignment/Map (SAM)" } else { "" },
                ",\n 18 = Organism Report,\n 20 = Comma-separated values with header lines\n\n",
                if is_sam {
                    "Options 6, 7, 10, 17 and 20 can be additionally configured to produce\na custom format specified by space delimited format specifiers,\nor in the case of options 6, 7, and 10, by a token specified\nby the delim keyword. E.g.: \"17 delim=@ qacc sacc score\".\nThe delim keyword must appear after the numeric output format\nspecification.\nThe supported format specifiers for options 6, 7 and 10 are:\n"
                } else {
                    "Options 6, 7, 10 and 20 can be additionally configured to produce\na custom format specified by space delimited format specifiers,\nor by a token specified by the delim keyword.\n E.g.: \"10 delim=@ qacc sacc score\".\nThe delim keyword must appear after the numeric output format\nspecification.\nThe supported format specifiers are:\n"
                },
                describe_tabular_output_format_specifiers(false),
                "\n",
                if is_sam { STR!("The supported format specifier for option 17 is:\n", describe_sam_output_format_specifiers()) } else { string::new() }
            )
        };

        arg_desc.add_default_key(kArgOutputFormat, "format", kOutputFormatDescription, eString, dft_outfmt.to_string())?;

        // show GIs in deflines
        arg_desc.add_flag(kArgShowGIs, "Show NCBI GIs in deflines?", true)?;

        // number of one-line descriptions to display
        arg_desc.add_optional_key(
            kArgNumDescriptions,
            "int_value",
            format!("Number of database sequences to show one-line descriptions for\nNot applicable for outfmt > 4\nDefault = `{}'", self.m_DfltNumDescriptions),
            eInteger,
        )?;
        arg_desc.set_constraint(kArgNumDescriptions, CArgAllowValuesGreaterThanOrEqual::new(0))?;

        // number of alignments per DB sequence
        arg_desc.add_optional_key(
            kArgNumAlignments,
            "int_value",
            format!("Number of database sequences to show alignments for\nDefault = `{}'", self.m_DfltNumAlignments),
            eInteger,
        )?;
        arg_desc.set_constraint(kArgNumAlignments, CArgAllowValuesGreaterThanOrEqual::new(0))?;

        arg_desc.add_optional_key(
            kArgLineLength,
            "line_length",
            format!("Line length for formatting alignments\nNot applicable for outfmt > 4\nDefault = `{kDfltLineLength}'"),
            eInteger,
        )?;
        arg_desc.set_constraint(kArgLineLength, CArgAllowValuesGreaterThanOrEqual::new(1))?;

        if !self.m_IsIgBlast {
            // Produce HTML?
            arg_desc.add_flag(kArgProduceHtml, "Produce HTML output?", true)?;

            arg_desc.add_optional_key(
                kArgSortHits,
                "sort_hits",
                "Sorting option for hits:\nalignment view options:\n  0 = Sort by evalue,\n  1 = Sort by bit score,\n  2 = Sort by total score,\n  3 = Sort by percent identity,\n  4 = Sort by query coverage\nNot applicable for outfmt > 4\n",
                eInteger,
            )?;
            // CAlignFormatUtil::eEvalue to eQueryCoverage
            arg_desc.set_constraint(kArgSortHits, CArgAllowValuesBetween::new(0, 4, true))?;

            arg_desc.add_optional_key(
                kArgSortHSPs,
                "sort_hsps",
                "Sorting option for hps:\n  0 = Sort by hsp evalue,\n  1 = Sort by hsp score,\n  2 = Sort by hsp query start,\n  3 = Sort by hsp percent identity,\n  4 = Sort by hsp subject start\nNot applicable for outfmt != 0\n",
                eInteger,
            )?;
            // CAlignFormatUtil::eHspEvalue to eSubjectStart
            arg_desc.set_constraint(kArgSortHSPs, CArgAllowValuesBetween::new(0, 4, true))?;

            // Hitlist size, listed here for convenience only
            arg_desc.set_current_group("Restrict search or results");
            arg_desc.add_optional_key(
                kArgMaxTargetSequences,
                "num_sequences",
                format!("Maximum number of aligned sequences to keep \n(value of 5 or more is recommended)\nDefault = `{BLAST_HITLIST_SIZE}'"),
                eInteger,
            )?;
            arg_desc.set_constraint(kArgMaxTargetSequences, CArgAllowValuesGreaterThanOrEqual::new(1))?;
            arg_desc.set_dependency(kArgMaxTargetSequences, eExcludes, kArgNumDescriptions);
            arg_desc.set_dependency(kArgMaxTargetSequences, eExcludes, kArgNumAlignments);
        }
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opt: &CBlastOptions) -> Result<(), CException> {
        let mut custom_delim = std::mem::take(&mut self.m_CustomDelim);
        (self.m_OutputFormat, self.m_CustomOutputFormatSpec) = self.parse_formatting_string(args, &mut custom_delim)?;
        self.m_CustomDelim = custom_delim;
        if self.m_OutputFormat == eSAM && self.m_FormatFlags & eIsSAM == 0 {
            NCBI_THROW!(CInputException, eInvalidInput, "SAM format is only applicable to blastn");
        }
        if self.m_OutputFormat == eAirrRearrangement && self.m_FormatFlags & eIsAirrRearrangement == 0 {
            NCBI_THROW!(CInputException, eInvalidInput, "AIRR rearrangement format is only applicable to igblastn");
        }
        if self.m_OutputFormat == eFasta {
            NCBI_THROW!(CInputException, eInvalidInput, "FASTA output format is only applicable to magicblast");
        }
        s_validate_custom_delim(&self.m_CustomOutputFormatSpec, &self.m_CustomDelim)?;
        self.m_ShowGis = is(args, kArgShowGIs)?;
        self.m_Html = if self.m_IsIgBlast { false } else { is(args, kArgProduceHtml)? };
        // Default hitlist size 500, value can be changed if import search strategy is used
        let mut hitlist_size = opt.get_hitlist_size();

        // To preserve hitlist size in import search strategy > 500, but no num_alignments etc options specified
        if hitlist_size > BLAST_HITLIST_SIZE
            && !args.is_set(kArgNumDescriptions)
            && !args.is_set(kArgNumAlignments)
            && self.m_OutputFormat <= eFlatQueryAnchoredNoIdentities
        {
            self.m_NumDescriptions = hitlist_size as u32;
            self.m_NumAlignments = (hitlist_size / 2) as u32;
            return Ok(());
        }

        if self.m_OutputFormat <= eFlatQueryAnchoredNoIdentities {
            self.m_NumDescriptions = self.m_DfltNumDescriptions;
            self.m_NumAlignments = self.m_DfltNumAlignments;

            if args.is_set(kArgNumDescriptions) {
                self.m_NumDescriptions = args.get(kArgNumDescriptions)?.as_integer()? as u32;
            }
            if args.is_set(kArgNumAlignments) {
                self.m_NumAlignments = args.get(kArgNumAlignments)?.as_integer()? as u32;
            }
            if args.is_set(kArgMaxTargetSequences) {
                self.m_NumDescriptions = args.get(kArgMaxTargetSequences)?.as_integer()? as u32;
                self.m_NumAlignments = self.m_NumDescriptions;
                hitlist_size = self.m_NumAlignments as i32;
            }

            // The If clause is for handling import_search_strategy hitlist size < 500
            // We want to preserve the hitlist size in iss if no formatting input is entered in cmdline
            // If formmating option(s) is entered than the iss hitlist size is overridden.
            if args.is_set(kArgNumDescriptions) || args.is_set(kArgNumAlignments) {
                hitlist_size = self.m_NumDescriptions.max(self.m_NumAlignments) as i32;
            }

            if is(args, kArgLineLength)? {
                self.m_LineLength = args.get(kArgLineLength)?.as_integer()? as usize;
            }
            if args.is_set(kArgSortHits) {
                self.m_HitsSortOption = args.get(kArgSortHits)?.as_integer()?;
            }
        } else {
            if args.is_set(kArgNumDescriptions) {
                err_post(eDiag_Warning, b"The parameter -num_descriptions is ignored for output formats > 4 . Use -max_target_seqs to control output");
            }
            if is(args, kArgLineLength)? {
                err_post(eDiag_Warning, b"The parameter -line_length is not applicable for output formats > 4 .");
            }

            if args.is_set(kArgMaxTargetSequences) {
                hitlist_size = args.get(kArgMaxTargetSequences)?.as_integer()?;
            } else if args.is_set(kArgNumAlignments) {
                hitlist_size = args.get(kArgNumAlignments)?.as_integer()?;
            }

            self.m_NumDescriptions = hitlist_size as u32;
            self.m_NumAlignments = hitlist_size as u32;

            if args.is_set(kArgSortHits) {
                err_post(eDiag_Warning, b"The parameter -sorthits is ignored for output formats > 4.");
            }
        }

        if hitlist_size < 5 {
            err_post(eDiag_Warning, b"Examining 5 or more matches is recommended");
        }
        opt.set_hitlist_size(hitlist_size)?;

        if args.is_set(kArgSortHSPs) {
            let hsps_sort_option = args.get(kArgSortHSPs)?.as_integer()?;
            if self.m_OutputFormat == ePairwise {
                self.m_HspsSortOption = hsps_sort_option;
            } else {
                err_post(eDiag_Warning, b"The parameter -sorthsps is ignored for output formats != 0.");
            }
        }
        Ok(())
    }
}

pub type EMTMode = i32;
pub const eNotSupported: EMTMode = -1;
pub const eSplitAuto: EMTMode = 0;
pub const eSplitByQueries: EMTMode = 1;
pub const eSplitByDB: EMTMode = 2;

/// `CSystemInfo::GetCpuCount()`
pub fn get_cpu_count() -> u32 {
    (unsafe { libc::sysconf(libc::_SC_NPROCESSORS_ONLN) }).max(1) as u32
}

/// Argument class to collect formatting options for Magic-BLAST
pub struct CMapperFormattingArgs {
    pub base: TArgs<CFormattingArgs>,
    m_TrimReadIds: bool,
    m_PrintUnaligned: bool,
    m_NoDiscordant: bool,
    m_FwdRev: bool,
    m_RevFwd: bool,
    m_FwdOnly: bool,
    m_RevOnly: bool,
    m_OnlyStrandSpecific: bool,
    m_PrintMdTag: bool,
    m_UnalignedOutputFormat: EOutputFormat,
    m_UserTag: string,
}

impl Default for CMapperFormattingArgs {
    fn default() -> Self {
        let mut base = CFormattingArgs::new(false, eDefaultFlag);
        base.m_IsMapper = true;
        CMapperFormattingArgs {
            base: Rc::new(RefCell::new(base)),
            m_TrimReadIds: true,
            m_PrintUnaligned: true,
            m_NoDiscordant: false,
            m_FwdRev: false,
            m_RevFwd: false,
            m_FwdOnly: false,
            m_RevOnly: false,
            m_OnlyStrandSpecific: false,
            m_PrintMdTag: false,
            m_UnalignedOutputFormat: eSAM,
            m_UserTag: string::new(),
        }
    }
}

impl CMapperFormattingArgs {
    pub fn get_formatted_output_choice(&self) -> EOutputFormat {
        self.base.borrow().get_formatted_output_choice()
    }
    /// Should read ids be in SAM format be trimmed of .1 and .2 endings for paired mapping
    pub fn trim_read_ids(&self) -> bool {
        self.m_TrimReadIds
    }
    /// Should unaligned reads be reported
    pub fn print_unaligned(&self) -> bool {
        self.m_PrintUnaligned
    }
    /// Should non-concordant pairs be filtered out of report
    pub fn no_discordant(&self) -> bool {
        self.m_NoDiscordant
    }
    /// Specify fwd/ref strands
    pub fn select_fwd_rev(&self) -> bool {
        self.m_FwdRev
    }
    /// Specify rev/fwd strands
    pub fn select_rev_fwd(&self) -> bool {
        self.m_RevFwd
    }
    /// Specify fwd-only strands
    pub fn select_fwd_only(&self) -> bool {
        self.m_FwdOnly
    }
    /// Specify rev-only strands
    pub fn select_rev_only(&self) -> bool {
        self.m_RevOnly
    }
    /// Specify only-strand-specific
    pub fn select_only_strand_specific(&self) -> bool {
        self.m_OnlyStrandSpecific
    }
    /// Should MD tag be included in SAM report
    pub fn print_md_tag(&self) -> bool {
        self.m_PrintMdTag
    }
    /// Get format choice for unaligned reads
    pub fn get_unaligned_output_format(&self) -> EOutputFormat {
        self.m_UnalignedOutputFormat
    }
    /// Get a user tag added to each alignment
    pub fn get_user_tag(&self) -> &string {
        &self.m_UserTag
    }
}

impl IBlastCmdLineArgs for CMapperFormattingArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Formatting options");
        let kOutputFormatDescription = "alignment view options:\nsam = SAM format,\ntabular = Tabular format,\nasn = text ASN.1\n";
        let kUnalignedOutputFormatDescription = format!(
            "format for reporting unaligned reads:\nsam = SAM format,\ntabular = Tabular format,\nfasta = sequences in FASTA format\nDefault = same as {kArgOutputFormat}"
        );
        let string_set = |s: &[&str]| CArgAllowStringSet::new(s.iter().map(|s| s.to_string()).collect());

        arg_desc.add_default_key(kArgOutputFormat, "format", kOutputFormatDescription, eString, "sam")?;
        arg_desc.set_constraint(kArgOutputFormat, string_set(&["sam", "tabular", "asn"])?)?;

        arg_desc.add_optional_key(kArgUnalignedFormat, "format", kUnalignedOutputFormatDescription, eString)?;
        arg_desc.set_constraint(kArgUnalignedFormat, string_set(&["sam", "tabular", "fasta"])?)?;
        arg_desc.set_dependency(kArgUnalignedFormat, eRequires, kArgUnalignedOutput);

        arg_desc.add_flag(kArgPrintMdTag, "Include MD tag in SAM report", true)?;
        arg_desc.add_flag(kArgNoReadIdTrim, "Do not trim '.1', '/1', '.2', or '/2' at the end of read ids for SAM format andpaired runs", true)?;

        arg_desc.add_flag(kArgNoUnaligned, "Do not report unaligned reads", true)?;

        arg_desc.add_flag(kArgNoDiscordant, "Suppress discordant alignments for paired reads", true)?;

        arg_desc.add_optional_key(kArgUserTag, "tag", "A user tag to add to each alignment", eString)?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        let mut base = self.base.borrow_mut();
        if args.exist(kArgOutputFormat) {
            let fmt_choice = args.get(kArgOutputFormat)?.as_string()?;
            base.m_OutputFormat = match &fmt_choice[..] {
                b"sam" => eSAM,
                b"tabular" => eTabular,
                b"asn" => eAsnText,
                _ => NCBI_THROW!(CInputException, eInvalidInput, STR!("'", fmt_choice, "' is not a valid output format")),
            };
            self.m_UnalignedOutputFormat = base.m_OutputFormat;
        }

        if args.is_set(kArgUnalignedFormat) {
            let fmt_choice = args.get(kArgUnalignedFormat)?.as_string()?;
            self.m_UnalignedOutputFormat = match &fmt_choice[..] {
                b"sam" => eSAM,
                b"tabular" => eTabular,
                b"fasta" => eFasta,
                _ => NCBI_THROW!(CInputException, eInvalidInput, STR!("'", fmt_choice, "' is not a valid output format for unaligned reads")),
            };
        }

        base.m_ShowGis = true;
        base.m_Html = false;

        if args.is_set(kArgNoReadIdTrim) {
            self.m_TrimReadIds = false;
        }
        if args.is_set(kArgNoUnaligned) {
            self.m_PrintUnaligned = false;
        }
        for (arg, value) in [
            (kArgNoDiscordant, &mut self.m_NoDiscordant),
            (kArgFwdRev, &mut self.m_FwdRev),
            (kArgRevFwd, &mut self.m_RevFwd),
            (kArgFwdOnly, &mut self.m_FwdOnly),
            (kArgRevOnly, &mut self.m_RevOnly),
            (kArgOnlyStrandSpecific, &mut self.m_OnlyStrandSpecific),
            (kArgPrintMdTag, &mut self.m_PrintMdTag),
        ] {
            if args.is_set(arg) {
                *value = true;
            }
        }

        // only the fast tabular format is able to show merged HSPs with common query bases
        if base.m_OutputFormat != eTabular {
            // FIXME: This is a hack. Merging should be done by the formatter, but is currently done by HSP stream writer.
            // This is an easy switch until merging is implemented properly.
            // The program has no other threads yet.
            unsafe { std::env::set_var("MAPPER_NO_OVERLAPPED_HSP_MERGE", "1") };
        }

        if args.is_set(kArgUserTag) {
            self.m_UserTag = NStr::replace(args.get(kArgUserTag)?.as_string()?, b"\\t", b"\t");
        }
        Ok(())
    }
}

/// Argument class to collect multi-threaded arguments
pub struct CMTArgs {
    /// Number of threads to spawn
    pub(crate) m_NumThreads: usize,
    pub(crate) m_MTMode: EMTMode,
    /// `SetArgumentDescriptions`, which `CRPSBlastMTArgs` overrides
    pub(crate) m_SetArgumentDescriptions: fn(&CMTArgs, &mut CArgDescriptions) -> Result<(), CException>,
}

impl CMTArgs {
    pub fn new(default_num_threads: usize, mt_mode: EMTMode) -> Self {
        CMTArgs { m_NumThreads: default_num_threads, m_MTMode: mt_mode, m_SetArgumentDescriptions: Self::set_argument_descriptions_impl }
    }

    /// The original leaves the members unset where the arguments don't have them.
    pub fn from_args(args: &CArgs) -> Result<Self, CException> {
        let mut r = Self::default();
        r.x_extract_algorithm_options(args)?;
        Ok(r)
    }

    /// Get the number of threads to spawn
    pub fn get_num_threads(&self) -> usize {
        self.m_NumThreads
    }
    pub fn get_mt_mode(&self) -> i32 {
        self.m_MTMode
    }

    fn set_argument_descriptions_impl(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        // number of threads
        arg_desc.set_current_group("Miscellaneous options");
        let kMaxValue = get_cpu_count() as i32;
        let kDfltValue = if self.m_NumThreads != kMinNumThreads { (self.m_NumThreads as i32).min(kMaxValue) } else { kMinNumThreads as i32 };

        arg_desc.add_default_key(kArgNumThreads, "int_value", "Number of threads (CPUs) to use in the BLAST search", eInteger, kDfltValue.to_string())?;
        arg_desc.set_constraint(kArgNumThreads, CArgAllowValuesGreaterThanOrEqual::new(kMinNumThreads as i32))?;
        arg_desc.set_dependency(kArgNumThreads, eExcludes, kArgRemote);

        if self.m_MTMode >= 0 {
            arg_desc.add_default_key(
                kArgMTMode,
                "int_value",
                "Multi-thread mode to use in BLAST search:\n 0 auto split by database or queries \n 1 split by queries\n 2 split by database",
                eInteger,
                "0",
            )?;
            arg_desc.set_constraint(kArgMTMode, CArgAllowValuesBetween::new(0, 2, true))?;
            arg_desc.set_dependency(kArgMTMode, eRequires, kArgNumThreads);
        }
        arg_desc.set_current_group("");
        Ok(())
    }

    fn x_extract_algorithm_options(&mut self, args: &CArgs) -> Result<(), CException> {
        let kMaxValue = get_cpu_count() as i32;

        // could be cancelled by the exclusion in CRemoteArgs
        if args.is_set(kArgNumThreads) {
            // use the minimum of the two: user requested number of threads and number of available CPUs for number of
            // threads
            let num_threads = args.get(kArgNumThreads)?.as_integer()?;
            if num_threads > kMaxValue {
                self.m_NumThreads = kMaxValue as usize;
                err_post(eDiag_Warning, format!("Number of threads was reduced to {} to match the number of available CPUs", self.m_NumThreads).as_bytes());
            } else {
                self.m_NumThreads = num_threads as usize;
            }

            // This is temporarily ignored (per SB-635)
            if args.is_set(kArgSubject) && self.m_NumThreads != kMinNumThreads {
                self.m_NumThreads = kMinNumThreads;
                let mut opt = kArgNumThreads.to_string();
                if args.exist(kArgMTMode) && args.get(kArgMTMode)?.as_integer()? == eSplitByQueries {
                    self.m_MTMode = eSplitByDB;
                    opt += &format!(" and {kArgMTMode}");
                }
                err_post(eDiag_Warning, format!("'{opt}' is currently ignored when '{kArgSubject}' is specified.").as_bytes());
                return Ok(());
            }
        }
        if args.is_set(kArgMTMode) {
            self.m_MTMode = args.get(kArgMTMode)?.as_integer()?;
        }
        Ok(())
    }
}

impl Default for CMTArgs {
    fn default() -> Self {
        Self::new(kMinNumThreads, eNotSupported)
    }
}

impl IBlastCmdLineArgs for CMTArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        (self.m_SetArgumentDescriptions)(self, arg_desc)
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        self.x_extract_algorithm_options(args)
    }
}

/// Argument class to collect remote vs. local execution
#[derive(Default)]
pub struct CRemoteArgs {
    /// Should the search be executed remotely?
    m_IsRemote: bool,
}

impl CRemoteArgs {
    /// Return whether the search should be executed remotely or not
    pub fn execute_remotely(&self) -> bool {
        self.m_IsRemote
    }
}

impl IBlastCmdLineArgs for CRemoteArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("Miscellaneous options");
        arg_desc.add_flag(kArgRemote, "Execute search remotely?", true)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, _opt: &CBlastOptions) -> Result<(), CException> {
        if args.exist(kArgRemote) {
            self.m_IsRemote = is(args, kArgRemote)?;
        }
        Ok(())
    }
}

/// Argument class to collect debugging options. Only available in debug builds of the original.
pub struct CDebugArgs;

impl CDebugArgs {
    pub fn produce_debug_remote_output(&self) -> bool {
        false
    }
    pub fn produce_debug_output(&self) -> bool {
        false
    }
}

impl IBlastCmdLineArgs for CDebugArgs {
    fn set_argument_descriptions(&self, _arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        Ok(())
    }
}

/// Argument class to retrieve options for filtering HSPs (e.g.: culling options, best hit algorithm options)
pub struct CHspFilteringArgs;

impl IBlastCmdLineArgs for CHspFilteringArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        // culling limit
        arg_desc.set_current_group("Restrict search or results");
        arg_desc.add_optional_key(
            kArgCullingLimit,
            "int_value",
            "If the query range of a hit is enveloped by that of at least this many higher-scoring hits, delete the hit",
            eInteger,
        )?;
        arg_desc.set_constraint(kArgCullingLimit, CArgAllowValuesGreaterThanOrEqual::new(kDfltArgCullingLimit))?;

        // best hit algorithm arguments
        arg_desc.add_optional_key(
            kArgBestHitOverhang,
            "float_value",
            STR!("Best Hit algorithm overhang value (recommended value: ", NStr::double_to_string(kDfltArgBestHitOverhang), ")"),
            eDouble,
        )?;
        arg_desc.set_constraint(kArgBestHitOverhang, CArgAllowValuesBetween::new(kBestHit_OverhangMin, kBestHit_OverhangMax, false))?;
        arg_desc.set_dependency(kArgBestHitOverhang, eExcludes, kArgCullingLimit);

        arg_desc.add_optional_key(
            kArgBestHitScoreEdge,
            "float_value",
            STR!("Best Hit algorithm score edge value (recommended value: ", NStr::double_to_string(kDfltArgBestHitScoreEdge), ")"),
            eDouble,
        )?;
        arg_desc.set_constraint(kArgBestHitScoreEdge, CArgAllowValuesBetween::new(kBestHit_ScoreEdgeMin, kBestHit_ScoreEdgeMax, false))?;
        arg_desc.set_dependency(kArgBestHitScoreEdge, eExcludes, kArgCullingLimit);
        arg_desc.add_flag(kArgSubjectBestHit, "Return only the best HSP for each non overlapping query region", true)?;

        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opts: &CBlastOptions) -> Result<(), CException> {
        if is(args, kArgCullingLimit)? {
            opts.set_culling_limit(args.get(kArgCullingLimit)?.as_integer()?)?;
        }
        if is(args, kArgBestHitOverhang)? {
            opts.set_best_hit_overhang(args.get(kArgBestHitOverhang)?.as_double()?)?;
        }
        if is(args, kArgBestHitScoreEdge)? {
            opts.set_best_hit_score_edge(args.get(kArgBestHitScoreEdge)?.as_double()?)?;
        }
        if is(args, kArgSubjectBestHit)? {
            opts.set_subject_best_hit()?;
        }
        Ok(())
    }
}

/// Argument class to retrieve megablast database indexing options
pub struct CMbIndexArgs;

impl CMbIndexArgs {
    /// Auxiliary function to determine if the megablast database indexing options have been set
    pub fn has_been_set(args: &CArgs) -> bool {
        args.is_set(kArgUseIndex) || args.is_set(kArgIndexName)
    }
}

impl IBlastCmdLineArgs for CMbIndexArgs {
    fn get_class(&self) -> EArgsClass {
        EArgsClass::eMbIndexArgs
    }

    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        arg_desc.add_default_key(kArgUseIndex, "boolean", "Use MegaBLAST database index", eBoolean, NStr::bool_to_string(kDfltArgUseIndex))?;
        arg_desc.add_optional_key(kArgIndexName, "string", "MegaBLAST database index name (deprecated; use only for old style indices)", eString)?;
        arg_desc.set_current_group("");
        Ok(())
    }

    fn extract_algorithm_options(&mut self, args: &CArgs, opts: &CBlastOptions) -> Result<(), CException> {
        // MB Index does not apply to Blast2Sequences
        if args.exist(kArgUseIndex) && !args.is_set(kArgSubject) {
            let mut use_index = true;
            let mut force_index = false;
            let mut old_style_index = false;

            if is(args, kArgUseIndex)? {
                if args.get(kArgUseIndex)?.as_boolean()? {
                    force_index = true;
                } else {
                    use_index = false;
                }
            }

            if args.is_set(kTask) && args.get(kTask)?.as_string()? != b"megablast" {
                use_index = false;
            }

            if use_index {
                let index_name;
                if args.is_set(kArgIndexName) {
                    index_name = args.get(kArgIndexName)?.as_string()?;
                    old_style_index = true;
                } else if args.is_set(kArgDb) {
                    index_name = args.get(kArgDb)?.as_string()?;
                } else {
                    NCBI_THROW!(CInputException, eInvalidInput, "Can not deduce database index name");
                }
                opts.set_use_index(true, index_name, force_index, old_style_index)?;
            }
        }
        Ok(())
    }
}

/// `CRef` to a class of arguments
pub type TArgs<T> = Rc<RefCell<T>>;

/// Type definition of a container of IBlastCmdLineArgs
pub type TBlastCmdLineArgs = Vec<TArgs<dyn IBlastCmdLineArgs>>;

/// Base class for command line applications: the data
pub struct CBlastAppArgs {
    /// Set of command line argument objects
    pub(crate) m_Args: TBlastCmdLineArgs,
    // These pointers are to the objects that are also in m_Args
    /// query options object
    pub(crate) m_QueryOptsArgs: Option<TArgs<CQueryOptionsArgs>>,
    /// database/subject object
    pub(crate) m_BlastDbArgs: Option<TArgs<CBlastDatabaseArgs>>,
    /// formatting options
    pub(crate) m_FormattingArgs: Option<TArgs<CFormattingArgs>>,
    /// multi-threaded options
    pub(crate) m_MTArgs: Option<TArgs<CMTArgs>>,
    /// remote vs. local execution options
    pub(crate) m_RemoteArgs: Option<TArgs<CRemoteArgs>>,
    /// standard command line arguments class
    pub(crate) m_StdCmdLineArgs: Option<TArgs<CStdCmdLineArgs>>,
    /// arguments for dealing with search strategies
    pub(crate) m_SearchStrategyArgs: TArgs<CSearchStrategyArgs>,
    /// The BLAST options handle, only non-NULL if assigned via SetOptionsHandle, i.e.: from a saved search strategy
    pub(crate) m_OptsHandle: Option<Arc<CBlastOptionsHandle>>,
    /// Task specified in the command line
    pub(crate) m_Task: string,
    /// Client ID used for remote BLAST submissions, must be populated by subclasses
    pub(crate) m_ClientId: string,
    /// Is this application being run ungapped
    pub(crate) m_IsUngapped: bool,
    /// The queries and the output of a part of the search, in the classes `C...NodeArgs`
    pub(crate) m_NodeInput: Option<CNcbiIstreamRef>,
}

impl CBlastAppArgs {
    pub fn new() -> Self {
        let search_strategy = Rc::new(RefCell::new(CSearchStrategyArgs));
        CBlastAppArgs {
            m_Args: vec![search_strategy.clone()],
            m_QueryOptsArgs: None,
            m_BlastDbArgs: None,
            m_FormattingArgs: None,
            m_MTArgs: None,
            m_RemoteArgs: None,
            m_StdCmdLineArgs: None,
            m_SearchStrategyArgs: search_strategy,
            m_OptsHandle: None,
            m_Task: string::new(),
            m_ClientId: string::new(),
            m_IsUngapped: false,
            m_NodeInput: None,
        }
    }

    /// Adds arguments to `m_Args`
    pub(crate) fn push<T: IBlastCmdLineArgs + 'static>(&mut self, arg: T) -> TArgs<T> {
        let arg = Rc::new(RefCell::new(arg));
        self.m_Args.push(arg.clone());
        arg
    }

    /// `m_ClientId = kProgram + " " + CBlastVersion().Print()`
    pub(crate) fn set_client_id(&mut self, program: &str) {
        self.m_ClientId = STR!(program, " ", blast_version_print());
    }

    pub(crate) fn is_remote(&self) -> bool {
        self.m_RemoteArgs.as_ref().is_some_and(|r| r.borrow().execute_remotely())
    }

    /// Create the options handle based on the command line arguments
    pub(crate) fn x_create_options_handle_with_task(&mut self, locality: EAPILocality, task: &string) -> Result<Arc<CBlastOptionsHandle>, CException> {
        debug_assert!(!task.is_empty());
        self.m_Task = task.clone();
        Ok(Arc::new(CBlastOptionsFactory::create_task(&self.m_Task, locality)?))
    }

    /// Issue warnings when a search strategy is recovered (command line options are used, but the options object is
    /// imported)
    fn x_issue_warnings_for_ignored_options(&self, args: &CArgs) -> Result<(), CException> {
        let can_override = [
            kArgQuery,
            kArgQueryLocation,
            kArgSubject,
            kArgSubjectLocation,
            kArgUseLCaseMasking,
            kArgDb,
            kArgDbSize,
            kArgEntrezQuery,
            kArgDbSoftMask,
            kArgDbHardMask,
            kArgUseIndex,
            kArgIndexName,
            kArgStrand,
            kArgParseDeflines,
            kArgOutput,
            kArgOutputFormat,
            kArgNumDescriptions,
            kArgNumAlignments,
            kArgMaxTargetSequences,
            kArgRemote,
            kArgNumThreads,
            kArgInputSearchStrategy,
            "remote_verbose",
            "verbose",
        ];

        // this stores the arguments (and their defaults) that cannot be overriden
        let mut has_defaults: BTreeMap<&str, string> = BTreeMap::new();
        let prog = self.m_OptsHandle.as_ref().expect("options").get_options().get_program_type();
        let is_rps = unsafe { blast_program_is_rps_blast(prog) } != 0;
        has_defaults.insert(kArgCompBasedStats, if is_rps { kDfltArgCompBasedStatsDelta } else { kDfltArgCompBasedStats }.into());
        // FIX the line below for igblast, and add igblast options
        has_defaults.insert(kArgEvalue, NStr::double_to_string(BLAST_EXPECT_VALUE));
        has_defaults.insert(kTask, self.m_Task.clone());
        has_defaults.insert(kArgOldStyleIndex, kDfltArgOldStyleIndex.into());

        if unsafe { blast_query_is_protein(prog) } != 0 {
            let no_filter = NStr::contains(&self.m_Task, b"blastp") || NStr::contains(&self.m_Task, b"psiblast");
            has_defaults.insert(kArgSegFiltering, if no_filter { kDfltArgNoFiltering } else { kDfltArgSegFiltering }.into());
            has_defaults.insert(kArgLookupTableMaskingOnly, kDfltArgLookupTableMaskingOnlyProt.into());
            has_defaults.insert(kArgGapTrigger, (BLAST_GAP_TRIGGER_PROT as i32).to_string().into());
        } else {
            has_defaults.insert(kArgDustFiltering, kDfltArgDustFiltering.into());
            has_defaults.insert(kArgLookupTableMaskingOnly, kDfltArgLookupTableMaskingOnlyNucl.into());
            has_defaults.insert(kArgGapTrigger, (BLAST_GAP_TRIGGER_NUCL as i32).to_string().into());
        }
        has_defaults.insert(kArgOffDiagonalRange, kDfltOffDiagonalRange.to_string().into());
        has_defaults.insert(kArgMaskLevel, kDfltArgMaskLevel.into());
        has_defaults.insert(kArgMaxIntronLength, kDfltArgMaxIntronLength.to_string().into());
        has_defaults.insert(kArgQueryGeneticCode, BLAST_GENETIC_CODE.to_string().into());
        has_defaults.insert(kArgDbGeneticCode, BLAST_GENETIC_CODE.to_string().into());
        // pssm engine params
        has_defaults.insert(kArgPSIPseudocount, PSI_PSEUDO_COUNT_CONST.to_string().into());
        has_defaults.insert(kArgPSIInclusionEThreshold, NStr::double_to_string(PSI_INCLUSION_ETHRESH));
        has_defaults.insert(kArgPSINumIterations, kDfltArgPSINumIterations.to_string().into());

        // get arguments, remove the supported ones and warn about those that cannot be overridden.
        for a in args.get_all() {
            let arg_name = a.get_name();
            let arg_value = a.as_string()?;
            let warn = || err_post(eDiag_Warning, &STR!(arg_name, " cannot be overridden when using a search strategy"));
            // if it has a default value, ignore it if it's not different from the default, otherwise, issue a warning
            if let Some(default) = has_defaults.iter().find(|d| d.0.as_bytes() == arg_name).map(|d| d.1) {
                if default == arg_value {
                    continue;
                } else {
                    if arg_name == kTask.as_bytes() && arg_value == b"megablast" {
                        // No need to issue warning here, as it's OK to change this
                        continue;
                    }
                    warn();
                }
            }
            // if the argument cannot be overridden, issue a warning
            if !can_override.iter().any(|c| c.as_bytes() == arg_name) {
                warn();
            }
        }
        Ok(())
    }
}

/// `catch (const CBlastException& e) { NCBI_THROW(CInputException, eInvalidInput, e.GetMsg()); }`
fn s_validate(opts: &CBlastOptionsHandle) -> Result<(), CException> {
    match opts.validate() {
        Err(e) if e.is_a("CBlastException") => NCBI_THROW!(CInputException, eInvalidInput, e.get_msg().to_vec()),
        r => r.map(|_| ()),
    }
}

/// Base class for a generic BLAST command line binary: the functions
pub trait IBlastAppArgs {
    fn base(&self) -> &CBlastAppArgs;
    fn base_mut(&mut self) -> &mut CBlastAppArgs;

    /// Create the options handle based on the command line arguments
    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException>;

    /// Get the query batch size
    fn get_query_batch_size(&self) -> Result<i32, CException>;

    /// `dynamic_cast<CPsiBlastAppArgs*>`
    fn as_psi_blast(&mut self) -> Option<&mut super::psiblast_args::CPsiBlastAppArgs> {
        None
    }
    /// `dynamic_cast<CTblastnAppArgs*>`
    fn as_tblastn(&mut self) -> Option<&mut super::tblastn_args::CTblastnAppArgs> {
        None
    }

    /// Set the command line arguments
    fn set_command_line(&self) -> Result<CArgDescriptions, CException> {
        set_up_command_line_arguments(&self.base().m_Args)
    }

    /// Get the task for this object
    fn get_task(&self) -> &string {
        &self.base().m_Task
    }
    /// Set the task for this object
    fn set_task(&mut self, task: &str) {
        self.base_mut().m_Task = task.into();
    }

    /// Extract the command line arguments into a CBlastOptionsHandle object
    fn set_options(&mut self, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        // We're recovering from a saved strategy or combining CBlastOptions with command line options (in the case of
        // igblast), so we need to still extract certain options from the command line, include overriding query
        // and/or database
        if let Some(handle) = self.base().m_OptsHandle.clone() {
            let opts = handle.set_options();
            // opts->SetOptions() == opts->GetOptions()
            let mbidxargs_set = CMbIndexArgs::has_been_set(args);
            let dbargs_set = CBlastDatabaseArgs::has_been_set(args);
            for arg in &self.base().m_Args {
                let mut arg = arg.borrow_mut();
                match arg.get_class() {
                    EArgsClass::eMbIndexArgs if !mbidxargs_set => {}
                    EArgsClass::eBlastDatabaseArgs if !dbargs_set => {}
                    _ => arg.extract_algorithm_options(args, opts)?,
                }
            }
            self.base_mut().m_IsUngapped = !opts.get_gapped_mode();
            s_validate(&handle)?;
            return Ok(handle);
        }

        let mut locality = if args.is_set(kArgRemote) { EAPILocality::eRemote } else { EAPILocality::eLocal };

        // This is needed as a CRemoteBlast object and its options are instantiated to create the search strategy
        if self.get_export_search_strategy_stream(args)?.is_some() || self.get_formatting_args().borrow().archive_format_requested(args)? {
            locality = EAPILocality::eBoth;
        }

        let retval = self.x_create_options_handle(locality, args)?;
        let opts = retval.set_options();
        for arg in &self.base().m_Args {
            arg.borrow_mut().extract_algorithm_options(args, opts)?;
        }

        self.base_mut().m_IsUngapped = !opts.get_gapped_mode();
        s_validate(&retval)?;
        Ok(retval)
    }

    /// Combine the command line arguments into a CBlastOptions object recovered from saved search strategy
    fn set_options_for_saved_strategy(&mut self, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        let base = self.base();
        let Some(handle) = base.m_OptsHandle.clone() else {
            NCBI_THROW!(CInputException, eInvalidInput, "Empty Blast Options Handle");
        };
        let opts = handle.set_options();

        base.m_QueryOptsArgs.as_ref().expect("query options").borrow_mut().extract_algorithm_options(args, opts)?;
        base.m_StdCmdLineArgs.as_ref().expect("standard options").borrow_mut().extract_algorithm_options(args, opts)?;
        base.m_RemoteArgs.as_ref().expect("remote options").borrow_mut().extract_algorithm_options(args, opts)?;
        base.m_FormattingArgs.as_ref().expect("formatting options").borrow_mut().extract_algorithm_options(args, opts)?;
        base.m_MTArgs.as_ref().expect("thread options").borrow_mut().extract_algorithm_options(args, opts)?;
        if CBlastDatabaseArgs::has_been_set(args) {
            self.get_blast_database_args().borrow_mut().extract_algorithm_options(args, opts)?;
        }
        if CMbIndexArgs::has_been_set(args) {
            for arg in &base.m_Args {
                let mut arg = arg.borrow_mut();
                if arg.get_class() == EArgsClass::eMbIndexArgs {
                    arg.extract_algorithm_options(args, opts)?;
                }
            }
        }
        self.base_mut().m_IsUngapped = !opts.get_gapped_mode();
        self.base().x_issue_warnings_for_ignored_options(args)?;
        s_validate(&handle)?;
        Ok(handle)
    }

    /// This method is used to set the options when we are using a saved search strategy
    fn set_options_handle(&mut self, opts_hndl: Arc<CBlastOptionsHandle>) {
        self.base_mut().m_OptsHandle = Some(opts_hndl);
    }

    /// Get the BLAST database arguments
    fn get_blast_database_args(&self) -> TArgs<CBlastDatabaseArgs> {
        self.base().m_BlastDbArgs.clone().expect("database options")
    }
    /// Set the BLAST database arguments
    fn set_blast_database_args(&mut self, args: TArgs<CBlastDatabaseArgs>) {
        self.base_mut().m_BlastDbArgs = Some(args);
    }
    /// Get the options for the query sequence(s)
    fn get_query_options_args(&self) -> TArgs<CQueryOptionsArgs> {
        self.base().m_QueryOptsArgs.clone().expect("query options")
    }
    /// Get the formatting options
    fn get_formatting_args(&self) -> TArgs<CFormattingArgs> {
        self.base().m_FormattingArgs.clone().expect("formatting options")
    }
    /// Get the number of threads to spawn
    fn get_num_threads(&self) -> usize {
        self.base().m_MTArgs.as_ref().expect("thread options").borrow().get_num_threads()
    }
    fn get_mt_mode(&self) -> i32 {
        self.base().m_MTArgs.as_ref().expect("thread options").borrow().get_mt_mode()
    }

    /// Get the input stream
    fn get_input_stream(&mut self) -> CNcbiIstreamRef {
        match self.base().m_NodeInput.clone() {
            Some(s) => s,
            None => self.base().m_StdCmdLineArgs.as_ref().expect("standard options").borrow_mut().get_input_stream(),
        }
    }
    /// Get the output stream
    fn get_output_stream(&self) -> CNcbiOstream {
        self.base().m_StdCmdLineArgs.as_ref().expect("standard options").borrow().get_output_stream()
    }
    /// Set the input stream if read from a saved search strategy
    fn set_input_stream(&mut self, input_file: CTmpFile) -> Result<(), CException> {
        self.base().m_StdCmdLineArgs.as_ref().expect("standard options").borrow_mut().set_input_stream(input_file)
    }

    /// Get the input stream for the search strategy
    fn get_import_search_strategy_stream(&self, args: &CArgs) -> Result<Option<CNcbiIstreamRef>, CException> {
        self.base().m_SearchStrategyArgs.borrow().get_import_stream(args)
    }
    /// Get the output stream for the search strategy
    fn get_export_search_strategy_stream(&self, args: &CArgs) -> Result<Option<CNcbiOstream>, CException> {
        self.base().m_SearchStrategyArgs.borrow().get_export_stream(args)
    }

    /// Determine whether the search should be executed remotely or not
    fn execute_remotely(&self) -> bool {
        self.base().is_remote()
    }

    /// Retrieve the client ID for remote requests
    fn get_client_id(&self) -> &string {
        debug_assert!(!self.base().m_ClientId.is_empty());
        &self.base().m_ClientId
    }
}

/// Create a CArgDescriptions object and invoke SetArgumentDescriptions for each of the TBlastCmdLineArgs in its
/// argument list
pub fn set_up_command_line_arguments(args: &TBlastCmdLineArgs) -> Result<CArgDescriptions, CException> {
    let mut retval = CArgDescriptions::new();

    // Create the groups so that the ordering is established
    for group in [
        "Input query options",
        "General search options",
        "BLAST database options",
        "BLAST-2-Sequences options",
        "Formatting options",
        "Query filtering options",
        "Restrict search or results",
        "Discontiguous MegaBLAST options",
        "Statistical options",
        "Search strategy options",
        "Extension options",
        "",
    ] {
        retval.set_current_group(group);
    }

    for arg in args {
        arg.borrow().set_argument_descriptions(&mut retval)?;
    }
    Ok(retval)
}
