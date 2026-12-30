//! app/blastdb/makeprofiledb: creates databases of position-specific scoring matrices for rpsblast, cobalt and deltablast.
//!
//! Two parts of the original write past an empty list, for matrices stored by row or with fewer than 28 rows when a database for
//! deltablast is made. `CModifiedFreqs` gives what comes out of that with the library that NCBI's programs for macOS use.
//! Data with the wrong number of frequencies, for which the original reads after the end of a list, gives an error.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::serial::CUnassignedMember;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::psi_pssm_input::CPsiBlastInputFreqRatios;
use crate::algo::blast::api::psiblast_aux_priv::CScorematPssmConverter;
use crate::algo::blast::api::pssm_engine::CPssmEngine;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_input::CInputException;
use crate::algo::blast::blastinput::blast_input_aux::CArgAllowValuesGreaterThanOrEqual;
use crate::algo::blast::blastinput::cmdline_flags::{kArgDbTitle, kArgGapExtend, kArgGapOpen, kArgMatrixName, kArgWordScoreThreshold};
use crate::algo::blast::core::blast_aalookup::*;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_filter::{blast_seq_loc_free, blast_seq_loc_new};
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_rps::{BlastRPSLookupFileHeader, FREQ_RATIO_SCALE, RPS_MAGIC_NUM_28};
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MAX, blast_get_protein_gap_existence_extend_params};
use crate::algo::blast::core::blast_program::{eBlastTypeBlastp, eBlastTypePsiBlast};
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::INT2_MIN;
use crate::app::blast::blast_app_util::{BLAST_DATABASE_ERROR, BLAST_INPUT_ERROR, BLAST_UNKNOWN_ERROR};
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiargs::{EDependency::*, EType::*};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CFile, CTmpFile, ERemoveMode};
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbistre::{CNcbiIstreamRef, CNcbiOfstream, CNcbiOstream, ncbi_getline_eol};
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::align_format::align_format_util::snprintf_double;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{self, delete_blast_db};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::build_db::CBuildDatabase;
use ncbi_toolkit::objtools::blast::seqdb_writer::taxid_set::{CTaxIdSet, kTaxIdNotSet};
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb::*;
use ncbi_toolkit::objtools::blast::seqdb_writer::writedb_files::CWriteDB_File;
use ncbi_toolkit::serial::objistrasn::CObjectIStreamAsn;
use ncbi_toolkit::serial::objistrasnb::{CObjectIStreamAsnBinary, eFNP_Default};
use ncbi_toolkit::{NCBI_THROW, STR};
use std::ffi::{CString, OsStr};
use std::os::unix::ffi::OsStrExt;
use std::ptr::null_mut;
use std::sync::Arc;

// Input args specify to makeprofiledb
const kInPssmList: &str = "in";
const kOutDbName: &str = "out";
const kOutDbType: &str = "dbtype";
const kPssmScaleFactor: &str = "scale";
const kOutIndexFile: &str = "index";
const kObsrThreshold: &str = "obsr_threshold";
const kExcludeInvalid: &str = "exclude_invalid";
const kBinaryScoremat: &str = "binary";
const kUseCmdlineThreshold: &str = "force";
const kMaxSmpFilesPerVol: &str = "max_smp_vol";
const kLogFile: &str = "logfile";

// Supported Output Database Types
const kOutDbRps: &str = "rps";
const kOutDbCobalt: &str = "cobalt";
const kOutDbDelta: &str = "delta";

// Supported Matrices
const kMatrixBLOSUM62: &str = "BLOSUM62";
const kMatrixBLOSUM80: &str = "BLOSUM80";
const kMatrixBLOSUM50: &str = "BLOSUM50";
const kMatrixBLOSUM45: &str = "BLOSUM45";
const kMatrixBLOSUM90: &str = "BLOSUM90";
const kMatrixPAM250: &str = "PAM250";
const kMatrixPAM30: &str = "PAM30";
const kMatrixPAM70: &str = "PAM70";

// Default values for command arguments
const kDefaultMatrix: &str = kMatrixBLOSUM62;
const kDefaultOutDbType: &str = kOutDbRps;
const kDefaultOutIndexFile: &str = "true";
const kDefaultExcludeInvalid: &str = "true";
const kDefaultWordScoreThreshold: f64 = 9.82;
const kDefaultPssmScaleFactor: f64 = 100.00;
const kDefaultObsrThreshold: f64 = 6.0;
const kDefaultMaxSmpFilesPerVol: i32 = 2500;

// Fix point scale factor for delta blast
const kFixedPointScaleFactor: u32 = 1000;
const kEpsylon: f64 = 0.0001;

const RPS_NUM_LOOKUP_CELLS: i32 = 32768;
const RPS_DATABASE_VERSION: i32 = RPS_MAGIC_NUM_28;

const kSingleVol: i32 = -1;

const kNumRes: usize = BLASTAA_SIZE as usize;

fn s_exists(filename: &string) -> Result<(), CException> {
    if !CFile::new(filename).exists() {
        NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " does not exists"));
    }
    Ok(())
}

/// The scores of one sequence, by position and residue
#[derive(Default)]
struct CMakeDbPosMatrix {
    m_rows: Vec<[i32; kNumRes]>,
    m_posMatrix: Vec<*mut i32>,
}

impl CMakeDbPosMatrix {
    fn create(&mut self, size: i32) {
        self.delete();
        self.m_rows = vec![[0; kNumRes]; size as usize];
        self.m_posMatrix = self.m_rows.iter_mut().map(|row| row.as_mut_ptr()).collect();
    }

    fn delete(&mut self) {
        self.m_posMatrix.clear();
        self.m_rows.clear();
    }

    fn get(&mut self) -> *mut *mut i32 {
        if self.m_posMatrix.is_empty() { null_mut() } else { self.m_posMatrix.as_mut_ptr() }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum op_mode {
    op_rps,
    op_cobalt,
    op_delta,
    op_invalid,
}
use op_mode::*;

/// Structures used while a database (or one volume of it) is made
struct CRPS_DbInfo {
    db_name: string,
    num_seqs: i32,
    lookup_file: CNcbiOfstream,
    pssm_file: CNcbiOfstream,
    aux_file: CNcbiOfstream,
    blocks_file: CNcbiOfstream,
    freq_file: CNcbiOfstream,

    pos_matrix: CMakeDbPosMatrix,
    gap_open: i32,
    gap_extend: i32,
    scale_factor: i32,
    curr_seq_offset: i32,
    query_options: *mut QuerySetUpOptions,
    lookup_options: *mut LookupTableOptions,
    lookup: *mut BlastAaLookupTable,

    matrix: string,
    output_db: Option<CWriteDB>,
}

impl CRPS_DbInfo {
    fn new() -> Self {
        CRPS_DbInfo {
            db_name: string::new(),
            num_seqs: 0,
            lookup_file: CNcbiOfstream::default(),
            pssm_file: CNcbiOfstream::default(),
            aux_file: CNcbiOfstream::default(),
            blocks_file: CNcbiOfstream::default(),
            freq_file: CNcbiOfstream::default(),
            pos_matrix: CMakeDbPosMatrix::default(),
            gap_open: 0,
            gap_extend: 0,
            scale_factor: 0,
            curr_seq_offset: 0,
            query_options: null_mut(),
            lookup_options: null_mut(),
            lookup: null_mut(),
            matrix: string::new(),
            output_db: None,
        }
    }
}

impl Drop for CRPS_DbInfo {
    fn drop(&mut self) {
        unsafe {
            if !self.query_options.is_null() {
                blast_query_set_up_options_free(self.query_options);
            }
            if !self.lookup.is_null() {
                blast_aa_lookup_table_destruct(self.lookup);
            }
            if !self.lookup_options.is_null() {
                lookup_table_options_free(self.lookup_options);
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum CheckInputScoremat_RV {
    /// Pssm data available, may or may not have freq ratios
    sm_valid_has_pssm,
    /// Has freq ratios only, no pssm
    sm_valid_freq_only,
    /// Invalid
    sm_invalid,
}
use CheckInputScoremat_RV::*;

/// The list `modify_freqs`. The original copies to the beginning of an empty list, which overwrites its size: `size` is then the last
/// value's bits, while the list remains empty.
#[derive(Default)]
struct CModifiedFreqs {
    list: Vec<f64>,
    size: u64,
}

impl CModifiedFreqs {
    fn copy_to_begin(&mut self, from: &[f64]) {
        if let Some(last) = from.last() {
            self.size = last.to_bits();
        }
    }

    /// Insert zeros at the end.
    fn insert(&mut self, n: usize) {
        self.list.resize(self.list.len() + n, 0.0);
        self.size = self.size.wrapping_add(n as u64);
    }

    /// `modify_freqs.size() ? modify_freqs : orig_freqs`: the values, and their number
    fn select<'a>(&'a self, orig_freqs: &'a [f64]) -> (&'a [f64], u64) {
        if self.size != 0 { (&self.list, self.size) } else { (orig_freqs, orig_freqs.len() as u64) }
    }
}

struct CMakeProfileDBApp {
    m_LogFile: Option<CNcbiOstream>,
    m_InPssmList: Option<CNcbiIstreamRef>,
    m_Title: string,
    m_WordDefaultScoreThreshold: f64,
    m_OutDbName: string,
    m_OutDbType: string,
    m_CreateIndexFile: bool,
    m_GapOpenPenalty: i32,
    m_GapExtPenalty: i32,
    m_PssmScaleFactor: f64,
    m_Matrix: string,
    m_op_mode: op_mode,
    m_binary_scoremat: bool,
    m_MaxSmpFilesPerVol: i32,
    m_NumOfVols: i32,

    m_DbVer: EBlastDbVersion,
    m_Taxids: CTaxIdSet,
    m_UserTaxIds: bool,
    m_Done: bool,

    // For Delta Blast
    m_ObsrvThreshold: f64,
    m_ExcludeInvalid: bool,

    m_UseModelThreshold: bool,
    m_VolNames: Vec<string>,

    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CMakeProfileDBApp {
    fn drop(&mut self) {
        let remove = |name: &string, ext: &str| CFile::new(&STR!(name, ext)).remove();
        // NOTE: Need to remove those files if the database wasn't finished
        if !self.m_Done {
            for name in &self.m_VolNames {
                remove(name, ".rps");
                remove(name, ".loo");
                remove(name, ".aux");
                remove(name, ".freq");

                if op_cobalt == self.m_op_mode {
                    remove(name, ".blocks");
                }

                if op_delta == self.m_op_mode {
                    remove(name, ".wcounts");
                    remove(name, ".obsr");
                }
            }
            if self.m_VolNames.len() > 1 {
                remove(&self.m_OutDbName, ".pal");
            }
        } else {
            for name in &self.m_VolNames {
                remove(name, ".pog");
            }
        }
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

fn s_delete_makeprofile_db(name: &string) -> bool {
    let mut is_removed = false;
    const mp_ext: [&str; 7] = [".rps", ".loo", ".aux", ".freq", ".blocks", ".wcounts", ".obsr"];
    for mp in mp_ext {
        let fname = STR!(name, mp);
        if CFile::new(&fname).remove() {
            log_post(eDiag_Info, &STR!("Deleted ", fname));
        } else {
            let mut index = 0u32;
            let vfname = |index: u32| STR!(name, ".", (index / 10).to_string(), (index % 10).to_string(), mp);
            while CFile::new(&vfname(index)).remove() {
                index += 1;
            }
        }
    }

    if delete_blast_db(name, seqdb::ESeqType::eProtein) {
        is_removed = true;
    }

    is_removed
}

fn s_has_defline(bio: &CBioseq) -> bool {
    bio.descr.is_some()
}

fn s_generate_blast_defline(bio: &CBioseq) -> CBlast_def_line_set {
    let defline = CBlast_def_line { seqid: bio.id.clone(), ..Default::default() };
    CBlast_def_line_set(vec![defline])
}

fn s_write_int4_list(ostr: &mut CNcbiOfstream, l: &[i32]) {
    for it in l {
        ostr.write(&it.to_ne_bytes());
    }
}

fn s_write_uint4_list(ostr: &mut CNcbiOfstream, l: &[u32]) {
    for it in l {
        ostr.write(&it.to_ne_bytes());
    }
}

/// The bytes of a structure
unsafe fn s_bytes<T>(p: *const T, n: usize) -> Vec<u8> {
    unsafe { std::slice::from_raw_parts(p.cast::<u8>(), n * size_of::<T>()).to_vec() }
}

impl CMakeProfileDBApp {
    fn new() -> Result<Self, CException> {
        let mut app = CMakeProfileDBApp {
            m_LogFile: None,
            m_InPssmList: None,
            m_Title: string::new(),
            m_WordDefaultScoreThreshold: 0.0,
            m_OutDbName: string::new(),
            m_OutDbType: string::new(),
            m_CreateIndexFile: false,
            m_GapOpenPenalty: 0,
            m_GapExtPenalty: 0,
            m_PssmScaleFactor: 0.0,
            m_Matrix: string::new(),
            m_op_mode: op_invalid,
            m_binary_scoremat: false,
            m_MaxSmpFilesPerVol: 0,
            m_NumOfVols: 0,
            m_DbVer: eBDB_Version5,
            m_Taxids: CTaxIdSet::new(kTaxIdNotSet),
            m_UserTaxIds: false,
            m_Done: false,
            m_ObsrvThreshold: 0.0,
            m_ExcludeInvalid: false,
            m_UseModelThreshold: true,
            m_VolNames: Vec::new(),
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, "makeprofiledb");
        }
        Ok(app)
    }

    fn x_setup_arg_descriptions(&self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Application to create databases for rpsblast, cobalt and deltablast, version ", blast_version_print()), 78);

        let dflt = STR!("Default = input file name provided to -", kInPssmList, " argument");

        arg_desc.set_current_group("Input options");
        arg_desc.add_key(kInPssmList, "in_pssm_list", "Input file that contains a list of smp files (delimited by space, tab or newline)", eInputFile, 0)?;
        arg_desc.add_flag(kBinaryScoremat, "Scoremats are in binary format", true)?;
        arg_desc.set_current_group("Configuration options");
        arg_desc.add_optional_key(kArgDbTitle, "database_title", STR!("Title for database\n", dflt), eString)?;
        arg_desc.add_default_key(kArgWordScoreThreshold, "word_score_threshold", "Minimum word score to add a word to the lookup table", eDouble, NStr::double_to_string(kDefaultWordScoreThreshold))?;
        arg_desc.add_flag(kUseCmdlineThreshold, "Use cmdline threshold", true)?;
        arg_desc.set_current_group("Output options");
        arg_desc.add_optional_key(kOutDbName, "database_name", STR!("Name of database to be created\n", dflt), eString)?;
        arg_desc.add_default_key("blastdb_version", "version", "Version of BLAST database to be created", eInteger, eBDB_Version5.to_string())?;
        arg_desc.set_constraint("blastdb_version", CArgAllow_Integers::new(eBDB_Version4 as i32, eBDB_Version5 as i32))?;
        arg_desc.add_default_key(kMaxSmpFilesPerVol, "max_smp_files_per_vol", "Maximum number of SMP files per DB volume", eInteger, kDefaultMaxSmpFilesPerVol.to_string())?;
        arg_desc.add_default_key(kOutDbType, "output_db_type", "Output database type: cobalt, delta, rps", eString, kDefaultOutDbType)?;
        arg_desc.set_constraint(kOutDbType, CArgAllow_Strings::new(&[kOutDbRps, kOutDbCobalt, kOutDbDelta]))?;
        arg_desc.add_default_key(kOutIndexFile, "create_index_files", "Create Index Files", eBoolean, kDefaultOutIndexFile)?;
        arg_desc.set_current_group("Used only if scoremat files do not contain PSSM scores, ignored otherwise.");
        arg_desc.add_optional_key(kArgGapOpen, "gap_open_penalty", "Cost to open a gap", eInteger)?;
        arg_desc.add_optional_key(kArgGapExtend, "gap_extend_penalty", "Cost to extend a gap, ", eInteger)?;
        arg_desc.add_default_key(kPssmScaleFactor, "pssm_scale_factor", "Pssm Scale factor ", eDouble, NStr::double_to_string(kDefaultPssmScaleFactor))?;
        arg_desc.add_default_key(kArgMatrixName, "matrix_name", "Scoring matrix name", eString, kDefaultMatrix)?;
        arg_desc.set_constraint(kArgMatrixName, CArgAllow_Strings::new(&[kMatrixBLOSUM62, kMatrixBLOSUM80, kMatrixBLOSUM50, kMatrixBLOSUM45, kMatrixBLOSUM90, kMatrixPAM250, kMatrixPAM30, kMatrixPAM70]))?;
        arg_desc.set_current_group("Delta Blast Options");
        arg_desc.add_default_key(kObsrThreshold, "observations_threshold", "Exclude domains with with maximum number of independent observations below this threshold", eDouble, NStr::double_to_string(kDefaultObsrThreshold))?;
        arg_desc.add_default_key(kExcludeInvalid, "exclude_invalid", "Exclude domains that do not pass validation test", eBoolean, kDefaultExcludeInvalid)?;
        arg_desc.set_current_group("Taxonomy options");
        arg_desc.add_optional_key("taxid", "TaxID", "Taxonomy ID to assign to all sequences", eInteger)?;
        arg_desc.set_constraint("taxid", CArgAllowValuesGreaterThanOrEqual::new(0))?;
        arg_desc.set_dependency("taxid", eExcludes, "taxid_map");
        arg_desc.add_optional_key("taxid_map", "TaxIDMapFile", "Text file mapping sequence IDs to taxonomy IDs.\nFormat:<SequenceId> <TaxonomyId><newline>", eInputFile)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn x_init_program_parameters(&mut self, args: &CArgs) -> Result<(), CException> {
        // log_file
        self.m_LogFile = Some(if args.is_set(kLogFile) { args.get(kLogFile)?.as_output_file(0)? } else { CNcbiOstream::cout().clone() });

        // smp file list
        if args.is_set(kInPssmList) {
            self.m_InPssmList = Some(args.get(kInPssmList)?.as_input_file()?);
        } else {
            NCBI_THROW!(CInputException, eInvalidInput, "Please provide an input file with list of smp files");
        }

        // Binary Scoremat
        self.m_binary_scoremat = args.is_set(kBinaryScoremat);

        // title
        self.m_Title = args.get(if args.is_set(kArgDbTitle) { kArgDbTitle } else { kInPssmList })?.as_string()?.clone();

        // threshold
        self.m_WordDefaultScoreThreshold = args.get(kArgWordScoreThreshold)?.as_double()?;

        // Out
        self.m_OutDbName = args.get(if args.is_set(kOutDbName) { kOutDbName } else { kInPssmList })?.as_string()?.clone();

        // Number of SMP files per db vol
        self.m_MaxSmpFilesPerVol = args.get(kMaxSmpFilesPerVol)?.as_integer()?;

        // out_db_type
        self.m_OutDbType = args.get(kOutDbType)?.as_string()?.clone();
        if kOutDbRps.as_bytes() == self.m_OutDbType {
            self.m_op_mode = op_rps;
        } else if kOutDbCobalt.as_bytes() == self.m_OutDbType {
            self.m_op_mode = op_cobalt;
        } else if kOutDbDelta.as_bytes() == self.m_OutDbType {
            self.m_op_mode = op_delta;
        } else {
            NCBI_THROW!(CInputException, eInvalidInput, "Invalid Output database type");
        }

        self.m_CreateIndexFile = args.get(kOutIndexFile)?.as_boolean()?;

        let mut default_gap_open = 0;
        let mut default_gap_extend = 0;
        // matrix
        self.m_Matrix = args.get(kArgMatrixName)?.as_string()?.clone();
        unsafe { blast_get_protein_gap_existence_extend_params(s_c_string(&self.m_Matrix).as_ptr(), &mut default_gap_open, &mut default_gap_extend) };

        // gapopen
        self.m_GapOpenPenalty = if args.is_set(kArgGapOpen) { args.get(kArgGapOpen)?.as_integer()? } else { default_gap_open };

        // gapextend
        self.m_GapExtPenalty = if args.is_set(kArgGapExtend) { args.get(kArgGapExtend)?.as_integer()? } else { default_gap_extend };

        // pssm scale factor
        self.m_PssmScaleFactor = args.get(kPssmScaleFactor)?.as_double()?;

        // matrix
        self.m_Matrix = args.get(kArgMatrixName)?.as_string()?.clone();

        // Delta Blast Parameters
        self.m_ObsrvThreshold = args.get(kObsrThreshold)?.as_double()?;
        self.m_ExcludeInvalid = args.get(kExcludeInvalid)?.as_boolean()?;

        if args.is_set(kUseCmdlineThreshold) {
            self.m_UseModelThreshold = false;
        }

        self.m_DbVer = if args.get("blastdb_version")?.as_integer()? == eBDB_Version4 as i32 { eBDB_Version4 } else { eBDB_Version5 };

        if args.is_set("taxid") {
            debug_assert!(!args.is_set("taxid_map"));
            self.m_Taxids = CTaxIdSet::new(args.get("taxid")?.as_integer()?);
            self.m_UserTaxIds = true;
        } else if args.is_set("taxid_map") {
            debug_assert!(!args.is_set("taxid"));
            self.m_Taxids.set_mapping_from_file(&mut *args.get("taxid_map")?.as_input_file()?)?;
            self.m_UserTaxIds = true;
        }
        Ok(())
    }

    fn x_get_smpfilenames(&mut self) -> Result<Vec<string>, CException> {
        let mut filenames = Vec::new();

        let list = self.m_InPssmList.as_mut().expect("set by Init");
        while !list.eof() {
            let mut line = string::new();
            let mut tmp = Vec::new();
            ncbi_getline_eol(list, &mut line);
            list.check_failure()?;
            NStr::split(&line, b" \t\r", &mut tmp, NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate)?;

            filenames.append(&mut tmp);
        }

        if filenames.is_empty() {
            NCBI_THROW!(CInputException, eInvalidInput, "Input file contains no smp filnames");
        }

        Ok(filenames)
    }

    /// `in_stream >> MSerial_AsnBinary >> pssm_w_parameters`, or `MSerial_AsnText`
    fn x_read_scoremat(&self, filename: &string) -> Result<CPssmWithParameters, CException> {
        let data = std::fs::read(OsStr::from_bytes(filename)).unwrap_or_default();
        if self.m_binary_scoremat { CObjectIStreamAsnBinary::new(&data, eFNP_Default).read() } else { CObjectIStreamAsn::new(&data, eFNP_Default).read() }
    }

    /// The members that the original tests and the specification requires are always there.
    fn x_check_input_scoremat(&self, pssm_w_parameters: &CPssmWithParameters, filename: &string) -> Result<CheckInputScoremat_RV, CException> {
        let mut sm = sm_invalid;

        let pssm = &pssm_w_parameters.pssm;
        if pssm.query.is_none() || 0 == pssm.get_query_length() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no bioseq data"));
        }

        if pssm.get_query_length() as i32 != pssm.num_columns {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " 's num of columns does not match size of sequence"));
        }

        let num_rows = pssm.num_rows;
        if num_rows <= 0 || num_rows > BLASTAA_SIZE {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " has invalid alphabet size"));
        }

        if pssm.intermediate_data.is_none() {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no frequency ratios.\nPlease use a recent version of psiblast to regenerate PSSM files\n"));
        }

        if op_cobalt == self.m_op_mode && pssm_w_parameters.params.as_ref().is_none_or(|p| p.constraints.is_none()) {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no core block to build cobalt database"));
        }

        if pssm.final_data.is_some() {
            sm = sm_valid_has_pssm;
        } else if pssm.intermediate_data.is_some() {
            sm = sm_valid_freq_only;
        }

        if sm_invalid == sm {
            NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no pssm or residue frequencies"));
        }

        Ok(sm)
    }

    fn x_init_output_db(&self, rps_db_info: &mut CRPS_DbInfo) -> Result<(), CException> {
        let index_type = if self.m_CreateIndexFile { CWriteDB::eDefault } else { CWriteDB::eNoIndex };

        let mut output_db = CWriteDB::new(&rps_db_info.db_name, ESeqType::eProtein, &self.m_Title, index_type, self.m_CreateIndexFile, false, false, self.m_DbVer, false, fNone as u64, false)?;
        output_db.set_max_file_size(4000000000);
        rps_db_info.output_db = Some(output_db);
        Ok(())
    }

    fn x_init_rpsdb_info(&self, rps_db_info: &mut CRPS_DbInfo, vol: i32, num_files: i32) -> Result<(), CException> {
        rps_db_info.num_seqs = num_files;
        if vol == kSingleVol {
            rps_db_info.db_name = self.m_OutDbName.clone();
        } else if vol >= 0 {
            rps_db_info.db_name = CWriteDB_File::make_short_name(&self.m_OutDbName, vol);
        } else {
            NCBI_THROW!(CBlastException, eCoreBlastError, "Invalid vol number");
        }

        rps_db_info.pssm_file.open(&STR!(rps_db_info.db_name, ".rps"));
        if !rps_db_info.pssm_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .rps file ");
        }

        rps_db_info.lookup_file.open(&STR!(rps_db_info.db_name, ".loo"));
        if !rps_db_info.lookup_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .loo file");
        }

        rps_db_info.aux_file.open(&STR!(rps_db_info.db_name, ".aux"));
        if !rps_db_info.aux_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .aux file");
        }

        rps_db_info.freq_file.open(&STR!(rps_db_info.db_name, ".freq"));
        if !rps_db_info.freq_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .freq file");
        }

        // Write the header of the files: the magic number and the number of profiles
        let version = RPS_DATABASE_VERSION;
        rps_db_info.pssm_file.write(&version.to_ne_bytes());
        rps_db_info.freq_file.write(&version.to_ne_bytes());

        rps_db_info.pssm_file.write(&num_files.to_ne_bytes());
        rps_db_info.freq_file.write(&num_files.to_ne_bytes());

        // Fill in space for the sequence offsets. The PSSM data gets written after this list of integers. Also write the
        // number of sequences to the PSSM file
        for i in 0..=num_files {
            rps_db_info.pssm_file.write(&i.to_ne_bytes());
            rps_db_info.freq_file.write(&i.to_ne_bytes());
        }

        if op_cobalt == self.m_op_mode {
            rps_db_info.blocks_file.open(&STR!(rps_db_info.db_name, ".blocks"));
            if !rps_db_info.blocks_file.good() {
                NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .blocks file");
            }
        }

        rps_db_info.curr_seq_offset = 0;
        rps_db_info.gap_extend = self.m_GapExtPenalty;
        rps_db_info.gap_open = self.m_GapOpenPenalty;
        rps_db_info.matrix = self.m_Matrix.clone();
        rps_db_info.scale_factor = self.m_PssmScaleFactor.ceil() as i32;
        Ok(())
    }

    /// Update these parameters if they are in the pssm
    fn x_update_rpsdb_info(&self, rps_db_info: &mut CRPS_DbInfo, pssm_p: &CPssmWithParameters) {
        if let Some(rps_db_params) = pssm_p.params.as_ref().and_then(|params| params.rpsdbparams.as_ref()) {
            if let Some(gap_extend) = rps_db_params.gap_extend {
                rps_db_info.gap_extend = gap_extend;
            }

            if let Some(gap_open) = rps_db_params.gap_open {
                rps_db_info.gap_open = gap_open;
            }

            rps_db_info.matrix = rps_db_params.matrix_name.clone();
        }
    }

    fn x_fill_in_rpsdb_parameters(&self, rps_db_info: &CRPS_DbInfo, pssm_p: &mut CPssmWithParameters) -> Result<(), CException> {
        let params = pssm_p.params.get_or_insert_default();
        let has_params = params.rpsdbparams.is_some();
        let rps_params = params.rpsdbparams.get_or_insert_default();

        match rps_params.gap_extend {
            None => rps_params.gap_extend = Some(rps_db_info.gap_extend),
            Some(gap_extend) if gap_extend != rps_db_info.gap_extend => NCBI_THROW!(CBlastException, eCoreBlastError, "Gap extend penalties do not match"),
            _ => {}
        }

        match rps_params.gap_open {
            None => rps_params.gap_open = Some(rps_db_info.gap_open),
            Some(gap_open) if gap_open != rps_db_info.gap_open => NCBI_THROW!(CBlastException, eCoreBlastError, "Gap open penalties do not match"),
            _ => {}
        }

        if !has_params {
            rps_params.matrix_name = rps_db_info.matrix.clone();
        } else if rps_params.matrix_name != rps_db_info.matrix {
            NCBI_THROW!(CBlastException, eCoreBlastError, "Score matrix does not match");
        }
        Ok(())
    }

    /// Compute the scores of a matrix that has only frequency ratios
    fn x_rpsupdate_statistics(&self, rps_db_info: &CRPS_DbInfo, seq: &mut CPssmWithParameters, seq_size: i32) -> Result<(), CException> {
        // Create a PssmEngine from frequency ratios
        let matrix_name = CUnassignedMember::get(&CUnassignedMember::get(&seq.params, "CPssmWithParameters::GetParams()", "NCBI-ScoreMat::PssmWithParameters.params")?.rpsdbparams, "CPssmParameters::GetRpsdbparams()", "NCBI-ScoreMat::PssmParameters.rpsdbparams")?.matrix_name.clone();
        let query = seq.pssm.get_query_sequence_data()?;

        if query.len() as i32 != seq_size {
            NCBI_THROW!(CBlastException, eCoreBlastError, "Query sequence lengths mismatch");
        }

        let freq_list = CScorematPssmConverter::get_freq_ratios(seq)?;
        let mut pssm_freq_ratio =
            CPsiBlastInputFreqRatios::new(&query, freq_list, Some(&s_c_string(&matrix_name)), rps_db_info.gap_open, rps_db_info.gap_extend, rps_db_info.scale_factor as f64);

        let out_par = CPssmEngine::from_freq_ratios(&mut pssm_freq_ratio)?.run()?;

        let i = seq.pssm.final_data.get_or_insert_default();
        let o = CUnassignedMember::get(&out_par.pssm.final_data, "CPssm::GetFinalData()", "NCBI-ScoreMat::Pssm.finalData")?;
        i.scores = o.scores.clone();
        i.lambda = o.lambda;
        i.kappa = o.kappa;
        i.h = o.h;
        i.scaling_factor = Some(rps_db_info.scale_factor);
        Ok(())
    }

    fn x_rpsadd_first_sequence(&self, rps_db_info: &mut CRPS_DbInfo, pssm_w_parameters: &mut CPssmWithParameters, freq_only: bool) -> Result<(), CException> {
        self.x_update_rpsdb_info(rps_db_info, pssm_w_parameters);
        self.x_fill_in_rpsdb_parameters(rps_db_info, pssm_w_parameters)?;
        let mut word_score_threshold = self.m_WordDefaultScoreThreshold;

        // scale_factor, wordScoreThreshold
        if !freq_only {
            let final_data = CUnassignedMember::get(&pssm_w_parameters.pssm.final_data, "CPssm::GetFinalData()", "NCBI-ScoreMat::Pssm.finalData")?;
            rps_db_info.scale_factor = final_data.scaling_factor.unwrap_or(1);

            if self.m_UseModelThreshold && let Some(threshold) = final_data.word_score_threshold {
                word_score_threshold = threshold;
            }
        } else {
            let seq_size = pssm_w_parameters.pssm.get_query_length() as i32;
            self.x_rpsupdate_statistics(rps_db_info, pssm_w_parameters, seq_size)?;
        }

        unsafe {
            // Init lookup
            let threshold = rps_db_info.scale_factor as f64 * word_score_threshold;
            if lookup_table_options_new(eBlastTypeBlastp, &mut rps_db_info.lookup_options) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Cannot create lookup options");
            }

            if blast_fill_lookup_table_options(rps_db_info.lookup_options, eBlastTypePsiBlast, 0, threshold, BLAST_WORDSIZE_PROT) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Cannot set lookup table options");
            }

            if blast_aa_lookup_table_new(rps_db_info.lookup_options, &mut rps_db_info.lookup) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Cannot allocate lookup table");
            }

            (*rps_db_info.lookup).use_pssm = 1;

            if blast_query_set_up_options_new(&mut rps_db_info.query_options) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Generic query setup failed");
            }

            // no filtering, no strand option
            if blast_fill_query_set_up_options(rps_db_info.query_options, eBlastTypeBlastp, std::ptr::null(), 0) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Cannot fill query options");
            }
        }

        // Write aux file
        rps_db_info.aux_file.write(&STR!(rps_db_info.matrix, "\n"));
        rps_db_info.aux_file.write(&STR!(rps_db_info.gap_open.to_string(), "\n"));
        rps_db_info.aux_file.write(&STR!(rps_db_info.gap_extend.to_string(), "\n"));
        rps_db_info.aux_file.write(&STR!(snprintf_double(c"%e", 0.0), "\n"));
        rps_db_info.aux_file.write(&STR!(snprintf_double(c"%e", 0.0), "\n"));
        rps_db_info.aux_file.write(b"0\n");
        rps_db_info.aux_file.write(b"0\n");
        rps_db_info.aux_file.write(&STR!(snprintf_double(c"%f", rps_db_info.scale_factor as f64), "\n"));
        Ok(())
    }

    /// Write the core blocks of a sequence
    fn x_update_cobalt(&self, rps_db_info: &mut CRPS_DbInfo, pssm_p: &CPssmWithParameters) -> Result<(), CException> {
        let pssm = &pssm_p.pssm;
        let block_list = &CUnassignedMember::get(&CUnassignedMember::get(&pssm_p.params, "CPssmWithParameters::GetParams()", "NCBI-ScoreMat::PssmWithParameters.params")?.constraints, "CPssmParameters::GetConstraints()", "NCBI-ScoreMat::PssmParameters.constraints")?.blocks;
        let mut count = 0;

        for block in block_list {
            let mut seq_id_str = STR!("id", count.to_string());
            if let Some(CSeq_entry::e_Seq(seq)) = &pssm.query
                && let Some(descr_list) = &seq.descr
                && let Some(CSeqdesc::e_Title(title)) = descr_list.0.first()
            {
                let (accession, _, found) = NStr::split_in_two(title, b",");
                if found {
                    seq_id_str = accession.to_vec();
                }
            }
            rps_db_info.blocks_file.write(&STR!(seq_id_str, "\t"));
            rps_db_info.blocks_file.write(&STR!(count.to_string(), "\t"));
            rps_db_info.blocks_file.write(&STR!(block.start.to_string(), "\t"));
            rps_db_info.blocks_file.write(&STR!(block.stop.to_string(), "\n"));

            count += 1;
        }
        Ok(())
    }

    /// Update the .freq file: append the new score frequencies to the existing list
    fn x_update_freq_ratios(&self, rps_db_info: &mut CRPS_DbInfo, pssm_p: &CPssmWithParameters, seq_index: i32, seq_size: i32) -> Result<(), CException> {
        let pssm = &pssm_p.pssm;
        let mut row = [0i32; kNumRes];
        let alphabet_size = pssm.num_rows as usize;
        let freq_ratios = &CUnassignedMember::get(&pssm.intermediate_data, "CPssm::GetIntermediateData()", "NCBI-ScoreMat::Pssm.intermediateData")?.freq_ratios;
        let mut itr_fr = freq_ratios.iter();

        rps_db_info.freq_file.seekp_end();
        if !pssm.get_by_row() {
            for _ in 0..seq_size {
                let mut j = 0;
                while j < alphabet_size {
                    let Some(fr) = itr_fr.next() else { break };
                    row[j] = unsafe { blast_nint(*fr * FREQ_RATIO_SCALE as f64) } as i32;
                    j += 1;
                }
                row[j..].fill(0);
                rps_db_info.freq_file.write(&s_row_bytes(&row));
            }
        } else {
            // The original takes `(*matrix)(i, j)` although residues are the rows of this matrix. So it writes other values than
            // for the same matrix by column, and reads after the end if there are more than 28 columns; zeros are used here for that.
            let matrix = CScorematPssmConverter::get_freq_ratios(pssm_p)?;

            for i in 0..seq_size as usize {
                for (j, r) in row.iter_mut().enumerate() {
                    let value = matrix.get_data().get(i * matrix.get_cols() + j).copied().unwrap_or(0.0);
                    *r = unsafe { blast_nint(value * FREQ_RATIO_SCALE as f64) } as i32;
                }
                rps_db_info.freq_file.write(&s_row_bytes(&row));
            }
        }

        row.fill(0);
        rps_db_info.freq_file.write(&s_row_bytes(&row));

        rps_db_info.freq_file.seekp(8 + seq_index as u64 * size_of::<i32>() as u64);
        rps_db_info.freq_file.write(&rps_db_info.curr_seq_offset.to_ne_bytes());
        Ok(())
    }

    /// Incrementally update the BLAST lookup table with words derived from the current sequence
    fn x_rpsupdate_lookup(&self, rps_db_info: &mut CRPS_DbInfo, seq_size: i32) -> Result<(), CException> {
        unsafe {
            let mut lookup_segment = null_mut();

            // Tell the blast engine to index the entire input sequence. Since only the PSSM matters for lookup table creation,
            // the process does not require actually extracting the sequence data
            blast_seq_loc_new(&mut lookup_segment, 0, seq_size - 1);

            let pos_matrix = rps_db_info.pos_matrix.get();
            if pos_matrix.is_null() {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Empty pos matrix");
            }

            blast_aa_lookup_index_query(rps_db_info.lookup, pos_matrix, null_mut(), lookup_segment, rps_db_info.curr_seq_offset);
            blast_seq_loc_free(lookup_segment);
        }
        Ok(())
    }

    /// Perform sanity checks on the scores, and write them
    fn x_rpsupdate_pssm(&self, rps_db_info: &mut CRPS_DbInfo, pssm: &CPssm, seq_index: i32, seq_size: i32) -> Result<(), CException> {
        let mut score_list_itr = CUnassignedMember::get(&pssm.final_data, "CPssm::GetFinalData()", "NCBI-ScoreMat::Pssm.finalData")?.scores.iter();
        let alphabet_size = pssm.num_rows as usize;
        let seq_size = seq_size as usize;

        rps_db_info.pos_matrix.create(seq_size as i32 + 1);
        let pos_matrix = &mut rps_db_info.pos_matrix.m_rows;

        let mut i = 0;
        let mut j = 0;
        if !pssm.get_by_row() {
            while i < seq_size {
                j = 0;
                while j < alphabet_size {
                    let Some(score) = score_list_itr.next() else { break };
                    pos_matrix[i][j] = *score;
                    j += 1;
                }
                if j < alphabet_size {
                    break;
                }

                while j < kNumRes {
                    pos_matrix[i][j] = INT2_MIN;
                    j += 1;
                }
                i += 1;
            }
        } else {
            while j < alphabet_size {
                i = 0;
                while i < seq_size {
                    let Some(score) = score_list_itr.next() else { break };
                    pos_matrix[i][j] = *score;
                    i += 1;
                }
                if i < seq_size {
                    break;
                }
                j += 1;
            }
            if j == alphabet_size {
                while j < kNumRes {
                    i = 0;
                    while i < seq_size {
                        pos_matrix[i][j] = INT2_MIN;
                        i += 1;
                    }
                    j += 1;
                }
            }
        }

        if i < seq_size || j < alphabet_size {
            NCBI_THROW!(CBlastException, eCoreBlastError, "PSSM was truncated early");
        }

        if score_list_itr.next().is_some() {
            NCBI_THROW!(CBlastException, eCoreBlastError, "PSSM too large for this sequence");
        }

        // manually fill in the extra (last) column of the PSSM. Note that the value to use should more appropriately be
        // BLAST_SCORE_MIN, but we instead follow the convention used in copymat. This is to assure that databases created by
        // this tool and by makemat/copymat are byte-for-byte identical
        pos_matrix[seq_size].fill(-BLAST_SCORE_MAX);

        // Dump the score matrix, column by column
        rps_db_info.pssm_file.seekp_end();
        for row in pos_matrix.iter() {
            rps_db_info.pssm_file.write(&s_row_bytes(row));
        }
        rps_db_info.pssm_file.seekp(8 + seq_index as u64 * size_of::<i32>() as u64);
        rps_db_info.pssm_file.write(&rps_db_info.curr_seq_offset.to_ne_bytes());
        Ok(())
    }

    /// Once all sequences have been processed, perform final setup on the BLAST lookup table and finish up the RPS files
    fn x_rps_db_close(&self, rps_db_info: &mut CRPS_DbInfo) -> Result<(), CException> {
        // Write the last context offset to the PSSM file. This is the total number of columns in the PSSM file
        let end = 8 + rps_db_info.num_seqs as u64 * size_of::<i32>() as u64;
        rps_db_info.pssm_file.seekp(end);
        rps_db_info.pssm_file.write(&rps_db_info.curr_seq_offset.to_ne_bytes());

        rps_db_info.freq_file.seekp(end);
        rps_db_info.freq_file.write(&rps_db_info.curr_seq_offset.to_ne_bytes());

        if rps_db_info.lookup.is_null() {
            NCBI_THROW!(CBlastException, eCoreBlastError, "Empty database");
        }

        unsafe {
            // Pack the lookup table into its compressed form
            if blast_aa_lookup_finalize(rps_db_info.lookup, eBackbone) != 0 {
                NCBI_THROW!(CBlastException, eCoreBlastError, "Failed to compress lookup table");
            } else {
                // Change the lookup table format to match that of the legacy BLAST lookup table
                let lut = rps_db_info.lookup;
                let overflow = (*lut).overflow.cast::<i32>();
                let mut header: BlastRPSLookupFileHeader = std::mem::zeroed();
                header.magic_number = RPS_DATABASE_VERSION;

                // for each lookup table cell
                let mut cursor = 0i32;
                for index in 0..(*lut).backbone_size {
                    let cell = (*lut).thick_backbone.cast::<AaLookupBackboneCell>().offset(index as isize);
                    if (*cell).num_used == 0 {
                        continue;
                    }

                    // The cell contains hits

                    if (*cell).num_used <= RPS_HITS_PER_CELL {
                        // if 3 hits or less, just update each hit offset to point to the end of the word rather than the beginning
                        for i in 0..(*cell).num_used as usize {
                            (*cell).payload.entries[i] += BLAST_WORDSIZE_PROT - 1;
                        }
                    } else {
                        // if more than 3 hits, pack the first hit into the backbone, and its remaining hits (their offsets updated)
                        // into the overflow array, closing the gap that the first leaves
                        let old_cursor = (*cell).payload.overflow_cursor;
                        (*cell).payload.entries[0] = *overflow.offset(old_cursor as isize) + BLAST_WORDSIZE_PROT - 1;
                        (*cell).payload.entries[1] = cursor.wrapping_mul(size_of::<i32>() as i32);
                        for i in 1..(*cell).num_used {
                            *overflow.offset(cursor as isize) = *overflow.offset((old_cursor + i) as isize) + BLAST_WORDSIZE_PROT - 1;
                            cursor += 1;
                        }
                    }
                }

                // The only fields in the RPS file header that are used by BLAST are the magic number and these offsets
                header.start_of_backbone = size_of::<BlastRPSLookupFileHeader>() as i32;
                header.end_of_overflow = header
                    .start_of_backbone
                    .wrapping_add((RPS_NUM_LOOKUP_CELLS + 1) * size_of::<RPSBackboneCell>() as i32)
                    .wrapping_add(cursor.wrapping_mul(size_of::<i32>() as i32));

                // write the lookup file header
                rps_db_info.lookup_file.write(&s_bytes(&header, 1));

                // write the thick backbone
                rps_db_info.lookup_file.write(&s_bytes((*lut).thick_backbone.cast::<RPSBackboneCell>(), (*lut).backbone_size as usize));

                // write extra backbone cells
                for _ in (*lut).backbone_size..RPS_NUM_LOOKUP_CELLS + 1 {
                    rps_db_info.lookup_file.write(&[0; size_of::<RPSBackboneCell>()]);
                }

                // write the new overflow array
                if cursor > 0 {
                    rps_db_info.lookup_file.write(&s_bytes(overflow, cursor as usize));
                }
            }

            // Free data, close files
            rps_db_info.lookup = blast_aa_lookup_table_destruct(rps_db_info.lookup);
            rps_db_info.query_options = blast_query_set_up_options_free(rps_db_info.query_options);
        }
        rps_db_info.lookup_file.flush();
        rps_db_info.lookup_file.close();
        rps_db_info.pssm_file.flush();
        rps_db_info.pssm_file.close();
        rps_db_info.aux_file.flush();
        rps_db_info.aux_file.close();
        rps_db_info.freq_file.flush();
        rps_db_info.freq_file.close();
        if op_cobalt == self.m_op_mode {
            rps_db_info.blocks_file.flush();
            rps_db_info.blocks_file.close();
        }
        Ok(())
    }

    fn x_run(&mut self) -> Result<i32, CException> {
        CBuildDatabase::create_directories(&self.m_OutDbName)?;
        if s_delete_makeprofile_db(&self.m_OutDbName) {
            self.x_log(b"Deleted existing BLAST database with identical name.\n");
        }

        let smp_filenames = if op_delta == self.m_op_mode { self.x_create_delta_list()? } else { self.x_get_smpfilenames()? };
        let num_smps = smp_filenames.len() as i32;
        // Without a check for zero in the original; the processor gives zero for these quotients.
        self.m_NumOfVols = num_smps.checked_div(self.m_MaxSmpFilesPerVol).unwrap_or(0).wrapping_add(1);
        let num_seqs = num_smps.checked_div(self.m_NumOfVols).unwrap_or(0);
        let mut residue_seqs = num_smps.checked_rem(self.m_NumOfVols).unwrap_or(num_smps);
        if self.m_NumOfVols == 1 {
            self.x_make_vol(-1, &smp_filenames)?;
            self.m_Done = true;
            return Ok(0);
        } else {
            let mut b = 0;
            let mut r = b + num_seqs as usize;
            for i in 0..self.m_NumOfVols {
                self.x_make_vol(i, &smp_filenames[b..r])?;
                b = r;
                r = b + num_seqs as usize;
                if residue_seqs > 0 {
                    r += 1;
                    residue_seqs -= 1;
                }
            }
            debug_assert!(self.m_NumOfVols <= 0 || b == smp_filenames.len());
        }

        if self.m_NumOfVols as usize == self.m_VolNames.len() {
            self.x_create_alias_file()?;
            self.m_Done = true;
        }

        Ok(0)
    }

    /// `*m_LogFile << msg`
    fn x_log(&mut self, msg: &[u8]) {
        self.m_LogFile.as_mut().expect("set by Init").write(msg);
    }

    fn x_make_vol(&mut self, vol: i32, smps: &[string]) -> Result<(), CException> {
        let mut rps_db_info = CRPS_DbInfo::new();
        self.x_init_rpsdb_info(&mut rps_db_info, vol, smps.len() as i32)?;
        self.m_VolNames.push(rps_db_info.db_name.clone());
        self.x_init_output_db(&mut rps_db_info)?;

        for seq_index in 0..rps_db_info.num_seqs {
            let filename = &smps[seq_index as usize];
            s_exists(filename)?;

            // Read PSSM
            let mut pssm_w_parameters = self.x_read_scoremat(filename)?;

            let sm = self.x_check_input_scoremat(&pssm_w_parameters, filename)?;

            // Should have error out already....
            if sm_invalid == sm {
                NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains invalid scoremat"));
            }

            let seq_size = pssm_w_parameters.pssm.get_query_length() as i32;
            let Some(CSeq_entry::e_Seq(bioseq)) = &pssm_w_parameters.pssm.query else { unreachable!("a sequence with a length") };
            let bioseq: Arc<CBioseq> = Arc::new(CBioseq::clone(bioseq));

            // Create an RPS database: add the sequence to the BLAST database
            let mut deflines = if s_has_defline(&bioseq) { CWriteDB::extract_bioseq_deflines(&bioseq, true, false, false)? } else { s_generate_blast_defline(&bioseq) };

            // If the user did not provide taxids, get them from the sequence
            if !self.m_UserTaxIds && let Some(descr) = &bioseq.descr {
                for it in &descr.0 {
                    if let CSeqdesc::e_Org(org) = it {
                        let taxid = org.get_tax_id();
                        debug_assert!(bioseq.get_first_id().is_some());
                        if let Some(seqid) = bioseq.get_first_id() {
                            self.m_Taxids.add_tax_id(seqid, taxid)?;
                        }
                        break;
                    }
                }
            }
            self.m_Taxids.fix_tax_id(&mut deflines);

            let output_db = rps_db_info.output_db.as_mut().expect("made above");
            output_db.add_sequence(&bioseq)?;
            output_db.set_deflines(deflines);

            // Complete RpsDbInfo init with the first sequence
            if rps_db_info.lookup.is_null() {
                self.x_rpsadd_first_sequence(&mut rps_db_info, &mut pssm_w_parameters, sm == sm_valid_freq_only)?;
            } else {
                self.x_fill_in_rpsdb_parameters(&rps_db_info, &mut pssm_w_parameters)?;
                if sm_valid_freq_only == sm {
                    self.x_rpsupdate_statistics(&rps_db_info, &mut pssm_w_parameters, seq_size)?;
                }

                let final_data = CUnassignedMember::get(&pssm_w_parameters.pssm.final_data, "CPssm::GetFinalData()", "NCBI-ScoreMat::Pssm.finalData")?;
                // Make sure all scaling factors are the same
                if let Some(scaling_factor) = final_data.scaling_factor {
                    if scaling_factor != rps_db_info.scale_factor {
                        NCBI_THROW!(CBlastException, eCoreBlastError, "Scaling factors do not match");
                    }
                } else {
                    // If scaling factor not specified, the default is 1
                    if 1 != rps_db_info.scale_factor {
                        NCBI_THROW!(CBlastException, eCoreBlastError, "Scaling factors do not match");
                    }
                }

                let threshold = match final_data.word_score_threshold {
                    Some(threshold) if self.m_UseModelThreshold => threshold,
                    _ => self.m_WordDefaultScoreThreshold,
                };
                unsafe { (*rps_db_info.lookup).threshold = (rps_db_info.scale_factor as f64 * threshold) as i32 };
            }

            self.x_rpsupdate_pssm(&mut rps_db_info, &pssm_w_parameters.pssm, seq_index, seq_size)?;
            self.x_rpsupdate_lookup(&mut rps_db_info, seq_size)?;
            self.x_update_freq_ratios(&mut rps_db_info, &pssm_w_parameters, seq_index, seq_size)?;

            rps_db_info.aux_file.write(&STR!(seq_size.to_string(), "\n"));
            rps_db_info.aux_file.write(&STR!(snprintf_double(c"%e", CUnassignedMember::get(&pssm_w_parameters.pssm.final_data, "CPssm::GetFinalData()", "NCBI-ScoreMat::Pssm.finalData")?.kappa), "\n"));

            rps_db_info.curr_seq_offset += seq_size + 1;
            rps_db_info.pos_matrix.delete();

            if op_cobalt == self.m_op_mode {
                self.x_update_cobalt(&mut rps_db_info, &pssm_w_parameters)?;
            }
        }

        if op_delta == self.m_op_mode {
            self.x_update_delta(&rps_db_info, smps)?;
        }

        rps_db_info.output_db.as_mut().expect("made above").close()?;
        self.x_rps_db_close(&mut rps_db_info)
    }

    /// The files to use for a DELTA-BLAST database
    fn x_create_delta_list(&mut self) -> Result<Vec<string>, CException> {
        let smp_filenames = self.x_get_smpfilenames()?;
        let mut delta_list = Vec::new();

        for filename in smp_filenames {
            s_exists(&filename)?;

            // Read PSSM
            let pssm_w_parameters = self.x_read_scoremat(&filename)?;

            let sm = self.x_check_input_scoremat(&pssm_w_parameters, &filename)?;

            // Should have error out already....
            if sm_invalid == sm {
                NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains invalid scoremat"));
            }

            let pssm = &pssm_w_parameters.pssm;
            let seq_size = pssm.get_query_length() as i32;

            let data = pssm.intermediate_data.as_ref();
            if data.is_none_or(|d| d.weighted_res_freqs_per_pos.is_none()) {
                NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no weighted residue frequencies for building delta database"));
            }

            if data.is_none_or(|d| d.num_indept_obsr.is_none()) {
                NCBI_THROW!(CInputException, eInvalidInput, STR!(filename, " contains no observations information for building delta database"));
            }

            if self.x_check_delta(pssm, seq_size, &filename)? {
                delta_list.push(filename);
            }
        }
        Ok(delta_list)
    }

    /// The part that `x_UpdateDelta` and `x_CheckDelta` of the original have in common: the frequencies by column of the
    /// matrix, with a value for each residue
    fn x_modify_freqs(&self, pssm: &CPssm, orig_freqs: &[f64], seq_size: i32) -> Result<CModifiedFreqs, CException> {
        let alphabet_size = pssm.num_rows as usize;
        let seq_size = seq_size as usize;

        let mut modify_freqs = CModifiedFreqs::default();

        if pssm.get_by_row() {
            // Need to flip the freq matrix
            if orig_freqs.len() != alphabet_size * seq_size {
                NCBI_THROW!(CException, eInvalid, "Number of frequencies does not match the size of the matrix");
            }
            let mut tmp = vec![0.0; orig_freqs.len()];
            let mut f_itr = orig_freqs.iter();

            for i in 0..alphabet_size {
                for j in 0..seq_size {
                    tmp[i + j * alphabet_size] = *f_itr.next().unwrap();
                }
            }
            modify_freqs.copy_to_begin(&tmp);
        }

        if alphabet_size < kNumRes {
            // Pad with zeros
            if 0 == modify_freqs.size {
                modify_freqs.copy_to_begin(orig_freqs);
            }

            // the list is empty, so each time this is its end
            for _ in 0..seq_size {
                modify_freqs.insert(kNumRes - alphabet_size);
            }
        }
        Ok(modify_freqs)
    }

    fn x_update_delta(&self, rps_db_info: &CRPS_DbInfo, smp_filenames: &[string]) -> Result<(), CException> {
        let tmp_obsr_file = CTmpFile::new(ERemoveMode::eRemove)?;
        let tmp_freq_file = CTmpFile::new(ERemoveMode::eRemove)?;
        let mut tmp_obsr_buff = CNcbiOfstream::new(tmp_obsr_file.get_file_name());
        let mut tmp_freq_buff = CNcbiOfstream::new(tmp_freq_file.get_file_name());

        let mut freq_offsets = Vec::new();
        let mut obsr_offsets = Vec::new();
        let mut curr_freq_offset = 0i32;
        let mut curr_obsr_offset = 0i32;

        for filename in smp_filenames {
            // Read PSSM
            let pssm_w_parameters = self.x_read_scoremat(filename)?;

            let pssm = &pssm_w_parameters.pssm;
            let seq_size = pssm.get_query_length() as i32;
            // get weighted residue frequencies
            let data = CUnassignedMember::get(&pssm.intermediate_data, "CPssm::GetIntermediateData()", "NCBI-ScoreMat::Pssm.intermediateData")?;
            let orig_freqs = CUnassignedMember::get(&data.weighted_res_freqs_per_pos, "CPssmIntermediateData::GetWeightedResFreqsPerPos()", "NCBI-ScoreMat::PssmIntermediateData.weightedResFreqsPerPos")?;
            // get number of observations
            let obsr = CUnassignedMember::get(&data.num_indept_obsr, "CPssmIntermediateData::GetNumIndeptObsr()", "NCBI-ScoreMat::PssmIntermediateData.numIndeptObsr")?;

            let modify_freqs = self.x_modify_freqs(pssm, orig_freqs, seq_size)?;
            let (freqs, _) = modify_freqs.select(orig_freqs);

            // save offset for this record
            obsr_offsets.push(curr_obsr_offset);

            let mut obsr_buff = Vec::new();
            // write effective observations in compressed form as a list of pairs: value, number of occurences
            let mut num_obsr_columns = 0u32;
            let mut obsr_it = 0;
            if obsr.is_empty() {
                NCBI_THROW!(CException, eInvalid, STR!("No observations in ", filename));
            }
            loop {
                let current = obsr[obsr_it];
                let mut num = 1u32;
                num_obsr_columns += 1;
                obsr_it += 1;
                while obsr_it < obsr.len() && (obsr[obsr_it] - current).abs() < 1e-4 {
                    obsr_it += 1;
                    num += 1;
                    num_obsr_columns += 1;
                }

                // +1 because pssm engine returns alpha (in psi-blast papers) which is number of independent observations - 1
                obsr_buff.push(((current + 1.0) * kFixedPointScaleFactor as f64) as u32);
                obsr_buff.push(num);

                if obsr_it == obsr.len() {
                    break;
                }
            }

            let mut num_weighted_counts = 0u32;

            // save offset for this frequencies record
            freq_offsets.push(curr_freq_offset / BLASTAA_SIZE);

            let mut freq_buff = Vec::new();
            // save weighted residue frequencies
            for it in freqs {
                freq_buff.push((*it * kFixedPointScaleFactor as f64) as u32);
                num_weighted_counts += 1;
            }

            if num_obsr_columns != num_weighted_counts / BLASTAA_SIZE as u32 {
                NCBI_THROW!(CException, eInvalid, STR!("Number of frequencies and observations columns do not match in ", filename));
            }

            // additional column of zeros is added for compatibility with rps database
            freq_buff.resize(freq_buff.len() + kNumRes, 0);

            curr_freq_offset += freq_buff.len() as i32;
            curr_obsr_offset += obsr_buff.len() as i32;

            s_write_uint4_list(&mut tmp_freq_buff, &freq_buff);
            s_write_uint4_list(&mut tmp_obsr_buff, &obsr_buff);
        }

        tmp_obsr_buff.flush();
        tmp_freq_buff.flush();

        self.x_wrap_up_delta(rps_db_info, &tmp_obsr_file, &tmp_freq_file, &mut freq_offsets, &mut obsr_offsets, curr_freq_offset, curr_obsr_offset)
    }

    /// Check that frequencies sum to 1 and there are enough observations. `num_freqs` is the size of the list of frequencies,
    /// see `CModifiedFreqs`.
    fn x_validate_cd(&self, freqs: &[f64], num_freqs: u64, observ: &[f64], alphabet_size: u32) -> Result<bool, CException> {
        if num_freqs / alphabet_size as u64 != observ.len() as u64 {
            NCBI_THROW!(CException, eInvalid, "Number of frequency and observations columns do not match");
        }

        for it in freqs.chunks(alphabet_size as usize) {
            if it.len() < alphabet_size as usize {
                NCBI_THROW!(CException, eInvalid, "Number of frequencies is not a multiple of the size of the alphabet");
            }
            let mut sum = 0.0;
            for f in it {
                sum += *f;
            }

            if (sum - 1.0).abs() > kEpsylon {
                return Ok(false);
            }
        }

        for it in observ {
            if *it < 1.0 {
                return Ok(false);
            }
        }

        Ok(true)
    }

    fn x_check_delta(&mut self, pssm: &CPssm, seq_size: i32, filename: &string) -> Result<bool, CException> {
        // get weighted residue frequencies
        let data = CUnassignedMember::get(&pssm.intermediate_data, "CPssm::GetIntermediateData()", "NCBI-ScoreMat::Pssm.intermediateData")?;
        let orig_freqs = CUnassignedMember::get(&data.weighted_res_freqs_per_pos, "CPssmIntermediateData::GetWeightedResFreqsPerPos()", "NCBI-ScoreMat::PssmIntermediateData.weightedResFreqsPerPos")?;
        // get number of observations
        let obsr = CUnassignedMember::get(&data.num_indept_obsr, "CPssmIntermediateData::GetNumIndeptObsr()", "NCBI-ScoreMat::PssmIntermediateData.numIndeptObsr")?;

        let modify_freqs = self.x_modify_freqs(pssm, orig_freqs, seq_size)?;
        let (freqs, num_freqs) = modify_freqs.select(orig_freqs);

        // `max_element` of an empty list gives its end, where the size is
        let max_obsr = obsr.iter().copied().reduce(|a, b| if a < b { b } else { a }).unwrap_or(0.0) + 1.0;
        if max_obsr < self.m_ObsrvThreshold {
            self.x_log(&STR!(filename, " was excluded: due to too few independent observations\n"));
            return Ok(false);
        }

        if !self.x_validate_cd(freqs, num_freqs, obsr, BLASTAA_SIZE as u32)? && self.m_ExcludeInvalid {
            self.x_log(&STR!(filename, " was excluded: it conatins an invalid CD \n"));
            return Ok(false);
        }

        Ok(true)
    }

    #[allow(clippy::too_many_arguments)]
    fn x_wrap_up_delta(
        &self,
        rps_db_info: &CRPS_DbInfo,
        tmp_obsr_file: &CTmpFile,
        tmp_freq_file: &CTmpFile,
        freq_offsets: &mut Vec<i32>,
        obsr_offsets: &mut Vec<i32>,
        curr_freq_offset: i32,
        curr_obsr_offset: i32,
    ) -> Result<(), CException> {
        // Note: the last offset is the end of the data
        freq_offsets.push(curr_freq_offset / BLASTAA_SIZE);
        obsr_offsets.push(curr_obsr_offset);

        let mut wcounts_file = CNcbiOfstream::new(&STR!(rps_db_info.db_name, ".wcounts"));
        if !wcounts_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .wcounts file");
        }

        let mut obsr_file = CNcbiOfstream::new(&STR!(rps_db_info.db_name, ".obsr"));
        if !obsr_file.good() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Failed to open output .obsr file");
        }

        let read = |f: &CTmpFile| std::fs::read(OsStr::from_bytes(f.get_file_name())).unwrap_or_default();

        // write RPS BLAST database magic number
        let magic_number = RPS_MAGIC_NUM_28;
        wcounts_file.write(&magic_number.to_ne_bytes());
        obsr_file.write(&magic_number.to_ne_bytes());

        // write number of recrods
        let num_wcounts_records = freq_offsets.len() as i32 - 1;
        let num_obsr_records = obsr_offsets.len() as i32 - 1;
        wcounts_file.write(&num_wcounts_records.to_ne_bytes());
        obsr_file.write(&num_obsr_records.to_ne_bytes());

        s_write_int4_list(&mut wcounts_file, freq_offsets);
        wcounts_file.flush();
        wcounts_file.write(&read(tmp_freq_file));
        wcounts_file.flush();
        wcounts_file.close();

        s_write_int4_list(&mut obsr_file, obsr_offsets);
        obsr_file.flush();
        obsr_file.write(&read(tmp_obsr_file));
        obsr_file.flush();
        obsr_file.close();
        Ok(())
    }

    fn x_create_alias_file(&self) -> Result<(), CException> {
        let v: Vec<string> = self.m_VolNames.iter().map(|name| name[name.iter().rposition(|&c| c == b'/').map_or(0, |p| p + 1)..].to_vec()).collect();
        write_db_create_alias_file(&self.m_OutDbName, &v, ESeqType::eProtein, &string::new(), &self.m_Title, EAliasFileFilterType::eNoAliasFilterType)
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        if args.is_set("dbtype") {
            self.m_UsageReport.add_param(EUsageParams::eDBType, args.get("dbtype")?.as_string()?);
        }
        if args.is_set("taxid") || args.is_set("taxid_map") {
            self.m_UsageReport.add_param(EUsageParams::eTaxIdList, &true);
        }
        Ok(())
    }
}

fn s_c_string(s: &string) -> CString {
    CString::new(&s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]).unwrap()
}

fn s_row_bytes(row: &[i32; kNumRes]) -> Vec<u8> {
    row.iter().flat_map(|v| v.to_ne_bytes()).collect()
}

impl CNcbiApplication for CMakeProfileDBApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        self.x_setup_arg_descriptions(app)?;
        self.x_init_program_parameters(app.get_args().expect("read above"))
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;
        if let Err(e) = self.x_run() {
            if e.is_std() {
                err_post(eDiag_Error, b"Error: Unknown exception");
                status = BLAST_UNKNOWN_ERROR;
            } else {
                let (prefix, code) = match e.catch_class(&["CInputException", "CSeqDBException", "CBlastException"]) {
                    "CInputException" => ("INPUT ERROR: ", BLAST_INPUT_ERROR),
                    "CSeqDBException" => ("ERROR: ", BLAST_DATABASE_ERROR),
                    "CBlastException" => ("ERROR: ", BLAST_INPUT_ERROR),
                    _ => ("ERROR: ", BLAST_UNKNOWN_ERROR),
                };
                err_post(eDiag_Error, &STR!(prefix, e.get_msg()));
                status = code;
            }
        }

        self.x_add_cmd_options(args)?;
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit: this removes files
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CMakeProfileDBApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
