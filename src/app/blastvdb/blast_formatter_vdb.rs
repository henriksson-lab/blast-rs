//! app/blastvdb/blast_formatter_vdb: Stand-alone command line formatter for the archives of searches of SRA runs and WGS projects.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::remote_blast::{CRemoteBlast, ESearchStatus::*, flatten_bioseq_set};
use crate::algo::blast::api::sseqloc::*;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::vdb::vdb2blast_util::CVDBBlastUtil;
use crate::algo::blast::vdb::vdbalias::CVDBAliasUtil;
use crate::algo::blast::blastinput::blast_input_aux::has_raw_sequence_data;
use crate::algo::blast::blastinput::blast_scope_src::{CBlastScopeSource, SDataLoaderConfig};
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::format::blast_format::{CBlastFormat, SCommonArgs, kNoIteration};
use crate::app::blast::blast_app_util::*;
use super::blast_vdb_app_util::get_vdb_scope;
use super::blastn_vdb::s_fill_vdb_info;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main, get_arguments};
use crate::algo::blast::blastinput::blast_input::CInputException;
use ncbi_toolkit::corelib::ncbiargs::{EType::*, *};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::scoremat::*;
use ncbi_toolkit::objects::seq::CBioseq;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::seqset::CSeq_entry;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use std::io::Write;
use std::sync::Arc;
use std::time::Instant;

/// The application class
struct CBlastFormatterVdbApp {
    /// Our link to the search that was saved
    m_RmtBlast: Option<CRemoteBlast>,
    /// The source of CScope objects for queries
    m_QueryScopeSource: Option<CBlastScopeSource>,
    /// Tracks whether results come from an archive file.
    m_LoadFromArchive: bool,
    /// `x_QueryBioseqToSSeqLoc::first_time`
    m_FirstTime: bool,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
}

impl Drop for CBlastFormatterVdbApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

const EXIT_CODE__UNKNOWN_RID: i32 = 1;
const EXIT_CODE__SEARCH_PENDING: i32 = 2;
const EXIT_CODE__SEARCH_FAILED: i32 = 3;

/// `cerr << text`
fn s_cerr(text: &[u8]) {
    let _ = std::io::stderr().write_all(text);
}

impl CBlastFormatterVdbApp {
    fn new() -> Result<Self, CException> {
        let mut app = CBlastFormatterVdbApp {
            m_RmtBlast: None,
            m_QueryScopeSource: None,
            m_LoadFromArchive: false,
            m_FirstTime: true,
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: Instant::now(),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
            app.m_UsageReport.add_param(EUsageParams::eProgram, &b"blast_formatter_vdb".to_vec());
        }
        Ok(app)
    }

    fn rmt_blast(&mut self) -> Result<&mut CRemoteBlast, CException> {
        deref(self.m_RmtBlast.as_mut())
    }

    /// Package a scope and Seq-loc into a SSeqLoc from a Bioseq
    fn x_query_bioseq_to_sseq_loc(&mut self, bioseq: &CBioseq, scope: &CScope) -> Result<SSeqLoc, CException> {
        if !has_raw_sequence_data(bioseq) && self.m_FirstTime {
            deref(self.m_QueryScopeSource.as_ref())?.add_data_loaders(scope)?;
            self.m_FirstTime = false;
        } else {
            scope.add_bioseq(&Arc::new(bioseq.clone()), CObjectManager::kPriority_Default)?;
        }
        let seqloc = CSeq_loc::e_Whole(deref(bioseq.get_first_id())?.clone());
        Ok(SSeqLoc::new(Arc::new(seqloc), scope.clone()))
    }

    /// Build the query from a PSSM
    fn x_build_query_from_pssm(&mut self, pssm: &CPssmWithParameters) -> Result<CBlastSearchQuery, CException> {
        let runtime_error = |msg: &str| Err(CException::new(file!(), line!(), "runtime_error", 0, msg.into()));
        let Some(seq_entry) = &pssm.pssm.query else {
            return runtime_error("PSSM has no query");
        };
        let scope = CScope::new();
        let CSeq_entry::e_Seq(seq) = seq_entry else {
            return runtime_error("Cannot have multiple queries in a PSSM");
        };
        let ssl = self.x_query_bioseq_to_sseq_loc(seq, &scope)?;
        CBlastSearchQuery::new(ssl.seqloc, ssl.scope)
    }

    /// Extract the queries for a BLAST archive or RID
    fn x_extract_queries(&mut self, query_is_protein: bool) -> Result<Arc<CBlastQueryVector>, CException> {
        let b4_queries = deref(self.rmt_blast()?.get_queries()?)?.clone();
        let kNumQueries = b4_queries.get_num_queries();

        let mut retval = CBlastQueryVector::new();

        let mut dlconfig = SDataLoaderConfig::new(query_is_protein, SDataLoaderConfig::eDefault);
        dlconfig.optimize_for_whole_large_sequence_retrieval(false);
        self.m_QueryScopeSource = Some(CBlastScopeSource::new(&dlconfig)?);

        match &b4_queries {
            CBlast4_queries::e_Pssm(pssm) => retval.add_query(Arc::new(self.x_build_query_from_pssm(pssm)?)),
            CBlast4_queries::e_Seq_loc_list(list) => {
                let scope = deref(self.m_QueryScopeSource.as_ref())?.new_scope()?;
                for seqloc in list {
                    retval.add_query(Arc::new(CBlastSearchQuery::new(Arc::new(seqloc.clone()), scope.clone())?));
                }
            }
            CBlast4_queries::e_Bioseq_set(set) => {
                let mut bioseqs = Vec::new();
                flatten_bioseq_set(set, &mut bioseqs);
                let scope = CScope::new();
                for itr in &bioseqs {
                    let ssl = self.x_query_bioseq_to_sseq_loc(itr, &scope)?;
                    retval.add_query(Arc::new(CBlastSearchQuery::new(ssl.seqloc, ssl.scope)?));
                }
            }
            CBlast4_queries::e_not_set => {}
        }
        debug_assert!(kNumQueries == retval.size());
        Ok(Arc::new(retval))
    }

    /// Prints the BLAST formatted output
    fn print_formatted_output(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let retval = 0;
        let out = args.get(kArgOutput)?.as_output_file(0)?;
        let mut fmt_args = CFormattingArgs::new(false, eIsVDB_SAM);

        let opts_handle = self.rmt_blast()?.get_search_options()?;
        let opts = opts_handle.set_options();
        fmt_args.extract_algorithm_options(args, opts)?;

        let dbs = NStr::replace(&deref(self.rmt_blast()?.get_databases()?)?.name, b"WGS_VDB://", b"");
        let mut paths = vec![];
        CVDBAliasUtil::find_vdb_paths(&dbs, false, &mut paths, None, None, true, true, true)?;
        let dbAllNames = paths.join(&b' ');
        let mut scope = get_vdb_scope(&dbAllNames)?;

        let p = opts.get_program_type();
        if fmt_args.get_formatted_output_choice() == eSAM && p != eBlastTypeBlastn {
            NCBI_THROW!(CInputException, eInvalidInput, "SAM format is only applicable to blastn results");
        }
        let query_is_protein = unsafe { blast_query_is_protein(p) } != 0;
        let mut queries = self.x_extract_queries(query_is_protein)?;
        scope.add_scope(queries.get_scope(0), CObjectManager::kPriority_Default);

        // s_FillDBInfo
        let (seqs, length) = CVDBBlastUtil::get_vdb_stats(&dbAllNames, false)?;
        let db_info = [s_fill_vdb_info(&dbAllNames, length, seqs)];

        let common = SCommonArgs {
            options: opts,
            format_type: fmt_args.get_formatted_output_choice(),
            believe_query: args.get(kArgParseDeflines)?.as_boolean()?,
            outfile: &out,
            num_summary: fmt_args.get_num_descriptions() as i32,
            num_alignments: fmt_args.get_num_alignments() as i32,
            scope: &scope,
            show_gi: fmt_args.show_gis(),
            is_html: fmt_args.display_html_output(),
            is_remote_search: false,
            custom_output_format: fmt_args.get_custom_output_format_spec(),
            cmdline: &get_cmdline_args(get_arguments()),
        };
        let mut formatter = CBlastFormat::from_db_info(common, &db_info, true)?;
        formatter.set_line_length(fmt_args.get_line_length());
        if use_xinclude(&fmt_args, args.get(kArgOutput)?.as_string()?)? {
            formatter.set_base_file(args.get(kArgOutput)?.as_string()?.clone());
        }

        let mut results = self.rmt_blast()?.get_result_set()?;
        formatter.print_prolog()?;

        // The original compares with the name of the argument for the task, which is never "psiblast".
        if fmt_args.archive_format_requested(args)? {
            let query_factory = CObjMgr_QueryFactory::from_query_vector(queries.clone())?;
            formatter.write_archive(&query_factory, &opts_handle, &results, 0, &[])?;
        } else {
            let format = fmt_args.get_formatted_output_choice();
            loop {
                for result in results.iter() {
                    formatter.print_one_result_set(result, &queries, kNoIteration, &TSeqIds::new(), false)?;
                }
                // The entire archive file (multiple sets) is formatted in this loop for XML.
                // That does not work for other formats. Ugly but that's where it's at.
                if !self.m_LoadFromArchive || ![eXml, eXml2, eJson, eXml2_S, eJson_S].contains(&format) || !self.rmt_blast()?.load_from_archive()? {
                    break;
                }

                // Reset these for next set from archive
                results = self.rmt_blast()?.get_result_set()?;
                queries = self.x_extract_queries(query_is_protein)?;
                if format == eXml {
                    scope = queries.get_scope(0).clone();
                } else {
                    scope.add_scope(queries.get_scope(0), CObjectManager::kPriority_Default);
                }
            }
        }
        formatter.print_epilog(opts)?;
        Ok(retval)
    }

    fn x_run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;
        let archive = args.get(kArgArchive)?;
        if archive.has_value() {
            let mut istr = archive.as_input_file()?;
            match CRemoteBlast::from_archive(&mut istr) {
                Ok(rmt_blast) => self.m_RmtBlast = Some(rmt_blast),
                Err(e) if e.is_a("CBlastException") => {
                    if e.is("CBlastException", CBlastException::eInvalidArgument) {
                        return Err(e.rethrow(file!(), line!(), "CInputException", CInputException::eInvalidInput, "eInvalidInput", "Invalid input format for BLAST Archive.".into()));
                    }
                }
                Err(e) => return Err(e),
            }
            self.m_LoadFromArchive = true;
            let mut run = || -> Result<(), CException> {
                while self.rmt_blast()?.load_from_archive()? {
                    status = self.print_formatted_output(args)?;
                }
                Ok(())
            };
            return match run() {
                Err(e) if e.is_a("CSerialException") => {
                    Err(e.rethrow(file!(), line!(), "CInputException", CInputException::eInvalidInput, "eInvalidInput", "Invalid input format for BLAST Archive.".into()))
                }
                r => r.map(|()| status),
            };
        }
        let kRid = args.get(kArgRid)?.as_string()?;
        self.m_RmtBlast = Some(CRemoteBlast::from_rid(kRid)?);
        match self.rmt_blast()?.check_status()? {
            eStatus_Unknown => {
                s_cerr(&STR!("Unknown/invalid RID '", kRid, "'.\n"));
                status = EXIT_CODE__UNKNOWN_RID;
            }
            eStatus_Done => status = self.print_formatted_output(args)?,
            eStatus_Pending => {
                s_cerr(&STR!("RID '", kRid, "' is still pending.\n"));
                status = EXIT_CODE__SEARCH_PENDING;
            }
            eStatus_Failed => {
                s_cerr(&STR!("RID '", kRid, "' has failed\n"));
                s_cerr(&STR!(self.rmt_blast()?.get_errors(), "\n"));
                status = EXIT_CODE__SEARCH_FAILED;
            }
        }
        Ok(status)
    }

    fn x_add_cmd_options(&mut self, args: &CArgs) -> Result<(), CException> {
        if args.get(kArgRid)?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eRIDInput, args.get(kArgRid)?.as_string()?);
        } else if args.get(kArgArchive)?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eArchiveInput, &true);
        }
        if args.get("outfmt")?.has_value() {
            self.m_UsageReport.add_param(EUsageParams::eOutputFmt, args.get("outfmt")?.as_string()?);
        }
        Ok(())
    }
}

impl CNcbiApplication for CBlastFormatterVdbApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);

        let mut arg_desc = CArgDescriptions::new();

        // Specify USAGE context
        arg_desc.set_usage_context(app.get_program_basename(), STR!("Stand-alone BLAST formatter client, version ", blast_version_print()), 78);

        arg_desc.set_current_group("Input options");

        // add input file for seq-align here?
        arg_desc.add_optional_key(kArgRid, "BLAST_RID", "BLAST Request ID (RID)", eString)?;

        // add input file for seq-align here?
        arg_desc.add_optional_key(kArgArchive, "ArchiveFile", "File containing BLAST Archive format in ASN.1 (i.e.: output format 11)", eInputFile)?;
        arg_desc.set_dependency(kArgRid, EDependency::eExcludes, kArgArchive);

        let fmt_args = CFormattingArgs::new(false, eIsVDB_SAM);
        fmt_args.set_argument_descriptions(&mut arg_desc)?;

        arg_desc.set_current_group("Output configuration options");
        arg_desc.add_default_key(kArgOutput, "output_file", "Output file name", eOutputFile, "-")?;

        arg_desc.set_current_group("Miscellaneous options");
        arg_desc.add_flag(kArgParseDeflines, "Should the query and subject defline(s) be parsed?", true)?;
        arg_desc.set_current_group("");

        CDebugArgs.set_argument_descriptions(&mut arg_desc)?;

        app.setup_arg_descriptions(arg_desc)
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = 0;
        match self.x_run(args) {
            Ok(s) => status = s,
            Err(e) => catch_all(&e, &mut status),
        }
        self.x_add_cmd_options(args)?;
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastFormatterVdbApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
