//! app/blastvdb/tblastn_vdb: TBLASTN command line application for SRA runs and WGS projects.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use super::blast_vdb_app_util::*;
use super::blastn_vdb::{s_catch, s_fill_vdb_info, s_get_full_vdb_paths, s_set_environment};
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, CBlastSearchQuery};
use crate::algo::blast::api::version::version_info_print;
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::{CBlastInput, CBlastInputSourceConfig, CInputException};
use crate::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::format::blast_format::{CBlastFormat, SCommonArgs, kNoIteration};
use crate::algo::blast::vdb::tblastn_vdb_args::CTblastnVdbAppArgs;
use crate::algo::blast::vdb::blastn_vdb_args::{kArgIncludeFilteredReads, kArgSRASearchMode};
use crate::algo::blast::vdb::vdb2blast_util::CVDBBlastUtil;
use crate::algo::blast::vdb::vdbblast_local::{CLocalVDBBlast, SLocalVDBStruct};
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main, get_arguments};
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgs};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbitime::{CStopWatch, EStart};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objects::*;
use std::sync::Arc;

struct CVDBTblastnApp {
    m_dbAllNames: string,
    m_localVDBStruct: SLocalVDBStruct,
    /// This application's command line args
    m_CmdLineArgs: Option<CTblastnVdbAppArgs>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: CStopWatch,
}

impl Drop for CVDBTblastnApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed());
    }
}

impl CVDBTblastnApp {
    fn new() -> Result<Self, CException> {
        let mut app = CVDBTblastnApp {
            m_dbAllNames: string::new(),
            m_localVDBStruct: SLocalVDBStruct::default(),
            m_CmdLineArgs: None,
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: CStopWatch::new(EStart::eStart),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
        }
        Ok(app)
    }

    /// The try block of `Run`
    fn x_run(&mut self, args: &Arc<CArgs>) -> Result<(), CException> {
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"tblastn_vdb");

        /*** Process the command line arguments ***/
        let opts_hndl = if recover_search_strategy(args, cmd_line_args)? {
            cmd_line_args.set_options_for_saved_strategy(args)?
        } else {
            if !args.is_set(kArgDb) {
                NCBI_THROW!(CInputException, eInvalidInput, "Must specify at least one SRA/WGS database");
            }
            cmd_line_args.set_options(args)?
        };
        let opt = opts_hndl.set_options();

        /*** Get the query sequence(s) ***/
        let query_opts = cmd_line_args.get_query_options_args();
        let query_opts = query_opts.borrow();
        let pssm = cmd_line_args.get_input_pssm();

        /*** Initialize the databases ***/
        self.m_dbAllNames = s_get_full_vdb_paths(&cmd_line_args.get_blast_database_args().borrow().get_database_name())?;
        let scope = get_vdb_scope(&self.m_dbAllNames)?;
        CVDBBlastUtil::setup_vdb_manager()?;
        // x_SetupLocalVDBSearch
        let num_threads = args.get(kArgNumThreads)?.as_integer()? as u32;
        let search_mode = args.get(kArgSRASearchMode)?.as_integer()?;
        CLocalVDBBlast::preprocess_dbs(&mut self.m_localVDBStruct, &self.m_dbAllNames, num_threads, search_mode)?;

        /*** Get the formatting options ***/
        let db_info = [s_fill_vdb_info(&self.m_dbAllNames, self.m_localVDBStruct.total_length, self.m_localVDBStruct.total_num_seqs)];
        let fmt_args = cmd_line_args.get_formatting_args();
        let fmt_args = fmt_args.borrow();
        let common = SCommonArgs {
            options: opt,
            format_type: fmt_args.get_formatted_output_choice(),
            believe_query: query_opts.get_parse_deflines(),
            outfile: &cmd_line_args.get_output_stream(),
            num_summary: fmt_args.get_num_descriptions() as i32,
            num_alignments: fmt_args.get_num_alignments() as i32,
            scope: &scope,
            show_gi: fmt_args.show_gis(),
            is_html: fmt_args.display_html_output(),
            is_remote_search: cmd_line_args.execute_remotely(),
            custom_output_format: fmt_args.get_custom_output_format_spec(),
            cmdline: &get_cmdline_args(get_arguments()),
        };
        let mut formatter = CBlastFormat::from_db_info(common, &db_info, true)?;
        formatter.set_query_range(&query_opts.get_range());
        formatter.set_line_length(fmt_args.get_line_length());
        let output = args.get(kArgOutput)?.as_string()?;
        if matches!(fmt_args.get_formatted_output_choice(), eXml2 | eJson) && output != b"-" {
            formatter.set_base_file(output.clone());
        }
        formatter.print_prolog()?;

        let bIncludeFilteredReads = args.get(kArgIncludeFilteredReads)?.as_boolean()?;

        /*** Process the input ***/
        if let Some(pssm) = pssm {
            let mut query = CBlastQueryVector::new();
            let pssm_query = Arc::new(deref(pssm.pssm.query.as_ref())?.clone());
            scope.add_top_level_seq_entry(&pssm_query, CObjectManager::kPriority_Default)?;
            let CSeq_entry::e_Seq(seq) = &*pssm_query else { return deref(None) };
            let sl = CSeq_loc::e_Whole(deref(seq.get_first_id())?.clone());
            query.add_query(Arc::new(CBlastSearchQuery::new(Arc::new(sl), scope.clone())?));
            let query = Arc::new(query);

            save_search_strategy(args, &*cmd_line_args, None, &opts_hndl, Some(&*pssm), 0)?;

            let mut local_vdb_blast = CLocalVDBBlast::from_pssm((*pssm).clone(), opts_hndl.clone(), &self.m_localVDBStruct, bIncludeFilteredReads);
            let results = local_vdb_blast.run()?;

            if fmt_args.archive_format_requested(args)? {
                // The original has no database here, and ends with the exception of the null pointer.
                formatter.write_archive_pssm(&pssm, &opts_hndl, &results, 0, &[])?;
            } else {
                let _handles = sort_and_fetch_seq_data(&results, &scope)?;
                // Output the results
                for result in results.iter() {
                    formatter.print_one_result_set(result, &query, kNoIteration, &TSeqIds::new(), false)?;
                }
            }
        } else {
            let mut dlconfig = SDataLoaderConfig::new(query_opts.query_is_protein(), SDataLoaderConfig::eDefault);
            dlconfig.optimize_for_whole_large_sequence_retrieval(true);
            let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
            iconfig.set_strand(query_opts.get_strand());
            iconfig.set_lowercase_mask(query_opts.use_lowercase_masks());
            iconfig.set_believe_deflines(query_opts.get_parse_deflines());
            iconfig.set_range(query_opts.get_range());
            iconfig.set_retrieve_seq_data(!cmd_line_args.execute_remotely());
            iconfig.set_query_local_id_mode();
            let fasta = CBlastFastaInputSource::new(cmd_line_args.get_input_stream(), &iconfig);
            let mut input = CBlastInput::new(Box::new(fasta), cmd_line_args.get_query_batch_size()?);

            while !input.end() {
                let query_batch = Arc::new(input.get_next_seq_batch(&scope)?);
                let queries = CObjMgr_QueryFactory::from_query_vector(query_batch.clone())?;
                save_search_strategy(args, &*cmd_line_args, Some(&queries), &opts_hndl, None, 0)?;

                // Run local Blast
                let mut local_vdb_blast = CLocalVDBBlast::new(query_batch.clone(), opts_hndl.clone(), &self.m_localVDBStruct, bIncludeFilteredReads);
                let results = local_vdb_blast.run()?;

                if fmt_args.archive_format_requested(args)? {
                    formatter.write_archive(&queries, &opts_hndl, &results, 0, &[])?;
                } else {
                    // Output the results
                    for result in results.iter() {
                        formatter.print_one_result_set(result, &query_batch, kNoIteration, &TSeqIds::new(), false)?;
                    }
                }
                formatter.reset_scope_history();
            }
            log_query_info(&mut self.m_UsageReport, &input);
        }

        formatter.print_epilog(opt)?;
        formatter.log_blast_search_info(&mut self.m_UsageReport)?;
        CVDBBlastUtil::release_vdb_manager();
        Ok(())
    }
}

impl CNcbiApplication for CVDBTblastnApp {
    fn get_version(&self) -> string {
        blast_vdb_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CTblastnVdbAppArgs::new()?;
        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        s_set_environment();
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let status = match self.x_run(args) {
            Ok(()) => BLAST_SRA_EXIT_SUCCESS,
            Err(e) => {
                // some errors end the program, after what has been written by then
                CNcbiOstream::cout().flush();
                s_catch(&e)
            }
        };
        let num_threads = self.m_CmdLineArgs.as_ref().map_or(1, |x| x.get_num_threads() as i32);
        self.m_UsageReport.add_param(EUsageParams::eNumThreads, &num_threads);
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        self.m_UsageReport.add_param(EUsageParams::eProgram, &b"tblastn_vdb".to_vec());
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CVDBTblastnApp::new());
        app_main(&mut app)
    };
    CNcbiOstream::cout().flush();
    std::process::exit(status);
}
