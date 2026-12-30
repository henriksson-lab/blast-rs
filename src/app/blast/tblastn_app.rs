//! app/blast/tblastn_app: TBLASTN command line application
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::serial::CUnassignedMember;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_aux::CBlastAppDiagHandler;
use crate::algo::blast::api::blast_node::CBlastMasterNode;
use crate::algo::blast::api::blast_node::CBlastNodeInputReader;
use crate::algo::blast::api::blast_node::CBlastNodeMailbox;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::blast_usage_report::CBlastUsageReport;
use crate::algo::blast::api::blast_usage_report::EUsageParams;
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast::CPsiBlast;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::api::sseqloc::CBlastSearchQuery;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::CBlastInput;
use crate::algo::blast::blastinput::blast_input::CBlastInputSourceConfig;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::format::blast_format::CBlastFormat;
use crate::algo::blast::format::blast_format::SCommonArgs;
use crate::algo::blast::format::blast_format::SSearchArgs;
use crate::algo::blast::format::blast_format::kNoIteration;
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::CAppSetup;
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplication;
use ncbi_toolkit::corelib::ncbiapp::app_main;
use ncbi_toolkit::corelib::ncbiapp::get_arguments;
use ncbi_toolkit::corelib::ncbiargs::CArgDescriptions;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbidiag::set_diag_handler;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use std::sync::Arc;
use std::time::Instant;
use crate::algo::blast::blastinput::tblastn_args::CTblastnAppArgs;
use crate::app::blast::tblastn_node::CTblastnNode;

#[allow(non_camel_case_types)]
struct CTblastnApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CTblastnAppArgs>,
    m_Bah: Arc<CBlastAppDiagHandler>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
    m_OptsHndl: Option<Arc<CBlastOptionsHandle>>,
}

impl CTblastnApp {
    fn new() -> Result<Self, CException> {
        let mut app = CTblastnApp {
            m_CmdLineArgs: None,
            m_Bah: CBlastAppDiagHandler::new(),
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: Instant::now(),
            m_OptsHndl: None,
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
        }
        Ok(app)
    }

    /// The try block of `Run`: true if it goes on with `x_RunMTBySplitQuery`
    fn x_choose_mt_mode(&mut self, args: &Arc<CArgs>) -> Result<bool, CException> {
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"tblastn");
        set_diag_handler(self.m_Bah.clone());

        /*** Process the command line arguments ***/
        let opts_hndl = if recover_search_strategy(args, cmd_line_args)? {
            cmd_line_args.set_options_for_saved_strategy(args)?
        } else {
            cmd_line_args.set_options(args)?
        };
        self.m_OptsHndl = Some(opts_hndl.clone());

        let num_threads = cmd_line_args.get_num_threads();
        let mt_mode = cmd_line_args.get_mt_mode();
        if !cmd_line_args.execute_remotely() && num_threads > 1 && mt_mode != eSplitByDB {
            let db_args = cmd_line_args.get_blast_database_args();
            let db_args = db_args.borrow();
            let sdb = db_args.get_search_database();
            if !db_args.get_database_name().is_empty() {
                let word_size = opts_hndl.get_options().get_word_size();
                let (max_db_size, min_q_size) = s_get_mt1_cutoffs(word_size);
                let seqdb = deref(sdb)?.get_seq_db()?;
                let total_length = seqdb.get_total_length();
                if mt_mode == eSplitAuto {
                    if total_length < max_db_size as u64 && args.is_set(kArgQuery) {
                        let file = CFile::new(args.get(kArgQuery)?.as_string()?);
                        if file.get_length() > min_q_size {
                            return Ok(true);
                        }
                    }
                } else if total_length > max_db_size as u64 {
                    mt_by_queries_dbsize_warning(max_db_size, false);
                }
            }
        }
        Ok(mt_mode == eSplitByQueries && num_threads > 1)
    }

    fn x_run_mt_by_split_db(&mut self, args: &Arc<CArgs>) -> i32 {
        let mut status = BLAST_EXIT_SUCCESS;
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        let usage_report = &mut self.m_UsageReport;
        let bah = &self.m_Bah;
        let opts_hndl = self.m_OptsHndl.as_ref().expect("Run was called");
        let mut run = || -> Result<Option<i32>, CException> {
            let opt = opts_hndl.set_options();

            let query_opts = cmd_line_args.get_query_options_args();
            let query_opts = query_opts.borrow();

            let db_args = cmd_line_args.get_blast_database_args();
            let db_args = db_args.borrow();
            // tblastn has the scope before the subjects, for the PSSM's query
            let (db_adapter, scope) = initialize_subject(&db_args, opts_hndl, cmd_line_args.execute_remotely(), Some(CScope::new()))?;

            // Get the query sequence(s)
            let pssm = cmd_line_args.get_input_pssm();
            let mut input: Option<CBlastInput> = None;
            let dlconfig = initialize_query_data_loader_configuration(query_opts.query_is_protein(), &db_adapter)?;
            let mut query = Arc::new(CBlastQueryVector::new());
            if let Some(pssm) = &pssm {
                debug_assert!(pssm.pssm.query.is_some());
                let pssm_query = Arc::new(CUnassignedMember::get(&pssm.pssm.query, "CPssm::GetQuery()", "NCBI-ScoreMat::Pssm.query")?.clone());
                scope.add_top_level_seq_entry(&pssm_query, CObjectManager::kPriority_Default)?;
                let CSeq_entry::e_Seq(seq) = &*pssm_query else { return deref(None) };
                let sl = CSeq_loc::e_Whole(deref(seq.get_first_id())?.clone());
                let q = CBlastSearchQuery::new(Arc::new(sl), scope.clone())?;
                Arc::get_mut(&mut query).expect("not shared yet").add_query(Arc::new(q));
            } else {
                let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
                iconfig.set_strand(query_opts.get_strand());
                iconfig.set_lowercase_mask(query_opts.use_lowercase_masks());
                iconfig.set_believe_deflines(query_opts.get_parse_deflines());
                iconfig.set_range(query_opts.get_range());
                let mut input_stream = cmd_line_args.get_input_stream();
                if is_istream_empty(&mut input_stream) {
                    err_post(eDiag_Warning, b"Query is Empty!");
                    return Ok(Some(BLAST_EXIT_SUCCESS));
                }
                let fasta = CBlastFastaInputSource::new(input_stream, &iconfig);
                input = Some(CBlastInput::new(Box::new(fasta), cmd_line_args.get_query_batch_size()?));
            }

            // Get the formatting options
            let fmt_args = cmd_line_args.get_formatting_args();
            let fmt_args = fmt_args.borrow();
            let is_archive_format = fmt_args.archive_format_requested(args)?;
            if !is_archive_format {
                bah.do_not_save_messages();
            }
            let subject_file = get_subject_file(args)?;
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
            let search = SSearchArgs {
                matrix_name: opt.get_matrix_name(),
                qgencode: opt.get_query_genetic_code(),
                dbgencode: opt.get_db_genetic_code(),
                use_sum_statistics: opt.get_sum_statistics_mode(),
                dbfilt_algorithm: db_adapter.get_filtering_algorithm()?,
                is_megablast: false,
                is_indexed: false,
                domain_db_adapter: None,
                subject_tag: &subject_file,
                ig_opts: None,
            };
            let mut formatter = CBlastFormat::new(common, &db_adapter, search)?;

            formatter.set_query_range(&query_opts.get_range());
            formatter.set_line_length(fmt_args.get_line_length());
            formatter.set_hits_sort_option(fmt_args.get_hits_sort_option());
            formatter.set_hsps_sort_option(fmt_args.get_hsps_sort_option());
            formatter.set_custom_delimiter(fmt_args.get_custom_delimiter().clone());
            if use_xinclude(&fmt_args, args.get(kArgOutput)?.as_string()?)? {
                formatter.set_base_file(args.get(kArgOutput)?.as_string()?.clone());
            }
            formatter.print_prolog()?;

            // Process the input
            if let Some(input) = &mut input {
                while !input.end() {
                    query = Arc::new(input.get_next_seq_batch(&scope)?);
                    let query_factory: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(query.clone())?);

                    save_search_strategy(args, &*cmd_line_args, Some(&*query_factory), opts_hndl, None, 0)?;

                    let results: CSearchResultSet = if cmd_line_args.execute_remotely() {
                        initialize_remote_blast(Some(&*query_factory), &db_args, opts_hndl, cmd_line_args.get_client_id(), None)?.get_result_set()?
                    } else {
                        let mut lcl_blast = CLocalBlast::from_adapter(query_factory.clone(), opts_hndl, db_adapter.clone())?;
                        lcl_blast.set_number_of_threads(cmd_line_args.get_num_threads());
                        let results = lcl_blast.run()?;
                        results
                    };

                    if fmt_args.archive_format_requested(args)? {
                        formatter.write_archive(&*query_factory, opts_hndl, &results, 0, &bah.get_messages())?;
                        bah.reset_messages();
                    } else {
                        blast_formatter_pre_fetch_sequence_data(&results, &scope, fmt_args.get_formatted_output_choice())?;
                        for result in results.iter() {
                            formatter.print_one_result_set(result, &query, kNoIteration, &TSeqIds::new(), false)?;
                        }
                    }
                    formatter.check_output()?;

                    formatter.reset_scope_history();
                    query_batch_cleanup();
                }
            } else {
                let pssm = deref(pssm.as_ref())?;
                save_search_strategy(args, &*cmd_line_args, None, opts_hndl, Some(&**pssm), 0)?;

                let results: CSearchResultSet = if cmd_line_args.execute_remotely() {
                    initialize_remote_blast(None, &db_args, opts_hndl, cmd_line_args.get_client_id(), Some(&**pssm))?.get_result_set()?
                } else {
                    let psi_opts = opts_hndl.dynamic_cast::<CPSIBlastOptionsHandle>();
                    let mut psiblast = CPsiBlast::from_pssm((**pssm).clone(), db_adapter.clone(), psi_opts)?;
                    psiblast.set_number_of_threads(cmd_line_args.get_num_threads());
                    psiblast.run()?
                };

                // There is no query factory here: with the archive format the original ends with the exception of the null pointer.
                let query_factory: Option<Arc<dyn IQueryFactory>> = None;
                if fmt_args.archive_format_requested(args)? {
                    formatter.write_archive(&*deref(query_factory)?, opts_hndl, &results, 0, &bah.get_messages())?;
                    bah.reset_messages();
                } else {
                    blast_formatter_pre_fetch_sequence_data(&results, &scope, fmt_args.get_formatted_output_choice())?;
                    for result in results.iter() {
                        formatter.print_one_result_set(result, &query, kNoIteration, &TSeqIds::new(), false)?;
                    }
                }
                formatter.check_output()?;
            }

            formatter.print_epilog(opt)?;
            formatter.check_output()?;
            if let Some(input) = &input {
                log_query_info(usage_report, input);
            }
            formatter.log_blast_search_info(usage_report)?;
            Ok(None)
        };
        match run() {
            Ok(Some(status)) => return status,
            Ok(None) => {}
            Err(e) => catch_all(&e, &mut status),
        }
        if !bah.get_messages().is_empty() {
            print_error_archive(args, &bah.get_messages());
        }
        usage_report.add_param(EUsageParams::eTask, cmd_line_args.get_task());
        usage_report.add_param(EUsageParams::eNumThreads, &(cmd_line_args.get_num_threads() as i32));
        usage_report.add_param(EUsageParams::eExitStatus, &status);
        status
    }

    fn x_run_mt_by_split_query(&mut self, args: &Arc<CArgs>) -> i32 {
        let mut status = BLAST_EXIT_SUCCESS;
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        let usage_report = &mut self.m_UsageReport;
        let bah = &self.m_Bah;
        let opts_hndl = self.m_OptsHndl.as_ref().expect("Run was called");
        let mut run = || -> Result<Option<i32>, CException> {
            let mut input_stream = cmd_line_args.get_input_stream();
            if is_istream_empty(&mut input_stream) {
                err_post(eDiag_Warning, b"Query is Empty!");
                return Ok(Some(BLAST_EXIT_SUCCESS));
            }
            let out_stream = cmd_line_args.get_output_stream();
            let max_num_of_threads = cmd_line_args.get_num_threads() as i32;
            let mut master_node = CBlastMasterNode::new(out_stream, max_num_of_threads);
            log_blast_options(usage_report, opts_hndl.get_options());
            log_cmd_options(usage_report, &*cmd_line_args)?;

            let mut chunk_num = 0;
            let batch_size = get_mt_by_queries_batch_size(opts_hndl.get_options().get_program(), max_num_of_threads, b"")?;
            log_post(eDiag_Info, &STR!("Batch Size: ", batch_size.to_string()));
            let mut input = CBlastNodeInputReader::new(input_stream, batch_size, 2000);
            while master_node.processing()? {
                if !input.at_eof() {
                    if !master_node.is_full() {
                        let mut qb = string::new();
                        let mut q_index = 0;
                        let num_q = input.get_query_batch(&mut qb, &mut q_index);
                        if num_q > 0 {
                            let mb = CBlastNodeMailbox::new(chunk_num, master_node.get_buzzer());
                            let t = CTblastnNode::new(chunk_num, args.clone(), bah.clone(), qb, q_index, num_q, Some(mb.clone()));
                            master_node.register_node(t, mb)?;
                            chunk_num += 1;
                        }
                    }
                } else {
                    master_node.shutdown();
                }
            }
            usage_report.add_param(EUsageParams::eNumQueryBatches, &chunk_num);
            usage_report.add_param(EUsageParams::eNumQueries, &master_node.get_num_of_queries());
            usage_report.add_param(EUsageParams::eTotalQueryLength, &master_node.get_queries_length());
            usage_report.add_param(EUsageParams::eNumErrStatus, &master_node.get_num_err_status());
            Ok(None)
        };
        match run() {
            Ok(Some(status)) => return status,
            Ok(None) => {}
            Err(e) => catch_all(&e, &mut status),
        }
        if !bah.get_messages().is_empty() {
            print_error_archive(args, &bah.get_messages());
        }
        usage_report.add_param(EUsageParams::eTask, cmd_line_args.get_task());
        usage_report.add_param(EUsageParams::eNumThreads, &(cmd_line_args.get_num_threads() as i32));
        usage_report.add_param(EUsageParams::eExitStatus, &status);
        status
    }
}

/// The largest database and the smallest file of queries for which the queries are split
fn s_get_mt1_cutoffs(word_size: i32) -> (i64, i64) {
    const kMT1MaxDbSz_TblastnFast: i64 = 350000000;
    const kMT1MinQSz_TblastnFast: i64 = 200000;
    const kMT1MaxDbSz_Tblastn: i64 = 280000000;
    const kMT1MinQSz_Tblastn: i64 = 200000;
    if word_size > 4 { (kMT1MaxDbSz_TblastnFast, kMT1MinQSz_TblastnFast) } else { (kMT1MaxDbSz_Tblastn, kMT1MinQSz_Tblastn) }
}

impl Drop for CTblastnApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

impl CNcbiApplication for CTblastnApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CTblastnAppArgs::new()?;

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        match self.x_choose_mt_mode(args) {
            Ok(true) => {
                self.m_UsageReport.add_param(EUsageParams::eMTMode, &eSplitByQueries);
                return Ok(self.x_run_mt_by_split_query(args));
            }
            Ok(false) => return Ok(self.x_run_mt_by_split_db(args)),
            Err(e) => catch_all(&e, &mut status),
        }
        if !self.m_Bah.get_messages().is_empty() {
            print_error_archive(args, &self.m_Bah.get_messages());
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CTblastnApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
