//! app/blast/rpsblast_app: RPSBLAST command line application
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_aux::CBlastAppDiagHandler;
use crate::algo::blast::api::blast_node::CBlastMasterNode;
use crate::algo::blast::api::blast_node::CBlastNodeInputReader;
use crate::algo::blast::api::blast_node::CBlastNodeMailbox;
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::blast_usage_report::CBlastUsageReport;
use crate::algo::blast::api::blast_usage_report::EUsageParams;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::rpsblast_local::CLocalRPSBlast;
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
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use std::sync::Arc;
use std::time::Instant;
use crate::algo::blast::blastinput::rpsblast_args::CRPSBlastAppArgs;
use crate::app::blast::rpsblast_node::CRPSBlastNode;

#[allow(non_camel_case_types)]
struct CRPSBlastApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CRPSBlastAppArgs>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
}

impl CRPSBlastApp {
    fn new() -> Result<Self, CException> {
        let mut app = CRPSBlastApp {
            m_CmdLineArgs: None,
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: Instant::now(),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
        }
        Ok(app)
    }

    fn x_run_mt_by_split_db(&mut self, args: &Arc<CArgs>) -> i32 {
        let mut status = BLAST_EXIT_SUCCESS;
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        let usage_report = &mut self.m_UsageReport;
        let bah = CBlastAppDiagHandler::new();
        let mut run = || -> Result<Option<i32>, CException> {
            // Allow the fasta reader to complain on invalid sequence input
            set_diag_post_level(eDiag_Warning);
            set_diag_post_prefix(b"rpsblast");
            set_diag_handler(bah.clone());

            /*** Process the command line arguments ***/
            let opts_hndl = if recover_search_strategy(args, cmd_line_args)? {
                cmd_line_args.set_options_for_saved_strategy(args)?
            } else {
                cmd_line_args.set_options(args)?
            };
            check_for_freq_ratio_file(&cmd_line_args.get_blast_database_args().borrow().get_database_name(), &opts_hndl, true)?;
            let opt = opts_hndl.set_options();

            let db_args = cmd_line_args.get_blast_database_args();
            let db_args = db_args.borrow();
            let (db_adapter, scope) = initialize_subject(&db_args, &opts_hndl, cmd_line_args.execute_remotely(), None)?;

            // Get the query sequence(s)
            let query_opts = cmd_line_args.get_query_options_args();
            let query_opts = query_opts.borrow();
            let dlconfig = initialize_query_data_loader_configuration(query_opts.query_is_protein(), &db_adapter)?;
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
            let mut input = CBlastInput::new(Box::new(fasta), cmd_line_args.get_query_batch_size()?);

            // Get the formatting options
            let fmt_args = cmd_line_args.get_formatting_args();
            let fmt_args = fmt_args.borrow();
            let is_archive_format = fmt_args.archive_format_requested(args)?;
            if !is_archive_format {
                bah.do_not_save_messages();
            }
            let subject_file = string::new();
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
            if use_xinclude(&fmt_args, args.get(kArgOutput)?.as_string()?)? {
                formatter.set_base_file(args.get(kArgOutput)?.as_string()?.clone());
            }
            formatter.print_prolog()?;

            // Process the input
            while !input.end() {
                let query_batch = Arc::new(input.get_next_seq_batch(&scope)?);
                let queries: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(query_batch.clone())?);

                save_search_strategy(args, &*cmd_line_args, Some(&*queries), &opts_hndl, None, 0)?;

                let results: CSearchResultSet = if cmd_line_args.execute_remotely() {
                    initialize_remote_blast(Some(&*queries), &db_args, &opts_hndl, cmd_line_args.get_client_id(), None)?.get_result_set()?
                } else {
                    let mut local_search = CLocalRPSBlast::new(query_batch.clone(), &db_args.get_database_name(), opts_hndl.clone(), args.get(kArgNumThreads)?.as_integer()? as usize)?;
                    let results = local_search.run()?;
                    results
                };

                if fmt_args.archive_format_requested(args)? {
                    formatter.write_archive(&*queries, &opts_hndl, &results, 0, &bah.get_messages())?;
                    bah.reset_messages();
                } else {
                    blast_formatter_pre_fetch_sequence_data(&results, &scope, fmt_args.get_formatted_output_choice())?;
                    for result in results.iter() {
                        formatter.print_one_result_set(result, &query_batch, kNoIteration, &TSeqIds::new(), false)?;
                    }
                }
                formatter.check_output()?;

                formatter.reset_scope_history();
                query_batch_cleanup();
            }

            formatter.print_epilog(opt)?;
            formatter.check_output()?;
            log_query_info(usage_report, &input);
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
        usage_report.add_param(EUsageParams::eNumThreads, &(cmd_line_args.get_num_threads() as i32));
        usage_report.add_param(EUsageParams::eExitStatus, &status);
        status
    }

    fn x_run_mt_by_split_query(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        let usage_report = &mut self.m_UsageReport;
        let bah = CBlastAppDiagHandler::new();
        let mut batch_size = 3600;
        if let Some(mt_query_batch_env) = std::env::var_os("BLAST_MT_QUERY_BATCH_SIZE") {
            batch_size = NStr::string_to_int(mt_query_batch_env.as_encoded_bytes(), 0, 10)?;
        }
        log_post(eDiag_Info, &STR!("Batch Size: ", batch_size.to_string()));
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"rpsblast");
        set_diag_handler(bah.clone());

        /*** Process the command line arguments ***/
        let mut run = || -> Result<Option<i32>, CException> {
            let opts_hndl = if recover_search_strategy(args, cmd_line_args)? {
                cmd_line_args.set_options_for_saved_strategy(args)?
            } else {
                cmd_line_args.set_options(args)?
            };
            let mut input_stream = cmd_line_args.get_input_stream();
            if is_istream_empty(&mut input_stream) {
                err_post(eDiag_Warning, b"Query is Empty!");
                return Ok(Some(BLAST_EXIT_SUCCESS));
            }
            let out_stream = cmd_line_args.get_output_stream();
            let max_num_of_threads = cmd_line_args.get_num_threads() as i32;
            let mut master_node = CBlastMasterNode::new(out_stream, max_num_of_threads);
            let mut chunk_num = 0;

            log_blast_options(usage_report, opts_hndl.get_options());
            log_cmd_options(usage_report, &*cmd_line_args)?;
            let mut input = CBlastNodeInputReader::new(input_stream, batch_size, 360);
            while master_node.processing()? {
                if !input.at_eof() {
                    if !master_node.is_full() {
                        let mut qb = string::new();
                        let mut q_index = 0;
                        let num_q = input.get_query_batch(&mut qb, &mut q_index);
                        if num_q > 0 {
                            let mb = CBlastNodeMailbox::new(chunk_num, master_node.get_buzzer());
                            let t = CRPSBlastNode::new(chunk_num, args.clone(), bah.clone(), qb, q_index, num_q, Some(mb.clone()));
                            master_node.register_node(t, mb)?;
                            chunk_num += 1;
                        }
                    }
                } else {
                    master_node.shutdown();
                    usage_report.add_param(EUsageParams::eNumQueryBatches, &chunk_num);
                }
            }
            if chunk_num < max_num_of_threads {
                check_mt_by_queries_query_size(opts_hndl.get_options().get_program(), batch_size);
            }
            usage_report.add_param(EUsageParams::eNumQueries, &master_node.get_num_of_queries());
            usage_report.add_param(EUsageParams::eTotalQueryLength, &master_node.get_queries_length());
            usage_report.add_param(EUsageParams::eNumErrStatus, &master_node.get_num_err_status());
            Ok(None)
        };
        match run() {
            Ok(Some(status)) => return Ok(status),
            Ok(None) => {}
            Err(e) => catch_all(&e, &mut status),
        }
        if !bah.get_messages().is_empty() {
            print_error_archive(args, &bah.get_messages());
        }
        usage_report.add_param(EUsageParams::eNumThreads, &(cmd_line_args.get_num_threads() as i32));
        usage_report.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

impl Drop for CRPSBlastApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

impl CNcbiApplication for CRPSBlastApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CRPSBlastAppArgs::new()?;

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mt_args = CMTArgs::from_args(args)?;
        if mt_args.get_mt_mode() == eSplitByQueries && mt_args.get_num_threads() > 1 {
            self.m_UsageReport.add_param(EUsageParams::eMTMode, &args.get(kArgMTMode)?.as_integer()?);
            self.x_run_mt_by_split_query(args)
        } else {
            Ok(self.x_run_mt_by_split_db(args))
        }
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CRPSBlastApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
