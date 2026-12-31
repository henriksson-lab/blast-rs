//! app/blast/psiblast_app: PSI-BLAST command line application
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::serial::CUnassignedMember;
use crate::algo::blast::api::blast_aux::{CBlastAppDiagHandler, CPSIDiagnosticsRequest};
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet};
use crate::algo::blast::api::blast_usage_report::CBlastUsageReport;
use crate::algo::blast::api::blast_usage_report::EUsageParams;
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast::CPsiBlast;
use crate::algo::blast::api::psiblast::psi_blast_compute_pssm_from_alignment;
use crate::algo::blast::api::psiblast_iteration::{CPsiBlastIterationState, TSeqIds};
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::sseqloc::{CBlastQueryVector, CBlastSearchQuery};
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::CBlastInput;
use crate::algo::blast::blastinput::blast_input::CBlastInputSourceConfig;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::core::blast_options::eAaLookupTable;
use crate::algo::blast::core::blast_psi::psi_diagnostics_request_new_ex;
use crate::algo::blast::format::blast_format::{CBlastFormat, kNoIteration};
use crate::algo::blast::format::blast_format::SCommonArgs;
use crate::algo::blast::format::blast_format::SSearchArgs;
use crate::algo::blast::format::blastfmtutil::CBlastFormatUtil;
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::CAppSetup;
use ncbi_toolkit::corelib::ncbiapp::CNcbiApplication;
use ncbi_toolkit::corelib::ncbiapp::app_main;
use ncbi_toolkit::corelib::ncbiapp::get_arguments;
use ncbi_toolkit::corelib::ncbiargs::CArgDescriptions;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::rc::Rc;
use std::sync::Arc;
use std::time::Instant;
use crate::algo::blast::blastinput::psiblast_args::CPsiBlastAppArgs;

struct CPsiBlastApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CPsiBlastAppArgs>,
    /// Ancillary results for the previously executed PSI-BLAST iteration
    m_AncillaryData: Option<Arc<CBlastAncillaryData>>,
    m_bah: Arc<CBlastAppDiagHandler>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
}

impl Drop for CPsiBlastApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

/// Auxiliary function to extract the query sequence
fn s_get_query_bioseq(query: &CBlastQueryVector, scope: &CScope, pssm: Option<&CPssmWithParameters>) -> Result<Option<Arc<CBioseq>>, CException> {
    if let Some(pssm) = pssm {
        let CSeq_entry::e_Seq(seq) = CUnassignedMember::get(&pssm.pssm.query, "CPssm::GetQuery()", "NCBI-ScoreMat::Pssm.query")? else { return deref(None) };
        return Ok(Some(Arc::new((*seq).clone())));
    }
    // FIXME: this won't work for concatenated queries
    if let Some(id) = query.get_query_seq_loc(0).get_id() {
        let bh = deref(scope.get_bioseq_handle(id)?)?;
        return Ok(Some(Arc::new(bh.get_bioseq_core().into_owned())));
    }
    Ok(None)
}

fn s_make_query_factory(pssm: Option<&CPssmWithParameters>, query: &Arc<CBlastQueryVector>) -> Result<Option<Arc<dyn IQueryFactory>>, CException> {
    Ok(match pssm {
        None => Some(Arc::new(CObjMgr_QueryFactory::from_query_vector(query.clone())?)),
        Some(_) => None,
    })
}

impl CPsiBlastApp {
    fn new() -> Result<Self, CException> {
        let mut app = CPsiBlastApp {
            m_CmdLineArgs: None,
            m_AncillaryData: None,
            m_bah: CBlastAppDiagHandler::new(),
            m_UsageReport: CBlastUsageReport::new()?,
            m_StopWatch: Instant::now(),
        };
        if app.m_UsageReport.is_enabled() {
            app.m_UsageReport.add_param(EUsageParams::eVersion, &version_info_print());
        }
        Ok(app)
    }

    fn x_args(&mut self) -> &mut CPsiBlastAppArgs {
        self.m_CmdLineArgs.as_mut().expect("Init was called")
    }

    /// Computes the PSSM for the next iteration
    fn compute_pssm_for_next_iteration(&mut self, bioseq: Arc<CBioseq>, sset: Arc<CSeq_align_set>, opts_handle: &CPSIBlastOptionsHandle, scope: &CScope, ancillary_data: Option<Arc<CBlastAncillaryData>>) -> Result<CPssmWithParameters, CException> {
        let diags = unsafe { CPSIDiagnosticsRequest::new(psi_diagnostics_request_new_ex(self.x_args().save_ascii_pssm() as u8)) };
        self.m_AncillaryData = ancillary_data;
        psi_blast_compute_pssm_from_alignment(bioseq, sset, scope, opts_handle, deref(self.m_AncillaryData.as_ref())?, unsafe { diags.get().as_ref() })
    }

    /// Helper function to iterate through psiblast local search
    fn x_run_local_psi_blast_iterations(
        &mut self,
        args: &CArgs,
        query: &Arc<CBlastQueryVector>,
        mut pssm: Option<CPssmWithParameters>,
        scope: &CScope,
        db_adapter: &Rc<CLocalDbAdapter>,
        opts_hndl: &Arc<CBlastOptionsHandle>,
        formatter: &mut CBlastFormat,
        kNumIterations: usize,
    ) -> Result<bool, CException> {
        let mut converged = false;
        let opt = opts_hndl.get_options();

        let mut itr = CPsiBlastIterationState::new(kNumIterations as u32);

        // the options of the PSI-BLAST part
        let mut psi_hndl: Option<Arc<CBlastOptionsHandle>> = None;

        // run_token = 1: a PHI-BLAST search; 2: a PSI-BLAST search; 3: both
        let mut run_token = 0;
        if opt.get_phi_pattern().is_some() {
            run_token += 1;
        }
        if kNumIterations != 1 || opt.get_phi_pattern().is_none() {
            run_token += 2;
        }

        if run_token & 1 != 0 {
            if run_token & 2 != 0 {
                // the PHI pattern isn't used by the PSI-BLAST iterations
                args.remove(kArgPHIPatternFile);
                let opts_hndl_2 = self.x_args().set_options(args)?;
                let options = opts_hndl_2.set_options();
                options.set_phi_pattern(None, false)?;
                options.set_lookup_table_type(eAaLookupTable)?;
                psi_hndl = Some(opts_hndl_2);
            }
        } else if run_token == 2 {
            psi_hndl = Some(opts_hndl.clone());
        }
        let psi_opts = psi_hndl.as_ref().and_then(|h| h.dynamic_cast::<CPSIBlastOptionsHandle>());

        let query_factory = s_make_query_factory(pssm.as_ref(), query)?;
        let num_threads = self.x_args().get_num_threads();
        let format_type = self.x_args().get_formatting_args().borrow().get_formatted_output_choice();

        let mut psiblast: Option<CPsiBlast> = None;
        if run_token & 2 != 0 {
            let mut p = match &pssm {
                Some(pssm) => CPsiBlast::from_pssm(pssm.clone(), db_adapter.clone(), psi_opts)?,
                None => CPsiBlast::from_query(deref(query_factory.clone())?, db_adapter.clone(), psi_opts)?,
            };
            p.set_number_of_threads(num_threads);
            // the object is shared with it in the original, and it adds what is missing
            if pssm.is_some() {
                pssm = p.get_pssm().cloned();
            }
            psiblast = Some(p);
        }

        while itr.is_active() {
            self.save_pssm_to_file(pssm.as_ref(), Some(&itr))?;

            let results: CSearchResultSet;
            if run_token & 1 != 0 && itr.get_iteration_number() == 1 {
                let mut lcl_blast = CLocalBlast::from_adapter(deref(query_factory.clone())?, opts_hndl, db_adapter.clone())?;
                lcl_blast.set_number_of_threads(num_threads);
                results = lcl_blast.run()?;
                blast_formatter_pre_fetch_sequence_data(&results, scope, format_type)?;
                formatter.print_phi_result(&results, query, itr.get_iteration_number(), itr.get_previously_found_seq_ids())?;
            } else {
                let psiblast = deref(psiblast.as_mut())?;
                results = psiblast.run()?;
                if pssm.is_some() {
                    pssm = psiblast.get_pssm().cloned();
                }

                blast_formatter_pre_fetch_sequence_data(&results, scope, format_type)?;
                if format_type == eArchiveFormat {
                    match &pssm {
                        None => formatter.write_archive(&*deref(query_factory.clone())?, opts_hndl, &results, itr.get_iteration_number(), &self.m_bah.get_messages())?,
                        Some(pssm) => formatter.write_archive_pssm(pssm, opts_hndl, &results, itr.get_iteration_number(), &self.m_bah.get_messages())?,
                    }
                    self.m_bah.reset_messages();
                } else {
                    for result in results.iter() {
                        formatter.print_one_result_set(result, query, itr.get_iteration_number(), itr.get_previously_found_seq_ids(), false)?;
                    }
                }
            }
            formatter.check_output()?;
            // FIXME: what if there are no results!?!

            let results_1st_query = results.at(0);
            if !results_1st_query.has_alignments() {
                break;
            }

            if run_token & 2 != 0 {
                let aln = deref(results_1st_query.get_seq_align())?;
                let ids = CPsiBlastIterationState::get_seq_ids(&aln, deref(psi_hndl.as_ref())?)?;

                itr.advance(ids)?;

                if itr.is_active() || self.x_args().get_save_last_pssm() {
                    let seq = deref(s_get_query_bioseq(query, scope, pssm.as_ref())?)?;
                    let new_pssm = self.compute_pssm_for_next_iteration(seq, aln, deref(psi_opts)?, scope, results_1st_query.get_ancillary_data().cloned())?;
                    let psiblast = deref(psiblast.as_mut())?;
                    psiblast.set_pssm(new_pssm)?;
                    pssm = psiblast.get_pssm().cloned();
                }
            } else {
                break;
            }
        }

        if itr.has_converged() {
            converged = true;
        }

        if self.x_args().get_save_last_pssm() {
            self.save_pssm_to_file(pssm.as_ref(), Some(&itr))?;
        }

        Ok(converged)
    }

    /// This is where iterations are done
    fn do_iterations(&mut self, args: &CArgs, opts_hndl: &Arc<CBlastOptionsHandle>, query: &Arc<CBlastQueryVector>, pssm: Option<CPssmWithParameters>, db_adapter: &Rc<CLocalDbAdapter>, scope: &CScope, formatter: &mut CBlastFormat) -> Result<bool, CException> {
        let kNumIterations = self.x_args().get_number_of_iterations();

        let query_factory = s_make_query_factory(pssm.as_ref(), query)?;

        save_search_strategy(args, &*self.x_args(), query_factory.as_deref(), opts_hndl, pssm.as_ref(), kNumIterations as u32)?;

        let retval = if self.x_args().execute_remotely() {
            let db_args = self.x_args().get_blast_database_args();
            let client_id = self.x_args().get_client_id().clone();
            let mut rmt_psiblast = initialize_remote_blast(query_factory.as_deref(), &db_args.borrow(), opts_hndl, &client_id, pssm.as_ref())?;
            // FIXME: determine if errors ocurred, if so, return appropriate exit code

            let results = rmt_psiblast.get_result_set()?;
            let format_type = self.x_args().get_formatting_args().borrow().get_formatted_output_choice();
            if format_type == eArchiveFormat {
                match (&pssm, &query_factory) {
                    (None, Some(query_factory)) => formatter.write_archive(&**query_factory, opts_hndl, &results, 0, &self.m_bah.get_messages())?,
                    (Some(pssm), _) => formatter.write_archive_pssm(pssm, opts_hndl, &results, 0, &self.m_bah.get_messages())?,
                    (None, None) => {}
                }
                self.m_bah.reset_messages();
            } else {
                blast_formatter_pre_fetch_sequence_data(&results, scope, format_type)?;
                for result in results.iter() {
                    formatter.print_one_result_set(result, query, kNoIteration, &TSeqIds::new(), false)?;
                }
            }
            self.save_pssm_to_file(rmt_psiblast.get_pssm()?, None)?;
            false
        } else {
            self.x_run_local_psi_blast_iterations(args, query, pssm, scope, db_adapter, opts_hndl, formatter, kNumIterations)?
        };
        self.m_UsageReport.add_param(EUsageParams::eConverged, &retval);
        Ok(retval)
    }

    /// Save the PSSM to a check point file and/or as an ASCII PSSM
    fn save_pssm_to_file(&mut self, pssm: Option<&CPssmWithParameters>, itr: Option<&CPsiBlastIterationState>) -> Result<(), CException> {
        let Some(pssm) = pssm else { return Ok(()) };
        let at_iteration = itr.is_none_or(|itr| itr.get_iteration_number() >= 1);

        if self.x_args().save_checkpoint() && at_iteration {
            let mut os = CObjectOStreamAsn::new(eFNP_Default);
            os.write(pssm)?;
            deref(self.x_args().get_checkpoint_stream())?.write(os.into_bytes());
        }

        if self.x_args().save_ascii_pssm() && at_iteration {
            if self.m_AncillaryData.is_none() {
                debug_assert!(itr.is_some_and(|itr| itr.get_iteration_number() == 1));
                self.m_AncillaryData = Some(Arc::new(extract_pssm_ancillary_data(pssm)?));
            }
            let out = deref(self.x_args().get_ascii_pssm_stream())?;
            CBlastFormatUtil::print_ascii_pssm(pssm, deref(self.m_AncillaryData.as_ref())?, &out)?;
        }
        Ok(())
    }

    /// The try block of `Run`
    fn x_run(&mut self, args: &Arc<CArgs>) -> Result<Option<i32>, CException> {
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);
        set_diag_post_prefix(b"psiblast");
        set_diag_handler(self.m_bah.clone());

        /*** Get the BLAST options ***/
        let recovered_from_search_strategy = recover_search_strategy(args, self.x_args())?;
        let query_opts = self.x_args().get_query_options_args();

        let opts_hndl = if recovered_from_search_strategy { self.x_args().set_options_for_saved_strategy(args)? } else { self.x_args().set_options(args)? };
        let opt = opts_hndl.set_options();

        // the borrows end before the iterations, which can read the options again
        let query_opts_ref = query_opts.borrow();
        let query_opts = &*query_opts_ref;

        /*** Initialize the database/subject ***/
        let db_args = self.x_args().get_blast_database_args();
        let remote = self.x_args().execute_remotely();
        let (db_adapter, scope) = initialize_subject(&db_args.borrow(), &opts_hndl, remote, Some(CScope::new()))?;

        /*** Get the query sequence(s) or PSSM (these two options are mutually exclusive) ***/
        let pssm = self.x_args().get_input_pssm();
        let mut input: Option<CBlastInput> = None;
        if pssm.is_none() {
            let dlconfig = initialize_query_data_loader_configuration(query_opts.query_is_protein(), &db_adapter)?;
            let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
            iconfig.set_strand(query_opts.get_strand());
            iconfig.set_lowercase_mask(query_opts.use_lowercase_masks());
            iconfig.set_believe_deflines(query_opts.get_parse_deflines());
            iconfig.set_range(query_opts.get_range());
            let mut input_stream = self.x_args().get_input_stream();
            if is_istream_empty(&mut input_stream) {
                err_post(eDiag_Warning, b"Query is Empty!");
                return Ok(Some(BLAST_EXIT_SUCCESS));
            }
            let fasta = CBlastFastaInputSource::new(input_stream, &iconfig);
            input = Some(CBlastInput::new(Box::new(fasta), 1));
        } else {
            self.m_UsageReport.add_param(EUsageParams::ePSSMInput, &true);
        }

        {
            /*** Get the formatting options ***/
            let fmt_args = self.x_args().get_formatting_args();
            let fmt_args_ref = fmt_args.borrow();
            let fmt_args = &*fmt_args_ref;
            let is_archive_format = fmt_args.archive_format_requested(args)?;
            if !is_archive_format {
                self.m_bah.do_not_save_messages();
            }
            let out_stream = self.x_args().get_output_stream();
            let subject_file = string::new();
            let common = SCommonArgs {
                options: opt,
                format_type: fmt_args.get_formatted_output_choice(),
                believe_query: query_opts.get_parse_deflines(),
                outfile: &out_stream,
                num_summary: fmt_args.get_num_descriptions() as i32,
                num_alignments: fmt_args.get_num_alignments() as i32,
                scope: &scope,
                show_gi: fmt_args.show_gis(),
                is_html: fmt_args.display_html_output(),
                is_remote_search: self.x_args().execute_remotely(),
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
            if use_xinclude(fmt_args, args.get(kArgOutput)?.as_string()?)? {
                formatter.set_base_file(args.get(kArgOutput)?.as_string()?.clone());
            }
            formatter.print_prolog()?;

            /*** Process the input ***/
            let has_text_output = !fmt_args.has_structured_output_format() && fmt_args.get_formatted_output_choice() != eArchiveFormat;
            drop(fmt_args_ref);
            drop(query_opts_ref);
            let print_convergence = |converged: bool| {
                if converged && has_text_output {
                    out_stream.write("\nSearch has CONVERGED!\n");
                }
            };
            if let Some(input) = &mut input {
                let comp_stats_original = opts_hndl.get_options().get_composition_based_stats();

                while !input.end() {
                    let query_batch = Arc::new(input.get_next_seq_batch(&scope)?);

                    let converged = self.do_iterations(args, &opts_hndl, &query_batch, None, &db_adapter, &scope, &mut formatter)?;
                    print_convergence(converged);

                    // Reset for next query sequence.
                    self.m_AncillaryData = None;
                    opts_hndl.set_options().set_composition_based_stats(comp_stats_original)?;

                    formatter.reset_scope_history();
                    query_batch_cleanup();
                }
            } else {
                let pssm = deref(pssm.as_ref())?;
                debug_assert!(pssm.pssm.query.is_some());
                let pssm_query = Arc::new(CUnassignedMember::get(&pssm.pssm.query, "CPssm::GetQuery()", "NCBI-ScoreMat::Pssm.query")?.clone());
                scope.add_top_level_seq_entry(&pssm_query, CObjectManager::kPriority_Default)?;

                let CSeq_entry::e_Seq(seq) = &*pssm_query else { return deref(None) };
                let sl = CSeq_loc::e_Whole(deref(seq.get_first_id())?.clone());
                let q = CBlastSearchQuery::new(Arc::new(sl), scope.clone())?;
                let mut query = CBlastQueryVector::new();
                query.add_query(Arc::new(q));

                let converged = self.do_iterations(args, &opts_hndl, &Arc::new(query), Some((**pssm).clone()), &db_adapter, &scope, &mut formatter)?;
                print_convergence(converged);
            }

            formatter.print_epilog(opt)?;
            formatter.check_output()?;

            if let Some(input) = &input {
                log_query_info(&mut self.m_UsageReport, input);
            }
            formatter.log_blast_search_info(&mut self.m_UsageReport)?;
        }
        Ok(None)
    }
}

impl CNcbiApplication for CPsiBlastApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CPsiBlastAppArgs::new()?;

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        match self.x_run(args) {
            Ok(Some(status)) => return Ok(status),
            Ok(None) => {}
            Err(e) => catch_all(&e, &mut status),
        }
        if !self.m_bah.get_messages().is_empty() {
            print_error_archive(args, &self.m_bah.get_messages());
        }
        let num_threads = self.x_args().get_num_threads() as i32;
        self.m_UsageReport.add_param(EUsageParams::eNumThreads, &num_threads);
        self.m_UsageReport.add_param(EUsageParams::eExitStatus, &status);
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CPsiBlastApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
