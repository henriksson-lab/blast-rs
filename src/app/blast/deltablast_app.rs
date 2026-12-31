//! app/blast/deltablast_app: DELTA-BLAST command line application
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::serial::CUnassignedMember;
use crate::algo::blast::api::blast_aux::{CBlastAppDiagHandler, CPSIDiagnosticsRequest};
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet};
use crate::algo::blast::api::blast_usage_report::CBlastUsageReport;
use crate::algo::blast::api::blast_usage_report::EUsageParams;
use crate::algo::blast::api::deltablast::CDeltaBlast;
use crate::algo::blast::api::deltablast_options::CDeltaBlastOptionsHandle;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast::CPsiBlast;
use crate::algo::blast::api::psiblast::psi_blast_compute_pssm_from_alignment;
use crate::algo::blast::api::psiblast_iteration::CPsiBlastIterationState;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::api::version::{blast_version_print, version_info_print};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::CBlastInput;
use crate::algo::blast::blastinput::blast_input::CBlastInputSourceConfig;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::core::blast_psi::psi_diagnostics_request_new_ex;
use crate::algo::blast::format::blast_format::CBlastFormat;
use crate::algo::blast::format::blast_format::SCommonArgs;
use crate::algo::blast::format::blast_format::SSearchArgs;
use crate::algo::blast::format::blast_format::kNoIteration;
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
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::serial::objistrasnb::eFNP_Default;
use ncbi_toolkit::serial::objostrasn::CObjectOStreamAsn;
use std::rc::Rc;
use std::sync::Arc;
use std::time::Instant;
use crate::algo::blast::blastinput::deltablast_args::CDeltaBlastAppArgs;

struct CDeltaBlastApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CDeltaBlastAppArgs>,
    /// Ancillary results for the previously executed PSI-BLAST iteration
    m_AncillaryData: Option<Arc<CBlastAncillaryData>>,
    m_bah: Arc<CBlastAppDiagHandler>,
    m_UsageReport: CBlastUsageReport,
    m_StopWatch: Instant,
}

impl Drop for CDeltaBlastApp {
    fn drop(&mut self) {
        self.m_UsageReport.add_param(EUsageParams::eRunTime, &self.m_StopWatch.elapsed().as_secs_f64());
    }
}

/// Add sequence title from scope to PSSM's query
fn s_add_seq_title_to_pssm(pssm: &mut CPssmWithParameters, query_batch: &CBlastQueryVector, scope: &CScope) -> Result<(), CException> {
    let query_id = deref(query_batch.get_blast_search_query(0).get_query_id())?;

    let bhandle = deref(scope.get_bioseq_handle(query_id)?)?;
    let scope_bioseq = bhandle.get_complete_bioseq()?;

    if let Some(descr) = &scope_bioseq.descr {
        let CSeq_entry::e_Seq(pssm_bioseq) = deref(pssm.pssm.query.as_mut())? else { return deref(None) };
        pssm_bioseq.descr.get_or_insert_default().extend(descr.iter().cloned());
    }
    Ok(())
}

/// Add sequence data to pssm query
fn s_add_seq_data_to_pssm(pssm: &mut CPssmWithParameters, query_batch: &CBlastQueryVector, scope: &CScope) -> Result<(), CException> {
    let query_id = deref(query_batch.get_blast_search_query(0).get_query_id())?;
    let CSeq_entry::e_Seq(seq) = deref(pssm.pssm.query.as_mut())? else { return deref(None) };

    // first make sure that query id and pssm query id are the same
    if !deref(seq.get_first_id())?.r#match(query_id) {
        NCBI_THROW!(CException, eInvalid, "Query and PSSM sequence ids do not match");
    }

    let bhandle = deref(scope.get_bioseq_handle(query_id)?)?;
    let scope_bioseq = bhandle.get_complete_bioseq()?;

    // set sequence data only if query bioseq has them and pssm does not
    if scope_bioseq.inst.seq_data.is_some() && seq.inst.seq_data.is_none() {
        seq.inst.seq_data = scope_bioseq.inst.seq_data.clone();
    }
    Ok(())
}

impl CDeltaBlastApp {
    fn new() -> Result<Self, CException> {
        let mut app = CDeltaBlastApp {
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

    fn x_args(&mut self) -> &mut CDeltaBlastAppArgs {
        self.m_CmdLineArgs.as_mut().expect("Init was called")
    }

    fn save_pssm_to_file(&mut self, pssm: Option<&CPssmWithParameters>) -> Result<(), CException> {
        let Some(pssm) = pssm else {
            return Ok(());
        };
        if self.x_args().save_checkpoint() {
            let mut os = CObjectOStreamAsn::new(eFNP_Default);
            os.write(pssm)?;
            deref(self.x_args().get_checkpoint_stream())?.write(os.into_bytes());
        }

        if self.x_args().save_ascii_pssm() {
            if self.m_AncillaryData.is_none() {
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
        set_diag_post_prefix(b"deltablast");
        set_diag_handler(self.m_bah.clone());

        /*** Get the BLAST options ***/
        recover_search_strategy(args, self.x_args())?;
        let opts_hndl = self.x_args().set_options(args)?;
        let opt = opts_hndl.set_options();

        /*** Initialize the database/subject ***/
        let db_args = self.x_args().get_blast_database_args();
        let remote = self.x_args().execute_remotely();
        let (db_adapter, scope) = initialize_subject(&db_args.borrow(), &opts_hndl, remote, None)?;

        /*** Get the query sequence(s) ***/
        let query_opts = self.x_args().get_query_options_args();
        let query_opts = query_opts.borrow();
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
        let mut query_batch_size = self.x_args().get_query_batch_size()?;
        if self.x_args().get_number_of_psi_blast_iterations() > 1 || self.x_args().execute_remotely() {
            query_batch_size = 1;
        }
        let mut input = CBlastInput::new(Box::new(fasta), query_batch_size);

        // set up CDD database
        let domain_database = deref(self.x_args().get_domain_database())?;
        let domain_db_adapter = Rc::new(CLocalDbAdapter::from_database(&domain_database));

        // domain database does not need to be loaded into scope unless domain hits are requested
        let show_domain_hits = self.x_args().get_show_domain_hits();
        if show_domain_hits {
            let seqdb = Arc::new(CSeqDB::new(domain_db_adapter.get_database_name(), ESeqType::eProtein, None, None)?);
            scope.add_data_loader(&register_om_data_loader(seqdb)?, CBlastDatabaseArgs::kSubjectsDataLoaderPriority - 1)?;
        }

        {
            /*** Get the formatting options ***/
            let fmt_args = self.x_args().get_formatting_args();
            let fmt_args = fmt_args.borrow();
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
                domain_db_adapter: if show_domain_hits { Some(&*domain_db_adapter) } else { None },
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

            /*** Process the input ***/
            while !input.end() {
                let query_batch = Arc::new(input.get_next_seq_batch(&scope)?);
                let queries: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(query_batch.clone())?);

                save_search_strategy(args, &*self.x_args(), Some(&*queries), &opts_hndl, None, 0)?;

                let results: CSearchResultSet;
                let mut domain_results: Option<Rc<CSearchResultSet>> = None;
                let mut pssm: Option<CPssmWithParameters>;

                if self.x_args().execute_remotely() {
                    let client_id = self.x_args().get_client_id().clone();
                    let mut rmt_blast = initialize_remote_blast(Some(&*queries), &db_args.borrow(), &opts_hndl, &client_id, None)?;
                    results = rmt_blast.get_result_set()?;
                    pssm = rmt_blast.get_pssm()?.cloned();
                } else {
                    let delta_opts = opts_hndl.dynamic_cast::<CDeltaBlastOptionsHandle>().map(|_| Arc::new(CDeltaBlastOptionsHandle::from_options(opts_hndl.set_options().clone())));
                    let mut deltablast = CDeltaBlast::new(queries.clone(), db_adapter.clone(), domain_db_adapter.clone(), delta_opts, None)?;
                    deltablast.set_number_of_threads(self.x_args().get_num_threads());
                    results = deltablast.run()?;
                    if let Some(r) = deltablast.get_domain_results() {
                        domain_results = Some(r.clone());
                    }
                    pssm = Some(deltablast.get_pssm(0)?.clone());
                }

                // deltablast computed pssm does not have query title, so it must be added if pssm is requested
                if self.x_args().save_checkpoint() || fmt_args.get_formatted_output_choice() == eArchiveFormat {
                    s_add_seq_title_to_pssm(deref(pssm.as_mut())?, &query_batch, &scope)?;
                }

                // remote blast remves sequence data from pssm for known ids the data must be added if pssm is requested
                // after remote search
                if self.x_args().execute_remotely() && (self.x_args().save_checkpoint() || self.x_args().save_ascii_pssm()) {
                    s_add_seq_data_to_pssm(deref(pssm.as_mut())?, &query_batch, &scope)?;
                }

                // only one iteration
                if self.x_args().get_number_of_psi_blast_iterations() == 1 {
                    self.save_pssm_to_file(pssm.as_ref())?;

                    if fmt_args.archive_format_requested(args)? {
                        formatter.write_archive(&*queries, &opts_hndl, &results, 0, &self.m_bah.get_messages())?;
                        self.m_bah.reset_messages();
                    } else {
                        blast_formatter_pre_fetch_sequence_data(&results, &scope, fmt_args.get_formatted_output_choice())?;
                        if show_domain_hits {
                            blast_formatter_pre_fetch_sequence_data(deref(domain_results.as_deref())?, &scope, fmt_args.get_formatted_output_choice())?;
                        }
                        for (i, result) in results.iter().enumerate() {
                            if show_domain_hits {
                                let domain = deref(domain_results.as_deref())?;
                                formatter.print_one_result_set(domain.at(i), &query_batch, kNoIteration, &TSeqIds::new(), true)?;
                            }
                            formatter.print_one_result_set(result, &query_batch, kNoIteration, &TSeqIds::new(), false)?;
                        }
                    }

                    if self.x_args().get_save_last_pssm() {
                        let query_bioseq = s_get_pssm_query(deref(pssm.as_ref())?)?;
                        let res = results.at(0);
                        let psi_opts = deref(opts_hndl.dynamic_cast::<CPSIBlastOptionsHandle>())?;
                        let pssm = self.compute_pssm_for_next_psi_blast_iteration(query_bioseq, deref(res.get_seq_align())?, psi_opts, &scope, res.get_ancillary_data().cloned())?;
                        self.save_pssm_to_file(Some(&pssm))?;
                    }
                } else {
                    // print domain search results if requested; query_batch_size == 1 if number of iterations > 1
                    self.save_pssm_to_file(pssm.as_ref())?;

                    if show_domain_hits {
                        for result in deref(domain_results.as_deref())?.iter() {
                            formatter.print_one_result_set(result, &query_batch, kNoIteration, &TSeqIds::new(), true)?;
                        }
                    }

                    // use pssm variable here, because it will contains query for both remote and local databases
                    let query_bioseq = s_get_pssm_query(deref(pssm.as_ref())?)?;

                    let retval = self.do_psi_blast_iterations(&opts_hndl, &query_batch, &query_bioseq, results, &db_adapter, &scope, &mut formatter)?;

                    if retval && !fmt_args.has_structured_output_format() && fmt_args.get_formatted_output_choice() != eArchiveFormat {
                        out_stream.write("\nSearch has CONVERGED!\n");
                    }

                    // Reset for next query sequence.
                    self.m_AncillaryData = None;
                }
                formatter.check_output()?;

                formatter.reset_scope_history();
                query_batch_cleanup();
            }

            // finish up
            formatter.print_epilog(opt)?;
            formatter.check_output()?;

            log_query_info(&mut self.m_UsageReport, &input);
            formatter.log_blast_search_info(&mut self.m_UsageReport)?;
        }
        Ok(None)
    }

    /// Do PSI-BLAST iterations after the first DELTA-BLAST one
    fn do_psi_blast_iterations(
        &mut self,
        opts_hndl: &Arc<CBlastOptionsHandle>,
        query: &Arc<CBlastQueryVector>,
        query_bioseq: &Arc<CBioseq>,
        mut results: CSearchResultSet,
        db_adapter: &Rc<CLocalDbAdapter>,
        scope: &CScope,
        formatter: &mut CBlastFormat,
    ) -> Result<bool, CException> {
        let mut converged = false;

        let kNumIterations = self.x_args().get_number_of_psi_blast_iterations();

        let mut itr = CPsiBlastIterationState::new(kNumIterations as u32);
        let psi_opts = deref(opts_hndl.dynamic_cast::<CPSIBlastOptionsHandle>())?;
        let mut psiblast: Option<CPsiBlast> = None;

        let query_factory = CObjMgr_QueryFactory::from_query_vector(query.clone())?;
        let format_type = self.x_args().get_formatting_args().borrow().get_formatted_output_choice();
        let num_threads = self.x_args().get_num_threads();

        blast_formatter_pre_fetch_sequence_data(&results, scope, format_type)?;
        if format_type == eArchiveFormat {
            formatter.write_archive(&query_factory, opts_hndl, &results, itr.get_iteration_number(), &self.m_bah.get_messages())?;
            self.m_bah.reset_messages();
        } else {
            for result in results.iter() {
                formatter.print_one_result_set(result, query, itr.get_iteration_number(), itr.get_previously_found_seq_ids(), false)?;
            }
        }
        // FIXME: what if there are no results!?!

        let results_1st_query = results.at(0).clone();
        if !results_1st_query.has_alignments() {
            return Ok(false);
        }

        let mut aln = deref(results_1st_query.get_seq_align())?;
        let ids = CPsiBlastIterationState::get_seq_ids(&aln, opts_hndl)?;
        itr.advance(ids)?;

        while itr.is_active() {
            let pssm = self.compute_pssm_for_next_psi_blast_iteration(query_bioseq.clone(), aln.clone(), psi_opts, scope, results.at(0).get_ancillary_data().cloned())?;

            match &mut psiblast {
                None => psiblast = Some(CPsiBlast::from_pssm(pssm, db_adapter.clone(), Some(psi_opts))?),
                Some(psiblast) => psiblast.set_pssm(pssm)?,
            }
            let psiblast = deref(psiblast.as_mut())?;

            self.save_pssm_to_file(psiblast.get_pssm())?;

            psiblast.set_number_of_threads(num_threads);
            results = psiblast.run()?;

            blast_formatter_pre_fetch_sequence_data(&results, scope, format_type)?;
            if format_type == eArchiveFormat {
                formatter.write_archive_pssm(deref(psiblast.get_pssm())?, opts_hndl, &results, itr.get_iteration_number(), &[])?;
            } else {
                for result in results.iter() {
                    formatter.print_one_result_set(result, query, itr.get_iteration_number(), itr.get_previously_found_seq_ids(), false)?;
                }
            }

            let results_1st_query = results.at(0);
            if !results_1st_query.has_alignments() {
                break;
            }

            aln = deref(results_1st_query.get_seq_align())?;
            let new_ids = CPsiBlastIterationState::get_seq_ids(&aln, opts_hndl)?;
            itr.advance(new_ids)?;
        }
        if itr.has_converged() {
            converged = true;
        }

        if self.x_args().get_save_last_pssm() {
            // the ancillary data are those of the first search, as in the original
            let pssm = self.compute_pssm_for_next_psi_blast_iteration(query_bioseq.clone(), aln, psi_opts, scope, results_1st_query.get_ancillary_data().cloned())?;
            self.save_pssm_to_file(Some(&pssm))?;
        }

        Ok(converged)
    }

    fn compute_pssm_for_next_psi_blast_iteration(&mut self, bioseq: Arc<CBioseq>, sset: Arc<CSeq_align_set>, opts_handle: &CPSIBlastOptionsHandle, scope: &CScope, ancillary_data: Option<Arc<CBlastAncillaryData>>) -> Result<CPssmWithParameters, CException> {
        let diags = unsafe { CPSIDiagnosticsRequest::new(psi_diagnostics_request_new_ex(self.x_args().save_ascii_pssm() as u8)) };
        self.m_AncillaryData = ancillary_data;
        psi_blast_compute_pssm_from_alignment(bioseq, sset, scope, opts_handle, deref(self.m_AncillaryData.as_ref())?, unsafe { diags.get().as_ref() })
    }
}

/// `&pssm->GetQuery().GetSeq()`
fn s_get_pssm_query(pssm: &CPssmWithParameters) -> Result<Arc<CBioseq>, CException> {
    let CSeq_entry::e_Seq(seq) = CUnassignedMember::get(&pssm.pssm.query, "CPssm::GetQuery()", "NCBI-ScoreMat::Pssm.query")? else { return deref(None) };
    Ok(Arc::new((*seq).clone()))
}

impl CNcbiApplication for CDeltaBlastApp {
    fn get_version(&self) -> string {
        blast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        // formulate command line arguments
        let args = CDeltaBlastAppArgs::new()?;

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
        let mut app = ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CDeltaBlastApp::new());
        app_main(&mut app)
    };
    std::process::exit(status);
}
