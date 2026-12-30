//! app/blast/tblastn_node: searches a part of the queries of tblastn, in a thread.
use ncbi_toolkit::serial::CUnassignedMember;
use ncbi_toolkit::STR;
use crate::algo::blast::api::blast_aux::CBlastAppDiagHandler;
use crate::algo::blast::api::blast_node::CBlastNode;
use crate::algo::blast::api::blast_node::CBlastNodeData;
use crate::algo::blast::api::blast_node::CBlastNodeMailbox;
use crate::algo::blast::api::blast_node::EMsgType;
use crate::algo::blast::api::blast_node::EState;
use crate::algo::blast::api::blast_node::send_msg;
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast::CPsiBlast;
use crate::algo::blast::api::psiblast_iteration::TSeqIds;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::api::sseqloc::CBlastSearchQuery;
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
use ncbi_toolkit::corelib::ncbiapp::get_arguments;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use std::sync::Arc;
use std::sync::Mutex;
use crate::algo::blast::blastinput::tblastn_args::CTblastnAppArgs;

pub struct CTblastnNode {
    m_Data: CBlastNodeData,
    /// The queries. The original makes the command line arguments with them in the constructor; here `main` does, as they
    /// can't move to another thread.
    m_Input: Mutex<string>,
    m_Output: COutputStrStream,
}

impl CTblastnNode {
    pub fn new(node_num: i32, args: Arc<CArgs>, bah: Arc<CBlastAppDiagHandler>, input: string, query_index: i32, num_queries: i32, mailbox: Option<Arc<CBlastNodeMailbox>>) -> Arc<Self> {
        let node = Arc::new(CTblastnNode {
            m_Data: CBlastNodeData::new(node_num, args, bah, query_index, num_queries, mailbox),
            m_Input: Mutex::new(input),
            m_Output: COutputStrStream::default(),
        });
        node.set_state(EState::eInitialized);
        send_msg(node.clone(), EMsgType::eRunRequest);
        node
    }

    /// The try block of `Main`. None: it returned before the end
    fn x_main(&self) -> Result<Option<()>, CException> {
        let bah = self.get_diag_handler();
        let args: &CArgs = self.get_args();
        let input_is_empty = self.m_Input.lock().unwrap_or_else(|e| e.into_inner()).is_empty();
        let mut node_args = CTblastnAppArgs::new_node(std::mem::take(&mut *self.m_Input.lock().unwrap_or_else(|e| e.into_inner())))?;
        let cmd_line_args = &mut node_args;
        let out = CNcbiOstream::new(Box::new(self.m_Output.clone()));

        let opts_hndl = if recover_search_strategy(args, cmd_line_args)? {
            cmd_line_args.set_options_for_saved_strategy(args)?
        } else {
            cmd_line_args.set_options(args)?
        };
        let opt = opts_hndl.set_options();

        let query_opts = cmd_line_args.get_query_options_args();
        let query_opts = query_opts.borrow();

        let db_args = cmd_line_args.get_blast_database_args();
        let db_args = db_args.borrow();
        // tblastn has the scope before the subjects, for the PSSM's query
        let (db_adapter, scope) = initialize_subject(&db_args, &opts_hndl, cmd_line_args.execute_remotely(), Some(CScope::new()))?;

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
            let input_stream = cmd_line_args.get_input_stream();
            if input_is_empty {
                err_post(eDiag_Warning, b"Query is Empty!");
                return Ok(None);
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
            outfile: &out,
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
            formatter.set_base_file(STR!(args.get(kArgOutput)?.as_string()?, "_", self.get_node_num().to_string()));
        }
        formatter.print_prolog()?;

        // Process the input
        if let Some(input) = &mut input {
            while !input.end() {
                query = Arc::new(input.get_next_seq_batch(&scope)?);
                let query_factory: Arc<dyn IQueryFactory> = Arc::new(CObjMgr_QueryFactory::from_query_vector(query.clone())?);

                save_search_strategy(args, &*cmd_line_args, Some(&*query_factory), &opts_hndl, None, 0)?;

                let results: CSearchResultSet = if cmd_line_args.execute_remotely() {
                    initialize_remote_blast(Some(&*query_factory), &db_args, &opts_hndl, cmd_line_args.get_client_id(), None)?.get_result_set()?
                } else {
                    let mut lcl_blast = CLocalBlast::from_adapter(query_factory.clone(), &opts_hndl, db_adapter.clone())?;
                    lcl_blast.set_number_of_threads(1);
                    let results = lcl_blast.run()?;
                    results
                };

                if fmt_args.archive_format_requested(args)? {
                    formatter.write_archive(&*query_factory, &opts_hndl, &results, 0, &bah.get_messages())?;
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
            self.set_queries_length(input.get_total_length_processed() as i32);
        } else {
            let pssm = deref(pssm.as_ref())?;
            save_search_strategy(args, &*cmd_line_args, None, &opts_hndl, Some(&**pssm), 0)?;

            let results: CSearchResultSet = if cmd_line_args.execute_remotely() {
                initialize_remote_blast(None, &db_args, &opts_hndl, cmd_line_args.get_client_id(), Some(&**pssm))?.get_result_set()?
            } else {
                let psi_opts = opts_hndl.dynamic_cast::<CPSIBlastOptionsHandle>();
                let mut psiblast = CPsiBlast::from_pssm((**pssm).clone(), db_adapter.clone(), psi_opts)?;
                psiblast.set_number_of_threads(1);
                psiblast.run()?
            };

            // There is no query factory here: with the archive format the original ends with the exception of the null pointer.
            let query_factory: Option<Arc<dyn IQueryFactory>> = None;
            if is_archive_format {
                formatter.write_archive(&*deref(query_factory)?, &opts_hndl, &results, 0, &bah.get_messages())?;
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
        Ok(Some(()))
    }
}

impl CBlastNode for CTblastnNode {
    fn data(&self) -> &CBlastNodeData {
        &self.m_Data
    }

    fn get_blast_results(&self, os: &CNcbiOstream) -> i32 {
        if self.get_state() == EState::eDone {
            let output = self.m_Output.0.lock().unwrap_or_else(|e| e.into_inner());
            if !output.is_empty() {
                os.write(&*output);
            }
            return self.get_status();
        }
        -1
    }

    fn main(self: Arc<Self>) {
        let mut status = BLAST_EXIT_SUCCESS;
        set_diag_post_prefix(self.get_node_id_str());

        self.set_state(EState::eRunning);
        self.set_data_loader_prefix();

        match self.x_main() {
            Ok(Some(())) => {}
            Ok(None) => return,
            Err(e) => catch_all(&e, &mut status),
        }

        self.set_status(status);
        if status == BLAST_EXIT_SUCCESS {
            self.set_state(EState::eDone);
            send_msg(self, EMsgType::ePostResult);
        } else {
            self.set_state(EState::eError);
            send_msg(self, EMsgType::eErrorExit);
        }
    }
}
