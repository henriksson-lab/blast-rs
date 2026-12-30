//! app/igblast/igblastn_app: IGBLASTN command line multithreaded application
//!
//! The worker threads search batches of queries, and one thread prints the results in order; here this is the main
//! thread. Each worker has its own `CIgBlastnAppArgs`, while in the original they share one behind a mutex.
//! Queries from SRA (`-sra`) need the feature `vdb`; without it they give an error.
#![allow(non_camel_case_types, non_upper_case_globals, non_snake_case)]
use super::igblast_types::*;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::CSearchResultSet;
use crate::algo::blast::api::blast_types::EResultType;
use crate::algo::blast::api::blast_usage_report::{CBlastUsageReport, EUsageParams};
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::api::uniform_search::{CSearchDatabase, EMoleculeType};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_fasta_input::CBlastFastaInputSource;
use crate::algo::blast::blastinput::blast_input::{CBlastInputSource, CBlastInput, CBlastInputSourceConfig};
use crate::algo::blast::blastinput::blast_scope_src::SDataLoaderConfig;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::blastinput::igblastn_args::CIgBlastnAppArgs;
use crate::algo::blast::format::blast_format::{CBlastFormat, SClone, SCommonArgs, SSearchArgs};
use crate::algo::blast::igblast::igblast::{CIgBlast, CIgBlastOptions, TIgBlastResultSet, igblast_version_print};
use crate::app::blast::blast_app_util::*;
use ncbi_toolkit::corelib::ncbiapp::{CAppSetup, CNcbiApplication, app_main};
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgs};
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::ncbithr::CThread;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::{CAlignFormatUtil, snprintf_double};
use ncbi_toolkit::STR;
use std::collections::BTreeMap;
use std::rc::Rc;
use std::sync::{Arc, Condvar, Mutex};

/// The fields of the AIRR format. Those that begin with "c_" are only there with a database of C genes.
const kAirrFields: &str = "sequence_id sequence sequence_aa locus stop_codon vj_in_frame v_frameshift productive rev_comp complete_vdj d_frame \
v_call d_call j_call c_call sequence_alignment germline_alignment sequence_alignment_aa germline_alignment_aa \
v_alignment_start v_alignment_end d_alignment_start d_alignment_end j_alignment_start j_alignment_end c_alignment_start c_alignment_end \
v_sequence_alignment v_sequence_alignment_aa v_germline_alignment v_germline_alignment_aa \
d_sequence_alignment d_sequence_alignment_aa d_germline_alignment d_germline_alignment_aa \
j_sequence_alignment j_sequence_alignment_aa j_germline_alignment j_germline_alignment_aa \
c_sequence_alignment c_sequence_alignment_aa c_germline_alignment c_germline_alignment_aa \
fwr1 fwr1_aa cdr1 cdr1_aa fwr2 fwr2_aa cdr2 cdr2_aa fwr3 fwr3_aa fwr4 fwr4_aa cdr3 cdr3_aa \
junction junction_length junction_aa junction_aa_length \
v_score d_score j_score c_score v_cigar d_cigar j_cigar c_cigar v_support d_support j_support c_support v_identity d_identity j_identity c_identity \
v_sequence_start v_sequence_end v_germline_start v_germline_end d_sequence_start d_sequence_end d_germline_start d_germline_end \
j_sequence_start j_sequence_end j_germline_start j_germline_end c_sequence_start c_sequence_end c_germline_start c_germline_end \
fwr1_start fwr1_end cdr1_start cdr1_end fwr2_start fwr2_end cdr2_start cdr2_end fwr3_start fwr3_end fwr4_start fwr4_end cdr3_start cdr3_end \
np1 np1_length np2 np2_length";

/// The results of a batch, for the formatter
struct CIgBlastContext {
    m_queries: Arc<CBlastQueryVector>,
    m_results: TIgBlastResultSet,
    m_scope: CScope,
}
// The worker that made the context keeps nothing of it.
unsafe impl Send for CIgBlastContext {}

/// The queries, used by one worker at a time
struct SInput {
    m_input: CBlastInput,
    /// total number of batches in output
    m_max_batch: i32,
}
unsafe impl Send for SInput {}

struct SOutput {
    m_all_results: BTreeMap<i32, CIgBlastContext>,
    m_run_thread_count: usize,
}

/// What the threads share
struct SShared {
    m_Input: Mutex<SInput>,
    m_Output: Mutex<SOutput>,
    m_new_batch_done: Condvar,
}

/// `CSignal::Raise(CSignal::eSignal_SEGV)`
fn s_raise_segv() {
    // Rust's handler would only return.
    unsafe {
        libc::signal(libc::SIGSEGV, libc::SIG_DFL);
        libc::raise(libc::SIGSEGV);
    }
}

fn s_report_exception(e: &CException, batch_number: i32) {
    let thm_tid = CThread::get_self();
    let what = if e.is_std() { STR!("EXCEPTION: ", e.what()) } else { STR!("CEXCEPTION: ", e.get_text()) };
    eprintln!("WORKER: T{thm_tid} BATCH # {batch_number} {}", String::from_utf8_lossy(&what));
}

/// WORKER: `CIgWorker`
struct CIgWorker<'a> {
    m_Shared: &'a SShared,
    m_args: &'a CArgs,
}

impl CIgWorker<'_> {
    fn main(&self) {
        let mut current_batch_number = 0;
        if let Err(e) = self.x_main(&mut current_batch_number) {
            s_report_exception(&e, current_batch_number);
            if e.is_std() {
                s_raise_segv();
            }
        }
    }

    fn x_main(&self, current_batch_number: &mut i32) -> Result<(), CException> {
        let mut cmd_line_args = CIgBlastnAppArgs::new();
        // main search cycle
        let mut done_fasta_input = false;
        while !done_fasta_input {
            let scope = CScope::new();
            // The original takes the IgBLAST options before `SetOptions` makes new ones that are the same.
            let l_opts_hndl = cmd_line_args.set_options(self.m_args)?;
            let l_ig_opts = cmd_line_args.get_ig_blast_options();
            let l_ig_opts = deref(l_ig_opts.as_ref())?;
            let l_db_args = cmd_line_args.get_blast_database_args();
            // only with `-remote`, unlike in the original
            let mut db_is_remote = false;
            let l_blastdb = if s_is_without_db(&l_db_args.borrow()) {
                s_db(l_ig_opts, 0)?.clone()
            } else {
                db_is_remote = cmd_line_args.execute_remotely();
                initialize_subject(&l_db_args.borrow(), &l_opts_hndl, db_is_remote, Some(scope.clone()))?.0
            };
            cmd_line_args.add_ig_sequence_scope(&scope);

            // STEP #0 -- get access
            let query = {
                let mut input = self.m_Shared.m_Input.lock().unwrap_or_else(|e| e.into_inner());
                // STEP #1 -- if input finished, exit
                if input.m_input.end() {
                    break; // other threads did all other chunks
                }
                // STEP #2.A -- next batch obtained from input
                let query = Arc::new(input.m_input.get_next_seq_batch(&scope)?);
                // STEP #2.B -- increase total number of batches in output
                *current_batch_number = input.m_max_batch;
                input.m_max_batch += 1;
                // STEP #3 -- check if exit in next loop.
                done_fasta_input = input.m_input.end(); // will exit if nothing left
                query
            };

            // STEP #4 -- RUN SEARCH
            let results = if db_is_remote {
                let l_db_args = l_db_args.borrow();
                CIgBlast::new_remote(query.clone(), l_db_args.get_search_database(), l_db_args.get_subjects(None), l_opts_hndl, l_ig_opts.clone(), scope.clone())?.run()?
            } else {
                let mut lcl_blast = CIgBlast::new(query.clone(), l_blastdb, l_opts_hndl, l_ig_opts.clone(), scope.clone())?;
                lcl_blast.set_number_of_threads(1 /* one thread only */);
                lcl_blast.run()?
            };

            // STEP #5 -- STORE RESULTS IN MAIN STORAGE
            let one_context = CIgBlastContext { m_queries: query, m_results: results, m_scope: scope };
            // STEP #6 -- NOTIFY FORMATTER FOR NEW RESULTS
            self.m_Shared.m_Output.lock().unwrap_or_else(|e| e.into_inner()).m_all_results.insert(*current_batch_number, one_context);
            self.m_Shared.m_new_batch_done.notify_one();
        }
        Ok(())
    }
}

impl Drop for CIgWorker<'_> {
    /// `OnExit`
    fn drop(&mut self) {
        self.m_Shared.m_Output.lock().unwrap_or_else(|e| e.into_inner()).m_run_thread_count -= 1;
        self.m_Shared.m_new_batch_done.notify_one();
    }
}

/// Whether only the databases of germline genes are searched
fn s_is_without_db(db_args: &CBlastDatabaseArgs) -> bool {
    db_args.get_database_name().is_empty() && db_args.get_subjects(None).is_none()
}

fn s_db(ig_opts: &CIgBlastOptions, i: usize) -> Result<&Rc<CLocalDbAdapter>, CException> {
    deref(ig_opts.m_Db[i].as_ref())
}

/// The names of the databases of V, D and J genes
fn s_vdj_names(ig_opts: &CIgBlastOptions) -> Result<string, CException> {
    let name = |i| s_db(ig_opts, i).map(|db| db.get_database_name());
    Ok(STR!(name(0)?, " ", name(1)?, " ", name(2)?))
}

/// FORMATTER: `CIgFormatter`
struct CIgFormatter<'a> {
    m_Shared: &'a SShared,
    m_CmdLineArgs: &'a CIgBlastnAppArgs,
    m_opts_hndl: &'a Arc<CBlastOptionsHandle>,
    m_total_input: i32,
    m_Clone: CloneInfo,
}

impl CIgFormatter<'_> {
    fn main(&mut self) {
        let mut waiting_batch_number = 0;
        if let Err(e) = self.x_main(&mut waiting_batch_number) {
            s_report_exception(&e, waiting_batch_number);
            s_raise_segv();
        }
    }

    fn x_main(&mut self, waiting_batch_number: &mut i32) -> Result<(), CException> {
        // INIT PART
        let cmd_line_args = self.m_CmdLineArgs;
        let l_db_args = cmd_line_args.get_blast_database_args();
        let l_db_args = l_db_args.borrow();
        let is_megablast = cmd_line_args.get_task() == b"megablast";
        let l_ig_opts = cmd_line_args.get_ig_blast_options();
        let mut l_ig_opts = (**deref(l_ig_opts.as_ref())?).clone();
        let l_fmt_args = cmd_line_args.get_formatting_args();
        let l_fmt_args = l_fmt_args.borrow();
        let mut l_full_db_list = s_vdj_names(&l_ig_opts)?;
        if !s_is_without_db(&l_db_args) && cmd_line_args.execute_remotely() {
            l_full_db_list = l_db_args.get_database_name().clone();
        } else {
            if !s_is_without_db(&l_db_args) {
                l_full_db_list = STR!(l_full_db_list, " ", l_db_args.get_database_name());
            }
            if let Some(db) = &l_ig_opts.m_Db[4] {
                l_full_db_list = STR!(l_full_db_list, " ", db.get_database_name());
            }
        }
        let l_sdb = CSearchDatabase::new(&l_full_db_list, EMoleculeType::eBlastDbIsNucleotide);
        let l_blastdb_full = CLocalDbAdapter::from_database(&l_sdb);
        let l_blastdb = s_db(&l_ig_opts, 0)?.clone();
        let mut l_num_alignments = 0;
        if !l_db_args.get_database_name().is_empty() {
            l_num_alignments = l_fmt_args.get_num_alignments() as i32;
        }
        let l_query_opts = cmd_line_args.get_query_options_args();
        let output_choice = l_fmt_args.get_formatted_output_choice();
        let out_stream = cmd_line_args.get_output_stream();

        if (output_choice == eFlatQueryAnchoredIdentities || output_choice == eFlatQueryAnchoredNoIdentities) && !l_blastdb_full.get_database_name().is_empty() {
            let db_info = CAlignFormatUtil::get_blast_db_info(&l_full_db_list, l_ig_opts.m_IsProtein, -1, false)?;
            CAlignFormatUtil::print_db_report(&db_info, 68, &out_stream, true)?;
        }

        // HEADER - END
        let l_opt = self.m_opts_hndl.set_options();
        let filter_algo = l_blastdb.get_filtering_algorithm()?;
        let has_c = l_ig_opts.m_Db[4].is_some();
        l_ig_opts.m_AirrField.extend(kAirrFields.split_ascii_whitespace().filter(|f| has_c || !f.starts_with("c_")).map(string::from));
        let l_ig_opts = Rc::new(l_ig_opts);

        let mut align_index = 0;
        loop {
            // STEP A try to get next ready batch
            let context = {
                let mut output = self.m_Shared.m_Output.lock().unwrap_or_else(|e| e.into_inner());
                loop {
                    if let Some(context) = output.m_all_results.remove(waiting_batch_number) {
                        break Some(context);
                    }
                    if output.m_run_thread_count == 0 {
                        // workers are NOT running, no new batches
                        break None;
                    }
                    // STEP B: some threads are running
                    output = self.m_Shared.m_new_batch_done.wait(output).unwrap_or_else(|e| e.into_inner());
                }
            };
            let Some(CIgBlastContext { m_queries: query, m_results: mut results, m_scope: scope }) = context else { break };
            *waiting_batch_number += 1; // got a batch

            let common = SCommonArgs {
                options: l_opt,
                format_type: output_choice,
                believe_query: l_query_opts.borrow().get_parse_deflines(),
                outfile: &out_stream,
                num_summary: l_fmt_args.get_num_descriptions() as i32,
                num_alignments: l_num_alignments,
                scope: &scope,
                show_gi: l_fmt_args.show_gis(),
                is_html: l_fmt_args.display_html_output(),
                is_remote_search: false,
                custom_output_format: l_fmt_args.get_custom_output_format_spec(),
                cmdline: b"",
            };
            let search = SSearchArgs {
                matrix_name: l_opt.get_matrix_name(),
                qgencode: l_opt.get_query_genetic_code(),
                dbgencode: l_opt.get_db_genetic_code(),
                use_sum_statistics: l_opt.get_sum_statistics_mode(),
                dbfilt_algorithm: filter_algo,
                is_megablast,
                is_indexed: l_opt.get_mb_index_loaded(),
                ig_opts: Some(&l_ig_opts),
                ..Default::default()
            };
            let mut fmt = CBlastFormat::new(common, &l_blastdb_full, search)?;

            ig_blast_formatter_pre_fetch(&results, &scope, output_choice)?;

            for ig_result in &mut results {
                let mut clone_info = SClone::default();
                fmt.print_one_ig_result_set(ig_result, &query, &mut clone_info, true, align_index == 0, -1)?;
                align_index += 1;
                self.m_total_input += 1;
                if !clone_info.na.is_empty() && !clone_info.aa.is_empty() {
                    self.x_add_clone(clone_info);
                }
            }
        }
        Ok(())
    }

    fn x_add_clone(&mut self, clone_info: SClone) {
        let SClone { na, chain_type, aa, v_gene, d_gene, j_gene, seqid, identity, productive, .. } = clone_info;
        self.m_Clone
            .entry(SCloneNuc { na, chain_type, v_gene, d_gene, j_gene })
            .or_default()
            .entry(SAaStatus { aa, productive })
            .and_modify(|info| {
                if identity < info.min_identity {
                    info.min_identity = identity;
                }
                if identity > info.max_identity {
                    info.max_identity = identity;
                }
                info.total_identity += identity;
                info.count += 1;
                info.all_seqid = STR!(info.all_seqid, ",", seqid);
            })
            .or_insert_with(|| SAaInfo { count: 1, all_seqid: seqid.clone(), seqid: seqid.clone(), min_identity: identity, max_identity: identity, total_identity: identity });
    }
}

/// `BlastFormatter_PreFetchSequenceData` for the results of IgBLAST
pub(super) fn ig_blast_formatter_pre_fetch(results: &TIgBlastResultSet, scope: &CScope, format_type: EOutputFormat) -> Result<(), CException> {
    let mut set = CSearchResultSet::with_type(EResultType::eDatabaseSearch);
    for result in results {
        set.push_back((**result).clone());
    }
    blast_formatter_pre_fetch_sequence_data(&set, scope, format_type)
}

/// `out << std::setprecision(3) << value`
fn s_precision3(value: f64) -> string {
    snprintf_double(c"%.3g", value)
}

/// The summary of clonotypes
fn s_print_clonotypes(outfile: &CNcbiOstream, clone_info: &CloneInfo, total_input: i32, is_protein: bool, num_clonotype: i32) {
    // sort by clone abundance
    let mut map_vec: Vec<(&SCloneNuc, &AaMap)> = clone_info.iter().collect();
    map_vec.sort_by_key(|c| std::cmp::Reverse(x_total_count(c.1)));

    let total_elements: i32 = map_vec.iter().map(|c| x_total_count(c.1)).sum();
    let total_unique_clones: usize = map_vec.iter().map(|c| c.1.len()).sum();

    outfile.write(format!("\nTotal queries = {total_input}\n"));
    outfile.write(format!("Total identifiable CDR3 = {total_elements}\n"));
    outfile.write(format!("Total unique clonotypes = {total_unique_clones}\n"));
    outfile.write("\n");
    if is_protein || total_elements <= 1 {
        return;
    }

    let frequency = |info: &SAaInfo| s_precision3(info.count as f64 / total_elements as f64 * 100.0);
    // the clonotype identifier: with a letter if there are several proteins
    let clone_name = |count: usize, aa_map: &AaMap, aa_count: usize| {
        let mut name = (count + 1).to_string().into_bytes();
        if aa_map.len() > 1 {
            // 4x4 possibility = 16. The original reads beyond the end if there are more.
            name.push(b"abcdefghijklmnop".get(aa_count).copied().unwrap_or(0));
        }
        name
    };
    let shown = || map_vec.iter().enumerate().take(num_clonotype.max(0) as usize);

    outfile.write("\n#Clonotype summary.  A particular clonotype includes any V(D)J rearrangements that have the same germline V(D)J gene segments, the same productive/non-productive status and the same CDR3 nucleotide as well as amino sequence (Those having the same CDR3 nucleotide but different amino acid sequence or productive/non-productive status due to frameshift in V or J gene are assigned to a different clonotype.  However, their clonotype identifers share the same prefix, for example, 6a, 6b).  Fields (tab-delimited) are clonotype identifier, representative query sequence name, count, frequency (%), CDR3 nucleotide sequence, CDR3 amino acid sequence, productive status, chain type, V gene, D gene, J gene\n\n");
    for (count, (nuc, aa_map)) in shown() {
        for (aa_count, (status, info)) in aa_map.iter().enumerate() {
            outfile.write(STR!(
                clone_name(count, aa_map, aa_count), "\t",
                info.seqid, "\t",
                info.count.to_string(), "\t",
                frequency(info), "\t",
                nuc.na, "\t",
                status.aa, "\t",
                status.productive, "\t",
                nuc.chain_type, "\t",
                nuc.v_gene, "\t",
                nuc.d_gene, "\t",
                nuc.j_gene, "\t\n"
            ));
        }
    }

    outfile.write("\n#All query sequences grouped by clonotypes.  Fields (tab-delimited) are clonotype identifier, count, frequency (%), min similarity to top germline V gene (%), max similarity to top germline V gene (%), average similarity to top germline V gene (%), query sequence name (multiple names are separated by a comma if applicable)\n\n");
    for (count, (_, aa_map)) in shown() {
        for (aa_count, info) in aa_map.values().enumerate() {
            outfile.write(STR!(
                clone_name(count, aa_map, aa_count), "\t",
                info.count.to_string(), "\t",
                frequency(info), "\t",
                s_precision3(info.min_identity * 100.0), "\t",
                s_precision3(info.max_identity * 100.0), "\t",
                s_precision3(info.total_identity / info.count as f64 * 100.0), "\t",
                info.all_seqid, "\t\n"
            ));
        }
    }
}

struct CIgBlastnApp {
    /// This application's command line args
    m_CmdLineArgs: Option<CIgBlastnAppArgs>,
    m_UsageReport: CBlastUsageReport,
}

/// What `Run` logs at its end
#[derive(Default)]
struct SLog {
    db_v: string,
    seq_type: string,
    organism: string,
    threads_log: i32,
}

/// The reads of SRA runs as queries. None after an error, which is printed here.
#[cfg(feature = "vdb")]
fn s_open_sra_runs(args: &CArgs) -> Result<Option<Box<dyn CBlastInputSource>>, CException> {
    // assuming SRA SUN accessions
    let sra_run_accessions = args.get(kArgSraAccession)?.as_string()?;
    let mut run_arr = vec![];
    ncbi_toolkit::corelib::ncbistr::NStr::split(sra_run_accessions, b", ", &mut run_arr, 0)?;
    let all_sra_runs: Vec<string> = run_arr.iter().map(|run| run.trim_ascii().to_vec()).collect();
    match crate::algo::blast::blast_sra_input::CSraInputSource::new(&all_sra_runs, true, false) {
        Ok(source) => Ok(Some(Box::new(source))),
        Err(e) => {
            err_post_exception(&e);
            CNcbiOstream::cout().write(STR!("Error: ", e.what(), "\nError: invalid SRA accession(s): ", sra_run_accessions, "\n"));
            Ok(None)
        }
    }
}

impl CIgBlastnApp {
    /// The try block of `Run`: false if the runs of the queries can't be opened
    fn x_run(&mut self, args: &Arc<CArgs>, log: &mut SLog) -> Result<bool, CException> {
        let cmd_line_args = self.m_CmdLineArgs.as_mut().expect("Init was called");
        // Allow the fasta reader to complain on invalid sequence input
        set_diag_post_level(eDiag_Warning);

        /*** Get the BLAST options ***/
        let opts_hndl = cmd_line_args.set_options(args)?;
        // there is none for the reads of SRA runs
        let from_sra = args.is_set(kArgSraAccession) && !args.get(kArgSraAccession)?.as_string()?.is_empty();
        let input_stream = if from_sra { None } else { Some(cmd_line_args.get_input_stream()) };
        let cmd_line_args = &*cmd_line_args;
        let mut worker_thread_num = cmd_line_args.get_num_threads();
        // logging
        log.threads_log = worker_thread_num as i32;
        // do not allow multi-threading for remote blast
        if cmd_line_args.execute_remotely() {
            worker_thread_num = 1;
        }

        /*** Get the query sequence(s) ***/
        let query_opts = cmd_line_args.get_query_options_args();
        let query_opts = query_opts.borrow();
        let mut dlconfig = SDataLoaderConfig::new(query_opts.query_is_protein(), SDataLoaderConfig::eDefault);
        dlconfig.optimize_for_whole_large_sequence_retrieval(true);
        let mut iconfig = CBlastInputSourceConfig::new(&dlconfig);
        iconfig.set_strand(query_opts.get_strand());
        iconfig.set_lowercase_mask(query_opts.use_lowercase_masks());
        iconfig.set_believe_deflines(query_opts.get_parse_deflines());
        iconfig.set_range(query_opts.get_range());
        iconfig.set_query_local_id_mode();
        // construct input source from file or SRA accession
        let source: Box<dyn CBlastInputSource> = if from_sra {
            #[cfg(not(feature = "vdb"))]
            ncbi_toolkit::NCBI_THROW!(CException, eUnknown, "Queries from SRA accessions need the feature \"vdb\" of this program");
            #[cfg(feature = "vdb")]
            match s_open_sra_runs(args)? {
                Some(source) => source,
                None => return Ok(false),
            }
        } else {
            Box::new(CBlastFastaInputSource::new(deref(input_stream)?, &iconfig))
        };
        let input = CBlastInput::new(source, 10000);

        /*** Initialize igblast database/subject and options ***/
        let ig_opts = cmd_line_args.get_ig_blast_options();
        let ig_opts = deref(ig_opts.as_ref())?;
        // for logging
        log.seq_type = ig_opts.m_SequenceType.clone();
        log.organism = ig_opts.m_Origin.clone();
        // this is just for formatter to print out correct penalty info since igblast does not have standard penalty parameter
        opts_hndl.set_options().set_mismatch_penalty(ig_opts.m_V_penalty)?;

        /*** Initialize the database/subject ***/
        let db_args = cmd_line_args.get_blast_database_args();
        let db_args = db_args.borrow();
        let fmt_args = cmd_line_args.get_formatting_args();
        let fmt_args = fmt_args.borrow();
        let mut db_name = s_vdj_names(ig_opts)?;
        if let Some(db) = &ig_opts.m_Db[4] {
            db_name = STR!(db.get_database_name(), " ", db_name);
        }
        let blastdb = if s_is_without_db(&db_args) {
            // logging
            log.db_v = s_db(ig_opts, 0)?.get_database_name().clone();
            s_db(ig_opts, 0)?.clone()
        } else {
            let is_remote = cmd_line_args.execute_remotely();
            let (blastdb, _temp_scope) = initialize_subject(&db_args, &opts_hndl, is_remote, Some(CScope::new()))?;
            db_name = if is_remote { blastdb.get_database_name().clone() } else { STR!(db_name, " ", blastdb.get_database_name()) };
            blastdb
        };
        let sdb = CSearchDatabase::new(&db_name, EMoleculeType::eBlastDbIsNucleotide);
        let blastdb_full = CLocalDbAdapter::from_database(&sdb);

        /*** run worker & format threads ***/
        let shared = SShared {
            m_Input: Mutex::new(SInput { m_input: input, m_max_batch: 0 }),
            m_Output: Mutex::new(SOutput { m_all_results: BTreeMap::new(), m_run_thread_count: worker_thread_num }),
            m_new_batch_done: Condvar::new(),
        };
        let mut formatter = CIgFormatter { m_Shared: &shared, m_CmdLineArgs: cmd_line_args, m_opts_hndl: &opts_hndl, m_total_input: 0, m_Clone: CloneInfo::new() };
        std::thread::scope(|s| {
            for _ in 0..worker_thread_num {
                let worker = CIgWorker { m_Shared: &shared, m_args: args };
                s.spawn(move || worker.main());
            }
            formatter.main();
        });
        let CIgFormatter { m_total_input: total_input, m_Clone: clone, .. } = formatter;

        let output_choice = fmt_args.get_formatted_output_choice();
        let out_stream = cmd_line_args.get_output_stream();
        let outfile = if args.is_set(kArgClonotypeFile) && !args.get(kArgClonotypeFile)?.as_string()?.is_empty() {
            Some(args.get(kArgClonotypeFile)?.as_output_file(0)?)
        } else if output_choice != eAirrRearrangement {
            Some(out_stream.clone())
        } else {
            None
        };
        if let Some(outfile) = outfile {
            s_print_clonotypes(&outfile, &clone, total_input, ig_opts.m_IsProtein, args.get(kArgNumClonotype)?.as_integer()? as i32);
            // `endl`
            outfile.flush();

            if output_choice == eFlatQueryAnchoredIdentities || output_choice == eFlatQueryAnchoredNoIdentities {
                let opt = opts_hndl.set_options();
                let print_scope = CScope::new();
                let common = SCommonArgs {
                    options: opt,
                    format_type: output_choice,
                    believe_query: true,
                    outfile: &out_stream,
                    num_summary: fmt_args.get_num_descriptions() as i32,
                    num_alignments: fmt_args.get_num_alignments() as i32,
                    scope: &print_scope,
                    show_gi: fmt_args.show_gis(),
                    is_html: fmt_args.display_html_output(),
                    is_remote_search: false,
                    custom_output_format: fmt_args.get_custom_output_format_spec(),
                    cmdline: b"",
                };
                let search = SSearchArgs {
                    matrix_name: opt.get_matrix_name(),
                    qgencode: opt.get_query_genetic_code(),
                    dbgencode: opt.get_db_genetic_code(),
                    use_sum_statistics: opt.get_sum_statistics_mode(),
                    dbfilt_algorithm: blastdb.get_filtering_algorithm()?,
                    is_megablast: cmd_line_args.get_task() == b"megablast",
                    is_indexed: opt.get_mb_index_loaded(),
                    ig_opts: Some(ig_opts),
                    ..Default::default()
                };
                CBlastFormat::new(common, &blastdb_full, search)?.print_epilog(opt)?;
            } else if output_choice == eTabularWithComments {
                out_stream.write(format!("# BLAST processed {total_input} queries\n"));
            }
        }
        Ok(true)
    }
}

impl CNcbiApplication for CIgBlastnApp {
    fn get_version(&self) -> string {
        igblast_version_print()
    }

    fn init(&mut self, app: &mut CAppSetup) -> Result<(), CException> {
        if self.m_UsageReport.is_enabled() {
            self.m_UsageReport.add_param(EUsageParams::eVersion, &igblast_version_print());
            self.m_UsageReport.add_param(EUsageParams::eProgram, &string::from("igblastn"));
        }
        // formulate command line arguments
        let args = CIgBlastnAppArgs::new();

        // read the command line
        app.hide_std_args(CArgDescriptions::fHideLogfile | CArgDescriptions::fHideConffile | CArgDescriptions::fHideFullVersion | CArgDescriptions::fHideXmlHelp | CArgDescriptions::fHideDryRun);
        app.setup_arg_descriptions(args.set_command_line()?)?;
        self.m_CmdLineArgs = Some(args);
        Ok(())
    }

    fn run(&mut self, args: &Arc<CArgs>) -> Result<i32, CException> {
        let mut status = BLAST_EXIT_SUCCESS;
        let mut log = SLog::default();
        match self.x_run(args, &mut log) {
            Ok(true) => {}
            Ok(false) => return Ok(-1),
            Err(e) => catch_all(&e, &mut status),
        }
        let usage_report = &mut self.m_UsageReport;
        if usage_report.is_enabled() {
            usage_report.add_param(EUsageParams::eExitStatus, &status);
            usage_report.add_param(EUsageParams::eInputType, &log.seq_type);
            usage_report.add_param(EUsageParams::eDBTaxInfo, &log.organism);
            usage_report.add_param(EUsageParams::eDBName, &log.db_v);
            usage_report.add_param(EUsageParams::eNumThreads, &log.threads_log);
        }
        Ok(status)
    }
}

/// Runs the program with the arguments of the process
pub fn main() {
    // the application is dropped before the exit
    let status = {
        let mut app = CIgBlastnApp { m_CmdLineArgs: None, m_UsageReport: ncbi_toolkit::corelib::ncbiexpt::terminate_on_error(CBlastUsageReport::new_of_package(&igblast_version_print())) };
        app_main(&mut app)
    };
    std::process::exit(status);
}
