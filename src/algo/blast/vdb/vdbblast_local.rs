//! algo/blast/vdb/vdbblast_local: searches of SRA runs and WGS projects on this computer, with a thread for each group of them.
use super::vdb2blast_util::CVDBBlastUtil;
use crate::algo::blast::api::blast_nucl_options::CBlastNucleotideOptionsHandle;
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::api::blast_results::*;
use crate::algo::blast::api::blast_types::{TQueryMessages, eDatabaseSearch};
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::psiblast::CPsiBlast;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::rpsblast_local::x_next_subject;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::api::tblastn_options::CTBlastnOptionsHandle;
use crate::algo::blast::core::blast_message::eBlastSevError;
use crate::algo::blast::core::blast_program::eBlastTypeBlastn;
use ncbi_toolkit::corelib::ncbi_param::get_env;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::ncbithr::CThread;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::rc::Rc;
use std::sync::Arc;

const k_NOT_CSRA_DB: &[u8] = b"NOT_CSRA";
const k_CSRA_CHUNK: &[u8] = b"CSRA_CHUNK: ";

/// Merges the alignments for the first `list_size` subjects
fn s_merge_align_set(final_list: &mut Vec<Arc<CSeq_align>>, input_list: &[Arc<CSeq_align>], list_size: i32) -> Result<(), CException> {
    let mut input_it = 0;
    let mut final_it = 0;
    let mut hit_count = 0;
    // Scores that are missing are 0; not set in the original
    let get = |align: &CSeq_align, name: &[u8]| align.get_named_score_real(name).unwrap_or(0.0);
    while input_it != input_list.len() {
        if hit_count >= list_size {
            final_list.truncate(final_it);
            break;
        }
        let mut final_evalue = if final_it == final_list.len() { u64::MAX as f64 } else { get(&final_list[final_it], b"e_value") };
        let mut input_evalue = get(&input_list[input_it], b"e_value");
        if input_evalue == final_evalue {
            // Pulling a trick here to keep the program flow simple: replace the final evalue with input bitscore and
            // vice versa
            input_evalue = get(&final_list[final_it], b"bit_score");
            final_evalue = get(&input_list[input_it], b"bit_score");
        }

        if input_evalue < final_evalue {
            let start_input_it = input_it;
            input_it = x_next_subject(input_list, input_it)?;
            final_list.splice(final_it..final_it, input_list[start_input_it..input_it].iter().cloned());
            final_it += input_it - start_input_it;
        } else {
            final_it = x_next_subject(final_list, final_it)?;
        }
        hit_count += 1;
    }
    Ok(())
}

fn s_combine_search_sets(t: &[CSearchResultSet], list_size: i32) -> Result<CSearchResultSet, CException> {
    let mut aggregate_search_result_set = CSearchResultSet::with_type(eDatabaseSearch);
    for i in 0..t[0].get_num_queries() {
        let mut thread_results = vec![t[0].at(i).clone()];
        let id = deref(t[0].at(i).get_seq_id())?;
        for d in &t[1..] {
            thread_results.push(deref(d.by_id(id)?)?.clone());
        }

        let mut align_set = CSeq_align_set::default();
        let mut aggregate_messages = TQueryMessages::default();
        for result in &thread_results {
            if result.has_alignments() {
                let thread_align_set = deref(result.get_seq_align())?;
                if align_set.is_empty() {
                    align_set.extend_from_slice(&thread_align_set);
                } else {
                    s_merge_align_set(&mut align_set, &thread_align_set, list_size)?;
                }
            }
            aggregate_messages.combine(&result.get_errors(eBlastSevError as i32));
        }

        let first = &thread_results[0];
        let query_mask: TMaskedQueryRegions = first.get_masked_query_regions().clone();
        let aggregate_search_results = unsafe {
            CSearchResults::new(first.get_seq_id().cloned(), Some(Arc::new(align_set)), aggregate_messages, first.get_ancillary_data().cloned(), Some(&query_mask), core::ptr::null())
        };
        aggregate_search_result_set.push_back(Rc::new(aggregate_search_results));
    }
    Ok(aggregate_search_result_set)
}

/// The runs of a chunk, and whether their reference sequences are to be searched
fn s_parse_chunk(dbs: &string) -> (string, bool) {
    match dbs.strip_prefix(k_CSRA_CHUNK) {
        Some(csras) => (csras.to_vec(), true),
        None => (dbs.clone(), false),
    }
}

/// Errors of the BLAST engine end the program, if it is one
fn s_check_results(results: Result<CSearchResultSet, CException>) -> Result<CSearchResultSet, CException> {
    if let Err(e) = &results
        && e.is_a("CBlastException")
        && ncbi_toolkit::corelib::ncbiexpt::is_program()
    {
        err_post(eDiag_Error, &STR!("BLAST engine error: ", e.what()));
        ncbi_toolkit::corelib::ncbistre::CNcbiOstream::cout().flush();
        std::process::exit(1);
    }
    results
}

fn s_run_local_vdb_search(
    dbs: &string, query_factory: Arc<dyn IQueryFactory>, opt_handle: &CBlastOptionsHandle, num_extensions: &mut i32, include_filtered_reads: bool,
) -> Result<CSearchResultSet, CException> {
    let (dbs, isCSRA) = s_parse_chunk(dbs);
    let vdbUtil = CVDBBlastUtil::new(&dbs, true, isCSRA, include_filtered_reads)?;
    let mut lcl_blast = CLocalBlast::from_seq_src(query_factory, opt_handle, vdbUtil.get_sra_seq_src()?, Some(vdbUtil.get_sra_seq_info_src()))?;
    lcl_blast.set_number_of_threads(1);
    let results = s_check_results(lcl_blast.run())?;
    *num_extensions = lcl_blast.get_num_extensions();
    Ok(results)
}

fn s_run_psi_vdb_search(dbs: &string, pssm: &CPssmWithParameters, opt_handle: &CBlastOptionsHandle, include_filtered_reads: bool) -> Result<CSearchResultSet, CException> {
    let (dbs, isCSRA) = s_parse_chunk(dbs);
    // The adapter owns the sequence source
    let vdbUtil = CVDBBlastUtil::new(&dbs, false, isCSRA, include_filtered_reads)?;
    let db_adapter = Rc::new(CLocalDbAdapter::from_seq_src(vdbUtil.get_sra_seq_src()?, vdbUtil.get_sra_seq_info_src()));
    let mut psi_blast = CPsiBlast::from_pssm(pssm.clone(), db_adapter, opt_handle.dynamic_cast::<CPSIBlastOptionsHandle>())?;
    psi_blast.set_number_of_threads(1);
    s_check_results(psi_blast.run())
}

/// What is searched for: a PSSM or queries
#[derive(Clone)]
enum EQuery {
    ePssm(CPssmWithParameters),
    eQueries(Arc<dyn IQueryFactory>),
}

/// Results that a thread made and keeps no reference to: `SVDBThreadResult`
struct SVDBThreadResult {
    thread_result_set: CSearchResultSet,
    num_extensions: i32,
}
unsafe impl Send for SVDBThreadResult {}

/// The search of a thread, for its chunks one after another
struct CVDBThread<'a> {
    m_query: EQuery,
    m_chunks: &'a [string],
    m_options: Arc<CBlastOptions>,
    m_include_filtered_reads: bool,
}

impl CVDBThread<'_> {
    /// `Main`
    fn main(self) -> Result<SVDBThreadResult, CException> {
        match &self.m_query {
            EQuery::ePssm(_) => self.x_main(&CPSIBlastOptionsHandle::from_options(self.m_options.clone())),
            // Matches the default task
            _ if self.m_options.get_program_type() == eBlastTypeBlastn => self.x_main(&CBlastNucleotideOptionsHandle::from_options(self.m_options.clone())),
            _ => self.x_main(&CTBlastnOptionsHandle::from_options(self.m_options.clone())),
        }
    }

    fn x_main(&self, opt_handle: &CBlastOptionsHandle) -> Result<SVDBThreadResult, CException> {
        let (mut results, num_extensions) = s_run_chunks(self.m_chunks, &self.m_query, opt_handle, self.m_include_filtered_reads)?;
        let thread_result_set = if results.len() == 1 { results.remove(0) } else { s_combine_search_sets(&results, opt_handle.get_options().get_hitlist_size())? };
        Ok(SVDBThreadResult { thread_result_set, num_extensions })
    }
}

/// Results for each chunk, and the number of extensions
fn s_run_chunks(chunks: &[string], query: &EQuery, opt_handle: &CBlastOptionsHandle, include_filtered_reads: bool) -> Result<(Vec<CSearchResultSet>, i32), CException> {
    let mut num_extensions = 0i32;
    let mut results = vec![];
    for chunk in chunks {
        results.push(match query {
            EQuery::eQueries(queries) => {
                let mut num_exts = 0;
                let result = s_run_local_vdb_search(chunk, queries.clone(), opt_handle, &mut num_exts, include_filtered_reads)?;
                num_extensions = num_extensions.wrapping_add(num_exts);
                result
            }
            EQuery::ePssm(pssm) => s_run_psi_vdb_search(chunk, pssm, opt_handle, include_filtered_reads)?,
        });
    }
    Ok((results, num_extensions))
}

/// One run with its size
#[derive(Clone, Default)]
struct SSortStruct {
    db_name: string,
    num_seqs: u64,
    length: u64,
}

/// Gives each thread runs of about the same total length
fn s_divide_dbs_for_thread(num_threads: usize, in_list: &mut [SSortStruct], out_list: &mut [Vec<SSortStruct>], acc_size: &mut [u64]) {
    in_list.sort_by(|a, b| b.length.cmp(&a.length));
    for db in in_list {
        // The first of the smallest ones
        let min_index = (0..num_threads).min_by_key(|j| acc_size[*j]).unwrap_or(0);
        acc_size[min_index] = acc_size[min_index].wrapping_add(db.length);
        out_list[min_index].push(db.clone());
    }
}

/// Makes chunks that have at most `dbs_per_chunk` runs and no more sequences than the engine can number
fn s_get_chunks_for_thread(in_list: &[SSortStruct], chunks: &mut Vec<string>, dbs_per_chunk: u32, tag: &[u8]) {
    let mut num_seqs_count = 0u64;
    let mut dbs = tag.to_vec();
    let mut db_count = 0;
    for db in in_list {
        if db.db_name.is_empty() || db.num_seqs == 0 {
            continue;
        }
        num_seqs_count += db.num_seqs;
        if num_seqs_count > i32::MAX as u64 || db_count >= dbs_per_chunk {
            chunks.push(std::mem::replace(&mut dbs, tag.to_vec()));
            num_seqs_count = db.num_seqs;
            db_count = 1;
        } else {
            db_count += 1;
        }
        dbs.extend_from_slice(&db.db_name);
        dbs.push(b' ');
    }
    if dbs != tag {
        chunks.push(dbs);
    }
}

const DEFAULT_MAX_DBS_OPEN: u32 = 8000;
const DEFAULT_MAX_DBS_PER_CHUNK: u32 = 1500;

fn s_get_num_dbs_per_chunk(num_threads: u32, num_dbs: u32) -> Result<u32, CException> {
    let dbs_per_chunk = (DEFAULT_MAX_DBS_OPEN / num_threads).min(num_dbs / num_threads);
    // Env to set max dbs per chunk
    let max_dbs_env = get_env(b"VDB_MAX_DBS_PER_CHUNK");
    let mut max_dbs_per_chunk = DEFAULT_MAX_DBS_PER_CHUNK;
    if !max_dbs_env.is_empty() {
        max_dbs_per_chunk = max_dbs_per_chunk.min(NStr::string_to_uint(&max_dbs_env, 0, 10)?);
    }
    Ok(if max_dbs_per_chunk != 0 { dbs_per_chunk.min(max_dbs_per_chunk) } else { dbs_per_chunk })
}

/// `ESRASearchMode`, a number since any can be given
pub type ESRASearchMode = i32;
/// Reads that aren't aligned
pub const eUnaligned: ESRASearchMode = 0;
/// Reference sequences that reads are aligned to
pub const eAligned: ESRASearchMode = 1;
pub const eBoth: ESRASearchMode = 2;

/// Runs, divided into chunks for each thread, and their total size
#[derive(Clone, Default)]
pub struct SLocalVDBStruct {
    pub chunks_for_thread: Vec<Vec<string>>,
    pub total_num_seqs: u64,
    pub total_length: u64,
}

pub const kDisableThreadedSearch: usize = 1;

/// The sizes of one run, of the reads and of the reference sequences
fn s_get_db_sizes(db: &string, search_mode: ESRASearchMode) -> Result<(Option<SSortStruct>, Option<SSortStruct>), CException> {
    let not_csra = || SSortStruct { db_name: k_NOT_CSRA_DB.to_vec(), ..Default::default() };
    let make = |(num_seqs, length)| SSortStruct { db_name: db.clone(), num_seqs, length };
    let (p, r) = match search_mode {
        eUnaligned => (Some(make(CVDBBlastUtil::get_vdb_stats(db, false)?)), None),
        eBoth if CVDBBlastUtil::is_csra(db)? => {
            let (num_seqs, length, ref_num_seqs, ref_length) = CVDBBlastUtil::get_all_stats(db)?;
            (Some(make((num_seqs, length))), Some(make((ref_num_seqs, ref_length))))
        }
        eBoth => (Some(make(CVDBBlastUtil::get_vdb_stats(db, false)?)), Some(not_csra())),
        _ if CVDBBlastUtil::is_csra(db)? => (None, Some(make(CVDBBlastUtil::get_vdb_stats(db, true)?))),
        _ => (None, Some(not_csra())),
    };
    if [&p, &r].into_iter().flatten().any(|s| s.num_seqs > i32::MAX as u64) {
        NCBI_THROW!(CException, eUnknown, STR!(db, " has more than 2 billions seqs, exceeds max num of seqs supported"));
    }
    Ok((p, r))
}

/// Class to perform a search of SRA runs and WGS projects
pub struct CLocalVDBBlast<'a> {
    m_query_vector: Option<Arc<CBlastQueryVector>>,
    m_opt_handle: Arc<CBlastOptionsHandle>,
    m_total_num_seqs: u64,
    m_total_length: u64,
    m_chunks_for_thread: &'a [Vec<string>],
    m_num_threads: usize,
    m_num_extensions: i32,
    m_include_filtered_reads: bool,
    m_pssm: Option<CPssmWithParameters>,
}

impl<'a> CLocalVDBBlast<'a> {
    fn x_new(
        query_vector: Option<Arc<CBlastQueryVector>>, pssm: Option<CPssmWithParameters>, options: Arc<CBlastOptionsHandle>, local_vdb: &'a SLocalVDBStruct,
        include_filtered_reads: bool,
    ) -> Self {
        CLocalVDBBlast {
            m_query_vector: query_vector,
            m_opt_handle: options,
            m_total_num_seqs: local_vdb.total_num_seqs,
            m_total_length: local_vdb.total_length,
            m_chunks_for_thread: &local_vdb.chunks_for_thread,
            m_num_threads: local_vdb.chunks_for_thread.len(),
            m_num_extensions: 0,
            m_include_filtered_reads: include_filtered_reads,
            m_pssm: pssm,
        }
    }

    /// Constructor for queries; `local_vdb` comes from `preprocess_dbs`
    pub fn new(query_vector: Arc<CBlastQueryVector>, options: Arc<CBlastOptionsHandle>, local_vdb: &'a SLocalVDBStruct, include_filtered_reads: bool) -> Self {
        Self::x_new(Some(query_vector), None, options, local_vdb, include_filtered_reads)
    }

    /// Constructor for a PSSM
    pub fn from_pssm(pssm: CPssmWithParameters, options: Arc<CBlastOptionsHandle>, local_vdb: &'a SLocalVDBStruct, include_filtered_reads: bool) -> Self {
        Self::x_new(None, Some(pssm), options, local_vdb, include_filtered_reads)
    }

    /// Finds the sizes of the runs, whose names are separated by spaces, and divides them for the threads. Returns the sorted names.
    pub fn preprocess_dbs(local_vdb: &mut SLocalVDBStruct, db_names: &string, mut threads: u32, search_mode: ESRASearchMode) -> Result<string, CException> {
        let mut dbs = vec![];
        NStr::split(db_names, b" ", &mut dbs, 0)?;
        // Remove duplicate dbs
        dbs.sort();
        dbs.dedup();
        let mut num_dbs = dbs.len() as u32;
        let mut num_threads = num_dbs.min(threads);
        if !matches!(search_mode, eUnaligned | eAligned | eBoth) {
            NCBI_THROW!(CException, eUnknown, " Invalid Search Mode");
        }

        // A loop of OpenMP with equal parts in the original. The messages of errors are in the order of the runs here.
        let part = dbs.len().div_ceil(num_threads.max(1) as usize).max(1);
        let sizes: Vec<_> = std::thread::scope(|scope| {
            let parts: Vec<_> = dbs
                .chunks(part)
                .map(|dbs| {
                    scope.spawn(move || {
                        CThread::x_initialize_thread_id();
                        dbs.iter().map(|db| s_get_db_sizes(db, search_mode)).collect::<Vec<_>>()
                    })
                })
                .collect();
            parts.into_iter().flat_map(|t| t.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
        });
        let (mut p, mut r) = (vec![], vec![]);
        let mut openmp_exception = string::new();
        for size in sizes {
            match size {
                Ok((reads, refs)) => {
                    p.extend(reads);
                    r.extend(refs);
                }
                Err(e) => openmp_exception.extend_from_slice(&e.what()),
            }
        }
        if !openmp_exception.is_empty() {
            NCBI_THROW!(CException, eUnknown, openmp_exception);
        }
        let total_length = p.iter().chain(&r).fold(0u64, |sum, s| sum.wrapping_add(s.length));
        let total_num_seqs: u64 = p.iter().chain(&r).map(|s| s.num_seqs).sum();

        if search_mode != eUnaligned {
            r.retain(|s| s.db_name != k_NOT_CSRA_DB);
            num_dbs = (r.len() + p.len()) as u32;
            if r.is_empty() {
                err_post(eDiag_Warning, b"No CSRA db found.");
            } else {
                let max_csra_thread = CVDBBlastUtil::get_max_num_csra_thread();
                if max_csra_thread != 0 && threads > max_csra_thread {
                    threads = max_csra_thread;
                }
                num_threads = num_dbs.min(threads);
            }
        }

        local_vdb.total_length = total_length;
        local_vdb.total_num_seqs = total_num_seqs.min(i32::MAX as u64);
        if total_num_seqs == 0 {
            NCBI_THROW!(CException, eUnknown, STR!("DB list contains no searchable seqs in sra_mode ", search_mode.to_string(), "."));
        }

        let n = num_threads as usize;
        let mut acc_size = vec![0u64; n];
        local_vdb.chunks_for_thread.resize(n, vec![]);
        let dbs_per_chunk = s_get_num_dbs_per_chunk(num_threads, num_dbs)?;
        for (mut list, tag) in [(p, &b""[..]), (r, k_CSRA_CHUNK)] {
            let mut list_thread = vec![vec![]; n];
            if n != kDisableThreadedSearch {
                s_divide_dbs_for_thread(n, &mut list, &mut list_thread, &mut acc_size);
            } else {
                list_thread[0] = list;
            }
            for (list, chunks) in list_thread.iter().zip(&mut local_vdb.chunks_for_thread) {
                s_get_chunks_for_thread(list, chunks, dbs_per_chunk, tag);
            }
        }
        // The original keeps threads that get no runs, as there are when the reads of a run are all aligned, and then crashes in
        // `s_CombineSearchSets`.
        local_vdb.chunks_for_thread.retain(|chunks| !chunks.is_empty());
        Ok(NStr::join(&dbs, b" "))
    }

    /// The runs are searched in parts, with the statistics of all
    fn x_adjust_db_size(&self) -> Result<(), CException> {
        if self.m_num_threads == kDisableThreadedSearch && self.m_chunks_for_thread[0].len() == 1 {
            return Ok(());
        }
        let opts = self.m_opt_handle.get_options();
        if opts.get_effective_search_space() != 0 || opts.get_db_length() != 0 {
            return Ok(());
        }
        opts.set_db_length(self.m_total_length as i64)?;
        opts.set_db_seq_num(self.m_total_num_seqs as u32)
    }

    fn x_query(&self) -> Result<EQuery, CException> {
        Ok(match (&self.m_pssm, &self.m_query_vector) {
            (Some(pssm), _) => EQuery::ePssm(pssm.clone()),
            (None, queries) => EQuery::eQueries(Arc::new(CObjMgr_QueryFactory::from_query_vector(deref(queries.clone())?)?)),
        })
    }

    /// Execute the search
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        self.x_adjust_db_size()?;
        if self.m_num_threads != kDisableThreadedSearch {
            return self.run_threaded_search();
        }
        let opts = self.m_opt_handle.get_options();
        let hls = opts.get_hitlist_size();
        opts.set_hitlist_size(s_get_modified_hitlist_size(hls))?;
        let chunks = &self.m_chunks_for_thread[0];
        // The original makes the queries anew for each chunk
        let mut results = vec![];
        for chunk in chunks {
            let (mut result, num_exts) = s_run_chunks(std::slice::from_ref(chunk), &self.x_query()?, &self.m_opt_handle, self.m_include_filtered_reads)?;
            results.append(&mut result);
            self.m_num_extensions = self.m_num_extensions.wrapping_add(num_exts);
        }
        opts.set_hitlist_size(hls)?;
        let retval = if results.len() == 1 { results.remove(0) } else { s_combine_search_sets(&results, hls)? };
        s_trim_results(&retval, hls)?;
        Ok(retval)
    }

    /// The queries or PSSM for each thread. Their data is made here, before the threads. (The original also clones the query vector for
    /// each thread, but doesn't use the clones.)
    fn x_prepare_query(&self) -> Result<EQuery, CException> {
        let query = self.x_query()?;
        if let EQuery::eQueries(queries) = &query {
            queries.make_local_query_data(self.m_opt_handle.set_options())?.get_sequence_blk()?;
        }
        Ok(query)
    }

    fn run_threaded_search(&mut self) -> Result<CSearchResultSet, CException> {
        let mut threads = vec![];
        for m_chunks in self.m_chunks_for_thread {
            threads.push(CVDBThread {
                m_query: self.x_prepare_query()?,
                m_chunks,
                m_options: self.m_opt_handle.get_options().clone_options(),
                m_include_filtered_reads: self.m_include_filtered_reads,
            });
        }
        // An exception in a thread, which the original can't handle, is passed on
        let thread_results: Vec<_> = std::thread::scope(|scope| {
            let threads: Vec<_> = threads
                .into_iter()
                .map(|thread| {
                    scope.spawn(move || {
                        CThread::x_initialize_thread_id();
                        thread.main()
                    })
                })
                .collect();
            threads.into_iter().map(|t| t.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
        });
        let mut results = vec![];
        for result in thread_results {
            let result = result?;
            self.m_num_extensions = self.m_num_extensions.wrapping_add(result.num_extensions);
            results.push(result.thread_result_set);
        }
        s_combine_search_sets(&results, self.m_opt_handle.get_options().get_hitlist_size())
    }

    pub fn get_num_extensions(&self) -> i32 {
        self.m_num_extensions
    }
}

fn s_trim_results(rs: &CSearchResultSet, hit_list_size: i32) -> Result<(), CException> {
    rs.iter().try_for_each(|r| r.trim_seq_align(hit_list_size as usize))
}

fn s_get_modified_hitlist_size(orig_size: i32) -> i32 {
    if orig_size <= 200 {
        orig_size + 100
    } else if orig_size < 500 {
        orig_size + 75
    } else {
        orig_size + 50
    }
}
