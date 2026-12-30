//! algo/blast/api/rpsblast_local: RPS-BLAST in a database with several volumes, a thread for each.
use ncbi_toolkit::corelib::ncbithr::CThread;
use super::blast_options::CBlastOptions;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::*;
use super::blast_rps_options::CBlastRPSOptionsHandle;
use super::blast_types::{TQueryMessages, eDatabaseSearch};
use super::local_blast::CLocalBlast;
use super::local_db_adapter::CLocalDbAdapter;
use super::objmgr_query_data::CObjMgr_QueryFactory;
use super::setup_factory::CSetupFactory;
use super::sseqloc::CBlastQueryVector;
use super::uniform_search::{CSearchDatabase, EMoleculeType};
use ncbi_toolkit::STR;
use crate::algo::blast::core::blast_message::eBlastSevError;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::CFile;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use std::rc::Rc;
use std::sync::Arc;

const delimiter: &[u8] = b"#rps#";

fn s_find(s: &[u8], what: &[u8]) -> Option<usize> {
    s.windows(what.len()).position(|w| w == what)
}

fn s_convert_concat_string_to_vector_of_string(s: &[u8], v: &mut Vec<string>) {
    let mut s = s;
    while let Some(length) = s_find(s, delimiter) {
        v.push(s[..length].to_vec());
        s = &s[length + delimiter.len()..];
    }
    v.push(s.to_vec());
}

/// The end of the alignments from `it` with the same subject one after another
pub(crate) fn x_next_subject(list: &[Arc<CSeq_align>], mut it: usize) -> Result<usize, CException> {
    loop {
        let id_prev = list[it].get_seq_id(1)?;
        it += 1;
        if it == list.len() || !id_prev.r#match(list[it].get_seq_id(1)?) {
            return Ok(it);
        }
    }
}

fn s_merge_align_set(final_list: &mut Vec<Arc<CSeq_align>>, input_list: &[Arc<CSeq_align>]) -> Result<(), CException> {
    let mut input_it = 0;
    let mut final_it = 0;

    // The scores that are missing are left as they are; the original's are not set at first
    let (mut final_evalue, mut input_evalue) = (0.0, 0.0);
    let get = |align: &CSeq_align, name: &[u8], value: &mut f64| {
        if let Some(v) = align.get_named_score_real(name) {
            *value = v;
        }
    };
    while input_it != input_list.len() {
        get(&final_list[final_it], b"e_value", &mut final_evalue);
        get(&input_list[input_it], b"e_value", &mut input_evalue);
        if input_evalue == final_evalue {
            // Pulling a trick here to keep the program flow simple: replace the final evalue with input bitscore and
            // vice versa
            get(&final_list[final_it], b"bit_score", &mut input_evalue);
            get(&input_list[input_it], b"bit_score", &mut final_evalue);
        }

        if input_evalue < final_evalue {
            let start_input_it = input_it;
            input_it = x_next_subject(input_list, input_it)?;
            final_list.splice(final_it..final_it, input_list[start_input_it..input_it].iter().cloned());
            final_it += input_it - start_input_it;
        } else {
            final_it = x_next_subject(final_list, final_it)?;
            if final_it == final_list.len() {
                final_list.extend_from_slice(&input_list[input_it..]);
                break;
            }
        }
    }
    Ok(())
}

fn s_combine_search_sets(t: &[CSearchResultSet]) -> Result<CSearchResultSet, CException> {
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
                    s_merge_align_set(&mut align_set, &thread_align_set)?;
                }
            }
            aggregate_messages.combine(&result.get_errors(eBlastSevError as i32));
        }

        let first = &thread_results[0];
        let query_mask: TMaskedQueryRegions = first.get_masked_query_regions().clone();
        let aggregate_search_results = unsafe { CSearchResults::new(first.get_seq_id().cloned(), Some(Arc::new(align_set)), aggregate_messages, first.get_ancillary_data().cloned(), Some(&query_mask), core::ptr::null()) };
        aggregate_search_results.set_rid(&first.get_rid());
        aggregate_search_result_set.push_back(Rc::new(aggregate_search_results));
    }
    Ok(aggregate_search_result_set)
}

fn s_modify_volume_paths(rps_database: &mut [string]) {
    for db in rps_database {
        if let Some(found) = s_find(db, b".pal") {
            db.truncate(found);
        }
    }
}

fn s_map_db_to_thread(db: &mut Vec<string>, num_of_threads: usize) -> Result<(), CException> {
    let mut p: Vec<(string, i64)> = vec![];
    for name in &*db {
        let mut path = vec![];
        CSeqDB::find_volume_paths_of(name, ESeqType::eProtein, &mut path, None, true, true)?;
        debug_assert!(path.len() == 1);
        let length = CFile::new(&STR!(&path[0], ".loo")).get_length();
        debug_assert!(length > 0);
        // Scale down, just in case
        p.push((name.clone(), length / 1000));
    }
    p.sort_by(|a, b| b.1.cmp(&a.1));

    db.clear();
    let mut acc_size = vec![];
    for (name, size) in &p[..num_of_threads] {
        db.push(name.clone());
        acc_size.push(*size);
    }
    for (name, size) in &p[num_of_threads..] {
        // The first of the smallest ones
        let min_index = (0..num_of_threads).min_by_key(|j| acc_size[*j]).unwrap();
        acc_size[min_index] += size;
        db[min_index].extend_from_slice(delimiter);
        db[min_index].extend_from_slice(name);
    }
    Ok(())
}

fn s_run_local_rps_search(db: &string, query_vector: &Arc<CBlastQueryVector>, opt_handle: &CBlastOptionsHandle) -> Result<CSearchResultSet, CException> {
    let search_db = CSearchDatabase::new(db, EMoleculeType::eBlastDbIsProtein);
    let db_adapter = Rc::new(CLocalDbAdapter::from_database(&search_db));
    let queries = Arc::new(CObjMgr_QueryFactory::from_query_vector(query_vector.clone())?);
    CLocalBlast::from_adapter(queries, opt_handle, db_adapter)?.run()
}

/// Results that a thread made and keeps no reference to
struct SThreadResults(CSearchResultSet);
unsafe impl Send for SThreadResults {}

/// `CRPSThread::Main`
fn x_rps_thread(query_vector: &Arc<CBlastQueryVector>, db: &[u8], options: Arc<CBlastOptions>) -> Result<SThreadResults, CException> {
    let opt_handle = CBlastRPSOptionsHandle::from_options(options);
    let mut m_db = vec![];
    s_convert_concat_string_to_vector_of_string(db, &mut m_db);
    Ok(SThreadResults(if m_db.len() == 1 { s_run_local_rps_search(&m_db[0], query_vector, &opt_handle)? } else { x_run_tandem_searches(&m_db, query_vector, &opt_handle)? }))
}

fn x_run_tandem_searches(m_db: &[string], query_vector: &Arc<CBlastQueryVector>, opt_handle: &CBlastOptionsHandle) -> Result<CSearchResultSet, CException> {
    let results = m_db.iter().map(|db| s_run_local_rps_search(db, query_vector, opt_handle)).collect::<Result<Vec<_>, _>>()?;
    s_combine_search_sets(&results)
}

const kDisableThreadedSearch: usize = 1;
/// One thread for each volume; the default
pub const kAutoThreadedSearch: usize = 0;

/// API for multi-threaded RPS-BLAST searches. Only this class takes advantage of rpsblast databases with volumes; all others
/// search them one after another.
pub struct CLocalRPSBlast {
    m_num_of_threads: usize,
    m_db_name: string,
    m_opt_handle: Arc<CBlastOptionsHandle>,
    m_query_vector: Arc<CBlastQueryVector>,
    m_num_of_dbs: usize,
    m_rps_databases: Vec<string>,
}

impl CLocalRPSBlast {
    pub fn new(query_vector: Arc<CBlastQueryVector>, db: &string, options: Arc<CBlastOptionsHandle>, mut num_of_threads: usize) -> Result<Self, CException> {
        let mut m_rps_databases = vec![];
        CSeqDB::find_volume_paths_of(db, ESeqType::eProtein, &mut m_rps_databases, None, true, true)?;
        let m_num_of_dbs = m_rps_databases.len();
        if m_num_of_dbs == 1 {
            num_of_threads = kDisableThreadedSearch;
        }
        Ok(CLocalRPSBlast { m_num_of_threads: num_of_threads, m_db_name: db.clone(), m_opt_handle: options, m_query_vector: query_vector, m_num_of_dbs, m_rps_databases })
    }

    /// The volumes are searched as databases, with the statistics of the whole one
    fn x_adjust_db_size(&self) -> Result<(), CException> {
        let opts = self.m_opt_handle.get_options();
        if opts.get_effective_search_space() != 0 || opts.get_db_length() != 0 {
            return Ok(());
        }

        let db = CSeqDB::new(&self.m_db_name, ESeqType::eProtein, None, None)?;
        let mut db_size = db.get_total_length_stats();
        let mut num_seq = db.get_num_seqs_stats();
        if db_size == 0 {
            db_size = db.get_total_length();
        }
        if num_seq == 0 {
            num_seq = db.get_num_seqs();
        }
        opts.set_db_length(db_size as i64)?;
        opts.set_db_seq_num(num_seq as u32)
    }

    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        if self.m_num_of_dbs != 1 {
            self.x_adjust_db_size()?;
        }

        if self.m_num_of_threads != kDisableThreadedSearch {
            self.run_threaded_search()
        } else if self.m_num_of_dbs == 1 {
            s_run_local_rps_search(&self.m_db_name, &self.m_query_vector, &self.m_opt_handle)
        } else {
            s_modify_volume_paths(&mut self.m_rps_databases);
            x_run_tandem_searches(&self.m_rps_databases, &self.m_query_vector, &self.m_opt_handle)
        }
    }

    fn run_threaded_search(&mut self) -> Result<CSearchResultSet, CException> {
        s_modify_volume_paths(&mut self.m_rps_databases);

        if self.m_num_of_threads == kAutoThreadedSearch || self.m_num_of_threads > self.m_rps_databases.len() {
            // Default num of thread : a thread for each db
            self.m_num_of_threads = self.m_rps_databases.len();
        } else if self.m_num_of_threads < self.m_rps_databases.len() {
            // Combine databases, modified the size of rps_databases
            s_map_db_to_thread(&mut self.m_rps_databases, self.m_num_of_threads)?;
        }

        // CThread is working with "new"; an exception in a thread, which the original can't handle, is passed on
        let results: Vec<_> = std::thread::scope(|scope| {
            let threads: Vec<_> = self.m_rps_databases[..self.m_num_of_threads]
                .iter()
                .map(|db| {
                    let options = self.m_opt_handle.get_options().clone_options();
                    let query_vector = &self.m_query_vector;
                    scope.spawn(move || {
                        CThread::x_initialize_thread_id();
                        x_rps_thread(query_vector, db, options)
                    })
                })
                .collect();
            threads.into_iter().map(|t| t.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
        });
        let results = results.into_iter().map(|r| r.map(|r| r.0)).collect::<Result<Vec<_>, _>>()?;

        // Sets the options that come from the database
        CSetupFactory::create_rps_structures(&self.m_db_name, self.m_opt_handle.get_options())?;
        s_combine_search_sets(&results)
    }
}
