//! algo/blast/proteinkmer/kblastapi: a KMER search of a protein database, and blastp with the sequences found.
use super::blastkmer::CBlastKmer;
use super::blastkmeroptions::CBlastKmerOptions;
use super::blastkmerresults::CBlastKmerResultsSet;
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_results::*;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::blastp_kmer_options::CBlastpKmerOptionsHandle;
use crate::algo::blast::api::local_blast::CLocalBlast;
use crate::algo::blast::api::local_db_adapter::CLocalDbAdapter;
use crate::algo::blast::api::objmgr_query_data::CObjMgr_QueryFactory;
use crate::algo::blast::api::query_data::IQueryFactory;
use crate::algo::blast::api::seqinfosrc_seqvec::CSeqVecSeqInfoSrc;
use crate::algo::blast::api::seqsrc_multiseq::multi_seq_blast_seq_src_init;
use crate::algo::blast::api::sseqloc::TSeqLocVector;
use crate::algo::blast::core::blast_message::*;
use crate::algo::blast::core::blast_program::eBlastTypeBlastp;
use crate::algo::blast::core::blast_seqsrc::blast_seq_src_free;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::object_manager::CObjectManager;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::rc::Rc;
use std::sync::Arc;

/// Runs a batch of input sequences
/// through KMER lookup and then through BLAST.
pub struct CBlastKmerSearch {
    /// Holds the query seqloc and scope
    m_QueryFactory: Option<Arc<dyn IQueryFactory>>,
    /// Options for KMER search
    m_OptsHandle: Arc<CBlastpKmerOptionsHandle>,
    /// Database to search.
    m_Database: Rc<CLocalDbAdapter>,
    /// GIList to limit search by.
    m_GIList: Option<Arc<CSeqDBGiList>>,
    /// Negative GIList to limit search by.
    /// Only one of the gilist or negative GIlist should be set.
    m_NegGIList: Option<Arc<CSeqDBNegativeList>>,
}

/// Places all the needed subject sequences into a scope.
/// The database loader (or cache perhaps?) does not seem to be thread safe, so it
/// is avoided.
fn s_get_sequences_into_scope(result_set: &CBlastKmerResultsSet, scope: &CScope, seqdb: &CSeqDB) -> Result<(), CException> {
    let num_searches = result_set.get_num_queries();
    let mut oid_v = vec![];
    for index in 0..num_searches {
        let results = result_set.at(index);
        let scores = results.get_scores();
        let mut oid = 0;
        for iter in scores {
            let sid = &iter.0;
            if let CSeq_id::e_Gi(gi) = sid {
                seqdb.gi_to_oid(*gi, &mut oid)?;
            } else {
                seqdb.seqid_to_oid(sid, &mut oid)?;
            }
            oid_v.push(oid);
        }
    }

    // Nothing to be loaded.
    if oid_v.is_empty() {
        return Ok(());
    }

    oid_v.sort_unstable();

    for iter in oid_v {
        let bioseq = deref(seqdb.get_bioseq(iter, ZERO_GI, None)?)?;
        scope.add_bioseq(&Arc::new(bioseq), CObjectManager::kPriority_Default)?;
    }
    Ok(())
}

fn s_add_new_result_set(result_set: &mut CSearchResultSet, my_result_set: &CSearchResultSet) {
    for iter in my_result_set.iter() {
        result_set.push_back(iter.clone());
    }
}

fn s_make_empty_results(qf: &dyn IQueryFactory, opts: &Arc<CBlastOptions>, db_adapter: Option<&CLocalDbAdapter>, msg_vec: &mut TSearchMessages) -> Result<CSearchResultSet, CException> {
    // Search was not run, but we send back an empty CSearchResultSet.
    let local_query_data = qf.make_local_query_data(opts)?;

    let mut seqid_vec = TQueryIdVector::new();
    let mut ancill_vec = TAncillaryVector::new();
    let mut sa_vec = TSeqAlignVector::new();
    let mut res_type = eDatabaseSearch;
    let mut num_subjects = 0;
    if let Some(db_adapter) = db_adapter.filter(|a| !a.is_blast_db() && !a.is_db_scan_mode()) {
        res_type = eSequenceComparison;
        num_subjects = db_adapter.make_seq_info_src()?.size()?;
    }
    for index in 0..local_query_data.get_num_queries() {
        let query_id = local_query_data.get_seq_loc(index)?.get_id().cloned();
        // FIXME, PROBLEM??
        // local_query_data->GetQueryMessages(index, q_msg);
        // msg_vec.push_back(q_msg);
        seqid_vec.push(query_id.clone());
        sa_vec.push(None);
        let tmp_pair = (-1.0, -1.0);
        ancill_vec.push(Some(Arc::new(CBlastAncillaryData::new(tmp_pair, tmp_pair, tmp_pair, 0, false))));

        for _ in 1..num_subjects {
            let msg = TQueryMessages::default();
            msg_vec.push(msg);
            seqid_vec.push(query_id.clone());
            sa_vec.push(None);
            ancill_vec.push(Some(Arc::new(CBlastAncillaryData::new(tmp_pair, tmp_pair, tmp_pair, 0, false))));
        }
    }
    msg_vec.resize(seqid_vec.len(), TQueryMessages::default()); // FIXME
    unsafe { CSearchResultSet::new(seqid_vec, sa_vec, msg_vec.clone(), ancill_vec, None, res_type, std::ptr::null()) }
}

impl CBlastKmerSearch {
    /// Constructor; without a query factory, `set_query` comes before `run`.
    pub fn new(query_factory: Option<Arc<dyn IQueryFactory>>, opts_hndl: Arc<CBlastpKmerOptionsHandle>, db: Rc<CLocalDbAdapter>) -> Self {
        CBlastKmerSearch { m_QueryFactory: query_factory, m_OptsHandle: opts_hndl, m_Database: db, m_GIList: None, m_NegGIList: None }
    }

    /// Sets the queries.  Overrides any queries already set.
    pub fn set_query(&mut self, query_factory: Arc<dyn IQueryFactory>) {
        self.m_QueryFactory = Some(query_factory);
    }

    /// Limits output by GILIST
    pub fn set_gi_list_limit(&mut self, list: Arc<CSeqDBGiList>) {
        self.m_GIList = Some(list);
    }

    /// Limits output by negative GILIST
    pub fn set_gi_list_limit_negative(&mut self, list: Arc<CSeqDBNegativeList>) {
        self.m_NegGIList = Some(list);
    }

    /// Perform a KMER search then a BLAST search.
    ///
    /// The queries have to be in a `CObjMgr_QueryFactory`; with others the original uses a null pointer.
    pub fn run(&self) -> Result<CSearchResultSet, CException> {
        let seqdb = Arc::new(CSeqDB::new(self.m_Database.get_database_name(), ESeqType::eProtein, None, None)?);

        seqdb.set_number_of_threads(1, true)?;
        if self.m_OptsHandle.get_db_length() == 0 {
            self.m_OptsHandle.set_db_length(seqdb.get_total_length() as i64)?;
        }
        let kmer_opt_hndl = &self.m_OptsHandle;
        let mut opts = CBlastKmerOptions::new(); // KMER specific options.
        opts.set_thresh(kmer_opt_hndl.get_thresh());
        opts.set_min_hits(kmer_opt_hndl.get_min_hits());
        opts.set_num_target_seqs(kmer_opt_hndl.get_candidate_seqs());
        let Some(objmgr_qf) = deref(self.m_QueryFactory.as_ref())?.as_obj_mgr() else {
            NCBI_THROW!(CBlastException, eNotSupported, "A KMER search needs queries from the object manager");
        };
        let tsl_v = objmgr_qf.get_t_seq_loc_vector();
        debug_assert!(!tsl_v.is_empty());
        let mut blastkmer = CBlastKmer::new(&tsl_v, Arc::new(opts), seqdb.clone(), &string::new())?;
        if let Some(list) = &self.m_GIList {
            blastkmer.set_gi_list_limit(list.clone());
        } else if let Some(list) = &self.m_NegGIList {
            blastkmer.set_gi_list_limit_negative(list.clone());
        }
        let result_set = blastkmer.run_searches()?;

        // FIXME: check if all are same or use all?
        let scope_v = objmgr_qf.extract_scopes();
        s_get_sequences_into_scope(&result_set, &scope_v[0], &seqdb)?;

        let num_searches = result_set.get_num_queries();

        let mut search_results = CSearchResultSet::with_type(eDatabaseSearch);
        for index in 0..num_searches {
            let results = result_set.at(index);
            if results.has_errors() || results.has_warnings() {
                let msg = results.get_errors(eBlastSevWarning as i32);
                let query_id = msg.get_query_id();
                for iter in msg.iter() {
                    CNcbiOstream::cerr().write(STR!(query_id, " ", iter.get_message(true), "\n"));
                }
            }
            let scores = results.get_scores();
            let query_vector_temp: TSeqLocVector = vec![tsl_v[index].clone()];
            let qfactory = Arc::new(CObjMgr_QueryFactory::new(&query_vector_temp)?);
            if !scores.is_empty() {
                let mut subject_tsl = TSeqLocVector::new();
                results.get_tsl(&mut subject_tsl, &scope_v[0]);
                let subject_tsl = Arc::new(subject_tsl);

                let seq_src = multi_seq_blast_seq_src_init(subject_tsl.clone(), eBlastTypeBlastp, true);
                let seqinfo_src = Rc::new(CSeqVecSeqInfoSrc::new(subject_tsl)?);
                let mut lcl_blast = CLocalBlast::from_seq_src(qfactory, &self.m_OptsHandle, seq_src, Some(seqinfo_src))?;
                let my_blast_results = lcl_blast.run()?;
                s_add_new_result_set(&mut search_results, &my_blast_results);
                drop(lcl_blast);
                unsafe { blast_seq_src_free(seq_src) };
            } else {
                let mut msg = TSearchMessages::default();
                if results.has_errors() || results.has_warnings() {
                    let qmsg = results.get_errors(eBlastSevWarning as i32);
                    msg.push(qmsg);
                }
                let my_blast_results = s_make_empty_results(&*qfactory, self.m_OptsHandle.set_options(), None, &mut msg)?;
                s_add_new_result_set(&mut search_results, &my_blast_results);
            }
        }
        Ok(search_results)
    }
}
