//! algo/blast/proteinkmer/blastkmerresults: results of KMER searches.
use super::blastkmerutils::*;
use crate::algo::blast::api::blast_types::{CSearchMessage, TQueryMessages, TSearchMessages};
use crate::algo::blast::api::sseqloc::{SSeqLoc, TSeqLocVector};
use crate::algo::blast::core::blast_message::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::ncbiutil::find_best_choice;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq_id::E_SIC::e_YES;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::CSeqDB;
use std::rc::Rc;
use std::sync::Arc;

/// Vector of pairs of seq-ids and scores
pub type TBlastKmerScoreVector = Vec<(CSeq_id, f64)>;

/// This class represents the results for one KMER search (one query).
/// The structure is filled in after the search is done.
/// NOTE: recoverable errors (e.g., query shorter than KMER size) will NOT
/// trigger an exception but the CBlastKmerResults for that query will have
/// an error or warning.  Use the HasError or HasWarning message to check.
#[derive(Clone)]
pub struct CBlastKmerResults {
    /// Query ID.
    m_QueryId: Option<CSeq_id>,
    /// Vector of Seq-ids and scores
    m_Scores: TBlastKmerScoreVector,
    /// Ancillary data
    m_Stats: BlastKmerStats,
    /// Database searched
    m_SeqDB: Option<Arc<CSeqDB>>,
    /// error/warning messages for this query
    m_Errors: TQueryMessages,
}

impl CBlastKmerResults {
    /// Constructor
    pub fn new(query: Option<CSeq_id>, scores: &TBlastKmerPrelimScoreVector, stats: &BlastKmerStats, seqdb: Option<Arc<CSeqDB>>, errs: &TQueryMessages) -> Result<Self, CException> {
        let mut r = CBlastKmerResults { m_QueryId: query, m_Scores: vec![], m_Stats: stats.clone(), m_SeqDB: seqdb, m_Errors: errs.clone() };
        r.x_init_score_vec(scores)?;
        Ok(r)
    }

    /// Saves the matches as TBlastKmerScoreVector.
    /// Also does the lookup of the Seq-id of subject sequences.
    fn x_init_score_vec(&mut self, scores: &TBlastKmerPrelimScoreVector) -> Result<(), CException> {
        self.m_Scores.reserve(scores.len());
        for iter in scores {
            let seqids = deref(self.m_SeqDB.as_ref())?.get_seq_ids(iter.0 as i32)?;
            // Removed by GIList limit.
            if !seqids.is_empty() {
                // logic is similar to the one in GetSequenceLengthAndId  blast_seqinfosrc_aux.cpp
                let mut id = deref(find_best_choice(&seqids, CSeq_id::best_rank_score))?;
                if !id.is_gi() {
                    id = &seqids[0]; // if GI-less, just grab first accession
                }
                let retval = (id.clone(), iter.1);
                self.m_Scores.push(retval);
            }
        }
        Ok(())
    }

    /// Get the vector of GIs and scores for the matches
    pub fn get_scores(&self) -> &TBlastKmerScoreVector {
        &self.m_Scores
    }

    /// Get the results as a TSeqLocVector
    pub fn get_tsl(&self, tsl: &mut TSeqLocVector, scope: &CScope) {
        let scores = self.get_scores();
        for iter in scores {
            let seqloc = CSeq_loc::e_Whole(iter.0.clone());
            let ssl = SSeqLoc::new(Arc::new(seqloc), scope.clone());
            tsl.push(ssl);
        }
    }

    /// Get the statistics for the search.
    pub fn get_stats(&self) -> &BlastKmerStats {
        &self.m_Stats
    }

    /// Set the statistics
    pub fn set_stats(&mut self, stats: &BlastKmerStats) {
        self.m_Stats = stats.clone();
    }

    /// Return Query ID
    pub fn get_seq_id(&self) -> Option<&CSeq_id> {
        self.m_QueryId.as_ref()
    }

    /// Accessor for the error/warning messsages for this query
    ///
    /// `min_severity`: minimum severity to report errors; the original's default is `eBlastSevError`
    pub fn get_errors(&self, min_severity: i32) -> TQueryMessages {
        let mut errs = TQueryMessages::default();
        for iter in self.m_Errors.iter() {
            if iter.get_severity() as i32 >= min_severity {
                errs.push(iter.clone());
            }
        }
        errs.set_query_id(self.m_Errors.get_query_id());
        errs
    }

    /// Returns true if there are errors among the results for this object
    pub fn has_errors(&self) -> bool {
        self.m_Errors.iter().any(|iter| iter.get_severity() >= eBlastSevError)
    }

    /// Returns true if there are warnings among the results for this object
    pub fn has_warnings(&self) -> bool {
        self.m_Errors.iter().any(|iter| iter.get_severity() == eBlastSevWarning)
    }
}

/// This class holds one or more CBlastKmerResults
#[derive(Default)]
pub struct CBlastKmerResultsSet {
    /// Vectors of results
    m_Results: Vec<Rc<CBlastKmerResults>>,
    /// Number or queries
    m_NumQueries: usize,
}

impl CBlastKmerResultsSet {
    /// Default constructor
    pub fn new() -> Self {
        Self::default()
    }

    /// Constructor: one element of `ids`, `scores`, `stats` and `msg_vec` for each query
    pub fn from_results(ids: &[Option<CSeq_id>], scores: &[TBlastKmerPrelimScoreVector], stats: &[BlastKmerStats], seqdb: Option<Arc<CSeqDB>>, msg_vec: &TSearchMessages) -> Result<Self, CException> {
        let mut r = Self::default();
        r.x_init(ids, scores, stats, seqdb, msg_vec)?;
        Ok(r)
    }

    fn x_init(&mut self, ids: &[Option<CSeq_id>], scores: &[TBlastKmerPrelimScoreVector], stats: &[BlastKmerStats], seqdb: Option<Arc<CSeqDB>>, msg_vec: &TSearchMessages) -> Result<(), CException> {
        self.m_NumQueries = ids.len();
        for i in 0..ids.len() {
            self.m_Results.push(Rc::new(CBlastKmerResults::new(ids[i].clone(), &scores[i], &stats[i], seqdb.clone(), &msg_vec[i])?));
        }
        Ok(())
    }

    /// `operator[](size_type)`: Array-like access to the results
    pub fn at(&self, i: usize) -> &Rc<CBlastKmerResults> {
        &self.m_Results[i]
    }

    /// `operator[](const CSeq_id&)`: Array like acces with CSeq_id indices
    pub fn by_id(&self, ident: &CSeq_id) -> Result<Option<&Rc<CBlastKmerResults>>, CException> {
        for i in 0..self.m_Results.len() {
            if e_YES == ident.compare(deref(self.m_Results[i].get_seq_id())?) {
                return Ok(Some(&self.m_Results[i]));
            }
        }

        Ok(None)
    }

    /// Returns the number of queries.
    pub fn get_num_queries(&self) -> usize {
        self.m_NumQueries
    }

    /// Add an element to m_Results
    pub fn push_back(&mut self, element: Rc<CBlastKmerResults>) {
        self.m_Results.push(element);
        self.m_NumQueries += 1;
    }
}

/// Empty results (use on error)
///
/// `query_num` is the zero offset number of the query in `query_vector`. The original's default severity is `eBlastSevError`.
pub fn make_empty_results(query_vector: &TSeqLocVector, query_num: i32, err_msg: &string, severity: EBlastSeverity) -> Result<Rc<CBlastKmerResults>, CException> {
    let seqid = deref(query_vector[query_num as usize].seqloc.get_id())?.clone();
    let msg = Arc::new(CSearchMessage::new(severity, -1, err_msg.clone()));
    let mut errs = TQueryMessages::default();
    errs.push(msg);
    let score_vec = TBlastKmerPrelimScoreVector::new();
    let stats = BlastKmerStats::default();
    errs.set_query_id(seqid.as_fasta_string());
    Ok(Rc::new(CBlastKmerResults::new(Some(seqid), &score_vec, &stats, None, &errs)?))
}
