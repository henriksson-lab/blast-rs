//! algo/blast/api/psiblast_impl: the search of PSI-BLAST with a position-specific scoring matrix (PSSM) or a query, in a
//! database or in sequences.
use crate::algo::blast::api::core_ref::CCoreRef;
use super::core_ref::EKarlinBlk;
use super::blast_exception::CBlastException;
use super::blast_options::CBlastOptions;
use super::blast_options_handle::CBlastOptionsHandle;
use super::blast_results::CSearchResultSet;
use super::blast_types::*;
use super::local_db_adapter::CLocalDbAdapter;
use super::objmgrfree_query_data::CObjMgrFree_QueryFactory;
use super::prelim_stage::CBlastPrelimSearch;
use super::psiblast_aux_priv::*;
use super::query_data::IQueryFactory;
use super::setup_factory::CThreadable;
use super::traceback_stage::CBlastTracebackSearch;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::objects::CSeq_entry;
use ncbi_toolkit::objects::CPssmWithParameters;
use std::rc::Rc;
use std::sync::Arc;

/// This class is a concrete strategy for CPsiBlast and CPsiBl2Seq.
///
/// The original changes the caller's PSSM; this object has its own one instead, see `get_pssm`.
pub struct CPsiBlastImpl {
    base: CThreadable,
    /// PSSM to be used as query
    m_Pssm: Option<CPssmWithParameters>,
    /// Query sequence (either extracted from PSSM or provided in constructor)
    m_Query: Arc<dyn IQueryFactory>,
    /// PSI-BLAST subject abstraction
    m_Subject: Rc<CLocalDbAdapter>,
    /// Options to use
    m_Opts: Arc<CBlastOptions>,
    /// Specifies whether the results should be for database search or bl2seq
    m_ResultType: EResultType,
}

impl CPsiBlastImpl {
    /// Constructor to compute the search with a PSSM
    pub fn from_pssm(mut pssm: CPssmWithParameters, subject: Rc<CLocalDbAdapter>, options: Option<&CBlastOptionsHandle>) -> Result<Self, CException> {
        let options = Self::x_validate(Some(&pssm), None, options)?;

        // x_ExtractQueryFromPssm
        let Some(CSeq_entry::e_Seq(query_bioseq)) = pssm.get_query() else { unreachable!("validated") };
        let query = Arc::new(CObjMgrFree_QueryFactory::from_bioseq(query_bioseq));

        // x_CreatePssmScoresFromFrequencyRatios: if there are only frequency ratios, compute the scores
        if pssm.pssm.final_data.as_ref().is_none_or(|d| d.scores.is_empty()) {
            psi_blast_compute_pssm_scores(&mut pssm, options.set_options())?;
        }
        Ok(CPsiBlastImpl { base: CThreadable::default(), m_Pssm: Some(pssm), m_Query: query, m_Subject: subject, m_Opts: options.set_options().clone(), m_ResultType: eDatabaseSearch })
    }

    /// Constructor to compute the search with a protein query and BLOSUM-like scores
    pub fn from_query(query: Arc<dyn IQueryFactory>, subject: Rc<CLocalDbAdapter>, options: Option<&CBlastOptionsHandle>) -> Result<Self, CException> {
        let options = Self::x_validate(None, Some(&*query), options)?;
        Ok(CPsiBlastImpl { base: CThreadable::default(), m_Pssm: None, m_Query: query, m_Subject: subject, m_Opts: options.set_options().clone(), m_ResultType: eDatabaseSearch })
    }

    /// Perform sanity checks on input arguments; gives the options. (The subject can't be missing here.)
    fn x_validate<'a>(pssm: Option<&CPssmWithParameters>, query: Option<&dyn IQueryFactory>, options: Option<&'a CBlastOptionsHandle>) -> Result<&'a CBlastOptionsHandle, CException> {
        // Validate the options
        let Some(options) = options else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing options");
        };
        options.validate()?;

        // Either PSSM or a protein query must be provided
        if let Some(pssm) = pssm {
            CPsiBlastValidate::pssm(pssm, false)?;
        } else if let Some(query) = query {
            CPsiBlastValidate::query_factory(query, options, EQueryFactoryType::eQFT_Query)?;
        } else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing query or pssm");
        }
        Ok(options)
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    /// Run the PSI-BLAST engine for one iteration
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        let nthreads = self.base.get_number_of_threads();
        self.m_Subject.reset_blast_seq_src_iteration();

        // Run the preliminary stage
        let mut prelim_search = CBlastPrelimSearch::from_seq_src(self.m_Query.clone(), self.m_Opts.clone(), self.m_Subject.make_seq_src()?, self.m_Pssm.as_ref())?;
        prelim_search.set_number_of_threads(nthreads);
        let core_data = prelim_search.run()?;

        // Run the traceback stage
        let seqinfo_src = self.m_Subject.make_seq_info_src()?;
        let search_messages = prelim_search.get_search_messages().clone();
        let mut tback = CBlastTracebackSearch::from_internal_data(self.m_Query.clone(), core_data.clone(), self.m_Opts.clone(), seqinfo_src, search_messages);
        tback.set_result_type(self.m_ResultType);
        tback.set_number_of_threads(nthreads);
        let results = tback.run()?;

        // Save the K/A values
        if let Some(pssm) = &mut self.m_Pssm {
            let pssm = &mut pssm.pssm;
            let core_data = core_data.borrow();
            let sbp = CCoreRef::from(&**deref(core_data.m_ScoreBlk.as_ref())?);
            let (gapped, ungapped) = (deref(sbp.karlin_blk(EKarlinBlk::eGapPsi, 0))?, deref(sbp.karlin_blk(EKarlinBlk::ePsi, 0))?);
            pssm.set_lambda(gapped.lambda);
            pssm.set_kappa(gapped.k);
            pssm.set_h(gapped.h);
            pssm.set_lambda_ungapped(ungapped.lambda);
            pssm.set_kappa_ungapped(ungapped.k);
            pssm.set_h_ungapped(ungapped.h);
        }
        Ok(results)
    }

    /// This method allows the same object to be reused when performing multiple iterations. Iteration state is kept in the
    /// CPsiBlastIterationState object
    pub fn set_pssm(&mut self, pssm: CPssmWithParameters) -> Result<(), CException> {
        CPsiBlastValidate::pssm(&pssm, true)?;
        self.m_Pssm = Some(pssm);
        Ok(())
    }

    /// Accessor for the most recently used PSSM
    pub fn get_pssm(&self) -> Option<&CPssmWithParameters> {
        self.m_Pssm.as_ref()
    }

    /// Sets the result type: eDatabaseSearch (default) or eSequenceComparison (for BLAST 2 Sequences)
    pub fn set_result_type(&mut self, type_: EResultType) {
        self.m_ResultType = type_;
    }
}
