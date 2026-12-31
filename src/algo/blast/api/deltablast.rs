//! algo/blast/api/deltablast: DELTA-BLAST, which makes a PSSM from the conserved domains found in the query and searches
//! with it.
use super::blast_aux::{CPSIBlastOptions, CPSIDiagnosticsRequest};
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle};
use super::blast_results::CSearchResultSet;
use super::blast_rps_options::CBlastRPSOptionsHandle;
use super::blast_types::eRPSBlast;
use super::cdd_pssm_input::CCddInputData;
use super::deltablast_options::CDeltaBlastOptionsHandle;
use super::local_blast::CLocalBlast;
use super::local_db_adapter::CLocalDbAdapter;
use super::psibl2seq::CPsiBl2Seq;
use super::psiblast::CPsiBlast;
use super::pssm_engine::CPssmEngine;
use super::query_data::IQueryFactory;
use super::setup_factory::CThreadable;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_options::psi_blast_options_new;
use crate::algo::blast::core::blast_psi::psi_diagnostics_request_new_ex;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::na_strand::ESeqLocExtremes::eExtreme_Positional;
use ncbi_toolkit::objects::*;
use std::rc::Rc;
use std::sync::Arc;

/// Runs a DELTA-BLAST search: first RPS-BLAST with the domain database, then PSI-BLAST with the PSSM of its results
pub struct CDeltaBlast {
    base: CThreadable,
    /// Queries
    m_Queries: Arc<dyn IQueryFactory>,
    /// DELTA-BLAST subject abstraction
    m_Subject: Rc<CLocalDbAdapter>,
    /// Domain database
    m_DomainDb: Rc<CLocalDbAdapter>,
    /// DELTA-BLAST options
    m_Options: Arc<CDeltaBlastOptionsHandle>,
    /// Options for the RPS-BLAST search
    m_RpsOptions: Option<Arc<CBlastRPSOptionsHandle>>,
    /// PSSMs computed from CDD hits
    m_Pssm: Vec<CPssmWithParameters>,
    /// Conserved Domain hits
    m_DomainResults: Option<Rc<CSearchResultSet>>,
}

impl CDeltaBlast {
    /// Constructor to compare a protein sequence query against a protein database
    pub fn new(query_factory: Arc<dyn IQueryFactory>, blastdb: Rc<CLocalDbAdapter>, domaindb: Rc<CLocalDbAdapter>, options: Option<Arc<CDeltaBlastOptionsHandle>>, rps_options: Option<Arc<CBlastRPSOptionsHandle>>) -> Result<Self, CException> {
        let options = Self::x_validate(options)?;
        Ok(CDeltaBlast { base: CThreadable::default(), m_Queries: query_factory, m_Subject: blastdb, m_DomainDb: domaindb, m_Options: options, m_RpsOptions: rps_options, m_Pssm: vec![], m_DomainResults: None })
    }

    /// Perform sanity checks on input arguments; gives the options. (Queries, subject and domain database can't be
    /// missing here.)
    fn x_validate(options: Option<Arc<CDeltaBlastOptionsHandle>>) -> Result<Arc<CDeltaBlastOptionsHandle>, CException> {
        let Some(options) = options else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Missing options");
        };
        Ok(options)
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.base.set_number_of_threads(nthreads);
    }

    /// Run DELTA-BLAST: RPS-BLAST search, compute PSSM, and PSI-BLAST search
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        let opts = CPSIBlastOptions::default();
        let opts = unsafe {
            psi_blast_options_new(opts.as_ptr());
            &mut *opts.get()
        };
        opts.inclusion_ethresh = self.m_Options.get_domain_inclusion_threshold();

        // Make domain search
        let domain_results = Rc::new(self.x_find_domain_hits()?);
        self.m_DomainResults = Some(domain_results.clone());

        // get query sequences
        let query_data = self.m_Queries.make_local_query_data(self.m_Options.set_options())?;
        let seq_blk = query_data.get_sequence_blk()?;
        let query_info = query_data.get_query_info()?;
        let query_seq = |i: usize| unsafe {
            let context = &*(*query_info).contexts.add(i);
            core::slice::from_raw_parts((*seq_blk).sequence_start.add(context.query_offset as usize + 1), context.query_length as usize)
        };
        debug_assert!(domain_results.size() == query_data.get_num_queries());

        let diags = unsafe { CPSIDiagnosticsRequest::new(psi_diagnostics_request_new_ex(0)) };
        let mut m_Results: Option<CSearchResultSet> = None;
        let matrix_name = self.m_Options.get_matrix_name();

        // For each query create PSSM and search database
        for i in 0..domain_results.size() {
            // Alignments have places in the whole sequence, and CCddInputData takes them for places in the part that is
            // searched. The original then writes outside of its arrays and loses the domains (port/README.md).
            if query_data.get_seq_loc(i)?.get_start(eExtreme_Positional)? != 0 && domain_results.at(i).has_alignments() {
                NCBI_THROW!(CBlastException, eNotSupported, "DELTA-BLAST can't search with a part of a query that doesn't start at its first residue");
            }
            let mut pssm_input = CCddInputData::new(
                query_seq(i),
                domain_results.at(i).get_seq_align(),
                opts,
                self.m_DomainDb.get_database_name(),
                matrix_name.as_deref().unwrap_or_default(),
                self.m_Options.get_gap_opening_cost(),
                self.m_Options.get_gap_extension_cost(),
                unsafe { diags.get().as_ref() },
                &string::new(),
            )?;
            let mut pssm = CPssmEngine::from_cdd(&mut pssm_input)?.run()?;

            // If PSSM engine did not set the query id, use the one from the query
            if let Some(CSeq_entry::e_Seq(seq)) = &mut pssm.pssm.query
                && seq.id.is_empty()
            {
                seq.id.push(deref(query_data.get_seq_loc(i)?.get_id())?.clone());
            }

            // The PSSM is kept with what the search sets in it
            let results = if self.m_Subject.is_blast_db() {
                // Database search
                let mut psiblast = CPsiBlast::from_pssm(pssm, self.m_Subject.clone(), Some(&self.m_Options))?;
                psiblast.set_number_of_threads(self.base.get_number_of_threads());
                let results = psiblast.run()?;
                self.m_Pssm.extend(psiblast.get_pssm().cloned());
                results
            } else {
                // Subject sequences
                let mut psiblast = CPsiBl2Seq::from_pssm_adapter(pssm, self.m_Subject.clone(), Some(&self.m_Options))?;
                let results = psiblast.run()?;
                self.m_Pssm.extend(psiblast.get_pssm().cloned());
                results
            };

            if let Some(m_Results) = &mut m_Results {
                for res in results.iter() {
                    m_Results.push_back(res.clone());
                }
            } else {
                m_Results = Some(results);
            }
        }
        deref(m_Results)
    }

    /// Get PSSM computed with the results of the domain search for a query
    pub fn get_pssm(&self, index: usize) -> Result<&CPssmWithParameters, CException> {
        match self.m_Pssm.get(index) {
            Some(pssm) => Ok(pssm),
            None => NCBI_THROW!(CBlastException, eInvalidArgument, "PSSM index too large"),
        }
    }

    /// Get the results of the search in the domain database
    pub fn get_domain_results(&self) -> Option<&Rc<CSearchResultSet>> {
        self.m_DomainResults.as_ref()
    }

    /// Do RPS-BLAST search
    fn x_find_domain_hits(&self) -> Result<CSearchResultSet, CException> {
        let created;
        let opts: &CBlastOptionsHandle = if let Some(opts) = &self.m_RpsOptions {
            opts
        } else {
            // create default RPS-BLAST options
            created = CBlastOptionsFactory::create(eRPSBlast, EAPILocality::eLocal)?;
            created.set_evalue_threshold(self.m_Options.get_domain_inclusion_threshold())?;
            created.set_filter_string(Some(c"F"), true)?;
            &created
        };
        CLocalBlast::from_adapter(self.m_Queries.clone(), opts, self.m_DomainDb.clone())?.run()
    }
}
