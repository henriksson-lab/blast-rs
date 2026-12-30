//! algo/blast/api/psiblast: PSI-BLAST for a single iteration, and the PSSM for the next one.
use super::bioseq_extract_data_priv::CBlastQuerySourceBioseqSet;
use super::blast_aux::CPSIBlastOptions;
use super::blast_results::{CBlastAncillaryData, CSearchResultSet};
use super::blast_setup::*;
use super::local_db_adapter::CLocalDbAdapter;
use super::psi_pssm_input::CPsiBlastInputData;
use super::psiblast_aux_priv::psi_blast_add_ancillary_pssm_data;
use super::psiblast_impl::CPsiBlastImpl;
use super::psiblast_options::CPSIBlastOptionsHandle;
use super::pssm_engine::CPssmEngine;
use super::query_data::IQueryFactory;
use crate::algo::blast::core::blast_encoding::eBlastEncodingProtein;
use crate::algo::blast::core::blast_options::psi_blast_options_new;
use crate::algo::blast::core::blast_psi::PSIDiagnosticsRequest;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use std::ffi::CStr;
use std::rc::Rc;
use std::sync::Arc;

/// Runs a single iteration of the PSI-BLAST algorithm on a BLAST database or subject sequences.
pub struct CPsiBlast {
    /// Implementation class
    m_Impl: CPsiBlastImpl,
}

impl CPsiBlast {
    /// Constructor to compute the PSI-BLAST algorithm with a protein query
    pub fn from_query(query_factory: Arc<dyn IQueryFactory>, blastdb: Rc<CLocalDbAdapter>, options: Option<&CPSIBlastOptionsHandle>) -> Result<Self, CException> {
        Ok(CPsiBlast { m_Impl: CPsiBlastImpl::from_query(query_factory, blastdb, options.map(|o| &**o as _))? })
    }

    /// Constructor to compute a PSI-BLAST search with a PSSM, which must contain the query sequence and either scores
    /// or frequency ratios
    pub fn from_pssm(pssm: CPssmWithParameters, blastdb: Rc<CLocalDbAdapter>, options: Option<&CPSIBlastOptionsHandle>) -> Result<Self, CException> {
        Ok(CPsiBlast { m_Impl: CPsiBlastImpl::from_pssm(pssm, blastdb, options.map(|o| &**o as _))? })
    }

    /// This method allows the same object to be reused when performing multiple iterations. Iteration state is kept in the
    /// CPsiBlastIterationState object
    pub fn set_pssm(&mut self, pssm: CPssmWithParameters) -> Result<(), CException> {
        self.m_Impl.set_pssm(pssm)
    }

    /// Accessor for the most recently used PSSM
    pub fn get_pssm(&self) -> Option<&CPssmWithParameters> {
        self.m_Impl.get_pssm()
    }

    pub fn set_number_of_threads(&mut self, nthreads: usize) {
        self.m_Impl.set_number_of_threads(nthreads);
    }

    /// Run the PSI-BLAST engine for one iteration
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        self.m_Impl.run()
    }
}

/// Computes a PSSM from the result of a PSI-BLAST iteration
pub fn psi_blast_compute_pssm_from_alignment(
    query: Arc<CBioseq>,
    alignment: Arc<CSeq_align_set>,
    database_scope: &CScope,
    opts_handle: &CPSIBlastOptionsHandle,
    ancillary_data: &CBlastAncillaryData,
    diagnostics_request: Option<&PSIDiagnosticsRequest>,
) -> Result<CPssmWithParameters, CException> {
    // Extract PSSM engine options from options handle
    let opts = CPSIBlastOptions::default();
    let opts = unsafe {
        psi_blast_options_new(opts.as_ptr());
        &mut *opts.get()
    };
    opts.pseudo_count = opts_handle.get_pseudo_count();
    opts.inclusion_ethresh = opts_handle.get_inclusion_threshold();

    let mut query_descr = string::new();
    for desc in query.descr.iter().flat_map(|d| d.iter()) {
        if let CSeqdesc::e_Title(title) = desc {
            query_descr.extend_from_slice(title);
        }
    }

    let query_source = CBlastQuerySourceBioseqSet::from_bioseq(query, true)?;
    let mut warnings = string::new();
    let query_seq = query_source.get_blast_sequence(0, eBlastEncodingProtein, eNa_strand_unknown, eSentinels, Some(&mut warnings))?;
    debug_assert!(warnings.is_empty());

    let sequence = unsafe { core::slice::from_raw_parts(query_seq.data.get().add(1), query_seq.length as usize - 2) }; // without sentinels
    let matrix_name = opts_handle.get_matrix_name();
    let matrix_name: Option<&CStr> = matrix_name.as_deref();
    let mut input = CPsiBlastInputData::new(sequence, alignment, database_scope, opts, matrix_name, opts_handle.get_gap_opening_cost(), opts_handle.get_gap_extension_cost(), diagnostics_request, &query_descr)?;
    let mut engine = CPssmEngine::from_data(&mut input)?;
    engine.set_ungapped_statistical_params(ancillary_data);
    let mut retval = engine.run()?;

    psi_blast_add_ancillary_pssm_data(&mut retval, opts_handle.get_gap_opening_cost(), opts_handle.get_gap_extension_cost());
    Ok(retval)
}
