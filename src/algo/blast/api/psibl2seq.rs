//! algo/blast/api/psibl2seq: PSI-BLAST between a PSSM or a query and subject sequences.
use super::blast_options_handle::{CBlastOptionsHandle, OptionsHandle, options_base};
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_results::CSearchResultSet;
use super::blast_types::eSequenceComparison;
use super::local_db_adapter::CLocalDbAdapter;
use super::psiblast_impl::CPsiBlastImpl;
use super::psiblast_options::CPSIBlastOptionsHandle;
use super::query_data::IQueryFactory;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::CPssmWithParameters;
use std::rc::Rc;
use std::sync::Arc;

/// Runs a single iteration of the PSI-BLAST algorithm between 2 sequences.
pub struct CPsiBl2Seq {
    /// Implementation class
    m_Impl: CPsiBlastImpl,
}

impl CPsiBl2Seq {
    /// Constructor to compare a PSSM against protein sequences
    pub fn from_pssm(pssm: CPssmWithParameters, subject: Arc<dyn IQueryFactory>, options: Arc<CPSIBlastOptionsHandle>) -> Result<Self, CException> {
        let (subject, options) = Self::x_init_subject(subject, options)?;
        Ok(CPsiBl2Seq { m_Impl: CPsiBlastImpl::from_pssm(pssm, subject, Some(&options))? })
    }

    /// Constructor to compare a PSSM against the sequences of an adapter
    pub fn from_pssm_adapter(pssm: CPssmWithParameters, subject: Rc<CLocalDbAdapter>, options: Option<&CPSIBlastOptionsHandle>) -> Result<Self, CException> {
        Ok(CPsiBl2Seq { m_Impl: CPsiBlastImpl::from_pssm(pssm, subject, options.map(|o| &**o as _))? })
    }

    /// Constructor to compare protein sequences
    pub fn from_query(query: Arc<dyn IQueryFactory>, subject: Arc<dyn IQueryFactory>, options: Arc<CBlastProteinOptionsHandle>) -> Result<Self, CException> {
        let (subject, options) = Self::x_init_subject(subject, options)?;
        Ok(CPsiBl2Seq { m_Impl: CPsiBlastImpl::from_query(query, subject, Some(&options))? })
    }

    /// Auxiliary function to create a subject
    fn x_init_subject<T: OptionsHandle>(subject: Arc<dyn IQueryFactory>, options: Arc<T>) -> Result<(Rc<CLocalDbAdapter>, Arc<CBlastOptionsHandle>), CException> {
        let options = options_base(options);
        Ok((Rc::new(CLocalDbAdapter::from_subjects(Some(subject), Some(options.clone()), false)?), options))
    }

    /// Accessor for the PSSM, which the original changes in the caller's object
    pub fn get_pssm(&self) -> Option<&CPssmWithParameters> {
        self.m_Impl.get_pssm()
    }

    /// Run the engine for one iteration
    pub fn run(&mut self) -> Result<CSearchResultSet, CException> {
        self.m_Impl.set_result_type(eSequenceComparison);
        self.m_Impl.run()
    }
}
