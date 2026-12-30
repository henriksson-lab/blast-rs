//! algo/blast/api/psiblast_options: options of psiblast.
use super::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};


OPTIONS_HANDLE! {
    /// Handle to the protein-protein options to the BLAST algorithm.
    CPSIBlastOptionsHandle: CBlastAdvancedProteinOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
    }
}

OPTIONS_ACCESS! { CPSIBlastOptionsHandle {
    get_inclusion_threshold set_inclusion_threshold f64;
    get_pseudo_count set_pseudo_count i32;
} }

impl CPSIBlastOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastAdvancedProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(ePSIBlast)?;
        if retval.m_Opts.get_locality() == EAPILocality::eRemote {
            return Ok(retval);
        }
        retval.set_psi_blast_defaults()?;
        Ok(retval)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastp", "psi");
        Ok(())
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.clear_filter_options() // turn off all filtering.
    }

    /// Sets PSIBlastDefaults
    fn set_psi_blast_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_inclusion_threshold(PSI_INCLUSION_ETHRESH)?;
        self.m_Opts.set_pseudo_count(PSI_PSEUDO_COUNT_CONST)
    }

    /// Sets PSITblastnDefaults
    pub fn set_psi_tblastn_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_program(ePSITblastn)?;
        self.m_Opts.set_smith_waterman_mode(false)?;
        self.m_Opts.set_db_genetic_code(BLAST_GENETIC_CODE)?;
        // Threshold for the first pass through database.
        self.m_Opts.set_word_threshold(BLAST_WORD_THRESHOLD_TBLASTN.into())
    }
}
