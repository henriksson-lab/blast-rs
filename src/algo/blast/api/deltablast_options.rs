//! algo/blast/api/deltablast_options: options of deltablast.
use super::blast_advprot_options::CBlastAdvancedProteinOptionsHandle;
use super::psiblast_options::CPSIBlastOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::composition_adjustment::composition_constants::*;

OPTIONS_HANDLE! {
    /// Handle to the protein-protein options to the DELTA-BLAST algorithm.
    CDeltaBlastOptionsHandle: CPSIBlastOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
    }
}

OPTIONS_ACCESS! { CDeltaBlastOptionsHandle {
    get_domain_inclusion_threshold set_domain_inclusion_threshold f64;
} }

impl CDeltaBlastOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CPSIBlastOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eDeltaBlast)?;
        if retval.m_Opts.get_locality() == EAPILocality::eRemote {
            return Ok(retval);
        }
        retval.set_delta_blast_defaults()?;
        Ok(retval)
    }

    /// Get e-value threshold for including sequences in Blast search
    pub fn get_psi_inclusion_threshold(&self) -> f64 {
        self.get_inclusion_threshold()
    }

    /// Set e-value threshold for including sequences in Blast search
    pub fn set_psi_inclusion_threshold(&self, th: f64) -> Result<(), CException> {
        self.set_inclusion_threshold(th)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("blastp", "delta_blast");
        Ok(())
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.clear_filter_options() // turn off all filtering.
    }

    fn set_delta_blast_defaults(&self) -> Result<(), CException> {
        self.m_Opts.set_inclusion_threshold(DELTA_INCLUSION_ETHRESH)?;
        self.m_Opts.set_pseudo_count(PSI_PSEUDO_COUNT_CONST)
    }

    /// The base class's version is the one it inherits.
    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastAdvancedProteinOptionsHandle::set_gapped_extension_defaults_impl(self)?;
        self.m_Opts.set_composition_based_stats(eCompositionBasedStats)
    }
}
