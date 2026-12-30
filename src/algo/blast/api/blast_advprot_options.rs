//! algo/blast/api/blast_advprot_options: options of protein searches with composition statistics.
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};

use crate::algo::blast::composition_adjustment::composition_constants::*;

OPTIONS_HANDLE! {
    /// Handle to the advanced protein-protein options (including composition based statistics and
    /// Smith-Waterman) to the BLAST algorithm.
    CBlastAdvancedProteinOptionsHandle: CBlastProteinOptionsHandle {
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
    }
}

OPTIONS_ACCESS! { CBlastAdvancedProteinOptionsHandle {
    get_composition_based_stats set_composition_based_stats ECompoAdjustModes;
    get_smith_waterman_mode set_smith_waterman_mode bool;
} }

impl CBlastAdvancedProteinOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eBlastp)?;
        Ok(retval)
    }

    /// Overrides SetGappedExtensionDefaults for CBlastProteinOptionsHandle
    pub(super) fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_gapped_extension_defaults_impl(self)?;
        self.m_Opts.set_composition_based_stats(eCompositionMatrixAdjust)?;
        self.m_Opts.set_smith_waterman_mode(false)?;
        debug_assert!(!self.m_Opts.get_seg_filtering());
        Ok(())
    }

    /// Overrides SetQueryOptionDefaults for CBlastProteinOptionsHandle
    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        CBlastProteinOptionsHandle::set_query_option_defaults_impl(self)?;
        self.set_seg_filtering(false) // disable SEG filtering because of eCompositionMatrixAdjust mode
    }
}
