//! algo/blast/api/phiblast_prot_options: options of PHI-BLAST for proteins.
use crate::algo::blast::core::c_array::CText;
use super::blast_prot_options::CBlastProteinOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::OPTIONS_HANDLE;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use core::ffi::CStr;

OPTIONS_HANDLE! {
    /// Handle to the options of PHI-BLAST for proteins.
    CPHIBlastProtOptionsHandle: CBlastProteinOptionsHandle {}
}

impl CPHIBlastProtOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastProteinOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(ePHIBlastp)?;
        Ok(retval)
    }

    /// Returns the pattern as an ASCII string
    pub fn get_phi_pattern(&self) -> Option<CText> {
        self.m_Opts.get_phi_pattern()
    }

    /// Sets the pattern
    pub fn set_phi_pattern(&self, pattern: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_phi_pattern(pattern, false)
    }
}
