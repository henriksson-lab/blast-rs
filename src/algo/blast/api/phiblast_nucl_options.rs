//! algo/blast/api/phiblast_nucl_options: options of PHI-BLAST for nucleotides.
use crate::algo::blast::core::c_array::CText;
use super::blast_nucl_options::CBlastNucleotideOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::OPTIONS_HANDLE;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use core::ffi::CStr;

OPTIONS_HANDLE! {
    /// Handle to the options of PHI-BLAST for nucleotides.
    CPHIBlastNuclOptionsHandle: CBlastNucleotideOptionsHandle {}
}

impl CPHIBlastNuclOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastNucleotideOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(ePHIBlastn)?;
        Ok(retval)
    }

    /// Returns the pattern as an ASCII string
    pub fn get_phi_pattern(&self) -> Option<CText> {
        self.m_Opts.get_phi_pattern()
    }

    /// Sets the pattern
    pub fn set_phi_pattern(&self, pattern: Option<&CStr>) -> Result<(), CException> {
        self.m_Opts.set_phi_pattern(pattern, true)
    }
}
