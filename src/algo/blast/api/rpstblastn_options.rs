//! algo/blast/api/rpstblastn_options: options of rpstblastn.
use super::blast_rps_options::CBlastRPSOptionsHandle;
use super::blast_options::EAPILocality;
use super::blast_types::*;
use crate::algo::blast::core::blast_options::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use crate::{OPTIONS_ACCESS, OPTIONS_HANDLE};


OPTIONS_HANDLE! {
    /// Handle to the options for translated nucleotide-RPS blast
    CRPSTBlastnOptionsHandle: CBlastRPSOptionsHandle {
        set_remote_program_and_service_blast3 = set_remote_program_and_service_blast3_impl,
        set_query_option_defaults = set_query_option_defaults_impl,
        set_gapped_extension_defaults = set_gapped_extension_defaults_impl,
    }
}

OPTIONS_ACCESS! { CRPSTBlastnOptionsHandle {
    get_db_genetic_code set_db_genetic_code i32;
} }

impl CRPSTBlastnOptionsHandle {
    /// Creates object with default options set
    pub fn new(locality: EAPILocality) -> Result<Self, CException> {
        let retval = Self::x_construct(CBlastRPSOptionsHandle::new(locality)?);
        retval.set_defaults()?;
        retval.m_Opts.set_program(eRPSTblastn)?;
        Ok(retval)
    }

    /// Set the program and service name for remote blast.
    fn set_remote_program_and_service_blast3_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_remote_program_and_service_blast3("tblastn", "rpsblast");
        Ok(())
    }

    fn set_gapped_extension_defaults_impl(&self) -> Result<(), CException> {
        CBlastRPSOptionsHandle::set_gapped_extension_defaults_impl(self)
    }

    fn set_query_option_defaults_impl(&self) -> Result<(), CException> {
        self.m_Opts.set_query_genetic_code(BLAST_GENETIC_CODE)
    }
}
