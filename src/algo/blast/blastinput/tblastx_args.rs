//! algo/blast/blastinput/tblastx_args: main argument class for TBLASTX application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::tblastx_options::CTBlastxOptionsHandle;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;

/// Handles command line arguments for tblastx binary
pub struct CTblastxAppArgs(CBlastAppArgs);

impl CTblastxAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = false;
        base.push(CProgramDescriptionArgs::new("tblastx", "Translated Query-Translated Subject BLAST"));
        base.set_client_id("tblastx");
        const kDefaultTask: &str = "tblastx";
        base.m_Task = kDefaultTask.into();
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        db_args.set_database_masking_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(!kQueryIsProtein, false, false, true, false, false));
        base.push(CLargestIntronSizeArgs);
        base.push(CFilteringArgs::new(!kQueryIsProtein, true));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.push(CGeneticCodeArgs::new(ETarget::eQuery));
        base.push(CGeneticCodeArgs::new(ETarget::eDatabase));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        Ok(CTblastxAppArgs(base))
    }
}

impl IBlastAppArgs for CTblastxAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CTBlastxOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eTblastx, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
