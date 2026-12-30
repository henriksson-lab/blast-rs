//! algo/blast/blastinput/rpstblastn_args: main argument class for RPSTBLASTN application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::rpstblastn_options::CRPSTBlastnOptionsHandle;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use std::sync::Arc;
use super::rpsblast_args::c_rps_blast_mt_args;

/// Handles command line arguments for rpstblastn binary
pub struct CRPSTBlastnAppArgs(CBlastAppArgs);

impl CRPSTBlastnAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kFilterByDefault = false;
        let kQueryIsProtein = false;
        let kIsRpsBlast = true;
        let kIsCBS2and3Supported = false;
        base.push(CProgramDescriptionArgs::new("rpstblastn", "Translated Reverse Position Specific BLAST"));
        base.set_client_id("rpstblastn");
        const kDefaultTask: &str = "rpstblastn";
        base.m_Task = kDefaultTask.into();
        let db_args = CBlastDatabaseArgs::new(false, kIsRpsBlast, false, false, false);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(!kQueryIsProtein, kIsRpsBlast, false, false, false, false));
        base.push(CGeneticCodeArgs::new(ETarget::eQuery));
        base.push(CFilteringArgs::new(!kQueryIsProtein, kFilterByDefault));
        base.push(CWindowSizeArg);
        base.push(CGappedArgs);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(c_rps_blast_mt_args()));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        base.push(CCompositionBasedStatsArgs::new(kIsCBS2and3Supported, kDfltArgCompBasedStatsRPS, ""));
        Ok(CRPSTBlastnAppArgs(base))
    }

    /// `CRPSTBlastnNodeArgs`: the arguments for a part of the queries, in FASTA format, that are searched together. The output goes
    /// to the string stream of the caller.
    pub fn new_node(input: string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        r.0.m_NodeInput = Some(CNcbiIstream::from_string(input).into());
        Ok(r)
    }
}

impl IBlastAppArgs for CRPSTBlastnAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CRPSTBlastnOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eRPSTblastn, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
