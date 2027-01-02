//! algo/blast/blastinput/igblastp_args: main argument class for IGBLASTP application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use super::igblastn_args::CIgBlastProgramDescriptionArgs;
use crate::algo::blast::api::blast_aux::program_name_to_enum;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::composition_adjustment::composition_constants::eNoCompositionBasedStats;
use crate::algo::blast::igblast::igblast::CIgBlastOptions;
use ncbi_toolkit::corelib::ncbiargs::{CArgs};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objmgr::scope::CScope;
use std::rc::Rc;
use std::sync::Arc;

/// Handles command line arguments for igblastp binary
pub struct CIgBlastpAppArgs {
    m_Base: CBlastAppArgs,
    m_IgBlastArgs: TArgs<CIgBlastArgs>,
}

impl CIgBlastpAppArgs {
    pub fn new() -> Self {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        base.push(CIgBlastProgramDescriptionArgs { m_ProgName: "igblastp", m_ProgDesc: "BLAST for Ig and TCR sequences" });
        base.set_client_id("igblastp");
        let m_IgBlastArgs = base.push(CIgBlastArgs::new(true));
        base.m_BlastDbArgs = Some(base.push(CBlastDatabaseArgs::new(false, false, true, false, false)));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, true, false, true, false));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CGappedArgs);
        // Remove the search strategy as it's not needed in IgBLAST: it is the first one of m_Args
        base.m_Args.remove(0);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(true, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kDfltIgBlastNumThreads, eNotSupported)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        CIgBlastpAppArgs { m_Base: base, m_IgBlastArgs }
    }

    /// Get the options for igblast
    pub fn get_ig_blast_options(&self) -> Option<Rc<CIgBlastOptions>> {
        self.m_IgBlastArgs.borrow().get_ig_blast_options()
    }

    pub fn add_ig_sequence_scope(&self, scope: &CScope) {
        self.m_IgBlastArgs.borrow().add_ig_sequence_scope(scope);
    }
}

impl Default for CIgBlastpAppArgs {
    fn default() -> Self {
        Self::new()
    }
}

impl IBlastAppArgs for CIgBlastpAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.m_Base
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.m_Base
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        let retval = self.m_Base.x_create_options_handle_with_task(locality, &b"blastp".to_vec())?;
        retval.set_filter_string(Some(c"F"), true)?;
        let opts = retval.set_options();
        opts.set_composition_based_stats(eNoCompositionBasedStats)?;
        Ok(retval)
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(program_name_to_enum(self.get_task())?, self.m_Base.m_IsUngapped, false, true, b"", false)
    }
}
