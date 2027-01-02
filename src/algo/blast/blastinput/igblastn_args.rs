//! algo/blast/blastinput/igblastn_args: main argument class for IGBLASTN application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_aux::program_name_to_enum;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::CBlastOptionsHandle;
use crate::algo::blast::igblast::igblast::CIgBlastOptions;
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, CArgs};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objmgr::scope::CScope;
use std::rc::Rc;
use std::sync::Arc;

/// Program description without BLAST+ version
pub(super) struct CIgBlastProgramDescriptionArgs {
    pub m_ProgName: &'static str,
    pub m_ProgDesc: &'static str,
}

impl IBlastCmdLineArgs for CIgBlastProgramDescriptionArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_usage_context(self.m_ProgName, self.m_ProgDesc, 78);
        Ok(())
    }
}

/// Handles command line arguments for igblastn binary
pub struct CIgBlastnAppArgs {
    m_Base: CBlastAppArgs,
    m_IgBlastArgs: TArgs<CIgBlastArgs>,
}

impl CIgBlastnAppArgs {
    pub fn new() -> Self {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = false;
        base.push(CIgBlastProgramDescriptionArgs { m_ProgName: "igblastn", m_ProgDesc: "BLAST for Ig and TCR sequences" });
        base.m_ClientId = "igblastn".into();
        let m_IgBlastArgs = base.push(CIgBlastArgs::new(false));
        base.m_BlastDbArgs = Some(base.push(CBlastDatabaseArgs::new(false, false, true, false, false)));
        let mut std_args = CStdCmdLineArgs::default();
        std_args.set_sra_accession_enabled(true);
        base.m_StdCmdLineArgs = Some(base.push(std_args));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, true, false, true, false));
        base.push(CGappedArgs);
        // Remove the search strategy as it's not needed in IgBLAST: it is the first one of m_Args
        base.m_Args.remove(0);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(true, eIsAirrRearrangement)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kDfltIgBlastNumThreads, eNotSupported)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        CIgBlastnAppArgs { m_Base: base, m_IgBlastArgs }
    }

    /// Get the options for igblast
    pub fn get_ig_blast_options(&self) -> Option<Rc<CIgBlastOptions>> {
        self.m_IgBlastArgs.borrow().get_ig_blast_options()
    }

    pub fn add_ig_sequence_scope(&self, scope: &CScope) {
        self.m_IgBlastArgs.borrow().add_ig_sequence_scope(scope);
    }
}

impl Default for CIgBlastnAppArgs {
    fn default() -> Self {
        Self::new()
    }
}

impl IBlastAppArgs for CIgBlastnAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.m_Base
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.m_Base
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        let retval = self.m_Base.x_create_options_handle_with_task(locality, &b"blastn".to_vec())?;
        retval.set_filter_string(Some(c"F"), true)?;
        let opts = retval.set_options();
        opts.set_match_reward(1)?;
        opts.set_mismatch_penalty(-1)?;
        opts.set_word_size(9)?;
        opts.set_gap_opening_cost(4)?;
        opts.set_gap_extension_cost(1)?;
        Ok(retval)
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(program_name_to_enum(self.get_task())?, self.m_Base.m_IsUngapped, false, true, b"", false)
    }
}
