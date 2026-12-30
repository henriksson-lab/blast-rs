//! algo/blast/vdb/tblastn_vdb_args: main argument class for tblastn_vdb application.
use super::blastn_vdb_args::CSRASearchModeArgs;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::eTblastn;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::api::tblastn_options::CTBlastnOptionsHandle;
use crate::algo::blast::blastinput::blast_args::{ETargetDatabase::*, *};
use crate::algo::blast::blastinput::blast_input_aux::get_query_batch_size;
use crate::algo::blast::blastinput::cmdline_flags::*;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::CPssmWithParameters;
use std::sync::Arc;

/// Handles command line arguments for the tblastn_vdb binary
pub struct CTblastnVdbAppArgs(CBlastAppArgs, TArgs<CPsiBlastArgs>);

impl CTblastnVdbAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        base.push(CProgramDescriptionArgs::new("tblastn", "Protein Query-Translated Subject BLAST"));
        base.set_client_id("tblastn");
        base.m_Task = "tblastn".into();
        base.m_BlastDbArgs = Some(base.push(CBlastDatabaseArgs::new_v_database()));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, false, false, false, false));
        base.push(CGeneticCodeArgs::new(ETarget::eDatabase));
        base.push(CGappedArgs);
        base.push(CLargestIntronSizeArgs);
        base.push(CFilteringArgs::new(kQueryIsProtein, true));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        // these aren't in the command line
        base.m_RemoteArgs = Some(std::rc::Rc::new(std::cell::RefCell::new(CRemoteArgs::default())));
        base.push(CSRASearchModeArgs);
        base.push(CCompositionBasedStatsArgs::new(true, kDfltArgCompBasedStats, ""));
        let m_PsiBlastArgs = base.push(CPsiBlastArgs::new(eNucleotideDb, false));
        base.push(CDebugArgs);
        Ok(CTblastnVdbAppArgs(base, m_PsiBlastArgs))
    }

    /// Get the PSSM read from checkpoint file
    pub fn get_input_pssm(&self) -> Option<Arc<CPssmWithParameters>> {
        self.1.borrow().get_input_pssm()
    }
    /// Set the PSSM read from saved search strategy
    pub fn set_input_pssm(&mut self, pssm: Option<Arc<CPssmWithParameters>>) {
        self.1.borrow_mut().set_input_pssm(pssm);
    }
}

impl IBlastAppArgs for CTblastnVdbAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        if args.is_set(kArgPSIInputChkPntFile) {
            let rv = CPSIBlastOptionsHandle::new(locality)?;
            rv.set_psi_tblastn_defaults()?;
            return Ok(options_base(Arc::new(rv)));
        }
        Ok(options_base(Arc::new(CTBlastnOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eTblastn, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
