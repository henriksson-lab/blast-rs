//! algo/blast/blastinput/psiblast_args: main argument class for PSI-BLAST application.
use super::blast_args::{ETargetDatabase::*, *};
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::phiblast_prot_options::CPHIBlastProtOptionsHandle;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use ncbi_toolkit::objects::CPssmWithParameters;
use std::sync::Arc;

/// Handles command line arguments for psiblast binary
pub struct CPsiBlastAppArgs(CBlastAppArgs, TArgs<CPsiBlastArgs>);

impl CPsiBlastAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        let kFilterByDefault = false;
        base.push(CProgramDescriptionArgs::new("psiblast", "Position-Specific Iterated BLAST"));
        base.set_client_id("psiblast");
        const kDefaultTask: &str = "psiblast";
        base.m_Task = kDefaultTask.into();
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        db_args.set_ipg_filtering_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, false, false, false, false));
        base.push(CFilteringArgs::new(kQueryIsProtein, kFilterByDefault));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CCompositionBasedStatsArgs::new(true, kDfltArgCompBasedStats, ""));
        base.push(CGapTriggerArgs::new(kQueryIsProtein));
        let m_PsiBlastArgs = base.push(CPsiBlastArgs::new(eProteinDb, false));
        base.push(CPssmEngineArgs::new(false));
        base.push(CPhiBlastArgs);
        base.push(CDebugArgs);
        Ok(CPsiBlastAppArgs(base, m_PsiBlastArgs))
    }

    /// Get the PSSM read from checkpoint file
    pub fn get_input_pssm(&self) -> Option<Arc<CPssmWithParameters>> {
        self.1.borrow().get_input_pssm()
    }
    /// Set the PSSM read from saved search strategy
    pub fn set_input_pssm(&mut self, pssm: Option<Arc<CPssmWithParameters>>) {
        self.1.borrow_mut().set_input_pssm(pssm);
    }
    /// Get the number of iterations to perform
    pub fn get_number_of_iterations(&self) -> usize {
        self.1.borrow().get_number_of_iterations()
    }
    /// Set the number of iterations to perform from saved search strategy
    pub fn set_number_of_iterations(&mut self, num_iters: u32) {
        self.1.borrow_mut().set_number_of_iterations(num_iters);
    }
    /// Should the checkpoint PSSM be saved?
    pub fn save_checkpoint(&self) -> bool {
        self.1.borrow().requires_check_point_output()
    }
    pub fn get_checkpoint_stream(&mut self) -> Option<CNcbiOstream> {
        self.1.borrow_mut().get_check_point_output_stream()
    }
    /// Should the ASCII PSSM be saved?
    pub fn save_ascii_pssm(&self) -> bool {
        self.1.borrow().requires_ascii_pssm_output()
    }
    pub fn get_ascii_pssm_stream(&mut self) -> Option<CNcbiOstream> {
        self.1.borrow_mut().get_ascii_matrix_output_stream()
    }
    /// Should the PSSM be saved after the last database search?
    pub fn get_save_last_pssm(&self) -> bool {
        self.1.borrow().get_save_last_pssm()
    }
}

impl IBlastAppArgs for CPsiBlastAppArgs {
    fn as_psi_blast(&mut self) -> Option<&mut CPsiBlastAppArgs> {
        Some(self)
    }
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        if args.is_set(kArgPHIPatternFile) {
            Ok(options_base(Arc::new(CPHIBlastProtOptionsHandle::new(locality)?)))
        } else {
            Ok(options_base(Arc::new(CPSIBlastOptionsHandle::new(locality)?)))
        }
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(ePSIBlast, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
