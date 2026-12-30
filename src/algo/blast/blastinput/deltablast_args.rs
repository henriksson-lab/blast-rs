//! algo/blast/blastinput/deltablast_args: main argument class for DELTA-BLAST application.
use super::blast_args::{ETargetDatabase::*, *};
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::deltablast_options::CDeltaBlastOptionsHandle;
use crate::algo::blast::api::uniform_search::CSearchDatabase;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiOstream;
use std::sync::Arc;

/// Handles command line arguments for deltablast binary
pub struct CDeltaBlastAppArgs(CBlastAppArgs, TArgs<CPsiBlastArgs>, TArgs<CDeltaBlastArgs>);

impl CDeltaBlastAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        base.push(CProgramDescriptionArgs::new("deltablast", "Domain enhanced lookup time accelarated BLAST"));
        let kQueryIsProtein = true;
        let kFilterByDefault = false;
        let kIsDeltaBlast = true;
        let kIsCBS2and3Supported = false;
        base.set_client_id("deltablast");
        const kDefaultTask: &str = "deltablast";
        base.m_Task = kDefaultTask.into();
        let db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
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
        base.push(CCompositionBasedStatsArgs::new(kIsCBS2and3Supported, kDfltArgCompBasedStatsDelta, ""));
        base.push(CGapTriggerArgs::new(kQueryIsProtein));
        let m_PsiBlastArgs = base.push(CPsiBlastArgs::new(eProteinDb, kIsDeltaBlast));
        base.push(CPssmEngineArgs::new(kIsDeltaBlast));
        let m_DeltaBlastArgs = base.push(CDeltaBlastArgs::default());
        base.push(CDebugArgs);
        Ok(CDeltaBlastAppArgs(base, m_PsiBlastArgs, m_DeltaBlastArgs))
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
    /// Get the number of PSI-BLAST iterations
    pub fn get_number_of_psi_blast_iterations(&self) -> usize {
        self.1.borrow().get_number_of_iterations()
    }
    /// Get the domain database
    pub fn get_domain_database(&self) -> Option<Arc<CSearchDatabase>> {
        self.2.borrow().get_domain_database()
    }
    /// Get show domain hits option value
    pub fn get_show_domain_hits(&self) -> bool {
        self.2.borrow().get_show_domain_hits()
    }
}

impl IBlastAppArgs for CDeltaBlastAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CDeltaBlastOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eDeltaBlast, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
