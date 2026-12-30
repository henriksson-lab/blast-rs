//! algo/blast/blastinput/rmblastn_args: main argument class for RMBLASTN application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_aux::program_name_to_enum;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle, ETaskSets};
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;

/// Handles command line arguments for rmblastn binary
pub struct CRMBlastnAppArgs(CBlastAppArgs);

impl CRMBlastnAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = false;
        base.push(CProgramDescriptionArgs::new("rmblastn", "Nucleotide-Nucleotide BLAST with RepeatMasker Extensions"));
        const kDefaultTask: &str = "rmblastn";
        base.m_Task = kDefaultTask.into();
        let tasks = CTaskCmdLineArgs::tasks(CBlastOptionsFactory::get_tasks(ETaskSets::eNuclNucl));
        base.push(CTaskCmdLineArgs::new(tasks, kDefaultTask));
        let db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, true, false, false, false));
        base.push(CNuclArgs);
        base.push(CDiscontiguousMegablastArgs);
        base.push(CFilteringArgs::new(kQueryIsProtein, true));
        base.push(CRMBlastNArg);
        base.push(CGappedArgs);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.push(CMbIndexArgs);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        Ok(CRMBlastnAppArgs(base))
    }
}

impl IBlastAppArgs for CRMBlastnAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        debug_assert!(args.is_set(kTask));
        let task = args.get(kTask)?.as_string()?;
        self.0.x_create_options_handle_with_task(locality, task)
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(program_name_to_enum(self.get_task())?, false, false, true, b"", false)
    }
}
