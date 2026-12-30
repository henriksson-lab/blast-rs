//! algo/blast/blastinput/blastn_args: main argument class for BLASTN application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_aux::program_name_to_enum;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle, ETaskSets};
use crate::algo::blast::core::blast_program::eBlastTypeBlastn;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use std::sync::Arc;

/// Handles command line arguments for blastn binary
pub struct CBlastnAppArgs(CBlastAppArgs);

impl CBlastnAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = false;
        base.push(CProgramDescriptionArgs::new("blastn", "Nucleotide-Nucleotide BLAST"));
        base.set_client_id("blastn");
        const kDefaultTask: &str = "megablast";
        base.m_Task = kDefaultTask.into();
        let mut tasks = CTaskCmdLineArgs::tasks(CBlastOptionsFactory::get_tasks(ETaskSets::eNuclNucl));
        tasks.remove("vecscreen"); // vecscreen has its own program
        base.push(CTaskCmdLineArgs::new(tasks, kDefaultTask));
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        db_args.set_database_masking_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::from_program(eBlastTypeBlastn)?);
        base.push(CNuclArgs);
        base.push(CDiscontiguousMegablastArgs);
        base.push(CFilteringArgs::new(kQueryIsProtein, true));
        base.push(CGappedArgs);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.push(COffDiagonalRangeArg);
        base.push(CMbIndexArgs);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eIsSAM)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eSplitByDB)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        Ok(CBlastnAppArgs(base))
    }

    /// `CBlastnNodeArgs`: the arguments for a part of the queries, in FASTA format, that are searched together. The output goes
    /// to the string stream of the caller.
    pub fn new_node(input: string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        r.0.m_NodeInput = Some(CNcbiIstream::from_string(input).into());
        Ok(r)
    }
}

impl IBlastAppArgs for CBlastnAppArgs {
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
        get_query_batch_size(program_name_to_enum(self.get_task())?, self.0.m_IsUngapped, self.0.is_remote(), false, b"", false)
    }
}
