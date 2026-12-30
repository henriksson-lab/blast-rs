//! algo/blast/blastinput/blastx_args: main argument class for BLASTX application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle};
use crate::algo::blast::api::blast_types::*;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use std::collections::BTreeSet;
use std::sync::Arc;

/// Handles command line arguments for blastx binary
pub struct CBlastxAppArgs(CBlastAppArgs, bool);

impl CBlastxAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = false;
        base.push(CProgramDescriptionArgs::new("blastx", "Translated Query-Protein Subject BLAST"));
        base.set_client_id("blastx");
        const kDefaultTask: &str = "blastx";
        base.m_Task = kDefaultTask.into();
        let mut tasks = BTreeSet::new();
        tasks.insert(kDefaultTask.to_string());
        tasks.insert("blastx-fast".to_string());
        base.push(CTaskCmdLineArgs::new(tasks, kDefaultTask));
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        db_args.set_database_masking_support(true);
        db_args.set_ipg_filtering_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(!kQueryIsProtein, false, false, false, false, false));
        base.push(CLargestIntronSizeArgs);
        base.push(CFilteringArgs::new(!kQueryIsProtein, true));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.push(CGappedArgs);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.push(CGeneticCodeArgs::new(ETarget::eQuery));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eSplitByDB)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CCompositionBasedStatsArgs::new(true, kDfltArgCompBasedStats, ""));
        base.push(CDebugArgs);
        Ok(CBlastxAppArgs(base, false))
    }

    /// `CBlastxNodeArgs`: the arguments for a part of the queries, in FASTA format, that are searched together. The output goes
    /// to the string stream of the caller.
    pub fn new_node(input: string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        r.0.m_NodeInput = Some(CNcbiIstream::from_string(input).into());
        r.1 = true;
        Ok(r)
    }
}

impl IBlastAppArgs for CBlastxAppArgs {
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
        get_query_batch_size(eBlastx, self.0.m_IsUngapped, self.0.is_remote(), true, self.get_task(), self.1)
    }
}
