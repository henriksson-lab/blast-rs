//! algo/blast/vdb/blastn_vdb_args: main argument class for BLASTN_VDB application. Its class for the database is `CBlastDatabaseArgs::new_v_database`.
use crate::algo::blast::api::blast_aux::program_name_to_enum;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle, ETaskSets};
use crate::algo::blast::blastinput::blast_args::*;
use crate::algo::blast::blastinput::blast_input_aux::get_query_batch_size;
use crate::algo::blast::blastinput::cmdline_flags::*;
use crate::algo::blast::core::blast_program::eBlastTypeBlastn;
use ncbi_toolkit::corelib::ncbiargs::EType::*;
use ncbi_toolkit::corelib::ncbiargs::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;

pub const kArgSRASearchMode: &str = "sra_mode";
pub const kArgIncludeFilteredReads: &str = "include_filtered_reads";

/// Argument class for which sequences of the runs to search
pub struct CSRASearchModeArgs;

impl IBlastCmdLineArgs for CSRASearchModeArgs {
    fn set_argument_descriptions(&self, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
        arg_desc.set_current_group("General search options");
        let kSRASearchMode = "SRA Search Mode:\n0 = unaligned reads only\n1 = aligned reference seqs only\n2 = both unaligned reads and aligned reference seqs n";
        arg_desc.add_default_key(kArgSRASearchMode, "SRA_search_mode", kSRASearchMode, eInteger, "0")?;
        arg_desc.add_flag(kArgIncludeFilteredReads, "Include filtered reads\n", true)
    }
}

/// Handles command line arguments for the blastn_vdb binary
pub struct CBlastnVdbAppArgs(CBlastAppArgs);

impl CBlastnVdbAppArgs {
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
        base.m_BlastDbArgs = Some(base.push(CBlastDatabaseArgs::new_v_database()));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::from_program(eBlastTypeBlastn)?);
        base.push(CNuclArgs);
        base.push(CDiscontiguousMegablastArgs);
        base.push(CFilteringArgs::new(kQueryIsProtein, true));
        base.push(CGappedArgs);
        base.push(CHspFilteringArgs);
        base.push(CWindowSizeArg);
        base.push(COffDiagonalRangeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eIsVDB_SAM)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        base.push(CSRASearchModeArgs);
        // these aren't in the command line
        base.m_RemoteArgs = Some(std::rc::Rc::new(std::cell::RefCell::new(CRemoteArgs::default())));
        base.push(CDebugArgs);
        Ok(CBlastnVdbAppArgs(base))
    }
}

impl IBlastAppArgs for CBlastnVdbAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        let task = args.get(kTask)?.as_string()?;
        self.0.x_create_options_handle_with_task(locality, task)
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(program_name_to_enum(self.get_task())?, self.0.m_IsUngapped, self.0.is_remote(), false, b"", false)
    }
}
