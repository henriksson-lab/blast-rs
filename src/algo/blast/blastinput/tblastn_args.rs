//! algo/blast/blastinput/tblastn_args: main argument class for TBLASTN application.
use super::blast_args::{ETargetDatabase::*, *};
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::psiblast_options::CPSIBlastOptionsHandle;
use crate::algo::blast::core::blast_options::eCompressedAaLookupTable;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::CPssmWithParameters;
use std::collections::BTreeSet;
use std::sync::Arc;

/// Handles command line arguments for tblastn binary
pub struct CTblastnAppArgs(CBlastAppArgs, TArgs<CPsiBlastArgs>);

impl CTblastnAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        base.push(CProgramDescriptionArgs::new("tblastn", "Protein Query-Translated Subject BLAST"));
        base.set_client_id("tblastn");
        const kDefaultTask: &str = "tblastn";
        base.m_Task = kDefaultTask.into();
        let mut tasks = BTreeSet::new();
        tasks.insert(kDefaultTask.to_string());
        tasks.insert("tblastn-fast".to_string());
        base.push(CTaskCmdLineArgs::new(tasks, kDefaultTask));
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, false);
        db_args.set_database_masking_support(true);
        base.m_BlastDbArgs = Some(base.push(db_args));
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
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eSplitByDB)));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CCompositionBasedStatsArgs::new(true, kDfltArgCompBasedStats, ""));
        let m_PsiBlastArgs = base.push(CPsiBlastArgs::new(eNucleotideDb, false));
        base.push(CDebugArgs);
        Ok(CTblastnAppArgs(base, m_PsiBlastArgs))
    }

    /// `CTblastnNodeArgs`: the arguments for a part of the queries, in FASTA format, that are searched together. The output goes
    /// to the string stream of the caller.
    pub fn new_node(input: string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        r.0.m_NodeInput = Some(CNcbiIstream::from_string(input).into());
        Ok(r)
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

impl IBlastAppArgs for CTblastnAppArgs {
    fn as_tblastn(&mut self) -> Option<&mut CTblastnAppArgs> {
        Some(self)
    }
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        debug_assert!(args.is_set(kTask));
        let task = args.get(kTask)?.as_string()?;
        if args.is_set(kArgPSIInputChkPntFile) {
            let rv = CPSIBlastOptionsHandle::new(locality)?;
            rv.set_psi_tblastn_defaults()?;
            if task == b"blastx-fast" {
                rv.set_word_size(6)?;
                rv.set_options().set_lookup_table_type(eCompressedAaLookupTable)?;
                rv.set_word_threshold(21.0)?;
            }
            return Ok(options_base(Arc::new(rv)));
        }
        self.0.x_create_options_handle_with_task(locality, task)
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eTblastn, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}
