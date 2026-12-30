//! algo/blast/blastinput/kblastp_args: main argument class for KBLASTP application.
use super::blast_args::*;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_prot_options::CBlastProteinOptionsHandle;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use std::sync::Arc;

/// Handles command line arguments for kblastp binary
pub struct CKBlastpAppArgs(CBlastAppArgs, TArgs<CKBlastpArgs>);

impl CKBlastpAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        let kFilterByDefault = false;
        base.push(CProgramDescriptionArgs::new("kblastp", "Protein-Protein BLAST"));
        base.set_client_id("kblastp");
        let mut db_args = CBlastDatabaseArgs::new(false, false, false, false, true);
        db_args.set_database_masking_support(false);
        base.m_BlastDbArgs = Some(base.push(db_args));
        let m_KBlastpArgs = base.push(CKBlastpArgs::new());
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, false, false, false, false, false));
        base.push(CFilteringArgs::new(kQueryIsProtein, kFilterByDefault));
        base.push(CMatrixNameArg);
        base.push(CWordThresholdArg);
        base.push(CWindowSizeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(CMTArgs::new(kMinNumThreads, eNotSupported)));
        base.push(CCompositionBasedStatsArgs::new(true, kDfltArgCompBasedStats, ""));
        base.push(CDebugArgs);
        Ok(CKBlastpAppArgs(base, m_KBlastpArgs))
    }

    /// Get the Jaccard distance
    pub fn get_jaccard_distance(&self) -> f64 {
        self.1.borrow().get_jaccard_distance()
    }
    /// Get the minimum number of LSH matches
    pub fn get_min_hits(&self) -> i32 {
        self.1.borrow().get_min_hits()
    }
    /// Get the number of candidate sequences
    pub fn get_candidate_seqs(&self) -> i32 {
        self.1.borrow().get_candidate_seqs()
    }
}

impl IBlastAppArgs for CKBlastpAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CBlastProteinOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        Ok(10000)
    }
}
