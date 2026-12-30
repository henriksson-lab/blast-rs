//! algo/blast/blastinput/rpsblast_args: main argument class for RPS-BLAST application.
use super::blast_args::*;
use super::blast_input_aux::get_query_batch_size;
use super::cmdline_flags::*;
use crate::algo::blast::api::blast_options::EAPILocality;
use crate::algo::blast::api::blast_options_handle::{CBlastOptionsHandle, options_base};
use crate::algo::blast::api::blast_rps_options::CBlastRPSOptionsHandle;
use crate::algo::blast::api::blast_types::*;
use ncbi_toolkit::corelib::ncbiargs::CArgs;
use ncbi_toolkit::corelib::ncbiargs::{CArgDescriptions, EType::eInteger};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use std::sync::Arc;
use super::blast_input_aux::{CArgAllowValuesBetween, CArgAllowValuesGreaterThanOrEqual};

/// Handles command line arguments for rpsblast binary
pub struct CRPSBlastAppArgs(CBlastAppArgs);

impl CRPSBlastAppArgs {
    pub fn new() -> Result<Self, CException> {
        let mut base = CBlastAppArgs::new();
        let kQueryIsProtein = true;
        let kIsRpsBlast = true;
        let kIsCBS2and3Supported = false;
        let kFilterByDefault = false;
        base.push(CProgramDescriptionArgs::new("rpsblast", "Reverse Position Specific BLAST"));
        base.set_client_id("rpsblast");
        const kDefaultTask: &str = "rpsblast";
        base.m_Task = kDefaultTask.into();
        let db_args = CBlastDatabaseArgs::new(false, kIsRpsBlast, false, false, false);
        base.m_BlastDbArgs = Some(base.push(db_args));
        base.m_StdCmdLineArgs = Some(base.push(CStdCmdLineArgs::default()));
        base.push(CGenericSearchArgs::new(kQueryIsProtein, kIsRpsBlast, false, false, false, false));
        base.push(CFilteringArgs::new(kQueryIsProtein, kFilterByDefault));
        base.push(CWindowSizeArg);
        base.m_QueryOptsArgs = Some(base.push(CQueryOptionsArgs::new(kQueryIsProtein)));
        base.m_FormattingArgs = Some(base.push(CFormattingArgs::new(false, eDefaultFlag)));
        base.m_MTArgs = Some(base.push(c_rps_blast_mt_args()));
        base.m_RemoteArgs = Some(base.push(CRemoteArgs::default()));
        base.push(CDebugArgs);
        let cbs_opt_zero_descr = "Simplified Composition-based statistics as in Bioinformatics 15:1000-1011, 1999";
        base.push(CCompositionBasedStatsArgs::new(kIsCBS2and3Supported, kDfltArgCompBasedStatsRPS, cbs_opt_zero_descr));
        Ok(CRPSBlastAppArgs(base))
    }

    /// `CRPSBlastNodeArgs`: the arguments for a part of the queries, in FASTA format, that are searched together. The output goes
    /// to the string stream of the caller.
    pub fn new_node(input: string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        r.0.m_NodeInput = Some(CNcbiIstream::from_string(input).into());
        Ok(r)
    }
}

impl IBlastAppArgs for CRPSBlastAppArgs {
    fn base(&self) -> &CBlastAppArgs {
        &self.0
    }
    fn base_mut(&mut self) -> &mut CBlastAppArgs {
        &mut self.0
    }

    fn x_create_options_handle(&mut self, locality: EAPILocality, _args: &CArgs) -> Result<Arc<CBlastOptionsHandle>, CException> {
        Ok(options_base(Arc::new(CBlastRPSOptionsHandle::new(locality)?)))
    }

    fn get_query_batch_size(&self) -> Result<i32, CException> {
        get_query_batch_size(eRPSBlast, self.0.m_IsUngapped, self.0.is_remote(), true, b"", false)
    }
}

/// `CRPSBlastMTArgs`: argument class to collect multi-threaded arguments for RPS-BLAST and RPSTBLASTN
pub(super) fn c_rps_blast_mt_args() -> CMTArgs {
    CMTArgs { m_SetArgumentDescriptions: s_set_rps_mt_argument_descriptions, ..CMTArgs::default() }
}

fn s_set_rps_mt_argument_descriptions(_: &CMTArgs, arg_desc: &mut CArgDescriptions) -> Result<(), CException> {
    arg_desc.set_current_group("Miscellaneous options");
    const kDfltRpsThreadingMode: i32 = 1;
    arg_desc.add_default_key(
        kArgNumThreads,
        "int_value",
        "Number of threads to use in RPS BLAST search:\n 0 (auto = num of databases)\n 1 (disable)\n max number of threads = num of databases",
        eInteger,
        kDfltRpsThreadingMode.to_string(),
    )?;
    arg_desc.set_constraint(kArgNumThreads, CArgAllowValuesGreaterThanOrEqual::new(0))?;

    arg_desc.add_default_key(
        kArgMTMode,
        "int_value",
        "Multi-thread mode to use in RPS BLAST search:\n 0 (auto) split by database vols\n 1 split by queries",
        eInteger,
        "0",
    )?;
    arg_desc.set_constraint(kArgMTMode, CArgAllowValuesBetween::new(0, 1, true))?;
    arg_desc.set_current_group("");
    Ok(())
}
