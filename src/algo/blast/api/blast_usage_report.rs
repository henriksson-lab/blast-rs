//! algo/blast/api/blast_usage_report: what the programs tell about a search.
//!
//! The original sends this to NCBI when the program ends, unless `BLAST_USAGE_REPORT` (in the environment, or in section `[BLAST]` of
//! `.ncbirc`) is false. This port does the same if `BLAST_USAGE_REPORT` is true, but without it nothing is sent: `kDefaultEnabled`.
use super::version::version_info_print;
use crate::STR;
use crate::connect::ncbi_usage_report::*;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbireg::{CNcbiRegistry, get_default_search_path};
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use std::collections::BTreeMap;
use std::ffi::OsString;
use std::os::unix::ffi::OsStringExt;

const kNcbiAppName: &str = "standalone-blast";
/// Whether reports are sent if nothing says so. It is true in the original.
const kDefaultEnabled: bool = false;
const kNumRetries: u16 = 0;
const kTimeout: f64 = 10.0;
const kIdFile: &str = "/sys/class/dmi/id/sys_vendor";

macro_rules! USAGE_PARAMS {
    ($($name:ident $text:literal,)*) => {
        #[derive(Clone, Copy, PartialEq, Eq, Debug)]
        pub enum EUsageParams { $($name,)* }

        /// `x_EUsageParmsToString`
        fn x_eusage_parms_to_string(p: EUsageParams) -> &'static str {
            match p { $(EUsageParams::$name => $text,)* }
        }
    };
}

USAGE_PARAMS! {
    eApp "ncbi_app",
    eVersion "version",
    eProgram "program",
    eTask "task",
    eExitStatus "exit_status",
    eRunTime "run_time",
    eDBName "db_name",
    eDBLength "db_length",
    eDBNumSeqs "db_num_seqs",
    eDBDate "db_date",
    eBl2seq "bl2seq",
    eNumSubjects "num_subjects",
    eSubjectsLength "subjects_length",
    eNumQueries "num_queries",
    eTotalQueryLength "queries_length",
    eEvalueThreshold "evalue_threshold",
    eNumThreads "num_threads",
    eHitListSize "hitlist_size",
    eOutputFmt "output_fmt",
    eTaxIdList "taxidlist",
    eNegTaxIdList "negative_taxidlist",
    eGIList "gilist",
    eNegGIList "negative_gilist",
    eSeqIdList "seqidlist",
    eNegSeqIdList "negative_seqidlist",
    eIPGList "ipglist",
    eNegIPGList "negative_ipglist",
    eMaskAlgo "mask_algo",
    eCompBasedStats "comp_based_stats",
    eRange "range",
    eMTMode "mt_mode",
    eNumQueryBatches "num_query_batches",
    eNumErrStatus "num_error_status",
    ePSSMInput "pssm_input",
    eConverged "converged",
    eArchiveInput "archive",
    eRIDInput "rid",
    eDBInfo "db_info",
    eDBTaxInfo "db_tax_info",
    eDBEntry "db_entry",
    eDBDumpAll "db_entry_all",
    eDBType "db_type",
    eInputType "input_type",
    eParseSeqIDs "parse_seqids",
    eSeqType "seq_type",
    eDBTest "db_test",
    eDBAliasMode "db_alias_mode",
    eDocker "docker",
    eGCP "gcp",
    eAWS "aws",
    eELBJobId "elb_job_id",
    eELBBatchNum "elb_batch_num",
    eSRA "sra",
    eELBVersion "elb_version",
}
use EUsageParams::*;

/// A value of a parameter as text (`CUsageReportParameters::Add`)
pub trait TUsageValue {
    fn to_text(&self) -> string;
}
macro_rules! USAGE_VALUE {
    ($($t:ty: $s:ident => $e:expr;)*) => { $(impl TUsageValue for $t { fn to_text(&self) -> string { let $s = self; $e } })* };
}
USAGE_VALUE! {
    i32: s => s.to_string().into_bytes();
    i64: s => s.to_string().into_bytes();
    f64: s => format!("{s:.6}").into_bytes();
    bool: s => (*s as i32).to_string().into_bytes();
    string: s => s.clone();
    str: s => s.as_bytes().to_vec();
}

pub struct CBlastUsageReport {
    m_Base: CUsageReport,
    m_Params: BTreeMap<&'static str, string>,
}

fn s_getenv(name: &str) -> Option<string> {
    std::env::var_os(name).map(OsString::into_vec)
}

impl CBlastUsageReport {
    /// An error if `BLAST_USAGE_REPORT` isn't a boolean
    pub fn new() -> Result<Self, CException> {
        Self::new_of_package(&version_info_print())
    }

    /// With the version of the package that the program belongs to
    pub fn new_of_package(version: &[u8]) -> Result<Self, CException> {
        let mut r = CBlastUsageReport { m_Base: CUsageReport::new(version), m_Params: BTreeMap::new() };
        r.x_check_blast_usage_env()?;
        r.add_param(eApp, kNcbiAppName);
        if r.is_enabled() {
            CUsageReportAPI::set_retries(kNumRetries);
            CUsageReportAPI::set_timeout(kTimeout);
        }
        r.x_check_run_env();
        Ok(r)
    }

    pub fn is_enabled(&self) -> bool {
        self.m_Base.is_enabled()
    }

    fn x_set_enabled(&mut self, enable: bool) {
        self.m_Base.set_enabled(enable);
        CUsageReportAPI::set_enabled(enable);
    }

    /// The parameters so far
    pub fn get_params(&self) -> &BTreeMap<&'static str, string> {
        &self.m_Params
    }

    pub fn add_param<T: TUsageValue + ?Sized>(&mut self, p: EUsageParams, val: &T) {
        if self.is_enabled() {
            self.m_Params.insert(x_eusage_parms_to_string(p), val.to_text());
        }
    }

    fn x_check_run_env(&mut self) {
        if s_getenv("BLAST_DOCKER").is_some() {
            self.add_param(eDocker, &true);
        }
        if let Ok(data) = std::fs::read(kIdFile) {
            let line = data.split(|&c| c == b'\n').next().unwrap_or(b"").to_ascii_uppercase();
            let has = |name: &[u8]| line.windows(name.len()).any(|w| w == name);
            if has(b"GOOGLE") {
                self.add_param(eGCP, &true);
            } else if has(b"AMAZON") {
                self.add_param(eAWS, &true);
            }
        }
        if let Some(j_id) = s_getenv("BLAST_ELB_JOB_ID") {
            self.add_param(eELBJobId, &j_id);
        }
        if let Some(n) = s_getenv("BLAST_ELB_BATCH_NUM") {
            self.add_param(eELBBatchNum, &NStr::string_to_int(&n, 0, 10).unwrap_or(0));
        }
        if let Some(ev) = s_getenv("BLAST_ELB_VERSION") {
            self.add_param(eELBVersion, &ev);
        }
    }

    fn x_check_blast_usage_env(&mut self) -> Result<(), CException> {
        let mut enable = kDefaultEnabled;
        if let Some(blast_usage_env) = s_getenv("BLAST_USAGE_REPORT") {
            enable = NStr::string_to_bool(&blast_usage_env)?;
            if !enable {
                self.x_set_enabled(false);
                log_post(eDiag_Info, b"Phone home disabled");
                return Ok(());
            }
        }

        let argv0 = std::env::args_os().next().map(OsString::into_vec).unwrap_or_default();
        let (exe, real) = CNcbiApplicationAPI::find_program_executable_path(&argv0);
        let dir = |p: &string| p[..p.iter().rposition(|&c| c == b'/').map_or(0, |i| i + 1)].to_vec();
        let mut registry = CNcbiRegistry::default();
        registry.include_ncbirc_if_allowed(&get_default_search_path([dir(&exe), dir(&real)]));
        if registry.has_entry(b"BLAST", b"BLAST_USAGE_REPORT") {
            enable = NStr::string_to_bool(&registry.get(b"BLAST", b"BLAST_USAGE_REPORT"))?;
            if !enable {
                self.x_set_enabled(false);
                log_post(eDiag_Info, b"Phone home disabled by config setting");
                return Ok(());
            }
        }
        if !enable {
            self.x_set_enabled(false);
            return Ok(());
        }
        self.x_set_enabled(true);
        log_post(eDiag_Info, &STR!("Phone home enabled"));
        Ok(())
    }
}

impl Drop for CBlastUsageReport {
    fn drop(&mut self) {
        if self.is_enabled() {
            let mut params = CUsageReportParameters::default();
            for (name, value) in &self.m_Params {
                params.add(name.as_bytes(), value);
            }
            self.m_Base.send(&params);
            self.m_Base.wait(eSkipIfNoConnection);
            self.m_Base.finish();
        }
    }
}
