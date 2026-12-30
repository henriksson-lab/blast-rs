//! sra/readers/sra/wgsresolver: finds the WGS projects that have a GI or a protein accession.
//!
//! Left out: `SetWGSPrefix` and `SetNonWGS`, which do nothing in all resolvers that BLAST has, and the levels of
//! `DEBUG_RESOLVE` above errors, which are debugging output.
use super::vdbread::CVDBMgr;
use super::wgsresolver_impl::CWGSResolver_VDB;
use crate::corelib::ncbi_param::get_param_int;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::TGi;
use std::sync::{Arc, OnceLock};

type R<T> = Result<T, CException>;

pub type TWGSPrefixes = Vec<string>;

/// `CWGSResolver::s_DebugEnabled(eDebug_error)`: whether errors are told
pub(super) fn s_errors_enabled() -> bool {
    static s_Value: OnceLock<bool> = OnceLock::new();
    const eDebug_error: i32 = 1;
    *s_Value.get_or_init(|| get_param_int("WGS", "DEBUG_RESOLVE", "WGS_DEBUG_RESOLVE", eDebug_error).unwrap_or(eDebug_error) >= eDebug_error)
}

/// `CWGSResolver`
pub trait CWGSResolver: Send + Sync {
    /// `GetPrefixes(gi)`
    fn get_prefixes_gi(&self, gi: TGi) -> R<TWGSPrefixes>;
    /// `GetPrefixes(acc)`
    fn get_prefixes_acc(&self, acc: &string) -> R<TWGSPrefixes>;
    /// force update of indexes from files, return true if anything was updated
    fn update(&self) -> R<bool> {
        Ok(false)
    }
}

/// `CWGSResolver::CreateResolver`
pub fn create_resolver(mgr: &CVDBMgr) -> R<Option<Arc<dyn CWGSResolver>>> {
    Ok(CWGSResolver_VDB::create_resolver(mgr)?.map(|x| x as Arc<dyn CWGSResolver>))
}
