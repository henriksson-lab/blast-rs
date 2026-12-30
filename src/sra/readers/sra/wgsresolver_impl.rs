//! sra/readers/sra/impl/wgsresolver_impl: the index files of WGS projects, and the names of projects in ids.
//!
//! Left out: `CWGSResolver_ID2`, which is not compiled in the original either, the counters of failed requests, which nothing
//! reads, closing an index, and debugging output.
use super::sraread::CSraException;
use super::vdbread::EMissing::*;
use super::vdbread::*;
use super::wgsresolver::{CWGSResolver, TWGSPrefixes, s_errors_enabled};
use crate::corelib::ncbi_param::{g_get_config_string, get_param_bool};
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::ncbitime::CTime;
use crate::corelib::string;
use crate::objects::*;
use crate::sra::error_codes::WGSResolver;
use crate::{STR, VDB_TABLE_CURSOR};
use std::sync::{Arc, OnceLock, RwLock, RwLockReadGuard};

type R<T> = Result<T, CException>;

/// `NCBI_TRACES04_PATH`
const NCBI_TRACES04_PATH: &str = if cfg!(all(target_os = "linux", target_pointer_width = "64")) || !cfg!(any(target_os = "linux", target_os = "macos", windows, target_os = "freebsd")) {
    "/netmnt/traces04"
} else if cfg!(windows) {
    "//traces04"
} else if cfg!(target_os = "linux") {
    "/netmnt/traces04"
} else {
    "/net/traces04"
};

fn s_use_wgs_range_index() -> R<bool> {
    static value: OnceLock<bool> = OnceLock::new();
    if let Some(x) = value.get() {
        return Ok(*x);
    }
    let x = get_param_bool("WGS", "RESOLVER_WGS_RANGE_INDEX", "", true)?;
    Ok(*value.get_or_init(|| x))
}

VDB_TABLE_CURSOR! {
    SGiIdxTableCursor() {
        WGS_PREFIX: u8,
    }
}

VDB_TABLE_CURSOR! {
    SAccIdxTableCursor() {
        ? ACCESSION_RANGE: u16,
        WGS_PREFIX: u8,
    }
}

/// `EIndexType`
#[derive(Clone, Copy, PartialEq)]
enum EIndexType {
    eMainIndex,
    eSecondIndex,
    eThirdIndex,
}
use EIndexType::*;

/// The names of the parameters with the path and the accession, and the default of the accession
fn s_get_index_params(index_type: EIndexType) -> R<Option<(&'static str, &'static str, &'static str, [&'static str; 2])>> {
    Ok(Some(if s_use_wgs_range_index()? {
        match index_type {
            eMainIndex => ("WGS_RANGE_INDEX", "WGS_RANGE_INDEX_ACC", "ZZZZ79", ["/wgs03/WGS/ZZ/ZZ/ZZZZ79", "/wgs03/WGS/WGS_RANGE_INDEX_1"]),
            eSecondIndex => ("WGS_RANGE_INDEX2", "WGS_RANGE_INDEX2_ACC", "ZZZZ78", ["/wgs03/WGS/ZZ/ZZ/ZZZZ78", "/wgs03/WGS/WGS_RANGE_INDEX_2"]),
            eThirdIndex => return Ok(None),
        }
    } else {
        match index_type {
            eMainIndex => ("WGS_INDEX", "WGS_INDEX_ACC", "ZZZZ99", ["/wgs03/WGS/ZZ/ZZ/ZZZZ99", "/wgs03/WGS/WGS_INDEX"]),
            eSecondIndex => ("WGS_INDEX2", "WGS_INDEX2_ACC", "ZZZZ98", ["/wgs03/WGS/ZZ/ZZ/ZZZZ98", "/wgs03/WGS/WGS_INDEX_V2"]),
            eThirdIndex => ("WGS_INDEX3", "WGS_INDEX3_ACC", "ZZZZ97", ["/wgs03/WGS/ZZ/ZZ/ZZZZ97", "/wgs03/WGS/WGS_INDEX_V3"]),
        }
    }))
}

fn s_get_default_wgs_index_path(index_type: EIndexType) -> R<string> {
    Ok(s_get_index_params(index_type)?.map_or_else(string::new, |x| g_get_config_string("WGS", x.0, "", "")))
}

fn s_get_default_wgs_index_acc(index_type: EIndexType) -> R<string> {
    Ok(s_get_index_params(index_type)?.map_or_else(string::new, |x| g_get_config_string("WGS", x.1, "", x.2)))
}

fn s_get_direct_wgs_index_path(index_type: EIndexType) -> R<string> {
    if get_param_bool("WGS", "RESOLVER_DIRECT_WGS_INDEX", "", true)?
        && let Some((_, _, _, paths)) = s_get_index_params(index_type)?
        && let Some(path) = paths.iter().map(|x| STR!(NCBI_TRACES04_PATH, x)).find(|x| CDirEntry::exists(x))
    {
        return Ok(path);
    }
    Ok(string::new())
}

/// `CWGSResolver_VDB::SImpl`
struct SImpl {
    m_WGSIndexPath: string,
    m_WGSIndexResolvedPath: string,
    m_Timestamp: CTime,
    m_GiIdxTable: CVDBTable,
    m_AccIdxTable: CVDBTable,
    m_AccIndex: CVDBTableIndex,
    m_AccIndexIsPrefix: bool,
    m_GiIdxCursorCache: CVDBObjectCache<SGiIdxTableCursor>,
    m_AccIdxCursorCache: CVDBObjectCache<SAccIdxTableCursor>,
}

fn s_post_no_timestamp(path: &[u8], exc: &CException) {
    if s_errors_enabled() {
        err_post_x(WGSResolver, 36, eDiag_Error, &STR!("CWGSResolver_VDB: cannot get URL timestamp of ", path, ": ", exc.what()));
    }
}

impl SImpl {
    /// None if there is no such file
    fn new(mgr: &CVDBMgr, acc_or_path: &string) -> R<Option<Self>> {
        // open VDB file
        let path = mgr.find_dereferenced_acc_path(acc_or_path)?;
        let db = match CVDB::new(mgr, &path) {
            Err(exc) if exc.is("CSraException", CSraException::eNotFoundDb) => return Ok(None),
            db => db?,
        };
        // save resolved path and timestamp
        let m_Timestamp = mgr.get_timestamp(&path).unwrap_or_else(|exc| {
            s_post_no_timestamp(&path, &exc);
            CTime::default()
        });
        // open tables and index
        let m_GiIdxTable = CVDBTable::from_db(&db, "GI_IDX")?;
        let m_AccIdxTable = CVDBTable::from_db(&db, "ACC_IDX")?;
        let prefix_index = CVDBTableIndex::if_exists(&m_AccIdxTable, "accession_prefix")?;
        let m_AccIndexIsPrefix = prefix_index.is_some();
        let m_AccIndex = match prefix_index {
            Some(index) => index,
            None => CVDBTableIndex::new(&m_AccIdxTable, "accession")?,
        };
        Ok(Some(SImpl {
            m_WGSIndexPath: acc_or_path.clone(),
            m_WGSIndexResolvedPath: path,
            m_Timestamp,
            m_GiIdxTable,
            m_AccIdxTable,
            m_AccIndex,
            m_AccIndexIsPrefix,
            m_GiIdxCursorCache: Default::default(),
            m_AccIdxCursorCache: Default::default(),
        }))
    }
}

/// `CWGSResolver_VDB`
pub struct CWGSResolver_VDB {
    m_Mgr: CVDBMgr,
    m_Impl: RwLock<Option<SImpl>>,
    m_NextResolver: Option<Arc<CWGSResolver_VDB>>,
}

/// `s_SplitAccIndex`: the last 4 digits
fn s_split_acc_index(uacc: &mut string) -> Option<u16> {
    let prefix_len = uacc.len().checked_sub(4).filter(|x| *x != 0)?;
    let v = uacc[prefix_len..].iter().try_fold(0, |v, c| c.is_ascii_digit().then(|| v * 10 + (c - b'0') as u16))?;
    uacc.truncate(prefix_len);
    Some(v)
}

impl CWGSResolver_VDB {
    fn new(mgr: &CVDBMgr, index_type: EIndexType, m_NextResolver: Option<Arc<Self>>) -> R<Self> {
        let r = CWGSResolver_VDB { m_Mgr: CVDBMgr::new()?, m_Impl: RwLock::new(None), m_NextResolver };
        // open VDB file
        let mut path = s_get_default_wgs_index_path(index_type)?;
        if path.is_empty() {
            // no path in configuration: first try default accession
            r.x_open(mgr, &s_get_default_wgs_index_acc(index_type)?)?;
            if r.is_valid() {
                return Ok(r);
            }
            // then try direct file access
            path = s_get_direct_wgs_index_path(index_type)?;
            if path.is_empty() {
                return Ok(r);
            }
        }
        if path.iter().any(|c| matches!(c, b'\\' | b'/')) && !CDirEntry::exists(&path) {
            if s_errors_enabled() {
                err_post_x(WGSResolver, 9, eDiag_Error, &STR!("CWGSResolver_VDB: cannot find index file: ", path));
            }
            return Ok(r);
        }
        r.x_open(mgr, &path)?;
        Ok(r)
    }

    /// `CreateResolver`
    pub fn create_resolver(mgr: &CVDBMgr) -> R<Option<Arc<Self>>> {
        let mut ret = Arc::new(Self::new(mgr, eMainIndex, None)?);
        if !ret.is_valid() {
            return Ok(None);
        }
        let ret2 = Self::new(mgr, eSecondIndex, Some(ret.clone()))?;
        if ret2.is_valid() {
            ret = Arc::new(ret2);
        }
        if !ret.x_impl().as_ref().is_some_and(|x| x.m_AccIndexIsPrefix) {
            // only accession index has third index file
            let ret3 = Self::new(mgr, eThirdIndex, Some(ret.clone()))?;
            if ret3.is_valid() {
                ret = Arc::new(ret3);
            }
        }
        Ok(Some(ret))
    }

    fn x_impl(&self) -> RwLockReadGuard<'_, Option<SImpl>> {
        self.m_Impl.read().unwrap_or_else(|e| e.into_inner())
    }

    fn is_valid(&self) -> bool {
        self.x_impl().is_some()
    }

    /// `Open`
    fn x_open(&self, mgr: &CVDBMgr, acc_or_path: &string) -> R<()> {
        let mut guard = self.m_Impl.write().unwrap_or_else(|e| e.into_inner());
        let new_impl = SImpl::new(mgr, acc_or_path)?;
        if new_impl.is_some() {
            *guard = new_impl;
        } else if let Some(old) = &*guard
            && s_errors_enabled()
        {
            let msg = STR!("CWGSResolver_VDB(", acc_or_path, "): index disappeared from ", old.m_WGSIndexResolvedPath);
            err_post_x(WGSResolver, 33, eDiag_Error, &msg);
        }
        Ok(())
    }

    fn x_update(&self) -> R<bool> {
        let (index_path, resolved_path, old_timestamp) = match &*self.x_impl() {
            Some(x) => (x.m_WGSIndexPath.clone(), x.m_WGSIndexResolvedPath.clone(), x.m_Timestamp.clone()),
            None => return Ok(false),
        };
        let path = self.m_Mgr.find_dereferenced_acc_path(&index_path)?;
        if path == resolved_path {
            // if path is the same check timestamp
            match self.m_Mgr.get_timestamp(&path) {
                Ok(timestamp) if timestamp == old_timestamp => return Ok(false),
                Ok(_) => {}
                Err(exc) => s_post_no_timestamp(&path, &exc),
            }
        }
        // `Reopen`
        self.x_open(&self.m_Mgr, &index_path)?;
        Ok(true)
    }

    fn x_get_gi_prefixes(&self, gi: TGi) -> R<TWGSPrefixes> {
        let guard = self.x_impl();
        let Some(m_Impl) = &*guard else { return Ok(vec![]) };
        let cur = match m_Impl.m_GiIdxCursorCache.get_near(gi) {
            Some(cur) => cur,
            None => SGiIdxTableCursor::new(&m_Impl.m_GiIdxTable)?,
        };
        let value = cur.WGS_PREFIX.read_if_exists(&cur.m_Cursor, gi)?;
        let ret = if value.empty() { vec![] } else { vec![value.data().to_vec()] };
        m_Impl.m_GiIdxCursorCache.put(cur);
        Ok(ret)
    }

    fn x_get_acc_prefixes(&self, acc: &string) -> R<TWGSPrefixes> {
        let guard = self.x_impl();
        let Some(m_Impl) = &*guard else { return Ok(vec![]) };
        let mut uacc = acc.clone();
        let mut key_num = 0;
        if m_Impl.m_AccIndexIsPrefix {
            match s_split_acc_index(&mut uacc) {
                Some(v) => key_num = v,
                None => return Ok(vec![]),
            }
        }
        uacc.make_ascii_uppercase();
        let mut ret = vec![];
        let range = m_Impl.m_AccIndex.find(&uacc)?;
        if range.1 != 0 {
            let cur = match m_Impl.m_AccIdxCursorCache.get() {
                Some(cur) => cur,
                None => SAccIdxTableCursor::new(&m_Impl.m_AccIdxTable)?,
            };
            for row_id in range.0..range.0 + range.1 as TVDBRowId {
                if m_Impl.m_AccIndexIsPrefix {
                    let v = cur.ACCESSION_RANGE(row_id)?;
                    if v.get(0)? > key_num {
                        break;
                    }
                    if v.get(1)? < key_num {
                        continue;
                    }
                }
                ret.push(cur.WGS_PREFIX(row_id)?.data().to_vec());
            }
            m_Impl.m_AccIdxCursorCache.put(cur);
        }
        Ok(ret)
    }
}

impl CWGSResolver for CWGSResolver_VDB {
    fn get_prefixes_gi(&self, gi: TGi) -> R<TWGSPrefixes> {
        match (self.x_get_gi_prefixes(gi)?, &self.m_NextResolver) {
            (ret, Some(next)) if ret.is_empty() => next.get_prefixes_gi(gi),
            (ret, _) => Ok(ret),
        }
    }

    fn get_prefixes_acc(&self, acc: &string) -> R<TWGSPrefixes> {
        match (self.x_get_acc_prefixes(acc)?, &self.m_NextResolver) {
            (ret, Some(next)) if ret.is_empty() => next.get_prefixes_acc(acc),
            (ret, _) => Ok(ret),
        }
    }

    fn update(&self) -> R<bool> {
        let ret = self.x_update()?;
        Ok(match &self.m_NextResolver {
            Some(next) => next.update()? || ret,
            None => ret,
        })
    }
}

/// "WGS:" or "TSA:"
const kTypePrefixLen: usize = 4;
const kNumLettersV1: usize = 4;
const kNumLettersV2: usize = 6;
const kVersionDigits: usize = 2;
const kPrefixLenV1: usize = kNumLettersV1 + kVersionDigits;
const kPrefixLenV2: usize = kNumLettersV2 + kVersionDigits;
const kMinRowDigitsV1: usize = 6;
const kMaxRowDigitsV1: usize = 8;
const kMinRowDigitsV2: usize = 7;
const kMaxRowDigitsV2: usize = 9;

/// `CWGSResolver_Ids`: a resolver that asks something else for the other ids of a sequence
pub trait CWGSResolver_Ids {
    /// `GetPrefixes(seq_id)`
    fn get_prefixes_id(&self, seq_id: &CSeq_id) -> R<TWGSPrefixes>;
}

impl<T: CWGSResolver_Ids + Send + Sync> CWGSResolver for T {
    fn get_prefixes_gi(&self, gi: TGi) -> R<TWGSPrefixes> {
        self.get_prefixes_id(&CSeq_id::e_Gi(gi))
    }

    fn get_prefixes_acc(&self, acc: &string) -> R<TWGSPrefixes> {
        self.get_prefixes_id(&CSeq_id::from_string(acc, CSeq_id::fParse_AnyRaw)?)
    }
}

/// `ParseWGSPrefix(dbtag)`: empty if it is not of a project, as in the next ones
fn s_parse_wgs_prefix_general(dbtag: &CDbtag) -> string {
    const kSizes: [usize; 4] = [
        kTypePrefixLen + kNumLettersV1, // WGS:AAAA
        kTypePrefixLen + kPrefixLenV1,  // WGS:AAAA01
        kTypePrefixLen + kNumLettersV2, // WGS:AAAAAA
        kTypePrefixLen + kPrefixLenV2,  // WGS:AAAAAA01
    ];
    let db = &dbtag.db;
    if !kSizes.contains(&db.len()) || !(db[..kTypePrefixLen].eq_ignore_ascii_case(b"WGS:") || db[..kTypePrefixLen].eq_ignore_ascii_case(b"TSA:")) {
        return string::new();
    }
    let mut prefix = db[kTypePrefixLen..].to_vec();
    let num_letters = prefix.iter().take(kNumLettersV2).take_while(|c| c.is_ascii_alphabetic()).count();
    if num_letters != kNumLettersV1 && num_letters != kNumLettersV2 {
        return string::new();
    }
    if prefix.len() == num_letters {
        prefix.extend_from_slice(b"01");
    } else if prefix.len() >= num_letters + kVersionDigits {
        prefix.truncate(num_letters + kVersionDigits);
    } else {
        return string::new();
    }
    if !prefix[..num_letters].iter().all(u8::is_ascii_uppercase) || !prefix[num_letters..].iter().all(u8::is_ascii_digit) {
        return string::new();
    }
    prefix
}

/// `ParseWGSAcc`
fn s_parse_wgs_acc(acc: &string, protein: bool) -> string {
    // one for type letter
    if acc.len() < kPrefixLenV1 + kMinRowDigitsV1 || acc.len() > kPrefixLenV2 + kMaxRowDigitsV2 + 1 {
        return string::new();
    }
    let num_letters = acc.iter().take(kNumLettersV2).take_while(|c| c.is_ascii_alphabetic()).count();
    if num_letters != kNumLettersV1 && num_letters != kNumLettersV2 {
        return string::new();
    }
    let prefix_len = num_letters + kVersionDigits;
    if !acc[num_letters..prefix_len].iter().all(u8::is_ascii_digit) {
        return string::new();
    }
    // optional type letter
    let row_pos = match (acc[prefix_len], protein) {
        (b'S', false) | (b'P', true) => prefix_len + 1,
        (b'S', true) | (b'P', false) | (_, true) => return string::new(),
        _ => prefix_len,
    };
    let row_digits = acc.len() - row_pos;
    let limits = if num_letters == kNumLettersV1 { kMinRowDigitsV1..=kMaxRowDigitsV1 } else { kMinRowDigitsV2..=kMaxRowDigitsV2 };
    if !limits.contains(&row_digits) || !acc[row_pos..].iter().all(u8::is_ascii_digit) {
        return string::new();
    }
    acc[..prefix_len].to_vec()
}

/// `ParseWGSPrefix(id)`
pub fn parse_wgs_prefix(id: &CSeq_id) -> string {
    if let CSeq_id::e_General(dbtag) = id {
        return s_parse_wgs_prefix_general(dbtag);
    }
    let Some(text_id) = id.get_textseq_id() else { return string::new() };
    if let Some(name) = &text_id.name {
        let wgs_acc = s_parse_wgs_acc(name, true);
        if !wgs_acc.is_empty() {
            return wgs_acc;
        }
    }
    if let Some(acc) = &text_id.accession {
        let type_ = CSeq_id::identify_accession(acc, CSeq_id::fParse_RawText);
        if type_ & CSeq_id::fAcc_prot == 0 && [CSeq_id::eAcc_wgs, CSeq_id::eAcc_wgs_intermed, CSeq_id::eAcc_tsa].contains(&(type_ & CSeq_id::eAcc_division_mask)) {
            return s_parse_wgs_acc(acc, false);
        }
    }
    string::new()
}
