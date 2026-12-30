//! sra/readers/sra/vdbread: databases, tables, cursors, columns and values of the VDB library.
//!
//! Left out: what only WGS projects (`CVDBTableIndex`, values of 2 and 4 bits, resolving of accessions, times of files) and other
//! toolkit programs (cache, configuration, rows that are opened, reading in pieces) use, and debugging output (`[VDB] DEBUG`).
use super::sdk::*;
use super::sraread::CSraException;
use crate::corelib::ncbi_param::{get_param_bool, get_param_int};
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::request_ctx::{CDiagContext, CRequestContext};
use crate::corelib::string;
use crate::sra::error_codes::VDBReader;
use crate::{CHECK_VDB_TIMEOUT, SRA_EXCEPTION2, SRA_THROW2, STR};
use core::ffi::{c_char, c_int, c_void};
use std::cell::Cell;
use std::ffi::{CStr, CString};
use std::marker::PhantomData;
use std::ptr::{null, null_mut};
use std::sync::{Mutex, OnceLock};

type R<T> = Result<T, CException>;

pub type TVDBRowId = i64;
pub type TVDBRowCount = u64;
pub type TVDBRowIdRange = (TVDBRowId, TVDBRowCount);
pub type TVDBColumnIdx = u32;

fn c_str(s: &[u8]) -> CString {
    CString::new(s.split(|c| *c == 0).next().unwrap_or(b"")).unwrap_or_default()
}

pub struct CVPath;

impl CVPath {
    pub fn is_plain_accession(acc_or_path: &[u8]) -> bool {
        !acc_or_path.contains(&b'/')
    }
}

/// `CVDBMgr`
#[derive(Clone)]
pub struct CVDBMgr(CSraRef<VDBManager>);

static s_VDBVersion: OnceLock<string> = OnceLock::new();

/// `s_InitVDBVersion`
fn s_init_vdb_version() {
    s_VDBVersion.get_or_init(|| {
        let mut release_version = SraReleaseVersion::default();
        unsafe { SraReleaseVersionGet(&mut release_version) };
        let version = release_version.version;
        let mut s = format!("{}.{}.{}", version >> 24, (version >> 16) & 0xff, version & 0xffff);
        if release_version.revision != 0 || release_version.r#type != eSraReleaseVersionTypeFinal {
            let type_ = match release_version.r#type {
                eSraReleaseVersionTypeDev => "dev",
                eSraReleaseVersionTypeAlpha => "a",
                eSraReleaseVersionTypeBeta => "b",
                eSraReleaseVersionTypeRC => "RC",
                _ => "",
            };
            s += &format!("-{type_}{}", release_version.revision);
        }
        s.truncate(31);
        s.into_bytes()
    });
}

fn s_get_vdb_version() -> &'static [u8] {
    s_VDBVersion.get().map_or(b"", |s| s)
}

/// `VDBLogWriter`: the library's messages
unsafe extern "C" fn vdb_log_writer(_data: *mut c_void, buffer: *const c_char, size: usize, written: *mut usize) -> rc_t {
    let msg = if size == 0 { &[] } else { unsafe { std::slice::from_raw_parts(buffer.cast::<u8>(), size) } };
    let msg = msg.trim_ascii();
    // extract VDB log severity
    let sev = msg.split(|c| *c == b' ').find_map(|token| match token {
        b"err:" | b"int:" | b"sys:" => Some(Some(eDiag_Error)),
        b"info:" => Some(Some(eDiag_Info)),
        b"warn:" => Some(Some(eDiag_Warning)),
        // eDiag_Trace: those are for debugging only
        b"debug:" => Some(None),
        b"fatal:" => Some(Some(eDiag_Fatal)),
        _ => None,
    });
    if let Some(sev) = sev.unwrap_or(Some(eDiag_Error)) {
        err_post_x(VDBReader, 2, sev, &STR!("VDB ", s_get_vdb_version(), ": ", msg));
    }
    unsafe { *written = size };
    0
}

/// `s_InitProxyConfig`
fn s_init_proxy_config() -> R<Option<CSraRef<KConfig>>> {
    let Some(app) = CNcbiApplicationAPI::instance() else { return Ok(None) };
    let host = app.get_config().get(b"CONN", b"HTTP_PROXY_HOST");
    let port = get_param_int("CONN", "HTTP_PROXY_PORT", "", 0).unwrap_or(0);
    if host.is_empty() || port == 0 {
        return Ok(None);
    }
    let config = match CSraRef::init(|p| unsafe { KConfigMake(p, null()) }) {
        Ok(config) => config,
        Err(rc) => SRA_THROW2!(eInitFailed, "Cannot create KConfig singleton", rc),
    };
    let path = STR!(host, ":", port.to_string());
    let rc = unsafe { KConfigWriteString(config.get_pointer(), c"/http/proxy/path".as_ptr(), c_str(&path).as_ptr()) };
    if rc != 0 {
        SRA_THROW2!(eInitFailed, "Cannot set KConfig proxy path", rc);
    }
    let rc = unsafe { KConfigWriteBool(config.get_pointer(), c"/http/proxy/enabled".as_ptr(), true) };
    if rc != 0 {
        SRA_THROW2!(eInitFailed, "Cannot set KConfig proxy enabled", rc);
    }
    Ok(Some(config))
}

fn s_make_kns_manager() -> R<CSraRef<KNSManager>> {
    CSraRef::init(|p| unsafe { KNSManagerMake(p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot make KNSManager", rc))
}

/// `s_UpdateVDBRequestContext`. The ids don't change here while a program runs, so that it is done once for a thread.
fn s_update_vdb_request_context() -> R<()> {
    thread_local!(static s_LastRequestContext: Cell<bool> = const { Cell::new(false) });
    if s_LastRequestContext.replace(true) {
        return Ok(());
    }
    let kns_mgr = s_make_kns_manager()?;
    if CRequestContext::is_set_session_id() {
        unsafe { KNSManagerSetSessionID(kns_mgr.get_pointer(), c_str(&CRequestContext::get_session_id()).as_ptr()) };
    }
    let client_ip = CDiagContext::get_default_client_ip();
    if !client_ip.is_empty() {
        unsafe { KNSManagerSetClientIP(kns_mgr.get_pointer(), c_str(&client_ip).as_ptr()) };
    }
    unsafe { KNSManagerSetPageHitID(kns_mgr.get_pointer(), c_str(&CRequestContext::get_hit_id()).as_ptr()) };
    Ok(())
}

/// `s_InitAllKNS`
fn s_init_all_kns(kns_mgr: &CSraRef<KNSManager>) -> R<()> {
    let app = CNcbiApplicationAPI::instance();
    if app.is_some() && get_param_bool("VDB", "ALLOW_ALL_CERTS", "", false)? {
        let rc = unsafe { KNSManagerSetAllowAllCerts(kns_mgr.get_pointer(), true) };
        if rc != 0 {
            SRA_THROW2!(eInitFailed, "Cannot enable all HTTPS certificates in KNSManager", rc);
        }
    }
    // set user agent
    let version = crate::algo::blast::api::version::version_info_print();
    let app = app.map_or(string::new(), |app| STR!(app.get_program_display_name(), ": ", &version, "; "));
    let prefix = STR!(app, "Package: blast ", version, "; C++ ");
    unsafe { KNSManagerSetUserAgent(kns_mgr.get_pointer(), c"%s; VDB %s".as_ptr(), c_str(&prefix).as_ptr(), c_str(s_get_vdb_version()).as_ptr()) };
    Ok(())
}

impl CVDBMgr {
    /// `s_VDBInit`
    fn s_vdb_init() -> R<()> {
        static initialized: Mutex<bool> = Mutex::new(false);
        let mut guard = initialized.lock().unwrap_or_else(|e| e.into_inner());
        if !*guard {
            s_init_vdb_version();
            // redirect VDB log to C++ Toolkit
            if get_param_int("VDB", "DIAG_HANDLER", "", 1)? != 0 {
                unsafe {
                    KLogInit();
                    KLogLevelSet(klogInfo);
                    KLogHandlerSet(vdb_log_writer, null_mut());
                    KLogLibHandlerSet(vdb_log_writer, null_mut());
                }
            }
            let _config = s_init_proxy_config()?;
            s_init_all_kns(&s_make_kns_manager()?)?;
            *guard = true;
        }
        Ok(())
    }

    /// `CVFSManager`
    fn x_get_vfs_manager(mgr: &CSraRef<VDBManager>) -> R<CSraRef<VFSManager>> {
        let kdb_mgr = CSraRef::init(|p| unsafe { VDBManagerOpenKDBManagerRead(mgr.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot get KDBManager", rc))?;
        CSraRef::init(|p| unsafe { KDBManagerGetVFSManager(kdb_mgr.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot get VFSManager", rc))
    }

    /// `VResolverCacheEnable(CVResolver(CVFSManager(mgr)), vrAlwaysDisable)`: downloaded data is not kept in local files
    pub fn disable_cache(&self) -> R<()> {
        let vfs_mgr = Self::x_get_vfs_manager(&self.0)?;
        let resolver = CSraRef::init(|p| unsafe { VFSManagerGetResolver(vfs_mgr.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot get VResolver", rc))?;
        unsafe { VResolverCacheEnable(resolver.get_pointer(), vrAlwaysDisable) };
        Ok(())
    }

    pub fn new() -> R<Self> {
        Self::s_vdb_init()?;
        let mgr = CSraRef::init(|p| unsafe { VDBManagerMakeRead(p, null()) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot open VDBManager", rc))?;
        let vfs_mgr = Self::x_get_vfs_manager(&mgr)?;
        unsafe { VFSManagerLogNamesServiceErrors(vfs_mgr.get_pointer(), false) };
        let kns_mgr = CSraRef::init(|p| unsafe { VFSManagerGetKNSMgr(vfs_mgr.get_pointer(), p) }).map_err(|rc| SRA_EXCEPTION2!(eInitFailed, "Cannot get KNSManager", rc))?;
        s_init_all_kns(&kns_mgr)?;
        if get_param_bool("VDB", "DISABLE_PAGEMAP_THREAD", "", false)? {
            unsafe { VDBManagerDisablePagemapThread(mgr.get_pointer()) };
        }
        Ok(CVDBMgr(mgr))
    }
}

/// `CVDB`: a database
#[derive(Clone)]
pub struct CVDB {
    m_Ref: CSraRef<VDatabase>,
    m_Name: string,
}

impl CVDB {
    pub fn new(mgr: &CVDBMgr, acc_or_path: &[u8]) -> R<Self> {
        s_update_vdb_request_context()?;
        let db = CSraRef::init(|p| unsafe { VDBManagerOpenDBRead(mgr.0.get_pointer(), p, null(), c"%.*s".as_ptr(), acc_or_path.len() as c_int, acc_or_path.as_ptr()) });
        let rc = match db {
            Ok(m_Ref) => return Ok(CVDB { m_Ref, m_Name: acc_or_path.to_vec() }),
            Err(rc) => rc,
        };
        let msg = STR!("Cannot open VDB: ", acc_or_path);
        CHECK_VDB_TIMEOUT!(msg, rc);
        let (object, state) = (GetRCObject(rc), GetRCState(rc));
        if matches!(object, rcDirectory | rcPath | rcFile) && state == rcNotFound {
            // no SRA accession
            SRA_THROW2!(eNotFoundDb, msg, rc);
        } else if object == rcName && state == rcNotFound && GetRCContext(rc) == rcResolving {
            // invalid SRA database
            SRA_THROW2!(eNotFoundDb, msg, rc);
        } else if object == rcFile && state == rcUnauthorized {
            // invalid SRA database
            SRA_THROW2!(eProtectedDb, msg, rc);
        } else if object == rcDatabase && state == rcIncorrect {
            // invalid SRA database
            SRA_THROW2!(eDataError, msg, rc);
        }
        // other errors
        SRA_THROW2!(eOtherError, msg, rc)
    }

    /// `VDatabaseIsCSRA`
    pub fn is_csra(&self) -> bool {
        unsafe { VDatabaseIsCSRA(self.m_Ref.get_pointer()) }
    }

    pub fn get_full_name(&self) -> &string {
        &self.m_Name
    }
}

/// `CVDBTable`
#[derive(Clone)]
pub struct CVDBTable {
    m_Ref: CSraRef<VTable>,
    m_Name: string,
}

impl CVDBTable {
    /// A table of a database. An error if there is none, as for the other one.
    pub fn from_db(db: &CVDB, table_name: &str) -> R<Self> {
        s_update_vdb_request_context()?;
        let m_Name = STR!(db.get_full_name(), ".", table_name);
        let table = CSraRef::init(|p| unsafe { VDatabaseOpenTableRead(db.m_Ref.get_pointer(), p, c_str(table_name.as_bytes()).as_ptr()) });
        let rc = match table {
            Ok(m_Ref) => return Ok(CVDBTable { m_Ref, m_Name }),
            Err(rc) => rc,
        };
        let msg = STR!("Cannot open VDB: ", m_Name);
        CHECK_VDB_TIMEOUT!(msg, rc);
        if GetRCState(rc) == rcNotFound && matches!(GetRCObject(rc), rcParam | rcPath) {
            // missing table in the DB
            SRA_THROW2!(eNotFoundTable, msg, rc);
        }
        // other errors
        SRA_THROW2!(eOtherError, msg, rc)
    }

    /// The table is all that is there
    pub fn from_path(mgr: &CVDBMgr, acc_or_path: &[u8]) -> R<Self> {
        s_update_vdb_request_context()?;
        let table = CSraRef::init(|p| unsafe { VDBManagerOpenTableRead(mgr.0.get_pointer(), p, null(), c"%.*s".as_ptr(), acc_or_path.len() as c_int, acc_or_path.as_ptr()) });
        let rc = match table {
            Ok(m_Ref) => return Ok(CVDBTable { m_Ref, m_Name: acc_or_path.to_vec() }),
            Err(rc) => rc,
        };
        let msg = STR!("Cannot open VDB: ", acc_or_path);
        CHECK_VDB_TIMEOUT!(msg, rc);
        let (object, state) = (GetRCObject(rc), GetRCState(rc));
        if matches!(object, rcDirectory | rcPath) && state == rcNotFound {
            // no SRA accession
            SRA_THROW2!(eNotFoundTable, msg, rc);
        } else if object == rcDatabase && state == rcIncorrect {
            // invalid SRA database
            SRA_THROW2!(eDataError, msg, rc);
        }
        // other errors
        SRA_THROW2!(eOtherError, msg, rc)
    }

    pub fn get_full_name(&self) -> &string {
        &self.m_Name
    }
}

/// `CVDBCursor`. Only one thread uses it at a time.
pub struct CVDBCursor {
    m_Ref: CSraRef<VCursor>,
    m_Table: CVDBTable,
}

impl CVDBCursor {
    pub fn new(table: &CVDBTable) -> R<Self> {
        s_update_vdb_request_context()?;
        let name = table.get_full_name();
        let curs = match CSraRef::init(|p| unsafe { VTableCreateCursorRead(table.m_Ref.get_pointer(), p) }) {
            Ok(curs) => curs,
            Err(rc) => {
                let msg = STR!("Cannot create VDB cursor: ", name);
                CHECK_VDB_TIMEOUT!(msg, rc);
                SRA_THROW2!(eInitFailed, msg, rc)
            }
        };
        let rc = unsafe { VCursorPermitPostOpenAdd(curs.get_pointer()) };
        if rc != 0 {
            SRA_THROW2!(eInitFailed, STR!("Cannot allow VDB cursor post open column add: ", name), rc);
        }
        let rc = unsafe { VCursorOpen(curs.get_pointer()) };
        if rc != 0 {
            let msg = STR!("Cannot open VDB cursor: ", name);
            CHECK_VDB_TIMEOUT!(msg, rc);
            SRA_THROW2!(eInitFailed, msg, rc);
        }
        Ok(CVDBCursor { m_Ref: curs, m_Table: table.clone() })
    }

    pub fn get_table(&self) -> &CVDBTable {
        &self.m_Table
    }

    pub fn get_row_id_range(&self, column: TVDBColumnIdx) -> R<TVDBRowIdRange> {
        let mut ret = (0, 0);
        let rc = unsafe { VCursorIdRange(self.m_Ref.get_pointer(), column, &mut ret.0, &mut ret.1) };
        if rc != 0 {
            let msg = STR!("Cannot get VDB cursor row range: ", self.m_Table.get_full_name(), ": ", column.to_string());
            CHECK_VDB_TIMEOUT!(msg, rc);
            SRA_THROW2!(eInitFailed, msg, rc);
        }
        Ok(ret)
    }

    pub fn set_param(&self, name: &CStr, value: &[u8]) -> R<()> {
        s_update_vdb_request_context()?;
        let rc = unsafe { VCursorParamsSet(self.m_Ref.get_pointer(), name.as_ptr(), c"%.*s".as_ptr(), value.len() as c_int, value.as_ptr()) };
        if rc != 0 {
            SRA_THROW2!(eNotFound, STR!("Cannot set VDB cursor param: ", self.m_Table.get_full_name(), ": ", name.to_bytes()), rc);
        }
        Ok(())
    }
}

/// `CVDBObjectCache`: cursors that nothing uses at the moment. The original keeps them by the row they are at, but all are put
/// at row 0.
pub struct CVDBObjectCache<T>(Mutex<Vec<T>>);

const kCacheSize: usize = 7;

impl<T> CVDBObjectCache<T> {
    pub fn get(&self) -> Option<T> {
        self.0.lock().unwrap_or_else(|e| e.into_inner()).pop()
    }

    pub fn put(&self, obj: T) {
        let mut objects = self.0.lock().unwrap_or_else(|e| e.into_inner());
        if objects.len() < kCacheSize {
            objects.push(obj);
        }
    }
}

impl<T> Default for CVDBObjectCache<T> {
    fn default() -> Self {
        CVDBObjectCache(Mutex::new(vec![]))
    }
}

#[derive(Clone, Copy, PartialEq)]
pub enum EMissing {
    eMissing_Throw,
    eMissing_Allow,
}
pub use EMissing::*;

/// `CVDBColumnBits`: a column with values of type `T`
pub struct CVDBColumn<T> {
    m_Name: &'static str,
    m_Index: TVDBColumnIdx,
    _type: PhantomData<fn() -> T>,
}

const kInvalidIndex: TVDBColumnIdx = !0;

impl<T> CVDBColumn<T> {
    /// Without a name there is no such column.
    pub fn new(cursor: &CVDBCursor, name: Option<&'static str>, backup_name: Option<&'static str>, missing: EMissing) -> R<Self> {
        s_update_vdb_request_context()?;
        let element_bit_size = size_of::<T>() * 8;
        let mut r = CVDBColumn { m_Name: "", m_Index: kInvalidIndex, _type: PhantomData };
        // the calling code conditionally selected not to use this column
        let Some(name) = name else { return Ok(r) };
        r.m_Name = name;
        let add_column = |name: &str, index: &mut u32| unsafe { VCursorAddColumn(cursor.m_Ref.get_pointer(), index, c_str(name.as_bytes()).as_ptr()) };
        let msg = |name: &str| STR!("Cannot get VDB column: ", cursor.m_Table.get_full_name(), ".", name);
        let mut rc = add_column(name, &mut r.m_Index);
        if rc != 0 {
            CHECK_VDB_TIMEOUT!(msg(name), rc);
            if let Some(backup_name) = backup_name {
                rc = add_column(backup_name, &mut r.m_Index);
            }
            if rc == 0 {
                r.m_Name = backup_name.unwrap_or(name);
            } else {
                CHECK_VDB_TIMEOUT!(msg(name), rc);
                r.m_Index = kInvalidIndex;
                if missing == eMissing_Throw {
                    SRA_THROW2!(eNotFoundColumn, msg(name), rc);
                }
                return Ok(r);
            }
        }
        let mut type_ = VTypedesc::default();
        let rc = unsafe { VCursorDatatype(cursor.m_Ref.get_pointer(), r.m_Index, null_mut(), &mut type_) };
        let full_name = STR!(cursor.m_Table.get_full_name(), ".", r.m_Name);
        if rc != 0 {
            let msg = STR!("Cannot get VDB column type: ", full_name);
            CHECK_VDB_TIMEOUT!(msg, rc);
            SRA_THROW2!(eInvalidState, msg, rc);
        }
        let size = type_.intrinsic_bits.wrapping_mul(type_.intrinsic_dim) as usize;
        if size != element_bit_size {
            let msg = STR!(
                "Wrong VDB column size ", full_name, " expected ", element_bit_size.to_string(), " bits != ", type_.intrinsic_dim.to_string(), "*",
                type_.intrinsic_bits.to_string(), " bits"
            );
            err_post_x(VDBReader, 1, eDiag_Error, &msg);
            SRA_THROW2!(eInvalidState, STR!("Wrong VDB column size: ", full_name, ": ", size.to_string()), RC_COLUMN_INCORRECT);
        }
        Ok(r)
    }

    /// Whether there is such a column
    pub fn exists(&self) -> bool {
        self.m_Index != kInvalidIndex
    }

    pub fn get_row_id_range(&self, cursor: &CVDBCursor) -> R<TVDBRowIdRange> {
        cursor.get_row_id_range(self.m_Index)
    }

    /// The values of a row. The cursor must not be used for other rows of the column as long as they are used.
    pub fn read<'a>(&'a self, cursor: &'a CVDBCursor, row: TVDBRowId) -> R<CVDBValueFor<'a, T>> {
        s_update_vdb_request_context()?;
        let (mut bit_offset, mut bit_length, mut count) = (0, 0, 0);
        let mut data = null();
        let msg = |what: &str| STR!(what, cursor.m_Table.get_full_name(), ".", self.m_Name, "[", row.to_string(), "]");
        let rc = unsafe { VCursorCellDataDirect(cursor.m_Ref.get_pointer(), row, self.m_Index, &mut bit_length, &mut data, &mut bit_offset, &mut count) };
        if rc != 0 {
            CHECK_VDB_TIMEOUT!(msg("Cannot read VDB value: "), rc);
            SRA_THROW2!(eNotFoundValue, msg("Cannot read VDB value: "), rc);
        }
        if bit_offset != 0 {
            let msg = STR!(msg("Cannot read VDB value with non-zero bit offset: "), ": ", bit_offset.to_string());
            SRA_THROW2!(eInvalidState, msg, RC_COLUMN_OFFSET_UNSUPPORTED);
        }
        let data = if count == 0 { &[] } else { unsafe { std::slice::from_raw_parts(data.cast::<T>(), count as usize) } };
        Ok(CVDBValueFor { m_Data: data, m_Table: cursor.get_table(), m_ColumnName: self.m_Name, m_Row: row })
    }
}

/// `CVDBValueFor`: the values of a column in one row
pub struct CVDBValueFor<'a, T> {
    m_Data: &'a [T],
    m_Table: &'a CVDBTable,
    m_ColumnName: &'static str,
    m_Row: TVDBRowId,
}

impl<'a, T: Copy> CVDBValueFor<'a, T> {
    pub fn data(&self) -> &'a [T] {
        self.m_Data
    }

    pub fn size(&self) -> usize {
        self.m_Data.len()
    }

    fn x_get_full_name(&self) -> string {
        let row = if self.m_Row != 0 { format!("[{}]", self.m_Row) } else { String::new() };
        STR!(self.m_Table.get_full_name(), row, ".", self.m_ColumnName)
    }

    /// `operator[]`
    pub fn get(&self, index: usize) -> R<T> {
        match self.m_Data.get(index) {
            Some(value) => Ok(*value),
            None => SRA_THROW2!(eInvalidIndex, STR!("Invalid index for VDB value array: ", self.x_get_full_name(), "[", index.to_string(), "]"), RC_DATA_OFFSET_TOO_BIG),
        }
    }

    /// `operator*`: the only one
    pub fn value(&self) -> R<T> {
        match self.m_Data {
            [value] => Ok(*value),
            data => SRA_THROW2!(eDataError, STR!("VDB value array doen't have single value: ", self.x_get_full_name(), "[", data.len().to_string(), "]"), RC_DATA_SIZE_INCORRECT),
        }
    }
}

/// `DECLARE_VDB_COLUMN_AS`, `INIT_VDB_COLUMN` and the others like them: a cursor with its columns
///
/// `name: type` is a column that must be there; `? name` one that may be missing; `| other` is another name for it, and
/// `if condition` says when to look for it.
#[macro_export]
macro_rules! VDB_TABLE_CURSOR {
    ($(#[$m:meta])* $cls:ident($($arg:ident: $t:ty),*) { $($rest:tt)* }) => {
        $crate::VDB_TABLE_CURSOR!(@ [$(#[$m])* $cls($($arg: $t),*)] [] $($rest)*);
    };
    (@ $head:tt [$($done:tt)*] $name:ident: $type:ty, $($rest:tt)*) => {
        $crate::VDB_TABLE_CURSOR!(@ $head [$($done)* {$name $type; Some(stringify!($name)), None, eMissing_Throw}] $($rest)*);
    };
    (@ $head:tt [$($done:tt)*] ? $name:ident: $type:ty, $($rest:tt)*) => {
        $crate::VDB_TABLE_CURSOR!(@ $head [$($done)* {$name $type; Some(stringify!($name)), None, eMissing_Allow}] $($rest)*);
    };
    (@ $head:tt [$($done:tt)*] ? $name:ident | $backup:ident: $type:ty, $($rest:tt)*) => {
        $crate::VDB_TABLE_CURSOR!(@ $head [$($done)* {$name $type; Some(stringify!($name)), Some(stringify!($backup)), eMissing_Allow}] $($rest)*);
    };
    (@ $head:tt [$($done:tt)*] ? $name:ident: $type:ty = if $condition:expr, $($rest:tt)*) => {
        $crate::VDB_TABLE_CURSOR!(@ $head [$($done)* {$name $type; ($condition).then_some(stringify!($name)), None, eMissing_Allow}] $($rest)*);
    };
    (@ [$(#[$m:meta])* $cls:ident($($arg:ident: $t:ty),*)] [$({$name:ident $type:ty; $n:expr, $backup:expr, $missing:expr})*]) => {
        $(#[$m])*
        #[allow(dead_code)]
        pub struct $cls {
            pub m_Cursor: CVDBCursor,
            $(pub $name: CVDBColumn<$type>,)*
        }
        #[allow(dead_code)]
        impl $cls {
            pub fn new(table: &CVDBTable, $($arg: $t),*) -> Result<Self, $crate::corelib::ncbiexpt::CException> {
                let m_Cursor = CVDBCursor::new(table)?;
                $(let $name = CVDBColumn::new(&m_Cursor, $n, $backup, $missing)?;)*
                Ok($cls { m_Cursor, $($name),* })
            }
            $(pub fn $name(&self, row: TVDBRowId) -> Result<CVDBValueFor<'_, $type>, $crate::corelib::ncbiexpt::CException> {
                self.$name.read(&self.m_Cursor, row)
            })*
        }
    };
}
