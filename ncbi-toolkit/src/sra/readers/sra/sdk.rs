//! sra/readers/sra/sdk: references to objects of the VDB library, and the functions of the library that are used
//!
//! The declarations are those of the headers in `interfaces/` of <https://github.com/ncbi/ncbi-vdb>.
use core::ffi::{c_char, c_int, c_void};
use std::sync::Arc;

pub type rc_t = u32;

/// `GetRCTarget`
pub fn GetRCTarget(rc: rc_t) -> u32 {
    (rc >> 21) & 0x3F
}
pub fn GetRCContext(rc: rc_t) -> u32 {
    (rc >> 14) & 0x7F
}
pub fn GetRCObject(rc: rc_t) -> u32 {
    (rc >> 6) & 0xFF
}
pub fn GetRCState(rc: rc_t) -> u32 {
    rc & 0x3F
}

// klib/rc.h
pub const rcTimeout: u32 = 46;
pub const rcResolving: u32 = 8;
pub const rcDatabase: u32 = 13;
pub const rcDirectory: u32 = 14;
pub const rcFile: u32 = 17;
pub const rcIndex: u32 = 24;
pub const rcPath: u32 = 36;
pub const rcString: u32 = 43;
pub const rcParam: u32 = 63;
pub const rcName: u32 = 66;
pub const rcIncorrect: u32 = 12;
pub const rcExhausted: u32 = 19;
pub const rcNotFound: u32 = 24;
pub const rcUnauthorized: u32 = 29;
/// `RC(rcApp, rcQuery, rcSearching, rcRow, rcNotFound)`
pub const RC_NO_MORE_ALIGNMENTS: rc_t = 1601016792;
/// `RC(rcApp, rcCursor, rcConstructing, rcTable, rcNull)`
#[allow(dead_code)]
pub(super) const RC_CURSOR_TABLE_NULL: rc_t = 1501596423;
/// `RC(rcApp, rcColumn, rcConstructing, rcSelf, rcIncorrect)`
pub(super) const RC_COLUMN_INCORRECT: rc_t = 1497403276;
/// `RC(rcApp, rcColumn, rcDecoding, rcOffset, rcUnsupported)`
pub(super) const RC_COLUMN_OFFSET_UNSUPPORTED: rc_t = 1497976835;
/// `RC(rcApp, rcData, rcRetrieving, rcOffset, rcTooBig)`
pub(super) const RC_DATA_OFFSET_TOO_BIG: rc_t = 1599082532;
/// `RC(rcApp, rcData, rcRetrieving, rcSize, rcIncorrect)`
pub(super) const RC_DATA_SIZE_INCORRECT: rc_t = 1599084236;

/// `RC(rcApp, rcData, rcRetrieving, rcSize, rcTooBig)`
pub(super) const RC_DATA_SIZE_TOO_BIG: rc_t = 1599084260;

/// vfs/resolver.h
pub(super) const vrAlwaysDisable: u32 = 2;

pub(super) const klogInfo: u16 = 5;

/// klib/sra-release-version.h
#[repr(C)]
#[derive(Default)]
pub struct SraReleaseVersion {
    pub version: u32,
    pub revision: u32,
    pub r#type: c_int,
}
pub(super) const eSraReleaseVersionTypeDev: c_int = 0;
pub(super) const eSraReleaseVersionTypeAlpha: c_int = 1;
pub(super) const eSraReleaseVersionTypeBeta: c_int = 2;
pub(super) const eSraReleaseVersionTypeRC: c_int = 3;
pub(super) const eSraReleaseVersionTypeFinal: c_int = 4;

/// vdb/schema.h
#[repr(C)]
#[derive(Default)]
pub struct VTypedesc {
    pub intrinsic_bits: u32,
    pub intrinsic_dim: u32,
    pub domain: u32,
}

pub type KWrtWriter = unsafe extern "C" fn(this: *mut c_void, buffer: *const c_char, bufsize: usize, num_writ: *mut usize) -> rc_t;

/// `DEFINE_SRA_REF_TRAITS`: `CSraRef` of each type. The library counts the references itself; here that is left to `Arc`, and the
/// one reference is released when the last `Arc` is gone.
macro_rules! SRA_REF {
    ($($cls:ident $release:ident)*) => { $(
        #[repr(C)]
        pub struct $cls { _opaque: [u8; 0] }
        impl SSraRefTraits for $cls {
            unsafe fn release(p: *const Self) {
                unsafe { $release(p) };
            }
        }
        )*
        unsafe extern "C" { $(fn $release(this: *const $cls) -> rc_t;)* }
    };
}

pub trait SSraRefTraits {
    /// # Safety
    /// The pointer must not be used after this.
    unsafe fn release(p: *const Self);
}

SRA_REF! {
    VDBManager VDBManagerRelease
    VDatabase VDatabaseRelease
    VTable VTableRelease
    VCursor VCursorRelease
    KConfig KConfigRelease
    KDBManager KDBManagerRelease
    KNSManager KNSManagerRelease
    VFSManager VFSManagerRelease
    VResolver VResolverRelease
    VPath VPathRelease
    KIndex KIndexRelease
    KTable KTableRelease
    KMetadata KMetadataRelease
    KMDataNode KMDataNodeRelease
    KClientHttpRequest KClientHttpRequestRelease
    KClientHttpResult KClientHttpResultRelease
}

/// `struct String` of klib/text.h
#[repr(C)]
pub struct KString {
    pub addr: *const c_char,
    pub size: usize,
    pub len: u32,
}

struct SRef<T: SSraRefTraits>(*const T);

unsafe impl<T: SSraRefTraits> Send for SRef<T> {}
unsafe impl<T: SSraRefTraits> Sync for SRef<T> {}

impl<T: SSraRefTraits> Drop for SRef<T> {
    fn drop(&mut self) {
        unsafe { T::release(self.0) };
    }
}

/// `CSraRef`
pub struct CSraRef<T: SSraRefTraits>(Arc<SRef<T>>);

impl<T: SSraRefTraits> Clone for CSraRef<T> {
    fn clone(&self) -> Self {
        CSraRef(self.0.clone())
    }
}

impl<T: SSraRefTraits> CSraRef<T> {
    /// The object that `init` puts in the pointer; or the return code, if it isn't 0
    pub(super) fn init(init: impl FnOnce(*mut *const T) -> rc_t) -> Result<Self, rc_t> {
        let mut p = std::ptr::null();
        match init(&mut p) {
            0 => Ok(CSraRef(Arc::new(SRef(p)))),
            rc => Err(rc),
        }
    }

    pub fn get_pointer(&self) -> *const T {
        self.0.0
    }
}

unsafe extern "C" {
    pub(super) fn RCExplain(rc: rc_t, buffer: *mut c_char, bsize: usize, num_writ: *mut usize) -> rc_t;
    pub(super) fn SraReleaseVersionGet(version: *mut SraReleaseVersion) -> rc_t;

    pub(super) fn KLogInit() -> rc_t;
    pub(super) fn KLogLevelSet(lvl: u16) -> rc_t;
    pub(super) fn KLogHandlerSet(writer: KWrtWriter, data: *mut c_void) -> rc_t;
    pub(super) fn KLogLibHandlerSet(writer: KWrtWriter, data: *mut c_void) -> rc_t;

    pub(super) fn KConfigMake(cfg: *mut *const KConfig, optional_search_base: *const c_void) -> rc_t;
    pub(super) fn KConfigWriteString(this: *const KConfig, path: *const c_char, value: *const c_char) -> rc_t;
    pub(super) fn KConfigWriteBool(this: *const KConfig, path: *const c_char, value: bool) -> rc_t;

    pub(super) fn KNSManagerMake(mgr: *mut *const KNSManager) -> rc_t;
    pub(super) fn KNSManagerSetAllowAllCerts(this: *const KNSManager, allow_all_certs: bool) -> rc_t;
    pub(super) fn KNSManagerSetUserAgent(this: *const KNSManager, fmt: *const c_char, ...) -> rc_t;
    pub(super) fn KNSManagerSetSessionID(this: *const KNSManager, sessionid: *const c_char) -> rc_t;
    pub(super) fn KNSManagerSetClientIP(this: *const KNSManager, clientip: *const c_char) -> rc_t;
    pub(super) fn KNSManagerSetPageHitID(this: *const KNSManager, pagehitid: *const c_char) -> rc_t;

    pub(super) fn VFSManagerGetKNSMgr(this: *const VFSManager, kns: *mut *const KNSManager) -> rc_t;
    pub(super) fn VFSManagerGetResolver(this: *const VFSManager, resolver: *mut *const VResolver) -> rc_t;
    pub(super) fn VResolverCacheEnable(this: *const VResolver, enable: u32) -> u32;
    pub(super) fn VFSManagerLogNamesServiceErrors(this: *const VFSManager, enabled: bool) -> rc_t;
    pub(super) fn KDBManagerGetVFSManager(this: *const KDBManager, vfs: *mut *const VFSManager) -> rc_t;

    pub(super) fn VDBManagerMakeRead(mgr: *mut *const VDBManager, wd: *const c_void) -> rc_t;
    pub(super) fn VDBManagerOpenKDBManagerRead(this: *const VDBManager, kmgr: *mut *const KDBManager) -> rc_t;
    pub(super) fn VDBManagerDisablePagemapThread(this: *const VDBManager) -> rc_t;
    pub(super) fn VDBManagerOpenDBRead(this: *const VDBManager, db: *mut *const VDatabase, schema: *const c_void, path: *const c_char, ...) -> rc_t;
    pub(super) fn VDBManagerOpenTableRead(this: *const VDBManager, tbl: *mut *const VTable, schema: *const c_void, path: *const c_char, ...) -> rc_t;

    pub(super) fn VDatabaseOpenTableRead(this: *const VDatabase, tbl: *mut *const VTable, name: *const c_char, ...) -> rc_t;
    pub(super) fn VDatabaseIsCSRA(this: *const VDatabase) -> bool;

    pub(super) fn VTableCreateCursorRead(this: *const VTable, curs: *mut *const VCursor) -> rc_t;
    pub(super) fn VCursorPermitPostOpenAdd(this: *const VCursor) -> rc_t;
    pub(super) fn VCursorOpen(this: *const VCursor) -> rc_t;
    pub(super) fn VCursorAddColumn(this: *const VCursor, idx: *mut u32, name: *const c_char, ...) -> rc_t;
    pub(super) fn VCursorDatatype(this: *const VCursor, idx: u32, r#type: *mut c_void, desc: *mut VTypedesc) -> rc_t;
    pub(super) fn VCursorIdRange(this: *const VCursor, idx: u32, first: *mut i64, count: *mut u64) -> rc_t;
    /// `struct VCursorParams` is the cursor itself
    pub(super) fn VCursorParamsSet(this: *const VCursor, name: *const c_char, fmt: *const c_char, ...) -> rc_t;
    pub(super) fn VCursorCellDataDirect(
        this: *const VCursor, row_id: i64, col_idx: u32, elem_bits: *mut u32, base: *mut *const c_void, boff: *mut u32, row_len: *mut u32,
    ) -> rc_t;
    pub(super) fn VCursorReadBitsDirect(
        this: *const VCursor, row_id: i64, col_idx: u32, elem_bits: u32, start: u32, buffer: *mut c_void, boff: u32, blen: u32, num_read: *mut u32,
        remaining: *mut u32,
    ) -> rc_t;
    pub(super) fn VCursorIsStaticColumn(this: *const VCursor, col_idx: u32, is_static: *mut bool) -> rc_t;
    pub(super) fn VCursorSetRowId(this: *const VCursor, row_id: i64) -> rc_t;
    pub(super) fn VCursorOpenRow(this: *const VCursor) -> rc_t;
    pub(super) fn VCursorCloseRow(this: *const VCursor) -> rc_t;

    pub(super) fn VTableOpenIndexRead(this: *const VTable, idx: *mut *const KIndex, name: *const c_char, ...) -> rc_t;
    pub(super) fn KIndexFindText(
        this: *const KIndex, key: *const c_char, start_id: *mut i64, id_count: *mut u64, custom_cmp: *const c_void, data: *mut c_void,
    ) -> rc_t;

    pub(super) fn VTableOpenKTableRead(this: *const VTable, ktbl: *mut *const KTable) -> rc_t;
    pub(super) fn KTableOpenMetadataRead(this: *const KTable, meta: *mut *const KMetadata) -> rc_t;
    pub(super) fn KMetadataOpenNodeRead(this: *const KMetadata, node: *mut *const KMDataNode, path: *const c_char, ...) -> rc_t;
    pub(super) fn KMDataNodeOpenNodeRead(this: *const KMDataNode, node: *mut *const KMDataNode, path: *const c_char, ...) -> rc_t;
    pub(super) fn KMDataNodeReadAsU32(this: *const KMDataNode, u: *mut u32) -> rc_t;
    pub(super) fn KMDataNodeReadAsU64(this: *const KMDataNode, u: *mut u64) -> rc_t;
    pub(super) fn KMDataNodeRead(this: *const KMDataNode, offset: usize, buffer: *mut c_void, bsize: usize, num_read: *mut usize, remaining: *mut usize) -> rc_t;

    pub(super) fn VFSManagerMakeAccPath(this: *const VFSManager, new_path: *mut *const VPath, acc: *const c_char, ...) -> rc_t;
    pub(super) fn VResolverLocal(this: *const VResolver, accession: *const VPath, path: *mut *const VPath) -> rc_t;
    pub(super) fn VResolverRemote(this: *const VResolver, protocols: u32, accession: *const VPath, path: *mut *const VPath) -> rc_t;
    pub(super) fn VPathMakeString(this: *const VPath, str: *mut *const KString) -> rc_t;
    pub(super) fn StringWhack(this: *const KString);

    pub(super) fn KNSManagerMakeClientRequest(
        this: *const KNSManager, req: *mut *const KClientHttpRequest, version: u32, conn: *mut c_void, url: *const c_char, ...
    ) -> rc_t;
    pub(super) fn KClientHttpRequestHEAD(this: *const KClientHttpRequest, rslt: *mut *const KClientHttpResult) -> rc_t;
    pub(super) fn KClientHttpResultGetHeader(this: *const KClientHttpResult, name: *const c_char, buffer: *mut c_char, bsize: usize, num_read: *mut usize) -> rc_t;
}
