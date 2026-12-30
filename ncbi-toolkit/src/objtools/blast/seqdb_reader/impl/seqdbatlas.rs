//! objtools/blast/seqdb_reader/seqdbatlas
//!
//! The SeqDB memory management layer: opened files, their sizes and the search path.
use super::seqdbgeneral::CSeqDB_Path;
use crate::NCBI_THROW;
use crate::corelib::ncbiapp::CNcbiApplicationAPI;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CDir, CDirEntry, CFile, CFileException, CMemoryFile, eFollowLinks};
use crate::corelib::ncbimtx::CMutex;
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use std::cell::{Cell, UnsafeCell};
use std::collections::BTreeMap;
use std::os::unix::ffi::OsStringExt;
use std::sync::Mutex;
use std::sync::atomic::{AtomicI32, AtomicU64, Ordering::Relaxed};

/// `CSeqDBAtlas::TIndx`: file offsets and lengths.
pub type TIndx = i64;

/// Throw function
pub fn seq_db_throw_exception(code: i32, msg: string) -> Result<(), CException> {
    match code {
        CSeqDBException::eArgErr => NCBI_THROW!(CSeqDBException, eArgErr, msg),

        CSeqDBException::eFileErr => NCBI_THROW!(CSeqDBException, eFileErr, msg),

        _ => NCBI_THROW!(CSeqDBException, eMemErr, msg),
    }
}

/// Check the size of a number relative to the scope of a numeric type.
fn seq_db_check_length<TIn: Copy + PartialEq + TryFrom<TOut>, TOut: Copy + TryFrom<TIn>>(value: TIn) -> Result<TOut, CException> {
    match TOut::try_from(value) {
        Ok(result) => Ok(result),
        Err(_) => NCBI_THROW!(CSeqDBException, eFileErr, "Offset type does not span file length."),
    }
}

/// Holds the atlas lock; releases it when dropped.
pub struct CSeqDBLockHold<'a> {
    m_atlas: &'a CSeqDBAtlas,
    m_locked: Cell<bool>,
}

impl<'a> CSeqDBLockHold<'a> {
    pub fn new(atlas: &'a CSeqDBAtlas) -> Self {
        CSeqDBLockHold { m_atlas: atlas, m_locked: Cell::new(false) }
    }
}

impl Drop for CSeqDBLockHold<'_> {
    fn drop(&mut self) {
        self.m_atlas.unlock(self);
    }
}

/// Counts memory that is owned elsewhere.
pub struct CSeqDBMemReg {
    m_bytes: usize,
}

impl CSeqDBMemReg {
    pub fn new() -> Self {
        CSeqDBMemReg { m_bytes: 0 }
    }
}

pub type EFilesCount = i32;
pub const eFileCounterNoChange: EFilesCount = 0;
pub const eFileCounterIncrement: EFilesCount = 1;
pub const eFileCounterDecrement: EFilesCount = 2;

const e_MaxFileDescritors: i32 = 950;
const e_MaxSlice64: u64 = 1 << 30;

/// A mapped file and the number of its users.
struct CAtlasMappedFile {
    file: CMemoryFile,
    m_count: i32,
    m_is_isam: bool,
    /// What `file_version` returned when it was mapped
    m_version: Option<TFileVersion>,
}

/// Not in the original: device, inode, size and time of a file, to see if it is still the one that was mapped
type TFileVersion = (u64, u64, u64, i64, i64);

fn file_version(filename: &[u8]) -> Option<TFileVersion> {
    use std::os::unix::{ffi::OsStrExt, fs::MetadataExt};
    let m = std::fs::metadata(std::ffi::OsStr::from_bytes(filename)).ok()?;
    Some((m.dev(), m.ino(), m.size(), m.mtime(), m.mtime_nsec()))
}

impl CAtlasMappedFile {
    fn new(filename: &string) -> Result<Self, CException> {
        let m_version = file_version(filename);
        let file = CMemoryFile::new(filename)?;
        let exts = b"hd|hi|nd|ni|pd|pi|si|sd|ti|td";
        let ext = &filename[filename.len() - 2..];
        Ok(CAtlasMappedFile { file, m_count: 1, m_is_isam: exts.windows(2).any(|w| w == ext), m_version })
    }
}

/// CSeqDBAtlas class: all files that any open database uses.
pub struct CSeqDBAtlas {
    /// Protects most of the critical regions of the SeqDB library.
    m_lock: CMutex,
    m_use_lock: bool,
    /// Cache of file existence and length.
    m_file_size: Mutex<BTreeMap<string, (bool, TIndx)>>,
    /// Maximum file size.
    m_max_file_size: AtomicU64,
    // Boxed: users keep pointers to the files.
    m_file_mem_map: Mutex<BTreeMap<string, Box<CAtlasMappedFile>>>,
    m_opened_files_count: AtomicI32,
    m_max_opened_files_count: AtomicI32,
    /// BlastDB search path.
    m_search_path: string,
}

impl CSeqDBAtlas {
    pub fn new(use_atlas_lock: bool) -> Result<Self, CException> {
        Ok(CSeqDBAtlas {
            m_lock: CMutex::new(),
            m_use_lock: use_atlas_lock,
            m_file_size: Mutex::new(BTreeMap::new()),
            m_max_file_size: AtomicU64::new(0),
            m_file_mem_map: Mutex::new(BTreeMap::new()),
            m_opened_files_count: AtomicI32::new(0),
            m_max_opened_files_count: AtomicI32::new(0),
            m_search_path: Self::generate_search_path()?,
        })
    }

    /// Maps a file, or finds it among the mapped ones, and counts one more user.
    pub fn get_memory_file(&self, file_name: &string) -> Result<*const CMemoryFile, CException> {
        let mut map = self.m_file_mem_map.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(it) = map.get_mut(file_name) {
            it.m_count += 1;
            return Ok(&it.file);
        }
        let file = Box::new(CAtlasMappedFile::new(file_name)?);
        let p: *const CMemoryFile = &file.file;
        map.insert(file_name.clone(), file);
        self.change_opened_filse_count(eFileCounterIncrement);
        Ok(p)
    }

    /// Counts one user less. The file stays mapped, unless too many are open. Always null.
    pub fn return_memory_file(&self, file_name: &string) -> Result<*const CMemoryFile, CException> {
        let mut map = self.m_file_mem_map.lock().unwrap_or_else(|e| e.into_inner());
        let Some(it) = map.get_mut(file_name) else {
            NCBI_THROW!(CSeqDBException, eMemErr, [b"File not in mapped file list: ", &file_name[..]].concat());
        };
        it.m_count -= 1;
        if self.get_opened_filse_count() > e_MaxFileDescritors && it.m_is_isam && it.m_count == 0 {
            map.remove(file_name);
            log_post(eDiag_Info, &[b"Unmap max file descriptor reached: ", &file_name[..]].concat());
            self.change_opened_filse_count(eFileCounterDecrement);
        }
        Ok(std::ptr::null())
    }

    /// Not in the original, where a file stays as it was at first until no database is open any more. For users of the library, who can
    /// write databases again: forgets the files that have changed since. Returns those that can't be forgotten, because they are in use.
    pub fn forget_changed_files(&self) -> Vec<string> {
        self.m_file_size.lock().unwrap_or_else(|e| e.into_inner()).clear();
        let mut in_use = Vec::new();
        self.m_file_mem_map.lock().unwrap_or_else(|e| e.into_inner()).retain(|name, file| {
            let changed = file.m_version != file_version(name);
            if changed && file.m_count > 0 {
                in_use.push(name.clone());
            } else if changed {
                self.change_opened_filse_count(eFileCounterDecrement);
            }
            !changed || file.m_count > 0
        });
        in_use
    }

    /// Not in the original: the files that open databases use
    pub fn files_in_use(&self) -> Vec<string> {
        self.m_file_mem_map.lock().unwrap_or_else(|e| e.into_inner()).iter().filter(|(_, file)| file.m_count > 0).map(|(name, _)| name.clone()).collect()
    }

    pub fn does_file_exist(&self, fname: &string) -> bool {
        let mut length = 0;
        self.get_file_size(fname, &mut length)
    }

    pub fn does_file_exist_path(&self, fname: &CSeqDB_Path) -> bool {
        self.does_file_exist(fname.get_path_s())
    }

    /// Get size of a file; false if it doesn't exist.
    pub fn get_file_size(&self, fname: &string, length: &mut TIndx) -> bool {
        self.get_file_size_l(fname, length)
    }

    pub fn get_file_size_l(&self, fname: &string, length: &mut TIndx) -> bool {
        if let Some(it) = self.m_file_size.lock().unwrap_or_else(|e| e.into_inner()).get(fname) {
            *length = it.1;
            return it.0;
        }

        let whole = CFile::new(fname);
        let file_length = whole.get_length();

        // Int8 and TIndx are the same type here, so SeqDB_CheckLength cannot fail.
        let val = if file_length >= 0 { (true, seq_db_check_length::<i64, TIndx>(file_length).unwrap()) } else { (false, 0) };

        {
            let mut map = self.m_file_size.lock().unwrap_or_else(|e| e.into_inner());
            map.insert(fname.clone(), val);

            if file_length >= 0 && file_length as u64 > self.m_max_file_size.load(Relaxed) {
                self.m_max_file_size.store(file_length as u64, Relaxed);
            }
        }

        *length = val.1;
        val.0
    }

    /// Releases allocated memory; `length` is what `alloc` was given.
    pub unsafe fn ret_region(datap: *const u8) {
        libc::free(datap as *mut libc::c_void);
    }

    /// Allocate memory that the atlas will keep track of.
    pub fn alloc(mut length: usize, clear: bool) -> Result<*mut u8, CException> {
        if length == 0 {
            length = 1;
        }

        // Allocate/clear
        let newcp = unsafe { if clear { libc::calloc(1, length) } else { libc::malloc(length) } } as *mut u8;
        if !newcp.is_null() {
            return Ok(newcp);
        }
        NCBI_THROW!(CSeqDBException, eMemErr, "CSeqDBAtlas::Alloc: allocation failed.");
    }

    pub fn register_external(&self, memreg: &mut CSeqDBMemReg, bytes: usize, locked: &CSeqDBLockHold) {
        if bytes > 0 {
            self.lock(locked);
            debug_assert!(memreg.m_bytes == 0);
            memreg.m_bytes = bytes;
        }
    }

    pub fn unregister_external(&self, memreg: &mut CSeqDBMemReg) {
        let bytes = memreg.m_bytes;

        if bytes > 0 {
            memreg.m_bytes = 0;
        }
    }

    /// Lock the atlas, unless `locked` already holds it.
    pub fn lock(&self, locked: &CSeqDBLockHold) {
        if self.m_use_lock && !locked.m_locked.get() {
            self.m_lock.lock();
            locked.m_locked.set(true);
        }
    }

    pub fn unlock(&self, locked: &CSeqDBLockHold) {
        if self.m_use_lock && locked.m_locked.get() {
            locked.m_locked.set(false);
            unsafe { self.m_lock.unlock() };
        }
    }

    pub fn get_slice_size(&self) -> u64 {
        e_MaxSlice64.min(self.m_max_file_size.load(Relaxed))
    }

    pub fn get_search_path(&self) -> &string {
        &self.m_search_path
    }

    /// Generates search path: the current directory, $BLASTDB, and the configuration file's.
    pub fn generate_search_path() -> Result<string, CException> {
        let splitter = b':';
        // Local directory first;
        let mut path = CDirEntry::normalize_path(&CDir::get_cwd(), eFollowLinks)?;
        path.push(splitter);
        // Then, BLASTDB;
        let env = std::env::var_os("BLASTDB").map(|v| v.into_vec()).unwrap_or_default();
        path.extend(CDirEntry::normalize_path(&env, eFollowLinks)?);
        path.push(splitter);
        // Finally, the config file.
        if let Some(app) = CNcbiApplicationAPI::instance() {
            let registry = app.get_config();
            if registry.has_entry(b"BLAST", b"BLASTDB") {
                path.extend(CDirEntry::normalize_path(&registry.get(b"BLAST", b"BLASTDB"), eFollowLinks)?);
                path.push(splitter);
            }
        }
        Ok(path)
    }

    pub fn change_opened_filse_count(&self, fc: EFilesCount) -> i32 {
        match fc {
            eFileCounterIncrement => {
                self.m_opened_files_count.fetch_add(1, Relaxed);
            }

            eFileCounterDecrement => {
                self.m_opened_files_count.fetch_sub(1, Relaxed);
            }

            _ => {}
        }
        let n = self.m_opened_files_count.load(Relaxed);
        self.m_max_opened_files_count.fetch_max(n, Relaxed);
        n
    }

    pub fn get_opened_filse_count(&self) -> i32 {
        self.m_opened_files_count.load(Relaxed)
    }
}

/// The count of holders and the atlas they share.
static s_Holder: Mutex<(i32, usize)> = Mutex::new((0, 0));

/// Keeps the one atlas of the process alive.
pub struct CSeqDBAtlasHolder {
    m_atlas: *const CSeqDBAtlas,
}

unsafe impl Send for CSeqDBAtlasHolder {}
unsafe impl Sync for CSeqDBAtlasHolder {}

impl CSeqDBAtlasHolder {
    /// The first holder decides whether the atlas locks.
    pub fn new(use_atlas_lock: bool) -> Result<Self, CException> {
        let mut guard = s_Holder.lock().unwrap_or_else(|e| e.into_inner());

        if guard.0 == 0 {
            guard.1 = Box::into_raw(Box::new(CSeqDBAtlas::new(use_atlas_lock)?)) as usize;
        }
        guard.0 += 1;
        Ok(CSeqDBAtlasHolder { m_atlas: guard.1 as *const CSeqDBAtlas })
    }

    /// Get the CSeqDBAtlas object. Use nothing that refers to it after the last holder is gone.
    pub fn get(&self) -> &'static CSeqDBAtlas {
        debug_assert!(!self.m_atlas.is_null());
        unsafe { &*self.m_atlas }
    }
}

impl Drop for CSeqDBAtlasHolder {
    fn drop(&mut self) {
        let mut guard = s_Holder.lock().unwrap_or_else(|e| e.into_inner());
        guard.0 -= 1;

        if guard.0 == 0 {
            drop(unsafe { Box::from_raw(guard.1 as *mut CSeqDBAtlas) });
        }
    }
}

/// A user's hold on one mapped file (the file can change).
///
/// As in the original, only `init` and `clear` lock; reads rely on nobody switching files.
pub struct CSeqDBFileMemMap {
    m_atlas: &'static CSeqDBAtlas,
    m_mtx: Mutex<()>,
    m_data_ptr: Cell<*const u8>,
    m_filename: UnsafeCell<string>,
    m_mapped_file: Cell<*const CMemoryFile>,
}

unsafe impl Send for CSeqDBFileMemMap {}
unsafe impl Sync for CSeqDBFileMemMap {}

impl CSeqDBFileMemMap {
    pub fn new(atlas: &'static CSeqDBAtlas) -> Self {
        CSeqDBFileMemMap {
            m_atlas: atlas,
            m_mtx: Mutex::new(()),
            m_data_ptr: Cell::new(std::ptr::null()),
            m_filename: UnsafeCell::new(string::new()),
            m_mapped_file: Cell::new(std::ptr::null()),
        }
    }

    pub fn from_filename(atlas: &'static CSeqDBAtlas, filename: &string) -> Result<Self, CException> {
        let m = Self::new(atlas);
        m.init(filename)?;
        Ok(m)
    }

    /// Initializes the memory map object.
    pub fn init(&self, filename: &string) -> Result<(), CException> {
        let _guard = self.m_mtx.lock().unwrap_or_else(|e| e.into_inner());
        let m_filename = unsafe { &mut *self.m_filename.get() };
        if self.m_mapped_file.get().is_null() || m_filename != filename {
            if !self.m_mapped_file.get().is_null() {
                self.m_mapped_file.set(self.m_atlas.return_memory_file(m_filename)?);
                self.m_data_ptr.set(std::ptr::null());
            }
            m_filename.clone_from(filename);
            match self.m_atlas.get_memory_file(m_filename) {
                Ok(f) => self.m_mapped_file.set(f),
                Err(e) => {
                    let msg = e.get_msg().clone();
                    if e.is("CFileException", CFileException::eMemoryMap) && msg.windows(19).any(|w| w == b"Too many open files") {
                        NCBI_THROW!(CSeqDBException, eTooManyOpenFiles, msg);
                    } else if e.is_a("CFileException") {
                        NCBI_THROW!(CSeqDBException, eMemoryMappingFailure, msg);
                    }
                    return Err(e);
                }
            }
            self.m_data_ptr.set(unsafe { (*self.m_mapped_file.get()).get_ptr() });
        }
        Ok(())
    }

    /// Clears the memory map object.
    pub fn clear(&self) {
        let _guard = self.m_mtx.lock().unwrap_or_else(|e| e.into_inner());
        if !self.m_mapped_file.get().is_null() {
            let r = self.m_atlas.return_memory_file(unsafe { &*self.m_filename.get() });
            debug_assert!(r.is_ok());
            self.m_mapped_file.set(std::ptr::null());
            self.m_data_ptr.set(std::ptr::null());
        }
    }

    pub fn is_mapped(&self) -> bool {
        !self.m_mapped_file.get().is_null()
    }

    /// Get a pointer to the specified offset of a file, mapping it first if needed.
    pub fn get_file_data_ptr_name(&self, fname: &string, offset: TIndx) -> Result<*const u8, CException> {
        self.init(fname)?;
        Ok(self.get_file_data_ptr(offset))
    }

    /// Get a pointer to the specified offset of the mapped file.
    pub fn get_file_data_ptr(&self, offset: TIndx) -> *const u8 {
        self.m_data_ptr.get().wrapping_offset(offset as isize)
    }
}

impl Drop for CSeqDBFileMemMap {
    fn drop(&mut self) {
        self.clear();
    }
}
