//! corelib/ncbifile: file names, file sizes and memory-mapped files. Unix only.
use super::ncbidiag::*;
use super::ncbiexpt::CException;
use super::ncbistr::NStr;
use super::ncbistre::{CNcbiIstream, CNcbiOstream};
use super::string;
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, VecDeque};
use std::ffi::{CString, OsStr};
use std::os::unix::ffi::{OsStrExt, OsStringExt};

const NCBI_ERRCODE_Corelib_File: i32 = 108;

const DIR_SEPARATOR: u8 = b'/';
const DIR_PARENT: &[u8] = b"..";
const DIR_CURRENT: &[u8] = b".";

pub struct CFileException;
impl CFileException {
    pub const eMemoryMap: i32 = 0;
    pub const eRelativePath: i32 = 1;
    pub const eNotExists: i32 = 2;
    pub const eFileSystemInfo: i32 = 3;
    pub const eFileIO: i32 = 4;
    pub const eTmpFile: i32 = 5;
}

pub type EFollowLinks = i32;
pub const eIgnoreLinks: EFollowLinks = 0;
pub const eFollowLinks: EFollowLinks = 1;

pub struct CDirEntry;

impl CDirEntry {
    pub fn get_path_separator() -> u8 {
        DIR_SEPARATOR
    }

    pub fn add_trailing_path_separator(path: &[u8]) -> string {
        let mut path = path.to_vec();
        if path.last().is_some_and(|c| *c != DIR_SEPARATOR) {
            path.push(DIR_SEPARATOR);
        }
        path
    }

    /// Assemble a path from directory, base name and extension; each can be empty.
    pub fn make_path(dir: &[u8], base: &[u8], ext: &[u8]) -> string {
        let mut path = Self::add_trailing_path_separator(dir);
        path.extend(base);
        if ext.first().is_some_and(|c| *c != b'.') {
            path.push(b'.');
        }
        path.extend(ext);
        path
    }

    pub fn is_absolute_path(path: &[u8]) -> bool {
        path.first() == Some(&DIR_SEPARATOR)
    }

    pub fn delete_trailing_path_separator(path: &string) -> string {
        let end = path.iter().rposition(|&c| c != DIR_SEPARATOR).map_or(0, |p| p + 1);
        path[..end].to_vec()
    }

    /// Removes `.`, `..`, doubled separators and, if asked, symbolic links.
    pub fn normalize_path(path: &string, mut follow_links: EFollowLinks) -> Result<string, CException> {
        if path.is_empty() {
            return Ok(path.clone());
        }

        let mut head: Vec<string> = Vec::new(); // already resolved to our satisfaction
        let mut tail: VecDeque<string> = VecDeque::new(); // to resolve afterwards
        let mut link_depth = 0;

        // Delete trailing slash
        let mut current = Self::delete_trailing_path_separator(path); // to resolve next

        if current.is_empty() {
            // root dir
            return Ok(vec![DIR_SEPARATOR]);
        }

        while !current.is_empty() || !tail.is_empty() {
            if !current.is_empty() {
                let mut pretail = Vec::new();
                NStr::split(&current, &[DIR_SEPARATOR], &mut pretail, 0)?;
                current.clear();
                if pretail[0].is_empty() {
                    // Absolute path
                    head.clear();
                }
                for p in pretail.into_iter().rev() {
                    tail.push_front(p);
                }
            }

            let next = tail.pop_front().unwrap_or_default();
            if let Some(last) = head.last() {
                // empty heads should accept anything
                if last == DIR_CURRENT {
                    if !next.is_empty() {
                        head.pop();
                    }
                } else if next == DIR_CURRENT {
                    // Leave out, since we already have content
                    continue;
                } else if next.is_empty() {
                    continue; // leave out empty components in most cases
                } else if next == DIR_PARENT {
                    // Back up if possible, assuming existing path to be "physical"
                    if last.is_empty() {
                        // Already at the root; .. is a no-op
                        continue;
                    } else if last != DIR_PARENT {
                        head.pop();
                        continue;
                    }
                }
            }
            if follow_links != 0 {
                let s = if head.is_empty() { next.clone() } else { [&NStr::join(&head, &[DIR_SEPARATOR])[..], &[DIR_SEPARATOR], &next].concat() };
                if let Ok(link) = std::fs::read_link(OsStr::from_bytes(&s)) {
                    current = link.into_os_string().into_vec();
                    link_depth += 1;
                    if link_depth >= 1024 {
                        let msg = [
                            b"CDirEntry::NormalizePath(): Reached symlink depth limit ",
                            link_depth.to_string().as_bytes(),
                            b" when resolving ",
                            path,
                        ]
                        .concat();
                        err_post_x(NCBI_ERRCODE_Corelib_File, 1, eDiag_Warning, &msg);
                        follow_links = eIgnoreLinks;
                    }
                    continue;
                }
            }
            // Normal case: just append the next element to head
            head.push(next);
        }

        // Special cases
        if head.is_empty() || (head.len() == 2 && head[0] == DIR_CURRENT && head[1].is_empty()) {
            // current dir
            return Ok(DIR_CURRENT.to_vec());
        }
        if head.len() == 1 && head[0].is_empty() {
            // root dir
            return Ok(vec![DIR_SEPARATOR]);
        }
        // Compose path
        Ok(NStr::join(&head, &[DIR_SEPARATOR]))
    }

    /// `SplitPath`: directory with its last separator, base name, and extension with its dot.
    pub fn split_path(path: &[u8]) -> (string, string, string) {
        let pos = path.iter().rposition(|c| *c == b'/').map_or(0, |p| p + 1);
        let filename = &path[pos..];
        let dot = filename.iter().rposition(|c| *c == b'.').unwrap_or(filename.len());
        (path[..pos].to_vec(), filename[..dot].to_vec(), filename[dot..].to_vec())
    }
}

pub struct CDir;

impl CDir {
    /// Get temporary directory.
    pub fn get_tmp_dir() -> string {
        std::env::var_os("TMPDIR").map_or_else(|| b"/var/tmp/".to_vec(), |tmpdir| tmpdir.as_bytes().to_vec())
    }

    /// Get application specific temporary directory: the parameter [NCBI] TmpDir, or `get_tmp_dir`.
    pub fn get_app_tmp_dir() -> string {
        let tmp = super::ncbi_param::get_env(b"NCBI_CONFIG__NCBI__TmpDir");
        if !tmp.is_empty() { tmp } else { CDir::get_tmp_dir() }
    }

    /// Empty if there is none.
    pub fn get_cwd() -> string {
        std::env::current_dir().map(|p| p.into_os_string().into_vec()).unwrap_or_default()
    }

    /// `CDir(path).Exists()`
    pub fn exists(path: &string) -> bool {
        std::fs::metadata(OsStr::from_bytes(path)).is_ok_and(|st| st.is_dir())
    }
}

pub struct CFile {
    m_path: string,
}

impl CFile {
    pub fn new(path: &string) -> Self {
        CFile { m_path: path.clone() }
    }

    /// -1 if this isn't a regular file.
    pub fn get_length(&self) -> i64 {
        match std::fs::metadata(OsStr::from_bytes(&self.m_path)) {
            Ok(st) if st.is_file() => st.len() as i64,
            _ => -1,
        }
    }

    pub fn exists(&self) -> bool {
        self.get_length() != -1
    }
}

const kInvalidHandle: i32 = -1;

/// `CMemoryFileSegment`
struct CMemoryFileSegment {
    m_data_ptr: *mut u8,
    m_length: usize,
    m_data_ptr_real: *mut libc::c_void,
    m_length_real: usize,
}

impl CMemoryFileSegment {
    fn new(file_name: &string, h_map: i32, offset: i64, length: usize) -> Result<Self, CException> {
        if offset < 0 {
            NCBI_THROW!(CFileException, eMemoryMap, "File offset may not be negative");
        }
        if length == 0 {
            NCBI_THROW!(CFileException, eMemoryMap, "File mapping region size must be greater than 0");
        }
        // Get system's memory allocation granularity.
        let vm_gran = unsafe { libc::sysconf(libc::_SC_PAGESIZE) } as i64;
        if vm_gran <= 0 {
            NCBI_THROW!(CFileException, eMemoryMap, "Cannot determine virtual memory allocation granularity");
        }
        // Adjust mapped length and offset.
        let extra = offset % vm_gran;
        let offset_real = offset - extra;
        let length_real = length + extra as usize;
        // Map file view to memory
        let p = unsafe { libc::mmap(std::ptr::null_mut(), length_real, libc::PROT_READ, libc::MAP_SHARED, h_map, offset_real) };
        if p == libc::MAP_FAILED {
            let errmsg = s_strerror();
            NCBI_THROW!(
                CFileException,
                eMemoryMap,
                [b"Cannot map file '", &file_name[..], format!("' to memory (offset={offset}, length={length}): ").as_bytes(), &errmsg].concat()
            );
        }
        // Calculate user's pointer to data
        Ok(CMemoryFileSegment { m_data_ptr: unsafe { (p as *mut u8).add(extra as usize) }, m_length: length, m_data_ptr_real: p, m_length_real: length_real })
    }
}

impl Drop for CMemoryFileSegment {
    fn drop(&mut self) {
        unsafe { libc::munmap(self.m_data_ptr_real, self.m_length_real) };
    }
}

/// `strerror(errno)`
fn s_strerror() -> string {
    unsafe { std::ffi::CStr::from_ptr(libc::strerror(std::io::Error::last_os_error().raw_os_error().unwrap_or(0))).to_bytes().to_vec() }
}

/// `CMemoryFile` over `CMemoryFileMap`, opened for reading and shared (the default arguments).
pub struct CMemoryFile {
    m_file_name: string,
    m_h_map: i32,
    m_segments: BTreeMap<usize, CMemoryFileSegment>,
    m_ptr: *mut u8,
}

unsafe impl Send for CMemoryFile {}
unsafe impl Sync for CMemoryFile {}

impl CMemoryFile {
    /// Maps the whole file.
    pub fn new(file_name: &string) -> Result<Self, CException> {
        let mut f = CMemoryFile { m_file_name: file_name.clone(), m_h_map: kInvalidHandle, m_segments: BTreeMap::new(), m_ptr: std::ptr::null_mut() };
        // Check file size
        let file_size = f.get_file_size();
        if file_size < 0 {
            NCBI_THROW!(CFileException, eMemoryMap, [b"To be memory mapped the file must exist: '", &file_name[..], b"'"].concat());
        }
        if file_size == 0 {
            // Special case -- file is empty
            return Ok(f);
        }
        f.x_open()?;
        f.map(0, 0)?;
        Ok(f)
    }

    pub fn get_ptr(&self) -> *mut u8 {
        self.m_ptr
    }

    pub fn get_size(&self) -> Result<usize, CException> {
        // Special case: file is not mapped and its length is zero.
        if self.m_ptr.is_null() && self.get_file_size() == 0 {
            return Ok(0);
        }
        self.x_verify()?;
        Ok(self.m_segments[&(self.m_ptr as usize)].m_length)
    }

    pub fn get_file_size(&self) -> i64 {
        // On Unix -- mapping handle is the same as file handle,
        // use it to get file size if file is already opened.
        if self.m_h_map != kInvalidHandle {
            unsafe {
                let mut st: libc::stat = std::mem::zeroed();
                if libc::fstat(self.m_h_map, &mut st) != 0 {
                    return -1;
                }
                return st.st_size;
            }
        }
        CFile::new(&self.m_file_name).get_length()
    }

    /// A length of 0 means up to the end of the file.
    pub fn map(&mut self, offset: i64, mut length: usize) -> Result<*mut u8, CException> {
        // Unmap if already mapped
        if !self.m_ptr.is_null() {
            self.unmap();
        }
        if self.m_h_map == kInvalidHandle {
            // Special case.
            // Always return 0 if a file is unmapped or have zero length.
            return Ok(std::ptr::null_mut());
        }
        // Map file wholly if the length of the mapped region is not specified
        if length == 0 {
            let file_size = self.get_file_size() - offset;
            if file_size > 0 {
                length = file_size as usize;
            } else {
                NCBI_THROW!(CFileException, eMemoryMap, "Mapping region offset specified beyond file size");
            }
        }
        // Map file segment
        let segment = CMemoryFileSegment::new(&self.m_file_name, self.m_h_map, offset, length)?;
        self.m_ptr = segment.m_data_ptr;
        self.m_segments.insert(self.m_ptr as usize, segment);
        Ok(self.m_ptr)
    }

    pub fn unmap(&mut self) -> bool {
        if self.m_ptr.is_null() {
            return true;
        }
        let status = self.m_segments.remove(&(self.m_ptr as usize)).is_some();
        self.m_ptr = std::ptr::null_mut();
        status
    }

    fn x_open(&mut self) -> Result<(), CException> {
        let errmsg = match CString::new(self.m_file_name.clone()) {
            Ok(name) => {
                self.m_h_map = unsafe { libc::open(name.as_ptr(), libc::O_RDONLY) };
                if self.m_h_map >= 0 {
                    return Ok(());
                }
                s_strerror()
            }
            Err(_) => b"No such file or directory".to_vec(),
        };
        self.m_h_map = kInvalidHandle;
        NCBI_THROW!(CFileException, eMemoryMap, [b"CMemoryFile: Cannot memory map file '", &self.m_file_name[..], b"':", &errmsg].concat());
    }

    fn x_verify(&self) -> Result<(), CException> {
        if !self.m_ptr.is_null() {
            return Ok(());
        }
        NCBI_THROW!(CFileException, eMemoryMap, "CMemoryFile: File is not mapped");
    }
}

impl Drop for CMemoryFile {
    fn drop(&mut self) {
        self.m_segments.clear();
        if self.m_h_map != kInvalidHandle {
            unsafe { libc::close(self.m_h_map) };
        }
    }
}

/// `CFileIO::CreateTemporary(dir, prefix, eDoNotRemove)` and `Close`: creates an empty file and returns its path.
fn s_create_temporary(dir: &string, prefix: &[u8]) -> Result<string, CException> {
    static s_Count: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(0);
    let mut x_dir = dir.clone();
    if x_dir.is_empty() {
        // Get application specific temporary directory name
        x_dir = CDir::get_app_tmp_dir();
    }
    if !x_dir.is_empty() {
        x_dir = CDirEntry::add_trailing_path_separator(&x_dir);
    }
    let tid = unsafe { libc::pthread_self() } as u32;
    let count = s_Count.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    let x_prefix = STR!(prefix, std::process::id().to_string(), count.to_string(), tid.to_string());
    let pattern = STR!(x_dir, x_prefix, "XXXXXX");
    if pattern.len() > libc::PATH_MAX as usize {
        NCBI_THROW!(CFileException, eFileIO, STR!("Pattern too long '", pattern, "'"));
    }
    let mut pathname = pattern.clone();
    pathname.push(0);
    let handle = unsafe { libc::mkstemp(pathname.as_mut_ptr().cast()) };
    if handle == -1 {
        NCBI_THROW!(CFileException, eFileIO, STR!("mkstemp() failed for '", pattern, "': ", s_strerror()));
    }
    unsafe { libc::close(handle) };
    pathname.pop();
    Ok(pathname)
}

/// What to do if a file already exists, or a stream is already open
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EIfExists {
    /// You can make call of AsInputFile/AsOutputFile only once, on each following call throws CFileException exception.
    eIfExists_Throw,
    /// Delete previous stream and return reference to new object.
    eIfExists_Reset,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ERemoveMode {
    /// Remove file on destruction
    eRemove,
    /// Do not remove file on destruction
    eNoRemove,
}

/// A stream whose file couldn't be opened
struct SNoFile;
impl std::io::Read for SNoFile {
    fn read(&mut self, _: &mut [u8]) -> std::io::Result<usize> {
        Err(std::io::ErrorKind::NotFound.into())
    }
}
impl std::io::Write for SNoFile {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::ErrorKind::NotFound.into())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Err(std::io::ErrorKind::NotFound.into())
    }
}

/// Define class to generate temporary file name, and stream classes that use it. The input stream belongs to the caller.
pub struct CTmpFile {
    m_FileName: string,
    m_RemoveOnDestruction: ERemoveMode,
    m_InFile: bool,
    m_OutFile: Option<CNcbiOstream>,
}

impl CTmpFile {
    /// Generate temporary file with unique name.
    pub fn new(remove_file: ERemoveMode) -> Result<Self, CException> {
        let file_name = s_create_temporary(&string::new(), b"")?;
        if file_name.is_empty() {
            NCBI_THROW!(CFileException, eTmpFile, "Cannot generate temporary file name");
        }
        Ok(Self::from_name(&file_name, remove_file))
    }

    /// Use given file name for the temporary file.
    pub fn from_name(file_name: &string, remove_file: ERemoveMode) -> Self {
        CTmpFile { m_FileName: file_name.clone(), m_RemoveOnDestruction: remove_file, m_InFile: false, m_OutFile: None }
    }

    /// Return used file name
    pub fn get_file_name(&self) -> &string {
        &self.m_FileName
    }

    /// Create I/O stream on the base of our file.
    pub fn as_input_file(&mut self, if_exists: EIfExists) -> Result<CNcbiIstream, CException> {
        if self.m_InFile && if_exists == EIfExists::eIfExists_Throw {
            NCBI_THROW!(CFileException, eTmpFile, "AsInputFile() is already called");
        }
        self.m_InFile = true;
        Ok(match std::fs::File::open(std::ffi::OsStr::from_bytes(&self.m_FileName)) {
            Ok(f) => CNcbiIstream::from_file(f),
            Err(_) => CNcbiIstream::new(Box::new(SNoFile)),
        })
    }

    pub fn as_output_file(&mut self, if_exists: EIfExists) -> Result<CNcbiOstream, CException> {
        if self.m_OutFile.is_some() && if_exists == EIfExists::eIfExists_Throw {
            NCBI_THROW!(CFileException, eTmpFile, "AsOutputFile() is already called");
        }
        let out = match std::fs::File::create(std::ffi::OsStr::from_bytes(&self.m_FileName)) {
            Ok(f) => CNcbiOstream::new(Box::new(f)),
            Err(_) => CNcbiOstream::new(Box::new(SNoFile)),
        };
        self.m_OutFile = Some(out.clone());
        Ok(out)
    }
}

impl Drop for CTmpFile {
    fn drop(&mut self) {
        if let Some(out) = self.m_OutFile.take() {
            out.flush();
        }
        if self.m_RemoveOnDestruction == ERemoveMode::eRemove {
            let _ = std::fs::remove_file(std::ffi::OsStr::from_bytes(&self.m_FileName));
        }
    }
}
