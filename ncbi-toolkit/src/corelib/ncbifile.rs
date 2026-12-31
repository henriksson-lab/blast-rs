//! corelib/ncbifile: file names, file sizes, searching for files and memory-mapped files. Unix only.
//!
//! `Rename` doesn't copy between file systems: it is only used within one directory.
use super::ncbidiag::*;
use super::ncbiexpt::{CException, strerror};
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
/// `fDefaultDirUser`, `fDefaultDirGroup` and `fDefaultDirOther`
const kDefaultDirMode: u32 = 0o755;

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

/// `CDirEntry::TCopyFlags`. The flags of the original that are not here are not ported.
pub type TCopyFlags = u32;
pub const fCF_Overwrite: TCopyFlags = 1 << 1;
pub const fCF_FollowLinks: TCopyFlags = 1 << 8;
/// Preserve owner/group
pub const fCF_PreserveOwner: TCopyFlags = 1 << 10;
/// Preserve permissions/attributes
pub const fCF_PreservePerm: TCopyFlags = 1 << 11;
/// Preserve date/times
pub const fCF_PreserveTime: TCopyFlags = 1 << 12;
pub const fCF_PreserveAll: TCopyFlags = fCF_PreserveOwner | fCF_PreservePerm | fCF_PreserveTime;

/// Copy date/time, owner and permissions of a file.
fn s_copy_attrs(from: &string, to: &string, flags: TCopyFlags) -> bool {
    let (Ok(from), Ok(to)) = (CString::new(&from[..]), CString::new(&to[..])) else { return false };
    unsafe {
        let mut st: libc::stat = std::mem::zeroed();
        if libc::lstat(from.as_ptr(), &mut st) != 0 {
            return false;
        }

        // Date/time.
        // Set time before chmod() call, because on some platforms setting time can affect file mode also.
        if flags & fCF_PreserveTime != 0 {
            let tvp = [
                libc::timeval { tv_sec: st.st_atime, tv_usec: (st.st_atime_nsec / 1000) as _ },
                libc::timeval { tv_sec: st.st_mtime, tv_usec: (st.st_mtime_nsec / 1000) as _ },
            ];
            if libc::lutimes(to.as_ptr(), tvp.as_ptr()) != 0 {
                return false;
            }
        }

        // Owner.
        if flags & fCF_PreserveOwner != 0 {
            // Changing the ownership will probably fail, unless we're root. The setuid/gid bits can be cleared by OS. If chown()
            // fails, strip the setuid/gid bits.
            if libc::chown(to.as_ptr(), st.st_uid, st.st_gid) != 0 {
                if std::io::Error::last_os_error().raw_os_error() != Some(libc::EPERM) {
                    return false;
                }
                st.st_mode &= !(libc::S_ISUID | libc::S_ISGID);
            }
        }

        // Permissions
        if flags & fCF_PreservePerm != 0 && libc::chmod(to.as_ptr(), st.st_mode) != 0 {
            return false;
        }
    }
    true
}

/// Copy file "src" to "dst"
fn s_copy_file(src: &string, dst: &string) -> std::io::Result<()> {
    use std::io::{ErrorKind, Read, Write};
    use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
    let mut fs = std::fs::File::open(OsStr::from_bytes(src))?;
    let st = fs.metadata()?;
    let mut fd = std::fs::OpenOptions::new().write(true).create(true).truncate(true).mode(st.mode() & 0o777).open(OsStr::from_bytes(dst))?;

    // Copy files. (`kDefaultBufferSize`, but not more than the size of a bigger file)
    let buf_size = if 3 * 4096 >= st.len() { 4096 } else { st.len().min(64 * 1024) as usize };
    let mut buf = vec![0; buf_size];
    loop {
        let n_read = match fs.read(&mut buf) {
            Ok(0) => return Ok(()),
            Ok(n) => n,
            Err(e) if e.kind() == ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        // Write to the output file
        fd.write_all(&buf[..n_read])?;
    }
}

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

    /// `CDirEntry::Reset(path)`: the path that an entry made from `path` has
    pub fn entry_path(path: &string) -> string {
        if path[..] == [DIR_SEPARATOR] { path.clone() } else { Self::delete_trailing_path_separator(path) }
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

    /// `CDirEntry(path).GetName()`: base name with its extension
    pub fn get_name(path: &[u8]) -> string {
        let (_, title, ext) = Self::split_path(path);
        STR!(title, ext)
    }

    /// Concatenate two parts of the path for the current OS.
    pub fn concat_path(first: &[u8], second: &[u8]) -> string {
        // Prepare first part of path
        let mut path = Self::add_trailing_path_separator(NStr::truncate_spaces(first));
        // Remove leading separator in "second" part
        let mut part = NStr::truncate_spaces(second);
        if !path.is_empty() && part.first() == Some(&DIR_SEPARATOR) {
            part = &part[1..];
        }
        // Add second part
        path.extend_from_slice(part);
        path
    }

    /// `CreateAbsolutePath(path)`: a relative one is relative to the current directory.
    pub fn create_absolute_path(path: &string) -> Result<string, CException> {
        if Self::is_absolute_path(path) {
            return Self::normalize_path(path, eIgnoreLinks);
        }
        let result = Self::concat_path(&CDir::get_cwd(), path);
        Self::normalize_path(&result, eIgnoreLinks)
    }

    /// `CDirEntry(path).GetDir()`: the current directory for a name without one
    pub fn get_dir(path: &[u8]) -> string {
        let dir = Self::split_path(path).0;
        if dir.is_empty() && !path.is_empty() {
            return STR!(DIR_CURRENT, [DIR_SEPARATOR]);
        }
        dir
    }

    /// `CDirEntry(path).GetType(follow)`; None is `eUnknown`: no such entry
    fn x_get_type(path: &string, follow: bool) -> Option<std::fs::FileType> {
        let path = OsStr::from_bytes(path);
        let meta = if follow { std::fs::metadata(path) } else { std::fs::symlink_metadata(path) };
        meta.ok().map(|m| m.file_type())
    }

    /// `CDirEntry(path).Exists()`
    pub fn exists(path: &string) -> bool {
        Self::x_get_type(path, true).is_some()
    }

    /// `DereferenceLink()`
    pub fn dereference_link(path: &string) -> Result<string, CException> {
        let mut path = path.clone();
        let mut prev = string::new();
        while Self::x_get_type(&path, false).is_some_and(|t| t.is_symlink()) {
            let name = std::fs::read_link(OsStr::from_bytes(&path)).map_or(string::new(), |p| p.into_os_string().into_vec());
            if name.is_empty() || name == prev {
                return Ok(path);
            }
            prev = name.clone();
            path = if Self::is_absolute_path(&name) { name } else { Self::normalize_path(&Self::make_path(&Self::get_dir(&path), &name, b""), eIgnoreLinks)? };
        }
        Ok(path)
    }

    /// `DereferencePath()`: the links in all parts of the path
    pub fn dereference_path(path: &string) -> Result<string, CException> {
        Self::normalize_path(&Self::s_dereference_path(path), eIgnoreLinks)
    }

    fn s_dereference_path(path: &string) -> string {
        // Dereference each path components starting from last one: DereferenceLink(eNotNormalizePath)
        let mut path = path.clone();
        let mut prev = string::new();
        while Self::x_get_type(&path, false).is_some_and(|t| t.is_symlink()) {
            let name = std::fs::read_link(OsStr::from_bytes(&path)).map_or(string::new(), |p| p.into_os_string().into_vec());
            if name.is_empty() || name == prev {
                break;
            }
            prev = name.clone();
            path = if Self::is_absolute_path(&name) { name } else { Self::make_path(&Self::get_dir(&path), &name, b"") };
        }
        // Get dir and file names
        let Some(pos) = path.iter().rposition(|c| *c == DIR_SEPARATOR) else { return path };
        if pos == 0 {
            return path;
        }
        // Dereference path one level up, and create new path
        Self::make_path(&Self::s_dereference_path(&path[..pos].to_vec()), &path[pos + 1..], b"")
    }

    /// `CDirEntry(src).Copy(dst, flags)`. Whether it worked. Only files can be copied: for a directory or a link that isn't
    /// followed it is false, where the original copies those also.
    pub fn copy(src: &string, dst: &string, flags: TCopyFlags) -> Result<bool, CException> {
        // Dereference link if specified
        let follow = flags & fCF_FollowLinks != 0;
        match Self::x_get_type(src, follow) {
            Some(t) if t.is_file() => CFile::new(src).copy(dst, flags),
            _ => Ok(false),
        }
    }

    /// `CDirEntry(src).Rename(dst, fRF_Overwrite)`. Whether it worked.
    pub fn rename_overwrite(src: &string, dst: &string) -> bool {
        let (src, dst) = (std::path::Path::new(OsStr::from_bytes(src)), std::path::Path::new(OsStr::from_bytes(dst)));
        // The source entry must exists
        let Ok(src_type) = std::fs::symlink_metadata(src).map(|st| st.file_type()) else { return false };

        // Try to "move" to the destination: if it does not exist, atomically
        if src_type.is_file() && std::fs::hard_link(src, dst).is_ok() && std::fs::remove_file(src).is_ok() {
            return true;
        }
        // Rename only if destination is not a directory
        if std::fs::metadata(dst).is_ok() {
            let _ = std::fs::remove_file(dst);
        }
        if std::fs::metadata(dst).is_ok() {
            return false;
        }
        std::fs::rename(src, dst).is_ok()
    }

    /// `CDirEntry(path).CheckAccess(fWrite)`
    pub fn check_write_access(path: &string) -> bool {
        let Ok(path) = CString::new(&path[..]) else { return false };
        unsafe { libc::access(path.as_ptr(), libc::F_OK | libc::W_OK) == 0 }
    }
}

pub type TFindFiles = i32;
pub const fFF_File: TFindFiles = 1 << 0;
pub const fFF_Dir: TFindFiles = 1 << 1;
pub const fFF_All: TFindFiles = fFF_File | fFF_Dir;
pub const fFF_Recursive: TFindFiles = 1 << 2;
pub const fFF_Nocase: TFindFiles = 1 << 3;

fn s_matches_masks(name: &[u8], masks: &[string], flags: TFindFiles) -> bool {
    masks.is_empty() || masks.iter().any(|mask| NStr::matches_mask(name, mask, flags & fFF_Nocase != 0))
}

/// Find files in the specified directory: calls `find_func` with the path of each entry, in the order of the directory.
pub fn find_files_in_dir(dir: &string, masks: &[string], masks_subdir: &[string], find_func: &mut dyn FnMut(&string), mut flags: TFindFiles) {
    let find_type = flags & fFF_All;
    if find_type == 0 {
        flags |= fFF_All;
    }
    let Ok(contents) = std::fs::read_dir(OsStr::from_bytes(if dir.is_empty() { DIR_CURRENT } else { dir })) else { return };
    let path = CDirEntry::add_trailing_path_separator(dir);
    let names: Vec<string> = contents.map_while(|e| e.ok()).map(|e| e.file_name().into_vec()).collect();

    for name in names {
        let entry = CDirEntry::make_path(&path, &name, b"");
        let mut entry_type = fFF_Dir | fFF_File;
        if s_matches_masks(&name, masks, flags) {
            if find_type != (fFF_Dir | fFF_File) {
                entry_type = if CDir::exists(&entry) { fFF_Dir } else { fFF_File };
            }
            if entry_type & find_type != 0 {
                find_func(&entry);
            }
        }
        if flags & fFF_Recursive != 0 && entry_type & fFF_Dir != 0 && s_matches_masks(&name, masks_subdir, flags) && (entry_type == fFF_Dir || CDir::exists(&entry)) {
            find_files_in_dir(&entry, masks, masks_subdir, find_func, flags);
        }
    }
}

fn x_glob(path: &string, parts: &[string], next: usize, result: &mut Vec<string>, flags: TFindFiles) {
    let masks = [parts[next].clone()];
    let last = next + 1 == parts.len();
    let mut ff = flags;
    if !last {
        ff &= !(fFF_File | fFF_Recursive);
        ff |= fFF_Dir;
    }
    let mut found = Vec::new();
    find_files_in_dir(path, &masks, &[], &mut |entry| found.push(entry.clone()), ff);
    if last {
        result.append(&mut found);
    } else if !found.is_empty() {
        for it in &found {
            x_glob(&CDirEntry::add_trailing_path_separator(it), parts, next + 1, result, flags);
        }
    } else {
        x_glob(&CDirEntry::add_trailing_path_separator(&STR!(path, masks[0])), parts, next + 1, result, flags);
    }
}

/// `FindFiles(pattern, result, flags)`: any part of the path may have wildcards.
pub fn find_files(pattern: &string, result: &mut Vec<string>, mut flags: TFindFiles) -> Result<(), CException> {
    if flags & fFF_All == 0 {
        flags |= fFF_All;
    }
    let abs_path = CDirEntry::create_absolute_path(pattern)?;
    let search_path = vec![DIR_SEPARATOR];
    let mut parts = Vec::new();
    NStr::split(&abs_path, &[DIR_SEPARATOR], &mut parts, NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate)?;
    if parts.is_empty() {
        return Ok(());
    }
    x_glob(&search_path, &parts, 0, result, flags);
    Ok(())
}

fn s_dir_create(path: &[u8]) -> bool {
    use std::os::unix::fs::PermissionsExt;
    let path = OsStr::from_bytes(path);
    if let Err(e) = std::fs::create_dir(path) {
        // An error other than that it exists; or that isn't a directory
        return e.kind() == std::io::ErrorKind::AlreadyExists && std::fs::metadata(path).is_ok_and(|st| st.is_dir());
    }
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(kDefaultDirMode)).is_ok()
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

    /// `CDir(path).CreatePath()`: the directory and what is missing above it, with the default access rights whatever
    /// the umask is.
    pub fn create_path(path: &string) -> Result<bool, CException> {
        if path.is_empty() {
            return Ok(false);
        }
        let mut path = CDirEntry::create_absolute_path(path)?;
        if path.is_empty() {
            return Ok(false);
        }
        // Path has the trailing separator
        if path.last() == Some(&DIR_SEPARATOR) {
            path.pop();
        }

        // Find existing part of the path.
        let mut tmp = &path[..];
        let mut missed_parts = VecDeque::new();
        while !tmp.is_empty() && std::fs::metadata(OsStr::from_bytes(tmp)).is_err() {
            let Some(pos) = tmp.iter().rposition(|c| *c == DIR_SEPARATOR) else { break };
            missed_parts.push_front(&tmp[pos + 1..]);
            tmp = &tmp[..pos];
        }
        if missed_parts.is_empty() {
            return Ok(s_dir_create(&path));
        }
        // Create missed subdirectories
        let mut p = tmp.to_vec();
        for i in missed_parts {
            p.push(DIR_SEPARATOR);
            p.extend_from_slice(i);
            if !s_dir_create(&p) {
                return Ok(false);
            }
        }
        Ok(true)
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

    pub fn get_path(&self) -> &string {
        &self.m_path
    }

    /// Base name with extension
    pub fn get_name(&self) -> string {
        CDirEntry::get_name(&self.m_path)
    }

    /// `Copy(newname, flags)`: whether it worked
    pub fn copy(&self, newname: &string, flags: TCopyFlags) -> Result<bool, CException> {
        let mut src = self.m_path.clone();
        let mut dst = newname.clone();

        // Dereference links
        if flags & fCF_FollowLinks != 0 {
            src = CDirEntry::dereference_link(&src)?;
            dst = CDirEntry::dereference_link(&dst)?;
        }
        // The source file must exists
        if !CDirEntry::x_get_type(&src, false).is_some_and(|t| t.is_file()) {
            return Ok(false);
        }

        // If destination exists...
        if CDirEntry::x_get_type(&dst, false).is_some() {
            // check on copying file into yourself.
            use std::os::unix::fs::MetadataExt;
            let stat = |path: &string| std::fs::symlink_metadata(OsStr::from_bytes(path)).ok().map(|m| (m.dev(), m.ino()));
            if stat(&src).is_some_and(|s| Some(s) == stat(&dst)) {
                return Ok(false);
            }
            // Can overwrite entry?
            if flags & fCF_Overwrite == 0 {
                return Ok(false);
            }
        }

        // Copy
        if s_copy_file(&src, &dst).is_err() {
            CFile::new(&dst).remove();
            return Ok(false);
        }

        // Preserve attributes
        if flags & fCF_PreserveAll != 0 && !s_copy_attrs(&src, &dst, flags) {
            return Ok(false);
        }
        Ok(true)
    }

    /// `Remove()`: whether it worked
    pub fn remove(&self) -> bool {
        let Ok(path) = CString::new(&self.m_path[..]) else { return false };
        unsafe { libc::remove(path.as_ptr()) == 0 }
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

    /// Not in the original: the mapped part, empty if there is none.
    pub fn get_data(&self) -> &[u8] {
        match self.m_segments.get(&(self.m_ptr as usize)) {
            // Safety: the segment is mapped for reading until it is taken out of the map, which needs `&mut self`
            Some(seg) if !self.m_ptr.is_null() => unsafe { std::slice::from_raw_parts(self.m_ptr, seg.m_length) },
            _ => &[],
        }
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

    /// `MemMapAdvise(ptr, eMMA_Sequential)`: expect sequential page references
    pub fn mem_map_advise_sequential(&self) -> bool {
        let Some(segment) = self.m_segments.get(&(self.m_ptr as usize)) else { return false };
        unsafe { libc::madvise(segment.m_data_ptr_real.cast(), segment.m_length_real, libc::MADV_SEQUENTIAL) == 0 }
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

/// `CFileReader::New(filename)`: "-" is the standard input.
pub fn file_reader_new(filename: &string) -> Result<CNcbiIstream, CException> {
    if filename == b"-" {
        return Ok(CNcbiIstream::cin());
    }
    match std::fs::File::open(OsStr::from_bytes(filename)) {
        Ok(f) => Ok(CNcbiIstream::from_file(f)),
        Err(e) => {
            let errno = e.raw_os_error().unwrap_or(0);
            let msg = STR!("Cannot open file '", filename, "': ", strerror(errno));
            Err(CException::new(file!(), line!(), "CFileErrnoException", CFileException::eFileIO, msg).code_string("eInvalid").errno(errno))
        }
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
