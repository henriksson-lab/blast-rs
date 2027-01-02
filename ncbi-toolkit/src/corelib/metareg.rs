//! corelib/metareg: finding and loading of configuration files.
//!
//! Left out: the cache of files that were loaded, which only saves reading them again, reloading, and other search paths.
use crate::c_compat::path_of_bytes;
use super::ncbi_param::get_env;
use super::ncbiapp::CNcbiApplicationAPI;
use super::ncbiexpt::CException;
use super::ncbifile::{CDir, CDirEntry, CFile, eFollowLinks, eIgnoreLinks};
use super::ncbireg::{CCompoundRWRegistry, s_read_file};
use super::string;
use crate::{NCBI_THROW, STR};
use super::platform;
use std::sync::OnceLock;

/// `CMetaRegistry::ENameStyle`; `eName_RcOrIni` is `eName_DotRc` here
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ENameStyle {
    /// Name is used as is
    eName_AsIs,
    /// Try adding .ini, also with extensions of the name taken away
    eName_Ini,
    /// Transform into .NAMErc
    eName_DotRc,
}
pub use ENameStyle::*;

/// The directory of a path, with the slash
pub(super) fn s_dir(path: &[u8]) -> string {
    path[..path.iter().rposition(|&c| c == b'/').map_or(0, |i| i + 1)].to_vec()
}

/// `CMetaRegistry::GetDefaultSearchPath`. `program`: whether the directory of the program is known
fn get_default_search_path(program: bool) -> Vec<string> {
    let mut path: Vec<string> = Vec::new();
    let mut path_tail = Vec::new();
    if let Some(cfg_path) = std::env::var_os("NCBI_CONFIG_PATH") {
        path = cfg_path.as_encoded_bytes().split(|c| b":;".contains(c)).map(|s| s.to_vec()).collect();
        let Some(it) = path.iter().position(|p| p.is_empty()) else { return path };
        path_tail = path.split_off(it);
    }
    if std::env::var_os("NCBI_DONT_USE_LOCAL_CONFIG").is_none() {
        path.push(b".".to_vec());
        path.push(get_env(b"HOME"));
    }
    path.push(get_env(b"NCBI"));
    path.push(b"/etc".to_vec());
    // the directory of the program, and that of the file behind its link
    if program {
        let argv0 = std::env::args_os().next().map(|x| x.into_encoded_bytes()).unwrap_or_default();
        let (exe, real) = CNcbiApplicationAPI::find_program_executable_path(&argv0);
        let (dir, dir2) = (s_dir(&exe), s_dir(&real));
        if dir != dir2 {
            path.push(dir);
            path.push(dir2);
        } else {
            path.push(dir);
        }
    }
    path.extend(path_tail);
    path.retain(|p| !p.is_empty());
    path
}

/// `CMetaRegistry::m_SearchPath`
static m_SearchPath: OnceLock<Vec<string>> = OnceLock::new();

/// The original loads the file of `NCBI_CONFIG_OVERRIDES` before the application knows its arguments. If this is the first one, the
/// directory of the program isn't searched, for later files as well.
pub(super) fn init_without_program() {
    m_SearchPath.get_or_init(|| get_default_search_path(false));
}

/// `CMetaRegistry::x_FindRegistry`; empty if there is no such file. A relative name is looked up in `path` first, if there is one.
pub fn find_registry(name: &[u8], style: ENameStyle, path: &[u8]) -> string {
    if !path.is_empty() && !CDirEntry::is_absolute_path(name) {
        let result = find_registry(&CDirEntry::concat_path(path, name), style, b"");
        if !result.is_empty() {
            return result;
        }
    }

    let (dir, base, ext) = CDirEntry::split_path(name);
    if dir.is_empty() {
        for it in m_SearchPath.get_or_init(|| get_default_search_path(true)) {
            let result = find_registry(&CDirEntry::make_path(it, name, b""), style, b"");
            if !result.is_empty() {
                return result;
            }
        }
        return string::new();
    }
    match style {
        eName_AsIs => {
            if CFile::new(&name.to_vec()).exists() {
                let abs_name = if CDirEntry::is_absolute_path(name) { name.to_vec() } else { STR!(CDir::get_cwd(), "/", name) };
                let result = CDirEntry::normalize_path(&abs_name, eIgnoreLinks).unwrap_or_default();
                // IsIdentical
                let id = |path: &[u8]| {
                    let path = path_of_bytes(path);
                    std::fs::metadata(&path).ok().and_then(|x| platform::file_id(&path, &x))
                };
                return if id(name) == id(&result) { result } else { CDirEntry::normalize_path(&abs_name, eFollowLinks).unwrap_or_default() };
            }
            string::new()
        }
        eName_Ini => {
            let mut name2 = name.to_vec();
            loop {
                let result = find_registry(&STR!(name2, ".ini"), eName_AsIs, b"");
                if !result.is_empty() {
                    return result;
                }
                let (_, base, ext) = CDirEntry::split_path(&name2);
                if ext.is_empty() {
                    return string::new();
                }
                name2 = CDirEntry::make_path(&dir, &base, b"");
            }
        }
        eName_DotRc => find_registry(&STR!(CDirEntry::make_path(&dir, &STR!(".", base), &ext), "rc"), eName_AsIs, b""),
    }
}

/// Files can have bases that have bases. The original never ends if a file is among its own.
const kMaxDepth: usize = 100;

/// `CMetaRegistry::Load` into `registry`: the path of the file, none if it isn't found or can't be opened. `just_core`: without base
/// registries (`fJustCore`). After an error the registry has what was read before.
pub(super) fn load(registry: &mut CCompoundRWRegistry, name: &[u8], style: ENameStyle, just_core: bool, path: &[u8], depth: usize) -> Result<Option<string>, CException> {
    if depth > kMaxDepth {
        NCBI_THROW!(CException, eUnknown, STR!("Registry file \"", name, "\" is one of its own base registries"));
    }
    let actual_name = find_registry(name, style, path);
    if actual_name.is_empty() {
        return Ok(None);
    }
    // SEntry::Reload
    if !s_read_file(&mut registry.m_MainRegistry, &actual_name)? {
        return Ok(None);
    }
    if !just_core {
        registry.load_base_registries(&s_dir(&actual_name), depth)?;
    }
    Ok(Some(actual_name))
}
