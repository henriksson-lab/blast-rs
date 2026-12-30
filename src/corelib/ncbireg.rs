//! corelib/ncbireg, env_reg: the configuration of an application, from the environment, its own file and `.ncbirc`, the files
//! that these inherit from, and the one that `NCBI_CONFIG_OVERRIDES` names; if that isn't valid, it is an error, where the original
//! terminates, like a file that inherits from itself. See `metareg` for where the files are.
//!
//! Left out: writing, comments, reloading, and names that differ only in case.
use super::ncbi_param::get_env;
use super::ncbidiag::{eDiag_Critical, eDiag_Warning, err_post, err_post_x};
use super::ncbiexpt::CException;
use super::metareg::{self, ENameStyle::*};
use super::ncbistr::{CStringException, NStr};
use super::ncbistre::{CNcbiIstream, EEncodingForm::*, get_text_encoding_form, ncbi_getline_delims, read_into_utf8};
use super::string;
use crate::{NCBI_THROW, NCBI_THROW2, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::os::unix::ffi::OsStrExt;
use std::sync::atomic::{AtomicBool, Ordering::*};

const Corelib_Reg: i32 = 110;

/// `CRegistryException`
pub struct CRegistryException;

impl CRegistryException {
    /// Section error
    pub const eSection: i32 = 0;
    /// Entry error
    pub const eEntry: i32 = 1;
    /// Value error
    pub const eValue: i32 = 2;
}

/// `CMemoryRegistry`: section -> entry -> value. Section and entry names ignore case.
pub(super) type CMemoryRegistry = BTreeMap<string, BTreeMap<string, string>>;

fn s_find<'a>(reg: &'a CMemoryRegistry, section: &[u8], name: &[u8]) -> Option<&'a string> {
    reg.get(&section.to_ascii_lowercase())?.get(&name.to_ascii_lowercase())
}

/// The registries that `.Inherits` of a registry names, the first one has the highest priority
#[derive(Default)]
struct SBases {
    m_BaseRegNames: BTreeSet<string>,
    m_Bases: Vec<CCompoundRWRegistry>,
}

impl SBases {
    fn leaves(&self) -> impl Iterator<Item = &CMemoryRegistry> {
        self.m_Bases.iter().flat_map(|x| x.leaves())
    }

    /// `CCompoundRWRegistry::LoadBaseRegistries`. `inherits`: the values of all registries there are, in the order of priority
    fn load(&mut self, inherits: &[u8], path: &[u8], depth: usize) -> Result<(), CException> {
        let mut bases = vec![];
        for it in s_split_quoted(inherits)? {
            if self.m_BaseRegNames.contains(&it) {
                continue;
            }
            let mut registry = CCompoundRWRegistry::default();
            let mut found = None;
            if !it.ends_with(b".ini") {
                found = metareg::load(&mut registry, &it, eName_Ini, false, path, depth + 1)?;
            }
            if found.is_none() {
                found = metareg::load(&mut registry, &it, eName_AsIs, false, path, depth + 1)?;
            }
            if found.is_some() {
                self.m_BaseRegNames.insert(it);
                bases.push(registry);
            } else {
                err_post(eDiag_Critical, &STR!("Base registry ", it, " absent or unreadable"));
            }
        }
        self.m_Bases.extend(bases);
        Ok(())
    }
}

/// `NStr::Split(s, ", ", names, fSplit_CanSingleQuote | fSplit_MergeDelimiters | fSplit_Truncate)`
fn s_split_quoted(s: &[u8]) -> Result<Vec<string>, CException> {
    let mut names = vec![];
    let mut name = None::<string>;
    let mut quote_pos = None;
    let mut it = s.iter().enumerate().peekable();
    while let Some((pos, &c)) = it.next() {
        match c {
            // a doubled quote is one literal occurrence
            b'\'' if quote_pos.is_some() && it.next_if(|x| *x.1 == b'\'').is_some() => name.get_or_insert_default().push(c),
            b'\'' => {
                quote_pos = if quote_pos.is_some() { None } else { Some(pos) };
                name.get_or_insert_default();
            }
            b',' | b' ' if quote_pos.is_none() => names.extend(name.take()),
            _ => name.get_or_insert_default().push(c),
        }
    }
    if let Some(pos) = quote_pos {
        NCBI_THROW2!(CStringException, eFormat, "Unbalanced '", pos);
    }
    names.extend(name);
    Ok(names)
}

/// `CCompoundRWRegistry`: a file and the ones it inherits from
#[derive(Default)]
pub(super) struct CCompoundRWRegistry {
    pub(super) m_MainRegistry: CMemoryRegistry,
    m_Bases: SBases,
}

impl CCompoundRWRegistry {
    /// In the order of priority
    fn leaves(&self) -> Box<dyn Iterator<Item = &CMemoryRegistry> + '_> {
        Box::new(std::iter::once(&self.m_MainRegistry).chain(self.m_Bases.leaves()))
    }

    fn x_find(&self, section: &[u8], name: &[u8]) -> Option<&string> {
        self.leaves().find_map(|r| s_find(r, section, name))
    }

    pub(super) fn load_base_registries(&mut self, path: &[u8], depth: usize) -> Result<(), CException> {
        let mut s = string::new();
        // the main one is also the first of `m_AllRegistries`
        for it in std::iter::repeat_n(s_find(&self.m_MainRegistry, b"NCBI", b".Inherits"), 2).chain(self.m_Bases.m_Bases.iter().map(|x| x.x_find(b"NCBI", b".Inherits"))) {
            s.push(b',');
            s.extend(it.into_iter().flatten());
        }
        self.m_Bases.load(&s, path, depth)
    }
}

/// `CNcbiRegistry`. An entry that was set comes first, then one of the environment, of the overrides, of the application's file,
/// of its bases, and of `.ncbirc`.
#[derive(Default)]
pub struct CNcbiRegistry {
    m_MainRegistry: CMemoryRegistry,
    m_OverrideRegistry: CCompoundRWRegistry,
    m_FileRegistry: CMemoryRegistry,
    m_Bases: SBases,
    m_SysRegistry: CCompoundRWRegistry,
}

/// `CEnvironmentRegistry::x_Get`: `NCBI_CONFIG__section__name`
fn s_get_env(section: &[u8], name: &[u8]) -> Option<string> {
    let mut var_name = match name.strip_prefix(b".") {
        Some(name) => STR!("NCBI_CONFIG_", name, "__", section),
        None => STR!("NCBI_CONFIG__", section, "__", name),
    };
    for (c, by) in [(".", "_DOT_"), ("-", "_HYPHEN_"), ("/", "_SLASH_"), (" ", "_SPACE_")] {
        var_name = NStr::replace(&var_name, c.as_bytes(), by.as_bytes());
    }
    let get = |n: &[u8]| std::env::var_os(std::ffi::OsStr::from_bytes(n)).map(|v| v.as_bytes().to_vec());
    get(&var_name).or_else(|| get(&var_name.to_ascii_uppercase()))
}

fn s_identify_substitution(s: &[u8]) -> Option<u8> {
    match s {
        b"DOT" => Some(b'.'),
        b"HYPHEN" => Some(b'-'),
        b"SLASH" => Some(b'/'),
        b"SPACE" => Some(b' '),
        _ => None,
    }
}

/// `CNcbiEnvRegMapper::EnvToReg()`: the section and the name of a variable
fn s_env_to_reg(env_in: &[u8]) -> Option<(string, string)> {
    const kPrefix: &[u8] = b"NCBI_CONFIG_";
    let kPrefixLen = kPrefix.len();
    if env_in.len() <= kPrefixLen || !env_in.starts_with(kPrefix) {
        return None;
    }
    let v: Vec<&[u8]> = env_in.split(|&c| c == b'_').collect();
    let mut env = string::with_capacity(env_in.len());
    for (i, it) in v.iter().enumerate() {
        let is_last = i + 1 == v.len();
        match s_identify_substitution(it) {
            Some(c) if !is_last && env.last() == Some(&b'_') => *env.last_mut().unwrap() = c,
            _ => {
                env.extend_from_slice(it);
                if !is_last {
                    env.push(b'_');
                }
            }
        }
    }
    // Make an offset until the first symbol that could be section name (alphanumeric character)
    let section_start_pos = (kPrefixLen..env.len()).find(|&i| env[i].is_ascii_alphanumeric()).unwrap_or(env.len());
    let from = section_start_pos + 1;
    let uu_pos = from + env.get(from..)?.windows(2).position(|w| w == b"__")?;
    if uu_pos == env.len() - 2 {
        return None;
    }
    // Parse section and entry names from the variable
    Some(if env[kPrefixLen] == b'_' {
        // regular entry
        (env[kPrefixLen + 1..uu_pos].to_vec(), env[uu_pos + 2..].to_vec())
    } else {
        (env[uu_pos + 2..].to_vec(), STR!(".", &env[kPrefixLen..uu_pos]))
    })
}

fn s_is_name_section(str: &[u8]) -> bool {
    !str.is_empty() && str.iter().all(|&c| c.is_ascii_alphanumeric() || b"_-./".contains(&c))
}

/// Whether the character before `pos` is a backslash that isn't itself escaped
fn s_backslashed(s: &[u8], pos: usize) -> bool {
    s[..pos].iter().rev().take_while(|&&c| c == b'\\').count() % 2 == 1
}

fn s_getline_eol(is: &mut CNcbiIstream, str: &mut string) -> bool {
    ncbi_getline_delims(is, str, if cfg!(target_os = "macos") { b"\r\n" } else { b"\n" });
    !is.fail()
}

/// `IRWRegistry::x_Read`
fn s_read(reg: &mut CMemoryRegistry, is: &mut CNcbiIstream) -> Result<(), CException> {
    let mut str = string::new();
    let mut section = string::new();
    let mut line = 0;
    while s_getline_eol(is, &mut str) {
        line += 1;
        let trimmed = NStr::truncate_spaces(&str);
        match trimmed.first() {
            // empty lines and comments
            None | Some(b'#' | b';') => {}
            Some(b'[') => {
                let beg = str.iter().position(|&c| c == b'[').unwrap() + 1;
                let Some(len) = str.get(beg + 1..).and_then(|s| s.iter().position(|&c| c == b']')) else {
                    NCBI_THROW2!(CRegistryException, eSection, STR!("Invalid registry section (']' is missing): `", str, "'"), line);
                };
                section = NStr::truncate_spaces(&str[beg..beg + 1 + len]).to_vec();
                if section.is_empty() {
                    NCBI_THROW2!(CRegistryException, eSection, STR!("Unnamed registry section: `", str, "'"), line);
                } else if !s_is_name_section(&section) {
                    NCBI_THROW2!(CRegistryException, eSection, STR!("Invalid registry section name: `", str, "'"), line);
                }
            }
            Some(_) => {
                let (name, value, ok) = NStr::split_in_two(&str, b"=");
                if !ok {
                    NCBI_THROW2!(CRegistryException, eEntry, STR!("Invalid registry entry format: '", str, "'"), line);
                }
                let name = NStr::truncate_spaces(name).to_vec();
                if !s_is_name_section(&name) {
                    NCBI_THROW2!(CRegistryException, eEntry, STR!("Invalid registry entry name: '", str, "'"), line);
                }
                let mut value = NStr::truncate_spaces(value).to_vec();
                let mut cont = string::new();
                // read continuation lines, if any
                while s_backslashed(&value, value.len()) && s_getline_eol(is, &mut cont) {
                    line += 1;
                    *value.last_mut().unwrap() = b'\n';
                    value.extend_from_slice(NStr::truncate_spaces(&cont));
                    str.push(b'n'); // for presentation in exceptions
                    str.extend_from_slice(&cont);
                }

                // Historically, " may appear unescaped at the beginning, end, both, or neither.
                let (mut beg, mut end) = (0, value.len());
                for pos in (0..value.len()).filter(|&pos| value[pos] == b'"') {
                    if pos >= end {
                        break;
                    }
                    if s_backslashed(&value, pos) {
                        continue;
                    } else if pos == beg {
                        beg += 1;
                    } else if pos == end - 1 {
                        end -= 1;
                    } else {
                        NCBI_THROW2!(CRegistryException, eValue, STR!("Single(unescaped) '\"' in the middle of registry value: '", str, "'"), line);
                    }
                }
                let Ok(mut value) = NStr::parse_escapes(&value[beg..end.max(beg)]) else {
                    NCBI_THROW2!(CRegistryException, eValue, STR!("Badly placed '\\' in the registry value: '", str, "'"), line);
                };
                let entries = reg.entry(section.to_ascii_lowercase()).or_default();
                let old_value = entries.get(&name.to_ascii_lowercase()).filter(|x| !x.is_empty());
                let mut found = old_value.is_some();
                if section.eq_ignore_ascii_case(b"NCBI") && name.eq_ignore_ascii_case(b".Inherits") && let Some(old_value) = old_value {
                    value.push(b' ');
                    value.extend_from_slice(old_value);
                    found = false;
                }
                entries.insert(name.to_ascii_lowercase(), value);
                if found {
                    let msg = STR!("Found multiple [", section, "] ", name, " settings; using the one from line ", line.to_string());
                    err_post_x(Corelib_Reg, 8, eDiag_Warning, &msg);
                }
            }
        }
    }
    Ok(())
}

impl CNcbiRegistry {
    /// `x_Init`
    pub fn new() -> Result<Self, CException> {
        let mut r = CNcbiRegistry::default();
        let override_path = get_env(b"NCBI_CONFIG_OVERRIDES");
        if !override_path.is_empty() {
            metareg::init_without_program();
            let found = metareg::load(&mut r.m_OverrideRegistry, &override_path, eName_AsIs, false, b"", 0)?;
            static posted: AtomicBool = AtomicBool::new(false);
            if found.is_none() && !posted.swap(true, Relaxed) {
                err_post(eDiag_Warning, &STR!("NCBI_CONFIG_OVERRIDES names nonexistent file ", override_path));
            }
        }
        Ok(r)
    }

    /// `CNcbiRegistry(is)` for this file
    pub fn from_file(path: &string) -> Result<Self, CException> {
        let mut r = Self::new()?;
        s_read_file(&mut r.m_FileRegistry, path)?;
        r.load_base_registries(b"")?;
        Ok(r)
    }

    pub fn set(&mut self, section: &[u8], name: &[u8], value: &[u8]) {
        self.m_MainRegistry.entry(section.to_ascii_lowercase()).or_default().insert(name.to_ascii_lowercase(), value.to_vec());
    }

    /// All but the environment, in two parts: it comes between them
    fn x_leaves(&self) -> [Vec<&CMemoryRegistry>; 2] {
        let mut rest: Vec<_> = self.m_OverrideRegistry.leaves().collect();
        rest.push(&self.m_FileRegistry);
        rest.extend(self.m_Bases.leaves());
        rest.extend(self.m_SysRegistry.leaves());
        [vec![&self.m_MainRegistry], rest]
    }

    fn x_find(&self, section: &[u8], name: &[u8]) -> Option<string> {
        let [first, rest] = self.x_leaves();
        let find = |x: Vec<&CMemoryRegistry>| x.into_iter().find_map(|r| s_find(r, section, name).cloned());
        find(first).or_else(|| s_get_env(section, name)).or_else(|| find(rest))
    }

    /// Empty if missing.
    pub fn get(&self, section: &[u8], name: &[u8]) -> string {
        self.x_find(section, name).unwrap_or_default()
    }

    pub fn has_entry(&self, section: &[u8], name: &[u8]) -> bool {
        self.x_find(section, name).is_some()
    }

    /// `x_Enumerate()`: names in lower case, in order. An entry with an empty value isn't listed for the file it is in (`fCountCleared`).
    fn x_enumerate(&self, section: Option<&[u8]>) -> Vec<string> {
        let mut names = BTreeSet::new();
        for r in self.x_leaves().into_iter().flatten() {
            match section {
                None => names.extend(r.keys().cloned()),
                Some(section) => {
                    names.extend(r.get(&section.to_ascii_lowercase()).into_iter().flatten().filter(|(_, value)| !value.is_empty()).map(|(name, _)| name.clone()))
                }
            }
        }
        for (var, _) in std::env::vars_os() {
            if let Some((parsed_section, parsed_name)) = s_env_to_reg(var.as_bytes()) {
                match section {
                    None => _ = names.insert(parsed_section.to_ascii_lowercase()),
                    Some(section) if section.eq_ignore_ascii_case(&parsed_section) => _ = names.insert(parsed_name.to_ascii_lowercase()),
                    Some(_) => {}
                }
            }
        }
        names.into_iter().collect()
    }

    pub fn enumerate_sections(&self) -> Vec<string> {
        self.x_enumerate(None)
    }

    pub fn enumerate_entries(&self, section: &[u8]) -> Vec<string> {
        self.x_enumerate(Some(section))
    }

    fn load_base_registries(&mut self, path: &[u8]) -> Result<(), CException> {
        let main = s_find(&self.m_MainRegistry, b"NCBI", b".Inherits").cloned().unwrap_or_default();
        let mut s = STR!(main, ",", main, ",", s_get_env(b"NCBI", b".Inherits").unwrap_or_default());
        let file = s_find(&self.m_FileRegistry, b"NCBI", b".Inherits");
        let compounds = self.m_Bases.m_Bases.iter().chain([&self.m_SysRegistry]);
        let rest = [self.m_OverrideRegistry.x_find(b"NCBI", b".Inherits")].into_iter();
        for it in rest.chain([file]).chain(compounds.map(|x| x.x_find(b"NCBI", b".Inherits"))).chain([file]) {
            s.push(b',');
            s.extend(it.into_iter().flatten());
        }
        self.m_Bases.load(&s, path, 0)
    }

    /// `CMetaRegistry::Load` into this registry: the application's own file, and `.ncbirc`. Returns the path of the first, none if it
    /// isn't found or can't be opened.
    pub(super) fn load(&mut self, name: &[u8], style: metareg::ENameStyle) -> Result<Option<string>, CException> {
        let mut reg = CCompoundRWRegistry::default();
        let Some(actual_name) = metareg::load(&mut reg, name, style, true, b"", 0)? else { return Ok(None) };
        self.m_FileRegistry = reg.m_MainRegistry;
        self.include_ncbirc_if_allowed(true);
        self.load_base_registries(&metareg::s_dir(&actual_name))?;
        Ok(Some(actual_name))
    }

    /// `IncludeNcbircIfAllowed`. `just_core`: the files that it inherits from become those of this registry later
    pub fn include_ncbirc_if_allowed(&mut self, just_core: bool) {
        if std::env::var_os("NCBI_DONT_USE_NCBIRC").is_some() || self.has_entry(b"NCBI", b"DONT_USE_NCBIRC") {
            return;
        }
        if let Err(e) = metareg::load(&mut self.m_SysRegistry, b"ncbi", eName_DotRc, just_core, b"", 0) {
            err_post_x(Corelib_Reg, 6, eDiag_Critical, &STR!("CNcbiRegistry: Syntax error in system-wide configuration file: ", e.what()));
        }
    }
}

/// `IRWRegistry::Read` of a file; false if it can't be opened
pub(super) fn s_read_file(reg: &mut CMemoryRegistry, path: &string) -> Result<bool, CException> {
    let Ok(f) = std::fs::File::open(std::ffi::OsStr::from_bytes(path)) else { return Ok(false) };
    let mut is = CNcbiIstream::new(Box::new(f));
    let ef = get_text_encoding_form(&mut is);
    if matches!(ef, eEncodingForm_Utf16Native | eEncodingForm_Utf16Foreign) {
        let s = read_into_utf8(&mut is, ef);
        is = CNcbiIstream::from_string(s);
    }
    s_read(reg, &mut is)?;
    Ok(true)
}
