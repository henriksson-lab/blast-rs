//! objtools/blast/seqdb_reader/seqdbalias: alias files, the tree they form and what they say
//! about a database.
//!
//! `CSeqDB_MaxLengthWalker`, which the original doesn't use, is left out.
use super::r#impl::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::r#impl::seqdbgeneral::*;
use super::r#impl::seqdbvol::CSeqDBVol;
use super::seqdbcommon::*;
use super::seqdbfilter::{CSeqDB_AliasMask, CSeqDB_FilterTree, EMaskType, TFilters};
use super::seqdbvolset::CSeqDBVolSet;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CDir, CDirEntry, CFile, eFollowLinks};
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbiutil::std_list_sort;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};
use std::cell::{Cell, UnsafeCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// Type of set of values as found in a config file.
type TVarList = BTreeMap<string, string>;

/// Collects a value over the tree of alias files. If a node has the key, its value is added and
/// what is below it is not looked at; else volumes give theirs.
pub trait CSeqDB_AliasWalker {
    /// The name of the key in alias files
    fn get_file_key(&self) -> &'static [u8];
    /// Collect data from a volume
    fn accumulate(&mut self, vol: &CSeqDBVol);
    /// Collect data from an alias file
    fn add_string(&mut self, value: &string) -> Result<(), CException>;
}

/// Looks at all values of alias files; `explore` returns true if it needs nothing from below.
pub trait CSeqDB_AliasExplorer {
    fn accumulate(&mut self, vol: &CSeqDBVol);
    fn explore(&mut self, vars: &BTreeMap<string, string>) -> bool;
}

/// The alias files being read, to find those that name each other.
type CSeqDBAliasStack = Vec<string>;

/// Combined alias files (`index.alx`) and a cache of path lookups.
pub struct CSeqDBAliasSets {
    m_atlas: &'static CSeqDBAtlas,
    /// For each combined file the contents of its alias files, by name
    m_groups: BTreeMap<string, BTreeMap<string, string>>,
    /// Resolved paths by database name; empty if not found
    m_path_lookup: BTreeMap<string, string>,
}

impl CSeqDBAliasSets {
    pub fn new(atlas: &'static CSeqDBAtlas) -> Self {
        CSeqDBAliasSets { m_atlas: atlas, m_groups: BTreeMap::new(), m_path_lookup: BTreeMap::new() }
    }

    /// Resolve a path that has its extension.
    fn find_blast_db_path_exact(&mut self, dbname: &CSeqDB_Path) -> Result<Option<CSeqDB_Path>, CException> {
        Ok(self.x_find_blast_db_path(dbname.get_path_s(), b'-', true)?.map(|s| CSeqDB_Path::new(&s)))
    }

    /// Resolve a database name without extension.
    fn find_blast_db_path(&mut self, dbname: &CSeqDB_BasePath, dbtype: u8) -> Result<Option<CSeqDB_BasePath>, CException> {
        Ok(self.x_find_blast_db_path(dbname.get_base_path_s(), dbtype, false)?.map(|s| CSeqDB_BasePath::new(&s)))
    }

    fn x_find_blast_db_path(&mut self, dbname: &string, dbtype: u8, exact: bool) -> Result<Option<string>, CException> {
        let resolved = match self.m_path_lookup.get(dbname) {
            Some(r) => r.clone(),
            None => {
                let r = unsafe { seq_db_find_blast_db_path(dbname, dbtype, None, exact, self.m_atlas)? };
                self.m_path_lookup.insert(dbname.clone(), r.clone());
                r
            }
        };
        Ok(if resolved.is_empty() { None } else { Some(resolved) })
    }

    /// Find an alias file in a combined file: its virtual path.
    pub fn find_alias_path(&mut self, dbpath: &CSeqDB_Path) -> Result<Option<CSeqDB_Path>, CException> {
        let (aset_path, alias_fname) = Self::x_db_to_index_name(dbpath);

        // Unfortunately, not all systems have a directory search; so the combined file is
        // looked for along the search path.

        let Some(resolved_aset) = self.find_blast_db_path_exact(&aset_path)? else {
            return Ok(None);
        };

        // Check for the specific alias file.

        let afpath = unsafe { CSeqDB_Path::from_dir_file_sub(&resolved_aset.find_dir_name(), &alias_fname.get_file_name_sub()) };

        if self.read_alias_file(&afpath)?.is_none() {
            return Ok(None);
        }
        Ok(Some(afpath))
    }

    /// The path of the combined file that an alias file would be in, and its name there.
    fn x_db_to_index_name(dbpath: &CSeqDB_Path) -> (CSeqDB_Path, CSeqDB_FileName) {
        unsafe {
            // Remove the extension

            let mut index_path = CSeqDB_Path::new(&string::new());
            index_path.replace_filename(dbpath, &CSeqDB_Substring::from_string(kSeqDBGroupAliasFileName));

            // Get filename

            let mut alias_fname = CSeqDB_FileName::new(&string::new());
            alias_fname.assign(&dbpath.find_file_name());
            (index_path, alias_fname)
        }
    }

    fn x_read_alias_set_file(&mut self, aset_path: &CSeqDB_Path) -> Result<(), CException> {
        let key = b"ALIAS_FILE";

        let lease = CSeqDBFileMemMap::from_filename(self.m_atlas, aset_path.get_path_s())?;
        let mut length: TIndx = 0;
        self.m_atlas.get_file_size_l(aset_path.get_path_s(), &mut length);
        let bp = lease.get_file_data_ptr(0);
        let data = if bp.is_null() { &[][..] } else { unsafe { std::slice::from_raw_parts(bp, length as usize) } };

        // Offsets are stored as a series of start/end pairs, with the end of file added at the
        // end to simplify processing.

        let mut offsets = Vec::new();
        s_seq_db_find_offsets(data, key, &mut offsets);

        if offsets.len() > 2 {
            let last_start = offsets.len() - 2;
            let (mut name, mut value) = (string::new(), string::new());

            let group = self.m_groups.entry(aset_path.get_path_s().clone()).or_default();

            for i in (0..last_start).step_by(2) {
                // Get filename from ALIAS_FILE lines.

                s_seq_db_read_line(&data[offsets[i]..offsets[i + 1]], &mut name, &mut value);

                if name != key || value.is_empty() {
                    let msg = STR!("Alias set file: syntax error near offset ", offsets[i].to_string(), ".");
                    NCBI_THROW!(CSeqDBException, eFileErr, msg);
                }

                // Dump contents of the virtual file into the group map

                group.insert(value.clone(), data[offsets[i + 1]..offsets[i + 2]].to_vec());
            }
        }
        Ok(())
    }

    /// Get the contents of an alias file that is in a combined file.
    pub fn read_alias_file(&mut self, dbpath: &CSeqDB_Path) -> Result<Option<&string>, CException> {
        // Compute name of combined alias file.

        let (aset_path, alias_fname) = Self::x_db_to_index_name(dbpath);

        // Check whether we already have this combined alias file.

        if !self.m_groups.contains_key(aset_path.get_path_s()) {
            if !self.m_atlas.does_file_exist_path(&aset_path) {
                return Ok(None);
            }
            self.x_read_alias_set_file(&aset_path)?;
        }

        // Alias set file is read, now check if we have an entry for this path.

        let group = self.m_groups.entry(aset_path.get_path_s().clone()).or_default();
        Ok(group.get(alias_fname.get_file_name_s()).filter(|file_data| !file_data.is_empty()))
    }
}

/// Parse a name-value pair.
pub(crate) fn s_seq_db_read_line(mut line: &[u8], name: &mut string, value: &mut string) {
    name.clear();
    value.clear();

    let is_space = |c: &u8| *c == b' ' || *c == b'\t';

    // If first nonspace char is '#', line is a comment, so skip.
    if line.first() == Some(&b'#') {
        return;
    }

    // Find name
    let spacep = line.iter().position(is_space).unwrap_or(line.len());
    s_seq_db_quick_assign(name, &line[..spacep]);

    // Find value
    line = &line[spacep..];
    while line.first().is_some_and(is_space) {
        line = &line[1..];
    }

    // Strip spaces, tabs from end
    while line.last().is_some_and(is_space) {
        line = &line[..line.len() - 1];
    }
    s_seq_db_quick_assign(value, line);

    for c in value {
        if *c == b'\t' {
            *c = b' ';
        }
    }
}

/// Find the lines that start with a key, after spaces: where the key is and where the line ends.
/// The length of the data is added at the end.
fn s_seq_db_find_offsets(data: &[u8], key: &[u8], offsets: &mut Vec<usize>) {
    let keylen = key.len();
    let last_keyp = data.len().saturating_sub(keylen);

    let mut p = 0;
    while p < last_keyp {
        if data[p..].starts_with(key) {
            // First, look back for a start-of-line.

            let mut found = true;
            for c in data[..p].iter().rev() {
                if SEQDB_ISEOL(*c) {
                    break;
                }
                if *c != b' ' && *c != b'\t' {
                    // Non-comment, non-space character before the key
                    found = false;
                    break;
                }
            }

            if found {
                // Push back start and end of the line
                offsets.push(p);

                let mut p2 = p + keylen;
                while p2 < data.len() && !SEQDB_ISEOL(data[p2]) {
                    p2 += 1;
                }
                offsets.push(p2);

                p = p2;
            }
        }
        p += 1;
    }
    offsets.push(data.len());
}

/// `NormalizePath(dir_name) + '/' + base_name`: a name with symbolic links followed.
unsafe fn s_normal_name(dir_name: &CSeqDB_Substring, base_name: &CSeqDB_Substring) -> Result<string, CException> {
    Ok(STR!(CDirEntry::normalize_path(&dir_name.as_slice().to_vec(), eFollowLinks)?, [CDirEntry::get_path_separator()], base_name.as_slice()))
}

/// Volumes are in the order of `SeqDB_CompareVolume`.
fn s_sort_volumes(vols: &mut Vec<string>) {
    std_list_sort(vols, &mut |a, b| unsafe { seq_db_compare_volume(a, b) });
}

/// A node of the tree of alias files. The top node stands for the names that the user gave.
pub struct CSeqDBAliasNode {
    m_atlas: &'static CSeqDBAtlas,
    /// The common prefix for the DB paths.
    m_dbpath: CSeqDB_DirName,
    /// List of name/value pairs from this alias file.
    m_values: TVarList,
    /// List of volume names associated with this alias file.
    m_vol_names: Vec<CSeqDB_BasePath>,
    /// List of sub-nodes contained by this node.
    m_sub_nodes: Vec<CSeqDBAliasNode>,
    /// Filename of this alias file.
    m_this_name: CSeqDB_Path,
    /// Tokenized version of DBLIST.
    m_dblist: Vec<CSeqDB_BasePath>,
    /// Has GI mask list? Of use at the top only.
    m_has_gi_mask: bool,
    /// Skip local DB search if a path is specified.
    m_skip_local: Vec<bool>,
    /// Lists that restrict this node.
    m_node_masks: TFilters,
    /// Resolve symbolic links?
    m_expand_links: bool,
}

impl CSeqDBAliasNode {
    fn x_blank(atlas: &'static CSeqDBAtlas, dbpath: CSeqDB_DirName, this_name: CSeqDB_Path, expand_links: bool) -> Self {
        CSeqDBAliasNode {
            m_atlas: atlas,
            m_dbpath: dbpath,
            m_values: TVarList::new(),
            m_vol_names: Vec::new(),
            m_sub_nodes: Vec::new(),
            m_this_name: this_name,
            m_dblist: Vec::new(),
            m_has_gi_mask: false,
            m_skip_local: Vec::new(),
            m_node_masks: TFilters::new(),
            m_expand_links: expand_links,
        }
    }

    /// The top node.
    pub fn new(atlas: &'static CSeqDBAtlas, dbname_list: &string, prot_nucl: u8, alias_sets: &mut CSeqDBAliasSets, expand_links: bool) -> Result<Self, CException> {
        let mut node = Self::x_blank(atlas, CSeqDB_DirName::new(&b".".to_vec()), CSeqDB_Path::new(&b"-".to_vec()), expand_links);
        node.m_has_gi_mask = true;

        node.m_values.insert(b"DBLIST".to_vec(), dbname_list.clone());

        node.x_tokenize(dbname_list);

        if node.m_dblist.len() != 1 {
            node.m_has_gi_mask = false;
        }

        node.x_resolve_names(prot_nucl, alias_sets)?;

        let mut recurse = CSeqDBAliasStack::new();
        node.x_expand_aliases(&CSeqDB_BasePath::new(&b"-".to_vec()), prot_nucl, &mut recurse, alias_sets)?;
        debug_assert!(recurse.is_empty());

        if node.m_has_gi_mask && (node.m_sub_nodes.len() != 1 || !node.m_sub_nodes[0].m_values.contains_key(&b"MASKLIST"[..])) {
            node.m_has_gi_mask = false;
        }
        Ok(node)
    }

    /// The node of an alias file.
    fn x_new_sub_node(
        atlas: &'static CSeqDBAtlas,
        dbpath: CSeqDB_DirName,
        dbname: &CSeqDB_BaseName,
        prot_nucl: u8,
        recurse: &mut CSeqDBAliasStack,
        alias_sets: &mut CSeqDBAliasSets,
        expand_links: bool,
    ) -> Result<Self, CException> {
        let this_name = unsafe { CSeqDB_Path::from_dir_base_ext(&dbpath, dbname, prot_nucl, b'a', b'l') };
        let mut node = Self::x_blank(atlas, dbpath, this_name, expand_links);
        recurse.push(node.m_this_name.get_path_s().clone());

        node.x_read_values(alias_sets)?;
        let dblist = node.m_values.entry(b"DBLIST".to_vec()).or_default().clone();
        node.x_tokenize(&dblist);

        let basepath = unsafe { CSeqDB_BasePath::from_substring(&node.m_this_name.find_base_path()) };

        node.x_expand_aliases(&basepath, prot_nucl, recurse, alias_sets)?;

        recurse.pop();
        Ok(node)
    }

    fn x_tokenize(&mut self, dbnames: &string) {
        let mut dbs = Vec::new();
        seq_db_split_quoted(dbnames, &mut dbs, false);

        self.m_dblist.clear();
        self.m_skip_local = vec![false; dbs.len()];

        for db in &dbs {
            let mut path = unsafe { CSeqDB_BasePath::from_substring(db) };
            path.fix_delimiters();
            self.m_dblist.push(path);
        }
    }

    /// Find the databases that the user named along the search path.
    fn x_resolve_names(&mut self, prot_nucl: u8, alias_sets: &mut CSeqDBAliasSets) -> Result<(), CException> {
        self.m_dbpath = CSeqDB_DirName::new(&b".".to_vec());

        for i in 0..self.m_dblist.len() {
            // skip local DB search if a path is specified
            if self.m_dblist[i].get_base_path_s().contains(&CDirEntry::get_path_separator()) {
                self.m_skip_local[i] = true;
            }

            let db_path = CSeqDB_Path::from_base_path_ext(&self.m_dblist[i], prot_nucl, b'a', b'l');

            let mut resolved_path = alias_sets.find_alias_path(&db_path)?;
            if resolved_path.is_none() {
                let base = unsafe { CSeqDB_BasePath::from_substring(&db_path.find_base_path()) };

                // If the path is an alias (.?al) or index (.?in) file, use it.

                if let Some(resolved_bp) = alias_sets.find_blast_db_path(&base, prot_nucl)? {
                    resolved_path = Some(CSeqDB_Path::from_base_path_ext(&resolved_bp, prot_nucl, b'a', b'l'));
                }
            }

            let Some(resolved_path) = resolved_path else {
                let p_or_n = match prot_nucl {
                    b'p' => "protein",
                    b'n' => "nucleotide",
                    _ => {
                        let msg = STR!("SeqDB: Internal error: bad sequence type for database [", self.m_dblist[i].get_base_path_s(), "]");
                        NCBI_THROW!(CSeqDBException, eFileErr, msg);
                    }
                };

                // Do over (to get the search path)

                let mut search_path = string::new();
                let input_path = unsafe { db_path.find_base_path().as_slice().to_vec() };

                unsafe { seq_db_find_blast_db_path(&input_path, prot_nucl, Some(&mut search_path), false, self.m_atlas)? };

                let msg = STR!(
                    "No alias or index file found for ",
                    p_or_n,
                    " database [",
                    self.m_dblist[i].get_base_path_s(),
                    "] in search path [",
                    search_path,
                    "]. Please verify the spelling of the BLAST database and its molecule type."
                );
                NCBI_THROW!(CSeqDBException, eFileErr, msg);
            };

            unsafe {
                if self.m_expand_links {
                    // Expand symbolic links
                    let name = s_normal_name(&resolved_path.find_dir_name(), &resolved_path.find_base_name())?;
                    self.m_dblist[i].assign_string(&name);
                } else {
                    self.m_dblist[i].assign(&resolved_path.find_base_path());
                }
            }
        }

        if self.m_dblist.is_empty() {
            return Ok(());
        }

        // Everything from here depends on m_DBList[0] existing.

        // Find the length of the common prefix, up to a delimiter. The original first reduces
        // it by one: the whole of a name is never the prefix.

        let first = self.m_dblist[0].get_base_path_s().clone();
        let mut common = self.m_dblist.iter().map(|db| db.get_base_path_s().len()).min().unwrap().saturating_sub(1);

        for db in &self.m_dblist[1..] {
            while common != 0 && first[..common] != db.get_base_path_s()[..common] {
                common -= 1;
            }
        }

        // Back off to the last delimiter

        while common != 0 && first[common - 1] != CDirEntry::get_path_separator() {
            common -= 1;
        }

        if common > 1 {
            // Factor out common path components.

            unsafe { self.m_dbpath.assign(&CSeqDB_Substring::from_string(&first[..common])) };

            for db in &mut self.m_dblist {
                let sub = db.get_base_path_s()[common..].to_vec();
                db.assign_string(&sub);
            }
        }
        Ok(())
    }

    /// Read the alias file, from a combined file if that has it.
    fn x_read_values(&mut self, alias_sets: &mut CSeqDBAliasSets) -> Result<(), CException> {
        let path = self.m_this_name.get_path_s();
        let lease = CSeqDBFileMemMap::from_filename(self.m_atlas, path)?;

        let data = match alias_sets.read_alias_file(&self.m_this_name)? {
            Some(file_data) => &file_data[..],
            None => {
                let mut length: TIndx = 0;
                self.m_atlas.get_file_size_l(path, &mut length);
                let bp = lease.get_file_data_ptr(0);
                if bp.is_null() { &[][..] } else { unsafe { std::slice::from_raw_parts(bp, length as usize) } }
            }
        };

        let (mut name_s, mut value_s) = (string::new(), string::new());

        // Lines end at any line end character; empty ones are skipped.
        for mut line in data.split(|c| SEQDB_ISEOL(*c)) {
            // Skip spaces
            while line.first() == Some(&b' ') {
                line = &line[1..];
            }

            // Non-empty line, so read it.
            if !line.is_empty() {
                s_seq_db_read_line(line, &mut name_s, &mut value_s);

                if !name_s.is_empty() {
                    // Store in this nodes' dictionary.
                    self.m_values.insert(name_s.clone(), value_s.clone());
                }
            }
        }
        Ok(())
    }

    fn x_append_sub_node(&mut self, node_path: &CSeqDB_BasePath, prot_nucl: u8, recurse: &mut CSeqDBAliasStack, alias_sets: &mut CSeqDBAliasSets) -> Result<(), CException> {
        let (dirname, basename) =
            unsafe { (CSeqDB_DirName::from_substring(&node_path.find_dir_name()), CSeqDB_BaseName::from_substring(&node_path.find_base_name())) };

        let subnode = Self::x_new_sub_node(self.m_atlas, dirname, &basename, prot_nucl, recurse, alias_sets, self.m_expand_links)?;

        self.m_sub_nodes.push(subnode);
        Ok(())
    }

    /// Add a volume, unless the node has it.
    fn x_add_volume(&mut self, path: &CSeqDB_BasePath) -> Result<(), CException> {
        let normal_name = if self.m_expand_links { unsafe { s_normal_name(&path.find_dir_name(), &path.find_base_name())? } } else { path.get_base_path_s().clone() };

        if !self.m_vol_names.iter().any(|v| *v.get_base_path_s() == normal_name) {
            self.m_vol_names.push(CSeqDB_BasePath::new(&normal_name));
        }
        Ok(())
    }

    /// Sort the names of this node into volumes and alias files, and read those.
    fn x_expand_aliases(&mut self, this_name: &CSeqDB_BasePath, prot_nucl: u8, recurse: &mut CSeqDBAliasStack, alias_sets: &mut CSeqDBAliasSets) -> Result<(), CException> {
        if self.m_dblist.is_empty() {
            let situation = if this_name.get_base_path_s() == b"-" {
                b"passed to CSeqDB::CSeqDB().".to_vec()
            } else {
                STR!("found in alias file [", this_name.get_base_path_s(), "].")
            };
            NCBI_THROW!(CSeqDBException, eArgErr, STR!("No database names were ", situation));
        }

        for i in 0..self.m_dblist.len() {
            // If the base name of the alias file is also listed in "dblist", it is assumed to
            // refer to a volume instead of to itself.

            let refers_to_self = unsafe { self.m_dblist[i].find_dir_name().empty() && self.m_dblist[i].find_base_name().eq(&this_name.find_base_name()) };
            if refers_to_self {
                self.x_add_volume(this_name)?;
                continue;
            }

            // Join the "current" directory (the one this file is in) and the name.

            let base = unsafe { CSeqDB_BasePath::from_dir_base_path(&self.m_dbpath, &self.m_dblist[i]) };
            let new_db_path = CSeqDB_Path::from_base_path_ext(&base, prot_nucl, b'a', b'l');

            if recurse.contains(new_db_path.get_path_s()) {
                NCBI_THROW!(CSeqDBException, eFileErr, "Illegal configuration: DB alias files are mutually recursive.");
            }

            // If we find the new name in the combined alias file or one of the individual ones,
            // build a subnode.

            if alias_sets.find_alias_path(&new_db_path)?.is_some() || self.m_atlas.does_file_exist_path(&new_db_path) {
                self.x_append_sub_node(&base, prot_nucl, recurse, alias_sets)?;
                continue;
            }

            // If the name is not found as an alias, look for a volume: first in the working
            // directory, unless the user gave a path.

            let mut bp = None;
            if !self.m_skip_local[i] {
                let local_base = unsafe {
                    CSeqDB_BasePath::from_dir_base_name(&CSeqDB_DirName::new(&CDir::get_cwd()), &CSeqDB_BaseName::from_substring(&self.m_dblist[i].find_base_name()))
                };
                let new_local_vol_path = CSeqDB_Path::from_base_path_ext(&local_base, prot_nucl, b'i', b'n');

                if self.m_atlas.does_file_exist_path(&new_local_vol_path) {
                    bp = Some(unsafe { CSeqDB_BasePath::from_substring(&new_local_vol_path.find_base_path()) });
                }
            }

            if bp.is_none() {
                let new_vol_path = CSeqDB_Path::from_base_path_ext(&base, prot_nucl, b'i', b'n');
                if self.m_atlas.does_file_exist_path(&new_vol_path) {
                    bp = Some(unsafe { CSeqDB_BasePath::from_substring(&new_db_path.find_base_path()) });
                }
            }

            if let Some(bp) = bp {
                self.x_add_volume(&bp)?;
                continue;
            }

            // Second, search along the search path.

            if let Some(result) = alias_sets.find_blast_db_path(&self.m_dblist[i], prot_nucl)? {
                let new_alias = CSeqDB_Path::from_base_path_ext(&result, prot_nucl, b'a', b'l');
                let new_volume = CSeqDB_Path::from_base_path_ext(&result, prot_nucl, b'i', b'n');

                if self.m_atlas.does_file_exist_path(&new_alias) {
                    self.x_append_sub_node(&result, prot_nucl, recurse, alias_sets)?;
                } else if self.m_atlas.does_file_exist_path(&new_volume) {
                    self.x_add_volume(&result)?;
                }
                continue;
            }

            let msg = STR!(
                "Could not find volume or alias file (",
                self.m_dblist[i].get_base_path_s(),
                ") referenced in alias file (",
                this_name.get_base_path_s(),
                ")."
            );
            NCBI_THROW!(CSeqDBException, eFileErr, msg);
        }
        Ok(())
    }

    /// Get the volumes of the database and, if `recursive`, the alias files. If not, the volumes
    /// named by the user's databases themselves, and the alias files that they name.
    pub fn find_volume_paths(&self, vols: &mut Vec<string>, alias: Option<&mut Vec<string>>, recursive: bool) {
        // We need to insure that a volume is not found twice; and we want them sorted.

        let mut volset = BTreeSet::new();
        let mut aliset = BTreeSet::new();

        if recursive {
            self.x_find_volume_paths(&mut volset, &mut aliset);
        } else {
            for path in &self.m_vol_names {
                volset.insert(path.get_base_path_s().clone());
            }
            for iter in &self.m_sub_nodes {
                for path in &iter.m_vol_names {
                    volset.insert(path.get_base_path_s().clone());
                }
                for sub in &iter.m_sub_nodes {
                    volset.insert(sub.m_this_name.get_path_s().clone());
                }
            }
        }

        *vols = volset.into_iter().collect();
        s_sort_volumes(vols);

        if let Some(alias) = alias {
            *alias = aliset.into_iter().collect();
            s_sort_volumes(alias);
        }
    }

    fn x_find_volume_paths(&self, vols: &mut BTreeSet<string>, alias: &mut BTreeSet<string>) {
        for iter in &self.m_vol_names {
            vols.insert(iter.get_base_path_s().clone());
        }

        if self.m_this_name.get_path_s() != b"-" {
            alias.insert(self.m_this_name.get_path_s().clone());
        }

        for iter in &self.m_sub_nodes {
            iter.x_find_volume_paths(vols, alias);
        }
    }

    pub fn walk_nodes(&self, walker: &mut impl CSeqDB_AliasWalker, volset: &CSeqDBVolSet) -> Result<(), CException> {
        if let Some(value) = self.m_values.get(walker.get_file_key()) {
            return walker.add_string(value);
        }

        for node in &self.m_sub_nodes {
            node.walk_nodes(walker, volset)?;
        }

        for volname in &self.m_vol_names {
            if let Some(vptr) = volset.get_vol_by_name(volname.get_base_path_s()) {
                walker.accumulate(vptr);
            }
        }
        Ok(())
    }

    pub fn explore_nodes(&self, explorer: &mut impl CSeqDB_AliasExplorer, volset: &CSeqDBVolSet) {
        if explorer.explore(&self.m_values) {
            return;
        }

        for node in &self.m_sub_nodes {
            node.explore_nodes(explorer, volset);
        }

        for volname in &self.m_vol_names {
            if let Some(vptr) = volset.get_vol_by_name(volname.get_base_path_s()) {
                explorer.accumulate(vptr);
            }
        }
    }

    pub fn get_title(&self, volset: &CSeqDBVolSet) -> Result<string, CException> {
        let mut walk = CSeqDB_TitleWalker { m_value: string::new() };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    pub fn get_min_length(&self, vols: &CSeqDBVolSet) -> Result<i32, CException> {
        let mut walk = CSeqDB_MinLengthWalker { m_value: i32::MAX };
        self.walk_nodes(&mut walk, vols)?;
        Ok(walk.m_value)
    }

    pub fn get_num_seqs(&self, vols: &CSeqDBVolSet) -> Result<i64, CException> {
        let mut walk = CSeqDB_NSeqsWalker { m_value: 0 };
        self.walk_nodes(&mut walk, vols)?;
        Ok(walk.m_value)
    }

    pub fn get_num_seqs_stats(&self, vols: &CSeqDBVolSet) -> Result<i64, CException> {
        let mut walk = CSeqDB_NSeqsStatsWalker { m_value: 0 };
        self.walk_nodes(&mut walk, vols)?;
        Ok(walk.m_value)
    }

    pub fn get_num_oids(&self, vols: &CSeqDBVolSet) -> Result<i64, CException> {
        let mut walk = CSeqDB_NOIDsWalker { m_value: 0 };
        self.walk_nodes(&mut walk, vols)?;
        Ok(walk.m_value)
    }

    pub fn get_total_length(&self, volset: &CSeqDBVolSet) -> Result<u64, CException> {
        let mut walk = CSeqDB_TotalLengthWalker { m_value: 0 };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    pub fn get_total_length_stats(&self, volset: &CSeqDBVolSet) -> Result<u64, CException> {
        let mut walk = CSeqDB_TotalLengthStatsWalker { m_value: 0 };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    pub fn get_volume_length(&self, volset: &CSeqDBVolSet) -> Result<u64, CException> {
        let mut walk = CSeqDB_VolumeLengthWalker { m_value: 0 };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    pub fn get_memb_bit(&self, volset: &CSeqDBVolSet) -> Result<i32, CException> {
        let mut walk = CSeqDB_MembBitWalker { m_value: 0 };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    pub fn need_totals_scan(&self, volset: &CSeqDBVolSet) -> bool {
        let mut explore = CSeqDB_IdListValuesTest { m_need_scan: false };
        self.explore_nodes(&mut explore, volset);
        explore.m_need_scan
    }

    pub fn get_oid_mask_type(&self, volset: &CSeqDBVolSet) -> Result<i32, CException> {
        let mut walk = CSeqDB_OidMaskTypeWalker { m_value: 0 };
        self.walk_nodes(&mut walk, volset)?;
        Ok(walk.m_value)
    }

    /// Add the titles that alias files don't have.
    pub fn complete_alias_file_values(&mut self, volset: &CSeqDBVolSet) -> Result<(), CException> {
        // First, have subnodes complete their values.

        for node in &mut self.m_sub_nodes {
            node.complete_alias_file_values(volset)?;
        }

        // If we don't have a title field, compute it.

        if !self.m_values.contains_key(&b"TITLE"[..]) {
            let title = self.get_title(volset)?;
            self.m_values.insert(b"TITLE".to_vec(), title);
        }
        Ok(())
    }

    pub fn get_alias_file_values(&self, afv: &mut TSeqDBAliasFileValues) {
        debug_assert!(self.m_this_name.valid());
        afv.entry(self.m_this_name.get_path_s().clone()).or_default().push(self.m_values.clone());

        for node in &self.m_sub_nodes {
            node.get_alias_file_values(afv);
        }
    }

    pub fn has_gi_mask(&self) -> bool {
        self.m_has_gi_mask
    }

    pub fn get_mask_list(&self, mask_list: &mut Vec<string>) {
        if !self.m_has_gi_mask {
            return;
        }
        mask_list.clear();
        let mut masks = Vec::new();
        unsafe { seq_db_split_quoted_temp(&self.m_sub_nodes[0].m_values[&b"MASKLIST"[..]], &mut masks, false) };
        mask_list.extend(masks.iter().map(|m| m.to_vec()));
    }

    pub fn build_filter_tree(&self, ftree: &mut CSeqDB_FilterTree) {
        ftree.set_name(self.m_this_name.get_path_s());
        ftree.add_filters(&self.m_node_masks);

        for node in &self.m_sub_nodes {
            let mut subtree = CSeqDB_FilterTree::new();
            node.build_filter_tree(&mut subtree);
            ftree.add_node(Arc::new(subtree));
        }

        for volname in &self.m_vol_names {
            ftree.add_volume(volname);
        }
    }

    /// A list file that is named in this alias file; there must be only one.
    fn x_single_list(&self, name: &string, what: &str) -> Result<CSeqDB_Path, CException> {
        if name.contains(&b' ') {
            let msg = STR!("Alias file (", self.m_dbpath.get_dir_name_s(), ") has multiple ", what, " lists (", name, ").");
            NCBI_THROW!(CSeqDBException, eFileErr, msg);
        }
        Ok(unsafe { CSeqDB_Path::from_dir_file(&self.m_dbpath, &CSeqDB_FileName::new(name)) })
    }

    /// Find what restricts this node and those below. `has_filters` is set if anything does.
    pub fn compute_masks(&mut self, has_filters: &mut bool) -> Result<(), CException> {
        if !self.m_node_masks.is_empty() {
            return Ok(());
        }

        let get = |key: &[u8]| self.m_values.get(key);
        let gil_iter = get(b"GILIST");
        let til_iter = get(b"TILIST");
        let sil_iter = get(b"SEQIDLIST");
        let oid_iter = get(b"OIDLIST");
        let f_oid_iter = get(b"FIRST_OID");
        let l_oid_iter = get(b"LAST_OID");
        let mbit_iter = get(b"MEMB_BIT");
        let taxid_iter = get(b"TAXIDLIST");
        let oid_mask_type_iter = get(b"OID_MASK_TYPE");

        if !self.m_dblist.is_empty() && [gil_iter, til_iter, sil_iter, oid_iter, f_oid_iter, l_oid_iter, mbit_iter, taxid_iter].iter().any(|i| i.is_some()) {
            *has_filters = true;

            let mut masks = TFilters::new();

            let mut first_oid = 0;
            let mut last_oid = i32::MAX;
            let mut has_range = false;

            if let Some(f_oid) = f_oid_iter {
                first_oid = NStr::string_to_uint(f_oid, 0, 10)? as i32;

                // Starting OID is 1-based.
                if first_oid != 0 {
                    first_oid -= 1;
                }

                has_range = true;
            }

            if let Some(l_oid) = l_oid_iter {
                // Ending OID is 1-based and inclusive: the same as zero-based and exclusive.
                last_oid = NStr::string_to_uint(l_oid, 0, 10)? as i32;
                has_range = true;
            }

            if has_range {
                masks.push(Arc::new(CSeqDB_AliasMask::from_range(first_oid, last_oid)));
            }

            if let Some(oid_list) = oid_iter {
                let lst = CSeqDB_FileName::new(oid_list);
                let mut lst_path = unsafe { CSeqDB_Path::from_dir_file(&self.m_dbpath, &lst) };
                if !CFile::new(lst_path.get_path_s()).exists() && !self.m_vol_names.is_empty() {
                    lst_path = unsafe { CSeqDB_Path::from_dir_file_sub(&self.m_vol_names[0].find_dir_name(), &lst.get_file_name_sub()) };
                }
                let mut oid_mask_type = 0;
                if let Some(t) = oid_mask_type_iter {
                    oid_mask_type = NStr::string_to_uint(t, 0, 10)? as i32;
                }
                masks.push(Arc::new(CSeqDB_AliasMask::from_file(EMaskType::eOidList, &lst_path, oid_mask_type)));
            }

            if let Some(gilname) = gil_iter {
                masks.push(Arc::new(CSeqDB_AliasMask::from_file(EMaskType::eGiList, &self.x_single_list(gilname, "GI")?, 0)));
            }

            if let Some(tilname) = til_iter {
                masks.push(Arc::new(CSeqDB_AliasMask::from_file(EMaskType::eTiList, &self.x_single_list(tilname, "TI")?, 0)));
            }

            if let Some(silname) = sil_iter {
                masks.push(Arc::new(CSeqDB_AliasMask::from_file(EMaskType::eSiList, &self.x_single_list(silname, "SEQID")?, 0)));
            }

            if let Some(mbit) = mbit_iter {
                masks.push(Arc::new(CSeqDB_AliasMask::from_mem_bit(NStr::string_to_uint(mbit, 0, 10)? as i32)));
            }

            if let Some(taxid_name) = taxid_iter {
                masks.push(Arc::new(CSeqDB_AliasMask::from_file(EMaskType::eTaxIdList, &self.x_single_list(taxid_name, "Tax ids")?, 0)));
            }

            self.m_node_masks = masks;
        }

        for sn in &mut self.m_sub_nodes {
            sn.compute_masks(has_filters)?;
        }
        Ok(())
    }
}

/// Finds the title: those of all volumes joined, where alias files have none.
struct CSeqDB_TitleWalker {
    m_value: string,
}

impl CSeqDB_AliasWalker for CSeqDB_TitleWalker {
    fn get_file_key(&self) -> &'static [u8] {
        b"TITLE"
    }
    fn accumulate(&mut self, vol: &CSeqDBVol) {
        seq_db_join_delim(&mut self.m_value, vol.get_title(), b"; ");
    }
    fn add_string(&mut self, value: &string) -> Result<(), CException> {
        seq_db_join_delim(&mut self.m_value, value, b"; ");
        Ok(())
    }
}

/// Finds the minimum sequence length.
struct CSeqDB_MinLengthWalker {
    m_value: i32,
}

impl CSeqDB_AliasWalker for CSeqDB_MinLengthWalker {
    fn get_file_key(&self) -> &'static [u8] {
        b"MIN_SEQ_LENGTH"
    }
    fn accumulate(&mut self, vol: &CSeqDBVol) {
        self.m_value = self.m_value.min(vol.get_min_length());
    }
    fn add_string(&mut self, value: &string) -> Result<(), CException> {
        self.m_value = self.m_value.min(NStr::string_to_uint(value, 0, 10)? as i32);
        Ok(())
    }
}

/// Walkers that add up a number; volumes' share is an expression, or nothing.
macro_rules! DEFINE_SUM_WALKER {
    ($(#[$doc:meta])* $name:ident, $type:ty, $key:literal, $parse:ident, |$vol:ident| $share:expr) => {
        $(#[$doc])*
        struct $name {
            m_value: $type,
        }

        impl CSeqDB_AliasWalker for $name {
            fn get_file_key(&self) -> &'static [u8] {
                $key
            }
            fn accumulate(&mut self, $vol: &CSeqDBVol) {
                self.m_value = self.m_value.wrapping_add($share);
            }
            fn add_string(&mut self, value: &string) -> Result<(), CException> {
                self.m_value = self.m_value.wrapping_add(NStr::$parse(value, 0, 10)?);
                Ok(())
            }
        }
    };
}

DEFINE_SUM_WALKER!(
    /// Finds the number of sequences.
    CSeqDB_NSeqsWalker, i64, b"NSEQ", string_to_int8, |vol| vol.get_num_oids() as i64
);
DEFINE_SUM_WALKER!(
    /// Finds the number of OIDs. The key never matches: alias files can't change this.
    CSeqDB_NOIDsWalker, i64, b" no key ", string_to_int8, |vol| vol.get_num_oids() as i64
);
DEFINE_SUM_WALKER!(
    /// Finds the number of sequences to use for statistics; 0 if alias files don't say.
    CSeqDB_NSeqsStatsWalker, i64, b"STATS_NSEQ", string_to_int8, |_vol| 0
);
DEFINE_SUM_WALKER!(
    /// Finds the total length.
    CSeqDB_TotalLengthWalker, u64, b"LENGTH", string_to_uint8, |vol| vol.get_volume_length()
);
DEFINE_SUM_WALKER!(
    /// Finds the length of the volumes, whatever alias files say.
    CSeqDB_VolumeLengthWalker, u64, b" no key ", string_to_uint8, |vol| vol.get_volume_length()
);
DEFINE_SUM_WALKER!(
    /// Finds the total length to use for statistics; 0 if alias files don't say.
    CSeqDB_TotalLengthStatsWalker, u64, b"STATS_TOTLEN", string_to_uint8, |_vol| 0
);

/// Walkers that take the last value that alias files have.
macro_rules! DEFINE_LAST_VALUE_WALKER {
    ($name:ident, $key:literal) => {
        struct $name {
            m_value: i32,
        }

        impl CSeqDB_AliasWalker for $name {
            fn get_file_key(&self) -> &'static [u8] {
                $key
            }
            fn accumulate(&mut self, _: &CSeqDBVol) {}
            fn add_string(&mut self, value: &string) -> Result<(), CException> {
                self.m_value = NStr::string_to_uint(value, 0, 10)? as i32;
                Ok(())
            }
        }
    };
}

DEFINE_LAST_VALUE_WALKER!(CSeqDB_MembBitWalker, b"MEMB_BIT");
DEFINE_LAST_VALUE_WALKER!(CSeqDB_OidMaskTypeWalker, b"OID_MASK_TYPE");

/// Tests whether the totals of the database must be found by looking at all sequences.
struct CSeqDB_IdListValuesTest {
    m_need_scan: bool,
}

impl CSeqDB_AliasExplorer for CSeqDB_IdListValuesTest {
    fn accumulate(&mut self, _: &CSeqDBVol) {}

    fn explore(&mut self, vars: &TVarList) -> bool {
        // If we already know that a scan is needed, we can skip all further analysis (by
        // returning true at all points).
        if self.m_need_scan {
            return true;
        }

        let has = |key: &[u8]| vars.contains_key(key);

        // If NSEQ and LENGTH are both provided, we don't need to scan.
        if has(b"NSEQ") && has(b"LENGTH") {
            return true;
        }

        // If those are not both available, any id list makes a scan necessary.
        if has(b"GILIST") || has(b"TILIST") || has(b"SEQIDLIST") || has(b"TAXIDLIST") || has(b"OIDLIST") {
            self.m_need_scan = true;
            return true;
        }

        false
    }
}

struct SAliasFileData {
    /// The top of the tree; none if there is no database name.
    m_node: Option<CSeqDBAliasNode>,
    m_top_tree: Option<Arc<CSeqDB_FilterTree>>,
    m_has_filters: bool,
}

/// The alias files of a database, and values they define, which are kept once computed.
///
/// The original changes it only while it holds the atlas lock.
pub struct CSeqDBAliasFile {
    d: UnsafeCell<SAliasFileData>,
    m_volume_names: Vec<string>,
    m_alias_names: Vec<string>,
    m_is_protein: bool,
    m_min_length: Cell<i32>,
    m_num_seqs: Cell<i64>,
    m_num_seqs_stats: Cell<i32>,
    m_num_oids: Cell<i64>,
    m_total_length: Cell<i64>,
    m_total_length_stats: Cell<i64>,
    m_volume_length: Cell<i64>,
    m_memb_bit: Cell<i32>,
    m_need_totals_scan: Cell<i32>,
}

unsafe impl Send for CSeqDBAliasFile {}
unsafe impl Sync for CSeqDBAliasFile {}

/// A value that is found once; -1 means that it isn't yet, as in the original.
macro_rules! DEFINE_CACHED_VALUE {
    ($name:ident, $field:ident, $cached:ty => $type:ty) => {
        pub fn $name(&self, volset: &CSeqDBVolSet) -> Result<$type, CException> {
            if self.$field.get() == -1 {
                self.$field.set(self.node().$name(volset)? as $cached);
            }
            Ok(self.$field.get() as $type)
        }
    };
}

impl CSeqDBAliasFile {
    pub fn new(atlas: &'static CSeqDBAtlas, name_list: &string, prot_nucl: u8, expand_links: bool) -> Result<Self, CException> {
        let mut volume_names = Vec::new();
        let mut alias_names = Vec::new();
        let mut node = None;
        if !name_list.is_empty() && prot_nucl != b'-' {
            let mut alias_sets = CSeqDBAliasSets::new(atlas);
            let n = CSeqDBAliasNode::new(atlas, name_list, prot_nucl, &mut alias_sets, expand_links)?;

            n.find_volume_paths(&mut volume_names, Some(&mut alias_names), true);
            node = Some(n);
        }
        Ok(CSeqDBAliasFile {
            d: UnsafeCell::new(SAliasFileData { m_node: node, m_top_tree: None, m_has_filters: false }),
            m_volume_names: volume_names,
            m_alias_names: alias_names,
            m_is_protein: prot_nucl == b'p',
            m_min_length: Cell::new(-1),
            m_num_seqs: Cell::new(-1),
            m_num_seqs_stats: Cell::new(-1),
            m_num_oids: Cell::new(-1),
            m_total_length: Cell::new(-1),
            m_total_length_stats: Cell::new(-1),
            m_volume_length: Cell::new(-1),
            m_memb_bit: Cell::new(-1),
            m_need_totals_scan: Cell::new(-1),
        })
    }

    fn m(&self) -> &mut SAliasFileData {
        unsafe { &mut *self.d.get() }
    }

    fn node(&self) -> &mut CSeqDBAliasNode {
        self.m().m_node.as_mut().unwrap()
    }

    /// Get the list of volume names.
    pub fn get_volume_names(&self) -> &Vec<string> {
        &self.m_volume_names
    }

    pub fn find_volume_paths(&self, vols: &mut Vec<string>, alias: Option<&mut Vec<string>>, recursive: bool) {
        if recursive {
            // use the cached results
            *vols = self.m_volume_names.clone();
            if let Some(alias) = alias {
                *alias = self.m_alias_names.clone();
            }
        } else {
            self.node().find_volume_paths(vols, alias, recursive);
        }
    }

    /// The original means to keep the title, but never notes that it has it.
    pub fn get_title(&self, volset: &CSeqDBVolSet) -> Result<string, CException> {
        self.node().get_title(volset)
    }

    DEFINE_CACHED_VALUE!(get_min_length, m_min_length, i32 => i32);
    DEFINE_CACHED_VALUE!(get_num_seqs, m_num_seqs, i64 => i64);
    DEFINE_CACHED_VALUE!(get_num_seqs_stats, m_num_seqs_stats, i32 => i64);
    DEFINE_CACHED_VALUE!(get_num_oids, m_num_oids, i64 => i64);
    DEFINE_CACHED_VALUE!(get_total_length, m_total_length, i64 => u64);
    DEFINE_CACHED_VALUE!(get_total_length_stats, m_total_length_stats, i64 => u64);
    DEFINE_CACHED_VALUE!(get_volume_length, m_volume_length, i64 => u64);
    DEFINE_CACHED_VALUE!(get_memb_bit, m_memb_bit, i32 => i32);

    /// Check if a totals scan is needed.
    pub fn need_totals_scan(&self, volset: &CSeqDBVolSet) -> bool {
        if self.m_need_totals_scan.get() == -1 {
            self.m_need_totals_scan.set(self.node().need_totals_scan(volset) as i32);
        }
        self.m_need_totals_scan.get() == 1
    }

    pub fn get_oid_mask_type(&self, volset: &CSeqDBVolSet) -> Result<i32, CException> {
        self.node().get_oid_mask_type(volset)
    }

    /// Does anything restrict the volumes?
    pub fn has_filters(&self) -> Result<bool, CException> {
        self.x_compute_masks()?;
        Ok(self.m().m_has_filters)
    }

    fn x_compute_masks(&self) -> Result<(), CException> {
        self.node().compute_masks(&mut self.m().m_has_filters)
    }

    /// Get the filter tree of the database.
    pub fn get_filter_tree(&self) -> Result<Arc<CSeqDB_FilterTree>, CException> {
        if self.m().m_top_tree.is_none() {
            self.x_compute_masks()?;

            let mut top_tree = CSeqDB_FilterTree::new();
            self.node().build_filter_tree(&mut top_tree);
            self.m().m_top_tree = Some(Arc::new(top_tree));
        }
        Ok(self.m().m_top_tree.clone().unwrap())
    }

    /// Get the values of alias files, and the titles of volumes.
    pub fn get_alias_file_values(&self, afv: &mut TSeqDBAliasFileValues, volset: &CSeqDBVolSet) -> Result<(), CException> {
        self.node().complete_alias_file_values(volset)?;

        // Add volumes first (allows alias files to override).

        for v in volset.vols() {
            // As in the original this key has no extension, while values are stored with it.
            if afv.contains_key(v.get_vol_name()) {
                continue;
            }

            let values = TVarList::from([(b"TITLE".to_vec(), v.get_title().clone())]);
            let extn = if self.m_is_protein { ".pin" } else { ".nin" };

            afv.entry(STR!(v.get_vol_name(), extn)).or_default().push(values);
        }

        self.node().get_alias_file_values(afv);
        Ok(())
    }

    pub fn has_gi_mask(&self) -> bool {
        self.node().has_gi_mask()
    }

    pub fn get_mask_list(&self, mask_list: &mut Vec<string>) {
        self.node().get_mask_list(mask_list);
    }
}
