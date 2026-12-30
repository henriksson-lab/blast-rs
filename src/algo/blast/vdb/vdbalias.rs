//! algo/blast/vdb/vdbalias: finds the runs that names and alias files stand for.
//!
//! Left out, since no program calls it: `ProcessMixedDBsList`.
use super::vdb2blast_util::CVDBBlastUtil;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbifile::{CDirEntry, CFile, CMemoryFile};
use ncbi_toolkit::corelib::ncbistr::NStr;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::r#impl::seqdbgeneral::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbalias::s_seq_db_read_line;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::*;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};

/// An alias file, or the names that a search starts with, and the alias files it has names of
struct CVDBAliasNode {
    /// Path of the alias file
    m_ThisName: CSeqDB_Path,
    /// Directory of it, for the names in it
    m_DBPath: CSeqDB_DirName,
    /// Use what links point to instead
    m_ExpandLinks: bool,
    /// Names and values in the alias file
    m_Values: BTreeMap<string, string>,
    /// Paths of the runs of this node
    m_VDBNames: Vec<string>,
    m_SubNodes: Vec<CVDBAliasNode>,
    /// VDB alias files
    m_VDBList: Vec<string>,
    /// BLAST database alias files
    m_DBList: Vec<string>,
    /// The names given that are of BLAST databases
    m_OrigBlastDBList: string,
    /// Open the runs to see if they can be
    m_VerifyVDBs: bool,
}

fn s_tokenize(dbnames: &string) -> Vec<string> {
    let mut tmp = vec![];
    seq_db_split_quoted(dbnames, &mut tmp, false);
    tmp.iter()
        .map(|sub| {
            let mut t = string::new();
            unsafe { sub.get_string(&mut t) };
            seq_db_convert_os_path(&mut t);
            t
        })
        .collect()
}

/// The names that aren't empty
fn s_join(list: &[string]) -> string {
    NStr::join(&list.iter().filter(|s| !s.is_empty()).collect::<Vec<_>>(), b" ")
}

impl CVDBAliasNode {
    fn x_new(this_name: CSeqDB_Path, db_path: CSeqDB_DirName, expand_links: bool, verify_vdbs: bool) -> Self {
        CVDBAliasNode {
            m_ThisName: this_name,
            m_DBPath: db_path,
            m_ExpandLinks: expand_links,
            m_Values: BTreeMap::new(),
            m_VDBNames: vec![],
            m_SubNodes: vec![],
            m_VDBList: vec![],
            m_DBList: vec![],
            m_OrigBlastDBList: string::new(),
            m_VerifyVDBs: verify_vdbs,
        }
    }

    /// For a list of names
    fn new(name_str: &string, prot_nucl: u8, expand_links: bool, verify_vdbs: bool) -> Result<Self, CException> {
        let mut r = Self::x_new(CSeqDB_Path::new(&b"-".to_vec()), CSeqDB_DirName::new(&b".".to_vec()), expand_links, verify_vdbs);
        if name_str.is_empty() {
            NCBI_THROW!(CException, eInvalid, "Empty input list ");
        }
        let mut name_list = s_tokenize(name_str);
        // Resolve Blast DBs first
        let vdb_list = r.x_resolve_db_list(&mut name_list, prot_nucl)?;
        r.m_Values.insert(b"DBLIST".to_vec(), NStr::join(&r.m_DBList, b" "));
        r.m_OrigBlastDBList = s_join(&name_list);

        // Anything that isn't a BLAST database is taken for a run
        r.x_resolve_vdb_list(&vdb_list, prot_nucl)?;
        r.m_Values.insert(b"VDBLIST".to_vec(), NStr::join(&vdb_list, b" "));

        if r.m_DBList.is_empty() && r.m_VDBList.is_empty() && r.m_VDBNames.is_empty() && r.m_OrigBlastDBList != *name_str {
            NCBI_THROW!(CException, eInvalid, STR!("No valid db entry found: ", name_str, "]."));
        }
        r.x_expand_aliases(prot_nucl)?;
        Ok(r)
    }

    /// For an alias file
    fn from_file(node: &string, prot_nucl: u8, expand_links: bool, vdb_alias: bool, verify_vdbs: bool) -> Result<Self, CException> {
        let this_name = CSeqDB_Path::new(node);
        let db_path = unsafe { CSeqDB_DirName::from_substring(&this_name.find_dir_name()) };
        let mut r = Self::x_new(this_name, db_path, expand_links, verify_vdbs);
        r.x_read_values()?;

        let mut db_list = s_tokenize(r.m_Values.entry(b"DBLIST".to_vec()).or_default());
        if vdb_alias && !db_list.is_empty() {
            NCBI_THROW!(CException, eInvalid, STR!("DBLIST is not allowed in vdb alais file: ", r.m_ThisName.get_path_s(), "."));
        }
        let vdb_list = r.x_resolve_db_list(&mut db_list, prot_nucl)?;
        if !vdb_list.is_empty() {
            NCBI_THROW!(CException, eInvalid, STR!("Invalid db entry in alais file: ", NStr::join(&vdb_list, b" "), "."));
        }
        let vdb_list = s_tokenize(r.m_Values.entry(b"VDBLIST".to_vec()).or_default());
        r.x_resolve_vdb_list(&vdb_list, prot_nucl)?;
        r.x_expand_aliases(prot_nucl)?;
        Ok(r)
    }

    /// Finds the BLAST databases among the names, and keeps their alias files. The other names are returned, and empty in the list.
    fn x_resolve_db_list(&mut self, dblist: &mut [string], prot_nucl: u8) -> Result<Vec<string>, CException> {
        let mut vdblist = vec![];
        for db in dblist {
            // Try the directory of this node first: volumes and then aliases
            let path_db = unsafe { CSeqDB_Path::from_dir_base_ext(&self.m_DBPath, &CSeqDB_BaseName::new(db), prot_nucl, b's', b'q') };
            if !unsafe { seq_db_resolve_db_path(path_db.get_path_s())? }.is_empty() {
                continue;
            }
            let path_alias = unsafe { CSeqDB_Path::from_dir_base_ext(&self.m_DBPath, &CSeqDB_BaseName::new(db), prot_nucl, b'a', b'l') };
            let mut resolved_path = unsafe { seq_db_resolve_db_path(path_alias.get_path_s())? };
            if !resolved_path.is_empty() {
                self.m_DBList.push(resolved_path);
                continue;
            }

            // Then everywhere
            let path_alias = CSeqDB_Path::from_base_path_ext(&CSeqDB_BasePath::new(db), prot_nucl, b'a', b'l');
            resolved_path = unsafe { seq_db_resolve_db_path(path_alias.get_path_s())? };
            if !resolved_path.is_empty() {
                self.m_DBList.push(resolved_path);
                continue;
            }
            if !unsafe { seq_db_resolve_db_path_no_extension(db, prot_nucl)? }.is_empty() {
                continue;
            }
            vdblist.push(std::mem::take(db));
        }
        Ok(vdblist)
    }

    /// Finds the paths of runs and VDB alias files
    fn x_resolve_vdb_list(&mut self, vdblist: &[string], prot_nucl: u8) -> Result<(), CException> {
        for vdb in vdblist {
            if !vdb.contains(&CDirEntry::get_path_separator()) {
                let path_alias = unsafe { CSeqDB_Path::from_dir_base_ext(&self.m_DBPath, &CSeqDB_BaseName::new(vdb), prot_nucl, b'v', b'l') };
                let resolved_path = unsafe { seq_db_resolve_db_path(path_alias.get_path_s())? };
                if !resolved_path.is_empty() {
                    self.m_VDBList.push(resolved_path);
                    continue;
                }
                let mut local = string::new();
                unsafe { seq_db_combine_path(&self.m_DBPath.get_dir_name_sub(), &CSeqDB_Substring::from_string(vdb), None, &mut local) };
                if CFile::new(&local).exists() {
                    self.m_VDBNames.push(if self.m_ExpandLinks { CDirEntry::dereference_link(&local)? } else { local });
                    continue;
                }
            }

            let path_alias = CSeqDB_Path::from_base_path_ext(&CSeqDB_BasePath::new(vdb), prot_nucl, b'v', b'l');
            let resolved_path = unsafe { seq_db_resolve_db_path(path_alias.get_path_s())? };
            if !resolved_path.is_empty() {
                self.m_VDBList.push(resolved_path);
                continue;
            }

            let resolved_path = unsafe { seq_db_resolve_db_path(vdb)? };
            if !resolved_path.is_empty() {
                self.m_VDBNames.push(if self.m_ExpandLinks { CDirEntry::dereference_link(&resolved_path)? } else { resolved_path });
                continue;
            }

            // Not a file: an accession, for the library to find
            self.m_VDBNames.push(vdb.clone());
        }

        if !self.m_VDBNames.is_empty() && self.m_VerifyVDBs {
            CVDBBlastUtil::check_vdbs(&self.m_VDBNames)?;
        }
        Ok(())
    }

    fn x_expand_aliases(&mut self, prot_nucl: u8) -> Result<(), CException> {
        for (list, is_vdb_alias_file) in [(&self.m_DBList, false), (&self.m_VDBList, true)] {
            for node_str in list {
                self.m_SubNodes.push(Self::from_file(node_str, prot_nucl, self.m_ExpandLinks, is_vdb_alias_file, self.m_VerifyVDBs)?);
            }
        }
        Ok(())
    }

    /// Read the alias file
    fn x_read_values(&mut self) -> Result<(), CException> {
        let file = self.m_ThisName.get_path_s();
        let mut aliasFile = CMemoryFile::new(file)?;
        let bp = aliasFile.map(0, 0)?;
        if bp.is_null() {
            NCBI_THROW!(CException, eInvalid, STR!("Cannot find or open ", file));
        }
        let text = unsafe { std::slice::from_raw_parts(bp, aliasFile.get_size()?) };
        let (mut name_s, mut value_s) = (string::new(), string::new());
        for line in text.split(|c| SEQDB_ISEOL(*c)) {
            let line = &line[line.iter().position(|c| *c != b' ').unwrap_or(line.len())..];
            if !line.is_empty() {
                s_seq_db_read_line(line, &mut name_s, &mut value_s);
                if !name_s.is_empty() {
                    self.m_Values.insert(name_s.clone(), value_s.clone());
                }
            }
        }
        Ok(())
    }

    /// The runs and alias files of this node and those directly below
    fn get_node_paths(&self, vdbs: &mut BTreeSet<string>, db_alias: &mut BTreeSet<string>, vdb_alias: &mut BTreeSet<string>) {
        vdbs.extend(self.m_VDBNames.iter().cloned());
        for node in &self.m_SubNodes {
            vdbs.extend(node.m_VDBNames.iter().cloned());
            db_alias.extend(node.m_DBList.iter().cloned());
            vdb_alias.extend(node.m_VDBList.iter().cloned());
        }
    }

    /// The runs and alias files of this node and all below
    fn get_expanded_paths(&self, vdbs: &mut BTreeSet<string>, db_alias: &mut BTreeSet<string>, vdb_alias: &mut BTreeSet<string>) {
        vdbs.extend(self.m_VDBNames.iter().cloned());
        db_alias.extend(self.m_DBList.iter().cloned());
        vdb_alias.extend(self.m_VDBList.iter().cloned());
        for node in &self.m_SubNodes {
            node.get_expanded_paths(vdbs, db_alias, vdb_alias);
        }
    }
}

pub struct CVDBAliasUtil;

impl CVDBAliasUtil {
    /// Find the paths of the runs in a list of names of runs and alias files. If `recursive`, those in alias files also; if not, `paths` also has
    /// the alias files that those named have.
    ///
    /// * `expand_links`: resolve links
    /// * `verify_dbs`: throw if a run can't be opened
    #[allow(clippy::too_many_arguments)]
    pub fn find_vdb_paths(
        dbname: &string, isProtein: bool, paths: &mut Vec<string>, db_alias_list: Option<&mut Vec<string>>, vdb_alias_list: Option<&mut Vec<string>>, recursive: bool,
        expand_links: bool, verify_dbs: bool,
    ) -> Result<(), CException> {
        let prot_nucl = if isProtein { b'p' } else { b'n' };
        let node = CVDBAliasNode::new(dbname, prot_nucl, expand_links, verify_dbs)?;
        let (mut vdbs, mut vdb_alias, mut db_alias) = (BTreeSet::new(), BTreeSet::new(), BTreeSet::new());
        paths.clear();
        if recursive {
            node.get_expanded_paths(&mut vdbs, &mut db_alias, &mut vdb_alias);
            paths.extend(vdbs);
        } else {
            node.get_node_paths(&mut vdbs, &mut db_alias, &mut vdb_alias);
            paths.extend(vdbs);
            paths.extend(vdb_alias.iter().cloned());
            paths.extend(db_alias.iter().cloned());
        }
        if let Some(list) = db_alias_list {
            *list = db_alias.into_iter().collect();
        }
        if let Some(list) = vdb_alias_list {
            *list = vdb_alias.into_iter().collect();
        }
        Ok(())
    }
}
