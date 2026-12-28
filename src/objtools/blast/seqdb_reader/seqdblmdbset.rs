//! objtools/blast/seqdb_reader/seqdblmdbset: the LMDB files of the databases that are open together.
use super::r#impl::seqdb_lmdb::CSeqDBLMDB;
use super::r#impl::seqdbgeneral::{CSeqDB_Path, CSeqDB_Substring};
use super::seqdbcommon::{CSeqDBException, TOid, kSeqDBEntryNotFound, seq_db_combine_path};
use super::seqdbvolset::CSeqDBVolSet;
use crate::corelib::ncbidiag::{eDiag_Warning, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::string;
use crate::objects::TTaxId;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;

struct SVolumeInfo {
    /// Number of OIDs of the volume if it is not used, else 0.
    skipped_oids: TOid,
    /// The LMDB file's first OID after this volume.
    max_oid: TOid,
}

/// An LMDB file, with the range of OIDs its database has among those that are open. If an alias
/// file selects some of its volumes only, OIDs are translated.
pub struct CSeqDBLMDBEntry {
    m_lmdb_fname: string,
    m_lmdb: CSeqDBLMDB,
    m_oid_start: TOid,
    m_oid_end: TOid,
    m_vol_info: Vec<SVolumeInfo>,
    m_is_partial: bool,
}

impl CSeqDBLMDBEntry {
    pub fn new(name: &string, start_oid: TOid, vol_names: &[string]) -> Result<Self, CException> {
        let mut e = CSeqDBLMDBEntry {
            m_lmdb_fname: name.clone(),
            m_lmdb: CSeqDBLMDB::new(name)?,
            m_oid_start: start_oid,
            m_oid_end: 0,
            m_vol_info: Vec::new(),
            m_is_partial: false,
        };

        let mut tmp_name = Vec::new();
        let mut tmp_num_oids = Vec::new();
        let mut total_num_oids_lmdb: TOid = 0;

        e.m_lmdb.get_volumes_info(&mut tmp_name, &mut tmp_num_oids)?;
        let mut itr = vol_names.iter().peekable();

        if vol_names.len() > tmp_name.len() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Input db vol size does not match lmdb vol size");
        }
        for (vol_name, num_oids) in tmp_name.iter().zip(&tmp_num_oids) {
            total_num_oids_lmdb = total_num_oids_lmdb.wrapping_add(*num_oids);
            let skipped_oids = if itr.next_if_eq(&vol_name).is_some() {
                e.m_oid_end = e.m_oid_end.wrapping_add(*num_oids);
                0
            } else {
                *num_oids
            };
            e.m_vol_info.push(SVolumeInfo { skipped_oids, max_oid: total_num_oids_lmdb });
        }
        if e.m_oid_end == 0 {
            NCBI_THROW!(CSeqDBException, eArgErr, "Input db vol does not match lmdb vol");
        }
        if e.m_oid_end != total_num_oids_lmdb {
            e.m_is_partial = true;
        }
        e.m_oid_end = e.m_oid_end.wrapping_add(e.m_oid_start);
        Ok(e)
    }

    pub fn get_oid_start(&self) -> TOid {
        self.m_oid_start
    }
    pub fn get_oid_end(&self) -> TOid {
        self.m_oid_end
    }
    pub fn get_lmdb_file_name(&self) -> &string {
        &self.m_lmdb_fname
    }

    /// Translate an OID of a partial database: None if its volume is not used. If it is after all
    /// volumes, which can't be in a good database, the original leaves it as it is, or out of a list.
    fn x_adjust_partial(&self, oid: TOid) -> Result<Option<TOid>, ()> {
        let mut skipped_oids = 0;
        for v in &self.m_vol_info {
            if oid >= v.max_oid {
                skipped_oids += v.skipped_oids;
            } else if v.skipped_oids > 0 {
                return Ok(None);
            } else {
                return Ok(Some(oid + self.m_oid_start - skipped_oids));
            }
        }
        Err(())
    }

    fn x_adjust_oids_offset(&self, oids: &mut [TOid]) {
        for oid in oids.iter_mut().filter(|o| **o != kSeqDBEntryNotFound) {
            if !self.m_is_partial {
                *oid += self.m_oid_start;
            } else if let Ok(o) = self.x_adjust_partial(*oid) {
                // Filtered out
                *oid = o.unwrap_or(kSeqDBEntryNotFound);
            }
        }
    }

    fn x_adjust_oids_offset_tax_list(&self, oids: &mut Vec<TOid>) {
        if !self.m_is_partial {
            for oid in oids {
                *oid += self.m_oid_start;
            }
        } else {
            *oids = oids.iter().filter_map(|oid| self.x_adjust_partial(*oid).unwrap_or(None)).collect();
        }
    }

    pub fn accession_to_oids(&self, acc: &string, oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb.get_oid(acc, oids, true)?;
        self.x_adjust_oids_offset(oids);
        Ok(())
    }

    pub fn accessions_to_oids(&self, accs: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb.get_oids(accs, oids)?;
        self.x_adjust_oids_offset(oids);
        Ok(())
    }

    pub fn negative_seq_ids_to_oids(&self, ids: &[string], rv: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb.negative_seq_ids_to_oids(ids, rv)?;
        self.x_adjust_oids_offset(rv);
        Ok(())
    }

    pub fn tax_ids_to_oids(&self, tax_ids: &BTreeSet<TTaxId>, rv: &mut Vec<TOid>, tax_ids_found: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.m_lmdb.get_oids_for_tax_ids(tax_ids, rv, tax_ids_found)?;
        self.x_adjust_oids_offset_tax_list(rv);
        Ok(())
    }

    pub fn negative_tax_ids_to_oids(&self, tax_ids: &BTreeSet<TTaxId>, rv: &mut Vec<TOid>, tax_ids_found: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.m_lmdb.negative_tax_ids_to_oids(tax_ids, rv, tax_ids_found)?;
        self.x_adjust_oids_offset_tax_list(rv);
        Ok(())
    }

    pub fn get_db_tax_ids(&self, tax_ids: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.m_lmdb.get_db_tax_ids(tax_ids)
    }

    /// The OIDs must be sorted.
    pub fn get_tax_ids_for_oids(&self, oids: &[TOid], tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        if !self.m_is_partial {
            return self.m_lmdb.get_tax_ids_for_oids(oids, tax_ids);
        }
        let mut tmp = Vec::new();
        let mut skipped_oids = 0;
        let mut j = 0;
        for oid in oids {
            while j < self.m_vol_info.len() && (self.m_vol_info[j].skipped_oids > 0 || oid + skipped_oids >= self.m_vol_info[j].max_oid) {
                skipped_oids += self.m_vol_info[j].skipped_oids;
                j += 1;
            }
            tmp.push(oid + skipped_oids);
        }
        self.m_lmdb.get_tax_ids_for_oids(&tmp, tax_ids)
    }
}

/// Manage a set of LMDB files; empty for version 4 databases.
#[derive(Default)]
pub struct CSeqDBLMDBSet {
    m_lmdb_entry_set: Vec<CSeqDBLMDBEntry>,
}

impl CSeqDBLMDBSet {
    pub fn new(vol_set: &CSeqDBVolSet) -> Result<Self, CException> {
        let mut set = CSeqDBLMDBSet::default();
        let mut lmdb_full_name = string::new();
        let mut lmdb_vol_names: Vec<string> = Vec::new();
        let mut version5 = true;
        for (i, vol) in vol_set.vols().enumerate() {
            let vol_lmdb_name = vol.get_lmdb_file_name();
            if vol_lmdb_name.is_empty() {
                version5 = false;
                if !set.m_lmdb_entry_set.is_empty() || !lmdb_vol_names.is_empty() {
                    NCBI_THROW!(CSeqDBException, eVersionErr, "DB list contains both Version 4 and Version 5 dbs");
                }
                continue;
            }
            if !version5 {
                NCBI_THROW!(CSeqDBException, eVersionErr, "DB list contains both Version 4 and Version 5 dbs");
            }
            let p = CSeqDB_Path::new(vol.get_vol_name());
            let mut vol_name = string::new();
            let mut vol_lmdb_full_name = string::new();
            unsafe {
                p.find_base_name().get_string(&mut vol_name);
                let r#fn = CSeqDB_Substring::from_string(vol_lmdb_name);
                seq_db_combine_path(&p.find_dir_name(), &r#fn, None, &mut vol_lmdb_full_name);
            }

            if i == 0 {
                lmdb_full_name = vol_lmdb_full_name.clone();
            }
            if vol_lmdb_full_name != lmdb_full_name {
                set.x_add_entry(&lmdb_full_name, &lmdb_vol_names)?;
                lmdb_vol_names.clear();
                lmdb_full_name = vol_lmdb_full_name;
            }
            lmdb_vol_names.push(vol_name);
        }

        if !lmdb_full_name.is_empty() {
            set.x_add_entry(&lmdb_full_name, &lmdb_vol_names)?;
        }
        Ok(set)
    }

    fn x_add_entry(&mut self, lmdb_full_name: &string, lmdb_vol_names: &[string]) -> Result<(), CException> {
        let start_oid = self.m_lmdb_entry_set.last().map_or(0, |e| e.get_oid_end());
        let entry = CSeqDBLMDBEntry::new(lmdb_full_name, start_oid, lmdb_vol_names)?;
        if entry.get_oid_end() < 0 {
            NCBI_THROW!(CSeqDBException, eFileErr, STR!("Invalid db file : ", lmdb_full_name));
        }
        self.m_lmdb_entry_set.push(entry);
        Ok(())
    }

    pub fn is_blast_db_version5(&self) -> bool {
        !self.m_lmdb_entry_set.is_empty()
    }

    pub fn accession_to_oids(&self, acc: &string, oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb_entry_set[0].accession_to_oids(acc, oids)?;
        let mut tmp = Vec::new();
        for e in &self.m_lmdb_entry_set[1..] {
            e.accession_to_oids(acc, &mut tmp)?;
            oids.append(&mut tmp);
        }
        Ok(())
    }

    /// One OID for each accession, or `kSeqDBEntryNotFound`.
    pub fn accessions_to_oids(&self, accs: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb_entry_set[0].accessions_to_oids(accs, oids)?;
        for e in &self.m_lmdb_entry_set[1..] {
            let mut tmp = vec![0; accs.len()];
            e.accessions_to_oids(accs, &mut tmp)?;
            for (oid, t) in oids.iter_mut().zip(&tmp) {
                if *t != kSeqDBEntryNotFound {
                    *oid = *t;
                }
            }
        }
        Ok(())
    }

    pub fn negative_seq_ids_to_oids(&self, ids: &[string], rv: &mut Vec<TOid>) -> Result<(), CException> {
        self.m_lmdb_entry_set[0].negative_seq_ids_to_oids(ids, rv)?;
        for e in &self.m_lmdb_entry_set[1..] {
            let mut tmp = vec![0; ids.len()];
            e.negative_seq_ids_to_oids(ids, &mut tmp)?;
            rv.append(&mut tmp);
        }
        Ok(())
    }

    /// Get OIDs for the taxonomy ids; `tax_ids` is left with those that were found.
    pub fn tax_ids_to_oids(&self, tax_ids: &mut BTreeSet<TTaxId>, rv: &mut Vec<TOid>) -> Result<(), CException> {
        let mut rv_tax_ids = BTreeSet::new();
        for (i, e) in self.m_lmdb_entry_set.iter().enumerate() {
            // The original has one list of those found for all, which each file sets anew.
            let mut tax_ids_found = Vec::new();
            let mut tmp = Vec::new();
            let list = if i == 0 { &mut *rv } else { &mut tmp };
            e.tax_ids_to_oids(tax_ids, list, &mut tax_ids_found)?;
            rv.append(&mut tmp);
            if i == 0 || rv_tax_ids.len() < tax_ids.len() {
                rv_tax_ids.extend(tax_ids_found);
            }
        }
        if rv.is_empty() {
            NCBI_THROW!(CSeqDBException, eTaxidErr, self.x_not_found_message());
        }
        *tax_ids = rv_tax_ids;
        Ok(())
    }

    /// Get the OIDs all of whose taxonomy ids are in the list.
    pub fn negative_tax_ids_to_oids(&self, tax_ids: &mut BTreeSet<TTaxId>, rv: &mut Vec<TOid>) -> Result<(), CException> {
        let mut rv_tax_ids = BTreeSet::new();
        for (i, e) in self.m_lmdb_entry_set.iter().enumerate() {
            let mut tax_ids_found = Vec::new();
            let mut tmp = Vec::new();
            let list = if i == 0 { &mut *rv } else { &mut tmp };
            e.negative_tax_ids_to_oids(tax_ids, list, &mut tax_ids_found)?;
            rv.append(&mut tmp);
            if i == 0 || rv_tax_ids.len() < tax_ids.len() {
                rv_tax_ids.extend(tax_ids_found);
            }
        }
        if rv.is_empty() {
            log_post(eDiag_Warning, &self.x_not_found_message());
        }
        *tax_ids = rv_tax_ids;
        Ok(())
    }

    fn x_not_found_message(&self) -> string {
        let s = if self.m_lmdb_entry_set.len() > 1 { "s" } else { "" };
        STR!("Taxonomy ID(s) not found in the ", self.get_db_file_names(false), " database", s, ".")
    }

    pub fn get_db_tax_ids(&self, tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        for e in &self.m_lmdb_entry_set {
            let mut t = Vec::new();
            e.get_db_tax_ids(&mut t)?;
            tax_ids.extend(t);
        }
        Ok(())
    }

    /// The OIDs must be sorted.
    pub fn get_tax_ids_for_oids(&self, oids: &[TOid], tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        let set = &self.m_lmdb_entry_set;
        if set.len() <= 1 {
            return set[0].get_tax_ids_for_oids(oids, tax_ids);
        }
        let mut t = Vec::new();
        let mut j = 0;
        for oid in oids {
            // As in the original, one step only: a database none of whose OIDs is asked for
            // makes the next one's be looked up in it.
            if *oid >= set[j].get_oid_end() {
                if !t.is_empty() {
                    let mut t_set = BTreeSet::new();
                    set[j].get_tax_ids_for_oids(&t, &mut t_set)?;
                    t.clear();
                    tax_ids.extend(t_set);
                }
                j += 1;
            }
            t.push(oid - set[j].get_oid_start());
        }
        if !t.is_empty() {
            let mut t_set = BTreeSet::new();
            set[j].get_tax_ids_for_oids(&t, &mut t_set)?;
            tax_ids.extend(t_set);
        }
        Ok(())
    }

    pub fn get_lmdb_file_names(&self, lmdb_list: &mut Vec<string>) {
        *lmdb_list = self.m_lmdb_entry_set.iter().map(|e| e.get_lmdb_file_name().clone()).collect();
    }

    /// The names of the databases, separated by spaces.
    pub fn get_db_file_names(&self, with_dir_path: bool) -> string {
        let mut actual_db_list = string::new();
        for e in &self.m_lmdb_entry_set {
            let (dir_part, short_name, _) = CDirEntry::split_path(e.get_lmdb_file_name());
            if !actual_db_list.is_empty() {
                actual_db_list.push(b' ');
            }
            if with_dir_path {
                actual_db_list.extend(dir_part);
            }
            actual_db_list.extend(short_name);
        }
        actual_db_list
    }
}
