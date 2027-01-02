//! objtools/blast/seqdb_writer/writedb_lmdb: accessions and taxonomy ids of version 5 databases.
//!
//! The files are written when the objects are dropped, as in the original. An exception there ends the program.
//! The original can sort very long lists in several threads, which gives the same order.
use crate::corelib::ncbi_param::get_env;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::{CException, terminate_in_destructor};
use crate::corelib::ncbifile::CFile;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiOfstream;
use crate::corelib::string;
use crate::objects::{CSeq_id, TTaxId};
use crate::objtools::blast::seqdb_reader::r#impl::seqdb_lmdb::*;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::util::lmdbxx::{self as lmdb, *};
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;
use std::sync::Arc;

/// For writing to lmdb
pub const DEFAULT_LMDB_MAP_SIZE: u64 = 700000000;
pub const DEFAULT_TAXID_MAP_SIZE: u64 = 300000000;

const DEFAULT_MAX_ENTRY_PER_TXN: u32 = 40000;

fn s_get_max_entry_per_txn() -> Result<u32, CException> {
    let max_entry_str = get_env(b"MAX_LMDB_TXN_ENTRY");
    if max_entry_str.is_empty() { Ok(DEFAULT_MAX_ENTRY_PER_TXN) } else { Ok(NStr::string_to_int(&max_entry_str, 0, 10)? as u32) }
}

/// The part of a string that `c_str()` and `strlen()` see
fn s_c_str(s: &[u8]) -> &[u8] {
    s.split(|c| *c == 0).next().unwrap()
}

struct SAccKeyValuePair {
    id: string,
    oid: TOid,
    save_to_oid_list: bool,
}

impl SAccKeyValuePair {
    /// `cmp_key`: OIDs of the same id are ordered by their bytes, as LMDB does.
    fn cmp_key(v: &Self, k: &Self) -> std::cmp::Ordering {
        v.id.cmp(&k.id).then_with(|| v.oid.to_le_bytes().cmp(&k.oid.to_le_bytes()))
    }
}

/// This class supports creation of the string accession to integer OID lmdb database.
pub struct CWriteDB_LMDB {
    m_Db: string,
    /// none once it is closed
    m_Env: Option<Arc<MDB_env>>,
    m_ListCapacity: u64,
    m_MaxEntryPerTxn: u32,
    m_TotalIdsLength: usize,
    m_list: Vec<SAccKeyValuePair>,
}

impl CWriteDB_LMDB {
    fn x_env(&self) -> &MDB_env {
        self.m_Env.as_deref().expect("it is open until the end")
    }

    /// `dbname`: Database name; `map_size`: Map size; `capacity`: number of entries to reserve room for
    pub fn new(dbname: &string, map_size: u64, capacity: u64) -> Result<Self, CException> {
        let m_Env = Some(CBlastLMDBManager::get_instance().get_write_env(dbname, map_size)?);
        let m_MaxEntryPerTxn = s_get_max_entry_per_txn()?;
        Ok(CWriteDB_LMDB { m_Db: dbname.clone(), m_Env, m_ListCapacity: capacity, m_MaxEntryPerTxn, m_TotalIdsLength: 0, m_list: Vec::with_capacity(capacity as usize) })
    }

    /// Create volume table.
    pub fn insert_volumes_info(&mut self, vol_names: &[string], vol_num_oids: &[TOid]) -> Result<(), CException> {
        self.x_increase_env_map_size_volumes(vol_names)?;
        let mut txn = lmdb::txn::begin(self.x_env())?;
        let volinfo = txn.dbi_open(volinfo_str, DatabaseFlags::CREATE | DatabaseFlags::INTEGER_KEY)?;
        let volname = txn.dbi_open(volname_str, DatabaseFlags::CREATE | DatabaseFlags::INTEGER_KEY)?;
        for (i, name) in vol_names.iter().enumerate() {
            let key = (i as u32).to_le_bytes();
            if !txn.dbi_put(volname, &key, s_c_str(name), WriteFlags::empty())? {
                NCBI_THROW!(CSeqDBException, eArgErr, "VolNames error ");
            }
            if !txn.dbi_put(volinfo, &key, &vol_num_oids[i].to_le_bytes(), WriteFlags::empty())? {
                NCBI_THROW!(CSeqDBException, eArgErr, "VolInfo error ");
            }
        }
        txn.commit()
    }

    /// Add entries in bulk as fetched from CSeqDB::GetSeqIDs. Returns their number.
    pub fn insert_entries(&mut self, seqids: &[CSeq_id], oid: TOid) -> i32 {
        for itr in seqids {
            self.x_insert_entry(itr, oid);
        }
        seqids.len() as i32
    }

    fn x_push(&mut self, id: string, oid: TOid, save_to_oid_list: bool) {
        self.m_list.push(SAccKeyValuePair { id, oid, save_to_oid_list });
    }

    fn x_insert_entry(&mut self, seqid: &CSeq_id, oid: TOid) {
        if seqid.is_gi() {
            return;
        }

        self.x_resize();

        match seqid {
            CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_) => {
                self.x_push(seqid.as_fasta_string(), oid, true);
                return;
            }
            CSeq_id::e_Pdb(pdb) => {
                // The molecule, also in upper case, and the whole id
                let mol = pdb.mol.0.clone();
                let id_upper = mol.to_ascii_uppercase();
                let differs = mol != id_upper;
                self.x_push(mol, oid, false);
                if differs {
                    self.x_push(id_upper, oid, false);
                }
                self.x_push(seqid.get_seq_id_string(true), oid, true);
                return;
            }
            _ => {}
        }

        if seqid.get_textseq_id().is_some() {
            // The accession without its version, and with it
            let id = seqid.get_seq_id_string(false);
            let id_v = seqid.get_seq_id_string(true);
            if id != id_v {
                self.x_push(id, oid, false);
                self.x_push(id_v, oid, true);
            } else {
                self.x_push(id, oid, true);
            }
        } else {
            let id = seqid.get_seq_id_string(true);
            let id_upper = id.to_ascii_uppercase();
            let differs = id != id_upper;
            self.x_push(id, oid, true);
            if differs {
                self.x_push(id_upper, oid, false);
            }
        }
    }

    /// `x_IncreaseEnvMapSize(vol_names, vol_num_oids)`
    fn x_increase_env_map_size_volumes(&self, vol_names: &[string]) -> Result<(), CException> {
        // 2 meta pages, 1 page for the main table; one branch page for each of the two tables
        const MIN_PAGES: usize = 3;
        const BRANCH_PAGES: usize = 2;
        // Each entry has 24 byte of overhead
        let vol_name_size = (vol_names[0].len() + 24) * vol_names.len();
        let vol_info_size = 24 * vol_names.len();

        let stat = lmdb::env_stat(self.x_env())?;
        let info = lmdb::env_info(self.x_env())?;
        // For each page 16 byte header
        let page_size = stat.page_size as usize;
        let page_max_size = page_size - 16;
        let last_page_num = info.last_pgno;
        let max_num_pages = info.map_size / page_size;
        let leaf_pages_needed = vol_name_size / page_max_size + vol_info_size / page_max_size + 2;
        let total_pages_needed = MIN_PAGES + BRANCH_PAGES + leaf_pages_needed;
        s_set_mapsize(self.x_env(), total_pages_needed + last_page_num, max_num_pages, page_size)
    }

    /// `x_IncreaseEnvMapSize()`
    fn x_increase_env_map_size(&self) -> Result<(), CException> {
        // Each entry has 8 byte node header + size of (oid) + strlen(id), and maybe alignment
        let size = self.m_TotalIdsLength + self.m_list.len() * 16;
        let avg_id_length = self.m_TotalIdsLength / self.m_list.len();

        let stat = lmdb::env_stat(self.x_env())?;
        let info = lmdb::env_info(self.x_env())?;
        // For each page 16 byte header
        let page_size = stat.page_size as usize;
        let page_max_size = page_size - 16;
        let last_page_num = info.last_pgno;
        let max_num_pages = info.map_size / page_size;
        let leaf_pages_needed = size / page_max_size + 1;
        // extra pages for dups
        let dup_pages = if leaf_pages_needed > 200 { 14 } else { 7 };
        let branch_pages_needed = (avg_id_length + 16) * leaf_pages_needed / page_max_size + 1;
        let total_pages_needed = leaf_pages_needed + branch_pages_needed + dup_pages;
        s_set_mapsize(self.x_env(), total_pages_needed + last_page_num, max_num_pages, page_size)
    }

    fn x_commit_transaction(&mut self) -> Result<(), CException> {
        if self.m_list.is_empty() {
            return Ok(());
        }
        self.m_list.sort_unstable_by(SAccKeyValuePair::cmp_key);
        self.x_increase_env_map_size()?;

        let mut j = 0;
        while j < self.m_list.len() {
            let mut txn = lmdb::txn::begin(self.x_env())?;
            let dbi = txn.dbi_open(acc2oid_str, DatabaseFlags::CREATE | DatabaseFlags::DUP_SORT | DatabaseFlags::DUP_FIXED)?;
            let i = j;
            j = (i as u32).wrapping_add(self.m_MaxEntryPerTxn) as usize;
            if j > self.m_list.len() {
                j = self.m_list.len();
            }
            for i in i..j {
                let kv = &self.m_list[i];
                if i > 0 {
                    let prev = &self.m_list[i - 1];
                    if prev.id == kv.id && prev.oid == kv.oid {
                        continue;
                    }
                }
                if !txn.dbi_put(dbi, s_c_str(&kv.id), &kv.oid.to_le_bytes(), WriteFlags::APPEND_DUP)? {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("acc2oid error for id ", kv.id));
                }
            }
            txn.commit()?;
        }
        Ok(())
    }

    /// Writes the ids of each OID, and the positions where they end.
    fn x_create_oid_to_seqids_lookup_file(&mut self) -> Result<(), CException> {
        let Some(back) = self.m_list.last() else { return Ok(()) };
        let total_num_oids = (back.oid + 1) as u64;
        let filename = get_file_name_from_existing_lmdb_file(&self.m_Db, ELMDBFileType::eOid2SeqIds)?;
        let mut offset = 0u64;
        let mut os = CNcbiOfstream::new(&filename);
        let mut offsets = vec![0u32; total_num_oids as usize];
        os.write(&total_num_oids.to_le_bytes());
        // Write place holder
        for _ in 0..total_num_oids {
            os.write(&offset.to_le_bytes());
        }
        os.flush();

        let mut count = 0;
        let mut tmp_ids: Vec<&string> = Vec::new();
        for i in 0..self.m_list.len() {
            if i > 0 && self.m_list[i].oid != self.m_list[i - 1].oid {
                if self.m_list[i].oid - self.m_list[i - 1].oid != 1 {
                    NCBI_THROW!(CSeqDBException, eArgErr, "Input id list not in ascending oid order");
                }
                offsets[count] = s_wirte_ids(&mut os, &mut tmp_ids);
                count += 1;
                tmp_ids.clear();
            }
            self.m_TotalIdsLength += self.m_list[i].id.len();
            if !self.m_list[i].save_to_oid_list {
                continue;
            }
            tmp_ids.push(&self.m_list[i].id);
        }
        offsets[count] = s_wirte_ids(&mut os, &mut tmp_ids);
        debug_assert!(count as TOid == self.m_list.last().unwrap().oid);
        s_write_offsets(&mut os, &mut offset, &offsets);
        Ok(())
    }

    fn x_resize(&mut self) {
        if self.m_list.len() as u64 + 1 > self.m_ListCapacity {
            self.m_ListCapacity *= 2;
            self.m_list.reserve(self.m_ListCapacity as usize - self.m_list.len());
        }
    }
}

fn s_set_mapsize(env: &MDB_env, pages: usize, max_num_pages: usize, page_size: usize) -> Result<(), CException> {
    if pages > max_num_pages {
        let new_map_size = pages * page_size;
        lmdb::env_set_mapsize(env, new_map_size)?;
        log_post(eDiag_Info, &STR!("Increased lmdb mapsize to ", new_map_size.to_string()));
    }
    Ok(())
}

/// Goes back to the place holders and writes the positions.
fn s_write_offsets(os: &mut CNcbiOfstream, offset: &mut u64, offsets: &[u32]) {
    os.flush();
    os.seekp(8);
    for o in offsets {
        *offset += *o as u64;
        os.write(&offset.to_le_bytes());
    }
    os.flush();
    os.close();
}

/// Writes the sorted ids; returns the number of bytes.
fn s_wirte_ids(os: &mut CNcbiOfstream, ids: &mut [&string]) -> u32 {
    let byte_max = 0xFFu8;
    let mut diff = 0u32;
    ids.sort_unstable();
    for id in ids {
        let id_len = id.len() as u32;
        if id_len >= byte_max as u32 {
            os.write(&[byte_max]);
            os.write(&id_len.to_le_bytes());
            diff += 5;
        } else {
            os.write(&[id_len as u8]);
            diff += 1;
        }
        os.write(id);
        diff += id_len;
    }
    diff
}

impl Drop for CWriteDB_LMDB {
    fn drop(&mut self) {
        terminate_in_destructor(self.x_create_oid_to_seqids_lookup_file());
        terminate_in_destructor(self.x_commit_transaction());
        self.m_Env = None;
        CBlastLMDBManager::get_instance().close_env(&self.m_Db);
        CFile::new(&STR!(self.m_Db, "-lock")).remove();
    }
}

/// This class supports creation of tax id list lookup files.
pub struct CWriteDB_TaxID {
    m_Db: string,
    /// none once it is closed
    m_Env: Option<Arc<MDB_env>>,
    m_ListCapacity: u64,
    m_MaxEntryPerTxn: u32,
    m_TaxId2OidList: Vec<(TTaxId, TOid)>,
    m_TaxId2OffsetsList: Vec<(TTaxId, u64)>,
}

impl CWriteDB_TaxID {
    fn x_env(&self) -> &MDB_env {
        self.m_Env.as_deref().expect("it is open until the end")
    }

    pub fn new(dbname: &string, map_size: u64, capacity: u64) -> Result<Self, CException> {
        let m_Env = Some(CBlastLMDBManager::get_instance().get_write_env(dbname, map_size)?);
        let m_MaxEntryPerTxn = s_get_max_entry_per_txn()?;
        Ok(CWriteDB_TaxID { m_Db: dbname.clone(), m_Env, m_ListCapacity: capacity, m_MaxEntryPerTxn, m_TaxId2OidList: Vec::with_capacity(capacity as usize), m_TaxId2OffsetsList: Vec::new() })
    }

    /// Add tax ids of an OID; without any it gets 0. Returns the number of entries.
    pub fn insert_entries(&mut self, tax_ids: &BTreeSet<TTaxId>, oid: TOid) -> i32 {
        if tax_ids.is_empty() {
            self.x_resize();
            self.m_TaxId2OidList.push((0, oid));
            return 1;
        }
        for itr in tax_ids {
            self.x_resize();
            self.m_TaxId2OidList.push((*itr, oid));
        }
        tax_ids.len() as i32
    }

    fn x_increase_env_map_size(&self) -> Result<(), CException> {
        // 2 meta pages, 1 main table page, 1 extra
        const MIN_PAGES: usize = 4;
        let stat = lmdb::env_stat(self.x_env())?;
        let info = lmdb::env_info(self.x_env())?;
        // Each entry needs 8 byte node header, 4 byte key, 8 byte data, and room for alignment
        let size = self.m_TaxId2OffsetsList.len() * 32;
        let page_size = stat.page_size as usize;
        let page_max_size = page_size - 16;
        let last_page_num = info.last_pgno;
        let max_num_pages = info.map_size / page_size;
        let leaf_pages_needed = size / page_max_size + 1;
        let branch_pages_needed = 24 * leaf_pages_needed / page_max_size + 1;
        let total_pages_needed = leaf_pages_needed + branch_pages_needed + MIN_PAGES;
        s_set_mapsize(self.x_env(), total_pages_needed + last_page_num, max_num_pages, page_size)
    }

    fn x_commit_transaction(&mut self) -> Result<(), CException> {
        debug_assert!(!self.m_TaxId2OffsetsList.is_empty());
        self.m_TaxId2OffsetsList.sort_unstable();
        self.x_increase_env_map_size()?;

        let mut j = 0;
        while j < self.m_TaxId2OffsetsList.len() {
            let mut txn = lmdb::txn::begin(self.x_env())?;
            let dbi = txn.dbi_open(taxid2offset_str, DatabaseFlags::CREATE | DatabaseFlags::DUP_SORT | DatabaseFlags::DUP_FIXED)?;
            let i = j;
            j = (i as u32).wrapping_add(self.m_MaxEntryPerTxn) as usize;
            if j > self.m_TaxId2OffsetsList.len() {
                j = self.m_TaxId2OffsetsList.len();
            }
            for (tax_id, offset) in &self.m_TaxId2OffsetsList[i..j] {
                if !txn.dbi_put(dbi, &tax_id.to_le_bytes(), &offset.to_le_bytes(), WriteFlags::APPEND_DUP)? {
                    NCBI_THROW!(CSeqDBException, eArgErr, STR!("taxid2offset error for tax id ", tax_id.to_string()));
                }
            }
            txn.commit()?;
        }
        Ok(())
    }

    /// Writes the taxonomy ids of each OID, and the positions where they end.
    fn x_create_oid_to_tax_ids_lookup_file(&mut self) -> Result<(), CException> {
        let Some(back) = self.m_TaxId2OidList.last() else {
            NCBI_THROW!(CSeqDBException, eArgErr, "No tax info for any oid");
        };
        let total_num_oids = (back.1 + 1) as u64;
        let filename = get_file_name_from_existing_lmdb_file(&self.m_Db, ELMDBFileType::eOid2TaxIds)?;
        let mut offset = 0u64;
        let mut os = CNcbiOfstream::new(&filename);
        let mut offsets = vec![0u32; total_num_oids as usize];
        os.write(&total_num_oids.to_le_bytes());
        // Write place holder
        for _ in 0..total_num_oids {
            os.write(&offset.to_le_bytes());
        }
        os.flush();

        let mut count = 0;
        let mut tmp_tax_ids: Vec<TTaxId> = Vec::new();
        for i in 0..self.m_TaxId2OidList.len() {
            if i > 0 && self.m_TaxId2OidList[i].1 != self.m_TaxId2OidList[i - 1].1 {
                if self.m_TaxId2OidList[i].1 - self.m_TaxId2OidList[i - 1].1 != 1 {
                    NCBI_THROW!(CSeqDBException, eArgErr, "Input id list not in ascending oid order");
                }
                offsets[count] = s_wirte_tax_ids(&mut os, &tmp_tax_ids);
                count += 1;
                tmp_tax_ids.clear();
            }
            tmp_tax_ids.push(self.m_TaxId2OidList[i].0);
        }
        offsets[count] = s_wirte_tax_ids(&mut os, &tmp_tax_ids);
        debug_assert!(count as TOid == self.m_TaxId2OidList.last().unwrap().1);
        s_write_offsets(&mut os, &mut offset, &offsets);
        Ok(())
    }

    /// Writes the OIDs of each taxonomy id, and collects the positions where they start.
    fn x_create_tax_id_to_oids_lookup_file(&mut self) -> Result<(), CException> {
        self.m_TaxId2OidList.sort_unstable();

        let filename = get_file_name_from_existing_lmdb_file(&self.m_Db, ELMDBFileType::eTaxId2Oids)?;
        let mut os = CNcbiOfstream::new(&filename);
        let mut offset = 0u64;
        let mut tmp_oids = Vec::new();
        for i in 0..self.m_TaxId2OidList.len() {
            if i > 0 && self.m_TaxId2OidList[i].0 != self.m_TaxId2OidList[i - 1].0 {
                let p = (self.m_TaxId2OidList[i - 1].0, offset);
                offset += s_wirte_oids(&mut os, &mut tmp_oids) as u64;
                self.m_TaxId2OffsetsList.push(p);
                tmp_oids.clear();
            }
            tmp_oids.push(self.m_TaxId2OidList[i].1);
        }
        let kv = (self.m_TaxId2OidList.last().unwrap().0, offset);
        s_wirte_oids(&mut os, &mut tmp_oids);
        self.m_TaxId2OffsetsList.push(kv);
        os.flush();
        os.close();
        Ok(())
    }

    fn x_resize(&mut self) {
        if self.m_TaxId2OidList.len() as u64 + 1 > self.m_ListCapacity {
            self.m_ListCapacity *= 2;
            self.m_TaxId2OidList.reserve(self.m_ListCapacity as usize - self.m_TaxId2OidList.len());
        }
    }
}

/// Returns the number of ids.
fn s_wirte_tax_ids(os: &mut CNcbiOfstream, tax_ids: &[TTaxId]) -> u32 {
    for tid in tax_ids {
        os.write(&tid.to_le_bytes());
    }
    tax_ids.len() as u32
}

/// Returns the number of bytes.
fn s_wirte_oids(os: &mut CNcbiOfstream, oids: &mut Vec<TOid>) -> u32 {
    x_sort_and_unique(oids);
    let num_oids = oids.len() as u32;
    os.write(&num_oids.to_le_bytes());
    for oid in oids {
        os.write(&oid.to_le_bytes());
    }
    (num_oids + 1) * 4
}

impl Drop for CWriteDB_TaxID {
    fn drop(&mut self) {
        terminate_in_destructor(self.x_create_oid_to_tax_ids_lookup_file());
        terminate_in_destructor(self.x_create_tax_id_to_oids_lookup_file());
        terminate_in_destructor(self.x_commit_transaction());
        self.m_Env = None;
        CBlastLMDBManager::get_instance().close_env(&self.m_Db);
        CFile::new(&STR!(self.m_Db, "-lock")).remove();
    }
}
