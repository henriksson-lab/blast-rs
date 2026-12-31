//! objtools/blast/seqdb_reader/impl/seqdb_lmdb: accessions and taxonomy ids of version 5 databases.
use crate::{NCBI_THROW, STR};
use super::super::seqdbcommon::*;
use super::seqdbfile::s_damaged;
use super::seqdbgeneral::CSeqDB_Path;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CFile, CMemoryFile};
use crate::corelib::string;
use crate::objects::{CSeq_id, TTaxId};
use crate::util::lmdbxx::{self as lmdb, *};
use std::sync::atomic::{AtomicBool, AtomicI32, Ordering::Relaxed};
use std::collections::BTreeSet;
use std::sync::Mutex;

pub const volinfo_str: &str = "volinfo";
pub const volname_str: &str = "volname";
pub const acc2oid_str: &str = "acc2oid";
pub const taxid2offset_str: &str = "taxid2offset";

#[derive(Clone, Copy, PartialEq)]
pub enum ELMDBFileType {
    eLMDB,
    eOid2SeqIds,
    eOid2TaxIds,
    eTaxId2Offsets,
    eTaxId2Oids,
    eLMDBFileTypeEnd,
}
use ELMDBFileType::*;

type EDbiType = usize;
const eDbiVolinof: EDbiType = 0;
const eDbiVolname: EDbiType = 1;
const eDbiAcc2oid: EDbiType = 2;
const eDbiTaxid2offset: EDbiType = 3;
const eDbiMax: usize = 4;

pub type MDB_env = lmdb_sys::MDB_env;

/// One open file, shared by all who read it.
struct CBlastEnv {
    m_filename: string,
    m_env: lmdb::env,
    m_count: u32,
    m_dbis: [MDB_dbi; eDbiMax],
}

impl CBlastEnv {
    fn new(fname: &string, file_type: ELMDBFileType) -> Result<Self, CException> {
        let mut e = CBlastEnv { m_filename: fname.clone(), m_env: lmdb::env::create()?, m_count: 1, m_dbis: [u32::MAX; eDbiMax] };
        const num_db: MDB_dbi = 3;
        e.m_env.set_max_dbs(num_db)?;

        let tf = CFile::new(fname);
        // The map size is set to the file size, rounded up.
        let read_map_size = ((tf.get_length() / 10000 + 1) * 10000) as u64;
        if !tf.exists() {
            NCBI_THROW!(
                CSeqDBException,
                eFileErr,
                STR!(
                    "File ",
                    fname,
                    " not found. If you renamed any BLAST database files, please use original file names, and makeblastdb to rename the database. If you deleted any BLAST database files, you need to recreate the database."
                )
            );
        }
        e.m_env.set_mapsize(read_map_size)?;
        if let Err(err) = e.m_env.open(&e.m_filename, lmdb_sys::MDB_NOSUBDIR | lmdb_sys::MDB_NOLOCK | lmdb_sys::MDB_RDONLY, 0o664) {
            NCBI_THROW!(CSeqDBException, eFileErr, STR!("LMDB runtime error: ", err.m_msg));
        }
        e.init_dbi(file_type)?;
        Ok(e)
    }

    /// An environment for writing
    fn new_write(fname: &string, map_size: u64) -> Result<Self, CException> {
        let e = CBlastEnv { m_filename: fname.clone(), m_env: lmdb::env::create()?, m_count: 1, m_dbis: [u32::MAX; eDbiMax] };
        const num_db: MDB_dbi = 3;
        e.m_env.set_max_dbs(num_db)?;

        log_post(eDiag_Info, &STR!("Initial Map Size: ", map_size.to_string()));
        // map_size 0 means use lmdb default
        if map_size != 0 {
            e.m_env.set_mapsize(map_size)?;
        }
        if let Err(err) = e.m_env.open(&e.m_filename, lmdb_sys::MDB_NOSUBDIR, 0o664) {
            NCBI_THROW!(CSeqDBException, eFileErr, STR!("LMDB runtime error: ", err.m_msg));
        }
        Ok(e)
    }

    fn init_dbi(&mut self, file_type: ELMDBFileType) -> Result<(), CException> {
        let txn = lmdb::txn::begin_rdonly(self.m_env.handle())?;
        if file_type == eLMDB {
            // A database made without parsing Seq-ids has no table of accessions.
            if let Ok(dbi) = txn.dbi_open(acc2oid_str, lmdb_sys::MDB_DUPSORT | lmdb_sys::MDB_DUPFIXED) {
                self.m_dbis[eDbiAcc2oid] = dbi;
            }
            self.m_dbis[eDbiVolname] = txn.dbi_open(volname_str, lmdb_sys::MDB_INTEGERKEY)?;
            self.m_dbis[eDbiVolinof] = txn.dbi_open(volinfo_str, lmdb_sys::MDB_INTEGERKEY)?;
        } else if file_type == eTaxId2Offsets {
            self.m_dbis[eDbiTaxid2offset] = txn.dbi_open(taxid2offset_str, 0)?;
        } else {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid lmdb file type");
        }

        txn.commit()
    }

    fn get_dbi(&self, dbi_type: EDbiType) -> Result<MDB_dbi, CException> {
        if self.m_dbis[dbi_type] == u32::MAX {
            let mut err: string = b"DB contains no ".to_vec();
            err.extend_from_slice(match dbi_type {
                eDbiVolinof | eDbiVolname => &b"vol info."[..],
                eDbiAcc2oid => b"accession info.",
                eDbiTaxid2offset => b"tax id info",
                _ => NCBI_THROW!(CSeqDBException, eArgErr, "Invalid dbi type"),
            });
            NCBI_THROW!(CSeqDBException, eArgErr, err);
        }
        Ok(self.m_dbis[dbi_type])
    }
}

/// Keeps each LMDB file open once per process, as LMDB demands.
pub struct CBlastLMDBManager {
    m_env_list: Mutex<Vec<CBlastEnv>>,
}

impl CBlastLMDBManager {
    pub fn get_instance() -> &'static CBlastLMDBManager {
        static LMDB_MANAGER: CBlastLMDBManager = CBlastLMDBManager { m_env_list: Mutex::new(Vec::new()) };
        &LMDB_MANAGER
    }

    pub fn get_read_env_vol(&self, fname: &string) -> Result<(*mut MDB_env, MDB_dbi, MDB_dbi), CException> {
        self.x_with_blast_env(fname, eLMDB, None, |p| {
            let db_volinfo = p.get_dbi(eDbiVolinof)?;
            let db_volname = p.get_dbi(eDbiVolname)?;
            Ok((p.m_env.handle(), db_volname, db_volinfo))
        })
    }

    pub fn get_read_env_acc(&self, fname: &string, opened: Option<&AtomicBool>) -> Result<(*mut MDB_env, MDB_dbi), CException> {
        self.x_with_blast_env(fname, eLMDB, opened, |p| Ok((p.m_env.handle(), p.get_dbi(eDbiAcc2oid)?)))
    }

    pub fn get_read_env_tax(&self, fname: &string, opened: Option<&AtomicBool>) -> Result<(*mut MDB_env, MDB_dbi), CException> {
        self.x_with_blast_env(fname, eTaxId2Offsets, opened, |p| Ok((p.m_env.handle(), p.get_dbi(eDbiTaxid2offset)?)))
    }

    /// `GetBlastEnv()`: finds or opens the file and adds a reference; another one if `opened` is
    /// given and not set yet, so that the file stays open until its owner closes it.
    fn x_with_blast_env<R>(
        &self,
        fname: &string,
        file_type: ELMDBFileType,
        opened: Option<&AtomicBool>,
        f: impl FnOnce(&CBlastEnv) -> Result<R, CException>,
    ) -> Result<R, CException> {
        let mut list = self.m_env_list.lock().unwrap_or_else(|e| e.into_inner());
        let i = match list.iter().position(|e| e.m_filename == *fname) {
            Some(i) => {
                list[i].m_count += 1;
                i
            }
            None => {
                list.push(CBlastEnv::new(fname, file_type)?);
                list.len() - 1
            }
        };
        if let Some(opened) = opened {
            if !opened.load(Relaxed) {
                list[i].m_count += 1;
                opened.store(true, Relaxed);
            }
        }
        f(&list[i])
    }

    /// The environment stays until `close_env()`.
    pub fn get_write_env(&self, fname: &string, map_size: u64) -> Result<*mut MDB_env, CException> {
        let mut list = self.m_env_list.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(e) = list.iter_mut().find(|e| e.m_filename == *fname) {
            e.m_count += 1;
            return Ok(e.m_env.handle());
        }
        let p = CBlastEnv::new_write(fname, map_size)?;
        let handle = p.m_env.handle();
        list.push(p);
        Ok(handle)
    }

    pub fn close_env(&self, fname: &string) {
        let mut list = self.m_env_list.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(i) = list.iter().position(|e| e.m_filename == *fname) {
            list[i].m_count -= 1;
            if list[i].m_count == 0 {
                list.remove(i);
            }
        }
    }
}

/// Class for reading the LMDB files of a database: accessions, volumes and taxonomy ids.
pub struct CSeqDBLMDB {
    m_lmdb_file: string,
    m_oid2seq_ids_file: string,
    m_oid2tax_ids_file: string,
    m_tax_id2oids_file: string,
    m_tax_id2offsets_file: string,
    m_lmdb_file_opened: AtomicBool,
    m_num_oids: AtomicI32,
}
fn s_get_oid(d: &[u8]) -> TOid {
    TOid::from_le_bytes([d[0], d[1], d[2], d[3]])
}

fn s_get_offset(d: &[u8]) -> u64 {
    u64::from_le_bytes([d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7]])
}

impl CSeqDBLMDB {
    pub fn new(fname: &string) -> Result<Self, CException> {
        Ok(CSeqDBLMDB {
            m_lmdb_file: fname.clone(),
            m_oid2seq_ids_file: get_file_name_from_existing_lmdb_file(fname, eOid2SeqIds)?,
            m_oid2tax_ids_file: get_file_name_from_existing_lmdb_file(fname, eOid2TaxIds)?,
            m_tax_id2oids_file: get_file_name_from_existing_lmdb_file(fname, eTaxId2Oids)?,
            m_tax_id2offsets_file: get_file_name_from_existing_lmdb_file(fname, eTaxId2Offsets)?,
            m_lmdb_file_opened: AtomicBool::new(false),
            m_num_oids: AtomicI32::new(0),
        })
    }

    /// The original's `catch (lmdb::error&)`, for the tables of accessions.
    fn x_acc_error(&self, e: CException) -> CException {
        self.x_lmdb_error(e, &self.m_lmdb_file, "Seqid list specified but no accession table is found in ", "Accessions to Oids lookup error in ")
    }

    /// The original's `catch (lmdb::error&)`, for the tables of taxonomy ids.
    fn x_tax_error(&self, e: CException) -> CException {
        self.x_lmdb_error(e, &self.m_tax_id2offsets_file, "No taxonomy info found in ", "Taxonomy Id to Oids lookup error in ")
    }

    fn x_lmdb_error(&self, e: CException, file: &string, not_found: &str, other: &str) -> CException {
        if e.class != LMDB_ERROR {
            return e;
        }
        let mut dbname = string::new();
        let p = CSeqDB_Path::new(file);
        p.find_base_name().get_string(&mut dbname);
        let msg = if e.m_err_code == MDB_NOTFOUND { not_found } else { other };
        CException::new(file!(), line!(), "CSeqDBException", CSeqDBException::eArgErr, STR!(msg, dbname))
    }

    /// Get OIDs for a single string accession; all of them if `allow_dup`, else the first.
    pub fn get_oid(&self, accession: &string, oids: &mut Vec<TOid>, allow_dup: bool) -> Result<(), CException> {
        self.x_get_oid(accession, oids, allow_dup).map_err(|e| self.x_acc_error(e))
    }

    fn x_get_oid(&self, accession: &string, oids: &mut Vec<TOid>, allow_dup: bool) -> Result<(), CException> {
        oids.clear();

        {
            let (env, dbi) = CBlastLMDBManager::get_instance().get_read_env_acc(&self.m_lmdb_file, Some(&self.m_lmdb_file_opened))?;
            let txn = lmdb::txn::begin_rdonly(env)?;
            let cursor = lmdb::cursor::open(&txn, dbi)?;

            if cursor.find(accession, MDB_SET)? {
                if let Some((_k, val)) = cursor.get(MDB_GET_CURRENT)? {
                    oids.push(s_get_oid(val));
                }
                if allow_dup {
                    while let Some((_k, val)) = cursor.get(MDB_NEXT_DUP)? {
                        oids.push(s_get_oid(val));
                    }
                }
            }
        }
        CBlastLMDBManager::get_instance().close_env(&self.m_lmdb_file);
        Ok(())
    }

    /// Get volume names and the number of OIDs of each volume.
    pub fn get_volumes_info(&self, vol_names: &mut Vec<string>, vol_num_oids: &mut Vec<TOid>) -> Result<(), CException> {
        let (env, db_volname, db_volinfo) = CBlastLMDBManager::get_instance().get_read_env_vol(&self.m_lmdb_file)?;
        vol_names.clear();
        vol_num_oids.clear();
        {
            let txn = lmdb::txn::begin_rdonly(env)?;

            let volinfo_entries = txn.dbi_entries(db_volinfo)?;
            let volname_entries = txn.dbi_entries(db_volname)?;
            if volinfo_entries != volname_entries {
                NCBI_THROW!(CSeqDBException, eArgErr, "Volinfo error ");
            }
            vol_names.resize(volinfo_entries, string::new());
            vol_num_oids.resize(volinfo_entries, 0);

            let cursor_volname = lmdb::cursor::open(&txn, db_volname)?;
            let cursor_volinfo = lmdb::cursor::open(&txn, db_volinfo)?;
            for i in 0..volinfo_entries {
                let data2find = (i as i32).to_ne_bytes();
                if cursor_volname.find(&data2find, MDB_SET)? {
                    if let Some((_k, val)) = cursor_volname.get(MDB_GET_CURRENT)? {
                        vol_names[i] = val.to_vec();
                    }
                    if cursor_volinfo.find(&data2find, MDB_SET)? {
                        if let Some((_k, val)) = cursor_volinfo.get(MDB_GET_CURRENT)? {
                            vol_num_oids[i] = s_get_oid(val);
                        }
                    } else {
                        NCBI_THROW!(CSeqDBException, eArgErr, STR!("No volinfo for ", vol_names[i]));
                    }
                }
            }
        }
        CBlastLMDBManager::get_instance().close_env(&self.m_lmdb_file);
        for n in vol_num_oids.iter() {
            self.m_num_oids.store(self.m_num_oids.load(Relaxed) + n, Relaxed);
        }
        Ok(())
    }

    /// Get OIDs for a vector of string accessions, `kSeqDBEntryNotFound` for the unknown ones.
    pub fn get_oids(&self, accessions: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        self.x_get_oids(accessions, oids).map_err(|e| self.x_acc_error(e))
    }

    fn x_get_oids(&self, accessions: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        oids.clear();
        oids.resize(accessions.len(), kSeqDBEntryNotFound);

        let (env, dbi) = CBlastLMDBManager::get_instance().get_read_env_acc(&self.m_lmdb_file, Some(&self.m_lmdb_file_opened))?;
        {
            let txn = lmdb::txn::begin_rdonly(env)?;
            let cursor = lmdb::cursor::open(&txn, dbi)?;
            for i in 0..accessions.len() {
                if cursor.find(&accessions[i], MDB_SET)? {
                    if let Some((_k, val)) = cursor.get(MDB_GET_CURRENT)? {
                        oids[i] = s_get_oid(val);
                    }
                }
            }
        }
        CBlastLMDBManager::get_instance().close_env(&self.m_lmdb_file);
        Ok(())
    }

    /// Get the OIDs whose Seq-ids are all in the list.
    pub fn negative_seq_ids_to_oids(&self, ids: &[string], rv: &mut Vec<TOid>) -> Result<(), CException> {
        rv.clear();
        let mut oids = Vec::new();
        self.get_oids(ids, &mut oids)?;

        let mut pairs: Vec<(TOid, &string)> = Vec::new();
        for i in 0..ids.len() {
            if oids[i] == kSeqDBEntryNotFound {
                continue;
            } else {
                pairs.push((oids[i], &ids[i]));
            }
        }
        if pairs.is_empty() {
            return Ok(());
        }
        pairs.sort_unstable();
        let oid_file = CMemoryFile::new(&self.m_oid2seq_ids_file)?;
        let lookup = CLookupSeqIds::new(&oid_file, &self.m_oid2seq_ids_file)?;

        let mut i = 0;
        while i < pairs.len() {
            let mut file_idlist = Vec::new();
            let mut input_idlist = Vec::new();
            let current_oid = pairs[i].0;
            lookup.get_seq_id_list_for_oid(current_oid, &mut file_idlist)?;
            while i < pairs.len() && current_oid == pairs[i].0 {
                input_idlist.push(pairs[i].1.clone());
                i += 1;
            }
            if s_compare_id_list(&file_idlist, &input_idlist)? {
                rv.push(current_oid);
            }
        }
        Ok(())
    }

    /// Get all taxonomy ids of the database.
    pub fn get_db_tax_ids(&self, tax_ids: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.x_get_db_tax_ids(tax_ids).map_err(|e| self.x_tax_error(e))?;
        CBlastLMDBManager::get_instance().close_env(&self.m_tax_id2offsets_file);
        Ok(())
    }

    fn x_get_db_tax_ids(&self, tax_ids: &mut Vec<TTaxId>) -> Result<(), CException> {
        tax_ids.clear();
        let (env, dbi) = CBlastLMDBManager::get_instance().get_read_env_tax(&self.m_tax_id2offsets_file, None)?;
        let txn = lmdb::txn::begin_rdonly(env)?;
        let cursor = lmdb::cursor::open(&txn, dbi)?;
        while let Some((key, _)) = cursor.get(MDB_NEXT)? {
            tax_ids.push(TTaxId::from_ne_bytes(key[..4].try_into().unwrap()));
        }
        Ok(())
    }

    /// Get the OIDs of taxonomy ids, sorted, and which of the taxonomy ids the database has.
    pub fn get_oids_for_tax_ids(&self, tax_ids: &BTreeSet<TTaxId>, oids: &mut Vec<TOid>, tax_ids_found: &mut Vec<TTaxId>) -> Result<(), CException> {
        self.x_get_oids_for_tax_ids(tax_ids, oids, tax_ids_found).map_err(|e| self.x_tax_error(e))
    }

    fn x_get_oids_for_tax_ids(&self, tax_ids: &BTreeSet<TTaxId>, oids: &mut Vec<TOid>, tax_ids_found: &mut Vec<TTaxId>) -> Result<(), CException> {
        oids.clear();
        tax_ids_found.clear();
        let mut offsets: Vec<u64> = Vec::new();

        let (env, dbi) = CBlastLMDBManager::get_instance().get_read_env_tax(&self.m_tax_id2offsets_file, None)?;
        {
            let txn = lmdb::txn::begin_rdonly(env)?;
            let cursor = lmdb::cursor::open(&txn, dbi)?;

            for itr in tax_ids {
                if cursor.find(&itr.to_ne_bytes(), MDB_SET)? {
                    if let Some((_k, val)) = cursor.get(MDB_GET_CURRENT)? {
                        offsets.push(s_get_offset(val));
                    }
                    while let Some((_k, val)) = cursor.get(MDB_NEXT_DUP)? {
                        offsets.push(s_get_offset(val));
                    }
                    tax_ids_found.push(*itr);
                }
            }
        }
        CBlastLMDBManager::get_instance().close_env(&self.m_tax_id2offsets_file);

        let mut oids_set = vec![false; self.m_num_oids.load(Relaxed) as usize];
        let oid_file = CMemoryFile::new(&self.m_tax_id2oids_file)?;
        let damaged = || s_damaged(&self.m_tax_id2oids_file);
        for offset in &offsets {
            let list = oid_file.get_data().get(*offset as usize..).and_then(|l| l.split_first_chunk::<4>()).ok_or_else(damaged)?;
            let num_of_oids = u32::from_ne_bytes(*list.0) as usize;
            for oid in list.1.get(..num_of_oids * 4).ok_or_else(damaged)?.chunks_exact(4) {
                let oid = u32::from_ne_bytes(*oid.first_chunk().unwrap());
                let found = oids_set.get_mut(oid as usize).ok_or_else(damaged)?;
                if !*found {
                    oids.push(oid as TOid);
                    *found = true;
                }
            }
        }

        let oids_sz = oids.len() as i32;
        if (oids_sz as f64) * (oids_sz as f64).ln() < self.m_num_oids.load(Relaxed) as f64 {
            oids.sort_unstable();
        } else {
            oids.clear();
            for i in 0..oids_set.len() {
                if oids_set[i] {
                    oids.push(i as TOid);
                }
            }
        }
        Ok(())
    }

    /// Get the OIDs whose taxonomy ids are all in the list, and which of the list the database has.
    pub fn negative_tax_ids_to_oids(&self, tax_ids: &BTreeSet<TTaxId>, rv: &mut Vec<TOid>, tax_ids_found: &mut Vec<TTaxId>) -> Result<(), CException> {
        rv.clear();
        let mut oids = Vec::new();
        self.get_oids_for_tax_ids(tax_ids, &mut oids, tax_ids_found)?;

        let oid_file = CMemoryFile::new(&self.m_oid2tax_ids_file)?;
        let tax_id_list: BTreeSet<TTaxId> = tax_ids_found.iter().copied().collect();
        let lookup = CLookupTaxIds::new(&oid_file, &self.m_oid2tax_ids_file)?;

        for oid in oids {
            let mut file_list = Vec::new();
            lookup.get_tax_id_list_for_oid(oid, &mut file_list)?;
            if file_list.len() > tax_ids.len() {
                continue;
            } else if file_list.iter().all(|t| tax_id_list.contains(t)) {
                rv.push(oid);
            }
        }
        Ok(())
    }

    /// Get the taxonomy ids of OIDs, added to the set.
    pub fn get_tax_ids_for_oids(&self, oids: &[TOid], tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        let oid_file = CMemoryFile::new(&self.m_oid2tax_ids_file)?;
        let lookup = CLookupTaxIds::new(&oid_file, &self.m_oid2tax_ids_file)?;
        let mut taxid_list = Vec::new();
        for oid in oids {
            lookup.get_tax_id_list_for_oid(*oid, &mut taxid_list)?;
            tax_ids.extend(&taxid_list);
        }
        Ok(())
    }
}

impl Drop for CSeqDBLMDB {
    fn drop(&mut self) {
        if self.m_lmdb_file_opened.load(Relaxed) {
            CBlastLMDBManager::get_instance().close_env(&self.m_lmdb_file);
            self.m_lmdb_file_opened.store(false, Relaxed);
        }
    }
}

/// Reader of the file that lists the Seq-ids of each OID: the number of OIDs, the end of each
/// one's data, and the data.
struct CLookupSeqIds<'a> {
    m_index: &'a [u8],
    m_data: &'a [u8],
    m_file: &'a string,
}

/// The two parts of such a file: the ends of the data, and the data.
fn s_split_lookup_file<'a>(file: &'a CMemoryFile, name: &'a string) -> Result<(&'a [u8], &'a [u8]), CException> {
    let Some((num_of_oids, rest)) = file.get_data().split_first_chunk::<8>() else {
        return Err(s_damaged(name));
    };
    rest.split_at_checked((u64::from_ne_bytes(*num_of_oids) as usize).saturating_mul(8)).ok_or_else(|| s_damaged(name))
}

/// The data of an OID, `size` bytes for each element.
fn s_lookup_data<'a>(index: &[u8], data: &'a [u8], oid: TOid, size: usize, name: &string) -> Result<&'a [u8], CException> {
    let end = |oid: TOid| index.get(oid as usize * 8..).and_then(|i| i.first_chunk()).map(|i| (u64::from_ne_bytes(*i) as usize).saturating_mul(size));
    let begin = if oid == 0 { Some(0) } else { end(oid - 1) };
    let (Some(begin), Some(end)) = (begin, end(oid)) else {
        return Err(s_damaged(name));
    };
    if begin >= end {
        return Ok(&[]);
    }
    data.get(begin..end).ok_or_else(|| s_damaged(name))
}

impl<'a> CLookupSeqIds<'a> {
    fn new(file: &'a CMemoryFile, name: &'a string) -> Result<Self, CException> {
        if file.get_data().is_empty() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Failed to open oid-to-seqid lookup file");
        }
        let (m_index, m_data) = s_split_lookup_file(file, name)?;
        Ok(CLookupSeqIds { m_index, m_data, m_file: name })
    }

    fn get_seq_id_list_for_oid(&self, oid: TOid, idlist: &mut Vec<string>) -> Result<(), CException> {
        let mut data = s_lookup_data(self.m_index, self.m_data, oid, 1, self.m_file)?;
        while let Some((id_len, mut rest)) = data.split_first() {
            let mut id_len = *id_len as usize;
            if id_len == 0xFF {
                let Some((len, r)) = rest.split_first_chunk() else {
                    return Err(s_damaged(self.m_file));
                };
                id_len = u32::from_ne_bytes(*len) as usize;
                rest = r;
            }
            let Some((id, rest)) = rest.split_at_checked(id_len) else {
                return Err(s_damaged(self.m_file));
            };
            idlist.push(id.to_vec());
            data = rest;
        }
        Ok(())
    }
}

/// `s.find_first_of(chars) == 0`
fn s_starts_with_any_of(s: &string, chars: &string) -> bool {
    s.first().is_some_and(|c| chars.contains(c))
}

/// True if all Seq-ids of the file are in the input. Both are sorted.
fn s_compare_id_list(file_idlist: &[string], input_idlist: &[string]) -> Result<bool, CException> {
    const FLAGS: i32 = CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK;
    let mut f_itr = 0;
    let mut i_itr = 0;

    while f_itr < file_idlist.len() && i_itr < input_idlist.len() {
        if input_idlist[i_itr] == file_idlist[f_itr] {
            i_itr += 1;
            f_itr += 1;
            continue;
        } else {
            let seq_id = CSeq_id::from_string(&input_idlist[i_itr], FLAGS)?;
            if matches!(&seq_id, CSeq_id::e_Pdb(p) if p.chain_id.is_none()) {
                let file_seqid = CSeq_id::from_string(&file_idlist[f_itr], FLAGS)?;
                if matches!(&file_seqid, CSeq_id::e_Pdb(p) if *p.mol == input_idlist[i_itr]) {
                    f_itr += 1;
                    let tmp_pdb = input_idlist[i_itr].clone();
                    while f_itr < file_idlist.len() && s_starts_with_any_of(&file_idlist[f_itr], &tmp_pdb) {
                        f_itr += 1;
                    }
                    while i_itr < input_idlist.len() && s_starts_with_any_of(&input_idlist[i_itr], &tmp_pdb) {
                        i_itr += 1;
                    }
                    continue;
                }
            } else {
                let file_seq_id = CSeq_id::from_string(&file_idlist[f_itr], FLAGS)?;
                if file_seq_id.get_seq_id_string(false) == input_idlist[i_itr] {
                    i_itr += 1;
                    if i_itr < input_idlist.len() && file_seq_id.get_seq_id_string(true) == input_idlist[i_itr] {
                        i_itr += 1;
                    }
                    f_itr += 1;
                    continue;
                }
            }
            break;
        }
    }

    Ok(f_itr == file_idlist.len())
}

/// Reader of the file that lists the taxonomy ids of each OID.
struct CLookupTaxIds<'a> {
    m_index: &'a [u8],
    m_data: &'a [u8],
    m_file: &'a string,
}

impl<'a> CLookupTaxIds<'a> {
    fn new(file: &'a CMemoryFile, name: &'a string) -> Result<Self, CException> {
        if file.get_data().is_empty() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Failed to open oid-to-taxids lookup file");
        }
        let (m_index, m_data) = s_split_lookup_file(file, name)?;
        Ok(CLookupTaxIds { m_index, m_data, m_file: name })
    }

    fn get_tax_id_list_for_oid(&self, oid: TOid, taxid_list: &mut Vec<TTaxId>) -> Result<(), CException> {
        taxid_list.clear();
        let data = s_lookup_data(self.m_index, self.m_data, oid, 4, self.m_file)?;
        taxid_list.extend(data.chunks_exact(4).map(|t| TTaxId::from_ne_bytes(*t.first_chunk().unwrap())));
        Ok(())
    }
}

/// Build the canonical LMDB file name for BLAST databases.
pub fn build_lmdb_file_name(basename: &string, is_protein: bool, use_index: bool, index: u32) -> Result<string, CException> {
    if basename.is_empty() {
        // std::invalid_argument
        return Err(CException::new(file!(), line!(), "std::invalid_argument", 0, b"Basename is empty".to_vec()));
    }

    let mut vol_str = string::new();
    if use_index {
        vol_str = STR!(if index > 9 { "." } else { ".0" }, index.to_string());
    }
    Ok(STR!(basename, vol_str, if is_protein { ".pdb" } else { ".ndb" }))
}

/// Get the name of another LMDB-related file, given the main one.
pub fn get_file_name_from_existing_lmdb_file(lmdb_filename: &string, file_type: ELMDBFileType) -> Result<string, CException> {
    let filename = &lmdb_filename[..lmdb_filename.len().saturating_sub(2)];
    Ok(STR!(
        filename,
        match file_type {
            eLMDB => "db",
            eOid2SeqIds => "os",
            eOid2TaxIds => "ot",
            eTaxId2Offsets => "tf",
            eTaxId2Oids => "to",
            eLMDBFileTypeEnd => NCBI_THROW!(CSeqDBException, eArgErr, "Invalid LMDB file type"),
        }
    ))
}
