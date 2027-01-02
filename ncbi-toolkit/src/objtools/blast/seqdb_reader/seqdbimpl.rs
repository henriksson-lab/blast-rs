//! objtools/blast/seqdb_reader/seqdbimpl: a database as all its volumes together.
//!
//! The constructor for an object without a database is left out: only programs that write
//! databases use it. So is `SetVolsOidMaskType`, which nothing calls.
use super::r#impl::seqdbatlas::{CSeqDBAtlas, CSeqDBAtlasHolder, CSeqDBLockHold};
use super::r#impl::seqdbcol::CSeqDB_ColumnEntry;
use super::r#impl::seqdbgeneral::SSeqDBSlice;
use super::r#impl::seqdbtax::CSeqDBTaxInfo;
use super::r#impl::seqdbvol::{CSeqDBVol, INVALID_GI, TRangeList};
use super::seqdb::{CSeqDB, EOidListType, ESummaryType, TSequenceRanges, kOidNotFound};
use super::seqdbalias::CSeqDBAliasFile;
use super::seqdbblob::CBlastDbBlob;
use super::seqdbcommon::*;
use super::seqdbfilter::EMaskType;
use super::seqdbgimask::CSeqDBGiMask;
use super::seqdblmdbset::CSeqDBLMDBSet;
use super::seqdbobj::seq_db_sequence_hash;
use super::seqdboidlist::CSeqDBOIDList;
use super::seqdbvolset::CSeqDBVolSet;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbithr::CThread;
use crate::corelib::ncbitime::CTime;
use crate::corelib::string;
use crate::objects::*;
use crate::serial::{CEnumeratedTypeValues, CSerialException};
use crate::{NCBI_THROW, STR};
use crate::objmgr::shared_part::CGrowingList;
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicBool, AtomicI32, AtomicU64, Ordering::SeqCst};
use std::sync::{Arc, Mutex, MutexGuard, OnceLock, RwLock};

/// The same as in algo/blast/core/blast_seqsrc
pub const BLAST_SEQSRC_MINLENGTH: i32 = 10;

/// Algorithm ID management class.
///
/// Volumes may use one id for different masking algorithms. This gives each algorithm (told by
/// its description) an id that is unique in the database, and translates back to the volumes'.
pub struct CSeqDB_IdRemapper {
    /// Next synthetic id to assign.
    m_next_id: i32,
    /// Map algorithm id to description (global).
    m_id_to_desc: BTreeMap<i32, string>,
    /// Map algorithm description to id (global).
    m_desc_to_id: BTreeMap<string, i32>,
    /// Map from oid+algo to volume algorithm id.
    m_real_id_to_volume_id: BTreeMap<i32, BTreeMap<i32, i32>>,
    /// True if there is no data in this object, as far as is known.
    m_empty: bool,
    /// Cache of the last translation
    m_cache_real_algo: i32,
    m_cache_vol_index: i32,
    m_cache_vol_algo: i32,
}

impl CSeqDB_IdRemapper {
    pub fn new() -> Self {
        CSeqDB_IdRemapper {
            m_next_id: 100,
            m_id_to_desc: BTreeMap::new(),
            m_desc_to_id: BTreeMap::new(),
            m_real_id_to_volume_id: BTreeMap::new(),
            m_empty: true,
            m_cache_real_algo: -1,
            m_cache_vol_index: -1,
            m_cache_vol_algo: -1,
        }
    }

    pub fn empty(&self) -> bool {
        self.m_empty && self.m_id_to_desc.is_empty()
    }

    /// Indicate that the volumes were read, even if they had nothing.
    pub fn set_not_empty(&mut self) {
        self.m_empty = false;
    }

    pub fn get_id_list(&self, algorithms: &mut Vec<i32>) {
        algorithms.extend(self.m_id_to_desc.keys());
    }

    pub fn add_mapping(&mut self, vol_id: i32, id: i32, desc: &string) -> Result<(), CException> {
        let mut real_desc = desc.clone();
        let mut items = Vec::new();
        NStr::split(desc, b":", &mut items, 0)?;
        if items.len() == 4 {
            real_desc = items.swap_remove(2);
        }

        let found_id = self.m_id_to_desc.contains_key(&id);

        // Three possibilities:
        //
        // 1. ID and desc are both new or match, so no translation is needed.
        // 2. Desc exists with a different id; use that.
        // 3. ID exists, but desc is new; a new id is made.

        let mut real_id = id;

        if let Some(d) = self.m_desc_to_id.get(&real_desc) {
            real_id = *d;
        } else {
            if found_id {
                // The ID is already used, so pick a 'synthetic' id. We do this by starting
                // at some moderate value and trying each until one is free.

                while self.m_id_to_desc.contains_key(&self.m_next_id) {
                    self.m_next_id += 1;
                }
                real_id = self.m_next_id;
            }

            self.m_id_to_desc.insert(real_id, desc.clone());
            self.m_desc_to_id.insert(real_desc, real_id);
        }

        // Now add the real->vol translation.

        self.m_real_id_to_volume_id.entry(vol_id).or_default().insert(real_id, id);
        Ok(())
    }

    pub fn get_desc(&self, algorithm_id: i32) -> Option<&string> {
        self.m_id_to_desc.get(&algorithm_id)
    }

    /// As in the original, a failed translation is cached too: when asked again, this returns
    /// the result before it instead of failing.
    pub fn get_vol_algo(&mut self, vol_idx: i32, algo_id: i32) -> Result<i32, CException> {
        if algo_id != self.m_cache_real_algo || vol_idx != self.m_cache_vol_index {
            // Refresh the cache values.
            self.m_cache_vol_index = vol_idx;
            self.m_cache_real_algo = algo_id;
            self.m_cache_vol_algo = self.real_to_vol(vol_idx, algo_id)?;
        }

        Ok(self.m_cache_vol_algo)
    }

    pub fn real_to_vol(&self, vol_idx: i32, algo_id: i32) -> Result<i32, CException> {
        let Some(trans) = self.m_real_id_to_volume_id.get(&vol_idx) else {
            NCBI_THROW!(CSeqDBException, eArgErr, "Cannot find volume in algorithm map.");
        };

        let Some(id) = trans.get(&algo_id) else {
            NCBI_THROW!(CSeqDBException, eArgErr, "Cannot find volume algorithm in algorithm map.");
        };
        Ok(*id)
    }

    pub fn get_algo_id(&self, id: &string) -> Result<i32, CException> {
        let Some(i) = self.m_desc_to_id.get(id) else {
            NCBI_THROW!(CSeqDBException, eArgErr, "Cannot find string algorithm id in algorithm map.");
        };
        Ok(*i)
    }
}

impl Default for CSeqDB_IdRemapper {
    fn default() -> Self {
        Self::new()
    }
}

/// Values of a column id
const kUnknownTitle: i32 = -1;
const kColumnNotFound: i32 = -2;

/// The sequences that a thread is given in one go. The original keeps their lengths and addresses as well.
#[derive(Default)]
#[repr(align(128))] // in a cache line of its own, as each thread has one
struct SSeqResBuffer {
    /// starting oid for this buffer
    oid_start: i32,
    /// number of sequences checked out
    checked_out: i32,
    /// number of sequences
    results: i32,
}

/// The columns that were asked for
#[derive(Default)]
struct SColumns {
    m_column_info: Vec<Arc<SColumn>>,
    m_column_title_map: BTreeMap<string, i32>,
}

struct SColumn {
    entry: CSeqDB_ColumnEntry,
    /// The metadata, once they are asked for
    map: OnceLock<Arc<BTreeMap<string, string>>>,
}

/// For `m_cache_id_key`. 0 is none.
fn s_new_cache_id_key() -> u64 {
    static LAST_KEY: AtomicU64 = AtomicU64::new(0);
    LAST_KEY.fetch_add(1, SeqCst) + 1
}

/// The totals of `x_ScanTotals`
struct SScanTotals {
    oid_count: i32,
    base_count: u64,
    max_count: i32,
    min_count: i32,
}

pub struct CSeqDBImpl {
    m_oid_list: OnceLock<CSeqDBOIDList>,
    /// Start and end of the range of OIDs to iterate over
    m_restrict_begin: AtomicI32,
    m_restrict_end: AtomicI32,
    m_num_seqs: AtomicI32,
    m_exact_total_length: AtomicU64,
    m_max_length: AtomicI32,
    m_min_length: AtomicI32,
    m_date: OnceLock<string>,
    m_id_set: CSeqDBIdSet,
    m_columns: Mutex<SColumns>,
    m_gi_mask: Option<Mutex<CSeqDBGiMask>>,
    /// Column ID for masking data column
    m_mask_data_column: AtomicI32,
    m_algorithm_ids: Mutex<CSeqDB_IdRemapper>,
    /// Number of threads that search; 0 if there are no buffers
    m_num_threads: AtomicI32,
    /// At least `m_num_threads`. Those of fewer threads are kept for the next time.
    m_cached_seqs: CGrowingList<Mutex<SSeqResBuffer>>,
    m_db_names: string,
    /// Alias node hierarchy management object
    m_aliases: CSeqDBAliasFile,
    /// Set of volumes used by this database instance
    m_vol_set: CSeqDBVolSet,
    m_lmdb_set: CSeqDBLMDBSet,
    /// "Next" OID to return from `get_next_oid_chunk`
    m_next_chunk_oid: Mutex<i32>,
    m_num_seqs_stats: i32,
    m_num_oids: i32,
    m_total_length: u64,
    m_total_length_stats: u64,
    m_volume_length: u64,
    /// `p` for protein, `n` for nucleotide
    m_seq_type: u8,
    /// True if OID list setup is done (or was not required)
    m_oid_list_setup: AtomicBool,
    m_user_gi_list: Option<Arc<CSeqDBGiList>>,
    m_negative_list: Option<Arc<CSeqDBNegativeList>>,
    /// True if this configuration cannot deduce totals without a scan
    m_need_totals_scan: bool,
    m_use_gi_mask: bool,
    /// The buffer of each thread
    m_cache_id: RwLock<BTreeMap<i32, i32>>,
    /// A number for the contents of `m_cache_id`, which no other database has
    m_cache_id_key: AtomicU64,
    /// -1 when all buffers are assigned
    m_next_cache_id: AtomicI32,
    m_atlas: Arc<CSeqDBAtlas>,
    /// Keeps the atlas; must be dropped after everything that uses it.
    #[allow(dead_code)] // only kept alive
    m_atlas_holder: CSeqDBAtlasHolder,
}

impl CSeqDBImpl {
    pub fn new(
        db_name_list: &string,
        prot_nucl: u8,
        oid_begin: i32,
        oid_end: i32,
        gi_list: Option<Arc<CSeqDBGiList>>,
        neg_list: Option<Arc<CSeqDBNegativeList>>,
        idset: CSeqDBIdSet,
        use_atlas_lock: bool,
    ) -> Result<Self, CException> {
        let atlas_holder = CSeqDBAtlasHolder::new(use_atlas_lock)?;
        let atlas = &atlas_holder.get().clone();
        let aliases = CSeqDBAliasFile::new(atlas, db_name_list, prot_nucl, true)?;
        let vol_set = CSeqDBVolSet::new(atlas, aliases.get_volume_names(), prot_nucl, gi_list.as_ref(), neg_list.as_ref())?;
        let lmdb_set = CSeqDBLMDBSet::new(&vol_set)?;
        let use_gi_mask = aliases.has_gi_mask();

        let mut s = CSeqDBImpl {
            m_oid_list: OnceLock::new(),
            m_restrict_begin: AtomicI32::new(oid_begin),
            m_restrict_end: AtomicI32::new(oid_end),
            m_num_seqs: AtomicI32::new(0),
            m_exact_total_length: AtomicU64::new(0),
            m_max_length: AtomicI32::new(0),
            m_min_length: AtomicI32::new(0),
            m_date: OnceLock::new(),
            m_id_set: idset,
            m_columns: Default::default(),
            m_gi_mask: None,
            m_mask_data_column: AtomicI32::new(kUnknownTitle),
            m_algorithm_ids: Mutex::new(CSeqDB_IdRemapper::new()),
            m_num_threads: AtomicI32::new(0),
            m_cached_seqs: Default::default(),
            m_db_names: db_name_list.clone(),
            m_aliases: aliases,
            m_vol_set: vol_set,
            m_lmdb_set: lmdb_set,
            m_next_chunk_oid: Mutex::new(0),
            m_num_seqs_stats: 0,
            m_num_oids: 0,
            m_total_length: 0,
            m_total_length_stats: 0,
            m_volume_length: 0,
            m_seq_type: prot_nucl,
            m_oid_list_setup: AtomicBool::new(false),
            m_user_gi_list: gi_list,
            m_negative_list: neg_list,
            m_need_totals_scan: false,
            m_use_gi_mask: use_gi_mask,
            m_cache_id: RwLock::new(BTreeMap::new()),
            m_cache_id_key: AtomicU64::new(s_new_cache_id_key()),
            m_next_cache_id: AtomicI32::new(0),
            m_atlas: atlas.clone(),
            m_atlas_holder: atlas_holder,
        };

        if s.m_use_gi_mask {
            let mut mask_list = Vec::new();
            s.m_aliases.get_mask_list(&mut mask_list);
            s.m_gi_mask = Some(Mutex::new(CSeqDBGiMask::new(atlas, &mask_list)));
        }

        s.m_vol_set.optimize_gi_lists();

        // If there are no filters, there is no need for an OID list.
        let has_lists = s.m_user_gi_list.is_some() || s.m_negative_list.is_some();
        let oid_list_setup = !(s.m_aliases.has_filters()? || has_lists);
        s.m_oid_list_setup.store(oid_list_setup, SeqCst);

        s.m_volume_length = s.m_vol_set.get_volume_set_length();
        s.m_num_oids = s.x_get_num_oids()?;

        s.set_iteration_range(0, s.m_num_oids);

        // On an error the original releases what the volumes hold; here dropping does.

        // If GILISTs are used, the totals must be found by a scan.
        if has_lists || s.m_aliases.need_totals_scan(&s.m_vol_set) {
            s.m_need_totals_scan = true;
            s.x_init_id_set();
        }

        if !oid_list_setup && (oid_begin != 0 || oid_end != 0) {
            s.m_need_totals_scan = true;
        }

        if s.m_need_totals_scan {
            // This is a whole-database scan; it's always done in approximate length mode.

            let locked = CSeqDBLockHold::new(atlas);
            let t = s.x_scan_totals(true, true, &locked)?;
            drop(locked);
            *s.m_num_seqs.get_mut() = t.oid_count;
            s.m_total_length = t.base_count;
            *s.m_max_length.get_mut() = t.max_count;
            *s.m_min_length.get_mut() = t.min_count;
        } else {
            *s.m_num_seqs.get_mut() = s.x_get_num_seqs()?;
            s.m_total_length = s.m_aliases.get_total_length(&s.m_vol_set)?;
            *s.m_max_length.get_mut() = s.m_vol_set.get_max_length();
            let min_length = s.m_aliases.get_min_length(&s.m_vol_set)?;
            *s.m_min_length.get_mut() = if min_length <= 0 { BLAST_SEQSRC_MINLENGTH } else { min_length };
        }
        s.m_num_seqs_stats = s.x_get_num_seqs_stats()?;
        s.m_total_length_stats = s.m_aliases.get_total_length_stats(&s.m_vol_set)?;
        log_post(eDiag_Info, &STR!("Num of Seqs: ", s.get_num_seqs().to_string()));
        log_post(eDiag_Info, &STR!("Total Length: ", s.m_total_length.to_string()));

        s.set_iteration_range(oid_begin, oid_end);
        Ok(s)
    }

    /// Set the range of OIDs over which iteration goes; 0 and 0 mean all.
    pub fn set_iteration_range(&self, oid_begin: i32, oid_end: i32) {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);
        let num_oids = self.m_vol_set.get_num_oids();

        let mut restrict_begin = oid_begin.max(0);
        let mut restrict_end = oid_end.max(0);

        if oid_begin == 0 && oid_end == 0 {
            restrict_end = num_oids;
        } else {
            if oid_end == 0 || restrict_end > num_oids {
                restrict_end = num_oids;
            }
            if restrict_begin > restrict_end {
                restrict_begin = restrict_end;
            }
        }
        self.m_restrict_begin.store(restrict_begin, SeqCst);
        self.m_restrict_end.store(restrict_end, SeqCst);
    }

    /// Build the OID list. This unlocks the atlas.
    fn x_get_oid_list(&self, locked: &CSeqDBLockHold) -> Result<(), CException> {
        self.m_atlas.lock(locked);

        if !self.m_oid_list_setup.load(SeqCst) {
            // It's possible that several databases will be given, each of which has filters.
            let ft = self.m_aliases.get_filter_tree()?;

            if self.m_oid_list.get().is_none() {
                let oid_list = CSeqDBOIDList::new(&self.m_atlas, &self.m_vol_set, &ft, self.m_user_gi_list.as_ref(), self.m_negative_list.as_ref(), &self.m_lmdb_set)?;
                self.m_oid_list.get_or_init(|| oid_list);
            }
            self.m_oid_list_setup.store(true, SeqCst);

            if ft.has_filter() {
                // An alias file that has only a range of OIDs sets the range to iterate over.
                if let [node] = &ft.get_nodes()[..]
                    && let [alias_mask] = &node.get_filters()[..]
                        && alias_mask.get_type() == EMaskType::eOidRange {
                            self.set_iteration_range(alias_mask.get_begin(), alias_mask.get_end());
                        }
            }
        }

        self.m_atlas.unlock(locked);
        Ok(())
    }

    /// `if (! m_OidListSetup) x_GetOidList(locked)`
    fn x_need_oid_list(&self, locked: &CSeqDBLockHold) -> Result<(), CException> {
        if !self.m_oid_list_setup.load(SeqCst) {
            self.x_get_oid_list(locked)?;
        }
        Ok(())
    }

    /// Find an included OID, from the given one on.
    pub fn check_or_find_oid(&self, next_oid: &mut i32) -> Result<bool, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.x_check_or_find_oid(next_oid, &locked)
    }

    fn x_check_or_find_oid(&self, next_oid: &mut i32, locked: &CSeqDBLockHold) -> Result<bool, CException> {
        let mut success = true;

        // First check the range. As in the original this comes before the OID list is made,
        // which can change it.

        *next_oid = (*next_oid).max(self.m_restrict_begin.load(SeqCst));

        if *next_oid >= self.m_restrict_end.load(SeqCst) {
            success = false;
        }

        self.x_need_oid_list(locked)?;

        if success
            && let Some(oid_list) = self.m_oid_list.get() {
                success = oid_list.check_or_find_oid(next_oid);

                if *next_oid > self.m_restrict_end.load(SeqCst) {
                    success = false;
                }
            }

        Ok(success)
    }

    /// Return a chunk of at most `oid_size` OIDs, as a range or as a list. The place to go on
    /// from is kept in `state_obj`, or in the database.
    pub fn get_next_oid_chunk(
        &self,
        begin_chunk: &mut i32,
        end_chunk: &mut i32,
        oid_size: i32,
        oid_list: &mut Vec<i32>,
        state_obj: Option<&mut i32>,
    ) -> Result<EOidListType, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        let num_threads = self.m_num_threads.load(SeqCst);
        let cache_id = if num_threads != 0 { self.x_get_cache_id() } else { 0 };

        self.x_need_oid_list(&locked)?;
        self.m_atlas.lock(&locked);

        let (restrict_begin, restrict_end) = (self.m_restrict_begin.load(SeqCst), self.m_restrict_end.load(SeqCst));
        let mut next_chunk_oid;
        let state_obj = match state_obj {
            Some(state_obj) => state_obj,
            None => {
                next_chunk_oid = self.m_next_chunk_oid.lock().unwrap_or_else(|e| e.into_inner());
                &mut *next_chunk_oid
            }
        };

        // This has to be done before ">=end" check, to insure correctness in empty-range cases.

        if *state_obj < restrict_begin {
            *state_obj = restrict_begin;
        }

        // Case 1: Iteration's End.

        if *state_obj >= restrict_end {
            *begin_chunk = 0;
            *end_chunk = 0;

            return Ok(EOidListType::eOidRange);
        }

        *begin_chunk = *state_obj;

        // fill the cache for all sequence in mmaped slice
        if num_threads != 0 {
            let buffer = &mut *self.x_buffer(cache_id);
            self.x_fill_seq_buffer(buffer, *begin_chunk)?;
            *end_chunk = *begin_chunk + buffer.results;
        } else {
            *end_chunk = begin_chunk.wrapping_add(oid_size);
        }

        if *end_chunk > restrict_end {
            *end_chunk = restrict_end;
        }
        *state_obj = *end_chunk;

        // Case 2: Return a range

        let Some(list) = self.m_oid_list.get() else {
            return Ok(EOidListType::eOidRange);
        };

        // Case 3: Ones and Zeros

        let mut next_oid = *begin_chunk;
        if num_threads != 0 {
            oid_list.clear();
            while next_oid < *end_chunk {
                // Find next ordinal id, and save it if it falls within iteration range.
                if list.check_or_find_oid(&mut next_oid) && next_oid < *end_chunk {
                    oid_list.push(next_oid);
                    next_oid += 1;
                } else {
                    break;
                }
            }
        } else {
            oid_list.clear();
            while (oid_list.len() as i32) < oid_size {
                if next_oid >= restrict_end {
                    break;
                }
                // Find next ordinal id, and save it if it falls within iteration range.
                if list.check_or_find_oid(&mut next_oid) && next_oid < restrict_end {
                    oid_list.push(next_oid);
                    next_oid += 1;
                } else {
                    next_oid = restrict_end;
                    break;
                }
            }
            *state_obj = next_oid;
        }
        Ok(EOidListType::eOidList)
    }

    pub fn reset_internal_chunk_bookmark(&self) {
        *self.m_next_chunk_oid.lock().unwrap_or_else(|e| e.into_inner()) = 0;
    }

    /// Find the volume of an OID, and the OID in it.
    fn x_find_vol(&self, oid: i32) -> Result<(&CSeqDBVol, i32), CException> {
        let mut vol_oid = 0;
        match self.m_vol_set.find_vol(oid, &mut vol_oid) {
            Some(vol) => Ok((vol, vol_oid)),
            None => NCBI_THROW!(CSeqDBException, eArgErr, kOidNotFound),
        }
    }

    pub fn get_seq_length(&self, oid: i32) -> Result<i32, CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        if self.m_seq_type == b'p' { vol.get_seq_length_prot(vol_oid) } else { vol.get_seq_length_exact(vol_oid) }
    }

    pub fn get_seq_length_approx(&self, oid: i32) -> Result<i32, CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        if self.m_seq_type == b'p' { vol.get_seq_length_prot(vol_oid) } else { vol.get_seq_length_approx(vol_oid) }
    }

    /// `GetTaxIDs`: the taxonomy id of each GI. Added to what is in the map if `persist`.
    pub fn get_tax_ids_map(&self, oid: i32, gi_to_taxid: &mut BTreeMap<TGi, TTaxId>, persist: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if !persist {
            gi_to_taxid.clear();
        }

        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            for defline in defline_set.iter() {
                let Some(taxid) = defline.taxid else {
                    continue;
                };
                for seqid in &defline.seqid {
                    if let CSeq_id::e_Gi(gi) = seqid {
                        gi_to_taxid.insert(*gi, taxid);
                    }
                }
            }
        }
        Ok(())
    }

    /// `GetTaxIDs`: the taxonomy id of each defline that has one.
    pub fn get_tax_ids(&self, oid: i32, taxids: &mut Vec<TTaxId>, persist: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        if !persist {
            taxids.clear();
        }

        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            taxids.extend(defline_set.iter().filter_map(|defline| defline.taxid));
        }
        Ok(())
    }

    pub fn get_all_tax_ids(&self, oid: i32, taxids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            for defline in defline_set.iter() {
                taxids.extend(defline.get_tax_ids());
            }
        }
        Ok(())
    }

    /// `GetLeafTaxIDs`: the leaf taxonomy ids of each GI.
    pub fn get_leaf_tax_ids_map(&self, oid: i32, gi_to_taxid_set: &mut BTreeMap<TGi, BTreeSet<TTaxId>>, persist: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if !persist {
            gi_to_taxid_set.clear();
        }

        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            for defline in defline_set.iter() {
                for seqid in &defline.seqid {
                    if let CSeq_id::e_Gi(gi) = seqid {
                        gi_to_taxid_set.entry(*gi).or_default().extend(defline.get_leaf_tax_ids());
                    }
                }
            }
        }
        Ok(())
    }

    /// `GetLeafTaxIDs`: the leaf taxonomy ids of each defline, once for each GI that it has.
    pub fn get_leaf_tax_ids(&self, oid: i32, taxids: &mut Vec<TTaxId>, persist: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if !persist {
            taxids.clear();
        }

        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            for defline in defline_set.iter() {
                for seqid in &defline.seqid {
                    if seqid.is_gi() {
                        taxids.extend(defline.get_leaf_tax_ids());
                    }
                }
            }
        }
        Ok(())
    }

    pub fn get_bioseq(&self, oid: i32, target_gi: TGi, target_seq_id: Option<&CSeq_id>, seqdata: bool) -> Result<Option<CBioseq>, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        self.x_need_oid_list(&locked)?;
        self.m_atlas.unlock(&locked);

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_bioseq(vol_oid, target_gi, target_seq_id, seqdata)
    }

    /// Return a sequence that `get_sequence` gave.
    pub fn ret_sequence(&self) {
        if self.m_num_threads.load(SeqCst) != 0 {
            let cache_id = self.x_get_cache_id();
            self.x_buffer(cache_id).checked_out -= 1;
        }
    }

    fn x_ret_seq_buffer(&self, buffer: &mut SSeqResBuffer) -> Result<(), CException> {
        // client must return sequence before getting a new one
        if buffer.checked_out > 0 {
            NCBI_THROW!(CSeqDBException, eArgErr, "Sequence not returned.");
        }

        buffer.checked_out = 0;
        buffer.results = 0;
        Ok(())
    }

    /// Fill a buffer with an OID's sequence and those that follow, up to a slice's length.
    fn x_fill_seq_buffer(&self, buffer: &mut SSeqResBuffer, oid: i32) -> Result<(), CException> {
        // Must lock the atlas

        // clear the buffer first
        self.x_ret_seq_buffer(buffer)?;
        buffer.oid_start = oid;

        let (vol, mut vol_oid) = self.x_find_vol(oid)?;
        let mut tot_length = (self.m_atlas.get_slice_size() / (4 * self.m_num_threads.load(SeqCst).max(1)) as u64 + 1) as i64;
        let restrict_end = self.m_restrict_end.load(SeqCst);

        let next = |vol_oid: &mut i32| -> Result<i32, CException> {
            let (length, _) = vol.get_sequence(*vol_oid)?;
            *vol_oid += 1;
            Ok(length)
        };

        let mut length = next(&mut vol_oid)?;
        // must return at least one sequence
        if length < 0 {
            return Ok(());
        }
        loop {
            tot_length -= length as i64;
            buffer.results += 1;
            length = next(&mut vol_oid)?;
            if !(length >= 0 && tot_length >= length as i64 && vol_oid < restrict_end) {
                break;
            }
        }
        Ok(())
    }

    /// Get a sequence as the database has it: its length, and the data as `CSeqDBVol::get_sequence` gives them.
    pub fn get_sequence(&self, oid: i32) -> Result<(i32, &[u8]), CException> {
        if self.m_num_threads.load(SeqCst) != 0 {
            let cache_id = self.x_get_cache_id();
            let buffer = &mut *self.x_buffer(cache_id);
            if oid.wrapping_sub(buffer.oid_start) as u32 >= buffer.results as u32 {
                self.x_fill_seq_buffer(buffer, oid)?;
            }
            buffer.checked_out += 1;
        }

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_sequence(vol_oid)
    }

    pub fn get_seq_data(&self, oid: i32, begin: TSeqPos, end: TSeqPos) -> Result<CSeq_data, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_seq_data(vol_oid, begin, end)
    }

    /// Get a sequence, or a region of it, with ambiguities, in allocated memory.
    pub fn get_ambig_seq<B: TSeqDBBuffer>(
        &self,
        oid: i32,
        nucl_code: i32,
        region: Option<&SSeqDBSlice>,
        masks: Option<&mut TSequenceRanges>,
    ) -> Result<(B, i32), CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_ambig_seq(vol_oid, nucl_code, region, masks)
    }

    pub fn get_ambig_partial_seq<B: TSeqDBBuffer>(
        &self,
        oid: i32,
        nucl_code: i32,
        partial_ranges: &mut TSequenceRanges,
        masks: Option<&mut TSequenceRanges>,
    ) -> Result<(B, i32), CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_ambig_partial_seq(vol_oid, nucl_code, partial_ranges, masks)
    }

    pub fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        self.x_need_oid_list(&locked)?;

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_seq_ids(vol_oid)
    }

    pub fn get_seq_gi(&self, oid: i32) -> Result<TGi, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.x_get_seq_gi(oid, &locked)
    }

    fn x_get_seq_gi(&self, oid: i32, locked: &CSeqDBLockHold) -> Result<TGi, CException> {
        self.m_atlas.lock(locked);

        self.x_need_oid_list(locked)?;
        self.m_atlas.unlock(locked);

        let (vol, vol_oid) = self.x_find_vol(oid)?;

        // Try lookup into .nxg or .pxg file first
        let gi = vol.get_seq_gi(vol_oid)?;
        if gi >= ZERO_GI {
            return Ok(gi);
        }

        // Fall back to parsing deflines
        for id in vol.get_seq_ids(vol_oid)? {
            if let CSeq_id::e_Gi(gi) = id {
                return Ok(gi);
            }
        }

        // No GI found
        Ok(INVALID_GI)
    }

    pub fn get_num_seqs(&self) -> i32 {
        self.m_num_seqs.load(SeqCst)
    }
    pub fn get_num_seqs_stats(&self) -> i32 {
        self.m_num_seqs_stats
    }
    pub fn get_num_oids(&self) -> i32 {
        self.m_num_oids
    }
    pub fn get_total_length(&self) -> u64 {
        self.m_total_length
    }

    pub fn get_exact_total_length(&self) -> Result<u64, CException> {
        let mut total_length = self.m_exact_total_length.load(SeqCst);
        if total_length != 0 {
            return Ok(total_length);
        }

        if self.m_need_totals_scan {
            let locked = CSeqDBLockHold::new(&self.m_atlas);
            let t = self.x_scan_totals(false, true, &locked)?;
            self.m_num_seqs.store(t.oid_count, SeqCst);
            total_length = t.base_count;
            self.m_max_length.store(t.max_count, SeqCst);
            self.m_min_length.store(t.min_count, SeqCst);
        } else {
            total_length = self.m_total_length;
        }
        self.m_exact_total_length.store(total_length, SeqCst);
        Ok(total_length)
    }

    pub fn get_total_length_stats(&self) -> u64 {
        self.m_total_length_stats
    }
    pub fn get_volume_length(&self) -> u64 {
        self.m_volume_length
    }

    fn x_get_num_seqs(&self) -> Result<i32, CException> {
        // GetNumSeqs should not overflow, even for alias files.
        let rv = self.m_aliases.get_num_seqs(&self.m_vol_set)?;
        debug_assert!(rv & 0x7FFFFFFF == rv);
        Ok(rv as i32)
    }

    fn x_get_num_seqs_stats(&self) -> Result<i32, CException> {
        let rv = self.m_aliases.get_num_seqs_stats(&self.m_vol_set)?;
        debug_assert!(rv & 0x7FFFFFFF == rv);
        Ok(rv as i32)
    }

    fn x_get_num_oids(&self) -> Result<i32, CException> {
        let num_oids = self.m_vol_set.get_num_oids();

        // The aliases file may have more of these, because walking the alias tree will count
        // volumes each time they appear in the volume set.
        debug_assert!(num_oids as i64 <= self.m_aliases.get_num_oids(&self.m_vol_set)?);
        debug_assert!(num_oids >= 0);
        Ok(num_oids)
    }

    pub fn get_title(&self) -> Result<string, CException> {
        Ok(self.x_fix_string(&self.m_aliases.get_title(&self.m_vol_set)?))
    }

    pub fn get_seq_type(&self) -> u8 {
        self.m_vol_set.get_vol(0).map_or(b'-', |vol| vol.get_seq_type())
    }

    /// The most recent date of the volumes.
    pub fn get_date(&self) -> Result<string, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if let Some(date) = self.m_date.get() {
            return Ok(date.clone());
        }

        // Date format: "Mar 24, 2006  4:32 AM"
        // or "Mar 24, 2006  4:32 PM"

        let mut date = string::new();

        for vol in self.m_vol_set.vols() {
            let d = self.x_fix_string(vol.get_date());

            if date.is_empty() {
                date = d;
            } else if d != date {
                let later = (|| Ok::<_, CException>(CTime::from_string(&d, CSeqDB::kBlastDbDateFormat)? > CTime::from_string(&date, CSeqDB::kBlastDbDateFormat)?))();
                match later {
                    Ok(true) => date = d,
                    Ok(false) => {}
                    // Here I think it is better to pick any valid date than to propagate a
                    // string conversion exception.
                    Err(e) if e.is_a("CStringException") => {}
                    Err(e) => return Err(e),
                }
            }
        }

        Ok(self.m_date.get_or_init(|| date).clone())
    }

    pub fn get_hdr(&self, oid: i32) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.x_get_hdr(oid, &locked)
    }

    /// See `CSeqDBVol::set_cached_header`.
    pub fn set_cached_hdr(&self, oid: i32, bdls: Arc<CBlast_def_line_set>) -> Result<(), CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.set_cached_header(vol_oid, bdls);
        Ok(())
    }

    fn x_get_hdr(&self, oid: i32, locked: &CSeqDBLockHold) -> Result<Option<Arc<CBlast_def_line_set>>, CException> {
        self.m_atlas.lock(locked);

        self.x_need_oid_list(locked)?;
        self.m_atlas.unlock(locked);

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_filtered_header(vol_oid)
    }

    pub fn get_max_length(&self) -> i32 {
        self.m_max_length.load(SeqCst)
    }
    pub fn get_min_length(&self) -> i32 {
        self.m_min_length.load(SeqCst)
    }
    pub fn get_db_name_list(&self) -> &string {
        &self.m_db_names
    }
    pub fn get_gi_list(&self) -> Option<&Arc<CSeqDBGiList>> {
        self.m_user_gi_list.as_ref()
    }

    /// This is a work-around for bad data in the database; probably the fault of formatdb. The
    /// problem is that the database date field has an incorrect length - possibly a general
    /// problem with string handling in formatdb? In any case, this method trims a string to the
    /// minimum of its length and the position of the first NULL. This technique will not work if
    /// the date field is not null terminated, but apparently it usually or always is, in spite
    /// of the length bug.
    fn x_fix_string(&self, s: &string) -> string {
        s[..s.iter().position(|c| *c == 0).unwrap_or(s.len())].to_vec()
    }

    pub fn pig_to_oid(&self, pig: i32, oid: &mut i32) -> Result<bool, CException> {
        for i in 0..self.m_vol_set.get_num_vols() {
            if self.m_vol_set.get_vol(i).unwrap().pig_to_oid(pig, oid)? {
                *oid += self.m_vol_set.get_vol_oid_start(i);
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn oid_to_pig(&self, oid: i32, pig: &mut i32) -> Result<bool, CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_pig(vol_oid, pig)
    }

    pub fn ti_to_oid(&self, ti: i64, oid: &mut i32) -> Result<bool, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        self.x_need_oid_list(&locked)?;

        for i in 0..self.m_vol_set.get_num_vols() {
            if self.m_vol_set.get_vol(i).unwrap().ti_to_oid(ti, oid)? {
                *oid += self.m_vol_set.get_vol_oid_start(i);
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn gi_to_oid(&self, gi: TGi, oid: &mut i32) -> Result<bool, CException> {
        // This could be accelerated (a little) if a GI list is used. However, this should be done
        // (if at all) at the volume level, not in the VolSet, and definitely not here. The ISAM
        // file code could intersect the array of GIs found in the volume with the array of GIs
        // in the user provided GI list, using the translations from the latter to provide a
        // direct mapping.

        for i in 0..self.m_vol_set.get_num_vols() {
            if self.m_vol_set.get_vol(i).unwrap().gi_to_oid(gi, oid)? {
                *oid += self.m_vol_set.get_vol_oid_start(i);
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The same, if the OID is included in the database.
    pub fn gi_to_oidw_filter_check(&self, gi: TGi, oid: &mut i32) -> Result<bool, CException> {
        for i in 0..self.m_vol_set.get_num_vols() {
            *oid = -1;
            if self.m_vol_set.get_vol(i).unwrap().gi_to_oid(gi, oid)? {
                *oid += self.m_vol_set.get_vol_oid_start(i);

                let oid0 = *oid;
                if self.check_or_find_oid(oid)? && *oid == oid0 {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    pub fn oid_to_gi(&self, oid: i32, gi: &mut TGi) -> Result<bool, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        self.x_need_oid_list(&locked)?;

        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_gi(vol_oid, gi)
    }

    /// Is this OID in the database, with its filters?
    fn x_is_included(&self, oid: i32, locked: &CSeqDBLockHold) -> Result<bool, CException> {
        let mut oid2 = oid;
        Ok(self.x_check_or_find_oid(&mut oid2, locked)? && oid == oid2)
    }

    pub fn accession_to_oids(&self, acc: &string, oids: &mut Vec<i32>) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        self.x_need_oid_list(&locked)?;

        oids.clear();
        if self.m_lmdb_set.is_blast_db_version5() {
            let mut tmp = Vec::new();
            self.m_lmdb_set.accession_to_oids(acc, &mut tmp)?;
            for oid in tmp {
                if self.x_is_included(oid, &locked)? {
                    oids.push(oid);
                }
            }
        } else {
            let mut vol_oids = Vec::new();

            for vol_idx in 0..self.m_vol_set.get_num_vols() {
                // Append any additional OIDs from this volume's indices.
                self.m_vol_set.get_vol(vol_idx).unwrap().accession_to_oids(acc, &mut vol_oids)?;

                if vol_oids.is_empty() {
                    continue;
                }

                let vol_start = self.m_vol_set.get_vol_oid_start(vol_idx);

                for iter in &vol_oids {
                    let oid1 = *iter + vol_start;

                    // Remove OIDs already found in previous volumes.
                    if oids.contains(&oid1) {
                        continue;
                    }

                    // Filter out any oids not in the virtual oid bitmaps.
                    if self.x_is_included(oid1, &locked)? {
                        oids.push(oid1);
                    }
                }

                vol_oids.clear();
            }
        }
        Ok(())
    }

    /// Get the OIDs for taxonomy ids; `tax_ids` is left with those that were found.
    pub fn tax_ids_to_oids(&self, tax_ids: &mut BTreeSet<TTaxId>, rv: &mut Vec<TOid>) -> Result<(), CException> {
        rv.clear();
        if !self.m_lmdb_set.is_blast_db_version5() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Taxonomy list is not supported in v4 BLAST db");
        }
        let mut oids = Vec::new();
        self.m_lmdb_set.tax_ids_to_oids(tax_ids, &mut oids)?;
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        for oid in oids {
            if self.x_is_included(oid, &locked)? {
                rv.push(oid);
            }
        }
        Ok(())
    }

    /// Get all taxonomy ids of the database.
    pub fn get_db_tax_ids(&self, tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        self.x_need_oid_list(&locked)?;

        tax_ids.clear();
        if !self.m_lmdb_set.is_blast_db_version5() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Taxonomy list is not supported in v4 BLAST db");
        }
        if self.m_oid_list.get().is_some() {
            let mut oids = Vec::new();
            let mut oid = 0;
            while self.check_or_find_oid(&mut oid)? {
                oids.push(oid);
                oid += 1;
            }
            self.m_lmdb_set.get_tax_ids_for_oids(&oids, tax_ids)
        } else {
            self.m_lmdb_set.get_db_tax_ids(tax_ids)
        }
    }

    pub fn get_tax_ids_for_oids(&self, oids: &[TOid], tax_ids: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        if !self.m_lmdb_set.is_blast_db_version5() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Taxonomy list is not supported in v4 BLAST db");
        }
        self.m_lmdb_set.get_tax_ids_for_oids(oids, tax_ids)
    }

    /// One OID for each accession, or `kSeqDBEntryNotFound`.
    pub fn accessions_to_oids(&self, accs: &[string], oids: &mut Vec<TOid>) -> Result<(), CException> {
        oids.clear();
        if self.m_lmdb_set.is_blast_db_version5() {
            self.m_lmdb_set.accessions_to_oids(accs, oids)?;
            let locked = CSeqDBLockHold::new(&self.m_atlas);
            for oid in oids {
                if *oid != kSeqDBEntryNotFound && !self.x_is_included(*oid, &locked)? {
                    *oid = kSeqDBEntryNotFound;
                }
            }
        } else {
            for acc in accs {
                let mut tmp = Vec::new();
                self.accession_to_oids(acc, &mut tmp)?;
                oids.push(tmp.first().copied().unwrap_or(kSeqDBEntryNotFound));
            }
        }
        Ok(())
    }

    /// Get the OIDs of a Seq-id; if not `multi`, at most one from version 4 databases' indices.
    pub fn seqid_to_oids(&self, seqid_in: &CSeq_id, oids: &mut Vec<i32>, multi: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);

        self.x_need_oid_list(&locked)?;

        oids.clear();

        let is_bl_ord_id = matches!(seqid_in, CSeq_id::e_General(dbt) if dbt.db == b"BL_ORD_ID");
        if self.m_lmdb_set.is_blast_db_version5() && !is_bl_ord_id && is_string_id(seqid_in) {
            let mut tmp = Vec::new();
            if matches!(seqid_in, CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_)) {
                self.m_lmdb_set.accession_to_oids(&seqid_in.as_fasta_string(), &mut tmp)?;
            } else {
                self.m_lmdb_set.accession_to_oids(&seqid_in.get_seq_id_string(true), &mut tmp)?;
            }
            for oid in tmp {
                if self.x_is_included(oid, &locked)? {
                    oids.push(oid);
                }
            }
            return Ok(());
        }

        let mut vol_oids = Vec::new();

        // The original looks up a copy, as some platforms' volumes changed it.

        for vol_idx in 0..self.m_vol_set.get_num_vols() {
            // Append any additional OIDs from this volume's indices.
            self.m_vol_set.get_vol(vol_idx).unwrap().seqid_to_oids(seqid_in, &mut vol_oids)?;

            if vol_oids.is_empty() {
                continue;
            }

            let vol_start = self.m_vol_set.get_vol_oid_start(vol_idx);

            for iter in &vol_oids {
                let oid1 = *iter + vol_start;

                // Filter out any oids not in the virtual oid bitmaps.
                if self.x_is_included(oid1, &locked)? {
                    oids.push(oid1);

                    if !multi {
                        return Ok(());
                    }
                }
            }

            vol_oids.clear();
        }
        Ok(())
    }

    /// Find the OID at a residue offset, in all volumes joined.
    pub fn get_oid_at_offset(&self, mut first_seq: i32, mut residue: u64) -> Result<i32, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if first_seq >= self.m_num_oids {
            NCBI_THROW!(CSeqDBException, eArgErr, "OID not in valid range.");
        }

        if residue >= self.m_volume_length {
            NCBI_THROW!(CSeqDBException, eArgErr, "Residue offset not in valid range.");
        }

        let mut vol_start = 0;

        for volp in self.m_vol_set.vols() {
            let vol_cnt = volp.get_num_oids();
            let vol_len = volp.get_volume_length();

            // Both limits fit this volume, delegate to volume code.

            if first_seq < vol_cnt && residue < vol_len {
                return Ok(vol_start + volp.get_oid_at_offset(first_seq, residue)?);
            }

            // Adjust each limit.

            vol_start += vol_cnt;

            first_seq = if first_seq > vol_cnt { first_seq - vol_cnt } else { 0 };
            residue = residue.saturating_sub(vol_len);
        }

        NCBI_THROW!(CSeqDBException, eArgErr, "Could not find valid split point oid.");
    }

    /// The static `FindVolumePaths`.
    pub fn find_volume_paths_of(
        dbname: &string,
        prot_nucl: u8,
        paths: &mut Vec<string>,
        alias_paths: Option<&mut Vec<string>>,
        recursive: bool,
        expand_links: bool,
    ) -> Result<(), CException> {
        let use_atlas_lock = true;
        let ah = CSeqDBAtlasHolder::new(use_atlas_lock)?;
        let atlas = ah.get();

        // This constructor handles its own locking.
        let aliases = CSeqDBAliasFile::new(atlas, dbname, prot_nucl, expand_links)?;
        aliases.find_volume_paths(paths, alias_paths, recursive);
        Ok(())
    }

    pub fn find_volume_paths(&self, paths: &mut Vec<string>, alias: Option<&mut Vec<string>>, recursive: bool) {
        self.m_aliases.find_volume_paths(paths, alias, recursive);
    }

    pub fn get_alias_file_values(&self, afv: &mut TSeqDBAliasFileValues) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        self.m_aliases.get_alias_file_values(afv, &self.m_vol_set)
    }

    /// Count the included sequences and, if `lengths`, their residues.
    fn x_scan_totals(&self, approx: bool, lengths: bool, locked: &CSeqDBLockHold) -> Result<SScanTotals, CException> {
        let mut t = SScanTotals { oid_count: 0, base_count: 0, max_count: 0, min_count: i32::MAX };

        let mut oid = 0;
        while self.x_check_or_find_oid(&mut oid, locked)? {
            t.oid_count += 1;

            if lengths {
                let (volp, vol_oid) = self.x_find_vol(oid)?;

                let len = if self.m_seq_type == b'p' {
                    volp.get_seq_length_prot(vol_oid)?
                } else if approx {
                    volp.get_seq_length_approx(vol_oid)?
                } else {
                    volp.get_seq_length_exact(vol_oid)?
                };
                t.max_count = len.max(t.max_count);
                t.min_count = len.min(t.min_count);
                t.base_count = t.base_count.wrapping_add(len as u64);
            }
            oid += 1;
        }
        Ok(t)
    }

    pub fn get_tax_info(taxid: TTaxId, info: &mut SSeqDBTaxInfo) -> Result<(), CException> {
        if !CSeqDBTaxInfo::get_tax_names(taxid, info)? {
            NCBI_THROW!(CSeqDBException, eArgErr, format!("Taxid {taxid} not found"));
        }
        Ok(())
    }

    /// Returns the number of sequences and the total length for a kind of summary.
    pub fn get_totals(&self, sumtype: ESummaryType, oid_count: Option<&mut i32>, total_length: Option<&mut u64>, use_approx: bool) -> Result<(), CException> {
        let (count, length) = match sumtype {
            ESummaryType::eUnfilteredAll => (self.get_num_oids(), self.get_volume_length()),
            ESummaryType::eFilteredAll => (self.get_num_seqs(), self.get_total_length()),
            ESummaryType::eFilteredRange => {
                let locked = CSeqDBLockHold::new(&self.m_atlas);
                let t = self.x_scan_totals(use_approx, total_length.is_some(), &locked)?;
                (t.oid_count, t.base_count)
            }
        };
        if let Some(oid_count) = oid_count {
            *oid_count = count;
        }
        if let Some(total_length) = total_length {
            *total_length = length;
        }
        Ok(())
    }

    /// Get the data of a sequence as it is in the file, without decoding.
    pub fn get_raw_seq_and_ambig(&self, oid: i32) -> Result<(&[u8], &[u8]), CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.get_raw_seq_and_ambig(vol_oid)
    }

    pub fn get_gi_bounds(&self, low_id: Option<&mut TGi>, high_id: Option<&mut TGi>, count: Option<&mut i32>) -> Result<(), CException> {
        self.x_get_bounds("No GIs found.", low_id, high_id, count, |v, low, high, n| v.get_gi_bounds(low, high, n))
    }

    pub fn get_pig_bounds(&self, low_id: Option<&mut i32>, high_id: Option<&mut i32>, count: Option<&mut i32>) -> Result<(), CException> {
        self.x_get_bounds("No PIGs found.", low_id, high_id, count, |v, low, high, n| v.get_pig_bounds(low, high, n))
    }

    pub fn get_string_bounds(&self, low_id: Option<&mut string>, high_id: Option<&mut string>, count: Option<&mut i32>) -> Result<(), CException> {
        self.x_get_bounds("No strings found.", low_id, high_id, count, |v, low, high, n| v.get_string_bounds(low, high, n))
    }

    /// The body of these three: accumulates the minimum, the maximum and the count, as
    /// `s_AccumulateMinMaxCount` does, over the volumes that have such ids.
    fn x_get_bounds<TId: Ord + Default>(
        &self,
        not_found: &str,
        low_id: Option<&mut TId>,
        high_id: Option<&mut TId>,
        count: Option<&mut i32>,
        get: impl Fn(&CSeqDBVol, &mut TId, &mut TId, &mut i32) -> Result<(), CException>,
    ) -> Result<(), CException> {
        let mut total: Option<(TId, TId, i32)> = None;

        for vol in self.m_vol_set.vols() {
            let (mut vlow, mut vhigh, mut vcount) = (TId::default(), TId::default(), 0);

            get(vol, &mut vlow, &mut vhigh, &mut vcount)?;

            if vcount != 0 {
                total = Some(match total {
                    None => (vlow, vhigh, vcount),
                    Some((low, high, n)) => (low.min(vlow), high.max(vhigh), n + vcount),
                });
            }
        }

        let Some((low, high, n)) = total else {
            NCBI_THROW!(CSeqDBException, eArgErr, not_found);
        };
        if let Some(low_id) = low_id {
            *low_id = low;
        }
        if let Some(high_id) = high_id {
            *high_id = high;
        }
        if let Some(count) = count {
            *count = n;
        }
        Ok(())
    }

    pub fn set_offset_ranges(&self, oid: i32, offset_ranges: &TRangeList, append_ranges: bool, cache_data: bool) -> Result<(), CException> {
        let (vol, vol_oid) = self.x_find_vol(oid)?;
        vol.set_offset_ranges(vol_oid, offset_ranges, append_ranges, cache_data);
        Ok(())
    }

    pub fn flush_offset_range_cache(&self) {
        for volp in self.m_vol_set.vols() {
            volp.flush_offset_range_cache();
        }
    }

    pub fn get_sequence_hash(&self, oid: i32) -> Result<u32, CException> {
        let (datap, base_len) = self.get_ambig_seq::<Vec<u8>>(oid, kSeqDBNuclNcbiNA8, None, None)?;

        Ok(seq_db_sequence_hash(&datap[..base_len as usize]))
    }

    pub fn hash_to_oids(&self, hash: u32, oids: &mut Vec<i32>) -> Result<(), CException> {
        // It has not been decided whether there will be a way to get at this from an alias
        // file's filters; the OIDs found are checked with those there are.

        let locked = CSeqDBLockHold::new(&self.m_atlas);

        oids.clear();

        let mut vol_oids = Vec::new();

        for vol_idx in 0..self.m_vol_set.get_num_vols() {
            // Append any additional OIDs from this volume's indices.
            self.m_vol_set.get_vol(vol_idx).unwrap().hash_to_oids(hash, &mut vol_oids)?;

            let vol_start = self.m_vol_set.get_vol_oid_start(vol_idx);

            for iter in &vol_oids {
                let oid1 = *iter + vol_start;

                // Filter out any oids not in the virtual oid bitmaps.
                if self.x_is_included(oid1, &locked)? {
                    oids.push(oid1);
                }
            }

            vol_oids.clear();
        }
        Ok(())
    }

    fn x_init_id_set(&mut self) {
        if !self.m_id_set.blank() {
            return;
        }
        if let Some(l) = &self.m_user_gi_list {
            // Note: this returns a 'blank' IdSet list for positive lists that specify filtering
            // using CSeq-id objects.

            if l.get_num_gis() != 0 {
                let mut gis = Vec::new();
                l.get_gi_list(&mut gis);
                self.m_id_set = CSeqDBIdSet::from_ids(&gis, EIdSetType::eGi, true);
            } else if l.get_num_tis() != 0 {
                let mut tis = Vec::new();
                l.get_ti_list(&mut tis);
                self.m_id_set = CSeqDBIdSet::from_ids(&tis, EIdSetType::eTi, true);
            }
        } else if let Some(l) = &self.m_negative_list {
            if !l.get_gi_list().is_empty() {
                self.m_id_set = CSeqDBIdSet::from_ids(&l.get_gi_list(), EIdSetType::eGi, false);
            } else if !l.get_ti_list().is_empty() {
                self.m_id_set = CSeqDBIdSet::from_ids(&l.get_ti_list(), EIdSetType::eTi, false);
            } else if !l.get_si_list().is_empty() {
                self.m_id_set = CSeqDBIdSet::from_seq_ids(&l.get_si_list(), EIdSetType::eSi, false);
            }
        }
    }

    pub fn get_id_set(&self) -> &CSeqDBIdSet {
        &self.m_id_set
    }

    pub fn list_columns(&self, titles: &mut Vec<string>) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let mut all = BTreeSet::new();

        for vol in self.m_vol_set.vols() {
            vol.list_columns(&mut all)?;
        }

        *titles = all.into_iter().collect();
        Ok(())
    }

    /// Get an ID number for a given column title; negative if there is none.
    pub fn get_column_id(&self, title: &string) -> Result<i32, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.x_get_column_id(title, &locked)
    }

    fn x_get_column_id(&self, title: &string, locked: &CSeqDBLockHold) -> Result<i32, CException> {
        self.m_atlas.lock(locked);

        let m = &mut *self.m_columns.lock().unwrap_or_else(|e| e.into_inner());
        let mut col_id = m.m_column_title_map.get(title).copied().unwrap_or(kUnknownTitle);

        if col_id == kUnknownTitle {
            let mut vol_ids = Vec::new();

            let mut found = false;

            for volp in self.m_vol_set.vols() {
                let id = volp.get_column_id(title)?;
                vol_ids.push(id);

                if id >= 0 {
                    found = true;
                }
            }

            if found {
                col_id = m.m_column_info.len() as i32;
                m.m_column_info.push(Arc::new(SColumn { entry: CSeqDB_ColumnEntry::new(&vol_ids), map: OnceLock::new() }));
            } else {
                col_id = kColumnNotFound;
            }

            // Cache this lookup even if it failed (-1).

            m.m_column_title_map.insert(title.clone(), col_id);
        }

        Ok(col_id)
    }

    /// Get all column metadata; of volumes that define a key differently the last counts.
    pub fn get_column_meta_data(&self, column_id: i32) -> Result<Arc<BTreeMap<string, string>>, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let column = self.x_column(column_id);

        if column.map.get().is_none() {
            let mut map = BTreeMap::new();
            for (vol_idx, volp) in self.m_vol_set.vols().enumerate() {
                let vol_col_id = column.entry.get_volume_index(vol_idx as i32);

                if vol_col_id < 0 {
                    continue;
                }

                for (k, v) in volp.get_column_meta_data(vol_col_id)? {
                    map.entry(k.clone()).or_insert_with(|| v.clone());
                }
            }

            column.map.get_or_init(|| Arc::new(map));
        }

        Ok(column.map.get().unwrap().clone())
    }

    fn x_column(&self, column_id: i32) -> Arc<SColumn> {
        self.m_columns.lock().unwrap_or_else(|e| e.into_inner()).m_column_info[column_id as usize].clone()
    }

    /// Get column metadata of one volume.
    pub fn get_column_meta_data_volume(&self, column_id: i32, volname: &string) -> Result<&BTreeMap<string, string>, CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let entry = &self.x_column(column_id).entry;

        for (vol_idx, volp) in self.m_vol_set.vols().enumerate() {
            if volname != volp.get_vol_name() {
                continue;
            }

            let vol_col_id = entry.get_volume_index(vol_idx as i32);
            return volp.get_column_meta_data(vol_col_id);
        }

        NCBI_THROW!(CSeqDBException, eArgErr, "This column ID was not found.");
    }

    /// Fetch the data blob for the given column and oid.
    pub fn get_column_blob<'a>(&'a self, col_id: i32, oid: i32, blob: &mut CBlastDbBlob<'a>) -> Result<(), CException> {
        // This allows the caller to tell whether data was found.
        blob.clear();

        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let entry = &self.x_column(col_id).entry;

        // Find the volume for this OID.

        let (mut vol_idx, mut vol_oid) = (-1, -1);

        if let Some(vol) = self.m_vol_set.find_vol_idx(oid, &mut vol_oid, &mut vol_idx) {
            let vol_col_id = entry.get_volume_index(vol_idx);

            if vol_col_id >= 0 {
                vol.get_column_blob(vol_col_id, vol_oid, blob)?;
            }
        }
        Ok(())
    }

    fn x_get_mask_data_column(&self, locked: &CSeqDBLockHold) -> Result<i32, CException> {
        self.m_atlas.lock(locked);

        let mut mask_data_column = self.m_mask_data_column.load(SeqCst);
        if mask_data_column == kUnknownTitle {
            mask_data_column = self.x_get_column_id(&b"BlastDb/MaskData".to_vec(), locked)?;
            self.m_mask_data_column.store(mask_data_column, SeqCst);
        }

        debug_assert!(mask_data_column != kUnknownTitle);
        Ok(mask_data_column)
    }

    fn x_gi_mask(&self) -> Option<MutexGuard<'_, CSeqDBGiMask>> {
        Some(self.m_gi_mask.as_ref()?.lock().unwrap_or_else(|e| e.into_inner()))
    }

    fn x_algorithm_ids(&self) -> MutexGuard<'_, CSeqDB_IdRemapper> {
        self.m_algorithm_ids.lock().unwrap_or_else(|e| e.into_inner())
    }

    pub fn get_available_mask_algorithms(&self, algorithms: &mut Vec<i32>) -> Result<(), CException> {
        if let Some(gi_mask) = self.x_gi_mask() {
            gi_mask.get_available_mask_algorithms(algorithms);
            return Ok(());
        }

        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        self.x_build_mask_algorithm_list(&locked)?;

        algorithms.clear();
        self.x_algorithm_ids().get_id_list(algorithms);
        Ok(())
    }

    pub fn get_mask_algorithm_id(&self, algo: &string) -> Result<i32, CException> {
        if let Some(gi_mask) = self.x_gi_mask() {
            return gi_mask.get_algorithm_id(algo);
        }

        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        self.x_build_mask_algorithm_list(&locked)?;

        self.x_algorithm_ids().get_algo_id(algo)
    }

    /// A table of the masking algorithms; empty if there are none.
    pub fn get_available_mask_algorithm_descriptions(&self) -> Result<string, CException> {
        let mut algorithms = Vec::new();
        self.get_available_mask_algorithms(&mut algorithms)?;
        if algorithms.is_empty() {
            return Ok(string::new());
        }

        // `setw(n) << left`
        let pad = |s: &[u8], n: usize| {
            let mut s = s.to_vec();
            s.resize(s.len().max(n), b' ');
            s
        };

        let mut retval = b"\nAvailable filtering algorithms applied to database sequences:\n\n".to_vec();

        retval.extend(STR!(pad(b"Algorithm ID", 13), pad(b"Algorithm name", 40), pad(b"Algorithm options", 40), "\n"));
        for algo_id in algorithms {
            let (mut algo, mut algo_opts, mut algo_name) = (string::new(), string::new(), string::new());
            self.get_mask_algorithm_details(algo_id, &mut algo, &mut algo_name, &mut algo_opts)?;
            if algo_opts.is_empty() {
                algo_opts = b"default options used".to_vec();
            }
            let name = if s_is_numeric_id(&algo) { &algo_name } else { &algo };
            retval.extend(STR!(pad(algo_id.to_string().as_bytes(), 13), pad(name, 40), pad(&algo_opts, 40), "\n"));
        }
        Ok(retval)
    }

    pub fn get_mask_algorithm_details(&self, algorithm_id: i32, program: &mut string, program_name: &mut string, algo_opts: &mut string) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        let s = if let Some(mut gi_mask) = self.x_gi_mask() {
            Some(gi_mask.get_desc(algorithm_id)?.clone())
        } else {
            self.x_build_mask_algorithm_list(&locked)?;
            self.x_algorithm_ids().get_desc(algorithm_id).cloned()
        };

        let Some(s) = s else {
            NCBI_THROW!(
                CSeqDBException,
                eArgErr,
                STR!("Filtering algorithm ID ", algorithm_id.to_string(), " is not supported.\n", self.get_available_mask_algorithm_descriptions()?)
            );
        };

        s_get_details(&s, program, program_name, algo_opts)
    }

    /// Build the algorithm list, unless it is there.
    fn x_build_mask_algorithm_list(&self, locked: &CSeqDBLockHold) -> Result<(), CException> {
        self.m_atlas.lock(locked);

        let mut algorithm_ids = self.x_algorithm_ids();
        if !algorithm_ids.empty() {
            return Ok(());
        }

        let col_id = self.x_get_mask_data_column(locked)?;

        if col_id < 0 {
            // No mask data column exists, therefore, the algorithms list is empty, and we are done.
            return Ok(());
        }

        let entry = &self.x_column(col_id).entry;

        for (vol_idx, volp) in self.m_vol_set.vols().enumerate() {
            let vol_col_id = entry.get_volume_index(vol_idx as i32);

            // This volume does not have a masking column.
            if vol_col_id < 0 {
                continue;
            }

            // Get the algorithm IDs and descriptions for this volume, and compute the
            // translation.

            let volmap = volp.get_column_meta_data(vol_col_id)?;

            if let Some(dup) = s_check_unique_values(volmap)? {
                NCBI_THROW!(CSeqDBException, eArgErr, STR!("Error: volume (", volp.get_vol_name(), ") mask data has duplicates value (", dup, ")"));
            }

            for (id, desc1) in volmap {
                let id1 = NStr::string_to_int(id, 0, 10)?;

                algorithm_ids.add_mapping(vol_idx as i32, id1, desc1)?;
            }
        }

        // Mark the algorithm IDs as non-empty, even if no algorithms were found, so that this
        // method is not called again.

        algorithm_ids.set_not_empty();
        Ok(())
    }

    /// Get the masked ranges of a sequence, by the database's algorithm id.
    pub fn get_mask_data(&self, oid: i32, algo_id: i32, ranges: &mut TSequenceRanges) -> Result<(), CException> {
        // This reads the data written by CWriteDB_Impl::SetMaskData

        ranges.clear();

        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if self.m_gi_mask.is_some() {
            let gi = self.x_get_seq_gi(oid, &locked)?;
            return self.x_gi_mask().unwrap().get_mask_data(algo_id, gi, ranges);
        }

        self.x_build_mask_algorithm_list(&locked)?;

        let (mut vol_oid, mut vol_idx) = (0, -1);

        let Some(vol) = self.m_vol_set.find_vol_idx(oid, &mut vol_oid, &mut vol_idx) else {
            NCBI_THROW!(CSeqDBException, eArgErr, kOidNotFound);
        };

        // Get the data. As in the original the volume is asked for the database's column number.

        let mut blob = CBlastDbBlob::new(0);
        vol.get_column_blob(self.x_get_mask_data_column(&locked)?, vol_oid, &mut blob)?;

        // If there is mask data for this oid, find the correct algorithm.

        if blob.size() != 0 {
            let vol_algo_id = match self.x_algorithm_ids().get_vol_algo(vol_idx, algo_id) {
                Ok(id) => id,
                // indicates that masking algo not in this volume (should not be fatal)
                Err(e) if e.is_a("CSeqDBException") => return Ok(()),
                Err(e) => return Err(e),
            };

            s_read_ranges(vol_algo_id, ranges, &mut blob)?;
        }
        Ok(())
    }

    /// Set the number of threads that will search. With one thread there are no buffers, unless
    /// `force_mt`.
    pub fn set_number_of_threads(&self, mut num_threads: i32, force_mt: bool) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        self.m_atlas.lock(&locked);

        if num_threads < 1 {
            num_threads = 0;
        } else if num_threads == 1 {
            num_threads = if force_mt { 1 } else { 0 };
        }

        for buffer in self.m_cached_seqs.iter().skip(num_threads as usize) {
            self.x_ret_seq_buffer(&mut buffer.lock().unwrap_or_else(|e| e.into_inner()))?;
        }
        for _ in self.m_cached_seqs.iter().count()..num_threads as usize {
            self.m_cached_seqs.push(Default::default());
        }

        self.m_cache_id.write().unwrap_or_else(|e| e.into_inner()).clear();
        self.m_cache_id_key.store(s_new_cache_id_key(), SeqCst);
        self.m_next_cache_id.store(0, SeqCst);
        self.m_num_threads.store(num_threads, SeqCst);
        Ok(())
    }

    fn x_set_cache_id(&self, thread_id: i32) -> i32 {
        let mut cache_id = self.m_cache_id.write().unwrap_or_else(|e| e.into_inner());
        let id = self.m_next_cache_id.fetch_add(1, SeqCst);
        cache_id.insert(thread_id, id);
        if id + 1 == self.m_num_threads.load(SeqCst) {
            self.m_next_cache_id.store(-1, SeqCst);
        }
        id
    }

    /// The number of the buffer of this thread; the first to ask get one each.
    fn x_get_cache_id(&self) -> i32 {
        thread_local! {
            /// What the last call returned, and for which `m_cache_id_key`: most threads use one database.
            static LAST: Cell<(u64, i32)> = const { Cell::new((0, 0)) };
        }
        let key = self.m_cache_id_key.load(SeqCst);
        let (last_key, last_id) = LAST.get();
        if last_key == key {
            return last_id;
        }
        let id = self.x_find_cache_id();
        LAST.set((key, id));
        id
    }

    fn x_find_cache_id(&self) -> i32 {
        let thread_id = CThread::get_self() as i32;
        {
            let cache_id = self.m_cache_id.read().unwrap_or_else(|e| e.into_inner());
            if let Some(id) = cache_id.get(&thread_id) {
                return *id;
            }
            // As in the original, once all are given out any other thread gets the first.
            if self.m_next_cache_id.load(SeqCst) < 0 {
                return 0;
            }
        }
        self.x_set_cache_id(thread_id)
    }

    fn x_buffer(&self, cache_id: i32) -> MutexGuard<'_, SSeqResBuffer> {
        self.m_cached_seqs.get(cache_id as usize).expect("there is one for each thread").lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Set the membership bit of all volumes.
    pub fn set_vols_mem_bit(&self, mbit: i32) -> Result<(), CException> {
        for vol in self.m_vol_set.vols() {
            vol.set_mem_bit(mbit)?;
        }
        Ok(())
    }

    pub fn get_blast_db_version(&self) -> EBlastDbVersion {
        if self.m_lmdb_set.is_blast_db_version5() { eBDB_Version5 } else { eBDB_Version4 }
    }

    pub fn get_num_of_vols(&self) -> i32 {
        self.m_vol_set.get_num_vols()
    }

    pub fn get_lmdb_file_names(&self, lmdb_list: &mut Vec<string>) {
        self.m_lmdb_set.get_lmdb_file_names(lmdb_list);
    }

    /// Add the taxonomy ids of the first defline that has the Seq-id.
    fn x_get_tax_ids_for_seq_id(&self, seq_id: &CSeq_id, oid: i32, taxid_set: &mut BTreeSet<TTaxId>) -> Result<(), CException> {
        let locked = CSeqDBLockHold::new(&self.m_atlas);
        if let Some(defline_set) = self.x_get_hdr(oid, &locked)? {
            for defline in defline_set.iter() {
                if defline.seqid.iter().any(|df_seqid| df_seqid.r#match(seq_id)) {
                    taxid_set.extend(defline.get_tax_ids());
                    return Ok(());
                }
            }
        }
        Ok(())
    }

    pub fn get_tax_ids_for_seq_id(&self, seq_id: &CSeq_id, taxids: &mut Vec<TTaxId>) -> Result<(), CException> {
        let mut oids = Vec::new();
        self.seqid_to_oids(seq_id, &mut oids, true)?;
        taxids.clear();
        let mut taxid_set = BTreeSet::new();
        for oid in oids {
            self.x_get_tax_ids_for_seq_id(seq_id, oid, &mut taxid_set)?;
        }
        taxids.extend(taxid_set);
        Ok(())
    }
}

impl Drop for CSeqDBImpl {
    fn drop(&mut self) {
        // Prevent GetSequence() calls on this object; sequences not returned are an error in the
        // original, which a destructor can't report.
        // The volumes give back their files when they are dropped.
        let _ = self.set_number_of_threads(0, false);
    }
}

fn s_is_numeric_id(id: &string) -> bool {
    NStr::string_to_int(id, 0, 10).is_ok()
}

/// Finds a description that is there twice.
fn s_check_unique_values(m: &BTreeMap<string, string>) -> Result<Option<&string>, CException> {
    let mut seen = BTreeSet::new();

    for value in m.values() {
        let mut v = value.clone();
        let mut items = Vec::new();
        NStr::split(&v, b":", &mut items, 0)?;
        if items.len() == 4 {
            v = items.swap_remove(2);
        }

        if !seen.insert(v) {
            return Ok(Some(value));
        }
    }
    Ok(None)
}

/// Colons in the parts of a description are stored as character 1.
fn s_restore_colon(r#in: &string) -> string {
    r#in.iter().map(|c| if *c == 1 { b':' } else { *c }).collect()
}

/// Take a mask algorithm's description apart: "id:options" of a known program, or
/// "program:options:name:..." of others.
fn s_get_details(desc: &string, program: &mut string, program_name: &mut string, algo_opts: &mut string) -> Result<(), CException> {
    let mut items = Vec::new();
    NStr::split(desc, b":", &mut items, 0)?;

    if items.len() == 2 {
        let pid = NStr::string_to_int(&items[0], 0, 10)?;
        *program = items[0].clone();
        let Some(name) = Blast_filter_program_values::find_name(pid) else {
            NCBI_THROW!(CSerialException, eInvalidData, format!("invalid value of enumerated type: {pid}"));
        };
        *program_name = name.as_bytes().to_vec();
        *algo_opts = s_restore_colon(&items[1]);
    } else if items.len() == 4 {
        *program = s_restore_colon(&items[0]);
        *program_name = s_restore_colon(&items[2]);
        *algo_opts = s_restore_colon(&items[1]);
    } else {
        NCBI_THROW!(CSeqDBException, eArgErr, "Error in stored mask algorithm description data.");
    }
    Ok(())
}

/// Read the ranges of an algorithm from the masks of a sequence. All numbers have 4 bytes: the
/// original's `s_ReadRanges<SReadInt4>`, its only use.
fn s_read_ranges(vol_algo: i32, ranges: &mut TSequenceRanges, blob: &mut CBlastDbBlob) -> Result<(), CException> {
    let num_ranges = blob.read_int4()?;

    for _ in 0..num_ranges {
        let algo = blob.read_int4()?;
        let num_pairs = blob.read_int4()?;

        if algo == vol_algo {
            let src = blob.read_raw(num_pairs * 8)?;
            ranges.append_raw(src);
            break;
        }

        let skip_amt = num_pairs * 2 * 4;
        blob.seek_read(blob.get_read_offset() + skip_amt);
    }
    Ok(())
}
