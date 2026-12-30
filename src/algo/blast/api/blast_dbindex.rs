//! algo/blast/api/blast_dbindex: searches with an index of the database (megablast, `-use_index`).
//!
//! The original has one index for the whole process, `CIndexedDb::Index_Set_Instance`, and function pointers that are set
//! while it is used. Both are the same here. The search engine calls the functions at the end through its lookup table. An
//! exception can't pass through it: it is kept like those of the sequence source (seqsrc_seqdb) and the
//! thread finds no more seeds.
//!
//! Left out: the messages of `TRACE_DBINDEX`.
use super::blast_types::CBlastSeqLocWrap;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_extend::{BlastInitHitList, blast_init_hit_list_move, blast_init_hit_list_reset};
use crate::algo::blast::core::blast_options::{BlastInitialWordOptions, LookupTableOptions};
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::mb_indexed_lookup::*;
use crate::algo::blast::dbindex::dbindex::*;
use ncbi_toolkit::corelib::ncbidiag::*;
use ncbi_toolkit::corelib::ncbiexpt::{CException, throw};
use ncbi_toolkit::corelib::ncbifile::CMemoryFile;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::{seq_db_compare_volume, seq_db_resolve_db_path};
use ncbi_toolkit::{NCBI_THROW, STR};
use core::cell::UnsafeCell;
use core::ffi::{c_ulong, c_void};
use core::ptr::null_mut;
use std::any::Any;
use std::cmp::Ordering;
use std::sync::atomic::{AtomicPtr, AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Mutex, RwLock};

/// Exceptions of indexed searches. The texts of the codes: "eIndexInitError", "inconsistent database".
pub struct CIndexedDbException;
impl CIndexedDbException {
    /// Index initialization error.
    pub const eIndexInitError: i32 = 0;
    /// index-db inconsistency
    pub const eDBMismatch: i32 = 1;
}

/// Function type to inform the library that several threads are used for search.
pub type DbIndexSetUsingThreadsFnType = fn(bool);
/// Function type to tell the number of threads.
pub type DbIndexSetNumThreadsFnType = fn(usize);
/// Function type to set the query information: the lookup table, and the unmasked segments of the queries.
pub type DbIndexSetQueryInfoFnType = fn(*mut LookupTableWrap, &Arc<CBlastSeqLocWrap>);
/// Function type to run the seed search, for the sequences of the queries.
pub type DbIndexRunSearchFnType = fn(*mut BLAST_SequenceBlk, *mut LookupTableOptions, *mut BlastInitialWordOptions) -> Result<(), CException>;

/// No-op callback functions, for searches without an index
fn null_set_using_threads(_: bool) {}
fn null_set_num_threads(_: usize) {}
fn null_set_query_info(_: *mut LookupTableWrap, _: &Arc<CBlastSeqLocWrap>) {}
fn null_run_search(_: *mut BLAST_SequenceBlk, _: *mut LookupTableOptions, _: *mut BlastInitialWordOptions) -> Result<(), CException> {
    Ok(())
}

/// Global pointers to the callback functions
#[derive(Clone, Copy)]
struct SCallbacks {
    SetUsingThreadsFn: DbIndexSetUsingThreadsFnType,
    SetNumThreadsFn: DbIndexSetNumThreadsFnType,
    SetQueryInfoFn: DbIndexSetQueryInfoFnType,
    RunSearchFn: DbIndexRunSearchFnType,
}

const kNullCallbacks: SCallbacks = SCallbacks {
    SetUsingThreadsFn: null_set_using_threads,
    SetNumThreadsFn: null_set_num_threads,
    SetQueryInfoFn: null_set_query_info,
    RunSearchFn: null_run_search,
};

static s_Callbacks: RwLock<SCallbacks> = RwLock::new(kNullCallbacks);

/// The virtual methods of `CIndexedDb`: a set of index volumes
trait CIndexedDb: Any + Send + Sync {
    /// Unmasked query locations, that `set_query_info` keeps until the search
    fn locs_wrap_(&self) -> &Mutex<Option<Arc<CBlastSeqLocWrap>>>;

    /// Check whether any results were reported for a given subject sequence. `last_vol_id`: last used index volume of
    /// the thread. Returns eHasResults, eNoResults or eNotIndexed.
    unsafe fn check_oid(&self, oid: i32, last_vol_id: *mut i32) -> Result<EOidState, CException>;

    /// Function used by threads to indicate that they are done with iterating over the database.
    fn end_search_indication(&self, last_vol_id: i32);

    /// Run preliminary indexed search functionality.
    unsafe fn do_pre_search(&self, queries: *mut BLAST_SequenceBlk, lut_options: *mut LookupTableOptions, word_options: *mut BlastInitialWordOptions) -> Result<(), CException>;

    /// Set the current set of unmasked query segments.
    fn set_query_info(&self, locs_wrap: &Arc<CBlastSeqLocWrap>) {
        *self.locs_wrap_().lock().unwrap_or_else(|e| e.into_inner()) = Some(locs_wrap.clone());
    }

    /// Return results corresponding to a given subject sequence and chunk; they are moved to `init_hitlist`. Returns the word
    /// size used for the search, or 0 if there are none.
    unsafe fn get_results(&self, oid: TSeqNum, chunk: TSeqNum, init_hitlist: *mut BlastInitHitList) -> c_ulong;

    /// The minimum word size that the index can be searched with
    fn min_index_word_size(&self) -> Result<i32, CException>;
}

/// `CIndexedDb::Index_Set_Instance`: shared representation of the currently loaded index volumes
static Index_Set_Instance: RwLock<Option<Arc<dyn CIndexedDb>>> = RwLock::new(None);

fn s_instance() -> Option<Arc<dyn CIndexedDb>> {
    Index_Set_Instance.read().unwrap_or_else(|e| e.into_inner()).clone()
}

/// `results->GetResults(oid, chunk)` and what to do with them
unsafe fn s_move_results(results: &CSearchResults, oid: TSeqNum, chunk: TSeqNum, init_hitlist: *mut BlastInitHitList) -> c_ulong {
    let res = results.get_results_chunk(oid, chunk);
    if !res.is_null() {
        blast_init_hit_list_move(init_hitlist, res);
        results.get_word_size()
    } else {
        blast_init_hit_list_reset(init_hitlist);
        0
    }
}

/// Searches with an old style index: all volumes are searched before the preliminary stage.
struct CIndexedDb_Old {
    m_locs_wrap: Mutex<Option<Arc<CBlastSeqLocWrap>>>,
    /// Changes only in `do_pre_search`, when there are no threads.
    data: UnsafeCell<SOldData>,
    /// List of index volume names.
    index_names_: Vec<string>,
}

#[derive(Default)]
struct SOldData {
    /// Set of result sets, one per loaded index.
    results_: Vec<Option<CSearchResults>>,
    /// For each element `i` of results_ contains the oid of the last sequence of volume i, and one.
    seqmap_: Vec<TSeqNum>,
    /// Currently loaded index
    index_: Option<Box<dyn IDbIndex>>,
}

unsafe impl Send for CIndexedDb_Old {}
unsafe impl Sync for CIndexedDb_Old {}

impl CIndexedDb_Old {
    /// Find the volume containing the given oid.
    unsafe fn locate_index(&self, oid: TSeqNum) -> usize {
        let r = (*self.data.get()).seqmap_.iter().position(|&s| s > oid);
        debug_assert!(r.is_some());
        r.unwrap_or(0)
    }

    /// The results of the volume with the sequence, and the number of the sequence in it
    unsafe fn x_find(&self, mut oid: TSeqNum) -> (&CSearchResults, TSeqNum) {
        let i = self.locate_index(oid);
        let data = &*self.data.get();
        if i > 0 {
            oid = oid.wrapping_sub(data.seqmap_[i - 1]);
        }
        (data.results_[i].as_ref().expect("the volume was searched"), oid)
    }

    /// `indexnames`: names separated by spaces; each can be followed by a comma, something, a comma, the first volume, a comma,
    /// and the last volume to use
    fn new(indexnames: &string) -> Result<Self, CException> {
        let find_first_of = |s: &string, c: u8, start: usize| s.iter().skip(start).position(|&x| x == c).map(|i| i + start);
        let mut index_names_ = vec![];
        if !indexnames.is_empty() {
            let mut dbnames: Vec<string> = vec![];
            let mut start = Some(0);
            while let Some(s) = start {
                // Interpret indexname as a space separated list of database names.
                let end = find_first_of(indexnames, b' ', s);
                dbnames.push(indexnames[s..end.unwrap_or(indexnames.len())].to_vec());
                start = end.and_then(|end| indexnames[end..].iter().position(|&x| x != b' ').map(|i| i + end));
            }

            dbnames.sort_by(|a, b| unsafe {
                if seq_db_compare_volume(a, b) {
                    Ordering::Less
                } else if seq_db_compare_volume(b, a) {
                    Ordering::Greater
                } else {
                    Ordering::Equal
                }
            });

            for indexname in &dbnames {
                // Parse the indexname as a comma separated list
                let mut start_vol: c_ulong = 0;
                let mut stop_vol: c_ulong = 99;
                let mut end = find_first_of(indexname, b',', 0);
                let index_base = indexname[..end.unwrap_or(indexname.len())].to_vec();
                // the position behind the comma at `end`, if there is something
                let after = |end: Option<usize>| end.map(|end| end + 1).filter(|&start| start < indexname.len());

                if let Some(start) = after(end) {
                    end = find_first_of(indexname, b',', start);
                    if let Some(start) = after(end) {
                        end = find_first_of(indexname, b',', start);
                        let start_vol_str = &indexname[start..end.unwrap_or(indexname.len())];
                        if !start_vol_str.is_empty() {
                            start_vol = s_atoi(start_vol_str) as c_ulong;
                        }

                        if let Some(start) = after(end) {
                            end = find_first_of(indexname, b',', start);
                            let stop_vol_str = &indexname[start..end.unwrap_or(indexname.len())];
                            if !stop_vol_str.is_empty() {
                                stop_vol = s_atoi(stop_vol_str) as c_ulong;
                            }
                        }
                    }
                }

                if start_vol <= stop_vol {
                    let mut last_i: i64 = -1;
                    let mut i = start_vol as i64;
                    while i as c_ulong <= stop_vol {
                        let os = STR!(index_base, format!(".{i:02}.idx"));
                        let name = unsafe { seq_db_resolve_db_path(&os) }?;
                        if !name.is_empty() {
                            if i - last_i > 1 {
                                for j in last_i + 1..i {
                                    err_post(eDiag_Error, format!("Index volume {j} not resolved.").as_bytes());
                                }
                            }
                            index_names_.push(name);
                            last_i = i;
                        }
                        i = i.wrapping_add(1);
                    }
                }
            }
        }

        if index_names_.is_empty() {
            let msg = STR!("no index file specified or index '", indexnames, "*' not found.");
            NCBI_THROW!(CDbIndex_Exception, eBadOption = "bad index creation option", msg);
        }
        Ok(CIndexedDb_Old { m_locs_wrap: Mutex::new(None), data: UnsafeCell::default(), index_names_ })
    }

    /// Invoke the seed search procedure on each of the loaded index volumes.
    unsafe fn pre_search(&self, queries: *mut BLAST_SequenceBlk, locs: *mut BlastSeqLoc, lut_options: *mut LookupTableOptions, word_options: *mut BlastInitialWordOptions) -> Result<(), CException> {
        let sopt = SSearchOptions { word_size: (*lut_options).word_size as c_ulong, two_hits: (*word_options).window_size as c_ulong };
        let data = &mut *self.data.get();

        for (v, name) in self.index_names_.iter().enumerate() {
            let index = match CDbIndex::load(name, false) {
                Ok(index) => index,
                Err(e) => {
                    let msg = STR!("CIndexedDb: could not load index", name, ": ", e.what());
                    NCBI_THROW!(CIndexedDbException, eIndexInitError, msg);
                }
            };
            data.index_ = None;
            let index = data.index_.insert(index);
            data.results_.push(None);
            let s = data.seqmap_.last().copied().unwrap_or(0);
            data.seqmap_.push(s.wrapping_add(index.base().stop_seq().wrapping_sub(index.base().start_seq())));
            // for the chunks of a split query after the first one, this replaces the results of the chunk before
            data.results_[v] = Some(index.search(queries, locs, &sopt));
        }
        Ok(())
    }
}

/// `atoi`
fn s_atoi(s: &[u8]) -> i32 {
    let mut z = s.to_vec();
    z.push(0);
    unsafe { libc::atoi(z.as_ptr() as *const _) }
}

impl CIndexedDb for CIndexedDb_Old {
    fn locs_wrap_(&self) -> &Mutex<Option<Arc<CBlastSeqLocWrap>>> {
        &self.m_locs_wrap
    }

    unsafe fn check_oid(&self, oid: i32, _: *mut i32) -> Result<EOidState, CException> {
        let (results, oid) = self.x_find(oid as TSeqNum);
        Ok(if results.check_results(oid) { eHasResults } else { eNoResults })
    }

    /// Not used for old style index.
    fn end_search_indication(&self, _: i32) {}

    unsafe fn do_pre_search(&self, queries: *mut BLAST_SequenceBlk, lut_options: *mut LookupTableOptions, word_options: *mut BlastInitialWordOptions) -> Result<(), CException> {
        let locs_wrap = deref(self.m_locs_wrap.lock().unwrap_or_else(|e| e.into_inner()).clone())?;
        self.pre_search(queries, locs_wrap.get_locs(), lut_options, word_options)?;
        *self.m_locs_wrap.lock().unwrap_or_else(|e| e.into_inner()) = None;
        Ok(())
    }

    unsafe fn get_results(&self, oid: TSeqNum, chunk: TSeqNum, init_hitlist: *mut BlastInitHitList) -> c_ulong {
        let (results, oid) = self.x_find(oid);
        s_move_results(results, oid, chunk, init_hitlist)
    }

    fn min_index_word_size(&self) -> Result<i32, CException> {
        self.index_names_.first().map_or(Ok(0), s_get_minimum_supported_word_size_by_index)
    }
}

/// Information about one leaf index volume.
struct SVolumeDescriptor {
    /// OId of the first sequence of the volume.
    start_oid: usize,
    /// Number of sequences in the volume.
    n_oids: usize,
    /// Fully qualified name of the volume.
    name: string,
    /// Flag indicating that the volume has an index.
    has_index: bool,
}

/// Reference counted wrapper of a volume's search results
#[derive(Default)]
struct SVolResults {
    /// Search results for the volume.
    res: Option<CSearchResults>,
    /// How many threads still need the results.
    ref_count: i32,
}

/// Searches with a new style index: each volume of the database has its own, which is searched when the first thread
/// comes to it.
struct CIndexedDb_New {
    m_locs_wrap: Mutex<Option<Arc<CBlastSeqLocWrap>>>,
    /// Index volume descriptors.
    volumes_: Vec<SVolumeDescriptor>,
    /// Set of results of the volumes. They are set, and freed, under `mtx_`; the threads read them without, but only those
    /// that they are counted for.
    results_holder_: Vec<UnsafeCell<SVolResults>>,
    /// Mutex used for thread sync when loading and unloading volumes
    mtx_: Mutex<()>,
    /// Queries descriptor.
    queries_: AtomicPtr<BLAST_SequenceBlk>,
    /// Common search parameters.
    sopt_: Mutex<SSearchOptions>,
    /// Number of search threads.
    n_threads_: AtomicUsize,
}

unsafe impl Send for CIndexedDb_New {}
unsafe impl Sync for CIndexedDb_New {}

impl CIndexedDb_New {
    /// Create a list of individual database names from the space separated `db_spec`.
    fn parse_db_names(db_spec: &string, db_names: &mut Vec<string>) {
        db_names.extend(db_spec.split(|&c| c == b' ').map(<[u8]>::to_vec));
    }

    /// Generate a list of leaf database volumes: in the order of their OIDs.
    fn enumerate_db_volumes(db_names: &[string], db_vols: &mut Vec<string>) -> Result<(), CException> {
        let db = CSeqDB::from_dbs(db_names, ESeqType::eNucleotide, 0, 0, None)?;
        db.find_volume_paths(db_vols, true);
        Ok(())
    }

    /// When creating the list of volumes: the next oid
    fn get_next_unused_oid(volumes: &[SVolumeDescriptor]) -> usize {
        volumes.last().map_or(0, |vd| vd.start_oid + vd.n_oids)
    }

    /// Add the index volumes of a database volume. `partial` is set if it has none that can be used.
    fn add_index_info(volumes: &mut Vec<SVolumeDescriptor>, vol_name: &string, partial: &mut bool) -> Result<(), CException> {
        let mut idx_not_resolved = false;
        let dbnseq = {
            let db = CSeqDB::new_range(vol_name, ESeqType::eNucleotide, 0, 0, None, None)?;
            db.get_num_oids() as usize
        };
        let mut shdr = None;

        match get_index_super_header(&STR!(vol_name, ".shd")) {
            Ok(h) => shdr = Some(h),
            Err(e) => {
                err_post(eDiag_Info, &STR!("index superheader for volume ", vol_name, " was not loaded (", e.what(), ")"));
                idx_not_resolved = true;
            }
        }

        if let Some(shdr) = &shdr
            && shdr.get_num_seq() as usize != dbnseq
        {
            let msg = STR!("numbers of OIDs reported by the database and by the index do not match. Index for volume ", vol_name, " will not be used");
            err_post(eDiag_Error, &msg);
            idx_not_resolved = true;
        }

        if let Some(shdr) = &shdr
            && !idx_not_resolved
        {
            let curr_vols_size = volumes.len();
            let mut total_idxvol_oids = 0;

            for i in 0..shdr.get_num_vol() as usize {
                let name = unsafe { seq_db_resolve_db_path(&CIndexSuperHeader_Base::generate_index_volume_name(vol_name, i)) }?;

                if name.is_empty() {
                    err_post(eDiag_Error, &STR!("index volume ", name, " not resolved; index will not be used for ", vol_name));
                    idx_not_resolved = true;
                }

                if !idx_not_resolved {
                    let idxvol_oids = get_idx_vol_num_oids(&name)?;

                    if idxvol_oids == 0 {
                        idx_not_resolved = true;
                        err_post(eDiag_Error, &STR!("index volume ", name, " reports no sequences; index will not be used for ", vol_name));
                    } else {
                        let start_oid = Self::get_next_unused_oid(volumes);
                        volumes.push(SVolumeDescriptor { start_oid, n_oids: idxvol_oids, name, has_index: true });
                        total_idxvol_oids += idxvol_oids;
                    }
                }

                if idx_not_resolved {
                    volumes.truncate(curr_vols_size);
                    break;
                }
            }

            if !idx_not_resolved && dbnseq != total_idxvol_oids {
                let msg = STR!(
                    format!("total of oids reported by index volumes ({total_idxvol_oids}) does not match the number of oids reported by the superheader ({dbnseq}); index will not be used for "),
                    vol_name
                );
                err_post(eDiag_Error, &msg);
                volumes.truncate(curr_vols_size);
                idx_not_resolved = true;
            }
        }

        *partial = *partial || idx_not_resolved;

        if idx_not_resolved {
            let start_oid = Self::get_next_unused_oid(volumes);
            volumes.push(SVolumeDescriptor { start_oid, n_oids: dbnseq, name: vol_name.clone(), has_index: false });
        }
        Ok(())
    }

    /// Object constructor. `partial`: is set if a volume has no index
    fn new(indexname: &string, partial: &mut bool) -> Result<Self, CException> {
        *partial = false;
        let mut db_names = vec![];
        Self::parse_db_names(indexname, &mut db_names);
        let mut db_vol_names = vec![];
        Self::enumerate_db_volumes(&db_names, &mut db_vol_names)?;
        let mut volumes_ = vec![];
        for dbvi in &db_vol_names {
            Self::add_index_info(&mut volumes_, dbvi, partial)?;
        }

        if !volumes_.iter().any(|i| i.has_index) {
            NCBI_THROW!(CDbIndex_Exception, eBadOption = "bad index creation option", "no database volume has an index");
        }

        Ok(CIndexedDb_New {
            m_locs_wrap: Mutex::new(None),
            results_holder_: volumes_.iter().map(|_| UnsafeCell::default()).collect(),
            volumes_,
            mtx_: Mutex::new(()),
            queries_: AtomicPtr::new(null_mut()),
            sopt_: Mutex::default(),
            n_threads_: AtomicUsize::new(1),
        })
    }

    /// Find a volume containing the given subject ordinal id.
    fn find_volume(&self, oid: usize) -> usize {
        let r = self.volumes_.partition_point(|v| v.start_oid <= oid);
        debug_assert!(r != 0);
        r - 1
    }

    /// Update the seed set, if necessary: load the results of the volume that has `oid`, and give up those before it.
    unsafe fn update_index(&self, oid: i32, vol_idx: &mut i32) -> Result<(), CException> {
        let mut find_volume = true;

        if *vol_idx != LAST_VOL_IDX_INIT {
            let vd = &self.volumes_[*vol_idx as usize];
            if vd.start_oid + vd.n_oids > oid as usize {
                find_volume = false;
            }
        }

        if !find_volume {
            return Ok(());
        }
        let new_vol_idx = self.find_volume(oid as usize);
        let vi = &self.volumes_[new_vol_idx];
        if !vi.has_index {
            *vol_idx = new_vol_idx as i32;
            return Ok(());
        }
        let _lock = self.mtx_.lock().unwrap_or_else(|e| e.into_inner());
        let res = &mut *self.results_holder_[new_vol_idx].get();
        let min_vol_idx = if *vol_idx == -1 { 0 } else { *vol_idx as usize };

        if res.ref_count <= 0 {
            res.ref_count = res.ref_count.wrapping_add(self.n_threads_.load(Relaxed) as i32);
            debug_assert!(vi.has_index);
            // (The original also has an exception for a null pointer here, which its Load doesn't return.)
            let index = CDbIndex::load(&vi.name, false)?;
            let locs_wrap = deref(self.m_locs_wrap.lock().unwrap_or_else(|e| e.into_inner()).clone())?;
            let sopt = *self.sopt_.lock().unwrap_or_else(|e| e.into_inner());
            res.res = Some(index.search(self.queries_.load(Relaxed), locs_wrap.get_locs(), &sopt));
        }

        for i in min_vol_idx..new_vol_idx {
            self.x_release(i);
        }

        *vol_idx = new_vol_idx as i32;
        Ok(())
    }

    /// One thread doesn't need the results of the volume any more. The caller has `mtx_`.
    unsafe fn x_release(&self, vol_idx: usize) {
        let res = &mut *self.results_holder_[vol_idx].get();
        res.ref_count = res.ref_count.wrapping_sub(1);
        if res.ref_count == 0 {
            res.res = None;
        }
    }

    unsafe fn x_results(&self, vol_idx: usize) -> &CSearchResults {
        (&(*self.results_holder_[vol_idx].get()).res).as_ref().expect("the volume was searched")
    }

    /// Set the multiple threads flag. (The original keeps the flag as well, but only uses it here.)
    fn set_multiple_threads(&self, multiple_threads: bool) {
        if multiple_threads {
            self.n_threads_.store(0, Relaxed);
        }
    }

    /// Set the number of threads used for preliminary search.
    fn set_num_threads(&self, n_threads: usize) {
        debug_assert!(n_threads > 1);
        self.n_threads_.store(n_threads, Relaxed);
    }
}

impl CIndexedDb for CIndexedDb_New {
    fn locs_wrap_(&self) -> &Mutex<Option<Arc<CBlastSeqLocWrap>>> {
        &self.m_locs_wrap
    }

    unsafe fn check_oid(&self, oid: i32, last_vol_idx: *mut i32) -> Result<EOidState, CException> {
        if *last_vol_idx == LAST_VOL_IDX_NULL {
            let vi = &self.volumes_[self.find_volume(oid as usize)];
            return Ok(if vi.has_index { eHasResults } else { eNotIndexed });
        }

        self.update_index(oid, &mut *last_vol_idx)?;
        let vi = &self.volumes_[*last_vol_idx as usize];
        if !vi.has_index {
            return Ok(eNotIndexed);
        }
        let oid = (oid as usize).wrapping_sub(vi.start_oid) as TSeqNum;
        Ok(if self.x_results(*last_vol_idx as usize).check_results(oid) { eHasResults } else { eNoResults })
    }

    fn end_search_indication(&self, mut last_vol_idx: i32) {
        let _lock = self.mtx_.lock().unwrap_or_else(|e| e.into_inner());
        if last_vol_idx == LAST_VOL_IDX_INIT {
            last_vol_idx = 0;
        }
        for i in last_vol_idx as usize..self.volumes_.len() {
            unsafe { self.x_release(i) };
        }
    }

    unsafe fn do_pre_search(&self, queries: *mut BLAST_SequenceBlk, lut_options: *mut LookupTableOptions, word_options: *mut BlastInitialWordOptions) -> Result<(), CException> {
        self.queries_.store(queries, Relaxed);
        *self.sopt_.lock().unwrap_or_else(|e| e.into_inner()) = SSearchOptions { word_size: (*lut_options).word_size as c_ulong, two_hits: (*word_options).window_size as c_ulong };
        Ok(())
    }

    unsafe fn get_results(&self, oid: TSeqNum, chunk: TSeqNum, init_hitlist: *mut BlastInitHitList) -> c_ulong {
        let i = self.find_volume(oid as usize);
        let vi = &self.volumes_[i];
        debug_assert!(vi.start_oid <= oid as usize);
        debug_assert!(vi.start_oid + vi.n_oids > oid as usize);
        debug_assert!(vi.has_index);
        s_move_results(self.x_results(i), (oid as usize - vi.start_oid) as TSeqNum, chunk, init_hitlist)
    }

    fn min_index_word_size(&self) -> Result<i32, CException> {
        self.volumes_.first().map_or(Ok(0), |v| s_get_minimum_supported_word_size_by_index(&v.name))
    }
}

/// Run preliminary indexed search functionality.
fn indexed_db_run_search(queries: *mut BLAST_SequenceBlk, lut_options: *mut LookupTableOptions, word_options: *mut BlastInitialWordOptions) -> Result<(), CException> {
    let Some(idb) = s_instance() else { return Ok(()) };
    unsafe { idb.do_pre_search(queries, lut_options, word_options) }
}

/// `dynamic_cast<CIndexedDb_New *>(idb)`
fn s_as_new(idb: &Arc<dyn CIndexedDb>) -> Option<&CIndexedDb_New> {
    (&**idb as &dyn Any).downcast_ref()
}

/// Set whether multiple threads are used.
fn indexed_db_set_using_threads(multiple_threads: bool) {
    if let Some(idbn) = s_instance().as_ref().and_then(s_as_new) {
        idbn.set_multiple_threads(multiple_threads);
    }
}

/// Set the number of threads used for concurrent search.
fn indexed_db_set_num_threads(n_threads: usize) {
    if let Some(idbn) = s_instance().as_ref().and_then(s_as_new) {
        idbn.set_num_threads(n_threads);
    }
}

/// Set information about unmasked query segments.
fn indexed_db_set_query_info(lt_wrap: *mut LookupTableWrap, locs_wrap: &Arc<CBlastSeqLocWrap>) {
    let Some(idb) = s_instance() else { return };
    let get_results: unsafe extern "C-unwind" fn(i32, i32, *mut BlastInitHitList) -> c_ulong = s_mb_idb_get_results;
    let check_oid: unsafe extern "C-unwind" fn(i32, *mut i32) -> i32 = s_mb_idb_check_oid;
    let end_search_indication: unsafe extern "C-unwind" fn(i32) = s_mb_idx_end_search_indication;
    unsafe {
        (*lt_wrap).read_indexed_db = get_results as *mut c_void;
        (*lt_wrap).check_index_oid = check_oid as *mut c_void;
        (*lt_wrap).end_search_indication = end_search_indication as *mut c_void;
    }
    idb.set_query_info(locs_wrap);
}

fn s_get_minimum_supported_word_size_by_index(fname: &string) -> Result<i32, CException> {
    let index_map = CMemoryFile::new(fname)?;
    let header = unsafe { read_index_header::<false>(index_map.get_ptr() as *const TWord) }?;
    let rv = header.hkey_width_.wrapping_add(header.stride_).wrapping_sub(1) as i32;
    err_post(eDiag_Info, &STR!("Minimal supported word size in ", fname, " is ", rv.to_string()));
    Ok(rv)
}

fn s_check_min_word_size(word_size: i32) -> string {
    let Some(idb) = s_instance() else {
        return b"Empty index db instance".to_vec();
    };
    match idb.min_index_word_size() {
        Ok(min_ws) if word_size < min_ws => {
            *Index_Set_Instance.write().unwrap_or_else(|e| e.into_inner()) = None;
            format!("MegaBLAST database index requires word size greater than {min_ws}.").into_bytes()
        }
        Ok(_) => string::new(),
        Err(_) => b"Failed to read index MegaBLAST db min word size.".to_vec(),
    }
}

/// Load and initialize an index: `Reset(new ...)`
fn s_set_instance(idb: impl CIndexedDb) {
    *Index_Set_Instance.write().unwrap_or_else(|e| e.into_inner()) = Some(Arc::new(idb));
}

/// Initialize the indexing library. `indexname`: list of names; `old_style`: don't try a new style index; `partial`: is set if not
/// all volumes have an index. Returns an error message, empty if all is well.
pub fn db_index_init(indexname: &string, old_style: bool, partial: &mut bool, word_size: i32) -> Result<string, CException> {
    let mut result = string::new();
    *partial = false;

    if !old_style {
        err_post(eDiag_Info, &STR!("trying to load new style index at ", indexname));
        match CIndexedDb_New::new(indexname, partial) {
            Ok(idb) => {
                s_set_instance(idb);
                err_post(eDiag_Info, b"new style index loaded");
                if *partial {
                    err_post(eDiag_Info, b"some volumes are not resolved");
                }
                return Ok(s_check_min_word_size(word_size));
            }
            Err(e) if e.is_std() => return Err(e),
            Err(e) => {
                err_post(eDiag_Info, b"new style index failed to load");
                result = e.what();
            }
        }
    }

    err_post(eDiag_Info, &STR!("trying to load old style index at ", indexname));
    match CIndexedDb_Old::new(indexname) {
        Ok(idb) => {
            s_set_instance(idb);
            err_post(eDiag_Info, b"old style index loaded");
            return Ok(s_check_min_word_size(word_size));
        }
        Err(e) if e.is_std() => return Err(e),
        Err(e) => {
            err_post(eDiag_Info, b"old style index failed to load");
            result = STR!(result, "\n", e.what());
        }
    }
    Ok(result)
}

/// Set the appropriate callbacks for indexed search.
pub fn set_up_db_index_callbacks() {
    *s_Callbacks.write().unwrap_or_else(|e| e.into_inner()) = SCallbacks {
        SetUsingThreadsFn: indexed_db_set_using_threads,
        SetNumThreadsFn: indexed_db_set_num_threads,
        SetQueryInfoFn: indexed_db_set_query_info,
        RunSearchFn: indexed_db_run_search,
    };
}

/// Set the callbacks for searches without an index.
pub fn clear_db_index_callbacks() {
    *s_Callbacks.write().unwrap_or_else(|e| e.into_inner()) = kNullCallbacks;
}

/// Return the appropriate callback to set the concurrency state in the index structure.
pub fn get_db_index_set_using_threads_fn() -> DbIndexSetUsingThreadsFnType {
    s_Callbacks.read().unwrap_or_else(|e| e.into_inner()).SetUsingThreadsFn
}

/// Return the appropriate callback to set the number of threads in the index structure.
pub fn get_db_index_set_num_threads_fn() -> DbIndexSetNumThreadsFnType {
    s_Callbacks.read().unwrap_or_else(|e| e.into_inner()).SetNumThreadsFn
}

/// Return the appropriate callback to set query information in the index.
pub fn get_db_index_set_query_info_fn() -> DbIndexSetQueryInfoFnType {
    s_Callbacks.read().unwrap_or_else(|e| e.into_inner()).SetQueryInfoFn
}

/// Return the appropriate callback to run indexed seed search.
pub fn get_db_index_run_search_fn() -> DbIndexRunSearchFnType {
    s_Callbacks.read().unwrap_or_else(|e| e.into_inner()).RunSearchFn
}

unsafe extern "C-unwind" fn s_mb_idx_end_search_indication(last_vol_id: i32) {
    if let Some(idb) = s_instance() {
        idb.end_search_indication(last_vol_id);
    }
}

unsafe extern "C-unwind" fn s_mb_idb_check_oid(oid: i32, last_vol_id: *mut i32) -> i32 {
    debug_assert!(oid >= 0);
    let idb = s_instance().expect("an index is loaded");
    idb.check_oid(oid, last_vol_id).unwrap_or_else(|e| throw(e)) as i32
}

unsafe extern "C-unwind" fn s_mb_idb_get_results(oid_i: i32, chunk_i: i32, init_hitlist: *mut BlastInitHitList) -> c_ulong {
    debug_assert!(oid_i >= 0);
    debug_assert!(chunk_i >= 0);
    debug_assert!(!init_hitlist.is_null());
    s_instance().expect("an index is loaded").get_results(oid_i as TSeqNum, chunk_i as TSeqNum, init_hitlist)
}
