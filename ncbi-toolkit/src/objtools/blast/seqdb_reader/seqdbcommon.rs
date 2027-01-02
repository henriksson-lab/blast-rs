//! objtools/blast/seqdb_reader/seqdbcommon
//!
//! Definitions of various helper functions for SeqDB.
use super::r#impl::seqdbatlas::CSeqDBAtlas;
use super::r#impl::seqdbgeneral::*;
use super::seqidlist_reader::CBlastSeqidlistFile;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CDirEntry, CFile, CMemoryFile};
use crate::corelib::ncbistr::{CTempString, NStr, find};
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::{NPOS, string};
use crate::objects::general::CObject_id;
use crate::objects::seqloc::CSeq_id;
use crate::objects::{TGi, TTaxId};
use crate::{NCBI_THROW, STR};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{RwLock, RwLockReadGuard, RwLockWriteGuard};

/// Exceptions thrown by SeqDB.
pub struct CSeqDBException;
impl CSeqDBException {
    /// Argument validation failed.
    pub const eArgErr: i32 = 0;
    /// Files were missing or contents were incorrect.
    pub const eFileErr: i32 = 1;
    /// Memory allocation failed.
    pub const eMemErr: i32 = 2;
    /// DB version error
    pub const eVersionErr: i32 = 3;
    /// No Tax Id Found
    pub const eTaxidErr: i32 = 4;
    /// Too many open files
    pub const eTooManyOpenFiles: i32 = 5;
    pub const eMemoryMappingFailure: i32 = 6;
}

pub type EBlastDbVersion = i32;
pub const eBDB_Version4: EBlastDbVersion = 4;
pub const eBDB_Version5: EBlastDbVersion = 5;

/// `blastdb::TOid`
pub type TOid = i32;

/// Used to request ambiguities in Ncbi/NA8 format.
pub const kSeqDBNuclNcbiNA8: i32 = 0;
/// Used to request ambiguities in BLAST/NA8 format.
pub const kSeqDBNuclBlastNA8: i32 = 1;

/// Sequence not in database
pub const kSeqDBEntryNotFound: TOid = -1;
/// Several entries found for one id
pub const kSeqDBEntryDuplicate: TOid = -2;

/// What a sequence with ambiguities is written to: an array of the caller's choice, where the original has `ESeqDBAllocType`
pub trait TSeqDBBuffer: std::ops::DerefMut<Target = [u8]> + Sized {
    /// None if there isn't enough memory
    fn with_zeros(length: usize) -> Option<Self>;
}

impl TSeqDBBuffer for Vec<u8> {
    fn with_zeros(length: usize) -> Option<Self> {
        Some(vec![0; length])
    }
}

/// Trace ID. `CSeqDBIsam` has its own `TTi`, which is signed.
pub type TTi = u64;
/// PIG identifiers
pub type TPig = u32;

/// Blast DB v5 seqid list info
#[derive(Clone, Debug)]
pub struct SBlastSeqIdListInfo {
    pub is_v4: bool,
    pub file_size: u64,
    pub num_ids: u64,
    pub title: string,
    pub create_date: string,
    pub db_vol_length: u64,
    pub db_create_date: string,
    pub db_vol_names: string,
}

impl Default for SBlastSeqIdListInfo {
    fn default() -> Self {
        SBlastSeqIdListInfo {
            is_v4: true,
            file_size: 0,
            num_ids: 0,
            title: string::new(),
            create_date: string::new(),
            db_vol_length: 0,
            db_create_date: string::new(),
            db_vol_names: string::new(),
        }
    }
}

/// Oid Mask Type
pub type EOidMaskType = i32;
pub const fNone: EOidMaskType = 0x0;
pub const fExcludeModel: EOidMaskType = 0x01;

/// Various identifier formats used in Id lookup
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESeqDBIdType {
    /// Genomic ID is a relatively stable numeric identifier for sequences.
    eGiId,
    /// Trace ID is a numeric identifier for Trace sequences.
    eTiId,
    /// Each PIG identifier refers to exactly one protein sequence.
    ePigId,
    /// Some sequence sources uses string identifiers.
    eStringId,
    /// Lookup from sequence hash values to OIDs.
    eHashId,
    /// The ordinal id indicates the order of the data in the volume's index file.
    eOID,
}
pub use ESeqDBIdType::*;

/// SSeqDBTaxInfo
#[derive(Clone, Default, PartialEq, Debug)]
pub struct SSeqDBTaxInfo {
    /// An identifier for this species or taxonomic group.
    pub taxid: TTaxId,
    /// Scientific name, such as "Aotus vociferans".
    pub scientific_name: string,
    /// Common name, such as "noisy night monkey".
    pub common_name: string,
    /// A simple category name, such as "birds".
    pub blast_name: string,
    /// A string of length 1 indicating the "Super Kingdom".
    pub s_kingdom: string,
}

impl SSeqDBTaxInfo {
    pub fn new(t: TTaxId) -> Self {
        SSeqDBTaxInfo { taxid: t, ..Default::default() }
    }

    /// `operator<<`
    pub fn print(&self) -> string {
        STR!(
            "Taxid=",
            self.taxid.to_string(),
            "\tSciName=",
            self.scientific_name,
            "\tCommonName=",
            self.common_name,
            "\tBlastName=",
            self.blast_name,
            "\tSuperKingdom=",
            self.s_kingdom
        )
    }
}

/// The name of the group alias file name expected at each location.
/// The values of the alias files, by path; a file may be used more than once.
pub type TSeqDBAliasFileVersions = Vec<BTreeMap<string, string>>;
pub type TSeqDBAliasFileValues = BTreeMap<string, TSeqDBAliasFileVersions>;

pub const kSeqDBGroupAliasFileName: &[u8] = b"index.alx";

pub fn seq_db_remove_dir_name(mut s: CSeqDB_Substring<'_>) -> CSeqDB_Substring<'_> {
    let off = s.find_last_of(CDirEntry::get_path_separator());

    if off != -1 {
        s.erase_front(off + 1);
    }

    s
}

pub fn seq_db_remove_file_name(mut s: CSeqDB_Substring<'_>) -> CSeqDB_Substring<'_> {
    let off = s.find_last_of(CDirEntry::get_path_separator());

    if off != -1 {
        s.resize(off);
    } else {
        s.clear();
    }

    s
}

pub fn seq_db_remove_extn(mut s: CSeqDB_Substring<'_>) -> CSeqDB_Substring<'_> {
    // This used to remove anything after the last "." it could find.
    // Then it was changed to only remove the part after the ".", if
    // it did not contain a "/" character.

    // Now it has been made even stricter: only .nal, .nin, .ndb, .pal, .pin and .pdb
    // go. This is because of mismatches like "1234.00" that are not real "file
    // extensions" in the way that SeqDB wants to process them.
    let slen = s.size();

    if slen > 4 {
        let extn = &s.as_slice()[slen as usize - 4..];
        let extn2 = &extn[2..4];

        if extn[0] == b'.' && (extn[1] == b'n' || extn[1] == b'p') && (extn2 == b"al" || extn2 == b"in" || extn2 == b"db") {
            s.resize(slen - 4);
        }
    }

    s
}

pub fn seq_db_split_string<'a>(buffer: &mut CSeqDB_Substring<'a>, front: &mut CSeqDB_Substring<'a>, delim: u8) -> bool {
    for i in 0..buffer.size() {
        if buffer.at(i) == delim {
            *front = *buffer;

            buffer.erase_front(i + 1);
            front.resize(i);

            return true;
        }
    }
    false
}

pub fn seq_db_combine_path(one: &CSeqDB_Substring, two: &CSeqDB_Substring, extn: Option<&CSeqDB_Substring>, outp: &mut string) {
    let delim = CDirEntry::get_path_separator();

    let extn_amt = extn.map_or(0, |e| e.size() + 1);

    if two.empty() {
        // We only use the extension if there is a filename.
        one.get_string(outp);
        return;
    }

    let mut only_two = false;

    if one.empty() || two.at(0) == delim {
        only_two = true;
    }

    // Drive letter test for CP/M derived systems
    if delim == b'\\' && two.size() > 3 && two.at(0).is_ascii_alphabetic() && two.at(1) == b':' && two.at(2) == b'\\' {
        only_two = true;
    }

    if only_two {
        two.get_string(outp);
        outp.reserve(extn_amt as usize);

        if let Some(extn) = extn {
            outp.push(b'.');
            outp.extend_from_slice(extn.as_slice());
        }
        return;
    }

    one.get_string(outp);
    outp.reserve((two.size() + 1 + extn_amt) as usize);

    if outp[outp.len() - 1] != delim {
        outp.push(delim);
    }

    outp.extend_from_slice(two.as_slice());

    if let Some(extn) = extn {
        outp.push(b'.');
        outp.extend_from_slice(extn.as_slice());
    }
}

pub fn seq_db_compare_volume(s1: &string, s2: &string) -> bool {
    let mut x1 = string::new();
    let mut x2 = string::new();
    CSeqDB_Path::new(s1).find_base_name().get_string(&mut x1);
    CSeqDB_Path::new(s2).find_base_name().get_string(&mut x2);
    if x1 != x2 { x1 < x2 } else { s1 < s2 }
}

/// File existence test interface.
pub trait CSeqDB_FileExistence {
    /// Check if file exists at fully qualified path.
    fn does_file_exist(&mut self, fname: &string) -> bool;
}

/// Test whether an index or alias file exists.
fn s_seq_db_db_exists(dbname: &string, dbtype: u8, access: &mut dyn CSeqDB_FileExistence, linkoutdb_search: bool) -> bool {
    let mut path = string::with_capacity(dbname.len() + 4);
    path.extend_from_slice(dbname);

    if linkoutdb_search {
        debug_assert!(dbtype == b'p');
        path.extend_from_slice(b".sqlite3");
        if access.does_file_exist(&path) {
            return true;
        }
    } else {
        path.extend_from_slice(b".-al");

        let n = path.len();
        path[n - 3] = dbtype;

        if access.does_file_exist(&path) {
            return true;
        }

        path[n - 2] = b'i';
        path[n - 1] = b'n';

        if access.does_file_exist(&path) {
            return true;
        }
    }

    false
}

/// Returns the character used to seperate path components in the
/// current operating system or platform.
fn s_get_path_splitter() -> &'static [u8] {
    b":"
}

pub fn seq_db_convert_os_path(dbs: &mut string) {
    // See also CDirEntry::ConvertToOSPath()
    let delim = CDirEntry::get_path_separator();

    for c in dbs.iter_mut() {
        if *c == b'/' || *c == b'\\' {
            *c = delim;
        }
    }
}

pub fn seq_db_make_os_path(dbs: &string) -> string {
    let mut cvt = dbs.clone();
    seq_db_convert_os_path(&mut cvt);
    cvt
}

/// Search for a file in a provided set of paths, separated by ":".
///
/// With `exact`, `dbname` holds any needed extension; otherwise the extensions of index and
/// alias files are tried. Returns the path without added extension, or an empty string.
fn s_seq_db_try_paths(
    blast_paths: &string,
    dbname: &string,
    dbtype: u8,
    exact: bool,
    access: &mut dyn CSeqDB_FileExistence,
    linkoutdb_search: bool,
) -> Result<string, CException> {
    let mut roads = Vec::new();
    NStr::split(blast_paths, s_get_path_splitter(), &mut roads, NStr::fSplit_Tokenize)?;

    let mut result = string::new();
    let mut attempt = string::new();

    for road in &roads {
        attempt.clear();

        let os_road = seq_db_make_os_path(road);
        seq_db_combine_path(&CSeqDB_Substring::from_string(&os_road), &CSeqDB_Substring::from_string(dbname), None, &mut attempt);

        if exact {
            if access.does_file_exist(&attempt) {
                result = attempt;
                break;
            }
        } else {
            if s_seq_db_db_exists(&attempt, dbtype, access, linkoutdb_search) {
                result = attempt;
                break;
            }
        }
    }

    Ok(result)
}

fn s_seq_db_find_blast_db_path(
    dbname: &string,
    dbtype: u8,
    sp: Option<&mut string>,
    exact: bool,
    access: &mut dyn CSeqDB_FileExistence,
    path: &[u8],
) -> Result<string, CException> {
    let pathology = if path.is_empty() { CSeqDBAtlas::generate_search_path()? } else { path.to_vec() };

    if let Some(sp) = sp {
        *sp = pathology.clone();
    }

    s_seq_db_try_paths(&pathology, dbname, dbtype, exact, access, false)
}

/// Check file existence using CSeqDBAtlas.
struct CSeqDB_AtlasAccessor<'a> {
    m_atlas: &'a CSeqDBAtlas,
}

impl CSeqDB_FileExistence for CSeqDB_AtlasAccessor<'_> {
    fn does_file_exist(&mut self, fname: &string) -> bool {
        self.m_atlas.does_file_exist(fname)
    }
}

/// Finds a file in the search path; `sp` receives the path that was searched.
pub fn seq_db_find_blast_db_path(dbname: &string, dbtype: u8, sp: Option<&mut string>, exact: bool, atlas: &CSeqDBAtlas) -> Result<string, CException> {
    let mut access = CSeqDB_AtlasAccessor { m_atlas: atlas };

    s_seq_db_find_blast_db_path(dbname, dbtype, sp, exact, &mut access, atlas.get_search_path())
}

/// Check file existence using CFile.
struct CSeqDB_SimpleAccessor;

impl CSeqDB_FileExistence for CSeqDB_SimpleAccessor {
    fn does_file_exist(&mut self, fname: &string) -> bool {
        // Use the same criteria as the Atlas code would.
        let whole = CFile::new(&seq_db_make_os_path(fname));
        whole.get_length() != -1
    }
}

/// Resolve a file path using SeqDB's path algorithms.
pub fn seq_db_resolve_db_path(filename: &string) -> Result<string, CException> {
    let mut access = CSeqDB_SimpleAccessor;

    s_seq_db_find_blast_db_path(filename, b'-', None, true, &mut access, b"")
}

/// Resolve a file path using SeqDB's path algorithms, for a name without extension.
pub fn seq_db_resolve_db_path_no_extension(filename: &string, dbtype: u8) -> Result<string, CException> {
    let mut access = CSeqDB_SimpleAccessor;

    s_seq_db_find_blast_db_path(filename, dbtype, None, false, &mut access, b"")
}

/// Resolve a file path using SeqDB's path algorithms, for the linkout database.
pub fn seq_db_resolve_db_path_for_linkout_db(filename: &string) -> Result<string, CException> {
    let dbtype = b'p'; // this is determined by blastdb_links application
    let mut access = CSeqDB_SimpleAccessor;
    let pathology = CSeqDBAtlas::generate_search_path()?;
    s_seq_db_try_paths(&pathology, filename, dbtype, false, &mut access, true)
}

/// Join two strings with a delimiter; an empty one adds no delimiter.
pub fn seq_db_join_delim(a: &mut string, b: &string, delim: &[u8]) {
    if b.is_empty() {
        return;
    }

    if a.is_empty() {
        // a has no size - but might have capacity
        s_seq_db_quick_assign(a, b);
        return;
    }

    let newlen = a.len() + b.len() + delim.len();

    if a.capacity() < newlen {
        let mut newcap = 16;

        while newcap < newlen {
            newcap <<= 1;
        }

        a.reserve(newcap - a.len());
    }

    a.extend_from_slice(delim);
    a.extend_from_slice(b);
}

/// GI and the OID it was translated to; -1 stands for none.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct SGiOid {
    pub gi: TGi,
    pub oid: i32,
}

/// TI and OID
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct STiOid {
    pub ti: TTi,
    pub oid: i32,
}

/// Seq-id string and OID
#[derive(Clone, PartialEq, Debug)]
pub struct SSiOid {
    pub si: string,
    pub oid: i32,
}

/// PIG and OID
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct SPigOid {
    pub pig: TPig,
    pub oid: i32,
}

#[derive(Clone, Default, Debug)]
pub struct STaxIdsOids {
    pub tax_ids: BTreeSet<TTaxId>,
    pub oids: Vec<TOid>,
}

/// Possible sorting states
#[derive(Clone, Copy, Default, PartialEq, PartialOrd, Debug)]
pub enum ESortOrder {
    /// The array is unsorted or the sortedness is unknown.
    #[default]
    eNone,
    /// The array is sorted by GI.
    eGi,
}

#[derive(Default)]
pub(in crate::objtools::blast) struct SGiListData {
    pub(in crate::objtools::blast) m_current_order: ESortOrder,
    pub(in crate::objtools::blast) m_gis_oids: Vec<SGiOid>,
    pub(in crate::objtools::blast) m_tis_oids: Vec<STiOid>,
    pub(in crate::objtools::blast) m_sis_oids: Vec<SSiOid>,
    pub(in crate::objtools::blast) m_pigs_oids: Vec<SPigOid>,
    pub(in crate::objtools::blast) m_tax_ids_oids: STaxIdsOids,
    pub(in crate::objtools::blast) m_list_info: SBlastSeqIdListInfo,
    pub(in crate::objtools::blast) m_mask_opts: u64,
}

/// List of GIs, TIs, Seq-ids, PIGs and taxonomy ids to which a database is restricted.
///
/// The original shares one list between the user, the database and its volumes, which all sort
/// and translate it. So here too every method takes `&self`, and locks the list. References to parts of it
/// are locks as well: drop them before changing the list.
#[derive(Default)]
pub struct CSeqDBGiList {
    d: RwLock<SGiListData>,
}

/// A part of a list, locked for reading
struct SListPart<'a, D, T> {
    data: RwLockReadGuard<'a, D>,
    part: fn(&D) -> &T,
}

impl<D, T> std::ops::Deref for SListPart<'_, D, T> {
    type Target = T;
    fn deref(&self) -> &T {
        (self.part)(&self.data)
    }
}

/// The key types of the member templates `GetSize<T>`, `GetKey<T>`, `IsValueSet<T>` and
/// `SetValue<T>`. Their general form, which `i64` gets, works on the GIs.
pub(in crate::objtools::blast) trait SGiListKey: Clone + PartialOrd {
    fn size(gis: &SGiListData) -> i32;
    fn key(gis: &SGiListData, index: i32) -> &Self;
    fn is_value_set(gis: &SGiListData, index: i32) -> bool;
    fn set_value(gis: &mut SGiListData, index: i32, oid: i32);
}

macro_rules! DEFINE_GILIST_KEY {
    ($t:ty, $list:ident, $key:ident) => {
        impl SGiListKey for $t {
            fn size(gis: &SGiListData) -> i32 {
                gis.$list.len() as i32
            }
            fn key(gis: &SGiListData, index: i32) -> &Self {
                &gis.$list[index as usize].$key
            }
            fn is_value_set(gis: &SGiListData, index: i32) -> bool {
                gis.$list[index as usize].oid != -1
            }
            fn set_value(gis: &mut SGiListData, index: i32, oid: i32) {
                gis.$list[index as usize].oid = oid;
            }
        }
    };
}
DEFINE_GILIST_KEY!(TGi, m_gis_oids, gi);
DEFINE_GILIST_KEY!(TTi, m_tis_oids, ti);
DEFINE_GILIST_KEY!(string, m_sis_oids, si);
DEFINE_GILIST_KEY!(TPig, m_pigs_oids, pig);

/// Sorts unless it is sorted already, which is the usual case.
fn s_insure_order<T, K: Ord + ?Sized>(v: &mut [T], key: impl Fn(&T) -> &K) {
    let mut already = true;

    for i in 1..v.len() {
        if key(&v[i]) < key(&v[i - 1]) {
            already = false;
            break;
        }
    }

    if !already {
        v.sort_unstable_by(|a, b| key(a).cmp(key(b)));
    }
}

/// `FindX`, `XToOid` and `XToOid` with the index, for each kind of identifier.
macro_rules! DEFINE_ID_TO_OID {
    ($find:ident, $to_oid:ident, $to_oid_index:ident, $t:ty, $list:ident, $key:ident) => {
        /// Test for existence of an identifier in the included set.
        pub fn $find(&self, id: &$t) -> bool {
            let (mut oid, mut index) = (0, 0);
            self.$to_oid_index(id, &mut oid, &mut index)
        }

        /// Try to find an identifier and return the associated OID.
        pub fn $to_oid(&self, id: &$t, oid: &mut i32) -> bool {
            let mut index = 0;
            self.$to_oid_index(id, oid, &mut index)
        }

        /// Find an identifier, returning its index and the associated OID.
        pub fn $to_oid_index(&self, id: &$t, oid: &mut i32, index: &mut i32) -> bool {
            self.x_insure_order_gi();

            let data = self.m();
            let list = &data.$list;
            let (mut b, mut e) = (0, list.len());

            while b < e {
                let m = (b + e) / 2;
                let m_id = &list[m].$key;

                if m_id < id {
                    b = m + 1;
                } else if m_id > id {
                    e = m;
                } else {
                    *oid = list[m].oid;
                    *index = m as i32;
                    return true;
                }
            }

            *index = -1;
            *oid = -1;
            false
        }
    };
}

impl CSeqDBGiList {
    pub fn new() -> Self {
        Self::default()
    }

    pub(in crate::objtools::blast) fn from_data(data: SGiListData) -> Self {
        CSeqDBGiList { d: RwLock::new(data) }
    }

    pub(in crate::objtools::blast) fn m(&self) -> RwLockReadGuard<'_, SGiListData> {
        self.d.read().unwrap_or_else(|e| e.into_inner())
    }

    pub(in crate::objtools::blast) fn m_mut(&self) -> RwLockWriteGuard<'_, SGiListData> {
        self.d.write().unwrap_or_else(|e| e.into_inner())
    }

    /// Simplifies the Seq-ids to the form that the string index has.
    pub fn preprocess_ids_for_isam_si_lookup(&self) -> Result<(), CException> {
        for itr in &mut self.m_mut().m_sis_oids {
            itr.si = seq_db_simplify_accession_string(&itr.si)?.to_ascii_lowercase();
        }
        Ok(())
    }

    /// Sort if necessary to insure order of elements.
    pub fn insure_order(&self, order: ESortOrder) -> Result<(), CException> {
        // Code depends on OID order after translation, because various
        // methods of SeqDB use this class for filtering purposes.
        let current_order = self.m().m_current_order;
        if order < current_order || order == ESortOrder::eNone {
            NCBI_THROW!(CSeqDBException, eFileErr, "Out of sequence sort order requested.");
        }

        // Input is usually sorted by GI, so we first test for sortedness.
        // If it will fail it will probably do so almost immediately.

        if order != current_order {
            let m = &mut *self.m_mut();
            s_insure_order(&mut m.m_gis_oids, |x| &x.gi);
            s_insure_order(&mut m.m_tis_oids, |x| &x.ti);
            s_insure_order(&mut m.m_sis_oids, |x| &x.si);
            s_insure_order(&mut m.m_pigs_oids, |x| &x.pig);

            m.m_current_order = order;
        }
        Ok(())
    }

    /// `InsureOrder(eGi)`, which can't fail: there is no later order.
    fn x_insure_order_gi(&self) {
        self.insure_order(ESortOrder::eGi).unwrap();
    }

    DEFINE_ID_TO_OID!(find_gi, gi_to_oid, gi_to_oid_index, TGi, m_gis_oids, gi);
    DEFINE_ID_TO_OID!(find_ti, ti_to_oid, ti_to_oid_index, TTi, m_tis_oids, ti);
    DEFINE_ID_TO_OID!(find_si, si_to_oid, si_to_oid_index, string, m_sis_oids, si);
    DEFINE_ID_TO_OID!(find_pig, pig_to_oid, pig_to_oid_index, TPig, m_pigs_oids, pig);

    /// Test for existence of a TI or GI here and report whether the ID was one of those types.
    pub fn find_id(&self, id: &CSeq_id) -> Result<bool, CException> {
        if let CSeq_id::e_Gi(gi) = id {
            return Ok(self.find_gi(gi));
        } else if let Some(obj) = s_ti_tag(id) {
            let ti = match obj {
                CObject_id::e_Id(id) => *id as TTi,
                _ => NStr::string_to_int8(obj.get_str()?, 0, 10)? as TTi,
            };

            return Ok(self.find_ti(&ti));
        } else {
            if self.find_si(&get_blast_seq_id_string(id, true)) {
                return Ok(true);
            }
            if self.find_si(&get_blast_seq_id_string(id, false)) {
                return Ok(true);
            }

            // For isam lookup
            let (mut num_id, mut str_id, mut simpler) = (0, string::new(), false);
            seq_db_simplify_seqid(id, None, &mut num_id, &mut str_id, &mut simpler)?;
            if self.find_si(&str_id) {
                return Ok(true);
            }

            // We may have to strip the version to find it...
            let pos = find(&str_id, b'.', 0);
            if pos != NPOS {
                return Ok(self.find_si(&str_id[..pos].to_vec()));
            }
        }
        Ok(false)
    }

    /// Access an element of the array.
    pub fn get_gi_oid(&self, index: i32) -> SGiOid {
        self.m().m_gis_oids[index as usize]
    }
    pub fn get_ti_oid(&self, index: i32) -> STiOid {
        self.m().m_tis_oids[index as usize]
    }
    pub fn get_si_oid(&self, index: i32) -> SSiOid {
        self.m().m_sis_oids[index as usize].clone()
    }
    pub fn get_pig_oid(&self, index: i32) -> SPigOid {
        self.m().m_pigs_oids[index as usize]
    }

    pub fn get_num_gis(&self) -> i32 {
        self.m().m_gis_oids.len() as i32
    }
    pub fn get_num_tis(&self) -> i32 {
        self.m().m_tis_oids.len() as i32
    }
    pub fn get_num_sis(&self) -> i32 {
        self.m().m_sis_oids.len() as i32
    }
    pub fn get_num_tax_ids(&self) -> i32 {
        self.m().m_tax_ids_oids.tax_ids.len() as i32
    }
    pub fn get_num_oids_for_tax_id_list(&self) -> i32 {
        self.m().m_tax_ids_oids.oids.len() as i32
    }
    pub fn get_num_pigs(&self) -> i32 {
        self.m().m_pigs_oids.len() as i32
    }
    pub fn get_mask_opts(&self) -> u64 {
        self.m().m_mask_opts
    }

    /// Return false if there are elements present.
    pub fn empty(&self) -> bool {
        !(self.get_num_gis() != 0
            || self.get_num_sis() != 0
            || self.get_num_tis() != 0
            || self.get_num_tax_ids() != 0
            || self.get_num_pigs() != 0
            || self.get_mask_opts() != 0)
    }
    pub fn not_empty(&self) -> bool {
        !self.empty()
    }
    pub fn has_id_filters(&self) -> bool {
        self.get_num_gis() != 0 || self.get_num_sis() != 0 || self.get_num_tis() != 0
    }

    /// Specify the correct OID for a GI.
    pub fn set_gi_translation(&self, index: i32, oid: i32) {
        self.m_mut().m_gis_oids[index as usize].oid = oid;
    }
    pub fn set_ti_translation(&self, index: i32, oid: i32) {
        self.m_mut().m_tis_oids[index as usize].oid = oid;
    }
    pub fn set_si_translation(&self, index: i32, oid: i32) {
        self.m_mut().m_sis_oids[index as usize].oid = oid;
    }
    pub fn set_pig_translation(&self, index: i32, oid: i32) {
        self.m_mut().m_pigs_oids[index as usize].oid = oid;
    }

    /// Get the number of GIs in the array.
    pub fn size(&self) -> i32 {
        self.m().m_gis_oids.len() as i32
    }

    /// Get the gi list
    pub fn get_gi_list(&self, gis: &mut Vec<TGi>) {
        *gis = self.m().m_gis_oids.iter().map(|x| x.gi).collect();
    }
    /// Get the pig list
    pub fn get_pig_list(&self, pigs: &mut Vec<TPig>) {
        *pigs = self.m().m_pigs_oids.iter().map(|x| x.pig).collect();
    }
    /// Get the ti list
    pub fn get_ti_list(&self, tis: &mut Vec<TTi>) {
        *tis = self.m().m_tis_oids.iter().map(|x| x.ti).collect();
    }
    /// Get the seqid list
    pub fn get_si_list(&self, sis: &mut Vec<string>) {
        *sis = self.m().m_sis_oids.iter().map(|x| x.si.clone()).collect();
    }
    pub fn get_tax_ids_list(&self) -> impl std::ops::Deref<Target = BTreeSet<TTaxId>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_tax_ids_oids.tax_ids }
    }
    pub fn get_oids_for_tax_ids_list(&self) -> impl std::ops::Deref<Target = Vec<TOid>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_tax_ids_oids.oids }
    }

    pub fn add_gi(&self, gi: TGi) {
        self.m_mut().m_gis_oids.push(SGiOid { gi, oid: -1 });
    }
    pub fn add_ti(&self, ti: TTi) {
        self.m_mut().m_tis_oids.push(STiOid { ti, oid: -1 });
    }
    pub fn add_si(&self, si: &[u8]) {
        self.m_mut().m_sis_oids.push(SSiOid { si: si.to_vec(), oid: -1 });
    }
    pub fn add_tax_ids(&self, tax_ids: &BTreeSet<TTaxId>) {
        self.m_mut().m_tax_ids_oids.tax_ids.extend(tax_ids);
    }
    pub fn set_pig_list(&self, list: &[TPig]) {
        for &pig in list {
            self.add_pig(pig);
        }
    }
    pub fn add_pig(&self, pig: TPig) {
        self.m_mut().m_pigs_oids.push(SPigOid { pig, oid: -1 });
    }

    /// Reserve space for GIs.
    pub fn reserve_gis(&self, n: usize) {
        self.m_mut().m_gis_oids.reserve(n);
    }
    pub fn reserve_tis(&self, n: usize) {
        self.m_mut().m_tis_oids.reserve(n);
    }
    pub fn reserve_sis(&self, n: usize) {
        self.m_mut().m_sis_oids.reserve(n);
    }
    pub fn reserve_pigs(&self, n: usize) {
        self.m_mut().m_pigs_oids.reserve(n);
    }

    pub fn set_list_info(&self, list_info: &SBlastSeqIdListInfo) {
        self.m_mut().m_list_info = list_info.clone();
    }
    pub fn get_list_info(&self) -> SBlastSeqIdListInfo {
        self.m().m_list_info.clone()
    }
    pub fn set_si_list(&self, new_list: &[string]) {
        self.m_mut().m_sis_oids = new_list.iter().map(|si| SSiOid { si: si.clone(), oid: -1 }).collect();
    }
    pub fn set_mask_opts(&self, mask_opts: EOidMaskType) {
        self.m_mut().m_mask_opts |= mask_opts as u64;
    }
}

/// The tag of a general id of the database "ti".
fn s_ti_tag(id: &CSeq_id) -> Option<&CObject_id> {
    match id {
        CSeq_id::e_General(dbt) if dbt.db == b"ti" => Some(&dbt.tag),
        _ => None,
    }
}

/// `CSeqDBBitVector`: a bit per OID, growing as needed.
#[derive(Default)]
pub struct CSeqDBBitVector {
    m_bitmap: Vec<i32>,
    m_size: i32,
}

impl CSeqDBBitVector {
    pub fn new() -> Self {
        Self::default()
    }

    /// Set the inclusion of an OID.
    pub fn set_bit(&mut self, oid: i32) {
        if oid >= self.m_size {
            self.x_resize(oid + 1);
        }
        self.x_set_bit(oid);
    }

    /// Clear the inclusion of an OID.
    pub fn clear_bit(&mut self, oid: i32) {
        if oid >= self.m_size {
            return;
        }
        self.x_clear_bit(oid);
    }

    /// Get the inclusion status of an OID.
    pub fn get_bit(&self, oid: i32) -> bool {
        if oid >= self.m_size {
            return false;
        }
        self.x_get_bit(oid)
    }

    /// Get the size of the OID array.
    pub fn size(&self) -> i32 {
        self.m_size
    }

    fn x_resize(&mut self, num: i32) {
        let bits = i32::BITS as i32;
        let need = (num + bits - 1) / bits;

        if (self.m_bitmap.len() as i32) < need {
            let mut new_size = 1024;

            while new_size < need {
                new_size *= 2;
            }

            self.m_bitmap.resize(new_size as usize, 0);
        }

        self.m_size = num;
    }

    fn x_set_bit(&mut self, num: i32) {
        self.m_bitmap[(num / 32) as usize] |= 1 << (num % 32);
    }

    fn x_get_bit(&self, num: i32) -> bool {
        self.m_bitmap[(num / 32) as usize] & (1 << (num % 32)) != 0
    }

    fn x_clear_bit(&mut self, num: i32) {
        self.m_bitmap[(num / 32) as usize] &= !(1 << (num % 32));
    }
}

#[derive(Default)]
pub(super) struct SNegativeListData {
    /// Set of GIs, TIs, PIGs or Seq-ids to exclude.
    pub(super) m_gis: Vec<TGi>,
    pub(super) m_tis: Vec<TTi>,
    pub(super) m_pigs: Vec<TPig>,
    pub(super) m_sis: Vec<string>,
    pub(super) m_tax_ids: BTreeSet<TTaxId>,
    /// Included OID bitmap.
    pub(super) m_included: CSeqDBBitVector,
    /// OIDs visible to the ISAM file.
    pub(super) m_visible: CSeqDBBitVector,
    /// Zero if unsorted, or the size it had after the last sort.
    pub(super) m_last_sort_size: usize,
    pub(super) m_list_info: SBlastSeqIdListInfo,
    pub(super) m_excluded_oids: Vec<TOid>,
}

/// List of ids that a database must leave out. Shared like [`CSeqDBGiList`].
#[derive(Default)]
pub struct CSeqDBNegativeList {
    d: RwLock<SNegativeListData>,
}

impl SNegativeListData {
    /// The length of the first list that isn't empty.
    pub(super) fn list_size(&self) -> i32 {
        [self.m_gis.len(), self.m_sis.len(), self.m_tis.len(), self.m_pigs.len()].into_iter().find(|n| *n != 0).unwrap_or(0) as i32
    }

    /// An OID is iterated if one of its ids isn't in the list, or if it has no ids at all.
    pub(super) fn get_oid_status(&self, oid: i32) -> bool {
        self.m_included.get_bit(oid) || !self.m_visible.get_bit(oid)
    }
}

/// `FindGi`, `FindTi`, `FindSi` of the negative list.
macro_rules! DEFINE_NEGATIVE_FIND {
    ($find:ident, $t:ty, $list:ident) => {
        /// Test for existence of an identifier in the excluded set.
        pub fn $find(&self, id: &$t) -> bool {
            self.insure_order();

            let data = self.m();
            let list = &data.$list;
            let (mut b, mut e) = (0, list.len());

            while b < e {
                let m = (b + e) / 2;
                let m_id = &list[m];

                if m_id < id {
                    b = m + 1;
                } else if m_id > id {
                    e = m;
                } else {
                    return true;
                }
            }

            false
        }
    };
}

impl CSeqDBNegativeList {
    pub fn new() -> Self {
        Self::default()
    }

    pub(super) fn m(&self) -> RwLockReadGuard<'_, SNegativeListData> {
        self.d.read().unwrap_or_else(|e| e.into_inner())
    }

    pub(super) fn m_mut(&self) -> RwLockWriteGuard<'_, SNegativeListData> {
        self.d.write().unwrap_or_else(|e| e.into_inner())
    }

    pub fn preprocess_ids_for_isam_si_lookup(&self) -> Result<(), CException> {
        for itr in &mut self.m_mut().m_sis {
            *itr = seq_db_simplify_accession_string(itr)?.to_ascii_lowercase();
        }
        Ok(())
    }

    /// Sort list if not already sorted.
    pub fn insure_order(&self) {
        let is_sorted = |m: &SNegativeListData| m.m_last_sort_size == m.m_gis.len() + m.m_tis.len() + m.m_sis.len();
        let sorted = is_sorted(&self.m());
        if !sorted {
            let m = &mut *self.m_mut();
            m.m_gis.sort_unstable();
            m.m_tis.sort_unstable();
            m.m_sis.sort_unstable();

            m.m_last_sort_size = m.m_gis.len() + m.m_tis.len() + m.m_sis.len();
        }
    }

    pub fn add_gi(&self, gi: TGi) {
        self.m_mut().m_gis.push(gi);
    }
    pub fn add_ti(&self, ti: TTi) {
        self.m_mut().m_tis.push(ti);
    }
    pub fn add_si(&self, si: &[u8]) {
        self.m_mut().m_sis.push(si.to_vec());
    }

    DEFINE_NEGATIVE_FIND!(find_gi, TGi, m_gis);
    DEFINE_NEGATIVE_FIND!(find_ti, TTi, m_tis);
    DEFINE_NEGATIVE_FIND!(find_si, string, m_sis);

    /// Test for existence of an id here; `match_type` tells whether the list has ids of its type.
    pub fn find_id_match_type(&self, id: &CSeq_id, match_type: &mut bool) -> Result<bool, CException> {
        if let CSeq_id::e_Gi(gi) = id {
            *match_type = self.get_num_gis() > 0;
            if *match_type {
                return Ok(self.find_gi(gi));
            }
        } else if let Some(obj) = s_ti_tag(id) {
            *match_type = self.get_num_tis() > 0;

            if *match_type {
                let ti = match obj {
                    CObject_id::e_Id(id) => *id as i64,
                    _ => NStr::string_to_int8(obj.get_str()?, 0, 10)?,
                };

                return Ok(self.find_ti(&(ti as TTi)));
            }
        } else {
            *match_type = self.get_num_sis() > 0;

            if *match_type {
                if self.find_si(&get_blast_seq_id_string(id, true)) {
                    return Ok(true);
                }
                if self.find_si(&get_blast_seq_id_string(id, false)) {
                    return Ok(true);
                }

                // For isam lookup
                let (mut num_id, mut str_id, mut simpler) = (0, string::new(), false);
                seq_db_simplify_seqid(id, None, &mut num_id, &mut str_id, &mut simpler)?;

                if self.find_si(&str_id) {
                    return Ok(true);
                }

                // We may have to strip the version to find it...
                let pos = find(&str_id, b'.', 0);
                if pos != NPOS {
                    return Ok(self.find_si(&str_id[..pos].to_vec()));
                }
            }
        }
        Ok(false)
    }

    pub fn find_id(&self, id: &CSeq_id) -> Result<bool, CException> {
        let mut match_type = false;
        self.find_id_match_type(id, &mut match_type)
    }

    /// Access an element of the array.
    pub fn get_gi(&self, index: i32) -> TGi {
        self.m().m_gis[index as usize]
    }
    pub fn get_ti(&self, index: i32) -> TTi {
        self.m().m_tis[index as usize]
    }
    pub fn get_si(&self, index: i32) -> string {
        self.m().m_sis[index as usize].clone()
    }

    pub fn get_num_gis(&self) -> i32 {
        self.m().m_gis.len() as i32
    }
    pub fn get_num_tis(&self) -> i32 {
        self.m().m_tis.len() as i32
    }
    pub fn get_num_sis(&self) -> i32 {
        self.m().m_sis.len() as i32
    }
    pub fn get_num_pigs(&self) -> i32 {
        self.m().m_pigs.len() as i32
    }
    pub fn get_num_tax_ids(&self) -> i32 {
        self.m().m_tax_ids.len() as i32
    }

    pub fn is_gi_list(&self) -> bool {
        self.get_num_gis() > 0
    }
    pub fn is_ti_list(&self) -> bool {
        self.get_num_tis() > 0
    }
    pub fn is_si_list(&self) -> bool {
        self.get_num_sis() > 0
    }

    /// The length of the first list that isn't empty.
    pub fn list_size(&self) -> i32 {
        self.m().list_size()
    }

    pub fn has_id_filters(&self) -> bool {
        self.get_num_gis() != 0 || self.get_num_sis() != 0 || self.get_num_tis() != 0
    }

    /// Return false if there are elements present.
    pub fn empty(&self) -> bool {
        !(self.get_num_gis() != 0
            || self.get_num_tis() != 0
            || self.get_num_sis() != 0
            || self.get_num_tax_ids() != 0
            || self.get_num_pigs() != 0)
    }
    pub fn not_empty(&self) -> bool {
        !self.empty()
    }

    /// Include an OID in the iteration.
    pub fn add_included_oid(&self, oid: i32) {
        self.m_mut().m_included.set_bit(oid);
    }

    /// Indicate a visible OID: one with an id in the ISAM file, though perhaps not included.
    pub fn add_visible_oid(&self, oid: i32) {
        self.m_mut().m_visible.set_bit(oid);
    }

    /// An OID is iterated if one of its ids isn't in the list, or if it has no ids at all.
    pub fn get_oid_status(&self, oid: i32) -> bool {
        self.m().get_oid_status(oid)
    }

    /// Get the size of the OID arrays.
    pub fn get_num_oids(&self) -> i32 {
        let m = self.m();
        m.m_visible.size().max(m.m_included.size())
    }

    pub fn reserve_gis(&self, n: usize) {
        self.m_mut().m_gis.reserve(n);
    }
    pub fn reserve_tis(&self, n: usize) {
        self.m_mut().m_tis.reserve(n);
    }
    pub fn reserve_sis(&self, n: usize) {
        self.m_mut().m_sis.reserve(n);
    }

    pub fn get_gi_list(&self) -> impl std::ops::Deref<Target = Vec<TGi>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_gis }
    }
    pub fn set_gi_list(&self, new_list: &[TGi]) {
        self.m_mut().m_gis = new_list.to_vec();
    }
    pub fn set_pig_list(&self, new_list: &[TPig]) {
        self.m_mut().m_pigs = new_list.to_vec();
    }
    pub fn set_si_list(&self, new_list: &[string]) {
        self.m_mut().m_sis = new_list.to_vec();
    }
    pub fn get_ti_list(&self) -> impl std::ops::Deref<Target = Vec<TTi>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_tis }
    }
    pub fn get_pig_list(&self) -> impl std::ops::Deref<Target = Vec<TPig>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_pigs }
    }
    pub fn get_si_list(&self) -> impl std::ops::Deref<Target = Vec<string>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_sis }
    }
    pub fn size(&self) -> i32 {
        self.m().m_gis.len() as i32
    }

    pub fn get_list_info(&self) -> SBlastSeqIdListInfo {
        self.m().m_list_info.clone()
    }
    pub fn set_list_info(&self, list_info: &SBlastSeqIdListInfo) {
        self.m_mut().m_list_info = list_info.clone();
    }
    pub fn get_excluded_oids(&self) -> impl std::ops::Deref<Target = Vec<TOid>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_excluded_oids }
    }
    pub fn add_tax_ids(&self, tax_ids: &BTreeSet<TTaxId>) {
        self.m_mut().m_tax_ids.extend(tax_ids);
    }
    pub fn get_tax_ids_list(&self) -> impl std::ops::Deref<Target = BTreeSet<TTaxId>> + '_ {
        SListPart { data: self.m(), part: |m| &m.m_tax_ids }
    }
}

/// `SeqDB_GetStdOrd` of number `index` in a file that is an array of `T`. A number cut short by
/// the end of the file is filled up with zeros, as the end of a mapped page is.
fn s_std_ord<T: SeqDBInt>(file: &[u8], index: usize) -> T {
    let begin = index * size_of::<T>();
    let mut b = [0u8; 8];
    let n = (file.len() - begin).min(size_of::<T>());
    b[..n].copy_from_slice(&file[begin..begin + n]);
    seq_db_get_std_ord(&b)
}

/// Reads big-endian numbers from number `begin` to the end of the file, noting whether they ascend.
///
/// When it notes the order, the original leaves its first loop at the first number that is smaller
/// than the one before, and starts the second loop with it, so that number is in the list twice.
fn s_read_binary_numbers<T: SeqDBInt + PartialOrd + Default>(file: &[u8], begin: usize, in_order: Option<&mut bool>, mut push: impl FnMut(T)) {
    let end = file.len().div_ceil(size_of::<T>());
    let mut elem = begin;
    if let Some(in_order) = in_order {
        let mut prev = T::default();
        let mut sorted = true;
        while elem < end {
            let this: T = s_std_ord(file, elem);
            push(this);

            if prev > this {
                sorted = false;
                break;
            }
            prev = this;
            elem += 1;
        }
        *in_order = sorted;
    }
    while elem < end {
        push(s_std_ord(file, elem));
        elem += 1;
    }
}

/// The two numbers at the start of the binary formats with 4-byte ids: marker and count.
fn s_check_binary_header(file: &[u8], what: &str) -> Result<usize, CException> {
    let num = (file.len() / 4).wrapping_sub(2);
    if file.len() / 4 < 2 || s_std_ord::<u32>(file, 0) != 0xFFFF_FFFF || s_std_ord::<u32>(file, 1) != num as u32 {
        NCBI_THROW!(CSeqDBException, eFileErr, STR!("Specified file is not a valid binary ", what, " file."));
    }
    Ok(num)
}

/// Read a binary-format GI list from a file.
pub fn seq_db_read_binary_gi_list(fname: &string, gis: &mut Vec<TGi>) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    let file = s_file_data(&mfile)?;

    gis.clear();
    gis.reserve(s_check_binary_header(file, "GI")?);
    s_read_binary_numbers(file, 2, None, |gi: u32| gis.push(gi as TGi));
    Ok(())
}

/// This function determines whether a file is a valid binary GI/TI file.
/// `has_long_ids` and `has_tis` tell what it contains.
fn s_seq_db_is_binary_numeric_list(file: &[u8], has_long_ids: &mut bool, mut has_tis: Option<&mut bool>) -> Result<bool, CException> {
    *has_long_ids = false;
    if let Some(t) = has_tis.as_deref_mut() {
        *t = false;
    }

    if file.is_empty() {
        NCBI_THROW!(CSeqDBException, eFileErr, "Specified file is empty.");
    } else if file[0].is_ascii_digit() || file[0] == b'#' {
        Ok(false)
    } else if file.len() >= 8 && file[0] == 0xFF {
        let marker = file[3];

        if marker == 0xFE || marker == 0xFC {
            *has_long_ids = true;
        }
        if let Some(t) = has_tis
            && (marker == 0xFD || marker == 0xFC) {
                *t = true;
            }
        Ok(true)
    } else {
        NCBI_THROW!(CSeqDBException, eFileErr, "Specified file is not a valid GI/TI list.");
    }
}

/// The value of a digit, or -1 for white space.
fn s_read_digit(d: u8, list_type: &str) -> Result<i32, CException> {
    match d {
        b'0'..=b'9' => Ok((d - b'0') as i32),
        b' ' | b'\n' | b'\r' => Ok(-1),
        _ => {
            NCBI_THROW!(CSeqDBException, eFileErr, STR!("Invalid byte in text", list_type, " list [", d.to_string(), "]."))
        }
    }
}

/// The loop over a text list that the original has once for each kind of id. Zeros are skipped:
/// that is how blank lines are ignored.
fn s_read_text_numbers(file: &[u8], list_type: &str, bits: u32, mut push: impl FnMut(u64)) -> Result<(), CException> {
    let mask = u64::MAX >> (64 - bits);
    let mut elem = 0u64;

    for &p in file {
        let dig = s_read_digit(p, list_type)?;
        if dig == -1 {
            if elem != 0 {
                push(elem);
            }
            elem = 0;
            continue;
        }
        elem = elem.wrapping_mul(10).wrapping_add(dig as u64) & mask;
    }
    Ok(())
}

/// Read a text or binary GI list from an area of memory.
pub fn seq_db_read_memory_gi_list(file: &[u8], gis: &mut Vec<SGiOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mut long_ids = false;

    if s_seq_db_is_binary_numeric_list(file, &mut long_ids, None)? {
        debug_assert!(!long_ids);
        gis.clear();
        gis.reserve(s_check_binary_header(file, "GI")?);
        s_read_binary_numbers(file, 2, in_order, |gi: u32| gis.push(SGiOid { gi: gi as TGi, oid: -1 }));
    } else {
        debug_assert!(!long_ids);
        // We would prefer to do only one allocation, so assume
        // average gi is 6 digits plus newline.  A few extra will be
        // allocated, but this is preferable to letting the vector
        // double itself (which it still will do if needed).

        gis.reserve(file.len() / 7);
        s_read_text_numbers(file, "GI", 32, |gi| gis.push(SGiOid { gi: gi as TGi, oid: -1 }))?;
    }
    Ok(())
}

/// Read a text or binary PIG list from an area of memory.
pub fn seq_db_read_memory_pig_list(file: &[u8], pigs: &mut Vec<SPigOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mut long_ids = false;

    if s_seq_db_is_binary_numeric_list(file, &mut long_ids, None)? {
        pigs.clear();
        pigs.reserve(s_check_binary_header(file, "IPG")?);
        s_read_binary_numbers(file, 2, in_order, |pig: u32| pigs.push(SPigOid { pig, oid: -1 }));
    } else {
        pigs.reserve(file.len() / 7);
        s_read_text_numbers(file, "IPG", 32, |pig| pigs.push(SPigOid { pig: pig as TPig, oid: -1 }))?;
    }
    Ok(())
}

/// Read a text or binary taxonomy id list from an area of memory.
pub fn seq_db_read_memory_tax_id_list(file: &[u8], taxids: &mut STaxIdsOids) -> Result<(), CException> {
    let mut long_ids = false;
    if s_seq_db_is_binary_numeric_list(file, &mut long_ids, None)? {
        taxids.tax_ids.clear();
        taxids.oids.clear();
        s_check_binary_header(file, "Tax Id List")?;
        s_read_binary_numbers(file, 2, None, |id: i32| {
            taxids.tax_ids.insert(id);
        });
    } else {
        s_read_text_numbers(file, "TAXID", 32, |id| {
            taxids.tax_ids.insert(id as TTaxId);
        })?;
    }
    Ok(())
}

/// Read a text or binary TI list from an area of memory.
///
/// FF..FF = -1 -> GI list <32 bit>
/// FF..FE = -2 -> GI list <64 bit>
/// FF..FD = -3 -> TI list <32 bit>
/// FF..FC = -4 -> TI list <64 bit>
///
/// 4 bytes: FF FF FF F?
/// 4 bytes: `<number of TIs>`
/// 8 bytes: TI#0
/// 8 bytes: TI#1
/// ...
pub fn seq_db_read_memory_ti_list(file: &[u8], tis: &mut Vec<STiOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mut long_ids = false;

    if s_seq_db_is_binary_numeric_list(file, &mut long_ids, None)? {
        let mut num_tis = (file.len() / 4 - 2) as u32;
        let remainder = num_tis % 2;

        if long_ids {
            num_tis /= 2;
        }

        tis.clear();

        let marker: i32 = s_std_ord(file, 0);
        let num_ids: u32 = s_std_ord(file, 1);

        if (marker != -3 && marker != -4) || num_ids != num_tis || (remainder != 0 && long_ids) {
            NCBI_THROW!(CSeqDBException, eFileErr, "Specified file is not a valid binary GI or TI file.");
        }

        tis.reserve(num_tis as usize);

        if long_ids {
            s_read_binary_numbers(file, 1, in_order, |ti: i64| tis.push(STiOid { ti: ti as TTi, oid: -1 }));
        } else {
            s_read_binary_numbers(file, 2, in_order, |ti: i32| tis.push(STiOid { ti: ti as TTi, oid: -1 }));
        }
    } else {
        tis.reserve(file.len() / 7);
        s_read_text_numbers(file, "TI", 64, |ti| tis.push(STiOid { ti, oid: -1 }))?;
    }
    Ok(())
}

/// The loop over the words of a text file that Seq-id and mixed lists share.
fn s_read_words(file: &[u8], mut word: impl FnMut(&[u8]) -> Result<(), CException>) -> Result<(), CException> {
    let fendp = file.len();
    let mut p = 0;
    while p < fendp {
        // find the head of the seqid
        while p < fendp && matches!(file[p], b'>' | b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p < fendp && file[p] == b'#' {
            // anything beyond this point in the line is a comment
            while p < fendp && file[p] != b'\n' {
                p += 1;
            }
            continue;
        }
        let head = p;
        while p < fendp && !matches!(file[p], b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p > head {
            word(&file[head..p])?;
        }
    }
    Ok(())
}

fn s_warn_seqid(acc: &[u8]) {
    use std::io::Write;
    let _ = std::io::stderr().write_all(&STR!("WARNING:  ", acc, " is not a valid seqid string.\n"));
}

/// Read a text SeqID list from an area of memory.
pub fn seq_db_read_memory_si_list(file: &[u8], sis: &mut Vec<SSiOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    // We would prefer to do only one allocation, so assume
    // average seqid is 6 digits plus newline.  A few extra will be
    // allocated, but this is preferable to letting the vector
    // double itself (which it still will do if needed).

    sis.reserve(file.len() / 7);

    s_read_words(file, |acc| {
        let str_id = NStr::truncate_spaces(acc);
        if !str_id.is_empty() {
            sis.push(SSiOid { si: str_id.to_vec(), oid: -1 });
        } else {
            s_warn_seqid(acc);
        }
        Ok(())
    })?;
    if let Some(in_order) = in_order {
        *in_order = false;
    }
    Ok(())
}

/// Read a text list of GIs, TIs and Seq-ids from an area of memory.
pub fn seq_db_read_memory_mix_list(
    file: &[u8],
    gis: &mut Vec<SGiOid>,
    tis: &mut Vec<STiOid>,
    sis: &mut Vec<SSiOid>,
    in_order: Option<&mut bool>,
) -> Result<(), CException> {
    sis.reserve(file.len() / 7);

    s_read_words(file, |acc| {
        let (mut num_id, mut str_id, mut simpler) = (0, string::new(), false);
        match seq_db_simplify_accession(&acc.to_vec(), &mut num_id, &mut str_id, &mut simpler)? {
            eStringId => sis.push(SSiOid { si: str_id.to_ascii_lowercase(), oid: -1 }),
            eTiId => tis.push(STiOid { ti: num_id as TTi, oid: -1 }),
            eGiId => gis.push(SGiOid { gi: num_id, oid: -1 }),
            _ => s_warn_seqid(acc),
        }
        Ok(())
    })?;
    if let Some(in_order) = in_order {
        *in_order = false;
    }
    Ok(())
}

/// The contents of a mapped file.
fn s_file_data(mfile: &CMemoryFile) -> Result<&[u8], CException> {
    let n = mfile.get_size()?;
    Ok(&mfile.get_data()[..n])
}

fn s_contains_binary_numeric_id_list(fname: &string, r#type: EIdType) -> Result<bool, CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;

    let mut ignore = false;
    let mut has_tis = false;
    let retval = s_seq_db_is_binary_numeric_list(s_file_data(&mfile)?, &mut ignore, Some(&mut has_tis))?;
    if r#type == EIdType::eGiList { Ok(retval) } else { Ok(has_tis && retval) }
}

/// Returns true if the file name passed contains a binary TI list.
pub fn seq_db_is_binary_ti_list(fname: &string) -> Result<bool, CException> {
    s_contains_binary_numeric_id_list(fname, EIdType::eTiList)
}

/// Returns true if the file name passed contains a binary gi list.
pub fn seq_db_is_binary_gi_list(fname: &string) -> Result<bool, CException> {
    s_contains_binary_numeric_id_list(fname, EIdType::eGiList)
}

/// Read a text or binary GI list from a file.
pub fn seq_db_read_gi_list(fname: &string, gis: &mut Vec<SGiOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    seq_db_read_memory_gi_list(s_file_data(&mfile)?, gis, in_order)
}

/// Read a text or binary TI list from a file.
pub fn seq_db_read_ti_list(fname: &string, tis: &mut Vec<STiOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    seq_db_read_memory_ti_list(s_file_data(&mfile)?, tis, in_order)
}

/// Read a text list of mixed ids from a file.
pub fn seq_db_read_mix_list(
    fname: &string,
    gis: &mut Vec<SGiOid>,
    tis: &mut Vec<STiOid>,
    sis: &mut Vec<SSiOid>,
    in_order: Option<&mut bool>,
) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    seq_db_read_memory_mix_list(s_file_data(&mfile)?, gis, tis, sis, in_order)
}

/// Read a text or binary PIG list from a file.
pub fn seq_db_read_pig_list(fname: &string, pigs: &mut Vec<SPigOid>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    seq_db_read_memory_pig_list(s_file_data(&mfile)?, pigs, in_order)
}

/// Read a text or binary taxonomy id list from a file.
pub fn seq_db_read_tax_id_list(fname: &string, taxids: &mut STaxIdsOids) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    seq_db_read_memory_tax_id_list(s_file_data(&mfile)?, taxids)
}

/// Read a text or binary GI list from a file, without OIDs.
pub fn seq_db_read_gi_list_gis(fname: &string, gis: &mut Vec<TGi>, in_order: Option<&mut bool>) -> Result<(), CException> {
    let mut pairs = Vec::new();
    seq_db_read_gi_list(fname, &mut pairs, in_order)?;
    gis.extend(pairs.iter().map(|x| x.gi));
    Ok(())
}

/// Read a Seq-id list from a file: text, or the binary format of version 5.
pub fn seq_db_read_si_list(fname: &string, sis: &mut Vec<SSiOid>, in_order: &mut bool, db_info: &mut SBlastSeqIdListInfo) -> Result<(), CException> {
    let mfile = CMemoryFile::new(&seq_db_make_os_path(fname))?;
    if CBlastSeqidlistFile::get_seqidlist(&mfile, sis, db_info)? != 0 {
        *in_order = true;
        Ok(())
    } else {
        seq_db_read_memory_si_list(s_file_data(&mfile)?, sis, Some(in_order))
    }
}

/// Type of ids in a list file
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EIdType {
    eGiList,
    eTiList,
    eSiList,
    eMixList,
    ePigList,
    eTaxIdList,
}

/// Reads a list of ids from a file. The original's class adds only a constructor to `CSeqDBGiList`.
pub struct CSeqDBFileGiList;

impl CSeqDBFileGiList {
    pub fn new(fname: &string, idtype: EIdType) -> Result<CSeqDBGiList, CException> {
        let mut m = SGiListData::default();
        let mut in_order = false;
        match idtype {
            EIdType::eGiList => seq_db_read_gi_list(fname, &mut m.m_gis_oids, Some(&mut in_order))?,
            EIdType::eTiList => seq_db_read_ti_list(fname, &mut m.m_tis_oids, Some(&mut in_order))?,
            EIdType::eSiList => seq_db_read_si_list(fname, &mut m.m_sis_oids, &mut in_order, &mut m.m_list_info)?,
            EIdType::eMixList => seq_db_read_mix_list(fname, &mut m.m_gis_oids, &mut m.m_tis_oids, &mut m.m_sis_oids, Some(&mut in_order))?,
            EIdType::ePigList => seq_db_read_pig_list(fname, &mut m.m_pigs_oids, Some(&mut in_order))?,
            EIdType::eTaxIdList => {
                seq_db_read_tax_id_list(fname, &mut m.m_tax_ids_oids)?;
                in_order = true;
            }
        }
        m.m_current_order = if in_order { ESortOrder::eGi } else { ESortOrder::eNone };
        Ok(CSeqDBGiList::from_data(m))
    }
}

/// Combine and quote list of database names.
pub fn seq_db_combine_and_quote(dbs: &[string], dbname: &mut string) {
    let mut sz = 0;

    for db in dbs {
        sz += 3 + db.len();
    }

    dbname.reserve(sz);

    for db in dbs {
        if !dbname.is_empty() {
            dbname.push(b' ');
        }

        if db.contains(&b' ') {
            dbname.push(b'"');
            dbname.extend_from_slice(db);
            dbname.push(b'"');
        } else {
            dbname.extend_from_slice(db);
        }
    }
}

/// Combine and quote list of database names (`vector<CTempString>` version).
pub fn seq_db_split_quoted_temp<'a>(dbname: &'a string, dbs: &mut Vec<CTempString<'a>>, keep_quote: bool) {
    let mut subs = Vec::new();

    seq_db_split_quoted(dbname, &mut subs, keep_quote);

    dbs.clear();
    dbs.reserve(subs.len());

    for iter in &subs {
        dbs.push(iter.as_slice());
    }
}

/// Split a (possibly) quoted list of database names into pieces.
pub fn seq_db_split_quoted<'a>(dbname: &'a string, dbs: &mut Vec<CSeqDB_Substring<'a>>, keep_quote: bool) {
    // split names
    let sub = |b: usize, e: usize| CSeqDB_Substring::from_string(&dbname[b..e]);

    let mut quoted = false;
    let mut begin = 0;

    let mut i = 0;
    while i < dbname.len() {
        let ch = dbname[i];

        if quoted {
            // Quoted mode sees '"' as the only actionable token.
            if ch == b'"' {
                if begin < i {
                    if keep_quote {
                        i += 1;
                    }
                    dbs.push(sub(begin, i));
                }
                begin = i + 1;
                quoted = false;
            }
        } else {
            // Non-quote mode: Space or quote starts the next string.
            if ch == b' ' {
                if begin < i {
                    dbs.push(sub(begin, i));
                }
                begin = i + 1;
            } else if ch == b'"' {
                if begin < i {
                    dbs.push(sub(begin, i));
                }
                begin = if keep_quote { i } else { i + 1 };
                quoted = true;
            }
        }
        i += 1;
    }

    if begin < dbname.len() {
        dbs.push(sub(begin, dbname.len()));
    }
}

/// GI list containing the intersection of two lists of GIs; `gis` gets sorted.
/// The original's class adds only constructors to `CSeqDBGiList`.
pub struct CIntersectionGiList;

impl CIntersectionGiList {
    pub fn from_gi_list(gilist: &CSeqDBGiList, gis: &mut [TGi]) -> CSeqDBGiList {
        let mut m = SGiListData::default();
        gilist.x_insure_order_gi();
        gis.sort_unstable();

        let mut list_i = 0;
        let list_n = gilist.get_num_gis();
        let mut gis_i = 0;
        let gis_n = gis.len();

        while list_i < list_n && gis_i < gis_n {
            let l = gilist.get_gi_oid(list_i).gi;
            let g = gis[gis_i];

            if l < g {
                list_i += 1;
                continue;
            }

            if l > g {
                gis_i += 1;
                continue;
            }

            m.m_gis_oids.push(gilist.get_gi_oid(list_i));

            list_i += 1;
            gis_i += 1;
        }

        m.m_current_order = if !m.m_gis_oids.is_empty() { ESortOrder::eGi } else { ESortOrder::eNone };
        CSeqDBGiList::from_data(m)
    }

    /// The GIs that are not in the negative list.
    pub fn from_negative_list(neg_gilist: &CSeqDBNegativeList, gis: &mut [TGi]) -> CSeqDBGiList {
        let mut m = SGiListData::default();
        neg_gilist.insure_order();
        gis.sort_unstable();

        let mut list_i = 0;
        let list_n = neg_gilist.get_num_gis();
        let mut gis_i = 0;
        let gis_n = gis.len();

        while list_i < list_n && gis_i < gis_n {
            let l = neg_gilist.get_gi(list_i);
            let g = gis[gis_i];

            if l < g {
                list_i += 1;
                continue;
            }

            if l > g {
                m.m_gis_oids.push(SGiOid { gi: gis[gis_i], oid: -1 });
                gis_i += 1;
                continue;
            }

            list_i += 1;

            let last_gi = gis[gis_i];
            loop {
                gis_i += 1;
                if !(gis_i < gis_n && gis[gis_i] == last_gi) {
                    break;
                }
            }
        }

        // push all the remaining vector gi's if any left
        while gis_i < gis_n {
            m.m_gis_oids.push(SGiOid { gi: gis[gis_i], oid: -1 });
            gis_i += 1;
        }

        m.m_current_order = if !m.m_gis_oids.is_empty() { ESortOrder::eGi } else { ESortOrder::eNone };
        CSeqDBGiList::from_data(m)
    }
}

/// Helper class to allow copy-on-write semantics for CSeqDBIdSet.
#[derive(Default, Clone)]
pub struct CSeqDBIdSet_Vector {
    m_ids: Vec<i64>,
    m_seq_ids: Vec<string>,
}

/// The vectors of numbers from which a `CSeqDBIdSet` can be made.
pub trait SIdSetNumber: Copy {
    fn to_int8(self) -> i64;
}
macro_rules! DEFINE_IDSET_NUMBER {
    ($($t:ty),*) => {$(impl SIdSetNumber for $t { fn to_int8(self) -> i64 { self as i64 } })*};
}
DEFINE_IDSET_NUMBER!(i32, i64, u64);

impl CSeqDBIdSet_Vector {
    pub fn from_ids<T: SIdSetNumber>(ids: &[T]) -> Self {
        CSeqDBIdSet_Vector { m_ids: ids.iter().map(|x| x.to_int8()).collect(), m_seq_ids: Vec::new() }
    }

    pub fn from_seq_ids(ids: &[string]) -> Self {
        CSeqDBIdSet_Vector { m_ids: Vec::new(), m_seq_ids: ids.to_vec() }
    }

    pub fn set(&mut self) -> &mut Vec<i64> {
        &mut self.m_ids
    }
    pub fn get(&self) -> &Vec<i64> {
        &self.m_ids
    }
    pub fn set_seq_ids(&mut self) -> &mut Vec<string> {
        &mut self.m_seq_ids
    }
    pub fn get_seq_ids(&self) -> &Vec<string> {
        &self.m_seq_ids
    }

    pub fn size(&self) -> usize {
        let mut n = self.m_ids.len();
        if n == 0 {
            n = self.m_seq_ids.len();
        }
        n
    }
}

/// Operations of `CSeqDBIdSet`
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EOperation {
    /// Found in both X and Y
    eAnd,
    /// Found in X or Y, but not both
    eXor,
    /// Found in either X or Y
    eOr,
}

/// `CSeqDBIdSet::EIdType`
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum EIdSetType {
    eGi,
    eTi,
    eSi,
}

/// SeqDB ID list for performing boolean set operations. The set may be negative: all but the
/// ids in it.
#[derive(Clone)]
pub struct CSeqDBIdSet {
    /// True for a positive ID list, false for a negative one.
    m_positive: bool,
    m_id_type: EIdSetType,
    m_ids: CSeqDBIdSet_Vector,
}

/// `blastdb::SortAndUnique`
pub fn x_sort_and_unique<T: Ord>(ids: &mut Vec<T>) {
    ids.sort_unstable();
    ids.dedup();
}

impl CSeqDBIdSet {
    /// A 'blank' set: all ids.
    pub fn new() -> Self {
        CSeqDBIdSet { m_positive: false, m_id_type: EIdSetType::eGi, m_ids: CSeqDBIdSet_Vector::default() }
    }

    pub fn from_ids<T: SIdSetNumber>(ids: &[T], t: EIdSetType, positive: bool) -> Self {
        let mut m_ids = CSeqDBIdSet_Vector::from_ids(ids);
        x_sort_and_unique(m_ids.set());
        CSeqDBIdSet { m_positive: positive, m_id_type: t, m_ids }
    }

    pub fn from_seq_ids(ids: &[string], t: EIdSetType, positive: bool) -> Self {
        let mut m_ids = CSeqDBIdSet_Vector::from_seq_ids(ids);
        x_sort_and_unique(m_ids.set_seq_ids());
        CSeqDBIdSet { m_positive: positive, m_id_type: t, m_ids }
    }

    /// Invert the current list.
    pub fn negate(&mut self) {
        self.m_positive = !self.m_positive;
    }

    /// Compute inclusion flags for a boolean operation: whether the result is positive, and
    /// whether ids found only in A, only in B, and in both are part of it.
    fn x_summarize_boolean_op(
        mut op: EOperation,
        mut a_pos: bool,
        mut b_pos: bool,
        result_pos: &mut bool,
        incl_a: &mut bool,
        incl_b: &mut bool,
        incl_ab: &mut bool,
    ) {
        *incl_a = false;
        *incl_b = false;
        *incl_ab = false;

        // Each binary boolean function can be represented as a 4 bit
        // descriptor.  The four bits indicate whether the result is true
        // when it appears, respectively, in neither list, only the second
        // list, only the first list, or in both lists.  For example, the
        // operation (A AND B) can be represented as (0001), and (A OR !B)
        // can be written as (1011).  In a positive ID list, 1 means that
        // an ID should be included in database iteration.

        // But 4-bit descriptors starting with a '1' correspond to logical
        // operations that include all IDs not appearing in either input
        // set.  But of course we do not have access to the IDs that do
        // not appear, so we cannot (feasibly) compute such operations.

        // To solve this problem, De Morgan's Laws are used to transform
        // the operation into its inverse, the results of which can be
        // applied to SeqDB as a negative ID list.

        // For our purposes, these three transforms are needed:
        //
        //  1. (!X and !Y) becomes !(X or Y)
        //  2. (!X or Y) becomes !(X and !Y)
        //  3. (X or !Y) becomes !(!X and Y)

        *result_pos = true;

        match op {
            EOperation::eAnd => {
                if !a_pos && !b_pos {
                    op = EOperation::eOr;
                    *result_pos = false;
                    a_pos = true;
                    b_pos = true;
                }
            }
            EOperation::eOr => {
                if !a_pos || !b_pos {
                    op = EOperation::eAnd;
                    *result_pos = false;
                    a_pos = !a_pos;
                    b_pos = !b_pos;
                }
            }
            EOperation::eXor => {
                *result_pos = a_pos == b_pos;
            }
        }

        // Once we have a legal operation, we construct these flags to
        // summarize the boolean operation.  (Each of these corresponds to
        // one of the bits in the 4-bit descriptor.)

        match op {
            EOperation::eAnd => {
                debug_assert!(a_pos || b_pos);
                *incl_a = !b_pos;
                *incl_b = !a_pos;
                *incl_ab = a_pos && b_pos;
            }
            EOperation::eOr => {
                debug_assert!(a_pos || b_pos);
                *incl_a = true;
                *incl_b = true;
                *incl_ab = true;
            }
            EOperation::eXor => {
                *incl_ab = a_pos != b_pos;
                *incl_a = !*incl_ab;
                *incl_b = !*incl_ab;
            }
        }
    }

    /// Compute boolean operation on two vectors.
    fn x_boolean_set_operation(op: EOperation, a: &[i64], a_pos: bool, b: &[i64], b_pos: bool, result: &mut Vec<i64>, result_pos: &mut bool) {
        let (mut incl_a, mut incl_b, mut incl_ab) = (false, false, false);

        Self::x_summarize_boolean_op(op, a_pos, b_pos, result_pos, &mut incl_a, &mut incl_b, &mut incl_ab);

        let (mut a_i, mut b_i) = (0, 0);

        while a_i < a.len() && b_i < b.len() {
            let (ax, bx) = (a[a_i], b[b_i]);
            
            

            let (target, included) = if ax < bx {
                a_i += 1;
                (ax, incl_a)
            } else if ax > bx {
                b_i += 1;
                (bx, incl_b)
            } else {
                a_i += 1;
                b_i += 1;
                (ax, incl_ab)
            };

            if included {
                result.push(target);
            }
        }

        if incl_a {
            result.extend_from_slice(&a[a_i..]);
        }

        if incl_b {
            result.extend_from_slice(&b[b_i..]);
        }
    }

    /// Perform a logical operation on a list of numbers.
    pub fn compute_ids<T: SIdSetNumber>(&mut self, op: EOperation, ids: &[T], positive: bool) {
        let mut result = CSeqDBIdSet_Vector::default();
        let mut b = CSeqDBIdSet_Vector::from_ids(ids);
        x_sort_and_unique(b.set());

        let mut result_pos = true;

        Self::x_boolean_set_operation(op, self.m_ids.get(), self.m_positive, b.get(), positive, result.set(), &mut result_pos);

        self.m_positive = result_pos;
        self.m_ids = result;
    }

    /// Perform a logical operation on a list.
    pub fn compute(&mut self, op: EOperation, ids: &CSeqDBIdSet) -> Result<(), CException> {
        if self.m_id_type != ids.m_id_type {
            NCBI_THROW!(CSeqDBException, eArgErr, "Set operation requested but ID types don't match.");
        }

        let mut result = CSeqDBIdSet_Vector::default();
        let mut result_pos = true;

        Self::x_boolean_set_operation(op, self.m_ids.get(), self.m_positive, ids.m_ids.get(), ids.m_positive, result.set(), &mut result_pos);

        self.m_positive = result_pos;
        self.m_ids = result;
        Ok(())
    }

    /// Checks whether a positive list has been produced.
    pub fn is_positive(&self) -> bool {
        self.m_positive
    }

    /// Retrieve a positive GI list.
    pub fn get_positive_list(&self) -> Result<CSeqDBGiList, CException> {
        let ids = CSeqDBGiList::new();

        if !self.m_positive {
            NCBI_THROW!(CSeqDBException, eFileErr, "Positive ID list requested but only negative exists.");
        }

        if self.m_id_type == EIdSetType::eTi {
            ids.reserve_tis(self.m_ids.size());

            for &iter in self.m_ids.get() {
                ids.add_ti(iter as TTi);
            }
        } else {
            ids.reserve_gis(self.m_ids.size());

            for &iter in self.m_ids.get() {
                debug_assert!((iter >> 32) == 0);
                ids.add_gi(iter);
            }
        }

        Ok(ids)
    }

    /// Retrieve a negative GI list.
    pub fn get_negative_list(&self) -> Result<CSeqDBNegativeList, CException> {
        if self.m_positive {
            NCBI_THROW!(CSeqDBException, eFileErr, "Negative ID list requested but only positive exists.");
        }

        let ids = CSeqDBNegativeList::new();

        if self.m_id_type == EIdSetType::eTi {
            ids.reserve_tis(self.m_ids.size());

            for &iter in self.m_ids.get() {
                ids.add_ti(iter as TTi);
            }
        } else if self.m_id_type == EIdSetType::eGi {
            ids.reserve_gis(self.m_ids.size());

            for &iter in self.m_ids.get() {
                debug_assert!((iter >> 32) == 0);
                ids.add_gi(iter);
            }
        } else {
            ids.reserve_sis(self.m_ids.size());

            for iter in self.m_ids.get_seq_ids() {
                ids.add_si(iter);
            }
        }

        Ok(ids)
    }

    /// Check if an ID list is blank: a negative list that excludes nothing.
    pub fn blank(&self) -> bool {
        !self.m_positive && 0 == self.m_ids.size()
    }
}

pub fn seq_db_file_integrity_assert(file: &str, line: i32, text: &str) -> Result<(), CException> {
    let msg = format!("Validation failed: [{text}] at {file}:{line}");
    NCBI_THROW!(CSeqDBException, eFileErr, msg);
}

/// Attempt to simplify a Seq-id: the kind of index it is looked up in, and the number or string
/// to look for. `num_id` and `simpler` keep their values where the original doesn't set them.
pub fn seq_db_simplify_seqid(bestid: &CSeq_id, acc: Option<&string>, num_id: &mut i64, str_id: &mut string, simpler: &mut bool) -> Result<ESeqDBIdType, CException> {
    let mut result = eStringId;

    let mut tsip = None;

    let mut matched = true;

    match bestid {
        CSeq_id::e_Gi(gi) => {
            *simpler = true;
            *num_id = *gi;
            result = eGiId;
        }

        CSeq_id::e_Gibbsq(id) => {
            *simpler = true;
            result = eStringId;
            *str_id = (*id as u32).to_string().into_bytes();
        }

        CSeq_id::e_General(dbt) => {
            if dbt.db == b"BL_ORD_ID" {
                *simpler = true;
                *num_id = dbt.tag.get_id()? as i64;
                result = eOID;
            } else if dbt.db == b"PIG" {
                *simpler = true;
                *num_id = dbt.tag.get_id()? as i64;
                result = ePigId;
            } else if dbt.db == b"ti" {
                *simpler = true;
                *num_id = match &dbt.tag {
                    CObject_id::e_Str(s) => NStr::string_to_int8(s, 0, 10)?,
                    tag => tag.get_id()? as i64,
                };
                result = eTiId;
            } else if NStr::compare_nocase(&dbt.db, b"GNOMON") == 0 {
                *str_id = bestid.as_fasta_string().to_ascii_lowercase();
                result = eStringId;
            } else if let CObject_id::e_Str(s) = &dbt.tag {
                result = eStringId;
                *str_id = s.to_ascii_lowercase();
            } else {
                // Use the default logic.
                matched = false;
            }
        }

        CSeq_id::e_Local(objid) => {
            *simpler = true;
            result = eStringId;
            if let CObject_id::e_Str(s) = objid {
                // sparse version will leave "lcl|" off.
                *str_id = s.to_ascii_lowercase();
            } else {
                // Local numeric ids are stored as strings.
                *str_id = STR!("lcl|", objid.get_id()?.to_string());
            }
        }

        // tsip types
        CSeq_id::e_Embl(_)
        | CSeq_id::e_Ddbj(_)
        | CSeq_id::e_Genbank(_)
        | CSeq_id::e_Tpg(_)
        | CSeq_id::e_Tpe(_)
        | CSeq_id::e_Tpd(_)
        | CSeq_id::e_Other(_)
        | CSeq_id::e_Swissprot(_)
        | CSeq_id::e_Gpipe(_) => tsip = bestid.get_textseq_id(),

        CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_) => tsip = bestid.get_textseq_id(),

        _ => matched = false,
    }

    // Default: if we have a string, use it; if we only have seqid,
    // create a string.  This should not happen if the seqid matches
    // one of the cases above, which currently correspond to all the
    // supported seqid types.

    let label_flags = CSeq_id::fLabel_GeneralDbIsContent | CSeq_id::fLabel_Version;

    if !matched {
        // (should not happen normally)

        *simpler = false;
        result = eStringId;

        if let Some(acc) = acc {
            *str_id = acc.to_ascii_lowercase();
        } else {
            bestid.get_label(str_id, crate::objects::seqloc::seq_id::eFasta, label_flags);
            str_id.make_ascii_lowercase();
        }
    }

    if let Some(tsip) = tsip {
        let mut found = false;

        if let Some(accession) = &tsip.accession {
            *str_id = accession.to_ascii_lowercase();
            found = true;

            if let Some(version) = tsip.version {
                str_id.push(b'.');
                str_id.extend_from_slice((version as u32).to_string().as_bytes());
            }
        } else if let Some(name) = &tsip.name {
            *str_id = name.to_ascii_lowercase();
            found = true;
        }

        if found {
            *simpler = true;
            result = eStringId;
        }
    }

    Ok(result)
}

/// Find the end of a single element in a Seq-id set, or `NPOS` in case of error.
///
/// Seq-id strings sometimes contain several Seq-ids.  This function
/// looks for the end of the first Seq-id, and will return its length.
/// Static methods of CSeq_id are used to evaluate tokens.
fn s_seq_db_end_of_fasta_id(str: &string, pos: usize) -> usize {
    // (Derived from s_EndOfFastaID()).

    let mut vbar = find(str, b'|', pos);

    if vbar == NPOS {
        return NPOS; // bad
    }

    // `portion.c_str()`: up to the first NUL
    let c_str = |s: &'_ [u8]| -> usize { s.iter().position(|&c| c == 0).unwrap_or(s.len()) };
    let portion = &str[pos..vbar];
    let mut choice = CSeq_id::which_inverse_seq_id(&portion[..c_str(portion)]);

    if choice != crate::objects::seqloc::CSeq_id_E_Choice::e_not_set {
        let mut vbar_prev = vbar;
        loop {
            vbar = find(str, b'|', vbar_prev + 1);

            if vbar == NPOS {
                break;
            }

            let element = &str[vbar_prev + 1..vbar];

            choice = CSeq_id::which_inverse_seq_id(&element[..c_str(element)]);

            if choice != crate::objects::seqloc::CSeq_id_E_Choice::e_not_set {
                vbar = vbar_prev;
                break;
            }
            vbar_prev = vbar;
        }
    } else {
        return NPOS; // bad
    }

    if vbar == NPOS { str.len() } else { vbar }
}

/// Parse string into a sequence of Seq-id objects; true if any were found.
///
/// The original catches only `invalid_argument` around the parsing, which `CSeq_id` doesn't
/// throw, so its errors go to the caller.
fn s_seq_db_parse_seq_ids(line: &string, seqids: &mut Vec<CSeq_id>) -> Result<bool, CException> {
    // (Derived from s_ParseFastaDefline()).

    seqids.clear();
    let mut pos = 0;

    while pos < line.len() {
        let end = s_seq_db_end_of_fasta_id(line, pos);

        if end == NPOS {
            // We didn't get a clean parse -- ignore the data after
            // this point, and return what we have.
            break;
        }

        seqids.push(CSeq_id::from_string(&line[pos..end], CSeq_id::fParse_AnyRaw)?);
        pos = end + 1;
    }

    Ok(!seqids.is_empty())
}

/// Attempt to simplify an accession (or any other id text).
pub fn seq_db_simplify_accession(acc: &string, num_id: &mut i64, str_id: &mut string, simpler: &mut bool) -> Result<ESeqDBIdType, CException> {
    let result;
    *num_id = u32::MAX as i64;

    let mut seqid_set = Vec::new();

    if s_seq_db_parse_seq_ids(acc, &mut seqid_set)? {
        // Something like SeqIdFindBest()
        let bestid = find_best_choice(&seqid_set, CSeq_id::best_rank_score).unwrap();

        result = seq_db_simplify_seqid(bestid, Some(acc), num_id, str_id, simpler)?;
    } else {
        // Check for bare pdb accession with underscore (such as 12AS_A). These
        // are not in the isam index and need to be translated to the
        // standard form (pdb|12AS|A).
        let mut seqids = Vec::new();
        if CSeq_id::parse_fasta_ids(&mut seqids, acc, false).is_err() {
            seqids.clear();
        }

        let front = seqids.first();
        if matches!(front, Some(CSeq_id::e_Pdb(_))) && find(acc, b'_', 0) != NPOS {
            *str_id = front.unwrap().as_fasta_string().to_ascii_lowercase();
        } else if matches!(front, Some(CSeq_id::e_Local(_))) {
            // Chec for gnl dbs
            if find(acc, b':', 0) != NPOS {
                const GNL_DBs: [&str; 4] = ["CDD", "SRA", "TSA", "GNOMON"];
                let (db_tag, gnl_id, _) = NStr::split_in_two(acc, b":");
                let mut known = false;
                for p in GNL_DBs {
                    if NStr::equal_nocase(p.as_bytes(), db_tag) {
                        *str_id = STR!("gnl|", db_tag, "|", gnl_id);
                        // The original replaces the parsed id by this one, and then doesn't use it.
                        CSeq_id::from_string(str_id, CSeq_id::fParse_AnyRaw)?;
                        known = true;
                        break;
                    }
                }
                if !known {
                    *str_id = acc.clone();
                }
            } else if NStr::string_to_int8(acc, 0, 10).is_ok() {
                *str_id = STR!("lcl|", acc);
            } else {
                *str_id = acc.clone();
            }
        } else {
            *str_id = acc.clone();
        }
        result = eStringId;
        *simpler = false;
    }

    Ok(result)
}

/// The simplified string of an accession; empty if it is looked up by number.
pub fn seq_db_simplify_accession_string(acc: &string) -> Result<string, CException> {
    let (mut num_id, mut str_id, mut simpler) = (0, string::new(), false);
    let result = seq_db_simplify_accession(acc, &mut num_id, &mut str_id, &mut simpler)?;
    Ok(if result == eStringId { str_id } else { string::new() })
}

fn s_extn_mol(db_is_protein: bool, ext: &str) -> string {
    STR!(if db_is_protein { "p" } else { "n" }, ext)
}

/// Retrieves a list of all supported file extensions for BLAST databases.
pub fn seq_db_get_file_extensions(db_is_protein: bool, extn: &mut Vec<string>, dbver: EBlastDbVersion) {
    extn.clear();
    let mut add = |exts: &[&str]| extn.extend(exts.iter().map(|e| s_extn_mol(db_is_protein, e)));

    // alias, index, header and sequence file; ISAM numeric index and data file
    add(&["al", "in", "hr", "sq", "ni", "nd"]);
    if dbver == eBDB_Version4 {
        // ISAM string index and data file
        add(&["si", "sd"]);
    }
    // ISAM PIG index and data file; BLASTDB metadata
    add(&["pi", "pd", "js"]);
    if dbver == eBDB_Version5 {
        let mut lmdbs = Vec::new();
        seq_db_get_lmdb_file_extensions(db_is_protein, &mut lmdbs);
        extn.extend(lmdbs);
    }
    let mut add = |exts: &[&str]| extn.extend(exts.iter().map(|e| s_extn_mol(db_is_protein, e)));
    // Contain masking information: ISAM mask index file, data file (big-endian and little-endian)
    add(&["aa", "ab", "ac"]);
    // OID to GI file; ISAM sequence hash index and data file; ISAM trace id index and data file;
    // OID mask file to exclude models
    add(&["og", "hi", "hd", "ti", "td", "xm"]);
}

pub fn seq_db_get_lmdb_file_extensions(db_is_protein: bool, extn: &mut Vec<string>) {
    *extn = ["db", "os", "ot", "tf", "to", "db-lock", "tf-lock"].iter().map(|p| s_extn_mol(db_is_protein, p)).collect();
}

pub fn seq_db_get_metadata_file_extension(db_is_protein: bool, extn: &mut string) {
    *extn = s_extn_mol(db_is_protein, "js");
}

/// Check if seq id is blastdb string id type
pub fn is_string_id(id: &CSeq_id) -> bool {
    match id {
        CSeq_id::e_Gi(_) => false,
        CSeq_id::e_General(dbt) => dbt.db != b"PIG",
        _ => true,
    }
}

/// Return blast db v5 seq id string
pub fn get_blast_seq_id_string(seqid: &CSeq_id, version: bool) -> string {
    if matches!(seqid, CSeq_id::e_Pir(_) | CSeq_id::e_Prf(_)) {
        return seqid.as_fasta_string();
    }

    seqid.get_seq_id_string(version)
}

/// Return file extension based on Oid Mask Type
pub fn seq_db_get_oid_mask_file_ext(db_is_protein: bool, t: EOidMaskType) -> Result<string, CException> {
    match t {
        fExcludeModel => Ok(s_extn_mol(db_is_protein, "xm")),
        _ => NCBI_THROW!(CSeqDBException, eArgErr, "Invalid oid mask type."),
    }
}
