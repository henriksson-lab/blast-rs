//! objtools/blast/seqdb_reader/impl/seqdbisam
//!
//! ISAM index lookup: a sorted data file, and an index file with every `m_page_size`-th key of it.
//! Numeric files hold (key, OID) pairs of big-endian integers; string files hold lines of
//! `key\x02oid\n`.
use super::seqdbatlas::*;
use super::seqdbfile::{s_damaged, s_section};
use super::seqdbgeneral::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CFile;
use crate::corelib::ncbistr::{NStr, find};
use crate::corelib::{NPOS, string};
use crate::objects::seqloc::CSeq_id;
use crate::objects::{TGi, TIntId};
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::{NCBI_THROW, STR};

/// Use Parabolic Binary Search to find the first gilist that
/// is greater-than-or-equal-to the key
#[inline]
fn s_advance_gi_list<T: SGiListKey>(gis: &CSeqDBGiList, gi_index: &mut i32, gis_size: i32, key: &T) {
    while *gi_index < gis_size && T::key(gis, *gi_index) < key {
        *gi_index += 1;

        let mut jump = 2;
        while *gi_index + jump < gis_size && T::key(gis, *gi_index + jump) < key {
            *gi_index += jump;
            jump *= 2;
        }
    }

    // skipping translated elements
    while *gi_index < gis_size && T::is_value_set(gis, *gi_index) {
        *gi_index += 1;
    }
}

/// Use Parabolic Binary Search to find the largest sample that
/// is less-than-or-equal-to the first untranslated target GI.
#[inline]
fn s_advance_key_list<T: PartialOrd>(keys: &[T], index: &mut i32, num_keys: i32, target: &T) {
    while *index < num_keys && keys[*index as usize] <= *target {
        *index += 1;

        let mut jump = 2;
        while *index + jump < num_keys && keys[(*index + jump) as usize] <= *target {
            *index += jump;
            jump *= 2;
        }
    }

    *index -= 1;
}

/// apply the translation (if we have it) for those GIs.
#[inline]
fn s_set_translation<T: SGiListKey>(gis: &CSeqDBGiList, gi_index: &mut i32, gis_size: i32, key: &T, value: i32) {
    while *gi_index < gis_size && T::key(gis, *gi_index) == key {
        T::set_value(gis, *gi_index, value);
        *gi_index += 1;
    }
}

/// `EIsamDbType`: types of database this class can access.
pub type EIsamDbType = i32;
/// Numeric database with Key/Value pairs in the index file.
pub const eNumeric: EIsamDbType = 0;
/// This type is not supported.
pub const eNumericNoData: EIsamDbType = 1;
/// String database type used here.
pub const eString: EIsamDbType = 2;
/// This type is not supported.
pub const eStringDatabase: EIsamDbType = 3;
/// This type is not supported.
pub const eStringBin: EIsamDbType = 4;
/// Like eNumeric but with 8 bytes of Key data per record.
pub const eNumericLongId: EIsamDbType = 5;

/// `CSeqDBIsam::TTi`; not the unsigned `TTi` of `seqdbcommon`.
type TTi = i64;

/// Stores a key for an ISAM file.
#[derive(Default)]
struct SIsamKey {
    /// True if a key has been assigned.
    m_is_set: bool,
    /// The key, if it is numeric.
    m_n_key: i64,
    /// The key, if it is a string.
    m_s_key: string,
}

impl SIsamKey {
    // If case insensitive string comparisons are desired, the
    // keys should be upcased before calling these methods.
    fn is_set(&self) -> bool {
        self.m_is_set
    }
    fn set_numeric(&mut self, ident: i64) {
        self.m_is_set = true;
        self.m_n_key = ident;
    }
    fn get_numeric(&self) -> i64 {
        self.m_n_key
    }
    fn set_string(&mut self, ident: string) {
        self.m_is_set = true;
        self.m_s_key = ident;
    }
    fn get_string(&self) -> &string {
        &self.m_s_key
    }
    fn outside_first_bound(&self, ident: i64) -> bool {
        self.m_is_set && ident < self.m_n_key
    }
    fn outside_first_bound_string(&self, ident: &string) -> bool {
        self.m_is_set && ident < &self.m_s_key
    }
    fn outside_last_bound(&self, ident: i64) -> bool {
        self.m_is_set && ident > self.m_n_key
    }
    fn outside_last_bound_string(&self, ident: &string) -> bool {
        self.m_is_set && ident > &self.m_s_key
    }
}

/// Exit conditions occurring in this code.
type EErrorCode = i32;
/// The key was not found
const eNotFound: EErrorCode = 1;
/// Lookup was successful
const eNoError: EErrorCode = 0;
/// The format version of the ISAM file is unsupported.
const eBadVersion: EErrorCode = -10;
/// The requested ISAM type did not match the file.
const eBadType: EErrorCode = -11;
/// The file was not found, or was the wrong length.
const eWrongFile: EErrorCode = -12;
/// The file was not found, or was the wrong length.
const eInitFailed: EErrorCode = -13;

/// Format version of the ISAM files
const ISAM_VERSION: i32 = 1;

/// Default page size for numeric indices
const DEFAULT_NISAM_SIZE: i32 = 256;

/// Default page size for string indices
const DEFAULT_SISAM_SIZE: i32 = 64;

/// Special page size value which indicates a memory-only string index
const MEMORY_ONLY_PAGE_SIZE: i32 = 1;

/// The terminating character for string ISAM keys when data is present.
const ISAM_DATA_CHAR: u8 = 2;

/// Manages one ISAM file, which will translate either PIGs, GIs, or Accessions to OIDs.
/// Translation in the other direction is done in the CSeqDBVol code. Files managed by this class
/// include those with the extensions pni, pnd, ppi, ppd, psi, psd, nsi, nsd, nni, and nnd.
pub struct CSeqDBIsam {
    m_atlas: &'static CSeqDBAtlas,
    /// The type of identifier this class uses
    m_ident_type: ESeqDBIdType,
    /// A persistent lease on the ISAM index file.
    m_index_lease: CSeqDBFileMemMap,
    /// A persistent lease on the ISAM data file.
    m_data_lease: CSeqDBFileMemMap,
    /// The format type of database files found (eNumeric or eString).
    m_type: i32,
    m_data_fname: string,
    m_index_fname: string,
    m_data_file_length: TIndx,
    m_index_file_length: TIndx,
    /// Number of terms in database
    m_num_terms: i32,
    /// Number of terms in ISAM index
    m_num_samples: i32,
    /// Page size of ISAM index
    m_page_size: i32,
    /// Maximum string length in the database
    m_max_line_size: i32,
    /// Options set by upper layer
    m_idx_option: i32,
    /// Flag indicating whether initialization has been done.
    m_initialized: bool,
    /// Offset of samples in index file.
    m_key_sample_offset: TIndx,
    /// First volume key
    m_first_key: SIsamKey,
    /// Last volume key
    m_last_key: SIsamKey,
    /// Use Uint8 for the key
    m_long_id: bool,
    /// size of the numeric key-data pair
    m_term_size: i32,
}

/// The specialisations of `x_LoadIndex<T>` and `x_LoadData<T>`: how keys are read from the files.
trait TIsamKey: SGiListKey {
    fn x_load_index(isam: &CSeqDBIsam, keys: &mut Vec<Self>, offs: &mut Vec<TIndx>) -> Result<(), CException>;
    fn x_load_data(isam: &CSeqDBIsam, keys: &mut Vec<Self>, vals: &mut Vec<i32>, num_keys: i32, begin: TIndx) -> Result<(), CException>;
}

macro_rules! DEFINE_NUMERIC_ISAM_KEY {
    ($($t:ty),*) => {$(
        impl TIsamKey for $t {
            fn x_load_index(isam: &CSeqDBIsam, keys: &mut Vec<Self>, offs: &mut Vec<TIndx>) -> Result<(), CException> {
                let begin = isam.m_key_sample_offset;
                let samples = isam.x_index_section(begin, begin + isam.m_num_samples as TIndx * isam.m_term_size as TIndx)?;
                for (index, keydatap) in samples.chunks_exact(isam.m_term_size as usize).enumerate() {
                    keys.push(isam.x_get_numeric_key(keydatap) as $t);
                    offs.push(index as TIndx * isam.m_page_size as TIndx * isam.m_term_size as TIndx);
                }
                offs.push(isam.m_num_terms as TIndx * isam.m_term_size as TIndx);
                Ok(())
            }

            fn x_load_data(isam: &CSeqDBIsam, keys: &mut Vec<Self>, vals: &mut Vec<i32>, num_keys: i32, begin: TIndx) -> Result<(), CException> {
                let page = isam.x_data_section(begin, begin + num_keys as TIndx * isam.m_term_size as TIndx)?;
                for keydatap in page.chunks_exact(isam.m_term_size as usize) {
                    keys.push(isam.x_get_numeric_key(keydatap) as $t);
                    vals.push(isam.x_get_numeric_data(keydatap));
                }
                Ok(())
            }
        }
    )*};
}
DEFINE_NUMERIC_ISAM_KEY!(TGi, TPig);

/// The characters of `p` up to `end`; leaves `p` behind it. None if there is no `end`.
fn s_read_until<'a>(p: &mut &'a [u8], end: u8) -> Option<&'a [u8]> {
    let n = p.iter().position(|c| *c == end)?;
    let s = &p[..n];
    *p = &p[n + 1..];
    Some(s)
}

impl TIsamKey for string {
    fn x_load_index(isam: &CSeqDBIsam, keys: &mut Vec<Self>, offs: &mut Vec<TIndx>) -> Result<(), CException> {
        let offset_begin = isam.m_key_sample_offset;
        let num_samples = isam.m_num_samples as TIndx;
        let sample_begin = offset_begin + 4 * (num_samples + 1);

        // load offset array
        for offset in isam.x_index_section(offset_begin, sample_begin)?.chunks_exact(4) {
            // Get the data_offsets
            offs.push(seq_db_get_std_ord::<u32>(offset) as TIndx);
        }

        // load sample array
        for offset in isam.x_index_section(sample_begin, sample_begin + 4 * num_samples)?.chunks_exact(4) {
            // Get the index_offsets
            let offset_begin = seq_db_get_std_ord::<u32>(offset) as TIndx;
            // Lookup the samples
            let mut keydatap = isam.x_index_section(offset_begin, isam.x_index_end())?;
            let Some(key) = s_read_until(&mut keydatap, ISAM_DATA_CHAR) else {
                return Err(s_damaged(&isam.m_index_fname));
            };
            keys.push(key.to_vec());
        }
        Ok(())
    }

    fn x_load_data(isam: &CSeqDBIsam, keys: &mut Vec<Self>, vals: &mut Vec<i32>, num_keys: i32, begin: TIndx) -> Result<(), CException> {
        let mut keydatap = isam.x_data_section(begin, isam.m_data_lease.get_file_data().len() as TIndx)?;
        for _ in 0..num_keys {
            let (Some(key), Some(val)) = (s_read_until(&mut keydatap, ISAM_DATA_CHAR), s_read_until(&mut keydatap, b'\n')) else {
                return Err(s_damaged(&isam.m_data_fname));
            };
            keys.push(key.to_vec());
            vals.push(NStr::string_to_uint(val, 0, 10)? as i32);
        }
        Ok(())
    }
}

/// Return NUL for nulls or EOL characters
///
/// This function returns a NUL byte for any of NUL, CR, or NL.  This
/// is done because these characters are used to terminate the
/// variable length records in a string-based ISAM file.
#[inline(always)]
fn s_seq_db_isam_nullify_eols(c: u8) -> u8 {
    if SEQDB_ISEOL(c) { 0 } else { c }
}

/// Returns true if the character is a terminator for an ISAM key.
#[inline(always)]
fn ENDS_ISAM_KEY(p: u8) -> bool {
    p == ISAM_DATA_CHAR || s_seq_db_isam_nullify_eols(p) == 0
}

/// In case if acc2 does not have version and acc1 has version
/// check if it is the same accession
fn s_is_same_accession(acc1: &string, acc2: &string) -> bool {
    let mut same_accession = false;
    if find(acc2, b'.', 0) == NPOS {
        // no version in acc2; the original first looks for acc2 anywhere in acc1, which only saves time
        if find(acc1, b'.', 0) != NPOS {
            let (accession, _version, _) = NStr::split_in_two(acc1, b".");
            if acc2 == accession {
                same_accession = true;
            }
        }
    }
    same_accession
}

/// In case if keys[currIndex] does not have version and keys[currIndex + 1] has version
/// check if it is the same accession
fn s_is_same_accession_next(keys: &[string], num_keys: i32, curr_index: i32) -> bool {
    let mut same_accession = false;
    if curr_index < num_keys - 1 {
        same_accession = s_is_same_accession(&keys[curr_index as usize + 1], &keys[curr_index as usize]);
    }
    same_accession
}

/// `atoi`
fn s_atoi(s: &string) -> i32 {
    let mut z = s.clone();
    z.push(0);
    unsafe { libc::atoi(z.as_ptr() as *const _) }
}

impl CSeqDBIsam {
    /// An ISAM file object corresponds to an index file and a data file, and converts identifiers
    /// (string, GI, or PIG) into OIDs relative to a particular database volume.
    pub fn new(atlas: &'static CSeqDBAtlas, dbname: &string, prot_nucl: u8, file_ext_char: u8, ident_type: ESeqDBIdType) -> Result<Self, CException> {
        // These are the types that readdb.c seems to use.
        let m_type = match ident_type {
            eGiId | ePigId | eTiId => eNumeric,
            eStringId | eHashId => eString,
            _ => NCBI_THROW!(CSeqDBException, eArgErr, "Error: ident type argument not valid"),
        };

        let (m_index_fname, m_data_fname) = Self::x_make_filenames(dbname, prot_nucl, file_ext_char)?;
        let mut isam = CSeqDBIsam {
            m_atlas: atlas,
            m_ident_type: ident_type,
            m_index_lease: CSeqDBFileMemMap::new(atlas),
            m_data_lease: CSeqDBFileMemMap::new(atlas),
            m_type,
            m_data_fname,
            m_index_fname,
            m_data_file_length: 0,
            m_index_file_length: 0,
            m_num_terms: 0,
            m_num_samples: 0,
            m_page_size: 0,
            m_max_line_size: 0,
            m_idx_option: 0,
            m_initialized: false,
            m_key_sample_offset: 0,
            m_first_key: SIsamKey::default(),
            m_last_key: SIsamKey::default(),
            m_long_id: false,
            m_term_size: 8,
        };
        let opened = isam.m_index_lease.init(&isam.m_index_fname).and_then(|()| isam.m_data_lease.init(&isam.m_data_fname));
        if opened.is_err() {
            isam.un_lease();
            let msg = STR!("Error: Could not open input file (", isam.m_index_fname, "/", isam.m_data_fname, ")");
            NCBI_THROW!(CSeqDBException, eFileErr, msg);
        }
        if isam.m_type == eNumeric {
            isam.m_page_size = DEFAULT_NISAM_SIZE;
        } else {
            isam.m_page_size = DEFAULT_SISAM_SIZE;
        }
        if eNoError != isam.x_init_search() {
            isam.m_initialized = false;
        }
        isam.x_find_index_bounds()?;
        Ok(isam)
    }

    /// PIG translation
    pub fn pig_to_oid(&self, pig: TPig, oid: &mut TOid) -> Result<bool, CException> {
        debug_assert!(self.m_ident_type == ePigId);
        self.x_ident_to_oid(pig as i64, oid)
    }

    /// GI or TI translation
    pub fn id_to_oid(&self, id: i64, oid: &mut TOid) -> Result<bool, CException> {
        debug_assert!(self.m_ident_type == eGiId || self.m_ident_type == eTiId);
        self.x_ident_to_oid(id, oid)
    }

    /// Part of the index file.
    fn x_index_section(&self, begin: TIndx, end: TIndx) -> Result<&[u8], CException> {
        s_section(self.m_index_lease.get_file_data(), begin, end, &self.m_index_fname)
    }

    fn x_index_end(&self) -> TIndx {
        self.m_index_lease.get_file_data().len() as TIndx
    }

    /// Part of the data file.
    fn x_data_section(&self, begin: TIndx, end: TIndx) -> Result<&[u8], CException> {
        s_section(self.m_data_lease.get_file_data(), begin, end, &self.m_data_fname)
    }

    #[inline(always)]
    fn x_get_numeric_key(&self, p: &[u8]) -> u64 {
        if self.m_long_id { seq_db_get_std_ord(p) } else { seq_db_get_std_ord::<u32>(p) as u64 }
    }

    #[inline(always)]
    fn x_get_numeric_data(&self, p: &[u8]) -> i32 {
        if self.m_long_id { seq_db_get_std_ord(&p[8..]) } else { seq_db_get_std_ord(&p[4..]) }
    }

    fn x_init_search(&mut self) -> EErrorCode {
        if self.m_initialized {
            return eNoError;
        }

        let info_needed = 10 * size_of::<i32>() as TIndx;

        let mut index_file_length = 0;
        let found_index_file = self.m_atlas.get_file_size_l(&self.m_index_fname, &mut index_file_length);
        self.m_index_file_length = index_file_length;

        if !found_index_file || self.m_index_file_length < info_needed {
            return eWrongFile;
        }

        let Ok(file_info) = self.x_index_section(0, info_needed) else {
            return eWrongFile;
        };
        let file_info = |i: usize| -> i32 { seq_db_get_std_ord(&file_info[4 * i..]) };
        let (version, mut isam_type) = (file_info(0), file_info(1));
        let (data_file_length, num_terms, num_samples, page_size) = (file_info(2) as TIndx, file_info(3), file_info(4), file_info(5));
        let (max_line_size, idx_option) = (file_info(6), file_info(7));

        // Check for consistence of files and parameters

        if version != ISAM_VERSION {
            return eBadVersion;
        }

        if isam_type == eNumericLongId && self.m_type == eNumeric {
            self.m_long_id = true;
            self.m_term_size = 12;
            isam_type = eNumeric;
        }

        if isam_type != self.m_type {
            return eBadType;
        }

        self.m_num_terms = num_terms;
        self.m_num_samples = num_samples;
        self.m_page_size = page_size;
        self.m_max_line_size = max_line_size;

        if self.m_page_size != MEMORY_ONLY_PAGE_SIZE {
            // Special case of memory-only index
            self.m_data_file_length = data_file_length;

            let mut disk_file_length = 0;
            let found_data_file = self.m_atlas.get_file_size_l(&self.m_data_fname, &mut disk_file_length);

            if !found_data_file || self.m_data_file_length != disk_file_length {
                return eWrongFile;
            }
        }

        // This space reserved for future use

        self.m_idx_option = idx_option;

        self.m_key_sample_offset = 9 * size_of::<i32>() as TIndx;

        self.m_initialized = true;

        eNoError
    }

    /// Determine the number of elements in the data page.
    fn x_get_page_num_elements(&self, sample_num: i32, start: &mut i32) -> i32 {
        *start = sample_num * self.m_page_size;

        if sample_num + 1 == self.m_num_samples { self.m_num_terms - *start } else { self.m_page_size }
    }

    /// Search the sampled numbers of the index file: either finds the number there (or that it is
    /// out of range), or the page where it must be.
    fn x_search_index_numeric(
        &self,
        number: i64,
        mut data: Option<&mut i32>,
        mut index: Option<&mut u32>,
        sample_num: &mut i32,
        done: &mut bool,
    ) -> Result<EErrorCode, CException> {
        if !self.m_initialized {
            *done = true;
            // Return just any error
            return Ok(eInitFailed);
        }

        if self.x_out_of_bounds(number) {
            *done = true;
            return Ok(eNotFound);
        }

        debug_assert!(self.m_type != eNumericNoData);

        // Search the sample file.

        let mut start = 0i32;
        let mut stop = self.m_num_samples - 1;

        while stop >= start {
            *sample_num = ((stop.wrapping_add(start) as u32) >> 1) as i32;

            let offset_begin = self.m_key_sample_offset + self.m_term_size as TIndx * *sample_num as TIndx;

            self.m_index_lease.init(&self.m_index_fname)?;
            let keydatap = self.x_index_section(offset_begin, offset_begin + self.m_term_size as TIndx)?;
            let key = self.x_get_numeric_key(keydatap) as i64;

            // If this is an exact match, return the master term number.

            if key == number {
                if let Some(data) = data.as_deref_mut() {
                    *data = self.x_get_numeric_data(keydatap);
                }

                if let Some(index) = index.as_deref_mut() {
                    *index = (*sample_num * self.m_page_size) as u32;
                }

                *done = true;
                return Ok(eNoError);
            }

            // Otherwise, search for the next sample.

            if number < key {
                *sample_num -= 1;
                stop = *sample_num;
            } else {
                start = *sample_num + 1;
            }
        }

        // If the term is out of range altogether, report not finding it.

        if *sample_num < 0 || *sample_num >= self.m_num_samples {
            if let Some(data) = data {
                *data = eNotFound;
            }

            if let Some(index) = index {
                *index = eNotFound as u32;
            }

            *done = true;
            return Ok(eNotFound);
        }

        *done = false;
        Ok(eNoError)
    }

    /// Find the ID in the negative ID list, starting at `index`, which is moved forward to it.
    /// `get_id` is `x_GetId` for the kind of list.
    #[inline]
    fn x_find_in_negative_list<K: PartialOrd>(ids_size: i32, get_id: impl Fn(i32) -> K, index: &mut i32, key: K) -> bool {
        let mut found = false;

        // Skip any that are less than key.

        while *index < ids_size && get_id(*index) < key {
            *index += 1;

            let mut jump = 2;

            while (*index + jump) < ids_size && get_id(*index + jump) < key {
                *index += jump;
                jump += jump;
            }
        }

        // Check whether the GI or TI was found.

        if *index < ids_size && get_id(*index) == key {
            found = true;
        }

        found
    }

    /// Iterate over the whole ISAM file, noting for each OID whether it has ids that are not in
    /// the negative list.
    fn x_search_negative_multi(&self, vol_start: i32, vol_end: i32, ids: &CSeqDBNegativeList, use_tis: bool) -> Result<(), CException> {
        if !self.m_initialized {
            NCBI_THROW!(CSeqDBException, eArgErr, "Error: Unable to use ISAM index in batch mode.");
        }

        // We can use Parabolic Binary Search for the negative GI list but
        // not for the ISAM file data, because in the negative ID list
        // case, every line of the ISAM data must be looked at.

        debug_assert!(self.m_type != eNumericNoData);

        // Translate the entire Gi List.

        let gilist_size = if use_tis { ids.get_num_tis() } else { ids.get_num_gis() };
        let ids_size = ids.list_size();
        let get_id = |index| if use_tis { ids.get_ti(index) as i64 } else { ids.get_gi(index) };

        let mut gilist_index = 0;

        let mut sample_index = 0;

        while sample_index < self.m_num_samples {
            let (mut start, mut num_elements) = (0, 0);

            let data_page = self.x_map_data_page(sample_index, &mut start, &mut num_elements)?;

            for i in 0..num_elements {
                // 1. Get the ID+OID from the data page.

                let (isam_key, isam_data) = self.x_get_data_element(data_page, i);

                // 2. Look for it in the negative id list.

                let mut found = false;

                if gilist_index < gilist_size {
                    found = Self::x_find_in_negative_list(ids_size, get_id, &mut gilist_index, isam_key);
                }

                // 3. If not found, add the OID to the negative ID list.

                if isam_data < vol_end {
                    if found {
                        // OID is found, but may not be included yet.
                        ids.add_visible_oid(isam_data + vol_start);
                    } else {
                        // OID is included for iteration.
                        ids.add_included_oid(isam_data + vol_start);
                    }
                }
            }

            // Move to next data page.  Note that for a negative ID list
            // processing, we don't actually fetch any samples, because
            // every ID->OID line needs to be examined anyway.

            sample_index += 1;
        }
        Ok(())
    }

    /// The same for a list of Seq-ids.
    fn x_search_negative_multi_seq(&self, vol_start: i32, vol_end: i32, ids: &CSeqDBNegativeList) -> Result<(), CException> {
        let gilist_size = ids.list_size();
        if gilist_size == 0 {
            return Ok(());
        }

        if !self.m_initialized {
            // Most ordinary errors (missing GIs for example) are
            // ignored for "multi" mode searches.  But if a GI list is
            // specified, and cannot be interpreted, it is an error.

            NCBI_THROW!(CSeqDBException, eArgErr, "Error: Unable to use ISAM index in batch mode.");
        }

        let mut sample_keys: Vec<string> = Vec::with_capacity(self.m_num_samples as usize);
        let mut page_offs = Vec::with_capacity(self.m_num_samples as usize + 1);
        let mut keys: Vec<string> = Vec::with_capacity(self.m_page_size as usize);
        let mut vals = Vec::with_capacity(self.m_page_size as usize);

        string::x_load_index(self, &mut sample_keys, &mut page_offs)?;

        let mut gilist_index = 0;
        let mut sample_index = 0;

        while sample_index < self.m_num_samples {
            // Now we should be ready to search a data block.
            keys.clear();
            vals.clear();

            let mut num_keys = self.m_page_size;
            if sample_index + 1 == self.m_num_samples {
                num_keys = self.m_num_terms - sample_index * self.m_page_size;
            }

            string::x_load_data(self, &mut keys, &mut vals, num_keys, page_offs[sample_index as usize])?;

            let mut i = 0;
            while i < num_keys {
                // 2. Look for it in the negative id list.

                let mut found = false;
                if gilist_index < gilist_size {
                    found = Self::x_find_in_negative_list(gilist_size, |index| ids.get_si(index), &mut gilist_index, &keys[i as usize]);
                }
                let val = vals[i as usize];
                if val < vol_end {
                    if found {
                        // OID is found, but may not be included yet.
                        ids.add_visible_oid(val + vol_start);
                        // If next accession is the same as current, but with version
                        if s_is_same_accession_next(&keys, num_keys, i) {
                            i += 1; // skip next check - sequence already excluded
                        }
                    } else {
                        // OID is included for iteration.
                        // Only include next accession if it is not the same as current (but with version)
                        // because it may be in exclude list. The check will be done in the next step
                        if !s_is_same_accession_next(&keys, num_keys, i) {
                            ids.add_included_oid(val + vol_start);
                        }
                    }
                }
                i += 1;
            }
            // Move to next data page.  Note that for a negative ID list
            // processing, we don't actually fetch any samples, because
            // every ID->OID line needs to be examined anyway.

            sample_index += 1;
        }
        Ok(())
    }

    /// Search one page of the data file.
    fn x_search_data_numeric(&self, number: i64, data: Option<&mut i32>, index: Option<&mut u32>, sample_num: i32) -> Result<EErrorCode, CException> {
        // Load the appropriate page of numbers into memory.
        debug_assert!(self.m_type != eNumericNoData);

        let mut start = 0;
        let num_elements = self.x_get_page_num_elements(sample_num, &mut start);

        let mut first = start;
        let mut last = start + num_elements - 1;

        let term_size = self.m_term_size as TIndx;
        let key_data_page_start = {
            self.m_data_lease.init(&self.m_data_fname)?;
            self.x_data_section(start as TIndx * term_size, (start as TIndx + num_elements as TIndx) * term_size)?
        };
        let key_data = |current: i32| &key_data_page_start[((current - start) as TIndx * term_size) as usize..];

        let mut found = false;
        let mut current = 0i32;

        // Search the page for the number.
        while first <= last {
            current = (first + last) / 2;

            let key = self.x_get_numeric_key(key_data(current)) as i64;

            if key > number {
                current -= 1;
                last = current;
            } else if key < number {
                current += 1;
                first = current;
            } else {
                found = true;
                break;
            }
        }

        if !found {
            if let Some(data) = data {
                *data = eNotFound;
            }

            if let Some(index) = index {
                *index = eNotFound as u32;
            }

            return Ok(eNotFound);
        }

        if let Some(data) = data {
            *data = self.x_get_numeric_data(key_data(current));
        }

        if let Some(index) = index {
            *index = (start + current) as u32;
        }

        Ok(eNoError)
    }

    /// Main search function of Numeric ISAM: `data` is the value of the key, `index` its place.
    fn x_numeric_search(&self, number: i64, mut data: Option<&mut i32>, mut index: Option<&mut u32>) -> Result<EErrorCode, CException> {
        let mut done = false;
        let mut sample_num = 0;

        let mut error = self.x_search_index_numeric(number, data.as_deref_mut(), index.as_deref_mut(), &mut sample_num, &mut done)?;

        if !done {
            error = self.x_search_data_numeric(number, data, index, sample_num)?;
        }

        Ok(error)
    }

    /// Find the first character where a term differs from the key at `key_offset` in a file.
    fn x_diff_char_lease(
        &self,
        term_in: &string,
        lease: &CSeqDBFileMemMap,
        file_name: &string,
        file_length: TIndx,
        at_least: u32,
        key_offset: TIndx,
        ignore_case: bool,
    ) -> Result<i32, CException> {
        let mut result = -1;

        // Add one to term_end to insure we don't consider "AA" and "AAB"
        // as equal.

        let offset_begin = key_offset;
        let term_end = key_offset + term_in.len() as TIndx + 1;
        let mut map_end = term_end + at_least as TIndx;

        if map_end > file_length {
            map_end = file_length;

            if term_end > map_end {
                result = (file_length - offset_begin) as i32;
            }
        }

        let file_data = lease.get_file_data_name(file_name)?;
        let file_data = s_section(file_data, offset_begin, file_data.len() as TIndx, file_name)?;

        let dc_result = Self::x_diff_char(term_in, &file_data[..file_data.len().min(term_in.len() + 1)], ignore_case);

        if dc_result != -1 {
            return Ok(dc_result);
        }

        Ok(result)
    }

    /// Find the first character to differ in two strings; -1 if the key at the begin of `file_data` is the term.
    fn x_diff_char(term_in: &string, file_data: &[u8], ignore_case: bool) -> i32 {
        let bytes = file_data.len();

        let mut i = 0;
        while i < bytes && i < term_in.len() {
            let mut ch1 = term_in[i];
            let mut ch2 = file_data[i];

            if ch1 != ch2 {
                ch1 = s_seq_db_isam_nullify_eols(ch1);
                ch2 = s_seq_db_isam_nullify_eols(ch2);

                if ignore_case {
                    ch1 = ch1.to_ascii_uppercase();
                    ch2 = ch2.to_ascii_uppercase();
                }

                if ch1 != ch2 {
                    break;
                }
            }
            i += 1;
        }

        let mut p = i;

        while p < bytes && file_data[p] == b' ' {
            p += 1;
        }

        if (p == bytes || ENDS_ISAM_KEY(file_data[p])) && i == term_in.len() { -1 } else { i as i32 }
    }

    /// Collects the entries of a page whose key is the term.
    fn x_extract_page_data(
        &self,
        term_in: &string,
        page_index: TIndx,
        page: &[u8],
        indices_out: &mut Vec<TIndx>,
        keys_out: &mut Vec<string>,
        data_out: &mut Vec<string>,
    ) {
        // Collect all 'good' data from the page.

        let ignore_case = true;

        let mut term_num = 0;

        let mut indexp = 0;
        let mut found_match = false;

        while indexp < page.len() {
            let diff = Self::x_diff_char(term_in, &page[indexp..], ignore_case);

            if diff == -1 {
                // Complete match
                found_match = true;

                Self::x_extract_data(&page[indexp..], keys_out, data_out);

                indices_out.push(page_index + term_num);
            } else {
                // If we found a match, but the current term doesn't
                // match, then we are past the set of matching entries.

                if found_match {
                    break;
                }
            }

            indexp = s_skip_term(page, indexp);

            term_num += 1;
        }
    }

    /// Collects all entries around a matching sample whose key is the term.
    fn x_extract_all_data(
        &self,
        term_in: &string,
        sample_index: TIndx,
        indices_out: &mut Vec<TIndx>,
        keys_out: &mut Vec<string>,
        data_out: &mut Vec<string>,
    ) -> Result<(), CException> {
        // The object at sample_index is known to match; we will iterate
        // over the surrounding values to see if they match as well.  No
        // assumptions about how many keys can match are made here.

        let ignore_case = true;

        let mut pre_amt = 1;
        let mut post_amt = 1;

        let (mut done_b, mut done_e) = (false, false);

        let mut page: &[u8] = &[];

        let mut beg_off = 0;
        let mut end_off;

        while !(done_b && done_e) {
            if sample_index < pre_amt {
                beg_off = 0;
                done_b = true;
            } else {
                beg_off = sample_index - pre_amt;
            }

            if (self.m_num_samples as TIndx - sample_index) < post_amt {
                end_off = self.m_num_samples as TIndx;
                done_e = true;
            } else {
                end_off = sample_index + post_amt;
            }

            page = self.x_load_page(beg_off, end_off)?;

            if !done_b {
                let diff_begin = Self::x_diff_char(term_in, page, ignore_case);

                if diff_begin != -1 {
                    done_b = true;
                } else {
                    pre_amt += 1;
                }
            }

            if !done_e {
                let mut last_term = 0;
                let mut p = page.len().saturating_sub(1);

                // Skip over any non-terminating junk at the end

                let mut in_last_term = false; // search_stage == eLastTerm

                while p > 0 {
                    let terminal = 0 == s_seq_db_isam_nullify_eols(page[p]);

                    if !in_last_term {
                        if !terminal {
                            in_last_term = true;
                        }
                    } else if terminal {
                        last_term = p + 1;
                        break;
                    }

                    p -= 1;
                }

                let diff_end = Self::x_diff_char(term_in, &page[last_term..], ignore_case);

                if diff_end != -1 {
                    done_e = true;
                } else {
                    post_amt += 1;
                }
            }
        }

        self.x_extract_page_data(term_in, self.m_page_size as TIndx * beg_off, page, indices_out, keys_out, data_out);
        Ok(())
    }

    /// Extract the data from the key-value pair at the begin of `map`.
    fn x_extract_data(map: &[u8], keys_out: &mut Vec<string>, data_out: &mut Vec<string>) {
        let mut data_ptr = None;

        for (p, c) in map.iter().enumerate() {
            match s_seq_db_isam_nullify_eols(*c) {
                0 => {
                    if let Some(data_ptr) = data_ptr {
                        keys_out.push(map[..data_ptr].to_vec());
                        data_out.push(map[data_ptr + 1..p].to_vec());
                    } else {
                        keys_out.push(map[..p].to_vec());
                        data_out.push(string::new());
                    }
                    return;
                }

                c => {
                    if c == ISAM_DATA_CHAR {
                        data_ptr = Some(p);
                    }
                }
            }
        }
    }

    /// Get the offset of the specified sample.
    fn x_get_index_key_offset(&self, sample_offset: TIndx, sample_num: u32) -> Result<TIndx, CException> {
        let offset_begin = sample_offset + sample_num as TIndx * 4;

        Ok(seq_db_get_std_ord::<i32>(self.x_index_section(offset_begin, offset_begin + 4)?) as TIndx)
    }

    /// Read a string from the index file.
    fn x_get_index_string(&self, key_offset: TIndx, length: i32, str: &mut string, trim_to_null: bool) -> Result<(), CException> {
        let mut key = self.x_index_section(key_offset, key_offset + length as TIndx)?;

        if trim_to_null {
            if let Some(i) = key.iter().position(|c| *c == 0) {
                key = &key[..i];
            }
        }

        *str = key.to_vec();
        Ok(())
    }

    /// Given an index, this computes the diff from the input term.  It
    /// also returns the offset for that sample's key in KeyOffset.
    fn x_diff_sample(&self, term_in: &string, sample_num: u32, key_offset: &mut TIndx) -> Result<i32, CException> {
        // Meaning:
        // a. Compute SampleNum*4
        // b. Address this number into SamplePos (indexlease)
        // c. Swap this number to compute Key offset.
        // d. Add to beginning of file to get key data pointer.

        let ignore_case = true;

        let mut sample_offset = self.m_key_sample_offset;

        if self.m_page_size != MEMORY_ONLY_PAGE_SIZE {
            sample_offset += (self.m_num_samples as TIndx + 1) * 4;
        }

        *key_offset = self.x_get_index_key_offset(sample_offset, sample_num)?;

        let max_lines_2 = (self.m_max_line_size * 2) as u32;

        self.x_diff_char_lease(term_in, &self.m_index_lease, &self.m_index_fname, self.m_index_file_length, max_lines_2, *key_offset, ignore_case)
    }

    /// Map the pages of terms from one sample to another into memory.
    fn x_load_page(&self, sample_num1: TIndx, sample_num2: TIndx) -> Result<&[u8], CException> {
        // Load the appropriate page of terms into memory.

        debug_assert!(sample_num2 > sample_num1);

        let begin_offset = self.m_key_sample_offset + sample_num1 * 4;

        let key_offsets = self.x_index_section(begin_offset, self.m_key_sample_offset + (sample_num2 + 1) * 4)?;

        let key_off1: u32 = seq_db_get_std_ord(key_offsets);
        let key_off2: u32 = seq_db_get_std_ord(&key_offsets[key_offsets.len() - 4..]);

        self.m_data_lease.init(&self.m_data_fname)?;
        self.x_data_section(key_off1 as TIndx, key_off2 as TIndx)
    }

    /// Main search function of string search.
    fn x_string_search(
        &self,
        term_in: &string,
        terms_out: &mut Vec<string>,
        values_out: &mut Vec<string>,
        indices_out: &mut Vec<TIndx>,
    ) -> Result<EErrorCode, CException> {
        // These are always false; They may relate to the prior find_one /
        // expand_to_many method of getting multiple OIDs.

        let short_match = false;
        let follow_match = false;

        let preexisting_data_count = values_out.len();

        if !self.m_initialized {
            return Ok(eInitFailed);
        }

        if self.x_out_of_bounds_string(term_in) {
            return Ok(eNotFound);
        }

        // We will set this option to avoid more complications
        let ignore_case = true;

        // search the sample file first

        let mut start: TIndx = 0;
        let mut stop = self.m_num_samples as TIndx - 1;

        let length = term_in.len() as i32;

        let mut sample_offset = self.m_key_sample_offset;

        if self.m_page_size != MEMORY_ONLY_PAGE_SIZE {
            sample_offset += (self.m_num_samples as TIndx + 1) * 4;
        }

        #[allow(unused_variables)] // as in the original
        let mut found_short = -1;

        let mut short_term = string::new();
        let mut sample_num = -1i32;

        while stop >= start {
            sample_num = (((stop + start) as u32) >> 1) as i32;

            let mut key_offset = 0;

            let diff = self.x_diff_sample(term_in, sample_num as u32, &mut key_offset)?;

            // If this is an exact match, return the master term number.

            let key_data = self.x_index_section(key_offset, self.x_index_end())?;
            let max_lines_2 = self.m_max_line_size * 2;

            if diff == -1 {
                self.x_extract_all_data(term_in, sample_num as TIndx, indices_out, terms_out, values_out)?;

                return Ok(eNoError);
            }

            // If the key is a superset of the sample term, backup until
            // just before the term.

            if short_match && diff >= length {
                if sample_num > 0 {
                    sample_num -= 1;
                }

                while sample_num > 0 {
                    let key_offset = self.x_get_index_key_offset(sample_offset, sample_num as u32)?;

                    let mut prefix = string::new();
                    self.x_get_index_string(key_offset, length, &mut prefix, false)?;

                    if ignore_case {
                        if NStr::compare_nocase(&prefix, term_in) != 0 {
                            break;
                        }
                    } else if prefix != *term_in {
                        break;
                    }

                    sample_num -= 1;
                }

                found_short = sample_num + 1;

                let key_offset = self.x_get_index_key_offset(sample_offset, sample_num as u32 + 1)?;

                self.x_get_index_string(key_offset, max_lines_2, &mut short_term, true)?;

                break;
            } else {
                // If preceding is desired, note the key.

                if follow_match {
                    found_short = sample_num;

                    self.x_get_index_string(key_offset, max_lines_2, &mut short_term, true)?;
                }
            }

            // Otherwise, search for the next sample.

            let term_char = term_in.get(diff as usize).copied().unwrap_or(0);
            let key_char = key_data.get(diff as usize).copied().unwrap_or(0);
            if if ignore_case {
                term_char.to_ascii_lowercase() < key_char.to_ascii_lowercase()
            } else {
                (term_char as i8) < key_char as i8
            } {
                sample_num -= 1;
                stop = sample_num as TIndx;
            } else {
                start = sample_num as TIndx + 1;
            }
        }

        // If the term is out of range altogether, report not finding it.

        if sample_num < 0 || sample_num >= self.m_num_samples {
            return Ok(eNotFound);
        }

        // Load the appropriate page of terms into memory.

        let page = self.x_load_page(sample_num as TIndx, sample_num as TIndx + 1)?;

        // Search the page for the term.

        self.x_extract_page_data(term_in, self.m_page_size as TIndx * sample_num as TIndx, page, indices_out, terms_out, values_out);

        // For now the short and follow logic is not implemented.

        let mut rv = eNoError;

        if preexisting_data_count == values_out.len() {
            rv = eNotFound;
        }

        Ok(rv)
    }

    /// Make filenames for ISAM file: index and data.
    fn x_make_filenames(dbname: &string, prot_nucl: u8, file_ext_char: u8) -> Result<(string, string), CException> {
        if dbname.is_empty() || !prot_nucl.is_ascii_alphabetic() || !file_ext_char.is_ascii_alphabetic() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Error: argument not valid");
        }

        let base = STR!(dbname, ".", [prot_nucl, file_ext_char]);
        Ok((STR!(base, "i"), STR!(base, "d")))
    }

    /// Check if a given ISAM index exists.
    pub fn index_exists(dbname: &string, prot_nucl: u8, file_ext_char: u8) -> Result<bool, CException> {
        let (iname, dname) = Self::x_make_filenames(dbname, prot_nucl, file_ext_char)?;

        Ok(CFile::new(&iname).exists() && CFile::new(&dname).exists())
    }

    /// Return any memory held by this object to the atlas.
    pub fn un_lease(&self) {
        self.m_index_lease.clear();
        self.m_data_lease.clear();
    }

    /// Lookup a numeric identifier (Gi, Ti or Pig).
    fn x_ident_to_oid(&self, ident: i64, oid: &mut TOid) -> Result<bool, CException> {
        let err = self.x_numeric_search(ident, Some(oid), None)?;

        if err == eNoError {
            return Ok(true);
        }

        *oid = -1;

        Ok(false)
    }

    /// String translation: finds the OIDs of an accession or other id text.
    ///
    /// With `version_check`, a version is stripped if the id isn't found otherwise; it is set to
    /// whether that found something. `adjusted` means the string is already in the index's form.
    pub fn string_to_oids(&self, acc: &string, oids: &mut Vec<TOid>, adjusted: bool, version_check: &mut bool) -> Result<(), CException> {
        let strip_version = *version_check;
        *version_check = false;

        debug_assert!(self.m_ident_type == eStringId);

        if !self.m_initialized {
            return Ok(());
        }

        let mut found = false;

        let accession = STR!("gb|", acc, "|");
        let locus_str = STR!("gb||", acc);

        let mut err = eNoError;

        let mut keys_out = Vec::new();
        let mut data_out = Vec::new();
        let mut indices_out = Vec::new();

        if !adjusted {
            err = self.x_string_search(&accession, &mut keys_out, &mut data_out, &mut indices_out)?;
            if err < 0 {
                return Ok(());
            }

            if err == eNoError {
                found = true;
            }

            if !found {
                err = self.x_string_search(&locus_str, &mut keys_out, &mut data_out, &mut indices_out)?;
                if err < 0 {
                    return Ok(());
                }
            }

            if err != eNotFound {
                found = true;
            }
        }

        if !found {
            err = self.x_string_search(acc, &mut keys_out, &mut data_out, &mut indices_out)?;
            if err < 0 {
                return Ok(());
            }
        }

        if err != eNotFound {
            found = true;
        }

        if !found && strip_version {
            let pos = find(acc, b'.', 0);

            let mut is_version = false;

            if pos != NPOS {
                let ver_len = (acc.len() - pos) as i32 - 1;

                is_version = ver_len <= 3 && ver_len >= 1;

                for vp in pos + 1..acc.len() {
                    if !acc[vp].is_ascii_digit() {
                        is_version = false;
                        break;
                    }
                }
            }

            if is_version {
                let nover = acc[..pos].to_vec();

                err = self.x_string_search(&nover, &mut keys_out, &mut data_out, &mut indices_out)?;

                if !data_out.is_empty() {
                    *version_check = true;
                }

                if err < 0 {
                    return Ok(());
                }
            }
        }

        if err != eNotFound {
            found = true;
        }

        if !found {
            // Use CSeq_id to parse the id string and build a replacement,
            // FASTA type string.  This allows some IDs, such as PDBs with
            // chains, such as '1qcfA' to be parsed.

            let mut id = string::new();

            match CSeq_id::from_string(acc, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal) {
                Ok(seqid) => id = seqid.as_fasta_string(),
                Err(e) if e.is_a("CSeqIdException") => {}
                Err(e) => return Err(e),
            }

            if !id.is_empty() {
                err = self.x_string_search(&id, &mut keys_out, &mut data_out, &mut indices_out)?;
                if err < 0 {
                    return Ok(());
                }
            }
        }

        if err != eNotFound {
            found = true;
        }

        if found {
            oids.extend(data_out.iter().map(s_atoi));
        }
        Ok(())
    }

    /// Translate a GI list: finds the OID of each key by walking through both sorted lists.
    fn x_translate_gi_list<T: TIsamKey>(&self, vol_start: i32, gis: &CSeqDBGiList) -> Result<(), CException> {
        let gilist_size = T::size(gis);
        if gilist_size == 0 {
            return Ok(());
        }

        gis.insure_order(ESortOrder::eGi)?;

        if !self.m_initialized {
            // Most ordinary errors (missing GIs for example) are
            // ignored for "multi" mode searches.  But if a GI list is
            // specified, and cannot be interpreted, it is an error.

            NCBI_THROW!(CSeqDBException, eArgErr, "Error: Unable to use ISAM index in batch mode.");
        }

        let mut sample_keys: Vec<T> = Vec::with_capacity(self.m_num_samples as usize);
        let mut page_offs = Vec::with_capacity(self.m_num_samples as usize + 1);
        let mut keys: Vec<T> = Vec::with_capacity(self.m_page_size as usize);
        let mut vals = Vec::with_capacity(self.m_page_size as usize);

        T::x_load_index(self, &mut sample_keys, &mut page_offs)?;

        let mut gilist_index = 0;
        let mut sample_index = 0;

        while gilist_index < gilist_size && sample_index < self.m_num_samples {
            s_advance_gi_list::<T>(gis, &mut gilist_index, gilist_size, &sample_keys[sample_index as usize]);
            if gilist_index >= gilist_size {
                break;
            }
            s_advance_key_list::<T>(&sample_keys, &mut sample_index, self.m_num_samples, T::key(gis, gilist_index));

            // Now we should be ready to search a data block.
            keys.clear();
            vals.clear();

            let mut num_keys = self.m_page_size;
            if sample_index + 1 == self.m_num_samples {
                num_keys = self.m_num_terms - sample_index * self.m_page_size;
            }

            T::x_load_data(self, &mut keys, &mut vals, num_keys, page_offs[sample_index as usize])?;

            let mut index = 0;
            while gilist_index < gilist_size && index < num_keys {
                s_advance_key_list::<T>(&keys, &mut index, num_keys, T::key(gis, gilist_index));
                s_set_translation::<T>(gis, &mut gilist_index, gilist_size, &keys[index as usize], vals[index as usize] + vol_start);
                index += 1;
                if index >= num_keys {
                    break;
                }

                s_advance_gi_list::<T>(gis, &mut gilist_index, gilist_size, &keys[index as usize]);
                s_set_translation::<T>(gis, &mut gilist_index, gilist_size, &keys[index as usize], vals[index as usize] + vol_start);
            }
            // We could be finished here because we exhausted the GI list
            // We must be done with that one by now..
            sample_index += 1;
        }
        Ok(())
    }

    /// Translate identifiers of a list to OIDs.
    pub fn ids_to_oids(&self, vol_start: i32, _vol_end: i32, ids: &CSeqDBGiList) -> Result<(), CException> {
        // The vol_start parameter is needed because translations in the
        // GI list should refer to global OIDs, not per-volume OIDs.

        match self.m_ident_type {
            eGiId => self.x_translate_gi_list::<TIntId>(vol_start, ids),
            // The `TTi` of this class is signed, so this is the general form of the list's member
            // templates, which works on the GIs and leaves the TIs without OIDs.
            eTiId => self.x_translate_gi_list::<TTi>(vol_start, ids),
            eStringId => self.x_translate_gi_list::<string>(vol_start, ids),
            ePigId => self.x_translate_gi_list::<TPig>(vol_start, ids),
            _ => NCBI_THROW!(CSeqDBException, eArgErr, "Error: Wrong type of idlist specified."),
        }
    }

    /// Compute list of included OIDs based on a negative ID list.
    pub fn ids_to_oids_negative(&self, vol_start: i32, vol_end: i32, ids: &CSeqDBNegativeList) -> Result<(), CException> {
        // The vol_start parameter is needed because translations in the
        // GI list should refer to global OIDs, not per-volume OIDs.

        debug_assert!(self.m_ident_type == eGiId || self.m_ident_type == eTiId || self.m_ident_type == eStringId);

        ids.insure_order();

        if self.m_ident_type == eGiId && ids.get_num_gis() != 0 {
            self.x_search_negative_multi(vol_start, vol_end, ids, false)?;
        }

        if self.m_ident_type == eTiId && ids.get_num_tis() != 0 {
            self.x_search_negative_multi(vol_start, vol_end, ids, true)?;
        }

        if self.m_ident_type == eStringId && ids.get_num_sis() != 0 {
            self.x_search_negative_multi_seq(vol_start, vol_end, ids)?;
        }
        Ok(())
    }

    /// Map a page of a numeric data file.
    fn x_map_data_page(&self, sample_index: i32, start: &mut i32, num_elements: &mut i32) -> Result<&[u8], CException> {
        *num_elements = self.x_get_page_num_elements(sample_index, start);
        let offset_begin = *start as TIndx * self.m_term_size as TIndx;
        self.m_data_lease.init(&self.m_data_fname)?;
        self.x_data_section(offset_begin, offset_begin + *num_elements as TIndx * self.m_term_size as TIndx)
    }

    /// Get a particular data element from a data page: key and OID.
    fn x_get_data_element(&self, dpage: &[u8], index: i32) -> (i64, i32) {
        let p = &dpage[index as usize * self.m_term_size as usize..];
        (self.x_get_numeric_key(p) as i64, self.x_get_numeric_data(p))
    }

    /// Find the least and greatest keys in this ISAM file.
    ///
    /// The original does this even if the files turned out to be unusable, and then reads
    /// whatever is there; the bounds are not used in that case.
    fn x_find_index_bounds(&mut self) -> Result<(), CException> {
        if !self.m_initialized || self.m_num_samples <= 0 {
            return Ok(());
        }

        let start = 0;
        let stop = self.m_num_samples - 1;

        if self.m_type == eNumeric {
            //
            // Get first key from data file

            let (mut num_elements, mut first) = (0, 0);

            let data_page = self.x_map_data_page(start, &mut first, &mut num_elements)?;

            debug_assert!(num_elements != 0);

            let (data_gi, _) = self.x_get_data_element(data_page, 0);

            self.m_first_key.set_numeric(data_gi);

            //
            // Get last key from data file

            let data_page = self.x_map_data_page(stop, &mut first, &mut num_elements)?;

            debug_assert!(num_elements != 0);

            let (data_gi, _) = self.x_get_data_element(data_page, num_elements - 1);

            self.m_last_key.set_numeric(data_gi);
        } else {
            //
            // Load the first page

            let page = self.x_load_page(start as TIndx, start as TIndx + 1)?;

            // Get first term

            let mut keys_out = Vec::new();
            let mut data_out = Vec::new(); // not used

            Self::x_extract_data(page, &mut keys_out, &mut data_out);

            self.m_first_key.set_string(keys_out.first().cloned().unwrap_or_default().to_ascii_lowercase());

            //
            // Load the last page

            let page = self.x_load_page(stop as TIndx, stop as TIndx + 1)?;

            // Advance to last item

            let mut lastp = 0;
            let mut indexp = 0;

            while indexp < page.len() {
                // Remember our new "last term" value.

                lastp = indexp;

                indexp = s_skip_term(page, indexp);
            }

            // Get the last key

            keys_out.clear();
            data_out.clear();

            Self::x_extract_data(&page[lastp..], &mut keys_out, &mut data_out);

            self.m_last_key.set_string(keys_out.first().cloned().unwrap_or_default().to_ascii_lowercase());
        }
        Ok(())
    }

    /// Check whether a numeric key is within this volume's bounds.
    fn x_out_of_bounds(&self, key: i64) -> bool {
        if !(self.m_first_key.is_set() && self.m_last_key.is_set()) {
            return false;
        }

        debug_assert!(self.m_type == eNumeric);

        if self.m_first_key.outside_first_bound(key) {
            return true;
        }

        if self.m_last_key.outside_last_bound(key) {
            return true;
        }

        false
    }

    /// Check whether a string key is within this volume's bounds.
    fn x_out_of_bounds_string(&self, key: &string) -> bool {
        if !(self.m_first_key.is_set() && self.m_last_key.is_set()) {
            return false;
        }

        debug_assert!(self.m_type == eString);

        let key = key.to_ascii_lowercase();

        if self.m_first_key.outside_first_bound_string(&key) {
            return true;
        }

        if self.m_last_key.outside_last_bound_string(&key) {
            return true;
        }

        false
    }

    /// Get Numeric Bounds.
    pub fn get_id_bounds(&self, low_id: &mut i64, high_id: &mut i64, count: &mut i32) {
        if !self.m_initialized || !(self.m_first_key.is_set() && self.m_last_key.is_set()) {
            *count = 0;
            return;
        }

        *low_id = self.m_first_key.get_numeric();
        *high_id = self.m_last_key.get_numeric();
        *count = self.m_num_terms;
    }

    /// Get String Bounds.
    pub fn get_id_bounds_string(&self, low_id: &mut string, high_id: &mut string, count: &mut i32) {
        if !self.m_initialized || !(self.m_first_key.is_set() && self.m_last_key.is_set()) {
            *count = 0;
            return;
        }

        low_id.clone_from(self.m_first_key.get_string());
        high_id.clone_from(self.m_last_key.get_string());
        *count = self.m_num_terms;
    }

    /// Sequence hash lookup
    pub fn hash_to_oids(&self, hash: u32, oids: &mut Vec<TOid>) -> Result<(), CException> {
        debug_assert!(self.m_ident_type == eHashId);
        if !self.m_initialized {
            return Ok(());
        }

        let key = hash.to_string().into_bytes();

        let mut keys_out = Vec::new();
        let mut data_out = Vec::new();
        let mut indices_out = Vec::new();

        let err = self.x_string_search(&key, &mut keys_out, &mut data_out, &mut indices_out)?;
        if err < 0 {
            return Ok(());
        }

        if err != eNotFound {
            oids.extend(data_out.iter().map(s_atoi));
        }
        Ok(())
    }
}

/// Skip remainder of term, and any nulls after it.
fn s_skip_term(page: &[u8], mut indexp: usize) -> usize {
    while indexp < page.len() && s_seq_db_isam_nullify_eols(page[indexp]) != 0 {
        indexp += 1;
    }
    while indexp < page.len() && s_seq_db_isam_nullify_eols(page[indexp]) == 0 {
        indexp += 1;
    }
    indexp
}
