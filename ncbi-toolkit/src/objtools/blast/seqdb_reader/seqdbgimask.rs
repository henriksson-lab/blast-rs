//! objtools/blast/seqdb_reader/seqdbgimask: masking data stored by GI, for all volumes together.
use super::r#impl::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::r#impl::seqdbfile::CSeqDBRawFile;
use super::r#impl::seqdbgeneral::CSeqDB_Path;
use super::seqdb::TSequenceRanges;
use super::seqdbblob::{CBlastDbBlob, EStringFormat};
use super::seqdbcommon::{CSeqDBException, seq_db_resolve_db_path};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::TGi;
use crate::{NCBI_THROW, SEQDB_FILE_ASSERT, STR};
use std::ptr::null;

const kStringFmt: EStringFormat = EStringFormat::eSizeVar;

pub struct CSeqDBGiMask {
    m_atlas: &'static CSeqDBAtlas,
    /// The names (types) of all available masks.
    m_mask_names: Vec<string>,
    m_index_lease: CSeqDBFileMemMap,
    m_offset_lease: CSeqDBFileMemMap,
    /// Which mask is open, or -1.
    m_algo_id: i32,
    m_index_file: CSeqDBRawFile,
    m_offset_file: CSeqDBRawFile,
    m_num_vols: i32,
    m_data_file: Vec<CSeqDBRawFile>,
    m_data_lease: Vec<CSeqDBFileMemMap>,
    /// Bytes per GI.
    m_gi_size: i32,
    /// Bytes per offset, with the volume number.
    m_offset_size: i32,
    /// Number of GIs per page.
    m_page_size: i32,
    /// Number of entries in the index: every `m_page_size`th GI.
    m_num_index: i32,
    m_num_gi: i32,
    m_gi_index: *const u32,
    m_index_start: i32,
    m_desc: string,
    m_date: string,
}
// Used with the atlas locked.
unsafe impl Send for CSeqDBGiMask {}

/// Finds `key` in sorted `keys`. If it is not there, `idx` is where the search ended, or -1 if
/// it is outside of their range.
unsafe fn s_binary_search<T: PartialOrd + Copy>(keys: *const T, n: i32, key: T, idx: &mut i32) -> bool {
    let k = |i: i32| *keys.offset(i as isize);
    let (mut lower, mut upper) = (0, n - 1);

    if key > k(upper) || key < k(lower) {
        // out of range
        *idx = -1;
        return false;
    }

    if key == k(upper) {
        *idx = upper;
        return true;
    }

    if key == k(lower) {
        *idx = lower;
        return true;
    }

    *idx = (lower + upper) / 2;

    while *idx != lower {
        if key > k(*idx) {
            lower = *idx;
            *idx = (lower + upper) / 2;
        } else if key < k(*idx) {
            upper = *idx;
            *idx = (lower + upper) / 2;
        } else {
            // value found
            return true;
        }
    }
    // value not found
    false
}

impl CSeqDBGiMask {
    pub fn new(atlas: &'static CSeqDBAtlas, mask_name: &[string]) -> Self {
        CSeqDBGiMask {
            m_atlas: atlas,
            m_mask_names: mask_name.to_vec(),
            m_index_lease: CSeqDBFileMemMap::new(atlas),
            m_offset_lease: CSeqDBFileMemMap::new(atlas),
            m_algo_id: -1,
            m_index_file: CSeqDBRawFile::new(atlas),
            m_offset_file: CSeqDBRawFile::new(atlas),
            m_num_vols: 0,
            m_data_file: Vec::new(),
            m_data_lease: Vec::new(),
            m_gi_size: 0,
            m_offset_size: 0,
            m_page_size: 0,
            m_num_index: 0,
            m_num_gi: 0,
            m_gi_index: null(),
            m_index_start: 0,
            m_desc: string::new(),
            m_date: string::new(),
        }
    }

    /// Get the mask description, encoded as the caller of the writer gave it.
    pub fn get_desc(&mut self, algo_id: i32) -> Result<&string, CException> {
        self.x_open(algo_id)?;
        Ok(&self.m_desc)
    }

    /// Get the mask data for a GI, added to `ranges`.
    pub fn get_mask_data(&mut self, algo_id: i32, gi: TGi, ranges: &mut TSequenceRanges) -> Result<(), CException> {
        self.x_open(algo_id)?;

        unsafe {
            let mut page = 0;
            let vol: i32;
            let off: i32;

            if s_binary_search(self.m_gi_index, self.m_num_index, gi as u32, &mut page) {
                vol = *self.m_gi_index.offset((self.m_num_index + page * 2) as isize) as i32;
                off = *self.m_gi_index.offset((self.m_num_index + page * 2 + 1) as isize) as i32;
            } else {
                if page == -1 {
                    // no mask
                    return Ok(());
                }

                let mut pagesize = self.m_page_size;
                if page * self.m_page_size + pagesize > self.m_num_gi {
                    // The last page may be shorter.
                    pagesize = self.m_num_gi - page * self.m_page_size;
                }

                let begin = (page * self.m_page_size * (self.m_gi_size + self.m_offset_size)) as TIndx;
                let end = begin + (pagesize * (self.m_gi_size + self.m_offset_size)) as TIndx;
                let offset = self.m_offset_file.get_file_data_ptr(&self.m_offset_lease, begin, end)? as *const u32;

                if !s_binary_search(offset, pagesize, gi as u32, &mut page) {
                    return Ok(());
                }

                vol = *offset.offset((pagesize + page * 2) as isize) as i32;
                off = *offset.offset((pagesize + page * 2 + 1) as isize) as i32;
            }

            debug_assert!(vol >= 0);
            debug_assert!(vol < self.m_num_vols);

            // Get the size of the mask, then the mask itself.
            let (file, lease) = (&self.m_data_file[vol as usize], &self.m_data_lease[vol as usize]);
            let mut datap = file.get_file_data_ptr(lease, off as TIndx, off as TIndx + 4)? as *const i32;
            let n = datap.read_unaligned();
            datap = file.get_file_data_ptr(lease, off as TIndx + 4, (off + 8 * n + 4) as TIndx)? as *const i32;

            ranges.append_raw(datap as *const u32, n as usize);
        }
        Ok(())
    }

    pub fn get_available_mask_algorithms(&self, algo: &mut Vec<i32>) {
        algo.clear();
        algo.extend(0..self.m_mask_names.len() as i32);
    }

    pub fn get_algorithm_id(&self, algo_name: &string) -> Result<i32, CException> {
        if let Some(i) = self.m_mask_names.iter().position(|n| n == algo_name) {
            return Ok(i as i32);
        }
        let oss = STR!("Filtering algorithm ", algo_name, " does not exist.\n", self.get_available_algorithm_names());
        NCBI_THROW!(CSeqDBException, eArgErr, oss);
    }

    pub fn get_algorithm_name(&self, algo_id: i32) -> Result<&string, CException> {
        self.x_verify_algorithm_id(algo_id)?;
        Ok(&self.m_mask_names[algo_id as usize])
    }

    pub fn get_available_algorithm_names(&self) -> string {
        let mut retval: string = b"\nAvailable filtering algorithm(s):\n\n".to_vec();
        retval.extend(format!("{:<14}{:<40}\n", "Algorithm ID", "Algorithm name").bytes());
        for (id, name) in self.m_mask_names.iter().enumerate() {
            retval.extend(format!("    {id:<10}").bytes());
            retval.extend_from_slice(name);
            retval.extend(std::iter::repeat_n(b' ', 40usize.saturating_sub(name.len())));
            retval.push(b'\n');
        }
        retval
    }

    fn x_verify_algorithm_id(&self, algo_id: i32) -> Result<(), CException> {
        if algo_id < 0 || algo_id >= self.m_mask_names.len() as i32 {
            let oss = STR!("Filtering algorithm ID ", algo_id.to_string(), " does not exist.\n", self.get_available_algorithm_names());
            NCBI_THROW!(CSeqDBException, eArgErr, oss);
        }
        Ok(())
    }

    /// Open the files of a mask.
    fn x_open(&mut self, algo_id: i32) -> Result<(), CException> {
        // true if the file is already open
        if algo_id == self.m_algo_id {
            return Ok(());
        }

        self.x_verify_algorithm_id(algo_id)?;

        let r = unsafe { self.x_open_files(algo_id) };
        if r.is_err() {
            self.m_algo_id = -1;
        }
        r
    }

    unsafe fn x_open_files(&mut self, algo_id: i32) -> Result<(), CException> {
        // Files in the byte order of the machine.
        let little = cfg!(target_endian = "little");
        let ext_i = if little { ".gni" } else { ".gmi" };
        let ext_o = if little { ".gno" } else { ".gmo" };
        let ext_d = if little { ".gnd" } else { ".gmd" };
        let name = self.m_mask_names[algo_id as usize].clone();

        let fn_i = CSeqDB_Path::new(&seq_db_resolve_db_path(&STR!(name, ext_i))?);
        let fn_o = CSeqDB_Path::new(&seq_db_resolve_db_path(&STR!(name, ext_o))?);

        let found_i = self.m_index_file.open(&fn_i);
        let found_o = self.m_offset_file.open(&fn_o);

        if !(found_i && found_o) {
            NCBI_THROW!(CSeqDBException, eFileErr, "Could not open gi-mask index files.");
        }

        self.m_index_lease.init(fn_i.get_path_s())?;
        self.m_offset_lease.init(fn_o.get_path_s())?;

        self.m_algo_id = algo_id;
        self.x_read_fields()?;

        for vol in 0..self.m_num_vols {
            self.m_data_file.push(CSeqDBRawFile::new(self.m_atlas));
            self.m_data_lease.push(CSeqDBFileMemMap::new(self.m_atlas));
            let fnd = if self.m_num_vols == 1 { STR!(name, ext_d) } else { STR!(name, format!(".{}{}", vol / 10, vol % 10), ext_d) };
            let r#fn = CSeqDB_Path::new(&seq_db_resolve_db_path(&fnd)?);

            let found = self.m_data_file[vol as usize].open(&r#fn);
            self.m_data_lease[vol as usize].init(r#fn.get_path_s())?;

            if !found {
                if self.m_num_vols == 1 {
                    NCBI_THROW!(CSeqDBException, eFileErr, "Could not open gi-mask data file.");
                }
                NCBI_THROW!(CSeqDBException, eFileErr, "Could not open gi-mask data files.");
            }
        }
        Ok(())
    }

    fn s_get_file_range(begin: TIndx, end: TIndx, file: &CSeqDBRawFile, lease: &CSeqDBFileMemMap, blob: &mut CBlastDbBlob) -> Result<(), CException> {
        let ptr = file.get_file_data_ptr(lease, begin, end)?;
        unsafe { blob.refer_to(std::ptr::slice_from_raw_parts(ptr, (end - begin) as usize)) };
        Ok(())
    }

    /// Read fields from the index file's header.
    fn x_read_fields(&mut self) -> Result<(), CException> {
        const kFixedFieldBytes: TIndx = 32;

        // First, get the 32 bytes of fields that are fixed length.
        let mut header = CBlastDbBlob::new(0);
        Self::s_get_file_range(0, kFixedFieldBytes, &self.m_index_file, &self.m_index_lease, &mut header)?;

        let fmt_version = header.read_int4()?;

        if fmt_version != 1 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Gi-mask file uses unknown format_version.");
        }

        self.m_num_vols = header.read_int4()?;
        self.m_gi_size = header.read_int4()?;
        self.m_offset_size = header.read_int4()?;
        self.m_page_size = header.read_int4()?;

        self.m_num_index = header.read_int4()?;
        self.m_num_gi = header.read_int4()?;
        self.m_index_start = header.read_int4()?;

        let m_IndexStart = self.m_index_start as TIndx;
        SEQDB_FILE_ASSERT!(m_IndexStart >= 0);
        SEQDB_FILE_ASSERT!(self.m_index_file.get_file_length() >= m_IndexStart);

        // Now we know how long those fields actually are.
        Self::s_get_file_range(0, m_IndexStart, &self.m_index_file, &self.m_index_lease, &mut header)?;

        self.m_desc = header.read_string(kStringFmt)?;
        self.m_date = header.read_string(kStringFmt)?;

        SEQDB_FILE_ASSERT!(!self.m_desc.is_empty());
        SEQDB_FILE_ASSERT!(!self.m_date.is_empty());

        // Map the index.
        let begin = m_IndexStart;
        let end = begin + (self.m_num_index * (self.m_gi_size + self.m_offset_size)) as TIndx;

        self.m_gi_index = self.m_index_file.get_file_data_ptr(&self.m_index_lease, begin, end)? as *const u32;
        Ok(())
    }
}
