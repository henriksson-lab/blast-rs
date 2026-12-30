//! objtools/blast/seqdb_reader/impl/seqdbtax: names of taxonomy ids, from the files taxdb.bti and taxdb.btd.
use crate::STR;
use super::super::seqdbcommon::*;
use super::seqdbgeneral::{CSeqDB_Substring, seq_db_get_std_ord};
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CFile, CMemoryFile};
use crate::objects::TTaxId;
use std::ptr::null;
use std::sync::Mutex;

/// Entry of the index file, in network byte order.
#[repr(C)]
struct CSeqDBTaxId {
    m_taxid: u32,
    m_offset: u32,
}

impl CSeqDBTaxId {
    unsafe fn get_tax_id(&self) -> TTaxId {
        seq_db_get_std_ord(&self.m_taxid) as TTaxId
    }
    /// Offset of the entry in the data file.
    unsafe fn get_offset(&self) -> i32 {
        seq_db_get_std_ord(&self.m_offset) as i32
    }
}

/// The two files, opened once.
struct CTaxDBFileInfo {
    m_all_taxid_count: i32,
    m_index_file_map: Option<CMemoryFile>,
    m_data_file_map: Option<CMemoryFile>,
    m_index_ptr: *const CSeqDBTaxId,
    m_data_ptr: *const u8,
    m_data_file_size: usize,
    m_missing_db: bool,
}
unsafe impl Send for CTaxDBFileInfo {}
unsafe impl Sync for CTaxDBFileInfo {}

impl CTaxDBFileInfo {
    unsafe fn new() -> Result<Self, CException> {
        let mut t = CTaxDBFileInfo {
            m_all_taxid_count: 0,
            m_index_file_map: None,
            m_data_file_map: None,
            m_index_ptr: null(),
            m_data_ptr: null(),
            m_data_file_size: 0,
            m_missing_db: false,
        };
        // It is reasonable for this database to not exist.
        let index_fn = seq_db_resolve_db_path(&b"taxdb.bti".to_vec())?;
        let mut data_fn = index_fn.clone();
        if let Some(c) = data_fn.last_mut() {
            *c = b'd';
        }

        if !(!index_fn.is_empty() && !data_fn.is_empty() && CFile::new(&index_fn).exists() && CFile::new(&data_fn).exists()) {
            t.m_missing_db = true;
            return Ok(t);
        }

        // Size for header data plus one taxid object.
        let data_start = 4 + // magic
            4 + // taxid count
            16; // 4 reserved fields

        let idx_file_len = CFile::new(&index_fn).get_length() as u32;

        if (idx_file_len as usize) < data_start + size_of::<CSeqDBTaxId>() {
            t.m_missing_db = true;
            return Ok(t);
        }

        let index_file_map = CMemoryFile::new(&index_fn)?;

        // Last check-up of the database validity
        let mut magic_num_ptr = index_file_map.get_ptr() as *const u32;

        const TAX_DB_MAGIC_NUMBER: u32 = 0x8739;

        let magic = seq_db_get_std_ord(magic_num_ptr);
        magic_num_ptr = magic_num_ptr.add(1);
        if TAX_DB_MAGIC_NUMBER != magic {
            t.m_missing_db = true;
            err_post(eDiag_Error, b"Error: Tax database file has wrong magic number.");
            return Ok(t);
        }

        t.m_all_taxid_count = seq_db_get_std_ord(magic_num_ptr) as i32;
        magic_num_ptr = magic_num_ptr.add(1);

        // Skip the four reserved fields
        magic_num_ptr = magic_num_ptr.add(4);

        let taxid_array_size = ((idx_file_len as usize - data_start) / size_of::<CSeqDBTaxId>()) as i32;

        if taxid_array_size != t.m_all_taxid_count {
            t.m_missing_db = true;
            err_post(
                eDiag_Error,
                &STR!(
                    "SeqDB: Taxid metadata indicates (", t.m_all_taxid_count.to_string(),
                    ") entries but file has room for (", taxid_array_size.to_string(), ")."
                ),
            );

            if taxid_array_size < t.m_all_taxid_count {
                t.m_all_taxid_count = taxid_array_size;
            }
            return Ok(t);
        }

        let data_file_map = CMemoryFile::new(&data_fn)?;
        t.m_data_ptr = data_file_map.get_ptr();
        t.m_data_file_size = data_file_map.get_size()?;
        t.m_index_ptr = magic_num_ptr as *const CSeqDBTaxId;
        t.m_index_file_map = Some(index_file_map);
        t.m_data_file_map = Some(data_file_map);
        Ok(t)
    }
}

pub struct CSeqDBTaxInfo;

impl CSeqDBTaxInfo {
    /// Get the taxonomy names for a given tax id; false if it has none.
    pub fn get_tax_names(tax_id: TTaxId, info: &mut SSeqDBTaxInfo) -> Result<bool, CException> {
        // A static local variable whose constructor is tried again if it throws.
        static T: Mutex<Option<&'static CTaxDBFileInfo>> = Mutex::new(None);
        let t = {
            let mut guard = T.lock().unwrap_or_else(|e| e.into_inner());
            match *guard {
                Some(t) => t,
                None => {
                    let t: &'static CTaxDBFileInfo = Box::leak(Box::new(unsafe { CTaxDBFileInfo::new()? }));
                    *guard = Some(t);
                    t
                }
            }
        };
        if t.m_missing_db {
            return Ok(false);
        }
        unsafe { Ok(Self::x_get_tax_names(t, tax_id, info)) }
    }

    unsafe fn x_get_tax_names(t: &CTaxDBFileInfo, tax_id: TTaxId, info: &mut SSeqDBTaxInfo) -> bool {
        let mut low_index: i32 = 0;
        let mut high_index: i32 = t.m_all_taxid_count - 1;

        let index = |i: i32| &*t.m_index_ptr.offset(i as isize);
        let low_taxid = index(low_index).get_tax_id();
        let high_taxid = index(high_index).get_tax_id();

        if tax_id < low_taxid || tax_id > high_taxid {
            return false;
        }

        let mut new_index = (low_index + high_index) / 2;
        let mut old_index = new_index;

        loop {
            let curr_taxid = index(new_index).get_tax_id();

            if tax_id < curr_taxid {
                high_index = new_index;
            } else if tax_id > curr_taxid {
                low_index = new_index;
            } else {
                // Got it!
                break;
            }

            new_index = (low_index + high_index) / 2;
            if new_index == old_index {
                if tax_id > curr_taxid {
                    new_index += 1;
                }
                break;
            }
            old_index = new_index;
        }

        if tax_id == index(new_index).get_tax_id() {
            info.taxid = tax_id;

            let begin_data = index(new_index).get_offset() as u32;
            let end_data: u32;

            if new_index == high_index {
                // Last index is a special case...
                end_data = t.m_data_file_size as u32;

                if end_data < begin_data {
                    // Should not happen.
                    err_post(eDiag_Error, b"Error: Offset error at end of taxdb file.");
                    return false;
                }
            } else {
                end_data = index(new_index + 1).get_offset() as u32;
            }

            let start_ptr = t.m_data_ptr.add(begin_data as usize);

            let mut buffer = CSeqDB_Substring::from_range(start_ptr, start_ptr.wrapping_add(end_data.wrapping_sub(begin_data) as usize));
            let (mut sci, mut com, mut blast) = (CSeqDB_Substring::new(), CSeqDB_Substring::new(), CSeqDB_Substring::new());

            let rc1 = seq_db_split_string(&mut buffer, &mut sci, b'\t');
            let rc2 = seq_db_split_string(&mut buffer, &mut com, b'\t');
            let rc3 = seq_db_split_string(&mut buffer, &mut blast, b'\t');
            let king = buffer;

            if rc1 && rc2 && rc3 && king.size() != 0 {
                sci.get_string(&mut info.scientific_name);
                com.get_string(&mut info.common_name);
                blast.get_string(&mut info.blast_name);
                king.get_string(&mut info.s_kingdom);

                return true;
            }
        }

        false
    }
}
