//! objtools/blast/seqdb_reader/impl/seqdbtax: names of taxonomy ids, from the files taxdb.bti and taxdb.btd.
use crate::STR;
use super::super::seqdbcommon::*;
use super::seqdbgeneral::{CSeqDB_Substring, seq_db_get_std_ord};
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::{CFile, CMemoryFile};
use crate::objects::TTaxId;
use std::sync::Mutex;

/// Entry of the index file, in network byte order.
struct CSeqDBTaxId<'a>(&'a [u8]);

const kTaxIdSize: usize = 8;

impl CSeqDBTaxId<'_> {
    fn get_tax_id(&self) -> TTaxId {
        seq_db_get_std_ord::<u32>(self.0) as TTaxId
    }
    /// Offset of the entry in the data file.
    fn get_offset(&self) -> i32 {
        seq_db_get_std_ord(&self.0[4..])
    }
}

const kDataStart: usize = 4 + // magic
    4 + // taxid count
    16; // 4 reserved fields

/// The two files, opened once.
struct CTaxDBFileInfo {
    m_all_taxid_count: i32,
    m_index_file_map: Option<CMemoryFile>,
    m_data_file_map: Option<CMemoryFile>,
    m_missing_db: bool,
}

impl CTaxDBFileInfo {
    fn new() -> Result<Self, CException> {
        let mut t = CTaxDBFileInfo {
            m_all_taxid_count: 0,
            m_index_file_map: None,
            m_data_file_map: None,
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
        let data_start = kDataStart;

        let idx_file_len = CFile::new(&index_fn).get_length() as u32;

        if (idx_file_len as usize) < data_start + kTaxIdSize {
            t.m_missing_db = true;
            return Ok(t);
        }

        let index_file_map = CMemoryFile::new(&index_fn)?;

        // Last check-up of the database validity
        let header = index_file_map.get_data();
        // Not in the original: the file may have become shorter.
        if header.len() < idx_file_len as usize {
            t.m_missing_db = true;
            return Ok(t);
        }

        const TAX_DB_MAGIC_NUMBER: u32 = 0x8739;

        let magic: u32 = seq_db_get_std_ord(header);
        if TAX_DB_MAGIC_NUMBER != magic {
            t.m_missing_db = true;
            err_post(eDiag_Error, b"Error: Tax database file has wrong magic number.");
            return Ok(t);
        }

        t.m_all_taxid_count = seq_db_get_std_ord(&header[4..]);

        let taxid_array_size = ((idx_file_len as usize - data_start) / kTaxIdSize) as i32;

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
                    let t: &'static CTaxDBFileInfo = Box::leak(Box::new(CTaxDBFileInfo::new()?));
                    *guard = Some(t);
                    t
                }
            }
        };
        if t.m_missing_db {
            return Ok(false);
        }
        Ok(Self::x_get_tax_names(t, tax_id, info))
    }

    fn x_get_tax_names(t: &CTaxDBFileInfo, tax_id: TTaxId, info: &mut SSeqDBTaxInfo) -> bool {
        let mut low_index: i32 = 0;
        let mut high_index: i32 = t.m_all_taxid_count - 1;

        let (Some(index_file), Some(data_file)) = (&t.m_index_file_map, &t.m_data_file_map) else { return false };
        let (index_data, data) = (&index_file.get_data()[kDataStart..], data_file.get_data());
        let index = |i: i32| CSeqDBTaxId(&index_data[i as usize * kTaxIdSize..]);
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
                end_data = data.len() as u32;

                if end_data < begin_data {
                    // Should not happen.
                    err_post(eDiag_Error, b"Error: Offset error at end of taxdb file.");
                    return false;
                }
            } else {
                end_data = index(new_index + 1).get_offset() as u32;
            }

            let Some(names) = data.get(begin_data as usize..end_data as usize) else {
                err_post(eDiag_Error, b"Error: Offset error in taxdb file.");
                return false;
            };

            let mut buffer = CSeqDB_Substring::from_string(names);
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
