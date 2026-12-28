//! objtools/blast/seqdb_reader/seqidlist_reader: the binary Seq-id list files of database version 5.
//!
//! The original trusts the lengths in the file. Here one that points outside is an error.
use super::seqdbcommon::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbifile::CMemoryFile;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::{NCBI_THROW, STR};

struct CSeqidlistRead<'a> {
    /// What is left of the file.
    m_ptr: &'a [u8],
    m_info: SBlastSeqIdListInfo,
}

impl<'a> CSeqidlistRead<'a> {
    fn new(file: &'a CMemoryFile) -> Result<Self, CException> {
        if file.get_ptr().is_null() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Failed to map seqidlist file ");
        }
        let data = unsafe { std::slice::from_raw_parts(file.get_ptr(), file.get_size()?) };
        let mut r = CSeqidlistRead { m_ptr: data, m_info: SBlastSeqIdListInfo::default() };

        let null_byte = r.x_get_char()?;
        if null_byte == 0 {
            r.m_info.is_v4 = false;
            let file_size = file.get_file_size() as u64;
            r.m_info.file_size = r.x_get_uint8()?;
            if r.m_info.file_size != file_size {
                NCBI_THROW!(CSeqDBException, eArgErr, "Invalid seqidlist file");
            }
            r.m_info.num_ids = r.x_get_uint8()?;
            let title_length = r.x_get_uint4()?;
            r.m_info.title = r.x_get_string(title_length)?;
            let file_create_date_length = r.x_get_char()?;
            r.m_info.create_date = r.x_get_string(file_create_date_length as u32)?;
            r.m_info.db_vol_length = r.x_get_uint8()?;
            if r.m_info.db_vol_length != 0 {
                let file_db_create_date_length = r.x_get_char()?;
                r.m_info.db_create_date = r.x_get_string(file_db_create_date_length as u32)?;
                let file_vol_names_length = r.x_get_uint4()?;
                r.m_info.db_vol_names = r.x_get_string(file_vol_names_length)?;
            }
        }
        Ok(r)
    }

    fn x_take(&mut self, n: usize) -> Result<&'a [u8], CException> {
        if n > self.m_ptr.len() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid seqidlist file");
        }
        let (rv, rest) = self.m_ptr.split_at(n);
        self.m_ptr = rest;
        Ok(rv)
    }

    fn x_get_uint8(&mut self) -> Result<u64, CException> {
        Ok(u64::from_ne_bytes(self.x_take(8)?.try_into().unwrap()))
    }

    fn x_get_uint4(&mut self) -> Result<u32, CException> {
        Ok(u32::from_ne_bytes(self.x_take(4)?.try_into().unwrap()))
    }

    fn x_get_char(&mut self) -> Result<u8, CException> {
        Ok(self.x_take(1)?[0])
    }

    fn x_get_string(&mut self, len: u32) -> Result<string, CException> {
        Ok(self.x_take(len as usize)?.to_vec())
    }

    fn get_ids(&mut self, idlist: &mut Vec<SSiOid>) -> Result<i32, CException> {
        let byte_max = 0xFF;
        let mut i = 0;
        idlist.clear();
        while !self.m_ptr.is_empty() && i < self.m_info.num_ids {
            let id_len = self.x_get_char()?;
            let si = if id_len == byte_max {
                let long_id_len = self.x_get_uint4()?;
                self.x_get_string(long_id_len)?
            } else {
                self.x_get_string(id_len as u32)?
            };
            idlist.push(SSiOid { si, oid: -1 });
            i += 1;
        }
        if i != self.m_info.num_ids {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid total num of ids in seqidlist file");
        }

        Ok(i as i32)
    }
}

pub struct CBlastSeqidlistFile;

impl CBlastSeqidlistFile {
    /// Get seqidlist from dbv5 seqidlist file; returns the number of ids in the file, or 0 if the
    /// list is in v4 format (plain text).
    pub fn get_seqidlist(file: &CMemoryFile, idlist: &mut Vec<SSiOid>, list_info: &mut SBlastSeqIdListInfo) -> Result<i32, CException> {
        let mut list = CSeqidlistRead::new(file)?;
        *list_info = list.m_info.clone();
        list.get_ids(idlist)?;

        Ok(list_info.num_ids as i32)
    }

    /// Get seqidlist info only from dbv5 seqidlist file.
    pub fn get_seqidlist_info(filename: &string, list_info: &mut SBlastSeqIdListInfo) -> Result<i32, CException> {
        let file = unsafe { seq_db_resolve_db_path(filename)? };
        let r#in = CMemoryFile::new(&file)?;
        let list = CSeqidlistRead::new(&r#in)?;
        *list_info = list.m_info;
        Ok(list_info.num_ids as i32)
    }

    pub fn print_seqidlist_info(filename: &string, os: &mut string) -> Result<(), CException> {
        let mut list_info = SBlastSeqIdListInfo::default();
        if Self::get_seqidlist_info(filename, &mut list_info)? > 0 {
            os.extend(STR!("Num of Ids: ", list_info.num_ids.to_string(), "\n"));
            os.extend(STR!("Title: ", list_info.title, "\n"));
            os.extend(STR!("Create Date: ", list_info.create_date, "\n"));
            if list_info.db_vol_length > 0 {
                os.extend(STR!("DB Info: \n"));
                os.extend(STR!("\t", "Total Vol Length: ", list_info.db_vol_length.to_string(), "\n"));
                os.extend(STR!("\t", "DB Create Date: ", list_info.db_create_date, "\n"));
                os.extend(STR!("\t", "DB Vols: "));
                let mut vols = Vec::new();
                NStr::split(&list_info.db_vol_names, b" ", &mut vols, 0)?;
                for vol in &vols {
                    os.extend(STR!("\n\t\t", vol));
                }
            }
        } else {
            os.extend(STR!("Seqidlist file is not in blast db version 5 format"));
        }
        os.push(b'\n');
        Ok(())
    }
}
