//! objtools/blast/seqdb_reader/seqdbfile
//!
//! File access objects for the index (.pin/.nin), sequence (.psq/.nsq) and header (.phr/.nhr) files.
use std::sync::Arc;
use super::seqdbatlas::{CSeqDBAtlas, CSeqDBFileMemMap, TIndx};
use super::seqdbgeneral::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbcommon::CSeqDBException;
use crate::{NCBI_THROW, SEQDB_FILE_ASSERT};
use std::ops::Deref;

/// Types that `CSeqDBRawFile::ReadSwapped` reads.
pub trait ReadSwapped: Sized {
    fn read_swapped(file: &CSeqDBRawFile, lease: &CSeqDBFileMemMap, offset: TIndx, value: &mut Self) -> Result<TIndx, CException>;
}

/// Raw file.
pub struct CSeqDBRawFile {
    m_atlas: Arc<CSeqDBAtlas>,
    m_file_name: string,
    m_length: TIndx,
}

impl CSeqDBRawFile {
    pub fn new(atlas: &Arc<CSeqDBAtlas>) -> Self {
        CSeqDBRawFile { m_atlas: atlas.clone(), m_file_name: string::new(), m_length: 0 }
    }

    /// MMap or Open a file; false if it doesn't exist.
    pub fn open(&mut self, name: &CSeqDB_Path) -> bool {
        debug_assert!(name.valid());

        let success = self.m_atlas.get_file_size_l(name.get_path_s(), &mut self.m_length);

        if success {
            self.m_file_name = name.get_path_s().clone();
        }

        success
    }

    /// `GetFileDataPtr`: get a section of the file.
    pub fn get_file_data<'a>(&self, lease: &'a CSeqDBFileMemMap, start: TIndx, end: TIndx) -> Result<&'a [u8], CException> {
        debug_assert!(!self.m_file_name.is_empty());
        SEQDB_FILE_ASSERT!(start < end);
        SEQDB_FILE_ASSERT!(self.m_length >= end);

        s_section(lease.get_file_data_name(&self.m_file_name)?, start, end, &self.m_file_name)
    }

    pub fn get_file_length(&self) -> TIndx {
        self.m_length
    }

    /// Read part of the file into a buffer.
    pub fn read_bytes(&self, lease: &CSeqDBFileMemMap, buf: &mut [u8], start: TIndx, end: TIndx) -> Result<(), CException> {
        buf.copy_from_slice(s_section(lease.get_file_data_name(&self.m_file_name)?, start, end, &self.m_file_name)?);
        Ok(())
    }
}

/// Part of the contents of a file.
#[inline]
pub(super) fn s_section<'a>(data: &'a [u8], start: TIndx, end: TIndx, file: &string) -> Result<&'a [u8], CException> {
    match data.get(start as usize..end as usize) {
        Some(section) => Ok(section),
        None => Err(s_damaged(file)),
    }
}

impl ReadSwapped for u32 {
    fn read_swapped(file: &CSeqDBRawFile, lease: &CSeqDBFileMemMap, offset: TIndx, value: &mut u32) -> Result<TIndx, CException> {
        SEQDB_FILE_ASSERT!(offset + 4 <= file.m_length);
        *value = seq_db_get_std_ord(file.get_file_data(lease, offset, offset + 4)?);

        Ok(offset + size_of::<u32>() as TIndx)
    }
}

impl ReadSwapped for u64 {
    /// Unlike the other numbers, this one is little-endian in the file.
    fn read_swapped(file: &CSeqDBRawFile, lease: &CSeqDBFileMemMap, offset: TIndx, value: &mut u64) -> Result<TIndx, CException> {
        SEQDB_FILE_ASSERT!(offset + 8 <= file.m_length);
        *value = seq_db_get_broken(file.get_file_data(lease, offset, offset + 8)?);

        Ok(offset + size_of::<u64>() as TIndx)
    }
}

impl ReadSwapped for string {
    fn read_swapped(file: &CSeqDBRawFile, lease: &CSeqDBFileMemMap, mut offset: TIndx, value: &mut string) -> Result<TIndx, CException> {
        SEQDB_FILE_ASSERT!(offset + 4 <= file.m_length);
        let len: u32 = seq_db_get_std_ord(file.get_file_data(lease, offset, offset + 4)?);

        offset += size_of::<u32>() as TIndx;

        // The original reads past the mapping (or throws std::length_error) if the length is damaged.
        SEQDB_FILE_ASSERT!(offset + len as TIndx <= file.m_length);
        value.clear();
        value.extend_from_slice(s_section(lease.get_file_data(), offset, offset + len as TIndx, &file.m_file_name)?);

        Ok(offset + len as TIndx)
    }
}

/// Database component file.
pub struct CSeqDBExtFile {
    #[allow(dead_code)]
    pub(super) m_atlas: Arc<CSeqDBAtlas>,
    /// The name of this file.
    pub(super) m_file_name: string,
    /// Either 'p' for protein or 'n' for nucleotide.
    pub(super) m_prot_nucl: u8,
    pub(super) m_lease: CSeqDBFileMemMap,
    pub(super) m_file: CSeqDBRawFile,
}

impl CSeqDBExtFile {
    pub fn new(atlas: &Arc<CSeqDBAtlas>, dbfilename: string, prot_nucl: u8) -> Result<Self, CException> {
        let mut f = CSeqDBExtFile {
            m_atlas: atlas.clone(),
            m_file_name: dbfilename,
            m_prot_nucl: 0,
            m_lease: CSeqDBFileMemMap::new(atlas),
            m_file: CSeqDBRawFile::new(atlas),
        };
        if prot_nucl != b'p' && prot_nucl != b'n' {
            NCBI_THROW!(CSeqDBException, eArgErr, "Error: Invalid sequence type requested.");
        }

        f.x_set_file_type(prot_nucl)?;

        if !f.m_file.open(&CSeqDB_Path::new(&f.m_file_name)) {
            let msg = [b"Error: File (", &f.m_file_name[..], b") not found."].concat();

            NCBI_THROW!(CSeqDBException, eFileErr, msg);
        }

        f.m_lease.init(&f.m_file_name)?;
        Ok(f)
    }

    /// Release memory held in the atlas layer by this object.
    pub fn un_lease(&mut self) {
        self.m_lease.clear();
    }

    pub(super) fn x_read_bytes(&self, buf: &mut [u8], start: TIndx, end: TIndx) -> Result<(), CException> {
        self.m_file.read_bytes(&self.m_lease, buf, start, end)
    }

    pub(super) fn x_read_swapped<T: ReadSwapped>(&self, lease: &CSeqDBFileMemMap, offset: TIndx, value: &mut T) -> Result<TIndx, CException> {
        T::read_swapped(&self.m_file, lease, offset, value)
    }

    pub(super) fn x_get_seq_type(&self) -> u8 {
        self.m_prot_nucl
    }

    /// Sets the sequence type, and puts it into the file name's extension.
    pub(super) fn x_set_file_type(&mut self, prot_nucl: u8) -> Result<(), CException> {
        self.m_prot_nucl = prot_nucl;

        if self.m_prot_nucl != b'p' && self.m_prot_nucl != b'n' {
            NCBI_THROW!(CSeqDBException, eArgErr, "Invalid argument: seq type must be 'p' or 'n'.");
        }

        debug_assert!(self.m_file_name.len() >= 5);

        let n = self.m_file_name.len();
        self.m_file_name[n - 3] = self.m_prot_nucl;
        Ok(())
    }
}

/// For offsets that can't be right. The original has no such checks, and reads outside the files then.
#[cold]
pub(super) fn s_damaged(file: &string) -> CException {
    CException::new(file!(), line!(), "CSeqDBException", CSeqDBException::eFileErr, [b"Error: the database is damaged, offsets are wrong for ", &file[..]].concat())
}

/// Index files (extension nin or pin) contain information on where to
/// find information in other files.  The OID is the (implied) key.
pub struct CSeqDBIdxFile {
    base: CSeqDBExtFile,
    // Swapped data from .[pn]in file
    m_title: string,
    m_date: string,
    m_num_oids: u32,
    m_vol_len: u64,
    m_max_len: u32,
    m_min_len: u32,
    // Offsets of the header, sequence and ambiguity tables
    m_off_hdr: TIndx,
    m_end_hdr: TIndx,
    m_off_seq: TIndx,
    m_end_seq: TIndx,
    m_off_amb: TIndx,
    m_end_amb: TIndx,
    m_lmdb_file: string,
    m_volume: u32,
}

impl CSeqDBIdxFile {
    pub fn new(atlas: &Arc<CSeqDBAtlas>, dbname: &string, prot_nucl: u8) -> Result<Self, CException> {
        let mut f = CSeqDBIdxFile {
            base: CSeqDBExtFile::new(atlas, [&dbname[..], b".-in"].concat(), prot_nucl)?,
            m_title: string::new(),
            m_date: string::new(),
            m_num_oids: 0,
            m_vol_len: 0,
            m_max_len: 0,
            m_min_len: 0,
            m_off_hdr: 0,
            m_end_hdr: 0,
            m_off_seq: 0,
            m_end_seq: 0,
            m_off_amb: 0,
            m_end_amb: 0,
            m_lmdb_file: string::new(),
            m_volume: 0,
        };

        // Input validation
        if dbname.is_empty() {
            NCBI_THROW!(CSeqDBException, eArgErr, "Error: dbname should not be an empty string.");
        }

        if prot_nucl != b'p' && prot_nucl != b'n' {
            NCBI_THROW!(CSeqDBException, eArgErr, "Error: Invalid sequence type requested.");
        }

        let mut offset: TIndx = 0;

        let mut f_format_version = 0u32;
        let mut f_db_seqtype = 0u32;

        let b = &f.base;
        let lease = &b.m_lease;
        offset = b.x_read_swapped(lease, offset, &mut f_format_version)?;

        let dbv5 = 5 == f_format_version;
        if !dbv5 && f_format_version != 4 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: Not a valid version 4 or 5 database.");
        }

        offset = b.x_read_swapped(lease, offset, &mut f_db_seqtype)?;
        if dbv5 {
            offset = b.x_read_swapped(lease, offset, &mut f.m_volume)?;
        }

        offset = b.x_read_swapped(lease, offset, &mut f.m_title)?;
        if dbv5 {
            offset = b.x_read_swapped(lease, offset, &mut f.m_lmdb_file)?;
        }

        offset = b.x_read_swapped(lease, offset, &mut f.m_date)?;
        offset = b.x_read_swapped(lease, offset, &mut f.m_num_oids)?;
        offset = b.x_read_swapped(lease, offset, &mut f.m_vol_len)?;
        offset = b.x_read_swapped(lease, offset, &mut f.m_max_len)?;

        // 32-bit arithmetic, as in the original
        let region_bytes = 4u32.wrapping_mul(f.m_num_oids.wrapping_add(1)) as TIndx;

        let off1 = offset;
        let off2 = off1 + region_bytes;
        let off3 = off2 + region_bytes;
        let offend = off3 + region_bytes;

        let db_seqtype = if f_db_seqtype == 1 { b'p' } else { b'n' };

        if db_seqtype != b.x_get_seq_type() {
            NCBI_THROW!(CSeqDBException, eFileErr, "Error: requested sequence type does not match DB.");
        }

        let file_end = if db_seqtype == b'n' { offend } else { off3 };
        if f.m_num_oids >= i32::MAX as u32 / 4 && region_bytes != 4 * (f.m_num_oids as TIndx + 1) || file_end > b.m_file.get_file_length() {
            return Err(s_damaged(&b.m_file_name));
        }

        f.m_off_hdr = off1;
        f.m_end_hdr = off2;
        f.m_off_seq = off2;
        f.m_end_seq = off3;

        if db_seqtype == b'n' {
            f.m_off_amb = off3;
            f.m_end_amb = offend;
        } else {
            f.m_off_amb = 0;
            f.m_end_amb = 0;
        }
        Ok(f)
    }

    #[inline]
    fn x_check(&self, oid: i32, ok: bool) -> Result<(), CException> {
        if ok && (oid as u32) < self.m_num_oids { Ok(()) } else { Err(s_damaged(&self.base.m_file_name)) }
    }

    /// Number `index` of one of the tables of offsets.
    #[inline]
    fn x_entry(&self, table: &[u8], index: i32) -> Result<TIndx, CException> {
        match table.get(index as usize * 4..) {
            Some(b) if b.len() >= 4 => Ok(seq_db_get_std_ord::<u32>(b) as TIndx),
            _ => Err(s_damaged(&self.base.m_file_name)),
        }
    }

    /// Get the location of a sequence's ambiguity data; false if there can be none.
    #[inline]
    pub fn get_amb_start_end(&self, oid: i32, start: &mut TIndx, end: &mut TIndx) -> Result<bool, CException> {
        if b'n' == self.base.x_get_seq_type() {
            self.x_check(oid, true)?;
            *start = self.x_entry(self.x_get_amb()?, oid)?;
            *end = self.x_entry(self.x_get_seq()?, oid + 1)?;

            return Ok(*start <= *end);
        }

        Ok(false)
    }

    /// Get the location of a sequence's header data.
    #[inline]
    pub fn get_hdr_start_end(&self, oid: i32, start: &mut TIndx, end: &mut TIndx) -> Result<(), CException> {
        self.x_check(oid, true)?;
        *start = self.x_entry(self.x_get_hdr()?, oid)?;
        *end = self.x_entry(self.x_get_hdr()?, oid + 1)?;
        self.x_check(oid, start <= end)
    }

    /// Get the location of a sequence's packed sequence data.
    #[inline]
    pub fn get_seq_start_end(&self, oid: i32, start: &mut TIndx, end: &mut TIndx) -> Result<(), CException> {
        self.x_check(oid, true)?;
        *start = self.x_entry(self.x_get_seq()?, oid)?;

        if b'p' == self.base.x_get_seq_type() {
            *end = self.x_entry(self.x_get_seq()?, oid + 1)?;
        } else {
            *end = self.x_entry(self.x_get_amb()?, oid)?;
        }
        // a sequence has at least the null after it, or the byte with the number of its last bases
        self.x_check(oid, start < end)
    }

    /// Get the start of a sequence's packed sequence data.
    #[inline]
    pub fn get_seq_start(&self, oid: i32, start: &mut TIndx) -> Result<(), CException> {
        *start = self.x_entry(self.x_get_seq()?, oid)?;
        Ok(())
    }

    pub fn get_seq_type(&self) -> u8 {
        self.base.x_get_seq_type()
    }

    pub fn get_title(&self) -> &string {
        &self.m_title
    }

    pub fn get_date(&self) -> &string {
        &self.m_date
    }

    pub fn get_num_oids(&self) -> i32 {
        self.m_num_oids as i32
    }

    pub fn get_volume_length(&self) -> u64 {
        self.m_vol_len
    }

    pub fn get_max_length(&self) -> i32 {
        self.m_max_len as i32
    }

    pub fn get_min_length(&self) -> i32 {
        self.m_min_len as i32
    }

    /// Keeps the file: the original overrides this with an empty method.
    pub fn un_lease(&self) {}

    pub fn get_lmdb_file_name(&self) -> &string {
        &self.m_lmdb_file
    }

    fn x_get_hdr(&self) -> Result<&[u8], CException> {
        s_section(self.base.m_lease.get_file_data_name(&self.base.m_file_name)?, self.m_off_hdr, self.m_end_hdr, &self.base.m_file_name)
    }

    fn x_get_seq(&self) -> Result<&[u8], CException> {
        s_section(self.base.m_lease.get_file_data_name(&self.base.m_file_name)?, self.m_off_seq, self.m_end_seq, &self.base.m_file_name)
    }

    fn x_get_amb(&self) -> Result<&[u8], CException> {
        debug_assert!(self.base.x_get_seq_type() == b'n');

        s_section(self.base.m_lease.get_file_data_name(&self.base.m_file_name)?, self.m_off_amb, self.m_end_amb, &self.base.m_file_name)
    }
}

/// Sequence data file (extension nsq or psq) and header file (nhr or phr): plain bytes.
macro_rules! DEFINE_SEQDB_DATA_FILE {
    ($(#[$doc:meta])* $name:ident, $extn:literal) => {
        $(#[$doc])*
        pub struct $name {
            base: CSeqDBExtFile,
        }

        impl $name {
            pub fn new(atlas: &Arc<CSeqDBAtlas>, dbname: &string, prot_nucl: u8) -> Result<Self, CException> {
                Ok($name { base: CSeqDBExtFile::new(atlas, [&dbname[..], $extn].concat(), prot_nucl)? })
            }

            /// Read bytes [start, end) into `buf`.
            pub fn read_bytes(&self, buf: &mut [u8], start: TIndx, end: TIndx) -> Result<(), CException> {
                self.base.x_read_bytes(buf, start, end)
            }

            /// `GetFileDataPtr`: get a section of the file contents.
            pub fn get_file_data(&self, start: TIndx, end: TIndx) -> Result<&[u8], CException> {
                s_section(self.base.m_lease.get_file_data(), start, end, &self.base.m_file_name)
            }
        }

        impl Deref for $name {
            type Target = CSeqDBExtFile;
            fn deref(&self) -> &CSeqDBExtFile {
                &self.base
            }
        }
    };
}

DEFINE_SEQDB_DATA_FILE!(
    /// Sequence data for all sequences of a volume.
    CSeqDBSeqFile,
    b".-sq"
);
DEFINE_SEQDB_DATA_FILE!(
    /// Header data (Blast-def-line-set, ASN.1 binary) for all sequences of a volume.
    CSeqDBHdrFile,
    b".-hr"
);
