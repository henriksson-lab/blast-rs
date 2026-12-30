//! objtools/blast/seqdb_reader/impl/seqdbcol: extra columns of a database volume, such as masking data.
//!
//! `CSeqDB_ColumnReader`, which reads a column without a database, is not here; BLAST never uses it.
use super::super::seqdbblob::{CBlastDbBlob, EPadding, EStringFormat};
use super::super::seqdbcommon::CSeqDBException;
use super::seqdbatlas::{CSeqDBAtlas, CSeqDBAtlasHolder, CSeqDBFileMemMap, TIndx};
use super::seqdbfile::CSeqDBRawFile;
use super::seqdbgeneral::CSeqDB_Path;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::{NCBI_THROW, SEQDB_FILE_ASSERT, STR};
use std::collections::BTreeMap;

/// Strings in column files are preceded by their length.
const kStringFmt: EStringFormat = EStringFormat::eSizeVar;

#[derive(Clone, Copy, PartialEq)]
enum ESelectFile {
    /// Use index file.
    e_Index,
    /// Use data file.
    e_Data,
}
use ESelectFile::*;

/// Database column: an index file with the metadata and offsets, and a data file.
pub struct CSeqDBColumn {
    m_index_file: CSeqDBRawFile,
    m_data_file: CSeqDBRawFile,
    m_index_lease: CSeqDBFileMemMap,
    m_data_lease: CSeqDBFileMemMap,
    m_num_oids: i32,
    m_data_length: i64,
    m_meta_data_start: i32,
    m_offset_array_start: i32,
    m_title: string,
    m_date: string,
    m_meta_data: BTreeMap<string, string>,
    // Last, so that the files are closed first.
    _atlas_holder: CSeqDBAtlasHolder,
}

impl CSeqDBColumn {
    pub fn new(basename: &string, index_extn: &[u8], data_extn: &[u8]) -> Result<Self, CException> {
        let holder = CSeqDBAtlasHolder::new(true)?;
        let atlas = holder.get();
        let mut c = CSeqDBColumn {
            m_index_file: CSeqDBRawFile::new(atlas),
            m_data_file: CSeqDBRawFile::new(atlas),
            m_index_lease: CSeqDBFileMemMap::new(atlas),
            m_data_lease: CSeqDBFileMemMap::new(atlas),
            m_num_oids: 0,
            m_data_length: 0,
            m_meta_data_start: 0,
            m_offset_array_start: 0,
            m_title: string::new(),
            m_date: string::new(),
            m_meta_data: BTreeMap::new(),
            _atlas_holder: holder,
        };

        let fn1 = CSeqDB_Path::new(&STR!(basename, ".", index_extn));
        let fn2 = CSeqDB_Path::new(&STR!(basename, ".", data_extn));

        let found1 = c.m_index_file.open(&fn1);
        let found2 = c.m_data_file.open(&fn2);

        if !(found1 && found2) {
            NCBI_THROW!(CSeqDBException, eFileErr, "Could not open database column files.");
        }

        c.x_read_fields()?;
        c.x_read_meta_data()?;
        Ok(c)
    }

    /// Determine if the column exists.
    pub fn column_exists(basename: &string, extn: &[u8], atlas: &CSeqDBAtlas) -> bool {
        atlas.does_file_exist(&STR!(basename, ".", extn))
    }

    pub fn get_title(&self) -> &string {
        debug_assert!(!self.m_title.is_empty());
        &self.m_title
    }

    pub fn get_num_oids(&self) -> i32 {
        self.m_num_oids
    }

    /// Get data from a file, without copying it.
    fn x_get_file_range(&self, begin: TIndx, end: TIndx, select_file: ESelectFile, blob: &mut CBlastDbBlob) -> Result<(), CException> {
        let index = select_file == e_Index;

        let file = if index { &self.m_index_file } else { &self.m_data_file };
        let lease = if index { &self.m_index_lease } else { &self.m_data_lease };

        let ptr = file.get_file_data_ptr(lease, begin, end)?;

        unsafe { blob.refer_to(std::ptr::slice_from_raw_parts(ptr, (end - begin) as usize)) };
        Ok(())
    }

    /// Read fields from the index file's header.
    fn x_read_fields(&mut self) -> Result<(), CException> {
        const kFixedFieldBytes: TIndx = 32;

        // First, get the 32 bytes of fields that are fixed length.
        let mut header = CBlastDbBlob::new(0);
        self.x_get_file_range(0, kFixedFieldBytes, e_Index, &mut header)?;

        let fmt_version = header.read_int4()?;

        if fmt_version != 1 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Column file uses unknown format_version.");
        }

        let column_type = header.read_int4()?;

        if column_type != 1 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Column file uses unknown data type.");
        }

        let offset_size = header.read_int4()?;

        if offset_size != 4 {
            NCBI_THROW!(CSeqDBException, eFileErr, "Column file uses unsupported offset size.");
        }

        self.m_num_oids = header.read_int4()?;
        self.m_data_length = header.read_int8()?;
        self.m_meta_data_start = header.read_int4()?;
        self.m_offset_array_start = header.read_int4()?;

        let (m_NumOIDs, m_DataLength, m_MetaDataStart, m_OffsetArrayStart) =
            (self.m_num_oids, self.m_data_length, self.m_meta_data_start, self.m_offset_array_start);
        SEQDB_FILE_ASSERT!(m_NumOIDs != 0 || m_DataLength == 0);
        SEQDB_FILE_ASSERT!(m_MetaDataStart >= 0);
        SEQDB_FILE_ASSERT!(m_OffsetArrayStart >= m_MetaDataStart);
        SEQDB_FILE_ASSERT!(self.m_index_file.get_file_length() >= m_OffsetArrayStart as TIndx);

        // Now we know how long those fields actually are, so expand the range to include the
        // string data; the read offset stays where it is.
        self.x_get_file_range(0, m_MetaDataStart as TIndx, e_Index, &mut header)?;

        self.m_title = header.read_string(kStringFmt)?;
        self.m_date = header.read_string(kStringFmt)?;

        SEQDB_FILE_ASSERT!(!self.m_title.is_empty());
        SEQDB_FILE_ASSERT!(!self.m_date.is_empty());

        // Verify that the string data ended where the metadata starts.
        if header.get_read_offset() != m_MetaDataStart {
            NCBI_THROW!(CSeqDBException, eFileErr, "CSeqDBColumn: File format error.");
        }
        Ok(())
    }

    /// Read the metadata from the index file.
    fn x_read_meta_data(&mut self) -> Result<(), CException> {
        let begin = self.m_meta_data_start;
        let end = self.m_offset_array_start;

        debug_assert!(begin > 0 && end > begin);

        let mut metadata = CBlastDbBlob::new(0);
        self.x_get_file_range(begin as TIndx, end as TIndx, e_Index, &mut metadata)?;

        let count8 = metadata.read_var_int()?;

        if count8 >> 31 != 0 {
            NCBI_THROW!(CSeqDBException, eFileErr, "CSeqDBColumn: File format error.");
        }

        let count = count8 as i32;

        for _ in 0..count {
            let key = metadata.read_string(kStringFmt)?;
            let value = metadata.read_string(kStringFmt)?;

            if self.m_meta_data.contains_key(&key) {
                NCBI_THROW!(CSeqDBException, eFileErr, "CSeqDBColumn: Error; duplicate metadata key.");
            }

            self.m_meta_data.insert(key, value);
        }

        metadata.skip_pad_bytes(8, EPadding::eString)?;

        // Verify that the metadata ended at the correct offset.
        let header_bytes = self.m_offset_array_start - self.m_meta_data_start;

        if metadata.get_read_offset() != header_bytes {
            NCBI_THROW!(CSeqDBException, eFileErr, "CSeqDBColumn: File format error.");
        }
        Ok(())
    }

    /// Fetch the data blob for the given oid; the blob stays empty if it has none.
    pub fn get_blob(&self, oid: i32, blob: &mut CBlastDbBlob) -> Result<(), CException> {
        debug_assert!(0 == blob.size());

        // Using mmap (or equivalent): the blob refers to the file.
        let item_size = 4;
        let istart = self.m_offset_array_start as TIndx + (item_size * oid) as TIndx;
        let iend = istart + 2 * item_size as TIndx;

        let mut offsets = CBlastDbBlob::new(0);
        self.x_get_file_range(istart, iend, e_Index, &mut offsets)?;

        let dstart = offsets.read_int4()?;
        let dend = offsets.read_int4()?;

        SEQDB_FILE_ASSERT!(dend >= dstart);

        if dend > dstart {
            self.x_get_file_range(dstart as TIndx, dend as TIndx, e_Data, blob)?;
        }
        Ok(())
    }

    pub fn get_meta_data(&self) -> &BTreeMap<string, string> {
        &self.m_meta_data
    }
}

/// Column of a whole database: its index in each volume, and the volumes' metadata combined.
pub struct CSeqDB_ColumnEntry {
    m_vol_indices: Vec<i32>,
    m_have_map: bool,
    m_map: BTreeMap<string, string>,
}

impl CSeqDB_ColumnEntry {
    pub fn new(indices: &[i32]) -> Self {
        CSeqDB_ColumnEntry { m_vol_indices: indices.to_vec(), m_have_map: false, m_map: BTreeMap::new() }
    }

    /// The column's index in the volume, or -1 if the volume does not have it.
    pub fn get_volume_index(&self, volnum: i32) -> i32 {
        self.m_vol_indices[volnum as usize]
    }

    pub fn have_map(&self) -> bool {
        self.m_have_map
    }

    pub fn set_have_map(&mut self) {
        debug_assert!(!self.m_have_map);
        self.m_have_map = true;
    }

    pub fn get_map(&self) -> &BTreeMap<string, string> {
        debug_assert!(self.m_have_map);
        &self.m_map
    }

    /// Add a value unless the key is there already.
    pub fn set_map_value(&mut self, k: &string, v: &string) {
        self.m_map.entry(k.clone()).or_insert_with(|| v.clone());
    }
}
