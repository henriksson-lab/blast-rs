//! objtools/blast/seqdb_writer/writedb_column: blobs of data for each sequence.
use super::writedb_files::{CWriteDB_File, WRITEDB_FILE};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbitime::{CTime, kDefaultFormatTime};
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbblob::*;
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::rc::Rc;

/// Column meta-data
pub type TColumnMeta = BTreeMap<string, string>;

/// `CWriteDB_ColumnData`: the file with the blobs
pub struct CWriteDB_ColumnData {
    m_File: CWriteDB_File,
    /// The length of the data in the file.
    m_DataLength: u64,
}
WRITEDB_FILE!(CWriteDB_ColumnData);

impl CWriteDB_ColumnData {
    pub fn new(dbname: &string, extn: &[u8], index: i32, max_file_size: u64) -> Self {
        CWriteDB_ColumnData { m_File: CWriteDB_File::new(dbname, extn, index, max_file_size, false), m_DataLength: 0 }
    }

    /// Write a new blob to the file. Returns the offset of the end of the data.
    pub fn write_blob(&mut self, blob: &CBlastDbBlob) -> i64 {
        // Empty blobs don't need to be written.
        if blob.size() == 0 {
            return self.m_DataLength as i64;
        }
        // Create the file if it does not exist.
        if !self.m_Created {
            self.create();
        }
        self.m_DataLength = self.write(blob.str()) as u64;
        self.m_DataLength as i64
    }

    pub fn get_data_length(&self) -> i64 {
        self.m_DataLength as i64
    }

    /// Returns true if no data has been written.
    pub fn empty(&self) -> bool {
        self.get_data_length() == 0
    }

    /// Tests whether a blob of the given size will fit.
    pub fn can_fit(&self, size: i32) -> bool {
        self.m_DataLength.wrapping_add(size as u64) < self.m_MaxFileSize
    }

    pub fn close(&mut self) {
        self.x_flush();
        self.x_close_file();
    }

    fn x_flush(&mut self) {
        if !self.m_Created && self.m_DataLength != 0 {
            self.create();
        }
    }
}

/// Format for the strings in the header
const kStringFmt: EStringFormat = EStringFormat::eSizeVar;
/// Size of the index entry of a blob
const kEntrySize: u64 = 4;

/// `CWriteDB_ColumnIndex`: the file with the offsets of the blobs and the meta-data
pub struct CWriteDB_ColumnIndex {
    m_File: CWriteDB_File,
    m_DataFile: Rc<RefCell<CWriteDB_ColumnData>>,
    m_Header: Option<CBlastDbBlob<'static>>,
    m_Offsets: CBlastDbBlob<'static>,
    m_MetaData: TColumnMeta,
    m_Date: string,
    m_Title: string,
    m_OIDs: i32,
    m_DataLength: u64,
}
WRITEDB_FILE!(CWriteDB_ColumnIndex);

impl CWriteDB_ColumnIndex {
    pub fn new(dbname: &string, extn: &[u8], index: i32, datafile: Rc<RefCell<CWriteDB_ColumnData>>, title: &string, meta: &TColumnMeta, max_file_size: u64) -> Result<Self, CException> {
        Ok(CWriteDB_ColumnIndex {
            m_File: CWriteDB_File::new(dbname, extn, index, max_file_size, false),
            m_DataFile: datafile,
            m_Header: None,
            m_Offsets: CBlastDbBlob::new(0),
            m_MetaData: meta.clone(),
            m_Date: CTime::current().as_string(kDefaultFormatTime)?,
            m_Title: title.clone(),
            m_OIDs: 0,
            m_DataLength: 0,
        })
    }

    /// Add the end offset of a blob.
    pub fn write_blob_index(&mut self, offset: i64) {
        debug_assert!(0 == (offset >> 32));
        if self.m_Header.is_none() {
            self.m_Header = Some(CBlastDbBlob::new(256));
            self.m_Offsets = CBlastDbBlob::new(4096);
            // The header is built here to find out its size, and again when the file is written.
            self.x_build_header_fields();
            self.x_build_header_strings();

            self.m_Offsets.write_int4(0);
            self.m_DataLength = (self.m_Header.as_ref().unwrap().size() + self.m_Offsets.size()) as u64;
        }
        self.m_Offsets.write_int4(offset as i32);
        self.m_OIDs += 1;
    }

    /// Fill in the header fields of fixed size.
    fn x_build_header_fields(&mut self) {
        const kFormatVersion: i32 = 1; // SeqDB has one of these too.
        const kColumnType: i32 = 1; // Blob storage type.
        const kOffsetSize: i32 = 4; // Offsets are 4 bytes.

        let data_length = self.m_DataFile.borrow().get_data_length();
        let header = self.m_Header.as_mut().unwrap();
        header.seek_write(0);
        header.write_int4(kFormatVersion);
        header.write_int4(kColumnType);
        header.write_int4(kOffsetSize);
        header.write_int4(self.m_OIDs);
        header.write_int8(data_length);
    }

    /// Fill in the strings and the offsets that depend on them.
    fn x_build_header_strings(&mut self) {
        let CWriteDB_ColumnIndex { m_Header, m_Title, m_Date, m_MetaData, .. } = self;
        let header = m_Header.as_mut().unwrap();

        // Offsets of meta data and of the offset array: first zeros
        let meta_data_p = header.get_write_offset();
        header.write_int4(0);
        let array_offset_p = header.get_write_offset();
        header.write_int4(0);

        header.write_string(m_Title, kStringFmt);
        header.write_string(m_Date, kStringFmt);

        // Write meta data
        let meta_off = header.get_write_offset();
        header.write_int4_at(meta_off, meta_data_p);
        Self::x_build_meta_data(header, m_MetaData);

        // Pad to eight byte boundary
        header.write_pad_bytes(8, EPadding::eString);

        let array_off = header.get_write_offset();
        header.write_int4_at(array_off, array_offset_p);
        debug_assert!((array_off & 0x7) == 0);
    }

    fn x_build_meta_data(header: &mut CBlastDbBlob, meta_data: &TColumnMeta) {
        debug_assert!(header.get_write_offset() != 0);
        header.write_var_int(meta_data.len() as i64);
        for (key, value) in meta_data {
            header.write_string(key, kStringFmt);
            header.write_string(value, kStringFmt);
        }
    }

    pub fn close(&mut self) {
        self.x_flush();
        self.x_close_file();
    }

    /// Write the file, if there is data.
    fn x_flush(&mut self) {
        if !self.m_DataFile.borrow().empty() {
            if !self.m_Created {
                self.create();
            }
            // Rebuild the header now that the number of OIDs and the data size are known.
            self.x_build_header_fields();
            self.x_build_header_strings();

            let header = self.m_Header.take().unwrap();
            self.m_File.write(header.str());
            self.m_File.write(self.m_Offsets.str());
            self.m_Offsets = CBlastDbBlob::new(0);
        }
    }

    /// Tests whether another entry will fit.
    pub fn can_fit(&self) -> bool {
        self.m_DataLength + kEntrySize < self.m_MaxFileSize
    }

    /// Add meta data to the column.
    pub fn add_meta_data(&mut self, key: &string, value: &string) {
        self.m_DataLength += key.len() as u64 + CBlastDbBlob::var_int_size(key.len() as i64) as u64 + value.len() as u64 + CBlastDbBlob::var_int_size(value.len() as i64) as u64;
        self.m_MetaData.insert(key.clone(), value.clone());
    }
}

/// Manages construction of a database column: an index file and one data file, or two for both byte orders.
pub struct CWriteDB_Column {
    m_IFile: CWriteDB_ColumnIndex,
    m_DFile: Rc<RefCell<CWriteDB_ColumnData>>,
    /// The data in the other byte order; the original also has `m_UseBothByteOrder`.
    m_DFile2: Option<CWriteDB_ColumnData>,
}

impl CWriteDB_Column {
    pub fn new(dbname: &string, extn1: &[u8], extn2: &[u8], index: i32, title: &string, meta: &TColumnMeta, max_file_size: u64) -> Result<Self, CException> {
        let m_DFile = Rc::new(RefCell::new(CWriteDB_ColumnData::new(dbname, extn2, index, max_file_size)));
        let m_IFile = CWriteDB_ColumnIndex::new(dbname, extn1, index, m_DFile.clone(), title, meta, max_file_size)?;
        Ok(CWriteDB_Column { m_IFile, m_DFile, m_DFile2: None })
    }

    /// Add support for the additional byte order.
    pub fn add_byte_order(&mut self, dbname: &string, extn: &[u8], index: i32, max_file_size: u64) {
        self.m_DFile2 = Some(CWriteDB_ColumnData::new(dbname, extn, index, max_file_size));
    }

    /// List all files, if there is data or `skip_empty` is false.
    pub fn list_files(&self, files: &mut Vec<string>, skip_empty: bool) {
        if !(skip_empty && self.m_DFile.borrow().empty()) {
            files.push(self.m_IFile.get_filename().clone());
            files.push(self.m_DFile.borrow().get_filename().clone());
            if let Some(dfile2) = &self.m_DFile2 {
                files.push(dfile2.get_filename().clone());
            }
        }
    }

    /// Add a new blob to the column.
    pub fn add_blob(&mut self, blob: &CBlastDbBlob) {
        let data_size = self.m_DFile.borrow_mut().write_blob(blob);
        self.m_IFile.write_blob_index(data_size);
    }

    /// Add a new blob to the column, in both byte orders.
    pub fn add_blob2(&mut self, blob: &CBlastDbBlob, blob2: &CBlastDbBlob) {
        self.add_blob(blob);
        if let Some(dfile2) = &mut self.m_DFile2 {
            dfile2.write_blob(blob2);
        }
    }

    /// Close the files, flushing remaining data to disk.
    pub fn close(&mut self) {
        self.m_IFile.close();
        self.m_DFile.borrow_mut().close();
        if let Some(dfile2) = &mut self.m_DFile2 {
            dfile2.close();
        }
    }

    /// Tests whether a blob of the given size will fit.
    pub fn can_fit(&self, size: i32) -> bool {
        self.m_IFile.can_fit() && self.m_DFile.borrow().can_fit(size)
    }

    /// Rename files to single-volume names.
    pub fn rename_single(&mut self) {
        self.m_IFile.rename_single();
        self.m_DFile.borrow_mut().rename_single();
        if let Some(dfile2) = &mut self.m_DFile2 {
            dfile2.rename_single();
        }
    }

    pub fn rename_file_index(&mut self, num_digits: u32) {
        self.m_IFile.rename_file_index(num_digits);
        self.m_DFile.borrow_mut().rename_file_index(num_digits);
        if let Some(dfile2) = &mut self.m_DFile2 {
            dfile2.rename_file_index(num_digits);
        }
    }

    /// Add meta data to the column.
    pub fn add_meta_data(&mut self, key: &string, value: &string) {
        self.m_IFile.add_meta_data(key, value);
    }
}

/// Build a column outside of a database.
pub struct CWriteDB_ColumnBuilder {
    m_Impl: CWriteDB_Column,
}

impl CWriteDB_ColumnBuilder {
    pub fn new(title: &string, basename: &string, file_id: u8) -> Result<Self, CException> {
        debug_assert!(file_id.is_ascii_alphanumeric());
        let index_extn = [b'x', file_id, b'a'];
        let data_extn = [b'x', file_id, b'b'];
        Ok(CWriteDB_ColumnBuilder { m_Impl: CWriteDB_Column::new(basename, &index_extn, &data_extn, 0, title, &TColumnMeta::new(), 0)? })
    }

    pub fn list_files(&self, files: &mut Vec<string>) {
        self.m_Impl.list_files(files, false);
    }

    pub fn add_blob(&mut self, blob: &CBlastDbBlob) {
        self.m_Impl.add_blob(blob);
    }

    pub fn add_meta_data(&mut self, key: &string, value: &string) {
        self.m_Impl.add_meta_data(key, value);
    }

    pub fn close(&mut self) {
        self.m_Impl.rename_single();
        self.m_Impl.close();
    }
}
