//! objtools/blast/seqdb_writer/writedb_gimask: masks that belong to GIs, in files next to the database.
use super::writedb_files::{CWriteDB_File, WRITEDB_FILE};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbitime::{CTime, kDefaultFormatTime};
use crate::corelib::string;
use crate::objects::{TGi, TSeqPos};
use crate::objtools::blast::seqdb_reader::seqdbblob::*;

pub type TPairVector = Vec<(TSeqPos, TSeqPos)>;
/// Volume and position of a mask
type TOffset = (i32, i32);
type TGiOffset = Vec<(TGi, TOffset)>;

/// `WriteInt4` or `WriteInt4_LE`
fn s_write_int4(blob: &mut CBlastDbBlob, x: i32, le: bool) {
    if le {
        blob.write_int4_le(x);
    } else {
        blob.write_int4(x);
    }
}

fn s_write_gi_offset(gis: &mut CBlastDbBlob, offsets: &mut CBlastDbBlob, (gi, offset): &(TGi, TOffset), le: bool) {
    s_write_int4(gis, *gi as i32, le);
    s_write_int4(offsets, offset.0, le);
    s_write_int4(offsets, offset.1, le);
}

/// The file with the masks
pub struct CWriteDB_GiMaskData {
    m_File: CWriteDB_File,
    m_DataLength: u64,
    m_UseLE: bool,
    m_Index: i32,
}
WRITEDB_FILE!(CWriteDB_GiMaskData);

impl CWriteDB_GiMaskData {
    pub fn new(maskname: &string, extn: &[u8], index: i32, max_file_size: u64, le: bool) -> Self {
        CWriteDB_GiMaskData { m_File: CWriteDB_File::new(maskname, extn, index, max_file_size, false), m_DataLength: 0, m_UseLE: le, m_Index: index }
    }

    pub fn write_mask(&mut self, mask: &TPairVector) {
        if mask.is_empty() {
            return;
        }
        if !self.m_Created {
            self.create();
        }
        let mut data = CBlastDbBlob::new(0);
        s_write_int4(&mut data, mask.len() as i32, self.m_UseLE);
        for range in mask {
            s_write_int4(&mut data, range.0 as i32, self.m_UseLE);
            s_write_int4(&mut data, range.1 as i32, self.m_UseLE);
        }
        self.write(data.str());
        self.m_DataLength += (1 + 2 * mask.len() as u64) * 4;
    }

    pub fn get_index(&self) -> i32 {
        self.m_Index
    }

    pub fn get_offset(&self) -> TOffset {
        (self.m_Index, self.m_DataLength as i32)
    }

    pub fn can_fit(&self, num_masks: i32) -> bool {
        self.m_DataLength + (((num_masks * 2 + 1) * 4) as u64) < self.m_MaxFileSize
    }

    pub fn close(&mut self) {
        self.x_close_file();
    }
}

const kGISize: i32 = 4;
const kOffsetSize: i32 = 8;
const kPageSize: i32 = 512;

/// The file with the GIs and where their masks are
pub struct CWriteDB_GiMaskOffset {
    m_File: CWriteDB_File,
    m_UseLE: bool,
}
WRITEDB_FILE!(CWriteDB_GiMaskOffset);

impl CWriteDB_GiMaskOffset {
    pub fn new(maskname: &string, extn: &[u8], max_file_size: u64, le: bool) -> Self {
        CWriteDB_GiMaskOffset { m_File: CWriteDB_File::new(maskname, extn, -1, max_file_size, false), m_UseLE: le }
    }

    pub fn add_gis(&mut self, gi_offset: &TGiOffset) {
        let mut gis = CBlastDbBlob::new(kPageSize * kGISize);
        let mut offsets = CBlastDbBlob::new(kPageSize * kOffsetSize);

        if !self.m_Created {
            self.create();
        }

        let mut i = 0;
        for iter in gi_offset {
            s_write_gi_offset(&mut gis, &mut offsets, iter, self.m_UseLE);
            i += 1;
            if i == kPageSize {
                self.write(gis.str());
                self.write(offsets.str());
                gis.clear();
                offsets.clear();
                i = 0;
            }
        }
        if i != 0 {
            self.write(gis.str());
            self.write(offsets.str());
        }
    }

    pub fn close(&mut self) {
        self.x_close_file();
    }
}

/// The file with the first GI of each page
pub struct CWriteDB_GiMaskIndex {
    m_Offset: CWriteDB_GiMaskOffset,
    m_Date: string,
    m_Desc: string,
    m_NumGIs: i32,
    m_NumIndex: i32,
}

impl std::ops::Deref for CWriteDB_GiMaskIndex {
    type Target = CWriteDB_GiMaskOffset;
    fn deref(&self) -> &CWriteDB_GiMaskOffset {
        &self.m_Offset
    }
}
impl std::ops::DerefMut for CWriteDB_GiMaskIndex {
    fn deref_mut(&mut self) -> &mut CWriteDB_GiMaskOffset {
        &mut self.m_Offset
    }
}

impl CWriteDB_GiMaskIndex {
    pub fn new(maskname: &string, extn: &[u8], desc: &string, max_file_size: u64, le: bool) -> Result<Self, CException> {
        Ok(CWriteDB_GiMaskIndex { m_Offset: CWriteDB_GiMaskOffset::new(maskname, extn, max_file_size, le), m_Date: CTime::current().as_string(kDefaultFormatTime)?, m_Desc: desc.clone(), m_NumGIs: 0, m_NumIndex: 0 })
    }

    /// `AddGIs(gi_offset, num_vols)`
    pub fn add_gis_index(&mut self, gi_offset: &TGiOffset, num_vols: i32) {
        self.m_NumGIs = gi_offset.len() as i32;
        self.m_NumIndex = self.m_NumGIs / kPageSize + 2;

        let mut gis = CBlastDbBlob::new(self.m_NumIndex * kGISize);
        let mut offsets = CBlastDbBlob::new(self.m_NumIndex * kOffsetSize);

        if !self.m_Created {
            self.create();
        }

        let mut i = 0;
        self.m_NumIndex = 0;
        for iter in gi_offset {
            // The first of each page, and the last one
            if i % kPageSize != 0 && i < self.m_NumGIs - 1 {
                i += 1;
                continue;
            }
            i += 1;
            s_write_gi_offset(&mut gis, &mut offsets, iter, self.m_UseLE);
            self.m_NumIndex += 1;
        }

        self.x_build_header_fields(num_vols);
        self.write(gis.str());
        self.write(offsets.str());
    }

    fn x_build_header_fields(&mut self, num_vols: i32) {
        const kFormatVersion: i32 = 1; // SeqDB has one of these too.
        const kStringFmt: EStringFormat = EStringFormat::eSizeVar;

        let mut header = CBlastDbBlob::new(0);
        header.write_int4(kFormatVersion);
        header.write_int4(num_vols);
        header.write_int4(kGISize);
        header.write_int4(kOffsetSize);
        header.write_int4(kPageSize);

        header.write_int4(self.m_NumIndex);
        header.write_int4(self.m_NumGIs);
        header.write_int4(0); // Index start will be inserted here
        header.write_string(&self.m_Desc, kStringFmt);
        header.write_string(&self.m_Date, kStringFmt);
        header.write_pad_bytes(8, EPadding::eString);

        let size = header.get_write_offset();
        header.write_int4_at(size, 28);

        self.write(header.str());
    }
}

/// Manages the files of the masks of one algorithm, in both byte orders.
pub struct CWriteDB_GiMask {
    m_MaskName: string,
    m_MaxFileSize: u64,
    m_DFile: CWriteDB_GiMaskData,
    m_DFile_LE: CWriteDB_GiMaskData,
    m_OFile: CWriteDB_GiMaskOffset,
    m_OFile_LE: CWriteDB_GiMaskOffset,
    m_IFile: CWriteDB_GiMaskIndex,
    m_IFile_LE: CWriteDB_GiMaskIndex,
    m_GiOffset: TGiOffset,
}

impl CWriteDB_GiMask {
    pub fn new(maskname: &string, desc: &string, max_file_size: u64) -> Result<Self, CException> {
        Ok(CWriteDB_GiMask {
            m_MaskName: maskname.clone(),
            m_MaxFileSize: max_file_size,
            m_DFile: CWriteDB_GiMaskData::new(maskname, b"gmd", 0, max_file_size, false),
            m_DFile_LE: CWriteDB_GiMaskData::new(maskname, b"gnd", 0, max_file_size, true),
            m_OFile: CWriteDB_GiMaskOffset::new(maskname, b"gmo", max_file_size, false),
            m_OFile_LE: CWriteDB_GiMaskOffset::new(maskname, b"gno", max_file_size, true),
            m_IFile: CWriteDB_GiMaskIndex::new(maskname, b"gmi", desc, max_file_size, false)?,
            m_IFile_LE: CWriteDB_GiMaskIndex::new(maskname, b"gni", desc, max_file_size, true)?,
            m_GiOffset: TGiOffset::new(),
        })
    }

    /// List the files, if there are any.
    pub fn list_files(&self, files: &mut Vec<string>) {
        if self.m_GiOffset.is_empty() {
            return;
        }
        files.push(self.m_IFile.get_filename().clone());
        files.push(self.m_IFile_LE.get_filename().clone());
        files.push(self.m_OFile.get_filename().clone());
        files.push(self.m_OFile_LE.get_filename().clone());
        files.push(self.m_DFile.get_filename().clone());
        files.push(self.m_DFile_LE.get_filename().clone());
    }

    /// Returns the name; empty if there turned out to be no masks.
    pub fn get_name(&self) -> &string {
        &self.m_MaskName
    }

    /// Add a mask that belongs to several GIs.
    pub fn add_gi_mask(&mut self, gis: &[TGi], mask: &TPairVector) {
        if !self.m_DFile.can_fit(mask.len() as i32) {
            let index = self.m_DFile.get_index() + 1;
            self.m_DFile.close();
            self.m_DFile_LE.close();
            self.m_DFile = CWriteDB_GiMaskData::new(&self.m_MaskName, b"gmd", index, self.m_MaxFileSize, false);
            self.m_DFile_LE = CWriteDB_GiMaskData::new(&self.m_MaskName, b"gnd", index, self.m_MaxFileSize, true);
        }

        let offset = self.m_DFile.get_offset();
        self.m_DFile.write_mask(mask);
        self.m_DFile_LE.write_mask(mask);

        for gi in gis {
            self.m_GiOffset.push((*gi, offset));
        }
    }

    /// Flush to disk and close.
    pub fn close(&mut self) {
        if self.m_GiOffset.is_empty() {
            self.m_MaskName = string::new();
            return;
        }

        self.m_DFile.close();
        self.m_DFile_LE.close();

        let num_vols = self.m_DFile.get_index() + 1;
        if num_vols == 1 {
            self.m_DFile.rename_single();
            self.m_DFile_LE.rename_single();
        }

        self.m_GiOffset.sort_unstable();

        self.m_IFile.add_gis_index(&self.m_GiOffset, num_vols);
        self.m_IFile.close();
        self.m_IFile_LE.add_gis_index(&self.m_GiOffset, num_vols);
        self.m_IFile_LE.close();

        self.m_OFile.add_gis(&self.m_GiOffset);
        self.m_OFile.close();
        self.m_OFile_LE.add_gis(&self.m_GiOffset);
        self.m_OFile_LE.close();
    }
}
