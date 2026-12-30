//! objtools/blast/seqdb_writer/writedb_files: the files of a database volume.
//!
//! The classes made from `CWriteDB_File` contain one. As `Close()` first calls the `x_Flush()` of the derived class,
//! each of them has its own `close()`. That a file can't be written isn't noticed, as in the original.
use super::writedb_convert::*;
use super::writedb_general::s_round_up;
use crate::STR;
use crate::corelib::ncbifile::CDirEntry;
use crate::corelib::ncbistre::CNcbiOfstream;
use crate::corelib::string;
use crate::objtools::blast::seqdb_reader::seqdbcommon::{EBlastDbVersion, eBDB_Version5};

/// Makes the members of the `CWriteDB_File` in a derived class its own.
macro_rules! WRITEDB_FILE {
    ($t:ty) => {
        impl std::ops::Deref for $t {
            type Target = $crate::objtools::blast::seqdb_writer::writedb_files::CWriteDB_File;
            fn deref(&self) -> &Self::Target {
                &self.m_File
            }
        }
        impl std::ops::DerefMut for $t {
            fn deref_mut(&mut self) -> &mut Self::Target {
                &mut self.m_File
            }
        }
    };
}
pub(super) use WRITEDB_FILE;

/// Manages a file of a database volume.
pub struct CWriteDB_File {
    /// True if the file has already been opened.
    pub(super) m_Created: bool,
    m_BaseName: string,
    m_Extension: string,
    m_Index: i32,
    /// Stream position.
    pub(super) m_Offset: u32,
    pub(super) m_MaxFileSize: u64,
    /// True if filenames should use the index.
    m_UseIndex: bool,
    m_Fname: string,
    pub(super) m_RealFile: CNcbiOfstream,
}

impl CWriteDB_File {
    pub fn new(basename: &string, extension: &[u8], index: i32, max_file_size: u64, always_create: bool) -> Self {
        let mut r = CWriteDB_File {
            m_Created: false,
            m_BaseName: basename.clone(),
            m_Extension: extension.to_vec(),
            m_Index: index,
            m_Offset: 0,
            m_MaxFileSize: max_file_size,
            m_UseIndex: false,
            m_Fname: string::new(),
            m_RealFile: CNcbiOfstream::default(),
        };
        if r.m_MaxFileSize == 0 {
            r.m_MaxFileSize = Self::x_default_byte_limit();
        }
        r.m_UseIndex = index >= 0;
        r.x_make_file_name();

        if always_create {
            r.create();
        }
        r
    }

    /// Create and open the file.
    pub fn create(&mut self) {
        debug_assert!(!self.m_Created);
        self.m_Created = true;
        self.m_RealFile.open(&self.m_Fname);
    }

    /// Write contents of a string to the file. Returns the position after it.
    pub fn write(&mut self, data: &[u8]) -> u32 {
        debug_assert!(self.m_Created);
        self.m_RealFile.write(data);
        self.m_Offset = self.m_Offset.wrapping_add(data.len() as u32);
        self.m_Offset
    }

    /// Write an Int4 (in big-endian order) to the file.
    pub fn write_int4(&mut self, data: i32) -> u32 {
        s_write_int4(&mut self.m_RealFile, data);
        self.m_Offset = self.m_Offset.wrapping_add(4);
        self.m_Offset
    }

    /// Write an Int8 (in big-endian order) to the file.
    pub fn write_int8(&mut self, data: i64) -> u32 {
        s_write_int8_be(&mut self.m_RealFile, data as u64);
        self.m_Offset = self.m_Offset.wrapping_add(8);
        self.m_Offset
    }

    /// Write contents of a string to the file, appending a NUL.
    pub fn write_with_null(&mut self, data: &[u8]) -> u32 {
        self.write(data);
        self.write(&[0])
    }

    /// What `Close()` does after `x_Flush()`
    pub fn x_close_file(&mut self) {
        if self.m_Created {
            self.m_RealFile.close();
        }
    }

    /// Rename this file, disincluding the volume index.
    pub fn rename_single(&mut self) {
        debug_assert!(self.m_UseIndex);

        let nm1 = self.m_Fname.clone();
        self.m_UseIndex = false;
        self.x_make_file_name();

        CDirEntry::rename_overwrite(&nm1, &self.m_Fname);
    }

    /// Give the volume index `num_digits` digits, if it doesn't have so many.
    pub fn rename_file_index(&mut self, num_digits: u32) {
        debug_assert!(num_digits > 2);
        let orig_num_digits = ((self.m_Index as f64).log10() + 1.0) as u32;
        if orig_num_digits == num_digits {
            return;
        }
        let orig_fname = self.m_Fname.clone();
        self.m_Fname = STR!(
            self.m_BaseName,
            ".",
            "0".repeat(num_digits.saturating_sub(2) as usize),
            (self.m_Index / 10).to_string(),
            (self.m_Index % 10).to_string(),
            ".",
            self.m_Extension
        );
        CDirEntry::rename_overwrite(&orig_fname, &self.m_Fname);
    }

    /// Construct the short name for a volume.
    pub fn make_short_name(base: &string, index: i32) -> string {
        STR!(base, ".", (index / 10).to_string(), (index % 10).to_string())
    }

    /// Get the current filename for this file.
    pub fn get_filename(&self) -> &string {
        &self.m_Fname
    }

    /// The default max file size.
    fn x_default_byte_limit() -> u64 {
        // 1 gigabyte (salesman's gigabyte) = 1 billion bytes.
        1000 * 1000 * 1000 - 1
    }

    fn x_make_file_name(&mut self) {
        self.m_Fname = if self.m_UseIndex { Self::make_short_name(&self.m_BaseName, self.m_Index) } else { self.m_BaseName.clone() };
        self.m_Fname.push(b'.');
        self.m_Fname.extend_from_slice(&self.m_Extension);
    }
}

/// This class builds the volume index file (pin or nin).
pub struct CWriteDB_IndexFile {
    m_File: CWriteDB_File,
    m_Protein: bool,
    m_Title: string,
    m_Date: string,
    m_OIDs: i32,
    m_Overhead: i32,
    m_DataSize: u64,
    m_Letters: u64,
    m_MaxLength: i32,
    /// Start offset in header file of each OID's headers. The end offset is given by the start offset of the
    /// following OID's headers.
    m_Hdr: Vec<u32>,
    /// Offset in sequence file of each OID's sequence data.
    m_Seq: Vec<u32>,
    /// Offset in sequence file of each OID's ambiguity data. (See `add_sequence_amb`.)
    m_Amb: Vec<u32>,
    m_Version: EBlastDbVersion,
}
WRITEDB_FILE!(CWriteDB_IndexFile);

impl CWriteDB_IndexFile {
    pub fn new(dbname: &string, protein: bool, title: &string, date: &string, index: i32, max_file_size: u64, dbver: EBlastDbVersion) -> Self {
        let mut r = CWriteDB_IndexFile {
            m_File: CWriteDB_File::new(dbname, if protein { b"pin" } else { b"nin" }, index, max_file_size, true),
            m_Protein: protein,
            m_Title: title.clone(),
            m_Date: date.clone(),
            m_OIDs: 0,
            m_Overhead: 0,
            m_DataSize: 0,
            m_Letters: 0,
            m_MaxLength: 0,
            m_Hdr: Vec::new(),
            m_Seq: Vec::new(),
            m_Amb: Vec::new(),
            m_Version: dbver,
        };
        // Compute index overhead, rounding up.
        r.m_Overhead = if dbver == eBDB_Version5 { Self::x_overhead_lmdb(title, &r.x_make_lmdb_name(), date) } else { Self::x_overhead(title, date) };
        r.m_Overhead = s_round_up(r.m_Overhead, 8);
        r.m_DataSize = r.m_Overhead as u64;

        // The '1' added to the sequence arrays is because the sequence file starts with a NUL byte. (The header file
        // doesn't.)
        r.m_Hdr.push(0);
        r.m_Seq.push(1);
        r
    }

    /// Returns true if another sequence can fit into the file.
    pub fn can_fit(&self) -> bool {
        debug_assert!(self.m_MaxFileSize > 1024);
        if self.m_OIDs == 0 {
            return true;
        }
        self.m_DataSize < self.m_MaxFileSize - 12
    }

    /// Add a sequence to a protein index file (pin).
    pub fn add_sequence(&mut self, length: i32, hdr: u32, seq: u32) {
        if length > self.m_MaxLength {
            self.m_MaxLength = length;
        }
        self.m_OIDs += 1;
        self.m_Letters = self.m_Letters.wrapping_add(length as u64);
        self.m_DataSize += 8;

        self.m_Hdr.push(hdr);
        self.m_Seq.push(seq);
    }

    /// Add a sequence to a nucleotide index file (nin).
    ///
    /// m_Seq has the ends of the ambiguities, which are the starts of the next sequences.
    pub fn add_sequence_amb(&mut self, length: i32, hdr: u32, seq: u32, amb: u32) {
        if length > self.m_MaxLength {
            self.m_MaxLength = length;
        }
        self.m_OIDs += 1;
        self.m_Letters = self.m_Letters.wrapping_add(length as u64);
        self.m_DataSize += 12;

        self.m_Hdr.push(hdr);
        self.m_Seq.push(amb);
        self.m_Amb.push(seq);
    }

    /// Compute index file overhead for version 5.
    fn x_overhead_lmdb(t: &string, lmdb_name: &string, d: &string) -> i32 {
        (5 * 4 + 8 + 3 * 4 + t.len() + lmdb_name.len() + d.len()) as i32
    }

    /// Compute index file overhead for version 4.
    fn x_overhead(t: &string, d: &string) -> i32 {
        (4 * 4 + 8 + 2 * 4 + t.len() + d.len()) as i32
    }

    pub fn close(&mut self) {
        self.x_flush();
        self.x_close_file();
    }

    /// Flush index data to disk.
    fn x_flush(&mut self) {
        debug_assert!(self.m_Created);

        let use_lmdb = self.m_Version == eBDB_Version5;
        let format_version = self.m_Version as i32;
        let seq_type = if self.m_Protein { 1 } else { 0 };

        // Pad the date string so that the offsets start at a multiple of 8.
        let mut pad_date = self.m_Date.clone();
        let lmdb_name = if use_lmdb { self.x_make_lmdb_name() } else { string::new() };
        let overhead = |title: &string, pad_date: &string| if use_lmdb { Self::x_overhead_lmdb(title, &lmdb_name, pad_date) } else { Self::x_overhead(title, pad_date) };

        while overhead(&self.m_Title, &pad_date) & 0x7 != 0 {
            pad_date.push(0);
        }

        // Write header
        let index = self.m_Index;
        let f = &mut self.m_File.m_RealFile;
        s_write_int4(f, format_version);
        s_write_int4(f, seq_type);
        if !lmdb_name.is_empty() {
            s_write_int4(f, index);
            s_write_string(f, &self.m_Title);
            s_write_string(f, &lmdb_name);
        } else {
            s_write_string(f, &self.m_Title);
        }
        s_write_string(f, &pad_date);

        s_write_int4(f, self.m_OIDs);
        s_write_int8_le(f, self.m_Letters);
        s_write_int4(f, self.m_MaxLength);

        // write header indices, sequence indices, and ambiguity indices
        for x in &self.m_Hdr {
            s_write_int4(f, *x as i32);
        }
        for x in &self.m_Seq {
            s_write_int4(f, *x as i32);
        }
        for x in &self.m_Amb {
            s_write_int4(f, *x as i32);
        }

        // Should not strictly be needed: the end of the last ambiguities
        if !self.m_Amb.is_empty() {
            s_write_int4(f, *self.m_Seq.last().unwrap() as i32);
        }

        self.m_Hdr = Vec::new();
        self.m_Seq = Vec::new();
        self.m_Amb = Vec::new();
    }

    /// The name of the LMDB file, without its directory.
    fn x_make_lmdb_name(&self) -> string {
        let suffix = if self.m_Protein { ".pdb" } else { ".ndb" };
        let base = match self.m_BaseName.iter().rposition(|c| *c == CDirEntry::get_path_separator()) {
            None => &self.m_BaseName[..],
            Some(last_slash) => &self.m_BaseName[last_slash + 1..],
        };
        STR!(base, suffix)
    }
}

/// This class builds the volume header file (phr or nhr).
pub struct CWriteDB_HeaderFile {
    m_File: CWriteDB_File,
    m_DataSize: u64,
}
WRITEDB_FILE!(CWriteDB_HeaderFile);

impl CWriteDB_HeaderFile {
    pub fn new(dbname: &string, protein: bool, index: i32, max_file_size: u64) -> Self {
        CWriteDB_HeaderFile { m_File: CWriteDB_File::new(dbname, if protein { b"phr" } else { b"nhr" }, index, max_file_size, true), m_DataSize: 0 }
    }

    /// Returns true if the specified amount of data would fit in the file.
    pub fn can_fit(&self, size: i32) -> bool {
        debug_assert!(size >= 0);
        if self.m_DataSize == 0 {
            return true;
        }
        self.m_DataSize + (size as u64) < self.m_MaxFileSize
    }

    /// Add binary header data to this file. Returns the offset of its end.
    pub fn add_sequence(&mut self, binhdr: &string) -> u32 {
        let offset = self.write(binhdr);
        self.m_DataSize = offset as u64;
        offset
    }

    pub fn close(&mut self) {
        self.x_close_file();
    }
}

/// This class builds the volume sequence file (psq or nsq).
pub struct CWriteDB_SequenceFile {
    m_File: CWriteDB_File,
    /// Letters of sequence data accumulated so far.
    m_Letters: u64,
    /// Maximum letters, if set.
    m_BaseLimit: u64,
}
WRITEDB_FILE!(CWriteDB_SequenceFile);

impl CWriteDB_SequenceFile {
    pub fn new(dbname: &string, protein: bool, index: i32, max_file_size: u64, max_letters: u64) -> Self {
        let mut r = CWriteDB_SequenceFile { m_File: CWriteDB_File::new(dbname, if protein { b"psq" } else { b"nsq" }, index, max_file_size, true), m_Letters: 0, m_BaseLimit: max_letters };
        // Only the protein format needs inter-sequence sentinels, but the first byte is a NUL in both.
        r.write_with_null(b"");
        r
    }

    /// Returns true if the specified amount of data would fit in the file.
    pub fn can_fit(&self, size: i32, letters: i32) -> bool {
        debug_assert!(size >= 0);
        debug_assert!(letters >= 0);
        if self.m_Offset <= 1 {
            return true;
        }
        if self.m_BaseLimit != 0 && self.m_Letters + letters as u64 > self.m_BaseLimit {
            return false;
        }
        (self.m_Offset.wrapping_add(size as u32) as u64) < self.m_MaxFileSize
    }

    /// Add a protein sequence to this file. Returns the offset of its end.
    pub fn add_sequence(&mut self, sequence: &string, length: i32) -> u32 {
        let offset = self.write_with_null(sequence);
        self.m_Letters = self.m_Letters.wrapping_add(length as u64);
        offset
    }

    /// Add a nucleotide sequence to this file. Returns the offsets of the ends of the sequence and of its
    /// ambiguities.
    pub fn add_sequence_amb(&mut self, sequence: &string, ambig: &string, length: i32) -> (u32, u32) {
        let off_seq = self.write(sequence);
        let off_amb = self.write(ambig);
        self.m_Letters = self.m_Letters.wrapping_add(length as u64);
        (off_seq, off_amb)
    }

    pub fn close(&mut self) {
        self.x_close_file();
    }
}
