//! objtools/blast/seqdb_writer/writedb_isam: the indices from identifiers to OIDs.
//!
//! The original puts strings in arrays of 256 bytes without a check of their length. Here they have room.
use super::writedb_error::CWriteDBException;
use super::writedb_files::{CWriteDB_File, WRITEDB_FILE};
use super::writedb_general::{CWriteDB_PackedSemiTree, s_divide_round_up};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{CTempString, NStr};
use crate::corelib::string;
use crate::objects::*;
use crate::{NCBI_THROW, STR};
use std::cell::RefCell;
use std::collections::BTreeSet;
use std::rc::Rc;

/// ISAM index type
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EWriteDBIsamType {
    ePig,
    eAcc,
    eGi,
    eTrace,
    eHash,
}
use EWriteDBIsamType::*;

const eKeyOffset: i32 = 9 * 4;
const eKeyDelim: u8 = 2;
const eRecordDelim: u8 = 10;
const eMaxStringLine: i32 = 4096;
const eIsamNumericType: i32 = 0;
const eIsamStringType: i32 = 2;
const eIsamNumericLong: i32 = 5;

/// Pair of id and OID, compared in that order
type SIdOid = (i64, i32);

/// Compute the file extension for an ISAM file.
fn s_isam_extension(itype: EWriteDBIsamType, protein: bool, is_index: bool) -> string {
    let type_ch = match itype {
        ePig => b'p',
        eGi => b'n',
        eAcc => b's',
        eTrace => b't',
        eHash => b'h',
    };
    vec![if protein { b'p' } else { b'n' }, type_ch, if is_index { b'i' } else { b'd' }]
}

/// Manages the two files of an ISAM index.
pub struct CWriteDB_Isam {
    m_IFile: CWriteDB_IsamIndex,
    m_DFile: Rc<RefCell<CWriteDB_IsamData>>,
}

impl CWriteDB_Isam {
    pub fn new(itype: EWriteDBIsamType, dbname: &string, protein: bool, index: i32, max_file_size: u64, sparse: bool) -> Self {
        let m_DFile = Rc::new(RefCell::new(CWriteDB_IsamData::new(itype, dbname, protein, index, max_file_size)));
        let m_IFile = CWriteDB_IsamIndex::new(itype, dbname, protein, index, m_DFile.clone(), sparse, max_file_size as i64);
        CWriteDB_Isam { m_IFile, m_DFile }
    }

    /// Tests whether there is room for a number of ids.
    pub fn can_fit(&self, num: i32) -> bool {
        self.m_IFile.can_fit(num)
    }

    /// Add sequence IDs to the index file.
    pub fn add_ids(&mut self, oid: i32, idlist: &[CSeq_id]) -> Result<(), CException> {
        self.m_IFile.add_ids(oid, idlist)
    }

    /// Set PIG for a protein sequence.
    pub fn add_pig(&mut self, oid: i32, pig: i32) {
        self.m_IFile.add_pig(oid, pig);
    }

    /// Set a sequence hash.
    pub fn add_hash(&mut self, oid: i32, hash: i32) {
        self.m_IFile.add_hash(oid, hash);
    }

    /// Flush index to disk and close files.
    pub fn close(&mut self) {
        self.m_IFile.close();
        self.m_DFile.borrow_mut().close();
    }

    /// Rename files to single-volume names.
    pub fn rename_single(&mut self) {
        self.m_IFile.rename_single();
        self.m_DFile.borrow_mut().rename_single();
    }

    pub fn rename_file_index(&mut self, num_digits: u32) {
        self.m_IFile.rename_file_index(num_digits);
        self.m_DFile.borrow_mut().rename_file_index(num_digits);
    }

    /// List the files that are not empty.
    pub fn list_files(&self, files: &mut Vec<string>) {
        if !self.m_IFile.empty() {
            files.push(self.m_IFile.get_filename().clone());
            files.push(self.m_DFile.borrow().get_filename().clone());
        }
    }
}

/// Manages the index file, which collects the ids and writes both files at the end.
pub struct CWriteDB_IsamIndex {
    m_File: CWriteDB_File,
    /// Type of identifiers indexed here.
    m_Type: EWriteDBIsamType,
    /// Set to true for sparse indexing.
    m_Sparse: bool,
    /// Ratio of samples to records.
    m_PageSize: i32,
    /// Worst case bytes used per input key.
    m_BytesPerElem: i32,
    /// Current size of data file.
    m_DataFileSize: u64,
    /// Sorted list for string ISAMs.
    m_StringSort: CWriteDB_PackedSemiTree,
    /// Data for numeric ISAMs.
    m_NumberTable: Vec<SIdOid>,
    /// True if this index will use 8 byte ids.
    m_UseInt8: bool,
    m_DataFile: Rc<RefCell<CWriteDB_IsamData>>,
    /// OID of the strings in `m_OidStringData`.
    m_Oid: i32,
    /// Strings of the current OID, so that none is there twice.
    m_OidStringData: BTreeSet<string>,
}
WRITEDB_FILE!(CWriteDB_IsamIndex);

impl CWriteDB_IsamIndex {
    pub fn new(itype: EWriteDBIsamType, dbname: &string, protein: bool, index: i32, datafile: Rc<RefCell<CWriteDB_IsamData>>, sparse: bool, max_file_size: i64) -> Self {
        // This is the one constant that seems to vary between types.
        let (m_BytesPerElem, m_PageSize) = if itype == eAcc || itype == eHash {
            // If the average size of a string exceeds 1024 bytes this could be too low
            (1024, 64)
        } else {
            (8, 256)
        };
        CWriteDB_IsamIndex {
            m_File: CWriteDB_File::new(dbname, &s_isam_extension(itype, protein, true), index, max_file_size as u64, false),
            m_Type: itype,
            m_Sparse: sparse,
            m_PageSize,
            m_BytesPerElem,
            m_DataFileSize: 0,
            m_StringSort: CWriteDB_PackedSemiTree::new(),
            m_NumberTable: Vec::new(),
            m_UseInt8: false,
            m_DataFile: datafile,
            m_Oid: -1,
            m_OidStringData: BTreeSet::new(),
        }
    }

    /// Write the ISAM header.
    fn x_write_header(&mut self) {
        let isam_version = 1;
        let (isam_type, num_terms, max_line_size) = match self.m_Type {
            eGi | ePig | eTrace => (if self.m_UseInt8 { eIsamNumericLong } else { eIsamNumericType }, self.m_NumberTable.len() as i32, 0),
            eAcc | eHash => (eIsamStringType, self.m_StringSort.size(), eMaxStringLine),
        };

        let samples = s_divide_round_up(num_terms, self.m_PageSize);
        let (data_file_size, page_size, sparse) = (self.m_DataFileSize as i32, self.m_PageSize, self.m_Sparse as i32);

        self.write_int4(isam_version);
        self.write_int4(isam_type);
        self.write_int4(data_file_size);

        self.write_int4(num_terms);
        self.write_int4(samples);
        self.write_int4(page_size);

        self.write_int4(max_line_size);
        self.write_int4(sparse);
        self.write_int4(0);
    }

    /// Flush a string index: writes the data file and the index file.
    fn x_flush_string_index(&mut self) {
        debug_assert!(self.m_StringSort.size() != 0);

        let mut data_pos = 0u32;
        let count = self.m_StringSort.size();
        let nsamples = s_divide_round_up(count, self.m_PageSize) as u32;

        let mut key_buffer = string::new();
        let mut key_off = Vec::new();

        // Reserve enough space, adding a little for safety.
        key_buffer.reserve((self.m_DataFileSize / 63 + 16) as u32 as usize);
        key_off.reserve(nsamples as usize);

        let mut output_count = 0;

        self.m_StringSort.sort();

        let CWriteDB_IsamIndex { m_File, m_StringSort, m_DataFile, m_PageSize, .. } = self;
        let mut data_file = m_DataFile.borrow_mut();
        let mut iter = m_StringSort.begin();
        let (mut element, mut prev_elem) = (vec![0u8], string::new());

        loop {
            std::mem::swap(&mut prev_elem, &mut element);
            if !iter.get(&mut element) {
                break;
            }
            if prev_elem == element {
                iter.advance();
                continue;
            }

            if output_count & (*m_PageSize - 1) == 0 {
                // Write the data position to the index file; store the key and the offset where the key will be.
                m_File.write_int4(data_pos as i32);
                key_off.push(key_buffer.len() as i32);

                // The key is terminated with a NUL in place of the newline.
                key_buffer.extend_from_slice(&element[..element.len() - 1]);
                key_buffer.push(0);
            }
            output_count += 1;

            data_pos = data_file.write(&element);
            iter.advance();
        }

        // Write the final data position.
        m_File.write_int4(data_pos as i32);

        // Push back the final buffer offset.
        key_off.push(key_buffer.len() as i32);

        let key_off_start = eKeyOffset.wrapping_add((nsamples as i32 + 1) * 8);

        // Write the array of key offsets.
        for k in &key_off {
            m_File.write_int4(k + key_off_start);
        }
        // Flush key data.
        m_File.write(&key_buffer);
    }

    /// Flush a numeric index: writes the data file and the index file.
    fn x_flush_numeric_index(&mut self) {
        debug_assert!(!self.m_NumberTable.is_empty());
        let mut row_index = 0;

        self.m_NumberTable.sort_unstable();

        let CWriteDB_IsamIndex { m_File, m_NumberTable, m_DataFile, m_PageSize, .. } = self;
        let mut data_file = m_DataFile.borrow_mut();
        let mut prevp: Option<&SIdOid> = None;

        // Each entry looks the same in both files; the index file has the first of each page.
        if self.m_UseInt8 {
            for elem in m_NumberTable.iter() {
                if prevp == Some(elem) {
                    continue;
                }
                prevp = Some(elem);

                if row_index & (*m_PageSize - 1) == 0 {
                    m_File.write_int8(elem.0);
                    m_File.write_int4(elem.1);
                }
                data_file.write_int8(elem.0);
                data_file.write_int4(elem.1);
                row_index += 1;
            }
            // Special boundary condition records
            m_File.write_int8(-1);
            m_File.write_int4(0);
        } else {
            for elem in m_NumberTable.iter() {
                if prevp == Some(elem) {
                    continue;
                }
                prevp = Some(elem);

                if row_index & (*m_PageSize - 1) == 0 {
                    m_File.write_int4(elem.0 as i32);
                    m_File.write_int4(elem.1);
                }
                data_file.write_int4(elem.0 as i32);
                data_file.write_int4(elem.1);
                row_index += 1;
            }
            m_File.write_int4(-1);
            m_File.write_int4(0);
        }
    }

    pub fn close(&mut self) {
        self.x_flush();
        self.x_close_file();
    }

    /// Flush index data.
    fn x_flush(&mut self) {
        if !self.m_NumberTable.is_empty() || self.m_StringSort.size() != 0 {
            self.create();
            self.m_DataFile.borrow_mut().create();

            self.x_write_header();
            if self.m_Type == eAcc || self.m_Type == eHash {
                self.x_flush_string_index();
            } else {
                self.x_flush_numeric_index();
            }
        }
        self.x_free();
    }

    /// Add sequence IDs to the index file.
    pub fn add_ids(&mut self, oid: i32, idlist: &[CSeq_id]) -> Result<(), CException> {
        match self.m_Type {
            eAcc => self.x_add_string_ids(oid, idlist),
            eGi => {
                self.x_add_gis(oid, idlist);
                Ok(())
            }
            eTrace => self.x_add_trace_ids(oid, idlist),
            _ => NCBI_THROW!(CWriteDBException, eArgErr, "Cannot call AddIds() for this index type."),
        }
    }

    /// Add a PIG.
    pub fn add_pig(&mut self, oid: i32, pig: i32) {
        self.m_NumberTable.push((pig as i64, oid));
        self.m_DataFileSize += 8;
    }

    /// Add a sequence hash.
    pub fn add_hash(&mut self, oid: i32, hash: i32) {
        self.x_add_string_data(oid, (hash as u32).to_string().as_bytes());
    }

    /// Store GIs found in Seq-id list.
    fn x_add_gis(&mut self, oid: i32, idlist: &[CSeq_id]) {
        for seqid in idlist {
            if let CSeq_id::e_Gi(gi) = seqid {
                self.m_NumberTable.push((*gi, oid));
                self.m_DataFileSize += 8;
            }
        }
    }

    /// Store trace IDs found in Seq-id list.
    fn x_add_trace_ids(&mut self, oid: i32, idlist: &[CSeq_id]) -> Result<(), CException> {
        for seqid in idlist {
            if let CSeq_id::e_General(general) = seqid
                && general.db == b"ti"
            {
                let id = match &general.tag {
                    CObject_id::e_Id(id) => *id as i64,
                    obj => NStr::string_to_int8(obj.get_str()?, 0, 10)?,
                };
                self.m_NumberTable.push((id, oid));

                if self.m_UseInt8 {
                    self.m_DataFileSize += 12;
                } else if id >= i32::MAX as i64 {
                    self.m_UseInt8 = true;

                    // Adjust currently computed size
                    self.m_DataFileSize /= 8;
                    self.m_DataFileSize *= 12;

                    // Add new entry.
                    self.m_DataFileSize += 12;
                } else {
                    self.m_DataFileSize += 8;
                }
            }
        }
        Ok(())
    }

    /// Store strings found in Seq-id list.
    fn x_add_string_ids(&mut self, oid: i32, idlist: &[CSeq_id]) -> Result<(), CException> {
        // Build all sub-string objects and add those.
        for seqid in idlist {
            match seqid {
                CSeq_id::e_Gi(_) => {}
                CSeq_id::e_Pdb(pdb) => self.x_add_pdb(oid, seqid, pdb)?,
                CSeq_id::e_Local(objid) => self.x_add_local(oid, seqid, objid),
                CSeq_id::e_Patent(_) => self.x_add_patent(oid, seqid),
                CSeq_id::e_General(dbt) => {
                    if !self.m_Sparse {
                        self.x_add_string_data(oid, &seqid.as_fasta_string());

                        if let CObject_id::e_Str(tag) = &dbt.tag {
                            self.x_add_string_data(oid, tag);
                        }
                    }
                }
                _ => {
                    // default: Seq-ids that are Textseq-ids, and those that are not
                    if let Some(textid) = seqid.get_textseq_id() {
                        self.x_add_text_id(oid, textid);
                    } else {
                        let acc = seqid.as_fasta_string();
                        self.x_add_string_data(oid, &acc);
                    }
                }
            }
        }
        Ok(())
    }

    /// Add local type sequence ID.
    fn x_add_local(&mut self, oid: i32, seqid: &CSeq_id, objid: &CObject_id) {
        if !self.m_Sparse {
            self.x_add_string_data(oid, &seqid.as_fasta_string());
        }
        if let CObject_id::e_Str(s) = objid {
            self.x_add_string_data(oid, s);
        }
    }

    /// Add patent type sequence ID.
    fn x_add_patent(&mut self, oid: i32, seqid: &CSeq_id) {
        if !self.m_Sparse {
            self.x_add_string_data(oid, &seqid.as_fasta_string());
        }
    }

    /// Add PDB type sequence ID.
    fn x_add_pdb(&mut self, oid: i32, seqid: &CSeq_id, pdb: &CPDB_seq_id) -> Result<(), CException> {
        // Sparse mode: "102l" and "102l|A" and "102l A"; otherwise "pdb|102l|A" also
        let mol = &pdb.mol.0;

        if mol.is_empty() {
            NCBI_THROW!(CWriteDBException, eArgErr, "Empty molecule string in pdb Seq-id.");
        }

        self.x_add_string_data(oid, mol);

        let full_id = seqid.as_fasta_string();
        debug_assert!(full_id.len() > 4);
        if !self.m_Sparse {
            self.x_add_string_data(oid, &full_id);
        }
        let mut short_id = full_id[4..].to_vec();
        self.x_add_string_data(oid, &short_id);
        if short_id.get(4) == Some(&b'|') {
            short_id[4] = b' ';
        }
        self.x_add_string_data(oid, &short_id);
        Ok(())
    }

    /// Add text type sequence ID.
    fn x_add_text_id(&mut self, oid: i32, id: &CTextseq_id) {
        // Note: if there is no accession, the id will not be added; the name and version are optional.
        let acc: CTempString = id.accession.as_deref().unwrap_or_default();
        let nm: CTempString = id.name.as_deref().unwrap_or_default();

        if !acc.is_empty() {
            self.x_add_string_data(oid, acc);
        }

        if !self.m_Sparse {
            if !(nm.is_empty() || s_no_case_equal(acc, nm)) {
                self.x_add_string_data(oid, nm);
            }

            let ver = id.version.unwrap_or(0);

            if ver != 0 && !acc.is_empty() {
                self.x_add_string(oid, acc, ver);
            }
        }
    }

    /// Add a string to the string table: the lower case text, the OID and delimiters.
    fn x_add_string_data(&mut self, oid: i32, sbuf: CTempString) {
        // NOTE: all of the string data is converted to lower case
        debug_assert!(!sbuf.is_empty());
        let mut buf = sbuf.to_ascii_lowercase();
        buf.push(eKeyDelim);
        buf.extend_from_slice(oid.to_string().as_bytes());
        buf.push(eRecordDelim);

        // The number of strings per OID is small, so a set is used to filter out duplicates.
        if oid != self.m_Oid {
            self.m_Oid = oid;
            self.m_OidStringData.clear();
        }

        if !self.m_OidStringData.contains(&buf) {
            self.m_StringSort.insert(&buf);
            self.m_DataFileSize += buf.len() as u64;
            self.m_OidStringData.insert(buf);
        }
    }

    /// Add a string with a version.
    fn x_add_string(&mut self, oid: i32, acc: CTempString, ver: i32) {
        debug_assert!(!self.m_Sparse);
        if !acc.is_empty() && ver != 0 {
            self.x_add_string_data(oid, &STR!(acc, ".", ver.to_string()));
        }
    }

    /// Tests whether there is room for a number of ids.
    pub fn can_fit(&self, num: i32) -> bool {
        self.m_DataFileSize.wrapping_add(((num + 1) * self.m_BytesPerElem) as u64) < self.m_MaxFileSize
    }

    /// Free all resources held in containers.
    fn x_free(&mut self) {
        self.m_StringSort.clear();
        self.m_NumberTable = Vec::new();
    }

    /// True if there is no data.
    pub fn empty(&self) -> bool {
        !(self.m_StringSort.size() != 0 || !self.m_NumberTable.is_empty() || self.m_Created)
    }
}

/// Compare two strings, ignoring case.
fn s_no_case_equal(a: CTempString, b: CTempString) -> bool {
    a.eq_ignore_ascii_case(b)
}

/// Manages the data file, which is written by the index file.
pub struct CWriteDB_IsamData {
    m_File: CWriteDB_File,
}
WRITEDB_FILE!(CWriteDB_IsamData);

impl CWriteDB_IsamData {
    pub fn new(itype: EWriteDBIsamType, dbname: &string, protein: bool, index: i32, max_file_size: u64) -> Self {
        CWriteDB_IsamData { m_File: CWriteDB_File::new(dbname, &s_isam_extension(itype, protein, false), index, max_file_size, false) }
    }

    pub fn close(&mut self) {
        self.x_close_file();
    }
}
