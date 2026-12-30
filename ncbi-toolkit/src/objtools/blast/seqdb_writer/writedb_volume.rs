//! objtools/blast/seqdb_writer/writedb_volume: the files of one volume.
use super::writedb::CWriteDB;
use super::writedb_column::{CWriteDB_Column, TColumnMeta};
use super::writedb_error::CWriteDBException;
use super::writedb_files::*;
use super::writedb_general::write_db_find_sequence_length;
use super::writedb_isam::*;
use crate::corelib::ncbidiag::{eDiag_Info, log_post};
use crate::corelib::ncbiexpt::{CException, terminate_in_destructor};
use crate::corelib::string;
use crate::objects::seqloc::seq_id::{TLabelFlags, eDefault};
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::r#impl::seqdbvol::INVALID_GI;
use crate::objtools::blast::seqdb_reader::seqdbblob::CBlastDbBlob;
use crate::objtools::blast::seqdb_reader::seqdbcommon::*;
use crate::{NCBI_THROW, STR};
use std::collections::BTreeSet;

/// This class builds the GI index file (pog or nog): the first GI of each sequence.
pub struct CWriteDB_GiIndex {
    m_File: CWriteDB_File,
    m_Gi: Vec<TGi>,
}
WRITEDB_FILE!(CWriteDB_GiIndex);

impl CWriteDB_GiIndex {
    const kVersion: i32 = 1;
    /// File type: 0 for GI
    const kFileType: i32 = 0;
    /// Size of each GI in bytes
    const kGiSize: i32 = 4;

    pub fn new(dbname: &string, protein: bool, index: i32, max_fsize: u64) -> Self {
        CWriteDB_GiIndex { m_File: CWriteDB_File::new(dbname, if protein { b"pog" } else { b"nog" }, index, max_fsize, false), m_Gi: Vec::new() }
    }

    pub fn add_gi(&mut self, gi: TGi) {
        self.m_Gi.push(gi);
    }

    pub fn close(&mut self) {
        self.x_flush();
        self.x_close_file();
    }

    fn x_flush(&mut self) {
        let nGi = self.m_Gi.len() as i32;
        if nGi == 0 {
            return;
        }

        self.create();

        self.write_int4(Self::kVersion);
        self.write_int4(Self::kFileType);
        self.write_int4(Self::kGiSize);
        self.write_int4(nGi);

        // Reserved fields
        for _ in 0..4 {
            self.write_int4(0);
        }

        for gi in std::mem::take(&mut self.m_Gi) {
            self.write_int4(gi as i32);
        }
    }
}

/// This class builds a file with a bit for each OID.
pub struct CWriteDB_OidList {
    m_File: CWriteDB_File,
    m_Type: EOidMaskType,
    m_OidList: Vec<u32>,
    m_TotalOids: i32,
    /// Empty stands for the null pointer of the original; `m_MapSize` is its length.
    m_Map: Vec<u8>,
}
WRITEDB_FILE!(CWriteDB_OidList);

impl CWriteDB_OidList {
    pub fn new(dbname: &string, protein: bool, index: i32, max_fsize: u64, mask_type: EOidMaskType) -> Result<Self, CException> {
        Ok(CWriteDB_OidList {
            m_File: CWriteDB_File::new(dbname, &seq_db_get_oid_mask_file_ext(protein, mask_type)?, index, max_fsize, false),
            m_Type: mask_type,
            m_OidList: Vec::new(),
            m_TotalOids: 0,
            m_Map: Vec::new(),
        })
    }

    pub fn add_oid(&mut self, oid: i32) {
        self.m_OidList.push(oid as u32);
    }

    pub fn close(&mut self, total_oids: i32) -> Result<(), CException> {
        self.m_TotalOids = total_oids;
        self.x_flush()?;
        self.x_close_file();
        Ok(())
    }

    fn x_create_bit_map(&mut self, num_oids: i32) -> Result<(), CException> {
        const BITWIDTH: u32 = 8;
        let map_size = ((num_oids as u32).wrapping_sub(1) / BITWIDTH + 1) as usize;
        if !self.m_Map.is_empty() {
            NCBI_THROW!(CWriteDBException, eArgErr, "Bit map exists");
        }
        self.m_Map = vec![0xFF; map_size];

        const BITSHIFT: u32 = 3;
        const BITMASK: u32 = (1 << BITSHIFT) - 1;

        for oid in &self.m_OidList {
            let offset = (oid >> BITSHIFT) as usize;
            if offset >= self.m_Map.len() {
                NCBI_THROW!(CWriteDBException, eArgErr, "overrun of mask memory");
            }
            let mask_bit = 1u8 << (7 - (oid & BITMASK));
            if self.m_Type & fExcludeModel != 0 {
                self.m_Map[offset] &= !mask_bit;
            }
        }
        Ok(())
    }

    fn x_create_mask_file(&mut self) {
        let max_oid = (self.m_TotalOids as u32).wrapping_sub(1);
        self.create();
        self.write_int4(max_oid as i32);
        self.m_File.write(&self.m_Map);
    }

    fn x_flush(&mut self) -> Result<(), CException> {
        let num_oids = self.m_OidList.len() as i32;
        log_post(eDiag_Info, format!("Num of excluded oids{num_oids}").as_bytes());
        if self.m_TotalOids == 0 {
            log_post(eDiag_Info, format!("No oid list created for mode {}", self.m_Type).as_bytes());
            return Ok(());
        }
        self.x_create_bit_map(self.m_TotalOids)?;
        self.x_create_mask_file();
        Ok(())
    }
}

/// This class builds the files of one volume of a database.
pub struct CWriteDB_Volume {
    m_DbName: string,
    m_VolName: string,
    m_Protein: bool,
    m_Index: i32,
    m_Indices: i32,
    m_OID: i32,
    /// True if user can append to the volume.
    m_Open: bool,

    m_Idx: CWriteDB_IndexFile,
    m_Hdr: CWriteDB_HeaderFile,
    m_Seq: CWriteDB_SequenceFile,
    m_AccIsam: Option<CWriteDB_Isam>,
    m_GiIsam: Option<CWriteDB_Isam>,
    m_PigIsam: Option<CWriteDB_Isam>,
    m_TraceIsam: Option<CWriteDB_Isam>,
    m_HashIsam: Option<CWriteDB_Isam>,
    m_GiIndex: Option<CWriteDB_GiIndex>,
    m_ExModelList: Option<CWriteDB_OidList>,
    m_Columns: Vec<CWriteDB_Column>,
    /// The ids seen, to find duplicates
    m_IdSet: BTreeSet<string>,
}

impl CWriteDB_Volume {
    pub fn new(dbname: &string, protein: bool, title: &string, date: &string, index: i32, max_file_size: u64, max_letters: u64, indices: i32, dbver: EBlastDbVersion, oid_masks: u64) -> Result<Self, CException> {
        let m_VolName = CWriteDB_File::make_short_name(dbname, index);
        let m_Idx = CWriteDB_IndexFile::new(dbname, protein, title, date, index, max_file_size, dbver);
        let m_Hdr = CWriteDB_HeaderFile::new(dbname, protein, index, max_file_size);
        let m_Seq = CWriteDB_SequenceFile::new(dbname, protein, index, max_file_size, max_letters);

        let mut ret = CWriteDB_Volume {
            m_DbName: dbname.clone(),
            m_VolName,
            m_Protein: protein,
            m_Index: index,
            m_Indices: indices,
            m_OID: 0,
            m_Open: true,
            m_Idx,
            m_Hdr,
            m_Seq,
            m_AccIsam: None,
            m_GiIsam: None,
            m_PigIsam: None,
            m_TraceIsam: None,
            m_HashIsam: None,
            m_GiIndex: None,
            m_ExModelList: None,
            m_Columns: Vec::new(),
            m_IdSet: BTreeSet::new(),
        };

        if indices != CWriteDB::eNoIndex {
            let sparse = (indices & CWriteDB::eSparseIndex) == CWriteDB::eSparseIndex;
            let isam = |itype, sparse| Some(CWriteDB_Isam::new(itype, dbname, protein, index, max_file_size, sparse));

            if protein {
                ret.m_PigIsam = isam(EWriteDBIsamType::ePig, false);
            }
            ret.m_GiIsam = isam(EWriteDBIsamType::eGi, false);
            if dbver != eBDB_Version5 {
                ret.m_AccIsam = isam(EWriteDBIsamType::eAcc, sparse);
            }
            if indices & CWriteDB::eAddTrace != 0 {
                ret.m_TraceIsam = isam(EWriteDBIsamType::eTrace, false);
            }
            if indices & CWriteDB::eAddHash != 0 {
                ret.m_HashIsam = isam(EWriteDBIsamType::eHash, false);
            }
            ret.m_GiIndex = Some(CWriteDB_GiIndex::new(dbname, protein, index, max_file_size));
        }

        if oid_masks & fExcludeModel as u64 != 0 {
            ret.m_ExModelList = Some(CWriteDB_OidList::new(dbname, protein, index, max_file_size, fExcludeModel)?);
        }
        Ok(ret)
    }

    /// Add a sequence to this volume. Returns false if it doesn't fit.
    pub fn write_sequence(&mut self, seq: &string, ambig: &string, binhdr: &string, idlist: &[CSeq_id], pig: i32, hash: i32, blobs: &[CBlastDbBlob], maskcol_id: i32) -> Result<bool, CException> {
        // Zero is a legal hash value, but we should not be computing the hash value if there is no corresponding ISAM file.
        debug_assert!(hash == 0 || self.m_HashIsam.is_some());

        if seq.is_empty() || binhdr.is_empty() {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: Cannot find CBioseq or deflines.");
        }

        debug_assert!(self.m_Open);

        let length = if self.m_Protein { seq.len() as i32 } else { self.x_find_nucl_length(seq) };

        let mut overfull = false;

        if !(self.m_Idx.can_fit() && self.m_Hdr.can_fit(binhdr.len() as i32) && self.m_Seq.can_fit((seq.len() + ambig.len()) as i32, length)) {
            overfull = true;
        }

        let can_fit = |isam: &Option<CWriteDB_Isam>, num| isam.as_ref().is_none_or(|i| i.can_fit(num));
        if self.m_Indices != CWriteDB::eNoIndex {
            let num = idlist.len() as i32;

            if !(can_fit(&self.m_AccIsam, num) && can_fit(&self.m_GiIsam, num) && can_fit(&self.m_TraceIsam, num)) {
                overfull = true;
            }
            if self.m_Protein && !can_fit(&self.m_PigIsam, 1) {
                overfull = true;
            }
            if !can_fit(&self.m_HashIsam, 1) {
                overfull = true;
            }
        }

        for (blob_i, blob) in blobs.iter().enumerate() {
            debug_assert!(blob_i / 2 < self.m_Columns.len());
            if !self.m_Columns[blob_i / 2].can_fit(blob.size()) {
                overfull = true;
                break;
            }
        }

        // Exception - if volume has no data, ignore the limits.
        if self.m_OID != 0 && overfull {
            return Ok(false);
        }

        // Check the uniqueness of the ids
        if self.m_Indices != CWriteDB::eNoIndex {
            let orig_size = self.m_IdSet.len();
            let mut id = string::new();
            const label_flags: TLabelFlags = CSeq_id::fLabel_Default | CSeq_id::fLabel_UpperCase;
            let duplicate = |id: &string| STR!("Error: Duplicate seq_ids are found: \n", id, "\n");
            for iter in idlist {
                id.clear();
                iter.get_label(&mut id, eDefault, label_flags);
                let inserted = self.m_IdSet.insert(id.clone());
                // allow local duplicate ids per sequence
                if !inserted && !iter.is_local() {
                    NCBI_THROW!(CWriteDBException, eArgErr, duplicate(&id));
                }
            }
            if self.m_IdSet.len() == orig_size {
                NCBI_THROW!(CWriteDBException, eArgErr, duplicate(&id));
            }
        }

        // Write the data
        let off_hdr = self.m_Hdr.add_sequence(binhdr);

        if self.m_Protein {
            let off_seq = self.m_Seq.add_sequence(seq, length);
            self.m_Idx.add_sequence(seq.len() as i32, off_hdr, off_seq);
        } else {
            let (off_seq, off_amb) = self.m_Seq.add_sequence_amb(seq, ambig, length);
            self.m_Idx.add_sequence_amb(length, off_hdr, off_seq, off_amb);
        }

        if self.m_Indices != CWriteDB::eNoIndex {
            if let Some(isam) = &mut self.m_AccIsam {
                isam.add_ids(self.m_OID, idlist)?;
            }
            self.m_GiIsam.as_mut().unwrap().add_ids(self.m_OID, idlist)?;

            let mut gi = INVALID_GI;
            for iter in idlist {
                if let CSeq_id::e_Gi(id) = iter {
                    gi = *id;
                    break;
                }
            }
            self.m_GiIndex.as_mut().unwrap().add_gi(gi);

            if self.m_Protein && pig != 0 {
                self.m_PigIsam.as_mut().unwrap().add_pig(self.m_OID, pig);
            }
            if let Some(isam) = &mut self.m_TraceIsam {
                isam.add_ids(self.m_OID, idlist)?;
            }
            if let Some(isam) = &mut self.m_HashIsam {
                isam.add_hash(self.m_OID, hash);
            }
        }

        if let Some(list) = &mut self.m_ExModelList {
            let mut model_id_count = 0;
            let mut num_accs = 0;
            for id in idlist {
                if id.is_gi() {
                    continue;
                }
                if id.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal) & CSeq_id::fAcc_predicted != 0 {
                    model_id_count += 1;
                }
                num_accs += 1;
            }
            if model_id_count == num_accs {
                list.add_oid(self.m_OID);
            }
        }

        for (col_i, column) in self.m_Columns.iter_mut().enumerate() {
            debug_assert!(col_i * 2 < blobs.len());
            if col_i as i32 == maskcol_id {
                column.add_blob2(&blobs[col_i * 2], &blobs[col_i * 2 + 1]);
            } else {
                column.add_blob(&blobs[col_i * 2]);
            }
        }

        self.m_OID += 1;
        Ok(true)
    }

    fn x_find_nucl_length(&self, seq: &string) -> i32 {
        debug_assert!(!self.m_Protein);
        debug_assert!(!seq.is_empty());
        write_db_find_sequence_length(self.m_Protein, seq)
    }

    /// Close the volume.
    pub fn close(&mut self) -> Result<(), CException> {
        if self.m_Open {
            self.m_Open = false;

            // close each file.
            self.m_Idx.close();
            self.m_Hdr.close();
            self.m_Seq.close();

            if self.m_Indices != CWriteDB::eNoIndex {
                if self.m_Protein {
                    self.m_PigIsam.as_mut().unwrap().close();
                }
                self.m_GiIsam.as_mut().unwrap().close();
                if let Some(isam) = &mut self.m_AccIsam {
                    isam.close();
                }
                self.m_GiIndex.as_mut().unwrap().close();

                if let Some(isam) = &mut self.m_TraceIsam {
                    isam.close();
                }
                if let Some(isam) = &mut self.m_HashIsam {
                    isam.close();
                }
                self.m_IdSet.clear();
            }
        }
        if let Some(list) = &mut self.m_ExModelList {
            list.close(self.m_OID)?;
        }
        for iter in &mut self.m_Columns {
            iter.close();
        }
        Ok(())
    }

    /// Rename all files to single volume names.
    pub fn rename_single(&mut self) {
        debug_assert!(!self.m_Open);
        self.m_VolName = self.m_DbName.clone();

        // rename all files to 'single' names.
        self.m_Idx.rename_single();
        self.m_Hdr.rename_single();
        self.m_Seq.rename_single();

        if self.m_Indices != CWriteDB::eNoIndex {
            if self.m_Protein {
                self.m_PigIsam.as_mut().unwrap().rename_single();
            }
            self.m_GiIsam.as_mut().unwrap().rename_single();
            if let Some(isam) = &mut self.m_AccIsam {
                isam.rename_single();
            }
            self.m_GiIndex.as_mut().unwrap().rename_single();

            if let Some(isam) = &mut self.m_TraceIsam {
                isam.rename_single();
            }
            if let Some(isam) = &mut self.m_HashIsam {
                isam.rename_single();
            }
        }
        if let Some(list) = &mut self.m_ExModelList {
            list.rename_single();
        }
        for iter in &mut self.m_Columns {
            iter.rename_single();
        }
    }

    /// Rename all files to have `num_digits` digits in the volume number.
    pub fn rename_file_index(&mut self, num_digits: u32) {
        debug_assert!(!self.m_Open);

        self.m_Idx.rename_file_index(num_digits);
        self.m_Hdr.rename_file_index(num_digits);
        self.m_Seq.rename_file_index(num_digits);

        if (self.m_Index as f64).log10() + 1.0 < num_digits as f64 {
            let index_filename = self.m_Idx.get_filename();
            let t = index_filename.iter().rposition(|c| *c == b'.').unwrap_or(index_filename.len());
            self.m_VolName = index_filename[..t].to_vec();
        }

        if self.m_Indices != CWriteDB::eNoIndex {
            if self.m_Protein {
                self.m_PigIsam.as_mut().unwrap().rename_file_index(num_digits);
            }
            self.m_GiIsam.as_mut().unwrap().rename_file_index(num_digits);
            if let Some(isam) = &mut self.m_AccIsam {
                isam.rename_file_index(num_digits);
            }
            self.m_GiIndex.as_mut().unwrap().rename_file_index(num_digits);

            if let Some(isam) = &mut self.m_TraceIsam {
                isam.rename_file_index(num_digits);
            }
            if let Some(isam) = &mut self.m_HashIsam {
                isam.rename_file_index(num_digits);
            }
        }
        if let Some(list) = &mut self.m_ExModelList {
            list.rename_file_index(num_digits);
        }
        for iter in &mut self.m_Columns {
            iter.rename_file_index(num_digits);
        }
    }

    /// Get the name of the volume.
    pub fn get_volume_name(&self) -> &string {
        &self.m_VolName
    }

    /// Get the OID of the next sequence.
    pub fn get_oid(&self) -> i32 {
        self.m_OID
    }

    /// List all files associated with this volume.
    pub fn list_files(&self, files: &mut Vec<string>) {
        files.push(self.m_Idx.get_filename().clone());
        files.push(self.m_Hdr.get_filename().clone());
        files.push(self.m_Seq.get_filename().clone());

        for isam in [&self.m_AccIsam, &self.m_GiIsam, &self.m_PigIsam, &self.m_TraceIsam, &self.m_HashIsam].into_iter().flatten() {
            isam.list_files(files);
        }
        if let Some(gi_index) = &self.m_GiIndex {
            files.push(gi_index.get_filename().clone());
        }
        if let Some(list) = &self.m_ExModelList {
            files.push(list.get_filename().clone());
        }
        for iter in &self.m_Columns {
            iter.list_files(files, true);
        }
    }

    /// Create a column, with data in both byte orders if `mbo` (true by default in the original).
    pub fn create_column(&mut self, title: &string, meta: &TColumnMeta, max_sz: u64, mbo: bool) -> Result<i32, CException> {
        let col_id = self.m_Columns.len();

        if col_id >= 36 {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: Cannot have more than 36 columns.");
        }
        let letter = b"abcdefghijklmnopqrstuvwxyz0123456789"[col_id];
        let extn = |last| [if self.m_Protein { b'p' } else { b'n' }, letter, last];

        let mut new_col = CWriteDB_Column::new(&self.m_DbName, &extn(b'a'), &extn(b'b'), self.m_Index, title, meta, max_sz)?;
        if mbo {
            new_col.add_byte_order(&self.m_DbName, &extn(b'c'), self.m_Index, max_sz);
        }

        // If the OID is not zero, then add all the blank records for the prior OIDs to the new column.
        let blank = CBlastDbBlob::new(0);
        for _ in 0..self.m_OID {
            if mbo {
                new_col.add_blob2(&blank, &blank);
            } else {
                new_col.add_blob(&blank);
            }
        }

        self.m_Columns.push(new_col);
        Ok(col_id as i32)
    }

    /// Add meta data to a column.
    pub fn add_column_meta_data(&mut self, col_id: i32, key: &string, value: &string) -> Result<(), CException> {
        if col_id < 0 || col_id >= self.m_Columns.len() as i32 {
            NCBI_THROW!(CWriteDBException, eArgErr, "Error: provided column ID is not valid");
        }
        self.m_Columns[col_id as usize].add_meta_data(key, value);
        Ok(())
    }
}

impl Drop for CWriteDB_Volume {
    fn drop(&mut self) {
        if self.m_Open {
            terminate_in_destructor(self.close());
        }
    }
}
