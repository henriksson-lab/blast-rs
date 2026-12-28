//! objtools/data_loaders/blastdb/local_blastdb_adapter: BLAST databases on this computer.
use super::blastdb_adapter::IBlastDbAdapter;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};
use crate::objtools::blast::seqdb_reader::seqdbcommon::kSeqDBNuclNcbiNA8;
use std::collections::BTreeMap;
use std::ptr::null;
use std::sync::Arc;

/// This class allows retrieval of sequence data from locally installed BLAST databases via CSeqDB
pub struct CLocalBlastDbAdapter {
    /// The BLAST database handle
    m_SeqDB: Arc<CSeqDB>,
}

impl CLocalBlastDbAdapter {
    /// Constructor with a CSeqDB instance
    pub fn new(seqdb: Arc<CSeqDB>) -> Self {
        CLocalBlastDbAdapter { m_SeqDB: seqdb }
    }

    /// Constructor with a database name
    pub fn from_name(db_name: &string, db_type: ESeqType) -> Result<Self, CException> {
        Ok(CLocalBlastDbAdapter { m_SeqDB: Arc::new(CSeqDB::new(db_name, db_type, None, None)?) })
    }
}

/// Assigns a buffer in Ncbi4na, one base to a byte, to a CSeq_data in Ncbi4na with two in a byte
fn s_assign_buffer_to_seq_data(buffer: &[u8]) -> CSeq_data {
    let mut v4 = Vec::with_capacity(buffer.len().div_ceil(2));
    let mut pairs = buffer.chunks_exact(2);
    v4.extend(pairs.by_ref().map(|b| (b[0] << 4) | b[1]));
    v4.extend(pairs.remainder().iter().map(|b| b << 4));
    CSeq_data::e_Ncbi4na(CNCBI4na(v4))
}

impl IBlastDbAdapter for CLocalBlastDbAdapter {
    fn get_sequence_type(&self) -> Result<ESeqType, CException> {
        self.m_SeqDB.get_sequence_type()
    }

    fn get_tax_id(&self, id: &CSeq_id) -> Result<TTaxId, CException> {
        let mut retval = INVALID_TAX_ID;
        let mut oid = 0;
        if self.seqid_to_oid(id, &mut oid)? {
            let mut gi_to_taxid = BTreeMap::new();
            self.m_SeqDB.get_tax_ids_map(oid, &mut gi_to_taxid, false)?;
            retval = match id {
                CSeq_id::e_Gi(gi) => gi_to_taxid.get(gi).copied().unwrap_or(0),
                // Just return the first; the original reads the end of the map if there is none.
                _ => gi_to_taxid.first_key_value().map_or(0, |x| *x.1),
            };
        }
        Ok(retval)
    }

    fn get_seq_length(&self, oid: i32) -> Result<i32, CException> {
        self.m_SeqDB.get_seq_length(oid)
    }

    fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException> {
        self.m_SeqDB.get_seq_ids(oid)
    }

    fn get_bioseq_no_data(&self, oid: i32, target_gi: TGi, target_id: Option<&CSeq_id>) -> Result<Option<CBioseq>, CException> {
        self.m_SeqDB.get_bioseq_no_data(oid, target_gi, target_id)
    }

    fn get_sequence(&self, oid: i32, begin: i32, end: i32) -> Result<CSeq_data, CException> {
        let is_protein = self.get_sequence_type()? == ESeqType::eProtein;
        let whole = begin == end && begin == 0; // Get full sequence
        let mut buffer: *const u8 = null();
        // The buffers are copied before they are given back.
        unsafe {
            if is_protein {
                let length = self.m_SeqDB.get_sequence(oid, &mut buffer)?;
                let data = std::slice::from_raw_parts(buffer, length as usize);
                let retval = CSeq_data::e_Ncbistdaa(CNCBIstdaa(if whole { data } else { &data[begin as usize..end as usize] }.to_vec()));
                self.m_SeqDB.ret_sequence(&mut buffer);
                Ok(retval)
            } else {
                let length = if whole {
                    self.m_SeqDB.get_ambig_seq(oid, &mut buffer, kSeqDBNuclNcbiNA8)?
                } else {
                    self.m_SeqDB.get_ambig_seq_range(oid, &mut buffer, kSeqDBNuclNcbiNA8, begin, end)?
                };
                let retval = s_assign_buffer_to_seq_data(std::slice::from_raw_parts(buffer, length as usize));
                self.m_SeqDB.ret_ambig_seq(&mut buffer);
                Ok(retval)
            }
        }
    }

    fn seqid_to_oid(&self, id: &CSeq_id, oid: &mut i32) -> Result<bool, CException> {
        self.m_SeqDB.seqid_to_oid(id, oid)
    }
}
