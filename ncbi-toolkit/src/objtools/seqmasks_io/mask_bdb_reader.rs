//! objtools/seqmasks_io/mask_bdb_reader: sequences to mask from a BLAST database.
use super::mask_reader::CMaskReader;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::CSeq_entry;
use crate::objtools::blast::seqdb_reader::seqdb::{CSeqDB, ESeqType};

pub struct CMaskBDBReader {
    /// Object to read the BLAST database
    seqdb_: CSeqDB,
    /// Ordinal ID of the current sequence
    oid_: i32,
}

impl CMaskBDBReader {
    /// `is_nucl` is true by default in the original
    pub fn new(dbname: &string, is_nucl: bool) -> Result<Self, CException> {
        Ok(CMaskBDBReader { seqdb_: CSeqDB::new(dbname, if is_nucl { ESeqType::eNucleotide } else { ESeqType::eProtein }, None, None)?, oid_: 0 })
    }
}

impl CMaskReader for CMaskBDBReader {
    fn get_next_sequence(&mut self) -> Result<Option<CSeq_entry>, CException> {
        if self.oid_ < self.seqdb_.get_num_oids() {
            let oid = self.oid_;
            self.oid_ += 1;
            let seq = self.seqdb_.get_bioseq(oid, 0, None)?;
            return Ok(Some(seq.map_or_else(CSeq_entry::default, |seq| CSeq_entry::e_Seq(seq.into()))));
        }
        Ok(None)
    }
}
