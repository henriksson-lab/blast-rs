//! objtools/blast/seqdb_reader/seqdbexpert: functions for programs that work with the inside of
//! databases.
//!
//! The original derives `CSeqDBExpert` from `CSeqDB` and adds methods but no data, so here they
//! are methods of the same type. `Verify`, which does nothing, is left out.
use super::seqdb::CSeqDB;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::TGi;

pub type CSeqDBExpert = CSeqDB;

impl CSeqDB {
    /// Get raw sequence and ambiguity data.
    pub fn get_raw_seq_and_ambig(&self, oid: i32, buf: Option<&mut *const u8>, seq_length: Option<&mut i32>, ambig_length: Option<&mut i32>) -> Result<(), CException> {
        self.m_impl.get_raw_seq_and_ambig(oid, buf, seq_length, ambig_length)
    }

    /// Get GI bounds.
    pub fn get_gi_bounds(&self, low_id: Option<&mut TGi>, high_id: Option<&mut TGi>, count: Option<&mut i32>) -> Result<(), CException> {
        self.m_impl.get_gi_bounds(low_id, high_id, count)
    }

    /// Get PIG bounds.
    pub fn get_pig_bounds(&self, low_id: Option<&mut i32>, high_id: Option<&mut i32>, count: Option<&mut i32>) -> Result<(), CException> {
        self.m_impl.get_pig_bounds(low_id, high_id, count)
    }

    /// Get string bounds.
    pub fn get_string_bounds(&self, low_id: Option<&mut string>, high_id: Option<&mut string>, count: Option<&mut i32>) -> Result<(), CException> {
        self.m_impl.get_string_bounds(low_id, high_id, count)
    }

    /// Get the sequence hash for a given OID.
    pub fn get_sequence_hash(&self, oid: i32) -> Result<u32, CException> {
        self.m_impl.get_sequence_hash(oid)
    }

    /// Get the OIDs for a given sequence hash.
    pub fn hash_to_oids(&self, hash: u32, oids: &mut Vec<i32>) -> Result<(), CException> {
        self.m_impl.hash_to_oids(hash, oids)
    }
}
