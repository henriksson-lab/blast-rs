//! objtools/data_loaders/blastdb/blastdb_adapter.hpp: where the sequences of the loader come from.
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objtools::blast::seqdb_reader::seqdb::ESeqType;

/// Sequences of up to this length are loaded at once.
pub const kFastSequenceLoadSize: TSeqPos = 1024;
/// If a sequence is longer than kFastSequenceLoadSize, it will be "split" into chunks of this size
pub const kSequenceSliceSize: TSeqPos = 65536;
/// Slice size used by the remote BLAST database data loader
pub const kRmtSequenceSliceSize: TSeqPos = kSequenceSliceSize * 2;
/// Growth factor for slices, if they have no fixed size
pub const kSliceGrowthFactor: TSeqPos = 2;

/// Interface that provides a common interface to retrieve sequence data from local vs. remote BLAST
/// databases.
pub trait IBlastDbAdapter: Send + Sync {
    /// Returns the molecule type of the sequences represented by this object
    fn get_sequence_type(&self) -> Result<ESeqType, CException>;
    /// Get the length of the sequence indicated by oid
    fn get_seq_length(&self, oid: i32) -> Result<i32, CException>;
    /// Get the list of Seq-ids for the sequence indicated by oid
    fn get_seq_ids(&self, oid: i32) -> Result<Vec<CSeq_id>, CException>;
    /// Get a CBioseq for the requested oid, without sequence data or length.
    /// `target_gi`/`target_id`: if set, the deflines of it come first
    fn get_bioseq_no_data(&self, oid: i32, target_gi: TGi, target_id: Option<&CSeq_id>) -> Result<Option<CBioseq>, CException>;
    /// Get the sequence data for a sequence; `begin` and `end` 0 for all of it. The data is in
    /// ncbistdaa for proteins, else ncbi4na.
    fn get_sequence(&self, oid: i32, begin: i32, end: i32) -> Result<CSeq_data, CException>;
    /// The data of several parts of sequences, each given by oid, begin and end
    fn get_sequence_batch(&self, ranges: &[(i32, i32, i32)]) -> Result<Vec<CSeq_data>, CException> {
        ranges.iter().map(|&(oid, begin, end)| self.get_sequence(oid, begin, end)).collect()
    }
    /// Whether it is better to ask for several sequences at once
    fn loads_in_batches(&self) -> bool {
        false
    }
    /// Find a Seq-id in the database and get an oid if found.
    fn seqid_to_oid(&self, id: &CSeq_id, oid: &mut i32) -> Result<bool, CException>;
    /// Retrieve the taxonomy ID for the requested sequence identifier
    fn get_tax_id(&self, _id: &CSeq_id) -> Result<TTaxId, CException> {
        Ok(INVALID_TAX_ID)
    }
}
