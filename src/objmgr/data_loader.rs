//! objmgr/data_loader: a source of sequences that are loaded when they are asked for.
//!
//! Only the methods BLAST's own loaders (local and remote BLAST databases) implement.
use super::seq_map::{CChunk, kInvalidSeqPos};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use std::sync::Arc;

/// A loaded entry; what BLAST's loaders put in a `CTSE_Info`.
pub struct SLoadedTSE {
    pub entry: Arc<CSeq_entry>,
    /// The parts of the sequence, in order, if it is loaded later.
    pub chunks: Vec<Arc<CChunk>>,
}

pub trait CDataLoader: Send + Sync {
    fn get_name(&self) -> string;

    /// `GetRecords(idh, eBioseqCore)`
    fn get_records(&self, idh: &CSeq_id) -> Result<Option<SLoadedTSE>, CException>;

    /// Whether to use `get_blobs` for several sequences, and to load parts of sequences together. For others there is no
    /// difference to loading each when it is needed.
    fn loads_in_batches(&self) -> bool {
        false
    }

    /// `GetBlobs`: the entries for all ids
    fn get_blobs(&self, ids: &[CSeq_id]) -> Result<Vec<Option<SLoadedTSE>>, CException> {
        ids.iter().map(|idh| self.get_records(idh)).collect()
    }

    fn get_sequence_length(&self, idh: &CSeq_id) -> Result<TSeqPos, CException> {
        let _ = idh;
        Ok(kInvalidSeqPos)
    }

    fn get_tax_id(&self, idh: &CSeq_id) -> Result<TTaxId, CException>;

    fn get_sequence_type(&self, idh: &CSeq_id) -> Result<CSeq_inst_EMol, CException>;
}
