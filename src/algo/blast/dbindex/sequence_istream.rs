//! algo/blast/dbindex/sequence_istream: the interface to where the sequences of an index come from.
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::{CSeq_entry, CSeq_loc};
use std::sync::Arc;

/// Type used to represent a set of masked intervals of a sequence.
pub type TMask = Vec<Arc<CSeq_loc>>;

/// Type representing the information about a sequence.
#[derive(Clone, Default)]
pub struct CSeqData {
    /// object containing the sequence data
    pub seq_entry_: Option<Arc<CSeq_entry>>,
    /// masked intervals
    pub mask_locs_: TMask,
}

impl CSeqData {
    /// `operator bool()`: whether there is a sequence
    pub fn is_set(&self) -> bool {
        self.seq_entry_.is_some()
    }
}

/// Some exceptions that sequence streams can throw. The texts of the codes: "stream operation is not supported",
/// "I/O error", "database parameter error".
pub struct CSequenceIStream_Exception;
impl CSequenceIStream_Exception {
    /// operation is not supported
    pub const eOpNotSupported: i32 = 0;
    /// I/O error
    pub const eIO: i32 = 1;
    /// database parameter error
    pub const eParam: i32 = 2;
}

pub type TSeqData = CSeqData;
/// type to represent stream position
pub type TStreamPos = u32;

/// Abstract interface to get sequence data
pub trait CSequenceIStream {
    /// Read the next sequence from the stream. The result has no sequence if there is none.
    fn next(&mut self) -> Result<TSeqData, CException>;

    /// Roll back to the start of the last read sequence.
    fn putback(&mut self);
}
