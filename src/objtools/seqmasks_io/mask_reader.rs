//! objtools/seqmasks_io/mask_reader: the base of the readers of sequences to mask.
use crate::corelib::ncbiexpt::CException;
use crate::objects::CSeq_entry;

/// `CMaskReader::Exception`
pub struct Exception;

impl Exception {
    /// Bad stream
    pub const eBadStream: i32 = 0;
}

pub trait CMaskReader {
    /// Read the next sequence from the source stream; nothing at the end
    fn get_next_sequence(&mut self) -> Result<Option<CSeq_entry>, CException>;
}
