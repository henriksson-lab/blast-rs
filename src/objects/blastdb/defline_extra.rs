//! objects/blastdb/defline_extra: definitions that belong to the data in BLAST databases.
use super::blastdb_::*;
use crate::objects::TSeqPos;

/// Masked regions of one sequence made by one algorithm
#[derive(Clone, Debug)]
pub struct SBlastDbMaskData {
    /// Identifies the algorithm used.
    pub algorithm_id: i32,
    /// Start and end offsets of the filtered area.
    pub offsets: Vec<(TSeqPos, TSeqPos)>,
}

impl Default for SBlastDbMaskData {
    fn default() -> Self {
        SBlastDbMaskData { algorithm_id: eBlast_filter_program_not_set as i32, offsets: Vec::new() }
    }
}

impl SBlastDbMaskData {
    /// Determines whether this object contains no offsets
    pub fn empty(&self) -> bool {
        self.offsets.is_empty()
    }
}
