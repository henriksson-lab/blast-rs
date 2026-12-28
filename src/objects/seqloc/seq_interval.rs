//! objects/seqloc/Seq_interval
//!
//! Left out, as BLAST never calls them: the methods for partial and truncated ends.
use super::*;
use crate::objects::TSeqPos;

impl CSeq_interval {
    pub fn new(id: &CSeq_id, from: TSeqPos, to: TSeqPos, strand: ENa_strand) -> Self {
        let strand = if strand != eNa_strand_unknown { Some(strand) } else { None };
        CSeq_interval { from, to, strand, id: id.clone(), ..Default::default() }
    }

    /// Return the length of the interval
    pub fn get_length(&self) -> TSeqPos {
        if self.to >= self.from { (self.to - self.from).wrapping_add(1) } else { 0 }
    }

    fn x_is_minus_strand(&self) -> bool {
        self.strand.is_some_and(is_reverse)
    }

    pub fn get_start(&self, ext: ESeqLocExtremes) -> TSeqPos {
        if ext == eExtreme_Biological && self.x_is_minus_strand() { self.to } else { self.from }
    }

    pub fn get_stop(&self, ext: ESeqLocExtremes) -> TSeqPos {
        if ext == eExtreme_Biological && self.x_is_minus_strand() { self.from } else { self.to }
    }

    /// Flip the strand (e.g. plus to minus)
    pub fn flip_strand(&mut self) {
        self.strand = Some(self.strand.map_or(eNa_strand_minus, reverse));
    }
}
