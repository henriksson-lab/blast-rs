//! objects/seqloc/Seq_interval
//!
//! Left out, as BLAST never calls them: the methods for truncated ends.
use super::*;
use crate::objects::TSeqPos;
use crate::objects::general::CInt_fuzz;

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

    /// Is the start of this interval partial?
    pub fn is_partial_start(&self, ext: ESeqLocExtremes) -> bool {
        if ext == eExtreme_Biological && self.x_is_minus_strand() {
            matches!(self.fuzz_to, Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt)))
        } else {
            matches!(self.fuzz_from, Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt)))
        }
    }

    pub fn is_partial_stop(&self, ext: ESeqLocExtremes) -> bool {
        if ext == eExtreme_Biological && self.x_is_minus_strand() {
            matches!(self.fuzz_from, Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt)))
        } else {
            matches!(self.fuzz_to, Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt)))
        }
    }

    /// set / remove e_Lim fuzz on left (5') or right (3') end
    pub fn set_partial_start(&mut self, val: bool, ext: ESeqLocExtremes) {
        if val != self.is_partial_start(ext) {
            if ext == eExtreme_Biological && self.x_is_minus_strand() {
                self.fuzz_to = val.then_some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt));
            } else {
                self.fuzz_from = val.then_some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt));
            }
        }
    }

    pub fn set_partial_stop(&mut self, val: bool, ext: ESeqLocExtremes) {
        if val != self.is_partial_stop(ext) {
            if ext == eExtreme_Biological && self.x_is_minus_strand() {
                self.fuzz_from = val.then_some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt));
            } else {
                self.fuzz_to = val.then_some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt));
            }
        }
    }

    /// Flip the strand (e.g. plus to minus)
    pub fn flip_strand(&mut self) {
        self.strand = Some(self.strand.map_or(eNa_strand_minus, reverse));
    }
}
