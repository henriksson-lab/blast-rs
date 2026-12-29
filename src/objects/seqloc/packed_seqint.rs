//! objects/seqloc/Packed_seqint
//!
//! Left out, as BLAST never calls them: the methods for truncated ends.
use super::seq_id::e_YES;
use super::*;
use crate::objects::TSeqPos;
use crate::util::range::TSeqRange;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

impl CPacked_seqint {
    pub fn new(id: &CSeq_id, ivals: &[TSeqRange], strand: ENa_strand) -> Self {
        let mut r = CPacked_seqint::default();
        for ival in ivals {
            r.add_interval(id, ival.get_from(), ival.get_to(), strand);
        }
        r
    }

    /// Returns length, in residues, of Packed_seqint == sum(interval lengths)
    pub fn get_length(&self) -> TSeqPos {
        self.0.iter().map(|i| i.get_length()).fold(0, TSeqPos::wrapping_add)
    }

    fn get_start_int(&self, ext: ESeqLocExtremes) -> &CSeq_interval {
        &self.0[if ext == eExtreme_Positional && self.is_reverse_strand() { self.0.len() - 1 } else { 0 }]
    }

    fn get_stop_int(&self, ext: ESeqLocExtremes) -> &CSeq_interval {
        &self.0[if ext == eExtreme_Positional && self.is_reverse_strand() { 0 } else { self.0.len() - 1 }]
    }

    pub fn is_partial_start(&self, ext: ESeqLocExtremes) -> bool {
        !self.0.is_empty() && self.get_start_int(ext).is_partial_start(ext)
    }

    pub fn is_partial_stop(&self, ext: ESeqLocExtremes) -> bool {
        !self.0.is_empty() && self.get_stop_int(ext).is_partial_stop(ext)
    }

    pub fn set_partial_start(&mut self, val: bool, ext: ESeqLocExtremes) {
        if !self.0.is_empty() {
            let i = if ext == eExtreme_Positional && self.is_reverse_strand() { self.0.len() - 1 } else { 0 };
            self.0[i].set_partial_start(val, ext);
        }
    }

    pub fn set_partial_stop(&mut self, val: bool, ext: ESeqLocExtremes) {
        if !self.0.is_empty() {
            let i = if ext == eExtreme_Positional && self.is_reverse_strand() { 0 } else { self.0.len() - 1 };
            self.0[i].set_partial_stop(val, ext);
        }
    }

    pub fn is_set_strand(&self, flag: EIsSetStrand) -> bool {
        match flag {
            eIsSetStrand_Any => self.0.iter().any(|i| i.strand.is_some()),
            eIsSetStrand_All => self.0.iter().all(|i| i.strand.is_some()),
        }
    }

    /// Get strand of the first interval, or `eNa_strand_other` if they differ in strand or id
    pub fn get_strand(&self) -> ENa_strand {
        let mut strand = eNa_strand_unknown;
        let mut strand_set = false;
        for i in &self.0 {
            if i.id.compare(&self.0[0].id) != e_YES && !std::ptr::eq(i, &self.0[0]) {
                return eNa_strand_other;
            }
            let istrand = i.strand.unwrap_or(eNa_strand_unknown);
            if strand == eNa_strand_unknown && istrand == eNa_strand_plus {
                strand = istrand;
                strand_set = true;
            } else if strand == eNa_strand_plus && istrand == eNa_strand_unknown {
                // do nothing
            } else if !strand_set {
                strand = istrand;
                strand_set = true;
            } else if istrand != strand {
                return eNa_strand_other;
            }
        }
        strand
    }

    pub fn is_reverse_strand(&self) -> bool {
        is_reverse(self.get_strand())
    }

    /// Return start and stop positions of the seq-interval.
    pub fn get_start(&self, ext: ESeqLocExtremes) -> TSeqPos {
        if self.0.is_empty() { kInvalidSeqPos } else { self.get_start_int(ext).get_start(ext) }
    }

    pub fn get_stop(&self, ext: ESeqLocExtremes) -> TSeqPos {
        if self.0.is_empty() { kInvalidSeqPos } else { self.get_stop_int(ext).get_stop(ext) }
    }

    pub fn add_interval(&mut self, id: &CSeq_id, from: TSeqPos, to: TSeqPos, strand: ENa_strand) {
        self.0.push(CSeq_interval::new(id, from, to, strand));
    }

    pub fn add_intervals(&mut self, ivals: &[CSeq_interval]) {
        self.0.extend_from_slice(ivals);
    }

    pub fn set_strand(&mut self, strand: ENa_strand) {
        self.0.iter_mut().for_each(|i| i.strand = Some(strand));
    }

    pub fn reset_strand(&mut self) {
        self.0.iter_mut().for_each(|i| i.strand = None);
    }

    pub fn flip_strand(&mut self) {
        self.0.iter_mut().for_each(|i| i.flip_strand());
    }
}
