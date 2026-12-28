//! objects/seqloc/Seq_point, Packed_seqpnt, Seq_bond: locations made of points.
//!
//! Left out, as BLAST never calls them: the methods for partial and truncated ends.
use super::*;
use crate::objects::TSeqPos;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

impl CSeq_point {
    pub fn new(id: &CSeq_id, point: TSeqPos, strand: ENa_strand) -> Self {
        let strand = if strand != eNa_strand_unknown { Some(strand) } else { None };
        CSeq_point { point, strand, id: id.clone(), ..Default::default() }
    }

    pub fn flip_strand(&mut self) {
        self.strand = Some(self.strand.map_or(eNa_strand_minus, reverse));
    }
}

impl CPacked_seqpnt {
    fn x_is_minus_strand(&self) -> bool {
        self.strand.is_some_and(is_reverse)
    }

    pub fn get_start(&self, ext: ESeqLocExtremes) -> TSeqPos {
        let p = if ext == eExtreme_Positional && self.x_is_minus_strand() { self.points.last() } else { self.points.first() };
        p.copied().unwrap_or(kInvalidSeqPos)
    }

    pub fn get_stop(&self, ext: ESeqLocExtremes) -> TSeqPos {
        let p = if ext == eExtreme_Positional && self.x_is_minus_strand() { self.points.first() } else { self.points.last() };
        p.copied().unwrap_or(kInvalidSeqPos)
    }

    pub fn flip_strand(&mut self) {
        self.strand = Some(self.strand.map_or(eNa_strand_minus, reverse));
    }
}

impl CSeq_bond {
    pub fn get_start(&self, _ext: ESeqLocExtremes) -> TSeqPos {
        self.b.as_ref().map_or(self.a.point, |b| b.point.min(self.a.point))
    }

    pub fn get_stop(&self, _ext: ESeqLocExtremes) -> TSeqPos {
        self.b.as_ref().map_or(self.a.point, |b| b.point.max(self.a.point))
    }

    pub fn is_set_strand(&self, flag: EIsSetStrand) -> bool {
        let b = self.b.as_ref().is_some_and(|b| b.strand.is_some());
        match flag {
            eIsSetStrand_Any => self.a.strand.is_some() || b,
            eIsSetStrand_All => self.a.strand.is_some() && b,
        }
    }

    pub fn get_strand(&self) -> ENa_strand {
        let mut a_strand = self.a.strand.unwrap_or(eNa_strand_unknown);
        let mut b_strand = self.b.as_ref().and_then(|b| b.strand).unwrap_or(eNa_strand_unknown);
        if a_strand == eNa_strand_unknown && b_strand != eNa_strand_unknown {
            a_strand = b_strand;
        } else if a_strand != eNa_strand_unknown && b_strand == eNa_strand_unknown {
            b_strand = a_strand;
        }
        if a_strand != b_strand { eNa_strand_other } else { a_strand }
    }
}
