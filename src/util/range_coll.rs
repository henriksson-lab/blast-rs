//! util/range_coll: a sorted collection of ranges that don't overlap or touch.
//!
//! Left out, as BLAST never calls them: `IntersectWith`, `DivideAfter`, `Contains`, `find`.
use super::range::{CRange, SPositionTraits};

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CRangeCollection<Position> {
    m_vRanges: Vec<CRange<Position>>,
}

impl<P> std::ops::Deref for CRangeCollection<P> {
    type Target = [CRange<P>];
    fn deref(&self) -> &[CRange<P>] {
        &self.m_vRanges
    }
}

impl<P: SPositionTraits> CRangeCollection<P> {
    pub fn new(r: CRange<P>) -> Self {
        CRangeCollection { m_vRanges: vec![r] }
    }

    pub fn clear(&mut self) {
        self.m_vRanges.clear();
    }

    /// Returns total length covered by ranges in this collection, i.e. sum of lengths of ranges
    pub fn get_covered_length(&self) -> P {
        self.m_vRanges.iter().fold(P::from_bool(false), |length, it| length.wrapping_add(it.get_length()))
    }

    /// `lower_bound` with `PRangeLessPos`, from `first`
    fn x_lower_bound(&self, first: usize, pos: P) -> usize {
        first + self.m_vRanges[first..].partition_point(|r| r.get_to_open() <= pos)
    }

    /// `operator +=(const TRange&)`
    pub fn combine_with(&mut self, r: &CRange<P>) -> &mut Self {
        let one = P::from_bool(true);
        let mut pos_from = r.get_from();
        let pos_to_open = r.get_to_open();
        if pos_from == CRange::<P>::get_whole_from() {
            pos_from = pos_from.wrapping_add(one); // Prevent overflow
        }

        let it_begin_m = self.x_lower_bound(0, pos_from.wrapping_sub(one)); /* -1 for abutting ranges */
        if it_begin_m != self.len() && self[it_begin_m].get_from() <= pos_to_open {
            // intersection
            let mut it_end_m = self.x_lower_bound(it_begin_m, pos_to_open);
            self.m_vRanges[it_begin_m].combine_with(r);
            if it_end_m != self.len() && self[it_end_m].get_from() <= pos_to_open {
                // subject to merge
                let to_open = self[it_end_m].get_to_open();
                self.m_vRanges[it_begin_m].set_to_open(to_open);
                it_end_m += 1; // including it into erased set
            }
            // `erase` with the end before the beginning would be undefined in the original; it can't happen,
            // as the first range ends after pos_to_open only if it_end_m is that range, which is then merged.
            self.m_vRanges.drain(it_begin_m + 1..it_end_m.max(it_begin_m + 1));
        } else {
            self.m_vRanges.insert(it_begin_m, *r);
        }
        self
    }

    /// `operator -=(const TRange&)`
    pub fn subtract(&mut self, r: &CRange<P>) -> &mut Self {
        let pos_from = r.get_from();
        let pos_to_open = r.get_to_open();

        let mut it_begin_e = self.x_lower_bound(0, pos_from);
        if it_begin_e != self.len() {
            // possible intersection
            let first = self[it_begin_e];
            if first.get_from() < pos_from && first.get_to_open() > pos_to_open {
                // it contains our range, split it in two
                self.m_vRanges.insert(it_begin_e, first);
                self.m_vRanges[it_begin_e].set_to_open(pos_from);
                self.m_vRanges[it_begin_e + 1].set_from(pos_to_open);
            } else {
                if first.get_from() < pos_from {
                    // cut this segement, but don't erase
                    self.m_vRanges[it_begin_e].set_to_open(pos_from);
                    it_begin_e += 1;
                }
                let it_end_e = self.x_lower_bound(it_begin_e, pos_to_open);
                if it_end_e != self.len() && self[it_end_e].get_from() < pos_to_open {
                    self.m_vRanges[it_end_e].set_from(pos_to_open); // truncate
                }
                self.m_vRanges.drain(it_begin_e..it_end_e);
            }
        }
        self
    }

    /// `operator +=(const CRangeCollection&)`
    pub fn combine_with_coll(&mut self, c: &Self) -> &mut Self {
        for it in c.iter() {
            self.combine_with(it);
        }
        self
    }

    /// `Subtract(const CRangeCollection&)`
    pub fn subtract_coll(&mut self, c: &Self) -> &mut Self {
        for it in c.iter() {
            self.subtract(it);
        }
        self
    }
}
