//! objmgr/handle_range: ranges of a location on one sequence.
use crate::objects::*;
use crate::util::range::TSeqRange;

type TRange = TSeqRange;

/// `ETotalRangeFlags`: Get the range including all ranges in the list (with any strand)
pub type TTotalRangeFlags = u32;
pub const eStrandPlus: TTotalRangeFlags = 1 << 0;
pub const eStrandMinus: TTotalRangeFlags = 1 << 1;
pub const eStrandAny: TTotalRangeFlags = eStrandPlus | eStrandMinus;

#[derive(Clone)]
pub struct CHandleRange {
    m_Ranges: Vec<(TRange, ENa_strand)>,
    m_TotalRanges_plus: TRange,
    m_TotalRanges_minus: TRange,
    m_IsCircular: bool,
    m_IsSingleStrand: bool,
    pub(super) m_MoreBefore: bool,
    pub(super) m_MoreAfter: bool,
}

impl Default for CHandleRange {
    fn default() -> Self {
        CHandleRange {
            m_Ranges: vec![],
            m_TotalRanges_plus: TRange::get_empty(),
            m_TotalRanges_minus: TRange::get_empty(),
            m_IsCircular: false,
            m_IsSingleStrand: true,
            m_MoreBefore: false,
            m_MoreAfter: false,
        }
    }
}

fn x_includes_plus(strand: ENa_strand) -> bool {
    // Anything but "minus" includes "plus"
    strand != eNa_strand_minus
}

fn x_includes_minus(strand: ENa_strand) -> bool {
    strand == eNa_strand_unknown || strand == eNa_strand_minus || strand == eNa_strand_both || strand == eNa_strand_both_rev
}

fn x_intersecting_strands(str1: ENa_strand, str2: ENa_strand) -> bool {
    str1 == eNa_strand_unknown // str1 includes anything
        || str2 == eNa_strand_unknown // str2 includes anything
        || str1 == str2 // accept only equal strands
    //### Not sure about "eNa_strand_both includes eNa_strand_plus" etc.
}

impl CHandleRange {
    /// Trim src with filter range
    pub fn from_filter(src: &CHandleRange, filter: &TRange) -> Self {
        let mut ret = CHandleRange::default();
        for (range, strand) in &src.m_Ranges {
            if range.intersecting_with(filter) {
                ret.add_range(range.intersection_with(filter), *strand);
            }
        }
        ret
    }

    pub fn empty(&self) -> bool {
        self.m_Ranges.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, (TRange, ENa_strand)> {
        self.m_Ranges.iter()
    }

    pub fn is_multipart(&self) -> bool {
        self.m_IsCircular || !self.m_IsSingleStrand
    }

    pub fn is_circular(&self) -> bool {
        self.m_IsCircular
    }

    pub fn is_single_strand(&self) -> bool {
        self.m_IsSingleStrand
    }

    /// Return strands flag
    pub fn get_strands_flag(&self) -> TTotalRangeFlags {
        let mut ret = 0;
        let Some(&(_, front)) = self.m_Ranges.first() else { return ret };
        if !self.m_IsCircular {
            if !self.m_TotalRanges_plus.empty() || x_includes_plus(front) {
                ret |= eStrandPlus;
            }
            if !self.m_TotalRanges_minus.empty() || x_includes_minus(front) {
                ret |= eStrandMinus;
            }
        } else {
            if x_includes_plus(front) {
                ret |= eStrandPlus;
            }
            if x_includes_minus(front) {
                ret |= eStrandMinus;
            }
        }
        ret
    }

    /// Add a new range
    pub fn add_range(&mut self, range: TRange, strand: ENa_strand) {
        self.add_range_ex(range, strand, false, false, false);
    }

    pub fn add_range_ex(&mut self, range: TRange, strand: ENa_strand, more_before: bool, more_after: bool, circular_rna: bool) {
        if let Some(&(_, front)) = self.m_Ranges.first()
            && self.m_IsSingleStrand
        {
            if strand != front {
                // Different strands, the location can not be circular
                if self.m_IsCircular {
                    // Reorganize total ranges by strand
                    let mut total_range = self.m_TotalRanges_plus;
                    total_range.combine_with(&self.m_TotalRanges_minus);
                    self.m_TotalRanges_plus = if x_includes_plus(front) { total_range } else { TRange::get_empty() };
                    self.m_TotalRanges_minus = if x_includes_minus(front) { total_range } else { TRange::get_empty() };
                    self.m_IsCircular = false;
                }
                self.m_IsSingleStrand = false;
            } else if !self.m_IsCircular && !circular_rna {
                // Same strand, but location may become circular
                // compare with last non-empty range
                if let Some((last, _)) = self.m_Ranges.iter().rev().find(|x| !x.0.empty()) {
                    self.m_IsCircular = if x_includes_plus(strand) { range.get_from() < last.get_from() } else { range.get_from() > last.get_from() };
                }
                if self.m_IsCircular {
                    // Reorganize total ranges. First part (everything already collected) goes to m_TotalRanges_plus,
                    // second part (all new ranges) will go to m_TotalRanges_minus.
                    let minus = self.m_TotalRanges_minus;
                    self.m_TotalRanges_plus.combine_with(&minus);
                    self.m_TotalRanges_minus = TRange::get_empty();
                } else if more_after {
                    self.m_MoreAfter = true;
                }
            }
        } else {
            if more_before {
                self.m_MoreBefore = true;
            }
            if more_after {
                self.m_MoreAfter = true;
            }
        }
        self.m_Ranges.push((range, strand));
        if !self.m_IsCircular {
            // Regular location
            if x_includes_plus(strand) {
                self.m_TotalRanges_plus.combine_with(&range);
            }
            if x_includes_minus(strand) {
                self.m_TotalRanges_minus.combine_with(&range);
            }
        } else {
            // Circular location, second part
            self.m_TotalRanges_minus.combine_with(&range);
        }
    }

    pub fn add_ranges(&mut self, hr: &CHandleRange) {
        for (range, strand) in &hr.m_Ranges {
            self.add_range(*range, *strand);
        }
    }

    /// Check if the two sets of ranges do intersect by total range
    pub fn intersecting_with_total_range(&self, hr: &CHandleRange) -> bool {
        self.is_circular()
            || hr.is_circular()
            || self.m_TotalRanges_plus.intersecting_with(&hr.m_TotalRanges_plus)
            || self.m_TotalRanges_minus.intersecting_with(&hr.m_TotalRanges_minus)
    }

    /// Check if the two sets of ranges do intersect by individual subranges
    pub fn intersecting_with_subranges(&self, hr: &CHandleRange) -> bool {
        self.m_Ranges.iter().any(|(r1, s1)| hr.m_Ranges.iter().any(|(r2, s2)| r1.intersecting_with(r2) && x_intersecting_strands(*s1, *s2)))
    }

    /// Check if the two sets of ranges do intersect
    pub fn intersecting_with(&self, hr: &CHandleRange) -> bool {
        self.intersecting_with_total_range(hr) && self.intersecting_with_subranges(hr)
    }

    /// Check if the two sets of ranges do intersect ignoring strands
    pub fn intersecting_with_no_strand(&self, hr: &CHandleRange) -> bool {
        self.get_overlapping_range(eStrandAny).intersecting_with(&hr.get_overlapping_range(eStrandAny))
            && self.m_Ranges.iter().any(|(r1, _)| hr.m_Ranges.iter().any(|(r2, _)| r1.intersecting_with(r2)))
    }

    /// `IntersectingWith(range, strand)`
    pub fn intersecting_with_range(&self, range: &TRange, strand: ENa_strand) -> bool {
        !range.empty() && self.m_Ranges.iter().any(|(r, s)| range.intersecting_with(r) && x_intersecting_strands(strand, *s))
    }

    fn x_front_is_reverse(&self) -> bool {
        is_reverse(self.m_Ranges[0].1)
    }

    /// Leftmost point of the total range ragardless of strand
    pub fn get_left(&self) -> TSeqPos {
        if !self.m_IsCircular {
            // Since empty ranges have extremely large 'from' coordinate it's
            // ok to simply return min of 'from' coordinates.
            return self.m_TotalRanges_plus.get_from().min(self.m_TotalRanges_minus.get_from());
        }
        if self.x_front_is_reverse() { self.m_TotalRanges_minus.get_from() } else { self.m_TotalRanges_plus.get_from() }
    }

    pub fn get_right(&self) -> TSeqPos {
        if !self.m_IsCircular {
            // A bit more logic is required to check empty ranges.
            return if self.m_TotalRanges_minus.empty() {
                self.m_TotalRanges_plus.get_to()
            } else if self.m_TotalRanges_plus.empty() {
                self.m_TotalRanges_minus.get_to()
            } else {
                self.m_TotalRanges_plus.get_to().max(self.m_TotalRanges_minus.get_to())
            };
        }
        if self.x_front_is_reverse() { self.m_TotalRanges_plus.get_to() } else { self.m_TotalRanges_minus.get_to() }
    }

    pub fn get_overlapping_range(&self, flags: TTotalRangeFlags) -> TRange {
        let mut ret = TRange::get_empty();
        if self.m_IsCircular {
            let circular_strand = if self.x_front_is_reverse() { eStrandMinus } else { eStrandPlus };
            if flags & circular_strand != 0 {
                ret = TRange::get_whole();
            }
            return ret;
        }
        if flags & eStrandPlus != 0 {
            // == eCircularStart
            ret.combine_with(&self.m_TotalRanges_plus);
        }
        if flags & eStrandMinus != 0 {
            // == eCircularEnd
            ret.combine_with(&self.m_TotalRanges_minus);
        }
        if self.m_IsSingleStrand
            && (self.m_MoreBefore || self.m_MoreAfter)
            && let Some(&(_, front)) = self.m_Ranges.first()
        {
            if x_includes_plus(front) {
                if flags & eStrandPlus != 0 || x_includes_minus(front) {
                    if self.m_MoreBefore {
                        ret.set_from(TRange::get_whole_from());
                    }
                    if self.m_MoreAfter {
                        ret.set_to(TRange::get_whole_to());
                    }
                }
            } else if flags & eStrandMinus != 0 {
                if self.m_MoreAfter {
                    ret.set_from(TRange::get_whole_from());
                }
                if self.m_MoreBefore {
                    ret.set_to(TRange::get_whole_to());
                }
            }
        }
        ret
    }

    /// Return first part of a circular location up to origin. Valid only when is_circular() returns true
    pub fn get_circular_range_start(&self, include_origin: bool) -> TRange {
        debug_assert!(self.m_IsCircular);
        let mut ret = self.m_TotalRanges_plus;
        if include_origin {
            // Adjust start/stop to include cut point
            if !self.x_front_is_reverse() {
                // Include end
                ret.set_to(TRange::get_whole_to());
            } else {
                // Include start
                ret.set_from(TRange::get_whole_from());
            }
        }
        ret
    }

    /// Return second part of a circular location starting from origin
    pub fn get_circular_range_end(&self, include_origin: bool) -> TRange {
        debug_assert!(self.m_IsCircular);
        let mut ret = self.m_TotalRanges_minus;
        if include_origin {
            // Adjust start/stop to include cut point
            if !self.x_front_is_reverse() {
                // Include end
                ret.set_from(TRange::get_whole_from());
            } else {
                // Include start
                ret.set_to(TRange::get_whole_to());
            }
        }
        ret
    }

    /// `GetOverlappingRange(const TRange&)`: filter the list through 'range' argument
    pub fn get_overlapping_range_in(&self, range: &TRange) -> TRange {
        let mut ret = TRange::get_empty();
        if !range.empty() {
            for (it, _) in &self.m_Ranges {
                ret.combine_with(&it.intersection_with(range));
            }
        }
        ret
    }

    /// return true if there is a gap between some intervals
    pub fn has_gaps(&self) -> bool {
        self.m_Ranges.len() > 1 || self.m_MoreBefore || self.m_MoreAfter
    }
}
