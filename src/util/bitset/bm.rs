//! util/bitset: stands in for the BitMagic library (`bm::bvector`), a compressed set of numbers.
//! This one keeps sorted intervals; only what BLAST calls is here.
use std::collections::BTreeMap;

#[derive(Debug, Clone, Default)]
pub struct bvector {
    /// First number of each interval -> its last one. Intervals neither touch nor overlap.
    m_ranges: BTreeMap<u32, u32>,
}

impl bvector {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn get_bit(&self, n: u32) -> bool {
        self.m_ranges.range(..=n).next_back().is_some_and(|(_, &last)| n <= last)
    }

    pub fn any(&self) -> bool {
        !self.m_ranges.is_empty()
    }

    pub fn count(&self) -> u64 {
        self.m_ranges.iter().map(|(a, b)| (b - a) as u64 + 1).sum()
    }

    /// Sets the bits from `left` to `right`, both included.
    pub fn set_range(&mut self, left: u32, right: u32) {
        let (mut left, mut right) = (left.min(right), left.max(right));
        if let Some((&a, &b)) = self.m_ranges.range(..=left).next_back()
            && b as u64 + 1 >= left as u64
        {
            left = a;
            right = right.max(b);
        }
        while let Some((&a, &b)) = self.m_ranges.range(left..=right.saturating_add(1)).next() {
            self.m_ranges.remove(&a);
            right = right.max(b);
        }
        self.m_ranges.insert(left, right);
    }

    pub fn clear_range(&mut self, left: u32, right: u32) {
        let (left, right) = (left.min(right), left.max(right));
        if let Some((&a, &b)) = self.m_ranges.range(..left).next_back()
            && b >= left
        {
            self.m_ranges.insert(a, left - 1);
            if b > right {
                self.m_ranges.insert(right + 1, b);
            }
        }
        while let Some((&a, &b)) = self.m_ranges.range(left..=right).next() {
            self.m_ranges.remove(&a);
            if b > right {
                self.m_ranges.insert(right + 1, b);
            }
        }
    }
}
