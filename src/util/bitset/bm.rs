//! util/bitset: stands in for the BitMagic library (`bm::bvector`), a compressed set of numbers.
//! This one keeps sorted intervals; only what BLAST calls is here.
//
// The original's notice:
//
// BitMagic Library License
//
// Copyright(c) 2002-2019 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
// http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Rewritten in Rust for blast-rs, with only what BLAST uses.
use std::collections::BTreeMap;

#[derive(Debug, Clone)]
pub struct bvector {
    /// First number of each interval -> its last one. Intervals neither touch nor overlap.
    m_ranges: BTreeMap<u32, u32>,
    size_: u32,
}

const id_max: u32 = 0xFFFFFFFF;

impl Default for bvector {
    fn default() -> Self {
        Self::with_size(id_max)
    }
}

impl bvector {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_size(size: u32) -> Self {
        bvector { m_ranges: BTreeMap::new(), size_: size }
    }

    pub fn size(&self) -> u32 {
        self.size_
    }

    /// Only to a larger size
    pub fn resize(&mut self, new_size: u32) {
        self.size_ = new_size;
    }

    /// `set()`, the size grows if it has to
    pub fn set(&mut self, n: u32) {
        self.set_range_grow(n, n);
    }

    /// `set_range()`
    pub fn set_range_grow(&mut self, left: u32, right: u32) {
        if right >= self.size_ {
            self.resize(right.saturating_add(1));
        }
        self.set_range_no_check(left, right);
    }

    /// The first and the last number of each interval
    pub fn ranges(&self) -> impl Iterator<Item = (u32, u32)> {
        self.m_ranges.iter().map(|(a, b)| (*a, *b))
    }

    pub fn set_range_no_check(&mut self, left: u32, right: u32) {
        self.set_range(left, right)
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
