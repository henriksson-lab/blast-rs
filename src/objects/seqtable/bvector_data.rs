//! objects/seqtable/BVector_data
use super::CBVector_data;
use crate::corelib::ncbiexpt::CException;
use crate::util::bitset::bm::bvector;
use crate::util::bitset::bmserial::deserialize;

/// The bit vector as it is after reading, for lookups only
pub struct CBitVector {
    m_Size: u32,
    /// first and last number of each interval, and how many numbers there are before it
    m_Ranges: Vec<(u32, u32, u32)>,
}

impl CBitVector {
    pub fn size(&self) -> usize {
        self.m_Size as usize
    }

    /// The last interval that starts at `n` or before
    fn x_find(&self, n: u32) -> Option<&(u32, u32, u32)> {
        self.m_Ranges[..self.m_Ranges.partition_point(|x| x.0 <= n)].last()
    }

    pub fn get_bit(&self, n: u32) -> bool {
        self.x_find(n).is_some_and(|x| n <= x.1)
    }

    /// `count_range(0, n)`
    pub fn count_to(&self, n: u32) -> usize {
        self.x_find(n).map_or(0, |x| (x.2 + (n.min(x.1) - x.0)) as usize + 1)
    }
}

impl CBVector_data {
    /// `x_CreateBitVector`. The original keeps the result in the object, here the caller does.
    pub fn create_bit_vector(&self) -> Result<CBitVector, CException> {
        let mut bv = bvector::with_size(self.size as u32);
        deserialize(&mut bv, &self.data)?;
        let mut count = 0u32;
        let mut m_Ranges = Vec::new();
        for (first, last) in bv.ranges() {
            m_Ranges.push((first, last, count));
            count = count.wrapping_add(last - first).wrapping_add(1);
        }
        Ok(CBitVector { m_Size: bv.size(), m_Ranges })
    }
}
