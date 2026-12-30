//! util/rangemap: container classes to store intervals.
//!
//! The intervals are split into groups of similar lengths, so that a search in a group knows the maximum length and where to
//! start. Left out: `CRangeMap`, changing a map after it was made, iteration over all of it.
use super::range::CRange;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use std::collections::BTreeMap;

struct CUtilException;
impl CUtilException {
    const eWrongData: i32 = 2;
}

pub type TPosition = u32;

/// `CRangeMultimap<Mapped, TSeqPos>`: equal ranges stay in the order in which they were added
pub struct CRangeMultimap<T> {
    m_SelectMap: BTreeMap<TPosition, BTreeMap<(CRange<TPosition>, usize), T>>,
    m_Count: usize,
}

impl<T> Default for CRangeMultimap<T> {
    fn default() -> Self {
        CRangeMultimap { m_SelectMap: BTreeMap::new(), m_Count: 0 }
    }
}

/// Maximum length of the group: 63, 127, 255 and so on
fn get_max_length(key: &CRange<TPosition>) -> TPosition {
    let mut len = key.get_length() | 32;
    len |= len >> 1;
    len |= len >> 2;
    len |= len >> 4;
    len |= len >> 8;
    len |= len >> 16;
    len
}

impl<T> CRangeMultimap<T> {
    pub fn empty(&self) -> bool {
        self.m_SelectMap.is_empty()
    }

    pub fn insert(&mut self, key: CRange<TPosition>, value: T) -> Result<(), CException> {
        if key.empty() {
            NCBI_THROW!(CUtilException, eWrongData, "empty key range");
        }
        self.m_SelectMap.entry(get_max_length(&key)).or_default().insert((key, self.m_Count), value);
        self.m_Count += 1;
        Ok(())
    }

    /// `begin(range)` and the iterator's `operator++`: all entries intersecting with the range
    pub fn begin(&self, range: CRange<TPosition>) -> impl Iterator<Item = (&CRange<TPosition>, &T)> {
        let levels = if range.empty() { None } else { Some(self.m_SelectMap.iter()) };
        levels.into_iter().flatten().flat_map(move |(max_length, level)| {
            // FirstLevelIter: the first level entry, which can (but not always does) intersect with the range to search
            let (from, shift) = (range.get_from(), max_length - 1);
            let first = if from <= TPosition::MIN.wrapping_add(shift) {
                // special case: from overflow: start from beginning
                CRange::open(TPosition::MIN, TPosition::MIN)
            } else {
                CRange::new(from - shift, from)
            };
            level
                .range((first, 0)..)
                .map(|((key, _), value)| (key, value))
                .filter(move |(key, _)| key.get_to_open() > range.get_from())
                .take_while(move |(key, _)| key.get_from() < range.get_to_open())
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intersecting() {
        let ranges: Vec<(u32, u32)> = (0..400u32).map(|i| (i * 7919 % 1000, i * 104729 % 700)).map(|(from, len)| (from, from + len)).collect();
        let mut map = CRangeMultimap::default();
        for (i, r) in ranges.iter().enumerate() {
            map.insert(CRange::new(r.0, r.1), i).unwrap();
        }
        map.insert(CRange::get_whole(), 400).unwrap();
        assert!(map.insert(CRange::get_empty(), 0).is_err());
        for (from, to) in [(0, 0), (10, 90), (500, 500), (999, 1200), (1699, 5000), (0, u32::MAX - 1)] {
            let mut found: Vec<usize> = map.begin(CRange::new(from, to)).map(|x| *x.1).collect();
            found.sort();
            let expected: Vec<usize> = (0..401).filter(|&i| i == 400 || (ranges[i].0 <= to && ranges[i].1 >= from)).collect();
            assert_eq!(found, expected);
        }
        assert_eq!(map.begin(CRange::get_empty()).count(), 0);
    }
}
