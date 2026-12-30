//! util/limited_size_map: a map that forgets what wasn't used for the longest time when it has too many elements.
//!
//! Left out: iterators and what goes with them, which BLAST doesn't use.
use std::collections::BTreeMap;

/// `limited_size_map`. The list of the original, in the order of use, is here a map by the number of the use.
pub struct limited_size_map<K, V> {
    m_Map: BTreeMap<K, (V, u64)>,
    m_RemoveList: BTreeMap<u64, K>,
    m_NextUse: u64,
    m_SizeLimit: usize,
}

impl<K: Ord + Clone, V> limited_size_map<K, V> {
    /// No limit if it is 0
    pub fn new(size_limit: usize) -> Self {
        limited_size_map { m_Map: BTreeMap::new(), m_RemoveList: BTreeMap::new(), m_NextUse: 0, m_SizeLimit: size_limit }
    }

    pub fn size(&self) -> usize {
        self.m_Map.len()
    }

    /// `operator[]`; `V` must be something that can be shared, as the element may be gone after the next use
    pub fn get_or_insert_with(&mut self, key: &K, new: impl FnOnce() -> V) -> V
    where
        V: Clone,
    {
        self.m_NextUse += 1;
        let used = self.m_NextUse;
        let ret = match self.m_Map.get_mut(key) {
            Some((value, last)) => {
                self.m_RemoveList.remove(last);
                *last = used;
                value.clone()
            }
            None => {
                let value = new();
                self.m_Map.insert(key.clone(), (value.clone(), used));
                value
            }
        };
        self.m_RemoveList.insert(used, key.clone());
        self.x_gc();
        ret
    }

    fn x_gc(&mut self) {
        while self.m_SizeLimit != 0 && self.size() > self.m_SizeLimit {
            let Some((_, key)) = self.m_RemoveList.pop_first() else { return };
            self.m_Map.remove(&key);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oldest_use_is_forgotten() {
        let mut map = limited_size_map::new(2);
        assert_eq!(map.get_or_insert_with(&1, || 10), 10);
        assert_eq!(map.get_or_insert_with(&2, || 20), 20);
        assert_eq!(map.get_or_insert_with(&1, || 11), 10);
        assert_eq!(map.get_or_insert_with(&3, || 30), 30);
        assert_eq!(map.size(), 2);
        assert_eq!(map.get_or_insert_with(&1, || 12), 10);
        assert_eq!(map.get_or_insert_with(&2, || 21), 21);
    }
}
