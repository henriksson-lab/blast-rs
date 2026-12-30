//! sra/readers/sra/limited_resource_map: a map that forgets what wasn't used for the longest time when its elements need too much
//! of something, here memory.
use std::collections::BTreeMap;

struct SNode<V> {
    m_Value: V,
    m_LastUse: u64,
    m_ResourceUsed: usize,
}

/// `limited_resource_map`. The list of the original, in the order of use, is here a map by the number of the use.
pub struct limited_resource_map<K, V> {
    m_Map: BTreeMap<K, SNode<V>>,
    m_RemoveList: BTreeMap<u64, K>,
    m_NextUse: u64,
    m_ResourceLimit: usize,
    m_ResourceUsed: usize,
}

impl<K: Ord + Clone, V: Clone> limited_resource_map<K, V> {
    pub fn new(resource_limit: usize) -> Self {
        limited_resource_map { m_Map: BTreeMap::new(), m_RemoveList: BTreeMap::new(), m_NextUse: 0, m_ResourceLimit: resource_limit, m_ResourceUsed: 0 }
    }

    pub fn get(&mut self, key: &K) -> Option<V> {
        let used = self.x_next_use();
        let node = self.m_Map.get_mut(key)?;
        self.m_RemoveList.remove(&node.m_LastUse);
        node.m_LastUse = used;
        self.m_RemoveList.insert(used, key.clone());
        Some(node.m_Value.clone())
    }

    /// An element that is there already keeps its value; only what it needs is changed.
    pub fn put(&mut self, key: &K, value: V, resource_used: usize) {
        let used = self.x_next_use();
        match self.m_Map.get_mut(key) {
            Some(node) => {
                self.m_RemoveList.remove(&node.m_LastUse);
                self.m_ResourceUsed -= node.m_ResourceUsed;
                node.m_LastUse = used;
                node.m_ResourceUsed = resource_used;
            }
            None => {
                self.m_Map.insert(key.clone(), SNode { m_Value: value, m_LastUse: used, m_ResourceUsed: resource_used });
            }
        }
        self.m_RemoveList.insert(used, key.clone());
        self.m_ResourceUsed += resource_used;
        self.x_gc();
    }

    fn x_next_use(&mut self) -> u64 {
        self.m_NextUse += 1;
        self.m_NextUse
    }

    /// The last one stays, however much it needs.
    fn x_gc(&mut self) {
        while self.m_ResourceUsed > self.m_ResourceLimit && self.m_RemoveList.len() > 1 {
            let Some((_, key)) = self.m_RemoveList.pop_first() else { return };
            if let Some(node) = self.m_Map.remove(&key) {
                self.m_ResourceUsed -= node.m_ResourceUsed;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oldest_use_is_forgotten() {
        let mut map = limited_resource_map::new(100);
        map.put(&1, 'a', 60);
        map.put(&2, 'b', 30);
        assert_eq!(map.get(&1), Some('a'));
        map.put(&3, 'c', 40);
        assert_eq!((map.get(&1), map.get(&2), map.get(&3)), (Some('a'), None, Some('c')));
        map.put(&4, 'd', 500);
        assert_eq!((map.get(&1), map.get(&3), map.get(&4)), (None, None, Some('d')));
    }
}
