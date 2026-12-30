//! objmgr/seq_id_sort (and impl/seq_id_sort.hpp): the order in which many sequences are loaded.
use crate::corelib::string;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use std::cmp::Ordering;

struct SIdPart {
    m_IsInt: bool,
    m_Str: string,
    m_Int: u64,
}

impl SIdPart {
    fn from_int(i: u64) -> Self {
        SIdPart { m_IsInt: true, m_Str: string::new(), m_Int: i }
    }

    fn from_str(value: &[u8]) -> Self {
        let mut m_Int = 0u64;
        for &c in value {
            if !c.is_ascii_digit() {
                return SIdPart { m_IsInt: false, m_Str: value.to_vec(), m_Int };
            }
            m_Int = m_Int.wrapping_mul(10).wrapping_add((c - b'0') as u64);
        }
        Self::from_int(m_Int)
    }
}

/// Seq-id with its position, before and after sorting. General ids are compared by their parts.
struct CSortableSeq_id {
    m_Id: CSeq_id_Handle,
    m_Index: usize,
    m_SortedIndex: usize,
    m_Parts: Vec<SIdPart>,
}

impl CSortableSeq_id {
    fn new(idh: &CSeq_id, idx: usize) -> Self {
        let mut ret = CSortableSeq_id { m_Id: CSeq_id_Handle::get_handle(idh), m_Index: idx, m_SortedIndex: 0, m_Parts: vec![] };
        if let CSeq_id::e_General(dbt) = idh {
            ret.m_Parts.push(SIdPart::from_str(&dbt.db));
            match &dbt.tag {
                CObject_id::e_Id(id) => ret.m_Parts.push(SIdPart::from_int(*id as u64)),
                CObject_id::e_Str(s) => ret.x_parse_parts(s),
                _ => {}
            }
        }
        ret
    }

    fn x_parse_parts(&mut self, s: &[u8]) {
        self.m_Parts.extend(s.split(|&c| c == b'.').filter(|part| !part.is_empty()).map(SIdPart::from_str));
    }

    fn cmp(&self, id: &Self) -> Ordering {
        // Compare handles if one or both ids can not be parsed.
        if std::mem::discriminant(self.m_Id.get_seq_id()) != std::mem::discriminant(id.m_Id.get_seq_id()) || (self.m_Parts.is_empty() && id.m_Parts.is_empty()) {
            // CSeq_id_Handle::PLessOrdered
            return self.m_Id.get_seq_id().compare_ordered(id.m_Id.get_seq_id()).cmp(&0);
        }

        // Compare parsed ids.
        for (p1, p2) in self.m_Parts.iter().zip(&id.m_Parts) {
            let c = match (p1.m_IsInt, p2.m_IsInt) {
                // int < str
                (true, false) => Ordering::Less,
                (false, true) => Ordering::Greater,
                (true, true) => p1.m_Int.cmp(&p2.m_Int),
                (false, false) => p1.m_Str.cmp(&p2.m_Str),
            };
            if c.is_ne() {
                return c;
            }
        }
        self.m_Parts.len().cmp(&id.m_Parts.len())
    }
}

pub struct CSortedSeq_ids {
    m_SortedIds: Vec<CSortableSeq_id>,
}

impl CSortedSeq_ids {
    pub fn new(ids: &[CSeq_id]) -> Self {
        let mut m_SortedIds: Vec<_> = ids.iter().enumerate().map(|(i, id)| CSortableSeq_id::new(id, i)).collect();
        m_SortedIds.sort_by(CSortableSeq_id::cmp);
        CSortedSeq_ids { m_SortedIds }
    }

    /// The ids in order, each one once.
    pub fn get_sorted_ids(&mut self) -> Vec<CSeq_id> {
        let mut ids: Vec<CSeq_id_Handle> = vec![];
        for sortable_id in &mut self.m_SortedIds {
            if ids.last().is_none_or(|last| *last != sortable_id.m_Id) {
                ids.push(sortable_id.m_Id.clone());
            }
            sortable_id.m_SortedIndex = ids.len() - 1;
        }
        ids.into_iter().map(|id| id.get_seq_id().clone()).collect()
    }

    /// Values for the sorted ids in the order of the ids that were given.
    pub fn restore_order<TValue: Clone>(&self, tmp: &[TValue]) -> Vec<TValue> {
        let mut values: Vec<Option<TValue>> = vec![None; self.m_SortedIds.len()];
        for sortable_id in &self.m_SortedIds {
            values[sortable_id.m_Index] = Some(tmp[sortable_id.m_SortedIndex].clone());
        }
        values.into_iter().flatten().collect()
    }
}
