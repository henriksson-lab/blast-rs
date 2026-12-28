//! objects/seq/seq_id_handle: Seq-ids as keys.
//!
//! The original's handles point into a global table of ids, so that comparing them is fast. Here a
//! handle has the id itself, and handles are the same if `CSeq_id::compare_ordered` says that ids are.
use crate::objects::seqloc::CSeq_id;
use std::cmp::Ordering;

#[derive(Clone, Debug)]
pub struct CSeq_id_Handle(pub CSeq_id);

impl CSeq_id_Handle {
    /// Normal way of getting a handle, works for any seq-id.
    pub fn get_handle(id: &CSeq_id) -> Self {
        CSeq_id_Handle(id.clone())
    }

    pub fn get_seq_id(&self) -> &CSeq_id {
        &self.0
    }
}

impl Ord for CSeq_id_Handle {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.compare_ordered(&other.0).cmp(&0)
    }
}

impl PartialOrd for CSeq_id_Handle {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for CSeq_id_Handle {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for CSeq_id_Handle {}
