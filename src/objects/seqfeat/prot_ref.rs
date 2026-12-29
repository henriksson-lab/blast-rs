//! objects/seqfeat/Prot_ref
//!
//! Left out: everything about EC numbers.
use super::*;
use crate::corelib::string;

impl CProt_ref {
    /// Append a label to "label" based on content
    pub fn get_label(&self, label: &mut string) {
        if let Some(name) = self.name.as_ref().and_then(|x| x.first()) {
            label.extend_from_slice(name);
        } else if let Some(desc) = &self.desc {
            label.extend_from_slice(desc);
        } else if let Some(db) = self.db.as_ref().and_then(|x| x.first()) {
            // `front()` of an empty list is undefined in the original
            db.get_label(label);
        }
    }
}
