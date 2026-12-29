//! objects/seqfeat/Gene_ref
//!
//! Left out: `IsSuppressed`, `RefersToSameGene`.
use super::*;
use crate::corelib::string;

impl CGene_ref {
    /// Append a label to "label" based on content
    pub fn get_label(&self, label: &mut string) {
        if let Some(locus) = &self.locus {
            label.extend_from_slice(locus);
        } else if let Some(desc) = &self.desc {
            label.extend_from_slice(desc);
        } else if let Some(locus_tag) = &self.locus_tag {
            label.extend_from_slice(locus_tag);
        } else if let Some(syn) = self.syn.as_ref().and_then(|x| x.first()) {
            label.extend_from_slice(syn);
        } else if let Some(db) = self.db.as_ref().and_then(|x| x.first()) {
            db.get_label(label);
        } else if let Some(maploc) = &self.maploc {
            label.extend_from_slice(maploc);
        }
    }
}
