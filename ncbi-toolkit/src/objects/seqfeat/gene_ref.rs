//! objects/seqfeat/Gene_ref
//!
//! Left out: `RefersToSameGene`.
use super::*;
use crate::corelib::string;

impl CGene_ref {
    /// See if this is a suppressor gene xref, i.e. if every field is empty or unset
    pub fn is_suppressed(&self) -> bool {
        let is_set = |x: &Option<string>| x.as_ref().is_some_and(|x| !x.is_empty());
        !(is_set(&self.locus)
            || is_set(&self.desc)
            || self.syn.as_ref().is_some_and(|x| !x.is_empty())
            || is_set(&self.locus_tag)
            || self.db.as_ref().is_some_and(|x| !x.is_empty())
            || is_set(&self.allele)
            || is_set(&self.maploc))
    }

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
