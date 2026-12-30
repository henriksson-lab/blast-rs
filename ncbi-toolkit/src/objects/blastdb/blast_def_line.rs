//! objects/blastdb/Blast_def_line.cpp
use super::CBlast_def_line;
use crate::objects::TTaxId;
use std::collections::BTreeSet;

/// A set, so that there are no duplicates.
pub type TTaxIds = BTreeSet<TTaxId>;

impl CBlast_def_line {
    /// `SetTaxIds()`: replaces the taxonomy ids.
    pub fn set_tax_ids(&mut self, t: &TTaxIds) {
        self.links = None;
        if t.is_empty() {
            self.taxid = None;
        } else if t.len() == 1 {
            self.taxid = t.first().copied();
        } else {
            let mut overwrite = true;
            if let Some(taxid) = self.taxid {
                if taxid != 0 && t.contains(&taxid) {
                    overwrite = false;
                }
            }
            if overwrite {
                self.taxid = t.first().copied();
            }
            self.links = Some(t.iter().copied().collect());
        }
    }

    /// The taxid and the leaf taxids.
    pub fn get_tax_ids(&self) -> TTaxIds {
        let mut retval = TTaxIds::new();
        if let Some(taxid) = self.taxid {
            retval.insert(taxid);
        }
        if let Some(taxids) = &self.links {
            retval.extend(taxids);
        }
        if retval.len() > 1 {
            retval.remove(&0);
        }
        retval
    }

    pub fn set_leaf_tax_ids(&mut self, t: &TTaxIds) {
        self.links = if t.is_empty() { None } else { Some(t.iter().copied().collect()) };
    }

    /// The leaf taxids, which are in the member that older versions used for links.
    pub fn get_leaf_tax_ids(&self) -> TTaxIds {
        self.links.iter().flatten().copied().collect()
    }
}
