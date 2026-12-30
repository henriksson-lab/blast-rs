//! objects/seq/Bioseq, Seq_inst: a sequence with its ids and descriptions.
//!
//! Left out so far: construction from a location, labels, `GetLocalId`, packing, conversion to raw.
use super::*;
use crate::corelib::ncbiutil::find_best_choice;
use crate::objects::TTaxId;
use crate::objects::seqloc::CSeq_id;

impl CBioseq {
    pub fn get_first_id(&self) -> Option<&CSeq_id> {
        self.id.first()
    }

    pub fn is_na(&self) -> bool {
        self.inst.is_na()
    }

    pub fn is_aa(&self) -> bool {
        self.inst.is_aa()
    }
}

impl CSeq_inst {
    /// `IsNa(EMol)`
    pub fn mol_is_na(mol: CSeq_inst_EMol) -> bool {
        mol == CSeq_inst::eMol_dna || mol == CSeq_inst::eMol_rna || mol == CSeq_inst::eMol_na
    }

    /// `IsAa(EMol)`
    pub fn mol_is_aa(mol: CSeq_inst_EMol) -> bool {
        mol == CSeq_inst::eMol_aa
    }

    pub fn is_na(&self) -> bool {
        Self::mol_is_na(self.mol)
    }

    pub fn is_aa(&self) -> bool {
        Self::mol_is_aa(self.mol)
    }
}

/// `s_BestNonLocalRank`; the original also has a rank for a missing id.
fn s_best_non_local_rank(id: &CSeq_id) -> i32 {
    if id.is_local() { i32::MAX - 1 } else { id.best_rank_score() }
}

impl CBioseq {
    /// Get the first tax id of the descriptions, of a source rather than an organism; 0 if there is none.
    pub fn get_tax_id(&self) -> TTaxId {
        let mut taxid_from_source = 0;
        let mut taxid_from_org = 0;
        if let Some(descr) = &self.descr {
            for desc in &descr.0 {
                match desc {
                    CSeqdesc::e_Org(org) => taxid_from_org = org.get_tax_id(),
                    CSeqdesc::e_Source(source) => taxid_from_source = source.org.get_tax_id(),
                    _ => {}
                }
                if taxid_from_source != 0 {
                    break;
                }
            }
        }
        if taxid_from_source != 0 { taxid_from_source } else { taxid_from_org }
    }

    /// Find the best id that isn't local, also in the alignments of the history.
    pub fn get_non_local_id(&self) -> Option<&CSeq_id> {
        let id = find_best_choice(&self.id, s_best_non_local_rank)?;
        if !id.is_local() {
            return Some(id);
        }
        let assembly = self.inst.hist.as_ref()?.assembly.as_ref()?;
        for it in assembly {
            if it.check_num_rows().ok() != Some(2) {
                continue;
            }
            let (Ok(id1), Ok(id2)) = (it.get_seq_id(0), it.get_seq_id(1)) else {
                continue;
            };
            if id1.is_local() && id1.r#match(id) && !id2.is_local() {
                return Some(id2);
            } else if id2.is_local() && id2.r#match(id) && !id1.is_local() {
                return Some(id1);
            }
        }
        None
    }
}
