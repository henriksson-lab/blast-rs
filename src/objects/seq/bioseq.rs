//! objects/seq/Bioseq, Seq_inst: a sequence with its ids and descriptions.
//!
//! Left out so far: construction from a location, labels, local ids, packing, conversion to raw.
use super::*;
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
