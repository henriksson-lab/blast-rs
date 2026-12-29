//! objects/seqfeat/BioSource: the genetic code and the taxid of a source. The rest is left out, as BLAST never calls it.
use super::*;

impl CBioSource {
    /// Based on genome and orgname; `def` if they don't tell (1 by default in the original).
    pub fn get_gen_code(&self, def: i32) -> i32 {
        let Some(orn) = &self.org.orgname else {
            return def; // assume standard genetic code
        };
        match self.get_genome() {
            Self::eGenome_kinetoplast | Self::eGenome_mitochondrion | Self::eGenome_hydrogenosome | Self::eGenome_plasmid_in_mitochondrion => {
                // mitochondrial code
                orn.mgcode.unwrap_or(def)
            }
            Self::eGenome_chloroplast
            | Self::eGenome_chromoplast
            | Self::eGenome_plastid
            | Self::eGenome_cyanelle
            | Self::eGenome_apicoplast
            | Self::eGenome_leucoplast
            | Self::eGenome_proplastid
            | Self::eGenome_chromatophore
            | Self::eGenome_plasmid_in_plastid => {
                // bacteria and plant plastid code; they default to code 11.
                orn.pgcode.filter(|c| *c > 0).unwrap_or(11)
            }
            _ => orn.gcode.unwrap_or(def),
        }
    }
}

/// objects/seqfeat/Org_ref: the taxid
impl COrg_ref {
    /// The taxid in the database tags; 0 if there is none
    pub fn get_tax_id(&self) -> i32 {
        for i in self.db.iter().flatten() {
            if i.db == b"taxon"
                && let crate::objects::CObject_id::e_Id(id) = i.tag
            {
                return id;
            }
        }
        0
    }

    /// Sets the taxid in the database tags; returns the old one, or 0
    pub fn set_tax_id(&mut self, tax_id: i32) -> i32 {
        use crate::objects::CObject_id;
        let db = self.db.get_or_insert_default();
        // Try to update existing tax id first
        for i in db.iter_mut() {
            if i.db == b"taxon" {
                let old_id = if let CObject_id::e_Id(id) = i.tag { id } else { 0 };
                i.tag = CObject_id::e_Id(tax_id);
                return old_id;
            }
        }
        // Add new tag
        db.push(crate::objects::CDbtag { db: b"taxon".to_vec(), tag: CObject_id::e_Id(tax_id) });
        0
    }
}
