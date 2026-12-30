//! objects/seqfeat/BioSource: the genetic code, the taxid and the organelle of a source. The rest is left out, as BLAST never
//! calls it.
use super::*;
use crate::corelib::string;

static sm_GenomeKeys: [(&str, CBioSource_EGenome); 33] = [
    ("apicoplast", CBioSource::eGenome_apicoplast),
    ("chloroplast", CBioSource::eGenome_chloroplast),
    ("chromatophore", CBioSource::eGenome_chromatophore),
    ("chromoplast", CBioSource::eGenome_chromoplast),
    ("chromosome", CBioSource::eGenome_chromosome),
    ("cyanelle", CBioSource::eGenome_cyanelle),
    ("endogenous virus", CBioSource::eGenome_endogenous_virus),
    ("endogenous_virus", CBioSource::eGenome_endogenous_virus),
    ("extrachrom", CBioSource::eGenome_extrachrom),
    ("extrachromosomal", CBioSource::eGenome_extrachrom),
    ("genomic", CBioSource::eGenome_genomic),
    ("hydrogenosome", CBioSource::eGenome_hydrogenosome),
    ("insertion_seq", CBioSource::eGenome_insertion_seq),
    ("kinetoplast", CBioSource::eGenome_kinetoplast),
    ("leucoplast", CBioSource::eGenome_leucoplast),
    ("macronuclear", CBioSource::eGenome_macronuclear),
    ("mitochondrion", CBioSource::eGenome_mitochondrion),
    ("mitochondrion:kinetoplast", CBioSource::eGenome_kinetoplast),
    ("nucleomorph", CBioSource::eGenome_nucleomorph),
    ("plasmid", CBioSource::eGenome_plasmid),
    ("plastid", CBioSource::eGenome_plastid),
    ("plastid:apicoplast", CBioSource::eGenome_apicoplast),
    ("plastid:chloroplast", CBioSource::eGenome_chloroplast),
    ("plastid:chromatophore", CBioSource::eGenome_chromatophore),
    ("plastid:chromoplast", CBioSource::eGenome_chromoplast),
    ("plastid:cyanelle", CBioSource::eGenome_cyanelle),
    ("plastid:leucoplast", CBioSource::eGenome_leucoplast),
    ("plastid:proplastid", CBioSource::eGenome_proplastid),
    ("proplastid", CBioSource::eGenome_proplastid),
    ("proviral", CBioSource::eGenome_proviral),
    ("transposon", CBioSource::eGenome_transposon),
    ("unknown", CBioSource::eGenome_unknown),
    ("virion", CBioSource::eGenome_virion),
];

impl CBioSource {
    /// `GetGenomeByOrganelle(organelle)`; the table ignores case
    pub fn get_genome_by_organelle(organelle: &[u8]) -> CBioSource_EGenome {
        match sm_GenomeKeys.iter().find(|x| x.0.as_bytes().eq_ignore_ascii_case(organelle)) {
            Some(g_iter) => g_iter.1,
            None if organelle == b"mitochondrial" => Self::eGenome_mitochondrion,
            None => Self::eGenome_unknown,
        }
    }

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

/// objects/seqfeat/Org_ref: the label and the taxid
impl COrg_ref {
    /// Append a label to "label" based on content
    pub fn get_label(&self, label: &mut string) {
        if let Some(taxname) = &self.taxname {
            label.extend_from_slice(taxname);
        } else if let Some(common) = &self.common {
            label.extend_from_slice(common);
        } else if let Some(db) = self.db.as_ref().and_then(|x| x.first()) {
            // `front()` of an empty list is undefined in the original
            db.get_label(label);
        }
    }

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
