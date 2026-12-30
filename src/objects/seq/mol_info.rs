//! objects/seq/MolInfo
//!
//! Left out, as BLAST never calls them: labels, and finding a type by its name.
use super::*;

static sm_BiomolKeys: [(&str, CMolInfo_EBiomol); 17] = [
    (" ", CMolInfo::eBiomol_unknown),
    ("cRNA", CMolInfo::eBiomol_cRNA),
    ("genomic", CMolInfo::eBiomol_genomic),
    ("genomic mRNA", CMolInfo::eBiomol_genomic_mRNA),
    ("mRNA [cDNA]", CMolInfo::eBiomol_mRNA),
    ("ncRNA", CMolInfo::eBiomol_ncRNA),
    ("other", CMolInfo::eBiomol_other),
    ("other-genetic", CMolInfo::eBiomol_other_genetic),
    ("peptide", CMolInfo::eBiomol_peptide),
    ("precursor RNA", CMolInfo::eBiomol_pre_RNA),
    ("rRNA", CMolInfo::eBiomol_rRNA),
    ("scRNA", CMolInfo::eBiomol_scRNA),
    ("snoRNA", CMolInfo::eBiomol_snoRNA),
    ("snRNA", CMolInfo::eBiomol_snRNA),
    ("tmRNA", CMolInfo::eBiomol_tmRNA),
    ("transcribed RNA", CMolInfo::eBiomol_transcribed_RNA),
    ("tRNA", CMolInfo::eBiomol_tRNA),
];

impl CMolInfo {
    pub fn get_biomol_name(biomol: CMolInfo_EBiomol) -> &'static str {
        sm_BiomolKeys.iter().find(|x| x.1 == biomol).map_or("", |x| x.0)
    }
}
