//! objects/seqfeat/SeqFeatData: kinds of features.
//!
//! The subtype and the key are found anew for each call, not cached. Left out, as titles don't need them: names of subtypes,
//! legal qualifiers, regulatory classes, lists of features, bonds and sites.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::serial::CInvalidChoiceSelection;

/// `CSeqFeatData::ESubtype`: these no longer need to match the FEATDEF values in the C toolkit's objfdef.h
pub type CSeqFeatData_ESubtype = u8;

macro_rules! SUBTYPES {
    ($($name:ident = $value:literal,)*) => {
        impl CSeqFeatData {
            $(pub const $name: CSeqFeatData_ESubtype = $value;)*
        }
    };
}

/// Getters of the variants, with an exception if it is another one
macro_rules! GETTERS {
    ($($name:ident, $method:literal, $variant:ident: $type:ty;)*) => {
        impl CSeqFeatData {
            $(pub fn $name(&self) -> Result<&$type, CException> {
                match self {
                    CSeqFeatData::$variant(x) => Ok(x),
                    _ => CInvalidChoiceSelection::throw(concat!("CSeqFeatData::", $method, "()"), "NCBI-Seqfeat::SeqFeatData", self.which().selection_name()),
                }
            })*
        }
    };
}

GETTERS! {
    get_gene, "GetGene", e_Gene: CGene_ref;
    get_cdregion, "GetCdregion", e_Cdregion: CCdregion;
    get_prot, "GetProt", e_Prot: CProt_ref;
    get_imp, "GetImp", e_Imp: CImp_feat;
    get_biosrc, "GetBiosrc", e_Biosrc: CBioSource;
}

SUBTYPES! {
    eSubtype_bad = 0,
    eSubtype_gene = 1,
    eSubtype_org = 2,
    eSubtype_cdregion = 3,
    eSubtype_prot = 4,
    eSubtype_preprotein = 5,
    eSubtype_mat_peptide_aa = 6, // Prot-ref mat_peptide
    eSubtype_sig_peptide_aa = 7, // Prot-ref sig_peptide
    eSubtype_transit_peptide_aa = 8, // Prot-ref transit_peptide
    eSubtype_preRNA = 9, // RNA-ref precursor_RNA
    eSubtype_mRNA = 10,
    eSubtype_tRNA = 11,
    eSubtype_rRNA = 12,
    eSubtype_snRNA = 13,
    eSubtype_scRNA = 14,
    eSubtype_snoRNA = 15,
    eSubtype_otherRNA = 16, // RNA-ref misc_RNA
    eSubtype_pub = 17,
    eSubtype_seq = 18,
    eSubtype_imp = 19,
    eSubtype_allele = 20,
    eSubtype_attenuator = 21,
    eSubtype_C_region = 22,
    eSubtype_CAAT_signal = 23,
    eSubtype_Imp_CDS = 24, // use eSubtype_cdregion for CDS
    eSubtype_conflict = 25,
    eSubtype_D_loop = 26,
    eSubtype_D_segment = 27,
    eSubtype_enhancer = 28,
    eSubtype_exon = 29,
    eSubtype_EC_number = 30,
    eSubtype_GC_signal = 31,
    eSubtype_iDNA = 32,
    eSubtype_intron = 33,
    eSubtype_J_segment = 34,
    eSubtype_LTR = 35,
    eSubtype_mat_peptide = 36, // use eSubtype_mat_peptide_aa
    eSubtype_misc_binding = 37,
    eSubtype_misc_difference = 38,
    eSubtype_misc_feature = 39,
    eSubtype_misc_recomb = 40,
    eSubtype_misc_RNA = 41, // use eSubtype_otherRNA for misc_RNA
    eSubtype_misc_signal = 42,
    eSubtype_misc_structure = 43,
    eSubtype_modified_base = 44,
    eSubtype_mutation = 45,
    eSubtype_N_region = 46,
    eSubtype_old_sequence = 47,
    eSubtype_polyA_signal = 48,
    eSubtype_polyA_site = 49,
    eSubtype_precursor_RNA = 50, // use eSubtype_preRNA for precursor_RNA
    eSubtype_prim_transcript = 51,
    eSubtype_primer_bind = 52,
    eSubtype_promoter = 53,
    eSubtype_protein_bind = 54,
    eSubtype_RBS = 55,
    eSubtype_repeat_region = 56,
    eSubtype_repeat_unit = 57,
    eSubtype_rep_origin = 58,
    eSubtype_S_region = 59,
    eSubtype_satellite = 60,
    eSubtype_sig_peptide = 61, // use eSubtype_sig_peptide_aa
    eSubtype_source = 62,
    eSubtype_stem_loop = 63,
    eSubtype_STS = 64,
    eSubtype_TATA_signal = 65,
    eSubtype_terminator = 66,
    eSubtype_transit_peptide = 67, // use eSubtype_transit_peptide_aa
    eSubtype_unsure = 68,
    eSubtype_V_region = 69,
    eSubtype_V_segment = 70,
    eSubtype_variation = 71, // old variation (data.imp)
    eSubtype_virion = 72,
    eSubtype_3clip = 73,
    eSubtype_3UTR = 74,
    eSubtype_5clip = 75,
    eSubtype_5UTR = 76,
    eSubtype_10_signal = 77,
    eSubtype_35_signal = 78,
    eSubtype_gap = 79,
    eSubtype_operon = 80,
    eSubtype_oriT = 81,
    eSubtype_site_ref = 82,
    eSubtype_region = 83,
    eSubtype_comment = 84,
    eSubtype_bond = 85,
    eSubtype_site = 86,
    eSubtype_rsite = 87,
    eSubtype_user = 88,
    eSubtype_txinit = 89,
    eSubtype_num = 90,
    eSubtype_psec_str = 91,
    eSubtype_non_std_residue = 92,
    eSubtype_het = 93,
    eSubtype_biosrc = 94,
    eSubtype_ncRNA = 95,
    eSubtype_tmRNA = 96,
    eSubtype_clone = 97,
    eSubtype_variation_ref = 98, // new variation (data.variant)
    eSubtype_mobile_element = 99,
    eSubtype_centromere = 100,
    eSubtype_telomere = 101,
    eSubtype_assembly_gap = 102,
    eSubtype_regulatory = 103,
    eSubtype_propeptide = 104, // use eSubtype_propeptide_aa
    eSubtype_propeptide_aa = 105, // Prot-ref propeptide
    eSubtype_max = 106,
    eSubtype_any = 255,
}

/// `EVocabulary`: ASCII representation of subtype (GenBank feature key, e.g.)
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EVocabulary {
    eVocabulary_full,
    eVocabulary_genbank,
}
pub use EVocabulary::*;

type S = CSeqFeatData;

// NOTE: these must stay in ASCIIbetical order!
static kImportTable: &[(&[u8], CSeqFeatData_ESubtype)] = &[
    (b"-10_signal", S::eSubtype_10_signal),
    (b"-35_signal", S::eSubtype_35_signal),
    (b"3'UTR", S::eSubtype_3UTR),
    (b"3'clip", S::eSubtype_3clip),
    (b"5'UTR", S::eSubtype_5UTR),
    (b"5'clip", S::eSubtype_5clip),
    (b"CAAT_signal", S::eSubtype_CAAT_signal),
    (b"C_region", S::eSubtype_C_region),
    (b"D-loop", S::eSubtype_D_loop),
    (b"D_segment", S::eSubtype_D_segment),
    (b"GC_signal", S::eSubtype_GC_signal),
    (b"Imp_CDS", S::eSubtype_Imp_CDS),
    (b"J_segment", S::eSubtype_J_segment),
    (b"LTR", S::eSubtype_LTR),
    (b"N_region", S::eSubtype_N_region),
    (b"RBS", S::eSubtype_RBS),
    (b"STS", S::eSubtype_STS),
    (b"S_region", S::eSubtype_S_region),
    (b"TATA_signal", S::eSubtype_TATA_signal),
    (b"V_region", S::eSubtype_V_region),
    (b"V_segment", S::eSubtype_V_segment),
    (b"allele", S::eSubtype_allele),
    (b"assembly_gap", S::eSubtype_assembly_gap),
    (b"attenuator", S::eSubtype_attenuator),
    (b"centromere", S::eSubtype_centromere),
    (b"conflict", S::eSubtype_conflict),
    (b"enhancer", S::eSubtype_enhancer),
    (b"exon", S::eSubtype_exon),
    (b"gap", S::eSubtype_gap),
    (b"iDNA", S::eSubtype_iDNA),
    (b"import", S::eSubtype_imp),
    (b"intron", S::eSubtype_intron),
    (b"mat_peptide", S::eSubtype_mat_peptide),
    (b"misc_RNA", S::eSubtype_misc_RNA),
    (b"misc_binding", S::eSubtype_misc_binding),
    (b"misc_difference", S::eSubtype_misc_difference),
    (b"misc_feature", S::eSubtype_misc_feature),
    (b"misc_recomb", S::eSubtype_misc_recomb),
    (b"misc_signal", S::eSubtype_misc_signal),
    (b"misc_structure", S::eSubtype_misc_structure),
    (b"mobile_element", S::eSubtype_mobile_element),
    (b"modified_base", S::eSubtype_modified_base),
    (b"mutation", S::eSubtype_mutation),
    (b"old_sequence", S::eSubtype_old_sequence),
    (b"operon", S::eSubtype_operon),
    (b"oriT", S::eSubtype_oriT),
    (b"polyA_signal", S::eSubtype_polyA_signal),
    (b"polyA_site", S::eSubtype_polyA_site),
    (b"precursor_RNA", S::eSubtype_precursor_RNA),
    (b"prim_transcript", S::eSubtype_prim_transcript),
    (b"primer_bind", S::eSubtype_primer_bind),
    (b"promoter", S::eSubtype_promoter),
    (b"propeptide", S::eSubtype_propeptide),
    (b"protein_bind", S::eSubtype_protein_bind),
    (b"regulatory", S::eSubtype_regulatory),
    (b"rep_origin", S::eSubtype_rep_origin),
    (b"repeat_region", S::eSubtype_repeat_region),
    (b"repeat_unit", S::eSubtype_repeat_unit),
    (b"satellite", S::eSubtype_satellite),
    (b"sig_peptide", S::eSubtype_sig_peptide),
    (b"site_ref", S::eSubtype_site_ref),
    (b"source", S::eSubtype_source),
    (b"stem_loop", S::eSubtype_stem_loop),
    (b"telomere", S::eSubtype_telomere),
    (b"terminator", S::eSubtype_terminator),
    (b"transit_peptide", S::eSubtype_transit_peptide),
    (b"unsure", S::eSubtype_unsure),
    (b"variation", S::eSubtype_variation),
    (b"virion", S::eSubtype_virion),
];

/// `SFeatDataInfo`
struct SFeatDataInfo<'a> {
    m_Subtype: CSeqFeatData_ESubtype,
    m_Key_full: &'a [u8],
    m_Key_gb: &'a [u8],
}

impl CSeqFeatData {
    fn x_init_feat_data_info(&self) -> SFeatDataInfo<'_> {
        let info = |subtype, key_full: &'static str, key_gb: &'static str| SFeatDataInfo { m_Subtype: subtype, m_Key_full: key_full.as_bytes(), m_Key_gb: key_gb.as_bytes() };
        match self {
            // kProtInfoPairs
            CSeqFeatData::e_Prot(prot) => match prot.get_processed() {
                CProt_ref::eProcessed_preprotein => info(S::eSubtype_preprotein, "Prot", "proprotein"),
                CProt_ref::eProcessed_mature => info(S::eSubtype_mat_peptide_aa, "Prot", "mat_peptide"),
                CProt_ref::eProcessed_signal_peptide => info(S::eSubtype_sig_peptide_aa, "Prot", "sig_peptide"),
                CProt_ref::eProcessed_transit_peptide => info(S::eSubtype_transit_peptide_aa, "Prot", "transit_peptide"),
                CProt_ref::eProcessed_propeptide => info(S::eSubtype_propeptide_aa, "Prot", "propeptide"),
                _ => info(S::eSubtype_prot, "Prot", "Protein"),
            },
            // kSiteInfoPairs
            CSeqFeatData::e_Site(site) => {
                let key_gb = match *site {
                    CSeqFeatData::eSite_binding | CSeqFeatData::eSite_metal_binding | CSeqFeatData::eSite_lipid_binding => "misc_binding",
                    CSeqFeatData::eSite_np_binding => "protein_bind",
                    CSeqFeatData::eSite_dna_binding => "primer_bind",
                    CSeqFeatData::eSite_signal_peptide => "sig_peptide",
                    CSeqFeatData::eSite_transit_peptide => "transit_peptide",
                    _ => "misc_feature",
                };
                info(S::eSubtype_site, "Site", key_gb)
            }
            // kRnaInfoPairs
            CSeqFeatData::e_Rna(rna) => match rna.type_ {
                CRNA_ref::eType_premsg => info(S::eSubtype_preRNA, "precursor_RNA", "precursor_RNA"),
                CRNA_ref::eType_mRNA => info(S::eSubtype_mRNA, "mRNA", "mRNA"),
                CRNA_ref::eType_tRNA => info(S::eSubtype_tRNA, "tRNA", "tRNA"),
                CRNA_ref::eType_rRNA => info(S::eSubtype_rRNA, "rRNA", "rRNA"),
                CRNA_ref::eType_snRNA => info(S::eSubtype_snRNA, "snRNA", "snRNA"),
                CRNA_ref::eType_scRNA => info(S::eSubtype_scRNA, "scRNA", "scRNA"),
                CRNA_ref::eType_snoRNA => info(S::eSubtype_snoRNA, "snoRNA", "snoRNA"),
                CRNA_ref::eType_ncRNA => info(S::eSubtype_ncRNA, "ncRNA", "ncRNA"),
                CRNA_ref::eType_tmRNA => info(S::eSubtype_tmRNA, "tmRNA", "tmRNA"),
                rna_type => match &rna.ext {
                    Some(CRNA_ref_C_Ext::e_Name(name)) if name == b"ncRNA" => info(S::eSubtype_ncRNA, "ncRNA", "misc_RNA"),
                    Some(CRNA_ref_C_Ext::e_Name(name)) if name == b"tmRNA" => info(S::eSubtype_tmRNA, "tmRNA", "misc_RNA"),
                    _ => info(S::eSubtype_otherRNA, if rna_type == CRNA_ref::eType_other { "RNA" } else { "misc_RNA" }, "misc_RNA"),
                },
            },
            CSeqFeatData::e_Imp(imp) => {
                // C strings
                let key = imp.key.split(|&c| c == 0).next().unwrap_or_default();
                let subtype = kImportTable.binary_search_by(|x| x.0.cmp(key)).map_or(S::eSubtype_imp, |i| kImportTable[i].1);
                SFeatDataInfo { m_Subtype: subtype, m_Key_full: key, m_Key_gb: key }
            }
            // kInfoPairs
            CSeqFeatData::e_Gene(_) => info(S::eSubtype_gene, "Gene", "gene"),
            CSeqFeatData::e_Org(_) => info(S::eSubtype_org, "Org", "source"),
            CSeqFeatData::e_Cdregion(_) => info(S::eSubtype_cdregion, "CDS", "CDS"),
            CSeqFeatData::e_Pub(_) => info(S::eSubtype_pub, "Cit", "misc_feature"),
            CSeqFeatData::e_Seq(_) => info(S::eSubtype_seq, "Xref", "misc_feature"),
            CSeqFeatData::e_Region(_) => info(S::eSubtype_region, "Region", "misc_feature"),
            CSeqFeatData::e_Comment(_) => info(S::eSubtype_comment, "Comment", "misc_feature"),
            CSeqFeatData::e_Bond(_) => info(S::eSubtype_bond, "Bond", "misc_feature"),
            CSeqFeatData::e_Rsite(_) => info(S::eSubtype_rsite, "Rsite", "misc_feature"),
            CSeqFeatData::e_User(_) => info(S::eSubtype_user, "User", "misc_feature"),
            CSeqFeatData::e_Txinit(_) => info(S::eSubtype_txinit, "TxInit", "promoter"),
            CSeqFeatData::e_Num(_) => info(S::eSubtype_num, "Num", "misc_feature"),
            CSeqFeatData::e_Psec_str(_) => info(S::eSubtype_psec_str, "SecStr", "SecStr"),
            CSeqFeatData::e_Non_std_residue(_) => info(S::eSubtype_non_std_residue, "NonStdRes", "NonStdRes"),
            CSeqFeatData::e_Het(_) => info(S::eSubtype_het, "Het", "Het"),
            CSeqFeatData::e_Biosrc(_) => info(S::eSubtype_biosrc, "Src", "source"),
            CSeqFeatData::e_Clone(_) => info(S::eSubtype_clone, "CloneRef", "misc_feature"),
            CSeqFeatData::e_Variation(_) => info(S::eSubtype_variation_ref, "Variation", "variation"),
            CSeqFeatData::e_not_set => info(S::eSubtype_bad, "???", "misc_feature"),
        }
    }

    pub fn get_subtype(&self) -> CSeqFeatData_ESubtype {
        self.x_init_feat_data_info().m_Subtype
    }

    pub fn get_key(&self, vocab: EVocabulary) -> string {
        let info = self.x_init_feat_data_info();
        if vocab == eVocabulary_genbank { info.m_Key_gb } else { info.m_Key_full }.to_vec()
    }

    /// Get the subtype of a key, without regard to case; `eSubtype_bad` if there is none
    pub fn subtype_name_to_value(name: &[u8]) -> CSeqFeatData_ESubtype {
        sm_FeatKeys.iter().find(|x| x.0.as_bytes().eq_ignore_ascii_case(name)).map_or(Self::eSubtype_bad, |x| x.1)
    }

    /// The table made by `s_InitSubtypesTable`; `e_not_set` for `eSubtype_bad` and unused values
    pub fn get_type_from_subtype(subtype: CSeqFeatData_ESubtype) -> CSeqFeatData_E_Choice {
        use CSeqFeatData_E_Choice::*;
        match subtype {
            S::eSubtype_gene => e_Gene,
            S::eSubtype_org => e_Org,
            S::eSubtype_cdregion => e_Cdregion,
            S::eSubtype_pub => e_Pub,
            S::eSubtype_seq => e_Seq,
            S::eSubtype_region => e_Region,
            S::eSubtype_comment => e_Comment,
            S::eSubtype_bond => e_Bond,
            S::eSubtype_site => e_Site,
            S::eSubtype_rsite => e_Rsite,
            S::eSubtype_user => e_User,
            S::eSubtype_txinit => e_Txinit,
            S::eSubtype_num => e_Num,
            S::eSubtype_psec_str => e_Psec_str,
            S::eSubtype_non_std_residue => e_Non_std_residue,
            S::eSubtype_het => e_Het,
            S::eSubtype_biosrc => e_Biosrc,
            S::eSubtype_clone => e_Clone,
            S::eSubtype_variation_ref => e_Variation,
            S::eSubtype_prot..=S::eSubtype_transit_peptide_aa | S::eSubtype_propeptide_aa => e_Prot,
            S::eSubtype_preRNA..=S::eSubtype_otherRNA | S::eSubtype_ncRNA | S::eSubtype_tmRNA => e_Rna,
            S::eSubtype_imp..=S::eSubtype_site_ref | S::eSubtype_propeptide => e_Imp,
            _ if kImportTable.iter().any(|p| p.1 == subtype) => e_Imp,
            _ => e_not_set,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn import_table() {
        assert!(kImportTable.is_sorted_by(|a, b| a.0 < b.0));
        assert!(CSeqFeatData::get_type_from_subtype(S::eSubtype_regulatory) == CSeqFeatData_E_Choice::e_Imp);
        let imp = |key: &[u8]| CSeqFeatData::e_Imp(CImp_feat { key: key.to_vec(), ..Default::default() }).get_subtype();
        assert_eq!(imp(b"virion"), S::eSubtype_virion);
        assert_eq!(imp(b"-10_signal"), S::eSubtype_10_signal);
        assert_eq!(imp(b"CDS"), S::eSubtype_imp);
    }
}

static sm_FeatKeys: [(&str, CSeqFeatData_ESubtype); 98] = [
    ("-10_signal", CSeqFeatData::eSubtype_10_signal),
    ("-35_signal", CSeqFeatData::eSubtype_35_signal),
    ("3'UTR", CSeqFeatData::eSubtype_3UTR),
    ("3'clip", CSeqFeatData::eSubtype_3clip),
    ("5'UTR", CSeqFeatData::eSubtype_5UTR),
    ("5'clip", CSeqFeatData::eSubtype_5clip),
    ("Bond", CSeqFeatData::eSubtype_bond),
    ("CAAT_signal", CSeqFeatData::eSubtype_CAAT_signal),
    ("CDS", CSeqFeatData::eSubtype_cdregion),
    ("C_region", CSeqFeatData::eSubtype_C_region),
    ("Cit", CSeqFeatData::eSubtype_pub),
    ("CloneRef", CSeqFeatData::eSubtype_clone),
    ("Comment", CSeqFeatData::eSubtype_comment),
    ("D-loop", CSeqFeatData::eSubtype_D_loop),
    ("D_segment", CSeqFeatData::eSubtype_D_segment),
    ("GC_signal", CSeqFeatData::eSubtype_GC_signal),
    ("Het", CSeqFeatData::eSubtype_het),
    ("J_segment", CSeqFeatData::eSubtype_J_segment),
    ("LTR", CSeqFeatData::eSubtype_LTR),
    ("N_region", CSeqFeatData::eSubtype_N_region),
    ("NonStdRes", CSeqFeatData::eSubtype_non_std_residue),
    ("Num", CSeqFeatData::eSubtype_num),
    ("Protein", CSeqFeatData::eSubtype_prot),
    ("RBS", CSeqFeatData::eSubtype_RBS),
    ("REFERENCE", CSeqFeatData::eSubtype_pub),
    ("Region", CSeqFeatData::eSubtype_region),
    ("Rsite", CSeqFeatData::eSubtype_rsite),
    ("STS", CSeqFeatData::eSubtype_STS),
    ("S_region", CSeqFeatData::eSubtype_S_region),
    ("SecStr", CSeqFeatData::eSubtype_psec_str),
    ("Site", CSeqFeatData::eSubtype_site),
    ("Site-ref", CSeqFeatData::eSubtype_site_ref),
    ("Src", CSeqFeatData::eSubtype_biosrc),
    ("TATA_signal", CSeqFeatData::eSubtype_TATA_signal),
    ("TxInit", CSeqFeatData::eSubtype_txinit),
    ("User", CSeqFeatData::eSubtype_user),
    ("V_region", CSeqFeatData::eSubtype_V_region),
    ("V_segment", CSeqFeatData::eSubtype_V_segment),
    ("VariationRef", CSeqFeatData::eSubtype_variation_ref),
    ("Xref", CSeqFeatData::eSubtype_seq),
    ("assembly_gap", CSeqFeatData::eSubtype_assembly_gap),
    ("attenuator", CSeqFeatData::eSubtype_attenuator),
    ("centromere", CSeqFeatData::eSubtype_centromere),
    ("conflict", CSeqFeatData::eSubtype_conflict),
    ("enhancer", CSeqFeatData::eSubtype_enhancer),
    ("exon", CSeqFeatData::eSubtype_exon),
    ("gap", CSeqFeatData::eSubtype_gap),
    ("gene", CSeqFeatData::eSubtype_gene),
    ("iDNA", CSeqFeatData::eSubtype_iDNA),
    ("intron", CSeqFeatData::eSubtype_intron),
    ("mRNA", CSeqFeatData::eSubtype_mRNA),
    ("mat_peptide", CSeqFeatData::eSubtype_mat_peptide_aa),
    ("mat_peptide_nt", CSeqFeatData::eSubtype_mat_peptide),
    ("misc_RNA", CSeqFeatData::eSubtype_otherRNA),
    ("misc_binding", CSeqFeatData::eSubtype_misc_binding),
    ("misc_difference", CSeqFeatData::eSubtype_misc_difference),
    ("misc_feature", CSeqFeatData::eSubtype_misc_feature),
    ("misc_recomb", CSeqFeatData::eSubtype_misc_recomb),
    ("misc_signal", CSeqFeatData::eSubtype_misc_signal),
    ("misc_structure", CSeqFeatData::eSubtype_misc_structure),
    ("mobile_element", CSeqFeatData::eSubtype_mobile_element),
    ("modified_base", CSeqFeatData::eSubtype_modified_base),
    ("ncRNA", CSeqFeatData::eSubtype_ncRNA),
    ("old_sequence", CSeqFeatData::eSubtype_old_sequence),
    ("operon", CSeqFeatData::eSubtype_operon),
    ("oriT", CSeqFeatData::eSubtype_oriT),
    ("polyA_signal", CSeqFeatData::eSubtype_polyA_signal),
    ("polyA_site", CSeqFeatData::eSubtype_polyA_site),
    ("precursor_RNA", CSeqFeatData::eSubtype_preRNA),
    ("prim_transcript", CSeqFeatData::eSubtype_prim_transcript),
    ("primer_bind", CSeqFeatData::eSubtype_primer_bind),
    ("promoter", CSeqFeatData::eSubtype_promoter),
    ("propeptide", CSeqFeatData::eSubtype_propeptide_aa),
    ("propeptide_nt", CSeqFeatData::eSubtype_propeptide),
    ("proprotein", CSeqFeatData::eSubtype_preprotein),
    ("protein_bind", CSeqFeatData::eSubtype_protein_bind),
    ("rRNA", CSeqFeatData::eSubtype_rRNA),
    ("regulatory", CSeqFeatData::eSubtype_regulatory),
    ("rep_origin", CSeqFeatData::eSubtype_rep_origin),
    ("repeat_region", CSeqFeatData::eSubtype_repeat_region),
    ("repeat_unit", CSeqFeatData::eSubtype_repeat_unit),
    ("satellite", CSeqFeatData::eSubtype_satellite),
    ("scRNA", CSeqFeatData::eSubtype_scRNA),
    ("sig_peptide", CSeqFeatData::eSubtype_sig_peptide_aa),
    ("sig_peptide_nt", CSeqFeatData::eSubtype_sig_peptide),
    ("snRNA", CSeqFeatData::eSubtype_snRNA),
    ("snoRNA", CSeqFeatData::eSubtype_snoRNA),
    ("source", CSeqFeatData::eSubtype_biosrc),
    ("stem_loop", CSeqFeatData::eSubtype_stem_loop),
    ("tRNA", CSeqFeatData::eSubtype_tRNA),
    ("telomere", CSeqFeatData::eSubtype_telomere),
    ("terminator", CSeqFeatData::eSubtype_terminator),
    ("tmRNA", CSeqFeatData::eSubtype_tmRNA),
    ("transit_peptide", CSeqFeatData::eSubtype_transit_peptide_aa),
    ("transit_peptide_nt", CSeqFeatData::eSubtype_transit_peptide),
    ("unsure", CSeqFeatData::eSubtype_unsure),
    ("variation", CSeqFeatData::eSubtype_variation),
    ("virion", CSeqFeatData::eSubtype_virion),
];
