//! objtools/readers/mod_to_enum: the values of modifiers as those of enumerations.
use crate::corelib::string;
use crate::objects::*;
use crate::serial::CEnumeratedTypeValues;

/// `isspace()`
fn isspace(c: u8) -> bool {
    matches!(c, b' ' | 9..=13)
}

pub fn g_get_normalized_mod_val(unnormalized: &[u8]) -> string {
    let irrelevant_prefix_suffix_char = |c: &u8| b" \t\"'-_".contains(c);
    let mut normalized = unnormalized;
    if let Some(pos) = normalized.iter().position(|c| !irrelevant_prefix_suffix_char(c)) {
        normalized = &normalized[pos..];
    }
    if let Some(pos) = normalized.iter().rposition(|c| !irrelevant_prefix_suffix_char(c)) {
        normalized = &normalized[..pos + 1];
    }
    normalized.iter().filter(|&&c| !(c == b'-' || c == b'_' || c == b':' || isspace(c))).map(u8::to_ascii_lowercase).collect()
}

/// `s_NoNormalization`
fn s_no_normalization(mod_string: &[u8]) -> string {
    mod_string.to_vec()
}

/// `s_InitModStringToEnumMap()` and the search in the map that it makes. The first of equal names counts.
fn s_find<E: CEnumeratedTypeValues>(name: &[u8], skip_mod_strings: &[&str], extra_mod_strings_to_enums: &[(&str, i32)], normalize: fn(&[u8]) -> string) -> Option<i32> {
    let names = E::VALUES.iter().filter(|v| !skip_mod_strings.contains(&v.0));
    names.chain(extra_mod_strings_to_enums).find(|v| normalize(v.0.as_bytes()) == name).map(|v| v.1)
}

/// `g_InitModNameOrgSubtypeMap()`
pub fn g_mod_name_org_subtype(name: &[u8]) -> Option<COrgMod_ESubtype> {
    s_find::<COrgMod_Subtype_values>(
        name,
        &["dosage", "old-lineage", "old-name"], // deprecated
        &[("subspecies", COrgMod::eSubtype_sub_species), ("host", COrgMod::eSubtype_nat_host), ("specific-host", COrgMod::eSubtype_nat_host)],
        s_no_normalization,
    )
}

/// `g_InitModNameSubSrcSubtypeMap()`
pub fn g_mod_name_sub_src_subtype(name: &[u8]) -> Option<CSubSource_ESubtype> {
    s_find::<CSubSource_Subtype_values>(
        name,
        &[
            // skip because handled specially elsewhere
            "fwd-primer-seq",
            "rev-primer-seq",
            "fwd-primer-name",
            "rev-primer-name",
            // skip because deprecated
            "transposon-name",
            "plastid-name",
            "insertion-seq-name",
        ],
        &[
            ("sub-clone", CSubSource::eSubtype_subclone),
            ("lat-long", CSubSource::eSubtype_lat_lon),
            ("latitude-longitude", CSubSource::eSubtype_lat_lon),
            ("note", CSubSource::eSubtype_other),
            ("notes", CSubSource::eSubtype_other),
        ],
        s_no_normalization,
    )
}

/// `g_InitModNameGenomeMap()`
pub fn g_mod_name_genome(value: &[u8]) -> Option<CBioSource_EGenome> {
    s_find::<CBioSource_Genome_values>(
        value,
        &[],
        &[
            ("mitochondrial", CBioSource::eGenome_mitochondrion),
            ("provirus", CBioSource::eGenome_proviral),
            ("extrachromosomal", CBioSource::eGenome_extrachrom),
            ("insertion sequence", CBioSource::eGenome_insertion_seq),
        ],
        g_get_normalized_mod_val,
    )
}

/// `g_InitModNameOriginMap()`
pub fn g_mod_name_origin(value: &[u8]) -> Option<CBioSource_EOrigin> {
    s_find::<CBioSource_Origin_values>(value, &[], &[("natural mutant", CBioSource::eOrigin_natmut), ("mutant", CBioSource::eOrigin_mut)], g_get_normalized_mod_val)
}

/// `g_BiomolStringToEnum`
pub fn g_biomol_string_to_enum(value: &[u8]) -> Option<CMolInfo_EBiomol> {
    Some(match value {
        b"crna" => CMolInfo::eBiomol_cRNA,
        b"dna" => CMolInfo::eBiomol_genomic,
        b"genomic" => CMolInfo::eBiomol_genomic,
        b"genomicdna" => CMolInfo::eBiomol_genomic,
        b"genomicrna" => CMolInfo::eBiomol_genomic,
        b"mrna" => CMolInfo::eBiomol_mRNA,
        b"ncrna" => CMolInfo::eBiomol_ncRNA,
        b"noncodingrna" => CMolInfo::eBiomol_ncRNA,
        b"othergenetic" => CMolInfo::eBiomol_other_genetic,
        b"precursorrna" => CMolInfo::eBiomol_pre_RNA,
        b"ribosomalrna" => CMolInfo::eBiomol_rRNA,
        b"rrna" => CMolInfo::eBiomol_rRNA,
        b"transcribedrna" => CMolInfo::eBiomol_transcribed_RNA,
        b"transfermessengerrna" => CMolInfo::eBiomol_tmRNA,
        b"tmrna" => CMolInfo::eBiomol_tmRNA,
        b"transferrna" => CMolInfo::eBiomol_tRNA,
        b"trna" => CMolInfo::eBiomol_tRNA,
        _ => return None,
    })
}

/// `g_BiomolEnumToMolEnum`
pub fn g_biomol_enum_to_mol_enum(biomol: CMolInfo_EBiomol) -> CSeq_inst_EMol {
    match biomol {
        CMolInfo::eBiomol_genomic => CSeq_inst::eMol_dna,
        CMolInfo::eBiomol_pre_RNA
        | CMolInfo::eBiomol_mRNA
        | CMolInfo::eBiomol_rRNA
        | CMolInfo::eBiomol_tRNA
        | CMolInfo::eBiomol_snRNA
        | CMolInfo::eBiomol_scRNA
        | CMolInfo::eBiomol_genomic_mRNA
        | CMolInfo::eBiomol_cRNA
        | CMolInfo::eBiomol_snoRNA
        | CMolInfo::eBiomol_transcribed_RNA
        | CMolInfo::eBiomol_ncRNA
        | CMolInfo::eBiomol_tmRNA => CSeq_inst::eMol_rna,
        CMolInfo::eBiomol_peptide => CSeq_inst::eMol_aa,
        CMolInfo::eBiomol_other_genetic | CMolInfo::eBiomol_other => CSeq_inst::eMol_other,
        _ => unreachable!("not a value of g_biomol_string_to_enum()"),
    }
}
