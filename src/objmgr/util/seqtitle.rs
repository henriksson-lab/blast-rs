//! objmgr/util/seqtitle: `sequence::GetTitle`, the older way to get a title of a sequence. Only makembindex and windowmasker
//! use it, with the default flags.
//!
//! Left out: `GetTitle` of a `CBioseq` without a scope, as nothing here calls it.
//!
//! `s_FlyCG_PtoR` never ends in the original if there is a "CG" inside a word, like in "xCG1". Ours goes on after it, as the newer
//! version of this function in `create_defline` does.
use super::feature;
use super::seq_loc_util::EOverlapType::*;
use super::sequence::*;
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find, find_str, isspace};
use crate::corelib::{NPOS, string};
use crate::objects::*;
use crate::objects::seqfeat::*;
use crate::objects::seqloc::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_base_info::CBaseInfo_Ref;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::feat_ci::CFeat_CI;
use crate::objmgr::scope::CScope;
use crate::objmgr::seq_map::CSeqMap;
use crate::objmgr::seq_map_ci::{CSeqMap_CI, SSeqMapSelector};
use crate::objmgr::objmgr_exception::CObjMgrException;
use crate::objmgr::seqdesc_ci::{CSeqdesc_CI, seqdesc_ci, seqdesc_ci_first};

const fON_with_plasmid: i32 = 0x1;
const fON_virus: i32 = 0x2;
const fON_wgs: i32 = 0x4;

fn s_starts_with_nocase(s: &[u8], what: &[u8]) -> bool {
    s.len() >= what.len() && s[..what.len()].eq_ignore_ascii_case(what)
}

/// `GetTitle(hnd)` with the default flags
pub fn get_title(hnd: &CBioseq_Handle) -> Result<string, CException> {
    let mut prefix = "";
    let mut pdb_id = None;
    let mut pat_id = None;
    let mut third_party = false;
    let mut tpa_exp = false;
    let mut tpa_inf = false;
    let mut general_id = None;
    let mut source: Option<CBioSource> = None;
    let mut mol_info: Option<CMolInfo> = None;
    let (mut is_nc, mut is_nm, mut is_nr, mut is_tsa, mut wgs_master) = (false, false, false, false, false);
    let mut tech = CMolInfo::eTech_unknown;
    let (mut htg_tech, mut htgs_draft, mut htgs_cancelled, mut htgs_pooled, mut htgs_unfinished) = (false, false, false, false, false);
    let mut use_biosrc = false;
    let mut suffix = string::new();
    let mut reconstruct = false;
    let mut with_organism = false;
    let mut organism = string::new();
    let scope = hnd.get_scope();

    for id in hnd.get_ids() {
        match id {
            CSeq_id::e_Other(t) | CSeq_id::e_Genbank(t) | CSeq_id::e_Embl(t) | CSeq_id::e_Ddbj(t) => {
                if let Some(acc) = &t.accession {
                    let r#type = CSeq_id::identify_accession(acc, CSeq_id::fParse_AnyRaw);
                    if r#type & CSeq_id::eAcc_division_mask == CSeq_id::eAcc_wgs && acc.ends_with(b"000000") {
                        wgs_master = true;
                    } else if r#type == CSeq_id::eAcc_refseq_chromosome {
                        is_nc = true;
                    } else if r#type == CSeq_id::eAcc_refseq_mrna {
                        is_nm = true;
                    } else if r#type == CSeq_id::eAcc_refseq_ncrna {
                        is_nr = true;
                    }
                }
            }
            CSeq_id::e_General(dbtag) => {
                if !dbtag.is_skippable() {
                    general_id = Some(dbtag);
                }
            }
            CSeq_id::e_Tpg(_) | CSeq_id::e_Tpe(_) | CSeq_id::e_Tpd(_) => third_party = true,
            CSeq_id::e_Pdb(pdb) => pdb_id = Some(pdb),
            CSeq_id::e_Patent(pat) => pat_id = Some(pat),
            _ => {}
        }
    }

    for desc in seqdesc_ci(hnd, CSeqdesc_E_Choice::e_not_set, 0)? {
        match desc {
            CSeqdesc::e_Source(s) if source.is_none() => source = Some(s),
            CSeqdesc::e_Molinfo(m) if mol_info.is_none() => {
                tech = m.get_tech();
                mol_info = Some(m);
            }
            _ => {}
        }
    }

    match tech {
        CMolInfo::eTech_htgs_0 | CMolInfo::eTech_htgs_1 | CMolInfo::eTech_htgs_2 => {
            htgs_unfinished = true;
            reconstruct = true;
            htg_tech = true;
            use_biosrc = true;
        }
        CMolInfo::eTech_htgs_3 => {
            htg_tech = true;
            use_biosrc = true;
        }
        CMolInfo::eTech_est | CMolInfo::eTech_sts | CMolInfo::eTech_survey | CMolInfo::eTech_wgs => use_biosrc = true,
        CMolInfo::eTech_tsa => {
            is_tsa = true;
            use_biosrc = true;
        }
        _ => {}
    }

    if htg_tech || third_party {
        let gb = seqdesc_ci_first(hnd, CSeqdesc_E_Choice::e_Genbank, 0)?;
        let embl = seqdesc_ci_first(hnd, CSeqdesc_E_Choice::e_Embl, 0)?;
        let mut keywords = match &gb {
            Some(CSeqdesc::e_Genbank(gb)) => gb.keywords.as_ref(),
            _ => None,
        };
        if keywords.is_none()
            && let Some(CSeqdesc::e_Embl(embl)) = &embl
        {
            keywords = embl.keywords.as_ref();
        }

        for it in keywords.into_iter().flatten() {
            if it.eq_ignore_ascii_case(b"HTGS_DRAFT") {
                htgs_draft = true;
            } else if it.eq_ignore_ascii_case(b"HTGS_CANCELLED") {
                htgs_cancelled = true;
            } else if it.eq_ignore_ascii_case(b"HTGS_POOLED_MULTICLONE") {
                htgs_pooled = true;
            } else if it.eq_ignore_ascii_case(b"TPA:experimental") {
                tpa_exp = true;
            } else if it.eq_ignore_ascii_case(b"TPA:inferential") {
                tpa_inf = true;
            }
        }
    }

    let mut title = string::new();
    if !reconstruct {
        let search_depth = if hnd.is_protein() && pdb_id.is_none() { 1 } else { 0 };
        if let Some(CSeqdesc::e_Title(t)) = seqdesc_ci_first(hnd, CSeqdesc_E_Choice::e_Title, search_depth)? {
            title = t;
        }
    }

    if title.is_empty()
        && use_biosrc
        && let Some(source) = &source
    {
        title = match general_id {
            Some(CDbtag { tag: CObject_id::e_Str(tag), .. }) if (tech == CMolInfo::eTech_wgs && !wgs_master) || is_tsa => s_title_from_bio_source(source, tech, tag, false),
            _ => s_title_from_bio_source(source, tech, b"", htgs_unfinished && htgs_pooled),
        };
    }

    if let Some(source) = &source
        && title.is_empty()
        && is_nc
        && let Some(mol_info) = &mol_info
    {
        if matches!(mol_info.get_biomol(), CMolInfo::eBiomol_genomic | CMolInfo::eBiomol_other_genetic) {
            title = s_title_from_chromosome(source, mol_info);
        }
    } else if title.is_empty()
        && is_nm
        && let Some(source) = &source
    {
        let (mut genes, mut cdregions) = (0, 0);
        let (mut gene, mut cdregion) = (None, None);
        let found = CFeat_CI::from_bioseq(hnd, &SAnnotSelector::default())?;
        for it in &found {
            match it.get_data() {
                CSeqFeatData::e_Gene(_) => {
                    genes += 1;
                    gene = Some(it.get_mapped_feature());
                }
                CSeqFeatData::e_Cdregion(_) => {
                    cdregions += 1;
                    cdregion = Some(it.get_mapped_feature());
                }
                _ => {}
            }
        }
        if genes == 1
            && cdregions == 1
            && let (Some(gene), Some(cdregion), Some(taxname)) = (gene, cdregion, &source.org.taxname)
        {
            title = STR!(taxname, " ");
            let mut cds_label = string::new();
            feature::get_label(&cdregion, &mut cds_label, Some(scope))?;
            if taxname.eq_ignore_ascii_case(b"Drosophila melanogaster") {
                s_fly_cg_p_to_r(&mut cds_label);
            }
            title.extend(NStr::replace(&cds_label, b"isoform ", b"transcript variant "));
            title.extend(b" (");
            feature::get_label(&gene, &mut title, Some(scope))?;
            title.extend(b"), mRNA");
        }
    } else if title.is_empty()
        && is_nr
        && let Some(source) = &source
        && let Some(taxname) = &source.org.taxname
        && let Some(mol_info) = &mol_info
        && let Some(entry) = hnd.get_tse_info().x_get_base_object()
    {
        let feats = CBaseInfo_Ref::new(hnd.get_tse_info(), entry).x_get_complete_feats()?;
        if let Some(it) = feats.iter().find(|it| matches!(it.data, CSeqFeatData::e_Gene(_))) {
            title = STR!(taxname, " ");
            feature::get_label(it, &mut title, None)?;
            title.extend(b", ");
            title.extend_from_slice(match mol_info.get_biomol() {
                CMolInfo::eBiomol_pre_RNA => b"precursorRNA",
                CMolInfo::eBiomol_mRNA => b"mRNA",
                CMolInfo::eBiomol_rRNA => b"rRNA",
                CMolInfo::eBiomol_tRNA => b"tRNA",
                CMolInfo::eBiomol_snRNA => b"snRNA",
                CMolInfo::eBiomol_scRNA => b"scRNA",
                CMolInfo::eBiomol_cRNA => b"cRNA",
                CMolInfo::eBiomol_snoRNA => b"snoRNA",
                CMolInfo::eBiomol_transcribed_RNA => b"miscRNA",
                CMolInfo::eBiomol_ncRNA => b"ncRNA",
                CMolInfo::eBiomol_tmRNA => b"tmRNA",
                _ => b"" as &[u8],
            });
        }
    }

    while title.last().is_some_and(|c| b". ".contains(c)) {
        title.pop();
    }

    if title.is_empty()
        && let Some(pdb_id) = pdb_id
    {
        let mut pdb_it = CSeqdesc_CI::new(hnd, CSeqdesc_E_Choice::e_Pdb, 0)?;
        while let Some(it) = pdb_it.next()? {
            let CSeqdesc::e_Pdb(pdb) = &it else { continue };
            if let Some(compound) = pdb.compound.first() {
                let chain = pdb_id.get_chain() as u8;
                if matches!(chain, b' '..=b'~') {
                    title = STR!("Chain ", [chain], ", ");
                }
                title.extend_from_slice(compound);
                break;
            }
        }
    }

    if title.is_empty()
        && let Some(pat_id) = pat_id
    {
        let number: &[u8] = match &pat_id.cit.id {
            CId_pat_C_Id::e_Number(n) | CId_pat_C_Id::e_App_number(n) => n,
            _ => b"",
        };
        title = STR!("Sequence ", pat_id.seqid.to_string(), " from Patent ", pat_id.cit.country, " ", number);
    }

    if title.is_empty() && hnd.is_protein() {
        title = s_title_from_protein(hnd, scope, &mut organism)?;
        if !title.is_empty() {
            with_organism = true;
        }
    }

    if title.is_empty() && !htg_tech && hnd.get_inst().repr == CSeq_inst::eRepr_seg {
        title = s_title_from_segment(hnd, scope)?;
    }

    if title.is_empty()
        && !htg_tech
        && let Some(source) = &source
    {
        title = s_title_from_bio_source(source, tech, b"", false);
        if title.is_empty() {
            title = b"No definition line found".to_vec();
        }
    }

    if is_tsa && !title.is_empty() {
        prefix = "TSA: ";
    } else if third_party && !title.is_empty() {
        let tpa_start = s_starts_with_nocase(&title, b"TPA: ");
        if tpa_exp {
            if !s_starts_with_nocase(&title, b"TPA_exp:") {
                prefix = "TPA_exp: ";
                if tpa_start {
                    title.drain(..5);
                }
            }
        } else if tpa_inf {
            if !s_starts_with_nocase(&title, b"TPA_inf:") {
                prefix = "TPA_inf: ";
                if tpa_start {
                    title.drain(..5);
                }
            }
        } else if !tpa_start {
            prefix = "TPA: ";
        }
    }

    let has = |what: &[u8]| find_str(&title, what, 0) != NPOS;
    match tech {
        CMolInfo::eTech_htgs_0 => {
            if !has(b"LOW-PASS") {
                suffix = b", LOW-PASS SEQUENCE SAMPLING".to_vec();
            }
        }
        CMolInfo::eTech_htgs_1 | CMolInfo::eTech_htgs_2 => {
            if htgs_draft && !has(b"WORKING DRAFT") {
                suffix = b", WORKING DRAFT SEQUENCE".to_vec();
            } else if !htgs_draft && !htgs_cancelled && !has(b"SEQUENCING IN") {
                suffix = b", *** SEQUENCING IN PROGRESS ***".to_vec();
            }

            if hnd.get_inst().repr == CSeq_inst::eRepr_delta {
                let un = if tech == CMolInfo::eTech_htgs_1 { "un" } else { "" };
                let mut pieces = 1;
                let mut it = CSeqMap_CI::new(&hnd.get_seq_map()?, Some(scope), &SSeqMapSelector::with_flags(CSeqMap::fFindGap, 0), 0)?;
                while it.is_valid() {
                    pieces += 1;
                    it.next(true)?;
                }
                if pieces != 1 {
                    suffix.extend(STR!(", ", pieces.to_string(), " ", un, "ordered pieces"));
                }
            }
        }
        CMolInfo::eTech_htgs_3 => {
            if !has(b"complete sequence") {
                suffix = b", complete sequence".to_vec();
            }
        }
        CMolInfo::eTech_est => {
            if !has(b"mRNA sequence") {
                suffix = b", mRNA sequence".to_vec();
            }
        }
        CMolInfo::eTech_sts => {
            if !has(b"sequence tagged site") {
                suffix = b", sequence tagged site".to_vec();
            }
        }
        CMolInfo::eTech_survey => {
            if !has(b"genomic survey sequence") {
                suffix = b", genomic survey sequence".to_vec();
            }
        }
        CMolInfo::eTech_wgs => {
            if wgs_master {
                if !has(b"whole genome shotgun sequencing project") {
                    suffix = b", whole genome shotgun sequencing project".to_vec();
                }
            } else if !has(b"whole genome shotgun sequence") {
                if let Some(source) = &source {
                    let orgnl = s_organelle_name(source.get_genome(), fON_wgs);
                    if !orgnl.is_empty() && !has(orgnl.as_bytes()) {
                        suffix = STR!(" ", orgnl);
                    }
                }
                suffix.extend_from_slice(b", whole genome shotgun sequence");
            }
        }
        CMolInfo::eTech_tsa => {
            // (the same for a master)
            if !has(b"transcriptome shotgun assembly project") {
                suffix.extend_from_slice(b", transcriptome shotgun assembly project");
            }
        }
        _ => {}
    }

    if with_organism {
        // fGetTitle_Organism is only set for proteins without a title.
        if organism.is_empty() {
            organism = match &source {
                Some(source) => source.org.taxname.clone(),
                None => match seqdesc_ci_first(hnd, CSeqdesc_E_Choice::e_Org, 0)? {
                    Some(CSeqdesc::e_Org(org)) => org.taxname,
                    _ => None,
                },
            }
            .unwrap_or_default();
        }
        if !organism.is_empty() && find_str(&title, &organism, 0) == NPOS {
            suffix.extend(STR!(" [", organism, "]"));
        }
    }
    Ok(STR!(prefix, title, suffix))
}

fn s_describe_clones(clone: &[u8], pooled: bool) -> string {
    let mut count = 1;
    let mut pos = find(clone, b';', 0);
    while pos != NPOS {
        count += 1;
        pos = find(clone, b';', pos + 1);
    }
    if pooled {
        b", pooled multiple clones".to_vec()
    } else if count > 3 {
        STR!(", ", count.to_string(), " clones,")
    } else {
        STR!(" clone ", clone)
    }
}

fn s_ends_with_strain(name: &[u8], strain: &[u8]) -> bool {
    if strain.len() >= name.len() {
        return false;
    }
    let mut pos = find(name, b' ', 0);
    if pos == NPOS {
        return false;
    }
    pos = find(name, b' ', pos + 1);
    if pos == NPOS || pos + strain.len() >= name.len() {
        return false;
    }
    // XXX - the C Toolkit starts looking unnecessarily early, which could
    // (at least in theory) lead to false negatives.
    pos = find_str(&name.to_ascii_lowercase(), &strain.to_ascii_lowercase(), name.len() - strain.len() - 1);
    if pos == name.len() - strain.len() {
        true
    } else {
        pos == name.len() - strain.len() - 1 && name[pos - 1] == b'\'' && name[name.len() - 1] == b'\''
    }
}

fn s_title_from_bio_source(source: &CBioSource, tech: i32, suffix: &[u8], pooled_clones: bool) -> string {
    let mut name = string::new();
    let (mut chromosome, mut clone, mut map_, mut plasmid, mut strain, mut sfx) = (string::new(), string::new(), string::new(), string::new(), string::new(), string::new());
    let org = &source.org;

    if let Some(taxname) = &org.taxname {
        name = taxname.clone();
    }

    if !suffix.is_empty() {
        sfx = STR!(" ", suffix);
    }

    for it in source.subtype.iter().flatten() {
        match it.subtype {
            CSubSource::eSubtype_chromosome => {
                chromosome = STR!(" chromosome ", it.name);
                if suffix == it.name {
                    sfx.clear();
                }
            }
            CSubSource::eSubtype_clone => clone = s_describe_clones(&it.name, pooled_clones),
            CSubSource::eSubtype_map => map_ = STR!(" map ", it.name),
            CSubSource::eSubtype_plasmid_name => {
                // omit otherwise
                if tech == CMolInfo::eTech_wgs {
                    plasmid = STR!(" plasmid ", it.name);
                    if suffix == it.name {
                        sfx.clear();
                    }
                }
            }
            _ => {}
        }
    }

    for it in org.orgname.iter().flat_map(|orgname| orgname.mod_.iter().flatten()) {
        let subname = &it.subname;
        if it.subtype == COrgMod::eSubtype_strain && !s_ends_with_strain(&name, subname) {
            strain = STR!(" strain ", subname[..find(subname, b';', 0).min(subname.len())]);
        }
    }

    let mut title = NStr::truncate_spaces(&STR!(name, strain, chromosome, clone, map_, plasmid, sfx)).to_vec();
    if let Some(c) = title.first_mut() {
        c.make_ascii_uppercase();
    }

    title
}

fn s_organelle_name(genome: i32, flags: i32) -> &'static str {
    match genome {
        // unknown, genomic
        CBioSource::eGenome_chloroplast => "chloroplast",
        CBioSource::eGenome_chromoplast => "chromoplast",
        CBioSource::eGenome_kinetoplast => "kinetoplast",
        CBioSource::eGenome_mitochondrion => {
            if flags & (fON_with_plasmid | fON_wgs) == 0 {
                "mitochondrion"
            } else {
                "mitochondrial"
            }
        }
        CBioSource::eGenome_plastid => "plastid",
        CBioSource::eGenome_macronuclear if flags & fON_wgs == 0 => "macronuclear",
        CBioSource::eGenome_extrachrom if flags & fON_wgs == 0 => "extrachromosomal",
        CBioSource::eGenome_plasmid if flags & fON_wgs == 0 => "plasmid",
        // transposon, insertion-seq
        CBioSource::eGenome_cyanelle => "cyanelle",
        CBioSource::eGenome_proviral if flags & fON_virus == 0 => {
            if flags & (fON_with_plasmid | fON_wgs) == 0 {
                "provirus"
            } else {
                "proviral"
            }
        }
        CBioSource::eGenome_virion if flags & fON_virus == 0 => "virus",
        CBioSource::eGenome_nucleomorph if flags & fON_wgs == 0 => "nucleomorph",
        CBioSource::eGenome_apicoplast => "apicoplast",
        CBioSource::eGenome_leucoplast => "leucoplast",
        CBioSource::eGenome_proplastid => {
            if flags & fON_wgs == 0 {
                "protoplast"
            } else {
                "proplastid"
            }
        }
        CBioSource::eGenome_endogenous_virus if flags & fON_wgs != 0 => "endogenous virus",
        CBioSource::eGenome_hydrogenosome if flags & fON_wgs != 0 => "hydrogenosome",
        CBioSource::eGenome_chromosome if flags & fON_wgs != 0 => "chromosome",
        CBioSource::eGenome_chromatophore if flags & fON_wgs != 0 => "chromatophore",
        _ => "",
    }
}

fn x_title_from_chromosome(source: &CBioSource, mol_info: &CMolInfo) -> string {
    let (mut chromosome, mut segment, mut plasmid_name) = (string::new(), string::new(), string::new());
    let mut is_plasmid = false;
    let mut flags = 0;

    let Some(name) = &source.org.taxname else { return string::new() };

    let lc_name = name.to_ascii_lowercase();
    let has = |s: &[u8], what: &[u8]| find_str(s, what, 0) != NPOS;

    if has(&lc_name, b"virus") || has(&lc_name, b"phage") {
        flags |= fON_virus;
    }

    for it in source.subtype.iter().flatten() {
        match it.subtype {
            CSubSource::eSubtype_chromosome => chromosome = it.name.clone(),
            CSubSource::eSubtype_segment => segment = it.name.clone(),
            CSubSource::eSubtype_plasmid_name => {
                plasmid_name = it.name.clone();
                let lc_plasmid = plasmid_name.to_ascii_lowercase();
                if !has(&lc_plasmid, b"plasmid") && !has(&lc_plasmid, b"element") {
                    plasmid_name = STR!("plasmid ", plasmid_name);
                }
                flags |= fON_with_plasmid;
            }
            _ => {}
        }
    }

    let orgnl = s_organelle_name(source.get_genome(), flags);
    if source.get_genome() == CBioSource::eGenome_plasmid {
        is_plasmid = true;
    }

    let (seq_tag, gen_tag) = match mol_info.get_completeness() {
        CMolInfo::eCompleteness_partial | CMolInfo::eCompleteness_no_left | CMolInfo::eCompleteness_no_right | CMolInfo::eCompleteness_no_ends => (", partial sequence", ", genome"),
        _ => (", complete sequence", ", complete genome"),
    };

    if has(&lc_name, b"plasmid") {
        STR!(name, seq_tag)
    } else if is_plasmid {
        if plasmid_name.is_empty() { STR!(name, " unnamed plasmid", seq_tag) } else { STR!(name, " ", plasmid_name, seq_tag) }
    } else if !plasmid_name.is_empty() {
        if orgnl.is_empty() { STR!(name, " ", plasmid_name, seq_tag) } else { STR!(name, " ", orgnl, " ", plasmid_name, seq_tag) }
    } else if !orgnl.is_empty() {
        if chromosome.is_empty() { STR!(name, " ", orgnl, gen_tag) } else { STR!(name, " ", orgnl, " chromosome ", chromosome, seq_tag) }
    } else if !segment.is_empty() {
        if !has(&segment, b"DNA") && !has(&segment, b"RNA") && !has(&segment, b"segment") && !has(&segment, b"Segment") {
            STR!(name, " segment ", segment, seq_tag)
        } else {
            STR!(name, " ", segment, seq_tag)
        }
    } else if !chromosome.is_empty() {
        STR!(name, " chromosome ", chromosome, seq_tag)
    } else {
        STR!(name, gen_tag)
    }
}

fn s_title_from_chromosome(source: &CBioSource, mol_info: &CMolInfo) -> string {
    let mut result = x_title_from_chromosome(source, mol_info);
    result = NStr::replace(&result, b"Plasmid", b"plasmid");
    result = NStr::replace(&result, b"Element", b"element");
    if let Some(c) = result.first_mut() {
        c.make_ascii_uppercase();
    }
    result
}

/// The name, and the location of the coding region
fn s_get_protein_name(handle: &CBioseq_Handle, scope: &CScope) -> Result<(string, Option<CSeq_loc>), CException> {
    let everywhere = CSeq_loc::e_Whole(handle.get_access_seq_id_handle()?);
    let prot_feat = get_best_overlapping_feat(&everywhere, CSeqFeatData_E_Choice::e_Prot, eOverlap_Contained, scope)?;
    let prot = prot_feat.as_ref().and_then(|x| if let CSeqFeatData::e_Prot(prot) = x.get_data() { Some(prot) } else { None });

    let cds_loc = get_mapped_cds_for_product(handle)?.map(|cds_feat| cds_feat.get_original_feature().location.clone());

    let gene_feat = match &cds_loc {
        Some(cds_loc) => get_overlapping_gene(cds_loc, scope, eTransSplicing_Auto)?,
        None => None,
    };
    let gene = gene_feat.as_ref().and_then(|x| if let CSeqFeatData::e_Gene(gene) = &x.data { Some(gene) } else { None });

    let first = |x: &Option<Vec<string>>| x.as_ref().and_then(|x| x.first().cloned());
    let not_empty = |x: &Option<string>| x.clone().filter(|x| !x.is_empty());
    let name = if let Some(mut result) = prot.and_then(|prot| first(&prot.name)) {
        // just the first
        if result.eq_ignore_ascii_case(b"hypothetical protein")
            && let Some(locus_tag) = gene.and_then(|gene| gene.locus_tag.as_ref())
        {
            result.extend(STR!(" ", locus_tag));
        }
        result
    } else if let Some(desc) = prot.and_then(|prot| not_empty(&prot.desc)) {
        desc
    } else if let Some(activity) = prot.and_then(|prot| first(&prot.activity)) {
        activity
    } else if let Some(gene_name) = gene.and_then(|gene| not_empty(&gene.locus).or_else(|| first(&gene.syn)).or_else(|| not_empty(&gene.desc))).filter(|x| !x.is_empty()) {
        STR!(gene_name, " gene product")
    } else {
        b"unnamed protein product".to_vec()
    };
    Ok((name, cds_loc))
}

fn s_title_from_protein(handle: &CBioseq_Handle, scope: &CScope, organism: &mut string) -> Result<string, CException> {
    let (result, cds_loc) = s_get_protein_name(handle, scope)?;

    // Find organism name (must be specifically associated with this Bioseq)
    let mut org = match seqdesc_ci_first(handle, CSeqdesc_E_Choice::e_Source, 1)? {
        Some(CSeqdesc::e_Source(source)) => Some(source.org),
        _ => None,
    };
    if org.is_none()
        && let Some(cds_loc) = &cds_loc
        && let Some(it) = CFeat_CI::from_loc(scope, cds_loc, &SAnnotSelector::from_feat_type(CSeqFeatData_E_Choice::e_Biosrc))?.first()
        && let CSeqFeatData::e_Biosrc(biosrc) = it.get_data()
    {
        org = Some(biosrc.org.clone());
    }
    if let Some(taxname) = org.and_then(|org| org.taxname) {
        *organism = taxname;
    }
    Ok(result)
}

fn s_title_from_segment(handle: &CBioseq_Handle, scope: &CScope) -> Result<string, CException> {
    let (mut organism, mut product, mut locus, mut strain, mut clone, mut isolate) = (string::new(), string::new(), string::new(), string::new(), string::new(), string::new());
    let mut completeness = "complete";

    if let Some(CSeqdesc::e_Source(src)) = seqdesc_ci_first(handle, CSeqdesc_E_Choice::e_Source, 0)? {
        if let Some(taxname) = &src.org.taxname {
            organism = taxname.clone();
            for r#mod in src.org.orgname.iter().filter_map(|x| x.mod_.as_ref()).flatten() {
                if r#mod.subtype == COrgMod::eSubtype_strain {
                    if !organism.ends_with(&r#mod.subname) {
                        strain = r#mod.subname.clone();
                    }
                    break;
                } else if r#mod.subtype == COrgMod::eSubtype_isolate {
                    isolate = r#mod.subname.clone();
                    break;
                }
            }
        }
        for ssrc in src.subtype.iter().flatten() {
            if ssrc.subtype == CSubSource::eSubtype_clone {
                clone = s_describe_clones(&ssrc.name, false);
            }
        }
    }
    if organism.is_empty() {
        organism = b"Unknown".to_vec();
    }

    let Some(CSeq_ext::e_Seg(seg)) = &handle.get_inst().ext else {
        NCBI_THROW!(CObjMgrException, eInvalidHandle, "GetTitle(): the segments of a segmented sequence are not set")
    };
    let everywhere = CSeq_loc::e_Mix(CSeq_loc_mix(seg.0.clone()));
    let found = CFeat_CI::from_loc(scope, &everywhere, &SAnnotSelector::from_feat_type(CSeqFeatData_E_Choice::e_Cdregion))?;
    let cds_found = !found.is_empty();
    // the first with a product
    if let Some(it) = found.iter().find(|it| it.is_set_product()) {
        if it.is_set_partial() {
            completeness = "partial";
        }
        if let Some(prot_feat) = get_best_overlapping_feat(it.get_product()?, CSeqFeatData_E_Choice::e_Prot, eOverlap_Interval, scope)?
            && let CSeqFeatData::e_Prot(prot) = prot_feat.get_data()
            && let Some(name) = prot.name.as_ref().and_then(|x| x.first())
        {
            product = name.clone();
        }
        if let Some(gene_feat) = get_overlapping_gene(it.get_location(), scope, eTransSplicing_Auto)?
            && let CSeqFeatData::e_Gene(gene) = &gene_feat.data
            && let Some(name) = gene.locus.as_ref().or_else(|| gene.syn.as_ref().and_then(|x| x.first()))
        {
            locus = name.clone();
        }
    }

    let mut result = organism;
    if !cds_found {
        if !strain.is_empty() {
            result.extend(STR!(" strain ", strain));
        } else if !clone.is_empty() && find_str(&clone, b" clone ", 0) != NPOS {
            result.extend(&clone);
        } else if !isolate.is_empty() {
            result.extend(STR!(" isolate ", isolate));
        }
    }
    if !product.is_empty() {
        result.extend(STR!(" ", product));
    }
    if !locus.is_empty() {
        result.extend(STR!(" (", locus, ")"));
    }
    if !product.is_empty() || !locus.is_empty() {
        result.extend(STR!(" gene, ", completeness, " cds"));
    }
    Ok(NStr::truncate_spaces(&result).to_vec())
}

fn s_fly_cg_p_to_r(s: &mut string) {
    let mut pos = 0;
    let len = s.len();
    // past the end there is a NUL, which strchr finds, too
    let at = |s: &string, i: usize| s.get(i).copied().unwrap_or(0);
    loop {
        pos = find_str(s, b"CG", pos);
        if pos == NPOS {
            break;
        }
        if pos > 0 && !isspace(s[pos - 1]) {
            pos += 2;
            continue;
        }
        pos += 2;
        while pos + 3 < len && s[pos].is_ascii_digit() {
            pos += 1;
        }
        if at(s, pos) == b'-' && at(s, pos + 1) == b'P' && at(s, pos + 2).is_ascii_alphabetic() && (pos + 3 == len || b" ,;\0".contains(&at(s, pos + 3))) {
            s[pos + 1] = b'R';
        }
    }
}
