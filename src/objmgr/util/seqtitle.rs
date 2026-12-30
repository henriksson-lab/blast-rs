//! objmgr/util/seqtitle: `sequence::GetTitle`, the older way to get a title of a sequence. Only makembindex and windowmasker
//! use it, with the default flags.
//!
//! Left out: what needs features (titles of proteins, RefSeq RNAs and segmented sequences that don't have one), and the count of
//! the pieces of unfinished HTGS records. These give an error.
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find, find_str};
use crate::corelib::{NPOS, string};
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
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
    } else if title.is_empty() && source.is_some() && (is_nm || (is_nr && mol_info.is_some() && source.as_ref().is_some_and(|s| s.org.taxname.is_some()))) {
        NCBI_THROW!(CObjMgrException, eNotImplemented, "GetTitle() of RefSeq RNAs without a title is not supported in this version, as it needs the features");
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
        NCBI_THROW!(CObjMgrException, eNotImplemented, "GetTitle() of proteins without a title is not supported in this version, as it needs the features");
    }

    if title.is_empty() && !htg_tech && hnd.get_inst().repr == CSeq_inst::eRepr_seg {
        NCBI_THROW!(CObjMgrException, eNotImplemented, "GetTitle() of segmented sequences without a title is not supported in this version, as it needs the features");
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
                NCBI_THROW!(CObjMgrException, eNotImplemented, "GetTitle() of unfinished HTGS records in pieces is not supported in this version");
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

    // fGetTitle_Organism is only set for proteins without a title.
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
