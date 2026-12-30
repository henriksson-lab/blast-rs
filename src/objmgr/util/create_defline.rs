//! objmgr/util/create_defline: the title of a sequence.
//!
//! Left out: `CSeqEntryIndex`, and the flag fShowModifiers (`x_GetModifiers`).
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::*;
use super::autodef::CAutoDef;
use super::autodef_mod_combo::CAutoDefModifierCombo;
use super::autodef_options::CAutoDefOptions;
use super::feature::{self, CFeatTree};
use super::seq_loc_util::*;
use super::sequence::*;
use crate::objects::seq::seq_loc_reverse_complementer::get_reverse_complement;
use crate::objects::seqfeat::*;
use crate::objects::seqloc::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::feat_ci::{CFeat_CI, CMappedFeat};
use crate::objmgr::objmgr_exception::CObjMgrException;
use crate::objmgr::scope::CScope;
use crate::objmgr::seq_map::CSeqMap;
use crate::objmgr::seq_map_ci::{CSeqMap_CI, SSeqMapSelector};
use crate::objmgr::seqdesc_ci::CSeqdesc_CI;
use crate::{NCBI_THROW, STR};

/// `CDeflineGenerator::EUserFlags`
pub type TUserFlags = i32;
/// Generate fresh titles unconditionally.
pub const fIgnoreExisting: TUserFlags = 1 << 0;
/// List all relevant proteins, not just one.
pub const fAllProteinNames: TUserFlags = 1 << 1;
/// Never use related sequences' annotations.
pub const fLocalAnnotsOnly: TUserFlags = 1 << 2;
/// Use GPipe defaults.
pub const fGpipeMode: TUserFlags = 1 << 3;
/// Do not add organism suffix to proteins.
pub const fOmitTaxonomicName: TUserFlags = 1 << 4;
/// Generate FASTA defline
pub const fFastaFormat: TUserFlags = 1 << 8;
/// Disable internal call to  auto-def
pub const fDoNotUseAutoDef: TUserFlags = 1 << 9;
/// do not strip/add prefix or suffix
pub const fLeavePrefixSuffix: TUserFlags = 1 << 10;

/// Joins the parts of a title. The original's m_ShowMods is only set by `x_GetModifiers`.
#[derive(Default)]
struct CDefLineJoiner {
    m_Joiner: string,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum EHidePart {
    eHideNone,
    eHideType,
}
use EHidePart::*;

impl CDefLineJoiner {
    fn add(&mut self, name: &str, value: &[u8], hide: EHidePart) {
        if hide == eHideNone && !name.is_empty() {
            self.m_Joiner.push(b' ');
            self.m_Joiner.extend_from_slice(name.as_bytes());
        }
        if !value.is_empty() {
            self.m_Joiner.push(b' ');
            self.m_Joiner.extend_from_slice(value);
        }
    }

    fn join(&self) -> string {
        self.m_Joiner.clone()
    }
}

const s_tpaPrefixList: [&[u8]; 14] = [
    b"MAG ",
    b"MAG:",
    b"MULTISPECIES:",
    b"TLS:",
    b"TPA:",
    b"TPA_exp:",
    b"TPA_inf:",
    b"TPA_reasm:",
    b"TPA_asm:",
    b"TSA:",
    b"UNVERIFIED_ORG:",
    b"UNVERIFIED_ASMBLY:",
    b"UNVERIFIED_CONTAM:",
    b"UNVERIFIED:",
];

/// Remove spaces next to spaces, commas, semicolons and brackets.
///
/// The original reads after the end of a text that ends in ", " and further commas or spaces.
fn x_clean_and_compress(instr: &[u8], is_prot: bool) -> string {
    let start = instr.iter().position(|&c| c != b' ').unwrap_or(instr.len());
    let end = instr.iter().rposition(|&c| c != b' ').map_or(start, |p| p + 1);
    let input = &instr[start..end];
    let Some((&first, mut rest)) = input.split_first() else { return string::new() };
    let mut out = string::with_capacity(input.len());
    let mut curr = first;
    // the character before, for comparison
    let mut prev = first;

    while let Some((&c, r)) = rest.split_first() {
        let mut next = c;
        rest = r;
        let two_chars = [prev, next];
        prev = next;
        match &two_chars {
            // replace double commas with comma and space
            b",," => {
                out.push(curr);
                next = b' ';
            }
            // skip multiple spaces (only print last one)
            b"  " => {}
            // skip space after bracket
            b"( " => {
                next = curr;
                prev = curr;
            }
            // skip space before bracket
            b" )" => {}
            // swap space and comma or semicolon
            b" ," | b" ;" => {
                out.push(next);
                next = curr;
                prev = curr;
            }
            b", " | b"; " => {
                out.push(curr);
                out.push(b' ');
                while next == b' ' || next == two_chars[0] {
                    let Some((&c, r)) = rest.split_first() else {
                        next = 0;
                        break;
                    };
                    next = c;
                    rest = r;
                }
                prev = next;
            }
            _ => out.push(curr),
        }
        curr = next;
    }

    // `char` is signed: a character of more than one byte at the end loses its last one
    if curr as i8 > 0 && curr != b' ' {
        out.push(curr);
    }

    if is_prot {
        out = NStr::replace(&out, b". [", b" [");
        out = NStr::replace(&out, b", [", b" [");
    }
    out
}

/// `CFeat_CI(bsh, type)`
fn s_features(bsh: &CBioseq_Handle, type_: CSeqFeatData_E_Choice) -> Result<Vec<CMappedFeat>, CException> {
    CFeat_CI::from_bioseq(bsh, &SAnnotSelector::from_feat_type(type_))
}

fn x_fly_cg_p_to_r(s: &mut string) {
    // s =~ s/\b(CG\d*-)P([[:alpha:]])\b/$1R$2/g, more or less.
    let mut pos = 0;
    let len = s.len();
    while pos + 3 < len {
        let Some(found) = s[pos..].windows(2).position(|w| w == b"CG") else { break };
        pos += found;
        if pos > 0 && !matches!(s[pos - 1], b' ' | 9..=13) {
            pos += 2;
            continue;
        }
        pos += 2;
        while pos + 3 < len && s[pos].is_ascii_digit() {
            pos += 1;
        }
        // past the end there is a NUL, which strchr finds, too
        let at = |i: usize| s.get(i).copied().unwrap_or(0);
        if at(pos) == b'-' && at(pos + 1) == b'P' && at(pos + 2).is_ascii_alphabetic() && b" ,;\0".contains(&at(pos + 3)) {
            s[pos + 1] = b'R';
        }
    }
}

fn s_remove_bracketed_org_from_end(str: &[u8], taxname: &[u8]) -> string {
    if taxname.is_empty() || str.len() < 5 || !str.ends_with(b"]") {
        return str.to_vec();
    }
    let Some(cp) = str.iter().rposition(|&c| c == b'[') else { return str.to_vec() };
    let suffix = &str[cp + 1..];
    if !suffix.starts_with(b"NAD") && suffix.len() == taxname.len() + 1 && suffix.starts_with(taxname) {
        return x_clean_and_compress(&str[..cp], true);
    }
    str.to_vec()
}

/// The words of `CLowQualityTextFsm`, which does not regard case
fn x_cds_has_low_quality_exception(sft: &CSeq_feat) -> bool {
    matches!(sft.data, CSeqFeatData::e_Cdregion(_))
        && sft.except == Some(true)
        && sft.except_text.as_ref().is_some_and(|str| {
            [&b"heterogeneous population sequenced"[..], b"low-quality sequence region", b"unextendable partial coding region"].iter().any(|word| s_find_nocase(str, word))
        })
}

/// Gets longest protein on Bioseq, parts set, or seg set, even if not full-length
fn x_get_longest_protein(bsh: &CBioseq_Handle) -> Result<Option<CMappedFeat>, CException> {
    let scope = bsh.get_scope();
    let mut longest = 0;
    let mut bestprocessed = CProt_ref::eProcessed_not_set;
    let mut prot_feat = None;
    for feat in s_features(bsh, CSeqFeatData_E_Choice::e_Prot)? {
        let prp = feat.get_original_feature()?.data.get_prot()?;
        let processed = prp.processed.unwrap_or(CProt_ref::eProcessed_not_set);
        let prot_length = get_length(&feat.get_original_feature()?.location, Some(scope))?;
        // unprocessed 0 preferred over preprotein 1 preferred over mat peptide 2
        if prot_length > longest || (prot_length == longest && processed < bestprocessed) {
            prot_feat = Some(feat);
            longest = prot_length;
            bestprocessed = processed;
        }
    }
    if prot_feat.is_some() {
        return Ok(prot_feat);
    }
    let everywhere = CSeq_loc::e_Whole(bsh.get_access_seq_id_handle()?);
    get_best_overlapping_feat(&everywhere, CSeqFeatData_E_Choice::e_Prot, eOverlap_Contained, scope)
}

/// Strip trailing periods, commas, and spaces, unless there is nothing else
fn x_strip_trailing(str: &mut string) {
    if let Some(pos) = str.iter().rposition(|c| !b".,;~ ".contains(c)) {
        str.truncate(pos + 1);
    }
}

/// `x_GetSourceFeatViaCDS`: the organism of the source feature at the coding region
fn x_get_source_feat_via_cds(bsh: &CBioseq_Handle) -> Result<Option<string>, CException> {
    let scope = bsh.get_scope();
    let Some(cds_feat) = get_mapped_cds_for_product(bsh)? else { return Ok(None) };
    let cds_loc = &cds_feat.get_original_feature()?.location;
    let find = |loc: &CSeq_loc| get_best_overlapping_feat_subtype(loc, CSeqFeatData::eSubtype_biosrc, eOverlap_SubsetRev, scope, fBestFeat_Defaults);
    let mut src_feat = find(cds_loc)?;
    if src_feat.is_none() {
        src_feat = find(&get_reverse_complement(cds_loc)?)?;
    }
    let Some(feat) = src_feat else { return Ok(None) };
    Ok(if let CSeqFeatData::e_Biosrc(src) = feat.get_data()? { src.org.taxname.clone() } else { None })
}

struct SSegSeqInfo {
    locus: string,
    product: string,
    completeness: &'static str,
}

fn x_get_seg_seq_info_via_cds(bsh: &CBioseq_Handle) -> Result<Option<SSegSeqInfo>, CException> {
    let scope = bsh.get_scope();
    let Some(CSeq_ext::e_Seg(seg)) = &bsh.get_inst().ext else {
        NCBI_THROW!(CObjMgrException, eNotImplemented, "x_GetSegSeqInfoViaCDS: not a segmented sequence")
    };
    let everywhere = CSeq_loc::e_Mix(CSeq_loc_mix(seg.0.clone()));
    let found = CFeat_CI::from_loc(scope, &everywhere, &SAnnotSelector::from_feat_type(CSeqFeatData_E_Choice::e_Cdregion))?;
    let Some(cds) = found.first().map(|x| x.get_original_feature()).transpose()? else { return Ok(None) };

    let mut ret = SSegSeqInfo { locus: string::new(), product: string::new(), completeness: "complete" };
    feature::get_label(cds, &mut ret.product, Some(scope))?;
    if cds.partial.is_some() {
        ret.completeness = "partial";
    }
    for sfx in cds.xref.iter().flatten() {
        if let Some(CSeqFeatData::e_Gene(gr)) = &sfx.data
            && let Some(locus) = gr.locus.as_ref().or_else(|| gr.syn.as_ref().and_then(|x| x.first()))
        {
            ret.locus = locus.clone();
        }
    }
    if ret.locus.is_empty()
        && let Some(gene) = get_best_overlapping_feat_subtype(&cds.location, CSeqFeatData::eSubtype_gene, eOverlap_Contained, scope, fBestFeat_Defaults)?
    {
        feature::get_label(&*gene.get_mapped_feature()?, &mut ret.locus, Some(scope))?;
    }
    Ok(Some(ret))
}

fn s_find(s: &[u8], what: &[u8]) -> bool {
    NStr::contains(s, what)
}

fn s_find_nocase(s: &[u8], what: &[u8]) -> bool {
    what.is_empty() || s.windows(what.len()).any(|w| w.eq_ignore_ascii_case(what))
}

/// `NStr::Find(s, what, eNocase, eReverseSearch)`
fn s_rfind_nocase(s: &[u8], what: &[u8]) -> Option<usize> {
    if what.is_empty() || s.len() < what.len() {
        return None;
    }
    s.windows(what.len()).rposition(|w| w.eq_ignore_ascii_case(what))
}

/// The text before the first semicolon
fn s_first_part(s: &[u8]) -> &[u8] {
    s.split(|&c| c == b';').next().unwrap_or(b"")
}

fn s_is_virus_or_phage(taxname: &[u8]) -> bool {
    s_find_nocase(taxname, b"virus") || s_find_nocase(taxname, b"phage")
}

fn s_ends_with_strain(taxname: &[u8], strain: &[u8]) -> bool {
    // return NStr::EndsWith (taxname, strain, NStr::eNocase);
    if strain.len() >= taxname.len() {
        return false;
    }
    if taxname.iter().filter(|&&c| c == b' ').count() < 2 {
        return false;
    }
    let pos = s_rfind_nocase(taxname, strain);
    if pos == Some(taxname.len() - strain.len()) {
        // check for space to avoid fortuitous match to end of taxname
        let ch = taxname[taxname.len() - strain.len() - 1];
        if ch.is_ascii_punctuation() || matches!(ch, b' ' | b'\t'..=b'\r') {
            return true;
        }
    } else if let Some(pos) = pos
        && pos == taxname.len() - strain.len() - 1
        && pos > 0
        && taxname[pos - 1] == b'\''
        && taxname[taxname.len() - 1] == b'\''
    {
        return true;
    }
    false
}

fn s_remove_colons_and_white_space(str: &[u8]) -> string {
    str.iter().copied().filter(|c| !matches!(c, b':' | b' ' | b'\t')).collect()
}

fn s_remove_white_space(str: &[u8]) -> string {
    str.iter().copied().filter(|c| !matches!(c, b' ' | b'\t')).collect()
}

fn s_add_voucher_and_isolate(taxname: &[u8], strain: &[u8], specimen_voucher: &[u8], isolate: &[u8], joiner: &mut CDefLineJoiner) {
    if !specimen_voucher.is_empty() {
        // add voucher if different from strain
        if strain.is_empty() || s_remove_colons_and_white_space(strain) != s_remove_colons_and_white_space(specimen_voucher) {
            joiner.add("voucher", specimen_voucher, eHideNone);
        }
    }
    if !isolate.is_empty() && isolate != specimen_voucher {
        // add isolate if different from voucher
        if !s_ends_with_strain(taxname, isolate) && s_remove_colons_and_white_space(specimen_voucher) != s_remove_white_space(isolate) {
            joiner.add("isolate", isolate, eHideNone);
        }
    }
}

/// Strip trailing periods, commas, semicolons, etc.
fn s_trim_main_title(str: &mut string) {
    s_trim_end(str, b".,;~ ");
}

/// Remove some characters at the end, but not if there are no others
fn s_trim_end(str: &mut string, chars: &[u8]) {
    if let Some(pos) = str.iter().rposition(|c| !chars.contains(c)) {
        str.truncate(pos + 1);
    }
}

fn s_trim_start(str: &mut string) {
    let n = str.iter().position(|&c| c != b' ').unwrap_or(str.len());
    str.drain(..n);
}

fn s_title_ends_in_organism(title: &[u8], taxname: &[u8]) -> Option<usize> {
    let len1 = title.len();
    let len2 = taxname.len();
    if len1 > len2 + 4 {
        let idx = len1 - len2 - 3;
        if title[idx] == b' ' && title[idx + 1] == b'[' && title[len1 - 1] == b']' {
            let pos = s_rfind_nocase(title, taxname);
            if pos == Some(idx + 2) {
                return Some(idx + 1);
            }
        }
    }
    None
}

const s_proteinOrganellePrefix: [&str; 23] = [
    "",
    "",
    "chloroplast",
    "chromoplast",
    "kinetoplast",
    "mitochondrion",
    "plastid",
    "macronuclear",
    "",
    "plasmid",
    "",
    "",
    "cyanelle",
    "",
    "",
    "nucleomorph",
    "apicoplast",
    "leucoplast",
    "protoplast",
    "endogenous virus",
    "hydrogenosome",
    "",
    "chromatophore",
];

/// Class for computing sequences' titles ("definitions").
#[derive(Default)]
pub struct CDeflineGenerator {
    // ignore existing title is forced for certain types
    m_Reconstruct: bool,
    m_AllProtNames: bool,
    m_LocalAnnotsOnly: bool,
    m_GpipeMode: bool,
    m_OmitTaxonomicName: bool,
    m_FastaFormat: bool,

    // seq-inst fields
    m_IsNA: bool,
    m_IsAA: bool,
    m_Topology: CSeq_inst_ETopology,
    m_Length: TSeqPos,
    m_IsSeg: bool,
    m_IsDelta: bool,
    m_IsVirtual: bool,
    m_IsMap: bool,

    // seq-id fields
    m_IsNC: bool,
    m_IsNM: bool,
    m_IsNR: bool,
    m_IsNZ: bool,
    m_IsPatent: bool,
    m_IsPDB: bool,
    m_IsWP: bool,
    m_ThirdParty: bool,
    m_WGSMaster: bool,
    m_TSAMaster: bool,
    m_TLSMaster: bool,
    m_MainTitle: string,
    m_GeneralStr: string,
    m_GeneralId: i32,
    m_PatentCountry: string,
    m_PatentNumber: string,
    m_PatentSequence: i32,
    m_PDBChain: i32,
    m_PDBChainID: string,

    // molinfo fields
    m_MIBiomol: CMolInfo_EBiomol,
    m_MITech: CMolInfo_ETech,
    m_MICompleteness: CMolInfo_ECompleteness,
    m_HTGTech: bool,
    m_HTGSUnfinished: bool,
    m_IsTLS: bool,
    m_IsTSA: bool,
    m_IsWGS: bool,
    m_IsEST_STS_GSS: bool,

    // genbank or embl block keyword fields
    m_HTGSCancelled: bool,
    m_HTGSDraft: bool,
    m_HTGSPooled: bool,
    m_TPAExp: bool,
    m_TPAInf: bool,
    m_TPAReasm: bool,
    m_Unordered: bool,

    // pdb block fields
    m_PDBCompound: string,

    // biosource fields
    m_Source: Option<CBioSource>,
    m_Taxname: string,
    m_Genus: string,
    m_Species: string,
    m_Multispecies: bool,
    m_Genome: CBioSource_EGenome,
    m_IsPlasmid: bool,
    m_IsChromosome: bool,
    m_Organelle: string,
    m_FirstSuperKingdom: string,
    m_SecondSuperKingdom: string,
    m_IsCrossKingdom: bool,

    // subsource fields
    m_Chromosome: string,
    m_LinkageGroup: string,
    m_Clone: string,
    m_has_clone: bool,
    m_Map: string,
    m_Plasmid: string,
    m_Segment: string,

    // orgmod fields
    m_Breed: string,
    m_Cultivar: string,
    m_SpecimenVoucher: string,
    m_Isolate: string,
    m_Strain: string,
    m_Substrain: string,
    m_MetaGenomeSource: string,

    // user object fields
    m_IsUnverified: bool,
    m_UnverifiedPrefix: string,
    m_IsUnreviewed: bool,
    m_UnreviewedPrefix: string,
    m_TargetedLocus: string,

    // comment fields
    m_Comment: string,
    m_IsPseudogene: bool,

    // map fields
    m_rEnzyme: string,

    m_UsePDBCompoundForDefline: bool,

    /// kept for all proteins
    m_Feat_Tree: CFeatTree,
}

type G = CBioSource;
type M = CMolInfo;

impl CDeflineGenerator {
    pub fn new() -> Self {
        Self::default()
    }

    fn x_organelle_name(&self, genome: CBioSource_EGenome) -> &'static str {
        let has_plasmid = !self.m_Plasmid.is_empty();
        match genome {
            G::eGenome_chloroplast => "chloroplast",
            G::eGenome_chromoplast => "chromoplast",
            G::eGenome_kinetoplast => "kinetoplast",
            G::eGenome_mitochondrion => {
                if !self.m_FastaFormat && (has_plasmid || self.m_IsWGS) {
                    "mitochondrial"
                } else {
                    "mitochondrion"
                }
            }
            G::eGenome_plastid => "plastid",
            G::eGenome_macronuclear => "macronuclear",
            G::eGenome_extrachrom if !self.m_IsWGS => "extrachromosomal",
            G::eGenome_plasmid if !self.m_IsWGS => "plasmid",
            // transposon and insertion-seq are obsolete
            G::eGenome_cyanelle => "cyanelle",
            G::eGenome_proviral if !s_is_virus_or_phage(&self.m_Taxname) => {
                if has_plasmid || self.m_IsWGS {
                    "proviral"
                } else {
                    "provirus"
                }
            }
            G::eGenome_virion if !s_is_virus_or_phage(&self.m_Taxname) => "virus",
            G::eGenome_nucleomorph if !self.m_IsWGS => "nucleomorph",
            G::eGenome_apicoplast => "apicoplast",
            G::eGenome_leucoplast => "leucoplast",
            G::eGenome_proplastid => "proplastid",
            G::eGenome_endogenous_virus => "endogenous virus",
            G::eGenome_hydrogenosome => "hydrogenosome",
            G::eGenome_chromosome => "chromosome",
            G::eGenome_chromatophore => "chromatophore",
            _ => "",
        }
    }

    /// Set instance variables from Seq-inst, Seq-ids, MolInfo, etc., but not BioSource
    fn x_set_flags(&mut self, bsh: &CBioseq_Handle, flags: TUserFlags) -> Result<(), CException> {
        // clear all variables
        *self = CDeflineGenerator {
            // set flags from record components
            m_Reconstruct: flags & fIgnoreExisting != 0,
            m_AllProtNames: flags & fAllProteinNames != 0,
            m_LocalAnnotsOnly: flags & fLocalAnnotsOnly != 0,
            m_GpipeMode: flags & fGpipeMode != 0,
            m_OmitTaxonomicName: flags & fOmitTaxonomicName != 0,
            m_FastaFormat: flags & fFastaFormat != 0,
            ..Default::default()
        };

        self.m_IsNA = bsh.is_na();
        self.m_IsAA = bsh.is_aa();
        let inst = bsh.get_inst();
        self.m_Topology = inst.get_topology();
        self.m_Length = inst.length.unwrap_or(0);

        let repr = inst.repr;
        self.m_IsSeg = repr == CSeq_inst::eRepr_seg;
        self.m_IsDelta = repr == CSeq_inst::eRepr_delta;
        self.m_IsVirtual = repr == CSeq_inst::eRepr_virtual;
        self.m_IsMap = repr == CSeq_inst::eRepr_map;

        // process Seq-ids
        for sid in bsh.get_ids() {
            match sid {
                CSeq_id::e_Tpg(tsid) | CSeq_id::e_Tpe(tsid) | CSeq_id::e_Tpd(tsid) | CSeq_id::e_Other(tsid) | CSeq_id::e_Genbank(tsid) | CSeq_id::e_Embl(tsid) | CSeq_id::e_Ddbj(tsid) => {
                    if matches!(sid, CSeq_id::e_Tpg(_) | CSeq_id::e_Tpe(_) | CSeq_id::e_Tpd(_)) {
                        self.m_ThirdParty = true;
                    }
                    let Some(acc) = &tsid.accession else { continue };
                    let type_ = CSeq_id::identify_accession(acc, CSeq_id::fParse_AnyRaw);
                    let div = type_ & CSeq_id::eAcc_division_mask;
                    if div == CSeq_id::eAcc_wgs {
                        if type_ & CSeq_id::fAcc_master != 0 {
                            self.m_WGSMaster = true;
                        }
                    } else if div == CSeq_id::eAcc_tsa {
                        if type_ & CSeq_id::fAcc_master != 0 && self.m_IsVirtual {
                            self.m_TSAMaster = true;
                        }
                    } else if type_ == CSeq_id::eAcc_refseq_chromosome {
                        self.m_IsNC = true;
                    } else if type_ == CSeq_id::eAcc_refseq_mrna || type_ == CSeq_id::eAcc_refseq_mrna_predicted {
                        self.m_IsNM = true;
                    } else if type_ == CSeq_id::eAcc_refseq_ncrna {
                        self.m_IsNR = true;
                    } else if type_ == CSeq_id::eAcc_refseq_contig {
                        self.m_IsNZ = true;
                    } else if type_ == CSeq_id::eAcc_refseq_unique_prot {
                        self.m_IsWP = true;
                    }
                }
                CSeq_id::e_General(gen_id) => {
                    if !gen_id.is_skippable() {
                        match &gen_id.tag {
                            CObject_id::e_Str(str) => self.m_GeneralStr = str.clone(),
                            CObject_id::e_Id(id) => self.m_GeneralId = *id,
                            _ => {}
                        }
                    }
                }
                CSeq_id::e_Pdb(pdb_id) => {
                    self.m_IsPDB = true;
                    if let Some(chain_id) = &pdb_id.chain_id {
                        self.m_PDBChainID = chain_id.clone();
                    } else if let Some(chain) = pdb_id.chain {
                        self.m_PDBChain = chain;
                    }
                }
                CSeq_id::e_Patent(pat_id) => {
                    self.m_IsPatent = true;
                    self.m_PatentSequence = pat_id.seqid;
                    self.m_PatentCountry = pat_id.cit.country.clone();
                    self.m_PatentNumber = match &pat_id.cit.id {
                        CId_pat_C_Id::e_Number(n) | CId_pat_C_Id::e_App_number(n) => n.clone(),
                        _ => string::new(),
                    };
                }
                _ => {}
            }
        }

        const fMolinfo: i32 = 1 << 0;
        const fUser: i32 = 1 << 1;
        const fSource: i32 = 1 << 2;
        const fGenbank: i32 = 1 << 3;
        const fEmbl: i32 = 1 << 4;
        const fTitle: i32 = 1 << 5;
        const fPdb: i32 = 1 << 6;
        const fComment: i32 = 1 << 7;
        let mut needed_desc_choices = fMolinfo | fUser | fSource | fGenbank | fEmbl | fComment;
        let title_chosen = !self.m_Reconstruct;
        if title_chosen {
            needed_desc_choices |= fTitle;
        }
        if self.m_IsPDB {
            needed_desc_choices |= fPdb;
        }

        let mut keywords: Option<Vec<string>> = None;
        let mut num_super_kingdom = 0;
        let mut super_kingdoms_different = false;

        // `desc_it.GetSeq_entry_Handle().IsSeq()`
        let mut desc_it = CSeqdesc_CI::new(bsh, CSeqdesc_E_Choice::e_not_set, 0)?;
        while let Some(desc) = desc_it.next()? {
            match desc {
                CSeqdesc::e_Molinfo(molinf) => {
                    // process MolInfo tech
                    if needed_desc_choices & fMolinfo == 0 {
                        continue; // already covered
                    }
                    self.m_MIBiomol = molinf.get_biomol();
                    self.m_MITech = molinf.get_tech();
                    self.m_MICompleteness = molinf.get_completeness();

                    // take care of the special cases
                    match self.m_MITech {
                        M::eTech_htgs_0 | M::eTech_htgs_1 | M::eTech_htgs_2 => {
                            // manufacture all titles for unfinished HTG sequences
                            self.m_HTGSUnfinished = true;
                            self.m_Reconstruct = true;
                            needed_desc_choices &= !fTitle;
                            self.m_MainTitle.clear();
                            self.m_HTGTech = true;
                        }
                        M::eTech_htgs_3 => self.m_HTGTech = true,
                        M::eTech_est | M::eTech_sts | M::eTech_survey => self.m_IsEST_STS_GSS = true,
                        M::eTech_wgs => self.m_IsWGS = true,
                        M::eTech_tsa => {
                            self.m_IsTSA = true;
                            if self.m_IsVirtual {
                                self.m_TSAMaster = true;
                            }
                        }
                        M::eTech_targeted => {
                            self.m_IsTLS = true;
                            if self.m_IsVirtual {
                                self.m_TLSMaster = true;
                            }
                        }
                        _ => {}
                    }

                    // Once we've found a molinfo descriptor, don't look for others
                    needed_desc_choices &= !fMolinfo;
                }
                CSeqdesc::e_User(user_obj) => {
                    // process Unverified user object
                    if needed_desc_choices & fUser == 0 {
                        continue; // already covered
                    }
                    if let CObject_id::e_Str(type_) = &user_obj.type_ {
                        if user_obj.is_unverified() {
                            self.m_IsUnverified = true;
                            needed_desc_choices &= !fUser;
                            self.m_UnverifiedPrefix = b"UNVERIFIED: ".to_vec();
                            if user_obj.is_unverified_feature() {
                                self.m_UnverifiedPrefix = b"UNVERIFIED: ".to_vec();
                            }
                            if user_obj.is_unverified_misassembled() {
                                self.m_UnverifiedPrefix = b"UNVERIFIED_ASMBLY: ".to_vec();
                            }
                            if user_obj.is_unverified_contaminant() {
                                self.m_UnverifiedPrefix = b"UNVERIFIED_CONTAM: ".to_vec();
                            }
                            if user_obj.is_unverified_organism() {
                                self.m_UnverifiedPrefix = b"UNVERIFIED_ORG: ".to_vec();
                            }
                        } else if user_obj.is_unreviewed() {
                            self.m_IsUnreviewed = true;
                            self.m_UnreviewedPrefix = b"UNREVIEWED: ".to_vec();
                            if user_obj.is_unreviewed_unannotated() {
                                self.m_UnreviewedPrefix = b"UNREVIEWED_UNANNOT: ".to_vec();
                            }
                        } else if type_ == b"AutodefOptions" {
                            for fld in &user_obj.data {
                                let CObject_id::e_Str(label_str) = &fld.label else { continue };
                                if !NStr::equal_nocase(label_str, b"Targeted Locus Name") {
                                    continue;
                                }
                                if let CUser_field_C_Data::e_Str(str) = &fld.data {
                                    self.m_TargetedLocus = str.clone();
                                }
                            }
                        }
                    }
                }
                CSeqdesc::e_Comment(comment) => {
                    // process comment
                    if needed_desc_choices & fComment == 0 {
                        continue; // already covered
                    }
                    self.m_Comment = comment;
                    if s_find(&self.m_Comment, b"[CAUTION] Could be the product of a pseudogene") {
                        self.m_IsPseudogene = true;
                    }
                }
                CSeqdesc::e_Source(bsrc) => {
                    if let Some(onp) = &bsrc.org.orgname {
                        for omd in onp.mod_.iter().flatten() {
                            if omd.subtype == COrgMod::eSubtype_metagenome_source && self.m_MetaGenomeSource.is_empty() {
                                self.m_MetaGenomeSource = omd.subname.clone();
                            }
                        }
                        if self.m_IsWP
                            && let Some(COrgName_C_Name::e_Partial(pon)) = &onp.name
                        {
                            for te in pon.iter() {
                                if te.fixed_level != 0 {
                                    continue;
                                }
                                let Some(lvl) = &te.level else { continue };
                                if !NStr::equal_nocase(lvl, b"superkingdom") {
                                    continue;
                                }
                                num_super_kingdom += 1;
                                if self.m_FirstSuperKingdom.is_empty() {
                                    self.m_FirstSuperKingdom = te.name.clone();
                                } else if !NStr::equal_nocase(&self.m_FirstSuperKingdom, &te.name) && self.m_SecondSuperKingdom.is_empty() {
                                    super_kingdoms_different = true;
                                    self.m_SecondSuperKingdom = te.name.clone();
                                }
                                if num_super_kingdom > 1 && super_kingdoms_different {
                                    self.m_IsCrossKingdom = true;
                                }
                            }
                        }
                    }
                    if needed_desc_choices & fSource != 0 {
                        self.m_Source = Some(bsrc);
                        needed_desc_choices &= !fSource;
                    }
                }
                CSeqdesc::e_Title(title) if title_chosen => {
                    if needed_desc_choices & fTitle != 0 {
                        // for non-PDB proteins, title must be packaged on Bioseq
                        if self.m_IsPDB || desc_it.is_seq() {
                            self.m_MainTitle = title;
                        }
                        needed_desc_choices &= !fTitle;
                    }
                }
                CSeqdesc::e_Genbank(gbk) => {
                    // process GenBank keywords
                    if needed_desc_choices & fGenbank == 0 {
                        continue; // already covered
                    }
                    if gbk.keywords.is_some() {
                        keywords = gbk.keywords;
                    }
                    needed_desc_choices &= !(fGenbank | fEmbl);
                }
                CSeqdesc::e_Embl(ebk) => {
                    // process EMBL keywords
                    if needed_desc_choices & fEmbl == 0 {
                        continue; // already covered
                    }
                    if ebk.keywords.is_some() {
                        keywords = ebk.keywords;
                    }
                    needed_desc_choices &= !fEmbl;
                }
                CSeqdesc::e_Pdb(pbk) if self.m_IsPDB => {
                    // process PDB block
                    if needed_desc_choices & fPdb == 0 {
                        continue; // already covered
                    }
                    for cp in &pbk.compound {
                        if self.m_PDBCompound.is_empty() {
                            self.m_PDBCompound = cp.clone();
                            needed_desc_choices &= !fPdb;
                        }
                    }
                }
                _ => {}
            }
        }

        for clause in keywords.iter().flatten() {
            let mut kywds = Vec::new();
            NStr::split(clause, b";", &mut kywds, NStr::fSplit_Tokenize)?;
            for str in &kywds {
                if NStr::equal_nocase(str, b"UNORDERED") {
                    self.m_Unordered = true;
                }
                if !self.m_HTGTech && !self.m_ThirdParty {
                    continue;
                }
                if NStr::equal_nocase(str, b"HTGS_DRAFT") {
                    self.m_HTGSDraft = true;
                } else if NStr::equal_nocase(str, b"HTGS_CANCELLED") {
                    self.m_HTGSCancelled = true;
                } else if NStr::equal_nocase(str, b"HTGS_POOLED_MULTICLONE") {
                    self.m_HTGSPooled = true;
                } else if NStr::equal_nocase(str, b"TPA:experimental") {
                    self.m_TPAExp = true;
                } else if NStr::equal_nocase(str, b"TPA:inferential") {
                    self.m_TPAInf = true;
                } else if NStr::equal_nocase(str, b"TPA:reassembly") || NStr::equal_nocase(str, b"TPA:assembly") {
                    self.m_TPAReasm = true;
                }
            }
        }

        if self.m_IsMap
            && let Some(CSeq_ext::e_Map(mp)) = &inst.ext
        {
            for feat in mp.iter() {
                if let CSeqFeatData::e_Rsite(CRsite_ref::e_Str(rsite)) = &feat.data {
                    self.m_rEnzyme = rsite.clone();
                }
            }
        }

        if self.m_IsPDB {
            let c = &self.m_Comment;
            let any = |words: &[&[u8]]| words.iter().any(|w| s_find(c, w));
            self.m_UsePDBCompoundForDefline = if c.is_empty() {
                true
            } else if self.m_IsNA {
                self.m_Length < 25 || any(&[b"COMPLETE GENOME", b"CHROMOSOME XII", b"Dna (5'", b"SEQRES"])
            } else {
                any(&[b"hypothetical protein", b"uncharacterized protein", b"putative uncharacterized protein", b"putative protein", b"SEQRES"])
            };
        }
        Ok(())
    }

    /// Set instance variables from BioSource
    fn x_set_bio_src(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        if let Some(source) = &self.m_Source {
            // get organism name
            if let Some(taxname) = &source.org.taxname {
                self.m_Taxname = taxname.clone();
            }
            if source.genome.is_some() {
                self.m_Genome = source.get_genome();
                self.m_IsPlasmid = self.m_Genome == G::eGenome_plasmid;
                self.m_IsChromosome = self.m_Genome == G::eGenome_chromosome;
            }

            // process SubSource
            for sbs in source.subtype.iter().flatten() {
                let str = sbs.name.clone();
                match sbs.subtype {
                    CSubSource::eSubtype_chromosome => self.m_Chromosome = str,
                    CSubSource::eSubtype_clone => {
                        self.m_Clone = str;
                        self.m_has_clone = true;
                    }
                    CSubSource::eSubtype_map => self.m_Map = str,
                    CSubSource::eSubtype_plasmid_name => self.m_Plasmid = str,
                    CSubSource::eSubtype_segment => self.m_Segment = str,
                    CSubSource::eSubtype_linkage_group => self.m_LinkageGroup = str,
                    _ => {}
                }
            }

            if let Some(onp) = &source.org.orgname {
                match &onp.name {
                    Some(COrgName_C_Name::e_Binomial(bon)) => {
                        self.m_Genus = bon.genus.clone();
                        if let Some(species) = &bon.species {
                            self.m_Species = species.clone();
                        }
                    }
                    Some(COrgName_C_Name::e_Partial(pon)) => {
                        for te in pon.iter() {
                            if te.fixed_level > 0 {
                                self.m_Multispecies = true;
                            } else if let Some(lvl) = &te.level
                                && !NStr::equal_nocase(lvl, b"species")
                            {
                                self.m_Multispecies = true;
                            }
                        }
                    }
                    _ => {}
                }

                // process OrgMod
                for omd in onp.mod_.iter().flatten() {
                    let field = match omd.subtype {
                        COrgMod::eSubtype_strain => &mut self.m_Strain,
                        COrgMod::eSubtype_substrain => &mut self.m_Substrain,
                        COrgMod::eSubtype_cultivar => &mut self.m_Cultivar,
                        COrgMod::eSubtype_specimen_voucher => &mut self.m_SpecimenVoucher,
                        COrgMod::eSubtype_isolate => &mut self.m_Isolate,
                        COrgMod::eSubtype_breed => &mut self.m_Breed,
                        COrgMod::eSubtype_metagenome_source => &mut self.m_MetaGenomeSource,
                        _ => continue,
                    };
                    if field.is_empty() {
                        *field = omd.subname.clone();
                    }
                }
            }
        }

        self.m_Organelle = self.x_organelle_name(self.m_Genome).into();

        if self.m_has_clone {
            return Ok(());
        }
        // clones in source features; errors are ignored
        let has_clone = || -> Result<bool, CException> {
            for feat_it in s_features(bsh, CSeqFeatData_E_Choice::e_Biosrc)? {
                let source = feat_it.get_original_feature()?.data.get_biosrc()?;
                if source.subtype.iter().flatten().any(|sbs| sbs.subtype == CSubSource::eSubtype_clone) {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        self.m_has_clone = has_clone().unwrap_or(false);
        Ok(())
    }

    /// Generate title from BioSource fields
    fn x_describe_clones(&self) -> Vec<string> {
        if self.m_HTGSUnfinished && self.m_HTGSPooled && self.m_has_clone {
            return vec![b", pooled multiple clones".to_vec()];
        }
        if self.m_Clone.is_empty() {
            return vec![];
        }
        let count = 1 + self.m_Clone.iter().filter(|&&c| c == b';').count();
        if count > 3 { vec![b", ".to_vec(), count.to_string().into(), b" clones".to_vec()] } else { vec![b" clone ".to_vec(), self.m_Clone.clone()] }
    }

    fn x_add_clones(&self, joiner: &mut CDefLineJoiner) {
        for it in self.x_describe_clones() {
            joiner.add("clone", &it, eHideType);
        }
    }

    fn x_set_title_from_bio_src(&mut self) {
        let mut joiner = CDefLineJoiner::default();
        joiner.add("organism", &self.m_Taxname, eHideType);

        if !self.m_Strain.is_empty() {
            let add = s_first_part(&self.m_Strain);
            if !s_ends_with_strain(&self.m_Taxname, add) {
                joiner.add("strain", add, eHideNone);
            }
        }
        if !self.m_Substrain.is_empty() {
            let add = s_first_part(&self.m_Substrain);
            if !s_ends_with_strain(&self.m_Taxname, add) {
                joiner.add("substr.", add, eHideNone);
            }
        }
        if !self.m_Breed.is_empty() {
            joiner.add("breed", s_first_part(&self.m_Breed), eHideNone);
        }
        if !self.m_Cultivar.is_empty() {
            joiner.add("cultivar", s_first_part(&self.m_Cultivar), eHideNone);
        }

        s_add_voucher_and_isolate(&self.m_Taxname, &self.m_Strain, &self.m_SpecimenVoucher, &self.m_Isolate, &mut joiner);

        if !self.m_Chromosome.is_empty() {
            joiner.add("location", b"chromosome", eHideType);
            joiner.add("chromosome", &self.m_Chromosome, eHideType);
        } else if !self.m_LinkageGroup.is_empty() {
            joiner.add("location", b"linkage group", eHideType);
            joiner.add("linkage group", &self.m_LinkageGroup, eHideType);
        } else if !self.m_Plasmid.is_empty() {
            joiner.add("location", &self.m_Organelle, eHideType); // "plasmid"
            joiner.add("plasmid name", &self.m_Plasmid, eHideType);
        } else if !self.m_Organelle.is_empty() {
            joiner.add("location", &self.m_Organelle, eHideType);
        }

        if self.m_has_clone {
            self.x_add_clones(&mut joiner);
        }
        if !self.m_Map.is_empty() {
            joiner.add("map", &self.m_Map, eHideNone);
        }

        self.m_MainTitle = NStr::truncate_spaces(&joiner.join()).to_vec();
    }

    /// Generate title for NC
    fn x_set_title_from_nc(&mut self) {
        if self.m_MIBiomol != M::eBiomol_genomic && self.m_MIBiomol != M::eBiomol_other_genetic {
            return;
        }
        // require taxname to be set
        if self.m_Taxname.is_empty() {
            return;
        }

        let mut joiner = CDefLineJoiner::default();
        joiner.add("organism", &self.m_Taxname, eHideType);

        let mut add_gen_tag = false;
        if s_find_nocase(&self.m_Taxname, b"plasmid") {
            // do nothing
        } else if self.m_IsPlasmid || !self.m_Plasmid.is_empty() {
            if self.m_Plasmid.is_empty() {
                joiner.add("", b"unnamed plasmid", eHideType);
            } else {
                if !self.m_IsPlasmid {
                    joiner.add("location", &self.m_Organelle, eHideType);
                }
                if !s_find_nocase(&self.m_Plasmid, b"plasmid") && !s_find_nocase(&self.m_Plasmid, b"element") {
                    joiner.add("plasmid", &self.m_Plasmid, eHideNone);
                } else {
                    joiner.add("", &self.m_Plasmid, eHideType);
                }
            }
        } else if !self.m_Organelle.is_empty() {
            if self.m_Chromosome.is_empty() {
                if let G::eGenome_mitochondrion | G::eGenome_chloroplast | G::eGenome_kinetoplast | G::eGenome_plastid | G::eGenome_apicoplast = self.m_Genome {
                    joiner.add("location", &self.m_Organelle, eHideType);
                }
            } else {
                if !self.m_IsChromosome {
                    joiner.add("location", &self.m_Organelle, eHideType);
                }
                joiner.add("chromosome", &self.m_Chromosome, eHideNone);
            }
        } else if !self.m_Segment.is_empty() {
            if ![&b"DNA"[..], b"RNA", b"segment", b"Segment"].iter().any(|w| s_find(&self.m_Segment, w)) {
                joiner.add("segment", &self.m_Segment, eHideNone);
            } else {
                joiner.add("", &self.m_Segment, eHideType);
            }
        } else if !self.m_Chromosome.is_empty() {
            joiner.add("chromosome", &self.m_Chromosome, eHideNone);
        } else {
            add_gen_tag = true;
        }

        let completeness: &[u8] = match (add_gen_tag, self.x_is_complete()) {
            (true, true) => b", complete genome",
            (true, false) => b", partial genome",
            (false, true) => b", complete sequence",
            (false, false) => b", partial sequence",
        };
        joiner.add("completeness", completeness, eHideType);

        self.m_MainTitle = joiner.join();
        self.m_MainTitle = NStr::replace(&self.m_MainTitle, b"Plasmid", b"plasmid");
        self.m_MainTitle = NStr::replace(&self.m_MainTitle, b"Element", b"element");
    }

    /// Generate title for NM
    fn x_set_title_from_nm(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        // require taxname to be set
        if self.m_Taxname.is_empty() {
            return Ok(());
        }
        let scope = bsh.get_scope();
        let mut sel = SAnnotSelector::from_feat_type(CSeqFeatData_E_Choice::e_Gene);
        sel.include_feat_type(CSeqFeatData_E_Choice::e_Cdregion);
        let feats = CFeat_CI::from_bioseq(bsh, &sel)?;
        let (mut genes, mut cdregions) = (Vec::new(), Vec::new());
        for feat_it in feats.iter() {
            let sft = feat_it.get_original_feature()?;
            match sft.data.which() {
                CSeqFeatData_E_Choice::e_Gene => genes.push(sft),
                CSeqFeatData_E_Choice::e_Cdregion => cdregions.push(sft),
                _ => {}
            }
        }

        if let ([gene], [cdregion]) = (genes.as_slice(), cdregions.as_slice()) {
            let (mut cds_label, mut gene_label) = (string::new(), string::new());
            feature::get_label(cdregion, &mut cds_label, Some(scope))?;
            if NStr::equal_nocase(&self.m_Taxname, b"Drosophila melanogaster") {
                x_fly_cg_p_to_r(&mut cds_label);
            }
            let cds_label = NStr::replace(&cds_label, b"isoform ", b"transcript variant ");
            feature::get_label(gene, &mut gene_label, Some(scope))?;
            self.m_MainTitle = STR!(self.m_Taxname, " ", cds_label, " (", gene_label, "), mRNA");
        }
        Ok(())
    }

    /// Generate title for NR
    fn x_set_title_from_nr(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        // require taxname to be set
        if self.m_Taxname.is_empty() {
            return Ok(());
        }
        if let Some(gene) = s_features(bsh, CSeqFeatData_E_Choice::e_Gene)?.first() {
            let mut title = STR!(self.m_Taxname, " ");
            feature::get_label(gene.get_original_feature()?, &mut title, None)?;
            let biomol = match self.m_MIBiomol {
                M::eBiomol_pre_RNA => "precursorRNA",
                M::eBiomol_mRNA => "mRNA",
                M::eBiomol_rRNA => "rRNA",
                M::eBiomol_tRNA => "tRNA",
                M::eBiomol_snRNA => "snRNA",
                M::eBiomol_scRNA => "scRNA",
                M::eBiomol_cRNA => "cRNA",
                M::eBiomol_snoRNA => "snoRNA",
                M::eBiomol_transcribed_RNA => "miscRNA",
                M::eBiomol_ncRNA => "ncRNA",
                M::eBiomol_tmRNA => "tmRNA",
                _ => "",
            };
            self.m_MainTitle = STR!(title, ", ", biomol);
        }
        Ok(())
    }

    /// Generate title for Patent
    fn x_set_title_from_patent(&mut self) {
        self.m_MainTitle = STR!("Sequence ", self.m_PatentSequence.to_string(), " from Patent ", self.m_PatentCountry, " ", self.m_PatentNumber);
    }

    /// Generate title for PDB
    fn x_set_title_from_pdb(&mut self) {
        let chain = if !self.m_PDBChainID.is_empty() {
            self.m_PDBChainID.clone()
        } else if matches!(self.m_PDBChain as u8, b' '..=b'~') {
            vec![self.m_PDBChain as u8]
        } else {
            self.m_MainTitle = self.m_PDBCompound.clone();
            return;
        };
        self.m_MainTitle = if self.m_UsePDBCompoundForDefline {
            STR!("Chain ", chain, ", ", self.m_PDBCompound)
        } else {
            match self.m_Comment.iter().position(|c| !c.is_ascii_digit()) {
                Some(found) if self.m_Comment[found] == b' ' => STR!("Chain ", chain, ", ", self.m_Comment[found..]),
                _ => STR!("Chain ", chain, ", ", self.m_Comment),
            }
        };
    }

    /// Generate title for GPipe
    fn x_set_title_from_gpipe(&mut self) {
        let mut joiner = CDefLineJoiner::default();
        joiner.add("organism", &self.m_Taxname, eHideType);

        if !self.m_Organelle.is_empty() && s_find_nocase(&self.m_Organelle, b"plasmid") {
            joiner.add("location", &self.m_Organelle, eHideType);
        }
        if !self.m_Strain.is_empty() {
            let add = s_first_part(&self.m_Strain);
            if !s_ends_with_strain(&self.m_Taxname, add) {
                joiner.add("strain", add, eHideNone);
            }
        }
        // the original tests the strain here as well
        if !self.m_Strain.is_empty() {
            let add = s_first_part(&self.m_Substrain);
            if !s_ends_with_strain(&self.m_Taxname, add) {
                joiner.add("substr.", add, eHideNone);
            }
        }
        if !self.m_Chromosome.is_empty() {
            joiner.add("chromosome", &self.m_Chromosome, eHideNone);
        }
        if self.m_has_clone {
            self.x_add_clones(&mut joiner);
        }
        if !self.m_Map.is_empty() {
            joiner.add("map", &self.m_Map, eHideNone);
        }
        if !self.m_Plasmid.is_empty() {
            if !s_find_nocase(&self.m_Plasmid, b"plasmid") && !s_find_nocase(&self.m_Plasmid, b"element") {
                joiner.add("plasmid", &self.m_Plasmid, eHideNone);
            } else {
                joiner.add("", &self.m_Plasmid, eHideNone);
            }
        }
        if self.x_is_complete() {
            joiner.add("completeness", b", complete sequence", eHideType);
        }

        self.m_MainTitle = NStr::truncate_spaces(&joiner.join()).to_vec();
    }

    /// `x_GetGeneRefViaCDS`
    fn x_get_gene_ref_via_cds(&mut self, scope: &CScope, mapped_cds: Option<&CMappedFeat>) -> Result<Option<CGene_ref>, CException> {
        let Some(mapped_cds) = mapped_cds else { return Ok(None) };
        let gene_of = |data: &CSeqFeatData| if let CSeqFeatData::e_Gene(gene) = data { Some(gene.clone()) } else { None };
        // the last one
        let xrefs = mapped_cds.get_original_feature()?.xref.iter().flatten();
        if let Some(gene) = xrefs.filter_map(|sfx| sfx.data.as_ref().and_then(gene_of)).last() {
            return Ok(Some(gene));
        }
        self.m_Feat_Tree.add_genes_for_cds(scope, mapped_cds)?;
        // errors are ignored
        Ok(self.m_Feat_Tree.get_best_gene(mapped_cds).ok().flatten().and_then(|gene| gene.get_data().ok().and_then(gene_of)))
    }

    /// The organelle and the organism at the end of a protein's title
    fn x_add_organism(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        if self.m_OmitTaxonomicName {
            return Ok(());
        }
        if (G::eGenome_chloroplast..=G::eGenome_chromatophore).contains(&self.m_Genome) {
            let organelle = s_proteinOrganellePrefix[self.m_Genome as usize];
            if !organelle.is_empty() && !self.m_Taxname.is_empty() {
                self.m_MainTitle.extend_from_slice(&STR!(" (", organelle, ")"));
            }
        }
        let mut taxname = self.m_Taxname.clone();
        // check for special taxname, go to overlapping source feature
        let special = !taxname.is_empty()
            && (NStr::equal_nocase(&taxname, b"synthetic construct") || NStr::equal_nocase(&taxname, b"artificial sequence") || s_find(&taxname, b"vector") || s_find(&taxname, b"Vector"));
        if !special
            && !self.m_LocalAnnotsOnly
            && let Some(src) = x_get_source_feat_via_cds(bsh)?
        {
            taxname = src;
        }
        if self.m_IsCrossKingdom && !self.m_FirstSuperKingdom.is_empty() && !self.m_SecondSuperKingdom.is_empty() {
            self.m_MainTitle.extend_from_slice(&STR!(" [", self.m_FirstSuperKingdom, "][", self.m_SecondSuperKingdom, "]"));
        } else if !taxname.is_empty() {
            self.m_MainTitle.extend_from_slice(&STR!(" [", taxname, "]"));
        }
        Ok(())
    }

    /// Generate title for protein
    fn x_set_title_from_protein(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        let scope = bsh.get_scope();
        let prot_feat = x_get_longest_protein(bsh)?;
        let prot = prot_feat.as_ref().map(|x| x.get_data()?.get_prot()).transpose()?;
        let mapped_cds = get_mapped_cds_for_product(bsh)?;

        if let Some(prp) = prot {
            let mut prefix = "";
            for str in prp.name.iter().flatten() {
                let trimmed = s_remove_bracketed_org_from_end(str, &self.m_Taxname);
                self.m_MainTitle.extend_from_slice(&STR!(prefix, trimmed));
                if !self.m_AllProtNames {
                    break;
                }
                prefix = "; ";
            }

            if !self.m_MainTitle.is_empty() {
                // strip trailing periods, commas, and spaces
                x_strip_trailing(&mut self.m_MainTitle);

                let offset = if self.m_MainTitle.starts_with(b"hypothetical protein") {
                    20
                } else if self.m_MainTitle.starts_with(b"uncharacterized protein") {
                    23
                } else {
                    0
                };
                let mut comma = "";
                let mut isoform = string::new();
                if offset > 0 && offset < self.m_MainTitle.len() {
                    let mut delta = 0;
                    if self.m_MainTitle[offset..].starts_with(b", ") {
                        comma = ", isoform ";
                        delta = 2;
                    }
                    if self.m_MainTitle[offset] == b' ' {
                        comma = " isoform ";
                        delta = 1;
                    }
                    if let Some(x) = self.m_MainTitle[offset + delta..].strip_prefix(b"isoform ") {
                        isoform = x.to_vec();
                        self.m_MainTitle.truncate(offset);
                    }
                }
                if NStr::equal_nocase(&self.m_MainTitle, b"hypothetical protein") || NStr::equal_nocase(&self.m_MainTitle, b"uncharacterized protein") {
                    let locus_tag = self.x_get_gene_ref_via_cds(scope, mapped_cds.as_ref())?.and_then(|x| x.locus_tag).unwrap_or_default();
                    if !locus_tag.is_empty() {
                        self.m_MainTitle.extend_from_slice(&STR!(" ", locus_tag, comma, isoform));
                    }
                }
            }
            if self.m_MainTitle.is_empty()
                && !self.m_LocalAnnotsOnly
                && let Some(desc) = &prp.desc
            {
                self.m_MainTitle = desc.clone();
            }
            if self.m_MainTitle.is_empty()
                && !self.m_LocalAnnotsOnly
                && let Some(activity) = prp.activity.as_ref().and_then(|x| x.first())
            {
                self.m_MainTitle = activity.clone();
            }
        }

        if self.m_MainTitle.is_empty() && !self.m_LocalAnnotsOnly {
            if let Some(grp) = self.x_get_gene_ref_via_cds(scope, mapped_cds.as_ref())? {
                self.m_MainTitle = grp.locus.unwrap_or_default();
                if self.m_MainTitle.is_empty() {
                    self.m_MainTitle = grp.syn.and_then(|x| x.into_iter().next()).unwrap_or_default();
                }
                if self.m_MainTitle.is_empty() {
                    self.m_MainTitle = grp.desc.unwrap_or_default();
                }
            }
            if !self.m_MainTitle.is_empty() {
                self.m_MainTitle.extend_from_slice(b" gene product");
            }
        }

        if self.m_MainTitle.is_empty() && !self.m_LocalAnnotsOnly {
            self.m_MainTitle = b"unnamed protein product".to_vec();
            let locus_tag = self.x_get_gene_ref_via_cds(scope, mapped_cds.as_ref())?.and_then(|x| x.locus_tag).unwrap_or_default();
            if !locus_tag.is_empty() {
                self.m_MainTitle.extend_from_slice(&STR!(" ", locus_tag));
            }
        }

        if mapped_cds.as_ref().map(|cds| cds.get_original_feature()).transpose()?.is_some_and(x_cds_has_low_quality_exception) && !s_find_nocase(&self.m_MainTitle, b"LOW QUALITY PROTEIN: ") {
            self.m_MainTitle = STR!("LOW QUALITY PROTEIN: ", self.m_MainTitle);
        }

        // strip trailing periods, commas, and spaces
        x_strip_trailing(&mut self.m_MainTitle);

        if !self.x_is_complete() {
            self.m_MainTitle.extend_from_slice(b", partial");
        }
        self.x_add_organism(bsh)
    }

    /// Generate title for segmented sequence
    fn x_set_title_from_seg_seq(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        let mut joiner = CDefLineJoiner::default();
        if self.m_Taxname.is_empty() {
            self.m_Taxname = b"Unknown".to_vec();
        }
        joiner.add("organism", &self.m_Taxname, eHideType);

        let cds = if !self.m_LocalAnnotsOnly { x_get_seg_seq_info_via_cds(bsh)? } else { None };
        if cds.is_some() {
            // nothing about the organism
        } else if !self.m_Strain.is_empty() && !s_ends_with_strain(&self.m_Taxname, &self.m_Strain) {
            joiner.add("strain", &self.m_Strain, eHideNone);
        } else if !self.m_Clone.is_empty() {
            self.x_add_clones(&mut joiner);
        } else if !self.m_Isolate.is_empty() {
            joiner.add("isolate", &self.m_Isolate, eHideNone);
        }
        let SSegSeqInfo { locus, product, completeness } = cds.unwrap_or(SSegSeqInfo { locus: string::new(), product: string::new(), completeness: "complete" });
        if !product.is_empty() {
            joiner.add("product", &product, eHideType);
        }
        let mut title = joiner.join();
        if !locus.is_empty() {
            title.extend_from_slice(&STR!(" (", locus, ")"));
        }
        if !product.is_empty() || !locus.is_empty() {
            title.extend_from_slice(&STR!(" gene, ", completeness, " cds"));
        }
        self.m_MainTitle = NStr::truncate_spaces(&title).to_vec();
        Ok(())
    }

    /// Generate title for TSA or non-master WGS
    fn x_set_title_from_wgs(&mut self) {
        let mut joiner = CDefLineJoiner::default();
        joiner.add("organism", &self.m_Taxname, eHideType);

        if !self.m_Strain.is_empty() {
            if !s_ends_with_strain(&self.m_Taxname, &self.m_Strain) {
                joiner.add("strain", s_first_part(&self.m_Strain), eHideNone);
            }
            if !self.m_Substrain.is_empty() && !s_ends_with_strain(&self.m_Taxname, &self.m_Substrain) {
                joiner.add("substr.", s_first_part(&self.m_Substrain), eHideNone);
            }
        } else if !self.m_Breed.is_empty() {
            joiner.add("breed", s_first_part(&self.m_Breed), eHideNone);
        } else if !self.m_Cultivar.is_empty() {
            joiner.add("cultivar", s_first_part(&self.m_Cultivar), eHideNone);
        }

        s_add_voucher_and_isolate(&self.m_Taxname, &self.m_Strain, &self.m_SpecimenVoucher, &self.m_Isolate, &mut joiner);

        if !self.m_Chromosome.is_empty() {
            joiner.add("chromosome", &self.m_Chromosome, eHideNone);
        } else if !self.m_LinkageGroup.is_empty() {
            joiner.add("linkage group", &self.m_LinkageGroup, eHideNone);
        }
        if !self.m_Clone.is_empty() {
            self.x_add_clones(&mut joiner);
        }
        if !self.m_Map.is_empty() {
            joiner.add("map", &self.m_Map, eHideNone);
        }
        if !self.m_Plasmid.is_empty() && self.m_IsWGS {
            joiner.add("plasmid", &self.m_Plasmid, eHideNone);
        }

        // string tmp will be used in the case m_GeneralId > 0
        if self.m_Genome == G::eGenome_plasmid && self.m_Topology == CSeq_inst::eTopology_circular {
        } else if self.m_Genome == G::eGenome_chromosome {
        } else if !self.m_GeneralStr.is_empty() {
            if self.m_GeneralStr != self.m_Chromosome && (!self.m_IsWGS || self.m_GeneralStr != self.m_Plasmid) {
                joiner.add("", &self.m_GeneralStr, eHideType);
            }
        } else if self.m_GeneralId > 0 {
            let tmp: string = self.m_GeneralId.to_string().into();
            if tmp != self.m_Chromosome && (!self.m_IsWGS || tmp != self.m_Plasmid) {
                joiner.add("", &tmp, eHideType);
            }
        }

        self.m_MainTitle = NStr::truncate_spaces(&joiner.join()).to_vec();
    }

    /// Generate title for optical map
    fn x_set_title_from_map(&mut self) {
        let mut joiner = CDefLineJoiner::default();
        joiner.add("organism", &self.m_Taxname, eHideType);

        if !self.m_Strain.is_empty() && !s_ends_with_strain(&self.m_Taxname, &self.m_Strain) {
            joiner.add("strain", s_first_part(&self.m_Strain), eHideNone);
        }
        if !self.m_Substrain.is_empty() && !s_ends_with_strain(&self.m_Taxname, &self.m_Substrain) {
            joiner.add("substr.", s_first_part(&self.m_Substrain), eHideNone);
        }
        if !self.m_Chromosome.is_empty() {
            joiner.add("chromosome", &self.m_Chromosome, eHideNone);
        } else if self.m_IsChromosome {
            joiner.add("location", b"chromosome", eHideType);
        }
        if !self.m_Plasmid.is_empty() {
            joiner.add("plasmid", &self.m_Plasmid, eHideNone);
        } else if self.m_IsPlasmid {
            joiner.add("location", b"plasmid", eHideType);
        }
        if !self.m_Isolate.is_empty() {
            joiner.add("isolate", &self.m_Isolate, eHideNone);
        }

        self.m_MainTitle = joiner.join();
        if !self.m_rEnzyme.is_empty() {
            self.m_MainTitle.extend_from_slice(&STR!(", ", self.m_rEnzyme, " whole genome map"));
        }
        self.m_MainTitle = NStr::truncate_spaces(&self.m_MainTitle).to_vec();
    }

    /// Generate TPA or TSA prefix
    fn x_set_prefix(&self) -> string {
        let t = &self.m_MainTitle;
        if self.m_IsUnverified {
            if !s_find(t, b"UNVERIFIED") {
                return self.m_UnverifiedPrefix.clone();
            }
        } else if self.m_IsUnreviewed {
            if !s_find(t, b"UNREVIEWED") {
                return self.m_UnreviewedPrefix.clone();
            }
        } else if self.m_ThirdParty {
            return if self.m_TPAExp {
                b"TPA_exp: ".to_vec()
            } else if self.m_TPAInf {
                b"TPA_inf: ".to_vec()
            } else if self.m_TPAReasm {
                b"TPA_asm: ".to_vec()
            } else {
                b"TPA: ".to_vec()
            };
        } else if self.m_IsTSA {
            return b"TSA: ".to_vec();
        } else if self.m_IsTLS {
            return b"TLS: ".to_vec();
        } else if self.m_Multispecies && self.m_IsWP {
            return b"MULTISPECIES: ".to_vec();
        } else if self.m_IsPseudogene && !s_find(t, b"PUTATIVE PSEUDOGENE") {
            return b"PUTATIVE PSEUDOGENE: ".to_vec();
        }
        string::new()
    }

    fn x_count_gaps(bsh: &CBioseq_Handle) -> Result<i32, CException> {
        let sel = SSeqMapSelector::with_flags(CSeqMap::fFindGap, 0);
        let mut it = CSeqMap_CI::new(&bsh.get_seq_map()?, Some(bsh.get_scope()), &sel, 0)?;
        let mut gaps = 0;
        while it.is_valid() {
            gaps += 1;
            it.next(true)?;
        }
        Ok(gaps)
    }

    /// Generate suffix if not already present
    fn x_set_suffix(&self, bsh: &CBioseq_Handle, append_complete: bool) -> Result<string, CException> {
        let mut type_ = string::new();
        let mut study = string::new();
        let mut comp: &str = "";
        let t = &self.m_MainTitle;
        // the text to add if the title doesn't have the words
        let unless = |words: &str, add: &str| -> string { if s_find(t, words.as_bytes()) { string::new() } else { add.into() } };

        match self.m_MITech {
            M::eTech_htgs_0 => type_ = unless("LOW-PASS", ", LOW-PASS SEQUENCE SAMPLING"),
            M::eTech_htgs_1 | M::eTech_htgs_2 => {
                if self.m_HTGSDraft {
                    type_ = unless("WORKING DRAFT", ", WORKING DRAFT SEQUENCE");
                } else if !self.m_HTGSCancelled {
                    type_ = unless("SEQUENCING IN", ", *** SEQUENCING IN PROGRESS ***");
                }
                let un = if self.m_MITech == M::eTech_htgs_1 { "un" } else { "" };
                if self.m_IsDelta {
                    let pieces = 1 + Self::x_count_gaps(bsh)?;
                    if pieces != 1 {
                        type_.extend_from_slice(&STR!(", ", pieces.to_string(), " ", un, "ordered pieces"));
                    }
                }
            }
            M::eTech_htgs_3 => type_ = unless("complete sequence", ", complete sequence"),
            M::eTech_est => type_ = unless("mRNA sequence", ", mRNA sequence"),
            M::eTech_sts => type_ = unless("sequence tagged site", ", sequence tagged site"),
            M::eTech_survey => type_ = unless("genomic survey sequence", ", genomic survey sequence"),
            M::eTech_wgs => {
                if self.m_WGSMaster {
                    type_ = unless("whole genome shotgun sequencing project", ", whole genome shotgun sequencing project");
                } else if !s_find(t, b"whole genome shotgun sequence") {
                    let o = &self.m_Organelle;
                    if !o.is_empty() && !s_find(t, o) {
                        if (NStr::equal_nocase(o, b"mitochondrial") || NStr::equal_nocase(o, b"mitochondrion")) && (s_find(t, b"mitochondrial") || s_find(t, b"mitochondrion")) {
                        } else if NStr::equal_nocase(o, b"chromosome") && (s_find(t, b"linkage group") || s_find(t, b"chromosome")) {
                        } else {
                            type_ = STR!(" ", o);
                        }
                    }
                    type_.extend_from_slice(b", whole genome shotgun sequence");
                }
            }
            M::eTech_tsa => {
                if self.m_TSAMaster {
                    type_ = unless("transcriptome shotgun assembly", ", transcriptome shotgun assembly");
                } else {
                    let add = match self.m_MIBiomol {
                        M::eBiomol_mRNA => ", mRNA sequence",
                        M::eBiomol_rRNA => ", rRNA sequence",
                        M::eBiomol_ncRNA => ", ncRNA sequence",
                        M::eBiomol_pre_RNA | M::eBiomol_snRNA | M::eBiomol_scRNA | M::eBiomol_cRNA | M::eBiomol_snoRNA | M::eBiomol_transcribed_RNA => ", transcribed RNA sequence",
                        _ => "",
                    };
                    type_ = unless("RNA sequence", add);
                }
            }
            M::eTech_targeted => {
                type_ = if self.m_TLSMaster { unless("targeted locus study", ", targeted locus study") } else { unless("sequence", ", sequence") };
                if !self.m_TargetedLocus.is_empty() && !s_find(t, &self.m_TargetedLocus) {
                    study = self.m_TargetedLocus.clone();
                }
            }
            _ => {}
        }

        if append_complete && !s_find(t, b"complete") && !s_find(t, b"partial") && self.m_MICompleteness == M::eCompleteness_complete {
            if self.m_IsPlasmid {
                comp = ", complete sequence";
            } else if let G::eGenome_mitochondrion | G::eGenome_chloroplast | G::eGenome_kinetoplast | G::eGenome_plastid | G::eGenome_apicoplast = self.m_Genome {
                comp = ", complete genome";
            } else if self.m_IsChromosome {
                comp = if !self.m_Chromosome.is_empty() || !self.m_LinkageGroup.is_empty() { ", complete sequence" } else { ", complete genome" };
            }
        }

        if self.m_Unordered && self.m_IsDelta {
            let num_gaps = Self::x_count_gaps(bsh)?;
            if num_gaps > 0 {
                type_.extend_from_slice(&STR!(", ", (num_gaps + 1).to_string(), " unordered pieces"));
            }
        }

        Ok(if !study.is_empty() { STR!(" ", study, " ", type_, comp) } else { STR!(type_, comp) })
    }

    /// Replace the organism at the end of a protein's title
    fn x_adjust_protein_title_suffix(&mut self, bsh: &CBioseq_Handle) -> Result<(), CException> {
        let Some(source) = &self.m_Source else { return Ok(()) };

        if let Some(taxname) = &source.org.taxname {
            self.m_Taxname = taxname.clone();
        }
        if source.genome.is_some() {
            self.m_Genome = source.get_genome();
        }
        if let Some(COrgName_C_Name::e_Binomial(bon)) = source.org.orgname.as_ref().and_then(|onp| onp.name.as_ref()) {
            self.m_Genus = bon.genus.clone();
            if let Some(species) = &bon.species {
                self.m_Species = species.clone();
            }
        }

        s_trim_main_title(&mut self.m_MainTitle);

        // find [taxname]
        let mut tpos = None;
        if self.m_MainTitle.len() > self.m_Taxname.len() + 4 {
            tpos = s_title_ends_in_organism(&self.m_MainTitle, &self.m_Taxname);
            if tpos.is_none() {
                let binomial = STR!(self.m_Genus, " ", self.m_Species);
                tpos = s_title_ends_in_organism(&self.m_MainTitle, &binomial);
                if tpos.is_none()
                    && self.m_IsCrossKingdom
                    && let Some(pos) = s_rfind_nocase(&self.m_MainTitle, b"][")
                {
                    self.m_MainTitle.truncate(pos + 1);
                    s_trim_main_title(&mut self.m_MainTitle);
                    tpos = s_title_ends_in_organism(&self.m_MainTitle, &self.m_Taxname);
                }
            }
        }

        // do not change unless [genus species] was at the end
        let Some(tpos) = tpos else { return Ok(()) };

        // strip organism name
        self.m_MainTitle.truncate(tpos);
        s_trim_main_title(&mut self.m_MainTitle);

        // strip organelle in parentheses
        let mut opos = None;
        if self.m_MainTitle.len() > 2 && self.m_MainTitle.ends_with(b")") {
            if let Some(pos) = self.m_MainTitle.iter().rposition(|&c| c == b'(')
                && s_proteinOrganellePrefix[2..].iter().any(|str| !str.is_empty() && self.m_MainTitle.ends_with(&STR!("(", str, ")")))
            {
                opos = Some(pos);
            }
            s_trim_main_title(&mut self.m_MainTitle);
        }
        if let Some(opos) = opos {
            self.m_MainTitle.truncate(opos);
            s_trim_main_title(&mut self.m_MainTitle);
        }

        // then adjust ending
        if self.m_MainTitle.ends_with(b", partial") {
            self.m_MainTitle.truncate(self.m_MainTitle.len() - 9);
            s_trim_main_title(&mut self.m_MainTitle);
        }
        if !self.x_is_complete() {
            self.m_MainTitle.extend_from_slice(b", partial");
        }

        self.x_add_organism(bsh)
    }

    fn x_is_complete(&self) -> bool {
        !matches!(self.m_MICompleteness, M::eCompleteness_partial | M::eCompleteness_no_left | M::eCompleteness_no_right | M::eCompleteness_no_ends)
    }

    /// Main method
    pub fn generate_defline(&mut self, bsh: &CBioseq_Handle, flags: TUserFlags) -> Result<string, CException> {
        let mut capitalize = true;
        let mut append_complete = false;

        // set flags from record components
        self.x_set_flags(bsh, flags)?;

        if !self.m_Reconstruct {
            // look for existing instantiated title
            // strip trailing periods, commas, semicolons, etc.
            s_trim_main_title(&mut self.m_MainTitle);
            if !self.m_MainTitle.is_empty() {
                capitalize = false;
            }
        }

        // adjust protein title suffix
        if self.m_IsAA && !self.m_MainTitle.is_empty() && flags & fLeavePrefixSuffix == 0 {
            self.x_adjust_protein_title_suffix(bsh)?;
        }

        // use autodef user object, if present, to generate title
        if self.m_MainTitle.is_empty()
            && self.m_IsNA
            && flags & fDoNotUseAutoDef == 0
            && !self.m_IsTLS
            && !self.m_IsNZ
        {
            let mut desc_it = CSeqdesc_CI::new(bsh, CSeqdesc_E_Choice::e_User, 0)?;
            while let Some(desc) = desc_it.next()? {
                if let CSeqdesc::e_User(user) = &desc
                    && matches!(&user.type_, CObject_id::e_Str(t) if t.eq_ignore_ascii_case(b"AutodefOptions"))
                {
                    let mut autodef = CAutoDef::default();
                    autodef.set_options_object(user)?;
                    let mut mod_combo = CAutoDefModifierCombo::default();
                    let mut options = CAutoDefOptions::default();
                    options.init_from_user_object(user)?;
                    mod_combo.set_options(&options);
                    self.m_MainTitle = autodef.get_one_def_line(&mod_combo, bsh)?;
                    s_trim_main_title(&mut self.m_MainTitle);
                    break;
                }
            }
        }

        // now set appropriate title
        if self.m_MainTitle.is_empty() {
            // PDB and patent records do not normally need source data
            if self.m_IsPDB {
                self.x_set_title_from_pdb();
            } else if self.m_IsPatent {
                self.x_set_title_from_patent();
            }

            if self.m_MainTitle.is_empty() {
                // set fields from source information
                self.x_set_bio_src(bsh)?;

                // several record types have specific methods
                if self.m_IsNC {
                    self.x_set_title_from_nc();
                } else if self.m_IsNM && !self.m_LocalAnnotsOnly {
                    self.x_set_title_from_nm(bsh)?;
                } else if self.m_IsNR {
                    self.x_set_title_from_nr(bsh)?;
                } else if self.m_IsAA {
                    self.x_set_title_from_protein(bsh)?;
                } else if self.m_IsSeg && !self.m_IsEST_STS_GSS {
                    self.x_set_title_from_seg_seq(bsh)?;
                } else if self.m_IsTSA || (self.m_IsWGS && !self.m_WGSMaster) || (self.m_IsTLS && !self.m_TLSMaster) {
                    self.x_set_title_from_wgs();
                } else if self.m_IsMap {
                    self.x_set_title_from_map();
                }

                if self.m_MainTitle.is_empty() && self.m_GpipeMode {
                    self.x_set_title_from_gpipe();
                }

                if self.m_MainTitle.is_empty() {
                    // default title using source fields
                    self.x_set_title_from_bio_src();
                    if self.m_MICompleteness == M::eCompleteness_complete && !self.m_MainTitle.is_empty() {
                        append_complete = true;
                    }
                }
            }
        }

        // remove TPA or TSA prefix, will rely on other data in record to set
        if flags & fLeavePrefixSuffix == 0 {
            for str in s_tpaPrefixList {
                if self.m_MainTitle.len() >= str.len() && self.m_MainTitle[..str.len()].eq_ignore_ascii_case(str) {
                    self.m_MainTitle.drain(..str.len());
                    s_trim_start(&mut self.m_MainTitle);
                }
            }
        }

        // strip leading spaces remaining after removal of old TPA or TSA prefixes
        s_trim_start(&mut self.m_MainTitle);

        // strip trailing commas, semicolons, and spaces (period may be an sp. species name)
        let mut decoded = NStr::html_decode(&self.m_MainTitle)?;
        s_trim_end(&mut decoded, b",;~ ");

        let mut mag: &str = "";
        let mut prefix = string::new();
        let mut suffix = string::new();
        if flags & fLeavePrefixSuffix == 0 {
            // calcualte prefix
            prefix = self.x_set_prefix();

            // calculate suffix
            suffix = self.x_set_suffix(bsh, append_complete)?;

            if !self.m_MetaGenomeSource.is_empty() {
                mag = if prefix.is_empty() { "MAG: " } else { "MAG " };
            }
        }

        // produce final result
        let penult = STR!(mag, prefix, decoded, suffix);
        let mut r#final = x_clean_and_compress(&penult, self.m_IsAA);

        if !self.m_IsPDB && !self.m_IsPatent && !self.m_IsAA && !self.m_IsSeg && capitalize {
            // the first letter of a title that was made here
            if let Some(c) = r#final.first_mut() {
                c.make_ascii_uppercase();
            }
        }
        Ok(r#final)
    }
}

/// `CDeflineGenerator().GenerateDefline(bsh, flags)`
pub fn generate_defline(bsh: &CBioseq_Handle, flags: TUserFlags) -> Result<string, CException> {
    CDeflineGenerator::new().generate_defline(bsh, flags)
}
