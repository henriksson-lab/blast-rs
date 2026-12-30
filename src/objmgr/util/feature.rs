//! objmgr/util/feature: labels of features, and the tree of features that finds the gene of a coding region.
//!
//! Left out: labels of the type (`fFGL_Type`), and those of publications, as titles are only made from features of other kinds
//! (they give an error); in the tree all modes but the default ones, and everything except the best gene for a coding region.
//!
//! `std::sort` leaves the order of equal ranges open. Here it is the order in which the features were added.
use super::seq_loc_util::*;
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seq::seqport_util::{CSeqportUtil, TIndex};
use crate::objects::seqfeat::*;
use crate::objects::seqloc::*;
use crate::objects::*;
use crate::objmgr::tse_info::CAnnotObject_Info;
use crate::objmgr::annot_selector::{self, SAnnotSelector, eResolve_All};
use crate::objmgr::feat_ci::{CFeat_CI, CMappedFeat};
use crate::objmgr::handle_range::eStrandAny;
use crate::objmgr::handle_range_map::{CHandleRangeMap, eNoTransSplicing};
use crate::objmgr::scope::CScope;
use crate::objmgr::tse_info::eFeatId_id;
use crate::serial::{CEnumeratedTypeValues, CInvalidChoiceSelection};
use crate::serial::objistrasnb::eFNP_Default;
use crate::serial::objostrasn::CObjectOStreamAsn;
use crate::util::range::TSeqRange;
use std::collections::{BTreeMap, BTreeSet};

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

/// Appends a label onto tlabel for a CSeqFeatData::e_Cdregion
fn s_get_cdregion_label(feat: &CSeq_feat, cdregion: &CCdregion, tlabel: &mut string, scope: Option<&CScope>) -> Result<(), CException> {
    let mut gref = None;
    let mut pref = None;

    // Look for CProt_ref object to create a label from
    for xref in feat.xref.iter().flatten() {
        match &xref.data {
            Some(CSeqFeatData::e_Prot(prot)) => pref = Some(prot),
            Some(CSeqFeatData::e_Gene(gene)) => gref = Some(gene),
            _ => {}
        }
    }

    // Try and create a label from a CProt_ref in CSeqFeatXref in feature
    if let Some(pref) = pref {
        pref.get_label(tlabel);
        return Ok(());
    }

    // Try and create a label from a CProt_ref in the feat product and return if found
    if let (Some(product), Some(scope)) = (&feat.product, scope) {
        let mut from_product = || -> Result<bool, CException> {
            let id = get_id(product, Some(scope))?;
            if let Some(hnd) = scope.get_bioseq_handle(id)? {
                let mut sel = SAnnotSelector::default();
                sel.include_feat_type(CSeqFeatData_E_Choice::e_Prot);
                if let Some(feat_it) = CFeat_CI::from_bioseq(&hnd, &sel)?.first() {
                    feat_it.get_data()?.get_prot()?.get_label(tlabel);
                    return Ok(true);
                }
            } else {
                err_post(eDiag_Error, &STR!("cannot find sequence: ", id.as_fasta_string()));
            }
            Ok(false)
        };
        match from_product() {
            Ok(true) => return Ok(()),
            Ok(false) => {}
            Err(e) if e.is_a("CObjmgrUtilException") => {}
            Err(e) => return Err(e),
        }
    }

    // Try and create a label from a CGene_ref in CSeqFeatXref in feature
    if let Some(gref) = gref {
        gref.get_label(tlabel);
    }

    // check to see if the CDregion is just an open reading frame
    if cdregion.orf == Some(true) {
        let frame = match cdregion.get_frame() {
            CCdregion::eFrame_not_set => "frame not set; ",
            CCdregion::eFrame_one => "frame 1; ",
            CCdregion::eFrame_two => "frame 2; ",
            CCdregion::eFrame_three => "frame 3; ",
            _ => "",
        };
        let strand = match get_strand(&feat.location, scope)? {
            eNa_strand_plus => "positive strand",
            eNa_strand_minus => "negative strand",
            eNa_strand_both => "both strands",
            eNa_strand_both_rev => "both strands (reverse)",
            _ => "strand unknown",
        };
        tlabel.extend(STR!("open reading frame: ", frame, strand));
    }
    Ok(())
}

/// Appends a label onto "label" based on the type of feature
fn s_get_type_label(feat: &CSeq_feat, label: &mut string) {
    let data = &feat.data;
    let idx = data.get_subtype();
    // Determine typelabel
    let tlabel = if idx != CSeqFeatData::eSubtype_bad {
        let vocab = if matches!(data, CSeqFeatData::e_Prot(_)) && idx != CSeqFeatData::eSubtype_prot { eVocabulary_genbank } else { eVocabulary_full };
        let tlabel = data.get_key(vocab);
        match data {
            CSeqFeatData::e_Imp(_) if tlabel == b"variation" => b"Variation".to_vec(),
            CSeqFeatData::e_Imp(_) if tlabel != b"CDS" => STR!("[", tlabel, "]"),
            CSeqFeatData::e_Region(region) if region == b"Domain" && feat.comment.is_some() => b"Domain".to_vec(),
            _ => tlabel,
        }
    } else if let CSeqFeatData::e_Imp(imp) = data {
        STR!("[", imp.key, "]")
    } else {
        b"Unknown=0".to_vec()
    };
    label.extend(tlabel);
}

fn s_get_rna_ref_label_from_comment(feat: &CSeq_feat, label: &mut string, type_label: &[u8]) {
    match &feat.comment {
        Some(comment) if !comment.is_empty() => label.extend(comment),
        _ => label.extend(type_label),
    }
}

/// The three letters of the amino acid of a tRNA; `None` if there is no such residue
fn s_get_trna_label(aa: &CTrna_ext_C_Aa) -> Result<Option<string>, CException> {
    use CSeq_data_E_Choice as E;
    let from_code = |code_type, aa_code: i32| -> Result<Option<string>, CException> {
        let str_aa_code = CSeqportUtil::get_code(code_type, aa_code as TIndex)?.clone();
        let in_seq = if code_type == E::e_Iupacaa { CSeq_data::e_Iupacaa(CIUPACaa(str_aa_code)) } else { CSeq_data::e_Ncbieaa(CNCBIeaa(str_aa_code)) };
        let mut out_seq = CSeq_data::e_not_set;
        CSeqportUtil::convert(&in_seq, &mut out_seq, E::e_Ncbistdaa, 0, 0)?;
        match &out_seq {
            CSeq_data::e_Ncbistdaa(x) if !x.0.is_empty() => Ok(Some(CSeqportUtil::get_iupacaa3(x.0[0] as i8 as TIndex)?.clone())),
            _ => Ok(None),
        }
    };
    match aa {
        CTrna_ext_C_Aa::e_Iupacaa(aa_code) => from_code(E::e_Iupacaa, *aa_code),
        CTrna_ext_C_Aa::e_Ncbieaa(aa_code) => from_code(E::e_Ncbieaa, *aa_code),
        CTrna_ext_C_Aa::e_Ncbi8aa(aa_code) | CTrna_ext_C_Aa::e_Ncbistdaa(aa_code) => Ok(Some(CSeqportUtil::get_iupacaa3(*aa_code as TIndex)?.clone())),
        CTrna_ext_C_Aa::e_not_set => Ok(Some(string::new())),
    }
}

/// Appends a label onto "label" for a CRNA_ref
fn s_get_rna_ref_label(feat: &CSeq_feat, rna: &CRNA_ref, label: &mut string, type_label: &[u8]) -> Result<(), CException> {
    // Append a label based on the type of the ext of the CRna_ref
    match &rna.ext {
        None | Some(CRNA_ref_C_Ext::e_not_set) => s_get_rna_ref_label_from_comment(feat, label, type_label),
        Some(CRNA_ref_C_Ext::e_Name(name)) => {
            let mut tmp_label = name;
            if [&b"ncRNA"[..], b"tmRNA", b"misc_RNA"].contains(&name.as_slice())
                && let Some(q) = feat.qual.iter().flatten().find(|q| q.qual == b"product")
            {
                tmp_label = &q.val;
            }
            if !tmp_label.is_empty() && !NStr::contains(tmp_label, type_label) {
                label.extend(STR!(type_label, "-", tmp_label));
            } else if !tmp_label.is_empty() {
                label.extend(tmp_label);
            } else {
                label.extend(type_label);
            }
        }
        Some(CRNA_ref_C_Ext::e_TRNA(trna)) => match &trna.aa {
            None => s_get_rna_ref_label_from_comment(feat, label, type_label),
            Some(aa) => match s_get_trna_label(aa) {
                Ok(tmp_label) => {
                    if tmp_label.is_none() {
                        s_get_rna_ref_label_from_comment(feat, label, type_label);
                    }
                    label.extend(STR!(type_label, "-", tmp_label.unwrap_or_default()));
                }
                // fall back to comment (if any)
                Err(e) if e.is_a("CSeqportUtil::CBadIndex") => s_get_rna_ref_label_from_comment(feat, label, type_label),
                Err(e) => return Err(e),
            },
        },
        Some(CRNA_ref_C_Ext::e_Gen(gen_)) => match gen_.product.as_ref().or(gen_.class.as_ref()) {
            Some(x) => *label = x.clone(),
            None => s_get_rna_ref_label_from_comment(feat, label, type_label),
        },
    }
    Ok(())
}

fn s_get_variation_dbtag_label(tlabel: &mut string, dbtag: &CDbtag) -> Result<(), CException> {
    if dbtag.db == b"dbSNP" {
        if !tlabel.is_empty() {
            tlabel.extend(b", ");
        }
        match &dbtag.tag {
            CObject_id::e_Id(id) => tlabel.extend(STR!("rs", id.to_string())),
            CObject_id::e_Str(str) => tlabel.extend(str),
            CObject_id::e_not_set => NCBI_THROW!(CInvalidChoiceSelection, eFail, "CObject_id::GetStr(): Invalid choice selection: NCBI-General::Object-id"),
        }
    }
    Ok(())
}

/// Appends a label to tlabel for a CImp_feat. A return value of true indicates that the label was created for a CImp_feat
/// key = "Site-ref"
fn s_get_imp_label(feat: &CSeq_feat, tlabel: &mut string, type_label: &[u8]) -> Result<bool, CException> {
    let subtype = feat.data.get_subtype();
    let quals = || feat.qual.iter().flatten();
    let find = |name: &[u8]| quals().find(|it| NStr::equal_nocase(&it.qual, name)).map(|it| &it.val);
    match subtype {
        // If the key is Site-ref
        CSeqFeatData::eSubtype_site_ref => {
            if feat.cit.is_some() {
                // Create label based on Pub-set
                NCBI_THROW!(CObjmgrUtilException, eNotImplemented, "GetLabel: labels of publications are not supported in this version")
            }
        }
        CSeqFeatData::eSubtype_variation => {
            for it in feat.dbxref.iter().flatten() {
                s_get_variation_dbtag_label(tlabel, it)?;
            }
        }
        // else if the key is not Site-ref
        CSeqFeatData::eSubtype_Imp_CDS => tlabel.extend(b"[CDS]"),
        CSeqFeatData::eSubtype_repeat_unit | CSeqFeatData::eSubtype_repeat_region => {
            // If qualifier qual is rpt_family append qualifier val; if nothing has been appended yet, the type
            tlabel.extend(find(b"rpt_family").map_or(type_label, |x| x));
        }
        CSeqFeatData::eSubtype_STS => {
            if let Some(val) = find(b"standard_name") {
                *tlabel = val.clone();
            } else if let Some(comment) = &feat.comment {
                tlabel.extend(comment.split(|c| *c == b';').next().unwrap_or_default());
            } else {
                tlabel.extend(type_label);
            }
        }
        CSeqFeatData::eSubtype_misc_feature => {}
        _ if feat.qual.is_some() => {
            // Look for a single qualifier qual in order of preference "standard_name", "function", "number", any and
            // append to tlabel and return if found
            let (mut std_name, mut func, mut num, mut other): (&[u8], &[u8], &[u8], &[u8]) = (b"", b"", b"", b"");
            for it in quals() {
                if other.is_empty() {
                    other = &it.val;
                }
                if std_name.is_empty() && NStr::equal_nocase(&it.qual, b"standard_name") {
                    std_name = &it.val;
                    break; // no need to search further if found
                }
                if func.is_empty() && NStr::equal_nocase(&it.qual, b"function") {
                    func = &it.val;
                    continue;
                }
                if num.is_empty() && NStr::equal_nocase(&it.qual, b"number") {
                    num = &it.val;
                    continue;
                }
            }
            // Append type_label if there is none
            tlabel.extend([std_name, func, num, other].into_iter().find(|x| !x.is_empty()).unwrap_or(type_label));
        }
        _ => {}
    }
    Ok(false)
}

/// Return a label based on the content of the feature
fn s_get_content_label(feat: &CSeq_feat, label: &mut string, type_label: &[u8], scope: Option<&CScope>) -> Result<(), CException> {
    let mut tlabel = string::new();
    // Get a content label dependent on the type of the feature data
    match &feat.data {
        CSeqFeatData::e_Gene(gene) => gene.get_label(&mut tlabel),
        CSeqFeatData::e_Cdregion(cdregion) => s_get_cdregion_label(feat, cdregion, &mut tlabel, scope)?,
        CSeqFeatData::e_Prot(prot) => prot.get_label(&mut tlabel),
        CSeqFeatData::e_Imp(_) => {
            if s_get_imp_label(feat, &mut tlabel, type_label)? {
                label.extend(tlabel);
                return Ok(());
            }
        }
        CSeqFeatData::e_Org(org) => org.get_label(&mut tlabel),
        CSeqFeatData::e_Rna(rna) => s_get_rna_ref_label(feat, rna, &mut tlabel, type_label)?,
        CSeqFeatData::e_Region(region) => match &feat.comment {
            Some(comment) if NStr::contains(region, b"Domain") => tlabel.extend(comment),
            _ => tlabel.extend(region),
        },
        CSeqFeatData::e_Comment(_) => tlabel.extend(feat.comment.iter().flatten()),
        // the ASN string name of the enumerated type
        CSeqFeatData::e_Bond(x) => tlabel.extend(CSeqFeatData_Bond_values::find_name(*x).unwrap_or_default().bytes()),
        CSeqFeatData::e_Site(x) => tlabel.extend(CSeqFeatData_Site_values::find_name(*x).unwrap_or_default().bytes()),
        CSeqFeatData::e_Psec_str(x) => tlabel.extend(CSeqFeatData_Psec_str_values::find_name(*x).unwrap_or_default().bytes()),
        CSeqFeatData::e_Rsite(rsite) => match rsite {
            CRsite_ref::e_Str(str) => tlabel.extend(str),
            CRsite_ref::e_Db(db) => tlabel.extend(if let CObject_id::e_Str(str) = &db.tag { str } else { &b"?"[..] }),
            CRsite_ref::e_not_set => {}
        },
        CSeqFeatData::e_User(user) => {
            if let Some(class) = &user.class {
                tlabel.extend(class);
            } else if let CObject_id::e_Str(str) = &user.type_ {
                tlabel.extend(str);
            }
        }
        CSeqFeatData::e_Seq(_) | CSeqFeatData::e_Txinit(_) | CSeqFeatData::e_Num(_) | CSeqFeatData::e_Clone(_) | CSeqFeatData::e_not_set => {}
        CSeqFeatData::e_Non_std_residue(x) => tlabel.extend(x),
        CSeqFeatData::e_Het(x) => tlabel.extend(&x.0),
        CSeqFeatData::e_Variation(var) => {
            if let Some(id) = &var.id {
                s_get_variation_dbtag_label(&mut tlabel, id)?;
            }
            if let Some(name) = &var.name {
                if !tlabel.is_empty() {
                    tlabel.extend(b", ");
                }
                tlabel.extend(name);
            }
        }
        CSeqFeatData::e_Biosrc(biosrc) => {
            let mut str = string::new();
            for iter in biosrc.subtype.iter().flatten() {
                if !str.is_empty() {
                    str.extend(b"; ");
                }
                iter.get_label(&mut str);
            }
            if str.is_empty() {
                biosrc.org.get_label(&mut str);
            } else {
                str.extend(b" (");
                biosrc.org.get_label(&mut str);
                str.extend(b")");
            }
            tlabel.extend(str);
        }
        CSeqFeatData::e_Pub(_) => NCBI_THROW!(CObjmgrUtilException, eNotImplemented, "GetLabel: labels of publications are not supported in this version"),
    }

    // Return if a label has been calculated above
    if tlabel.is_empty() {
        // Put Seq-feat qual into label
        let mut prefix = "/";
        for it in feat.qual.iter().flatten() {
            tlabel.extend(STR!(prefix, it.qual));
            prefix = " /";
            if !it.val.is_empty() {
                tlabel.extend(STR!("=", it.val));
            }
        }
        // Put Seq-feat comment into label
        if let Some(comment) = &feat.comment {
            if !tlabel.is_empty() {
                tlabel.extend(b"; ");
            }
            tlabel.extend(comment);
        }
    }
    label.extend(tlabel);
    Ok(())
}

/// `GetLabel(feat, label, fFGL_Content, scope)`: returns a label for a feature.
pub fn get_label(feat: &CSeq_feat, label: &mut string, scope: Option<&CScope>) -> Result<(), CException> {
    // Get the type label
    let mut type_label = string::new();
    s_get_type_label(feat, &mut type_label);
    // Append the content label
    let label_len = label.len();
    s_get_content_label(feat, label, &type_label, scope)?;
    // If there is no content label, append the type label
    if label.len() == label_len {
        label.extend(type_label);
    }
    Ok(())
}

type S = CSeqFeatData;

#[derive(Clone, Copy)]
struct STypeLink {
    /// initial feature type
    m_StartType: CSeqFeatData_ESubtype,
    /// current link child type
    m_CurrentType: CSeqFeatData_ESubtype,
    /// current link parent type
    m_ParentType: CSeqFeatData_ESubtype,
    m_ByProduct: bool,
}

impl STypeLink {
    fn new(subtype: CSeqFeatData_ESubtype) -> Self {
        Self::with_start(subtype, S::eSubtype_bad)
    }

    fn with_start(subtype: CSeqFeatData_ESubtype, start: CSeqFeatData_ESubtype) -> Self {
        let parent = match subtype {
            // artificial subtypes
            S::eSubtype_max | S::eSubtype_bad => S::eSubtype_bad,
            // operon and gap features do not inherit anything
            S::eSubtype_operon | S::eSubtype_gap => S::eSubtype_bad,
            // Gene features can inherit operon by overlap (CONTAINED_WITHIN)
            S::eSubtype_gene => S::eSubtype_operon,
            S::eSubtype_mat_peptide | S::eSubtype_sig_peptide | S::eSubtype_transit_peptide => S::eSubtype_prot,
            S::eSubtype_mRNA => S::eSubtype_biosrc,
            S::eSubtype_cdregion => S::eSubtype_mRNA,
            S::eSubtype_prot => S::eSubtype_cdregion,
            S::eSubtype_ncRNA => S::eSubtype_preRNA,
            S::eSubtype_misc_feature
            | S::eSubtype_regulatory
            | S::eSubtype_protein_bind
            | S::eSubtype_repeat_region
            | S::eSubtype_misc_recomb
            | S::eSubtype_mobile_element
            | S::eSubtype_rep_origin
            | S::eSubtype_misc_structure
            | S::eSubtype_stem_loop => S::eSubtype_region,
            _ => S::eSubtype_gene,
        };
        STypeLink {
            m_StartType: if start == S::eSubtype_bad { subtype } else { start },
            m_CurrentType: subtype,
            m_ParentType: parent,
            m_ByProduct: subtype == S::eSubtype_prot,
        }
    }

    fn is_valid(&self) -> bool {
        self.m_ParentType != S::eSubtype_bad
    }

    /// `CanHaveCommonGene` is the same
    fn can_have_gene_parent(&self) -> bool {
        self.is_valid() && self.m_CurrentType != S::eSubtype_gene
    }

    /// special cdregion to mRNA/VDJ_segment/C_range link
    fn get_multi_parent_types(&self) -> Option<&'static [CSeqFeatData_ESubtype]> {
        // cdregion to mRNA can also link to C_region or VDJ_segment
        static sm_SpecialVDJTypes: [CSeqFeatData_ESubtype; 5] = [S::eSubtype_mRNA, S::eSubtype_C_region, S::eSubtype_V_segment, S::eSubtype_D_segment, S::eSubtype_J_segment];
        (!self.m_ByProduct && self.overlap_by_intervals()).then_some(&sm_SpecialVDJTypes)
    }

    /// check for overlap by intervals
    fn overlap_by_intervals(&self) -> bool {
        self.m_StartType == S::eSubtype_cdregion && self.m_CurrentType == S::eSubtype_cdregion && self.m_ParentType == S::eSubtype_mRNA
    }

    fn next(&mut self) {
        if self.m_CurrentType == S::eSubtype_prot && self.m_ParentType == S::eSubtype_cdregion && self.m_ByProduct {
            // allow linking proteins to cdregion by product and then location.
            self.m_ByProduct = false;
            return;
        }
        match self.m_ParentType {
            // no inherit of operons if no gene
            S::eSubtype_gene => self.m_ParentType = S::eSubtype_bad,
            S::eSubtype_mRNA => {
                if self.m_ByProduct {
                    self.m_ByProduct = false;
                    self.m_ParentType = S::eSubtype_gene;
                } else {
                    self.m_ByProduct = true;
                }
            }
            _ => *self = Self::with_start(self.m_ParentType, self.m_StartType),
        }
    }

    /// This link and all that follow
    fn iter(self) -> impl Iterator<Item = STypeLink> {
        std::iter::successors(Some(self), |link| {
            let mut link = *link;
            link.next();
            Some(link)
        })
        .take_while(|link| link.is_valid())
    }
}

fn sx_get_circular_length(scope: &CScope, id: &CSeq_id_Handle) -> TSeqPos {
    match scope.get_bioseq_handle(id.get_seq_id()) {
        Ok(Some(bh)) if bh.is_circular() => bh.get_bioseq_length().unwrap_or(kInvalidSeqPos),
        _ => kInvalidSeqPos,
    }
}

const kQual_names: [&[u8]; 3] = [b"transcript_id", b"orig_transcript_id", b"orig_protein_id"];

/// `SMatchingQuals`: the last qualifier with each of these names
fn s_matching_quals(feat: &CSeq_feat) -> [Option<&string>; 3] {
    let mut qq = [None; 3];
    if matches!(
        feat.data.get_subtype(),
        S::eSubtype_mRNA | S::eSubtype_C_region | S::eSubtype_V_segment | S::eSubtype_D_segment | S::eSubtype_J_segment | S::eSubtype_cdregion
    ) {
        for it in feat.qual.iter().flatten() {
            if let Some(i) = kQual_names.iter().position(|x| *x == it.qual) {
                qq[i] = Some(&it.val);
            }
        }
    }
    qq
}

fn sx_get_qual_match(feat1: &CSeq_feat, feat2: &CSeq_feat) -> i8 {
    let quals1 = s_matching_quals(feat1);
    let quals2 = s_matching_quals(feat2);
    quals1.iter().zip(&quals2).position(|(q1, q2)| q1.is_some() && q1 == q2).map_or(0, |i| i as i8 + 1)
}

/// feature has single empty gene xref
fn sx_gene_suppressed(feat: &CSeq_feat) -> bool {
    match feat.xref.as_deref() {
        Some([xref]) => matches!(&xref.data, Some(CSeqFeatData::e_Gene(gene)) if gene.locus.is_none() && gene.locus_tag.is_none()),
        _ => false,
    }
}

fn sx_get_overlap_type(link: &STypeLink) -> EOverlapType {
    if link.m_ParentType == S::eSubtype_gene {
        // LOCATION_SUBSET
        eOverlap_Subset
    } else if link.overlap_by_intervals() {
        eOverlap_CheckIntervals
    } else {
        eOverlap_Contained
    }
}

fn sx_get_root_distance(mut r#type: CSeqFeatData_ESubtype) -> i32 {
    let mut distance = 0;
    while r#type != S::eSubtype_bad {
        distance += 1;
        r#type = STypeLink::new(r#type).m_ParentType;
    }
    distance
}

fn sx_is_parent_type(parent_type: CSeqFeatData_ESubtype, feat_type: CSeqFeatData_ESubtype) -> bool {
    feat_type != parent_type && STypeLink::new(feat_type).iter().any(|link| link.m_ParentType == parent_type)
}

const kBetterTypeParentQuality: i32 = 1000;
const kByLocusParentQuality: i32 = 750;
const kWorseTypeParentQuality: i32 = 500;

fn sx_get_parent_type_quality(parent: CSeqFeatData_ESubtype, child: CSeqFeatData_ESubtype) -> i32 {
    let d_child = sx_get_root_distance(child);
    let d_parent = sx_get_root_distance(parent);
    if d_parent < d_child {
        // parent candidate is higher than child
        kBetterTypeParentQuality - (d_child - d_parent)
    } else {
        // parent candidate is not higher than child
        kWorseTypeParentQuality - (d_parent - d_child)
    }
}

/// Number of a feature in the tree; stands for `CFeatInfo*`
type TInfo = usize;

#[derive(Clone, Copy)]
struct SBestInfo {
    m_Quality: i8,
    m_Overlap: i64,
    m_Info: Option<TInfo>,
}

impl SBestInfo {
    const NONE: SBestInfo = SBestInfo { m_Quality: i8::MIN, m_Overlap: i64::MAX, m_Info: None };

    fn check_best(&mut self, quality: i8, overlap: i64, info: Option<TInfo>) {
        if quality > self.m_Quality || (quality == self.m_Quality && overlap < self.m_Overlap) {
            *self = SBestInfo { m_Quality: quality, m_Overlap: overlap, m_Info: info };
        }
    }
}

#[derive(Clone)]
struct SFeatRangeInfo {
    m_Id: CSeq_id_Handle,
    m_Range: TSeqRange,
    m_Info: TInfo,
    /// min start coordinate for all entries after this
    m_MinFrom: TSeqPos,
    /// index of the result
    m_Best: usize,
}

/// `CFeatInfo`
struct CFeatInfo {
    m_Feat: CMappedFeat,
    /// The scope of the feature
    m_Scope: CScope,
    m_CanMatchByQual: bool,
    m_IsSetParent: bool,
    m_IsSetGene: bool,
    m_MultiId: bool,
    m_Parent: Option<TInfo>,
    m_Gene: Option<TInfo>,
    m_Children: Vec<TInfo>,
}

impl CFeatInfo {
    fn get_subtype(&self) -> CSeqFeatData_ESubtype {
        self.m_Feat.get_feat_subtype()
    }

    fn is_gene(&self) -> bool {
        self.get_subtype() == S::eSubtype_gene
    }

    fn get_loc(&self, by_product: bool) -> Result<&CSeq_loc, CException> {
        if by_product { self.m_Feat.get_product() } else { self.m_Feat.get_location() }
    }
}

/// Selects the best parents if a child has several possible ones, and prefers parents without children.
struct CDisambiguator {
    m_IsAmbiguous: bool,
    m_Children: BTreeMap<TInfo, SCandidates>,
    m_Parents: BTreeMap<TInfo, SParentInfo>,
}

struct SParentInfo {
    m_DoesNotNeedChildren: bool,
    m_ChildrenCandidates: Vec<TInfo>,
}

struct SCandidates {
    index: usize,
    /// sorted by `SBestInfoLess`
    parents: Vec<SBestInfo>,
}

impl CDisambiguator {
    fn new(features: &[TInfo]) -> Self {
        let mut m_Children = BTreeMap::new();
        for (index, &feat) in features.iter().enumerate() {
            m_Children.entry(feat).or_insert(SCandidates { index, parents: vec![] });
        }
        CDisambiguator { m_IsAmbiguous: false, m_Children, m_Parents: BTreeMap::new() }
    }

    fn add(&mut self, infos: &[CFeatInfo], child: TInfo, parent: TInfo, quality: i8, overlap: i64) -> bool {
        // Store separate SBestInfo for each child/parent candidate.
        let parent_info = self.m_Parents.entry(parent).or_insert_with(|| {
            // new parent appeared; check if it already has children of this type
            let subtype = infos[child].get_subtype();
            SParentInfo { m_DoesNotNeedChildren: infos[parent].m_Children.iter().any(|&c| infos[c].get_subtype() == subtype), m_ChildrenCandidates: vec![] }
        });
        if quality == 0 && parent_info.m_DoesNotNeedChildren {
            return false;
        }
        let info = SBestInfo { m_Quality: quality, m_Overlap: overlap, m_Info: Some(parent) };
        if let Some(c) = self.m_Children.get_mut(&child) {
            if !c.parents.is_empty() {
                self.m_IsAmbiguous = true;
            }
            let key = |x: &SBestInfo| (-(x.m_Quality as i32), x.m_Overlap, x.m_Info);
            if let Err(pos) = c.parents.binary_search_by_key(&key(&info), key) {
                c.parents.insert(pos, info);
            }
        }
        parent_info.m_ChildrenCandidates.push(child);
        true
    }

    /// `SChildLess`
    fn x_less(infos: &[CFeatInfo], cr1: (TInfo, &SCandidates), cr2: (TInfo, &SCandidates)) -> Result<bool, CException> {
        if cr1.0 == cr2.0 {
            return Ok(false);
        }
        // Children with fewer parents go first.
        if cr1.1.parents.len() != cr2.1.parents.len() {
            return Ok(cr1.1.parents.len() < cr2.1.parents.len());
        }
        // Check for better parent quality/overlap.
        if let (Some(p1), Some(p2)) = (cr1.1.parents.first(), cr2.1.parents.first()) {
            if p1.m_Quality != p2.m_Quality {
                return Ok(p1.m_Quality > p2.m_Quality);
            }
            if p1.m_Overlap != p2.m_Overlap {
                return Ok(p1.m_Overlap < p2.m_Overlap);
            }
        }
        // Sort children by other values.
        let f1 = &infos[cr1.0].m_Feat;
        let f2 = &infos[cr2.0].m_Feat;
        // Sort by location/product
        let cmp = f1.get_location()?.compare(f2.get_location()?, 0)?;
        if cmp != 0 {
            return Ok(cmp < 0);
        }
        if f1.is_set_product()? != f2.is_set_product()? {
            // Features with product go first.
            return Ok(f1.is_set_product()?);
        }
        if f1.is_set_product()? {
            let cmp = f1.get_product()?.compare(f2.get_product()?, 0)?;
            if cmp != 0 {
                return Ok(cmp < 0);
            }
        }
        // Sort by feature id, if any
        let (id1, id2) = (&f1.get_original_feature()?.id, &f2.get_original_feature()?.id);
        if id1.is_some() != id2.is_some() {
            return Ok(id1.is_some()); // Features with id go first.
        }
        if let (Some(id1), Some(id2)) = (id1, id2) {
            if id1.which() != id2.which() {
                return Ok((id1.which() as i32) < id2.which() as i32);
            }
            let cmp = match (id1, id2) {
                (CFeat_id::e_General(x), CFeat_id::e_General(y)) => x.compare(y),
                (CFeat_id::e_Gibb(x), CFeat_id::e_Gibb(y)) => x.cmp(y) as i32,
                // without database or release goes last
                (CFeat_id::e_Giim(x), CFeat_id::e_Giim(y)) => {
                    let opt = |x: &Option<string>, y: &Option<string>| y.is_some().cmp(&x.is_some()).then_with(|| x.cmp(y));
                    x.id.cmp(&y.id).then_with(|| opt(&x.db, &y.db)).then_with(|| opt(&x.release, &y.release)) as i32
                }
                (CFeat_id::e_Local(x), CFeat_id::e_Local(y)) => match (x, y) {
                    (CObject_id::e_Id(x), CObject_id::e_Id(y)) => x.cmp(y) as i32,
                    (CObject_id::e_Id(_), _) => -1,
                    (CObject_id::e_Str(x), CObject_id::e_Str(y)) => x.cmp(y) as i32,
                    (CObject_id::e_Str(_), _) => 1,
                    _ => 0,
                },
                _ => 0,
            };
            if cmp != 0 {
                return Ok(cmp < 0);
            }
        }
        // Fallback - sort by ASN.1 string representation (can be slow)
        let asn = |f: &CMappedFeat| -> Result<Vec<u8>, CException> {
            let mut os = CObjectOStreamAsn::new(eFNP_Default);
            os.write(f.get_mapped_feature()?.as_ref())?;
            Ok(os.into_bytes())
        };
        Ok(asn(f1)? < asn(f2)?)
    }

    fn disambiguate(&mut self, infos: &[CFeatInfo], bests: &mut [SBestInfo]) -> Result<(), CException> {
        if !self.m_IsAmbiguous || self.m_Parents.is_empty() {
            return Ok(()); // No ambiguous features.
        }
        // Children must be sorted based on both key and value. As in a std::set, equal ones are left out.
        let mut ordered_children: Vec<TInfo> = vec![];
        for (&ci, cand) in &self.m_Children {
            if cand.parents.is_empty() {
                continue;
            }
            let (mut low, mut high) = (0, ordered_children.len());
            while low < high {
                let mid = (low + high) / 2;
                if Self::x_less(infos, (ordered_children[mid], &self.m_Children[&ordered_children[mid]]), (ci, cand))? {
                    low = mid + 1;
                } else {
                    high = mid;
                }
            }
            if low == ordered_children.len() || Self::x_less(infos, (ci, cand), (ordered_children[low], &self.m_Children[&ordered_children[low]]))? {
                ordered_children.insert(low, ci);
            }
        }
        for ci in ordered_children {
            let child = &self.m_Children[&ci];
            // Use the first (possibly the unique) parent.
            let Some(&best) = child.parents.first() else { continue };
            bests[child.index] = best;
            let Some(parent_info) = best.m_Info.and_then(|parent| self.m_Parents.get(&parent)) else { continue };
            // Remove the parent candidate from all other children.
            for pci in &parent_info.m_ChildrenCandidates {
                let Some(ccand) = self.m_Children.get_mut(pci) else { continue };
                if let Some(pos) = ccand.parents.iter().position(|bi| bi.m_Info == best.m_Info) {
                    ccand.parents.remove(pos);
                }
                if *pci != ci && bests[ccand.index].m_Info == best.m_Info {
                    bests[ccand.index].m_Info = None;
                }
            }
        }
        Ok(())
    }
}

/// What strand match is required
#[derive(Clone, Copy, PartialEq, Eq)]
enum EStrandMatchRule {
    eStrandMatch_all,
    eStrandMatch_at_least_one,
    eStrandMatch_any,
}
use EStrandMatchRule::*;

fn s_get_strand_match_rule(link: &STypeLink, info: &CFeatInfo) -> Result<EStrandMatchRule, CException> {
    if link.m_ParentType == S::eSubtype_gene {
        if link.m_StartType == S::eSubtype_variation {
            // try snp rev
            return Ok(eStrandMatch_any);
        }
        if info.m_Feat.get_original_feature()?.except_text.as_ref().is_some_and(|x| NStr::contains(x, b"trans-splicing")) {
            return Ok(eStrandMatch_at_least_one);
        }
    }
    Ok(eStrandMatch_all)
}

/// Features that may be parents, sorted by id and end; the original's `CFeatTreeParentTypeIndex`
#[derive(Default)]
struct CFeatTreeParentTypeIndex {
    m_IndexedParents: usize,
    m_Index: Vec<SFeatRangeInfo>,
}

/// Finds the parents of features by references, products and locations.
#[derive(Default)]
pub struct CFeatTree {
    m_InfoMap: BTreeMap<(u64, usize), TInfo>,
    m_InfoArray: Vec<CFeatInfo>,
    m_AssignedParents: usize,
    m_AssignedGenes: usize,
    m_Index: BTreeMap<(CSeqFeatData_ESubtype, bool), CFeatTreeParentTypeIndex>,
    m_CanonicalIds: BTreeMap<CSeq_id_Handle, CSeq_id_Handle>,
}

impl CFeatTree {
    fn add_feature(&mut self, feat: &CMappedFeat, scope: &CScope) -> Result<(), CException> {
        let index = self.m_InfoArray.len();
        if *self.m_InfoMap.entry(feat.key()).or_insert(index) == index {
            self.m_InfoArray.push(CFeatInfo {
                m_Feat: feat.clone(),
                m_Scope: scope.clone(),
                m_CanMatchByQual: s_matching_quals(feat.get_original_feature()?).iter().any(|x| x.is_some()),
                m_IsSetParent: false,
                m_IsSetGene: sx_gene_suppressed(feat.get_original_feature()?),
                m_MultiId: false,
                m_Parent: None,
                m_Gene: None,
                m_Children: vec![],
            });
        }
        Ok(())
    }

    /// `AddGenesForCds`: add all necessary features to get genes for the specified coding region.
    pub fn add_genes_for_cds(&mut self, scope: &CScope, cds_feat: &CMappedFeat) -> Result<(), CException> {
        self.add_feature(cds_feat, scope)?;
        // AddFeaturesFor
        let mut sel = SAnnotSelector::default();
        sel.set_resolve_method(eResolve_All).set_adaptive_depth(true).set_overlap_type(annot_selector::eOverlap_TotalRange);
        for link in STypeLink::new(cds_feat.get_feat_subtype()).iter() {
            for &subtype in link.get_multi_parent_types().unwrap_or(&[link.m_ParentType]) {
                sel.include_feat_subtype(subtype);
            }
            if link.m_ParentType == S::eSubtype_gene {
                break;
            }
        }
        for feat in CFeat_CI::from_loc(scope, cds_feat.get_location()?, &sel)? {
            self.add_feature(&feat, scope)?;
        }
        Ok(())
    }

    fn x_get_info(&self, feat: &CMappedFeat) -> Result<TInfo, CException> {
        match self.m_InfoMap.get(&feat.key()) {
            Some(&info) => Ok(info),
            None => {
                use crate::objmgr::objmgr_exception::CObjMgrException;
                NCBI_THROW!(CObjMgrException, eFindFailed, "CFeatTree: feature not found")
            }
        }
    }

    fn x_lookup_parent_by_ref(&self, info: TInfo, parent_type: CSeqFeatData_ESubtype) -> Result<(i32, Option<TInfo>), CException> {
        let mut ret = (0, None);
        let info = &self.m_InfoArray[info];
        let Some(xrefs) = &info.m_Feat.get_original_feature()?.xref else { return Ok(ret) };
        let tse = info.m_Feat.get_tse_info();
        let src_annot = Some(info.m_Feat.get_annot());
        let find_info = |x: &CAnnotObject_Info| self.m_InfoMap.get(&(tse.get_load_index(), x.m_Number)).copied();
        for xref in xrefs {
            let Some(CFeat_id::e_Local(id)) = &xref.id else { continue };
            for it in tse.x_get_features_by_id(CSeqFeatData_E_Choice::e_not_set, parent_type, id, eFeatId_id, src_annot)? {
                let Some(parent) = find_info(it) else { continue };
                let quality = sx_get_parent_type_quality(self.m_InfoArray[parent].get_subtype(), info.get_subtype());
                if quality > ret.0 {
                    ret = (quality, Some(parent));
                }
            }
        }
        if ret.0 > kByLocusParentQuality {
            return Ok(ret);
        }
        if (parent_type == S::eSubtype_gene || parent_type == S::eSubtype_any) && sx_is_parent_type(S::eSubtype_gene, info.get_subtype()) {
            // assign non-genes to genes by Gene-ref
            for xref in xrefs {
                if let Some(CSeqFeatData::e_Gene(gene)) = &xref.data {
                    // GetGenesByRef
                    let mut genes = vec![];
                    for (locus, tag) in [(&gene.locus_tag, true), (&gene.locus, false)] {
                        if let Some(locus) = locus {
                            genes.extend(tse.x_get_features_by_locus(locus, tag, src_annot)?);
                        }
                    }
                    return Ok((kByLocusParentQuality, genes.into_iter().find_map(find_info)));
                }
            }
        }
        Ok(ret)
    }

    fn x_assign_parent_by_ref(&mut self, info: TInfo) -> Result<bool, CException> {
        let (quality, parent) = self.x_lookup_parent_by_ref(info, S::eSubtype_any)?;
        let Some(parent) = parent else {
            if quality == kByLocusParentQuality {
                // explicit xref to a missing gene
                self.x_set_gene(info, None);
            }
            return Ok(false);
        };
        if quality <= kWorseTypeParentQuality {
            // found reference is of the same or worse type; eFeatId_by_type limits parents to regular tree order
            return Ok(false);
        }
        // check if gene is found over possible intermediate parents
        if self.m_InfoArray[parent].is_gene() && STypeLink::new(self.m_InfoArray[info].get_subtype()).m_ParentType != S::eSubtype_gene {
            // then assign gene only
            if !self.m_InfoArray[info].m_IsSetGene {
                self.x_set_gene(info, Some(parent));
            }
            return Ok(false);
        }
        self.x_set_parent(info, parent);
        Ok(true)
    }

    fn x_canonize_id(&mut self, id: CSeq_id_Handle, info: TInfo) -> CSeq_id_Handle {
        if let Some(new_id) = self.m_CanonicalIds.get(&id) {
            return new_id.clone();
        }
        let new_id = super::sequence::get_id_best_rank(&id, &self.m_InfoArray[info].m_Scope).unwrap_or_else(|| id.clone());
        self.m_CanonicalIds.insert(id, new_id.clone());
        new_id
    }

    /// The constructor of `SFeatRangeInfo`, `s_AddCircularRanges`, `s_AddRanges`
    fn x_add_range_info(&mut self, rr: &mut Vec<SFeatRangeInfo>, info: TInfo, best: usize, by_product: bool) -> Result<(), CException> {
        let feat = self.m_InfoArray[info].m_Feat.clone();
        let loc = if by_product { feat.get_product()? } else { feat.get_location()? };
        let Some(id) = loc.get_id() else {
            // s_AddRanges
            self.m_InfoArray[info].m_MultiId = true;
            let mut hrmap = CHandleRangeMap::default();
            hrmap.add_location(loc, eNoTransSplicing);
            for (id, hr) in hrmap.iter() {
                let m_Id = self.x_canonize_id(id.clone(), info);
                rr.push(SFeatRangeInfo { m_Id, m_Range: hr.get_overlapping_range(eStrandAny), m_Info: info, m_MinFrom: 0, m_Best: best });
            }
            return Ok(());
        };
        let m_Range = if by_product { feat.get_product_total_range()? } else { feat.get_range()? };
        let m_Id = self.x_canonize_id(CSeq_id_Handle::get_handle(id), info);
        let mut range_info = SFeatRangeInfo { m_Id, m_Range, m_Info: info, m_MinFrom: 0, m_Best: best };

        // s_AddCircularRanges
        let strand = loc.get_strand()?;
        if strand != eNa_strand_other {
            let mut start = loc.get_start(eExtreme_Biological)?;
            let mut stop = loc.get_stop(eExtreme_Biological)?;
            if is_reverse(strand) {
                std::mem::swap(&mut start, &mut stop);
            }
            // otherwise direction matches strand - non circular
            if start > stop && sx_get_circular_length(&self.m_InfoArray[info].m_Scope, &range_info.m_Id) != kInvalidSeqPos {
                // 0-stop, start-circular end
                let total_end_open = range_info.m_Range.get_to_open();
                range_info.m_Range.set_to(stop);
                rr.push(range_info.clone());
                range_info.m_Range.set_from(start);
                range_info.m_Range.set_to_open(total_end_open);
            }
        }
        rr.push(range_info);
        Ok(())
    }

    /// `CFeatTreeIndex::GetIndex`: a copy
    fn x_get_index(&mut self, r#type: CSeqFeatData_ESubtype, by_product: bool) -> Result<Vec<SFeatRangeInfo>, CException> {
        let mut index = self.m_Index.remove(&(r#type, by_product)).unwrap_or_default();
        if index.m_IndexedParents != self.m_InfoArray.len() {
            for ind in index.m_IndexedParents..self.m_InfoArray.len() {
                let feat_info = &self.m_InfoArray[ind];
                if feat_info.get_subtype() != r#type || (by_product && !feat_info.m_Feat.is_set_product()?) {
                    continue;
                }
                self.x_add_range_info(&mut index.m_Index, ind, 0, by_product)?;
            }
            // PLessByEnd: sort first by end coordinate, then by start coordinate
            index.m_Index.sort_by(|a, b| a.m_Id.cmp(&b.m_Id).then_with(|| (a.m_Range.get_to_open(), a.m_Range.get_from()).cmp(&(b.m_Range.get_to_open(), b.m_Range.get_from()))));
            index.m_IndexedParents = self.m_InfoArray.len();
        }
        let ret = index.m_Index.clone();
        self.m_Index.insert((r#type, by_product), index);
        Ok(ret)
    }

    fn x_collect_best_overlaps(&mut self, features: &[TInfo], link: &STypeLink, pp: &mut [SFeatRangeInfo]) -> Result<Vec<SBestInfo>, CException> {
        let mut check_genes = false;
        if link.m_ParentType != S::eSubtype_gene && link.can_have_gene_parent() {
            // tree uses common gene information; assign genes by overlap
            self.x_assign_genes()?;
            check_genes = true;
        }
        let mut cc = vec![];
        // collect children parameters
        let mut bests = vec![SBestInfo::NONE; features.len()];
        for (i, &feat_info) in features.iter().enumerate() {
            self.x_add_range_info(&mut cc, feat_info, i, false)?;
        }
        // PLessByStart: sort first by start coordinate, then by end coordinate
        cc.sort_by(|a, b| a.m_Id.cmp(&b.m_Id).then_with(|| a.m_Range.cmp(&b.m_Range)));

        let mut multi_id_tested = BTreeSet::new();
        // assign parents in single scan over both lists
        let infos = &self.m_InfoArray;
        let mut disambiguator = CDisambiguator::new(features);
        let mut pi = 0;
        let mut ci = 0;
        while ci < cc.len() {
            // skip all parents with Seq-ids smaller than first child
            while pi < pp.len() && pp[pi].m_Id < cc[ci].m_Id {
                pi += 1;
            }
            if pi == pp.len() {
                break; // no more parents
            }
            let cur_id = pp[pi].m_Id.clone();
            if cc[ci].m_Id < cur_id {
                // skip all children with Seq-ids smaller than first parent
                while ci < cc.len() && cc[ci].m_Id < cur_id {
                    ci += 1;
                }
                continue;
            }
            // find end of Seq-id parents
            let pe = pi + pp[pi..].iter().take_while(|p| p.m_Id == cur_id).count();
            let circular_length = sx_get_circular_length(&infos[pp[pi].m_Info].m_Scope, &cur_id);

            // update parents' m_MinFrom on the Seq-id
            let mut min_from = TSeqPos::MAX;
            for i in pp[pi..pe].iter_mut().rev() {
                min_from = min_from.min(i.m_Range.get_from());
                i.m_MinFrom = min_from;
            }

            // scan all Seq-id children
            while ci < cc.len() && pi != pe && cc[ci].m_Id == cur_id {
                let c = &cc[ci];
                ci += 1;
                // child parameters
                let info = &infos[c.m_Info];
                let c_loc = info.m_Feat.get_location()?;
                let mut c_loc2: Option<(CSeq_loc, ENa_strand)> = None;
                let overlap_type = sx_get_overlap_type(link);
                let strand_match_rule = s_get_strand_match_rule(link, info)?;
                // Some CDS:mRNA/VDJ_segment/C_region relationships may be ambiguous. For these types we need to collect all
                // candidates before selecting the best ones.
                let disambiguate = info.get_subtype() == S::eSubtype_cdregion && link.m_ParentType == S::eSubtype_mRNA;

                // skip non-overlapping parents
                while pi != pe && pp[pi].m_Range.get_to_open() < c.m_Range.get_from() {
                    pi += 1;
                }

                // scan parent candidates
                for pc in pp[pi..pe].iter().take_while(|pc| pc.m_MinFrom < c.m_Range.get_to_open()) {
                    let p_info = &infos[pc.m_Info];
                    if !pc.m_Range.intersecting_with(&c.m_Range) {
                        continue;
                    }
                    if check_genes && info.m_IsSetGene {
                        // check gene mismatch
                        let children_gene = if p_info.is_gene() { Some(pc.m_Info) } else { p_info.m_Gene };
                        if info.m_Gene != children_gene {
                            continue;
                        }
                    }
                    if info.m_MultiId && p_info.m_MultiId && !multi_id_tested.insert((c.m_Info, pc.m_Info)) {
                        // already tested this pair of child and parent
                        continue;
                    }
                    let p_loc = p_info.get_loc(link.m_ByProduct)?;
                    let scope = Some(&p_info.m_Scope);
                    // s_GetParentQuality
                    let quality = if info.m_CanMatchByQual && p_info.m_CanMatchByQual { sx_get_qual_match(info.m_Feat.get_original_feature()?, p_info.m_Feat.get_original_feature()?) } else { 0 };
                    let test = |c_loc: &CSeq_loc| test_for_overlap64(p_loc, c_loc, overlap_type, circular_length, scope, false).unwrap_or(-1);
                    let not_subrange = c.m_Range.get_from() < pc.m_Range.get_from() || c.m_Range.get_to_open() > pc.m_Range.get_to_open();
                    let overlap = if overlap_type == eOverlap_Subset && not_subrange {
                        // fast check with simple locations failed
                        -1
                    } else {
                        // full check
                        test(c_loc)
                    };
                    if overlap >= 0 {
                        if disambiguate && !disambiguator.add(infos, c.m_Info, pc.m_Info, quality, overlap) {
                            continue;
                        }
                        bests[c.m_Best].check_best(quality, overlap, Some(pc.m_Info));
                        continue;
                    }

                    if strand_match_rule == eStrandMatch_all {
                        // strands mismatch -> no overlap
                        continue;
                    }
                    if info.m_MultiId || p_info.m_MultiId {
                        // cannot compare strands on multi-id locations
                        continue;
                    }
                    let mut pstrand = get_strand(p_loc, scope)?;
                    if pstrand == eNa_strand_other {
                        // parent has mixed strands -> no overlap
                        continue;
                    }
                    if pstrand == eNa_strand_unknown {
                        pstrand = eNa_strand_plus;
                    }
                    if strand_match_rule == eStrandMatch_at_least_one && get_strand(c_loc, None)? != eNa_strand_other {
                        // child's strand is single and doesn't match
                        continue;
                    }
                    if c_loc2.as_ref().is_none_or(|x| x.1 != pstrand) {
                        // adjust strand to parent
                        let mut loc = c_loc.clone();
                        loc.set_strand(pstrand);
                        c_loc2 = Some((loc, pstrand));
                    }
                    let overlap = test(&deref(c_loc2.as_ref())?.0);
                    if overlap >= 0 {
                        if disambiguate {
                            disambiguator.add(infos, c.m_Info, pc.m_Info, quality, overlap);
                        }
                        bests[c.m_Best].check_best(quality - 1, overlap, Some(pc.m_Info));
                    }
                }
            }
            // skip remaining Seq-id children
            while ci < cc.len() && cc[ci].m_Id == cur_id {
                ci += 1;
            }
        }
        disambiguator.disambiguate(infos, &mut bests)?;
        Ok(bests)
    }

    fn x_assign_parents_by_overlap(&mut self, features: &mut Vec<TInfo>, link: &STypeLink) -> Result<(), CException> {
        if link.m_ParentType == S::eSubtype_gene {
            let mut unassigned = false;
            // assign already known genes as parents
            for &it in features.iter() {
                let info = &self.m_InfoArray[it];
                if info.m_IsSetParent {
                    continue;
                }
                if !info.m_IsSetGene {
                    unassigned = true;
                } else if let Some(gene) = info.m_Gene {
                    self.x_set_parent(it, gene);
                } else {
                    self.x_set_no_parent(it);
                }
            }
            if !unassigned {
                features.clear();
                return Ok(());
            }
        }
        let mut bests: Vec<SBestInfo> = vec![];
        for &r#type in link.get_multi_parent_types().unwrap_or(&[link.m_ParentType]) {
            let mut parents = self.x_get_index(r#type, link.m_ByProduct)?;
            if parents.is_empty() {
                continue;
            }
            let bests1 = self.x_collect_best_overlaps(features, link, &mut parents)?;
            if bests.is_empty() {
                bests = bests1;
            } else {
                for (b, b1) in bests.iter_mut().zip(&bests1) {
                    b.check_best(b1.m_Quality, b1.m_Overlap, b1.m_Info);
                }
            }
        }
        if bests.is_empty() {
            return Ok(());
        }
        // assign found parents
        let mut rest = vec![];
        for (&info, best) in features.iter().zip(&bests) {
            if self.m_InfoArray[info].m_IsSetParent {
                continue;
            }
            match best.m_Info {
                // s_AllowedParentByOverlap: the types whose first link is to regions
                Some(best) if self.m_InfoArray[best].get_subtype() != S::eSubtype_region || STypeLink::new(self.m_InfoArray[info].get_subtype()).m_ParentType != S::eSubtype_region => {
                    // assign best parent
                    self.x_set_parent(info, best);
                }
                // store for future processing
                _ => rest.push(info),
            }
        }
        *features = rest;
        Ok(())
    }

    fn x_assign_genes_by_overlap(&mut self, features: &[TInfo]) -> Result<(), CException> {
        let mut genes = self.x_get_index(S::eSubtype_gene, false)?;
        if genes.is_empty() {
            return Ok(());
        }
        let bests = self.x_collect_best_overlaps(features, &STypeLink::new(S::eSubtype_imp), &mut genes)?;
        // assign found genes
        for (&info, best) in features.iter().zip(&bests) {
            if !self.m_InfoArray[info].m_IsSetGene && best.m_Info.is_some() {
                // assign best gene
                self.x_set_gene(info, best.m_Info);
            }
        }
        Ok(())
    }

    fn x_set_gene_recursive(&mut self, info: TInfo, gene: TInfo) {
        self.x_set_gene(info, Some(gene));
        for child in self.m_InfoArray[info].m_Children.clone() {
            if !self.m_InfoArray[child].m_IsSetGene {
                self.x_set_gene_recursive(child, gene);
            }
        }
    }

    fn x_assign_genes(&mut self) -> Result<(), CException> {
        let end = self.m_InfoArray.len();
        if self.m_AssignedGenes >= end {
            return Ok(());
        }
        for ind in self.m_AssignedGenes..end {
            let info = &self.m_InfoArray[ind];
            if info.m_IsSetGene {
                continue;
            }
            if let Some(parent) = info.m_Parent {
                let p = &self.m_InfoArray[parent];
                let gene = if p.is_gene() { Some(parent) } else { p.m_Gene };
                if let Some(gene) = gene {
                    self.x_set_gene_recursive(ind, gene);
                }
            }
        }
        let mut has_genes = false;
        let mut new_feats = vec![];
        // collect genes and other features
        for ind in self.m_AssignedGenes..end {
            let info = &self.m_InfoArray[ind];
            let feat_type = info.get_subtype();
            if feat_type == S::eSubtype_gene {
                has_genes = true;
            } else if !info.m_IsSetGene && STypeLink::new(feat_type).can_have_gene_parent() {
                if let (_, Some(gene)) = self.x_lookup_parent_by_ref(ind, S::eSubtype_gene)? {
                    self.x_set_gene(ind, Some(gene));
                    continue;
                }
                new_feats.push(ind);
            }
        }
        if has_genes && !new_feats.is_empty() {
            self.x_assign_genes_by_overlap(&new_feats)?;
        }
        self.m_AssignedGenes = end;
        Ok(())
    }

    fn x_assign_parents(&mut self) -> Result<(), CException> {
        let end = self.m_InfoArray.len();
        if self.m_AssignedParents >= end {
            return Ok(());
        }
        // collect all features without assigned parent
        let mut feats_by_type: BTreeMap<CSeqFeatData_ESubtype, Vec<TInfo>> = BTreeMap::new();
        for ind in self.m_AssignedParents..end {
            if self.m_InfoArray[ind].m_IsSetParent || self.x_assign_parent_by_ref(ind)? {
                continue;
            }
            let feat_type = self.m_InfoArray[ind].get_subtype();
            if !STypeLink::new(feat_type).is_valid() {
                // no parent
                self.x_set_no_parent(ind);
            } else {
                feats_by_type.entry(feat_type).or_default().push(ind);
            }
        }
        if feats_by_type.is_empty() {
            return Ok(()); // no work to do
        }
        // assign parents for each parent type
        for (r#type, mut feats) in feats_by_type {
            for link in STypeLink::new(r#type).iter() {
                self.x_assign_parents_by_overlap(&mut feats, &link)?;
                if feats.is_empty() {
                    break;
                }
            }
            // all remaining features are without parent
            for it in feats {
                self.x_set_no_parent(it);
            }
        }
        self.m_AssignedParents = end;
        Ok(())
    }

    fn x_set_parent(&mut self, info: TInfo, parent: TInfo) {
        self.m_InfoArray[parent].m_Children.push(info);
        self.m_InfoArray[info].m_Parent = Some(parent);
        self.m_InfoArray[info].m_IsSetParent = true;
    }

    /// The children of the root are not kept, as nothing here asks for them.
    fn x_set_no_parent(&mut self, info: TInfo) {
        self.m_InfoArray[info].m_IsSetParent = true;
    }

    fn x_set_gene(&mut self, info: TInfo, gene: Option<TInfo>) {
        self.m_InfoArray[info].m_Gene = gene;
        self.m_InfoArray[info].m_IsSetGene = true;
    }

    /// `GetBestGene(feat, eBestGene_TreeOnly)`: the gene among the parents
    pub fn get_best_gene(&mut self, feat: &CMappedFeat) -> Result<Option<CMappedFeat>, CException> {
        let mut info = self.x_get_info(feat)?;
        loop {
            // x_GetParent
            if !self.m_InfoArray[info].m_IsSetParent {
                self.x_assign_parents()?;
            }
            let Some(parent) = self.m_InfoArray[info].m_Parent else { return Ok(None) };
            if self.m_InfoArray[parent].is_gene() {
                return Ok(Some(self.m_InfoArray[parent].m_Feat.clone()));
            }
            info = parent;
        }
    }
}
