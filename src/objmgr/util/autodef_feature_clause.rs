//! objmgr/util/autodef_feature_clause: the parts of an automatic definition line that come from features.
//!
//! All classes are one structure; see `autodef_feature_clause_base`. The methods here that start with `feature_` are those of
//! `CAutoDefFeatureClause` for its virtual methods.
use super::autodef_feature_clause_base::{CAutoDefFeatureClause_Base, EClass, ERnaMiscWord::*, TClauseRef};
use super::autodef_options::CAutoDefOptions;
use super::feature;
use super::seq_loc_util::{self, ECompare, seq_loc_add};
use super::sequence::get_gene_for_feature;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::{NStr, find, find_str, isspace};
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::{NPOS, string};
use crate::objects::seqfeat::*;
use crate::objects::seqloc::seq_loc::*;
use crate::objects::*;
use crate::objmgr::annot_selector::SAnnotSelector;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use crate::objmgr::feat_ci::CFeat_CI;
use crate::objmgr::seqdesc_ci::seqdesc_ci;
use std::cell::RefCell;
use std::rc::Rc;

/// Clauses of a feature. One that could not be made is NULL.
pub type TClauses<'a> = Vec<Option<TClauseRef<'a>>>;

type S = CSeqFeatData;

fn s_use_comment_before_semicolon(feat: &CSeq_feat, label: &RefCell<string>) {
    if let Some(comment) = &feat.comment {
        label.replace(s_before(comment, b';').to_vec());
    }
}

/// `str.substr(0, NStr::Find(str, c))`, or all of it
fn s_before(str: &[u8], c: u8) -> &[u8] {
    let pos = find(str, c, 0);
    if pos == NPOS { str } else { &str[..pos] }
}

static mobile_element_keywords: [&str; 11] =
    ["insertion sequence", "retrotransposon", "non-LTR retrotransposon", "transposon", "P-element", "transposable element", "integron", "superintegron", "SINE", "MITE", "LINE"];

/// An interval of the whole sequence
pub(super) fn s_whole_sequence(bh: &CBioseq_Handle) -> Result<CSeq_loc, CException> {
    let id = deref(find_best_choice(bh.get_bioseq_core().id.as_slice(), |id| id.best_rank_score()))?;
    let length = crate::serial::CUnassignedMember::get(&bh.get_inst().length, "CSeq_inst::GetLength()", "NCBI-Sequence::Seq-inst.length")?;
    Ok(CSeq_loc::e_Int(CSeq_interval { id: id.clone(), from: 0, to: length.wrapping_sub(1), ..Default::default() }))
}

impl<'a> CAutoDefFeatureClause_Base<'a> {
    /// `CAutoDefFeatureClause(bh, main_feat, mapped_loc, opts)`
    pub(super) fn new_feature(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let mut me = Self::new(opts);
        me.m_Class.set(EClass::Feature);
        me.m_pMainFeat = Some(main_feat);
        me.m_BH = Some(bh.clone());
        me.x_set_biomol()?;
        me.m_Pluralizable.set(false);
        me.m_TypewordChosen.set(me.x_get_feature_type_word(&me.m_Typeword));
        me.m_ShowTypewordFirst.set(Self::x_show_typeword_first(&me.m_Typeword.borrow()));

        let subtype = main_feat.data.get_subtype();

        me.m_ClauseLocation.replace(Some(Rc::new(mapped_loc.clone())));

        if subtype == S::eSubtype_operon || me.is_gene_cluster() {
            me.m_SuppressSubfeatures.set(true);
        }

        if main_feat.comment.as_ref().is_some_and(|x| find_str(x, b"alternatively spliced", 0) != NPOS)
            && (subtype == S::eSubtype_cdregion || subtype == S::eSubtype_exon || me.is_noncoding_product_feat())
        {
            me.m_IsAltSpliced.set(true);
        }
        Ok(me)
    }

    pub(super) fn main_feat(&self) -> &'a CSeq_feat {
        self.m_pMainFeat.expect("a clause of a feature")
    }

    pub(super) fn bh(&self) -> &CBioseq_Handle {
        self.m_BH.as_ref().expect("a clause of a sequence")
    }

    fn x_main_subtype(&self) -> CSeqFeatData_ESubtype {
        self.main_feat().data.get_subtype()
    }

    pub(super) fn feature_get_main_feature_subtype(&self) -> CSeqFeatData_ESubtype {
        if Self::is_ltr(self.main_feat()) { S::eSubtype_LTR } else { self.x_main_subtype() }
    }

    pub(super) fn feature_is_mobile_element(&self) -> bool {
        self.x_main_subtype() == S::eSubtype_mobile_element
    }

    pub(super) fn feature_is_insertion_sequence(&self) -> bool {
        self.x_main_subtype() == S::eSubtype_repeat_region && !NStr::is_blank(self.main_feat().get_named_qual(b"insertion_seq"))
    }

    /// `IsControlRegion(feat)`
    pub(super) fn is_control_region_feat(feat: &CSeq_feat) -> bool {
        feat.data.get_subtype() == S::eSubtype_misc_feature && feat.comment.as_ref().is_some_and(|x| x.starts_with(b"control region"))
    }

    pub(super) fn feature_is_endogenous_virus_source_feature(&self) -> bool {
        self.x_main_subtype() == S::eSubtype_biosrc && self.x_get_biosrc_virus_names().next().is_some()
    }

    fn x_get_biosrc_virus_names(&self) -> impl Iterator<Item = &'a string> + use<'a> {
        let biosrc = if let CSeqFeatData::e_Biosrc(biosrc) = &self.main_feat().data { Some(biosrc) } else { None };
        biosrc.into_iter().flat_map(|x| &x.subtype).flatten().filter(|x| x.subtype == CSubSource::eSubtype_endogenous_virus_name).map(|x| &x.name)
    }

    /// `IsGeneCluster(feat)`
    pub(super) fn is_gene_cluster_feat(feat: &CSeq_feat) -> bool {
        feat.data.get_subtype() == S::eSubtype_misc_feature
            && feat.comment.as_ref().is_some_and(|x| find_str(x, b"gene cluster", 0) != NPOS || find_str(x, b"gene locus", 0) != NPOS)
    }

    pub(super) fn feature_is_recognized_feature(&self) -> bool {
        matches!(
            self.x_main_subtype(),
            S::eSubtype_3UTR
                | S::eSubtype_5UTR
                | S::eSubtype_cdregion
                | S::eSubtype_gene
                | S::eSubtype_mRNA
                | S::eSubtype_operon
                | S::eSubtype_exon
                | S::eSubtype_intron
                | S::eSubtype_rRNA
                | S::eSubtype_tRNA
                | S::eSubtype_otherRNA
                | S::eSubtype_misc_RNA
                | S::eSubtype_ncRNA
                | S::eSubtype_preRNA
                | S::eSubtype_tmRNA
                | S::eSubtype_D_loop
                | S::eSubtype_regulatory
                | S::eSubtype_misc_recomb
        ) || Self::is_ltr(self.main_feat())
            || self.is_noncoding_product_feat()
            || self.is_mobile_element()
            || self.is_insertion_sequence()
            || self.is_control_region()
            || self.is_endogenous_virus_source_feature()
            || self.is_satellite_clause()
            || self.is_promoter()
            || self.is_gene_cluster()
            // GetClauseType() != eDefault
            || (self.get_main_feature_subtype() == S::eSubtype_repeat_region && !NStr::is_blank(self.main_feat().get_named_qual(b"endogenous_virus")))
    }

    fn x_set_biomol(&mut self) -> Result<(), CException> {
        self.m_Biomol = CMolInfo::eBiomol_genomic;
        for desc in seqdesc_ci(self.bh(), CSeqdesc_E_Choice::e_Molinfo, 0)? {
            if let CSeqdesc::e_Molinfo(CMolInfo { biomol: Some(biomol), .. }) = desc {
                self.m_Biomol = biomol;
            }
        }
        Ok(())
    }

    /// `IsPseudo(feat)`
    fn is_pseudo(f: &CSeq_feat) -> bool {
        f.pseudo.is_some() || f.qual.iter().flatten().any(|it| NStr::equal_nocase(&it.qual, b"pseudogene"))
    }

    /// `x_IsPseudo`, also of `CAutoDefGeneClause`
    fn x_is_pseudo(&self) -> bool {
        self.m_GeneIsPseudo.get()
            || Self::is_pseudo(self.main_feat())
            || (self.m_Class.get() == EClass::Gene && matches!(&self.main_feat().data, CSeqFeatData::e_Gene(gene) if gene.pseudo.is_some()))
    }

    fn x_typeword_from_sequence(&self) {
        let typeword: &[u8] = match self.m_Biomol {
            CMolInfo::eBiomol_genomic => b"genomic sequence",
            CMolInfo::eBiomol_mRNA => b"mRNA sequence",
            _ => b"sequence",
        };
        self.m_Typeword.replace(typeword.to_vec());
        self.m_TypewordChosen.set(true);
    }

    /// The value is always `m_Typeword`. It stays what it was if there is none.
    fn x_get_feature_type_word(&self, typeword: &RefCell<string>) -> bool {
        let set = |x: &[u8]| {
            typeword.replace(x.to_vec());
            true
        };
        let feat = self.main_feat();
        if Self::is_ltr(feat) {
            return set(b"LTR repeat region");
        }

        let subtype = self.x_main_subtype();
        match subtype {
            S::eSubtype_exon => return set(b"exon"),
            S::eSubtype_intron => return set(b"intron"),
            S::eSubtype_D_loop => return set(b"D-loop"),
            S::eSubtype_3UTR => return set(b"3' UTR"),
            S::eSubtype_5UTR => return set(b"5' UTR"),
            S::eSubtype_operon => return set(b"operon"),
            S::eSubtype_repeat_region => {
                //if has insertion_seq gbqual
                if self.is_insertion_sequence() {
                    return set(b"insertion sequence");
                }
                if !NStr::is_blank(feat.get_named_qual(b"endogenous_virus")) {
                    return set(b"endogenous virus");
                }
                if self.is_mobile_element() {
                    return set(b"transposon");
                }
                return set(b"repeat region");
            }
            S::eSubtype_misc_feature => {
                let start = b"control region";
                if feat.comment.as_ref().is_some_and(|x| x.len() >= start.len() && x[..start.len()].eq_ignore_ascii_case(start)) {
                    return set(start);
                }
            }
            S::eSubtype_misc_recomb => {
                self.x_typeword_from_sequence();
                return true;
            }
            S::eSubtype_biosrc => {
                if self.is_endogenous_virus_source_feature() {
                    return set(b"endogenous virus");
                }
            }
            S::eSubtype_regulatory => {
                if let Some(q) = feat.qual.iter().flatten().find(|q| q.qual == b"regulatory_class" && !NStr::is_blank(&q.val)) {
                    return set(&q.val);
                }
            }
            _ => {}
        }

        let biomol = self.m_Biomol;
        if biomol == CMolInfo::eBiomol_genomic || biomol == CMolInfo::eBiomol_cRNA {
            return set(if self.x_is_pseudo() { b"pseudogene" } else { b"gene" });
        } else if matches!(subtype, S::eSubtype_rRNA | S::eSubtype_snoRNA | S::eSubtype_snRNA | S::eSubtype_ncRNA) {
            return false;
        } else if subtype == S::eSubtype_precursor_RNA {
            return set(b"precursor RNA");
        } else if biomol == CMolInfo::eBiomol_mRNA {
            return set(if self.x_is_pseudo() { b"pseudogene mRNA" } else { b"mRNA" });
        } else if biomol == CMolInfo::eBiomol_pre_RNA {
            return set(if self.x_is_pseudo() { b"pseudogene precursor RNA" } else { b"precursor RNA" });
        } else if biomol == CMolInfo::eBiomol_other_genetic {
            return set(b"gene");
        }
        set(b"")
    }

    fn x_show_typeword_first(typeword: &[u8]) -> bool {
        static FIRST: [&[u8]; 11] = [
            b"exon",
            b"intron",
            b"transposon",
            b"insertion sequence",
            b"endogenous virus",
            b"retrotransposon",
            b"P-element",
            b"transposable element",
            b"integron",
            b"superintegron",
            b"MITE",
        ];
        FIRST.iter().any(|x| NStr::equal_nocase(typeword, x))
    }

    fn x_find_noncoding_feature_keyword_product(comment: &[u8], keyword: &[u8]) -> Option<string> {
        if NStr::is_blank(comment) || NStr::is_blank(keyword) {
            return None;
        }
        let mut start_pos = 0;

        loop {
            start_pos = find_str(comment, keyword, start_pos);
            if start_pos == NPOS {
                return None;
            }
            let possible = NStr::truncate_spaces(&comment[start_pos + keyword.len()..]);
            if !possible.starts_with(b"GenBank Accession Number") {
                // truncate at first semicolon
                let mut product_name = s_before(possible, b';');
                // remove sequence from end of product name if found
                product_name = product_name.strip_suffix(b" sequence").unwrap_or(product_name);
                // add "-like" if not present
                let mut product_name = product_name.to_vec();
                if !product_name.ends_with(b"-like") {
                    product_name.extend(b"-like");
                }
                return Some(product_name);
            }
            start_pos += keyword.len();
        }
    }

    pub(super) fn x_get_noncoding_product_feat_product(&self) -> Option<string> {
        if self.get_main_feature_subtype() != S::eSubtype_misc_feature {
            return None;
        }
        let comment = self.main_feat().comment.as_ref()?;
        let start_pos = find_str(comment, b"nonfunctional ", 0);
        if start_pos != NPOS {
            let sep_pos = find_str(comment, b" due to ", start_pos);
            if sep_pos != NPOS {
                return Some(comment[start_pos..sep_pos].to_vec());
            }
        }
        Self::x_find_noncoding_feature_keyword_product(comment, b"similar to ").or_else(|| Self::x_find_noncoding_feature_keyword_product(comment, b"contains "))
    }

    /// `CAutoDefGeneClause`
    fn new_gene(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::Gene);
        if let CSeqFeatData::e_Gene(gene) = &main_feat.data {
            let gene_name = Self::x_get_gene_name(gene, opts.get_suppress_locus_tags());
            if let Some(allele) = &gene.allele {
                let same_start = allele.len() >= gene_name.len() && allele[..gene_name.len()].eq_ignore_ascii_case(&gene_name);
                me.m_AlleleName.replace(if same_start {
                    allele.clone()
                } else if !allele.starts_with(b"-") {
                    STR!(gene_name, "-", allele)
                } else {
                    STR!(gene_name, allele)
                });
            }
            me.m_GeneName.replace(gene_name);
        }
        me.m_GeneIsPseudo.set(Self::is_pseudo(main_feat));
        me.m_HasGene.set(true);
        Ok(me)
    }

    /// `CAutoDefParsedtRNAClause::ParseString`
    pub(super) fn parse_string(comment: &[u8], gene_name: &mut string, product_name: &mut string) -> bool {
        product_name.clear();
        gene_name.clear();

        let mut comment = NStr::truncate_spaces(comment);
        comment = comment.strip_suffix(b" gene").or_else(|| comment.strip_suffix(b" genes")).unwrap_or(comment);

        let pos = find(comment, b'(', 0);
        if pos == NPOS {
            if comment.starts_with(b"tRNA-") {
                *product_name = comment.to_vec();
            } else {
                /* if not tRNA, gene name is required */
                return false;
            }
        } else {
            *product_name = comment[..pos].to_vec();
            comment = &comment[pos + 1..];
            let pos = find(comment, b')', 0);
            if pos == NPOS {
                return false;
            }
            *gene_name = NStr::truncate_spaces(&comment[..pos]).to_vec();
        }
        *product_name = NStr::truncate_spaces(product_name).to_vec();

        if product_name.starts_with(b"tRNA-") {
            /* tRNA name must start with "tRNA-" and be followed by one uppercase letter and two lowercase letters. */
            if product_name.len() < 8 || !product_name[5].is_ascii_uppercase() || !product_name[6].is_ascii_lowercase() || !product_name[7].is_ascii_lowercase() {
                return false;
            }

            /* if present, gene name must start with letters "trn", and end with one uppercase letter. */
            if !NStr::is_blank(gene_name) && (gene_name.len() < 4 || !gene_name.starts_with(b"trn") || !gene_name[3].is_ascii_uppercase()) {
                return false;
            }
        }
        !NStr::is_blank(product_name)
    }

    pub(super) fn s_trna_clause_from_note(
        bh: &CBioseq_Handle,
        cf: &'a CSeq_feat,
        mapped_loc: &CSeq_loc,
        comment: &[u8],
        is_first: bool,
        is_last: bool,
        opts: &'a CAutoDefOptions,
    ) -> Result<Option<TClauseRef<'a>>, CException> {
        let (mut gene_name, mut product_name) = (string::new(), string::new());
        if !Self::parse_string(comment, &mut gene_name, &mut product_name) {
            return Ok(None);
        }

        // CAutoDefParsedtRNAClause
        let me = Self::new_parsed(bh, cf, mapped_loc, is_first, is_last, opts)?;
        me.m_Class.set(EClass::ParsedtRNA);
        me.set_typeword(b"gene");
        if !NStr::is_blank(&gene_name) {
            me.m_HasGene.set(true);
        }
        me.m_GeneName.replace(gene_name);
        me.m_ProductName.replace(product_name);
        me.m_ProductNameChosen.set(true);
        Ok(Some(Rc::new(me)))
    }

    fn x_get_gene_name(gref: &CGene_ref, suppress_locus_tag: bool) -> string {
        if gref.is_suppressed() {
            return string::new();
        }
        let not_blank = |x: &Option<string>| x.clone().filter(|x| !NStr::is_blank(x));
        not_blank(&gref.locus).or_else(|| if suppress_locus_tag { None } else { not_blank(&gref.locus_tag) }).or_else(|| not_blank(&gref.desc)).unwrap_or_default()
    }

    /// Frequently the product associated with a feature is listed as part of the description of the feature in the definition line. This
    /// function determines the name of the product associated with this specific feature. Some features will be listed with the product
    /// of a feature that is associated with the feature being described - this function does not look at other features to determine a
    /// product name.
    /// If the feature is a misc_feat with particular keywords in the comment, the product will be determined based on the contents of
    /// the comment.
    /// If the feature is a CDS and is marked as pseudo, the product will be determined based on the contents of the comment.
    /// If the feature is a gene and has different strings in the description than in the locus or locus tag, the description will be used
    /// as the product for the gene.
    /// If none of the above conditions apply, the sequence indexing context label will be used to obtain the product name for the feature.
    ///
    /// The value is always `m_ProductName`, and may stay what it was even if this returns true.
    fn x_get_product_name(&self, product_name: &RefCell<string>) -> Result<bool, CException> {
        match self.m_Class.get() {
            EClass::Gene => return Ok(self.gene_get_product_name(product_name)),
            EClass::NcRNA => return Ok(self.ncrna_get_product_name(product_name)),
            _ => {}
        }
        let feat = self.main_feat();
        let subtype = self.x_main_subtype();

        if subtype == S::eSubtype_misc_feature
            && let Some(x) = self.x_get_noncoding_product_feat_product()
        {
            product_name.replace(x);
            return Ok(true);
        } else if subtype == S::eSubtype_cdregion
            && feat.pseudo.is_some()
            && let Some(comment) = &feat.comment
        {
            if !NStr::is_blank(comment) {
                product_name.replace(s_before(comment, b';').to_vec());
                return Ok(true);
            }
            return Ok(false);
        } else if subtype == S::eSubtype_tmRNA {
            product_name.replace(b"tmRNA".to_vec());
            return Ok(true);
        } else if let CSeqFeatData::e_Rna(rna) = &feat.data {
            product_name.replace(rna.get_rna_product_name());
            let blank = NStr::is_blank(&product_name.borrow());
            if blank && let Some(comment) = &feat.comment {
                product_name.replace(comment.clone());
            }
            return Ok(true);
        } else if subtype == S::eSubtype_regulatory {
            return Ok(true);
        } else if subtype == S::eSubtype_misc_recomb {
            if let Some(q) = feat.qual.iter().flatten().find(|q| q.qual == b"recombination_class" && !NStr::is_blank(&q.val)) {
                product_name.replace(q.val.clone());
                return Ok(true);
            }
            s_use_comment_before_semicolon(feat, product_name);
            return Ok(true);
        } else if subtype == S::eSubtype_exon || subtype == S::eSubtype_intron {
            return Ok(self.x_get_exon_description(product_name));
        }

        let mut label = string::new();

        if subtype == S::eSubtype_cdregion
            && let Some(product_loc) = &feat.product
            && !self.m_Opts.is_feature_suppressed(S::eSubtype_mat_peptide_aa)
            && let Some(prot_h) = self.bh().get_scope().get_bioseq_handle_for_loc(product_loc)?
        {
            let find = |subtype| CFeat_CI::from_bioseq(&prot_h, &SAnnotSelector::from_feat_subtype(subtype));
            if let Some(prot_f) = find(S::eSubtype_prot)?.first() {
                feature::get_label(prot_f.get_original_feature(), &mut label, None)?;
                // RW-1216 suppress mat-peptide region phrase if sig-peptide also present
                if feat.partial == Some(true) && find(S::eSubtype_sig_peptide_aa)?.is_empty() {
                    let mat_pi = find(S::eSubtype_mat_peptide_aa)?;
                    if let [mat_pi] = &mat_pi[..]
                        && let CSeqFeatData::e_Prot(prot) = mat_pi.get_data()
                        && let Some(m_name) = prot.name.as_ref().and_then(|x| x.first())
                        && !m_name.is_empty()
                    {
                        if label.is_empty() {
                            label = m_name.clone();
                        } else {
                            label.extend(STR!(", ", m_name, " region,"));
                        }
                    }
                }
            }
        }

        if NStr::is_blank(&label) {
            feature::get_label(feat, &mut label, None)?;
        }
        if (subtype == S::eSubtype_cdregion && label == b"CDS") || (subtype == S::eSubtype_mRNA && label == b"mRNA") {
            label.clear();
        }

        // remove unwanted "mRNA-" tacked onto label for mRNA features
        if (subtype == S::eSubtype_mRNA && label.starts_with(b"mRNA-")) || (subtype == S::eSubtype_rRNA && label.starts_with(b"rRNA-")) {
            label.drain(..5);
        }

        let found = !NStr::is_blank(&label);
        product_name.replace(if found { label } else { string::new() });
        Ok(found)
    }

    /// If the feature is a gene and has different strings in the description than in the locus or locus tag, the description will be used
    /// as the product for the gene.
    fn gene_get_product_name(&self, product_name: &RefCell<string>) -> bool {
        if let CSeqFeatData::e_Gene(CGene_ref { desc: Some(desc), .. }) = &self.main_feat().data
            && *desc != *self.m_GeneName.borrow()
        {
            product_name.replace(desc.clone());
            return true;
        }
        false
    }

    fn ncrna_get_product_name(&self, product_name: &RefCell<string>) -> bool {
        let feat = self.main_feat();
        let mut ncrna_product = string::new();
        let mut ncrna_class = string::new();
        if let CSeqFeatData::e_Rna(rna) = &feat.data {
            match &rna.ext {
                Some(CRNA_ref_C_Ext::e_Name(name)) if !NStr::equal_nocase(name, b"ncRNA") => ncrna_product = name.clone(),
                Some(CRNA_ref_C_Ext::e_Gen(gen_)) => {
                    ncrna_product = gen_.product.clone().unwrap_or_default();
                    ncrna_class = gen_.class.clone().unwrap_or_default();
                }
                _ => {}
            }
        }
        if NStr::is_blank(&ncrna_product) {
            ncrna_product = feat.get_named_qual(b"product").to_vec();
        }
        if NStr::is_blank(&ncrna_class) {
            ncrna_class = feat.get_named_qual(b"ncRNA_class").to_vec();
        }
        if NStr::equal_nocase(&ncrna_class, b"other") {
            ncrna_class.clear();
        }
        let ncrna_class = NStr::replace(&ncrna_class, b"_", b" ");

        let ncrna_comment = feat.comment.as_ref().map_or(b"" as &[u8], |x| if NStr::is_blank(x) { x } else { s_before(x, b';') });

        product_name.replace(if !NStr::is_blank(&ncrna_product) {
            if !NStr::is_blank(&ncrna_class) { STR!(ncrna_product, " ", ncrna_class) } else { ncrna_product }
        } else if !NStr::is_blank(&ncrna_class) {
            ncrna_class
        } else if self.m_UseComment.get() && !NStr::is_blank(ncrna_comment) {
            ncrna_comment.to_vec()
        } else {
            b"non-coding RNA".to_vec()
        });
        true
    }

    fn x_get_exon_description(&self, description: &RefCell<string>) -> bool {
        let number = self.main_feat().qual.iter().flatten().find(|it| NStr::equal_nocase(&it.qual, b"number"));
        description.replace(number.map(|it| it.val.clone()).unwrap_or_default());
        number.is_some()
    }

    /// The value is always `m_Description`
    fn x_get_description(&self, description: &RefCell<string>) -> Result<bool, CException> {
        let feat = self.main_feat();
        let subtype = self.x_main_subtype();
        let is_typeword = |x: &[u8]| self.m_Typeword.borrow()[..] == *x;
        // A name other than "unnamed"
        let set_name = |x: &[u8]| {
            let ok = x != b"unnamed" && !NStr::is_blank(x);
            description.replace(if ok { x.to_vec() } else { string::new() });
            ok
        };

        description.replace(string::new());
        if subtype == S::eSubtype_exon || subtype == S::eSubtype_intron {
            return Ok(self.x_get_exon_description(description));
        } else if is_typeword(b"insertion sequence") {
            return Ok(set_name(feat.get_named_qual(b"insertion_seq")));
        } else if subtype == S::eSubtype_repeat_region {
            if is_typeword(b"endogenous virus") {
                return Ok(set_name(feat.get_named_qual(b"endogenous_virus")));
            }
            let mut text = feat.get_named_qual(b"rpt_family");
            if NStr::is_blank(text)
                && let Some(comment) = &feat.comment
            {
                text = comment;
                if Self::is_ltr(feat) {
                    text = text.strip_suffix(b" LTR").unwrap_or(text);
                }
            }
            description.replace(text.to_vec());
            return Ok(true);
        } else if subtype == S::eSubtype_biosrc && is_typeword(b"endogenous virus") {
            return Ok(self.x_get_biosrc_virus_names().any(|name| set_name(name)));
        } else if is_typeword(b"control region") || is_typeword(b"D-loop") || subtype == S::eSubtype_3UTR || subtype == S::eSubtype_5UTR {
            return Ok(false);
        } else if Self::is_ltr(feat) {
            if let Some(comment) = &feat.comment {
                description.replace(comment.strip_prefix(b"LTR ").or_else(|| comment.strip_suffix(b" LTR")).unwrap_or(comment).to_vec());
            }
        } else if subtype == S::eSubtype_operon {
            description.replace(feat.get_named_qual(b"operon").to_vec());
            return Ok(true);
        } else {
            if !self.m_ProductNameChosen.get() {
                self.m_ProductNameChosen.set(self.x_get_product_name(&self.m_ProductName)?);
            }

            let gene_name = self.m_GeneName.borrow();
            let product_name = self.m_ProductName.borrow();
            match (!NStr::is_blank(&gene_name), !NStr::is_blank(&product_name)) {
                (true, true) => description.replace(STR!(&product_name[..], " (", &gene_name[..], ")")),
                (true, false) => description.replace(gene_name.clone()),
                (false, true) => description.replace(product_name.clone()),
                (false, false) => string::new(),
            };
        }
        Ok(!NStr::is_blank(&description.borrow()))
    }

    pub(super) fn is_satellite(feat: &CSeq_feat) -> bool {
        feat.data.get_subtype() == S::eSubtype_repeat_region && !NStr::is_blank(feat.get_named_qual(b"satellite"))
    }

    /// `IsPromoter(feat)`
    pub(super) fn is_promoter_feat(feat: &CSeq_feat) -> bool {
        let subtype = feat.data.get_subtype();
        subtype == S::eSubtype_promoter || (subtype == S::eSubtype_regulatory && feat.get_named_qual(b"regulatory_class") == b"promoter")
    }

    fn is_ltr(feat: &CSeq_feat) -> bool {
        match feat.data.get_subtype() {
            S::eSubtype_LTR => true,
            S::eSubtype_repeat_region => {
                feat.qual.iter().flatten().any(|it| NStr::equal_nocase(&it.qual, b"rpt_type") && find_str(&it.val.to_ascii_lowercase(), b"long_terminal_repeat", 0) != NPOS)
            }
            _ => false,
        }
    }

    /// This function calculates the "interval" for a clause in the definition line. The interval could be an empty string, it could
    /// indicate whether the location of the feature is partial or complete and whether or not the feature is a CDS, the interval could be
    /// a description of the subfeatures of the clause, or the interval could be a combination of the last two items if the feature is a
    /// CDS.
    ///
    /// The value is always `m_Interval`, and nothing reads that before this returns.
    fn x_get_generic_interval(&self, suppress_allele: bool) -> Result<bool, CException> {
        let mut interval = string::new();
        let ret = self.x_make_generic_interval(&mut interval, suppress_allele)?;
        self.m_Interval.replace(interval);
        Ok(ret)
    }

    fn x_make_generic_interval(&self, interval: &mut string, suppress_allele: bool) -> Result<bool, CException> {
        if self.m_IsUnknown.get() {
            return Ok(false);
        }

        let subtype = self.get_main_feature_subtype();
        if subtype == S::eSubtype_exon && self.m_IsAltSpliced.get() {
            interval.extend(b"alternatively spliced");
            return Ok(true);
        }

        if self.is_satellite_clause()
            || self.is_promoter()
            || matches!(
                subtype,
                S::eSubtype_regulatory | S::eSubtype_exon | S::eSubtype_intron | S::eSubtype_5UTR | S::eSubtype_3UTR | S::eSubtype_misc_recomb
            )
            || (subtype == S::eSubtype_repeat_region && *self.m_Typeword.borrow() != b"endogenous virus")
            || Self::is_ltr(self.main_feat())
        {
            return Ok(false);
        }

        let mut utr3: Option<TClauseRef<'a>> = None;

        if subtype == S::eSubtype_operon {
            // suppress subclauses except promoters
            /* operons suppress all subfeatures except promoters (see GB-5635) */
            if (0..self.size()).any(|k| self.clause(k).is_promoter()) {
                interval.extend(b", promoter region, ");
            }
        } else if !self.m_SuppressSubfeatures.get() {
            // label subclauses
            // check to see if 3'UTR is present, and whether there are any other features
            let mut k = 0;
            while k < self.size() {
                let clause = self.clause_opt(k);
                if let Some(it) = &clause {
                    it.label(suppress_allele)?;
                    if !(it.get_main_feature_subtype() == S::eSubtype_3UTR && subtype == S::eSubtype_cdregion) {
                        k += 1;
                        continue;
                    }
                    utr3 = clause;
                }
                self.m_ClauseList.borrow_mut().remove(k);
            }

            // label any subclauses
            if self.size() > 0 {
                let is_cds = subtype == S::eSubtype_cdregion && !self.m_ClauseInfoOnly.get();

                // create subclause list for interval
                interval.extend(self.list_clauses(false, is_cds, suppress_allele)?);

                if !is_cds {
                    return Ok(true);
                }
                interval.extend(if utr3.is_some() {
                    b", " as &[u8]
                } else if self.size() == 1 {
                    b" and " as &[u8]
                } else {
                    b", and " as &[u8]
                });
            }
        }

        interval.extend(if self.is_partial()? { b"partial " as &[u8] } else { b"complete " });

        if subtype == S::eSubtype_cdregion && !self.x_is_pseudo() {
            interval.extend(b"cds");
            if self.m_IsAltSpliced.get() {
                interval.extend(b", alternatively spliced");
            }
        } else {
            interval.extend(b"sequence");
            if self.m_IsAltSpliced.get() && self.x_get_noncoding_product_feat_product().is_some() {
                interval.extend(b", alternatively spliced");
            }
        }

        if utr3.is_some() {
            /* tack UTR3 on at end of clause */
            interval.extend(if self.size() == 0 { b" and 3' UTR" as &[u8] } else { b", and 3' UTR" });
            self.m_ClauseList.borrow_mut().push(utr3);
        }

        Ok(true)
    }

    /// `Label` of all classes that are a `CAutoDefFeatureClause`
    pub(super) fn feature_label(&self, suppress_allele: bool) -> Result<(), CException> {
        match self.m_Class.get() {
            EClass::MobileElement | EClass::Satellite | EClass::GeneCluster => {
                self.x_get_generic_interval(suppress_allele)?;
                self.m_DescriptionChosen.set(true);
            }
            EClass::Promoter | EClass::IntergenicSpacer | EClass::ParsedIntergenicSpacer | EClass::MiscComment => self.m_DescriptionChosen.set(true),
            EClass::ParsedRegion | EClass::FakePromoter | EClass::PromoterAnd5UTR => {}
            _ => {
                if !self.m_TypewordChosen.get() {
                    self.m_TypewordChosen.set(self.x_get_feature_type_word(&self.m_Typeword));
                    self.m_ShowTypewordFirst.set(Self::x_show_typeword_first(&self.m_Typeword.borrow()));
                    self.m_Pluralizable.set(true);
                }
                if !self.m_ProductNameChosen.get() {
                    self.m_ProductNameChosen.set(self.x_get_product_name(&self.m_ProductName)?);
                }
                if !self.m_DescriptionChosen.get() {
                    self.m_DescriptionChosen.set(self.x_get_description(&self.m_Description)?);
                }

                self.x_get_generic_interval(suppress_allele)?;
            }
        }
        Ok(())
    }

    pub(super) fn feature_compare_location(&self, loc: &CSeq_loc) -> Result<ECompare, CException> {
        seq_loc_util::compare(loc, &self.x_location(), Some(self.bh().get_scope()))
    }

    pub(super) fn feature_same_strand(&self, loc: &CSeq_loc) -> Result<bool, CException> {
        let loc_strand = loc.get_strand()?;
        let this_strand = self.x_location().get_strand()?;
        Ok((loc_strand == eNa_strand_minus) == (this_strand == eNa_strand_minus))
    }

    pub(super) fn feature_is_partial(&self) -> Result<bool, CException> {
        let location = self.x_location();
        Ok(location.is_partial_start(eExtreme_Biological)? || location.is_partial_stop(eExtreme_Biological)?)
    }

    pub(super) fn feature_add_to_location(&self, loc: Option<Rc<CSeq_loc>>, also_set_partials: bool) -> Result<(), CException> {
        let location = self.x_location();
        let loc = deref(loc)?;
        let mut partial5 = location.is_partial_start(eExtreme_Biological)?;
        let mut partial3 = location.is_partial_stop(eExtreme_Biological)?;

        if also_set_partials {
            partial5 |= loc.is_partial_start(eExtreme_Biological)?;
            partial3 |= loc.is_partial_stop(eExtreme_Biological)?;
        }
        let mut location = seq_loc_add(&location, &loc, fSort | fMerge_Overlapping, Some(self.bh().get_scope()))?;

        location.set_partial_start(partial5, eExtreme_Biological)?;
        location.set_partial_stop(partial3, eExtreme_Biological)?;
        self.m_ClauseLocation.replace(Some(Rc::new(location)));
        Ok(())
    }

    /// Match for identical strings or for match at the beginning followed by mat-peptide region
    fn does_mrna_product_name_match(&self, mrna_product: &[u8]) -> bool {
        if !self.m_ProductNameChosen.get() {
            return false;
        }
        let product_name = self.m_ProductName.borrow();
        product_name[..] == *mrna_product || (product_name.starts_with(mrna_product) && product_name[mrna_product.len()] == b',' && product_name.ends_with(b" region,"))
    }

    /// This function searches this list for clauses to which this mRNA should apply. This is not taken care of by the GroupAllClauses
    /// function because when an mRNA is added to a CDS, the product for the clause is replaced and the location for the clause is
    /// expanded, rather than simply adding the mRNA as an additional feature in the list, and because an mRNA can apply to more than one
    /// clause, while other features should really only belong to one clause.
    pub(super) fn feature_add_mrna(&self, mRNAClause: &TClauseRef<'a>) -> Result<bool, CException> {
        let mut used_mRNA = false;

        let location = self.x_location();
        if !mRNAClause.same_strand(&location)? {
            return Ok(false);
        }

        let subtype = self.x_main_subtype();
        let loc_compare = mRNAClause.compare_location(&location)?;
        // when expanding "location" to include mRNA, leave partials for CDS as they were
        let adjust_partials = subtype != S::eSubtype_cdregion;

        if subtype == S::eSubtype_cdregion && self.does_mrna_product_name_match(&mRNAClause.get_product_name()) && matches!(loc_compare, ECompare::eContained | ECompare::eSame) {
            self.m_HasmRNA.set(true);
            self.feature_add_to_location(mRNAClause.get_location(), adjust_partials)?;
            used_mRNA = true;
        } else if (subtype == S::eSubtype_cdregion || subtype == S::eSubtype_gene)
            && !self.m_ProductNameChosen.get()
            && matches!(loc_compare, ECompare::eContained | ECompare::eContains | ECompare::eSame)
        {
            self.m_HasmRNA.set(true);
            self.feature_add_to_location(mRNAClause.get_location(), adjust_partials)?;
            used_mRNA = true;
            self.m_ProductName.replace(mRNAClause.get_product_name().clone());
            self.m_ProductNameChosen.set(true);
        }

        if used_mRNA && mRNAClause.is_alt_spliced() {
            self.m_IsAltSpliced.set(true);
        }

        Ok(used_mRNA)
    }

    /// This function searches this list for clauses to which this gene should apply. This is not taken care of by the GroupAllClauses
    /// function because genes are added to clauses as a GeneRefPtr instead of as an additional feature in the list, and because a gene can
    /// apply to more than one clause, while other features should really only belong to one clause.
    pub(super) fn feature_add_gene(&self, gene_clause: &TClauseRef<'a>, suppress_allele: bool) -> Result<bool, CException> {
        let mut used_gene = false;

        if gene_clause.get_main_feature_subtype() != S::eSubtype_gene {
            return Ok(false);
        }

        // only add gene to certain other types of clauses
        if !matches!(
            self.get_main_feature_subtype(),
            S::eSubtype_cdregion
                | S::eSubtype_mRNA
                | S::eSubtype_rRNA
                | S::eSubtype_tRNA
                | S::eSubtype_misc_RNA
                | S::eSubtype_otherRNA
                | S::eSubtype_ncRNA
                | S::eSubtype_precursor_RNA
                | S::eSubtype_preRNA
                | S::eSubtype_tmRNA
                | S::eSubtype_intron
                | S::eSubtype_exon
        ) && self.x_get_noncoding_product_feat_product().is_none()
        {
            return Ok(false);
        }

        if !self.m_HasGene.get() {
            // find overlapping gene for this feature
            let suppress_locus_tag = gene_clause.m_Class.get() == EClass::Gene && gene_clause.m_Opts.get_suppress_locus_tags();
            if let Some(CSeq_feat { data: CSeqFeatData::e_Gene(gene), .. }) = get_gene_for_feature(self.main_feat(), self.bh().get_scope())?
                && Self::x_get_gene_name(&gene, suppress_locus_tag) == *gene_clause.get_gene_name()
            {
                used_gene = true;
                self.m_HasGene.set(true);
                self.m_GeneName.replace(gene_clause.get_gene_name().clone());
                self.m_AlleleName.replace(gene_clause.get_allele_name().clone());
                self.m_GeneIsPseudo.set(gene_clause.m_GeneIsPseudo.get());
                self.m_TypewordChosen.set(self.x_get_feature_type_word(&self.m_Typeword));
            }
        }

        if used_gene && !self.m_ProductNameChosen.get() {
            self.label(suppress_allele)?;
            if !self.m_ProductNameChosen.get() {
                self.m_ProductNameChosen.set(true);
                self.m_ProductName.replace(gene_clause.get_product_name().clone());
            }
        }
        if used_gene {
            self.m_DescriptionChosen.set(false);
            self.label(suppress_allele)?;
        }

        Ok(used_gene)
    }

    pub(super) fn feature_ok_to_group_under_by_type(&self, parent_clause: &TClauseRef<'a>) -> bool {
        let subtype = self.x_main_subtype();
        let parent_subtype = parent_clause.get_main_feature_subtype();

        if parent_subtype == S::eSubtype_mobile_element {
            return true;
        }

        if subtype == S::eSubtype_exon || subtype == S::eSubtype_intron {
            matches!(parent_subtype, S::eSubtype_cdregion | S::eSubtype_D_loop | S::eSubtype_mRNA | S::eSubtype_gene | S::eSubtype_operon)
                || parent_clause.is_noncoding_product_feat()
                || parent_clause.is_endogenous_virus_source_feature()
                || parent_clause.is_gene_cluster()
        } else if self.is_promoter() || subtype == S::eSubtype_regulatory {
            matches!(parent_subtype, S::eSubtype_cdregion | S::eSubtype_mRNA | S::eSubtype_gene | S::eSubtype_operon)
                || parent_clause.is_endogenous_virus_source_feature()
                || parent_clause.is_gene_cluster()
        } else if subtype == S::eSubtype_cdregion {
            parent_subtype == S::eSubtype_mRNA
                || parent_clause.is_insertion_sequence()
                || parent_clause.is_mobile_element()
                || parent_clause.is_endogenous_virus_source_feature()
                || parent_subtype == S::eSubtype_operon
                || parent_clause.is_gene_cluster()
        } else if self.is_insertion_sequence()
            || subtype == S::eSubtype_gene
            || self.is_mobile_element()
            || self.is_noncoding_product_feat()
            || subtype == S::eSubtype_operon
            || self.is_gene_cluster()
        {
            parent_clause.is_mobile_element()
                || parent_clause.is_insertion_sequence()
                || parent_clause.is_endogenous_virus_source_feature()
                || parent_subtype == S::eSubtype_operon
                || parent_clause.is_gene_cluster()
        } else if subtype == S::eSubtype_3UTR || subtype == S::eSubtype_5UTR || Self::is_ltr(self.main_feat()) {
            matches!(parent_subtype, S::eSubtype_cdregion | S::eSubtype_mRNA | S::eSubtype_gene | S::eSubtype_operon)
                || parent_clause.is_endogenous_virus_source_feature()
                || parent_clause.is_gene_cluster()
        } else {
            false
        }
    }

    /// Transposons, insertion sequences, and endogenous virii take subfeatures regardless of whether the subfeature is on the same
    /// strand. Gene Clusters can optionally take subfeatures on either strand (gene_cluster_opp_strand is flag). Promoters will match up
    /// to features that are adjacent. Introns will match up to coding regions if the intron location is the space between two coding
    /// region intervals. Any feature on an mRNA sequence groups locationally. All other feature matches must be that the feature to go
    /// into the clause must fit inside the location of the other clause.
    pub(super) fn feature_ok_to_group_under_by_location(&self, parent_clause: &TClauseRef<'a>, gene_cluster_opp_strand: bool) -> Result<bool, CException> {
        // genes must match to be parents
        if self.m_HasGene.get() && parent_clause.get_main_feature_subtype() == S::eSubtype_gene && *self.m_GeneName.borrow() != *parent_clause.get_gene_name() {
            return Ok(false);
        }

        if self.m_Biomol == CMolInfo::eBiomol_mRNA {
            return Ok(true);
        }

        let location = self.x_location();
        let scope = Some(self.bh().get_scope());
        let loc_compare = parent_clause.compare_location(&location)?;

        if loc_compare == ECompare::eContained || loc_compare == ECompare::eSame {
            return Ok(parent_clause.same_strand(&location)?
                || parent_clause.is_mobile_element()
                || parent_clause.is_insertion_sequence()
                || parent_clause.is_endogenous_virus_source_feature()
                || (parent_clause.is_gene_cluster() && gene_cluster_opp_strand));
        } else if self.is_promoter() && parent_clause.same_strand(&location)? {
            let promoter_stop = seq_loc_util::get_stop(&location, scope, eExtreme_Biological)?;
            let parent_start = seq_loc_util::get_start(&*deref(parent_clause.get_location())?, scope, eExtreme_Biological)?;
            return Ok(if location.get_strand()? == eNa_strand_minus {
                promoter_stop == parent_start.wrapping_add(1)
            } else {
                promoter_stop.wrapping_add(1) == parent_start
            });
        } else if self.x_main_subtype() == S::eSubtype_intron
            && parent_clause.get_main_feature_subtype() == S::eSubtype_cdregion
            && parent_clause.same_strand(&location)?
        {
            let parent_location = deref(parent_clause.get_location())?;
            let ranges = CSeq_loc_CI::new(&parent_location, eEmpty_Skip, eOrder_Positional)?.m_Ranges;
            if let Some((first, rest)) = ranges.split_first() {
                let intron_start = seq_loc_util::get_start(&location, scope, eExtreme_Biological)? as i32;
                let intron_stop = seq_loc_util::get_stop(&location, scope, eExtreme_Biological)? as i32;
                let mut prev_start = first.m_Range.get_from() as i32;
                let mut prev_stop = first.m_Range.get_to() as i32;
                for it in rest {
                    let cds_start = it.m_Range.get_from() as i32;
                    let cds_stop = it.m_Range.get_to() as i32;
                    if (intron_start == prev_stop.wrapping_add(1) && intron_stop == cds_start.wrapping_sub(1))
                        || (intron_start == cds_stop.wrapping_add(1) && intron_stop == prev_start.wrapping_sub(1))
                    {
                        return Ok(true);
                    }
                    prev_start = cds_start;
                    prev_stop = cds_stop;
                }
                // intron could also group with coding region if coding region is adjacent
                return Ok((intron_start > prev_stop && intron_start.wrapping_sub(1) == prev_stop) || (prev_start > intron_stop && prev_start.wrapping_sub(1) == intron_stop));
            }
        }

        Ok(false)
    }

    pub(super) fn feature_find_best_parent_clause(self: &Rc<Self>, subclause: &TClauseRef<'a>, gene_cluster_opp_strand: bool) -> Result<Option<TClauseRef<'a>>, CException> {
        {
            let (sub_name, name) = (subclause.get_gene_name(), self.get_gene_name());
            if !NStr::is_blank(&sub_name) && !NStr::is_blank(&name) && *sub_name != *name {
                return Ok(None);
            }
        }

        let best_parent = self.base_find_best_parent_clause(subclause, gene_cluster_opp_strand)?;

        if subclause.ok_to_group_under_by_location(self, gene_cluster_opp_strand)? && subclause.ok_to_group_under_by_type(self) {
            let better = match &best_parent {
                None => true,
                Some(best_parent) => best_parent.compare_location(&self.x_location())? == ECompare::eContained,
            };
            if better {
                return Ok(Some(self.clone()));
            }
        }
        Ok(best_parent)
    }

    /// The part of `ReverseCDSClauseLists` that is not in the base class
    pub(super) fn feature_reverse_cds_clause_list(&self) -> Result<(), CException> {
        if self.x_location().get_strand()? == eNa_strand_minus && self.get_main_feature_subtype() == S::eSubtype_cdregion {
            self.m_ClauseList.borrow_mut().reverse();
        }
        Ok(())
    }

    pub(super) fn feature_should_remove_exons(&self) -> Result<bool, CException> {
        Ok(match self.get_main_feature_subtype() {
            S::eSubtype_mRNA => false,
            // keep only if exons have numbers
            S::eSubtype_cdregion => !(self.is_partial()? && (0..self.size()).any(|k| self.clause(k).is_exon_with_number())),
            _ => true,
        })
    }

    pub(super) fn feature_is_exon_with_number(&self) -> bool {
        self.x_main_subtype() == S::eSubtype_exon && self.main_feat().qual.iter().flatten().any(|it| it.qual == b"number" && !NStr::is_blank(&it.val))
    }

    /// `CAutoDefNcRNAClause`
    fn new_ncrna(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::NcRNA);
        me.m_UseComment.set(opts.get_use_nc_rna_comment());
        Ok(me)
    }

    /// `CAutoDefMobileElementClause`
    fn new_mobile_element(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::MobileElement);
        let mut mobile_element_name = main_feat.get_named_qual(b"mobile_element_type");
        mobile_element_name = mobile_element_name.strip_prefix(b"other:").unwrap_or(mobile_element_name);
        let mut found_keyword = false;
        let mut typeword = me.m_Typeword.borrow().clone();
        let mut description: &[u8] = b"";

        me.m_Pluralizable.set(true);

        if NStr::is_blank(mobile_element_name) {
            me.m_ShowTypewordFirst.set(false);
            typeword = b"mobile element".to_vec();
        } else {
            for keyword in mobile_element_keywords.map(|x| x.as_bytes()) {
                if found_keyword {
                    break;
                }
                let pos = find_str(mobile_element_name, keyword, 0);
                if let Some(rest) = mobile_element_name.strip_prefix(keyword) {
                    // keyword at the beginning
                    typeword = keyword.to_vec();
                    me.m_ShowTypewordFirst.set(!rest.is_empty());
                    description = NStr::truncate_spaces(rest);
                    if rest.starts_with(b"-") {
                        // if keyword is hyphenated portion of name, no pluralization
                        me.m_Pluralizable.set(false);
                    }
                    found_keyword = true;
                } else if let Some(rest) = mobile_element_name.strip_suffix(keyword) {
                    // keyword at the end
                    typeword = keyword.to_vec();
                    me.m_ShowTypewordFirst.set(false);
                    description = NStr::truncate_spaces(rest);
                    found_keyword = true;
                } else if pos != NPOS && isspace(mobile_element_name[pos]) {
                    // keyword in the middle. This looks at the first letter of the keyword, and so is never true.
                    typeword.clear();
                    me.m_ShowTypewordFirst.set(false);
                    description = &mobile_element_name[pos..];
                    me.m_Pluralizable.set(false);
                }
            }
            if !found_keyword {
                // keyword not in description
                typeword = b"mobile element".to_vec();
                description = mobile_element_name;
            }
        }
        if NStr::equal_nocase(&typeword, b"integron") {
            me.m_ShowTypewordFirst.set(false);
        }

        me.set_typeword(&typeword);
        me.m_ProductName.replace(string::new());
        me.m_ProductNameChosen.set(true);
        description = NStr::truncate_spaces(description);
        if let Some(rest) = description.strip_prefix(b":") {
            description = NStr::truncate_spaces(rest);
        }
        if description == b"unnamed" {
            description = b"";
        }
        me.set_description(description);
        Ok(me)
    }

    /// `CAutoDefSatelliteClause`
    fn new_satellite(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::Satellite);
        let mut comment = s_before(main_feat.get_named_qual(b"satellite"), b';').to_vec();

        match ["minisatellite", "microsatellite", "satellite"].iter().find(|x| comment.starts_with(x.as_bytes())) {
            Some(x) => {
                if comment.get(x.len()) == Some(&b':') {
                    comment[x.len()] = b' ';
                }
            }
            // use default label satellite
            None => comment = STR!("satellite ", comment),
        }

        me.set_description(&comment);
        me.set_typeword(b"sequence");
        Ok(me)
    }

    /// `CAutoDefPromoterClause`
    fn new_promoter(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::Promoter);
        me.set_description(b"");
        me.set_typeword(b"promoter region");
        me.m_Interval.replace(string::new());
        Ok(me)
    }

    /// `CAutoDefIntergenicSpacerClause::InitWithString`: this class produces the default definition line label for a misc_feature that has
    /// the word "intergenic spacer" in the comment. If the comment starts with the word "contains", "contains" is ignored. If "intergenic
    /// spacer" appears first in the comment (or first after the word "contains", the text after the words "intergenic spacer" but before
    /// the first semicolon (if any) appear after the words "intergenic spacer" in the definition line. If there are words after "contains"
    /// or at the beginning of the comment before the words "intergenic spacer", this text will appear in the definition line before the
    /// words "intergenic spacer".
    fn init_with_string(&self, mut comment: &[u8], suppress_allele: bool) -> Result<(), CException> {
        let spacer = b"intergenic spacer";
        self.set_typeword(spacer);
        self.m_ShowTypewordFirst.set(false);
        self.m_Pluralizable.set(false);

        if let Some(rest) = comment.strip_prefix(b"may contain ") {
            self.set_description(rest);
            self.set_typeword(b"");
            self.m_Interval.replace(b"region".to_vec());
            return Ok(());
        }
        comment = comment.strip_prefix(b"contains ").unwrap_or(comment);

        if let Some(rest) = comment.strip_prefix(spacer) {
            let rest = NStr::truncate_spaces(rest);
            if rest.is_empty() || rest.starts_with(b"and ") {
                self.set_description(b"");
                self.m_ShowTypewordFirst.set(false);
            } else {
                self.set_description(rest);
                self.m_ShowTypewordFirst.set(true);
            }
        } else {
            let pos = find_str(comment, spacer, 0);
            if pos != NPOS {
                self.set_description(NStr::truncate_spaces(&comment[..pos]));
                self.m_ShowTypewordFirst.set(false);
            }
        }
        self.x_get_generic_interval(suppress_allele)?;
        Ok(())
    }

    /// `CAutoDefParsedIntergenicSpacerClause`. The only objects of its base class are those of this one.
    fn new_parsed_intergenic_spacer(
        bh: &CBioseq_Handle,
        main_feat: &'a CSeq_feat,
        mapped_loc: &CSeq_loc,
        description: &[u8],
        is_first: bool,
        is_last: bool,
        opts: &'a CAutoDefOptions,
    ) -> Result<Self, CException> {
        // CAutoDefIntergenicSpacerClause
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::IntergenicSpacer);
        /* truncate at first semicolon */
        me.init_with_string(main_feat.comment.as_ref().map_or(b"", |x| s_before(x, b';')), true)?;

        me.m_Class.set(EClass::ParsedIntergenicSpacer);
        if !NStr::is_blank(description) {
            let pos = find_str(description, b"intergenic spacer", 0);
            me.set_description(if pos != NPOS { NStr::truncate_spaces(&description[..pos]) } else { description });
        }
        me.set_typeword(b"intergenic spacer");

        me.x_adjust_partials(is_first, is_last)?;
        me.x_get_generic_interval(true)?;
        if description.ends_with(b" region") {
            // MakeRegion()
            me.set_typeword(b"intergenic spacer region");
        }
        Ok(me)
    }

    /// adjust partialness of location
    fn x_adjust_partials(&self, is_first: bool, is_last: bool) -> Result<(), CException> {
        let mut location = (*self.x_location()).clone();
        let partial5 = location.is_partial_start(eExtreme_Biological)? && is_first;
        let partial3 = location.is_partial_stop(eExtreme_Biological)? && is_last;
        location.set_partial_start(partial5, eExtreme_Biological)?;
        location.set_partial_stop(partial3, eExtreme_Biological)?;
        self.m_ClauseLocation.replace(Some(Rc::new(location)));
        Ok(())
    }

    /// `CAutoDefParsedClause`
    pub(super) fn new_parsed(
        bh: &CBioseq_Handle,
        main_feat: &'a CSeq_feat,
        mapped_loc: &CSeq_loc,
        is_first: bool,
        is_last: bool,
        opts: &'a CAutoDefOptions,
    ) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::Parsed);
        me.x_adjust_partials(is_first, is_last)?;
        Ok(me)
    }

    pub(super) fn set_typeword(&self, typeword: &[u8]) {
        self.m_Typeword.replace(typeword.to_vec());
        self.m_TypewordChosen.set(true);
    }

    fn set_description(&self, description: &[u8]) {
        self.m_Description.replace(description.to_vec());
        self.m_DescriptionChosen.set(true);
    }

    pub(super) fn set_misc_rna_word(&self, phrase: &[u8]) -> Result<(), CException> {
        let word_type = Self::x_get_rna_misc_word_type(phrase);
        match word_type {
            eMiscRnaWordType_InternalSpacer | eMiscRnaWordType_ExternalSpacer | eMiscRnaWordType_RNAIntergenicSpacer | eMiscRnaWordType_IntergenicSpacer => {
                let item_name = Self::x_get_rna_misc_word(word_type).as_bytes();
                let description = if let Some(rest) = phrase.strip_prefix(item_name) {
                    self.m_ShowTypewordFirst.set(true);
                    rest
                } else {
                    self.m_ShowTypewordFirst.set(false);
                    &phrase[..find_str(phrase, item_name, 0)]
                };
                if phrase.ends_with(b" region") && (!self.m_ShowTypewordFirst.get() || description != b" region") {
                    self.set_typeword(&STR!(item_name, " region"));
                } else {
                    self.set_typeword(item_name);
                }
                self.m_Description.replace(description.to_vec());
            }
            eMiscRnaWordType_RNA => {
                self.m_Description.replace(phrase.strip_suffix(b" gene").unwrap_or(phrase).to_vec());
                self.set_typeword(b"gene");
                self.m_ShowTypewordFirst.set(false);
            }
            eMiscRnaWordType_tRNA => {
                let (mut gene_name, mut product_name) = (string::new(), string::new());
                if Self::parse_string(phrase, &mut gene_name, &mut product_name) {
                    self.m_TypewordChosen.set(true);
                    if !NStr::is_blank(&gene_name) {
                        self.m_HasGene.set(true);
                    }
                    self.m_GeneName.replace(gene_name);
                    self.m_ProductName.replace(product_name);
                    self.m_ProductNameChosen.set(true);
                    self.x_get_description(&self.m_Description)?;
                } else {
                    self.m_Description.replace(phrase.to_vec());
                }
                self.set_typeword(b"gene");
                self.m_ShowTypewordFirst.set(false);
            }
            eMiscRnaWordType_Unrecognized => {}
        }
        let description = NStr::truncate_spaces(&self.m_Description.borrow()).to_vec();
        self.set_description(&description);
        Ok(())
    }

    /// `CAutoDefGeneClusterClause`
    fn new_gene_cluster(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::GeneCluster);
        me.m_Pluralizable.set(false);
        me.m_ShowTypewordFirst.set(false);
        let mut comment = main_feat.comment.as_ref().map_or(b"" as &[u8], |x| x);

        let mut pos = find_str(comment, b"gene cluster", 0);
        if pos == NPOS {
            pos = find_str(comment, b"gene locus", 0);
            me.set_typeword(b"gene locus");
        } else {
            me.set_typeword(b"gene cluster");
        }

        if pos != NPOS {
            comment = &comment[..pos];
        }
        me.set_description(NStr::truncate_spaces(comment));
        me.m_SuppressSubfeatures.set(true);
        Ok(me)
    }

    /// `CAutoDefMiscCommentClause`
    fn new_misc_comment(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::MiscComment);
        let comment = main_feat.comment.as_ref().map(|x| s_before(x, b';'));
        if let Some(rest) = comment.and_then(|x| x.strip_suffix(b" sequence")) {
            me.set_description(rest);
            me.set_typeword(b"sequence");
        } else {
            if let Some(comment) = comment {
                me.set_description(comment);
            }
            me.x_typeword_from_sequence();
        }
        me.m_Interval.replace(string::new());
        Ok(me)
    }

    /// `CAutoDefParsedRegionClause`
    fn new_parsed_region(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, product: &[u8], opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::ParsedRegion);
        let elements = Self::get_misc_rna_elements(product);
        let mut description = if elements.is_empty() { product.to_vec() } else { string::new() };
        for it in &elements {
            if !NStr::is_blank(&description) {
                description.extend(b", ");
                if Some(it) == elements.last() {
                    description.extend(b"and ");
                }
            }
            description.extend(it);
            if find_str(it, b"RNA", 0) != NPOS && !it.ends_with(b"gene") && !it.ends_with(b"genes") {
                description.extend(b" gene");
            }
        }
        me.set_description(&description);
        me.set_typeword(b"");
        me.m_Interval.replace(b"region".to_vec());
        Ok(me)
    }

    /// `CAutoDefFakePromoterClause`
    pub(super) fn new_fake_promoter(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::FakePromoter);
        me.set_description(b"");
        me.set_typeword(b"promoter region");
        me.m_ShowTypewordFirst.set(false);
        me.m_Interval.replace(string::new());

        me.m_ClauseLocation.replace(Some(Rc::new(s_whole_sequence(bh)?)));
        Ok(me)
    }

    /// `CAutoDefPromoterAnd5UTRClause`
    fn new_promoter_and_5utr(bh: &CBioseq_Handle, main_feat: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<Self, CException> {
        let me = Self::new_feature(bh, main_feat, mapped_loc, opts)?;
        me.m_Class.set(EClass::PromoterAnd5UTR);
        me.set_description(b"promoter region and 5' UTR");
        me.set_typeword(b"");
        me.m_ShowTypewordFirst.set(false);
        me.m_Interval.replace(b"genomic sequence".to_vec());

        me.m_ClauseLocation.replace(Some(Rc::new(s_whole_sequence(bh)?)));
        Ok(me)
    }

    fn is_promoter_and_5utr(feat: &CSeq_feat) -> bool {
        feat.data.get_subtype() == S::eSubtype_misc_feature && feat.comment.as_ref().is_some_and(|x| x == b"contains promoter and 5' UTR")
    }

    // Some misc_RNA clauses have a comment that actually lists multiple features. These functions create a clause for each element in the
    // comment.

    fn add_misc_rna_features(bh: &CBioseq_Handle, cf: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<TClauses<'a>, CException> {
        let mut rval = TClauses::new();
        let mut comment: &[u8] = b"";

        if let CSeqFeatData::e_Rna(rna) = &cf.data {
            comment = cf.get_named_qual(b"product");
            if NStr::is_blank(comment) {
                match &rna.ext {
                    Some(CRNA_ref_C_Ext::e_Name(name)) => comment = name,
                    Some(CRNA_ref_C_Ext::e_Gen(CRNA_gen { product: Some(product), .. })) => comment = product,
                    _ => {}
                }
            }
        }

        if (comment == b"misc_RNA" || NStr::is_blank(comment))
            && let Some(x) = &cf.comment
        {
            comment = x;
        }
        if NStr::is_blank(comment) || find_str(comment, b"spacer", 0) == NPOS {
            return Ok(rval);
        }

        let mut is_region = false;

        comment = comment.strip_prefix(b"contains ").unwrap_or(comment);
        if let Some(rest) = comment.strip_prefix(b"may contain ") {
            comment = rest;
            is_region = true;
        }

        comment = s_before(comment, b';');

        if is_region {
            rval.push(Some(Rc::new(Self::new_parsed_region(bh, cf, mapped_loc, comment, opts)?)));
            return Ok(rval);
        }
        let elements = Self::get_misc_rna_elements(comment);
        if !elements.is_empty() {
            for s in &elements {
                let new_clause = Self::new_parsed(bh, cf, mapped_loc, Some(s) == elements.first(), Some(s) == elements.last(), opts)?;
                new_clause.set_misc_rna_word(s)?;
                rval.push(Some(Rc::new(new_clause)));
            }
            return Ok(rval);
        }
        let elements = Self::get_trna_intergenic_spacer_clause_phrases(comment);
        for s in &elements {
            let (is_first, is_last) = (Some(s) == elements.first(), Some(s) == elements.last());
            rval.push(if find_str(s, b"intergenic spacer", 0) != NPOS {
                Some(Rc::new(Self::new_parsed_intergenic_spacer(bh, cf, mapped_loc, s, is_first, is_last, opts)?))
            } else {
                Self::s_trna_clause_from_note(bh, cf, mapped_loc, s, is_first, is_last, opts)?
            });
        }
        if elements.is_empty() {
            rval.push(Some(Rc::new(Self::new_parsed_intergenic_spacer(bh, cf, mapped_loc, comment, true, true, opts)?)));
        }
        Ok(rval)
    }

    fn add_trna_and_other(bh: &CBioseq_Handle, cf: &'a CSeq_feat, mapped_loc: &CSeq_loc, opts: &'a CAutoDefOptions) -> Result<TClauses<'a>, CException> {
        let mut rval = TClauses::new();
        if cf.data.get_subtype() != S::eSubtype_misc_feature {
            return Ok(rval);
        }
        let Some(comment) = &cf.comment else { return Ok(rval) };

        let phrases = Self::get_feature_clause_phrases(comment);
        if phrases.len() < 2 {
            return Ok(rval);
        }

        for (i, it) in phrases.iter().enumerate() {
            rval.push(Self::clause_from_phrase(it, bh, cf, mapped_loc, i == 0, i == phrases.len() - 1, opts)?);
        }
        Ok(rval)
    }
}

pub fn feature_clause_factory<'a>(
    bh: &CBioseq_Handle,
    cf: &'a CSeq_feat,
    mapped_loc: &CSeq_loc,
    opts: &'a CAutoDefOptions,
    is_single_misc_feat: bool,
) -> Result<TClauses<'a>, CException> {
    type C<'a> = CAutoDefFeatureClause_Base<'a>;
    let subtype = cf.data.get_subtype();

    if opts.is_feature_suppressed(subtype) {
        return Ok(vec![]);
    }

    let clause = if subtype == S::eSubtype_gene {
        C::new_gene(bh, cf, mapped_loc, opts)?
    } else if subtype == S::eSubtype_ncRNA {
        C::new_ncrna(bh, cf, mapped_loc, opts)?
    } else if subtype == S::eSubtype_mobile_element {
        C::new_mobile_element(bh, cf, mapped_loc, opts)?
    } else if C::is_satellite(cf) {
        C::new_satellite(bh, cf, mapped_loc, opts)?
    } else if matches!(subtype, S::eSubtype_otherRNA | S::eSubtype_misc_RNA | S::eSubtype_rRNA) {
        // The original has another case for eSubtype_otherRNA below, which it never gets to
        let misc_rna = C::add_misc_rna_features(bh, cf, mapped_loc, opts)?;
        if !misc_rna.is_empty() {
            return Ok(misc_rna);
        }
        C::new_feature(bh, cf, mapped_loc, opts)?
    } else if C::is_promoter_feat(cf) {
        C::new_promoter(bh, cf, mapped_loc, opts)?
    } else if C::is_gene_cluster_feat(cf) {
        C::new_gene_cluster(bh, cf, mapped_loc, opts)?
    } else if C::is_control_region_feat(cf) {
        C::new_feature(bh, cf, mapped_loc, opts)?
    } else if subtype == S::eSubtype_misc_feature && is_single_misc_feat && C::is_promoter_and_5utr(cf) {
        C::new_promoter_and_5utr(bh, cf, mapped_loc, opts)?
    } else if subtype == S::eSubtype_misc_feature {
        let mut misc_rna = C::add_misc_rna_features(bh, cf, mapped_loc, opts)?;
        if misc_rna.is_empty() {
            // try to make trna clauses
            misc_rna = C::add_trna_and_other(bh, cf, mapped_loc, opts)?;
        }
        if !misc_rna.is_empty() {
            return Ok(misc_rna);
        }
        // some misc-features may require more parsing
        let new_clause = C::new_feature(bh, cf, mapped_loc, opts)?;
        let rule = opts.get_misc_feat_rule();
        if !is_single_misc_feat
            && (rule == CAutoDefOptions::eDelete || (rule == CAutoDefOptions::eNoncodingProductFeat && !new_clause.is_noncoding_product_feat()))
        {
            // do not create a clause at all
            return Ok(vec![]);
        } else if rule == CAutoDefOptions::eCommentFeat {
            if cf.comment.as_ref().is_none_or(|x| NStr::is_blank(x)) {
                return Ok(vec![]);
            }
            C::new_misc_comment(bh, cf, mapped_loc, opts)?
        } else {
            new_clause
        }
    } else {
        C::new_feature(bh, cf, mapped_loc, opts)?
    };
    Ok(vec![Some(Rc::new(clause))])
}
