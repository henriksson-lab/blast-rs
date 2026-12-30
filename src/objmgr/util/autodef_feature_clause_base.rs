//! objmgr/util/autodef_feature_clause_base: the parts of an automatic definition line, and how they are grouped.
//!
//! The original has a class for every kind of clause, and changes the lists of clauses while it goes through them. Here one
//! structure has the members of all classes, and `m_Class` tells which it is. The virtual methods choose by it. While an object is
//! made it is the class whose constructor is running, as in C++. The methods of `CAutoDefFeatureClause` and the classes made from it
//! are in `autodef_feature_clause`.
//!
//! Left out, as nothing calls it: `ShowSubclauses`.
use super::autodef_options::CAutoDefOptions;
use super::seq_loc_util::{ECompare, seq_loc_add};
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::{NStr, find_str, isspace};
use crate::corelib::{NPOS, string};
use crate::objects::seqfeat::*;
use crate::objects::seqloc::seq_loc::*;
use crate::objects::*;
use crate::objmgr::bioseq_handle::CBioseq_Handle;
use std::cell::{Cell, Ref, RefCell};
use std::rc::Rc;

pub type TClauseRef<'a> = Rc<CAutoDefFeatureClause_Base<'a>>;
pub type TClauseList<'a> = Vec<Option<TClauseRef<'a>>>;

/// The class of a clause: the name without `CAutoDef` and `Clause`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EClass {
    Base,
    UnknownGeneList,
    ExonList,
    Feature,
    Gene,
    NcRNA,
    MobileElement,
    Satellite,
    Promoter,
    IntergenicSpacer,
    ParsedIntergenicSpacer,
    Parsed,
    ParsedtRNA,
    GeneCluster,
    MiscComment,
    ParsedRegion,
    FakePromoter,
    PromoterAnd5UTR,
}
use EClass::*;

/// Some misc_RNA clauses have a comment that actually lists multiple features.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum ERnaMiscWord {
    eMiscRnaWordType_InternalSpacer,
    eMiscRnaWordType_ExternalSpacer,
    eMiscRnaWordType_RNAIntergenicSpacer,
    eMiscRnaWordType_RNA,
    eMiscRnaWordType_IntergenicSpacer,
    eMiscRnaWordType_tRNA,
    eMiscRnaWordType_Unrecognized,
}
use ERnaMiscWord::*;

static kRNAMiscWords: [(ERnaMiscWord, &str); 6] = [
    (eMiscRnaWordType_InternalSpacer, "internal transcribed spacer"),
    (eMiscRnaWordType_ExternalSpacer, "external transcribed spacer"),
    (eMiscRnaWordType_RNAIntergenicSpacer, "ribosomal RNA intergenic spacer"),
    (eMiscRnaWordType_RNA, "ribosomal RNA"),
    (eMiscRnaWordType_IntergenicSpacer, "intergenic spacer"),
    (eMiscRnaWordType_tRNA, "tRNA-"),
];

/// for tRNA/intergenic spacer elements
#[derive(Clone, Copy, PartialEq, Eq)]
enum ETRNAIntergenicSpacerType {
    eTRNAIntergenicSpacerType_Gene,
    eTRNAIntergenicSpacerType_Spacer,
    eTRNAIntergenicSpacerType_Unrecognized,
}
use ETRNAIntergenicSpacerType::*;

pub struct CAutoDefFeatureClause_Base<'a> {
    pub(super) m_Class: Cell<EClass>,
    pub(super) m_Opts: &'a CAutoDefOptions,
    pub(super) m_ClauseList: RefCell<TClauseList<'a>>,

    pub(super) m_GeneName: RefCell<string>,
    pub(super) m_AlleleName: RefCell<string>,
    pub(super) m_GeneIsPseudo: Cell<bool>,
    pub(super) m_Interval: RefCell<string>,
    pub(super) m_IsAltSpliced: Cell<bool>,
    pub(super) m_HasmRNA: Cell<bool>,
    pub(super) m_HasGene: Cell<bool>,
    m_MakePlural: Cell<bool>,
    /// Nothing sets it
    pub(super) m_IsUnknown: Cell<bool>,
    /// Nothing sets it
    pub(super) m_ClauseInfoOnly: Cell<bool>,
    /// Nothing uses it
    pub(super) m_Pluralizable: Cell<bool>,
    pub(super) m_ShowTypewordFirst: Cell<bool>,
    pub(super) m_Typeword: RefCell<string>,
    pub(super) m_TypewordChosen: Cell<bool>,
    pub(super) m_Description: RefCell<string>,
    pub(super) m_DescriptionChosen: Cell<bool>,
    pub(super) m_ProductName: RefCell<string>,
    pub(super) m_ProductNameChosen: Cell<bool>,

    pub(super) m_SuppressSubfeatures: Cell<bool>,

    m_DeleteMe: Cell<bool>,

    /// `CAutoDefFeatureClause`
    pub(super) m_pMainFeat: Option<&'a CSeq_feat>,
    /// `CAutoDefFeatureClause`, `CAutoDefExonListClause`
    pub(super) m_ClauseLocation: RefCell<Option<Rc<CSeq_loc>>>,
    pub(super) m_BH: Option<CBioseq_Handle>,
    pub(super) m_Biomol: CMolInfo_EBiomol,

    /// `CAutoDefExonListClause`
    m_SuppressFinalAnd: Cell<bool>,

    /// `CAutoDefNcRNAClause`
    pub(super) m_UseComment: Cell<bool>,
}

fn has_allele_change(c1: &CAutoDefFeatureClause_Base, c2: &CAutoDefFeatureClause_Base) -> bool {
    c1.display_allele_name() || c2.display_allele_name()
}

/// These are words that are used to introduced the part of the protein name that differs in alt-spliced products - they should not be
/// part of the alt-spliced product name. Note that "splice variant" is checked before "variant" so that it will be found first and
/// "variant" will not be removed from "splice variant", leaving splice as an orphan.
static unwanted_words: [&[u8]; 4] = [b"splice variant", b"splice product", b"variant", b"isoform"];

/// This function determins whether two locations share a common interval
fn share_interval(loc1: &CSeq_loc, loc2: &CSeq_loc) -> Result<bool, CException> {
    let ranges2 = CSeq_loc_CI::new(loc2, eEmpty_Skip, eOrder_Positional)?.m_Ranges;
    for loc_iter1 in CSeq_loc_CI::new(loc1, eEmpty_Skip, eOrder_Positional)?.m_Ranges {
        if ranges2.iter().any(|loc_iter2| loc_iter1.m_Loc == loc_iter2.m_Loc) {
            return Ok(true);
        }
    }
    Ok(false)
}

impl<'a> CAutoDefFeatureClause_Base<'a> {
    pub fn new(opts: &'a CAutoDefOptions) -> Self {
        CAutoDefFeatureClause_Base {
            m_Class: Cell::new(Base),
            m_Opts: opts,
            m_ClauseList: Default::default(),
            m_GeneName: Default::default(),
            m_AlleleName: Default::default(),
            m_GeneIsPseudo: Cell::new(false),
            m_Interval: Default::default(),
            m_IsAltSpliced: Cell::new(false),
            m_HasmRNA: Cell::new(false),
            m_HasGene: Cell::new(false),
            m_MakePlural: Cell::new(false),
            m_IsUnknown: Cell::new(false),
            m_ClauseInfoOnly: Cell::new(false),
            m_Pluralizable: Cell::new(false),
            m_ShowTypewordFirst: Cell::new(false),
            m_Typeword: Default::default(),
            m_TypewordChosen: Cell::new(false),
            m_Description: Default::default(),
            m_DescriptionChosen: Cell::new(false),
            m_ProductName: Default::default(),
            m_ProductNameChosen: Cell::new(false),
            m_SuppressSubfeatures: Cell::new(false),
            m_DeleteMe: Cell::new(false),
            m_pMainFeat: None,
            m_ClauseLocation: Default::default(),
            m_BH: None,
            m_Biomol: CMolInfo::eBiomol_unknown,
            m_SuppressFinalAnd: Cell::new(false),
            m_UseComment: Cell::new(false),
        }
    }

    /// `CAutoDefUnknownGeneList`
    fn new_unknown_gene_list(opts: &'a CAutoDefOptions) -> Self {
        let me = Self::new(opts);
        me.m_Class.set(UnknownGeneList);
        me.m_Description.replace(b"unknown".to_vec());
        me.m_DescriptionChosen.set(true);
        me.m_Typeword.replace(b"gene".to_vec());
        me.m_TypewordChosen.set(true);
        me.m_ShowTypewordFirst.set(false);
        me
    }

    /// `CAutoDefExonListClause`
    fn new_exon_list(bh: &CBioseq_Handle, opts: &'a CAutoDefOptions) -> Self {
        let mut me = Self::new(opts);
        me.m_Class.set(ExonList);
        me.m_BH = Some(bh.clone());
        me.m_Typeword.replace(b"exon".to_vec());
        me.m_TypewordChosen.set(true);
        me.m_ShowTypewordFirst.set(true);
        me.m_ClauseLocation.replace(Some(Rc::new(CSeq_loc::default())));
        me
    }

    // The list of clauses. Nothing is borrowed while a clause is used, as it may change the list.

    pub(super) fn size(&self) -> usize {
        self.m_ClauseList.borrow().len()
    }

    /// `m_ClauseList[k]`, which may be NULL while clauses are moved
    pub(super) fn clause_opt(&self, k: usize) -> Option<TClauseRef<'a>> {
        self.m_ClauseList.borrow()[k].clone()
    }

    /// `m_ClauseList[k]` where clauses that were moved are already removed
    pub(super) fn clause(&self, k: usize) -> TClauseRef<'a> {
        self.clause_opt(k).expect("clause was moved")
    }

    pub(super) fn set_clause(&self, k: usize, clause: Option<TClauseRef<'a>>) {
        self.m_ClauseList.borrow_mut()[k] = clause;
    }

    /// Is it a `CAutoDefFeatureClause`?
    fn x_is_feature(&self) -> bool {
        !matches!(self.m_Class.get(), Base | UnknownGeneList | ExonList)
    }

    // Virtual methods

    pub fn get_main_feature_subtype(&self) -> CSeqFeatData_ESubtype {
        match self.m_Class.get() {
            Base | UnknownGeneList => {
                if self.size() == 1 {
                    self.clause(0).get_main_feature_subtype()
                } else {
                    CSeqFeatData::eSubtype_bad
                }
            }
            ExonList => CSeqFeatData::eSubtype_exon,
            ParsedtRNA => CSeqFeatData::eSubtype_tRNA,
            FakePromoter | PromoterAnd5UTR => CSeqFeatData::eSubtype_promoter,
            _ => self.feature_get_main_feature_subtype(),
        }
    }

    pub fn add_subclause(&self, subclause: TClauseRef<'a>) -> Result<(), CException> {
        // CAutoDefFeatureClause_Base::AddSubclause
        self.m_ClauseList.borrow_mut().push(Some(subclause.clone()));
        if subclause.is_alt_spliced() {
            self.m_IsAltSpliced.set(true);
        }
        if self.m_Class.get() == ExonList { self.exon_list_add_subclause(&subclause) } else { Ok(()) }
    }

    pub fn label(&self, suppress_allele: bool) -> Result<(), CException> {
        match self.m_Class.get() {
            Base => {
                for k in 0..self.size() {
                    self.clause(k).label(suppress_allele)?;
                }
                Ok(())
            }
            UnknownGeneList => {
                if self.size() > 1 {
                    self.m_MakePlural.set(true);
                }
                self.m_Description.replace(b"unknown".to_vec());
                self.m_DescriptionChosen.set(true);
                Ok(())
            }
            ExonList => self.exon_list_label(suppress_allele),
            _ => self.feature_label(suppress_allele),
        }
    }

    pub fn add_mrna(&self, mRNAClause: &TClauseRef<'a>) -> Result<bool, CException> {
        if self.x_is_feature() {
            return self.feature_add_mrna(mRNAClause);
        }
        let mut retval = false;
        for k in 0..self.size() {
            retval |= self.clause(k).add_mrna(mRNAClause)?;
        }
        Ok(retval)
    }

    pub fn add_gene(&self, gene_clause: &TClauseRef<'a>, suppress_allele: bool) -> Result<bool, CException> {
        if self.x_is_feature() {
            return self.feature_add_gene(gene_clause, suppress_allele);
        }
        let mut retval = false;
        for k in 0..self.size() {
            retval |= self.clause(k).add_gene(gene_clause, suppress_allele)?;
        }
        Ok(retval)
    }

    pub fn compare_location(&self, loc: &CSeq_loc) -> Result<ECompare, CException> {
        if self.x_is_feature() { self.feature_compare_location(loc) } else { Ok(ECompare::eNoOverlap) }
    }

    fn add_to_location(&self, loc: Option<Rc<CSeq_loc>>, also_set_partials: bool) -> Result<(), CException> {
        if self.x_is_feature() { self.feature_add_to_location(loc, also_set_partials) } else { Ok(()) }
    }

    pub fn same_strand(&self, loc: &CSeq_loc) -> Result<bool, CException> {
        if self.x_is_feature() { self.feature_same_strand(loc) } else { Ok(false) }
    }

    pub fn is_partial(&self) -> Result<bool, CException> {
        if self.x_is_feature() { self.feature_is_partial() } else { Ok(false) }
    }

    pub fn is_mobile_element(&self) -> bool {
        match self.m_Class.get() {
            MobileElement => true,
            FakePromoter => false,
            _ => self.x_is_feature() && self.feature_is_mobile_element(),
        }
    }

    pub fn is_insertion_sequence(&self) -> bool {
        self.x_is_feature() && self.m_Class.get() != FakePromoter && self.feature_is_insertion_sequence()
    }

    pub fn is_control_region(&self) -> bool {
        self.x_is_feature() && self.m_Class.get() != FakePromoter && Self::is_control_region_feat(self.main_feat())
    }

    pub fn is_endogenous_virus_source_feature(&self) -> bool {
        self.x_is_feature() && self.m_Class.get() != FakePromoter && self.feature_is_endogenous_virus_source_feature()
    }

    pub fn is_gene_cluster(&self) -> bool {
        match self.m_Class.get() {
            GeneCluster => true,
            FakePromoter => false,
            _ => self.x_is_feature() && Self::is_gene_cluster_feat(self.main_feat()),
        }
    }

    pub fn is_noncoding_product_feat(&self) -> bool {
        self.x_is_feature() && self.m_Class.get() != FakePromoter && self.x_get_noncoding_product_feat_product().is_some()
    }

    pub fn is_satellite_clause(&self) -> bool {
        match self.m_Class.get() {
            Satellite => true,
            FakePromoter => false,
            _ => self.x_is_feature() && Self::is_satellite(self.main_feat()),
        }
    }

    fn is_exon_list(&self) -> bool {
        self.m_Class.get() == ExonList
    }

    pub fn is_promoter(&self) -> bool {
        match self.m_Class.get() {
            Promoter | FakePromoter | PromoterAnd5UTR => true,
            _ => self.x_is_feature() && Self::is_promoter_feat(self.main_feat()),
        }
    }

    pub fn is_recognized_feature(&self) -> bool {
        match self.m_Class.get() {
            UnknownGeneList | ExonList | Parsed | ParsedtRNA | MiscComment | ParsedRegion | PromoterAnd5UTR => true,
            Base | FakePromoter => false,
            _ => self.feature_is_recognized_feature(),
        }
    }

    pub fn find_best_parent_clause(self: &Rc<Self>, subclause: Option<&TClauseRef<'a>>, gene_cluster_opp_strand: bool) -> Result<Option<TClauseRef<'a>>, CException> {
        let Some(subclause) = subclause.filter(|x| !Rc::ptr_eq(x, self)) else { return Ok(None) };
        if self.x_is_feature() {
            self.feature_find_best_parent_clause(subclause, gene_cluster_opp_strand)
        } else {
            self.base_find_best_parent_clause(subclause, gene_cluster_opp_strand)
        }
    }

    pub fn get_location(&self) -> Option<Rc<CSeq_loc>> {
        if self.x_is_feature() { self.m_ClauseLocation.borrow().clone() } else { None }
    }

    pub fn reverse_cds_clause_lists(&self) -> Result<(), CException> {
        if self.x_is_feature() {
            self.feature_reverse_cds_clause_list()?;
        }
        for k in 0..self.size() {
            self.clause(k).reverse_cds_clause_lists()?;
        }
        Ok(())
    }

    pub fn ok_to_group_under_by_type(&self, parent_clause: &TClauseRef<'a>) -> bool {
        match self.m_Class.get() {
            Base | UnknownGeneList => false,
            ExonList => {
                matches!(
                    parent_clause.get_main_feature_subtype(),
                    CSeqFeatData::eSubtype_cdregion | CSeqFeatData::eSubtype_D_loop | CSeqFeatData::eSubtype_mRNA | CSeqFeatData::eSubtype_gene | CSeqFeatData::eSubtype_operon
                ) || parent_clause.is_noncoding_product_feat()
                    || parent_clause.is_endogenous_virus_source_feature()
                    || parent_clause.is_gene_cluster()
            }
            FakePromoter => {
                matches!(
                    parent_clause.get_main_feature_subtype(),
                    CSeqFeatData::eSubtype_cdregion | CSeqFeatData::eSubtype_mRNA | CSeqFeatData::eSubtype_gene | CSeqFeatData::eSubtype_operon
                ) || parent_clause.is_endogenous_virus_source_feature()
                    || parent_clause.is_gene_cluster()
            }
            _ => self.feature_ok_to_group_under_by_type(parent_clause),
        }
    }

    pub fn ok_to_group_under_by_location(&self, parent_clause: &TClauseRef<'a>, gene_cluster_opp_strand: bool) -> Result<bool, CException> {
        match self.m_Class.get() {
            Base | UnknownGeneList => Ok(false),
            // All other feature matches must be that the feature to go into the clause must fit inside the location of the other clause.
            ExonList => {
                let location = self.x_location();
                let loc_compare = parent_clause.compare_location(&location)?;
                Ok(matches!(loc_compare, ECompare::eContained | ECompare::eSame) && parent_clause.same_strand(&location)?)
            }
            FakePromoter => Ok(true),
            _ => self.feature_ok_to_group_under_by_location(parent_clause, gene_cluster_opp_strand),
        }
    }

    fn should_remove_exons(&self) -> Result<bool, CException> {
        if self.x_is_feature() { self.feature_should_remove_exons() } else { Ok(false) }
    }

    pub(super) fn is_exon_with_number(&self) -> bool {
        self.x_is_feature() && self.feature_is_exon_with_number()
    }

    pub fn is_bioseq_precursor_rna(&self) -> bool {
        if self.x_is_feature() {
            return self.m_Biomol == CMolInfo::eBiomol_pre_RNA && self.get_main_feature_subtype() == CSeqFeatData::eSubtype_preRNA;
        }
        self.size() == 1 && self.clause(0).is_bioseq_precursor_rna()
    }

    // Methods that are the same for all classes

    /// `*m_ClauseLocation`
    pub(super) fn x_location(&self) -> Rc<CSeq_loc> {
        self.m_ClauseLocation.borrow().clone().expect("the constructor sets it")
    }

    fn is_uorf(product: &[u8]) -> bool {
        // find uORF as whole word in product name
        let pos = find_str(product, b"uORF", 0);
        (pos != NPOS && (pos == 0 || isspace(product[pos - 1])) && (pos == product.len() - 4 || isspace(product[pos + 4]))) || product.ends_with(b"leader peptide")
    }

    fn transfer_subclauses(&self, other_clause_list: &mut TClauseList<'a>) {
        other_clause_list.append(&mut self.m_ClauseList.borrow_mut());
    }

    /// `TransferSubclauses` of another clause, and `AddSubclause` for each
    fn x_take_subclauses_of(&self, other: &Self) -> Result<(), CException> {
        let mut new_subfeatures = TClauseList::new();
        other.transfer_subclauses(&mut new_subfeatures);
        for sub in new_subfeatures.into_iter().flatten() {
            self.add_subclause(sub)?;
        }
        Ok(())
    }

    fn set_alt_spliced(&self, splice_name: &string) {
        self.m_IsAltSpliced.set(true);
        self.m_ProductNameChosen.set(true);
        self.m_ProductName.replace(splice_name.clone());
        self.m_DescriptionChosen.set(false);
    }

    fn print_clause(&self, print_typeword: bool, typeword_is_plural: bool) -> string {
        let description = self.m_Description.borrow();
        let typeword = self.m_Typeword.borrow();
        let has_description = !NStr::is_blank(&description);
        let has_typeword = !NStr::is_blank(&typeword);
        let show_typeword_first = self.m_ShowTypewordFirst.get();
        let mut clause_text = string::new();

        /* we need to place a comma between the description and the type word when the description ends with "precursor" or when the
         * type word starts with "precursor"
         */
        let print_comma_between_description_and_typeword = has_description
            && !show_typeword_first
            && print_typeword
            && has_typeword
            && ((typeword.starts_with(b"precursor") && !description.ends_with(b")")) || description.ends_with(b"precursor"));

        // print typeword first, if needed and shown first
        if show_typeword_first && print_typeword && has_typeword {
            clause_text.extend(&*typeword);
            if typeword_is_plural {
                clause_text.push(b's');
            }
            // put space between typeword and description
            if has_description {
                clause_text.push(b' ');
            }
        }

        if has_description {
            clause_text.extend(&*description);
            if print_comma_between_description_and_typeword {
                clause_text.push(b',');
            }
        }

        if !show_typeword_first && print_typeword && has_typeword {
            if has_description {
                clause_text.push(b' ');
            }
            clause_text.extend(&*typeword);
            if typeword_is_plural {
                clause_text.push(b's');
            }
            // add allele if necessary
            if self.display_allele_name() {
                clause_text.extend(b", ");
                clause_text.extend(&*self.m_AlleleName.borrow());
                clause_text.extend(b" allele");
            }
        }
        clause_text
    }

    fn display_allele_name(&self) -> bool {
        !NStr::is_blank(&self.m_AlleleName.borrow())
            && matches!(&self.m_Typeword.borrow()[..], b"gene" | b"pseudogene" | b"mRNA" | b"pseudogene mRNA" | b"precursor RNA" | b"pseudogene precursor RNA")
    }

    fn is_gene_mentioned(&self, gene_clause: &TClauseRef<'a>) -> bool {
        if gene_clause.get_main_feature_subtype() != CSeqFeatData::eSubtype_gene {
            return false;
        }
        if *gene_clause.m_GeneName.borrow() == *self.m_GeneName.borrow() && *gene_clause.m_AlleleName.borrow() == *self.m_AlleleName.borrow() {
            return true;
        }
        (0..self.size()).any(|k| self.clause(k).is_gene_mentioned(gene_clause))
    }

    fn is_unattached_gene(&self) -> bool {
        self.get_main_feature_subtype() == CSeqFeatData::eSubtype_gene && (0..self.size()).all(|j| self.clause(j).is_marked_for_deletion())
    }

    pub fn is_typeword_first(&self) -> bool {
        self.m_ShowTypewordFirst.get()
    }

    pub fn get_interval(&self) -> Ref<'_, string> {
        self.m_Interval.borrow()
    }

    pub fn get_typeword(&self) -> Ref<'_, string> {
        self.m_Typeword.borrow()
    }

    pub fn get_description(&self) -> Ref<'_, string> {
        self.m_Description.borrow()
    }

    pub fn get_product_name(&self) -> Ref<'_, string> {
        self.m_ProductName.borrow()
    }

    pub fn get_gene_name(&self) -> Ref<'_, string> {
        self.m_GeneName.borrow()
    }

    pub fn get_allele_name(&self) -> Ref<'_, string> {
        self.m_AlleleName.borrow()
    }

    pub fn is_alt_spliced(&self) -> bool {
        self.m_IsAltSpliced.get()
    }

    pub fn is_marked_for_deletion(&self) -> bool {
        self.m_DeleteMe.get()
    }

    fn mark_for_deletion(&self) {
        self.m_DeleteMe.set(true);
    }

    pub fn get_num_subclauses(&self) -> usize {
        self.size()
    }

    fn set_product_name(&self, product_name: string) {
        self.m_ProductName.replace(product_name);
        self.m_ProductNameChosen.set(true);
        self.m_DescriptionChosen.set(false);
    }

    // Grouping functions

    pub fn group_mrnas(&self, suppress_allele: bool) -> Result<(), CException> {
        // Add mRNAs to other clauses
        for k in 0..self.size() {
            let clause_k = self.clause(k);
            if clause_k.is_marked_for_deletion() || clause_k.get_main_feature_subtype() != CSeqFeatData::eSubtype_mRNA {
                continue;
            }
            clause_k.label(suppress_allele)?;
            let mut mRNA_used = false;
            for j in 0..self.size() {
                if mRNA_used {
                    break;
                }
                let clause_j = self.clause(j);
                if clause_j.is_marked_for_deletion() || j == k || clause_j.get_main_feature_subtype() != CSeqFeatData::eSubtype_cdregion {
                    continue;
                }
                clause_j.label(suppress_allele)?;
                mRNA_used |= clause_j.add_mrna(&clause_k)?;
            }
            if mRNA_used {
                clause_k.mark_for_deletion();
            }
        }
        Ok(())
    }

    pub fn group_genes(&self, suppress_allele: bool) -> Result<(), CException> {
        if self.size() < 2 {
            return Ok(());
        }
        for k in 0..self.size() {
            let clause_k = self.clause(k);
            if clause_k.get_main_feature_subtype() != CSeqFeatData::eSubtype_gene {
                continue;
            }
            for j in 0..self.size() {
                let clause_j = self.clause(j);
                if j == k || clause_j.get_main_feature_subtype() == CSeqFeatData::eSubtype_gene {
                    continue;
                }
                clause_j.add_gene(&clause_k, suppress_allele)?;
            }
        }
        Ok(())
    }

    pub fn remove_genes_mentioned_elsewhere(&self) {
        for k in 0..self.size() {
            let clause_k = self.clause(k);
            if clause_k.get_main_feature_subtype() == CSeqFeatData::eSubtype_gene {
                // only remove the gene if it has no subclauses not already marked for deletion
                if clause_k.is_unattached_gene() {
                    for j in 0..self.size() {
                        if clause_k.is_marked_for_deletion() {
                            break;
                        }
                        let clause_j = self.clause(j);
                        if j != k && !clause_j.is_marked_for_deletion() && clause_j.is_gene_mentioned(&clause_k) {
                            clause_k.mark_for_deletion();
                        }
                    }
                }
            } else {
                clause_k.remove_genes_mentioned_elsewhere();
            }
        }
    }

    pub fn list_clauses(&self, allow_semicolons: bool, suppress_final_and: bool, suppress_allele: bool) -> Result<string, CException> {
        // PrintClause() does not use it
        let _ = suppress_allele;
        let size = self.size();
        if size < 1 {
            return Ok(string::new());
        }

        let last_interval_change_before_end = self.x_last_interval_change_before_end();

        let same_typeword = |a: &Self, b: &Self| *a.get_typeword() == *b.get_typeword();
        let same_interval = |a: &Self, b: &Self| *a.get_interval() == *b.get_interval();

        let mut full_clause_list = string::new();

        for k in 0..size {
            let mut oneafter_has_detail_change = false;
            let mut oneafter_has_interval_change = false;
            let mut oneafter_has_typeword_change = false;
            let mut onebefore_has_detail_change = false;
            let mut onebefore_has_interval_change = false;
            let mut onebefore_has_typeword_change = false;
            let is_last = k == size - 1;
            let is_second_to_last = !is_last && k == size - 2;
            let two_more_in_list = !is_last && size > 2 && k < size - 2;

            let clause = self.clause(k);
            let this_typeword = clause.get_typeword().clone();

            if k > 0 {
                let before = self.clause(k - 1);
                if !same_interval(&before, &clause) || before.is_alt_spliced() != clause.is_alt_spliced() {
                    onebefore_has_interval_change = true;
                }
                if !same_typeword(&before, &clause) {
                    onebefore_has_typeword_change = true;
                }
                if onebefore_has_typeword_change || onebefore_has_interval_change || has_allele_change(&before, &clause) {
                    onebefore_has_detail_change = true;
                }
            }
            if !is_last {
                let after = self.clause(k + 1);
                if !same_interval(&clause, &after) || after.is_alt_spliced() != clause.is_alt_spliced() {
                    oneafter_has_interval_change = true;
                }
                if !same_typeword(&clause, &after) {
                    oneafter_has_typeword_change = true;
                }
                if oneafter_has_typeword_change || oneafter_has_interval_change || has_allele_change(&clause, &after) {
                    oneafter_has_detail_change = true;
                }
            }

            let mut print_typeword = false;
            let mut typeword_is_plural = false;
            let mut print_and = false;
            let mut print_comma = false;
            let mut print_semicolon = false;

            // determine whether to print typeword with this clause, and whether to pluralize it
            if clause.is_typeword_first() {
                if k == 0 || onebefore_has_detail_change {
                    print_typeword = true;
                    if (!is_last && !oneafter_has_detail_change) || (find_str(&clause.get_description(), b" through ", 0) != NPOS && *clause.get_typeword() == b"exon") {
                        typeword_is_plural = true;
                    }
                }
            } else if is_last || oneafter_has_detail_change {
                print_typeword = true;
                if k > 0 && !onebefore_has_detail_change {
                    typeword_is_plural = true;
                }
            }

            // determine whether to print "and" before this clause
            if k > 0 {
                // never print "and" before the first clause in the list!
                if (!onebefore_has_detail_change && (is_last || oneafter_has_detail_change))
                    || is_last
                    || (!onebefore_has_interval_change && oneafter_has_interval_change)
                    || k == last_interval_change_before_end
                {
                    print_and = true;
                }
                if suppress_final_and && is_last {
                    print_and = false;
                }
            }
            if suppress_final_and && is_second_to_last {
                print_comma = true;
            }

            // determine when to print semicolon after this clause
            // after every interval change except when exons change "interval"
            // exons changing interval are going from alt-spliced to not or vice versa, in either case we don't want a semicolon or comma
            if !is_last && oneafter_has_interval_change && (*clause.get_typeword() != b"exon" || *self.clause(k + 1).get_typeword() != b"exon") {
                print_semicolon = true;
            }

            // determine when to print a comma after this section
            let next = if is_last { None } else { Some(self.clause(k + 1)) };
            let next2 = if two_more_in_list { Some(self.clause(k + 2)) } else { None };
            // The conditions below about the next two are only looked at if there are any
            let after = |f: &dyn Fn(&Self, &Self) -> bool| matches!((&next, &next2), (Some(n1), Some(n2)) if f(n1, n2));
            #[allow(clippy::if_same_then_else)]
            if k > 0 && !is_last && !onebefore_has_detail_change && !oneafter_has_detail_change {
                print_comma = true;
            } else if k > 0 && !is_last && !onebefore_has_interval_change && !oneafter_has_interval_change && onebefore_has_typeword_change && oneafter_has_typeword_change {
                print_comma = true;
            } else if !oneafter_has_detail_change && after(&|_, n2| same_typeword(&clause, n2) && same_interval(&clause, n2)) {
                print_comma = true;
            } else if oneafter_has_typeword_change && !print_and && after(&|n1, n2| same_typeword(n1, n2) && same_interval(n1, n2)) {
                print_comma = true;
            } else if ((oneafter_has_interval_change || is_last) && !NStr::is_blank(&clause.get_interval())) || (oneafter_has_interval_change && !is_last && !print_semicolon) {
                print_comma = true;
            } else if !oneafter_has_interval_change && oneafter_has_typeword_change && after(&|_, n2| same_interval(&clause, n2) && same_typeword(&clause, n2)) {
                print_comma = true;
            } else if k > 0 && !oneafter_has_interval_change && !onebefore_has_interval_change && oneafter_has_typeword_change && after(&|_, n2| same_interval(&clause, n2)) {
                print_comma = true;
            } else if k > 0 && oneafter_has_typeword_change && !oneafter_has_interval_change && after(&|n1, n2| !same_typeword(n1, n2) && same_interval(n1, n2)) {
                // spacer 1, foo RNA gene, and spacer2, complete sequence
                //         ^
                print_comma = true;
            } else if !oneafter_has_interval_change && after(&|n1, n2| same_interval(&clause, n2) && n1.display_allele_name() && clause.display_allele_name()) {
                print_comma = true;
            } else if k > 0
                && !oneafter_has_interval_change
                && !onebefore_has_interval_change
                && next.as_ref().is_some_and(|n1| n1.display_allele_name() || clause.display_allele_name())
            {
                print_comma = true;
            }

            {
                let interval = clause.get_interval();
                if !NStr::is_blank(&interval)
                    && !interval.starts_with(b"partial")
                    && !interval.starts_with(b"complete")
                    && (clause.is_mobile_element() || (clause.get_main_feature_subtype() == CSeqFeatData::eSubtype_biosrc && this_typeword == b"endogenous virus"))
                {
                    print_comma = false;
                }
            }

            if k > 0 && !onebefore_has_interval_change && (is_last || oneafter_has_interval_change) {
                clause.pluralize_interval()?;
            }

            // pluralize description or typeword as necessary
            if clause.is_exon_list() {
                typeword_is_plural = true;
            } else if clause.m_MakePlural.get() {
                if (k > 0 && !onebefore_has_detail_change) || (!is_last && !oneafter_has_detail_change) {
                    clause.pluralize_description();
                } else {
                    typeword_is_plural = true;
                }
            }

            let clause_text = clause.print_clause(print_typeword, typeword_is_plural);

            if !NStr::is_blank(&clause_text) {
                if !NStr::is_blank(&full_clause_list) {
                    full_clause_list.push(b' ');
                }
                if print_and {
                    full_clause_list.extend(b"and ");
                }
                full_clause_list.extend(clause_text);
                if print_comma {
                    full_clause_list.push(b',');
                }
            }

            if is_last || oneafter_has_interval_change {
                let this_interval = clause.get_interval();
                let blank = NStr::is_blank(&this_interval);
                if !blank {
                    full_clause_list.push(b' ');
                    full_clause_list.extend(&*this_interval);
                }
                if print_semicolon && (blank || !this_interval.ends_with(b";")) {
                    full_clause_list.push(if allow_semicolons { b';' } else { b',' });
                }
            }
        }
        Ok(full_clause_list)
    }

    fn x_last_interval_change_before_end(&self) -> usize {
        let size = self.size();
        if size < 2 {
            return 0;
        }
        let last = self.clause(size - 1);
        let last_interval = last.get_interval();

        for k in (1..=size - 2).rev() {
            let clause = self.clause(k);
            if *clause.get_interval() != *last_interval || clause.is_alt_spliced() != self.clause(k + 1).is_alt_spliced() {
                return k + 1;
            }
        }
        if *self.clause(0).get_interval() == *last_interval && self.clause(0).is_alt_spliced() == self.clause(1).is_alt_spliced() { size } else { 1 }
    }

    fn pluralize_interval(&self) -> Result<(), CException> {
        let mut interval = self.m_Interval.borrow_mut();
        if NStr::is_blank(&interval) {
            return Ok(());
        }

        let pos = find_str(&interval, b"gene", 0);
        if pos != NPOS && interval.get(pos + 4) != Some(&b's') {
            // m_Interval = m_Interval.substr(0, pos + 4) = "s" + m_Interval.substr(pos + 5): what is before "gene" is lost
            let Some(rest) = interval.get(pos + 5..) else { return Err(CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec())) };
            *interval = STR!("s", rest);
        }
        Ok(())
    }

    fn pluralize_description(&self) {
        if NStr::is_blank(&self.m_Description.borrow()) || !NStr::is_blank(&self.m_Typeword.borrow()) {
            return;
        }
        self.m_Description.borrow_mut().push(b's');
    }

    pub fn remove_deleted_subclauses(&self) {
        let mut k = 0;
        while k < self.size() {
            match self.clause_opt(k) {
                Some(it) if !it.is_marked_for_deletion() => {
                    it.remove_deleted_subclauses();
                    k += 1;
                }
                _ => {
                    self.m_ClauseList.borrow_mut().remove(k);
                }
            }
        }
    }

    /// `x_OkToConsolidate(other)`
    fn x_ok_to_consolidate(&self, other: &Self) -> Result<bool, CException> {
        if self.is_marked_for_deletion()
            || other.is_marked_for_deletion()
            || self.is_partial()? != other.is_partial()?
            || *self.get_description() != *other.get_description()
            || self.is_alt_spliced() != other.is_alt_spliced()
            || *self.get_typeword() != *other.get_typeword()
        {
            return Ok(false);
        }

        let subtype1 = self.get_main_feature_subtype();
        let subtype2 = other.get_main_feature_subtype();
        let cds_with_other = |a, b| a == CSeqFeatData::eSubtype_cdregion && b != CSeqFeatData::eSubtype_cdregion && b != CSeqFeatData::eSubtype_gene;
        Ok(!(cds_with_other(subtype1, subtype2) || cds_with_other(subtype2, subtype1)))
    }

    fn consolidate(&self, other: &Self, suppress_allele: bool) -> Result<(), CException> {
        // Add subfeatures from new clause to last clause
        self.x_take_subclauses_of(other)?;

        // Add new clause location to last clause
        self.add_to_location(other.get_location(), true)?;
        // if we have two clauses that are really identical instead of just sharing a "prefix", make the description plural
        if *self.get_interval() == *other.get_interval() {
            self.m_MakePlural.set(true);
        }

        // this will regenerate the interval
        self.label(suppress_allele)?;

        // mark other clause for deletion
        other.mark_for_deletion();
        Ok(())
    }

    fn x_remove_null_clauses(&self) {
        self.m_ClauseList.borrow_mut().retain(|it| it.is_some());
    }

    pub fn consolidate_repeated_clauses(&self, suppress_allele: bool) -> Result<(), CException> {
        if self.size() < 2 {
            return Ok(());
        }

        for k in 0..self.size() {
            let Some(clause_k) = self.clause_opt(k).filter(|x| !x.is_marked_for_deletion()) else { continue };
            clause_k.consolidate_repeated_clauses(suppress_allele)?;
            for n in k + 1..self.size() {
                let Some(clause_n) = self.clause_opt(n).filter(|x| !x.is_marked_for_deletion()) else { continue };
                if clause_k.x_ok_to_consolidate(&clause_n)? {
                    if clause_k.get_main_feature_subtype() == CSeqFeatData::eSubtype_gene {
                        clause_n.consolidate(&clause_k, suppress_allele)?;
                    } else if clause_n.get_main_feature_subtype() == CSeqFeatData::eSubtype_gene {
                        clause_k.consolidate(&clause_n, suppress_allele)?;
                    } else {
                        clause_k.add_subclause(clause_n)?;
                        clause_k.m_SuppressSubfeatures.set(true);
                        clause_k.m_MakePlural.set(true);
                        self.set_clause(n, None);
                    }
                } else {
                    // do not consolidate with non-consecutive clauses
                    break;
                }
            }
        }
        self.x_remove_null_clauses();
        self.label(suppress_allele)
    }

    /// This function determines whether two CDS clauses meet the conditions for alternative splicing, and if so, it returns the name of
    /// the alternatively spliced product. In order to be alternatively spliced, the two CDSs must have the same gene, must share a
    /// complete interval, and must have similarly named products.
    fn x_meet_alt_splice_rules(&self, clause1: usize, clause2: usize, splice_name: &mut string) -> Result<bool, CException> {
        if clause1 >= self.size() || clause2 >= self.size() {
            return Ok(false);
        }
        let (clause1, clause2) = (self.clause(clause1), self.clause(clause2));
        if clause1.get_main_feature_subtype() != CSeqFeatData::eSubtype_cdregion || clause2.get_main_feature_subtype() != CSeqFeatData::eSubtype_cdregion {
            return Ok(false);
        }

        // locations must share an interval
        let (Some(loc1), Some(loc2)) = (clause1.get_location(), clause2.get_location()) else { return Ok(false) };
        if !share_interval(&loc1, &loc2)? {
            return Ok(false);
        }

        // are genes the same?
        if *clause1.get_gene_name() != *clause2.get_gene_name() || *clause1.get_allele_name() != *clause2.get_allele_name() {
            return Ok(false);
        }

        // This section is used to calculate the parts of a product name that are "the same" for use as the name of an alternatively
        // spliced product. The common portion of the string must end at a recognized separator, such as a space, comma, or dash
        // instead of in the middle of a word. The matching portions of the string could occur at the beginning or end of the string,
        // or even occasionally at the beginning and end of a string, but not as the center of the string with a different beginning
        // and ending.
        let product1 = clause1.get_product_name().clone();
        let product2 = clause2.get_product_name().clone();
        if NStr::is_blank(&product1) || NStr::is_blank(&product2) {
            return Ok(false);
        }

        if product1 == product2 {
            *splice_name = product1;
            return Ok(true);
        }

        let mut match_left_len = 1;
        let mut match_left_token = 0;
        let len1 = product1.len();
        let len2 = product2.len();

        // find the length of match on the left
        while match_left_len < len1 && match_left_len < len2 && product1[..match_left_len] == product2[..match_left_len] {
            let ch = product1[match_left_len];

            if ch == b',' || ch == b'-' || (isspace(ch) && match_left_token != match_left_len - 1) {
                match_left_token = match_left_len;
            }
            match_left_len += 1;
        }
        if product1[..match_left_len] != product2[..match_left_len] && match_left_len > 0 {
            match_left_len -= 1;
        }
        if match_left_len == len1 && clause1.is_alt_spliced() {
            // no adjustment
        } else {
            match_left_len = match_left_token;
        }

        // find the length of the match on the right
        let mut match_right_len = 0;
        let mut match_right_token = 0;
        while match_right_len < len1 && match_right_len < len2 && product1[len1 - match_right_len - 1..] == product2[len2 - match_right_len - 1..] {
            let ch = product1[len1 - match_right_len - 1];

            if ch == b',' || ch == b'-' || isspace(ch) {
                match_right_token = match_right_len;
            }
            match_right_len += 1;
        }

        if match_right_len == len1 && clause1.is_alt_spliced() {
            // no adjustment
        } else {
            match_right_len = match_right_token;
        }

        if match_left_len == 0 && match_right_len == 0 {
            return Ok(false);
        }
        splice_name.clear();
        if match_left_len > 0 {
            splice_name.extend(&product1[..match_left_len]);
        }
        if match_right_len > 0 {
            if match_left_len > 0 {
                splice_name.push(b' ');
            }

            splice_name.extend(&product1[len1 - match_right_len..]);
        }

        // remove unwanted words from splice name
        for word in unwanted_words {
            loop {
                let pos = find_str(splice_name, word, 0);
                if pos == NPOS {
                    break;
                }
                splice_name.drain(pos..pos + word.len());
            }
        }

        // remove spaces from either end
        *splice_name = NStr::truncate_spaces(splice_name).to_vec();

        Ok(true)
    }

    pub fn find_alt_splices(&self, suppress_allele: bool) -> Result<(), CException> {
        let mut last_cds = self.size();
        let mut splice_name = string::new();

        for k in 0..self.size() {
            let clause_k = self.clause(k);
            if clause_k.is_marked_for_deletion() {
                continue;
            }
            clause_k.find_alt_splices(suppress_allele)?;
            if clause_k.get_main_feature_subtype() == CSeqFeatData::eSubtype_cdregion {
                if self.x_meet_alt_splice_rules(last_cds, k, &mut splice_name)? {
                    let last = self.clause(last_cds);
                    // set splice flag and product name for last cds
                    last.set_alt_spliced(&splice_name);

                    // transfer sub features from new cds to last cds
                    last.x_take_subclauses_of(&clause_k)?;

                    // remove new cds
                    clause_k.mark_for_deletion();

                    //Label original
                    last.label(suppress_allele)?;
                } else {
                    last_cds = k;
                }
            }
        }
        Ok(())
    }

    /// `CAutoDefFeatureClause_Base::FindBestParentClause`
    pub(super) fn base_find_best_parent_clause(self: &Rc<Self>, subclause: &TClauseRef<'a>, gene_cluster_opp_strand: bool) -> Result<Option<TClauseRef<'a>>, CException> {
        let mut best_parent: Option<TClauseRef<'a>> = None;

        for k in 0..self.size() {
            let Some(clause) = self.clause_opt(k) else { continue };
            let Some(new_candidate) = clause.find_best_parent_clause(Some(subclause), gene_cluster_opp_strand)? else { continue };
            let Some(new_location) = new_candidate.get_location() else { continue };
            let Some(best) = &best_parent else {
                best_parent = Some(new_candidate);
                continue;
            };
            match best.compare_location(&new_location)? {
                ECompare::eContained => best_parent = Some(new_candidate),
                ECompare::eSame => {
                    // locations are identical, choose the better feature
                    // for now, everything beats a gene, coding region beats mRNA
                    let best_subtype = best.get_main_feature_subtype();
                    let new_subtype = new_candidate.get_main_feature_subtype();
                    if best_subtype == CSeqFeatData::eSubtype_gene || (best_subtype == CSeqFeatData::eSubtype_mRNA && new_subtype == CSeqFeatData::eSubtype_cdregion) {
                        best_parent = Some(new_candidate);
                    }
                }
                _ => {}
            }
        }
        Ok(best_parent)
    }

    pub fn group_clauses(self: &Rc<Self>, gene_cluster_opp_strand: bool) -> Result<(), CException> {
        for k in 0..self.size() {
            let clause = self.clause_opt(k);
            let best_parent = self.find_best_parent_clause(clause.as_ref(), gene_cluster_opp_strand)?;
            if let (Some(best_parent), Some(clause)) = (best_parent, clause)
                && !Rc::ptr_eq(&best_parent, self)
            {
                best_parent.add_subclause(clause)?;
                self.set_clause(k, None);
            }
        }

        for k in 0..self.size() {
            if let Some(clause) = self.clause_opt(k) {
                clause.group_clauses(gene_cluster_opp_strand)?;
            }
        }
        Ok(())
    }

    fn find_gene_product_name(&self, gene_clause: &TClauseRef<'a>) -> string {
        let look_for_name = gene_clause.get_gene_name();
        let look_for_allele = gene_clause.get_allele_name();
        let mut product_name = string::new();
        if NStr::is_blank(&look_for_name) {
            return product_name;
        }

        for k in 0..self.size() {
            if !NStr::is_blank(&product_name) {
                break;
            }
            let clause = self.clause(k);
            if Rc::ptr_eq(gene_clause, &clause) {
                continue;
            }
            // don't get product names from introns and exons
            if matches!(clause.get_main_feature_subtype(), CSeqFeatData::eSubtype_exon | CSeqFeatData::eSubtype_intron) {
                continue;
            }
            if *look_for_name == *clause.get_gene_name() && *look_for_allele == *clause.get_allele_name() {
                product_name = clause.get_product_name().clone();
            }
            if NStr::is_blank(&product_name) {
                product_name = clause.find_gene_product_name(gene_clause);
            }
        }
        product_name
    }

    pub fn assign_gene_product_names(&self, main_clause: &Self, suppress_allele: bool) -> Result<(), CException> {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if NStr::is_blank(&clause.get_product_name()) {
                let product_name = main_clause.find_gene_product_name(&clause);
                if !NStr::is_blank(&product_name) {
                    clause.set_product_name(product_name);
                    clause.label(suppress_allele)?;
                }
            }
        }
        Ok(())
    }

    pub fn count_unknown_genes(&self) -> Result<(), CException> {
        let unknown_list = Rc::new(Self::new_unknown_gene_list(self.m_Opts));
        let mut any_found = false;

        for k in 0..self.size() {
            let clause = self.clause(k);
            if *clause.get_typeword() == b"gene" && *clause.get_description() == b"unknown" {
                any_found = true;
                unknown_list.add_subclause(clause)?;
                self.set_clause(k, None);
            } else {
                clause.count_unknown_genes()?;
            }
        }

        if any_found {
            self.add_subclause(unknown_list)?;
        }
        Ok(())
    }

    pub fn suppress_mobile_element_and_insertion_sequence_subfeatures(&self) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.is_mobile_element() || clause.is_insertion_sequence() {
                clause.m_SuppressSubfeatures.set(true);
            } else {
                clause.suppress_mobile_element_and_insertion_sequence_subfeatures();
            }
        }
    }

    /// This method groups alt-spliced exons that do not have a coding region
    pub fn group_alt_spliced_exons(&self, bh: &CBioseq_Handle) -> Result<(), CException> {
        let is_alt_exon = |x: &TClauseRef<'a>| !x.is_marked_for_deletion() && x.get_main_feature_subtype() == CSeqFeatData::eSubtype_exon && x.is_alt_spliced();
        let size = self.size();
        if size == 0 {
            return Ok(());
        }
        for k in 0..size - 1 {
            let Some(clause_k) = self.clause_opt(k).filter(is_alt_exon) else { continue };
            let mut found_any = None;
            let mut j = k + 1;
            while j < size && found_any.is_none() {
                if let Some(clause_j) = self.clause_opt(j).filter(is_alt_exon)
                    && clause_j.compare_location(&*deref(clause_k.get_location())?)? != ECompare::eNoOverlap
                {
                    found_any = Some(clause_j);
                } else {
                    j += 1;
                }
            }
            let Some(clause_j) = found_any else { continue };
            let new_clause = Self::new_exon_list(bh, self.m_Opts);

            new_clause.add_subclause(clause_k.clone())?;
            new_clause.add_subclause(clause_j)?;
            self.set_clause(j, None);
            j += 1;
            while j < size {
                if let Some(clause_j) = self.clause_opt(j).filter(is_alt_exon)
                    && clause_j.compare_location(&*deref(clause_k.get_location())?)? == ECompare::eOverlap
                {
                    new_clause.add_subclause(clause_j)?;
                    self.set_clause(j, None);
                }
                j += 1;
            }
            self.set_clause(k, Some(Rc::new(new_clause)));
        }
        Ok(())
    }

    pub fn expand_exon_lists(&self) {
        let mut k = 0;

        while k < self.size() {
            let clause = self.clause(k);
            if clause.is_exon_list() {
                let mut subclauses = TClauseList::new();
                clause.transfer_subclauses(&mut subclauses);
                let n = subclauses.len();
                // the clause is replaced by what it has, and the others come after that
                self.m_ClauseList.borrow_mut().splice(k..k + 1, subclauses);
                k += n;
            } else {
                clause.expand_exon_lists();
                k += 1;
            }
        }
    }

    pub fn group_consecutive_exons(&self, bh: &CBioseq_Handle) -> Result<(), CException> {
        let is_exon = |x: &TClauseRef<'a>| x.get_main_feature_subtype() == CSeqFeatData::eSubtype_exon;
        let size = self.size();
        if size > 1 {
            let mut last_new_clause: Option<(TClauseRef<'a>, usize)> = None;
            for k in 0..size - 1 {
                let Some(clause_k) = self.clause_opt(k).filter(|x| !x.is_marked_for_deletion() && is_exon(x)) else { continue };
                clause_k.label(false)?;
                let Ok(mut seq_num) = NStr::string_to_uint(&clause_k.get_description(), 0, 10) else { continue };

                let mut new_clause: Option<TClauseRef<'a>> = None;
                // next is exon but not in consecutive list and splice info matches, suppress final and
                let suppress = |new_clause: &Option<TClauseRef<'a>>, clause_j: &TClauseRef<'a>| {
                    if let Some(new_clause) = new_clause
                        && clause_j.is_alt_spliced() == clause_k.is_alt_spliced()
                    {
                        new_clause.m_SuppressFinalAnd.set(true);
                    }
                };
                let mut j = k + 1;
                while j < size {
                    let Some(clause_j) = self.clause_opt(j).filter(|x| !x.is_marked_for_deletion()) else {
                        j += 1;
                        continue;
                    };
                    if !is_exon(&clause_j) {
                        break;
                    }
                    clause_j.label(false)?;
                    let next_num = NStr::string_to_uint(&clause_j.get_description(), 0, 10);
                    match next_num {
                        Ok(next_num) if next_num == seq_num.wrapping_add(1) => {
                            if new_clause.is_none() {
                                let list = Rc::new(Self::new_exon_list(bh, self.m_Opts));
                                list.add_subclause(clause_k.clone())?;
                                last_new_clause = Some((list.clone(), k));
                                new_clause = Some(list);
                            }
                            if let Some(new_clause) = &new_clause {
                                new_clause.add_subclause(clause_j)?;
                            }
                            self.set_clause(j, None);
                            seq_num = next_num;
                        }
                        _ => {
                            suppress(&new_clause, &clause_j);
                            break;
                        }
                    }
                }
                if let Some(new_clause) = new_clause {
                    self.set_clause(k, Some(new_clause.clone()));
                    new_clause.label(false)?;
                }
            }
            if let Some((last_new_clause, last_new_clause_position)) = last_new_clause {
                let is_last = (last_new_clause_position + 1..size).all(|j| self.clause_opt(j).is_none_or(|x| x.is_marked_for_deletion() || !is_exon(&x)));
                if is_last {
                    last_new_clause.m_SuppressFinalAnd.set(false);
                }
            }
        }

        for k in 0..size {
            if let Some(clause) = self.clause_opt(k)
                && !clause.is_marked_for_deletion()
                && !is_exon(&clause)
            {
                clause.group_consecutive_exons(bh)?;
            }
        }
        Ok(())
    }

    /// This function should combine CDSs on a segmented set that do not have a joined location but are part of the same gene and have the
    /// same protein name.
    pub fn group_segmented_cdss(&self, suppress_allele: bool) -> Result<(), CException> {
        let is_cds = |x: &TClauseRef<'a>| !x.is_marked_for_deletion() && x.get_main_feature_subtype() == CSeqFeatData::eSubtype_cdregion;
        let size = self.size();
        if size > 1 {
            for k in 0..size - 1 {
                let Some(clause_k) = self.clause_opt(k).filter(is_cds) else { continue };
                clause_k.label(suppress_allele)?;
                for j in k + 1..size {
                    let Some(clause_j) = self.clause_opt(j).filter(is_cds) else { continue };
                    clause_j.label(suppress_allele)?;
                    if *clause_k.get_product_name() == *clause_j.get_product_name()
                        && !NStr::is_blank(&clause_k.get_gene_name())
                        && *clause_k.get_gene_name() == *clause_j.get_gene_name()
                        && *clause_k.get_allele_name() == *clause_j.get_allele_name()
                    {
                        // note - we'd actually like to make sure thate the genes are the same and don't just have matching names

                        // Add subfeatures from new clause to last clause
                        clause_k.x_take_subclauses_of(&clause_j)?;

                        // Add new clause location to last clause
                        clause_k.add_to_location(clause_j.get_location(), true)?;

                        // remove repeated clause
                        clause_j.mark_for_deletion();
                    }
                }
            }
        }
        for k in 0..size {
            if let Some(clause) = self.clause_opt(k)
                && !clause.is_marked_for_deletion()
            {
                clause.group_segmented_cdss(suppress_allele)?;
            }
        }
        Ok(())
    }

    pub fn remove_features_by_type(&self, feature_type: CSeqFeatData_ESubtype, except_promoters: bool) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.get_main_feature_subtype() == feature_type && (!except_promoters || !clause.is_promoter()) {
                clause.mark_for_deletion();
            } else if !clause.is_marked_for_deletion() {
                clause.remove_features_by_type(feature_type, except_promoters);
            }
        }
    }

    pub fn remove_features_under_type(&self, feature_type: CSeqFeatData_ESubtype) -> Result<(), CException> {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.get_main_feature_subtype() == feature_type {
                self.remove_features_in_location(&*deref(clause.get_location())?)?;
            }
        }
        Ok(())
    }

    fn remove_features_in_location(&self, loc: &CSeq_loc) -> Result<(), CException> {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.compare_location(loc)? == ECompare::eContains {
                clause.mark_for_deletion();
            } else {
                clause.remove_features_in_location(loc)?;
            }
        }
        Ok(())
    }

    pub fn is_feature_type_lonely(&self, feature_type: CSeqFeatData_ESubtype) -> bool {
        (0..self.size()).all(|k| {
            let clause = self.clause(k);
            let subtype = clause.get_main_feature_subtype();
            subtype == feature_type || (matches!(subtype, CSeqFeatData::eSubtype_gene | CSeqFeatData::eSubtype_mRNA) && clause.is_feature_type_lonely(feature_type))
        })
    }

    pub fn remove_features_in_mrnas_by_type(&self, feature_type: CSeqFeatData_ESubtype, except_promoters: bool) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.m_HasmRNA.get() || clause.get_main_feature_subtype() == CSeqFeatData::eSubtype_mRNA {
                clause.remove_features_by_type(feature_type, except_promoters);
            }
        }
    }

    pub fn remove_unwanted_exons(&self) -> Result<(), CException> {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.should_remove_exons()? {
                clause.remove_features_by_type(CSeqFeatData::eSubtype_exon, false);
            } else if clause.get_main_feature_subtype() == CSeqFeatData::eSubtype_exon {
                clause.mark_for_deletion();
            } else {
                clause.remove_unwanted_exons()?;
            }
        }
        Ok(())
    }

    pub fn remove_bioseq_precursor_rnas(&self) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.is_bioseq_precursor_rna() {
                clause.mark_for_deletion();
            }
        }
    }

    pub fn remove_uorfs(&self) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            if clause.get_main_feature_subtype() == CSeqFeatData::eSubtype_cdregion && Self::is_uorf(&clause.get_product_name()) {
                clause.mark_for_deletion();
            } else {
                clause.remove_uorfs();
            }
        }
    }

    pub fn remove_optional_mobile_elements(&self) {
        for k in 0..self.size() {
            let clause = self.clause(k);
            // CAutoDefMobileElementClause::IsOptional()
            if clause.m_Class.get() == MobileElement && matches!(&clause.get_typeword()[..], b"SINE" | b"LINE" | b"MITE") {
                clause.mark_for_deletion();
            } else {
                clause.remove_optional_mobile_elements();
            }
        }
    }

    // CAutoDefExonListClause

    /// Note - because we are grouping alt-spliced exons, we already know that the locations overlap
    fn seq_loc_intersect(&self, loc1: &CSeq_loc, loc2: &CSeq_loc) -> Result<CSeq_loc, CException> {
        let mut intersect_loc = CSeq_loc::default();
        let mut first = true;

        for loc_iter1 in CSeq_loc_CI::new(loc1, eEmpty_Skip, eOrder_Positional)?.m_Ranges {
            let strand1 = loc_iter1.m_Strand.unwrap_or(eNa_strand_unknown);
            let range1 = loc_iter1.m_Range;

            for loc_iter2 in CSeq_loc_CI::new(loc2, eEmpty_Skip, eOrder_Positional)?.m_Ranges {
                let range2 = loc_iter2.m_Range;

                let intersect_start = range1.get_from().max(range2.get_from());
                let intersect_stop = range1.get_to().min(range2.get_to());
                if intersect_start < intersect_stop {
                    let this_id = deref(loc1.get_id())?;
                    let add = CSeq_loc::from_interval(this_id, intersect_start, intersect_stop, strand1);
                    if first {
                        intersect_loc = add;
                        first = false;
                    } else {
                        intersect_loc = seq_loc_add(&intersect_loc, &add, fSort | fMerge_All, Some(self.bh().get_scope()))?;
                    }
                }
            }
        }
        Ok(intersect_loc)
    }

    /// `CAutoDefExonListClause::AddSubclause`, after that of the base class
    fn exon_list_add_subclause(&self, subclause: &TClauseRef<'a>) -> Result<(), CException> {
        let location = self.x_location();
        let sub_location = deref(subclause.get_location())?;
        let location = if self.size() == 1 {
            seq_loc_add(&location, &sub_location, fSort | fMerge_All, Some(self.bh().get_scope()))?
        } else {
            self.seq_loc_intersect(&location, &sub_location)?
        };
        self.m_ClauseLocation.replace(Some(Rc::new(location)));
        if NStr::is_blank(&self.m_GeneName.borrow()) {
            self.m_GeneName.replace(subclause.get_gene_name().clone());
        }
        if NStr::is_blank(&self.m_AlleleName.borrow()) {
            self.m_AlleleName.replace(subclause.get_allele_name().clone());
        }
        self.m_GeneIsPseudo.set(self.m_GeneIsPseudo.get() | subclause.m_GeneIsPseudo.get());
        Ok(())
    }

    /// `CAutoDefExonListClause::Label`
    fn exon_list_label(&self, suppress_allele: bool) -> Result<(), CException> {
        let size = self.size();
        let description = if size > 2 {
            STR!(&self.clause(0).get_description()[..], " through ", &self.clause(size - 1).get_description()[..])
        } else {
            let description = self.list_clauses(false, self.m_SuppressFinalAnd.get(), suppress_allele)?;
            let rest = description.strip_prefix(b"exons").or_else(|| description.strip_prefix(b"exon")).unwrap_or(&description);
            NStr::truncate_spaces(rest).to_vec()
        };
        if !NStr::is_blank(&description) {
            self.m_DescriptionChosen.set(true);
        }
        self.m_Description.replace(description);
        Ok(())
    }

    // Some misc_RNA clauses have a comment that actually lists multiple features. This function creates a list of each element in the
    // comment.

    pub(super) fn x_get_rna_misc_word_type(phrase: &[u8]) -> ERnaMiscWord {
        // find first of the recognized words to occur in the string
        kRNAMiscWords.iter().find(|x| find_str(phrase, x.1.as_bytes(), 0) != NPOS).map_or(eMiscRnaWordType_Unrecognized, |x| x.0)
    }

    pub(super) fn x_get_rna_misc_word(word_type: ERnaMiscWord) -> &'static str {
        kRNAMiscWords.iter().find(|x| x.0 == word_type).map_or("", |x| x.1)
    }

    fn x_add_one_misc_word_element(phrase: &[u8], elements: &mut Vec<string>) -> bool {
        let val = NStr::truncate_spaces(phrase);
        if Self::x_get_rna_misc_word_type(val) == eMiscRnaWordType_Unrecognized {
            elements.clear();
            false
        } else {
            elements.push(val.to_vec());
            true
        }
    }

    pub(super) fn get_misc_rna_elements(comment: &[u8]) -> Vec<string> {
        let mut elements = vec![];
        for it in NStr::split_views(comment, b",", NStr::fSplit_MergeDelimiters) {
            let pos = find_str(it, b" and ", 0);
            if pos == NPOS {
                if !Self::x_add_one_misc_word_element(it, &mut elements) {
                    break;
                }
            } else {
                if pos > 0 && !Self::x_add_one_misc_word_element(&it[..pos], &mut elements) {
                    break;
                }
                if !Self::x_add_one_misc_word_element(&it[pos + 5..], &mut elements) {
                    break;
                }
            }
        }
        elements
    }

    fn x_get_trna_intergenic_spacer_type(phrase: &[u8]) -> ETRNAIntergenicSpacerType {
        if phrase.ends_with(b" intergenic spacer") {
            eTRNAIntergenicSpacerType_Spacer
        } else if Self::parse_string(phrase, &mut string::new(), &mut string::new()) {
            eTRNAIntergenicSpacerType_Gene
        } else {
            eTRNAIntergenicSpacerType_Unrecognized
        }
    }

    fn x_trna_gene_from_product(label: &[u8]) -> &'static [u8] {
        static GENES: [(&[u8], &[u8]); 26] = [
            (b"Ala", b"trnA"),
            (b"Asx", b"trnB"),
            (b"Cys", b"trnC"),
            (b"Asp", b"trnD"),
            (b"Glu", b"trnE"),
            (b"Phe", b"trnF"),
            (b"Gly", b"trnG"),
            (b"His", b"trnH"),
            (b"Ile", b"trnI"),
            (b"Xle", b"trnJ"),
            (b"Lys", b"trnK"),
            (b"Leu", b"trnL"),
            (b"Met", b"trnM"),
            (b"Asn", b"trnN"),
            (b"Pyl", b"trnO"),
            (b"Pro", b"trnP"),
            (b"Gln", b"trnQ"),
            (b"Arg", b"trnR"),
            (b"Ser", b"trnS"),
            (b"Thr", b"trnT"),
            (b"Sec", b"trnU"),
            (b"Val", b"trnV"),
            (b"Trp", b"trnW"),
            (b"OTHER", b"trnX"),
            (b"Tyr", b"trnY"),
            (b"Glx", b"trnZ"),
        ];
        let Some(product) = label.strip_prefix(b"tRNA-") else { return b"" };
        GENES.iter().find(|x| x.0.eq_ignore_ascii_case(product)).map_or(b"", |x| x.1)
    }

    fn x_add_one_trna_intergenic_spacer_element(phrase: &[u8], elements: &mut Vec<string>) -> bool {
        let val = NStr::truncate_spaces(phrase);

        let word_type = Self::x_get_trna_intergenic_spacer_type(val);
        if word_type == eTRNAIntergenicSpacerType_Unrecognized {
            elements.clear();
            return false;
        }

        if let Some(back) = elements.last() {
            let get_gene_name = |phrase: &[u8]| {
                let (mut gene_name, mut product_name) = (string::new(), string::new());
                Self::parse_string(phrase, &mut gene_name, &mut product_name);
                if NStr::is_blank(&gene_name) {
                    gene_name = Self::x_trna_gene_from_product(&product_name).to_vec();
                }
                gene_name
            };
            let ok = if word_type == Self::x_get_trna_intergenic_spacer_type(back) {
                // element types must alternate
                false
            } else if word_type == eTRNAIntergenicSpacerType_Gene {
                // gene must match previous spacer
                back.ends_with(&STR!("-", get_gene_name(val), " intergenic spacer"))
            } else {
                // spacer must match previous gene
                val.starts_with(&STR!(get_gene_name(back), "-"))
            };
            if !ok {
                elements.clear();
                return false;
            }
        }
        elements.push(val.to_vec());
        true
    }

    pub(super) fn get_trna_intergenic_spacer_clause_phrases(comment: &[u8]) -> Vec<string> {
        let mut elements = vec![];
        for it in NStr::split_views(comment, b",", NStr::fSplit_MergeDelimiters) {
            let pos = find_str(it, b" and ", 0);
            if pos == NPOS {
                // goes on even if it failed
                Self::x_add_one_trna_intergenic_spacer_element(it, &mut elements);
            } else {
                if pos > 0 && !Self::x_add_one_trna_intergenic_spacer_element(&it[..pos], &mut elements) {
                    break;
                }
                if !Self::x_add_one_trna_intergenic_spacer_element(&it[pos + 5..], &mut elements) {
                    break;
                }
            }
        }
        elements
    }

    fn is_valid_feature_clause_phrase(phrase: &[u8]) -> bool {
        matches!(phrase, b"control region" | b"D-loop")
            || Self::parse_string(phrase, &mut string::new(), &mut string::new())
            || Self::x_get_rna_misc_word_type(phrase) != eMiscRnaWordType_Unrecognized
    }

    pub(super) fn get_feature_clause_phrases(comment: &[u8]) -> Vec<string> {
        let mut phrases = vec![];
        let comment = comment.strip_prefix(b"contains ").unwrap_or(comment);
        for it in NStr::split_views(comment, b",", 0) {
            let mut phrase = NStr::truncate_spaces(it);
            phrase = phrase.strip_prefix(b"and ").unwrap_or(phrase);
            let pos = find_str(phrase, b" and ", 0);
            let parts = if pos != NPOS { vec![&phrase[..pos], &phrase[pos + 5..]] } else { vec![phrase] };
            if !parts.iter().all(|x| Self::is_valid_feature_clause_phrase(x)) {
                return vec![];
            }
            phrases.extend(parts.iter().map(|x| x.to_vec()));
        }
        phrases
    }

    pub(super) fn clause_from_phrase(
        phrase: &[u8],
        bh: &CBioseq_Handle,
        cf: &'a CSeq_feat,
        mapped_loc: &CSeq_loc,
        first: bool,
        last: bool,
        opts: &'a CAutoDefOptions,
    ) -> Result<Option<TClauseRef<'a>>, CException> {
        if matches!(phrase, b"control region" | b"D-loop") {
            // create a clause of the appropriate type
            let other = Self::new_parsed(bh, cf, mapped_loc, first, last, opts)?;
            other.set_typeword(phrase);
            other.m_ShowTypewordFirst.set(false);
            Ok(Some(Rc::new(other)))
        } else if Self::x_get_rna_misc_word_type(phrase) != eMiscRnaWordType_Unrecognized {
            let new_clause = Self::new_parsed(bh, cf, mapped_loc, first, last, opts)?;
            new_clause.set_misc_rna_word(phrase)?;
            Ok(Some(Rc::new(new_clause)))
        } else {
            Self::s_trna_clause_from_note(bh, cf, mapped_loc, phrase, first, last, opts)
        }
    }
}
