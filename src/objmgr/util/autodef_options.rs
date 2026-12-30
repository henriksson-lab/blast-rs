//! objmgr/util/autodef_options: options for automatic definition lines, as a user object has them.
//!
//! Left out, as BLAST never calls them: `MakeUserObject` with all that makes its fields, the names of values, and the methods
//! that set single options.
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seqfeat::*;
use crate::objects::*;

/// `CAutoDefOptions::EOptionFieldType`
pub type TFieldType = usize;

macro_rules! FIELD_TYPES {
    ($($name:ident = $value:literal,)*) => {
        impl CAutoDefOptions {
            $(pub const $name: TFieldType = $value;)*
        }
    };
}

FIELD_TYPES! {
    eOptionFieldType_Unknown = 0,
    eOptionFieldType_MaxMods = 1,
    eOptionFieldType_UseLabels = 2,
    eOptionFieldType_AllowModAtEndOfTaxname = 3,
    eOptionFieldType_LeaveParenthetical = 4,
    eOptionFieldType_DoNotApplyToSp = 5,
    eOptionFieldType_DoNotApplyToNr = 6,
    eOptionFieldType_DoNotApplyToCf = 7,
    eOptionFieldType_DoNotApplyToAff = 8,
    eOptionFieldType_IncludeCountryText = 9,
    eOptionFieldType_KeepAfterSemicolon = 10,
    eOptionFieldType_HIVRule = 11,
    eOptionFieldType_FeatureListType = 12,
    eOptionFieldType_MiscFeatRule = 13,
    eOptionFieldType_ProductFlag = 14,
    eOptionFieldType_NuclearCopyFlag = 15,
    eOptionFieldType_SpecifyNuclearProduct = 16,
    eOptionFieldType_AltSpliceFlag = 17,
    eOptionFieldType_SuppressLocusTags = 18,
    eOptionFieldType_SuppressAlleles = 19,
    eOptionFieldType_GeneClusterOppStrand = 20,
    eOptionFieldType_SuppressFeatureAltSplice = 21,
    eOptionFieldType_SuppressMobileElementSubfeatures = 22,
    eOptionFieldType_KeepExons = 23,
    eOptionFieldType_KeepIntrons = 24,
    eOptionFieldType_UseFakePromoters = 25,
    eOptionFieldType_KeepRegulatoryFeatures = 26,
    eOptionFieldType_KeepLTRs = 27,
    eOptionFieldType_Keep3UTRs = 28,
    eOptionFieldType_Keep5UTRs = 29,
    eOptionFieldType_KeepuORFs = 30,
    eOptionFieldType_KeepMobileElements = 31,
    eOptionFieldType_KeepPrecursorRNA = 32,
    eOptionFieldType_KeepRepeatRegion = 33,
    eOptionFieldType_KeepMiscRecomb = 34,
    eOptionFieldType_UseNcRNAComment = 35,
    eOptionFieldType_SuppressedFeatures = 36,
    eOptionFieldType_ModifierList = 37,
    eOptionFieldType_TargetedLocusName = 38,
    eOptionFieldType_SuppressMiscFeatureSubfeatures = 39,
    eOptionFieldType_CustomFeatureClause = 40,
    eOptionFieldMax = 41,
}

/// `CAutoDefOptions::EFeatureListType`
pub type TFeatureListType = u32;
/// `CAutoDefOptions::EMiscFeatRule`
pub type TMiscFeatRule = u32;
/// `CAutoDefOptions::EHIVCloneIsolateRule`
pub type THIVRule = u32;

pub struct CAutoDefOptions {
    m_BooleanFlags: [bool; Self::eOptionFieldMax],
    m_MaxMods: i32,
    m_HIVRule: THIVRule,
    m_FeatureListType: TFeatureListType,
    m_MiscFeatRule: TMiscFeatRule,
    m_ProductFlag: CBioSource_EGenome,
    m_NuclearCopyFlag: CBioSource_EGenome,
    m_SuppressedFeatureSubtypes: Vec<CSeqFeatData_ESubtype>,
    m_TargetedLocusName: string,
    m_CustomFeatureClause: string,

    m_OrgMods: Vec<COrgMod_ESubtype>,
    m_SubSources: Vec<CSubSource_ESubtype>,
}

type TNameValPair<T> = (&'static str, T);

static sc_FieldTypes: [TNameValPair<TFieldType>; 40] = [
    ("AllowModAtEndOfTaxname", CAutoDefOptions::eOptionFieldType_AllowModAtEndOfTaxname),
    ("AltSpliceFlag", CAutoDefOptions::eOptionFieldType_AltSpliceFlag),
    ("CustomFeatureClause", CAutoDefOptions::eOptionFieldType_CustomFeatureClause),
    ("DoNotApplyToAff", CAutoDefOptions::eOptionFieldType_DoNotApplyToAff),
    ("DoNotApplyToCf", CAutoDefOptions::eOptionFieldType_DoNotApplyToCf),
    ("DoNotApplyToNr", CAutoDefOptions::eOptionFieldType_DoNotApplyToNr),
    ("DoNotApplyToSp", CAutoDefOptions::eOptionFieldType_DoNotApplyToSp),
    ("FeatureListType", CAutoDefOptions::eOptionFieldType_FeatureListType),
    ("GeneClusterOppStrand", CAutoDefOptions::eOptionFieldType_GeneClusterOppStrand),
    ("HIVRule", CAutoDefOptions::eOptionFieldType_HIVRule),
    ("IncludeCountryText", CAutoDefOptions::eOptionFieldType_IncludeCountryText),
    ("Keep3UTRs", CAutoDefOptions::eOptionFieldType_Keep3UTRs),
    ("Keep5UTRs", CAutoDefOptions::eOptionFieldType_Keep5UTRs),
    ("KeepAfterSemicolon", CAutoDefOptions::eOptionFieldType_KeepAfterSemicolon),
    ("KeepExons", CAutoDefOptions::eOptionFieldType_KeepExons),
    ("KeepIntrons", CAutoDefOptions::eOptionFieldType_KeepIntrons),
    ("KeepLTRs", CAutoDefOptions::eOptionFieldType_KeepLTRs),
    ("KeepMiscRecomb", CAutoDefOptions::eOptionFieldType_KeepMiscRecomb),
    ("KeepMobileElements", CAutoDefOptions::eOptionFieldType_KeepMobileElements),
    ("KeepPrecursorRNA", CAutoDefOptions::eOptionFieldType_KeepPrecursorRNA),
    ("KeepRegulatoryFeatures", CAutoDefOptions::eOptionFieldType_KeepRegulatoryFeatures),
    ("KeepRepeatRegion", CAutoDefOptions::eOptionFieldType_KeepRepeatRegion),
    ("KeepuORFs", CAutoDefOptions::eOptionFieldType_KeepuORFs),
    ("LeaveParenthetical", CAutoDefOptions::eOptionFieldType_LeaveParenthetical),
    ("MaxMods", CAutoDefOptions::eOptionFieldType_MaxMods),
    ("MiscFeatRule", CAutoDefOptions::eOptionFieldType_MiscFeatRule),
    ("ModifierList", CAutoDefOptions::eOptionFieldType_ModifierList),
    ("NuclearCopyFlag", CAutoDefOptions::eOptionFieldType_NuclearCopyFlag),
    ("ProductFlag", CAutoDefOptions::eOptionFieldType_ProductFlag),
    ("SpecifyNuclearProduct", CAutoDefOptions::eOptionFieldType_SpecifyNuclearProduct),
    ("SuppressAlleles", CAutoDefOptions::eOptionFieldType_SuppressAlleles),
    ("SuppressedFeatures", CAutoDefOptions::eOptionFieldType_SuppressedFeatures),
    ("SuppressFeatureAltSplice", CAutoDefOptions::eOptionFieldType_SuppressFeatureAltSplice),
    ("SuppressLocusTags", CAutoDefOptions::eOptionFieldType_SuppressLocusTags),
    ("SuppressMiscFeatureSubfeatures", CAutoDefOptions::eOptionFieldType_SuppressMiscFeatureSubfeatures),
    ("SuppressMobileElementSubfeatures", CAutoDefOptions::eOptionFieldType_SuppressMobileElementSubfeatures),
    ("Targeted Locus Name", CAutoDefOptions::eOptionFieldType_TargetedLocusName),
    ("UseFakePromoters", CAutoDefOptions::eOptionFieldType_UseFakePromoters),
    ("UseLabels", CAutoDefOptions::eOptionFieldType_UseLabels),
    ("UseNcRNAComment", CAutoDefOptions::eOptionFieldType_UseNcRNAComment),
];

static sc_FeatureListTypeStr: [TNameValPair<u32>; 7] = [
    ("Complete Genome", CAutoDefOptions::eCompleteGenome),
    ("Complete Sequence", CAutoDefOptions::eCompleteSequence),
    ("List All Features", CAutoDefOptions::eListAllFeatures),
    ("Partial Genome", CAutoDefOptions::ePartialGenome),
    ("Partial Sequence", CAutoDefOptions::ePartialSequence),
    ("Sequence", CAutoDefOptions::eSequence),
    ("Whole Genome Shotgun Sequence", CAutoDefOptions::eWholeGenomeShotgunSequence),
];

static sc_MiscFeatRuleStr: [TNameValPair<u32>; 3] = [
    ("CommentFeat", CAutoDefOptions::eCommentFeat),
    ("Delete", CAutoDefOptions::eDelete),
    ("NoncodingProductFeat", CAutoDefOptions::eNoncodingProductFeat),
];

static sc_HIVRuleStr: [TNameValPair<u32>; 3] = [
    ("PreferClone", CAutoDefOptions::ePreferClone),
    ("PreferIsolate", CAutoDefOptions::ePreferIsolate),
    ("WantBoth", CAutoDefOptions::eWantBoth),
];

fn s_find<T: Copy>(map: &[TNameValPair<T>], value: &[u8], default: T) -> T {
    map.iter().find(|it| it.0.as_bytes().eq_ignore_ascii_case(value)).map_or(default, |it| it.1)
}

macro_rules! AUTODEFBOOLFIELD {
    ($($get:ident $field:ident,)*) => {
        $(pub fn $get(&self) -> bool {
            self.m_BooleanFlags[Self::$field]
        })*
    };
}

impl Default for CAutoDefOptions {
    fn default() -> Self {
        // x_Reset
        let mut m_BooleanFlags = [false; Self::eOptionFieldMax];
        m_BooleanFlags[Self::eOptionFieldType_SpecifyNuclearProduct] = true;
        CAutoDefOptions {
            m_BooleanFlags,
            m_MaxMods: -99,
            m_HIVRule: Self::eWantBoth,
            m_FeatureListType: Self::eListAllFeatures,
            m_MiscFeatRule: Self::eNoncodingProductFeat,
            m_ProductFlag: CBioSource::eGenome_unknown,
            m_NuclearCopyFlag: CBioSource::eGenome_unknown,
            m_SuppressedFeatureSubtypes: vec![],
            m_TargetedLocusName: string::new(),
            m_CustomFeatureClause: string::new(),
            m_OrgMods: vec![],
            m_SubSources: vec![],
        }
    }
}

impl CAutoDefOptions {
    pub const eListAllFeatures: TFeatureListType = 0;
    pub const eCompleteSequence: TFeatureListType = 1;
    pub const eCompleteGenome: TFeatureListType = 2;
    pub const ePartialSequence: TFeatureListType = 3;
    pub const ePartialGenome: TFeatureListType = 4;
    pub const eSequence: TFeatureListType = 5;
    pub const eWholeGenomeShotgunSequence: TFeatureListType = 6;

    pub const eDelete: TMiscFeatRule = 0;
    pub const eNoncodingProductFeat: TMiscFeatRule = 1;
    pub const eCommentFeat: TMiscFeatRule = 2;

    pub const ePreferClone: THIVRule = 0;
    pub const ePreferIsolate: THIVRule = 1;
    pub const eWantBoth: THIVRule = 2;

    pub fn init_from_user_object(&mut self, obj: &CUser_object) -> Result<(), CException> {
        *self = Self::default();
        self.m_BooleanFlags[Self::eOptionFieldType_SpecifyNuclearProduct] = false;
        for it in &obj.data {
            let label = it.label.get_str()?;
            let mut field_type = s_find(&sc_FieldTypes, label, Self::eOptionFieldType_Unknown);
            if field_type == Self::eOptionFieldType_Unknown && NStr::equal_nocase(label, b"KeepPromoters") {
                field_type = Self::eOptionFieldType_KeepRegulatoryFeatures;
            }
            if field_type == Self::eOptionFieldType_Unknown {
                continue;
            }
            // A value of another type is ignored
            let str = if let CUser_field_C_Data::e_Str(str) = &it.data { Some(str) } else { None };
            match field_type {
                Self::eOptionFieldType_ProductFlag => {
                    if let Some(str) = str {
                        self.m_ProductFlag = CBioSource::get_genome_by_organelle(str);
                        self.m_NuclearCopyFlag = CBioSource::eGenome_unknown;
                        self.m_BooleanFlags[Self::eOptionFieldType_SpecifyNuclearProduct] = false;
                    }
                }
                Self::eOptionFieldType_NuclearCopyFlag => {
                    if let Some(str) = str {
                        self.m_NuclearCopyFlag = CBioSource::get_genome_by_organelle(str);
                        self.m_ProductFlag = CBioSource::eGenome_unknown;
                        self.m_BooleanFlags[Self::eOptionFieldType_SpecifyNuclearProduct] = false;
                    }
                }
                Self::eOptionFieldType_FeatureListType => {
                    if let Some(str) = str {
                        self.m_FeatureListType = s_find(&sc_FeatureListTypeStr, str, Self::eListAllFeatures);
                    }
                }
                Self::eOptionFieldType_MiscFeatRule => {
                    if let Some(str) = str {
                        self.m_MiscFeatRule = s_find(&sc_MiscFeatRuleStr, str, Self::eNoncodingProductFeat);
                    }
                }
                Self::eOptionFieldType_HIVRule => {
                    if let Some(str) = str {
                        self.m_HIVRule = s_find(&sc_HIVRuleStr, str, Self::eWantBoth);
                    }
                }
                Self::eOptionFieldType_SuppressedFeatures => self.x_set_suppressed_features(it),
                Self::eOptionFieldType_MaxMods => {
                    if let CUser_field_C_Data::e_Int(int) = &it.data {
                        self.m_MaxMods = *int;
                    }
                }
                Self::eOptionFieldType_ModifierList => {
                    // Subtypes before the first unknown one are kept
                    let _ = self.x_set_modifier_list(it);
                }
                Self::eOptionFieldType_TargetedLocusName => {
                    if let Some(str) = str {
                        self.m_TargetedLocusName = str.clone();
                    }
                }
                Self::eOptionFieldType_CustomFeatureClause => {
                    if let Some(str) = str {
                        self.m_CustomFeatureClause = str.clone();
                    }
                }
                // x_IsBoolean, also for SpecifyNuclearProduct
                _ => {
                    if let CUser_field_C_Data::e_Bool(true) = it.data {
                        self.m_BooleanFlags[field_type] = true;
                    }
                }
            }
        }
        Ok(())
    }

    fn x_set_suppressed_features(&mut self, field: &CUser_field) {
        self.m_SuppressedFeatureSubtypes.clear();
        match &field.data {
            CUser_field_C_Data::e_Str(str) if NStr::equal_nocase(str, b"All") => self.m_SuppressedFeatureSubtypes.push(CSeqFeatData::eSubtype_any),
            CUser_field_C_Data::e_Strs(strs) => {
                let vals = strs.iter().map(|v| CSeqFeatData::subtype_name_to_value(v));
                self.m_SuppressedFeatureSubtypes.extend(vals.filter(|val| *val != CSeqFeatData::eSubtype_bad));
            }
            _ => {}
        }
    }

    fn x_set_modifier_list(&mut self, field: &CUser_field) -> Result<(), CException> {
        self.m_OrgMods.clear();
        self.m_SubSources.clear();
        let CUser_field_C_Data::e_Fields(fields) = &field.data else { return Ok(()) };
        for it in fields {
            if let (CObject_id::e_Str(label), CUser_field_C_Data::e_Strs(strs)) = (&it.label, &it.data) {
                if NStr::equal_nocase(label, b"SubSources") {
                    for s in strs {
                        self.m_SubSources.push(CSubSource::get_subtype_value(s)?);
                    }
                } else if NStr::equal_nocase(label, b"OrgMods") {
                    for s in strs {
                        self.m_OrgMods.push(COrgMod::get_subtype_value(s)?);
                    }
                }
            }
        }
        Ok(())
    }

    pub fn is_feature_suppressed(&self, subtype: CSeqFeatData_ESubtype) -> bool {
        self.m_SuppressedFeatureSubtypes.iter().any(|it| subtype == *it || *it == CSeqFeatData::eSubtype_any)
    }

    pub fn are_any_features_suppressed(&self) -> bool {
        !self.m_SuppressedFeatureSubtypes.is_empty()
    }

    pub fn get_feature_list_type(&self) -> TFeatureListType {
        self.m_FeatureListType
    }

    pub fn get_misc_feat_rule(&self) -> TMiscFeatRule {
        self.m_MiscFeatRule
    }

    pub fn get_hiv_rule(&self) -> THIVRule {
        self.m_HIVRule
    }

    pub fn get_product_flag(&self) -> CBioSource_EGenome {
        self.m_ProductFlag
    }

    pub fn get_nuclear_copy_flag(&self) -> CBioSource_EGenome {
        self.m_NuclearCopyFlag
    }

    pub fn get_max_mods(&self) -> i32 {
        self.m_MaxMods
    }

    pub fn get_org_mods(&self) -> &[COrgMod_ESubtype] {
        &self.m_OrgMods
    }

    pub fn get_sub_sources(&self) -> &[CSubSource_ESubtype] {
        &self.m_SubSources
    }

    pub fn get_targeted_locus_name(&self) -> &string {
        &self.m_TargetedLocusName
    }

    pub fn get_custom_feature_clause(&self) -> &string {
        &self.m_CustomFeatureClause
    }

    pub fn set_boolean_flag(&mut self, field_type: TFieldType, val: bool) {
        self.m_BooleanFlags[field_type] = val;
    }

    pub fn set_max_mods(&mut self, max_mods: i32) {
        self.m_MaxMods = max_mods;
    }

    pub fn set_hiv_rule(&mut self, rule: THIVRule) {
        self.m_HIVRule = rule;
    }

    pub fn add_org_mod(&mut self, subtype: COrgMod_ESubtype) {
        self.m_OrgMods.push(subtype);
    }

    pub fn add_sub_source(&mut self, subtype: CSubSource_ESubtype) {
        self.m_SubSources.push(subtype);
    }

    AUTODEFBOOLFIELD! {
        get_use_fake_promoters eOptionFieldType_UseFakePromoters,
        get_specify_nuclear_product eOptionFieldType_SpecifyNuclearProduct,
        get_use_labels eOptionFieldType_UseLabels,
        get_leave_parenthetical eOptionFieldType_LeaveParenthetical,
        get_allow_mod_at_end_of_taxname eOptionFieldType_AllowModAtEndOfTaxname,
        get_do_not_apply_to_sp eOptionFieldType_DoNotApplyToSp,
        get_do_not_apply_to_nr eOptionFieldType_DoNotApplyToNr,
        get_do_not_apply_to_cf eOptionFieldType_DoNotApplyToCf,
        get_do_not_apply_to_aff eOptionFieldType_DoNotApplyToAff,
        get_include_country_text eOptionFieldType_IncludeCountryText,
        get_keep_after_semicolon eOptionFieldType_KeepAfterSemicolon,
        get_alt_splice_flag eOptionFieldType_AltSpliceFlag,
        get_suppress_locus_tags eOptionFieldType_SuppressLocusTags,
        get_suppress_alleles eOptionFieldType_SuppressAlleles,
        get_gene_cluster_opp_strand eOptionFieldType_GeneClusterOppStrand,
        get_suppress_feature_alt_splice eOptionFieldType_SuppressFeatureAltSplice,
        get_suppress_mobile_element_subfeatures eOptionFieldType_SuppressMobileElementSubfeatures,
        get_keep_exons eOptionFieldType_KeepExons,
        get_keep_introns eOptionFieldType_KeepIntrons,
        get_keep_regulatory_features eOptionFieldType_KeepRegulatoryFeatures,
        get_keep_lt_rs eOptionFieldType_KeepLTRs,
        get_keep3_ut_rs eOptionFieldType_Keep3UTRs,
        get_keep5_ut_rs eOptionFieldType_Keep5UTRs,
        get_keepu_or_fs eOptionFieldType_KeepuORFs,
        get_keep_mobile_elements eOptionFieldType_KeepMobileElements,
        get_keep_precursor_rna eOptionFieldType_KeepPrecursorRNA,
        get_keep_repeat_region eOptionFieldType_KeepRepeatRegion,
        get_keep_misc_recomb eOptionFieldType_KeepMiscRecomb,
        get_use_nc_rna_comment eOptionFieldType_UseNcRNAComment,
        get_suppress_misc_feature_subfeatures eOptionFieldType_SuppressMiscFeatureSubfeatures,
    }
}
