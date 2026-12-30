//! objects/blast/names: names and types of the options in the BLAST4 protocol.
use super::*;
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::scoremat::CPssmWithParameters;
use std::collections::BTreeMap;
use std::sync::Mutex;

/// Index into the static (const) map, used by CBlast4Field to obtain the option name and type.
pub type EBlastOptIdx = i32;
pub const eBlastOpt_Program: EBlastOptIdx = 100;
pub const eBlastOpt_WordThreshold: EBlastOptIdx = 101;
pub const eBlastOpt_LookupTableType: EBlastOptIdx = 102;
pub const eBlastOpt_WordSize: EBlastOptIdx = 103;
pub const eBlastOpt_AlphabetSize: EBlastOptIdx = 104;
pub const eBlastOpt_MBTemplateLength: EBlastOptIdx = 105;
pub const eBlastOpt_MBTemplateType: EBlastOptIdx = 106;
pub const eBlastOpt_FilterString: EBlastOptIdx = 107;
pub const eBlastOpt_MaskAtHash: EBlastOptIdx = 108;
pub const eBlastOpt_DustFiltering: EBlastOptIdx = 109;
pub const eBlastOpt_DustFilteringLevel: EBlastOptIdx = 110;
pub const eBlastOpt_DustFilteringWindow: EBlastOptIdx = 111;
pub const eBlastOpt_DustFilteringLinker: EBlastOptIdx = 112;
pub const eBlastOpt_SegFiltering: EBlastOptIdx = 113;
pub const eBlastOpt_SegFilteringWindow: EBlastOptIdx = 114;
pub const eBlastOpt_SegFilteringLocut: EBlastOptIdx = 115;
pub const eBlastOpt_SegFilteringHicut: EBlastOptIdx = 116;
pub const eBlastOpt_RepeatFiltering: EBlastOptIdx = 117;
pub const eBlastOpt_RepeatFilteringDB: EBlastOptIdx = 118;
pub const eBlastOpt_StrandOption: EBlastOptIdx = 119;
pub const eBlastOpt_QueryGeneticCode: EBlastOptIdx = 120;
pub const eBlastOpt_WindowSize: EBlastOptIdx = 121;
pub const eBlastOpt_SeedContainerType: EBlastOptIdx = 122;
pub const eBlastOpt_SeedExtensionMethod: EBlastOptIdx = 123;
pub const eBlastOpt_XDropoff: EBlastOptIdx = 124;
pub const eBlastOpt_GapXDropoff: EBlastOptIdx = 125;
pub const eBlastOpt_GapXDropoffFinal: EBlastOptIdx = 126;
pub const eBlastOpt_GapTrigger: EBlastOptIdx = 127;
pub const eBlastOpt_GapExtnAlgorithm: EBlastOptIdx = 128;
pub const eBlastOpt_HitlistSize: EBlastOptIdx = 129;
pub const eBlastOpt_MaxNumHspPerSequence: EBlastOptIdx = 130;
pub const eBlastOpt_MaxHspsPerSubject: EBlastOptIdx = 131;
pub const eBlastOpt_CullingLimit: EBlastOptIdx = 132;
pub const eBlastOpt_EvalueThreshold: EBlastOptIdx = 133;
pub const eBlastOpt_CutoffScore: EBlastOptIdx = 134;
pub const eBlastOpt_PercentIdentity: EBlastOptIdx = 135;
pub const eBlastOpt_QueryCovHspPerc: EBlastOptIdx = 136;
pub const eBlastOpt_SumStatisticsMode: EBlastOptIdx = 137;
pub const eBlastOpt_LongestIntronLength: EBlastOptIdx = 138;
pub const eBlastOpt_GappedMode: EBlastOptIdx = 139;
pub const eBlastOpt_ComplexityAdjMode: EBlastOptIdx = 140;
pub const eBlastOpt_MaskLevel: EBlastOptIdx = 141;
pub const eBlastOpt_MatrixName: EBlastOptIdx = 142;
pub const eBlastOpt_MatrixPath: EBlastOptIdx = 143;
pub const eBlastOpt_MatchReward: EBlastOptIdx = 144;
pub const eBlastOpt_MismatchPenalty: EBlastOptIdx = 145;
pub const eBlastOpt_GapOpeningCost: EBlastOptIdx = 146;
pub const eBlastOpt_GapExtensionCost: EBlastOptIdx = 147;
pub const eBlastOpt_FrameShiftPenalty: EBlastOptIdx = 148;
pub const eBlastOpt_OutOfFrameMode: EBlastOptIdx = 149;
pub const eBlastOpt_DbLength: EBlastOptIdx = 150;
pub const eBlastOpt_DbSeqNum: EBlastOptIdx = 151;
pub const eBlastOpt_EffectiveSearchSpace: EBlastOptIdx = 152;
pub const eBlastOpt_DbGeneticCode: EBlastOptIdx = 153;
pub const eBlastOpt_PHIPattern: EBlastOptIdx = 154;
pub const eBlastOpt_InclusionThreshold: EBlastOptIdx = 155;
pub const eBlastOpt_PseudoCount: EBlastOptIdx = 156;
pub const eBlastOpt_GapTracebackAlgorithm: EBlastOptIdx = 157;
pub const eBlastOpt_CompositionBasedStats: EBlastOptIdx = 158;
pub const eBlastOpt_SmithWatermanMode: EBlastOptIdx = 159;
pub const eBlastOpt_UnifiedP: EBlastOptIdx = 160;
pub const eBlastOpt_WindowMaskerDatabase: EBlastOptIdx = 161;
pub const eBlastOpt_WindowMaskerTaxId: EBlastOptIdx = 162;
pub const eBlastOpt_ForceMbIndex: EBlastOptIdx = 163;
pub const eBlastOpt_MbIndexName: EBlastOptIdx = 164;
pub const eBlastOpt_BestHitScoreEdge: EBlastOptIdx = 165;
pub const eBlastOpt_BestHitOverhang: EBlastOptIdx = 166;
pub const eBlastOpt_IgnoreMsaMaster: EBlastOptIdx = 167;
pub const eBlastOpt_DomainInclusionThreshold: EBlastOptIdx = 168;
pub const eBlastOpt_Culling: EBlastOptIdx = 169;
pub const eBlastOpt_SubjectBestHit: EBlastOptIdx = 170;
pub const eBlastOpt_EntrezQuery: EBlastOptIdx = 171;
pub const eBlastOpt_FinalDbSeq: EBlastOptIdx = 172;
pub const eBlastOpt_FirstDbSeq: EBlastOptIdx = 173;
pub const eBlastOpt_GiList: EBlastOptIdx = 174;
pub const eBlastOpt_DbFilteringAlgorithmId: EBlastOptIdx = 175;
pub const eBlastOpt_DbFilteringAlgorithmKey: EBlastOptIdx = 176;
pub const eBlastOpt_SubjectMaskingType: EBlastOptIdx = 177;
pub const eBlastOpt_HspRangeMax: EBlastOptIdx = 178;
pub const eBlastOpt_LCaseMask: EBlastOptIdx = 179;
pub const eBlastOpt_MatrixTable: EBlastOptIdx = 180;
pub const eBlastOpt_NegativeGiList: EBlastOptIdx = 181;
pub const eBlastOpt_RequiredEnd: EBlastOptIdx = 182;
pub const eBlastOpt_RequiredStart: EBlastOptIdx = 183;
pub const eBlastOpt_UseRealDbSize: EBlastOptIdx = 184;
pub const eBlastOpt_TaxidList: EBlastOptIdx = 185;
pub const eBlastOpt_NegativeTaxidList: EBlastOptIdx = 186;
pub const eBlastOpt_Web_BlastSpecialPage: EBlastOptIdx = 187;
pub const eBlastOpt_Web_EntrezQuery: EBlastOptIdx = 188;
pub const eBlastOpt_Web_JobTitle: EBlastOptIdx = 189;
pub const eBlastOpt_Web_NewWindow: EBlastOptIdx = 190;
pub const eBlastOpt_Web_OrganismName: EBlastOptIdx = 191;
pub const eBlastOpt_Web_RunPsiBlast: EBlastOptIdx = 192;
pub const eBlastOpt_Web_ShortQueryAdjust: EBlastOptIdx = 193;
pub const eBlastOpt_Web_StepNumber: EBlastOptIdx = 194;
pub const eBlastOpt_Web_DBInput: EBlastOptIdx = 195;
pub const eBlastOpt_Web_DBGroup: EBlastOptIdx = 196;
pub const eBlastOpt_Web_DBSubgroupName: EBlastOptIdx = 197;
pub const eBlastOpt_Web_DBSubgroup: EBlastOptIdx = 198;
pub const eBlastOpt_Web_ExclModels: EBlastOptIdx = 199;
pub const eBlastOpt_Web_ExclSeqUncult: EBlastOptIdx = 200;
pub const eBlastOpt_MaxValue: EBlastOptIdx = 201;

/// Defines values for match in options.
#[derive(Debug, Clone)]
pub struct CBlast4Field {
    m_Name: string,
    m_Type: CBlast4_value_E_Choice,
}

static m_Fields: Mutex<BTreeMap<EBlastOptIdx, &'static CBlast4Field>> = Mutex::new(BTreeMap::new());

/// The table in `CBlast4Field::Get`.
fn s_new_field(opt: EBlastOptIdx) -> CBlast4Field {
    match opt {
        eBlastOpt_WordThreshold => CBlast4Field::new("WordThreshold", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_WordSize => CBlast4Field::new("WordSize", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_MBTemplateLength => CBlast4Field::new("MBTemplateLength", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_MBTemplateType => CBlast4Field::new("MBTemplateType", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_FilterString => CBlast4Field::new("FilterString", CBlast4_value_E_Choice::e_String),
        eBlastOpt_MaskAtHash => CBlast4Field::new("MaskAtHash", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_DustFiltering => CBlast4Field::new("DustFiltering", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_DustFilteringLevel => CBlast4Field::new("DustFilteringLevel", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_DustFilteringWindow => CBlast4Field::new("DustFilteringWindow", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_DustFilteringLinker => CBlast4Field::new("DustFilteringLinker", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_SegFiltering => CBlast4Field::new("SegFiltering", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_SegFilteringWindow => CBlast4Field::new("SegFilteringWindow", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_SegFilteringLocut => CBlast4Field::new("SegFilteringLocut", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_SegFilteringHicut => CBlast4Field::new("SegFilteringHicut", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_RepeatFiltering => CBlast4Field::new("RepeatFiltering", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_RepeatFilteringDB => CBlast4Field::new("RepeatFilteringDB", CBlast4_value_E_Choice::e_String),
        eBlastOpt_StrandOption => CBlast4Field::new("StrandOption", CBlast4_value_E_Choice::e_Strand_type),
        eBlastOpt_QueryGeneticCode => CBlast4Field::new("QueryGeneticCode", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_WindowSize => CBlast4Field::new("WindowSize", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GapXDropoff => CBlast4Field::new("GapXDropoff", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_GapXDropoffFinal => CBlast4Field::new("GapXDropoffFinal", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_GapTrigger => CBlast4Field::new("GapTrigger", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_GapExtnAlgorithm => CBlast4Field::new("GapExtnAlgorithm", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_HitlistSize => CBlast4Field::new("HitlistSize", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_CullingLimit => CBlast4Field::new("Culling", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_EvalueThreshold => CBlast4Field::new("EvalueThreshold", CBlast4_value_E_Choice::e_Cutoff),
        eBlastOpt_CutoffScore => CBlast4Field::new("CutoffScore", CBlast4_value_E_Choice::e_Cutoff),
        eBlastOpt_PercentIdentity => CBlast4Field::new("PercentIdentity", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_QueryCovHspPerc => CBlast4Field::new("QueryCovHspPerc", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_MaxHspsPerSubject => CBlast4Field::new("MaxHspsPerSubject", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_SumStatisticsMode => CBlast4Field::new("SumStatistics", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_LongestIntronLength => CBlast4Field::new("LongestIntronLength", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GappedMode => CBlast4Field::new("UngappedMode", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_ComplexityAdjMode => CBlast4Field::new("ComplexityAdjustMode", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_MaskLevel => CBlast4Field::new("MaskLevel", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_MatrixName => CBlast4Field::new("MatrixName", CBlast4_value_E_Choice::e_String),
        eBlastOpt_MatchReward => CBlast4Field::new("MatchReward", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_MismatchPenalty => CBlast4Field::new("MismatchPenalty", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GapOpeningCost => CBlast4Field::new("GapOpeningCost", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GapExtensionCost => CBlast4Field::new("GapExtensionCost", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_OutOfFrameMode => CBlast4Field::new("OutOfFrameMode", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_DbLength => CBlast4Field::new("DbLength", CBlast4_value_E_Choice::e_Big_integer),
        eBlastOpt_EffectiveSearchSpace => CBlast4Field::new("EffectiveSearchSpace", CBlast4_value_E_Choice::e_Big_integer),
        eBlastOpt_DbGeneticCode => CBlast4Field::new("DbGeneticCode", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_PHIPattern => CBlast4Field::new("PHIPattern", CBlast4_value_E_Choice::e_String),
        eBlastOpt_InclusionThreshold => CBlast4Field::new("InclusionThreshold", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_PseudoCount => CBlast4Field::new("PseudoCountWeight", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GapTracebackAlgorithm => CBlast4Field::new("GapTracebackAlgorithm", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_CompositionBasedStats => CBlast4Field::new("CompositionBasedStats", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_SmithWatermanMode => CBlast4Field::new("SmithWatermanMode", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_UnifiedP => CBlast4Field::new("UnifiedP", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_WindowMaskerDatabase => CBlast4Field::new("WindowMaskerDatabase", CBlast4_value_E_Choice::e_String),
        eBlastOpt_WindowMaskerTaxId => CBlast4Field::new("WindowMaskerTaxId", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_ForceMbIndex => CBlast4Field::new("ForceMbIndex", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_MbIndexName => CBlast4Field::new("MbIndexName", CBlast4_value_E_Choice::e_String),
        eBlastOpt_BestHitScoreEdge => CBlast4Field::new("BestHitScoreEdge", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_BestHitOverhang => CBlast4Field::new("BestHitOverhang", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_SubjectBestHit => CBlast4Field::new("UseSubjectBestHit", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_IgnoreMsaMaster => CBlast4Field::new("IgnoreMsaMaster", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_DomainInclusionThreshold => CBlast4Field::new("DomainInclusionThreshold", CBlast4_value_E_Choice::e_Real),
        eBlastOpt_Culling => CBlast4Field::new("Culling", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_EntrezQuery => CBlast4Field::new("EntrezQuery", CBlast4_value_E_Choice::e_String),
        eBlastOpt_FinalDbSeq => CBlast4Field::new("FinalDbSeq", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_FirstDbSeq => CBlast4Field::new("FirstDbSeq", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_GiList => CBlast4Field::new("GiList", CBlast4_value_E_Choice::e_Integer_list),
        eBlastOpt_DbFilteringAlgorithmId => CBlast4Field::new("DbFilteringAlgorithmId", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_DbFilteringAlgorithmKey => CBlast4Field::new("DbFilteringAlgorithmKey", CBlast4_value_E_Choice::e_String),
        eBlastOpt_SubjectMaskingType => CBlast4Field::new("SubjectMaskingType", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_HspRangeMax => CBlast4Field::new("HspRangeMax", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_LCaseMask => CBlast4Field::new("LCaseMask", CBlast4_value_E_Choice::e_Query_mask),
        eBlastOpt_MatrixTable => CBlast4Field::new("MatrixTable", CBlast4_value_E_Choice::e_Matrix),
        eBlastOpt_NegativeGiList => CBlast4Field::new("NegativeGiList", CBlast4_value_E_Choice::e_Integer_list),
        eBlastOpt_RequiredEnd => CBlast4Field::new("RequiredEnd", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_RequiredStart => CBlast4Field::new("RequiredStart", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_UseRealDbSize => CBlast4Field::new("UseRealDbSize", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_TaxidList => CBlast4Field::new("TaxidList", CBlast4_value_E_Choice::e_Integer_list),
        eBlastOpt_NegativeTaxidList => CBlast4Field::new("NegativeTaxidList", CBlast4_value_E_Choice::e_Integer_list),
        eBlastOpt_Web_BlastSpecialPage => CBlast4Field::new("Web_BlastSpecialPage", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_EntrezQuery => CBlast4Field::new("Web_EntrezQuery", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_JobTitle => CBlast4Field::new("Web_JobTitle", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_NewWindow => CBlast4Field::new("Web_NewWindow", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_Web_OrganismName => CBlast4Field::new("Web_OrganismName", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_RunPsiBlast => CBlast4Field::new("Web_RunPsiBlast", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_Web_ShortQueryAdjust => CBlast4Field::new("Web_ShortQueryAdjust", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_Web_StepNumber => CBlast4Field::new("Web_StepNumber", CBlast4_value_E_Choice::e_Integer),
        eBlastOpt_Web_DBInput => CBlast4Field::new("Web_DBInput", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_Web_DBGroup => CBlast4Field::new("Web_DBGroup", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_DBSubgroupName => CBlast4Field::new("Web_DBSubgroupName", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_DBSubgroup => CBlast4Field::new("Web_DBSubgroup", CBlast4_value_E_Choice::e_String),
        eBlastOpt_Web_ExclModels => CBlast4Field::new("Web_ExclModels", CBlast4_value_E_Choice::e_Boolean),
        eBlastOpt_Web_ExclSeqUncult => CBlast4Field::new("Web_SeqUncult", CBlast4_value_E_Choice::e_Boolean),
        _ => {
            err_post(eDiag_Warning, b"Undefined remote BLAST options used");
            CBlast4Field::new("-", CBlast4_value_E_Choice::e_not_set)
        }
    }
}

macro_rules! TYPED_GETTERS {
    ($($f:ident, $v:ident: $t:ty;)*) => { impl CBlast4Field {
        $(pub fn $f<'a>(&self, p: &'a CBlast4_parameter) -> Result<&'a $t, CException> {
            debug_assert!(self.r#match(p));
            match &p.value {
                CBlast4_value::$v(x) => Ok(x),
                other => Err(CException::new(file!(), line!(), "CInvalidChoiceSelection", 0, format!("Invalid choice selection: {}", other.which().selection_name()).into_bytes())),
            }
        })*
    } };
}

TYPED_GETTERS! {
    get_string, e_String: string;
    get_boolean, e_Boolean: bool;
    get_big_integer, e_Big_integer: i64;
    get_cutoff, e_Cutoff: CBlast4_cutoff;
    get_integer, e_Integer: i32;
    get_integer_list, e_Integer_list: Vec<i32>;
    get_matrix, e_Matrix: CPssmWithParameters;
    get_query_mask, e_Query_mask: CBlast4_mask;
    get_real, e_Real: f64;
    get_strand_type, e_Strand_type: EBlast4_strand_type;
}

impl CBlast4Field {
    pub fn new(nm: &str, ch: CBlast4_value_E_Choice) -> Self {
        CBlast4Field { m_Name: nm.into(), m_Type: ch }
    }

    /// Return field object with all the info about the option.
    pub fn get(opt: EBlastOptIdx) -> &'static CBlast4Field {
        m_Fields.lock().unwrap_or_else(|e| e.into_inner()).entry(opt).or_insert_with(|| Box::leak(Box::new(s_new_field(opt))))
    }

    /// `GetName(opt)`: get field name (key) for option.
    pub fn get_name_opt(opt: EBlastOptIdx) -> &'static string {
        CBlast4Field::get(opt).get_name()
    }

    /// Get field name (key).
    pub fn get_name(&self) -> &string {
        &self.m_Name
    }

    /// Match CBlast4_parameter to field object, compare name and type.
    pub fn r#match(&self, p: &CBlast4_parameter) -> bool {
        p.value.which() == self.m_Type && p.name == self.m_Name
    }

    /// Get type.
    pub fn get_type(&self) -> CBlast4_value_E_Choice {
        self.m_Type
    }
}

pub const kBlast4SearchInfoReqName_Search: &str = "search";
pub const kBlast4SearchInfoReqName_Alignment: &str = "alignment";
pub const kBlast4SearchInfoReqValue_Status: &str = "status";
pub const kBlast4SearchInfoReqValue_Title: &str = "title";
pub const kBlast4SearchInfoReqValue_Subjects: &str = "subjects";
pub const kBlast4SearchInfoReqValue_PsiIterationNum: &str = "psi_iteration_number";

/// Function to build "Blast4-get-search-info-reply" names from name/value pairs.
pub fn blast4_search_info_build_reply_name(name: &[u8], value: &[u8]) -> string {
    STR!(name, "-", value)
}
