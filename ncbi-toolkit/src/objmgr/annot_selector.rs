//! objmgr/annot_selector: which features to search, and how far.
//!
//! Only the settings that something here uses. `ExcludeTSE` has no effect in the original. Left out: named annotations,
//! limits to parts of an entry, search limits (number, segments, time), collecting types and names, external annotations only.
use super::annot_type_index::{CAnnotType_Index, TIndexRange};
use super::tse_info::CTSE_Info;
use crate::objects::*;
use std::sync::Arc;

/// Flag to indicate references resolution method
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EResolveMethod {
    /// Do not search annotations on segments
    eResolve_None,
    /// Search only on segments in the same TSE
    eResolve_TSE,
    /// Search annotations for all referenced sequences
    eResolve_All,
}
pub use EResolveMethod::*;

/// Flag to indicate handling of overlapping
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EOverlapType {
    /// default - overlapping of individual intervals
    eOverlap_Intervals,
    /// overlapping of total ranges only
    eOverlap_TotalRange,
}
pub use EOverlapType::*;

pub type TAdaptiveDepthFlags = i32;
pub const kAdaptive_None: TAdaptiveDepthFlags = 0;
pub const fAdaptive_ByTriggers: TAdaptiveDepthFlags = 1 << 1;
pub const fAdaptive_BySubtypes: TAdaptiveDepthFlags = 1 << 2;
pub const fAdaptive_ByPolicy: TAdaptiveDepthFlags = 1 << 3;
pub const fAdaptive_BySeqClass: TAdaptiveDepthFlags = 1 << 4;
/// without `fAdaptive_ByNamedAcc`, which is for named annotations
pub const kAdaptive_DefaultBits: TAdaptiveDepthFlags = fAdaptive_ByTriggers | fAdaptive_ByPolicy | fAdaptive_BySeqClass;

#[derive(Clone)]
pub struct SAnnotSelector {
    m_FeatType: CSeqFeatData_E_Choice,
    m_FeatSubtype: CSeqFeatData_ESubtype,
    /// if a type was set at all
    m_IsSetType: bool,
    /// `m_AnnotTypesBitset`, empty if not used
    m_AnnotTypesBitset: Vec<bool>,
    pub(super) m_FeatProduct: bool,
    pub(super) m_ResolveDepth: i32,
    pub(super) m_OverlapType: EOverlapType,
    pub(super) m_ResolveMethod: EResolveMethod,
    pub(super) m_LimitTSE: Option<Arc<CTSE_Info>>,
    pub(super) m_AdaptiveDepthFlags: TAdaptiveDepthFlags,
    pub(super) m_IgnoreStrand: bool,
    /// `eSearchUnresolved` instead of `eIgnoreUnresolved`
    pub(super) m_SearchUnresolved: bool,
}

impl Default for SAnnotSelector {
    fn default() -> Self {
        SAnnotSelector {
            m_FeatType: CSeqFeatData_E_Choice::e_not_set,
            m_FeatSubtype: CSeqFeatData::eSubtype_any,
            m_IsSetType: false,
            m_AnnotTypesBitset: vec![],
            m_FeatProduct: false,
            m_ResolveDepth: i32::MAX,
            m_OverlapType: eOverlap_Intervals,
            m_ResolveMethod: eResolve_TSE,
            m_LimitTSE: None,
            m_AdaptiveDepthFlags: kAdaptive_None,
            m_IgnoreStrand: false,
            m_SearchUnresolved: false,
        }
    }
}

impl SAnnotSelector {
    pub fn from_feat_type(feat: CSeqFeatData_E_Choice) -> Self {
        let mut ret = Self::default();
        ret.set_feat_type(feat);
        ret
    }

    pub fn from_feat_subtype(feat_subtype: CSeqFeatData_ESubtype) -> Self {
        let mut ret = Self::default();
        ret.set_feat_subtype(feat_subtype);
        ret
    }

    /// Set feature type (also set annotation type to feat)
    pub fn set_feat_type(&mut self, type_: CSeqFeatData_E_Choice) -> &mut Self {
        self.m_FeatType = type_;
        self.m_FeatSubtype = CSeqFeatData::eSubtype_any;
        self.m_IsSetType = true;
        self.m_AnnotTypesBitset.clear();
        self
    }

    /// Set feature subtype (also set annotation and feat type)
    pub fn set_feat_subtype(&mut self, subtype: CSeqFeatData_ESubtype) -> &mut Self {
        self.set_feat_type(CSeqFeatData::get_type_from_subtype(subtype));
        self.m_FeatSubtype = subtype;
        self
    }

    fn x_index_range(&self) -> TIndexRange {
        CAnnotType_Index::get_index_range(self.m_FeatType, self.m_FeatSubtype)
    }

    /// The types to collect, by index
    pub(super) fn x_get_types(&self) -> Vec<bool> {
        if self.m_AnnotTypesBitset.contains(&true) {
            return self.m_AnnotTypesBitset.clone();
        }
        let range = self.x_index_range();
        (0..CAnnotType_Index::size()).map(|i| range.contains(&i)).collect()
    }

    fn x_include(&mut self, range: TIndexRange) {
        // x_InitializeAnnotTypesSet(false)
        let mut types = self.x_get_types();
        types[range].fill(true);
        self.m_AnnotTypesBitset = types;
    }

    /// Include feature type in the search
    pub fn include_feat_type(&mut self, type_: CSeqFeatData_E_Choice) -> &mut Self {
        if !self.m_IsSetType {
            return self.set_feat_type(type_);
        }
        self.x_include(CAnnotType_Index::get_feat_type_range(type_));
        self
    }

    /// Include feature subtype in the search
    pub fn include_feat_subtype(&mut self, subtype: CSeqFeatData_ESubtype) -> &mut Self {
        if !self.m_IsSetType {
            return self.set_feat_subtype(subtype);
        }
        let index = CAnnotType_Index::get_subtype_index(subtype);
        self.x_include(index..index + 1);
        self
    }

    /// Set flag indicating if the features should be searched by their product rather than location.
    pub fn set_by_product(&mut self, by_product: bool) -> &mut Self {
        self.m_FeatProduct = by_product;
        self
    }

    pub fn set_overlap_type(&mut self, overlap_type: EOverlapType) -> &mut Self {
        self.m_OverlapType = overlap_type;
        self
    }

    pub fn set_resolve_method(&mut self, resolve_method: EResolveMethod) -> &mut Self {
        self.m_ResolveMethod = resolve_method;
        self
    }

    pub fn set_resolve_depth(&mut self, depth: i32) -> &mut Self {
        self.m_ResolveDepth = depth;
        self
    }

    /// Limit annotations to those from the TSE only.
    pub fn set_limit_tse(&mut self, limit: &Arc<CTSE_Info>) -> &mut Self {
        self.m_LimitTSE = Some(limit.clone());
        self
    }

    pub fn set_adaptive_depth(&mut self, value: bool) -> &mut Self {
        self.m_AdaptiveDepthFlags = if value { kAdaptive_DefaultBits } else { kAdaptive_None };
        self
    }

    /// Search annotations also for sequences that can not be found
    pub fn set_search_unresolved(&mut self) -> &mut Self {
        self.m_SearchUnresolved = true;
        self
    }

    /// Ignore strand when testing for range overlap
    pub fn set_ignore_strand(&mut self, value: bool) -> &mut Self {
        self.m_IgnoreStrand = value;
        self
    }
}
