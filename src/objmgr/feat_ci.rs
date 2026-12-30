//! objmgr/feat_ci, mapped_feat: iterates over features on a sequence or a location.
use super::tse_info::CAnnotObject_Info;
use super::annot_collector::*;
use super::annot_selector::SAnnotSelector;
use super::bioseq_handle::CBioseq_Handle;
use super::scope::CScope;
use super::tse_info::CTSE_Info;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::*;
use crate::util::range::TSeqRange;
use std::borrow::Cow;
use std::sync::Arc;

/// A feature with its mapped location
#[derive(Clone)]
pub struct CMappedFeat(CAnnotObject_Ref);

/// The same feature, on whatever sequence it was found
impl PartialEq for CMappedFeat {
    fn eq(&self, other: &Self) -> bool {
        self.key() == other.key()
    }
}

impl CMappedFeat {
    /// A feature of this entry that was not mapped
    pub fn from_index(tse: &Arc<CTSE_Info>, info: &CAnnotObject_Info) -> Self {
        CMappedFeat(CAnnotObject_Ref::new(tse, info))
    }

    /// The order of `CSeq_feat_Handle`
    pub fn key(&self) -> (u64, usize) {
        self.0.key()
    }

    pub fn get_tse_info(&self) -> &Arc<CTSE_Info> {
        self.0.get_tse_info()
    }

    /// Number of the annotation in the entry
    pub fn get_annot(&self) -> usize {
        self.0.get_annot_object_info().m_Annot
    }

    /// Get original feature with unmapped location/product
    pub fn get_original_feature(&self) -> &CSeq_feat {
        self.0.get_annot_object_info().get_feat()
    }

    /// Feature mapped to the master sequence.
    pub fn get_mapped_feature(&self) -> Cow<'_, CSeq_feat> {
        let map = self.0.get_mapping_info();
        let Some(loc) = &map.m_MappedLoc else { return Cow::Borrowed(self.get_original_feature()) };
        // InitializeMappedSeq_feat does not know the last member
        let mut feat = map.m_MappedFeat.clone().unwrap_or_else(|| CSeq_feat { support: None, ..self.get_original_feature().clone() });
        if map.m_Product {
            feat.product = Some((**loc).clone());
        } else {
            feat.location = (**loc).clone();
        }
        feat.partial = map.m_Partial.then_some(true);
        Cow::Owned(feat)
    }

    pub fn get_data(&self) -> &CSeqFeatData {
        &self.get_original_feature().data
    }

    pub fn get_feat_type(&self) -> CSeqFeatData_E_Choice {
        self.0.get_annot_object_info().get_feat_type()
    }

    pub fn get_feat_subtype(&self) -> CSeqFeatData_ESubtype {
        self.0.get_annot_object_info().get_feat_subtype()
    }

    pub fn is_set_partial(&self) -> bool {
        let map = self.0.get_mapping_info();
        if map.is_mapped() { map.m_Partial } else { self.get_original_feature().partial.is_some() }
    }

    pub fn get_partial(&self) -> bool {
        let map = self.0.get_mapping_info();
        if map.is_mapped() { map.m_Partial } else { self.get_original_feature().partial == Some(true) }
    }

    pub fn is_set_product(&self) -> bool {
        self.get_original_feature().product.is_some()
    }

    pub fn get_product(&self) -> Result<&CSeq_loc, CException> {
        let map = self.0.get_mapping_info();
        if map.is_mapped_product() { deref(map.m_MappedLoc.as_deref()) } else { deref(self.get_original_feature().product.as_ref()) }
    }

    pub fn get_product_total_range(&self) -> Result<TSeqRange, CException> {
        let map = self.0.get_mapping_info();
        if map.is_mapped_product() { Ok(map.m_TotalRange) } else { self.get_product()?.get_total_range() }
    }

    pub fn get_location(&self) -> &CSeq_loc {
        let map = self.0.get_mapping_info();
        match &map.m_MappedLoc {
            Some(loc) if map.is_mapped_location() => loc,
            _ => &self.get_original_feature().location,
        }
    }

    /// `GetLocationId`; none if there are several
    pub fn get_location_id(&self) -> Option<&CSeq_id> {
        self.get_location().get_id()
    }

    /// `GetRange`: total range of the location
    pub fn get_range(&self) -> Result<TSeqRange, CException> {
        let map = self.0.get_mapping_info();
        if map.is_mapped_location() { Ok(map.m_TotalRange) } else { self.get_original_feature().location.get_total_range() }
    }
}

/// The features found
pub struct CFeat_CI;

impl CFeat_CI {
    fn x_wrap(found: Vec<CAnnotObject_Ref>) -> Vec<CMappedFeat> {
        found.into_iter().map(CMappedFeat).collect()
    }

    /// Search features on the whole sequence
    pub fn from_bioseq(bioseq: &CBioseq_Handle, sel: &SAnnotSelector) -> Result<Vec<CMappedFeat>, CException> {
        Self::from_range(bioseq, TSeqRange::get_whole(), eNa_strand_unknown, sel)
    }

    /// Search features on part of the sequence
    pub fn from_range(bioseq: &CBioseq_Handle, range: TSeqRange, strand: ENa_strand, sel: &SAnnotSelector) -> Result<Vec<CMappedFeat>, CException> {
        CAnnot_Collector::search_bioseq(sel, bioseq, range, strand).map(Self::x_wrap)
    }

    /// Search features on the location
    pub fn from_loc(scope: &CScope, loc: &CSeq_loc, sel: &SAnnotSelector) -> Result<Vec<CMappedFeat>, CException> {
        search_location(scope, loc, sel).map(Self::x_wrap)
    }
}
