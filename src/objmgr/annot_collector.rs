//! objmgr/annot_collector: finds the features on a sequence or a location, also those on its segments, and sorts them.
//!
//! Left out, as nothing here uses them: features in tables and SNP tables, alignments and graphs, reversed order and comparison functions of the caller, sorting without far locations, limits other than
//! to one entry, search limits, collecting names, types or costs.
use super::annot_selector::*;
use super::annot_type_index::CAnnotType_Index;
use super::bioseq_info::*;
use super::handle_range::*;
use super::handle_range_map::CHandleRangeMap;
use super::objmgr_exception::CAnnotException;
use super::scope::*;
use super::seq_loc_cvt::*;
use super::seq_map::*;
use super::seq_map_ci::{CSeqMap_CI, SSeqMapSelector};
use super::tse_chunk_info::TChunkId;
use super::tse_info::*;
use crate::util::timsort::timsort;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::*;
use crate::objects::*;
use crate::util::range::TSeqRange;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Mapped location of a feature. All kinds of mapped objects of the original are one location here, see `seq_loc_cvt`.
#[derive(Clone)]
pub struct CAnnotMapping_Info {
    pub(super) m_MappedLoc: Option<Arc<CSeq_loc>>,
    /// if the feature has other locations, too; its own ones are still the original ones here
    pub(super) m_MappedFeat: Option<CSeq_feat>,
    pub(super) m_TotalRange: TSeqRange,
    pub(super) m_Partial: bool,
    pub(super) m_Product: bool,
    m_FromOtherTSE: bool,
}

impl CAnnotMapping_Info {
    fn new() -> Self {
        CAnnotMapping_Info { m_MappedLoc: None, m_MappedFeat: None, m_TotalRange: TSeqRange::get_empty(), m_Partial: false, m_Product: false, m_FromOtherTSE: false }
    }

    pub fn is_mapped(&self) -> bool {
        self.m_MappedLoc.is_some()
    }

    pub fn is_mapped_location(&self) -> bool {
        self.is_mapped() && !self.m_Product
    }

    pub fn is_mapped_product(&self) -> bool {
        self.is_mapped() && self.m_Product
    }

    /// `SetAnnotObjectRange`
    fn set_annot_object_range(&mut self, range: TSeqRange, product: bool) {
        self.m_TotalRange = range;
        self.m_Product = product;
    }
}

/// A feature that was found
#[derive(Clone)]
pub struct CAnnotObject_Ref {
    m_TSE: Arc<CTSE_Info>,
    m_Info: *const CAnnotObject_Info,
    pub(super) m_MappingInfo: CAnnotMapping_Info,
}

/// The pointer is into the entry, which nobody changes.
unsafe impl Send for CAnnotObject_Ref {}
unsafe impl Sync for CAnnotObject_Ref {}

impl CAnnotObject_Ref {
    /// `info` must be of this entry.
    pub(super) fn new(tse: &Arc<CTSE_Info>, info: &CAnnotObject_Info) -> Self {
        let mut ret = CAnnotObject_Ref { m_TSE: tse.clone(), m_Info: info, m_MappingInfo: CAnnotMapping_Info::new() };
        ret.m_MappingInfo.m_Partial = ret.get_annot_object_info().get_feat().partial == Some(true);
        ret
    }

    pub fn get_tse_info(&self) -> &Arc<CTSE_Info> {
        &self.m_TSE
    }

    pub fn get_info_index(&self) -> usize {
        self.get_annot_object_info().m_Number
    }

    pub fn get_mapping_info(&self) -> &CAnnotMapping_Info {
        &self.m_MappingInfo
    }

    /// The result does not depend on this object: the feature lives as long as the entry, which the caller must keep.
    pub(super) fn get_annot_object_info<'a>(&self) -> &'a CAnnotObject_Info {
        unsafe { &*self.m_Info }
    }

    /// Order of `operator<`: by entry, annotation, and place in it
    pub fn key(&self) -> (u64, usize) {
        (self.m_TSE.get_load_index(), self.get_info_index())
    }
}

/// `std::stable_sort` with a comparison function as in C++, which may be inconsistent
pub fn stable_sort<T>(v: &mut Vec<T>, less: &mut dyn FnMut(&T, &T) -> bool) {
    if v.len() < 2 {
        return;
    }
    let mut right = v.split_off(v.len() / 2);
    stable_sort(v, less);
    stable_sort(&mut right, less);
    let left = std::mem::take(v);
    let (mut left, mut right) = (left.into_iter().peekable(), right.into_iter().peekable());
    while let (Some(l), Some(r)) = (left.peek(), right.peek()) {
        let next = if less(r, l) { right.next() } else { left.next() };
        v.extend(next);
    }
    v.extend(left);
    v.extend(right);
}

/// `CAnnotObjectType_Less`
struct CAnnotObjectType_Less {
    m_ByProduct: bool,
}

/// `CCreateFeat`
struct CCreateFeat<'a> {
    m_Map: &'a CAnnotMapping_Info,
    m_Info: &'a CAnnotObject_Info,
    m_Feat: &'a CSeq_feat,
}

impl<'a> CCreateFeat<'a> {
    fn new(r: &'a CAnnotObject_Ref) -> Self {
        let m_Info = r.get_annot_object_info();
        CCreateFeat { m_Map: &r.m_MappingInfo, m_Info, m_Feat: m_Info.get_feat() }
    }

    /// `GetStrand`, `GetComplexLoc`: the location or the product, mapped if it is
    fn get_loc(&self, by_product: bool) -> Option<&'a CSeq_loc> {
        if self.m_Map.is_mapped_location() {
            return self.m_Map.m_MappedLoc.as_deref();
        }
        if by_product { self.m_Feat.product.as_ref() } else { Some(&self.m_Feat.location) }
    }

    fn get_strand(&self, by_product: bool) -> ENa_strand {
        // assume unknown strand for sorting if there is an exception
        self.get_loc(by_product).and_then(|loc| loc.get_strand().ok()).unwrap_or(eNa_strand_unknown)
    }

    fn get_cdregion_order(&self) -> i32 {
        match &self.m_Feat.data {
            CSeqFeatData::e_Cdregion(cd) => match cd.get_frame() {
                CCdregion::eFrame_not_set => CCdregion::eFrame_one,
                frame => frame,
            },
            _ => 0,
        }
    }

    fn has_feat_label(&self) -> bool {
        self.m_Feat.qual.as_ref().is_some_and(|x| !x.is_empty()) || self.m_Feat.comment.as_ref().is_some_and(|x| !x.is_empty())
    }

    fn get_feat_label(&self) -> string {
        let mut label = string::new();
        // Put Seq-feat qual into label
        for it in self.m_Feat.qual.iter().flatten() {
            label.push(if label.is_empty() { b'/' } else { b' ' });
            label.extend(&it.qual);
            if !it.val.is_empty() {
                label.push(b'=');
                label.extend(&it.val);
            }
        }
        // Put Seq-feat comment into label
        if let Some(comment) = &self.m_Feat.comment {
            if !label.is_empty() {
                label.extend(b"; ");
            }
            label.extend(comment);
        }
        label
    }
}

fn s_is_complex(loc: Option<&CSeq_loc>) -> bool {
    matches!(loc, Some(CSeq_loc::e_Mix(_) | CSeq_loc::e_Packed_int(_)))
}

impl CAnnotObjectType_Less {
    /// smaller first
    fn get_type_order(info: &CAnnotObject_Info) -> i32 {
        if info.get_feat_subtype() == CSeqFeatData::eSubtype_operon {
            // operon first
            return -1;
        }
        CSeq_feat::get_type_sorting_order(info.get_feat_type())
    }

    fn less(&self, x: &CAnnotObject_Ref, y: &CAnnotObject_Ref) -> bool {
        let x_create = CCreateFeat::new(x);
        let y_create = CCreateFeat::new(y);
        let x_feat_subtype = x_create.m_Info.get_feat_subtype();
        let y_feat_subtype = y_create.m_Info.get_feat_subtype();

        // order by feature type
        if x_feat_subtype != y_feat_subtype {
            let x_order = Self::get_type_order(x_create.m_Info);
            let y_order = Self::get_type_order(y_create.m_Info);
            if x_order != y_order {
                return x_order < y_order;
            }
        }

        // compare strands
        let x_strand = x_create.get_strand(self.m_ByProduct);
        let y_strand = y_create.get_strand(self.m_ByProduct);
        let x_minus = is_reverse(x_strand);
        let y_minus = is_reverse(y_strand);
        if x_minus != y_minus {
            // minus strand last
            return y_minus;
        }

        // compare complex locations (mix or packed intervals)
        let x_loc = x_create.get_loc(self.m_ByProduct);
        let y_loc = y_create.get_loc(self.m_ByProduct);
        let x_complex = s_is_complex(x_loc);
        let y_complex = s_is_complex(y_loc);
        if x_complex != y_complex {
            // simple loc before complex on plus strand, after on minus strand
            return x_minus ^ y_complex;
        }
        if x_complex && let (Some(x_loc), Some(y_loc)) = (x_loc, y_loc) {
            let diff = x_loc.compare_sub_loc(y_loc, x_strand);
            if diff != 0 {
                return diff < 0;
            }
        }

        // compare subtypes
        if x_feat_subtype != y_feat_subtype {
            return x_feat_subtype < y_feat_subtype;
        }

        // type dependent comparison
        match (&x_create.m_Feat.data, &y_create.m_Feat.data) {
            (CSeqFeatData::e_Cdregion(_), CSeqFeatData::e_Cdregion(_)) => {
                // compare frames of identical CDS ranges
                let x_frame = x_create.get_cdregion_order();
                let y_frame = y_create.get_cdregion_order();
                if x_frame != y_frame {
                    return x_frame < y_frame;
                }
            }
            (CSeqFeatData::e_Imp(x_imp), CSeqFeatData::e_Imp(y_imp)) if x_feat_subtype == CSeqFeatData::eSubtype_imp => {
                // all non-standard imported features have the same subtype; compare labels of imp features
                let diff = NStr::compare_nocase(&x_imp.key, &y_imp.key);
                if diff != 0 {
                    return diff < 0;
                }
            }
            (CSeqFeatData::e_Gene(x_gene), CSeqFeatData::e_Gene(y_gene)) => {
                for (x, y) in [(&x_gene.locus, &y_gene.locus), (&x_gene.desc, &y_gene.desc)] {
                    let diff = NStr::compare_nocase(x.as_deref().unwrap_or_default(), y.as_deref().unwrap_or_default());
                    if diff != 0 {
                        return diff < 0;
                    }
                }
            }
            _ => {}
        }

        if !self.m_ByProduct {
            // order by product id
            let x_product = &x_create.m_Feat.product;
            let y_product = &y_create.m_Feat.product;
            if x_product.is_some() != y_product.is_some() {
                return x_product.is_none(); // without product first
            }
            if let (Some(x_product), Some(y_product)) = (x_product, y_product) {
                let x_id = x_product.get_id();
                let y_id = y_product.get_id();
                if x_id.is_none() != y_id.is_none() {
                    return x_id.is_none(); // no product id first
                }
                if let (Some(x_id), Some(y_id)) = (x_id, y_id) {
                    let diff = NStr::compare_nocase(&x_id.as_fasta_string(), &y_id.as_fasta_string());
                    if diff != 0 {
                        return diff < 0;
                    }
                }
            }
        }

        let x_has_label = x_create.has_feat_label();
        let y_has_label = y_create.has_feat_label();
        if x_has_label != y_has_label {
            return !x_has_label; // no-label first
        }
        if x_has_label {
            let diff = NStr::compare_nocase(&x_create.get_feat_label(), &y_create.get_feat_label());
            if diff != 0 {
                return diff < 0;
            }
        }
        if x.m_MappingInfo.m_FromOtherTSE != y.m_MappingInfo.m_FromOtherTSE {
            // non-sequence TSE annotations should come later
            return y.m_MappingInfo.m_FromOtherTSE;
        }
        x.key() < y.key()
    }
}

/// `CAnnotObject_Less`
fn s_annot_object_less(type_less: &CAnnotObjectType_Less, x: &CAnnotObject_Ref, y: &CAnnotObject_Ref) -> bool {
    if x.key() == y.key() {
        // small speedup
        return false;
    }
    let (x_from, x_to) = (x.m_MappingInfo.m_TotalRange.get_from(), x.m_MappingInfo.m_TotalRange.get_to_open());
    let (y_from, y_to) = (y.m_MappingInfo.m_TotalRange.get_from(), y.m_MappingInfo.m_TotalRange.get_to_open());
    // (from >= to) means circular location. Any circular location is less than (before) non-circular one.
    // If both are circular, compare them regular way.
    let x_circular = x_from >= x_to;
    let y_circular = y_from >= y_to;
    if x_circular != y_circular {
        return x_circular;
    }
    // smallest left extreme first
    if x_from != y_from {
        return x_from < y_from;
    }
    // longest feature first
    if x_to != y_to {
        return x_to > y_to;
    }
    type_less.less(x, y)
}

type TAnnotMappingSet = BTreeMap<(u64, usize), (CAnnotObject_Ref, Option<CSeq_loc_Conversion_Set>)>;

pub struct CAnnot_Collector<'a> {
    m_Selector: &'a SAnnotSelector,
    m_Scope: CScope,
    m_AnnotSet: Vec<CAnnotObject_Ref>,
    /// `m_MappingCollector`: set of annotations for complex remapping
    m_AnnotMappingSet: TAnnotMappingSet,
    m_TriggerTypes: Vec<bool>,
    m_UnseenAnnotTypes: Vec<bool>,
    m_CollectAnnotTypes: Vec<bool>,
    m_FromOtherTSE: bool,
}

impl<'a> CAnnot_Collector<'a> {
    fn new(selector: &'a SAnnotSelector, scope: &CScope) -> Self {
        // x_Initialize0
        let mut m_TriggerTypes = vec![false; CAnnotType_Index::size()];
        if selector.m_AdaptiveDepthFlags & fAdaptive_ByTriggers != 0 && selector.m_ResolveDepth == i32::MAX {
            for subtype in [CSeqFeatData::eSubtype_gene, CSeqFeatData::eSubtype_cdregion, CSeqFeatData::eSubtype_mRNA] {
                m_TriggerTypes[CAnnotType_Index::get_subtype_index(subtype)] = true;
            }
        }
        CAnnot_Collector {
            m_Selector: selector,
            m_Scope: scope.clone(),
            m_AnnotSet: vec![],
            m_AnnotMappingSet: BTreeMap::new(),
            m_TriggerTypes,
            m_UnseenAnnotTypes: vec![true; CAnnotType_Index::size()],
            m_CollectAnnotTypes: selector.x_get_types(),
            m_FromOtherTSE: false,
        }
    }

    fn can_resolve_id(&self, idh: &CSeq_id, bh: &CBioseq_Handle) -> Result<bool, CException> {
        Ok(match self.m_Selector.m_ResolveMethod {
            eResolve_All => true,
            eResolve_TSE => self.m_Scope.get_bioseq_handle_from_tse(idh, bh.get_tse_info())?.is_some(),
            eResolve_None => false,
        })
    }

    /// Is there anything left that was not seen on this level?
    fn x_collect_unseen(&mut self) -> bool {
        self.m_CollectAnnotTypes.iter_mut().zip(&self.m_UnseenAnnotTypes).for_each(|(a, b)| *a &= b);
        self.m_CollectAnnotTypes.contains(&true)
    }

    /// `x_Initialize(selector, bh, range, strand)`: the features, sorted
    pub fn search_bioseq(selector: &'a SAnnotSelector, bh: &CBioseq_Handle, range: TSeqRange, strand: ENa_strand) -> Result<Vec<CAnnotObject_Ref>, CException> {
        let mut this = Self::new(selector, bh.get_scope());
        let master_id = CSeq_id_Handle::get_handle(&bh.get_access_seq_id_handle()?);
        let mut master_range = CHandleRange::default();
        master_range.add_range(range, strand);

        let depth = selector.m_ResolveDepth;
        let by_policy = selector.m_AdaptiveDepthFlags & fAdaptive_ByPolicy != 0;
        let adaptive_flags = selector.m_AdaptiveDepthFlags & (fAdaptive_ByTriggers | fAdaptive_BySubtypes);

        // main sequence
        this.x_search_master(bh, &master_range)?;
        let mut deeper = depth > 0 && selector.m_ResolveMethod != eResolve_None;
        if deeper && by_policy {
            deeper = bh.x_get_info().get_feature_fetch_policy()? != eFeatureFetchPolicy_only_near;
        }
        if deeper && adaptive_flags != 0 {
            deeper = this.x_collect_unseen();
        }
        if deeper {
            deeper = bh.get_seq_map()?.has_segment_of_type(eSeqRef);
        }

        let mut last_depth = 0;
        let mut level = 1;
        while level <= depth && deeper {
            last_depth = level;
            // segments
            deeper = this.x_search_segments(bh, &master_id, &master_range, range, level)?;
            if deeper {
                deeper = depth > level;
            }
            if deeper && adaptive_flags != 0 {
                deeper = this.x_collect_unseen();
            }
            level += 1;
        }

        this.x_add_post_mappings()?;
        if !this.m_AnnotMappingSet.is_empty() {
            // need full conversion set
            let mut cvt_set = CSeq_loc_Conversion_Set::new(&this.m_Scope);
            for level in 1..=last_depth {
                this.x_collect_segments(bh, &master_id, &master_range, range, level, &mut cvt_set)?;
            }
            this.x_add_post_mappings_cvt(cvt_set)?;
        }
        Ok(this.x_sort())
    }

    /// `x_Initialize(selector, master_loc)`
    pub fn search_loc(selector: &'a SAnnotSelector, scope: &CScope, master_loc: &CHandleRangeMap) -> Result<Vec<CAnnotObject_Ref>, CException> {
        let mut this = Self::new(selector, scope);
        let depth = selector.m_ResolveDepth;
        let adaptive_flags = selector.m_AdaptiveDepthFlags & (fAdaptive_ByTriggers | fAdaptive_BySubtypes);

        // main sequence
        this.x_search_loc(master_loc, None, true)?;
        let mut deeper = depth > 0 && selector.m_ResolveMethod != eResolve_None;
        if deeper && adaptive_flags != 0 {
            deeper = this.x_collect_unseen();
        }

        let mut last_depth = 0;
        let mut level = 1;
        while level <= depth && deeper {
            last_depth = level;
            deeper = false;
            for (id, hr) in master_loc.iter() {
                let Some(bh) = this.x_get_segmented(id)? else { continue };
                if selector.m_AdaptiveDepthFlags & fAdaptive_ByPolicy != 0 && bh.x_get_info().get_feature_fetch_policy()? == eFeatureFetchPolicy_only_near {
                    // skip going deeper because of top-level interval policy
                    continue;
                }
                deeper |= this.x_search_segments(&bh, id, hr, hr.get_overlapping_range(eStrandAny), level)?;
            }
            if deeper {
                deeper = depth > level;
            }
            if deeper && adaptive_flags != 0 {
                deeper = this.x_collect_unseen();
            }
            level += 1;
        }

        this.x_add_post_mappings()?;
        if !this.m_AnnotMappingSet.is_empty() {
            // need full conversion set
            let mut cvt_set = CSeq_loc_Conversion_Set::new(&this.m_Scope);
            for level in 1..=last_depth {
                for (id, hr) in master_loc.iter() {
                    let Some(bh) = this.x_get_segmented(id)? else { continue };
                    this.x_collect_segments(&bh, id, hr, hr.get_overlapping_range(eStrandAny), level, &mut cvt_set)?;
                }
            }
            this.x_add_post_mappings_cvt(cvt_set)?;
        }
        Ok(this.x_sort())
    }

    /// The sequence, if it has segments; unresolvable ids are skipped
    fn x_get_segmented(&self, id: &CSeq_id_Handle) -> Result<Option<CBioseq_Handle>, CException> {
        let Some(bh) = self.x_get_bioseq_handle(id, false)? else { return Ok(None) };
        Ok(bh.get_seq_map()?.has_segment_of_type(eSeqRef).then_some(bh))
    }

    fn x_check_adaptive(&self, bh: Option<&CBioseq_Handle>) -> Result<bool, CException> {
        let adaptive_flags = self.m_Selector.m_AdaptiveDepthFlags;
        if adaptive_flags & (fAdaptive_ByTriggers | fAdaptive_BySubtypes) == 0 {
            // no heuristics
            return Ok(false);
        }
        if adaptive_flags & fAdaptive_ByPolicy == 0 {
            // heuristics only
            return Ok(true);
        }
        // both policy and heuristics are active
        // use heuristics only if there is no policy information on sequence
        bh.map_or(Ok(false), |bh| Ok(bh.x_get_info().get_feature_fetch_policy()? == eFeatureFetchPolicy_default))
    }

    fn x_search_master(&mut self, bh: &CBioseq_Handle, master_range: &CHandleRange) -> Result<(), CException> {
        let check_adaptive = self.x_check_adaptive(Some(bh))?;
        let tse_map = match &self.m_Selector.m_LimitTSE {
            // any data source
            None => self.m_Scope.get_tse_set_with_annots(bh, Some(self.m_Selector))?,
            // Search in the limit objects
            Some(tse) => self.m_Scope.get_synonyms_with_annots(bh, tse)?,
        };
        for (tse, id) in tse_map {
            self.m_FromOtherTSE = !Arc::ptr_eq(&tse, bh.get_tse_info());
            self.x_search_tse(&tse, &id, master_range, None, check_adaptive)?;
        }
        Ok(())
    }

    /// The iterator over the segments on this level
    fn x_segments(&self, bh: &CBioseq_Handle, range: TSeqRange, level: i32) -> Result<CSeqMap_CI, CException> {
        let mut sel = SSeqMapSelector::with_flags(CSeqMap::fFindRef | CSeqMap::fFindExactLevel | CSeqMap::fIgnoreUnresolved, level as usize - 1);
        if self.m_Selector.m_ResolveMethod == eResolve_TSE {
            sel.set_limit_tse(bh.get_tse_info());
        }
        if self.m_Selector.m_AdaptiveDepthFlags & fAdaptive_ByPolicy != 0 {
            sel.set_by_feature_policy();
        }
        if self.m_Selector.m_AdaptiveDepthFlags & fAdaptive_BySeqClass != 0 {
            sel.set_by_sequence_class();
        }
        CSeqMap_CI::from_range(&bh.get_seq_map()?, Some(&self.m_Scope), &sel, range.get_from(), range.get_to_open())
    }

    fn x_collect_segments(&mut self, bh: &CBioseq_Handle, master_id: &CSeq_id_Handle, master_range: &CHandleRange, range: TSeqRange, level: i32, cvt_set: &mut CSeq_loc_Conversion_Set) -> Result<(), CException> {
        // CSeqMap_CI must be the same as in x_SearchSegments
        let mut smit = self.x_segments(bh, range, level)?;
        while smit.is_valid() && smit.get_position() < range.get_to_open() {
            if self.can_resolve_id(smit.get_ref_seqid()?, bh)? {
                // x_CollectMapped
                let ref_loc = Self::x_translate_master_loc(&smit, master_range)?;
                if !ref_loc.empty() {
                    let ref_id = CSeq_id_Handle::get_handle(smit.get_ref_seqid()?);
                    cvt_set.add(CSeq_loc_Conversion::new(master_id, &smit, &ref_id, &self.m_Scope)?, kAllIndexes)?;
                }
            }
            smit.next(true)?;
        }
        Ok(())
    }

    /// Returns if there may be more on the next level
    fn x_search_segments(&mut self, bh: &CBioseq_Handle, master_id: &CSeq_id_Handle, master_range: &CHandleRange, range: TSeqRange, level: i32) -> Result<bool, CException> {
        let mut has_more = false;
        let mut smit = self.x_segments(bh, range, level)?;
        while smit.is_valid() && smit.get_position() < range.get_to_open() {
            // External bioseqs are not searched
            if self.can_resolve_id(smit.get_ref_seqid()?, bh)? {
                has_more = true;
                self.x_search_mapped(&smit, master_id, master_range)?;
            }
            smit.next(true)?;
        }
        Ok(has_more)
    }

    fn x_get_bioseq_handle(&self, id: &CSeq_id_Handle, top_level: bool) -> Result<Option<CBioseq_Handle>, CException> {
        if top_level || self.m_Selector.m_ResolveMethod == eResolve_All {
            self.m_Scope.get_bioseq_handle(id.get_seq_id())
        } else {
            // Do not load new TSEs
            self.m_Scope.get_loaded_bioseq_handle(id.get_seq_id())
        }
    }

    fn x_add_object(&mut self, mut r: CAnnotObject_Ref) {
        r.m_MappingInfo.m_FromOtherTSE = self.m_FromOtherTSE;
        self.m_AnnotSet.push(r);
    }

    fn x_get_loctype(&self) -> ELocationType {
        if self.m_Selector.m_FeatProduct { eProduct } else { eLocation }
    }

    fn x_add_post_mappings(&mut self) -> Result<(), CException> {
        let loctype = self.x_get_loctype();
        for (key, (annot_ref, set)) in std::mem::take(&mut self.m_AnnotMappingSet) {
            match set {
                // no actual mapping, just filtering duplicates
                None => self.x_add_object(annot_ref),
                Some(mut set) => {
                    let mut mapped = annot_ref.clone();
                    set.convert_ref(&mut mapped, loctype)?;
                    if set.is_partial() && set.has_unconverted_id() {
                        // conversion is not complete; keep the annotation for further conversion
                        self.m_AnnotMappingSet.insert(key, (annot_ref, Some(set)));
                        continue;
                    }
                    if !mapped.m_MappingInfo.m_TotalRange.empty() {
                        self.x_add_object(mapped);
                    }
                }
            }
        }
        Ok(())
    }

    fn x_add_post_mappings_cvt(&mut self, mut cvt: CSeq_loc_Conversion_Set) -> Result<(), CException> {
        let loctype = self.x_get_loctype();
        for (_, (mut annot_ref, _)) in std::mem::take(&mut self.m_AnnotMappingSet) {
            cvt.convert_ref(&mut annot_ref, loctype)?;
            if !annot_ref.m_MappingInfo.m_TotalRange.empty() {
                self.x_add_object(annot_ref);
            }
        }
        Ok(())
    }

    fn x_sort(self) -> Vec<CAnnotObject_Ref> {
        let type_less = CAnnotObjectType_Less { m_ByProduct: self.m_Selector.m_FeatProduct };
        let annot_set = self.m_AnnotSet;
        let mut order: Vec<usize> = (0..annot_set.len()).collect();
        timsort(&mut order, |&x, &y| s_annot_object_less(&type_less, &annot_set[x], &annot_set[y]));
        let mut annot_set: Vec<_> = annot_set.into_iter().map(Some).collect();
        order.into_iter().filter_map(|i| annot_set[i].take()).collect()
    }

    fn x_match_range(&self, hr: &CHandleRange, range: &TSeqRange, index: &SAnnotObject_Index) -> bool {
        if self.m_Selector.m_OverlapType == eOverlap_Intervals {
            if let Some(handle_range) = &index.m_HandleRange {
                if self.m_Selector.m_IgnoreStrand {
                    if !hr.intersecting_with_no_strand(handle_range) {
                        return false;
                    }
                } else if !hr.intersecting_with(handle_range) {
                    return false;
                }
            } else {
                let strand = if self.m_Selector.m_IgnoreStrand {
                    eNa_strand_unknown
                } else {
                    match index.m_Flags & SAnnotObject_Index::fStrand_both {
                        SAnnotObject_Index::fStrand_plus => eNa_strand_plus,
                        SAnnotObject_Index::fStrand_minus => eNa_strand_minus,
                        _ => eNa_strand_unknown,
                    }
                };
                if !hr.intersecting_with_range(range, strand) {
                    return false;
                }
            }
        } else if !self.m_Selector.m_IgnoreStrand && hr.get_strands_flag() & index.m_Flags == 0 {
            return false; // different strands
        }
        // x_MatchLocIndex
        self.m_Selector.m_FeatProduct == (index.m_AnnotLocationIndex == 1)
    }

    /// `x_SearchTSE2`
    fn x_search_tse(&mut self, tse: &Arc<CTSE_Info>, id: &CSeq_id_Handle, hr: &CHandleRange, mut cvt: Option<&mut CSeq_loc_Conversion>, check_adaptive: bool) -> Result<bool, CException> {
        let mut found = false;
        tse.x_get_records(id, false)?;
        let mut index = tse.get_annot_index()?;
        if let Some(cvt) = &mut cvt {
            cvt.set_src_id(id);
        }
        let adaptive_flags = if check_adaptive && self.m_Selector.m_ResolveDepth == i32::MAX { self.m_Selector.m_AdaptiveDepthFlags } else { 0 };
        if adaptive_flags & fAdaptive_ByTriggers != 0 && self.m_TriggerTypes.contains(&true) && tse.contains_matching_bioseq(id.get_seq_id()) {
            // first check triggers
            if index.get_unnamed_id_objects(id).is_some_and(|objs| objs.range_maps().any(|x| self.m_TriggerTypes[x.0])) {
                self.m_UnseenAnnotTypes.fill(false);
                found = true;
            }
        }
        if adaptive_flags & fAdaptive_BySubtypes != 0 {
            for objs in index.get_id_objects(id) {
                objs.range_maps().for_each(|x| self.m_UnseenAnnotTypes[x.0] = false);
            }
        }
        // all annots, x_SearchObjects
        if !self.m_CollectAnnotTypes.contains(&true) {
            return Ok(found);
        }
        let mut last_name = None;
        while let Some(name) = index.get_next_name(last_name.as_ref()).cloned() {
            let mut from_idx = 0;
            while let Some(objs) = index.get_id_objects_of_name(&name, id) {
                let stubs = self.x_search_range(tse, &index, objs, hr, cvt.as_deref_mut(), &mut from_idx)?;
                if stubs.is_empty() {
                    break;
                }
                // Load the parts with the annotations that were found, and search again
                drop(index);
                tse.x_load_chunks(&stubs)?;
                index = tse.get_annot_index()?;
            }
            last_name = Some(name);
        }
        Ok(found)
    }

    fn x_add_object_mapping(&mut self, mut object_ref: CAnnotObject_Ref, cvt: Option<&CSeq_loc_Conversion>, loc_index: usize) -> Result<(), CException> {
        if cvt.is_some() {
            // reset current mapping info, it will be updated by conversion set
            // (`ResetLocation`)
            object_ref.m_MappingInfo = CAnnotMapping_Info::new();
            object_ref.m_MappingInfo.m_Partial = object_ref.get_annot_object_info().get_feat().partial == Some(true);
        }
        object_ref.m_MappingInfo.m_FromOtherTSE = self.m_FromOtherTSE;
        let mapping_set = &mut self.m_AnnotMappingSet.entry(object_ref.key()).or_insert((object_ref, None)).1;
        if let Some(cvt) = cvt {
            mapping_set.get_or_insert_with(|| CSeq_loc_Conversion_Set::new(&self.m_Scope)).add(cvt.clone(), loc_index as u32)?;
        }
        Ok(())
    }

    /// Returns the chunks that must be loaded before this is done again; then nothing was added for types from `from_idx` on.
    fn x_search_range(&mut self, tse: &Arc<CTSE_Info>, annot_index: &SAnnotIndex, objs: &SIdAnnotObjs, hr: &CHandleRange, mut cvt: Option<&mut CSeq_loc_Conversion>, from_idx: &mut usize) -> Result<Vec<TChunkId>, CException> {
        let by_product = self.m_Selector.m_FeatProduct;
        let mut stubs: Vec<TChunkId> = vec![];
        for (index, rmap) in objs.range_maps() {
            if index < *from_idx || !self.m_CollectAnnotTypes[index] {
                continue;
            }
            let start_size = self.m_AnnotSet.len();
            // Same annotations may appear more than once if circular.
            // In this case duplicated annotation entries need to be removed.
            let mut need_unique = false;
            for (range, _) in hr.iter() {
                for (first, second) in rmap.begin(*range) {
                    let annot_info = annot_index.get_info(second.m_AnnotObject_Info);
                    if let Some(chunk) = &annot_info.m_Chunk {
                        if chunk.not_loaded() {
                            if stubs.is_empty() {
                                self.m_AnnotSet.truncate(start_size);
                                *from_idx = index;
                            }
                            stubs.push(chunk.get_chunk_id());
                        }
                        continue;
                    }
                    if !stubs.is_empty() {
                        continue;
                    }
                    if !self.x_match_range(hr, first, second) {
                        continue;
                    }
                    let circular = second.m_HandleRange.as_ref().filter(|x| x.is_circular());
                    need_unique |= circular.is_some();
                    let ref_rg = circular.map_or(*first, |x| TSeqRange::new(x.get_left(), x.get_right()));
                    let mut annot_ref = CAnnotObject_Ref::new(tse, annot_info);
                    match &mut cvt {
                        None => {
                            annot_ref.m_MappingInfo.set_annot_object_range(ref_rg, by_product);
                            if second.get_multi_id_flag() {
                                // Create self-conversion, add to conversion set
                                self.x_add_object_mapping(annot_ref, None, second.m_AnnotLocationIndex)?;
                            } else {
                                self.x_add_object(annot_ref);
                            }
                        }
                        Some(cvt) => {
                            cvt.convert_ref_with_index(&mut annot_ref, if by_product { eProduct } else { eLocation })?;
                            // x_AddObject(annot_ref, cvt, index)
                            if cvt.is_partial() {
                                self.x_add_object_mapping(annot_ref, Some(cvt), second.m_AnnotLocationIndex)?;
                            } else {
                                self.x_add_object(annot_ref);
                            }
                        }
                    }
                }
            }
            if stubs.is_empty() && (need_unique || hr.iter().len() > 1) {
                let mut added = self.m_AnnotSet.split_off(start_size);
                added.sort_by_key(|x| x.key());
                added.dedup_by_key(|x| x.key());
                self.m_AnnotSet.extend(added);
            }
        }
        Ok(stubs)
    }

    fn x_search_loc(&mut self, loc: &CHandleRangeMap, mut cvt: Option<&mut CSeq_loc_Conversion>, top_level: bool) -> Result<bool, CException> {
        let mut found = false;
        for (id, hr) in loc.iter() {
            if hr.empty() {
                continue;
            }
            let bh = self.x_get_bioseq_handle(id, top_level && self.m_Selector.m_LimitTSE.is_none())?;
            let tse_map = match &self.m_Selector.m_LimitTSE {
                None => {
                    // any data source
                    if bh.is_none() && !self.m_Selector.m_SearchUnresolved {
                        continue; // skip unresolvable IDs
                    }
                    self.m_Scope.get_tse_set_with_annots_by_id(id, Some(self.m_Selector))?
                }
                // Search in the limit objects
                Some(tse) => match &bh {
                    Some(bh) => self.m_Scope.get_synonyms_with_annots(bh, tse)?,
                    None => vec![(tse.clone(), id.clone())],
                },
            };
            let check_adaptive = self.x_check_adaptive(bh.as_ref())?;
            for (tse, id) in tse_map {
                if self.m_Selector.m_LimitTSE.is_none() {
                    self.m_FromOtherTSE = !bh.as_ref().is_some_and(|bh| Arc::ptr_eq(bh.get_tse_info(), &tse));
                }
                found |= self.x_search_tse(&tse, &id, hr, cvt.as_deref_mut(), check_adaptive)?;
            }
        }
        Ok(found)
    }

    /// The part of the location on the segment, in positions of the segment's sequence; empty if there is none
    fn x_translate_master_loc(seg: &CSeqMap_CI, master_hr: &CHandleRange) -> Result<CHandleRangeMap, CException> {
        let master_seg_range = TSeqRange::open(seg.get_position(), seg.get_end_position());
        let ref_seg_range = TSeqRange::open(seg.get_ref_position()?, seg.get_ref_end_position()?);
        let reversed = seg.get_ref_minus_strand();
        let shift = if !reversed {
            ref_seg_range.get_from().wrapping_sub(master_seg_range.get_from())
        } else {
            ref_seg_range.get_to().wrapping_add(master_seg_range.get_from())
        };
        let mut hr = CHandleRange::default();
        for (mlit, strand) in master_hr.iter() {
            let mut strand = *strand;
            let mut range = master_seg_range.intersection_with(mlit);
            if !range.empty() {
                if !reversed {
                    range.set_open(range.get_from().wrapping_add(shift), range.get_to_open().wrapping_add(shift));
                } else {
                    if strand != eNa_strand_unknown {
                        strand = reverse(strand);
                    }
                    range.set(shift.wrapping_sub(range.get_to()), shift.wrapping_sub(range.get_from()));
                }
                hr.add_range(range, strand);
            }
        }
        let mut ref_loc = CHandleRangeMap::default();
        if !hr.empty() {
            *ref_loc.set_ranges(&CSeq_id_Handle::get_handle(seg.get_ref_seqid()?)) = hr;
        }
        Ok(ref_loc)
    }

    fn x_search_mapped(&mut self, seg: &CSeqMap_CI, master_id: &CSeq_id_Handle, master_hr: &CHandleRange) -> Result<bool, CException> {
        let ref_loc = Self::x_translate_master_loc(seg, master_hr)?;
        if ref_loc.empty() {
            return Ok(false);
        }
        let ref_id = CSeq_id_Handle::get_handle(seg.get_ref_seqid()?);
        let mut cvt = CSeq_loc_Conversion::new(master_id, seg, &ref_id, &self.m_Scope)?;
        self.x_search_loc(&ref_loc, Some(&mut cvt), false)
    }
}

/// `CAnnotTypes_CI::x_Init`: features on a location
pub fn search_location(scope: &CScope, loc: &CSeq_loc, selector: &SAnnotSelector) -> Result<Vec<CAnnotObject_Ref>, CException> {
    match loc {
        CSeq_loc::e_Whole(id) => {
            if let Some(bh) = scope.get_bioseq_handle(id)? {
                return CAnnot_Collector::search_bioseq(selector, &bh, TSeqRange::get_whole(), eNa_strand_unknown);
            }
        }
        CSeq_loc::e_Int(seq_int) => {
            if let Some(bh) = scope.get_bioseq_handle(&seq_int.id)? {
                let range = TSeqRange::new(seq_int.from, seq_int.to);
                return CAnnot_Collector::search_bioseq(selector, &bh, range, seq_int.strand.unwrap_or(eNa_strand_unknown));
            }
        }
        _ => {}
    }
    let mut master_loc = CHandleRangeMap::default();
    master_loc.add_location(loc, super::handle_range_map::eNoTransSplicing);
    CAnnot_Collector::search_loc(selector, scope, &master_loc)
}
