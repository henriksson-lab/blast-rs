//! objmgr/seq_loc_cvt: locations of features on a segment converted to the sequence that the segment is a part of.
//!
//! The original keeps simple results (an interval, a point, or a mix of intervals) as numbers until the location is needed.
//! Here they are made into a location at once. Left out: graphs and alignments, and `GetNonMappingAsNull()`, which is false.
//!
//! A feature from a table that needs several conversions (`CSeq_loc_Conversion_Set`) is a null pointer in the original.
use super::annot_collector::{CAnnotMapping_Info, CAnnotObject_Ref};
use super::objmgr_exception::CAnnotException;
use super::scope::CScope;
use super::seq_map_ci::CSeqMap_CI;
use super::tse_info::{CAnnotObject_Info, SAnnotObject_Index};
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::*;
use crate::objects::*;
use crate::util::range::TSeqRange;
use crate::util::rangemap::CRangeMultimap;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;
use std::collections::BTreeMap;
use std::sync::Arc;

type TRange = TSeqRange;

// EPartialFlag
/// the interval is partial on the left
const fPartial_from: i32 = 1 << 0;
/// the interval is partial on the right
const fPartial_to: i32 = 1 << 1;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ELocationType {
    eLocation,
    eProduct,
}
pub use ELocationType::*;

#[derive(Clone, Copy, PartialEq, Eq)]
enum EConvertFlag {
    eCnvDefault,
    eCnvAlways,
}
use EConvertFlag::*;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EMappedObjectType {
    eMappedObjType_not_set,
    eMappedObjType_Seq_loc,
    eMappedObjType_Seq_point,
    eMappedObjType_Seq_interval,
    eMappedObjType_Seq_loc_mix,
}
use EMappedObjectType::*;

#[derive(Clone)]
pub struct CSeq_loc_Conversion {
    // Translation parameters:
    //   Source id and bounds:
    m_Src_id_Handle: CSeq_id_Handle,
    m_Src_from: TSeqPos,
    m_Src_to: TSeqPos,
    //   Source to destination shift; numbers wrap around
    m_Shift: TSeqPos,
    m_Reverse: bool,
    //   Destination id, also `m_Dst_loc_Empty`:
    m_Dst_id_Handle: CSeq_id_Handle,
    // Results:
    //   Cumulative results on destination:
    m_TotalRange: TRange,
    m_Partial: bool,
    m_PartialHasUnconvertedId: bool,
    /// Separate flags for left and right truncations of each interval
    m_PartialFlag: i32,
    m_DstFuzz_from: Option<CInt_fuzz>,
    m_DstFuzz_to: Option<CInt_fuzz>,
    //   Last Point, Interval or other simple location's conversion result:
    m_LastType: EMappedObjectType,
    m_LastRange: TRange,
    m_LastStrand: ENa_strand,
    m_SrcLoc: Option<CSeq_loc_mix>,
    // Scope for id resolution:
    m_Scope: CScope,
}

fn s_lim(lim: CInt_fuzz_ELim) -> Option<CInt_fuzz> {
    Some(CInt_fuzz::e_Lim(lim))
}

fn s_reverse_fuzz(fuzz: &CInt_fuzz) -> CInt_fuzz {
    match fuzz {
        CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt) => CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt),
        CInt_fuzz::e_Lim(CInt_fuzz::eLim_gt) => CInt_fuzz::e_Lim(CInt_fuzz::eLim_lt),
        CInt_fuzz::e_Lim(CInt_fuzz::eLim_tr) => CInt_fuzz::e_Lim(CInt_fuzz::eLim_tl),
        CInt_fuzz::e_Lim(CInt_fuzz::eLim_tl) => CInt_fuzz::e_Lim(CInt_fuzz::eLim_tr),
        _ => fuzz.clone(),
    }
}

fn s_is_partial(fuzz: &Option<CInt_fuzz>, limit: CInt_fuzz_ELim) -> bool {
    matches!(fuzz, Some(CInt_fuzz::e_Lim(lim)) if *lim == limit)
}

/// Length of the whole sequence
fn s_get_length(scope: &CScope, id: &CSeq_id) -> Result<TSeqPos, CException> {
    deref(scope.get_bioseq_handle(id)?)?.get_bioseq_length()
}

fn s_strand(strand: ENa_strand) -> Option<ENa_strand> {
    (strand != eNa_strand_unknown).then_some(strand)
}

/// The locations of a mix; other locations are changed to one first.
fn s_convert_to_mix(loc: &mut Option<CSeq_loc>) -> &mut Vec<CSeq_loc> {
    let old = loc.take();
    let dst = loc.insert(match old {
        Some(CSeq_loc::e_Mix(mix)) => CSeq_loc::e_Mix(mix),
        None => CSeq_loc::e_Mix(CSeq_loc_mix::default()),
        Some(CSeq_loc::e_Packed_int(ints)) => CSeq_loc::e_Mix(CSeq_loc_mix(ints.0.into_iter().map(CSeq_loc::e_Int).collect())),
        Some(CSeq_loc::e_Packed_pnt(ppnt)) => {
            let pnt = |&point: &TSeqPos| CSeq_loc::e_Pnt(CSeq_point { point, id: ppnt.id.clone(), fuzz: ppnt.fuzz.clone(), strand: ppnt.strand, ..Default::default() }.into());
            CSeq_loc::e_Mix(CSeq_loc_mix(ppnt.points.iter().map(pnt).collect()))
        }
        Some(loc) => CSeq_loc::e_Mix(CSeq_loc_mix(vec![loc])),
    });
    match dst {
        CSeq_loc::e_Mix(mix) => &mut mix.0,
        _ => unreachable!(),
    }
}

fn s_set_partial_stop(dst: &mut CSeq_loc) -> Result<(), CException> {
    if !dst.is_partial_stop(eExtreme_Biological)? {
        dst.set_partial_stop(true, eExtreme_Biological)?;
    }
    Ok(())
}

fn s_set_partial_start(dst: &mut CSeq_loc) -> Result<(), CException> {
    if !dst.is_partial_start(eExtreme_Biological)? {
        dst.set_partial_start(true, eExtreme_Biological)?;
    }
    Ok(())
}

/// `NeedFullFeature`: the feature has more locations than its own; that is not looked up in a table
fn s_need_full_feature_of(info: &CAnnotObject_Info, loctype: ELocationType) -> Result<bool, CException> {
    if info.get_table_row().is_some() {
        return Ok(loctype == eLocation && matches!(info.get_feat_type(), CSeqFeatData_E_Choice::e_Rna | CSeqFeatData_E_Choice::e_Cdregion));
    }
    Ok(s_need_full_feature(info.get_feat()?, loctype))
}

fn s_need_full_feature(feat: &CSeq_feat, loctype: ELocationType) -> bool {
    loctype == eLocation
        && match &feat.data {
            CSeqFeatData::e_Rna(rna) => matches!(&rna.ext, Some(CRNA_ref_C_Ext::e_TRNA(trna)) if trna.anticodon.is_some()),
            CSeqFeatData::e_Cdregion(cd) => cd.code_break.is_some(),
            _ => false,
        }
}

/// `ConvertCdregion`, `ConvertRna`: a copy of the feature with these locations converted by `convert`
fn s_convert_feature(orig_feat: &CSeq_feat, mut convert: impl FnMut(&CSeq_loc) -> Result<Option<CSeq_loc>, CException>) -> Result<Option<CSeq_feat>, CException> {
    if !s_need_full_feature(orig_feat, eLocation) {
        return Ok(None);
    }
    // InitializeMappedSeq_feat does not know this member
    let mut mapped_feat = CSeq_feat { support: None, ..orig_feat.clone() };
    let mut convert = |loc: &CSeq_loc| Ok::<_, CException>(convert(loc)?.filter(|x| !matches!(x, CSeq_loc::e_not_set)));
    match &mut mapped_feat.data {
        CSeqFeatData::e_Cdregion(new_cd) => {
            let mut mapped_cbs = vec![];
            for it in new_cd.code_break.take().into_iter().flatten() {
                if let Some(loc) = convert(&it.loc)? {
                    mapped_cbs.push(CCode_break { loc, ..it });
                }
            }
            new_cd.code_break = Some(mapped_cbs);
        }
        CSeqFeatData::e_Rna(rna) => {
            if let Some(CRNA_ref_C_Ext::e_TRNA(trna)) = &mut rna.ext
                && let Some(anticodon) = trna.anticodon.take()
            {
                trna.anticodon = convert(&anticodon)?;
            }
        }
        _ => {}
    }
    Ok(Some(mapped_feat))
}

impl CSeq_loc_Conversion {
    /// Create conversion based on a seq-map segment
    pub fn new(dst_id: &CSeq_id_Handle, seg: &CSeqMap_CI, src_id: &CSeq_id_Handle, scope: &CScope) -> Result<Self, CException> {
        // SetConversion
        let m_Src_from = seg.get_ref_position()?;
        let m_Src_to = m_Src_from.wrapping_add(seg.get_length()).wrapping_sub(1);
        let m_Reverse = seg.get_ref_minus_strand();
        Ok(Self::x_new(dst_id, seg.get_position(), src_id, m_Src_from, m_Src_to, m_Reverse, scope))
    }

    /// Create conversion of the range from `src_start` on to `dst_rg`
    pub fn from_range(dst_id: &CSeq_id_Handle, dst_rg: &TRange, src_id: &CSeq_id_Handle, src_start: TSeqPos, reverse: bool, scope: &CScope) -> Self {
        let src_to = src_start.wrapping_add(dst_rg.get_length()).wrapping_sub(1);
        Self::x_new(dst_id, dst_rg.get_from(), src_id, src_start, src_to, reverse, scope)
    }

    fn x_new(dst_id: &CSeq_id_Handle, dst_from: TSeqPos, src_id: &CSeq_id_Handle, m_Src_from: TSeqPos, m_Src_to: TSeqPos, m_Reverse: bool, scope: &CScope) -> Self {
        let m_Shift = if !m_Reverse { dst_from.wrapping_sub(m_Src_from) } else { dst_from.wrapping_add(m_Src_to) };
        CSeq_loc_Conversion {
            m_Src_id_Handle: src_id.clone(),
            m_Src_from,
            m_Src_to,
            m_Shift,
            m_Reverse,
            m_Dst_id_Handle: dst_id.clone(),
            m_TotalRange: TRange::get_empty(),
            m_Partial: false,
            m_PartialHasUnconvertedId: false,
            m_PartialFlag: 0,
            m_DstFuzz_from: None,
            m_DstFuzz_to: None,
            m_LastType: eMappedObjType_not_set,
            m_LastRange: TRange::get_empty(),
            m_LastStrand: eNa_strand_unknown,
            m_SrcLoc: None,
            m_Scope: scope.clone(),
        }
    }

    /// `CombineWith`: this conversion, and then the other one
    pub fn combine_with(&mut self, cvt: &mut CSeq_loc_Conversion) {
        let dst_rg = self.x_shift_range(self.m_Src_from, self.m_Src_to);
        let overlap = dst_rg.intersection_with(&TRange::new(cvt.m_Src_from, cvt.m_Src_to));
        let new_dst_from = cvt.convert_pos(overlap.get_from()).unwrap_or(kInvalidSeqPos);
        let new_reverse = if cvt.m_Reverse { !self.m_Reverse } else { self.m_Reverse };
        if overlap.get_from() > dst_rg.get_from() {
            // Truncated range
            let l_trunc = overlap.get_from() - dst_rg.get_from();
            if !self.m_Reverse {
                self.m_Src_from = self.m_Src_from.wrapping_add(l_trunc);
            } else {
                self.m_Src_to = self.m_Src_to.wrapping_sub(l_trunc);
            }
        }
        if overlap.get_to() < dst_rg.get_to() {
            // Truncated range
            let r_trunc = dst_rg.get_to() - overlap.get_to();
            if !self.m_Reverse {
                self.m_Src_to = self.m_Src_to.wrapping_sub(r_trunc);
            } else {
                self.m_Src_from = self.m_Src_from.wrapping_add(r_trunc);
            }
        }
        self.m_Reverse = new_reverse;
        self.m_Shift = if !self.m_Reverse { new_dst_from.wrapping_sub(self.m_Src_from) } else { new_dst_from.wrapping_add(self.m_Src_to) };
        self.m_Dst_id_Handle = cvt.m_Dst_id_Handle.clone();
        cvt.reset();
        self.reset();
    }

    fn reset_keep_partial(&mut self) {
        self.m_TotalRange = TRange::get_empty();
        self.m_PartialFlag = 0;
        self.m_DstFuzz_from = None;
        self.m_DstFuzz_to = None;
    }

    fn reset(&mut self) {
        self.reset_keep_partial();
        self.m_Partial = false;
        self.m_PartialHasUnconvertedId = false;
    }

    pub fn is_partial(&self) -> bool {
        self.m_Partial
    }

    pub fn set_src_id(&mut self, src: &CSeq_id_Handle) {
        self.m_Src_id_Handle = src.clone();
    }

    fn is_special_loc(&self) -> bool {
        self.m_LastType >= eMappedObjType_Seq_point
    }

    fn get_dst_id(&self) -> CSeq_id {
        self.m_Dst_id_Handle.get_seq_id().clone()
    }

    fn good_src_id(&mut self, id: &CSeq_id) -> bool {
        if self.m_Src_id_Handle == CSeq_id_Handle::get_handle(id) {
            return true;
        }
        self.m_Partial = true;
        self.m_PartialHasUnconvertedId = true;
        false
    }

    fn convert_pos(&mut self, src_pos: TSeqPos) -> Option<TSeqPos> {
        if src_pos < self.m_Src_from || src_pos > self.m_Src_to {
            self.m_Partial = true;
            return None;
        }
        Some(self.x_shift(src_pos))
    }

    fn x_shift(&self, src_pos: TSeqPos) -> TSeqPos {
        if !self.m_Reverse { self.m_Shift.wrapping_add(src_pos) } else { self.m_Shift.wrapping_sub(src_pos) }
    }

    /// The range on the destination
    fn x_shift_range(&self, src_from: TSeqPos, src_to: TSeqPos) -> TRange {
        let (from, to) = (self.x_shift(src_from), self.x_shift(src_to));
        if !self.m_Reverse { TRange::new(from, to) } else { TRange::new(to, from) }
    }

    fn convert_strand(&self, strand: ENa_strand) -> ENa_strand {
        if self.m_Reverse { reverse(strand) } else { strand }
    }

    fn convert_point(&mut self, src: &CSeq_point) -> bool {
        let strand = src.strand.unwrap_or(eNa_strand_unknown);
        let ret = self.good_src_id(&src.id) && self.convert_point_pos(src.point, strand);
        if ret && let Some(fuzz) = &src.fuzz {
            self.m_DstFuzz_from = Some(if self.m_Reverse { s_reverse_fuzz(fuzz) } else { fuzz.clone() });
            // normalize left and right fuzz values
            if s_is_partial(&self.m_DstFuzz_from, CInt_fuzz::eLim_lt) {
                self.m_DstFuzz_from = None;
                self.m_PartialFlag |= fPartial_from;
            }
        }
        ret
    }

    fn convert_interval(&mut self, src: &CSeq_interval) -> bool {
        let strand = src.strand.unwrap_or(eNa_strand_unknown);
        let ret = self.good_src_id(&src.id) && self.convert_interval_pos(src.from, src.to, strand);
        if ret {
            let (mut from, mut to) = (src.fuzz_from.clone(), src.fuzz_to.clone());
            if self.m_Reverse {
                (from, to) = (to.as_ref().map(s_reverse_fuzz), from.as_ref().map(s_reverse_fuzz));
            }
            if self.m_PartialFlag & fPartial_from == 0 && from.is_some() {
                self.m_DstFuzz_from = from;
            }
            if self.m_PartialFlag & fPartial_to == 0 && to.is_some() {
                self.m_DstFuzz_to = to;
            }
            // normalize left and right fuzz values
            if s_is_partial(&self.m_DstFuzz_from, CInt_fuzz::eLim_lt) {
                self.m_DstFuzz_from = None;
                self.m_PartialFlag |= fPartial_from;
            }
            if s_is_partial(&self.m_DstFuzz_to, CInt_fuzz::eLim_gt) {
                self.m_DstFuzz_to = None;
                self.m_PartialFlag |= fPartial_to;
            }
        }
        ret
    }

    /// `ConvertPoint(src_pos, src_strand)`
    fn convert_point_pos(&mut self, src_pos: TSeqPos, src_strand: ENa_strand) -> bool {
        self.m_PartialFlag = 0;
        self.m_DstFuzz_from = None;
        self.m_DstFuzz_to = None;
        let Some(dst_pos) = self.convert_pos(src_pos) else { return false };
        self.m_LastStrand = self.convert_strand(src_strand);
        self.m_LastType = eMappedObjType_Seq_point;
        self.m_LastRange = TRange::new(dst_pos, dst_pos);
        self.m_TotalRange.combine_with(&self.m_LastRange);
        true
    }

    /// `ConvertInterval(src_from, src_to, src_strand)`
    fn convert_interval_pos(&mut self, mut src_from: TSeqPos, mut src_to: TSeqPos, src_strand: ENa_strand) -> bool {
        self.m_PartialFlag = 0;
        self.m_DstFuzz_from = None;
        self.m_DstFuzz_to = None;
        let mut partial_from = false;
        let mut partial_to = false;
        if src_from < self.m_Src_from {
            self.m_Partial = true;
            partial_from = true;
            src_from = self.m_Src_from;
        }
        if src_to > self.m_Src_to {
            self.m_Partial = true;
            partial_to = true;
            src_to = self.m_Src_to;
        }
        if src_from > src_to {
            self.m_Partial = true;
            return false;
        }
        self.m_LastStrand = self.convert_strand(src_strand);
        if self.m_Reverse {
            std::mem::swap(&mut partial_from, &mut partial_to);
        }
        self.m_LastType = eMappedObjType_Seq_interval;
        self.m_LastRange = self.x_shift_range(src_from, src_to);
        self.m_TotalRange.combine_with(&self.m_LastRange);
        if partial_from {
            self.m_PartialFlag |= fPartial_from;
        }
        if partial_to {
            self.m_PartialFlag |= fPartial_to;
        }
        true
    }

    /// `CheckDstInterval`, `CheckDstPoint`, `CheckDstMix`
    fn x_check_dst(&mut self, r#type: EMappedObjectType) -> Result<(), CException> {
        if self.m_LastType != r#type {
            NCBI_THROW!(CAnnotException, eBadLocation, "Wrong last location type");
        }
        self.m_LastType = eMappedObjType_not_set;
        Ok(())
    }

    fn get_dst_interval(&mut self) -> Result<CSeq_interval, CException> {
        self.x_check_dst(eMappedObjType_Seq_interval)?;
        Ok(CSeq_interval {
            id: self.get_dst_id(),
            from: self.m_LastRange.get_from(),
            to: self.m_LastRange.get_to(),
            strand: s_strand(self.m_LastStrand),
            fuzz_from: if self.m_PartialFlag & fPartial_from != 0 { s_lim(CInt_fuzz::eLim_lt) } else { self.m_DstFuzz_from.clone() },
            fuzz_to: if self.m_PartialFlag & fPartial_to != 0 { s_lim(CInt_fuzz::eLim_gt) } else { self.m_DstFuzz_to.clone() },
            ..Default::default()
        })
    }

    fn get_dst_point(&mut self) -> Result<CSeq_point, CException> {
        self.x_check_dst(eMappedObjType_Seq_point)?;
        // Points can not be partial
        Ok(CSeq_point {
            id: self.get_dst_id(),
            point: self.m_LastRange.get_from(),
            strand: s_strand(self.m_LastStrand),
            fuzz: if self.m_PartialFlag & fPartial_from != 0 { s_lim(CInt_fuzz::eLim_lt) } else { self.m_DstFuzz_from.clone() },
            ..Default::default()
        })
    }

    /// All locations are intervals.
    fn make_dst_mix(&self, src: &CSeq_loc_mix) -> CSeq_loc_mix {
        let convert = |it: &CSeq_loc| {
            let CSeq_loc::e_Int(src_int) = it else { unreachable!() };
            let range = self.x_shift_range(src_int.from, src_int.to);
            let strand = s_strand(self.convert_strand(src_int.strand.unwrap_or(eNa_strand_unknown)));
            CSeq_loc::e_Int(CSeq_interval { id: self.get_dst_id(), from: range.get_from(), to: range.get_to(), strand, ..Default::default() })
        };
        CSeq_loc_mix(src.0.iter().map(convert).collect())
    }

    fn get_dst_mix(&mut self) -> Result<CSeq_loc_mix, CException> {
        self.x_check_dst(eMappedObjType_Seq_loc_mix)?;
        let src = self.m_SrcLoc.take().unwrap_or_default();
        Ok(self.make_dst_mix(&src))
    }

    fn set_dst_loc(&mut self, dst: &mut Option<CSeq_loc>) -> Result<(), CException> {
        if dst.is_none() {
            *dst = match self.m_LastType {
                eMappedObjType_Seq_interval => Some(CSeq_loc::e_Int(self.get_dst_interval()?)),
                eMappedObjType_Seq_point => Some(CSeq_loc::e_Pnt(self.get_dst_point()?.into())),
                eMappedObjType_Seq_loc_mix => Some(CSeq_loc::e_Mix(self.get_dst_mix()?)),
                _ => None,
            };
        }
        Ok(())
    }

    fn convert_packed_int(&mut self, src_ints: &CPacked_seqint) -> Result<Option<CSeq_loc>, CException> {
        let mut dst: Option<CSeq_loc> = None;
        let mut last_truncated = false;
        for i in &src_ints.0 {
            if self.convert_interval(i) {
                let mut dst_int = self.get_dst_interval()?;
                if last_truncated && !dst_int.is_partial_start(eExtreme_Biological) {
                    dst_int.set_partial_start(true, eExtreme_Biological);
                }
                if let CSeq_loc::e_Packed_int(ints) = dst.get_or_insert_with(|| CSeq_loc::e_Packed_int(CPacked_seqint::default())) {
                    ints.0.push(dst_int);
                }
                last_truncated = false;
            } else {
                if last_truncated {
                    continue;
                }
                if let Some(dst) = &mut dst {
                    s_set_partial_stop(dst)?;
                }
                last_truncated = true;
            }
        }
        Ok(dst)
    }

    fn convert_packed_pnt(&mut self, src_pack_pnts: &CPacked_seqpnt) -> Option<CSeq_loc> {
        if !self.good_src_id(&src_pack_pnts.id) {
            return None;
        }
        let mut points = vec![];
        for &i in &src_pack_pnts.points {
            if let Some(dst_pos) = self.convert_pos(i) {
                points.push(dst_pos);
                self.m_TotalRange.combine_with(&TRange::new(dst_pos, dst_pos));
            }
        }
        if points.is_empty() {
            return None;
        }
        let fuzz = src_pack_pnts.fuzz.as_ref().map(|fuzz| if self.m_Reverse { s_reverse_fuzz(fuzz) } else { fuzz.clone() });
        let strand = src_pack_pnts.strand.map(|strand| self.convert_strand(strand));
        Some(CSeq_loc::e_Packed_pnt(CPacked_seqpnt { id: self.get_dst_id(), points, strand, fuzz, ..Default::default() }.into()))
    }

    /// Intervals without fuzz on one strand in order, all inside the segment
    fn convert_simple_mix(&mut self, src: &CSeq_loc_mix) -> bool {
        let Some(CSeq_loc::e_Int(first_int)) = src.0.first() else { return false };
        let src_strand = first_int.strand.unwrap_or(eNa_strand_unknown);
        let forward = !is_reverse(src_strand);
        let mut prev_pos = if forward { self.m_Src_from } else { self.m_Src_to };
        for i in &src.0 {
            let CSeq_loc::e_Int(cur_int) = i else { return false };
            if cur_int.fuzz_from.is_some() || cur_int.fuzz_to.is_some() {
                return false;
            }
            if !self.good_src_id(&cur_int.id) {
                return false;
            }
            if cur_int.strand.unwrap_or(eNa_strand_unknown) != src_strand {
                return false;
            }
            let (from, to) = (cur_int.from, cur_int.to);
            if to < from {
                return false;
            }
            if forward {
                if from < prev_pos || to > self.m_Src_to {
                    return false;
                }
                prev_pos = to.wrapping_add(1);
            } else {
                if to > prev_pos || from < self.m_Src_from {
                    return false;
                }
                prev_pos = from.wrapping_sub(1);
            }
        }
        let (src_from, src_to) = if forward { (first_int.from, prev_pos.wrapping_sub(1)) } else { (prev_pos.wrapping_add(1), first_int.to) };
        self.m_PartialFlag = 0;
        self.m_DstFuzz_from = None;
        self.m_DstFuzz_to = None;
        self.m_LastStrand = self.convert_strand(src_strand);
        self.m_LastType = eMappedObjType_Seq_loc_mix;
        self.m_SrcLoc = Some(src.clone());
        self.m_LastRange = self.x_shift_range(src_from, src_to);
        self.m_TotalRange.combine_with(&self.m_LastRange);
        true
    }

    fn convert_mix(&mut self, src: &CSeq_loc_mix, flag: EConvertFlag) -> Result<Option<CSeq_loc>, CException> {
        if flag != eCnvAlways && self.convert_simple_mix(src) {
            return Ok(None);
        }
        let mut dst: Option<CSeq_loc> = None;
        let mut last_truncated = false;
        for i in &src.0 {
            if let Some(mut dst_loc) = self.convert(i, eCnvAlways)? {
                let dst_mix = s_convert_to_mix(&mut dst);
                if last_truncated {
                    s_set_partial_start(&mut dst_loc)?;
                }
                dst_mix.push(dst_loc);
                last_truncated = false;
            } else {
                if last_truncated {
                    continue;
                }
                if let Some(dst) = &mut dst {
                    s_set_partial_stop(dst)?;
                }
                last_truncated = true;
            }
        }
        Ok(dst)
    }

    fn convert_equiv(&mut self, src: &CSeq_loc_equiv) -> Result<Option<CSeq_loc>, CException> {
        let mut dst_equiv = vec![];
        for i in &src.0 {
            dst_equiv.extend(self.convert(i, eCnvAlways)?);
        }
        Ok((!dst_equiv.is_empty()).then(|| CSeq_loc::e_Equiv(CSeq_loc_equiv(dst_equiv))))
    }

    fn convert_bond(&mut self, src_bond: &CSeq_bond) -> Result<Option<CSeq_loc>, CException> {
        let mut dst_bond: Option<Box<CSeq_bond>> = None;
        if self.convert_point(&src_bond.a) {
            dst_bond = Some(CSeq_bond { a: self.get_dst_point()?, b: src_bond.b.clone(), ..Default::default() }.into());
        }
        if let Some(b) = &src_bond.b
            && self.convert_point(b)
        {
            let b = Some(self.get_dst_point()?);
            dst_bond.get_or_insert_with(|| CSeq_bond { a: src_bond.a.clone(), ..Default::default() }.into()).b = b;
        }
        Ok(dst_bond.map(CSeq_loc::e_Bond))
    }

    /// The converted location. Without `eCnvAlways` a simple result is only in the `m_Last..` members.
    fn convert(&mut self, src: &CSeq_loc, flag: EConvertFlag) -> Result<Option<CSeq_loc>, CException> {
        self.m_LastType = eMappedObjType_Seq_loc;
        let mut dst = match src {
            // Nothing to do, although this should never happen -- the seq_loc is intersecting with the conv. loc.
            CSeq_loc::e_not_set | CSeq_loc::e_Feat(_) => None,
            CSeq_loc::e_Null(_) => Some(CSeq_loc::e_Null(())),
            CSeq_loc::e_Empty(id) => self.good_src_id(id).then(|| CSeq_loc::e_Empty(self.get_dst_id())),
            CSeq_loc::e_Whole(src_id) => {
                // Convert to the allowed master seq interval
                if self.good_src_id(src_id) {
                    let length = s_get_length(&self.m_Scope, src_id)?;
                    self.convert_interval_pos(0, length.wrapping_sub(1), eNa_strand_unknown);
                }
                None
            }
            CSeq_loc::e_Int(int) => {
                self.convert_interval(int);
                None
            }
            CSeq_loc::e_Pnt(pnt) => {
                self.convert_point(pnt);
                None
            }
            CSeq_loc::e_Packed_int(ints) => self.convert_packed_int(ints)?,
            CSeq_loc::e_Packed_pnt(pnts) => self.convert_packed_pnt(pnts),
            CSeq_loc::e_Mix(mix) => self.convert_mix(mix, flag)?,
            CSeq_loc::e_Equiv(equiv) => self.convert_equiv(equiv)?,
            CSeq_loc::e_Bond(bond) => self.convert_bond(bond)?,
        };
        if flag == eCnvAlways && self.is_special_loc() {
            self.set_dst_loc(&mut dst)?;
        }
        Ok(dst)
    }

    /// `Convert(ref, loctype)`
    pub fn convert_ref(&mut self, r#ref: &mut CAnnotObject_Ref, loctype: ELocationType) -> Result<(), CException> {
        self.x_convert_ref(r#ref, loctype, eCnvDefault, None)
    }

    /// `Convert(ref, loctype, id, range, index)`
    pub fn convert_ref_with_index(&mut self, r#ref: &mut CAnnotObject_Ref, loctype: ELocationType, id: &CSeq_id_Handle, range: &TRange, index: &SAnnotObject_Index) -> Result<(), CException> {
        self.x_convert_ref(r#ref, loctype, eCnvAlways, Some((id, range, index)))
    }

    fn convert_simple_loc(&mut self, src_id: &CSeq_id_Handle, src_range: &TRange, src_index: &SAnnotObject_Index) -> Result<(), CException> {
        if *src_id != self.m_Src_id_Handle {
            self.m_Partial = true;
            self.m_PartialHasUnconvertedId = true;
            return Ok(());
        }
        let strand = match src_index.m_Flags & SAnnotObject_Index::fStrand_both {
            SAnnotObject_Index::fStrand_plus => eNa_strand_plus,
            SAnnotObject_Index::fStrand_minus => eNa_strand_minus,
            _ => eNa_strand_unknown,
        };
        match src_index.get_simple_location() {
            SAnnotObject_Index::fLocation_Point => self.convert_point_pos(src_range.get_from(), strand),
            SAnnotObject_Index::fLocation_Interval => self.convert_interval_pos(src_range.get_from(), src_range.get_to(), strand),
            _ => {
                let length = s_get_length(&self.m_Scope, src_id.get_seq_id())?;
                self.convert_interval_pos(0, length.wrapping_sub(1), eNa_strand_unknown)
            }
        };
        Ok(())
    }

    /// The constructor of `CAnnotObject_Ref` for a row of a sorted table
    pub(super) fn convert_sorted_row(&mut self, map_info: &mut CAnnotMapping_Info, src_range: &TRange, src_strand: ENa_strand) -> Result<(), CException> {
        self.reset();
        if src_range.get_length() == 1 {
            self.convert_point_pos(src_range.get_from(), src_strand);
        } else {
            self.convert_interval_pos(src_range.get_from(), src_range.get_to(), src_strand);
        }
        self.x_set_mapped_location(map_info, eLocation, None, None)
    }

    /// `full_flag`: how the location is converted for features that have others, too
    fn x_convert_ref(&mut self, r#ref: &mut CAnnotObject_Ref, loctype: ELocationType, full_flag: EConvertFlag, index: Option<(&CSeq_id_Handle, &TRange, &SAnnotObject_Index)>) -> Result<(), CException> {
        self.reset();
        let info = r#ref.get_annot_object_info();
        let mut mapped_feat = None;
        let flag = if s_need_full_feature_of(info, loctype)? {
            let feat = info.get_feat()?;
            mapped_feat = s_convert_feature(feat, |loc| {
                let ret = self.convert(loc, eCnvAlways);
                // Preserve partial flag
                self.reset_keep_partial();
                ret
            })?;
            full_flag
        } else if let Some((id, range, index)) = index.filter(|x| x.2.get_simple_location() != 0) {
            // simple conversion of location is possible
            self.convert_simple_loc(id, range, index)?;
            return self.x_set_mapped_location(&mut r#ref.m_MappingInfo, loctype, None, None);
        } else {
            eCnvDefault
        };
        let mapped_loc = match info.get_table_row() {
            Some(row) => {
                let columns = if loctype == eLocation { row.m_Table.get_location() } else { row.m_Table.get_product() };
                self.convert(&columns.make_seq_loc(row.m_Row)?, flag)?
            }
            None => {
                let feat = info.get_feat()?;
                self.convert(if loctype == eLocation { &feat.location } else { deref(feat.product.as_ref())? }, flag)?
            }
        };
        self.x_set_mapped_location(&mut r#ref.m_MappingInfo, loctype, mapped_loc, mapped_feat)
    }

    /// `SetMappedLocation`
    fn x_set_mapped_location(&mut self, map_info: &mut CAnnotMapping_Info, loctype: ELocationType, mut mapped_loc: Option<CSeq_loc>, mapped_feat: Option<CSeq_feat>) -> Result<(), CException> {
        map_info.m_Product = loctype == eProduct;
        map_info.m_Partial |= self.m_Partial;
        map_info.m_TotalRange = self.m_TotalRange;
        map_info.m_NeedsUpdate = false;
        if self.is_special_loc() {
            map_info.m_NeedsUpdate = self.m_DstFuzz_from.is_none() && self.m_DstFuzz_to.is_none() && mapped_feat.is_none();
            mapped_loc = None;
            if map_info.m_NeedsUpdate {
                // `m_MappedStrand` is a Uint1
                self.m_LastStrand &= 0xff;
            }
            self.set_dst_loc(&mut mapped_loc)?;
            self.m_LastType = eMappedObjType_not_set;
        } else if mapped_loc.is_none() && self.m_Partial {
            // set empty location
            mapped_loc = Some(CSeq_loc::e_Empty(self.get_dst_id()));
        }
        map_info.set_mapped(mapped_loc, mapped_feat);
        Ok(())
    }
}

/// special index value meaning that the conversion should be applied to all location indexes
pub const kAllIndexes: u32 = u32::MAX;

/// Several conversions, for locations on several segments or sequences
pub struct CSeq_loc_Conversion_Set {
    m_Conversions: Vec<CSeq_loc_Conversion>,
    /// for the first conversion
    m_SingleIndex: u32,
    /// Conversions by location index
    m_CvtByIndex: BTreeMap<u32, BTreeMap<CSeq_id_Handle, CRangeMultimap<usize>>>,
    m_Partial: bool,
    m_PartialHasUnconvertedId: bool,
    m_TotalRange: TRange,
    m_Scope: CScope,
}

impl CSeq_loc_Conversion_Set {
    pub fn new(scope: &CScope) -> Self {
        CSeq_loc_Conversion_Set {
            m_Conversions: vec![],
            m_SingleIndex: 0,
            m_CvtByIndex: BTreeMap::new(),
            m_Partial: false,
            m_PartialHasUnconvertedId: false,
            m_TotalRange: TRange::get_empty(),
            m_Scope: scope.clone(),
        }
    }

    pub fn is_partial(&self) -> bool {
        self.m_Partial
    }

    pub fn has_unconverted_id(&self) -> bool {
        self.m_PartialHasUnconvertedId
    }

    pub fn add(&mut self, cvt: CSeq_loc_Conversion, loc_index: u32) -> Result<(), CException> {
        self.m_Conversions.push(cvt);
        let number = self.m_Conversions.len() - 1;
        if number == 0 {
            self.m_SingleIndex = loc_index;
            return Ok(());
        } else if self.m_CvtByIndex.is_empty() {
            self.x_add(0, self.m_SingleIndex)?;
        }
        self.x_add(number, loc_index)
    }

    fn x_add(&mut self, number: usize, loc_index: u32) -> Result<(), CException> {
        let cvt = &self.m_Conversions[number];
        let ranges = self.m_CvtByIndex.entry(loc_index).or_default().entry(cvt.m_Src_id_Handle.clone()).or_default();
        ranges.insert(TRange::new(cvt.m_Src_from, cvt.m_Src_to), number)
    }

    /// All conversions for a range, in the order of the original's iterator
    fn begin_ranges(&mut self, id: &CSeq_id, from: TSeqPos, to: TSeqPos, loc_index: u32) -> Vec<usize> {
        let id_map = self.m_CvtByIndex.get(&loc_index).or_else(|| self.m_CvtByIndex.get(&kAllIndexes));
        match id_map.and_then(|x| x.get(&CSeq_id_Handle::get_handle(id))) {
            Some(ranges) => ranges.begin(TRange::new(from, to)).map(|x| *x.1).collect(),
            None => {
                self.m_PartialHasUnconvertedId = true;
                vec![]
            }
        }
    }

    fn reset(&mut self) {
        self.m_TotalRange = TRange::get_empty();
        self.m_Partial = false;
        self.m_PartialHasUnconvertedId = false;
    }

    /// `Convert(ref, loctype)`
    pub fn convert_ref(&mut self, r#ref: &mut CAnnotObject_Ref, loctype: ELocationType) -> Result<(), CException> {
        if self.m_Conversions.is_empty() {
            // Special case - empty set for filtering duplicates only, no mapping required
            return Ok(());
        }
        if self.m_CvtByIndex.is_empty() {
            // No multiple mappings
            let single = &mut self.m_Conversions[0];
            single.convert_ref(r#ref, loctype)?;
            self.m_Partial = single.m_Partial;
            self.m_PartialHasUnconvertedId = single.m_PartialHasUnconvertedId;
            self.m_TotalRange = single.m_TotalRange;
            return Ok(());
        }
        self.reset();
        let feat = r#ref.get_annot_object_info().get_feat()?;
        let (mapped_feat, src_loc, loc_index) = if loctype != eProduct {
            let mapped_feat = s_convert_feature(feat, |loc| {
                let ret = self.convert(loc, 0);
                self.m_TotalRange = TRange::get_empty();
                Ok(Some(ret?.0))
            })?;
            (mapped_feat, &feat.location, 0)
        } else {
            (None, deref(feat.product.as_ref())?, 1)
        };
        let mapped_loc = self.convert(src_loc, loc_index)?.0;
        let map_info = &mut r#ref.m_MappingInfo;
        map_info.m_Product = loctype == eProduct;
        map_info.m_Partial |= self.m_Partial;
        map_info.m_TotalRange = self.m_TotalRange;
        map_info.set_mapped(Some(mapped_loc), mapped_feat);
        Ok(())
    }

    fn convert_point(&mut self, src: &CSeq_point, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut res = false;
        for mit in self.begin_ranges(&src.id, src.point, src.point, loc_index) {
            let cvt = &mut self.m_Conversions[mit];
            cvt.reset();
            if cvt.convert_point(src) {
                *dst = CSeq_loc::e_Pnt(cvt.get_dst_point()?.into());
                self.m_TotalRange.combine_with(&cvt.m_TotalRange);
                res = true;
                break;
            }
        }
        self.m_Partial |= !res;
        Ok(res)
    }

    fn convert_interval(&mut self, src: &CSeq_interval, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut ints: Vec<CSeq_interval> = vec![];
        let mut total_range = TRange::get_empty();
        let revert_order = src.strand.is_some_and(is_reverse);
        let mut res = false;
        let mut cvts = self.begin_ranges(&src.id, src.from, src.to, loc_index);
        let all = &mut self.m_Conversions;
        if revert_order {
            // FConversions_ReverseLess
            cvts.reverse();
            cvts.sort_by(|&a, &b| all[b].m_Src_to.cmp(&all[a].m_Src_to).then(all[a].m_Src_from.cmp(&all[b].m_Src_from)));
        } else {
            // FConversions_Less
            cvts.sort_by(|&a, &b| all[a].m_Src_from.cmp(&all[b].m_Src_from).then(all[b].m_Src_to.cmp(&all[a].m_Src_to)));
        }
        cvts.dedup_by(|a, b| all[*a].m_Src_from == all[*b].m_Src_from && all[*a].m_Src_to == all[*b].m_Src_to);
        let mut last_to = kInvalidSeqPos;
        for it in cvts {
            let cvt = &mut all[it];
            cvt.reset();
            if cvt.convert_interval(src) {
                let mut mapped = cvt.get_dst_interval()?;
                let joins = if revert_order { cvt.m_Src_to == last_to.wrapping_sub(1) } else { cvt.m_Src_from == last_to.wrapping_add(1) };
                if joins && let Some(last_int) = ints.last_mut() {
                    last_int.set_partial_stop(false, eExtreme_Biological);
                    mapped.set_partial_start(false, eExtreme_Biological);
                }
                last_to = if revert_order { cvt.m_Src_from } else { cvt.m_Src_to };
                ints.push(mapped);
                total_range.combine_with(&cvt.m_TotalRange);
                res = true;
            }
        }
        if ints.len() > 1 {
            *dst = CSeq_loc::e_Packed_int(CPacked_seqint(ints));
        } else if let Some(int) = ints.pop() {
            *dst = CSeq_loc::e_Int(int);
        }
        self.m_TotalRange.combine_with(&total_range);
        // does not guarantee the whole interval is mapped, but should work in normal situations
        self.m_Partial |= !res || src.get_length() > total_range.get_length();
        Ok(res)
    }

    fn convert_packed_int(&mut self, src_ints: &CPacked_seqint, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut res = false;
        *dst = CSeq_loc::e_Packed_int(CPacked_seqint::default());
        let mut last_truncated = false;
        for i in &src_ints.0 {
            let mut dst_int = CSeq_loc::e_not_set;
            let mapped = self.convert_interval(i, &mut dst_int, loc_index)?;
            if mapped {
                if last_truncated {
                    s_set_partial_start(&mut dst_int)?;
                }
                if let CSeq_loc::e_Packed_int(dst_ints) = dst {
                    match dst_int {
                        CSeq_loc::e_Int(int) => dst_ints.0.push(int),
                        CSeq_loc::e_Packed_int(ints) => dst_ints.0.extend(ints.0),
                        _ => {}
                    }
                }
            } else {
                if last_truncated {
                    continue;
                }
                s_set_partial_stop(dst)?;
            }
            self.m_Partial |= !mapped;
            res |= mapped;
            last_truncated = !mapped;
        }
        Ok(res)
    }

    fn convert_packed_pnt(&mut self, src_pack_pnts: &CPacked_seqpnt, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut res = false;
        // using mix, not point, since mappings may have different strand, fuzz etc.
        let mut locs = vec![];
        for &i in &src_pack_pnts.points {
            let mut mapped = false;
            for mit in self.begin_ranges(&src_pack_pnts.id, i, i, loc_index) {
                let cvt = &mut self.m_Conversions[mit];
                cvt.reset();
                if !cvt.good_src_id(&src_pack_pnts.id) {
                    continue;
                }
                // The original compares the bool result with kInvalidSeqPos, so that it never sees a failure here. There is
                // none for a point in the range of the conversion.
                cvt.convert_point_pos(i, src_pack_pnts.strand.unwrap_or(eNa_strand_unknown));
                locs.push(CSeq_loc::e_Pnt(cvt.get_dst_point()?.into()));
                self.m_TotalRange.combine_with(&cvt.m_TotalRange);
                mapped = true;
                break;
            }
            self.m_Partial |= !mapped;
            res |= mapped;
        }
        *dst = CSeq_loc::e_Mix(CSeq_loc_mix(locs));
        Ok(res)
    }

    fn convert_mix(&mut self, src: &CSeq_loc_mix, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut res = false;
        *dst = CSeq_loc::e_Mix(CSeq_loc_mix::default());
        let mut last_truncated = false;
        for i in &src.0 {
            let (mut dst_loc, mapped) = self.convert(i, loc_index)?;
            if mapped {
                if last_truncated {
                    s_set_partial_start(&mut dst_loc)?;
                }
                if let CSeq_loc::e_Mix(dst_mix) = dst {
                    dst_mix.0.push(dst_loc);
                }
                res = true;
                last_truncated = false;
            } else {
                if last_truncated {
                    continue;
                }
                s_set_partial_stop(dst)?;
                last_truncated = true;
            }
        }
        self.m_Partial |= !res;
        Ok(res)
    }

    fn convert_equiv(&mut self, src: &CSeq_loc_equiv, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut dst_equiv = vec![];
        for i in &src.0 {
            let (dst_loc, mapped) = self.convert(i, loc_index)?;
            if mapped {
                dst_equiv.push(dst_loc);
            }
        }
        let res = !dst_equiv.is_empty();
        *dst = CSeq_loc::e_Equiv(CSeq_loc_equiv(dst_equiv));
        self.m_Partial |= !res;
        Ok(res)
    }

    fn convert_bond(&mut self, src_bond: &CSeq_bond, dst: &mut CSeq_loc, loc_index: u32) -> Result<bool, CException> {
        let mut convert = |src: &CSeq_point| -> Result<Option<CSeq_point>, CException> {
            for mit in self.begin_ranges(&src.id, src.point, src.point, loc_index) {
                let cvt = &mut self.m_Conversions[mit];
                cvt.reset();
                if cvt.convert_point(src) {
                    let pnt = cvt.get_dst_point()?;
                    self.m_TotalRange.combine_with(&cvt.m_TotalRange);
                    return Ok(Some(pnt));
                }
            }
            Ok(None)
        };
        let pnt_a = convert(&src_bond.a)?;
        let pnt_b = src_bond.b.as_ref().map(convert).transpose()?.flatten();
        self.m_Partial |= pnt_a.is_none() || pnt_b.is_none();
        let res = pnt_a.is_some() || pnt_b.is_some();
        let dst_bond = if res { CSeq_bond { a: pnt_a.unwrap_or_else(|| src_bond.a.clone()), b: pnt_b.or_else(|| src_bond.b.clone()), ..Default::default() } } else { CSeq_bond::default() };
        *dst = CSeq_loc::e_Bond(dst_bond.into());
        Ok(res)
    }

    /// `Convert(src, dst, loc_index)`: the location, and if anything was converted
    fn convert(&mut self, src: &CSeq_loc, loc_index: u32) -> Result<(CSeq_loc, bool), CException> {
        let mut dst = CSeq_loc::e_not_set;
        let res = match src {
            // Nothing to do, although this should never happen -- the seq_loc is intersecting with the conv. loc.
            CSeq_loc::e_not_set | CSeq_loc::e_Feat(_) => false,
            CSeq_loc::e_Null(_) => {
                dst = CSeq_loc::e_Null(());
                true
            }
            CSeq_loc::e_Empty(id) => {
                let mut res = false;
                for mit in self.begin_ranges(id, TRange::get_whole_from(), TRange::get_whole_to(), loc_index) {
                    let cvt = &mut self.m_Conversions[mit];
                    cvt.reset();
                    if cvt.good_src_id(id) {
                        dst = CSeq_loc::e_Empty(cvt.get_dst_id());
                        res = true;
                        break;
                    }
                }
                res
            }
            CSeq_loc::e_Whole(src_id) => {
                // Convert to the allowed master seq interval; the end is one too far in the original, too
                let to = s_get_length(&self.m_Scope, src_id)?;
                self.convert_interval(&CSeq_interval { id: src_id.clone(), from: 0, to, ..Default::default() }, &mut dst, loc_index)?
            }
            CSeq_loc::e_Int(int) => self.convert_interval(int, &mut dst, loc_index)?,
            CSeq_loc::e_Pnt(pnt) => self.convert_point(pnt, &mut dst, loc_index)?,
            CSeq_loc::e_Packed_int(ints) => self.convert_packed_int(ints, &mut dst, loc_index)?,
            CSeq_loc::e_Packed_pnt(pnts) => self.convert_packed_pnt(pnts, &mut dst, loc_index)?,
            CSeq_loc::e_Mix(mix) => self.convert_mix(mix, &mut dst, loc_index)?,
            CSeq_loc::e_Equiv(equiv) => self.convert_equiv(equiv, &mut dst, loc_index)?,
            CSeq_loc::e_Bond(bond) => self.convert_bond(bond, &mut dst, loc_index)?,
        };
        Ok((dst, res))
    }
}

impl CAnnotMapping_Info {
    /// `SetMappedSeq_loc`, and `SetMappedSeq_feat`, which also sets location and partial of the mapped feature
    pub(super) fn set_mapped(&mut self, loc: Option<CSeq_loc>, feat: Option<CSeq_feat>) {
        self.m_MappedLoc = loc.map(Arc::new);
        self.m_MappedFeat = feat;
    }
}
