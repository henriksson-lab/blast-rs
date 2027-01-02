//! objmgr/seq_map_ci: iterator over the segments of a sequence map, following references.
//!
//! Left out: sub-maps,
//! the lists of used entries (they keep entries loaded; here a map keeps its data), and `CSeqMap_I`.
use super::objmgr_exception::*;
use super::bioseq_info::*;
use super::scope::{CBioseq_Handle, CScope, CTSE_Info};
use super::seq_map::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::{NCBI_THROW, STR};
use std::sync::Arc;

#[derive(Clone)]
pub struct CSeqMap_CI_SegmentInfo {
    /// seqmap
    m_SeqMap: Arc<CSeqMap>,
    /// index of segment in seqmap
    m_Index: usize,
    /// position inside m_SeqMap
    m_LevelRangePos: TSeqPos,
    m_LevelRangeEnd: TSeqPos,
    m_MinusStrand: bool,
}

impl CSeqMap_CI_SegmentInfo {
    #[inline]
    fn x_get_segment(&self) -> &CSegment {
        self.m_SeqMap.x_get_segment(self.m_Index)
    }

    fn x_get_level_real_pos(&self) -> TSeqPos {
        self.x_get_segment().position()
    }

    fn x_get_level_real_end(&self) -> TSeqPos {
        self.x_get_segment().end()
    }

    fn x_get_level_pos(&self) -> TSeqPos {
        self.m_LevelRangePos.max(self.x_get_level_real_pos())
    }

    fn x_get_level_end(&self) -> TSeqPos {
        self.m_LevelRangeEnd.min(self.x_get_level_real_end())
    }

    fn x_calc_length(&self) -> TSeqPos {
        self.x_get_level_end().wrapping_sub(self.x_get_level_pos())
    }

    pub fn get_ref_minus_strand(&self) -> bool {
        self.x_get_segment().m_RefMinusStrand ^ self.m_MinusStrand
    }

    fn in_range(&self) -> bool {
        let seg = self.x_get_segment();
        seg.position() < self.m_LevelRangeEnd && seg.end() > self.m_LevelRangePos
    }

    pub fn get_type(&self) -> ESegmentType {
        if self.in_range() { self.x_get_segment().seg_type() } else { eSeqEnd }
    }

    fn x_move(&mut self, minus_strand: bool, scope: Option<&CScope>) -> Result<bool, CException> {
        let mut index = self.m_Index;
        let old_seg = self.m_SeqMap.x_get_segment(index);
        if !minus_strand {
            if old_seg.position() > self.m_LevelRangeEnd || index >= self.m_SeqMap.x_get_last_end_segment_index() {
                return Ok(false);
            }
            index += 1;
            self.m_Index = index;
            self.m_SeqMap.x_get_segment_length(index, scope)?; // Update length of segment
            Ok(self.m_SeqMap.x_get_segment_position(index, scope)? < self.m_LevelRangeEnd)
        } else {
            if old_seg.end() < self.m_LevelRangePos || index <= self.m_SeqMap.x_get_first_end_segment_index() {
                return Ok(false);
            }
            // Segment length should be up-to-date
            let ret = old_seg.position() > self.m_LevelRangePos;
            self.m_Index = index - 1;
            Ok(ret)
        }
    }

    pub fn get_ref_position(&self) -> Result<TSeqPos, CException> {
        if !self.in_range() {
            NCBI_THROW!(CSeqMapException, eOutOfRange, "Iterator out of range");
        }
        let seg = self.x_get_segment();
        let skip = if !seg.m_RefMinusStrand {
            self.m_LevelRangePos.saturating_sub(seg.position())
        } else {
            seg.end().saturating_sub(self.m_LevelRangeEnd)
        };
        Ok(seg.m_RefPosition.wrapping_add(skip))
    }

    fn x_get_top_offset(&self) -> TSeqPos {
        if !self.m_MinusStrand {
            let min_pos = self.x_get_level_real_pos().min(self.m_LevelRangeEnd);
            return min_pos.saturating_sub(self.m_LevelRangePos);
        }
        let max_pos = self.x_get_level_real_end().max(self.m_LevelRangePos);
        self.m_LevelRangeEnd.saturating_sub(max_pos)
    }
}

/// Selector used in CSeqMap methods returning iterators.
#[derive(Clone)]
pub struct SSeqMapSelector {
    pub(super) m_Position: TSeqPos,
    pub(super) m_Length: TSeqPos,
    m_MinusStrand: bool,
    m_MaxResolveCount: usize,
    m_Flags: TFlags,
    /// m_TopTSE is set
    pub(super) m_HasTopTSE: bool,
    m_LimitTSE: Option<Arc<CTSE_Info>>,
}

impl SSeqMapSelector {
    pub fn new() -> Self {
        Self::with_flags(CSeqMap::fDefaultFlags, 0)
    }

    /// `SSeqMapSelector(flags, resolve_count)`
    pub fn with_flags(flags: TFlags, resolve_count: usize) -> Self {
        SSeqMapSelector { m_Position: 0, m_Length: kInvalidSeqPos, m_MinusStrand: false, m_MaxResolveCount: resolve_count, m_Flags: flags, m_HasTopTSE: false, m_LimitTSE: None }
    }

    /// Set range for iterator
    pub fn set_range(&mut self, start: TSeqPos, length: TSeqPos) -> &mut Self {
        self.m_Position = start;
        self.m_Length = length;
        self
    }

    /// Set strand to iterate over
    pub fn set_strand(&mut self, strand: ENa_strand) -> &mut Self {
        self.m_MinusStrand = is_reverse(strand);
        self
    }

    /// Set max depth of resolving seq-map
    pub fn set_resolve_count(&mut self, res_cnt: usize) -> &mut Self {
        self.m_MaxResolveCount = res_cnt;
        self
    }

    /// `SetLinkUsedTSE(const CTSE_Handle&)`: whether the handle is set
    pub fn set_link_used_tse(&mut self, has_top_tse: bool) -> &mut Self {
        self.m_HasTopTSE = has_top_tse;
        self
    }

    /// Select segment type(s)
    pub fn set_flags(&mut self, flags: TFlags) -> &mut Self {
        self.m_Flags = flags;
        self
    }

    /// Limit TSE to resolve references
    pub fn set_limit_tse(&mut self, tse: &Arc<CTSE_Info>) -> &mut Self {
        self.m_LimitTSE = Some(tse.clone());
        self
    }

    pub fn set_by_feature_policy(&mut self) -> &mut Self {
        self.m_Flags |= CSeqMap::fByFeaturePolicy;
        self
    }

    pub fn set_by_sequence_class(&mut self) -> &mut Self {
        self.m_Flags |= CSeqMap::fBySequenceClass;
        self
    }

    pub fn get_resolve_count(&self) -> usize {
        self.m_MaxResolveCount
    }

    pub fn can_resolve(&self) -> bool {
        self.m_MaxResolveCount > 0
    }

    fn push_resolve(&mut self) {
        debug_assert!(self.can_resolve());
        self.m_MaxResolveCount -= 1;
    }

    fn pop_resolve(&mut self) {
        self.m_MaxResolveCount += 1;
    }
}

impl Default for SSeqMapSelector {
    fn default() -> Self {
        Self::new()
    }
}

/// Iterator over CSeqMap
#[derive(Clone)]
pub struct CSeqMap_CI {
    /// scope for length resolution
    m_Scope: Option<CScope>,
    /// position stack
    m_Stack: Vec<CSeqMap_CI_SegmentInfo>,
    /// iterator parameters
    m_Selector: SSeqMapSelector,
    /// search range
    m_SearchPos: TSeqPos,
    m_SearchEnd: TSeqPos,
}

impl Default for CSeqMap_CI {
    /// `CSeqMap_CI()`: an invalid iterator
    fn default() -> Self {
        let mut sel = SSeqMapSelector::new();
        sel.m_Position = kInvalidSeqPos;
        CSeqMap_CI { m_Scope: None, m_Stack: vec![], m_Selector: sel, m_SearchPos: 0, m_SearchEnd: kInvalidSeqPos }
    }
}

impl CSeqMap_CI {
    pub fn new(seq_map: &Arc<CSeqMap>, scope: Option<&CScope>, sel: &SSeqMapSelector, pos: TSeqPos) -> Result<Self, CException> {
        let mut ret = CSeqMap_CI { m_Scope: scope.cloned(), m_Stack: vec![], m_Selector: sel.clone(), m_SearchPos: 0, m_SearchEnd: kInvalidSeqPos };
        ret.x_select(seq_map, pos)?;
        Ok(ret)
    }

    /// `CSeqMap_CI(seqMap, scope, sel, range)`; `to_open` is the range's `GetToOpen()`.
    pub fn from_range(seq_map: &Arc<CSeqMap>, scope: Option<&CScope>, sel: &SSeqMapSelector, from: TSeqPos, to_open: TSeqPos) -> Result<Self, CException> {
        let mut ret = CSeqMap_CI { m_Scope: scope.cloned(), m_Stack: vec![], m_Selector: sel.clone(), m_SearchPos: from, m_SearchEnd: to_open };
        ret.x_select(seq_map, from)?;
        Ok(ret)
    }

    fn x_select(&mut self, seq_map: &Arc<CSeqMap>, mut pos: TSeqPos) -> Result<(), CException> {
        if self.m_Selector.m_Length == kInvalidSeqPos {
            let len = seq_map.get_length(self.m_Scope.as_ref())?;
            self.m_Selector.m_Length = len - len.min(self.m_Selector.m_Position);
        }
        let (sel_pos, sel_len) = (self.m_Selector.m_Position, self.m_Selector.m_Length);
        if pos < sel_pos {
            pos = sel_pos;
        } else if pos > sel_pos.wrapping_add(sel_len) {
            pos = sel_pos.wrapping_add(sel_len);
        }
        self.x_push_map(seq_map.clone(), sel_pos, sel_len, self.m_Selector.m_MinusStrand, pos - sel_pos)?;
        while !self.x_found()? && self.get_position() < self.m_SearchEnd {
            if !self.x_push(pos.wrapping_sub(self.m_Selector.m_Position), self.m_Selector.can_resolve())? {
                self.x_settle_next()?;
                break;
            }
        }
        Ok(())
    }

    #[inline]
    fn x_get_segment_info(&self) -> &CSeqMap_CI_SegmentInfo {
        self.m_Stack.last().unwrap()
    }

    #[inline]
    fn x_get_segment(&self) -> &CSegment {
        self.x_get_segment_info().x_get_segment()
    }

    fn x_check_valid(&self) -> Result<(), CException> {
        if !self.is_valid() {
            NCBI_THROW!(CSeqMapException, eOutOfRange, "Iterator out of range");
        }
        Ok(())
    }

    /// The data of the segment's sequence, which starts at GetRefPosition().
    pub fn get_ref_data(&self) -> Result<&CSeq_data, CException> {
        self.x_check_valid()?;
        self.x_get_segment_info().m_SeqMap.x_get_seq_data(self.x_get_segment())
    }

    /// The Seq-literal object if it was used in the Delta-ext for a gap segment
    pub fn get_ref_gap_literal(&self) -> Result<Option<&CSeq_literal>, CException> {
        self.x_check_valid()?;
        Ok(self.x_get_segment_info().m_SeqMap.x_get_seq_literal(self.x_get_segment()))
    }

    pub fn is_unknown_length(&self) -> Result<bool, CException> {
        self.x_check_valid()?;
        Ok(self.x_get_segment().m_UnknownLength)
    }

    pub fn get_ref_seqid(&self) -> Result<&CSeq_id, CException> {
        self.x_check_valid()?;
        self.x_get_segment_info().m_SeqMap.x_get_ref_seqid(self.x_get_segment())
    }

    /// `x_GetSeqMap().x_GetChunkToLoad(x_GetSegment())`
    pub(super) fn x_get_chunk_to_load(&self) -> Option<Arc<CChunk>> {
        let info = self.x_get_segment_info();
        info.m_SeqMap.x_get_chunk_to_load(info.x_get_segment())
    }

    pub(super) fn x_get_resolve_count(&self) -> usize {
        self.m_Selector.m_MaxResolveCount
    }

    /// return the depth of current segment
    pub fn get_depth(&self) -> usize {
        self.m_Stack.len()
    }

    #[inline]
    pub fn get_position(&self) -> TSeqPos {
        self.m_Selector.m_Position
    }

    #[inline]
    pub fn get_length(&self) -> TSeqPos {
        self.m_Selector.m_Length
    }

    #[inline]
    pub fn get_end_position(&self) -> TSeqPos {
        self.m_Selector.m_Position.wrapping_add(self.m_Selector.m_Length)
    }

    pub fn get_type(&self) -> ESegmentType {
        self.x_get_segment_info().get_type()
    }

    pub fn is_invalid(&self) -> bool {
        self.m_Stack.is_empty()
    }

    pub fn get_ref_position(&self) -> Result<TSeqPos, CException> {
        self.x_get_segment_info().get_ref_position()
    }

    pub fn get_ref_end_position(&self) -> Result<TSeqPos, CException> {
        Ok(self.get_ref_position()?.wrapping_add(self.get_length()))
    }

    pub fn get_ref_minus_strand(&self) -> bool {
        self.x_get_segment_info().get_ref_minus_strand()
    }

    fn x_get_bioseq(&self, seq_id: &CSeq_id) -> Result<Option<CBioseq_Handle>, CException> {
        if let (Some(tse), Some(scope)) = (&self.m_Selector.m_LimitTSE, &self.m_Scope) {
            // Check TSE limit
            return scope.get_bioseq_handle_from_tse(seq_id, tse);
        }
        let Some(scope) = &self.m_Scope else {
            NCBI_THROW!(CSeqMapException, eNullPointer, STR!("Cannot resolve ", seq_id.as_fasta_string(), ": null scope pointer"));
        };
        let bh = scope.get_bioseq_handle(seq_id)?;
        if bh.is_none() && self.m_Selector.m_Flags & CSeqMap::fIgnoreUnresolved == 0 {
            NCBI_THROW!(CSeqMapException, eFail, STR!("Cannot resolve ", seq_id.as_fasta_string(), ": unknown"));
        }
        Ok(bh)
    }

    /// `x_Push(pos, resolveExternal)`
    fn x_push(&mut self, pos: TSeqPos, resolve_external: bool) -> Result<bool, CException> {
        let info = self.x_get_segment_info();
        if !info.in_range() {
            return Ok(false);
        }
        let seg = info.x_get_segment();
        if seg.m_SegType != eSeqRef || !resolve_external {
            return Ok(false);
        }
        let seq_id = info.m_SeqMap.x_get_ref_seqid(seg)?;
        let Some(bh) = self.x_get_bioseq(seq_id)? else {
            return Ok(false);
        };
        if self.m_Selector.m_Flags & CSeqMap::fByFeaturePolicy != 0 && bh.x_get_info().get_feature_fetch_policy()? == eFeatureFetchPolicy_only_near {
            return Ok(false);
        }
        let depth = self.m_Stack.len();
        self.x_push_map(bh.get_seq_map()?, self.get_ref_position()?, self.get_length(), self.get_ref_minus_strand(), pos)?;
        if self.m_Stack.len() == depth {
            return Ok(false);
        }
        self.m_Selector.push_resolve();
        if self.m_Stack.len() & 63 == 0 {
            // check for self-recursion every 64'th stack frame
            let (top_seq_map, rest) = self.m_Stack.split_last().unwrap();
            if rest.iter().any(|x| Arc::ptr_eq(&x.m_SeqMap, &top_seq_map.m_SeqMap)) {
                NCBI_THROW!(CSeqMapException, eSelfReference, "Self-reference in CSeqMap");
            }
        }
        Ok(true)
    }

    /// `x_Push(seqMap, tse, from, length, minusStrand, pos)`
    fn x_push_map(&mut self, seq_map: Arc<CSeqMap>, from: TSeqPos, length: TSeqPos, minus_strand: bool, pos: TSeqPos) -> Result<(), CException> {
        let scope = self.m_Scope.as_ref();
        let mut push = CSeqMap_CI_SegmentInfo {
            m_LevelRangePos: from,
            m_LevelRangeEnd: from.wrapping_add(length),
            m_MinusStrand: minus_strand,
            m_Index: 0,
            m_SeqMap: seq_map,
        };
        if push.m_LevelRangeEnd < push.m_LevelRangePos {
            NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "Sequence position overflow");
        }
        let find_offset = if !minus_strand { pos } else { length.wrapping_sub(1).wrapping_sub(pos) };
        let seq_map = &push.m_SeqMap;
        match seq_map.x_find_segment(from.wrapping_add(find_offset), scope)? {
            None => {
                if !self.m_Stack.is_empty() {
                    return Ok(());
                }
                push.m_Index = if !minus_strand { seq_map.x_get_last_end_segment_index() } else { seq_map.x_get_first_end_segment_index() };
            }
            Some(mut index) => {
                if pos >= length {
                    if !minus_strand {
                        if seq_map.x_get_segment_position(index, None)? < push.m_LevelRangeEnd {
                            index += 1;
                        }
                    } else if seq_map.x_get_segment_end_position(index, None)? > push.m_LevelRangePos {
                        index -= 1;
                    }
                }
                push.m_Index = index;
            }
        }
        // update length of current segment
        push.m_SeqMap.x_get_segment_length(push.m_Index, scope)?;
        // update position
        self.m_Selector.m_Position = self.m_Selector.m_Position.wrapping_add(push.x_get_top_offset());
        // update length
        self.m_Selector.m_Length = push.x_calc_length();
        self.m_Stack.push(push);
        Ok(())
    }

    fn x_pop(&mut self) -> bool {
        if self.m_Stack.len() <= 1 {
            return false;
        }
        self.m_Selector.m_Position = self.m_Selector.m_Position.wrapping_sub(self.x_get_segment_info().x_get_top_offset());
        self.m_Stack.pop();
        if self.x_get_segment().m_SegType == eSeqRef {
            self.m_Selector.pop_resolve();
        }
        self.x_update_length();
        true
    }

    fn x_top_next(&mut self) -> Result<bool, CException> {
        self.m_Selector.m_Position = self.get_end_position();
        let scope = self.m_Scope.as_ref();
        let top = self.m_Stack.last_mut().unwrap();
        if !top.x_move(top.m_MinusStrand, scope)? {
            self.m_Selector.m_Length = 0;
            Ok(false)
        } else {
            self.x_update_length();
            Ok(true)
        }
    }

    fn x_top_prev(&mut self) -> Result<bool, CException> {
        let scope = self.m_Scope.as_ref();
        let top = self.m_Stack.last_mut().unwrap();
        if !top.x_move(!top.m_MinusStrand, scope)? {
            self.m_Selector.m_Length = 0;
            Ok(false)
        } else {
            self.x_update_length();
            self.m_Selector.m_Position = self.m_Selector.m_Position.wrapping_sub(self.m_Selector.m_Length);
            Ok(true)
        }
    }

    fn x_next(&mut self, resolve_external: bool) -> Result<bool, CException> {
        let offset = self.m_SearchPos.saturating_sub(self.get_position());
        if self.x_push(offset, resolve_external)? {
            return Ok(true);
        }
        loop {
            if self.x_top_next()? {
                return Ok(true);
            }
            if !self.x_pop() {
                return Ok(false);
            }
        }
    }

    fn x_prev(&mut self) -> Result<bool, CException> {
        if !self.x_top_prev()? {
            return Ok(self.x_pop());
        }
        loop {
            let end_offset = self.get_end_position().saturating_sub(self.m_SearchEnd);
            let pos = self.m_Selector.m_Length.wrapping_sub(end_offset).wrapping_sub(1);
            if !self.x_push(pos, self.m_Selector.can_resolve())? {
                return Ok(true);
            }
        }
    }

    fn x_can_resolve(&self, seg: &CSegment) -> Result<bool, CException> {
        Ok(self.m_Selector.can_resolve()
            && match (&self.m_Selector.m_LimitTSE, &self.m_Scope) {
                // x_RefTSEMatch
                (Some(tse), Some(scope)) => scope.get_bioseq_handle_from_tse(self.x_get_segment_info().m_SeqMap.x_get_ref_seqid(seg)?, tse)?.is_some(),
                _ => true,
            })
    }

    fn x_found(&self) -> Result<bool, CException> {
        let flags = self.m_Selector.m_Flags;
        if flags & CSeqMap::fFindExactLevel != 0 && self.m_Selector.get_resolve_count() != 0 {
            return Ok(false);
        }
        let seg = self.x_get_segment();
        Ok(match seg.seg_type() {
            eSeqRef => {
                let leaf = flags & CSeqMap::fFindLeafRef != 0;
                let inner = flags & CSeqMap::fFindInnerRef != 0;
                let found = match (leaf, inner) {
                    (true, true) => true,
                    // leaf only
                    (true, false) => !self.x_can_resolve(seg)?,
                    // inner only
                    (false, true) => self.x_can_resolve(seg)?,
                    (false, false) => false,
                };
                if found && flags & CSeqMap::fBySequenceClass != 0 {
                    let seq_map = &self.x_get_segment_info().m_SeqMap;
                    if seq_map.m_SequenceClass != eSequenceClass_none
                        && let Some(bh) = self.x_get_bioseq(seq_map.x_get_ref_seqid(seg)?)?
                        && seq_map.m_SequenceClass != CBioseq_Info::get_sequence_class(bh.x_get_info().bioseq())
                    {
                        return Ok(false);
                    }
                }
                found
            }
            eSeqData => flags & CSeqMap::fFindData != 0,
            eSeqGap => flags & CSeqMap::fFindGap != 0,
            _ => false,
        })
    }

    fn x_settle_next(&mut self) -> Result<bool, CException> {
        while !self.x_found()? && self.get_position() < self.m_SearchEnd {
            if !self.x_next(self.m_Selector.can_resolve())? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn x_settle_prev(&mut self) -> Result<bool, CException> {
        while !self.x_found()? {
            if !self.x_prev()? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// go to next/next segment, return false if no more segments. If no_resolve_current == true, do not
    /// resolve current segment
    pub fn next(&mut self, resolve_current_external: bool) -> Result<bool, CException> {
        Ok(self.x_next(resolve_current_external && self.m_Selector.can_resolve())? && self.x_settle_next()?)
    }

    pub fn prev(&mut self) -> Result<bool, CException> {
        Ok(self.x_prev()? && self.x_settle_prev()?)
    }

    pub fn is_valid(&self) -> bool {
        self.get_position() < self.m_SearchEnd
            && self.m_Stack.first().is_some_and(|front| front.in_range() && front.get_type() != eSeqEnd)
    }

    fn x_update_length(&mut self) {
        self.m_Selector.m_Length = self.x_get_segment_info().x_calc_length();
    }
}
