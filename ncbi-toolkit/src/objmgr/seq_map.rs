//! objmgr/seq_map: the segments a sequence is made of.
//!
//! Left out, as BLAST only reads sequences: the editing functions and the changes they track, sub-maps
//! (`eSeqSubMap`, made for long delta sequences only as a cache), and the feature policy.
//!
//! Segments have parts of the Bioseq or location they were made from. A map
//! made from a location has its own copy of it.
use super::shared_part::{CPart, PART};
use super::tse_info::CTSE_Info;
use super::tse_chunk_info::CTSE_Chunk_Info;
use super::bioseq_info::*;
use super::objmgr_exception::*;
use super::scope::{CBioseq_Handle, CScope};
use super::seq_map_ci::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::serial::CUnassignedMember;
use crate::{NCBI_THROW, STR};
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering::*};
use std::sync::{Arc, Mutex, OnceLock};

pub const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum ESegmentType {
    /// gap
    eSeqGap,
    /// real sequence data
    eSeqData,
    /// sub seqmap
    eSeqSubMap,
    /// reference to Bioseq
    eSeqRef,
    eSeqEnd,
}
pub use ESegmentType::*;

/// Loads a part of a sequence when it is first used: what BLAST needs of `CTSE_Chunk_Info`.
pub trait IChunkLoader: Send + Sync {
    fn load(&self) -> Result<CSeq_data, CException>;

    /// What to know loaders by that load several parts at once; none if this one doesn't
    fn get_batch_loader(&self) -> Option<*const ()> {
        None
    }

    /// The sequence in the loader, begin and end
    fn get_place(&self) -> (i32, TSeqPos, TSeqPos) {
        (0, 0, 0)
    }

    /// `CDataLoader::GetChunks`, for parts with the same `get_batch_loader`
    fn get_chunks(&self, _places: &[(i32, TSeqPos, TSeqPos)]) -> Result<Vec<CSeq_data>, CException> {
        Ok(vec![])
    }
}

pub struct CChunk {
    m_Loader: Box<dyn IChunkLoader>,
    m_Data: OnceLock<CSeq_data>,
    m_LoadMutex: Mutex<()>,
}

impl CChunk {
    pub fn new(loader: Box<dyn IChunkLoader>) -> Self {
        CChunk { m_Loader: loader, m_Data: OnceLock::new(), m_LoadMutex: Mutex::new(()) }
    }

    fn get(&self) -> Result<&CSeq_data, CException> {
        if self.m_Data.get().is_none() {
            let _guard = self.m_LoadMutex.lock().unwrap_or_else(|e| e.into_inner());
            if self.m_Data.get().is_none() {
                let _ = self.m_Data.set(self.m_Loader.load()?);
            }
        }
        Ok(self.m_Data.get().unwrap())
    }

    /// Loads the parts that are not loaded yet, those of one loader together.
    fn load_chunks(mut chunks: Vec<Arc<CChunk>>) -> Result<(), CException> {
        while let Some(loader) = chunks.last().map(|chunk| chunk.m_Loader.get_batch_loader()) {
            // Collect and lock chunks from one loader to be loaded, always in the same order
            let mut locked: Vec<Arc<CChunk>> = chunks.extract_if(.., |chunk| chunk.m_Loader.get_batch_loader() == loader).collect();
            locked.sort_by_key(|chunk| chunk.m_Loader.get_place());
            let guards: Vec<_> = locked.iter().map(|chunk| chunk.m_LoadMutex.lock().unwrap_or_else(|e| e.into_inner())).collect();
            let load_chunks: Vec<&Arc<CChunk>> = locked.iter().filter(|chunk| chunk.m_Data.get().is_none()).collect();
            // load the chunks
            if let Some(first) = load_chunks.first() {
                let places: Vec<_> = load_chunks.iter().map(|chunk| chunk.m_Loader.get_place()).collect();
                for (chunk, data) in load_chunks.iter().zip(first.m_Loader.get_chunks(&places)?) {
                    let _ = chunk.m_Data.set(data);
                }
            }
            drop(guards);
        }
        Ok(())
    }
}

/// `m_RefObject` and `m_ObjType` of a segment
#[derive(Clone)]
pub(super) enum ERefObject {
    Null,
    Data(CPart<CSeq_data>),
    Literal(CPart<CSeq_literal>),
    Id(CPart<CSeq_id>),
    Chunk(Arc<CChunk>),
    /// Data in a part of the entry: the address of the sequence that it is of
    SplitChunk(Arc<CTSE_Chunk_Info>, usize),
}

pub struct CSegment {
    /// Relative position of the segment in seqmap
    pub(super) m_Position: AtomicU32,
    /// Length of the segment (kInvalidSeqPos if unresolved)
    pub(super) m_Length: AtomicU32,
    pub(super) m_UnknownLength: bool,
    /// Segment type
    pub(super) m_SegType: ESegmentType,
    /// reference info, valid for eSeqData, eSeqSubMap, eSeqRef
    pub(super) m_RefMinusStrand: bool,
    pub(super) m_RefPosition: TSeqPos,
    pub(super) m_RefObject: ERefObject,
}

impl CSegment {
    fn new(seg_type: ESegmentType, length: TSeqPos, unknown_len: bool) -> Self {
        CSegment {
            m_Position: AtomicU32::new(kInvalidSeqPos),
            m_Length: AtomicU32::new(length),
            m_UnknownLength: unknown_len,
            m_SegType: seg_type,
            m_RefMinusStrand: false,
            m_RefPosition: 0,
            m_RefObject: ERefObject::Null,
        }
    }

    #[inline]
    pub(super) fn position(&self) -> TSeqPos {
        self.m_Position.load(Acquire)
    }

    #[inline]
    pub(super) fn length(&self) -> TSeqPos {
        self.m_Length.load(Acquire)
    }

    #[inline]
    pub(super) fn end(&self) -> TSeqPos {
        self.position().wrapping_add(self.length())
    }

    /// Segment type, also after a chunk was loaded
    #[inline]
    pub(super) fn seg_type(&self) -> ESegmentType {
        match &self.m_RefObject {
            ERefObject::SplitChunk(chunk, seq) if self.m_SegType == eSeqData && chunk.x_is_gap(*seq, self.position()) => eSeqGap,
            _ => self.m_SegType,
        }
    }

    pub fn is_set_data(&self) -> bool {
        self.seg_type() == eSeqData || matches!(self.m_RefObject, ERefObject::Data(_))
    }
}

pub type TFlags = i32;

pub struct CSeqMap {
    pub(super) m_Segments: Vec<CSegment>,
    /// index of last resolved segment position
    m_Resolved: AtomicUsize,
    /// Molecule type from seq-inst
    pub(super) m_Mol: CSeq_inst_EMol,
    /// `x_GetSequenceClass()`
    pub(super) m_SequenceClass: ESequenceClass,
    /// Sequence length
    m_SeqLength: AtomicU32,
    /// the entry of the chunks, which can't be loaded without it
    m_TSE: Option<Arc<CTSE_Info>>,
}

impl CSeqMap {
    // SSeqMapSelector flags
    /// find real data
    pub const fFindData: TFlags = 1 << 0;
    /// find gaps
    pub const fFindGap: TFlags = 1 << 1;
    /// find leaf references
    pub const fFindLeafRef: TFlags = 1 << 2;
    /// find inner references
    pub const fFindInnerRef: TFlags = 1 << 3;
    pub const fFindExactLevel: TFlags = 1 << 4;
    /// Ignore unresolved references
    pub const fIgnoreUnresolved: TFlags = 1 << 5;
    pub const fByFeaturePolicy: TFlags = 1 << 6;
    pub const fBySequenceClass: TFlags = 1 << 7;
    pub const fFindRef: TFlags = Self::fFindLeafRef | Self::fFindInnerRef;
    pub const fFindAny: TFlags = Self::fFindData | Self::fFindGap | Self::fFindRef;
    pub const fFindAnyLeaf: TFlags = Self::fFindData | Self::fFindGap | Self::fFindLeafRef;
    pub const fDefaultFlags: TFlags = Self::fFindAnyLeaf;

    pub fn has_segment_of_type(&self, r#type: ESegmentType) -> bool {
        self.m_Segments.iter().any(|it| it.seg_type() == r#type)
    }

    fn empty() -> Self {
        CSeqMap {
            m_Segments: vec![],
            m_Resolved: AtomicUsize::new(0),
            m_Mol: CSeq_inst::eMol_not_set,
            m_SequenceClass: eSequenceClass_none,
            m_SeqLength: AtomicU32::new(kInvalidSeqPos),
            m_TSE: None,
        }
    }

    /// `CSeqMap(const CSeq_loc& ref)`
    fn from_loc(r#ref: &CSeq_loc) -> Result<Self, CException> {
        let mut ret = Self::empty();
        ret.x_add_end();
        ret.x_add_loc(&CPart::new(Arc::new(r#ref.clone())))?;
        ret.x_add_end();
        Ok(ret)
    }

    /// `CreateSeqMapForBioseq`, `CSeqMap(const CSeq_inst& inst)`. `chunks` stand for the literals without
    /// data of a sequence that is loaded in parts, or for the data of one without `seq_data`.
    pub fn create_seq_map_for_bioseq(seq: &CPart<CBioseq>, chunks: Vec<Arc<CChunk>>) -> Result<Self, CException> {
        let inst = &seq.inst;
        let mut ret = Self::empty();
        ret.x_add_end();
        ret.m_Mol = inst.mol;
        ret.m_SequenceClass = CBioseq_Info::get_sequence_class(seq);
        let mut seq_length = inst.length.unwrap_or(kInvalidSeqPos);
        let is_set_length = inst.length.is_some();
        let mut chunks = chunks.into_iter();
        if let Some(data) = seq.find(|seq| seq.inst.seq_data.as_ref()) {
            let length = *CUnassignedMember::get(&inst.length, "CSeq_inst::GetLength()", "NCBI-Sequence::Seq-inst.length")?;
            if !matches!(&*data, CSeq_data::e_Gap(_)) {
                ret.x_add_data(data, length);
            } else {
                ret.x_add_gap(length, false, ERefObject::Data(data));
            }
        } else if let Some(ext) = &inst.ext {
            match ext {
                CSeq_ext::e_Seg(seg) => {
                    for i in 0..seg.0.len() {
                        ret.x_add_loc(&PART!(seq, seq => Some(CSeq_ext::e_Seg(seg)) = &seq.inst.ext, &seg.0[i]))?;
                    }
                }
                CSeq_ext::e_Ref(_) => ret.x_add_loc(&PART!(seq, seq => Some(CSeq_ext::e_Ref(r)) = &seq.inst.ext, &r.0))?,
                CSeq_ext::e_Delta(delta) => {
                    for (i, iter) in delta.0.iter().enumerate() {
                        match (iter, chunks.next()) {
                            (CDelta_seq::e_Literal(lit), Some(chunk)) => ret.x_add_chunk(lit.length, chunk),
                            _ => ret.x_add_delta_seq(&PART!(seq, seq => Some(CSeq_ext::e_Delta(delta)) = &seq.inst.ext, &delta.0[i]))?,
                        }
                    }
                }
                CSeq_ext::e_Map(_) => {
                    if seq_length == kInvalidSeqPos {
                        NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "CSeq_inst.ext.map with unset CSeq_inst.length");
                    }
                    ret.x_add_gap(seq_length, false, ERefObject::Null);
                }
                _ => NCBI_THROW!(CSeqMapException, eUnimplemented, "CSeq_ext::??? -- not implemented"),
            }
        } else if let Some(chunk) = chunks.next() {
            ret.x_add_chunk(seq_length, chunk);
        } else if inst.repr == CSeq_inst::eRepr_virtual {
            if seq_length == kInvalidSeqPos {
                seq_length = 0;
            }
            ret.x_add_gap(seq_length, false, ERefObject::Null);
        } else if inst.repr == CSeq_inst::eRepr_map {
            if seq_length == kInvalidSeqPos {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "CSeq_inst.repr map with unset CSeq_inst.length");
            }
            ret.x_add_gap(seq_length, false, ERefObject::Null);
        } else if inst.repr != CSeq_inst::eRepr_not_set && is_set_length && seq_length != 0 {
            // split seq-data
            ret.x_add_gap(seq_length, false, ERefObject::Null);
        } else {
            if inst.repr != CSeq_inst::eRepr_not_set {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "CSeq_inst.repr of sequence without data should be not_set");
            }
            if is_set_length && seq_length != 0 {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "CSeq_inst.length of sequence without data should be 0");
            }
            ret.x_add_gap(0, false, ERefObject::Null);
        }
        ret.x_add_end();
        ret.m_SeqLength = AtomicU32::new(seq_length);
        Ok(ret)
    }

    /// `SetRegionInChunk`: this part of the sequence is in a chunk
    pub(super) fn set_region_in_chunk(&mut self, tse: &Arc<CTSE_Info>, seq: usize, chunk: &Arc<CTSE_Chunk_Info>, mut pos: TSeqPos, mut length: TSeqPos) -> Result<(), CException> {
        self.m_TSE = Some(tse.clone());
        if length == kInvalidSeqPos {
            length = self.m_SeqLength.load(Relaxed);
        }
        let Some(mut index) = self.x_find_segment(pos, None)? else {
            NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "SeqMap segment crosses split chunk boundary");
        };
        while length != 0 {
            if index > self.x_get_last_end_segment_index() {
                NCBI_THROW!(CSeqMapException, eInvalidIndex, "Invalid segment index");
            }
            // the positions before this one are known
            self.x_get_segment_position(index, None)?;
            let seg = &mut self.m_Segments[index];
            let seg_length = seg.m_Length.load(Relaxed);
            if seg.m_Position.load(Relaxed) != pos || seg_length > length {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "SeqMap segment crosses split chunk boundary");
            }
            if seg.m_SegType != eSeqGap {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "split chunk covers bad SeqMap segment");
            }
            if seg_length > 0 {
                seg.m_SegType = eSeqData;
                seg.m_RefObject = ERefObject::SplitChunk(chunk.clone(), seq);
                pos += seg_length;
                length -= seg_length;
            }
            index += 1;
        }
        Ok(())
    }

    /// Number of segments, without the two ends
    pub fn get_segments_count(&self) -> usize {
        self.m_Segments.len() - 2
    }

    pub(super) fn x_get_last_end_segment_index(&self) -> usize {
        self.m_Segments.len() - 1
    }

    pub(super) fn x_get_first_end_segment_index(&self) -> usize {
        0
    }

    #[inline]
    pub(super) fn x_get_segment(&self, index: usize) -> &CSegment {
        &self.m_Segments[index]
    }

    pub(super) fn x_get_segment_position(&self, index: usize, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        if index <= self.m_Resolved.load(Acquire) {
            return Ok(self.m_Segments[index].position());
        }
        self.x_resolve_segment_position(index, scope)
    }

    pub(super) fn x_get_segment_length(&self, index: usize, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        let length = self.x_get_segment(index).length();
        if length == kInvalidSeqPos {
            return self.x_resolve_segment_length(index, scope);
        }
        Ok(length)
    }

    pub(super) fn x_get_segment_end_position(&self, index: usize, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        Ok(self.x_get_segment_position(index, scope)?.wrapping_add(self.x_get_segment_length(index, scope)?))
    }

    pub fn get_length(&self, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        let length = self.m_SeqLength.load(Acquire);
        if length == kInvalidSeqPos {
            let length = self.x_get_segment_position(self.x_get_last_end_segment_index(), scope)?;
            self.m_SeqLength.store(length, Release);
            return Ok(length);
        }
        Ok(length)
    }

    pub fn get_mol(&self) -> CSeq_inst_EMol {
        self.m_Mol
    }

    fn x_get_segment_exception(&self, _index: usize) -> Result<(), CException> {
        NCBI_THROW!(CSeqMapException, eInvalidIndex, "Invalid segment index")
    }

    /// `x_GetBioseqInfo`: the sequence a segment refers to
    fn x_get_bioseq(&self, seg: &CSegment, scope: Option<&CScope>) -> Result<CBioseq_Handle, CException> {
        let seq_id = self.x_get_ref_seqid(seg)?;
        let Some(scope) = scope else {
            NCBI_THROW!(CSeqMapException, eNullPointer, STR!("Cannot resolve ", seq_id.as_fasta_string(), ": null scope pointer"));
        };
        match scope.get_bioseq_handle(seq_id)? {
            Some(bh) => Ok(bh),
            None => NCBI_THROW!(CSeqMapException, eFail, STR!("Cannot resolve ", seq_id.as_fasta_string(), ": unknown")),
        }
    }

    fn x_resolve_segment_length(&self, index: usize, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        let seg = self.x_get_segment(index);
        let mut length = seg.length();
        if length == kInvalidSeqPos {
            if seg.m_SegType == eSeqRef {
                length = self.x_get_bioseq(seg, scope)?.x_get_info().get_bioseq_length()?;
            }
            if length == kInvalidSeqPos {
                NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "Invalid sequence length");
            }
            seg.m_Length.store(length, Release);
        }
        Ok(length)
    }

    fn x_resolve_segment_position(&self, index: usize, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        if index > self.x_get_last_end_segment_index() {
            self.x_get_segment_exception(index)?;
        }
        let mut resolved = self.m_Resolved.load(Acquire);
        if index <= resolved {
            return Ok(self.x_get_segment(index).position());
        }
        let mut resolved_pos = self.x_get_segment(resolved).position();
        loop {
            resolved_pos = self.x_next_position(resolved, resolved_pos, scope)?;
            resolved += 1;
            self.m_Segments[resolved].m_Position.store(resolved_pos, Release);
            if resolved >= index {
                break;
            }
        }
        self.m_Resolved.fetch_max(resolved, AcqRel);
        Ok(resolved_pos)
    }

    fn x_next_position(&self, resolved: usize, seg_pos: TSeqPos, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
        let resolved_pos = seg_pos.wrapping_add(self.x_get_segment_length(resolved, scope)?);
        if resolved_pos < seg_pos || resolved_pos == kInvalidSeqPos {
            NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "Sequence position overflow");
        }
        Ok(resolved_pos)
    }

    /// The segment with a position; `None` for the original's `size_t(-1)`.
    pub(super) fn x_find_segment(&self, pos: TSeqPos, scope: Option<&CScope>) -> Result<Option<usize>, CException> {
        let mut resolved = self.m_Resolved.load(Acquire);
        let mut resolved_pos = self.x_get_segment(resolved).position();
        if resolved_pos <= pos {
            loop {
                if resolved >= self.x_get_last_end_segment_index() {
                    self.m_Resolved.fetch_max(resolved, AcqRel);
                    return Ok(None);
                }
                resolved_pos = self.x_next_position(resolved, resolved_pos, scope)?;
                resolved += 1;
                self.m_Segments[resolved].m_Position.store(resolved_pos, Release);
                if resolved_pos > pos {
                    break;
                }
            }
            self.m_Resolved.fetch_max(resolved, AcqRel);
            Ok(Some(resolved - 1))
        } else {
            // upper_bound with SPosLessSegment
            let it = self.m_Segments[..resolved].partition_point(|seg| pos >= seg.end());
            Ok((it != resolved).then_some(it))
        }
    }

    /// `x_GetSubSeqMap(seg, scope, true)`
    fn x_get_sub_seq_map(&self, seg: &CSegment, scope: Option<&CScope>) -> Result<Arc<CSeqMap>, CException> {
        self.x_get_bioseq(seg, scope)?.get_seq_map()
    }

    /// `x_GetChunkToLoad`, for loaders that load several parts at once
    pub(super) fn x_get_chunk_to_load(&self, seg: &CSegment) -> Option<Arc<CChunk>> {
        match &seg.m_RefObject {
            ERefObject::Chunk(chunk) if chunk.m_Data.get().is_none() && chunk.m_Loader.get_batch_loader().is_some() => Some(chunk.clone()),
            _ => None,
        }
    }

    pub(super) fn x_get_seq_data<'a>(&self, seg: &'a CSegment) -> Result<&'a CSeq_data, CException> {
        match (&seg.m_RefObject, seg.seg_type()) {
            (ERefObject::Data(data), eSeqData | eSeqGap) => return Ok(data),
            (ERefObject::Chunk(chunk), eSeqData) => return chunk.get(),
            (ERefObject::SplitChunk(chunk, seq), eSeqData) => {
                return chunk.x_get_seq_data(*seq, seg.m_Position.load(Relaxed), seg.m_Length.load(Relaxed));
            }
            (_, eSeqData) => NCBI_THROW!(CSeqMapException, eNullPointer, "null object pointer"),
            (ERefObject::Literal(literal), eSeqGap) => {
                if let Some(data) = &literal.seq_data {
                    return Ok(data);
                }
            }
            _ => {}
        }
        NCBI_THROW!(CSeqMapException, eSegmentTypeError, "Invalid segment type")
    }

    pub(super) fn x_get_seq_literal<'a>(&self, seg: &'a CSegment) -> Option<&'a CSeq_literal> {
        match &seg.m_RefObject {
            ERefObject::Literal(literal) => Some(literal),
            _ => None,
        }
    }

    pub(super) fn x_get_ref_seqid<'a>(&self, seg: &'a CSegment) -> Result<&'a CSeq_id, CException> {
        match &seg.m_RefObject {
            ERefObject::Id(id) if seg.m_SegType == eSeqRef => Ok(id),
            _ => NCBI_THROW!(CSeqMapException, eSegmentTypeError, "Invalid segment type"),
        }
    }

    /// `ResolvedRangeIterator`
    pub fn resolved_range_iterator(self: &Arc<Self>, scope: Option<&CScope>, from: TSeqPos, length: TSeqPos, strand: ENa_strand, max_resolve_count: usize, flags: TFlags) -> Result<CSeqMap_CI, CException> {
        let mut sel = SSeqMapSelector::new();
        sel.set_flags(flags).set_resolve_count(max_resolve_count);
        sel.set_range(from, length).set_strand(strand);
        CSeqMap_CI::new(self, scope, &sel, 0)
    }

    /// Returns true if there is zero-length gap at position
    pub fn has_zero_gap_at(&self, pos: TSeqPos, scope: Option<&CScope>) -> Result<bool, CException> {
        let mut index = match self.x_find_segment(pos, scope)? {
            Some(index) => index,
            None if pos == self.get_length(scope)? => self.x_get_last_end_segment_index(),
            None => {
                // the original reads a segment that does not exist
                self.x_get_segment_exception(usize::MAX)?;
                unreachable!()
            }
        };
        let seg = self.x_get_segment(index);
        let pos_in_seg = pos.wrapping_sub(seg.position());
        if pos_in_seg > 0 {
            if seg.m_SegType != eSeqRef {
                return Ok(false);
            }
            let sub_map = self.x_get_sub_seq_map(seg, scope)?;
            let sub_pos = if !seg.m_RefMinusStrand { seg.m_RefPosition + pos_in_seg } else { seg.m_RefPosition + (seg.length() - pos_in_seg) };
            return sub_map.has_zero_gap_at(sub_pos, scope);
        }
        while index > self.x_get_first_end_segment_index() {
            index -= 1;
            let pseg = self.x_get_segment(index);
            if pseg.position() < pos {
                return Ok(false);
            }
            if pseg.seg_type() == eSeqGap {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// `CanResolveRange(scope, from, length, strand, depth, flags)`
    pub fn can_resolve_range(self: &Arc<Self>, scope: Option<&CScope>, from: TSeqPos, length: TSeqPos, strand: ENa_strand, depth: usize, flags: TFlags) -> bool {
        let mut sel = SSeqMapSelector::new();
        sel.set_flags(flags).set_resolve_count(depth);
        sel.set_range(from, length).set_strand(strand);
        self.can_resolve_range_sel(scope, &sel)
    }

    /// `CanResolveRange(scope, sel)`. With `SetLinkUsedTSE(tse)` it goes down level by level. The original
    /// then also loads the chunks of all segments together; here they load when they are read.
    pub fn can_resolve_range_sel(self: &Arc<Self>, scope: Option<&CScope>, sel: &SSeqMapSelector) -> bool {
        let x_can_resolve = || -> Result<bool, CException> {
            let length = if scope.is_some() { self.get_length(scope)? } else { kInvalidSeqPos };
            let start = sel.m_Position;
            if start >= length {
                return Ok(false);
            }
            let mut stop = length;
            if sel.m_Length != kInvalidSeqPos {
                stop = start.wrapping_add(sel.m_Length);
                if stop < start || stop > length {
                    return Ok(false);
                }
            }
            let mut found_length: TSeqPos = 0;
            if let (Some(scope), true) = (scope, sel.m_HasTopTSE) {
                let mut next_sel = sel.clone();
                let mut next_depth = 0;
                let mut deeper = true;
                while deeper {
                    deeper = false;
                    if next_depth > sel.get_resolve_count() {
                        break;
                    }
                    next_sel.set_resolve_count(next_depth);
                    next_sel.set_flags(Self::fFindAnyLeaf);
                    let mut next_ids = vec![];
                    let mut chunks: Vec<Arc<CChunk>> = vec![];
                    let mut it = CSeqMap_CI::new(self, Some(scope), &next_sel, 0)?;
                    while it.is_valid() {
                        if it.x_get_resolve_count() == 0 {
                            if it.get_type() == eSeqRef {
                                next_ids.push(it.get_ref_seqid()?.clone());
                            } else {
                                found_length = found_length.wrapping_add(it.get_length());
                                chunks.extend(it.x_get_chunk_to_load());
                            }
                        }
                        it.next(true)?;
                    }
                    if it.get_position() < stop {
                        return Ok(false);
                    }
                    chunks.sort_by_key(Arc::as_ptr);
                    chunks.dedup_by(|a, b| Arc::ptr_eq(a, b));
                    CChunk::load_chunks(chunks)?;
                    if !next_ids.is_empty() {
                        deeper = true;
                        if scope.get_bioseq_handles(&next_ids)?.iter().any(|bh| bh.is_none()) {
                            return Ok(false);
                        }
                    }
                    next_depth += 1;
                }
            } else {
                let mut it = CSeqMap_CI::new(self, scope, sel, 0)?;
                while it.is_valid() {
                    found_length = found_length.wrapping_add(it.get_length());
                    it.next(true)?;
                }
                if it.get_position() < stop {
                    return Ok(false);
                }
            }
            Ok(stop == kInvalidSeqPos || stop - start == found_length)
        };
        x_can_resolve().unwrap_or(false)
    }

    /// `GetSeqMapForSeq_loc`
    pub fn get_seq_map_for_seq_loc(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<Arc<CSeqMap>, CException> {
        let mut mol = CSeq_inst::eMol_not_set;
        if let Some(scope) = scope {
            match loc {
                CSeq_loc::e_Int(locint) => {
                    if locint.from == 0 && !locint.strand.is_some_and(is_reverse)
                        && let Some(bh) = scope.get_bioseq_handle(&locint.id)? {
                            if bh.get_bioseq_length()? == locint.to.wrapping_add(1) {
                                return bh.get_seq_map();
                            }
                            mol = bh.get_sequence_type();
                        }
                }
                CSeq_loc::e_Whole(id) => {
                    if let Some(bh) = scope.get_bioseq_handle(id)? {
                        return bh.get_seq_map();
                    }
                }
                _ => {}
            }
        }
        let mut ret = CSeqMap::from_loc(loc)?;
        if let Some(scope) = scope {
            if mol == CSeq_inst::eMol_not_set {
                for seg in &ret.m_Segments[1..] {
                    if seg.m_SegType == eSeqEnd {
                        break;
                    } else if seg.m_SegType == eSeqRef
                        && let Some(bh) = scope.get_bioseq_handle(ret.x_get_ref_seqid(seg)?)? {
                            mol = bh.get_sequence_type();
                            break;
                        }
                }
            }
            ret.m_Mol = mol;
        }
        Ok(Arc::new(ret))
    }

    fn x_add_ref(&mut self, id: CPart<CSeq_id>, ref_pos: TSeqPos, len: TSeqPos, strand: Option<ENa_strand>) {
        let mut ret = CSegment::new(eSeqRef, len, false);
        ret.m_RefObject = ERefObject::Id(id);
        ret.m_RefPosition = ref_pos;
        ret.m_RefMinusStrand = is_reverse(strand.unwrap_or(eNa_strand_unknown));
        self.m_Segments.push(ret);
    }

    fn x_add_end(&mut self) {
        let ret = CSegment::new(eSeqEnd, 0, false);
        if self.m_Segments.is_empty() {
            ret.m_Position.store(0, Relaxed);
        }
        self.m_Segments.push(ret);
    }

    fn x_add_gap(&mut self, len: TSeqPos, unknown_len: bool, gap_data: ERefObject) {
        let mut ret = CSegment::new(eSeqGap, len, unknown_len);
        ret.m_RefObject = gap_data;
        self.m_Segments.push(ret);
    }

    fn x_add_data(&mut self, data: CPart<CSeq_data>, len: TSeqPos) {
        let mut ret = CSegment::new(eSeqData, len, false);
        ret.m_RefObject = ERefObject::Data(data);
        self.m_Segments.push(ret);
    }

    fn x_add_chunk(&mut self, len: TSeqPos, chunk: Arc<CChunk>) {
        let mut ret = CSegment::new(eSeqData, len, false);
        ret.m_RefObject = ERefObject::Chunk(chunk);
        self.m_Segments.push(ret);
    }

    fn x_add_interval(&mut self, r#ref: &CPart<CSeq_interval>) {
        self.x_add_ref(r#ref.map(|int| &int.id), r#ref.from, r#ref.get_length(), r#ref.strand);
    }

    fn x_add_literal(&mut self, seq: CPart<CSeq_literal>) {
        let is_unknown_len = matches!(&seq.fuzz, Some(CInt_fuzz::e_Lim(lim)) if *lim == CInt_fuzz::eLim_unk);
        match seq.find(|seq| seq.seq_data.as_ref().filter(|data| !matches!(data, CSeq_data::e_Gap(_)))) {
            None => self.x_add_gap(seq.length, is_unknown_len, ERefObject::Literal(seq)),
            Some(data) => self.x_add_data(data, seq.length),
        }
    }

    fn x_add_loc(&mut self, loc: &CPart<CSeq_loc>) -> Result<(), CException> {
        match &**loc {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => self.x_add_gap(0, false, ERefObject::Null),
            CSeq_loc::e_Whole(_) => self.x_add_ref(PART!(loc, loc => CSeq_loc::e_Whole(id) = loc, id), 0, kInvalidSeqPos, None),
            CSeq_loc::e_Int(_) => self.x_add_interval(&PART!(loc, loc => CSeq_loc::e_Int(int) = loc, int)),
            CSeq_loc::e_Pnt(pnt) => self.x_add_ref(PART!(loc, loc => CSeq_loc::e_Pnt(pnt) = loc, &pnt.id), pnt.point, 1, pnt.strand),
            CSeq_loc::e_Packed_int(_) => PART!(loc, loc => CSeq_loc::e_Packed_int(ints) = loc, &ints.0).elements().for_each(|it| self.x_add_interval(&it)),
            CSeq_loc::e_Packed_pnt(pnts) => {
                let id = PART!(loc, loc => CSeq_loc::e_Packed_pnt(pnts) = loc, &pnts.id);
                pnts.points.iter().for_each(|it| self.x_add_ref(id.clone(), *it, 1, pnts.strand));
            }
            CSeq_loc::e_Mix(_) => PART!(loc, loc => CSeq_loc::e_Mix(mix) = loc, &mix.0).elements().try_for_each(|it| self.x_add_loc(&it))?,
            CSeq_loc::e_Equiv(_) => PART!(loc, loc => CSeq_loc::e_Equiv(equiv) = loc, &equiv.0).elements().try_for_each(|it| self.x_add_loc(&it))?,
            CSeq_loc::e_Bond(_) => NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "e_Bond is not allowed as a reference type"),
            CSeq_loc::e_Feat(_) => NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "e_Feat is not allowed as a reference type"),
        }
        Ok(())
    }

    fn x_add_delta_seq(&mut self, seq: &CPart<CDelta_seq>) -> Result<(), CException> {
        match &**seq {
            CDelta_seq::e_Loc(_) => self.x_add_loc(&PART!(seq, seq => CDelta_seq::e_Loc(loc) = seq, loc))?,
            CDelta_seq::e_Literal(_) => self.x_add_literal(PART!(seq, seq => CDelta_seq::e_Literal(literal) = seq, literal)),
            CDelta_seq::e_not_set => NCBI_THROW!(CSeqMapException, eDataError = "eSeqDataError", "Can not add empty Delta-seq"),
        }
        Ok(())
    }
}
