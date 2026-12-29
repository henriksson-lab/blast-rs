//! objtools/alnmgr/alnmap: interface for examining alignments (of type Dense-seg).
//!
//! Left out, as BLAST never calls them: `GetSeqChunks`, `GetResidueIndexMap`, `CreateAlignFromRange`,
//! `x_SetRawSegType` and `CAlnMapPrinter`.
use super::alnexception::CAlnException;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::util::range::CRange;
use std::borrow::Cow;
use std::cell::{Cell, RefCell};

pub type TDim = i32;
pub type TNumrow = i32;
pub type TNumseg = i32;
pub type TNumchunk = i32;
pub type TRange = CRange<TSeqPos>;
pub type TSignedRange = CRange<TSignedSeqPos>;
/// binary OR of ESegTypeFlags
pub type TSegTypeFlags = u32;
/// binary OR of EGetChunkFlags
pub type TGetChunkFlags = i32;

// ESegTypeFlags
pub const fSeq: TSegTypeFlags = 0x0001;
pub const fNotAlignedToSeqOnAnchor: TSegTypeFlags = 0x0002;
pub const fInsert: TSegTypeFlags = fSeq | fNotAlignedToSeqOnAnchor;
/// unaligned region to the right of this segment
pub const fUnalignedOnRight: TSegTypeFlags = 0x0004;
pub const fUnalignedOnLeft: TSegTypeFlags = 0x0008;
/// maybe gaps on the right but no seq
pub const fNoSeqOnRight: TSegTypeFlags = 0x0010;
pub const fNoSeqOnLeft: TSegTypeFlags = 0x0020;
/// this is the last segment
pub const fEndOnRight: TSegTypeFlags = 0x0040;
pub const fEndOnLeft: TSegTypeFlags = 0x0080;
/// this is an unaligned region
pub const fUnaligned: TSegTypeFlags = 0x0100;
/// unaligned region to the right of the corresponding segment on the anchor
pub const fUnalignedOnRightOnAnchor: TSegTypeFlags = 0x0200;
pub const fUnalignedOnLeftOnAnchor: TSegTypeFlags = 0x0400;
pub const fTypeIsSet: TSegTypeFlags = 0x80000000;

// EGetChunkFlags
pub const fAllChunks: TGetChunkFlags = 0x0000;
pub const fIgnoreUnaligned: TGetChunkFlags = 0x0001;
pub const fInsertSameAsSeq: TGetChunkFlags = 0x0002;
pub const fDeletionSameAsGap: TGetChunkFlags = 0x0004;
pub const fIgnoreAnchor: TGetChunkFlags = fInsertSameAsSeq | fDeletionSameAsGap;
pub const fIgnoreGaps: TGetChunkFlags = 0x0008;
pub const fChunkSameAsSeg: TGetChunkFlags = 0x0010;
pub const fSkipUnalignedGaps: TGetChunkFlags = 0x0020;
pub const fSkipDeletions: TGetChunkFlags = 0x0040;
pub const fSkipAllGaps: TGetChunkFlags = fSkipUnalignedGaps | fSkipDeletions;
pub const fSkipInserts: TGetChunkFlags = 0x0080;
pub const fSkipAlnSeq: TGetChunkFlags = 0x0100;
pub const fSeqOnly: TGetChunkFlags = fSkipAllGaps | fSkipInserts;
pub const fInsertsOnly: TGetChunkFlags = fSkipAllGaps | fSkipAlnSeq;
pub const fAlnSegsOnly: TGetChunkFlags = fSkipInserts | fSkipUnalignedGaps;
pub const fDoNotTruncateSegs: TGetChunkFlags = 0x0200;
/// Add implicit unaligned regions
pub const fAddUnalignedChunks: TGetChunkFlags = 0x0400;

/// Position search options, from `IAlnExplorer`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ESearchDirection {
    /// No search
    eNone,
    /// Towards lower seq coord (to the left if plus strand, right if minus)
    eBackwards,
    /// Towards higher seq coord (to the right if plus strand, left if minus)
    eForward,
    /// Towards lower aln coord (always to the left)
    eLeft,
    /// Towards higher aln coord (always to the right)
    eRight,
}
pub use ESearchDirection::*;

#[derive(Clone, Copy)]
struct CNumSegWithOffset {
    m_AlnSeg: TNumseg,
    m_Offset: i32,
}

pub struct CAlnMap<'a> {
    pub(super) m_DS: Cow<'a, CDense_seg>,
    pub(super) m_NumRows: TNumrow,
    pub(super) m_NumSegs: TNumseg,
    pub(super) m_Anchor: TNumrow,
    m_AlnSegIdx: Vec<TNumseg>,
    m_SeqLeftSegs: Vec<Cell<TNumseg>>,
    m_SeqRightSegs: Vec<Cell<TNumseg>>,
    m_AlnStarts: Vec<TSignedSeqPos>,
    m_NumSegWithOffsets: Vec<CNumSegWithOffset>,
    /// Empty until it is needed
    m_RawSegTypes: RefCell<Vec<TSegTypeFlags>>,
}

impl<'a> CAlnMap<'a> {
    /// `CAlnMap(const CDense_seg&)`: a borrowed Dense-seg, or an owned one where the original counts references
    pub fn new(ds: Cow<'a, CDense_seg>) -> Self {
        let rows = ds.get_dim() as usize;
        let mut map = CAlnMap {
            m_NumRows: ds.get_dim(),
            m_NumSegs: ds.numseg,
            m_DS: ds,
            m_Anchor: -1,
            m_AlnSegIdx: Vec::new(),
            m_SeqLeftSegs: vec![Cell::new(-1); rows],
            m_SeqRightSegs: vec![Cell::new(-1); rows],
            m_AlnStarts: Vec::new(),
            m_NumSegWithOffsets: Vec::new(),
            m_RawSegTypes: RefCell::new(Vec::new()),
        };
        map.x_create_aln_starts();
        map
    }

    fn x_create_aln_starts(&mut self) {
        self.m_AlnStarts.clear();
        let mut start = 0;
        let mut len = 0;
        for i in 0..self.get_num_segs() {
            start += len;
            self.m_AlnStarts.push(start);
            len = self.m_DS.lens[i as usize] as i32;
        }
    }

    pub fn unset_anchor(&mut self) {
        self.m_AlnSegIdx.clear();
        self.m_NumSegWithOffsets.clear();
        self.m_RawSegTypes.get_mut().clear();
        self.m_Anchor = -1;
        // we need to call this in order to reset the aln starts
        self.x_create_aln_starts();
    }

    pub fn set_anchor(&mut self, anchor: TNumrow) -> Result<(), CException> {
        if anchor == -1 {
            self.unset_anchor();
            return Ok(());
        }
        if anchor < 0 || anchor >= self.m_NumRows {
            NCBI_THROW!(CAlnException, eInvalidRow, "CAlnVec::SetAnchor(): Invalid row");
        }
        self.m_AlnSegIdx.clear();
        self.m_AlnStarts.clear();
        self.m_NumSegWithOffsets.clear();
        self.m_RawSegTypes.get_mut().clear();

        let mut start = 0;
        let mut len = 0;
        let mut aln_seg = -1;
        let mut offset = 0;

        self.m_Anchor = anchor;
        for i in 0..self.m_NumSegs {
            if self.x_start(i, anchor) != -1 {
                aln_seg += 1;
                offset = 0;
                self.m_AlnSegIdx.push(i);
                self.m_NumSegWithOffsets.push(CNumSegWithOffset { m_AlnSeg: aln_seg, m_Offset: 0 });
                start += len;
                self.m_AlnStarts.push(start);
                len = self.m_DS.lens[i as usize] as i32;
            } else {
                offset += 1;
                self.m_NumSegWithOffsets.push(CNumSegWithOffset { m_AlnSeg: aln_seg, m_Offset: offset });
            }
        }
        if self.m_AlnSegIdx.is_empty() {
            NCBI_THROW!(CAlnException, eInvalidDenseg, "CAlnVec::SetAnchor(): Invalid Dense-seg: No sequence on the anchor row");
        }
        Ok(())
    }

    /// `m_Starts[seg * m_NumRows + row]`
    #[inline]
    pub(super) fn x_start(&self, seg: TNumseg, row: TNumrow) -> TSignedSeqPos {
        self.m_DS.starts[(seg * self.m_NumRows + row) as usize]
    }

    /// Underlying Dense_seg accessor
    pub fn get_denseg(&self) -> &CDense_seg {
        &self.m_DS
    }

    pub fn get_num_segs(&self) -> TNumseg {
        if self.is_set_anchor() { self.m_AlnSegIdx.len() as TNumseg } else { self.m_NumSegs }
    }

    pub fn get_num_rows(&self) -> TDim {
        self.m_NumRows
    }

    pub fn is_set_anchor(&self) -> bool {
        self.m_Anchor >= 0
    }

    pub fn get_anchor(&self) -> TNumrow {
        self.m_Anchor
    }

    pub fn get_seq_id(&self, row: TNumrow) -> &CSeq_id {
        &self.m_DS.ids[row as usize]
    }

    fn x_get_seg_from_raw_seg(&self, raw_seg: TNumseg) -> CNumSegWithOffset {
        if self.is_set_anchor() { self.m_NumSegWithOffsets[raw_seg as usize] } else { CNumSegWithOffset { m_AlnSeg: raw_seg, m_Offset: 0 } }
    }

    fn x_get_raw_seg_from_seg(&self, seg: TNumseg) -> TNumseg {
        if self.is_set_anchor() { self.m_AlnSegIdx[seg as usize] } else { seg }
    }

    /// `GetAlnStart(TNumseg)`
    pub fn get_aln_start(&self, seg: TNumseg) -> TSeqPos {
        self.m_AlnStarts[seg as usize] as TSeqPos
    }

    /// `GetAlnStop(TNumseg)`
    pub fn get_aln_stop_of_seg(&self, seg: TNumseg) -> TSeqPos {
        (self.m_AlnStarts[seg as usize] as TSeqPos).wrapping_add(self.m_DS.lens[self.x_get_raw_seg_from_seg(seg) as usize]).wrapping_sub(1)
    }

    /// `GetAlnStop(void)`
    pub fn get_aln_stop(&self) -> TSeqPos {
        self.get_aln_stop_of_seg(self.get_num_segs() - 1)
    }

    /// Number of residues a position of the alignment stands for: 3 for a translated row
    pub fn get_width(&self, row: TNumrow) -> i32 {
        let widths = self.m_DS.get_widths();
        if widths.is_empty() { 1 } else { widths[row as usize] }
    }

    pub(super) fn x_get_len(&self, row: TNumrow, seg: TNumseg) -> TSeqPos {
        let len = self.m_DS.lens[seg as usize];
        if self.get_width(row) != 1 {
            debug_assert!(self.get_width(row) == 3);
            len.wrapping_mul(3)
        } else {
            len
        }
    }

    fn x_get_raw_start(&self, row: TNumrow, seg: TNumseg) -> TSignedSeqPos {
        self.x_start(seg, row)
    }

    fn x_get_raw_stop(&self, row: TNumrow, seg: TNumseg) -> TSignedSeqPos {
        let start = self.x_get_raw_start(row, seg);
        if start > -1 { start.wrapping_add(self.x_get_len(row, seg) as i32).wrapping_sub(1) } else { -1 }
    }

    pub fn is_positive_strand(&self, row: TNumrow) -> bool {
        let strands = self.m_DS.get_strands();
        strands.is_empty() || strands[row as usize] != eNa_strand_minus
    }

    pub fn is_negative_strand(&self, row: TNumrow) -> bool {
        !self.is_positive_strand(row)
    }

    /// returns +/- 1
    pub fn strand_sign(&self, row: TNumrow) -> i32 {
        if self.is_positive_strand(row) { 1 } else { -1 }
    }

    pub fn get_start(&self, row: TNumrow, seg: TNumseg, offset: i32) -> TSignedSeqPos {
        self.x_start(self.x_get_raw_seg_from_seg(seg) + offset, row)
    }

    pub fn get_len(&self, seg: TNumseg, offset: i32) -> TSeqPos {
        self.m_DS.lens[(self.x_get_raw_seg_from_seg(seg) + offset) as usize]
    }

    pub fn get_seq_len(&self, row: TNumrow, seg: TNumseg, offset: i32) -> TSeqPos {
        self.x_get_len(row, self.x_get_raw_seg_from_seg(seg) + offset)
    }

    pub fn get_stop(&self, row: TNumrow, seg: TNumseg, offset: i32) -> TSignedSeqPos {
        let start = self.get_start(row, seg, offset);
        if start > -1 { start.wrapping_add(self.get_seq_len(row, seg, offset) as i32).wrapping_sub(1) } else { -1 }
    }

    pub fn get_range(&self, row: TNumrow, seg: TNumseg, offset: i32) -> TSignedRange {
        let start = self.get_start(row, seg, offset);
        if start > -1 { TSignedRange::new(start, self.get_stop(row, seg, offset)) } else { TSignedRange::new(-1, -1) }
    }

    /// seq coords, with strand
    pub fn get_seq_start(&self, row: TNumrow) -> Result<TSeqPos, CException> {
        let seg = if self.is_positive_strand(row) { self.x_get_seq_left_seg(row)? } else { self.x_get_seq_right_seg(row)? };
        Ok(self.x_start(seg, row) as TSeqPos)
    }

    pub fn get_seq_stop(&self, row: TNumrow) -> Result<TSeqPos, CException> {
        let seg = if self.is_positive_strand(row) { self.x_get_seq_right_seg(row)? } else { self.x_get_seq_left_seg(row)? };
        Ok((self.x_start(seg, row) as TSeqPos).wrapping_add(self.x_get_len(row, seg)).wrapping_sub(1))
    }

    pub fn get_seq_range(&self, row: TNumrow) -> Result<TRange, CException> {
        Ok(TRange::new(self.get_seq_start(row)?, self.get_seq_stop(row)?))
    }

    pub fn get_seq_aln_range(&self, row: TNumrow) -> Result<TSignedRange, CException> {
        Ok(TSignedRange::new(self.get_seq_aln_start(row)?, self.get_seq_aln_stop(row)?))
    }

    pub fn get_seg_type(&self, row: TNumrow, seg: TNumseg, offset: i32) -> TSegTypeFlags {
        self.x_get_raw_seg_type(row, self.x_get_raw_seg_from_seg(seg) + offset)
    }

    pub fn is_type_insert(r#type: TSegTypeFlags) -> bool {
        (r#type & fInsert) == fInsert
    }

    pub fn get_type_at_aln_pos(&self, row: TNumrow, aln_pos: TSeqPos) -> TSegTypeFlags {
        self.get_seg_type(row, self.get_seg(aln_pos), 0)
    }

    fn x_get_raw_seg_type(&self, row: TNumrow, seg: TNumseg) -> TSegTypeFlags {
        let mut types = self.m_RawSegTypes.borrow_mut();
        if types.is_empty() {
            types.resize((self.m_NumRows * self.m_NumSegs) as usize, 0);
        }
        if types[row as usize] & fTypeIsSet == 0 {
            self.x_set_raw_seg_types(&mut types, row);
        }
        types[(self.m_NumRows * seg + row) as usize] & !fTypeIsSet
    }

    fn x_set_raw_seg_types(&self, types: &mut [TSegTypeFlags], row: TNumrow) {
        // Check if already done
        if types[row as usize] & fTypeIsSet != 0 {
            return;
        }

        // Determine values
        let plus = self.is_positive_strand(row);
        let index = |seg: TNumseg, row: TNumrow| (seg * self.m_NumRows + row) as usize;

        // If anchor exists, calculate it first, since it is needed for the other rows.
        let anchored = self.is_set_anchor();
        if anchored && row != self.m_Anchor {
            self.x_set_raw_seg_types(types, self.m_Anchor);
        }

        // Ends
        types[index(0, row)] |= fEndOnLeft;
        types[index(self.m_NumSegs - 1, row)] |= fEndOnRight;

        // Left-to-right pass
        let mut left_seq_pos: i32 = -1;
        for seg in 0..self.m_NumSegs {
            let flags = &mut types[index(seg, row)];
            if left_seq_pos < 0 {
                *flags |= fNoSeqOnLeft;
            }
            let start = self.x_start(seg, row);
            if start >= 0 {
                *flags |= fSeq;
                let len = self.x_get_len(row, seg);
                if left_seq_pos > 0 {
                    // Check for unaligned seq on left
                    if if plus { start > left_seq_pos } else { (start as TSeqPos).wrapping_add(len) < left_seq_pos as TSeqPos } {
                        *flags |= fUnalignedOnLeft;
                    }
                }
                left_seq_pos = if plus { (start as TSeqPos).wrapping_add(len) as i32 } else { start };
            } else if anchored && row == self.m_Anchor {
                // Gap
                *flags |= fNotAlignedToSeqOnAnchor;
            }
        }

        // Right-to-left pass
        let mut right_seq_pos: i32 = -1;
        for seg in (0..self.m_NumSegs).rev() {
            let idx = index(seg, row);
            if right_seq_pos < 0 {
                types[idx] |= fNoSeqOnRight;
            }
            let start = self.x_start(seg, row);
            if start >= 0 {
                let len = self.x_get_len(row, seg);
                if right_seq_pos > 0 {
                    // Check for unaligned seq on right
                    if if plus { (start as TSeqPos).wrapping_add(len) < right_seq_pos as TSeqPos } else { start > right_seq_pos } {
                        types[idx] |= fUnalignedOnRight;
                    }
                }
                right_seq_pos = if plus { start } else { (start as TSeqPos).wrapping_add(len) as i32 };
            }
            // What's going on on the anchor?
            if anchored {
                let anchor = types[index(seg, self.m_Anchor)];
                if anchor & fSeq == 0 {
                    types[idx] |= fNotAlignedToSeqOnAnchor;
                }
                if anchor & fUnalignedOnRight != 0 {
                    types[idx] |= fUnalignedOnRightOnAnchor;
                }
                if anchor & fUnalignedOnLeft != 0 {
                    types[idx] |= fUnalignedOnLeftOnAnchor;
                }
            }
            // Regardless what the type is, mark it as set
            types[idx] |= fTypeIsSet;
        }
    }

    /// Segment of an alignment position, -1 if out of range
    pub fn get_seg(&self, aln_pos: TSeqPos) -> TNumseg {
        let mut btm = 0;
        let mut top = self.m_AlnStarts.len() as TNumseg - 1;
        if aln_pos > self.get_aln_stop_of_seg(top) {
            return -1; // out of range
        }
        while btm < top {
            let mid = (top + btm) / 2;
            if self.m_AlnStarts[mid as usize] == aln_pos as TSignedSeqPos {
                return mid;
            }
            if self.m_AlnStarts[mid as usize + 1] <= aln_pos as TSignedSeqPos {
                btm = mid + 1;
            } else {
                top = mid;
            }
        }
        top
    }

    fn x_first_seq_seg(&self, row: TNumrow, from_left: bool) -> Option<TNumseg> {
        let mut segs = 0..self.m_NumSegs;
        let has_seq = |seg: &TNumseg| self.x_start(*seg, row) >= 0;
        if from_left { segs.find(has_seq) } else { segs.rfind(has_seq) }
    }

    /// if seq_pos falls outside the seq range or into an unaligned region: if dir is not provided, returns
    /// -1; if dir is provided, returns the seg nearest to that direction
    pub fn get_raw_seg(&self, row: TNumrow, seq_pos: TSeqPos, dir: ESearchDirection, try_reverse_dir: bool) -> Result<TNumseg, CException> {
        let sseq_pos = seq_pos as TSignedSeqPos;
        let mut btm = 0;
        let mut cur_btm = 0;
        let last = self.m_NumSegs - 1;
        let mut top = last;
        let mut cur_top = last;
        let plus = self.is_positive_strand(row);

        // if out-of-range, return either -1 or the closest seg in dir direction
        if sseq_pos < self.get_seq_start(row)? as TSignedSeqPos {
            if dir == eNone {
                return Ok(-1);
            } else if dir == eForward || dir == (if plus { eRight } else { eLeft }) || try_reverse_dir {
                if let Some(seg) = self.x_first_seq_seg(row, plus) {
                    return Ok(seg);
                }
            }
        } else if sseq_pos > self.get_seq_stop(row)? as TSignedSeqPos {
            if dir == eNone {
                return Ok(-1);
            } else if dir == eBackwards || dir == (if plus { eLeft } else { eRight }) || try_reverse_dir {
                if let Some(seg) = self.x_first_seq_seg(row, !plus) {
                    return Ok(seg);
                }
            }
        }

        // main loop
        let strand_seg = |cur: TNumseg| if plus { cur } else { last - cur };
        let start_of = |cur: TNumseg| self.x_start(strand_seg(cur), row);
        let holds = |cur: TNumseg, start: TSignedSeqPos| sseq_pos >= start && seq_pos < (start as TSeqPos).wrapping_add(self.x_get_len(row, strand_seg(cur)));
        while btm <= top {
            let mid = (top + btm) / 2;
            let mut cur = mid;

            // binary search: find the first non-gapped seg to the right
            while cur <= top && start_of(cur) < 0 {
                cur += 1;
            }
            if cur <= top {
                let start = start_of(cur);
                if holds(cur, start) {
                    return Ok(strand_seg(cur)); // found
                }
                if sseq_pos > start {
                    btm = cur + 1;
                    cur_btm = cur;
                } else {
                    top = mid - 1;
                    cur_top = cur;
                }
                continue;
            }

            // if couldn't, try left
            cur = mid - 1;
            while cur >= btm && start_of(cur) < 0 {
                cur -= 1;
            }
            if cur >= btm {
                let start = start_of(cur);
                if holds(cur, start) {
                    return Ok(strand_seg(cur)); // found
                }
                if sseq_pos > start {
                    btm = mid + 1;
                    cur_btm = cur;
                } else {
                    top = cur - 1;
                    cur_top = cur;
                }
                continue;
            }

            // if can't, that means all segs in btm..top are gaps
            break;
        }

        // if not found (unaligned region) return either -1 or the closest seg in dir direction
        Ok(if dir == eNone {
            -1
        } else if dir == eBackwards || dir == (if plus { eLeft } else { eRight }) {
            strand_seg(cur_btm)
        } else {
            strand_seg(cur_top)
        })
    }

    /// if seq pos is a gap or unaligned region, the search goes in the direction given
    pub fn get_aln_pos_from_seq_pos(&self, row: TNumrow, seq_pos: TSeqPos, dir: ESearchDirection, try_reverse_dir: bool) -> Result<TSignedSeqPos, CException> {
        let raw_seg = self.get_raw_seg(row, seq_pos, dir, try_reverse_dir)?;
        if raw_seg < 0 {
            // out of seq range
            return Ok(-1);
        }

        let start = self.x_start(raw_seg, row) as TSeqPos;
        let len = self.x_get_len(row, raw_seg);
        let stop = start.wrapping_add(len).wrapping_sub(1);
        let plus = self.is_positive_strand(row);

        let seg = self.x_get_seg_from_raw_seg(raw_seg);

        if dir == eNone {
            if seg.m_Offset != 0 {
                // seq pos is within an insert
                return Ok(-1);
            }
        } else {
            // check if within unaligned region
            // if seq_pos outside the segment returned by GetRawSeg, then return the edge alnpos
            if if plus { seq_pos < start } else { seq_pos > stop } {
                return Ok(self.get_aln_start(seg.m_AlnSeg) as TSignedSeqPos);
            }
            if if plus { seq_pos > stop } else { seq_pos < start } {
                return Ok(self.get_aln_stop_of_seg(seg.m_AlnSeg) as TSignedSeqPos);
            }

            // check if within an insert
            if seg.m_Offset != 0 && (dir == eRight || dir == (if plus { eForward } else { eBackwards })) {
                // seek the nearest alnpos on the right
                return Ok(if seg.m_AlnSeg < self.get_num_segs() - 1 {
                    self.get_aln_start(seg.m_AlnSeg + 1) as TSignedSeqPos
                } else if try_reverse_dir {
                    self.get_aln_stop_of_seg(seg.m_AlnSeg) as TSignedSeqPos
                } else {
                    -1
                });
            }
            if seg.m_Offset != 0 && (dir == eLeft || dir == (if plus { eBackwards } else { eForward })) {
                // seek the nearest alnpos on left
                return Ok(if seg.m_AlnSeg >= 0 {
                    self.get_aln_stop_of_seg(seg.m_AlnSeg) as TSignedSeqPos
                } else if try_reverse_dir {
                    self.get_aln_start(seg.m_AlnSeg + 1) as TSignedSeqPos
                } else {
                    -1
                });
            }
        }

        // main case: seq_pos is within an alnseg
        let delta = seq_pos.wrapping_sub(start) / self.get_width(row) as TSeqPos;
        let aln_start = self.m_AlnStarts[seg.m_AlnSeg as usize] as TSeqPos;
        Ok(aln_start.wrapping_add(if plus { delta } else { self.m_DS.lens[raw_seg as usize].wrapping_sub(1).wrapping_sub(delta) }) as TSignedSeqPos)
    }

    fn x_find_closest_seq_pos(&self, row: TNumrow, seg: TNumseg, dir: ESearchDirection, try_reverse_dir: bool) -> Result<TSignedSeqPos, CException> {
        debug_assert!(self.x_get_raw_start(row, seg) == -1);
        let mut dir = dir;
        if dir == eNone {
            return Ok(-1);
        }
        let orig_seg = seg;
        let mut seg = seg;
        let mut pos = -1;
        let mut reverse_pass = false;

        loop {
            let plus = self.is_positive_strand(row);
            let left = dir == eLeft || dir == (if plus { eBackwards } else { eForward });
            // the edge of the segment that is reached first
            let edge = |seg: TNumseg| if left == plus { self.x_get_raw_stop(row, seg) } else { self.x_get_raw_start(row, seg) };
            if left {
                seg -= 1;
                while seg >= 0 && pos == -1 {
                    pos = edge(seg);
                    seg -= 1;
                }
            } else {
                seg += 1;
                while seg < self.m_NumSegs && pos == -1 {
                    pos = edge(seg);
                    seg += 1;
                }
            }
            if !try_reverse_dir {
                break;
            }
            if pos >= 0 {
                break; // found
            } else if reverse_pass {
                NCBI_THROW!(CAlnException, eInvalidDenseg, format!("Invalid Dense-seg: Row {row} contains gaps only."));
            }
            // not found, try reverse direction
            reverse_pass = true;
            seg = orig_seg;
            dir = match dir {
                eLeft => eRight,
                eRight => eLeft,
                eForward => eBackwards,
                eBackwards => eForward,
                eNone => eNone,
            };
        }
        Ok(pos)
    }

    /// if seq pos is a gap, the search goes in the direction given
    pub fn get_seq_pos_from_aln_pos(&self, for_row: TNumrow, aln_pos: TSeqPos, dir: ESearchDirection, try_reverse_dir: bool) -> Result<TSignedSeqPos, CException> {
        let aln_pos = aln_pos.min(self.get_aln_stop()); // out-of-range adjustment
        let seg = self.get_seg(aln_pos);
        let mut pos = self.get_start(for_row, seg, 0);
        if pos >= 0 {
            let delta = aln_pos.wrapping_sub(self.get_aln_start(seg)).wrapping_mul(self.get_width(for_row) as TSeqPos);
            pos = pos.wrapping_add(if self.is_positive_strand(for_row) {
                delta
            } else {
                self.x_get_len(for_row, self.x_get_raw_seg_from_seg(seg)).wrapping_sub(1).wrapping_sub(delta)
            } as i32);
        } else if dir != eNone {
            // it is a gap, search in the neighbouring segments according to search direction (dir) and strand
            pos = self.x_find_closest_seq_pos(for_row, self.x_get_raw_seg_from_seg(seg), dir, try_reverse_dir)?;
        }
        Ok(pos)
    }

    pub fn get_seq_pos_from_seq_pos(&self, for_row: TNumrow, row: TNumrow, seq_pos: TSeqPos, dir: ESearchDirection, try_reverse_dir: bool) -> Result<TSignedSeqPos, CException> {
        let raw_seg = self.get_raw_seg(row, seq_pos, eNone, true)?;
        if raw_seg < 0 {
            return Ok(-1);
        }
        let mut pos = self.x_start(raw_seg, for_row);
        if pos >= 0 {
            let mut delta = seq_pos.wrapping_sub(self.x_start(raw_seg, row) as TSeqPos);
            if self.get_width(for_row) != self.get_width(row) {
                delta = (delta / self.get_width(row) as TSeqPos).wrapping_mul(self.get_width(for_row) as TSeqPos);
            }
            pos = pos.wrapping_add(if self.strand_sign(row) == self.strand_sign(for_row) {
                delta
            } else {
                self.x_get_len(for_row, raw_seg).wrapping_sub(1).wrapping_sub(delta)
            } as i32);
        } else {
            pos = self.x_find_closest_seq_pos(for_row, raw_seg, dir, try_reverse_dir)?;
        }
        Ok(pos)
    }

    pub(super) fn x_get_seq_left_seg(&self, row: TNumrow) -> Result<TNumseg, CException> {
        let seg = &self.m_SeqLeftSegs[row as usize];
        if seg.get() < 0 {
            match self.x_first_seq_seg(row, true) {
                Some(found) => seg.set(found),
                None => NCBI_THROW!(CAlnException, eInvalidDenseg, format!("CAlnVec::x_GetSeqLeftSeg(): Invalid Dense-seg: Row {row} contains gaps only.")),
            }
        }
        Ok(seg.get())
    }

    pub(super) fn x_get_seq_right_seg(&self, row: TNumrow) -> Result<TNumseg, CException> {
        let seg = &self.m_SeqRightSegs[row as usize];
        if seg.get() < 0 {
            match self.x_first_seq_seg(row, false) {
                Some(found) => seg.set(found),
                None => NCBI_THROW!(CAlnException, eInvalidDenseg, format!("CAlnVec::x_GetSeqRightSeg(): Invalid Dense-seg: Row {row} contains gaps only.")),
            }
        }
        Ok(seg.get())
    }

    /// aln coords, strand ignored
    pub fn get_seq_aln_start(&self, row: TNumrow) -> Result<TSignedSeqPos, CException> {
        if self.is_set_anchor() {
            let found = self.m_AlnSegIdx.iter().position(|seg| self.x_start(*seg, row) >= 0);
            Ok(found.map_or(-1, |seg| self.get_aln_start(seg as TNumseg) as TSignedSeqPos))
        } else {
            Ok(self.get_aln_start(self.x_get_seq_left_seg(row)?) as TSignedSeqPos)
        }
    }

    pub fn get_seq_aln_stop(&self, row: TNumrow) -> Result<TSignedSeqPos, CException> {
        if self.is_set_anchor() {
            let found = self.m_AlnSegIdx.iter().rposition(|seg| self.x_start(*seg, row) >= 0);
            Ok(found.map_or(-1, |seg| self.get_aln_stop_of_seg(seg as TNumseg) as TSignedSeqPos))
        } else {
            Ok(self.get_aln_stop_of_seg(self.x_get_seq_right_seg(row)?) as TSignedSeqPos)
        }
    }

    /// Get a vector of chunks defined by flags in alignment coords range
    pub fn get_aln_chunks(&self, row: TNumrow, range: &TSignedRange, flags: TGetChunkFlags) -> Result<CAlnChunkVec<'_, 'a>, CException> {
        let mut vec = CAlnChunkVec { m_AlnMap: self, m_Row: row, m_StartSegs: Vec::new(), m_StopSegs: Vec::new(), m_LeftDelta: 0, m_RightDelta: 0 };

        // boundaries check
        if range.get_to() < 0 || range.get_from() > self.get_aln_stop() as TSignedSeqPos {
            return Ok(vec);
        }

        // determine the participating segments range
        let left_seg;
        let right_seg;
        if range.get_from() < 0 {
            left_seg = 0;
        } else {
            let aln_seg = self.get_seg(range.get_from() as TSeqPos);
            left_seg = self.x_get_raw_seg_from_seg(aln_seg);
            if flags & fDoNotTruncateSegs == 0 {
                vec.m_LeftDelta = (range.get_from() as TSeqPos).wrapping_sub(self.get_aln_start(aln_seg));
            }
        }
        if range.get_to() as TSeqPos > self.get_aln_stop() {
            right_seg = self.m_NumSegs - 1;
        } else {
            let aln_seg = self.get_seg(range.get_to() as TSeqPos);
            right_seg = self.x_get_raw_seg_from_seg(aln_seg);
            if flags & fDoNotTruncateSegs == 0 {
                vec.m_RightDelta = self.get_aln_stop_of_seg(aln_seg).wrapping_sub(range.get_to() as TSeqPos);
            }
        }

        self.x_get_chunks(&mut vec, row, left_seg, right_seg, flags)?;
        Ok(vec)
    }

    fn x_skip_type(&self, r#type: TSegTypeFlags, flags: TGetChunkFlags) -> bool {
        let skip = if r#type & fSeq != 0 {
            if r#type & fNotAlignedToSeqOnAnchor != 0 { fSkipInserts } else { fSkipAlnSeq }
        } else if r#type & fNotAlignedToSeqOnAnchor != 0 {
            fSkipUnalignedGaps
        } else {
            fSkipDeletions
        };
        flags & skip != 0
    }

    fn x_compare_adjacent_seg_types(&self, left_type: TSegTypeFlags, right_type: TSegTypeFlags, flags: TGetChunkFlags) -> bool {
        if flags & fChunkSameAsSeg != 0 {
            return false;
        }
        if (left_type & fSeq) != (right_type & fSeq) {
            return false;
        }
        if flags & fIgnoreUnaligned == 0
            && (left_type & (fUnalignedOnRight | fUnalignedOnRightOnAnchor) != 0 || right_type & (fUnalignedOnLeft | fUnalignedOnLeftOnAnchor) != 0)
        {
            return false;
        }
        if (left_type & fNotAlignedToSeqOnAnchor) == (right_type & fNotAlignedToSeqOnAnchor) {
            return true;
        }
        if left_type & fSeq != 0 { flags & fInsertSameAsSeq != 0 } else { flags & fDeletionSameAsGap != 0 }
    }

    fn x_get_chunks(&self, vec: &mut CAlnChunkVec, row: TNumrow, left_seg: TNumseg, right_seg: TNumseg, flags: TGetChunkFlags) -> Result<(), CException> {
        if left_seg > right_seg {
            NCBI_THROW!(CAlnException, eInvalidSegment, "Invalid segments range");
        }

        // add the participating segments to the vector
        let mut seg = left_seg;
        while seg <= right_seg {
            let r#type = self.x_get_raw_seg_type(row, seg);

            // see if the segment needs to be skipped
            if self.x_skip_type(r#type, flags) {
                if seg == left_seg {
                    vec.m_LeftDelta = 0;
                } else if seg == right_seg {
                    vec.m_RightDelta = 0;
                }
                seg += 1;
                continue;
            }

            vec.m_StartSegs.push(seg); // start seg

            // find the stop seg
            let mut test_seg = seg;
            while test_seg < right_seg {
                test_seg += 1;
                let test_type = self.x_get_raw_seg_type(row, test_seg);
                if self.x_compare_adjacent_seg_types(r#type, test_type, flags) {
                    seg = test_seg;
                    continue;
                }

                // include included gaps if desired
                if flags & fIgnoreGaps != 0 && test_type & fSeq == 0 && self.x_compare_adjacent_seg_types(r#type & !fSeq, test_type, flags) {
                    continue;
                }
                break;
            }
            vec.m_StopSegs.push(seg);

            // add unaligned chunk if needed
            if flags & fAddUnalignedChunks != 0 && r#type & fUnalignedOnRight != 0 {
                vec.m_StartSegs.push(seg + 1);
                vec.m_StopSegs.push(seg);
            }
            seg += 1;
        }
        Ok(())
    }
}

pub struct CAlnChunk {
    m_TypeFlags: TSegTypeFlags,
    m_SeqRange: TSignedRange,
    m_AlnRange: TSignedRange,
}

impl CAlnChunk {
    pub fn get_type(&self) -> TSegTypeFlags {
        self.m_TypeFlags
    }

    pub fn get_range(&self) -> &TSignedRange {
        &self.m_SeqRange
    }

    pub fn get_aln_range(&self) -> &TSignedRange {
        &self.m_AlnRange
    }

    pub fn is_gap(&self) -> bool {
        self.m_SeqRange.get_from() < 0
    }
}

pub struct CAlnChunkVec<'m, 'a> {
    m_AlnMap: &'m CAlnMap<'a>,
    m_Row: TNumrow,
    m_StartSegs: Vec<TNumseg>,
    m_StopSegs: Vec<TNumseg>,
    m_LeftDelta: TSeqPos,
    m_RightDelta: TSeqPos,
}

impl CAlnChunkVec<'_, '_> {
    pub fn size(&self) -> TNumchunk {
        self.m_StartSegs.len() as TNumchunk
    }

    pub fn iter(&self) -> impl Iterator<Item = CAlnChunk> + '_ {
        (0..self.size()).map(|i| self.at(i))
    }

    fn x_unaligned(&self, start_seg: TNumseg, stop_seg: TNumseg) -> CAlnChunk {
        // deal with unaligned regions
        let map = self.m_AlnMap;
        let row = self.m_Row;
        let (mut l_from, mut l_to, mut r_from, mut r_to, mut aln_from, mut aln_to) = (-1, -1, -1, -1, -1, -1);
        let range = |seg| {
            let from = map.x_start(seg, row);
            (from, from.wrapping_add(map.x_get_len(row, seg) as i32).wrapping_sub(1))
        };

        // explore on the left
        for l_seg in (0..start_seg).rev() {
            let r#type = map.x_get_raw_seg_type(row, l_seg);
            if r#type & fSeq != 0 && l_from == -1 {
                (l_from, l_to) = range(l_seg);
                if aln_to != -1 {
                    break;
                }
            }
            if r#type & fNotAlignedToSeqOnAnchor == 0 && r#type & fSeq != 0 && aln_to == -1 {
                aln_to = map.get_aln_stop_of_seg(map.x_get_seg_from_raw_seg(l_seg).m_AlnSeg) as TSignedSeqPos;
                if l_from != -1 {
                    break;
                }
            }
        }

        // explore on the right
        for r_seg in stop_seg + 1..map.m_NumSegs {
            let r#type = map.x_get_raw_seg_type(row, r_seg);
            if r#type & fSeq != 0 && r_from == -1 {
                (r_from, r_to) = range(r_seg);
                if aln_from != -1 {
                    break;
                }
            }
            if r#type & fNotAlignedToSeqOnAnchor == 0 && r#type & fSeq != 0 && aln_from == -1 {
                aln_from = map.get_aln_start(map.x_get_seg_from_raw_seg(r_seg).m_AlnSeg) as TSignedSeqPos;
                if r_from != -1 {
                    break;
                }
            }
        }

        CAlnChunk {
            m_TypeFlags: fUnaligned | fInsert,
            m_SeqRange: if map.is_positive_strand(row) { TSignedRange::new(l_to + 1, r_from - 1) } else { TSignedRange::new(r_to + 1, l_from - 1) },
            m_AlnRange: TSignedRange::new(aln_from, aln_to),
        }
    }

    /// `operator[]`
    pub fn at(&self, i: TNumchunk) -> CAlnChunk {
        let start_seg = self.m_StartSegs[i as usize];
        let stop_seg = self.m_StopSegs[i as usize];
        if start_seg > stop_seg {
            return self.x_unaligned(start_seg, stop_seg);
        }
        let map = self.m_AlnMap;
        let row = self.m_Row;
        let plus = map.is_positive_strand(row);

        let mut from = map.x_start(start_seg, row);
        let mut to;
        if from >= 0 {
            to = from.wrapping_add(map.x_get_len(row, start_seg) as i32).wrapping_sub(1);
        } else {
            from = -1;
            to = -1;
        }

        let mut type_flags = map.x_get_raw_seg_type(row, start_seg);
        for seg in start_seg + 1..=stop_seg {
            let r#type = map.x_get_raw_seg_type(row, seg);
            if r#type & fSeq != 0 {
                // extend the range
                let len = map.x_get_len(row, seg) as i32;
                if plus {
                    to = to.wrapping_add(len);
                } else {
                    from = from.wrapping_sub(len);
                }
            }
            // extend the type
            type_flags |= r#type;
        }

        // determine the aln range
        let mut seg = map.x_get_seg_from_raw_seg(start_seg);
        let aln_from = if seg.m_AlnSeg < 0 {
            // before the aln start
            0
        } else if seg.m_Offset > 0 {
            // between aln segs
            map.get_aln_stop_of_seg(seg.m_AlnSeg).wrapping_add(1)
        } else {
            // at an aln seg
            map.get_aln_start(seg.m_AlnSeg).wrapping_add(if i == 0 { self.m_LeftDelta } else { 0 })
        } as TSignedSeqPos;
        seg = map.x_get_seg_from_raw_seg(stop_seg);
        let aln_to = if seg.m_AlnSeg < 0 {
            -1
        } else if seg.m_Offset > 0 {
            map.get_aln_stop_of_seg(seg.m_AlnSeg) as TSignedSeqPos
        } else {
            map.get_aln_stop_of_seg(seg.m_AlnSeg).wrapping_sub(if i == self.size() - 1 { self.m_RightDelta } else { 0 }) as TSignedSeqPos
        };

        // fix if extreme end
        let width = map.get_width(row) as TSeqPos;
        if i == 0 && self.m_LeftDelta != 0 {
            if from >= 0 {
                let delta = self.m_LeftDelta.wrapping_mul(width) as i32;
                if plus {
                    from = from.wrapping_add(delta);
                } else {
                    to = to.wrapping_sub(delta);
                }
                type_flags &= !fNoSeqOnLeft;
            }
            type_flags &= !(fUnalignedOnLeft | fEndOnLeft);
        }
        if i == self.size() - 1 && self.m_RightDelta != 0 {
            if from >= 0 {
                let delta = self.m_RightDelta.wrapping_mul(width) as i32;
                if plus {
                    to = to.wrapping_sub(delta);
                } else {
                    from = from.wrapping_add(delta);
                }
                type_flags &= !fNoSeqOnRight;
            }
            type_flags &= !(fUnalignedOnRight | fEndOnRight);
        }

        CAlnChunk { m_TypeFlags: type_flags, m_SeqRange: TSignedRange::new(from, to), m_AlnRange: TSignedRange::new(aln_from, aln_to) }
    }
}
