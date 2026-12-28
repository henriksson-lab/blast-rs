//! objects/seq/seqlocinfo: masked regions of a sequence, with their reading frame.
//!
//! The objects are owned here, where the original shares them through `CRef`. Left out: output as text.
use crate::corelib::ncbiexpt::CException;
use crate::objects::seqloc::*;
use crate::objects::TSeqPos;
use crate::util::range::TSeqRange;
use std::ops::{Deref, DerefMut};

/// `ETranslationFrame`
pub const eFramePlus1: i32 = 1;
pub const eFramePlus2: i32 = 2;
pub const eFramePlus3: i32 = 3;
pub const eFrameMinus1: i32 = -1;
pub const eFrameMinus2: i32 = -2;
pub const eFrameMinus3: i32 = -3;
pub const eFrameNotSet: i32 = 0;

#[derive(Debug, Clone)]
pub struct CSeqLocInfo {
    m_interval: CSeq_interval,
    /// For translated nucleotide sequence
    m_frame: i32,
}

impl CSeqLocInfo {
    /// Error `out_of_range` if there is no such frame.
    pub fn new(interval: CSeq_interval, frame: i32) -> Result<Self, CException> {
        let mut r = CSeqLocInfo { m_interval: interval, m_frame: eFrameNotSet };
        r.set_frame(frame)?;
        Ok(r)
    }

    /// `CSeqLocInfo(id, range, frame)`
    pub fn from_range(id: &CSeq_id, range: &TSeqRange, frame: i32) -> Result<Self, CException> {
        Self::new(CSeq_interval::new(id, range.get_from(), range.get_to_open(), eNa_strand_unknown), frame)
    }

    pub fn get_interval(&self) -> &CSeq_interval {
        &self.m_interval
    }

    pub fn get_seq_id(&self) -> &CSeq_id {
        &self.m_interval.id
    }

    pub fn set_interval(&mut self, interval: CSeq_interval) {
        self.m_interval = interval;
    }

    pub fn get_strand(&self) -> ENa_strand {
        match self.get_frame() {
            eFramePlus1 | eFramePlus2 | eFramePlus3 => eNa_strand_plus,
            eFrameMinus1 | eFrameMinus2 | eFrameMinus3 => eNa_strand_minus,
            _ => eNa_strand_unknown,
        }
    }

    pub fn get_frame(&self) -> i32 {
        self.m_frame
    }

    pub fn set_frame(&mut self, frame: i32) -> Result<(), CException> {
        if !(-3..=3).contains(&frame) {
            let msg = format!("CSeqLocInfo::SetFrame: input {frame} out of range");
            return Err(CException::new(file!(), line!(), "out_of_range", 0, msg.into_bytes()));
        }
        self.m_frame = frame;
        Ok(())
    }

    /// `operator TSeqRange`: the interval is used as half-open.
    pub fn to_range(&self) -> TSeqRange {
        TSeqRange::new(self.m_interval.from, self.m_interval.to.wrapping_sub(1))
    }

    /// `operator pair<TSeqPos, TSeqPos>`
    pub fn to_pair(&self) -> (TSeqPos, TSeqPos) {
        (self.m_interval.from, self.m_interval.to)
    }
}

impl PartialEq for CSeqLocInfo {
    fn eq(&self, rhs: &CSeqLocInfo) -> bool {
        self.get_frame() == rhs.get_frame() && self.get_seq_id().r#match(rhs.get_seq_id()) && self.to_range() == rhs.to_range()
    }
}

/// Collection of masked regions for a single query sequence
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TMaskedQueryRegions(pub Vec<CSeqLocInfo>);

/// Collection of masked regions for all query sequences in a search
pub type TSeqLocInfoVector = Vec<TMaskedQueryRegions>;
pub type TMaskedSubjRegions = TMaskedQueryRegions;

impl Deref for TMaskedQueryRegions {
    type Target = Vec<CSeqLocInfo>;
    fn deref(&self) -> &Vec<CSeqLocInfo> {
        &self.0
    }
}

impl DerefMut for TMaskedQueryRegions {
    fn deref_mut(&mut self) -> &mut Vec<CSeqLocInfo> {
        &mut self.0
    }
}

impl TMaskedQueryRegions {
    /// The parts of the regions inside of `location`.
    pub fn restrict_to_seq_int(&self, location: &CSeq_interval) -> TMaskedQueryRegions {
        let mut retval = TMaskedQueryRegions::default();
        let mut loc = TSeqRange::new(location.from, 0);
        loc.set_to_open(location.to);
        for maskinfo in &self.0 {
            let intv = maskinfo.get_interval();
            let mask = TSeqRange::new(intv.from, intv.to);
            let range = loc.intersection_with(&mask);
            if range.not_empty() {
                let k_strand = intv.strand.unwrap_or(eNa_strand_unknown);
                let si = CSeq_interval::new(&intv.id, range.get_from(), range.get_to_open(), k_strand);
                retval.push(CSeqLocInfo { m_interval: si, m_frame: maskinfo.get_frame() });
            }
        }
        retval
    }

    /// `None` if there are no regions.
    pub fn convert_to_cpacked_seqint(&self) -> Option<CPacked_seqint> {
        let mut retval = CPacked_seqint::default();
        for mask in &self.0 {
            let i = mask.get_interval();
            retval.add_interval(mask.get_seq_id(), i.from, i.to, mask.get_strand());
        }
        if retval.0.is_empty() { None } else { Some(retval) }
    }

    pub fn has_negative_strand_masks(&self) -> bool {
        self.0.iter().any(|mask| mask.get_strand() == eNa_strand_minus)
    }
}
