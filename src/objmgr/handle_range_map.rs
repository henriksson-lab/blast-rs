//! objmgr/handle_range_map: ranges of a location by sequence.
use super::handle_range::CHandleRange;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::*;
use crate::objmgr::bioseq_info::CBioseq_Info;
use crate::objmgr::seq_map::CSeqMap;
use crate::objmgr::seq_map_ci::{CSeqMap_CI, SSeqMapSelector};
use crate::util::range::TSeqRange;
use std::collections::BTreeMap;
use std::sync::Arc;

type TRange = TSeqRange;

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ETransSplicing {
    eNoTransSplicing,
    eTransSplicing,
    eCircularRNA,
}
pub use ETransSplicing::*;

struct SAddState {
    m_PrevId: Option<CSeq_id_Handle>,
    m_PrevStrand: ENa_strand,
    m_TransSplicing: ETransSplicing,
}

impl SAddState {
    fn new(trans_splicing: ETransSplicing) -> Self {
        SAddState { m_PrevId: None, m_PrevStrand: eNa_strand_unknown, m_TransSplicing: trans_splicing }
    }
}

#[derive(Clone, Default)]
pub struct CHandleRangeMap {
    m_LocMap: BTreeMap<CSeq_id_Handle, CHandleRange>,
    m_MasterSeq: Option<Arc<CMasterSeqSegments>>,
}

impl CHandleRangeMap {
    pub fn set_master_seq(&mut self, master_seq: Option<Arc<CMasterSeqSegments>>) {
        self.m_MasterSeq = master_seq;
    }

    pub fn clear(&mut self) {
        self.m_LocMap.clear();
    }

    pub fn empty(&self) -> bool {
        self.m_LocMap.is_empty()
    }

    pub fn get_map(&self) -> &BTreeMap<CSeq_id_Handle, CHandleRange> {
        &self.m_LocMap
    }

    pub fn iter(&self) -> std::collections::btree_map::Iter<'_, CSeq_id_Handle, CHandleRange> {
        self.m_LocMap.iter()
    }

    /// Add all ranges for each seq-id from a seq-loc
    pub fn add_location(&mut self, loc: &CSeq_loc, trans_splicing: ETransSplicing) {
        self.x_add_location(loc, &mut SAddState::new(trans_splicing));
    }

    fn x_add_location(&mut self, loc: &CSeq_loc, state: &mut SAddState) {
        let mut add = |id: &CSeq_id, from, to, strand: Option<ENa_strand>, state: &mut SAddState| {
            self.x_add_range(&CSeq_id_Handle::get_handle(id), TRange::new(from, to), strand.unwrap_or(eNa_strand_unknown), state);
        };
        match loc {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) => {}
            CSeq_loc::e_Empty(id) => self.x_add_range(&CSeq_id_Handle::get_handle(id), TRange::get_empty(), eNa_strand_unknown, state),
            CSeq_loc::e_Whole(id) => self.x_add_range(&CSeq_id_Handle::get_handle(id), TRange::get_whole(), eNa_strand_unknown, state),
            CSeq_loc::e_Int(i) => add(&i.id, i.from, i.to, i.strand, state),
            CSeq_loc::e_Pnt(p) => add(&p.id, p.point, p.point, p.strand, state),
            // extract each range
            CSeq_loc::e_Packed_int(pi) => pi.0.iter().for_each(|i| add(&i.id, i.from, i.to, i.strand, state)),
            // extract each point
            CSeq_loc::e_Packed_pnt(pp) => pp.points.iter().for_each(|&pi| add(&pp.id, pi, pi, pp.strand, state)),
            // extract sub-locations
            CSeq_loc::e_Mix(mix) => mix.0.iter().for_each(|li| self.x_add_location(li, state)),
            CSeq_loc::e_Equiv(equiv) => {
                // allow intron only before the first sub-location
                for (i, li) in equiv.0.iter().enumerate() {
                    if i > 0 {
                        // there's no intron between equiv sub-locations
                        state.m_PrevId = None;
                    }
                    self.x_add_location(li, state);
                }
            }
            CSeq_loc::e_Bond(bond) => {
                add(&bond.a.id, bond.a.point, bond.a.point, bond.a.strand, state);
                if let Some(pb) = &bond.b {
                    add(&pb.id, pb.point, pb.point, pb.strand, state);
                }
            }
            //### Not implemented (do we need it?)
            CSeq_loc::e_Feat(_) => {}
        }
    }

    /// Add range substituting with handle "h"
    pub fn add_range(&mut self, h: &CSeq_id_Handle, range: TRange, strand: ENa_strand) {
        self.x_add_range(h, range, strand, &mut SAddState::new(eNoTransSplicing));
    }

    fn x_add_range(&mut self, h: &CSeq_id_Handle, range: TRange, strand: ENa_strand, state: &mut SAddState) {
        self.m_LocMap.entry(h.clone()).or_default();
        if state.m_TransSplicing == eNoTransSplicing
            && !matches!(h.get_seq_id(), CSeq_id::e_not_set)
            && let Some(prev_id) = state.m_PrevId.as_ref().filter(|prev| *prev != h)
        {
            self.m_LocMap.entry(prev_id.clone()).or_default().m_MoreAfter = true;
            self.m_LocMap.entry(h.clone()).or_default().m_MoreBefore = true;
            if let Some(master_seq) = self.m_MasterSeq.clone()
                && let (Some(pos1), Some(pos2)) = (master_seq.find_seg(prev_id), master_seq.find_seg(h))
                && pos2.abs_diff(pos1) > 1
            {
                let minus1 = master_seq.get_minus_strand(pos1);
                let minus2 = master_seq.get_minus_strand(pos2);
                let backw = pos2 < pos1;
                let backw1 = is_reverse(state.m_PrevStrand) != minus1;
                let backw2 = is_reverse(strand) != minus2;
                if backw1 == backw && backw2 == backw {
                    let strand2 = if backw { reverse(strand) } else { strand };
                    // from pos1 to pos2, without both; the order makes no difference unless an id is there twice
                    let mut between: Vec<usize> = (pos1.min(pos2) + 1..pos1.max(pos2)).collect();
                    if backw {
                        between.reverse();
                    }
                    for pos in between {
                        self.m_LocMap.entry(master_seq.get_handle(pos).clone()).or_default().add_range_ex(TRange::get_empty(), strand2, true, true, false);
                    }
                }
            }
        }
        self.m_LocMap.entry(h.clone()).or_default().add_range_ex(range, strand, false, false, state.m_TransSplicing == eCircularRNA);
        state.m_PrevId = (!matches!(h.get_seq_id(), CSeq_id::e_not_set)).then(|| h.clone());
        state.m_PrevStrand = strand;
    }

    /// Add ranges from "range" substituting with handle "h"
    pub fn add_ranges(&mut self, h: &CSeq_id_Handle, hr: &CHandleRange) {
        self.m_LocMap.entry(h.clone()).or_default().add_ranges(hr);
    }

    /// Get the ranges of handle "h" to add to them
    pub fn set_ranges(&mut self, h: &CSeq_id_Handle) -> &mut CHandleRange {
        self.m_LocMap.entry(h.clone()).or_default()
    }
}

/// Segments of the master sequence of a segmented set
#[derive(Default)]
pub struct CMasterSeqSegments {
    m_SegSet: Vec<(CSeq_id_Handle, bool)>,
    m_Id2Seg: BTreeMap<CSeq_id_Handle, usize>,
}

impl CMasterSeqSegments {
    pub fn new(master: &CBioseq_Info) -> Result<Self, CException> {
        let mut ret = CMasterSeqSegments::default();
        ret.x_add_segments(&master.get_seq_map()?)?;
        for idx in 0..ret.m_SegSet.len() {
            let h = ret.m_SegSet[idx].0.clone();
            if let Some(seg) = master.find_matching_bioseq(h.get_seq_id())? {
                for id in &seg.id {
                    ret.m_Id2Seg.insert(CSeq_id_Handle::get_handle(id), idx);
                }
            }
        }
        Ok(ret)
    }

    fn x_add_segments(&mut self, seq: &Arc<CSeqMap>) -> Result<(), CException> {
        let mut it = CSeqMap_CI::new(seq, None, &SSeqMapSelector::with_flags(CSeqMap::fFindRef, 0), 0)?;
        while it.is_valid() {
            let id = CSeq_id_Handle::get_handle(it.get_ref_seqid()?);
            self.m_Id2Seg.insert(id.clone(), self.m_SegSet.len());
            self.m_SegSet.push((id, it.get_ref_minus_strand()));
            it.next(true)?;
        }
        Ok(())
    }

    pub fn find_seg(&self, h: &CSeq_id_Handle) -> Option<usize> {
        self.m_Id2Seg.get(h).copied()
    }

    pub fn get_handle(&self, seg: usize) -> &CSeq_id_Handle {
        &self.m_SegSet[seg].0
    }

    pub fn get_minus_strand(&self, seg: usize) -> bool {
        self.m_SegSet[seg].1
    }
}
