//! app/blastdb/masked_range_set: masked ranges of sequences, by algorithm and Seq-id.
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_loc::*;
use crate::objects::*;
use crate::objtools::blast::seqdb_writer::build_db::IMaskDataSource;
use crate::objtools::blast::seqdb_writer::writedb::CMaskedRangesVector;
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::rc::Rc;
use std::sync::Arc;

/// Map from sequence identifier to masked ranges
type TAlgoMap = BTreeMap<CSeq_id_Handle, Option<Arc<CSeq_loc>>>;

#[derive(Default)]
pub struct CMaskedRangeSet {
    /// The algorithms that have ranges, in the order of their first ones, and the result of `get_ranges`
    m_Ranges: CMaskedRangesVector,
    /// The ranges for each algorithm
    m_Values: Vec<TAlgoMap>,
}

impl CMaskedRangeSet {
    pub fn insert(&mut self, algo_id: i32, id: &CSeq_id, v: &Arc<CSeq_loc>) -> Result<(), CException> {
        let L1 = self.x_set(algo_id, CSeq_id_Handle::get_handle(id));
        Self::x_combine_locs(L1, v)
    }

    fn x_find_and_combine(&self, L1: &mut Option<Arc<CSeq_loc>>, algo_id: i32, idh: &CSeq_id_Handle) -> Result<(), CException> {
        if self.m_Values.len() as i32 > algo_id {
            let m = &self.m_Values[algo_id as usize];

            if let Some(Some(iter)) = m.get(idh) {
                Self::x_combine_locs(L1, iter)?;
            }
        }
        Ok(())
    }

    fn x_combine_locs(L1: &mut Option<Arc<CSeq_loc>>, L2: &Arc<CSeq_loc>) -> Result<(), CException> {
        *L1 = Some(match L1 {
            None => L2.clone(),
            Some(L1) => Arc::new(L1.add_flags(L2, fMerge_All | fSort)?),
        });
        Ok(())
    }

    /// Resizes `m_Values` if necessary, and gives the place of this id in it.
    fn x_set(&mut self, algo_id: i32, idh: CSeq_id_Handle) -> &mut Option<Arc<CSeq_loc>> {
        if self.m_Values.len() as i32 <= algo_id {
            self.m_Values.resize_with(algo_id as usize + 1, TAlgoMap::new);
        }

        if self.m_Values[algo_id as usize].is_empty() {
            self.m_Ranges.0.push(SBlastDbMaskData { algorithm_id: algo_id, offsets: Vec::new() });
        }

        self.m_Values[algo_id as usize].entry(idh).or_default()
    }

    /// Get the ranges of a sequence with these ids, for all algorithms.
    pub fn get_ranges(&mut self, idlist: &[CSeq_id]) -> Result<CMaskedRangesVector, CException> {
        for i in 0..self.m_Ranges.0.len() {
            let algo_id = self.m_Ranges.0[i].algorithm_id;
            let mut oid_ranges = None;

            for id in idlist {
                let idh = CSeq_id_Handle::get_handle(id);
                self.x_find_and_combine(&mut oid_ranges, algo_id, &idh)?;
            }

            let offsets = &mut self.m_Ranges.0[i].offsets;
            offsets.clear();
            let Some(oid_ranges) = oid_ranges else {
                continue;
            };

            for ranges in CSeq_loc_CI::new(&oid_ranges, eEmpty_Skip, eOrder_Biological)?.m_Ranges {
                let rng = ranges.m_Range;
                offsets.push((rng.get_from(), rng.get_to_open()));
            }
        }
        Ok(self.m_Ranges.clone())
    }
}

/// The program adds ranges to an object that the database has already.
impl IMaskDataSource for Rc<RefCell<CMaskedRangeSet>> {
    fn get_ranges(&mut self, id: &[CSeq_id]) -> Result<CMaskedRangesVector, CException> {
        self.borrow_mut().get_ranges(id)
    }
}
