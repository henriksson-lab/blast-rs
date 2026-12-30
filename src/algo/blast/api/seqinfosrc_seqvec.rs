//! algo/blast/api/seqinfosrc_seqvec: information about subjects given as a vector of Seq-locs.
use super::blast_exception::CBlastException;
use super::blast_seqinfosrc::IBlastSeqInfoSrc;
use super::sseqloc::TSeqLocVector;
use ncbi_toolkit::NCBI_THROW;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::util::seq_loc_util as sequence;
use ncbi_toolkit::util::range::TSeqRange;
use std::sync::Arc;

/// Implementation of the IBlastSeqInfoSrc interface to encapsulate retrieval of sequence identifiers and lengths from a vector of Seq-locs.
pub struct CSeqVecSeqInfoSrc {
    /// Vector of subject sequence locations to get information from
    m_SeqVec: Arc<TSeqLocVector>,
}

impl CSeqVecSeqInfoSrc {
    pub fn new(seqv: Arc<TSeqLocVector>) -> Result<Self, CException> {
        if seqv.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Empty sequence vector for id and length retrieval");
        }
        Ok(CSeqVecSeqInfoSrc { m_SeqVec: seqv })
    }
}

/// If the interval overlaps one of the target ranges, it is added to the masks.
fn s_seq_interval_to_seq_loc_info(interval: &CSeq_interval, target_ranges: &[TSeqRange], frame: i32, retval: &mut TMaskedSubjRegions) -> Result<(), CException> {
    let loc = TSeqRange::new(interval.from, interval.to);
    if target_ranges.iter().any(|t| *t != TSeqRange::get_empty() && loc.intersecting_with(t)) {
        retval.push(CSeqLocInfo::new(interval.clone(), frame)?);
    }
    Ok(())
}

impl IBlastSeqInfoSrc for CSeqVecSeqInfoSrc {
    fn get_id(&self, index: u32) -> Result<Vec<CSeq_id>, CException> {
        let Some(s) = self.m_SeqVec.get(index as usize) else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Index out of range for id retrieval");
        };
        Ok(vec![sequence::get_id(&s.seqloc, Some(&s.scope))?.clone()])
    }

    fn get_seq_loc(&self, index: u32) -> Result<Arc<CSeq_loc>, CException> {
        let Some(s) = self.m_SeqVec.get(index as usize) else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Index out of range for Seq-loc retrieval");
        };
        Ok(s.seqloc.clone())
    }

    fn get_length(&self, index: u32) -> Result<u32, CException> {
        let Some(s) = self.m_SeqVec.get(index as usize) else {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Index out of range for length retrieval");
        };
        sequence::get_length(&s.seqloc, Some(&s.scope))
    }

    fn size(&self) -> Result<usize, CException> {
        Ok(self.m_SeqVec.len())
    }

    fn has_gi_list(&self) -> bool {
        false
    }

    fn get_masks(&self, index: u32, target_range: &TSeqRange, retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        if *target_range == TSeqRange::get_empty() {
            return Ok(false);
        }
        self.get_masks_ranges(index, std::slice::from_ref(target_range), retval)
    }

    fn get_masks_ranges(&self, index: u32, target_ranges: &[TSeqRange], retval: &mut TMaskedSubjRegions) -> Result<bool, CException> {
        let Some(mask) = self.m_SeqVec[index as usize].mask() else {
            return Ok(false);
        };
        if target_ranges.is_empty() {
            return Ok(false);
        }

        match &*mask {
            CSeq_loc::e_Int(ival) => s_seq_interval_to_seq_loc_info(ival, target_ranges, eFrameNotSet, retval)?,
            CSeq_loc::e_Packed_int(ivals) => {
                for itr in &ivals.0 {
                    s_seq_interval_to_seq_loc_info(itr, target_ranges, eFrameNotSet, retval)?;
                }
            }
            _ => NCBI_THROW!(CBlastException, eInvalidArgument, "Type of mask not supported"),
        }

        Ok(!retval.is_empty())
    }

    fn can_return_partial_sequence(&self) -> bool {
        true
    }
}
