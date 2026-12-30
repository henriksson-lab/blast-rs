//! objects/seqloc/Seq_loc_mix
//!
//! Left out, as BLAST never calls them: the methods for truncated ends.
use super::seq_id::e_YES;
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::TSeqPos;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ENullSegType {
    eNullSegAllow,
    eNullSegSkip,
}
pub use ENullSegType::*;

impl CSeq_loc_mix {
    pub fn get_first_loc(&self, null_seg: ENullSegType) -> Option<&CSeq_loc> {
        self.0.iter().find(|ret| null_seg == eNullSegAllow || !matches!(ret, CSeq_loc::e_Null(_)))
    }

    pub fn get_last_loc(&self, null_seg: ENullSegType) -> Option<&CSeq_loc> {
        self.0.iter().rev().find(|ret| null_seg == eNullSegAllow || !matches!(ret, CSeq_loc::e_Null(_)))
    }

    pub fn is_reverse_strand(&self) -> Result<bool, CException> {
        Ok(is_reverse(self.get_strand()?))
    }

    pub fn get_start_loc(&self, ext: ESeqLocExtremes, null_seg: ENullSegType) -> Result<Option<&CSeq_loc>, CException> {
        Ok(if ext == eExtreme_Positional && self.is_reverse_strand()? { self.get_last_loc(null_seg) } else { self.get_first_loc(null_seg) })
    }

    pub fn get_stop_loc(&self, ext: ESeqLocExtremes, null_seg: ENullSegType) -> Result<Option<&CSeq_loc>, CException> {
        Ok(if ext == eExtreme_Positional && self.is_reverse_strand()? { self.get_first_loc(null_seg) } else { self.get_last_loc(null_seg) })
    }

    pub fn is_partial_start(&self, ext: ESeqLocExtremes) -> Result<bool, CException> {
        if self.0.is_empty() { Ok(false) } else { deref(self.get_start_loc(ext, eNullSegSkip)?)?.is_partial_start(ext) }
    }

    pub fn is_partial_stop(&self, ext: ESeqLocExtremes) -> Result<bool, CException> {
        if self.0.is_empty() { Ok(false) } else { deref(self.get_stop_loc(ext, eNullSegSkip)?)?.is_partial_stop(ext) }
    }

    /// The index of `GetStartLoc`, or `GetStopLoc`
    fn x_find_loc(&self, start: bool, ext: ESeqLocExtremes) -> Result<Option<usize>, CException> {
        let first = start != (ext == eExtreme_Positional && self.is_reverse_strand()?);
        let not_null = |ret: &CSeq_loc| !matches!(ret, CSeq_loc::e_Null(_));
        Ok(if first { self.0.iter().position(not_null) } else { self.0.iter().rposition(not_null) })
    }

    pub fn set_partial_start(&mut self, val: bool, ext: ESeqLocExtremes) -> Result<(), CException> {
        if self.is_partial_start(ext)? == val || self.0.is_empty() {
            return Ok(());
        }
        let i = deref(self.x_find_loc(true, ext)?)?;
        self.0[i].set_partial_start(val, ext)
    }

    pub fn set_partial_stop(&mut self, val: bool, ext: ESeqLocExtremes) -> Result<(), CException> {
        if self.is_partial_stop(ext)? == val || self.0.is_empty() {
            return Ok(());
        }
        let i = deref(self.x_find_loc(false, ext)?)?;
        self.0[i].set_partial_stop(val, ext)
    }

    pub fn is_set_strand(&self, flag: EIsSetStrand) -> Result<bool, CException> {
        for it in &self.0 {
            let strand = it.get_strand()? != eNa_strand_unknown;
            match flag {
                eIsSetStrand_Any if strand => return Ok(true),
                eIsSetStrand_All if !strand => return Ok(false),
                _ => {}
            }
        }
        Ok(flag != eIsSetStrand_Any)
    }

    pub fn get_strand(&self) -> Result<ENa_strand, CException> {
        let mut strand = eNa_strand_unknown;
        let mut strand_set = false;
        let mut id: Option<&CSeq_id> = None;
        for it in &self.0 {
            if matches!(it, CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_)) {
                continue;
            }
            // check Seq-id
            let Some(iid) = it.get_id() else {
                return Ok(eNa_strand_other);
            };
            match id {
                None => id = Some(iid),
                Some(id) => {
                    if id.compare(iid) != e_YES {
                        return Ok(eNa_strand_other);
                    }
                }
            }
            let istrand = it.get_strand()?;
            if strand == eNa_strand_unknown && istrand == eNa_strand_plus {
                strand = istrand;
                strand_set = true;
            } else if strand == eNa_strand_plus && istrand == eNa_strand_unknown {
                // do nothing
            } else if !strand_set {
                strand = istrand;
                strand_set = true;
            } else if istrand != strand {
                return Ok(eNa_strand_other);
            }
        }
        Ok(strand)
    }

    pub fn get_start(&self, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
        if self.0.is_empty() { Ok(kInvalidSeqPos) } else { deref(self.get_start_loc(ext, eNullSegSkip)?)?.get_start(ext) }
    }

    pub fn get_stop(&self, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
        if self.0.is_empty() { Ok(kInvalidSeqPos) } else { deref(self.get_stop_loc(ext, eNullSegSkip)?)?.get_stop(ext) }
    }

    /// Adds the location, or its parts if it is a mix too.
    pub fn add_seq_loc(&mut self, other: &CSeq_loc) {
        match other {
            CSeq_loc::e_Mix(mix) => mix.0.iter().for_each(|li| self.add_seq_loc(li)),
            _ => self.0.push(other.clone()),
        }
    }

    pub fn add_interval(&mut self, id: &CSeq_id, from: TSeqPos, to: TSeqPos, strand: ENa_strand) {
        self.0.push(if from == to { CSeq_loc::from_point(id, from, strand) } else { CSeq_loc::from_interval(id, from, to, strand) });
    }
}
