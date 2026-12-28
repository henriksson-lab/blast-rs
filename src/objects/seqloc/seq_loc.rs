//! objects/seqloc/Seq_loc: a location on one or more sequences.
//!
//! The ids and the total range are not cached. Left out, as nothing calls them so far: partial and
//! truncated ends, comparison, labels, set operations and the iterators.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;
use crate::util::range::TSeqRange;
use crate::{NCBI_THROW, STR};

pub struct CSeqLocException;
impl CSeqLocException {
    /// Seq-loc is not set
    pub const eNotSet: i32 = 0;
    /// Seq-loc on multiple ids when one id is required
    pub const eMultipleId: i32 = 1;
    /// Seq-loc has data that is not supported yet
    pub const eUnsupported: i32 = 2;
    /// Seq-loc is incorrectly formed
    pub const eBadLocation: i32 = 3;
    /// Seq-loc iterator is in bad state
    pub const eBadIterator: i32 = 4;
    /// Seq-loc type is incompatible with operation
    pub const eIncomatible: i32 = 5;
    /// parameter is out of valid range
    pub const eOutOfRange: i32 = 6;
    pub const eOtherError: i32 = 7;
}

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

impl CSeq_loc {
    /// `CSeq_loc(id, point, strand)`
    pub fn from_point(id: &CSeq_id, point: TSeqPos, strand: ENa_strand) -> Self {
        CSeq_loc::e_Pnt(CSeq_point::new(id, point, strand))
    }

    /// `CSeq_loc(id, from, to, strand)`
    pub fn from_interval(id: &CSeq_id, from: TSeqPos, to: TSeqPos, strand: ENa_strand) -> Self {
        CSeq_loc::e_Int(CSeq_interval::new(id, from, to, strand))
    }

    /// Get total range. It's `whole` or `empty` for these kinds of location, an error for several ids.
    pub fn get_total_range(&self) -> Result<TSeqRange, CException> {
        self.x_calculate_total_range_check_id(&mut None)
    }

    fn x_update_id<'a>(total_id: &mut Option<&'a CSeq_id>, id: Option<&'a CSeq_id>, may_throw: bool) -> Result<bool, CException> {
        let Some(total) = *total_id else {
            *total_id = id;
            return Ok(true);
        };
        if id.is_some_and(|id| !std::ptr::eq(total, id) && total != id) {
            if may_throw {
                NCBI_THROW!(CSeqLocException, eMultipleId, "CSeq_loc::GetTotalRange() is not defined for seq-loc with several different seq-ids");
            }
            return Ok(false);
        }
        Ok(true)
    }

    fn x_calculate_total_range_check_id<'a>(&'a self, id: &mut Option<&'a CSeq_id>) -> Result<TSeqRange, CException> {
        let mut total_range = TSeqRange::get_empty();
        match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) => {}
            CSeq_loc::e_Empty(loc) => {
                Self::x_update_id(id, Some(loc), true)?;
            }
            CSeq_loc::e_Whole(loc) => {
                Self::x_update_id(id, Some(loc), true)?;
                total_range = TSeqRange::get_whole();
            }
            CSeq_loc::e_Int(loc) => {
                Self::x_update_id(id, Some(&loc.id), true)?;
                total_range.set(loc.from, loc.to);
            }
            CSeq_loc::e_Pnt(pnt) => {
                Self::x_update_id(id, Some(&pnt.id), true)?;
                total_range.set(pnt.point, pnt.point);
            }
            CSeq_loc::e_Packed_int(ints) => {
                for loc in &ints.0 {
                    Self::x_update_id(id, Some(&loc.id), true)?;
                    total_range.combine_with(&TSeqRange::new(loc.from, loc.to));
                }
            }
            CSeq_loc::e_Packed_pnt(pnts) => {
                Self::x_update_id(id, Some(&pnts.id), true)?;
                for &pos in &pnts.points {
                    total_range.combine_with(&TSeqRange::new(pos, pos));
                }
            }
            CSeq_loc::e_Mix(CSeq_loc_mix(locs)) | CSeq_loc::e_Equiv(CSeq_loc_equiv(locs)) => {
                for li in locs {
                    total_range.combine_with(&li.x_calculate_total_range_check_id(id)?);
                }
            }
            CSeq_loc::e_Bond(bond) => {
                Self::x_update_id(id, Some(&bond.a.id), true)?;
                total_range = TSeqRange::new(bond.a.point, bond.a.point);
                if let Some(b) = &bond.b {
                    Self::x_update_id(id, Some(&b.id), true)?;
                    total_range.combine_with(&TSeqRange::new(b.point, b.point));
                }
            }
            CSeq_loc::e_Feat(_) => return self.x_unsupported("CSeq_loc::CalculateTotalRange(): unsupported location type: "),
        }
        Ok(total_range)
    }

    fn x_unsupported<T>(&self, msg: &str) -> Result<T, CException> {
        NCBI_THROW!(CSeqLocException, eUnsupported, STR!(msg, self.which().selection_name()))
    }

    /// Check if strand is set for any/all part(s) of the seq-loc depending on the flag.
    pub fn is_set_strand(&self, flag: EIsSetStrand) -> Result<bool, CException> {
        Ok(match self {
            CSeq_loc::e_Int(x) => x.strand.is_some(),
            CSeq_loc::e_Pnt(x) => x.strand.is_some(),
            CSeq_loc::e_Packed_int(x) => x.is_set_strand(flag),
            CSeq_loc::e_Packed_pnt(x) => x.strand.is_some(),
            CSeq_loc::e_Mix(x) => x.is_set_strand(flag)?,
            CSeq_loc::e_Bond(x) => x.is_set_strand(flag),
            _ => false,
        })
    }

    /// Get the location's strand: `eNa_strand_unknown` if no strand has been set, `eNa_strand_other`
    /// if more than one is set or there are several ids.
    pub fn get_strand(&self) -> Result<ENa_strand, CException> {
        Ok(match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => eNa_strand_unknown,
            CSeq_loc::e_Whole(_) => eNa_strand_both,
            CSeq_loc::e_Int(x) => x.strand.unwrap_or(eNa_strand_unknown),
            CSeq_loc::e_Pnt(x) => x.strand.unwrap_or(eNa_strand_unknown),
            CSeq_loc::e_Packed_int(x) => x.get_strand(),
            CSeq_loc::e_Packed_pnt(x) => x.strand.unwrap_or(eNa_strand_unknown),
            CSeq_loc::e_Mix(x) => x.get_strand()?,
            CSeq_loc::e_Bond(x) => x.get_strand(),
            CSeq_loc::e_Equiv(_) | CSeq_loc::e_Feat(_) => return self.x_unsupported("CSeq_loc::GetStrand(): unsupported location type"),
        })
    }

    /// Return start position of the location.
    pub fn get_start(&self, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
        Ok(match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => kInvalidSeqPos,
            CSeq_loc::e_Whole(_) => TSeqRange::get_whole().get_from(),
            CSeq_loc::e_Int(x) => x.get_start(ext),
            CSeq_loc::e_Pnt(x) => x.point,
            CSeq_loc::e_Packed_int(x) => x.get_start(ext),
            CSeq_loc::e_Packed_pnt(x) => x.get_start(ext),
            CSeq_loc::e_Mix(x) => x.get_start(ext)?,
            CSeq_loc::e_Bond(x) => x.get_start(ext),
            CSeq_loc::e_Equiv(_) | CSeq_loc::e_Feat(_) => return self.x_unsupported("CSeq_loc::GetStart(): unsupported location type: "),
        })
    }

    /// Return stop position of the location.
    pub fn get_stop(&self, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
        Ok(match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => kInvalidSeqPos,
            CSeq_loc::e_Whole(_) => TSeqRange::get_whole().get_to(),
            CSeq_loc::e_Int(x) => x.get_stop(ext),
            CSeq_loc::e_Pnt(x) => x.point,
            CSeq_loc::e_Packed_int(x) => x.get_stop(ext),
            CSeq_loc::e_Packed_pnt(x) => x.get_stop(ext),
            CSeq_loc::e_Mix(x) => x.get_stop(ext)?,
            CSeq_loc::e_Bond(x) => x.get_stop(ext),
            CSeq_loc::e_Equiv(_) | CSeq_loc::e_Feat(_) => return self.x_unsupported("CSeq_loc::GetStop(): unsupported location type: "),
        })
    }

    /// check that the 'id' field in all parts of the location is the same as the specified id.
    /// If `id` is `None`, it is set to the one of the location.
    pub fn check_id<'a>(&'a self, id: &mut Option<&'a CSeq_id>, may_throw: bool) -> Result<bool, CException> {
        let mut my_id = None;
        if !self.x_check_id(&mut my_id, may_throw)? {
            return Ok(false);
        }
        Self::x_update_id(id, my_id, may_throw)
    }

    fn x_check_id<'a>(&'a self, id: &mut Option<&'a CSeq_id>, may_throw: bool) -> Result<bool, CException> {
        match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) => Ok(true),
            CSeq_loc::e_Empty(x) | CSeq_loc::e_Whole(x) => Self::x_update_id(id, Some(x), may_throw),
            CSeq_loc::e_Int(x) => Self::x_update_id(id, Some(&x.id), may_throw),
            CSeq_loc::e_Pnt(x) => Self::x_update_id(id, Some(&x.id), may_throw),
            CSeq_loc::e_Packed_int(ints) => {
                for loc in &ints.0 {
                    if !Self::x_update_id(id, Some(&loc.id), may_throw)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
            CSeq_loc::e_Packed_pnt(x) => Self::x_update_id(id, Some(&x.id), may_throw),
            CSeq_loc::e_Mix(CSeq_loc_mix(locs)) | CSeq_loc::e_Equiv(CSeq_loc_equiv(locs)) => {
                for li in locs {
                    if !li.check_id(id, may_throw)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
            CSeq_loc::e_Bond(bond) => {
                if !Self::x_update_id(id, Some(&bond.a.id), may_throw)? {
                    return Ok(false);
                }
                match &bond.b {
                    Some(b) => Self::x_update_id(id, Some(&b.id), may_throw),
                    None => Ok(true),
                }
            }
            CSeq_loc::e_Feat(_) => {
                if may_throw {
                    return self.x_unsupported("CSeq_loc::CheckId(): unsupported location type: ");
                }
                Ok(false)
            }
        }
    }

    /// Get the id of the location, `None` if there are several or none.
    pub fn get_id(&self) -> Option<&CSeq_id> {
        let mut sip = None;
        if self.check_id(&mut sip, false).unwrap_or(false) { sip } else { None }
    }

    pub fn is_reverse_strand(&self) -> Result<bool, CException> {
        Ok(is_reverse(self.get_strand()?))
    }

    /// Set the strand for all of the location's ranges.
    pub fn set_strand(&mut self, strand: ENa_strand) {
        match self {
            CSeq_loc::e_Int(x) => x.strand = Some(strand),
            CSeq_loc::e_Pnt(x) => x.strand = Some(strand),
            CSeq_loc::e_Packed_int(x) => x.set_strand(strand),
            CSeq_loc::e_Packed_pnt(x) => x.strand = Some(strand),
            CSeq_loc::e_Mix(x) => x.0.iter_mut().for_each(|i| i.set_strand(strand)),
            _ => {}
        }
    }

    /// Reset the strand on this location.
    pub fn reset_strand(&mut self) {
        match self {
            CSeq_loc::e_Int(x) => x.strand = None,
            CSeq_loc::e_Pnt(x) => x.strand = None,
            CSeq_loc::e_Packed_int(x) => x.reset_strand(),
            CSeq_loc::e_Packed_pnt(x) => x.strand = None,
            CSeq_loc::e_Mix(x) => x.0.iter_mut().for_each(|i| i.reset_strand()),
            _ => {}
        }
    }

    /// Flip the strand (e.g. plus to minus)
    pub fn flip_strand(&mut self) {
        match self {
            CSeq_loc::e_Int(x) => x.flip_strand(),
            CSeq_loc::e_Pnt(x) => x.flip_strand(),
            CSeq_loc::e_Packed_int(x) => x.flip_strand(),
            CSeq_loc::e_Packed_pnt(x) => x.flip_strand(),
            CSeq_loc::e_Mix(x) => x.0.iter_mut().for_each(|i| i.flip_strand()),
            _ => {}
        }
    }
}
