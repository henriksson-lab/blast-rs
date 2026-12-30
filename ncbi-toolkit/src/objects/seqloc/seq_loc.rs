//! objects/seqloc/Seq_loc: a location on one or more sequences.
//!
//! The ids and the total range are not cached. Left out, as nothing calls them so far: truncated ends,
//! labels, subtraction and intersection, filters of `CompareSubLoc`. The iterator `CSeq_loc_CI` is a list of
//! ranges, without what is for editing, bonds and equivalent sets.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;
use crate::objects::general::{CInt_fuzz, CInt_fuzz_C_Range};
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::CObject_id;
use std::collections::BTreeMap;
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
        CSeq_loc::e_Pnt(CSeq_point::new(id, point, strand).into())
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

    /// check start or stop of location for e_Lim fuzz
    pub fn is_partial_start(&self, ext: ESeqLocExtremes) -> Result<bool, CException> {
        // `CSeq_point`, and `CPacked_seqpnt` in the same way
        let point = |strand: Option<ENa_strand>, fuzz: &Option<CInt_fuzz>| {
            let lim = if ext == eExtreme_Biological && strand.is_some_and(is_reverse) { CInt_fuzz::eLim_gt } else { CInt_fuzz::eLim_lt };
            matches!(fuzz, Some(CInt_fuzz::e_Lim(l)) if *l == lim)
        };
        Ok(match self {
            CSeq_loc::e_Null(_) => true,
            CSeq_loc::e_Int(x) => x.is_partial_start(ext),
            CSeq_loc::e_Packed_int(x) => x.is_partial_start(ext),
            CSeq_loc::e_Pnt(x) => point(x.strand, &x.fuzz),
            CSeq_loc::e_Packed_pnt(x) => point(x.strand, &x.fuzz),
            CSeq_loc::e_Mix(x) => x.is_partial_start(ext)?,
            _ => false,
        })
    }

    pub fn is_partial_stop(&self, ext: ESeqLocExtremes) -> Result<bool, CException> {
        let point = |strand: Option<ENa_strand>, fuzz: &Option<CInt_fuzz>| {
            let lim = if ext == eExtreme_Biological && strand.is_some_and(is_reverse) { CInt_fuzz::eLim_lt } else { CInt_fuzz::eLim_gt };
            matches!(fuzz, Some(CInt_fuzz::e_Lim(l)) if *l == lim)
        };
        Ok(match self {
            CSeq_loc::e_Null(_) => true,
            CSeq_loc::e_Int(x) => x.is_partial_stop(ext),
            CSeq_loc::e_Packed_int(x) => x.is_partial_stop(ext),
            CSeq_loc::e_Pnt(x) => point(x.strand, &x.fuzz),
            CSeq_loc::e_Packed_pnt(x) => point(x.strand, &x.fuzz),
            CSeq_loc::e_Mix(x) => x.is_partial_stop(ext)?,
            _ => false,
        })
    }

    /// set / remove e_Lim fuzz on left (5') or right (3') end
    pub fn set_partial_start(&mut self, val: bool, ext: ESeqLocExtremes) -> Result<(), CException> {
        if val == self.is_partial_start(ext)? {
            return Ok(());
        }
        let fuzz = |strand: Option<ENa_strand>| {
            let lim = if ext == eExtreme_Biological && strand.is_some_and(is_reverse) { CInt_fuzz::eLim_gt } else { CInt_fuzz::eLim_lt };
            val.then_some(CInt_fuzz::e_Lim(lim))
        };
        match self {
            CSeq_loc::e_Int(x) => x.set_partial_start(val, ext),
            CSeq_loc::e_Packed_int(x) => x.set_partial_start(val, ext),
            CSeq_loc::e_Pnt(x) => x.fuzz = fuzz(x.strand),
            CSeq_loc::e_Packed_pnt(x) => x.fuzz = fuzz(x.strand),
            CSeq_loc::e_Mix(x) => x.set_partial_start(val, ext)?,
            _ => {}
        }
        Ok(())
    }

    pub fn set_partial_stop(&mut self, val: bool, ext: ESeqLocExtremes) -> Result<(), CException> {
        if val == self.is_partial_stop(ext)? {
            return Ok(());
        }
        let fuzz = |strand: Option<ENa_strand>| {
            let lim = if ext == eExtreme_Biological && strand.is_some_and(is_reverse) { CInt_fuzz::eLim_lt } else { CInt_fuzz::eLim_gt };
            val.then_some(CInt_fuzz::e_Lim(lim))
        };
        match self {
            CSeq_loc::e_Int(x) => x.set_partial_stop(val, ext),
            CSeq_loc::e_Packed_int(x) => x.set_partial_stop(val, ext),
            CSeq_loc::e_Pnt(x) => x.fuzz = fuzz(x.strand),
            CSeq_loc::e_Packed_pnt(x) => x.fuzz = fuzz(x.strand),
            CSeq_loc::e_Mix(x) => x.set_partial_stop(val, ext)?,
            _ => {}
        }
        Ok(())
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

/// `CompareRanges`: compare two ranges (reversed on minus strand)
fn s_compare_ranges(x_rng: &TSeqRange, y_rng: &TSeqRange, minus_strand: bool) -> i32 {
    let less = |first: bool| if first { -1 } else { 1 };
    if minus_strand {
        // This is backwards for compatibliity with C
        // Minus strand features should come in revered order

        // largest right extreme last
        if x_rng.get_to_open() != y_rng.get_to_open() {
            return less(x_rng.get_to_open() < y_rng.get_to_open());
        }
        // longest last
        if x_rng.get_from() != y_rng.get_from() {
            return less(x_rng.get_from() > y_rng.get_from());
        }
    } else {
        // smallest left extreme first
        if x_rng.get_from() != y_rng.get_from() {
            return less(x_rng.get_from() < y_rng.get_from());
        }
        // longest first
        if x_rng.get_to_open() != y_rng.get_to_open() {
            return less(x_rng.get_to_open() > y_rng.get_to_open());
        }
    }
    0
}

/// Compare two containers with intervals (CSeq_loc or CSeq_interval), given as the total ranges of their elements
fn s_compare_intervals(container1: &[TSeqRange], container2: &[TSeqRange], minus_strand: bool) -> i32 {
    for (x, y) in container1.iter().zip(container2) {
        let diff = s_compare_ranges(x, y, minus_strand);
        if diff != 0 {
            return diff;
        }
    }
    // finally, shorter sequence first
    container1.len().cmp(&container2.len()) as i32
}

/// `CSeq_loc::TCompareFlags`
pub type TCompareFlags = u32;
/// Strand is ignored, only positions are compared
pub const fCompare_Default: TCompareFlags = 0;
/// Compare strand on otherwise same locations
pub const fCompare_Strand: TCompareFlags = 1;

impl CSeq_loc {
    fn x_compare_single_id(&self, loc: &CSeq_loc, id1: Option<&CSeq_id>, id2: Option<&CSeq_id>, flags: TCompareFlags) -> Result<i32, CException> {
        let (Some(id1), Some(id2)) = (id1, id2) else {
            NCBI_THROW!(CSeqLocException, eMultipleId, "CSeq_loc::Compare(): cannot compare locations with several different seq-ids");
        };
        let diff = id1.compare_ordered(id2);
        if diff != 0 {
            // ids are different - order by them
            return Ok(diff);
        }

        let from1 = self.get_start(eExtreme_Positional)?;
        let to1 = self.get_stop(eExtreme_Positional)?;
        let from2 = loc.get_start(eExtreme_Positional)?;
        let to2 = loc.get_stop(eExtreme_Positional)?;

        // (from > to) means circular location.
        // Any circular location is less than (before) non-circular one.
        // If both are circular, compare them regular way.
        let diff = (from2 > to2) as i32 - (from1 > to1) as i32;
        if diff != 0 {
            return Ok(diff);
        }
        // smallest left extreme first
        if from1 != from2 {
            return Ok(if from1 < from2 { -1 } else { 1 });
        }
        // longest feature first
        if to1 != to2 {
            return Ok(if to1 > to2 { -1 } else { 1 });
        }
        if flags & fCompare_Strand != 0 {
            match (self.is_set_strand(eIsSetStrand_Any)?, loc.is_set_strand(eIsSetStrand_Any)?) {
                (false, set2) => return Ok(if set2 { -1 } else { 0 }),
                (true, false) => return Ok(1),
                (true, true) => {}
            }
            let (s1, s2) = (self.get_strand()?, loc.get_strand()?);
            if s1 != s2 {
                return Ok(if s1 < s2 { -1 } else { 1 });
            }
        }
        Ok(0)
    }

    /// Compare locations by total range for each seq-id. Returns -1, 0 or 1, or the difference of the ids.
    pub fn compare(&self, loc_arg: &CSeq_loc, flags: TCompareFlags) -> Result<i32, CException> {
        // first try fast single-id comparison
        let id1 = self.get_id();
        let id2 = id1.and_then(|_| loc_arg.get_id());
        if id1.is_some() && id2.is_some() {
            return self.x_compare_single_id(loc_arg, id1, id2, flags);
        }
        // Slow comparison of ranges on each Seq-id separately.
        let iter1 = CSeq_loc_CI::new(self, eEmpty_Allow, eOrder_Biological)?;
        let iter2 = CSeq_loc_CI::new(loc_arg, eEmpty_Allow, eOrder_Biological)?;
        let (mut iter1, mut iter2) = (iter1.m_Ranges.as_slice(), iter2.m_Ranges.as_slice());

        // The next location on one id
        let next = |iter: &mut &[SSeq_loc_CI_RangeInfo]| -> Option<CSeq_loc> {
            // skip null locations (no Seq-id)
            while iter.first().is_some_and(|x| matches!(x.m_Id, CSeq_id::e_not_set)) {
                *iter = &iter[1..];
            }
            // if there is none, all the remaining segments were null -> end of location
            let first = iter.first()?;
            let id = first.m_Id;
            let mut loc = first.get_range_as_seq_loc();
            // skip all sub-locations with the same Seq-id
            *iter = &iter[1..];
            while let Some(x) = iter.first() {
                if x.m_Id != id {
                    if !matches!(x.m_Id, CSeq_id::e_not_set) {
                        // different non-null locations (has Seq-id)
                        break;
                    }
                    // skip null sub-location
                } else {
                    loc.change_to_mix();
                    if let CSeq_loc::e_Mix(mix) = &mut loc {
                        mix.add_seq_loc(&x.get_range_as_seq_loc());
                    }
                }
                *iter = &iter[1..];
            }
            Some(loc)
        };
        while !iter1.is_empty() && !iter2.is_empty() {
            match (next(&mut iter1), next(&mut iter2)) {
                // *this location is longer -> *this > loc
                (Some(_), None) => return Ok(1),
                // second location is longer -> *this < loc
                (None, Some(_)) => return Ok(-1),
                // both locations ended
                (None, None) => return Ok(0),
                (Some(loc1), Some(loc2)) => {
                    let diff = loc1.x_compare_single_id(&loc2, loc1.get_id(), loc2.get_id(), flags)?;
                    if diff != 0 {
                        // next sub-locs are different
                        return Ok(diff);
                    }
                }
            }
        }
        // the longer one is greater; the same for same-length locations
        Ok(!iter1.is_empty() as i32 - !iter2.is_empty() as i32)
    }

    /// Compare first-level sub-locations sequentially to order them by biological "complexity". More "complex" location
    /// will come last. Both seq-locs may be simple too.
    pub fn compare_sub_loc(&self, loc2: &CSeq_loc, strand: ENa_strand) -> i32 {
        let minus_strand = is_reverse(strand);
        let ranges = |loc: &CSeq_loc| -> Option<Vec<TSeqRange>> {
            match loc {
                // `s_LocToRange`: assume empty if it can't be found
                CSeq_loc::e_Mix(mix) => Some(mix.0.iter().map(|x| x.get_total_range().unwrap_or_else(|_| TSeqRange::get_empty())).collect()),
                CSeq_loc::e_Packed_int(ints) => Some(ints.0.iter().map(|x| TSeqRange::new(x.from, x.to)).collect()),
                _ => None,
            }
        };
        match (ranges(self), ranges(loc2)) {
            (Some(x), Some(y)) => s_compare_intervals(&x, &y, minus_strand),
            // complex loc1 is last on plus strand and first on minus strand
            (Some(_), None) => if minus_strand { -1 } else { 1 },
            // complex loc2 is last on plus strand and first on minus strand
            (None, Some(_)) => if minus_strand { 1 } else { -1 },
            // two simple locations
            (None, None) => 0,
        }
    }
}

/// `CSeq_loc::TOpFlags`
pub type TOpFlags = i32;
/// Strands are ignored, and ranges on different strands can be merged
pub const fStrand_Ignore: TOpFlags = 1 << 0;
pub const fMerge_Contained: TOpFlags = 1 << 1;
pub const fMerge_AbuttingOnly: TOpFlags = 1 << 2;
pub const fMerge_Abutting: TOpFlags = fMerge_AbuttingOnly | fMerge_Contained;
pub const fMerge_OverlappingOnly: TOpFlags = 1 << 3;
pub const fMerge_Overlapping: TOpFlags = fMerge_OverlappingOnly | fMerge_Contained;
pub const fMerge_All: TOpFlags = fMerge_Abutting | fMerge_Overlapping;
/// Creates a single range, covering all original ranges
pub const fMerge_SingleRange: TOpFlags = 1 << 4;
/// Forces sorting of the resulting ranges
pub const fSort: TOpFlags = 1 << 5;
pub const fSortAndMerge_All: TOpFlags = fSort | fMerge_All;

/// `CSeq_loc_CI::EEmptyFlag`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EEmptyFlag {
    /// ignore empty locations
    eEmpty_Skip,
    /// treat empty locations as usual
    eEmpty_Allow,
}
pub use EEmptyFlag::*;

/// `CSeq_loc_CI::ESeqLocOrder`
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum ESeqLocOrder {
    /// Iterate sub-locations in positional order.
    eOrder_Positional,
    /// Iterate sub-locations in biological order.
    eOrder_Biological,
}
pub use ESeqLocOrder::*;

/// Structure to hold information about ranges
#[derive(Clone, Copy)]
pub struct SSeq_loc_CI_RangeInfo<'a> {
    pub m_Id: &'a CSeq_id,
    pub m_Range: TSeqRange,
    /// `m_IsSetStrand`, `m_Strand`
    pub m_Strand: Option<ENa_strand>,
    pub m_Fuzz: (Option<&'a CInt_fuzz>, Option<&'a CInt_fuzz>),
    /// The location that has the interval or point: what `GetEmbeddingSeq_loc` returns
    pub m_Loc: &'a CSeq_loc,
}

impl SSeq_loc_CI_RangeInfo<'_> {
    /// Get the range as a separate Seq-loc. A single position is an interval here even if it was a point.
    pub fn get_range_as_seq_loc(&self) -> CSeq_loc {
        if matches!(self.m_Id, CSeq_id::e_not_set) {
            CSeq_loc::e_Null(())
        } else if self.m_Range.is_whole() {
            CSeq_loc::e_Whole(self.m_Id.clone())
        } else if self.m_Range.empty() {
            CSeq_loc::e_Empty(self.m_Id.clone())
        } else {
            CSeq_loc::e_Int(CSeq_interval {
                id: self.m_Id.clone(),
                from: self.m_Range.get_from(),
                to: self.m_Range.get_to(),
                strand: self.m_Strand,
                fuzz_from: self.m_Fuzz.0.cloned(),
                fuzz_to: self.m_Fuzz.1.cloned(),
                ..Default::default()
            })
        }
    }
}

/// Seq-loc iterator class: its ranges are in `m_Ranges`.
pub struct CSeq_loc_CI<'a> {
    pub m_Ranges: Vec<SSeq_loc_CI_RangeInfo<'a>>,
    m_EmptyFlag: EEmptyFlag,
}

impl<'a> CSeq_loc_CI<'a> {
    pub fn new(loc: &'a CSeq_loc, empty_flag: EEmptyFlag, order: ESeqLocOrder) -> Result<Self, CException> {
        let mut r = CSeq_loc_CI { m_Ranges: vec![], m_EmptyFlag: empty_flag };
        r.x_process_location(loc)?;
        if order == eOrder_Positional && loc.is_reverse_strand()? {
            r.m_Ranges.reverse();
        }
        Ok(r)
    }

    fn x_process_location(&mut self, loc: &'a CSeq_loc) -> Result<(), CException> {
        static NO_ID: CSeq_id = CSeq_id::e_not_set;
        match loc {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => {
                if self.m_EmptyFlag == eEmpty_Allow {
                    let id = if let CSeq_loc::e_Empty(id) = loc { id } else { &NO_ID };
                    self.m_Ranges.push(SSeq_loc_CI_RangeInfo { m_Id: id, m_Range: TSeqRange::get_empty(), m_Strand: None, m_Fuzz: (None, None), m_Loc: loc });
                }
            }
            CSeq_loc::e_Whole(id) => {
                self.m_Ranges.push(SSeq_loc_CI_RangeInfo { m_Id: id, m_Range: TSeqRange::get_whole(), m_Strand: None, m_Fuzz: (None, None), m_Loc: loc });
            }
            CSeq_loc::e_Int(int) => self.x_process_interval(int, loc),
            CSeq_loc::e_Pnt(pnt) => self.x_process_point(pnt, loc),
            CSeq_loc::e_Packed_int(ints) => {
                for int in &ints.0 {
                    self.x_process_interval(int, loc);
                }
            }
            CSeq_loc::e_Packed_pnt(pack_pnt) => {
                let fuzz = pack_pnt.fuzz.as_ref();
                for pi in &pack_pnt.points {
                    self.m_Ranges.push(SSeq_loc_CI_RangeInfo { m_Id: &pack_pnt.id, m_Range: TSeqRange::new(*pi, *pi), m_Strand: pack_pnt.strand, m_Fuzz: (fuzz, fuzz), m_Loc: loc });
                }
            }
            CSeq_loc::e_Mix(mix) => {
                for li in &mix.0 {
                    self.x_process_location(li)?;
                }
            }
            CSeq_loc::e_Equiv(equiv) => {
                for li in &equiv.0 {
                    self.x_process_location(li)?;
                }
            }
            CSeq_loc::e_Bond(bond) => {
                self.x_process_point(&bond.a, loc);
                if let Some(b) = &bond.b {
                    self.x_process_point(b, loc);
                }
            }
            CSeq_loc::e_Feat(_) => NCBI_THROW!(CSeqLocException, eUnsupported, STR!("CSeq_loc_CI: unsupported location type: ", loc.which().selection_name())),
        }
        Ok(())
    }

    fn x_process_interval(&mut self, seq_int: &'a CSeq_interval, loc: &'a CSeq_loc) {
        self.m_Ranges.push(SSeq_loc_CI_RangeInfo {
            m_Id: &seq_int.id,
            m_Range: TSeqRange::new(seq_int.from, seq_int.to),
            m_Strand: seq_int.strand,
            m_Fuzz: (seq_int.fuzz_from.as_ref(), seq_int.fuzz_to.as_ref()),
            m_Loc: loc,
        });
    }

    fn x_process_point(&mut self, seq_pnt: &'a CSeq_point, loc: &'a CSeq_loc) {
        let fuzz = seq_pnt.fuzz.as_ref();
        self.m_Ranges.push(SSeq_loc_CI_RangeInfo { m_Id: &seq_pnt.id, m_Range: TSeqRange::new(seq_pnt.point, seq_pnt.point), m_Strand: seq_pnt.strand, m_Fuzz: (fuzz, fuzz), m_Loc: loc });
    }
}

impl CSeq_loc {
    /// Works on any type, including "not set"
    pub fn change_to_mix(&mut self) {
        let mix = match std::mem::take(self) {
            CSeq_loc::e_not_set => CSeq_loc_mix::default(),
            CSeq_loc::e_Mix(mix) => mix,
            CSeq_loc::e_Packed_int(ints) => CSeq_loc_mix(ints.0.into_iter().map(CSeq_loc::e_Int).collect()),
            // unpack
            other => {
                let mut mix = CSeq_loc_mix::default();
                mix.add_seq_loc(&other);
                mix
            }
        };
        *self = CSeq_loc::e_Mix(mix);
    }

    /// Works only if the location consists of intervals and points, and null
    pub fn change_to_packed_int(&mut self) -> Result<(), CException> {
        let ints = match self {
            CSeq_loc::e_not_set | CSeq_loc::e_Null(_) => vec![],
            CSeq_loc::e_Packed_int(_) => return Ok(()),
            CSeq_loc::e_Int(int) => vec![int.clone()],
            CSeq_loc::e_Pnt(pnt) => {
                let mut new_int = CSeq_interval { id: pnt.id.clone(), from: pnt.point, to: pnt.point, strand: pnt.strand, ..Default::default() };
                if let Some(fuzz) = &pnt.fuzz {
                    // fuzz applies to both ends, except for a limit in one direction
                    if !matches!(fuzz, CInt_fuzz::e_Lim(lim) if *lim == CInt_fuzz::eLim_gt) {
                        new_int.fuzz_from = Some(fuzz.clone());
                    }
                    if !matches!(fuzz, CInt_fuzz::e_Lim(lim) if *lim == CInt_fuzz::eLim_lt) {
                        new_int.fuzz_to = Some(fuzz.clone());
                    }
                }
                vec![new_int]
            }
            CSeq_loc::e_Mix(mix) => {
                let mut ints = vec![];
                for orig_sub_loc in &mix.0 {
                    let mut new_sub_loc = orig_sub_loc.clone();
                    new_sub_loc.change_to_packed_int()?;
                    if let CSeq_loc::e_Packed_int(sub) = new_sub_loc {
                        ints.extend(sub.0);
                    }
                }
                ints
            }
            _ => NCBI_THROW!(CSeqLocException, eIncomatible, STR!("CSeq_loc::ChangeToPackedInt(): Can not convert location to packed-int: ", self.which().selection_name())),
        };
        *self = CSeq_loc::e_Packed_int(CPacked_seqint(ints));
        Ok(())
    }

    /// `Merge(flags, 0)`: every id is its own synonym.
    pub fn merge(&self, flags: TOpFlags) -> Result<CSeq_loc, CException> {
        self.merge_with(flags, &mut CDummySynonymMapper)
    }

    /// `Merge(flags, syn_mapper)`: all ranges are converted to intervals and points, and merged according to the flags.
    pub fn merge_with(&self, flags: TOpFlags, syn_mapper: &mut dyn ISynonymMapper) -> Result<CSeq_loc, CException> {
        let mut ret = CSeq_loc::default();
        if flags & fMerge_SingleRange != 0 {
            x_single_range(&mut ret, self, syn_mapper)?;
        } else if flags & fSort == 0 {
            x_merge_no_sort(&mut ret, self, flags, syn_mapper)?;
        } else {
            x_merge_and_sort(&mut ret, self, flags, syn_mapper)?;
        }
        Ok(ret)
    }

    /// `Add(other, flags, 0)`
    pub fn add_flags(&self, other: &CSeq_loc, flags: TOpFlags) -> Result<CSeq_loc, CException> {
        self.add_with(other, flags, &mut CDummySynonymMapper)
    }

    /// `Add(other, flags, syn_mapper)`: add ranges from the other seq-loc and merge
    pub fn add_with(&self, other: &CSeq_loc, flags: TOpFlags, syn_mapper: &mut dyn ISynonymMapper) -> Result<CSeq_loc, CException> {
        let mut tmp = CSeq_loc_mix::default();
        tmp.add_seq_loc(self);
        tmp.add_seq_loc(other);
        CSeq_loc::e_Mix(tmp).merge_with(flags, syn_mapper)
    }
}

/// Used by some location operations to find synonyms of an id
pub trait ISynonymMapper {
    /// The best synonym, or the id itself if there are none
    fn get_best_synonym(&mut self, id: &CSeq_id) -> Result<CSeq_id_Handle, CException>;
}

/// Every id is its own synonym
struct CDummySynonymMapper;
impl ISynonymMapper for CDummySynonymMapper {
    fn get_best_synonym(&mut self, id: &CSeq_id) -> Result<CSeq_id_Handle, CException> {
        Ok(CSeq_id_Handle::get_handle(id))
    }
}

/// Range with fuzz
#[derive(Clone)]
struct CRangeWithFuzz {
    rg: TSeqRange,
    m_Fuzz_from: Option<CInt_fuzz>,
    m_Fuzz_to: Option<CInt_fuzz>,
    m_Strand: ENa_strand,
}

impl CRangeWithFuzz {
    fn get_empty() -> Self {
        CRangeWithFuzz { rg: TSeqRange::get_empty(), m_Fuzz_from: None, m_Fuzz_to: None, m_Strand: eNa_strand_unknown }
    }

    fn new(it: &SSeq_loc_CI_RangeInfo) -> Self {
        CRangeWithFuzz { rg: it.m_Range, m_Fuzz_from: it.m_Fuzz.0.cloned(), m_Fuzz_to: it.m_Fuzz.1.cloned(), m_Strand: it.m_Strand.unwrap_or(eNa_strand_unknown) }
    }

    fn add_fuzz_from(&mut self, rg: &Self) {
        Self::x_add_fuzz(&mut self.m_Fuzz_from, &rg.m_Fuzz_from, self.m_Strand, rg.m_Strand);
    }

    fn add_fuzz_to(&mut self, rg: &Self) {
        Self::x_add_fuzz(&mut self.m_Fuzz_to, &rg.m_Fuzz_to, self.m_Strand, rg.m_Strand);
    }

    fn copy_from(&mut self, rg: &Self) {
        self.rg.set_from(rg.rg.get_from());
        self.m_Fuzz_from = rg.m_Fuzz_from.clone();
    }

    fn copy_to(&mut self, rg: &Self) {
        self.rg.set_to(rg.rg.get_to());
        self.m_Fuzz_to = rg.m_Fuzz_to.clone();
    }

    /// `operator+=`
    fn add(&mut self, rg: &Self) {
        let old_from = self.rg.get_from();
        let old_to = self.rg.get_to();
        self.rg.combine_with(&rg.rg);
        // Reset fuzz if the corresponding extreme changes
        if old_from != self.rg.get_from() {
            self.m_Fuzz_from = rg.m_Fuzz_from.clone();
        } else if old_from == rg.rg.get_from() {
            self.add_fuzz_from(rg);
        }
        if old_to != self.rg.get_to() {
            self.m_Fuzz_to = rg.m_Fuzz_to.clone();
        } else if old_to == rg.rg.get_to() {
            self.add_fuzz_to(rg);
        }
    }

    fn x_add_fuzz(fuzz: &mut Option<CInt_fuzz>, other: &Option<CInt_fuzz>, strand: ENa_strand, other_strand: ENa_strand) {
        let Some(ofz) = other else {
            return;
        };
        let Some(fz) = fuzz else {
            *fuzz = other.clone();
            return;
        };
        match (&mut *fz, ofz) {
            (CInt_fuzz::e_Lim(this_lim), CInt_fuzz::e_Lim(other_lim)) => {
                let (this_lim, other_lim) = (*this_lim, *other_lim);
                let this_rev = is_reverse(strand);
                let other_rev = is_reverse(other_strand);
                let other_lt = other_lim == CInt_fuzz::eLim_lt || (!other_rev && other_lim == CInt_fuzz::eLim_tl) || (other_rev && other_lim == CInt_fuzz::eLim_tr);
                let other_gt = other_lim == CInt_fuzz::eLim_gt || (!other_rev && other_lim == CInt_fuzz::eLim_tr) || (other_rev && other_lim == CInt_fuzz::eLim_tl);
                let same = match this_lim {
                    CInt_fuzz::eLim_lt => other_lt,
                    CInt_fuzz::eLim_gt => other_gt,
                    CInt_fuzz::eLim_tl => (!this_rev && other_lt) || (this_rev && other_gt),
                    CInt_fuzz::eLim_tr => (!this_rev && other_gt) || (this_rev && other_lt),
                    // For other types just check if they are the same
                    _ => other_lim == this_lim,
                };
                if !same {
                    *fz = CInt_fuzz::e_Lim(CInt_fuzz::eLim_unk);
                }
            }
            (CInt_fuzz::e_Alt(alt), CInt_fuzz::e_Alt(oalt)) => alt.extend(oalt),
            (CInt_fuzz::e_Range(r), CInt_fuzz::e_Range(o)) => {
                if r.min > o.min || r.max < o.max {
                    *r = CInt_fuzz_C_Range { min: r.min.min(o.min), max: r.max.max(o.max), ..Default::default() };
                }
            }
            (CInt_fuzz::e_P_m(pm), CInt_fuzz::e_P_m(opm)) => *pm = (*pm).max(*opm),
            (CInt_fuzz::e_Pct(pct), CInt_fuzz::e_Pct(opct)) => *pct = (*pct).max(*opct),
            (CInt_fuzz::e_not_set, CInt_fuzz::e_not_set) => *fuzz = None,
            // The two fuzzes have different types
            _ => *fz = CInt_fuzz::e_Lim(CInt_fuzz::eLim_unk),
        }
    }
}

/// Wrapper for seq-id handle, used to preserve information about local ids: a location keeps its own local id, even if its
/// best synonym is another one.
#[derive(Clone)]
struct CSeq_id_Handle_Wrapper<'a> {
    m_Handle: CSeq_id_Handle,
    m_Id: Option<&'a CSeq_id>,
}

impl<'a> CSeq_id_Handle_Wrapper<'a> {
    fn new(syn_mapper: &mut dyn ISynonymMapper, id: &'a CSeq_id) -> Result<Self, CException> {
        let is_local_str = matches!(id, CSeq_id::e_Local(CObject_id::e_Str(_)));
        Ok(CSeq_id_Handle_Wrapper { m_Handle: syn_mapper.get_best_synonym(id)?, m_Id: is_local_str.then_some(id) })
    }

    fn get_seq_id(&self) -> &CSeq_id {
        self.m_Id.unwrap_or(self.m_Handle.get_seq_id())
    }

    /// False for the id of a NULL
    fn is_set(&self) -> bool {
        !matches!(self.m_Handle.get_seq_id(), CSeq_id::e_not_set)
    }
}

type TIdToRangeMap<'a> = BTreeMap<CSeq_id_Handle, (CSeq_id_Handle_Wrapper<'a>, Vec<CRangeWithFuzz>)>;

/// `CRange_Less`: whole < empty < others, by start, then by end
fn range_less(rg1: &CRangeWithFuzz, rg2: &CRangeWithFuzz) -> std::cmp::Ordering {
    let kind = |rg: &TSeqRange| if rg.is_whole() { 0 } else if rg.empty() { 1 } else { 2 };
    let (k1, k2) = (kind(&rg1.rg), kind(&rg2.rg));
    k1.cmp(&k2).then_with(|| if k1 == 2 { rg1.rg.cmp(&rg2.rg) } else { std::cmp::Ordering::Equal })
}

/// `CRange_ReverseLess`: whole < empty < others, longest first if they have the same end
fn range_reverse_less(rg1: &CRangeWithFuzz, rg2: &CRangeWithFuzz) -> std::cmp::Ordering {
    let kind = |rg: &TSeqRange| if rg.is_whole() { 0 } else if rg.empty() { 1 } else { 2 };
    let (k1, k2) = (kind(&rg1.rg), kind(&rg2.rg));
    k1.cmp(&k2).then_with(|| if k1 == 2 { rg2.rg.get_to().cmp(&rg1.rg.get_to()).then(rg1.rg.get_from().cmp(&rg2.rg.get_from())) } else { std::cmp::Ordering::Equal })
}

fn x_match_strand(str1: ENa_strand, str2: ENa_strand, flags: TOpFlags) -> bool {
    flags & fStrand_Ignore != 0 || is_reverse(str1) == is_reverse(str2)
}

/// Merge ranges, return true if they are merged into `rg1`
fn x_merge_ranges(rg1: &mut CRangeWithFuzz, str1: ENa_strand, rg2: &CRangeWithFuzz, str2: ENa_strand, flags: TOpFlags) -> bool {
    if !x_match_strand(str1, str2, flags) {
        return false;
    }
    // Check contained
    if flags & fMerge_Contained != 0 {
        if rg1.rg.get_from() <= rg2.rg.get_from() && rg1.rg.get_to() >= rg2.rg.get_to() {
            // rg2 in rg1
            if rg1.rg.get_from() == rg2.rg.get_from() {
                rg1.add_fuzz_from(rg2);
            }
            if rg1.rg.get_to() == rg2.rg.get_to() {
                rg1.add_fuzz_to(rg2);
            }
            return true;
        }
        if rg1.rg.get_from() >= rg2.rg.get_from() && rg1.rg.get_to() <= rg2.rg.get_to() {
            // rg1 in rg2
            let same_from = rg1.rg.get_from() == rg2.rg.get_from();
            let same_to = rg1.rg.get_to() == rg2.rg.get_to();
            *rg1 = rg2.clone();
            if same_from {
                rg1.add_fuzz_from(rg2);
            }
            if same_to {
                rg1.add_fuzz_to(rg2);
            }
            return true;
        }
    }
    // Check overlapping
    if flags & fMerge_OverlappingOnly != 0 && rg1.rg.intersecting_with(&rg2.rg) {
        rg1.add(rg2);
        return true;
    }
    // Check abutting
    if flags & fMerge_AbuttingOnly != 0 {
        if !is_reverse(str1) {
            if rg1.rg.get_to_open() == rg2.rg.get_from() {
                rg1.copy_to(rg2);
                return true;
            }
        } else if rg1.rg.get_from() == rg2.rg.get_to_open() {
            rg1.copy_from(rg2);
            return true;
        }
    }
    false
}

/// Push the range to the destination seq-loc
fn x_push_range(dst: &mut CSeq_loc, idh: &CSeq_id_Handle_Wrapper, rg: &CRangeWithFuzz, strand: ENa_strand) {
    let id = idh.get_seq_id();
    let strand = (strand != eNa_strand_unknown).then_some(strand);
    let loc = if !idh.is_set() {
        CSeq_loc::e_Null(Default::default())
    } else if rg.rg.is_whole() {
        CSeq_loc::e_Whole(id.clone())
    } else if rg.rg.empty() {
        CSeq_loc::e_Empty(id.clone())
    } else if rg.rg.get_length() == 1 && rg.m_Fuzz_from == rg.m_Fuzz_to {
        CSeq_loc::e_Pnt(CSeq_point { id: id.clone(), point: rg.rg.get_from(), strand, fuzz: rg.m_Fuzz_from.clone(), ..Default::default() }.into())
    } else {
        CSeq_loc::e_Int(CSeq_interval {
            id: id.clone(),
            from: rg.rg.get_from(),
            to: rg.rg.get_to(),
            strand,
            fuzz_from: rg.m_Fuzz_from.clone(),
            fuzz_to: rg.m_Fuzz_to.clone(),
            ..Default::default()
        })
    };
    if !matches!(dst, CSeq_loc::e_not_set) {
        dst.change_to_mix();
    }
    match dst {
        CSeq_loc::e_Mix(mix) => mix.0.push(loc),
        _ => *dst = loc,
    }
}

fn x_single_range(dst: &mut CSeq_loc, src: &CSeq_loc, syn_mapper: &mut dyn ISynonymMapper) -> Result<(), CException> {
    // Create a single range
    let mut total_rg = CRangeWithFuzz::get_empty();
    let mut first: Option<(CSeq_id_Handle_Wrapper, ENa_strand)> = None;
    for it in &CSeq_loc_CI::new(src, eEmpty_Allow, eOrder_Positional)?.m_Ranges {
        let next_id = CSeq_id_Handle_Wrapper::new(syn_mapper, it.m_Id)?;
        if !next_id.is_set() {
            // Ignore NULLs
            continue;
        }
        match &first {
            Some((first_id, _)) => {
                // Seq-id may be missing for NULL seq-loc
                if first_id.m_Handle != next_id.m_Handle {
                    NCBI_THROW!(CSeqLocException, eMultipleId, "Can not merge multi-id seq-loc");
                }
            }
            None => first = Some((next_id, it.m_Strand.unwrap_or(eNa_strand_unknown))),
        }
        total_rg.add(&CRangeWithFuzz::new(it));
    }
    *dst = match first {
        Some((id, strand)) => {
            let mut interval = CSeq_interval::new(id.get_seq_id(), total_rg.rg.get_from(), total_rg.rg.get_to(), strand);
            interval.fuzz_from = total_rg.m_Fuzz_from;
            interval.fuzz_to = total_rg.m_Fuzz_to;
            CSeq_loc::e_Int(interval)
        }
        // Null seq-loc
        None => CSeq_loc::e_Null(Default::default()),
    };
    Ok(())
}

fn x_ranges_to_seq_loc(dst: &mut CSeq_loc, id_map: TIdToRangeMap, default_strand: ENa_strand, flags: TOpFlags) {
    // Iterate ids
    for (id, mut ranges) in id_map.into_values() {
        if !id.is_set() {
            // All NULLs merged
            x_push_range(dst, &id, &CRangeWithFuzz::get_empty(), eNa_strand_unknown);
            continue;
        }
        if flags & fSort != 0 {
            ranges.sort_by(if !is_reverse(default_strand) { range_less } else { range_reverse_less });
        }
        // Merge and push the ranges
        let mut last_rg = CRangeWithFuzz::get_empty();
        let mut have_range = false;
        for rg in ranges {
            if x_merge_ranges(&mut last_rg, default_strand, &rg, default_strand, flags) {
                have_range = true;
                continue;
            }
            // Push the last range and remember the next one
            if have_range {
                x_push_range(dst, &id, &last_rg, default_strand);
            }
            last_rg = rg;
            have_range = true;
        }
        if have_range {
            x_push_range(dst, &id, &last_rg, default_strand);
        }
    }
}

fn x_merge_no_sort(dst: &mut CSeq_loc, src: &CSeq_loc, flags: TOpFlags, syn_mapper: &mut dyn ISynonymMapper) -> Result<(), CException> {
    debug_assert!(flags & fSort == 0);
    let mut last: Option<(CSeq_id_Handle_Wrapper, CRangeWithFuzz, ENa_strand)> = None;
    for it in &CSeq_loc_CI::new(src, eEmpty_Allow, eOrder_Positional)?.m_Ranges {
        let idh = CSeq_id_Handle_Wrapper::new(syn_mapper, it.m_Id)?;
        let it_rg = CRangeWithFuzz::new(it);
        let strand = it.m_Strand.unwrap_or(eNa_strand_unknown);
        if let Some((last_id, last_rg, last_strand)) = &mut last {
            // ID and strand must match
            if last_id.m_Handle == idh.m_Handle && x_merge_ranges(last_rg, *last_strand, &it_rg, strand, flags) {
                continue;
            }
            // No merging - push the previous range, prepare the next one
            x_push_range(dst, last_id, last_rg, *last_strand);
        }
        last = Some((idh, it_rg, strand));
    }
    // Push the last range if any
    if let Some((last_id, last_rg, last_strand)) = &last {
        x_push_range(dst, last_id, last_rg, *last_strand);
    }
    if matches!(dst, CSeq_loc::e_not_set) {
        *dst = CSeq_loc::e_Null(Default::default());
    }
    Ok(())
}

fn x_merge_and_sort(dst: &mut CSeq_loc, src: &CSeq_loc, flags: TOpFlags, syn_mapper: &mut dyn ISynonymMapper) -> Result<(), CException> {
    let use_strand = flags & fStrand_Ignore == 0;
    // Id -> range maps for both strands; without strands both go to the first
    let mut id_map_plus = TIdToRangeMap::new();
    let mut id_map_minus = TIdToRangeMap::new();
    let mut default_plus = eNa_strand_unknown;
    let mut default_minus = eNa_strand_unknown;
    // Split the location by strand and id
    for it in &CSeq_loc_CI::new(src, eEmpty_Allow, eOrder_Positional)?.m_Ranges {
        let idh = CSeq_id_Handle_Wrapper::new(syn_mapper, it.m_Id)?;
        let strand = it.m_Strand.unwrap_or(eNa_strand_unknown);
        let reverse = is_reverse(strand);
        let map = if reverse && use_strand { &mut id_map_minus } else { &mut id_map_plus };
        map.entry(idh.m_Handle.clone()).or_insert_with(|| (idh, vec![])).1.push(CRangeWithFuzz::new(it));
        if use_strand {
            let (default, plain) = if reverse { (&mut default_minus, eNa_strand_minus) } else { (&mut default_plus, eNa_strand_plus) };
            if *default == eNa_strand_unknown {
                *default = strand;
            } else if *default != strand {
                *default = plain;
            }
        }
    }
    x_ranges_to_seq_loc(dst, id_map_plus, default_plus, flags);
    if use_strand {
        x_ranges_to_seq_loc(dst, id_map_minus, default_minus, flags);
    }
    if matches!(dst, CSeq_loc::e_not_set) {
        *dst = CSeq_loc::e_Null(Default::default());
    }
    Ok(())
}
