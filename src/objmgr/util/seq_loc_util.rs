//! objmgr/util/seq_loc_util: length, id, strand and ends of a location (`sequence::Get...`).
//!
//! Only what BLAST calls; left out are the set operations, comparison and mapping of locations.
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::*;
use crate::objmgr::scope::CScope;

pub struct CObjmgrUtilException;
impl CObjmgrUtilException {
    pub const eNotImplemented: i32 = 0;
    pub const eBadSequenceType: i32 = 1;
    pub const eBadLocation: i32 = 2;
    pub const eNotUnique: i32 = 3;
    pub const eUnknownLength: i32 = 4;
}

/// `GetLength(const CSeq_id&, scope)`
pub fn get_length_id(id: &CSeq_id, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
    match scope {
        None => Ok(TSeqPos::MAX),
        Some(scope) => scope.get_sequence_length(id),
    }
}

/// Get sequence length if scope not null, else return max possible TSeqPos
pub fn get_length(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
    Ok(match loc {
        CSeq_loc::e_Pnt(_) => 1,
        CSeq_loc::e_Int(int) => int.get_length(),
        CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => 0,
        CSeq_loc::e_Whole(id) => get_length_id(id, scope)?,
        CSeq_loc::e_Packed_int(ints) => ints.get_length(),
        CSeq_loc::e_Mix(mix) => {
            let mut length: TSeqPos = 0;
            for i in &mix.0 {
                let ret = get_length(i, scope)?;
                if ret < TSeqPos::MAX {
                    length = length.wrapping_add(ret);
                }
            }
            length
        }
        // just a bunch of points
        CSeq_loc::e_Packed_pnt(pnts) => pnts.points.len() as TSeqPos,
        // return number of points
        CSeq_loc::e_Bond(bond) => bond.b.is_some() as TSeqPos + 1,
        _ => NCBI_THROW!(CObjmgrUtilException, eUnknownLength, "Unable to determine length"),
    })
}

/// `IsSameBioseq`
pub fn is_same_bioseq(id1: &CSeq_id, id2: &CSeq_id, scope: Option<&CScope>) -> Result<bool, CException> {
    // Compare CSeq_ids directly
    if id1.r#match(id2) {
        return Ok(true);
    }
    match scope {
        Some(scope) => scope.is_same_bioseq(id1, id2),
        None => Ok(false),
    }
}

/// The ids of all parts, as `CSeq_loc_CI(loc, eEmpty_Allow)` gives them.
fn x_collect_ids<'a>(loc: &'a CSeq_loc, ids: &mut Vec<&'a CSeq_id>) -> Result<(), CException> {
    match loc {
        CSeq_loc::e_not_set | CSeq_loc::e_Null(_) => {}
        CSeq_loc::e_Empty(id) | CSeq_loc::e_Whole(id) => ids.push(id),
        CSeq_loc::e_Int(int) => ids.push(&int.id),
        CSeq_loc::e_Pnt(pnt) => ids.push(&pnt.id),
        CSeq_loc::e_Packed_int(ints) => ids.extend(ints.0.iter().map(|x| &x.id)),
        CSeq_loc::e_Packed_pnt(pnts) => ids.extend(pnts.points.iter().map(|_| &pnts.id)),
        CSeq_loc::e_Mix(mix) => {
            for x in &mix.0 {
                x_collect_ids(x, ids)?;
            }
        }
        CSeq_loc::e_Equiv(equiv) => {
            for x in &equiv.0 {
                x_collect_ids(x, ids)?;
            }
        }
        CSeq_loc::e_Bond(bond) => {
            ids.push(&bond.a.id);
            ids.extend(bond.b.iter().map(|b| &b.id));
        }
        CSeq_loc::e_Feat(_) => {
            use crate::objects::seqloc::seq_loc::CSeqLocException;
            NCBI_THROW!(CSeqLocException, eUnsupported, "CSeq_loc_CI -- e_Feat")
        }
    }
    Ok(())
}

fn s_get_id<'a>(loc: &'a CSeq_loc, scope: Option<&CScope>) -> Result<Result<&'a CSeq_id, &'static str>, CException> {
    let mut ids = vec![];
    x_collect_ids(loc, &mut ids)?;
    let mut sip: Option<&CSeq_id> = None;
    for id in ids {
        if matches!(id, CSeq_id::e_not_set) {
            continue;
        }
        match sip {
            None => sip = Some(id),
            Some(sip) => {
                if !std::ptr::eq(sip, id) && !is_same_bioseq(sip, id, scope)? {
                    return Ok(Err("Location contains segments on more than one bioseq."));
                }
            }
        }
    }
    Ok(sip.ok_or("Location contains no IDs."))
}

/// If all CSeq_ids embedded in CSeq_loc refer to the same CBioseq, returns the first CSeq_id found,
/// otherwise throws CObjmgrUtilException
pub fn get_id<'a>(loc: &'a CSeq_loc, scope: Option<&CScope>) -> Result<&'a CSeq_id, CException> {
    match s_get_id(loc, scope)? {
        Ok(id) => Ok(id),
        Err(msg) => NCBI_THROW!(CObjmgrUtilException, eNotUnique, msg),
    }
}

/// Returns true if all embedded CSeq_ids represent the same CBioseq, else false
pub fn is_one_bioseq(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<bool, CException> {
    Ok(loc.get_id().is_some() || s_get_id(loc, scope)?.is_ok())
}

fn x_combine_strands(strands: impl Iterator<Item = Result<ENa_strand, CException>>) -> Result<ENa_strand, CException> {
    let mut strand = eNa_strand_unknown;
    let mut strand_set = false;
    for istrand in strands {
        let istrand = istrand?;
        if strand == eNa_strand_unknown && istrand == eNa_strand_plus {
            strand = eNa_strand_plus;
            strand_set = true;
        } else if strand == eNa_strand_plus && istrand == eNa_strand_unknown {
            strand_set = true;
        } else if !strand_set {
            strand = istrand;
            strand_set = true;
        } else if istrand != strand {
            return Ok(eNa_strand_other);
        }
    }
    Ok(strand)
}

fn s_get_strand(loc: &CSeq_loc) -> Result<ENa_strand, CException> {
    Ok(match loc {
        CSeq_loc::e_Bond(bond) => {
            let mut a_strand = bond.a.strand.unwrap_or(eNa_strand_unknown);
            let mut b_strand = bond.b.as_ref().and_then(|b| b.strand).unwrap_or(eNa_strand_unknown);
            if a_strand == eNa_strand_unknown && b_strand != eNa_strand_unknown {
                a_strand = b_strand;
            } else if a_strand != eNa_strand_unknown && b_strand == eNa_strand_unknown {
                b_strand = a_strand;
            }
            if a_strand != b_strand { eNa_strand_other } else { a_strand }
        }
        CSeq_loc::e_Whole(_) => eNa_strand_both,
        CSeq_loc::e_Int(int) => int.strand.unwrap_or(eNa_strand_unknown),
        CSeq_loc::e_Pnt(pnt) => pnt.strand.unwrap_or(eNa_strand_unknown),
        CSeq_loc::e_Packed_pnt(pnts) => pnts.strand.unwrap_or(eNa_strand_unknown),
        CSeq_loc::e_Packed_int(ints) => x_combine_strands(ints.0.iter().map(|i| Ok(i.strand.unwrap_or(eNa_strand_unknown))))?,
        CSeq_loc::e_Mix(mix) => {
            x_combine_strands(mix.0.iter().filter(|it| !matches!(it, CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_))).map(|it| get_strand(it, None)))?
        }
        _ => eNa_strand_unknown,
    })
}

/// Returns eNa_strand_unknown if multiple Bioseqs in loc; eNa_strand_other if multiple strands in same
/// loc; eNa_strand_both if loc is a Whole; strand otherwise
pub fn get_strand(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<ENa_strand, CException> {
    Ok(match loc {
        CSeq_loc::e_Int(int) => int.strand.unwrap_or(eNa_strand_unknown),
        CSeq_loc::e_Whole(_) => eNa_strand_both,
        CSeq_loc::e_Pnt(pnt) => pnt.strand.unwrap_or(eNa_strand_unknown),
        CSeq_loc::e_Packed_pnt(pnts) => pnts.strand.unwrap_or(eNa_strand_unknown),
        _ => {
            if !is_one_bioseq(loc, scope)? {
                return Ok(eNa_strand_unknown); // multiple bioseqs
            }
            s_get_strand(loc)?
        }
    })
}

/// If only one CBioseq is represented by CSeq_loc, returns the position at the start of the location.
pub fn get_start(loc: &CSeq_loc, scope: Option<&CScope>, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
    // Throw CObjmgrUtilException if loc does not represent one CBioseq
    get_id(loc, scope)?;
    loc.get_start(ext)
}

/// If only one CBioseq is represented by CSeq_loc, returns the position at the stop of the location.
pub fn get_stop(loc: &CSeq_loc, scope: Option<&CScope>, ext: ESeqLocExtremes) -> Result<TSeqPos, CException> {
    // Throw CObjmgrUtilException if loc does not represent one CBioseq
    get_id(loc, scope)?;
    if let (CSeq_loc::e_Whole(id), Some(scope)) = (loc, scope) {
        if let Some(seq) = scope.get_bioseq_handle(id)? {
            return Ok(seq.get_bioseq_length()?.wrapping_sub(1));
        }
    }
    loc.get_stop(ext)
}

/// `ESeqLocCheck`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESeqLocCheck {
    eSeqLocCheck_ok,
    eSeqLocCheck_warning,
    eSeqLocCheck_error,
}
use ESeqLocCheck::*;

/// `IsValid(const CSeq_interval&, scope)`: checks that the interval is within the sequence
pub fn is_valid_interval(interval: &CSeq_interval, scope: Option<&CScope>) -> Result<bool, CException> {
    Ok(!(interval.from > interval.to || interval.to >= get_length_id(&interval.id, scope)?))
}

/// checks that a CSeq_loc is all on one strand on one CBioseq. For embedded points, checks that the point location is <=
/// length of sequence of point. For packed points, checks that all points are within length of sequence. For intervals,
/// ensures from <= to and interval is within length of sequence. If no mixed strands and lengths are valid, returns
/// eSeqLocCheck_ok. If only mixed strands/CBioseq error, then returns eSeqLocCheck_warning. If length error, then returns
/// eSeqLocCheck_error.
pub fn seq_loc_check(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<ESeqLocCheck, CException> {
    let mut rtn = eSeqLocCheck_ok;

    let strand = get_strand(loc, scope)?;
    if strand == eNa_strand_unknown || strand == eNa_strand_other {
        rtn = eSeqLocCheck_warning;
    }

    // all the locations in it, and itself
    fn check(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<bool, CException> {
        let is_valid_point = |id, point| -> Result<bool, CException> { Ok(point < get_length_id(id, scope)?) };
        let mut valid = true;
        match loc {
            CSeq_loc::e_Int(int) => valid = is_valid_interval(int, scope)?,
            CSeq_loc::e_Packed_int(ints) => {
                for sit in &ints.0 {
                    valid = valid && is_valid_interval(sit, scope)?;
                }
            }
            CSeq_loc::e_Pnt(pnt) => valid = is_valid_point(&pnt.id, pnt.point)?,
            CSeq_loc::e_Packed_pnt(pnts) => {
                for it in &pnts.points {
                    valid = valid && is_valid_point(&pnts.id, *it)?;
                }
            }
            CSeq_loc::e_Mix(mix) => {
                for lit in &mix.0 {
                    valid &= check(lit, scope)?;
                }
            }
            CSeq_loc::e_Equiv(equiv) => {
                for lit in &equiv.0 {
                    valid &= check(lit, scope)?;
                }
            }
            _ => {}
        }
        Ok(valid)
    }
    if !check(loc, scope)? {
        rtn = eSeqLocCheck_error;
    }
    Ok(rtn)
}
