//! objmgr/util/seq_loc_util: length, id, strand and ends of a location (`sequence::Get...`).
//!
//! Only what BLAST calls; left out are the set operations and mapping of locations, comparison of abutting ones
//! (`fCompareAbutting`), and the flags that turn off tests of several sequences or strands.
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::*;
use crate::objects::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::*;
use crate::objects::seqloc::seq_loc::*;
use crate::objmgr::scope::CScope;
use crate::util::range::TSeqRange;
use crate::util::range_coll::CRangeCollection;
use std::collections::BTreeMap;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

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

/// `SCoverageCollector::Add`
fn s_add_coverage(intervals: &mut BTreeMap<CSeq_id_Handle, CRangeCollection<TSeqPos>>, loc: &CSeq_loc, scope: Option<&CScope>) -> Result<(), CException> {
    let mut add = |id: &CSeq_id, from: TSeqPos, to: TSeqPos| {
        intervals.entry(CSeq_id_Handle::get_handle(id)).or_default().combine_with(&TRangeInfo::new(from, to));
    };
    match loc {
        CSeq_loc::e_Pnt(pnt) => add(&pnt.id, pnt.point, pnt.point),
        CSeq_loc::e_Int(int) => add(&int.id, int.from, int.to),
        CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => {}
        CSeq_loc::e_Whole(id) => add(id, 0, get_length_id(id, scope)?.wrapping_sub(1)),
        CSeq_loc::e_Mix(mix) => {
            for it in &mix.0 {
                s_add_coverage(intervals, it, scope)?;
            }
        }
        CSeq_loc::e_Packed_int(ints) => ints.0.iter().for_each(|int| add(&int.id, int.from, int.to)),
        CSeq_loc::e_Packed_pnt(pnts) => pnts.points.iter().for_each(|&pnt| add(&pnts.id, pnt, pnt)),
        CSeq_loc::e_Bond(bond) => std::iter::once(&bond.a).chain(&bond.b).for_each(|pnt| add(&pnt.id, pnt.point, pnt.point)),
        // can't calculate coverage
        CSeq_loc::e_not_set | CSeq_loc::e_Feat(_) | CSeq_loc::e_Equiv(_) => NCBI_THROW!(CObjmgrUtilException, eUnknownLength, "Unable to determine coverage"),
    }
    Ok(())
}

/// Get number of unique bases in the location: overlapping parts are counted once.
pub fn get_coverage(loc: &CSeq_loc, scope: Option<&CScope>) -> Result<TSeqPos, CException> {
    match loc {
        CSeq_loc::e_Pnt(_) => Ok(1),
        CSeq_loc::e_Int(int) => Ok(int.get_length()),
        CSeq_loc::e_Null(_) | CSeq_loc::e_Empty(_) => Ok(0),
        CSeq_loc::e_Whole(id) => get_length_id(id, scope),
        CSeq_loc::e_Packed_int(_) | CSeq_loc::e_Mix(_) | CSeq_loc::e_Packed_pnt(_) | CSeq_loc::e_Bond(_) => {
            let mut intervals = BTreeMap::new();
            s_add_coverage(&mut intervals, loc, scope)?;
            Ok(intervals.values().map(|x| x.get_covered_length()).fold(0, TSeqPos::wrapping_add))
        }
        CSeq_loc::e_not_set | CSeq_loc::e_Feat(_) | CSeq_loc::e_Equiv(_) => NCBI_THROW!(CObjmgrUtilException, eUnknownLength, "Unable to determine length"),
    }
}

/////////////////////////////////////////////////////////////////////
//  Implementation of Compare()

type TRangeInfo = TSeqRange;
type TSynMap = BTreeMap<CSeq_id_Handle, CSeq_id_Handle>;

/// Map the id to its 'main' synonym.
fn s_get_syn_handle(id: &CSeq_id, syns: &mut TSynMap, scope: Option<&CScope>) -> Result<CSeq_id_Handle, CException> {
    let id = CSeq_id_Handle::get_handle(id);
    if let Some(syn) = syns.get(&id) {
        // known id
        return Ok(syn.clone());
    }
    // Unknown id, try to find a match
    let mut map_to = None;
    for (first, second) in syns.iter() {
        if is_same_bioseq(first.get_seq_id(), id.get_seq_id(), scope)? {
            // Found a synonym
            map_to = Some(second.clone());
            break;
        }
    }
    let map_to = map_to.unwrap_or_else(|| id.clone());
    syns.insert(id, map_to.clone());
    Ok(map_to)
}

fn s_get_range(it: &SSeq_loc_CI_RangeInfo, scope: Option<&CScope>) -> Result<TRangeInfo, CException> {
    if it.m_Range.is_whole() { Ok(TRangeInfo::open(0, get_length_id(it.m_Id, scope)?)) } else { Ok(it.m_Range) }
}

/// Convert the seq-loc to TRangeInfos. The id map is used to normalize ids.
fn s_seq_loc_to_range_info_map(loc: &CSeq_loc, syns: &mut TSynMap, scope: Option<&CScope>) -> Result<BTreeMap<CSeq_id_Handle, Vec<TRangeInfo>>, CException> {
    let mut infos: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for it in &CSeq_loc_CI::new(loc, eEmpty_Skip, eOrder_Positional)?.m_Ranges {
        let info = s_get_range(it, scope)?;
        infos.entry(s_get_syn_handle(it.m_Id, syns, scope)?).or_default().push(info);
    }
    infos.values_mut().for_each(|info| info.sort());
    Ok(infos)
}

/// `ECompare`, without what needs `fCompareAbutting`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ECompare {
    /// CSeq_locs do not overlap or abut
    eNoOverlap,
    /// First CSeq_loc contained by second
    eContained,
    /// First CSeq_loc contains second
    eContains,
    /// CSeq_locs contain each other
    eSame,
    /// CSeq_locs overlap
    eOverlap,
}
use ECompare::*;

/// `Compare(me, you, scope, fCompareOverlapping)`
pub fn compare(me: &CSeq_loc, you: &CSeq_loc, scope: Option<&CScope>) -> Result<ECompare, CException> {
    let mut syns = TSynMap::new();
    let me_infos = s_seq_loc_to_range_info_map(me, &mut syns, scope)?;
    let you_infos = s_seq_loc_to_range_info_map(you, &mut syns, scope)?;

    // Check if locs are equal. The ranges are sorted now, so the original order is not important.
    if me_infos == you_infos {
        return Ok(eSame);
    }

    // Check if 'me' is contained or overlapping with 'you'.
    let mut me_contained = true;
    let mut overlap = false;
    for (id, me_ranges) in &me_infos {
        let Some(you_ranges) = you_infos.get(id) else {
            // The id is missing from 'you'.
            me_contained = false;
            if overlap {
                break; // nothing else to check
            }
            continue; // check for overlap
        };
        for mit in me_ranges {
            // current range is contained in 'you'?
            let mut mit_contained = false;
            for yit in you_ranges {
                if yit.get_to_open() > mit.get_from() && yit.get_from() < mit.get_to_open() {
                    overlap = true;
                    if yit.get_from() <= mit.get_from() && yit.get_to_open() >= mit.get_to_open() {
                        mit_contained = true;
                        break;
                    }
                }
            }
            if !mit_contained {
                me_contained = false;
                if overlap {
                    break; // nothing else to check
                }
            }
        }
        if !me_contained && overlap {
            break; // nothing else to check
        }
    }

    // Reverse check: if 'you' is contained in 'me'.
    let you_contained = you_infos.iter().all(|(id, you_ranges)| {
        me_infos.get(id).is_some_and(|me_ranges| {
            you_ranges.iter().all(|yit| me_ranges.iter().any(|mit| mit.get_from() <= yit.get_from() && mit.get_to_open() >= yit.get_to_open()))
        })
    });

    // Always prefer 'eContains' over 'eContained'.
    Ok(if you_contained {
        eContains
    } else if me_contained {
        eContained
    } else if overlap {
        eOverlap
    } else {
        eNoOverlap
    })
}

/////////////////////////////////////////////////////////////////////
//  Implementation of TestForOverlap()

/// `sequence::EOverlapType`
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EOverlapType {
    /// any overlap of extremes
    eOverlap_Simple,
    /// 2nd contained within 1st extremes
    eOverlap_Contained,
    /// 2nd contains 1st extremes
    eOverlap_Contains,
    /// 2nd is a subset of 1st ranges
    eOverlap_Subset,
    /// 1st is a subset of 2nd ranges
    eOverlap_SubsetRev,
    /// 2nd is a subset of 1st with matching boundaries
    eOverlap_CheckIntervals,
    /// 1st is a subset of 2nd with matching boundaries
    eOverlap_CheckIntRev,
    /// at least one pair of intervals must overlap
    eOverlap_Interval,
}
pub use EOverlapType::*;

/// Check strands. Overlapping rules for strand:
///   - equal strands overlap
///   - "both" overlaps with any other
///   - "unknown" overlaps with any other except "minus"
///   - "other" indicates mixed strands and needs a closer look
fn s_test_strands(strand1: ENa_strand, strand2: ENa_strand) -> bool {
    if strand1 == eNa_strand_other || strand2 == eNa_strand_other {
        return false;
    }
    strand1 == strand2
        || strand1 == eNa_strand_both
        || strand2 == eNa_strand_both
        || (strand1 == eNa_strand_unknown && strand2 != eNa_strand_minus)
        || (strand2 == eNa_strand_unknown && strand1 != eNa_strand_minus)
}

/// Ranges on the plus and on the minus strand
type TRangeInfoMapByStrand = BTreeMap<CSeq_id_Handle, [Vec<TRangeInfo>; 2]>;

fn s_is_reverse(it: &SSeq_loc_CI_RangeInfo) -> bool {
    it.m_Strand.is_some_and(is_reverse)
}

/// Convert the seq-loc to TRangeInfos for each strand. The id map is used to normalize ids.
fn s_seq_loc_to_range_info_map_by_strand(loc: &CSeq_loc, syns: &mut TSynMap, scope: Option<&CScope>) -> Result<TRangeInfoMapByStrand, CException> {
    let mut infos = TRangeInfoMapByStrand::new();
    for it in &CSeq_loc_CI::new(loc, eEmpty_Skip, eOrder_Positional)?.m_Ranges {
        let info = s_get_range(it, scope)?;
        infos.entry(s_get_syn_handle(it.m_Id, syns, scope)?).or_default()[s_is_reverse(it) as usize].push(info);
    }
    infos.values_mut().flatten().for_each(|info| info.sort());
    Ok(infos)
}

#[derive(Clone, Copy)]
struct STopologyInfo {
    circular: bool,
    length: TSeqPos,
}

type TTopologyMap = BTreeMap<CSeq_id_Handle, STopologyInfo>;

/// `TOverlapFlags`: only `fOverlap_IgnoreTopology`, as a bool
fn s_get_topology(idh: &CSeq_id_Handle, topologies: &mut TTopologyMap, ignore_topology: bool, scope: Option<&CScope>) -> Result<STopologyInfo, CException> {
    if let Some(found) = topologies.get(idh) {
        return Ok(*found);
    }
    let mut info = STopologyInfo { circular: false, length: kInvalidSeqPos };
    if let Some(scope) = scope
        && let Some(bh) = scope.get_bioseq_handle(idh.get_seq_id())?
    {
        info.circular = !ignore_topology && bh.is_circular();
        info.length = bh.get_bioseq_length()?;
    }
    topologies.insert(idh.clone(), info);
    Ok(info)
}

/// Convert the seq-loc to TRangeInfos using extremes for each bioseq, strand and ordered set of ranges. The id map is used to
/// normalize ids.
fn s_seq_loc_to_total_ranges_info_map_by_strand(loc: &CSeq_loc, syns: &mut TSynMap, topologies: &mut TTopologyMap, ignore_topology: bool, scope: Option<&CScope>) -> Result<TRangeInfoMapByStrand, CException> {
    let mut infos = TRangeInfoMapByStrand::new();
    let it = CSeq_loc_CI::new(loc, eEmpty_Skip, eOrder_Biological)?;
    let Some(first) = it.m_Ranges.first() else { return Ok(infos) };

    let mut last_id = s_get_syn_handle(first.m_Id, syns, scope)?;
    let mut last_rg = TRangeInfo::get_empty();
    let mut last_reverse = s_is_reverse(first);
    // In case of circular bioseq allow to cross zero only once.
    let mut crossed_zero = false;

    let mut total_range = TRangeInfo::get_empty();
    for it in &it.m_Ranges {
        let id = s_get_syn_handle(it.m_Id, syns, scope)?;
        let mut rg = it.m_Range;
        let topo = s_get_topology(&id, topologies, ignore_topology, scope)?;
        let length = if topo.length != kInvalidSeqPos { topo.length } else { TRangeInfo::get_whole_to_open() };
        let reverse = s_is_reverse(it);
        let break_range = reverse != last_reverse || id != last_id;

        let mut bad_order = false;
        // Don't try to check the order if id or strand have just changed. Also don't check it for the first range.
        if !break_range && !last_rg.empty() {
            if reverse {
                if rg.get_from() > last_rg.get_from() {
                    bad_order = true;
                    if topo.circular {
                        if !crossed_zero {
                            total_range.set_from(0);
                        }
                        crossed_zero = true;
                    }
                }
            } else if rg.get_from() < last_rg.get_from() {
                bad_order = true;
                if topo.circular && !crossed_zero {
                    total_range.set_to_open(length);
                    crossed_zero = true;
                }
            }
        }
        if break_range || bad_order {
            // Push the next total range, start the new one
            infos.entry(last_id).or_default()[last_reverse as usize].push(total_range);
            total_range = TRangeInfo::get_empty();
            if crossed_zero {
                if reverse {
                    rg.set_to_open(length);
                } else {
                    rg.set_from(0);
                }
            }
            crossed_zero = false;
        }
        last_rg = rg;
        total_range.combine_with(&rg);
        last_id = id;
        last_reverse = reverse;
    }
    if !total_range.empty() {
        infos.entry(last_id).or_default()[last_reverse as usize].push(total_range);
    }
    infos.values_mut().flatten().for_each(|info| info.sort());
    Ok(infos)
}

fn s_get_uncovered_length_list(ranges1: &[TRangeInfo], ranges2: &[TRangeInfo]) -> i64 {
    let mut diff = 0i64;
    for rg_it1 in ranges1 {
        let mut rg = *rg_it1;
        for rg_it2 in ranges2 {
            if rg_it2.get_from() > rg.get_to() {
                break;
            }
            if !rg.intersecting_with(rg_it2) {
                continue;
            }
            if rg_it2.get_from() > rg.get_from() {
                diff += (rg_it2.get_from() - rg.get_from()) as i64;
            }
            if rg_it2.get_to() < rg.get_to() {
                rg.set_from(rg_it2.get_to_open());
            } else {
                rg = TRangeInfo::get_empty();
                break;
            }
        }
        if rg.is_whole() {
            return i64::MAX;
        }
        diff += rg.get_length() as i64;
    }
    diff
}

/// Calculate sum of all subranges from ranges1 not covered by ranges2.
fn s_get_uncovered_length(ranges1: &TRangeInfoMapByStrand, ranges2: &TRangeInfoMapByStrand) -> i64 {
    let mut diff = 0;
    for (id, it1) in ranges1 {
        // without the id in ranges2, nothing is covered
        for strand in 0..2 {
            let x = s_get_uncovered_length_list(&it1[strand], ranges2.get(id).map_or(&[], |it2| &it2[strand]));
            if x == i64::MAX {
                return x;
            }
            diff += x;
        }
    }
    diff
}

fn s_test_subset(loc1: &CSeq_loc, loc2: &CSeq_loc, scope: Option<&CScope>) -> Result<bool, CException> {
    let mut syns = TSynMap::new();
    let rm1 = s_seq_loc_to_range_info_map_by_strand(loc1, &mut syns, scope)?;
    let rm2 = s_seq_loc_to_range_info_map_by_strand(loc2, &mut syns, scope)?;
    for (id, id_it2) in &rm2 {
        // For each id from loc2 find an entry in loc1.
        let Some(id_it1) = rm1.get(id) else { return Ok(false) }; // unmatched id in loc2
        for strand in 0..2 {
            for it2 in &id_it2[strand] {
                let mut contained = false;
                for it1 in &id_it1[strand] {
                    // Already missed the range on loc2?
                    if it1.get_from() > it2.get_from() {
                        return Ok(false);
                    }
                    // found a containing range?
                    if it1.is_whole() || (it1.get_from() <= it2.get_from() && it1.get_to() >= it2.get_to()) {
                        contained = true;
                        break;
                    }
                }
                if !contained {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// Check intervals one by one
fn s_test_check_intervals(mut it1: &[SSeq_loc_CI_RangeInfo], mut it2: &[SSeq_loc_CI_RangeInfo], minus_strand: bool, scope: Option<&CScope>, single_id: bool) -> Result<bool, CException> {
    while let (Some(i1), Some(i2)) = (it1.first(), it2.first()) {
        if !single_id && !is_same_bioseq(i1.m_Id, i2.m_Id, scope)? {
            return Ok(false);
        }
        if !s_test_strands(i1.m_Strand.unwrap_or(eNa_strand_unknown), i2.m_Strand.unwrap_or(eNa_strand_unknown)) {
            return Ok(false);
        }
        // The last interval from loc2 may be shorter than the current interval from loc1
        let (differ, longer) = if minus_strand {
            (i1.m_Range.get_from() != i2.m_Range.get_from(), i1.m_Range.get_from() > i2.m_Range.get_from())
        } else {
            (i1.m_Range.get_to() != i2.m_Range.get_to(), i1.m_Range.get_to() < i2.m_Range.get_to())
        };
        if differ {
            return Ok(!longer && it2.len() == 1);
        }
        // Go to the next interval start
        it2 = &it2[1..];
        let Some(i2) = it2.first() else { break };
        it1 = &it1[1..];
        let Some(i1) = it1.first() else { return Ok(false) }; // loc1 has not enough intervals
        let same = if minus_strand { i1.m_Range.get_to() == i2.m_Range.get_to() } else { i1.m_Range.get_from() == i2.m_Range.get_from() };
        if !same {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Test for overlap using extremes rather than ranges (simple, contained). Used for multi-id, multi-strand and out-of-order
/// locations.
fn s_test_extremes(loc1: &CSeq_loc, loc2: &CSeq_loc, r#type: EOverlapType, syns: &mut TSynMap, topologies: &mut TTopologyMap, ignore_topology: bool, scope: Option<&CScope>) -> Result<i64, CException> {
    let ranges1 = s_seq_loc_to_total_ranges_info_map_by_strand(loc1, syns, topologies, ignore_topology, scope)?;
    let ranges2 = s_seq_loc_to_total_ranges_info_map_by_strand(loc2, syns, topologies, ignore_topology, scope)?;

    let mut overlap = false;
    for (id, id_it2) in &ranges2 {
        let Some(id_it1) = ranges1.get(id) else {
            if r#type == eOverlap_Contained {
                // loc2 has parts not contained in loc1
                return Ok(-1);
            }
            continue; // next id_it2
        };
        // Found the same id in loc1 - check ranges.
        for strand in 0..2 {
            for rg_it2 in &id_it2[strand] {
                let mut contained = false;
                for rg_it1 in &id_it1[strand] {
                    if !rg_it2.intersecting_with(rg_it1) {
                        // Ranges are sorted, we can stop as soon as we go beyond the right end of rg2.
                        if rg_it2.get_to() < rg_it1.get_from() {
                            break;
                        }
                        continue;
                    }
                    overlap = true;
                    if r#type == eOverlap_Contained {
                        if rg_it2.get_from() >= rg_it1.get_from() && rg_it2.get_to() <= rg_it1.get_to() {
                            contained = true;
                            break;
                        }
                    } else {
                        break; // found overlap, go to next range from loc2
                    }
                }
                if r#type == eOverlap_Contained {
                    if !contained {
                        return Ok(-1);
                    }
                } else if overlap {
                    break;
                }
            }
        }
    }

    // Now it's time to calculate quality of the overlap. Take into account that a single range from one location may
    // contain/overlap multiple ranges from another location.
    if r#type == eOverlap_Contained {
        // There should be no subranges in ranges2 not covered by ranges1.
        return Ok(s_get_uncovered_length(&ranges1, &ranges2));
    }
    Ok(if overlap { s_get_symmetric_difference(&ranges1, &ranges2) } else { -1 })
}

fn s_get_symmetric_difference(ranges1: &TRangeInfoMapByStrand, ranges2: &TRangeInfoMapByStrand) -> i64 {
    let diff1 = s_get_uncovered_length(ranges1, ranges2);
    let diff2 = s_get_uncovered_length(ranges2, ranges1);
    if diff1 == i64::MAX || diff2 == i64::MAX { i64::MAX } else { diff1 + diff2 }
}

fn s_test_interval(loc1: &CSeq_loc, loc2: &CSeq_loc, syns: &mut TSynMap, topologies: &mut TTopologyMap, ignore_topology: bool, scope: Option<&CScope>) -> Result<i64, CException> {
    let ranges1 = s_seq_loc_to_range_info_map_by_strand(loc1, syns, scope)?;
    let ranges2 = s_seq_loc_to_range_info_map_by_strand(loc2, syns, scope)?;
    let overlap = ranges1.iter().any(|(id, it1)| {
        ranges2.get(id).is_some_and(|it2| (0..2).any(|strand| it1[strand].iter().any(|rg1| it2[strand].iter().any(|rg2| rg1.intersecting_with(rg2)))))
    });
    if !overlap {
        return Ok(-1);
    }
    let ranges1 = s_seq_loc_to_total_ranges_info_map_by_strand(loc1, syns, topologies, ignore_topology, scope)?;
    let ranges2 = s_seq_loc_to_total_ranges_info_map_by_strand(loc2, syns, topologies, ignore_topology, scope)?;
    Ok(s_get_symmetric_difference(&ranges1, &ranges2))
}

/// `TestForOverlap64`, or with `ignore_topology` `TestForOverlapEx(.., fOverlap_IgnoreTopology)`: how much the locations
/// differ, or -1 if they don't overlap in this way.
pub fn test_for_overlap64(loc1: &CSeq_loc, loc2: &CSeq_loc, r#type: EOverlapType, mut circular_len: TSeqPos, scope: Option<&CScope>, ignore_topology: bool) -> Result<i64, CException> {
    if circular_len == 0 {
        circular_len = kInvalidSeqPos;
    }
    // Do not allow conflicting values.
    if circular_len != kInvalidSeqPos && ignore_topology {
        NCBI_THROW!(CObjmgrUtilException, eBadSequenceType, "Circular length can not be combined with no-topology flag.");
    }
    let ids = loc1.get_id().zip(loc2.get_id());
    let mut syns = TSynMap::new();
    let mut topologies = TTopologyMap::new();
    let single_seq = ids.is_some();
    if let Some((id1, id2)) = ids {
        if !is_same_bioseq(id1, id2, scope)? {
            return Ok(-1);
        }
        // Use known id and topology if there's just one sequence.
        let idh1 = CSeq_id_Handle::get_handle(id1);
        syns.insert(idh1.clone(), idh1.clone());
        syns.insert(CSeq_id_Handle::get_handle(id2), idh1.clone());
        if circular_len != kInvalidSeqPos {
            topologies.insert(idh1, STopologyInfo { circular: true, length: circular_len });
        }
    } else if circular_len != kInvalidSeqPos && r#type != eOverlap_Subset {
        // Multi-id locations - no circular_len allowed
        NCBI_THROW!(CObjmgrUtilException, eBadLocation, "Circular bioseq length can not be specified for multi-bioseq locations.");
    }

    // Shortcut - if strands do not intersect, don't even look at the ranges.
    let strand1 = get_strand(loc1, None)?;
    let strand2 = get_strand(loc2, None)?;
    // For multi-seq strand is unknown rather than other - can not use this test.
    if !s_test_strands(strand1, strand2) && single_seq && strand1 != eNa_strand_other && strand2 != eNa_strand_other {
        // singular but incompatible strands
        return Ok(-1);
    }

    let (ploc1, ploc2) = if matches!(r#type, eOverlap_Contains | eOverlap_SubsetRev | eOverlap_CheckIntRev) { (loc2, loc1) } else { (loc1, loc2) };
    match r#type {
        eOverlap_Simple => s_test_extremes(loc1, loc2, eOverlap_Simple, &mut syns, &mut topologies, ignore_topology, scope),
        eOverlap_Contains | eOverlap_Contained => s_test_extremes(ploc1, ploc2, eOverlap_Contained, &mut syns, &mut topologies, ignore_topology, scope),
        eOverlap_SubsetRev | eOverlap_Subset => {
            if !s_test_subset(ploc1, ploc2, scope)? {
                return Ok(-1);
            }
            Ok(get_coverage(ploc1, scope)? as i64 - get_coverage(ploc2, scope)? as i64)
        }
        eOverlap_CheckIntRev | eOverlap_CheckIntervals => {
            // Check intervals' boundaries.
            let it1 = CSeq_loc_CI::new(ploc1, eEmpty_Skip, eOrder_Biological)?.m_Ranges;
            let it2 = CSeq_loc_CI::new(ploc2, eEmpty_Skip, eOrder_Biological)?.m_Ranges;
            let Some(first2) = it2.first() else { return Ok(-1) };
            let loc2start = first2.m_Range.get_from();
            let loc2end = first2.m_Range.get_to();
            let loc2rev = first2.m_Strand == Some(eNa_strand_minus);
            for (i, x) in it1.iter().enumerate() {
                // If there are multiple ids per seq-loc, check each pair.
                if !single_seq && !is_same_bioseq(x.m_Id, first2.m_Id, scope)? {
                    continue;
                }
                // Find the first range in loc1 containing the first range of loc2. s_test_check_intervals will do the rest.
                if x.m_Range.get_from() <= loc2start && x.m_Range.get_to() >= loc2end && s_test_check_intervals(&it1[i..], &it2, loc2rev, scope, single_seq)? {
                    // GetLength adds up all strands/seqs, but for this overlap type it's ok.
                    return Ok(get_length(ploc1, scope)? as i64 - get_length(ploc2, scope)? as i64);
                }
            }
            Ok(-1)
        }
        eOverlap_Interval => s_test_interval(loc1, loc2, &mut syns, &mut topologies, ignore_topology, scope),
    }
}

struct CDefaultSynonymMapper<'a> {
    m_SynMap: TSynMap,
    m_Scope: Option<&'a CScope>,
}

impl ISynonymMapper for CDefaultSynonymMapper<'_> {
    fn get_best_synonym(&mut self, id: &CSeq_id) -> Result<CSeq_id_Handle, CException> {
        let idh = CSeq_id_Handle::get_handle(id);
        let Some(scope) = self.m_Scope.filter(|_| !matches!(id, CSeq_id::e_not_set)) else { return Ok(idh) };
        if let Some(id_syn) = self.m_SynMap.get(&idh) {
            return Ok(id_syn.clone());
        }
        let mut best = None;
        let mut best_rank = CSeq_id::kMaxScore;
        let syn_set = deref(scope.get_synonyms(id)?)?;
        for syn_it in &syn_set {
            let rank = syn_it.best_rank_score();
            if rank < best_rank {
                best = Some(syn_it);
                best_rank = rank;
            }
        }
        // Without a best one, the synonyms set was empty
        let best = best.map_or_else(|| idh.clone(), CSeq_id_Handle::get_handle);
        self.m_SynMap.insert(idh, best.clone());
        Ok(best)
    }
}

/// `Seq_loc_Add`: add two seq-locs
pub fn seq_loc_add(loc1: &CSeq_loc, loc2: &CSeq_loc, flags: TOpFlags, scope: Option<&CScope>) -> Result<CSeq_loc, CException> {
    loc1.add_with(loc2, flags, &mut CDefaultSynonymMapper { m_SynMap: TSynMap::new(), m_Scope: scope })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn loc(ranges: &[(u32, u32)], strand: ENa_strand) -> CSeq_loc {
        let id = CSeq_id::e_Local(CObject_id::e_Str(b"x".to_vec()));
        CSeq_loc::e_Mix(CSeq_loc_mix(ranges.iter().map(|r| CSeq_loc::from_interval(&id, r.0, r.1, strand)).collect()))
    }

    #[test]
    fn overlap() {
        let test = |a: &CSeq_loc, b: &CSeq_loc, t| test_for_overlap64(a, b, t, kInvalidSeqPos, None, false).ok();
        let exons = loc(&[(10, 19), (30, 39), (50, 59)], eNa_strand_plus);
        let cds = loc(&[(15, 19), (30, 34)], eNa_strand_plus);
        assert_eq!(test(&exons, &cds, eOverlap_CheckIntervals), Some(20));
        assert_eq!(test(&exons, &cds, eOverlap_Subset), Some(20));
        assert_eq!(test(&cds, &exons, eOverlap_SubsetRev), Some(20));
        assert_eq!(test(&exons, &cds, eOverlap_Contained), Some(30));
        assert_eq!(test(&exons, &loc(&[(15, 18), (30, 34)], eNa_strand_plus), eOverlap_CheckIntervals), Some(-1));
        assert_eq!(test(&exons, &loc(&[(15, 19)], eNa_strand_minus), eOverlap_Simple), Some(-1));
        assert_eq!(compare(&exons, &cds, None).ok(), Some(eContains));
        assert_eq!(compare(&cds, &loc(&[(18, 22)], eNa_strand_plus), None).ok(), Some(eOverlap));
    }
}
