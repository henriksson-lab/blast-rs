//! objmgr/util/seq_align_util: `RemapAlignToLoc`. Left out is `GetProductString`.
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq::seq_align_mapper_base::map_align;
use crate::objects::seq::seq_loc_mapper_base::{CAnnotMapperException, CSeq_loc_Mapper_Base};
use crate::objects::seqalign::CSeq_align;
use crate::objects::seqloc::*;

/// Remap seq-align row to the seq-loc: the alignment has positions relative to the location, and gets those
/// of its sequence. The original also takes a scope, which BLAST doesn't give, and other locations than an
/// interval.
pub fn remap_align_to_loc(align: &CSeq_align, row: usize, loc: &CSeq_loc) -> Result<CSeq_align, CException> {
    let int = match loc {
        CSeq_loc::e_Whole(_) => return Ok(align.clone()),
        CSeq_loc::e_Int(int) => int,
        _ if loc.get_id().is_none() => NCBI_THROW!(CAnnotMapperException, eBadLocation, "Location with multiple ids can not be used to remap seq-aligns."),
        _ => NCBI_THROW!(CAnnotMapperException, eBadLocation, "Only the remapping of seq-aligns to an interval is translated"),
    };
    // Create source seq-loc
    let strand = int.strand.unwrap_or(eNa_strand_unknown);
    let src_loc = CSeq_interval { id: int.id.clone(), from: 0, to: int.get_length().wrapping_sub(1), strand: if strand != eNa_strand_unknown { Some(strand) } else { None }, ..Default::default() };
    let mut mapper = CSeq_loc_Mapper_Base::new(&src_loc, int);
    map_align(align, row, &mut mapper)
}
