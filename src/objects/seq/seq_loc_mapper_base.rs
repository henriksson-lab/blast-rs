//! objects/seq/seq_loc_mapper_base: maps alignments from one location to another.
//!
//! Only the two ways that BLAST uses it are here: alignments, from an interval to another one of the same
//! length and strand, without a scope; and locations, from a whole sequence to a part of it, for the DUST filter.
//! There is one `CMappingRange` then, whose types of sequences are unknown or the same. Left out are frames,
//! fuzz, widths, graphs, features, sequence maps, and locations of which a part can't be mapped. Also left out is that ids which match without being equal (as an accession without version) would
//! count as the same sequence: BLAST has the ids of an alignment and of the location from the same source.
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqloc::seq_loc::*;
use crate::objects::seqloc::*;
use crate::objects::TSeqPos;
use std::collections::BTreeMap;

/// Seq-loc and seq-align mapper exceptions
pub struct CAnnotMapperException;
impl CAnnotMapperException {
    /// Attempt to map from/to invalid seq-loc
    pub const eBadLocation: i32 = 0;
    /// Error in feature data
    pub const eBadFeature: i32 = 1;
    /// Attempt to map invalid alignment
    pub const eBadAlignment: i32 = 2;
    pub const eBadSeqMap: i32 = 3;
    /// Object can not be mapped
    pub const eCanNotMap: i32 = 4;
    /// Other errors
    pub const eOtherError: i32 = 5;
}

/// `CSeq_loc_Mapper_Base::ESeqType`: Sequence type - to recalculate coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESeqType {
    eSeq_unknown,
    eSeq_nuc,
    eSeq_prot,
}
pub use ESeqType::*;

/// Mapping source and destination: an interval of the source, and where it begins in the destination.
/// All coordinates are those of nucleotides if the type of a sequence is known to be protein.
pub struct CMappingRange {
    pub m_Src_id_Handle: CSeq_id_Handle,
    pub m_Src_from: TSeqPos,
    pub m_Src_to: TSeqPos,
    pub m_Src_strand: ENa_strand,
    pub m_Dst_id_Handle: CSeq_id_Handle,
    pub m_Dst_from: TSeqPos,
    pub m_Dst_strand: ENa_strand,
    pub m_Reverse: bool,
}

impl CMappingRange {
    fn new(src_id: CSeq_id_Handle, src_from: TSeqPos, src_length: TSeqPos, src_strand: ENa_strand, dst_id: CSeq_id_Handle, dst_from: TSeqPos, dst_strand: ENa_strand) -> Self {
        CMappingRange {
            m_Src_id_Handle: src_id,
            m_Src_from: src_from,
            m_Src_to: src_from.wrapping_add(src_length).wrapping_sub(1),
            m_Src_strand: src_strand,
            m_Dst_id_Handle: dst_id,
            m_Dst_from: dst_from,
            m_Dst_strand: dst_strand,
            m_Reverse: !same_orientation(src_strand, dst_strand),
        }
    }

    /// Check if the interval can be mapped (the check of the strand isn't on)
    pub fn can_map(&self, from: TSeqPos, to: TSeqPos) -> bool {
        from <= self.m_Src_to && to >= self.m_Src_from
    }

    /// Map single point
    fn map_pos(&self, pos: TSeqPos) -> TSeqPos {
        debug_assert!(pos >= self.m_Src_from && pos <= self.m_Src_to);
        if !self.m_Reverse { self.m_Dst_from.wrapping_add(pos).wrapping_sub(self.m_Src_from) } else { self.m_Dst_from.wrapping_add(self.m_Src_to).wrapping_sub(pos) }
    }

    /// Map an interval; returns where it begins.
    pub fn map_range_from(&self, from: TSeqPos, to: TSeqPos) -> TSeqPos {
        let from = from.max(self.m_Src_from);
        let to = to.min(self.m_Src_to);
        self.map_pos(if !self.m_Reverse { from } else { to })
    }

    /// Map the strand. `None` if the mapped strand is to be left unset.
    pub fn map_strand(&self, is_set_strand: bool, src: ENa_strand) -> Option<ENa_strand> {
        if self.m_Reverse {
            Some(reverse(src))
        } else if is_set_strand {
            Some(src)
        } else if self.m_Dst_strand != eNa_strand_unknown {
            Some(self.m_Dst_strand)
        } else {
            None
        }
    }
}

/// `CSeq_loc_Mapper_Base`: class for mapping Seq-aligns from one location to another
pub struct CSeq_loc_Mapper_Base {
    m_SeqTypes: BTreeMap<CSeq_id_Handle, ESeqType>,
    /// `m_Mappings`: none if the locations have no length
    pub m_Mapping: Option<CMappingRange>,
}

impl CSeq_loc_Mapper_Base {
    /// Mapping through a pair of locations, `x_InitializeLocs`
    pub fn new(source: &CSeq_interval, target: &CSeq_interval) -> Self {
        debug_assert!(source.get_length() == target.get_length());
        let length = source.get_length();
        let mut r = CSeq_loc_Mapper_Base { m_SeqTypes: BTreeMap::new(), m_Mapping: None };
        if length != 0 {
            r.m_Mapping = Some(CMappingRange::new(
                CSeq_id_Handle::get_handle(&source.id),
                source.from,
                length,
                source.strand.unwrap_or(eNa_strand_unknown),
                CSeq_id_Handle::get_handle(&target.id),
                target.from,
                target.strand.unwrap_or(eNa_strand_unknown),
            ));
        }
        r
    }

    /// `x_InitializeLocs` for a whole sequence of `length` residues, and a target which may be shorter: residue 0
    /// is mapped to where the target begins.
    pub fn from_whole(source: &CSeq_id, length: TSeqPos, target: &CSeq_loc) -> Result<Self, CException> {
        let src_id = CSeq_id_Handle::get_handle(source);
        let mapping = match target {
            CSeq_loc::e_Whole(id) => CMappingRange::new(src_id, 0, length, eNa_strand_unknown, CSeq_id_Handle::get_handle(id), 0, eNa_strand_unknown),
            CSeq_loc::e_Int(int) => {
                CMappingRange::new(src_id, 0, int.get_length(), eNa_strand_unknown, CSeq_id_Handle::get_handle(&int.id), int.from, int.strand.unwrap_or(eNa_strand_unknown))
            }
            CSeq_loc::e_Pnt(pnt) => CMappingRange::new(src_id, 0, 1, eNa_strand_unknown, CSeq_id_Handle::get_handle(&pnt.id), pnt.point, pnt.strand.unwrap_or(eNa_strand_unknown)),
            _ => NCBI_THROW!(CAnnotMapperException, eBadLocation, "Mapping to a location of several parts is not translated"),
        };
        Ok(CSeq_loc_Mapper_Base { m_SeqTypes: BTreeMap::new(), m_Mapping: Some(mapping) })
    }

    /// Map seq-loc
    pub fn map(&self, src_loc: &CSeq_loc) -> Result<CSeq_loc, CException> {
        let mut dst = vec![];
        for it in &CSeq_loc_CI::new(src_loc, eEmpty_Allow, eOrder_Biological)?.m_Ranges {
            let (from, to) = (it.m_Range.get_from(), it.m_Range.get_to());
            let cvt = match &self.m_Mapping {
                Some(cvt) if from >= cvt.m_Src_from && from <= to && to <= cvt.m_Src_to && it.m_Fuzz == (None, None) && CSeq_id_Handle::get_handle(it.m_Id) == cvt.m_Src_id_Handle => cvt,
                _ => NCBI_THROW!(CAnnotMapperException, eCanNotMap, "Mapping of a location outside of the source is not translated"),
            };
            dst.push(Self::x_range_to_seq_loc(
                &cvt.m_Dst_id_Handle,
                cvt.map_range_from(from, to),
                to - from,
                cvt.map_strand(it.m_Strand.is_some(), it.m_Strand.unwrap_or(eNa_strand_unknown)),
            ));
        }
        // x_OptimizeSeq_loc
        Ok(match dst.len() {
            0 => CSeq_loc::e_Null(Default::default()),
            1 => dst.pop().unwrap(),
            _ if dst.iter().all(|x| matches!(x, CSeq_loc::e_Int(_))) => {
                CSeq_loc::e_Packed_int(CPacked_seqint(dst.into_iter().filter_map(|x| if let CSeq_loc::e_Int(x) = x { Some(x) } else { None }).collect()))
            }
            _ => CSeq_loc::e_Mix(CSeq_loc_mix(dst)),
        })
    }

    fn x_range_to_seq_loc(idh: &CSeq_id_Handle, from: TSeqPos, last: TSeqPos, strand: Option<ENa_strand>) -> CSeq_loc {
        let id = idh.get_seq_id().clone();
        if last == 0 {
            // point
            CSeq_loc::e_Pnt(CSeq_point { id, point: from, strand, ..Default::default() }.into())
        } else {
            // interval
            CSeq_loc::e_Int(CSeq_interval { id, from, to: from + last, strand, ..Default::default() })
        }
    }

    /// Get sequence type for the given id: known only if it was found from an alignment
    pub fn get_seq_type_by_id(&self, idh: &CSeq_id_Handle) -> ESeqType {
        self.m_SeqTypes.get(idh).copied().unwrap_or(eSeq_unknown)
    }

    /// Set sequence type for the given id
    pub fn set_seq_type_by_id(&mut self, idh: &CSeq_id_Handle, seqtype: ESeqType) -> Result<(), CException> {
        // Do not store unknown types
        if seqtype == eSeq_unknown {
            return Ok(());
        }
        if let Some(known) = self.m_SeqTypes.get(idh) {
            if *known != seqtype {
                NCBI_THROW!(CAnnotMapperException, eOtherError, "Attempt to modify a known sequence type.");
            }
            return Ok(());
        }
        self.m_SeqTypes.insert(idh.clone(), seqtype);
        Ok(())
    }

    /// When a sequence turns out to be a protein, adjust all known mappings, which were made for unknown
    /// types: the coordinates become those of nucleotides.
    pub fn x_adjust_seq_types_to_prot(&mut self, idh: &CSeq_id_Handle) -> Result<(), CException> {
        // The function should never be called when there are ranges with different sequence types.
        let Some(mrg) = self.m_Mapping.take_if(|mrg| mrg.m_Src_id_Handle == *idh) else {
            // Ignore ids which don't participate in this mapper.
            return Ok(());
        };
        if self.get_seq_type_by_id(&mrg.m_Src_id_Handle) != eSeq_unknown {
            NCBI_THROW!(CAnnotMapperException, eOtherError, "Can not adjust sequence types to protein.");
        }
        self.set_seq_type_by_id(&mrg.m_Src_id_Handle, eSeq_prot)?;
        let times3 = |pos: TSeqPos| if pos != TSeqPos::MAX { pos.wrapping_mul(3) } else { pos };
        let len = times3(mrg.m_Src_to.wrapping_sub(mrg.m_Src_from).wrapping_add(1));
        self.m_Mapping = Some(CMappingRange::new(mrg.m_Src_id_Handle, times3(mrg.m_Src_from), len, mrg.m_Src_strand, mrg.m_Dst_id_Handle, times3(mrg.m_Dst_from), mrg.m_Dst_strand));
        Ok(())
    }
}
