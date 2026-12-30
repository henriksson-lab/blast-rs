//! objects/seq/seq_align_mapper_base: maps one row of an alignment, with the location mapper.
//!
//! Left out are packed, spliced and sparse alignments, which BLAST doesn't map. As the location mapper
//! has a single range, a row always has one id after mapping, so there is no division of a dense-seg.
use std::sync::Arc;
use super::seq_loc_mapper_base::*;
use crate::NCBI_THROW;
use crate::corelib::ncbidiag::{eDiag_Warning, err_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;
use crate::objects::general::CInt_fuzz;
use crate::objects::seq::seq_id_handle::CSeq_id_Handle;
use crate::objects::seqalign::*;
use crate::objects::seqloc::*;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;
/// `NCBI_USE_ERRCODE_X`
const Objects_SeqAlignMap: i32 = 1304;

/// Structure to represent a single row in an alignment segment
#[derive(Clone)]
struct SAlignment_Row {
    m_Id: Option<CSeq_id_Handle>,
    /// kInvalidSeqPos means gap
    m_Start: TSeqPos,
    m_IsSetStrand: bool,
    m_Strand: ENa_strand,
}

impl Default for SAlignment_Row {
    fn default() -> Self {
        SAlignment_Row { m_Id: None, m_Start: kInvalidSeqPos, m_IsSetStrand: false, m_Strand: eNa_strand_unknown }
    }
}

impl SAlignment_Row {
    /// Return segment start or -1
    fn get_seg_start(&self) -> i32 {
        if self.m_Start != kInvalidSeqPos { self.m_Start as i32 } else { -1 }
    }

    fn id(&self) -> &CSeq_id_Handle {
        self.m_Id.as_ref().expect("the id of a row")
    }
}

/// Structure to represent an alignment segment
struct SAlignment_Segment {
    m_Len: i32,
    m_Rows: Vec<SAlignment_Row>,
    m_HaveStrands: bool,
    m_Scores: Vec<CScore>,
}

impl SAlignment_Segment {
    fn new(len: i32, dim: usize) -> Self {
        SAlignment_Segment { m_Len: len, m_Rows: vec![SAlignment_Row::default(); dim], m_HaveStrands: false, m_Scores: vec![] }
    }

    fn add_row(&mut self, idx: usize, id: &CSeq_id, start: i32, is_set_strand: bool, strand: ENa_strand) {
        self.m_Rows[idx] = SAlignment_Row {
            m_Id: Some(CSeq_id_Handle::get_handle(id)),
            m_Start: if start < 0 { kInvalidSeqPos } else { start as TSeqPos },
            m_IsSetStrand: is_set_strand,
            m_Strand: strand,
        };
        self.m_HaveStrands = self.m_HaveStrands || is_set_strand;
    }
}

/// Class used to map seq-alignments
pub struct CSeq_align_Mapper_Base<'a> {
    m_LocMapper: &'a mut CSeq_loc_Mapper_Base,
    m_OrigAlign: &'a CSeq_align,
    /// Alignment-level flag - strands are set at least for some rows
    m_HaveStrands: bool,
    /// Alignment dimension (number of rows)
    m_Dim: usize,
    /// Flag indicating if scores are still valid after mapping
    m_ScoresInvalidated: bool,
    /// Global align scores
    m_AlignScores: Vec<CScore>,
    /// Seg-align scores
    m_SegsScores: Vec<CScore>,
    m_Segs: Vec<SAlignment_Segment>,
    /// The mapped sub-alignments; none for those that couldn't be mapped
    m_SubAligns: Vec<Option<CSeq_align>>,
}

/// Maps the row of an alignment: `CSeq_loc_Mapper_Base::Map(align, row)`
pub fn map_align(align: &CSeq_align, row: usize, loc_mapper: &mut CSeq_loc_Mapper_Base) -> Result<CSeq_align, CException> {
    let mut aln_mapper = CSeq_align_Mapper_Base::new(align, loc_mapper, row)?;
    aln_mapper.convert(row);
    aln_mapper.get_dst_align()
}

impl<'a> CSeq_align_Mapper_Base<'a> {
    fn new(align: &'a CSeq_align, loc_mapper: &'a mut CSeq_loc_Mapper_Base, row: usize) -> Result<Self, CException> {
        let mut r = CSeq_align_Mapper_Base {
            m_LocMapper: loc_mapper,
            m_OrigAlign: align,
            m_HaveStrands: false,
            m_Dim: 0,
            m_ScoresInvalidated: false,
            m_AlignScores: align.score.clone().unwrap_or_default(),
            m_SegsScores: vec![],
            m_Segs: vec![],
            m_SubAligns: vec![],
        };
        match &align.segs {
            CSeq_align_C_Segs::e_Dendiag(diags) => r.x_init_dendiag(diags)?,
            CSeq_align_C_Segs::e_Denseg(denseg) => r.x_init_denseg(denseg)?,
            CSeq_align_C_Segs::e_Std(sseg) => r.x_init_std(sseg)?,
            CSeq_align_C_Segs::e_Disc(align_set) => r.x_init_disc(align_set, row)?,
            _ => NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Packed, spliced and sparse alignments are not translated"),
        }
        Ok(r)
    }

    /// The parts of the original run in turn over all sub-alignments: creation, conversion, and result.
    fn x_init_disc(&mut self, align_set: &CSeq_align_set, row: usize) -> Result<(), CException> {
        let mut segs = vec![];
        for align in align_set.iter() {
            let mut sub = CSeq_align_Mapper_Base::new(align, self.m_LocMapper, row)?;
            sub.x_take(&mut segs);
        }
        for (align, parts) in align_set.iter().zip(segs) {
            let mut sub = parts.with(align, self.m_LocMapper);
            sub.convert(row);
            let invalidated = sub.m_ScoresInvalidated;
            let mapped = match sub.get_dst_align() {
                Ok(mapped) => Some(mapped),
                // Skip invalid sub-alignments.
                Err(e) if e.is_a("CAnnotMapperException") => None,
                Err(e) => return Err(e),
            };
            self.m_SubAligns.push(mapped);
            if invalidated {
                self.x_invalidate_scores();
            }
        }
        Ok(())
    }

    fn x_take(&mut self, to: &mut Vec<SParts>) {
        to.push(SParts {
            m_HaveStrands: self.m_HaveStrands,
            m_Dim: self.m_Dim,
            m_ScoresInvalidated: self.m_ScoresInvalidated,
            m_AlignScores: std::mem::take(&mut self.m_AlignScores),
            m_SegsScores: std::mem::take(&mut self.m_SegsScores),
            m_Segs: std::mem::take(&mut self.m_Segs),
            m_SubAligns: std::mem::take(&mut self.m_SubAligns),
        });
    }

    fn x_init_dendiag(&mut self, diags: &[Arc<CDense_diag>]) -> Result<(), CException> {
        for diag in diags {
            let mut dim = diag.get_dim() as usize;
            if dim != diag.ids.len() {
                err_post_x(Objects_SeqAlignMap, 1, eDiag_Warning, b"Invalid 'ids' size in dendiag");
                dim = dim.min(diag.ids.len());
            }
            if dim != diag.starts.len() {
                err_post_x(Objects_SeqAlignMap, 2, eDiag_Warning, b"Invalid 'starts' size in dendiag");
                dim = dim.min(diag.starts.len());
            }
            self.m_HaveStrands = diag.strands.is_some();
            if let Some(strands) = &diag.strands
                && dim != strands.len()
            {
                err_post_x(Objects_SeqAlignMap, 3, eDiag_Warning, b"Invalid 'strands' size in dendiag");
                dim = dim.min(strands.len());
            }
            self.m_Dim = dim.max(self.m_Dim);
            let mut have_prot = false;
            let mut have_nuc = false;
            let mut seg = SAlignment_Segment::new(diag.len as i32, dim);
            seg.m_Scores = diag.scores.clone().unwrap_or_default();
            for row in 0..dim {
                let strand = diag.strands.as_ref().map_or(eNa_strand_unknown, |s| s[row]);
                let row_id = &diag.ids[row];
                let mut row_start = diag.starts[row] as i32;
                // Adjust coordinates to nucs.
                if self.m_LocMapper.get_seq_type_by_id(&CSeq_id_Handle::get_handle(row_id)) == eSeq_prot {
                    if !have_prot {
                        // Adjust segment length only once!
                        have_prot = true;
                        seg.m_Len *= 3;
                    }
                    row_start *= 3;
                } else {
                    have_nuc = true;
                }
                seg.add_row(row, row_id, row_start, self.m_HaveStrands, strand);
            }
            if have_prot && have_nuc {
                NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Dense-diags with mixed sequence types are not supported");
            }
            self.m_Segs.push(seg);
        }
        Ok(())
    }

    fn x_init_denseg(&mut self, denseg: &CDense_seg) -> Result<(), CException> {
        self.m_Dim = denseg.get_dim() as usize;
        let mut numseg = denseg.numseg as usize;
        // claimed dimension may not be accurate
        if numseg != denseg.lens.len() {
            err_post_x(Objects_SeqAlignMap, 4, eDiag_Warning, b"Invalid 'lens' size in denseg");
            numseg = numseg.min(denseg.lens.len());
        }
        if self.m_Dim != denseg.ids.len() {
            err_post_x(Objects_SeqAlignMap, 5, eDiag_Warning, b"Invalid 'ids' size in denseg");
            self.m_Dim = self.m_Dim.min(denseg.ids.len());
        }
        if self.m_Dim * numseg != denseg.starts.len() {
            err_post_x(Objects_SeqAlignMap, 6, eDiag_Warning, b"Invalid 'starts' size in denseg");
            self.m_Dim = (self.m_Dim * numseg).min(denseg.starts.len()) / numseg;
        }
        self.m_HaveStrands = denseg.strands.is_some();
        if let Some(strands) = &denseg.strands
            && self.m_Dim * numseg != strands.len()
        {
            err_post_x(Objects_SeqAlignMap, 7, eDiag_Warning, b"Invalid 'strands' size in denseg");
            self.m_Dim = (self.m_Dim * numseg).min(strands.len()) / numseg;
        }
        self.m_SegsScores = denseg.scores.clone().unwrap_or_default();

        let handles: Vec<_> = denseg.ids[..self.m_Dim].iter().map(CSeq_id_Handle::get_handle).collect();
        let types: Vec<_> = handles.iter().map(|idh| self.m_LocMapper.get_seq_type_by_id(idh)).collect();
        let have_nuc = types.contains(&eSeq_nuc);
        let have_prot = types.contains(&eSeq_prot);
        if have_prot && have_nuc {
            NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Dense-segs with mixed sequence types are not supported");
        }
        if have_nuc || have_prot {
            // Some types are known, others are not: all are the same then
            for (idh, _) in handles.iter().zip(&types).filter(|(_, t)| **t == eSeq_unknown) {
                self.m_LocMapper.set_seq_type_by_id(idh, if have_nuc { eSeq_nuc } else { eSeq_prot })?;
            }
        }
        let width = if have_prot { 3 } else { 1 };
        for seg in 0..numseg {
            let mut alnseg = SAlignment_Segment::new(denseg.lens[seg] as i32 * width, self.m_Dim);
            for row in 0..self.m_Dim {
                let at = seg * self.m_Dim + row;
                let strand = denseg.strands.as_ref().map_or(eNa_strand_unknown, |s| s[at]);
                alnseg.add_row(row, &denseg.ids[row], denseg.starts[at] * width, self.m_HaveStrands, strand);
            }
            self.m_Segs.push(alnseg);
        }
        Ok(())
    }

    fn x_init_std(&mut self, sseg: &[Arc<CStd_seg>]) -> Result<(), CException> {
        let mut seglens: Vec<i32> = Vec::with_capacity(sseg.len());
        // Two different lengths are allowed - for nucs and prots.
        for std in sseg {
            let mut minlen = 0;
            let mut maxlen = 0;
            for loc in &std.loc {
                let len = loc.get_total_range()?.get_length() as i32;
                if len == 0 || matches!(loc, CSeq_loc::e_Whole(_)) {
                    continue; // ignore unknown lengths
                }
                if loc.get_id().is_none() {
                    // Mixed ids in the same row?
                    NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Locations with mixed seq-ids are not supported in std-seg alignments");
                }
                if minlen == 0 || len == minlen {
                    minlen = len;
                } else if maxlen == 0 || len == maxlen {
                    maxlen = len;
                    if minlen > maxlen {
                        std::mem::swap(&mut minlen, &mut maxlen);
                    }
                } else {
                    // Both lengths are already set and here's the third one
                    NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Rows of the same std-seg have different lengths");
                }
            }
            // Two different lengths found - the shorter one is a protein's
            if minlen != 0 && maxlen != 0 {
                if minlen * 3 != maxlen {
                    NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Inconsistent seq-loc lengths in std-seg rows");
                }
                // Set sequence types
                for loc in &std.loc {
                    let len = loc.get_total_range()?.get_length() as i32;
                    if len == 0 || matches!(loc, CSeq_loc::e_Whole(_)) {
                        continue;
                    }
                    let newtype = if len == minlen { eSeq_prot } else { eSeq_nuc };
                    let idh = CSeq_id_Handle::get_handle(loc.get_id().expect("checked above"));
                    let seqtype = self.m_LocMapper.get_seq_type_by_id(&idh);
                    if seqtype != eSeq_unknown {
                        if seqtype != newtype {
                            NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Segment lengths in std-seg alignment are inconsistent with sequence types");
                        }
                    } else {
                        if newtype == eSeq_prot {
                            // Try to change all types to protein
                            self.m_LocMapper.x_adjust_seq_types_to_prot(&idh)?;
                        }
                        self.m_LocMapper.set_seq_type_by_id(&idh, newtype)?;
                    }
                }
            }
            // -1 indicates unknown sequence type or equal lengths for all rows. We need to know this when
            // calculating real segment length below.
            seglens.push(if maxlen == 0 { -1 } else { maxlen });
        }

        // Now, when at least some sequence types may be known, try to parse the alignment.
        for (stdseg, mut seg_len) in sseg.iter().zip(seglens) {
            let mut dim = stdseg.get_dim() as usize;
            if let Some(ids) = &stdseg.ids
                && dim != ids.len()
            {
                err_post_x(Objects_SeqAlignMap, 8, eDiag_Warning, b"Invalid 'ids' size in std-seg");
                dim = dim.min(ids.len());
            }
            let mut seg = SAlignment_Segment::new(seg_len, dim);
            seg.m_Scores = stdseg.scores.clone().unwrap_or_default();
            for (row_idx, loc) in stdseg.loc.iter().enumerate() {
                if row_idx >= dim {
                    err_post_x(Objects_SeqAlignMap, 9, eDiag_Warning, b"Invalid number of rows in std-seg");
                    dim = row_idx + 1;
                    seg.m_Rows.resize(dim, SAlignment_Row::default());
                }
                let Some(id) = loc.get_id() else {
                    // All supported location types must have a single id.
                    NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Missing or multiple seq-ids in std-seg alignment");
                };
                let width = if self.m_LocMapper.get_seq_type_by_id(&CSeq_id_Handle::get_handle(id)) == eSeq_prot { 3 } else { 1 };
                let range = loc.get_total_range()?;
                let mut start = range.get_from().wrapping_mul(width) as i32;
                let mut len = range.get_length().wrapping_mul(width) as i32;
                let mut have_strand = false;
                match loc {
                    CSeq_loc::e_Empty(_) => start = kInvalidSeqPos as i32,
                    CSeq_loc::e_Whole(_) => {
                        start = 0;
                        len = 0; // Set length to 0 - it's unknown.
                    }
                    CSeq_loc::e_Int(int) => have_strand = int.strand.is_some(),
                    CSeq_loc::e_Pnt(pnt) => have_strand = pnt.strand.is_some(),
                    _ => NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Unsupported seq-loc type in std-seg alignment"),
                }
                let mut strand = eNa_strand_unknown;
                if have_strand {
                    self.m_HaveStrands = true;
                    strand = loc.get_strand()?;
                }
                if len > 0 && len != seg_len {
                    if seg_len == -1 && seg.m_Len == -1 {
                        // Segment length may be still unknown (-1) if there were no different ones
                        seg_len = len;
                        seg.m_Len = len;
                    } else {
                        // Length already set and is different from the current one
                        NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Rows have different lengths in std-seg");
                    }
                }
                seg.add_row(row_idx, id, start, self.m_HaveStrands, strand);
            }
            self.m_Dim = dim.max(self.m_Dim);
            self.m_Segs.push(seg);
        }
        Ok(())
    }

    /// Mapping of a single row through the location mapper. The sub-alignments were converted already.
    fn convert(&mut self, row: usize) {
        for seg in std::mem::take(&mut self.m_Segs) {
            if seg.m_Rows.len() <= row {
                // No such row in the current segment
                self.m_Segs.push(seg);
            } else {
                self.x_convert_segment(seg, row);
            }
        }
    }

    /// Convert one row of a segment. New segments are added to `m_Segs`, as the segment may need to be split
    /// where only a part of it can be mapped.
    fn x_convert_segment(&mut self, mut seg: SAlignment_Segment, row: usize) {
        let aln_row = seg.m_Rows[row].clone();
        let Some(mapping) = self.m_LocMapper.m_Mapping.as_ref().filter(|m| Some(&m.m_Src_id_Handle) == aln_row.m_Id.as_ref()) else {
            // Id not found in the segment, leave the row unchanged.
            self.m_Segs.push(seg);
            return;
        };
        let dst_id = Some(mapping.m_Dst_id_Handle.clone());

        let mut start = aln_row.m_Start;
        // If the row contains gap in the original segment, just change the id
        if start == kInvalidSeqPos {
            seg.m_Rows[row].m_Id = dst_id;
            self.m_Segs.push(seg);
            return;
        }
        let src_reverse = aln_row.m_IsSetStrand && is_reverse(aln_row.m_Strand);
        let stop = start.wrapping_add(seg.m_Len as TSeqPos).wrapping_sub(1);
        if !mapping.can_map(start, stop) {
            // Do not erase the segment, just change the row ID and reset start
            seg.m_Rows[row].m_Start = kInvalidSeqPos;
            seg.m_Rows[row].m_Id = dst_id;
            seg.m_Scores.clear();
            self.m_Segs.push(seg);
            self.x_invalidate_scores();
            return;
        }

        // The new segments, in the order of the row
        let mut new_segs: Vec<SAlignment_Segment> = vec![];
        let shift = |lrow: &mut SAlignment_Row, same: TSeqPos, other: TSeqPos| {
            if lrow.m_Start != kInvalidSeqPos {
                lrow.m_Start = lrow.m_Start.wrapping_add(if same_orientation(lrow.m_Strand, aln_row.m_Strand) { same } else { other });
            }
        };
        let seg_len = seg.m_Len as TSeqPos;
        let mut left_shift: TSeqPos = 0;

        // At least part of the interval was converted. Calculate trimming coords.
        let dl = mapping.m_Src_from.saturating_sub(start);
        let dr = stop.saturating_sub(mapping.m_Src_to);
        if dl > 0 {
            // Add segment for the skipped range
            let mut lseg = SAlignment_Segment::new(dl as i32, 0);
            lseg.m_Rows = seg.m_Rows.clone();
            for (r, lrow) in lseg.m_Rows.iter_mut().enumerate() {
                if r == row {
                    lrow.m_Start = kInvalidSeqPos;
                    lrow.m_Id = dst_id.clone();
                } else {
                    shift(lrow, left_shift, seg_len.wrapping_sub(dl).wrapping_sub(left_shift));
                }
            }
            new_segs.push(lseg);
        }
        start = start.wrapping_add(dl);
        left_shift += dl;

        // At least part of the interval was converted. Add new segment for this range.
        let mlen = stop.wrapping_sub(dr).wrapping_sub(start).wrapping_add(1);
        let mut mseg = SAlignment_Segment::new(mlen as i32, 0);
        let trimmed = dl != 0 || dr != 0;
        if !trimmed {
            // Preserve scores if the segment was not trimmed.
            mseg.m_Scores = std::mem::take(&mut seg.m_Scores);
        }
        mseg.m_Rows = seg.m_Rows.clone();
        for (r, mrow) in mseg.m_Rows.iter_mut().enumerate() {
            if r == row {
                // Update current row
                let dst_strand = mapping.map_strand(aln_row.m_IsSetStrand, aln_row.m_Strand).unwrap_or(eNa_strand_unknown);
                mrow.m_Id = dst_id.clone();
                mrow.m_Start = mapping.map_range_from(start, stop.wrapping_sub(dr));
                mrow.m_IsSetStrand = mrow.m_IsSetStrand || dst_strand != eNa_strand_unknown;
                mrow.m_Strand = dst_strand;
                mseg.m_HaveStrands = mseg.m_HaveStrands || mrow.m_IsSetStrand;
                self.m_HaveStrands = self.m_HaveStrands || mseg.m_HaveStrands;
            } else {
                shift(mrow, left_shift, seg_len.wrapping_sub(mlen).wrapping_sub(left_shift));
            }
        }
        new_segs.push(mseg);
        left_shift = left_shift.wrapping_add(mlen);
        start = start.wrapping_add(mlen);

        if start <= stop {
            // Add the remaining unmapped range
            let mut rseg = SAlignment_Segment::new(stop.wrapping_sub(start).wrapping_add(1) as i32, 0);
            rseg.m_Rows = seg.m_Rows.clone();
            for (r, rrow) in rseg.m_Rows.iter_mut().enumerate() {
                if r == row {
                    rrow.m_Start = kInvalidSeqPos;
                    rrow.m_Id = dst_id.clone();
                } else {
                    shift(rrow, left_shift, 0);
                }
            }
            new_segs.push(rseg);
        }
        if src_reverse {
            new_segs.reverse();
        }
        self.m_Segs.append(&mut new_segs);
        if trimmed {
            // Invalidate all scores related to the segment and all parent's scores.
            self.x_invalidate_scores();
        }
    }

    /// Fill strands of the rows: where a row's strand is not known for a gap, use one that it has elsewhere.
    fn x_fill_known_strands(&self) -> Vec<ENa_strand> {
        let max_rows = self.m_Segs.iter().map(|seg| seg.m_Rows.len()).max().unwrap_or(0);
        (0..max_rows)
            .map(|r_idx| {
                let strand = self.m_Segs.iter().filter_map(|seg| seg.m_Rows.get(r_idx)).find(|row| row.get_seg_start() != -1).map_or(eNa_strand_unknown, |row| row.m_Strand);
                // Use plus strand if nothing was found
                if strand == eNa_strand_unknown { eNa_strand_plus } else { strand }
            })
            .collect()
    }

    fn x_type(&self, row: &SAlignment_Row) -> ESeqType {
        self.m_LocMapper.get_seq_type_by_id(row.id())
    }

    fn x_width(&self, row: &SAlignment_Row) -> i32 {
        if self.x_type(row) == eSeq_prot { 3 } else { 1 }
    }

    fn x_get_dst_dendiag(&self) -> Result<Vec<Arc<CDense_diag>>, CException> {
        // Create one dense-diag per segment.
        let strands = self.x_fill_known_strands();
        let mut diags = vec![];
        for seg in &self.m_Segs {
            let mut diag = CDense_diag { dim: Some(seg.m_Rows.len() as i32), ..Default::default() };
            let mut len_width = 1;
            for (str_idx, row) in seg.m_Rows.iter().enumerate() {
                if row.m_Start == kInvalidSeqPos {
                    NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Mapped alignment contains gaps and can not be converted to dense-diag.");
                }
                let seq_width = self.x_width(row);
                if seq_width == 3 {
                    // If all sequences are proteins, adjust length to residues
                    len_width = 3;
                }
                diag.ids.push(row.id().get_seq_id().clone());
                diag.starts.push((row.get_seg_start() / seq_width) as TSeqPos);
                if seg.m_HaveStrands {
                    // per-segment strands
                    diag.strands.get_or_insert_default().push(if row.get_seg_start() as TSeqPos != kInvalidSeqPos { row.m_Strand } else { strands[str_idx] });
                }
            }
            diag.len = (seg.m_Len / len_width) as TSeqPos;
            if !seg.m_Scores.is_empty() {
                diag.scores = Some(seg.m_Scores.clone());
            }
            diags.push(Arc::new(diag));
        }
        Ok(diags)
    }

    fn x_get_dst_denseg(&self) -> Result<CDense_seg, CException> {
        let num_rows = self.m_Segs[0].m_Rows.len();
        let mut dseg = CDense_seg { dim: Some(num_rows as i32), numseg: self.m_Segs.len() as i32, ..Default::default() };
        if !self.m_SegsScores.is_empty() {
            dseg.scores = Some(self.m_SegsScores.clone());
        }
        let mut len_width = 1;
        for r in 0..num_rows {
            // Find first non-gap in each row, get its seq-id
            let Some(row) = self.m_Segs.iter().map(|seg| &seg.m_Rows[r]).find(|row| row.m_Start != kInvalidSeqPos) else {
                // The row contains only gaps, don't know how to build a valid denseg
                NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Mapped denseg contains empty row.");
            };
            dseg.ids.push(row.id().get_seq_id().clone());
            if self.x_type(row) == eSeq_prot {
                len_width = 3;
            }
        }
        let strands = self.x_fill_known_strands();
        for seg in &self.m_Segs {
            dseg.lens.push((seg.m_Len / len_width) as TSeqPos);
            for (str_idx, row) in seg.m_Rows.iter().enumerate() {
                let width = if len_width == 3 { self.x_width(row) } else { 1 };
                let start = row.get_seg_start();
                dseg.starts.push(if start >= 0 { start / width } else { start });
                if self.m_HaveStrands {
                    // per-alignment strands
                    // For gaps use the strand of the first mapped row, or the known one of this row
                    dseg.strands.get_or_insert_default().push(if start as TSeqPos == kInvalidSeqPos {
                        strands[str_idx]
                    } else if row.m_Strand != eNa_strand_unknown {
                        row.m_Strand
                    } else {
                        eNa_strand_plus
                    });
                }
            }
        }
        Ok(dseg)
    }

    /// Get the frames of each segment, and the row of the protein, if the alignment is of a nucleotide
    /// sequence with a protein.
    fn x_get_frames(&self) -> Option<(usize, Vec<(TSeqPos, TSeqPos)>)> {
        let mut p_row = None;
        let mut frames = Vec::with_capacity(self.m_Segs.len());
        for seg in &self.m_Segs {
            // Only pairwise alignments of mixed types
            let [r0, r1] = &seg.m_Rows[..] else {
                return None;
            };
            let (r0_type, r1_type) = (self.x_type(r0), self.x_type(r1));
            if r0_type == r1_type {
                return None;
            }
            if p_row.is_none() {
                p_row = Some(if r0_type == eSeq_prot {
                    0
                } else if r1_type == eSeq_prot {
                    1
                } else {
                    return None;
                });
            }
            let start = seg.m_Rows[p_row?].m_Start;
            let mut start_frame = 0;
            let mut stop_frame = 0;
            // For gaps use zero offsets.
            if start != kInvalidSeqPos {
                start_frame = start % 3; // 1 or 2 bases from codon start.
                stop_frame = start.wrapping_add(seg.m_Len as TSeqPos) % 3;
                if stop_frame != 0 {
                    stop_frame = 3 - stop_frame; // 1 or 2 bases from codon stop.
                }
            }
            frames.push((start_frame, stop_frame));
        }
        // without segments nothing is made of it
        Some((p_row.unwrap_or(0), frames))
    }

    fn x_get_dst_std(&self) -> Vec<Arc<CStd_seg>> {
        let mut std_segs = vec![];
        let mut non_gap_count = 0;
        let frames = self.x_get_frames();
        for (seg_n, seg) in self.m_Segs.iter().enumerate() {
            let mut std_seg = CStd_seg { dim: Some(seg.m_Rows.len() as i32), ..Default::default() };
            if !seg.m_Scores.is_empty() {
                std_seg.scores = Some(seg.m_Scores.clone());
            }
            non_gap_count = 0; // count non-gap rows
            let mut row_n = 0;
            let mut rows = seg.m_Rows.iter();
            while let Some(row) = rows.next() {
                let width = self.x_width(row) as TSeqPos;
                let id = row.id().get_seq_id().clone();
                std_seg.ids.get_or_insert_default().push(id.clone());
                if row.m_Start == kInvalidSeqPos {
                    // empty row
                    std_seg.loc.push(CSeq_loc::e_Empty(id));
                    row_n += 1;
                    continue;
                }
                let mut int = CSeq_interval { id, ..Default::default() };
                // interval
                let mut start = row.m_Start / width;
                let mut stop = row.m_Start.wrapping_add(seg.m_Len as TSeqPos) / width;
                if let Some((p_row, frames)) = &frames {
                    let g_row = &seg.m_Rows[1 - p_row];
                    let (mut start_frame, mut stop_frame) = frames[seg_n];
                    if is_reverse(g_row.m_Strand) {
                        std::mem::swap(&mut start_frame, &mut stop_frame);
                    }
                    if row_n == *p_row {
                        // Protein row: the first codon may be truncated, if the nucleotide sequence doesn't
                        // have its beginning
                        if g_row.m_Start < start_frame {
                            if is_reverse(g_row.m_Strand) {
                                stop = stop.wrapping_sub(1);
                            } else {
                                start += 1;
                            }
                            if start > stop {
                                // Can not make this segment
                                if *p_row == 1 {
                                    // Remove the nucleotide row which was added before
                                    std_seg.loc.pop();
                                } else {
                                    // Skip the next row
                                    rows.next();
                                }
                                continue;
                            }
                        }
                    } else {
                        // Nucleotide row: extend it to whole codons
                        if start_frame != 0 {
                            if start >= start_frame {
                                int.fuzz_from = Some(CInt_fuzz::e_Alt(vec![start as _]));
                                start -= start_frame;
                            } else {
                                start += 3 - start_frame;
                            }
                        }
                        if stop_frame != 0 {
                            int.fuzz_to = Some(CInt_fuzz::e_Alt(vec![stop.wrapping_sub(1) as _]));
                            stop += stop_frame;
                        }
                    }
                }
                int.from = start;
                // len may be 0 after dividing by width, check it before decrementing stop.
                int.to = if stop > start { stop - 1 } else { stop };
                if row.m_IsSetStrand {
                    int.strand = Some(row.m_Strand);
                }
                non_gap_count += 1;
                std_seg.loc.push(CSeq_loc::e_Int(int));
                row_n += 1;
            }
            if seg_n == 0 && non_gap_count < 2 {
                // skip leading gaps
                continue;
            }
            if std_seg.loc.is_empty() {
                continue;
            }
            std_segs.push(Arc::new(std_seg));
        }
        if non_gap_count < 2 {
            // remove trailing gap
            std_segs.pop();
        }
        std_segs
    }

    /// Check if there are sequences of different types: unknown ones count as nucleotides
    fn x_have_mixed_seq_types(&self) -> bool {
        let is_prot = |row| self.x_type(row) == eSeq_prot;
        let mut rows = self.m_Segs.iter().flat_map(|seg| &seg.m_Rows);
        let Some(first) = rows.next() else {
            return false;
        };
        let first = is_prot(first);
        rows.any(|row| is_prot(row) != first)
    }

    /// Checks if the mapped alignment is empty: at least one segment must have two rows without a gap
    fn x_is_empty(&self) -> bool {
        self.m_Segs.iter().all(|seg| seg.m_Rows.iter().filter(|row| row.m_Start != kInvalidSeqPos).count() < 2) && self.m_SubAligns.iter().all(|sub| sub.is_none())
    }

    /// Get mapped alignment. In most cases the mapper tries to preserve the original alignment type.
    fn get_dst_align(mut self) -> Result<CSeq_align, CException> {
        if self.x_is_empty() {
            NCBI_THROW!(CAnnotMapperException, eBadAlignment, "Mapping resulted in an empty alignment, can not initialize Seq-align.");
        }

        // Find first non-gap in each row, get its seq-id. Set all other ids in the row to the last known one.
        let mut row_ids: Vec<Option<CSeq_id_Handle>> = vec![None; self.m_Dim];
        for (r, row_id) in row_ids.iter_mut().enumerate() {
            let mut rows: Vec<_> = self.m_Segs.iter_mut().filter_map(|seg| seg.m_Rows.get_mut(r)).collect();
            *row_id = rows.iter().find(|row| row.m_Start != kInvalidSeqPos).and_then(|row| row.m_Id.clone());
            for row in &mut rows {
                if row.m_Start != kInvalidSeqPos {
                    *row_id = row.m_Id.clone();
                } else if row_id.is_some() {
                    row.m_Id = row_id.clone();
                }
            }
        }

        let orig = self.m_OrigAlign;
        let segs = if self.x_have_mixed_seq_types() {
            // Only std can support mixed types.
            CSeq_align_C_Segs::e_Std(self.x_get_dst_std())
        } else {
            match &orig.segs {
                CSeq_align_C_Segs::e_Dendiag(_) => CSeq_align_C_Segs::e_Dendiag(self.x_get_dst_dendiag()?),
                CSeq_align_C_Segs::e_Denseg(_) => CSeq_align_C_Segs::e_Denseg(self.x_get_dst_denseg()?),
                CSeq_align_C_Segs::e_Std(_) => CSeq_align_C_Segs::e_Std(self.x_get_dst_std()),
                _ => CSeq_align_C_Segs::e_Disc(CSeq_align_set(self.m_SubAligns.drain(..).flatten().map(Arc::new).collect())),
            }
        };
        Ok(CSeq_align {
            type_: orig.type_,
            dim: orig.dim,
            score: if self.m_AlignScores.is_empty() { None } else { Some(self.m_AlignScores) },
            segs,
            bounds: orig.bounds.clone(),
            id: orig.id.clone(),
            ext: orig.ext.clone(),
        })
    }

    /// Mark all scores as invalid; those of the segment are reset by the caller.
    fn x_invalidate_scores(&mut self) {
        self.m_ScoresInvalidated = true;
        // Invalidate all global scores
        self.m_AlignScores.clear();
        self.m_SegsScores.clear();
    }
}

/// A sub-alignment's mapper without the location mapper, while others are made
struct SParts {
    m_HaveStrands: bool,
    m_Dim: usize,
    m_ScoresInvalidated: bool,
    m_AlignScores: Vec<CScore>,
    m_SegsScores: Vec<CScore>,
    m_Segs: Vec<SAlignment_Segment>,
    m_SubAligns: Vec<Option<CSeq_align>>,
}

impl SParts {
    fn with<'a>(self, m_OrigAlign: &'a CSeq_align, m_LocMapper: &'a mut CSeq_loc_Mapper_Base) -> CSeq_align_Mapper_Base<'a> {
        let SParts { m_HaveStrands, m_Dim, m_ScoresInvalidated, m_AlignScores, m_SegsScores, m_Segs, m_SubAligns } = self;
        CSeq_align_Mapper_Base { m_LocMapper, m_OrigAlign, m_HaveStrands, m_Dim, m_ScoresInvalidated, m_AlignScores, m_SegsScores, m_Segs, m_SubAligns }
    }
}
