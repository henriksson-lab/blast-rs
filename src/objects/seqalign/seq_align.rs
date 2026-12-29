//! objects/seqalign/Seq_align, Dense_diag, Dense_seg, Std_seg: methods of alignments that BLAST calls.
use std::sync::Arc;
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::objects::general::{CObject_id, CUser_object};
use crate::objects::seqloc::seq_id::E_SIC;
use crate::objects::seqloc::seq_loc::{EEmptyFlag, ESeqLocOrder};
use crate::objects::seqloc::*;
use crate::objects::{TSeqPos, TSignedSeqPos};
use crate::util::range::CRange;
use crate::NCBI_THROW;

pub struct CSeqalignException;
impl CSeqalignException {
    /// Operation that is undefined for the given input Seq-align, and which is impossible to perform.
    pub const eUnsupported: i32 = 0;
    /// The current alignment has a structural or data error.
    pub const eInvalidAlignment: i32 = 1;
    /// An invalid alignmnent passed as input to the current operation has a structural or data error.
    pub const eInvalidInputAlignment: i32 = 2;
    /// Dimension of the alignment, or number of rows
    pub const eInvalidRowNumber: i32 = 3;
    /// Input data out of range
    pub const eOutOfRange: i32 = 4;
    /// Invalid input data
    pub const eInvalidInputData: i32 = 5;
}

impl CDense_seg {
    pub fn check_num_rows(&self) -> Result<i32, CException> {
        let dim = self.get_dim();
        if dim < 0 {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumRows(): negative dim");
        }
        if dim as usize != self.ids.len() {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumRows(): ids.size is inconsistent with dim");
        }
        Ok(dim)
    }

    pub fn check_num_segs(&self) -> Result<i32, CException> {
        let numrows = self.get_dim();
        let numsegs = self.numseg;
        let num = (numrows as usize).wrapping_mul(numsegs as usize);
        let strands = self.strands.as_deref().unwrap_or(&[]);
        if numrows < 0 {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumSegs(): negative dim");
        }
        if numsegs < 0 {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumSegs(): negative numseg");
        }
        if self.starts.len() != num {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumSegs(): starts.size is inconsistent with dim * numseg");
        }
        if self.lens.len() != numsegs as usize {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumSegs(): lens.size is inconsistent with numseg");
        }
        if !strands.is_empty() && strands.len() != num {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::CheckNumSegs(): strands.size is inconsistent with dim * numseg");
        }
        Ok(numsegs)
    }

    pub fn get_seq_id(&self, row: i32) -> Result<&CSeq_id, CException> {
        match self.ids.get(row as usize) {
            Some(id) => Ok(id),
            None => NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CDense_seg::GetSeq_id(): can not get seq-id for the row requested."),
        }
    }

    fn x_is_minus(&self, row: i32) -> bool {
        self.strands.as_ref().is_some_and(|s| !s.is_empty() && s[row as usize] == eNa_strand_minus)
    }

    /// The first (or last) segment that isn't a gap in this row, as start and length
    fn x_find_segment(&self, row: i32, last: bool, function: &str) -> Result<(TSignedSeqPos, TSeqPos), CException> {
        let dim = self.get_dim();
        let numseg = self.check_num_segs()?;
        if row < 0 || row >= dim {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, format!("CDense_seg::{function}(): Invalid row number"));
        }
        let mut segs = (0..numseg as usize).map(|seg| (self.starts[seg * dim as usize + row as usize], self.lens[seg]));
        let found = if last { segs.rfind(|s| s.0 >= 0) } else { segs.find(|s| s.0 >= 0) };
        match found {
            Some(s) => Ok(s),
            None => NCBI_THROW!(CSeqalignException, eInvalidAlignment, format!("CDense_seg::{function}(): Row is empty")),
        }
    }

    pub fn get_seq_start(&self, row: i32) -> Result<TSeqPos, CException> {
        let last = row >= 0 && row < self.get_dim() && self.x_is_minus(row);
        Ok(self.x_find_segment(row, last, "GetSeqStart")?.0 as TSeqPos)
    }

    pub fn get_seq_stop(&self, row: i32) -> Result<TSeqPos, CException> {
        let last = !(row >= 0 && row < self.get_dim() && self.x_is_minus(row));
        let (start, len) = self.x_find_segment(row, last, "GetSeqStop")?;
        Ok((start as TSeqPos).wrapping_add(len).wrapping_sub(1))
    }

    /// `GetStrands()`: empty if they aren't set
    pub fn get_strands(&self) -> &[ENa_strand] {
        self.strands.as_deref().unwrap_or(&[])
    }

    /// `GetWidths()`: empty if they aren't set
    pub fn get_widths(&self) -> &[i32] {
        self.widths.as_deref().unwrap_or(&[])
    }

    pub fn get_seq_range(&self, row: i32) -> Result<CRange<TSeqPos>, CException> {
        Ok(CRange::new(self.get_seq_start(row)?, self.get_seq_stop(row)?))
    }

    pub fn get_seq_strand(&self, row: i32) -> Result<ENa_strand, CException> {
        let strands = self.get_strands();
        if strands.is_empty() {
            return Ok(eNa_strand_plus);
        }
        let dim = self.check_num_rows()?;
        if strands.len() < dim as usize {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_seg::GetSeqStrand(): Invalid strands size");
        }
        if row < 0 || row >= dim {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CDense_seg::GetSeqStrand(): Invalid row number");
        }
        Ok(strands[row as usize])
    }

    /// Reverse the segments' orientation
    pub fn reverse(&mut self) {
        // flip strands
        match &mut self.strands {
            Some(strands) => {
                for i in strands {
                    match *i {
                        eNa_strand_plus => *i = eNa_strand_minus,
                        eNa_strand_minus => *i = eNa_strand_plus,
                        _ => {} // do nothing if not + or -
                    }
                }
            }
            // Interpret unset strands as plus strands. Since we're reversing them, set them all to minus.
            None => self.strands = Some(vec![eNa_strand_minus; self.starts.len()]),
        }

        // reverse list o' lengths
        self.lens.reverse();

        // reverse list of starts
        let dim = self.get_dim();
        let mut f = 0;
        let mut r = (self.numseg - 1) * dim;
        while f < r {
            for i in 0..dim {
                self.starts.swap((f + i) as usize, (r + i) as usize);
            }
            f += dim;
            r -= dim;
        }
    }

    /// Offset row's coords
    pub fn offset_row(&mut self, row: i32, offset: TSignedSeqPos) -> Result<(), CException> {
        if offset == 0 {
            return Ok(());
        }
        let dim = self.get_dim() as usize;
        let numseg = self.numseg as usize;
        let row = row as usize;

        // Check for out-of-range negative offset
        if offset < 0 && (0..numseg).any(|seg| (0..-offset).contains(&self.starts[seg * dim + row])) {
            NCBI_THROW!(CSeqalignException, eOutOfRange, "Negative offset greater than seq position");
        }

        // Modify positions
        for seg in 0..numseg {
            let start = &mut self.starts[seg * dim + row];
            if *start >= 0 {
                *start += offset;
            }
        }
        Ok(())
    }
}

impl CDense_diag {
    pub fn check_num_rows(&self) -> Result<i32, CException> {
        let dim = self.get_dim() as usize;
        if dim != self.ids.len() || dim != self.starts.len() {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CDense_diag::CheckNumRows() dim is not consistent with ids.size & starts.size");
        }
        Ok(dim as i32)
    }

    /// Offset row's coords
    pub fn offset_row(&mut self, row: i32, offset: TSignedSeqPos) -> Result<(), CException> {
        if offset == 0 {
            return Ok(());
        }
        self.check_num_rows()?;
        if row >= self.get_dim() {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "row > dim");
        }
        let start = &mut self.starts[row as usize];
        if offset < 0 && (*start as TSignedSeqPos) < -offset {
            NCBI_THROW!(CSeqalignException, eOutOfRange, "Negative offset greater than seq position");
        }
        *start = start.wrapping_add_signed(offset);
        Ok(())
    }
}

impl CDense_diag {
    pub fn get_seq_start(&self, row: i32) -> Result<TSeqPos, CException> {
        if row < 0 || row >= self.get_dim() {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CDense_diag::GetSeqStart(): Invalid row number");
        }
        Ok(self.starts[row as usize])
    }

    pub fn get_seq_stop(&self, row: i32) -> Result<TSeqPos, CException> {
        Ok(self.get_seq_start(row)?.wrapping_add(self.len).wrapping_sub(1))
    }

    pub fn get_seq_range(&self, row: i32) -> Result<CRange<TSeqPos>, CException> {
        Ok(CRange::new(self.get_seq_start(row)?, self.get_seq_stop(row)?))
    }

    pub fn get_seq_strand(&self, row: i32) -> Result<ENa_strand, CException> {
        if row < 0 || row >= self.get_dim() {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CDense_diag::GetSeqStrand(): Invalid row number");
        }
        match self.strands.as_ref().and_then(|s| s.get(row as usize)) {
            Some(strand) => Ok(*strand),
            None => NCBI_THROW!(CSeqalignException, eInvalidInputData, "CDense_diag::GetSeqStrand(): Strand doesn't exist for this row."),
        }
    }
}

impl CStd_seg {
    pub fn check_num_rows(&self) -> Result<i32, CException> {
        let dim = self.dim.unwrap_or(2) as usize;
        if dim != self.loc.len() {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CStd_seg::CheckNumRows(): loc.size is inconsistent with dim");
        }
        if self.ids.as_ref().is_some_and(|ids| dim != ids.len()) {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CStd_seg::CheckNumRows(): ids.size is inconsistent with dim");
        }
        Ok(dim as i32)
    }

    /// Offset row's coords
    pub fn offset_row(&mut self, row: i32, offset: TSignedSeqPos) -> Result<(), CException> {
        if offset == 0 {
            return Ok(());
        }
        let check = |from: TSeqPos| {
            if offset < 0 && (from as TSignedSeqPos) < -offset {
                NCBI_THROW!(CSeqalignException, eOutOfRange, "Negative offset greater than seq position");
            }
            Ok(())
        };
        match &mut self.loc[row as usize] {
            CSeq_loc::e_Int(int) => {
                check(int.from)?;
                int.from = int.from.wrapping_add_signed(offset);
                int.to = int.to.wrapping_add_signed(offset);
            }
            CSeq_loc::e_Pnt(pnt) => {
                check(pnt.point)?;
                pnt.point = pnt.point.wrapping_add_signed(offset);
            }
            CSeq_loc::e_Empty(_) => {}
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CStd_seg::OffsetRow only supports pnt and int source seq-locs"),
        }
        Ok(())
    }
}

impl CSparse_seg {
    pub fn check_num_rows(&self) -> Result<i32, CException> {
        let dim = self.rows.len();
        debug_assert!(self.row_scores.as_ref().is_none_or(|scores| scores.len() == dim));
        Ok(dim as i32 + 1)
    }
}

impl CSeq_align {
    /// Validators: the number of rows, an error if it isn't the same everywhere
    pub fn check_num_rows(&self) -> Result<i32, CException> {
        fn same(rows: impl Iterator<Item = Result<i32, CException>>, name: &str) -> Result<i32, CException> {
            let mut numrows = 0;
            for seg_numrows in rows {
                let seg_numrows = seg_numrows?;
                if numrows != 0 {
                    if seg_numrows != numrows {
                        NCBI_THROW!(CSeqalignException, eInvalidAlignment, format!("CSeq_align::CheckNumRows(): Number of rows is not the same for each {name} seg."));
                    }
                } else {
                    numrows = seg_numrows;
                }
            }
            Ok(numrows)
        }
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.check_num_rows(),
            CSeq_align_C_Segs::e_Sparse(seg) => seg.check_num_rows(),
            // spliced segs always have two rows: genomic and product
            CSeq_align_C_Segs::e_Spliced(_) => Ok(2),
            CSeq_align_C_Segs::e_Disc(disc) => same(disc.iter().map(|a| a.check_num_rows()), "disc"),
            CSeq_align_C_Segs::e_Std(segs) => same(segs.iter().map(|s| s.check_num_rows()), "std"),
            CSeq_align_C_Segs::e_Dendiag(diags) => same(diags.iter().map(|d| d.check_num_rows()), "dendiag"),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::CheckNumRows() currently does not handle this type of alignment"),
        }
    }

    fn x_get_named_score(&self, name: &[u8]) -> Option<&CScore> {
        self.score.as_ref()?.iter().find(|score| matches!(&score.id, Some(CObject_id::e_Str(id)) if id == name))
    }

    /// `GetNamedScore(const string&, int&)`: get score
    pub fn get_named_score_int(&self, id: &[u8]) -> Option<i32> {
        match self.x_get_named_score(id)?.value {
            CScore_C_Value::e_Int(i) => Some(i),
            CScore_C_Value::e_Real(d) => Some(d as i32),
            _ => None,
        }
    }

    /// `GetNamedScore(const string&, double&)`
    pub fn get_named_score_real(&self, id: &[u8]) -> Option<f64> {
        match self.x_get_named_score(id)?.value {
            CScore_C_Value::e_Int(i) => Some(i as f64),
            CScore_C_Value::e_Real(d) => Some(d),
            _ => None,
        }
    }

    fn x_set_named_score(&mut self, name: &[u8], value: CScore_C_Value) {
        let scores = self.score.get_or_insert_default();
        match scores.iter_mut().find(|score| matches!(&score.id, Some(CObject_id::e_Str(id)) if id == name)) {
            Some(score) => score.value = value,
            None => scores.push(CScore { id: Some(CObject_id::e_Str(name.to_vec())), value }),
        }
    }

    /// Find extension by type in ext container
    pub fn find_ext(&self, ext_type: &[u8]) -> Option<&CUser_object> {
        self.ext.iter().flatten().find(|ext| matches!(&ext.type_, CObject_id::e_Str(s) if s == ext_type))
    }

    /// `SetNamedScore(const string&, int)`
    pub fn set_named_score_int(&mut self, id: &[u8], score: i32) {
        self.x_set_named_score(id, CScore_C_Value::e_Int(score));
    }

    /// `SetNamedScore(const string&, double)`
    pub fn set_named_score_real(&mut self, id: &[u8], score: f64) {
        self.x_set_named_score(id, CScore_C_Value::e_Real(score));
    }

    /// Get the length of this alignment, `s_GetAlignmentLength()` for whole sequences. Spliced alignments, which BLAST
    /// doesn't make, are left out.
    pub fn get_align_length(&self, include_gaps: bool) -> Result<TSeqPos, CException> {
        let ungapped = !include_gaps;
        let mut len: TSeqPos = 0;
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => {
                if ungapped {
                    let dim = ds.get_dim() as usize;
                    for i in 0..ds.numseg as usize {
                        if !ds.starts[i * dim..(i + 1) * dim].contains(&-1) {
                            len = len.wrapping_add(ds.lens[i]);
                        }
                    }
                } else {
                    len = ds.lens.iter().fold(0, |sum, l| sum.wrapping_add(*l));
                }
            }
            CSeq_align_C_Segs::e_Disc(disc) => {
                for align in disc.iter() {
                    len = len.wrapping_add(align.get_align_length(include_gaps)?);
                }
            }
            CSeq_align_C_Segs::e_Std(segs) => {
                // pass 1: find total ranges
                let mut sizes: Vec<TSeqPos> = Vec::new();
                for seg in segs {
                    let is_gap = seg.loc.iter().any(|loc| matches!(loc, CSeq_loc::e_Empty(_)));
                    if ungapped && is_gap {
                        continue;
                    }
                    for (i, loc) in seg.loc.iter().enumerate() {
                        if matches!(loc, CSeq_loc::e_Empty(_)) {
                            continue;
                        }
                        let dim = seg.dim.unwrap_or(0) as usize;
                        if sizes.is_empty() {
                            sizes.resize(dim, 0);
                        } else if sizes.len() != dim {
                            NCBI_THROW!(CException, eUnknown, "invalid std-seg: inconsistent number of locs");
                        }
                        for part in &crate::objects::seqloc::seq_loc::CSeq_loc_CI::new(loc, EEmptyFlag::eEmpty_Skip, ESeqLocOrder::eOrder_Biological)?.m_Ranges {
                            sizes[i] = sizes[i].wrapping_add(part.m_Range.get_length());
                        }
                    }
                }
                // pass 2: determine shortest length
                return Ok(sizes.into_iter().min().unwrap_or(0));
            }
            CSeq_align_C_Segs::e_Spliced(_) => {
                NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetAlignLength() is not translated for spliced alignments")
            }
            _ => debug_assert!(false),
        }
        Ok(len)
    }

    /// `GetTotalGapCount(TDim row = -1)`: the total length of gaps in one row, or in all
    pub fn get_total_gap_count(&self, row: i32) -> Result<TSeqPos, CException> {
        let mut retval: TSeqPos = 0;
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => {
                let dim = ds.get_dim() as usize;
                for i in 0..ds.numseg as usize {
                    let is_gapped = (0..dim).any(|j| ds.starts[i * dim + j] == -1 && (row < 0 || row == j as i32));
                    if is_gapped {
                        retval = retval.wrapping_add(ds.lens[i]);
                    }
                }
            }
            CSeq_align_C_Segs::e_Disc(disc) => {
                for align in disc.iter() {
                    retval = retval.wrapping_add(align.get_total_gap_count(row)?);
                }
            }
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetGapCount() currently does not handle this type of alignment."),
        }
        Ok(retval)
    }

    /// Get seq-id (the first one if segments have different ids). Throw exception if row is invalid.
    pub fn get_seq_id(&self, row: i32) -> Result<&CSeq_id, CException> {
        let i = row as usize;
        let found = match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => return ds.get_seq_id(row),
            // If segments have different number of rows, this will try to find the segment with enough
            // rows to get the id.
            CSeq_align_C_Segs::e_Dendiag(diags) => diags.iter().find_map(|seg| seg.ids.get(i)),
            CSeq_align_C_Segs::e_Std(segs) => segs.iter().find_map(|seg| match seg.ids.as_ref().and_then(|ids| ids.get(i)) {
                Some(id) => Some(id),
                None => seg.loc.get(i).and_then(|loc| loc.get_id()),
            }),
            // Try to find a sub-alignment for which we can get a Seq-id for this row.
            CSeq_align_C_Segs::e_Disc(disc) => disc.iter().find_map(|sub_aln| sub_aln.get_seq_id(row).ok()),
            // Technically, there is no row order for product and genomic. However, in spliced seg, since
            // product comes first, we assign it as row 0. Hence, the genomic is assigned to row 1.
            CSeq_align_C_Segs::e_Spliced(spliced_seg) => match row {
                0 => spliced_seg.product_id.as_ref(),
                1 => spliced_seg.genomic_id.as_ref(),
                _ => None,
            },
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetSeq_id() currently does not handle this type of alignment."),
        };
        match found {
            Some(id) => Ok(id),
            None => NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSeq_align::GetSeq_id(): can not get seq-id for the row requested."),
        }
    }

    fn x_get_std_range(&self, segs: &[Arc<CStd_seg>], row: i32) -> Result<CRange<TSeqPos>, CException> {
        let mut rng = CRange::default();
        let mut seq_id = CSeq_id::default();
        for (seg_i, std_i) in segs.iter().enumerate() {
            let mut combine = |id: &CSeq_id, from: TSeqPos, to: TSeqPos| {
                if seg_i == 0 {
                    seq_id = id.clone();
                } else if seq_id.compare(id) != E_SIC::e_YES {
                    NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSeq_align::GetSeqRange(): Row seqids not consistent. Cannot determine range.");
                }
                rng.combine_with(&CRange::new(from, to));
                Ok(())
            };
            if row >= 0 {
                match std_i.loc.get(row as usize) {
                    Some(CSeq_loc::e_Int(int)) => combine(&int.id, int.from, int.to)?,
                    Some(CSeq_loc::e_Pnt(pnt)) => combine(&pnt.id, pnt.point, pnt.point)?,
                    _ => {}
                }
            }
            let row_i = std_i.loc.len() as i32;
            if row < 0 || row >= row_i {
                NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSeq_align::GetSeqRange(): Invalid row number");
            }
            if self.dim.is_some_and(|dim| row_i != dim) {
                NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CSeq_align::GetSeqRange(): loc.size is inconsistent with dim");
            }
        }
        if rng.empty() {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CSeq_align::GetSeqRange(): Row is empty");
        }
        Ok(rng)
    }

    /// `GetSeqRange`. NB: On a Sparse-seg, which BLAST doesn't make, it is an error here.
    pub fn get_seq_range(&self, row: i32) -> Result<CRange<TSeqPos>, CException> {
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.get_seq_range(row),
            CSeq_align_C_Segs::e_Dendiag(diags) => {
                let mut rng = CRange::default();
                for dendiag_i in diags {
                    rng.combine_with(&dendiag_i.get_seq_range(row)?);
                }
                Ok(rng)
            }
            CSeq_align_C_Segs::e_Std(segs) => self.x_get_std_range(segs, row),
            CSeq_align_C_Segs::e_Disc(disc) => {
                let mut rng = CRange::default();
                for disc_i in disc.iter() {
                    rng.combine_with(&disc_i.get_seq_range(row)?);
                }
                Ok(rng)
            }
            CSeq_align_C_Segs::e_Spliced(spliced) => spliced.get_seq_range(row),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetSeqRange() currently does not handle this type of alignment."),
        }
    }

    pub fn get_seq_start(&self, row: i32) -> Result<TSeqPos, CException> {
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.get_seq_start(row),
            CSeq_align_C_Segs::e_Dendiag(_) | CSeq_align_C_Segs::e_Std(_) | CSeq_align_C_Segs::e_Disc(_) => Ok(self.get_seq_range(row)?.get_from()),
            CSeq_align_C_Segs::e_Spliced(spliced) => spliced.get_seq_start(row),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetSeqStart() currently does not handle this type of alignment."),
        }
    }

    pub fn get_seq_stop(&self, row: i32) -> Result<TSeqPos, CException> {
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.get_seq_stop(row),
            CSeq_align_C_Segs::e_Dendiag(_) | CSeq_align_C_Segs::e_Std(_) | CSeq_align_C_Segs::e_Disc(_) => Ok(self.get_seq_range(row)?.get_to()),
            CSeq_align_C_Segs::e_Spliced(spliced) => spliced.get_seq_stop(row),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetSeqStop() currently does not handle this type of alignment."),
        }
    }

    /// Get strand (the first one if segments have different strands).
    pub fn get_seq_strand(&self, row: i32) -> Result<ENa_strand, CException> {
        match &self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.get_seq_strand(row),
            CSeq_align_C_Segs::e_Disc(disc) => deref(disc.first())?.get_seq_strand(row),
            CSeq_align_C_Segs::e_Std(segs) => deref(deref(segs.first())?.loc.get(row as usize))?.get_strand(),
            CSeq_align_C_Segs::e_Dendiag(diags) => deref(diags.first())?.get_seq_strand(row),
            CSeq_align_C_Segs::e_Spliced(spliced) => spliced.get_seq_strand(row),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::GetSeqStrand() currently does not handle this type of alignment."),
        }
    }

    /// Convert this alignment from Std-seg to Dense-seg.
    ///
    /// The original takes a `SSeqIdChooser` for rows whose segments have different ids; no caller in BLAST
    /// gives one, so it is left out.
    pub fn create_denseg_from_stdseg(&self) -> Result<CSeq_align, CException> {
        let CSeq_align_C_Segs::e_Std(segs) = &self.segs else {
            NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CSeq_align::CreateDensegFromStdseg(): Input Seq-align should have segs of type StdSeg!");
        };

        let mut ds = CDense_seg::default();
        let mut row_lens: Vec<TSeqPos> = Vec::new();
        let mut strands: Vec<ENa_strand> = Vec::new();
        let mut widths: Vec<i32> = Vec::new();
        let mut widths_determined = Vec::new();
        let not_accurate = || -> Result<(), CException> {
            NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CreateDensegFromStdseg(): Std-seg segment lengths not accurate!")
        };

        let mut dim = 0;
        for (seg, ss) in segs.iter().enumerate() {
            let mut seg_len: TSeqPos = 0;
            row_lens.clear();
            widths_determined.push(false);

            for (row, i) in ss.loc.iter().enumerate() {
                let mut seq_id = None;
                // push back initialization values
                if seg == 0 {
                    widths.push(0);
                    strands.push(eNa_strand_unknown);
                }

                if let CSeq_loc::e_Int(interval) = i {
                    // determine start and len
                    ds.starts.push(interval.from as TSignedSeqPos);
                    let row_len = interval.to.wrapping_sub(interval.from).wrapping_add(1);
                    row_lens.push(row_len);

                    let mut width = 0;
                    // try to determine/check the seg_len and width
                    if seg_len == 0 {
                        seg_len = row_len;
                    } else if row_len.wrapping_mul(3) == seg_len {
                        seg_len /= 3;
                        width = 1;
                    } else if row_len / 3 == seg_len {
                        width = 3;
                    } else if row_len != seg_len {
                        not_accurate()?;
                    }
                    if width > 0 {
                        widths_determined[seg] = true;
                        if widths[row] > 0 && widths[row] != width {
                            not_accurate()?;
                        }
                        widths[row] = width;
                    }

                    // get the id
                    seq_id = Some(&interval.id);

                    // determine/check the strand
                    if let Some(strand) = interval.strand {
                        if seg == 0 || strands[row] == eNa_strand_unknown {
                            strands[row] = strand;
                        } else if strands[row] != strand {
                            NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CreateDensegFromStdseg(): Inconsistent strands!");
                        }
                    }
                } else if let CSeq_loc::e_Empty(id) = i {
                    ds.starts.push(-1);
                    if seg == 0 {
                        strands[row] = eNa_strand_unknown;
                    }
                    seq_id = Some(id);
                    row_lens.push(0);
                }

                // determine/check the id
                let seq_id = deref(seq_id)?;
                if seg == 0 {
                    ds.ids.push(seq_id.clone());
                } else {
                    let id = deref(ds.ids.get(row))?;
                    if id != seq_id {
                        let mut errstr = b"CreateDensegFromStdseg(): Seq-ids: ".to_vec();
                        errstr.extend(id.as_fasta_string());
                        errstr.extend(b" and ");
                        errstr.extend(seq_id.as_fasta_string());
                        errstr.extend(
                            b" are not identical! Without the OM it cannot be determined if they belong to the same sequence. \
                              Define and pass ChooseSeqId to resolve seq-ids.",
                        );
                        NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, errstr);
                    }
                }
            }
            // next row
            let row = ss.loc.len();
            if seg == 0 {
                dim = row;
            }
            if dim as i32 != ss.get_dim() || row != dim {
                NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CreateDensegFromStdseg(): Inconsistent dimentions!");
            }

            if widths_determined[seg] {
                // go back and determine/check widths
                for row in 0..dim {
                    let row_len = row_lens[row];
                    if row_len > 0 {
                        let mut width = 0;
                        if row_len == seg_len.wrapping_mul(3) {
                            width = 3;
                        } else if row_len == seg_len {
                            width = 1;
                        }
                        if widths[row] > 0 && widths[row] != width {
                            not_accurate()?;
                        }
                        widths[row] = width;
                    }
                }
            }
            ds.lens.push(seg_len);
        }

        ds.dim = Some(dim as i32);
        ds.numseg = segs.len() as i32;

        // go back and finish lens determination
        let mut widths_failure = false;
        let mut widths_success = false;
        for seg in 0..segs.len() {
            if !widths_determined[seg] {
                for row in 0..dim {
                    if ds.starts[seg * dim + row] >= 0 {
                        match widths[row] {
                            3 => ds.lens[seg] /= 3,
                            0 => widths_failure = true,
                            _ => {}
                        }
                        break;
                    }
                }
            } else {
                widths_success = true;
            }
        }

        ds.widths = Some(widths);
        if widths_failure {
            if widths_success {
                NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CreateDensegFromStdseg(): Some widths cannot be determined!");
            }
            ds.widths = None;
        }

        // finish the strands
        for _ in 1..segs.len() {
            for row in 0..dim {
                strands.push(strands[row]);
            }
        }
        ds.strands = Some(strands);

        Ok(CSeq_align { type_: CSeq_align::eType_not_set, score: self.score.clone(), segs: CSeq_align_C_Segs::e_Denseg(ds), ..Default::default() })
    }

    /// Create a Dense-seg with widths from Dense-seg of nucleotides: used by AlnMgr to handle
    /// nucl2nucl translation.
    pub fn create_translated_denseg_from_na_denseg(&self) -> Result<CSeq_align, CException> {
        let CSeq_align_C_Segs::e_Denseg(orig) = &self.segs else {
            NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CSeq_align::CreateTranslatedDensegFromNADenseg(): Input Seq-align should have segs of type Dense-seg!");
        };
        if orig.widths.is_some() {
            NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, "CSeq_align::CreateTranslatedDensegFromNADenseg(): Widths already exist for the original alignment");
        }

        // copy from the original, then fix the lengths
        let mut ds = orig.clone();
        for numseg in 0..ds.numseg as usize {
            if orig.lens[numseg] % 3 != 0 {
                let errstr = format!("CSeq_align::CreateTranslatedDensegFromNADenseg(): Length of segment {numseg} is not divisible by 3.");
                NCBI_THROW!(CSeqalignException, eInvalidInputAlignment, errstr);
            }
            ds.lens[numseg] = orig.lens[numseg] / 3;
        }
        // add the widths
        ds.widths = Some(vec![3; ds.get_dim() as usize]);
        Ok(CSeq_align { segs: CSeq_align_C_Segs::e_Denseg(ds), ..self.clone() })
    }

    /// Reverse the segments' orientation
    pub fn reverse(&mut self) -> Result<(), CException> {
        match &mut self.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => ds.reverse(),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::Reverse() currently only handles dense-seg alignments"),
        }
        Ok(())
    }

    /// Offset row's coords
    pub fn offset_row(&mut self, row: i32, offset: TSignedSeqPos) -> Result<(), CException> {
        if offset == 0 {
            return Ok(());
        }
        match &mut self.segs {
            CSeq_align_C_Segs::e_Dendiag(diags) => diags.iter_mut().try_for_each(|d| Arc::make_mut(d).offset_row(row, offset)),
            CSeq_align_C_Segs::e_Denseg(ds) => ds.offset_row(row, offset),
            CSeq_align_C_Segs::e_Std(segs) => segs.iter_mut().try_for_each(|s| Arc::make_mut(s).offset_row(row, offset)),
            CSeq_align_C_Segs::e_Disc(disc) => disc.iter_mut().try_for_each(|a| Arc::make_mut(a).offset_row(row, offset)),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::OffsetRow() currently does not handle this type of alignment"),
        }
    }
}

/// Spliced-seg. Row 0 is the product, row 1 the genomic sequence. Left out: functions that BLAST doesn't call.
impl CSpliced_seg {
    pub fn get_seq_strand(&self, row: i32) -> Result<ENa_strand, CException> {
        let exon = |strand: fn(&CSpliced_exon) -> Option<ENa_strand>| -> Result<ENa_strand, CException> { Ok(strand(deref(self.exons.first())?).unwrap_or(eNa_strand_unknown)) };
        match row {
            0 => self.product_strand.map_or_else(|| exon(|e| e.product_strand), Ok),
            1 => self.genomic_strand.map_or_else(|| exon(|e| e.genomic_strand), Ok),
            _ => NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSpliced_seg::GetSeqStrand(): Invalid row number"),
        }
    }

    pub fn get_seq_range(&self, row: i32) -> Result<CRange<TSeqPos>, CException> {
        if self.exons.is_empty() {
            NCBI_THROW!(CSeqalignException, eInvalidAlignment, "CSpliced_seg::GetSeqRange(): Spiced-seg is empty (has no exons)");
        }
        if !(0..2).contains(&row) {
            NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSpliced_seg::GetSeqRange(): Invalid row number");
        }
        let mut result = CRange::default();
        for exon in &self.exons {
            result.combine_with(&exon.get_row_seq_range(row)?);
        }
        Ok(result)
    }

    pub fn get_seq_start(&self, row: i32) -> Result<TSeqPos, CException> {
        let first_exon = if self.get_seq_strand(row)? == eNa_strand_minus { self.exons.last() } else { self.exons.first() };
        Ok(deref(first_exon)?.get_row_seq_range(row)?.get_from())
    }

    pub fn get_seq_stop(&self, row: i32) -> Result<TSeqPos, CException> {
        let last_exon = if self.get_seq_strand(row)? == eNa_strand_minus { self.exons.first() } else { self.exons.last() };
        Ok(deref(last_exon)?.get_row_seq_range(row)?.get_to())
    }
}

impl CSpliced_exon {
    /// `GetRowSeq_range(row, false)`
    pub fn get_row_seq_range(&self, row: i32) -> Result<CRange<TSeqPos>, CException> {
        Ok(match (row, &self.product_start, &self.product_end) {
            (0, CProduct_pos::e_Nucpos(start), CProduct_pos::e_Nucpos(end)) => CRange::new(*start, *end),
            (0, CProduct_pos::e_Protpos(start), CProduct_pos::e_Protpos(end)) => CRange::new(start.amin, end.amin),
            (1, _, _) => CRange::new(self.genomic_start, self.genomic_end),
            (0, _, _) => NCBI_THROW!(CSeqalignException, eInvalidAlignment, "Invalid product type"),
            _ => NCBI_THROW!(CSeqalignException, eInvalidRowNumber, "CSpliced_exon::GetRowSeq_range(): Invalid row number"),
        })
    }
}
