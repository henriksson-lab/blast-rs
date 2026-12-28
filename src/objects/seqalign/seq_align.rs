//! objects/seqalign/Seq_align, Dense_diag, Dense_seg, Std_seg: methods of alignments that BLAST calls.
use super::*;
use crate::corelib::ncbiexpt::CException;
use crate::objects::general::CObject_id;
use crate::objects::seqloc::*;
use crate::objects::{TSeqPos, TSignedSeqPos};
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

impl CStd_seg {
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

impl CSeq_align {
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

    /// Offset row's coords
    pub fn offset_row(&mut self, row: i32, offset: TSignedSeqPos) -> Result<(), CException> {
        if offset == 0 {
            return Ok(());
        }
        match &mut self.segs {
            CSeq_align_C_Segs::e_Dendiag(diags) => diags.iter_mut().try_for_each(|d| d.offset_row(row, offset)),
            CSeq_align_C_Segs::e_Denseg(ds) => ds.offset_row(row, offset),
            CSeq_align_C_Segs::e_Std(segs) => segs.iter_mut().try_for_each(|s| s.offset_row(row, offset)),
            CSeq_align_C_Segs::e_Disc(disc) => disc.iter_mut().try_for_each(|a| a.offset_row(row, offset)),
            _ => NCBI_THROW!(CSeqalignException, eUnsupported, "CSeq_align::OffsetRow() currently does not handle this type of alignment"),
        }
    }
}
