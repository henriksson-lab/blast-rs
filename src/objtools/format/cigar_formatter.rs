//! objtools/format/cigar_formatter: base class for CIGAR formatters.
//!
//! The virtual functions are the trait `CCIGAR_Handler`. Left out: formatting by sequence id or by reference row, the
//! flag for Flybase, and spliced alignments, none of which BLAST uses.
use super::CFlatException;
use crate::NCBI_THROW;
use crate::STR;
use crate::corelib::ncbidiag::{eDiag_Error, err_post};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::*;
use crate::objtools::alnmgr::alnmap::*;
use std::borrow::Cow;

pub type TRange = TSignedRange;

/// What the formatter knows while it writes a row
pub struct CCIGAR_State {
    pub m_ref_id: CSeq_id,
    pub m_ref_range: TRange,
    pub m_ref_sign: i32,
    pub m_target_id: CSeq_id,
    pub m_target_range: TRange,
    pub m_target_sign: i32,
}

/// Functions to be overridden in derived classes
pub trait CCIGAR_Handler {
    fn start_alignment(&mut self) {}
    fn end_alignment(&mut self) {}
    fn start_sub_alignment(&mut self) {}
    fn end_sub_alignment(&mut self) {}
    fn start_rows(&mut self) {}
    fn end_rows(&mut self) {}
    fn start_row(&mut self) {}
    /// `aln` is `GetCurrentSeq_align()`.
    fn add_row(&mut self, state: &CCIGAR_State, aln: &CSeq_align, cigar: &[u8]) -> Result<(), CException>;
    fn end_row(&mut self) {}
    fn add_segment(&mut self, cigar: &mut string, seg_type: u8, seg_len: TSeqPos) {
        ccigar_formatter_add_segment(cigar, seg_type, seg_len);
    }
    fn adjust_seq_id_type(&self, _id: &mut CSeq_id) {}
}

/// `CCIGAR_Formatter::AddSegment()`
pub fn ccigar_formatter_add_segment(cigar: &mut string, seg_type: u8, seg_len: TSeqPos) {
    cigar.extend_from_slice(seg_len.to_string().as_bytes());
    cigar.push(seg_type);
}

pub struct CCIGAR_Formatter<'a, H: CCIGAR_Handler> {
    m_align: &'a CSeq_align,
    m_cur_align: Option<&'a CSeq_align>,
    pub m_handler: H,
    m_last_type: u8,
    m_ref_range: TRange,
    m_target_row: TNumrow,
    m_target_range: TRange,
}

impl<'a, H: CCIGAR_Handler> CCIGAR_Formatter<'a, H> {
    pub fn new(aln: &'a CSeq_align, handler: H) -> Self {
        CCIGAR_Formatter {
            m_align: aln,
            m_cur_align: None,
            m_handler: handler,
            m_last_type: 0,
            m_ref_range: TRange::get_empty(),
            m_target_row: -1,
            m_target_range: TRange::get_empty(),
        }
    }

    pub fn format_by_target_row(&mut self, target_row: TNumrow) -> Result<(), CException> {
        self.m_target_row = target_row;
        self.m_handler.start_alignment();
        self.x_format_alignment_rows(self.m_align)?;
        self.m_handler.end_alignment();
        Ok(())
    }

    fn x_format_alignment_rows(&mut self, sa: &'a CSeq_align) -> Result<(), CException> {
        match &sa.segs {
            CSeq_align_C_Segs::e_Denseg(ds) => self.x_format_denseg_rows(ds)?,
            CSeq_align_C_Segs::e_Std(_) => match sa.create_denseg_from_stdseg() {
                Ok(sa2) => {
                    if let CSeq_align_C_Segs::e_Denseg(ds) = &sa2.segs {
                        self.x_format_denseg_rows(ds)?;
                    }
                }
                Err(e) => err_post(eDiag_Error, &STR!("[CCIGAR_Formatter::x_FormatAlignmentRows] Exception: ", e.what())),
            },
            CSeq_align_C_Segs::e_Disc(disc) => {
                for it in disc.iter() {
                    // Save the real current alignment
                    self.m_cur_align = Some(it);
                    self.m_handler.start_sub_alignment();
                    self.x_format_alignment_rows(it)?;
                    self.m_handler.end_sub_alignment();
                    self.m_cur_align = None;
                }
            }
            // dendiag, packed; spliced is not translated.
            _ => NCBI_THROW!(CFlatException, eNotSupported, "Conversion of alignments of type dendiag and packed not supported in current CIGAR output"),
        }
        Ok(())
    }

    fn x_format_line(&mut self, ds: &CDense_seg, aln_map: &CAlnMap, ref_row: TNumrow, target_id: &CSeq_id) -> Result<(), CException> {
        if self.m_target_row == ref_row {
            return Ok(());
        }
        let target_row = self.m_target_row;
        let mut cigar = string::new();
        self.m_last_type = 0;
        let mut last_count: TSeqPos = 0;
        let mut ref_id = aln_map.get_seq_id(ref_row).clone();
        self.m_handler.adjust_seq_id_type(&mut ref_id);

        let width_of = |row: TNumrow| ds.get_widths().get(row as usize).map_or(1, |w| *w as TSeqPos);
        let ref_width = width_of(ref_row);
        let ref_sign = aln_map.strand_sign(ref_row);
        let target_width = width_of(target_row);
        let target_sign = aln_map.strand_sign(target_row);
        let mut last_frameshift: TSignedSeqPos = 0;
        if ref_width != 1 || target_width != 1 {
            NCBI_THROW!(CFlatException, eNotSupported, "Widths in alignments do not have clear semantics, and thus are not supported in current CIGAR output");
        }
        self.m_handler.start_row();

        let width = ref_width.max(target_width) as i32;
        let numseg = aln_map.get_num_segs();
        for idx in 0..numseg {
            let seg = if ref_sign > 0 { idx } else { numseg - idx - 1 };
            let mut ref_piece = aln_map.get_range(ref_row, seg, 0);
            let mut tgt_piece = aln_map.get_range(target_row, seg, 0);
            let ref_flags = aln_map.get_seg_type(ref_row, seg, 0);
            let tgt_flags = aln_map.get_seg_type(target_row, seg, 0);

            let mut r#type = b'X';
            let mut count: TSeqPos = 0;
            let mut frameshift: TSignedSeqPos = 0;
            let to_width = |piece: &mut TRange, w: TSeqPos, all: &mut TRange| {
                piece.set_from(piece.get_from() / w as i32);
                piece.set_to(piece.get_to() / w as i32);
                all.combine_with(piece);
            };
            match (tgt_flags & fSeq != 0, ref_flags & fSeq != 0) {
                (true, false) => {
                    // TARGET
                    r#type = b'I';
                    count = (tgt_piece.get_length() / width) as TSeqPos;
                    frameshift = -(tgt_piece.get_length() % width);
                    to_width(&mut tgt_piece, target_width, &mut self.m_target_range);
                }
                (false, true) => {
                    r#type = b'D';
                    count = (ref_piece.get_length() / width) as TSeqPos;
                    frameshift = ref_piece.get_length() % width;
                    to_width(&mut ref_piece, ref_width, &mut self.m_ref_range);
                }
                (true, true) => {
                    r#type = b'M';
                    if ref_piece.get_length() != tgt_piece.get_length() {
                        // Frame shift occurs
                        NCBI_THROW!(CFlatException, eNotSupported, "Frameshift(s) in Spliced-exon-chunk's diag not supported in current CIGAR output");
                    }
                    count = (ref_piece.get_length() / width) as TSeqPos;
                    to_width(&mut ref_piece, ref_width, &mut self.m_ref_range);
                    to_width(&mut tgt_piece, target_width, &mut self.m_target_range);
                }
                (false, false) => {}
            }
            if r#type == self.m_last_type {
                last_count += count;
                last_frameshift += frameshift;
            } else {
                if self.m_last_type != 0 {
                    if last_count != 0 {
                        self.m_handler.add_segment(&mut cigar, self.m_last_type, last_count);
                    }
                    if last_frameshift != 0 {
                        self.m_handler.add_segment(&mut cigar, if last_frameshift < 0 { b'F' } else { b'R' }, last_frameshift.unsigned_abs());
                    }
                }
                self.m_last_type = r#type;
                last_count = count;
                last_frameshift = frameshift;
            }
        }
        self.m_handler.add_segment(&mut cigar, self.m_last_type, last_count);
        let state = CCIGAR_State {
            m_ref_id: ref_id,
            m_ref_range: self.m_ref_range,
            m_ref_sign: ref_sign,
            m_target_id: target_id.clone(),
            m_target_range: self.m_target_range,
            m_target_sign: target_sign,
        };
        self.m_handler.add_row(&state, self.m_cur_align.unwrap_or(self.m_align), &cigar)?;
        self.m_handler.end_row();
        Ok(())
    }

    fn x_format_denseg_rows(&mut self, ds: &CDense_seg) -> Result<(), CException> {
        let aln_map = CAlnMap::new(Cow::Borrowed(ds));
        debug_assert!(self.m_target_row >= 0);
        let mut target_id = aln_map.get_seq_id(self.m_target_row).clone();
        self.m_handler.adjust_seq_id_type(&mut target_id);
        self.m_handler.start_rows();
        for ref_row in 0..aln_map.get_num_rows() {
            self.x_format_line(ds, &aln_map, ref_row, &target_id)?;
        }
        self.m_handler.end_rows();
        self.m_last_type = 0;
        self.m_ref_range = TRange::get_empty();
        self.m_target_range = TRange::get_empty();
        Ok(())
    }
}
