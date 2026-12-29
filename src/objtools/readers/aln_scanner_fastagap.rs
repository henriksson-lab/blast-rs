//! objtools/readers/aln_scanner_fastagap
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, bad_char_count_printf, stopper, stopper_id};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, ESeqIdComparison, IAlnScanner};
use super::aln_util;
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::STR;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

#[derive(Default)]
pub struct CAlnScannerFastaGap {
    m_Base: CAlnScanner,
}

/// The error for an id seen before
pub(super) fn s_check_new_id(base: &CAlnScanner, seq_id: &[u8], line_number: i32) -> TAlnResult<()> {
    let (id_comparison, existing_info) = base.x_get_existing_seq_id_info(seq_id);
    let line = existing_info.mNumLine.to_string();
    let description = match id_comparison {
        ESeqIdComparison::eDifferentChars => return Ok(()),
        ESeqIdComparison::eIdentical => STR!("Duplicate ID: \"", seq_id, "\" has already appeared at line ", line, "."),
        ESeqIdComparison::eDifferByCase => STR!("Conflicting IDs: \"", seq_id, "\" differs only in case from \"", &existing_info.mData, "\" at line ", line, "."),
    };
    stopper(line_number, eAlnSubcode_UnexpectedSeqId, description)
}

impl CAlnScannerFastaGap {
    /// Doesn't check that the line starts with '>'.
    fn s_split_fasta_def(raw_def_str: &[u8]) -> (&[u8], &[u8]) {
        let def_str = NStr::truncate_spaces(&raw_def_str[1..]);
        let (seq_id, def_line, _) = NStr::split_in_two_flags(def_str, b" \t", NStr::fSplit_MergeDelimiters);
        (seq_id, def_line)
    }
}

impl IAlnScanner for CAlnScannerFastaGap {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let base = &mut self.m_Base;
        let mut waiting_for_seq_data = false;
        let mut expected_data_sizes: Vec<u32> = Vec::new();
        let mut current_data_line_index = 0;
        let mut processing_first_sequence = true;
        let mut raw_line = string::new();
        let mut line_number = 0;

        while i_str.read_line(&mut raw_line, &mut line_number) {
            let line = NStr::truncate_spaces(&raw_line);

            if waiting_for_seq_data {
                if line.is_empty() || line.starts_with(b">") {
                    waiting_for_seq_data = false;
                    processing_first_sequence = false;
                } else {
                    let seq_data = aln_util::strip_blanks(line);
                    if processing_first_sequence {
                        expected_data_sizes.push(seq_data.len() as u32);
                    } else {
                        let expected_data_size = expected_data_sizes.get(current_data_line_index).copied().unwrap_or(0);
                        if seq_data.len() != expected_data_size as usize {
                            let description = bad_char_count_printf(expected_data_size as i32, seq_data.len() as i32);
                            return stopper_id(line_number, eAlnSubcode_BadDataCount, description, &base.mSeqIds.last().unwrap().mData);
                        }
                    }
                    base.mSequences.last_mut().unwrap().push(SLineInfo::new(seq_data, line_number));
                    current_data_line_index += 1;
                    continue;
                }
            }

            if line.is_empty() {
                continue;
            }

            let (seq_id, def_line) = Self::s_split_fasta_def(line);
            if seq_id.is_empty() {
                return stopper(line_number, eAlnSubcode_IllegalDefinitionLine, "Invalid Fasta definition line. \">\" must be followed by a sequence_ID.");
            }
            s_check_new_id(base, seq_id, line_number)?;

            base.mSeqIds.push(SLineInfo::new(seq_id, line_number));
            base.mDeflines.push(SLineInfo::new(def_line, line_number));
            base.mSequences.push(Vec::new());
            waiting_for_seq_data = true;
            current_data_line_index = 0;
        }
        Ok(())
    }
}
