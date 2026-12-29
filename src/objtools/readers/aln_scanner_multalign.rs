//! objtools/readers/aln_scanner_multalign
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, stopper, stopper_id, with_line};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, IAlnScanner, bad_character};
use super::aln_util;
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::STR;
use crate::corelib::NPOS;
use crate::corelib::ncbistr::{NStr, find_first_not_of};
use crate::corelib::string;

#[derive(Default)]
pub struct CAlnScannerMultAlign {
    m_Base: CAlnScanner,
}

impl IAlnScanner for CAlnScannerMultAlign {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let base = &mut self.m_Base;
        let mut raw_line = string::new();
        let mut line_count = 0;

        // skip over initial empty or sync lines
        if !i_str.read_line(&mut raw_line, &mut line_count) {
            return stopper(-1, eAlnSubcode_FileTooShort, "Filedoes not contain data");
        }
        if raw_line.starts_with(b"//") {
            if !i_str.read_line(&mut raw_line, &mut line_count) {
                return stopper(line_count, eAlnSubcode_FileTooShort, "Filedoes not contain data");
            }
            if !raw_line.is_empty() {
                return stopper(line_count, eAlnSubcode_FileTooShort, "Empty separator line expected");
            }
        }

        let mut expecting_data = false; // else offsets
        let mut in_first_block = true;
        let mut expected_data_size = 0usize;
        let mut expected_num_sequences = 0;
        let mut line_in_block = 0;

        while i_str.read_line(&mut raw_line, &mut line_count) {
            let line = NStr::truncate_spaces(&raw_line);
            if !expecting_data {
                if line.is_empty() {
                    continue;
                }
                expected_data_size = Self::x_get_expected_data_size(line, line_count)?;
                expecting_data = true;
                line_in_block = 0;
                continue;
            }

            if line.is_empty() || line.starts_with(b"Consensus") {
                if in_first_block {
                    expected_num_sequences = base.mSeqIds.len();
                    in_first_block = false;
                } else if line_in_block != expected_num_sequences {
                    return stopper(line_count, eAlnSubcode_MissingDataLine, "Premature end of data block");
                }
                expecting_data = false;
                continue;
            }

            if !in_first_block && line_in_block == expected_num_sequences {
                return stopper(line_count, eAlnSubcode_IllegalDataLine, "Extra data line found");
            }

            let (seq_id, seq_data) = with_line(aln_util::process_data_line(line), line_count)?;
            if expected_data_size == 0 {
                expected_data_size = seq_data.len();
            } else if seq_data.len() != expected_data_size {
                return stopper(line_count, eAlnSubcode_BadDataCount, "Too much or too little data in data line");
            }

            if in_first_block {
                base.mSeqIds.push(SLineInfo::new(seq_id, line_count));
                base.mSequences.push(vec![SLineInfo::new(seq_data, line_count)]);
            } else {
                if !base.x_seq_id_is_equal_to_info_at(&seq_id, line_in_block) {
                    return stopper(line_count, eAlnSubcode_UnexpectedSeqId, "Data for unexpected sequence ID");
                }
                base.mSequences[line_in_block].push(SLineInfo::new(seq_data, line_count));
            }
            line_in_block += 1;
        }
        Ok(())
    }

    fn x_adjust_sequence_info(&mut self, sequence_info: &mut CSequenceInfo) {
        sequence_info.mMiddleGap = STR!(".");
        sequence_info.mBeginningGap = STR!(".");
        sequence_info.mEndGap = STR!(".");
        sequence_info.mMatch.clear();
        sequence_info.mMissing.clear();
    }

    fn x_verify_single_sequence_data(&self, sequence_info: &CSequenceInfo, seq_id: &SLineInfo, line_infos: &[SLineInfo]) -> TAlnResult<()> {
        let legal_anywhere = STR!(&sequence_info.mAlphabet, ".");
        for line_info in line_infos {
            let illegal_char = find_first_not_of(&line_info.mData, &legal_anywhere, 0);
            if illegal_char != NPOS {
                return stopper_id(line_info.mNumLine, eAlnSubcode_BadDataChars, bad_character(line_info.mData[illegal_char], illegal_char), &seq_id.mData);
            }
        }
        Ok(())
    }
}

impl CAlnScannerMultAlign {
    /// 0 if the line has only a start
    fn x_get_expected_data_size(line: &[u8], line_number: i32) -> TAlnResult<usize> {
        let error = || stopper(line_number, eAlnSubcode_IllegalDataDescription, "Expected offsets line (at most two numbers separated by space");
        let tokens = NStr::split_views(line, b" ", NStr::fSplit_MergeDelimiters);
        if tokens.len() > 2 {
            return error();
        }
        let Ok(start_offset) = NStr::string_to_int(tokens[0], 0, 10) else { return error() };
        if tokens.len() < 2 {
            return Ok(0);
        }
        let Ok(end_offset) = NStr::string_to_int(tokens[1], 0, 10) else { return error() };
        Ok(end_offset.wrapping_sub(start_offset).wrapping_add(1) as usize)
    }
}
