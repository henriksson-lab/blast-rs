//! objtools/readers/aln_scanner_sequin
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, stopper};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, ESeqIdComparison, IAlnScanner};
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::STR;
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

#[derive(Default)]
pub struct CAlnScannerSequin {
    m_Base: CAlnScanner,
}

impl IAlnScanner for CAlnScannerSequin {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let base = &mut self.m_Base;
        let mut raw_line = string::new();
        let mut line_count = 0;
        let mut processing_data = true;
        let mut in_first_block = false;
        let mut line_in_block = 0;
        let mut ref_seq_data = string::new();

        while i_str.read_line(&mut raw_line, &mut line_count) {
            let line = NStr::truncate_spaces(&raw_line);

            if line.is_empty() {
                if processing_data {
                    if line_in_block != base.mSeqIds.len() {
                        let description = STR!("Missing data line. Expected sequence data for seqID \"", &base.mSeqIds[line_in_block].mData, "\"");
                        return stopper(line_count, eAlnSubcode_MissingDataLine, description);
                    }
                    processing_data = false;
                    if !base.mSeqIds.is_empty() {
                        in_first_block = false;
                    }
                }
                continue;
            }

            if Self::x_is_sequin_offsets_line(line) {
                if processing_data {
                    return stopper(line_count, eAlnSubcode_MissingDataLine, "Missing data line. Expected sequence data, not sequence offsets");
                }
                continue;
            }

            // termination line
            if line == b"//" {
                if processing_data {
                    return stopper(line_count, eAlnSubcode_MissingDataLine, "Missing data line. Expected sequence data, not termination line");
                }
                break;
            }

            if !processing_data {
                processing_data = true;
                line_in_block = 0;
                ref_seq_data.clear();
                if base.mSeqIds.is_empty() {
                    in_first_block = true;
                }
            }

            let Some((seq_id, mut seq_data)) = Self::x_extract_sequin_sequence_data(line) else {
                return stopper(line_count, eAlnSubcode_IllegalDataLine, "Malformatted data line");
            };

            if in_first_block {
                let (id_comparison, existing_info) = base.x_get_existing_seq_id_info(seq_id);
                let num_line = existing_info.mNumLine.to_string();
                let description = match id_comparison {
                    ESeqIdComparison::eIdentical => Some(STR!("Duplicate sequence ID \"", seq_id, "\", first seen on line ", num_line)),
                    ESeqIdComparison::eDifferByCase => {
                        Some(STR!("Conflicting IDs: \"", seq_id, "\" differs only in case from \"", &existing_info.mData, "\" on line ", num_line, "."))
                    }
                    ESeqIdComparison::eDifferentChars => None,
                };
                if let Some(description) = description {
                    return stopper(line_count, eAlnSubcode_UnexpectedSeqId, description);
                }
                base.mSeqIds.push(SLineInfo::new(seq_id, line_count));
                base.mSequences.push(Vec::new());
            } else {
                if line_in_block >= base.mSeqIds.len() {
                    return stopper(line_count, eAlnSubcode_IllegalDataLine, "Extraneous data line in interleaved data block");
                }
                if !base.x_seq_id_is_equal_to_info_at(seq_id, line_in_block) {
                    return stopper(line_count, eAlnSubcode_UnexpectedSeqId, STR!("Unexpected sequence ID \"", seq_id, "\""));
                }
            }

            if ref_seq_data.is_empty() {
                ref_seq_data = seq_data.clone();
            } else {
                if seq_data.len() != ref_seq_data.len() {
                    let description = format!("Unexpected number of sequence symbols (expected {} but found {})", ref_seq_data.len() as i32, seq_data.len() as i32);
                    return stopper(line_count, eAlnSubcode_BadDataCount, description);
                }
                for (c, r) in seq_data.iter_mut().zip(&ref_seq_data) {
                    if *c == b'.' {
                        *c = *r;
                    }
                }
            }

            base.mSequences[line_in_block].push(SLineInfo::new(seq_data, line_count));
            line_in_block += 1;
        }
        Ok(())
    }

    fn x_adjust_sequence_info(&mut self, sequence_info: &mut CSequenceInfo) {
        sequence_info.mBeginningGap = STR!("-");
        sequence_info.mMiddleGap = STR!("-");
        sequence_info.mEndGap = STR!("-");
        sequence_info.mMatch = STR!(".");
    }
}

impl CAlnScannerSequin {
    fn x_is_sequin_offsets_line(line: &[u8]) -> bool {
        let tokens = NStr::split_views(line, b" ", NStr::fSplit_MergeDelimiters);
        tokens.len() <= 5 && tokens.iter().all(|t| t.ends_with(b"0"))
    }

    /// The id and the data
    fn x_extract_sequin_sequence_data(line: &[u8]) -> Option<(&[u8], string)> {
        let tokens = NStr::split_views(line, b" ", NStr::fSplit_MergeDelimiters);
        if tokens.len() < 2 {
            return None;
        }
        let seq_id = tokens[0];
        if tokens[1] == b">" {
            if tokens.len() < 5 {
                return None;
            }
            return Some((seq_id, tokens[3..tokens.len() - 1].concat()));
        }
        Some((seq_id, tokens[1..].concat()))
    }
}
