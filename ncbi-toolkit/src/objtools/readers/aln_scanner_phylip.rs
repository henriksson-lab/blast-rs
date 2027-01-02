//! objtools/readers/aln_scanner_phylip
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, bad_char_count_printf, stopper, with_line};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, IAlnScanner};
use super::aln_scanner_fastagap::s_check_new_id;
use super::aln_util;
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::corelib::ncbistr::NStr;
use crate::corelib::string;

#[derive(Default)]
pub struct CAlnScannerPhylip {
    m_Base: CAlnScanner,
    mSequenceCount: i32,
    mSequenceLength: i32,
}

impl IAlnScanner for CAlnScannerPhylip {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let mut raw_line = string::new();
        let mut line_count = 0;
        i_str.read_line(&mut raw_line, &mut line_count);

        // the guess of the format made sure that there are two numbers
        let tokens = NStr::split_views(NStr::truncate_spaces(&raw_line), b" \t", NStr::fSplit_MergeDelimiters);
        self.mSequenceCount = NStr::string_to_int(tokens[0], 0, 10)?;
        self.mSequenceLength = NStr::string_to_int(tokens[1], 0, 10)?;
        if self.mSequenceCount == 0 {
            // the original divides by it
            return stopper(-1, eAlnSubcode_BadSequenceCount, "Phylip sequence count from first line is 0.");
        }
        let sequence_count = self.mSequenceCount as usize;
        let base = &mut self.m_Base;

        let mut data_line_count = 0usize;
        let mut block_line_length = 0usize;
        while i_str.read_line(&mut raw_line, &mut line_count) {
            let line = NStr::truncate_spaces(&raw_line);
            if line.is_empty() {
                continue;
            }

            // deflines are optional, one per line, and only contain mods
            if line[0] == b'>' || line[0] == b'[' {
                let (dummy, def_line) = with_line(aln_util::process_defline(line), line_count)?;
                if !dummy.is_empty() {
                    return stopper(line_count, eAlnSubcode_IllegalDefinitionLine, "Invalid Phylip definition line, expected \">\" followed by mods.");
                }
                base.mDeflines.push(SLineInfo::new(def_line, line_count));
                continue;
            }

            // may contain garbage from a NCBI block
            let lower_line = line.to_ascii_lowercase();
            if matches!(&lower_line[..], b"begin ncbi;" | b"begin ncbi" | b"sequin" | b"end;" | b"end") {
                continue;
            }

            let new_block = data_line_count.is_multiple_of(sequence_count);
            let mut seq_data = line;
            if data_line_count < sequence_count {
                // in first block
                let (seq_id, data, _) = NStr::split_in_two_flags(line, b" \t", NStr::fSplit_MergeDelimiters);
                seq_data = data;
                if seq_data.is_empty() {
                    return stopper(
                        line_count,
                        eAlnSubcode_IllegalDataLine,
                        "Data line does not follow the expected pattern of sequence_ID followed by sequence data. Each data line in the first block should conform to this pattern.",
                    );
                }
                s_check_new_id(base, seq_id, line_count)?;
                base.mSeqIds.push(SLineInfo::new(seq_id, line_count));
                base.mSequences.push(Vec::new());
            }

            let seq_data = aln_util::strip_blanks(seq_data);
            let current_line_length = seq_data.len();
            if new_block {
                block_line_length = current_line_length;
            } else if current_line_length != block_line_length {
                return stopper(line_count, eAlnSubcode_BadDataCount, bad_char_count_printf(block_line_length as i32, current_line_length as i32));
            }

            base.mSequences[data_line_count % sequence_count].push(SLineInfo::new(seq_data, line_count));
            data_line_count += 1;
        }

        let incomplete_block_size = data_line_count % sequence_count;
        if incomplete_block_size != 0 {
            let description =
                format!("The final sequence block in the Phylip file is incomplete. It contains data for just {incomplete_block_size} sequences, but {sequence_count} sequences are expected.");
            return stopper(-1, eAlnSubcode_BadSequenceCount, description);
        }
        Ok(())
    }

    fn x_verify_alignment_data(&mut self, sequence_info: &CSequenceInfo) -> TAlnResult<()> {
        let count = self.m_Base.mSeqIds.len();
        if self.mSequenceCount as usize != count {
            let description = format!("Phylip sequence count from first line ({}) does not agree with the actual sequence count ({count}).", self.mSequenceCount);
            return stopper(-1, eAlnSubcode_BadSequenceCount, description);
        }

        let actual_sequence_length = self.m_Base.mSequences[0].iter().map(|s| s.mData.len()).sum::<usize>() as i32;
        if self.mSequenceLength != actual_sequence_length {
            let description = format!("Phylip sequence length from first line ({}) does not agree with the actual sequence length ({actual_sequence_length}).", self.mSequenceLength);
            return stopper(-1, eAlnSubcode_BadDataCount, description);
        }

        for (seq_id, seq_data) in self.m_Base.mSeqIds.iter().zip(&self.m_Base.mSequences) {
            self.x_verify_single_sequence_data(sequence_info, seq_id, seq_data)?;
        }
        Ok(())
    }
}
