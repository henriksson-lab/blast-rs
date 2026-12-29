//! objtools/readers/aln_scanner_clustal
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, bad_char_count_printf, stopper};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, ESeqIdComparison, IAlnScanner};
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::STR;
use crate::corelib::ncbistr::{NStr, find_first_not_of};
use crate::corelib::string;

#[derive(Default)]
pub struct CAlnScannerClustal {
    m_Base: CAlnScanner,
}

struct SBlockInfo {
    seqCount: i32,
    lineLength: i32,
    first: bool,
}

fn s_terminate_block(line_count: i32, num_seqs: &mut i32, block_info: &mut SBlockInfo) -> TAlnResult<()> {
    if block_info.first {
        *num_seqs = block_info.seqCount;
        block_info.first = false;
    } else if *num_seqs != block_info.seqCount {
        let description = format!(
            "Inconsistent number of sequences in the data blocks. Each data block must contain the same number of sequences. The first block contains {} sequences. This block contains {} sequences.",
            *num_seqs, block_info.seqCount
        );
        return stopper(line_count, eAlnSubcode_BadSequenceCount, description);
    }
    block_info.seqCount = 0;
    block_info.lineLength = 0;
    Ok(())
}

impl IAlnScanner for CAlnScannerClustal {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let mut in_block = false;
        let mut num_seqs = 0;
        let mut raw_line = string::new();
        let mut line_count = 0;
        let mut block_info = SBlockInfo { seqCount: 0, lineLength: 0, first: true };

        while i_str.read_line(&mut raw_line, &mut line_count) {
            if line_count == 1 && raw_line.len() >= 7 && raw_line[..7].eq_ignore_ascii_case(b"clustal") {
                continue;
            }
            let line = NStr::truncate_spaces(&raw_line);
            if line.is_empty() {
                if in_block {
                    s_terminate_block(line_count, &mut num_seqs, &mut block_info)?;
                    in_block = false;
                }
                continue;
            }

            if Self::s_is_conservation_line(line) {
                if !in_block {
                    return stopper(
                        line_count,
                        eAlnSubcode_IllegalDataLine,
                        "Clustal conservation characters (e.g. *.: characters) were detected in the alignment file, but are out of the expected order. Conservation characters, if included, must appear after sequence data lines.",
                    );
                }
                s_terminate_block(line_count, &mut num_seqs, &mut block_info)?;
                in_block = false;
                continue;
            }

            let tokens = NStr::split_views(line, b" \t", NStr::fSplit_Tokenize);
            if tokens.len() < 2 || tokens.len() > 3 {
                return stopper(
                    line_count,
                    eAlnSubcode_IllegalDataLine,
                    "Date line does not follow the expected pattern of sequence_ID followed by sequence data and (optionally) data count. Each data line should conform to the same expected pattern.",
                );
            }

            if tokens.len() == 3 && NStr::string_to_int(tokens[2], 0, 10).unwrap_or(0) == 0 {
                return stopper(line_count, eAlnSubcode_IllegalDataLine, "In data line, expected seqID followed by sequence data and (optionally) data count.");
            }

            in_block = true;
            self.s_process_clustal_data_line(&tokens, line_count, block_info.seqCount, num_seqs, block_info.first, &mut block_info.lineLength)?;
            self.m_Base.mSequences[block_info.seqCount as usize].push(SLineInfo::new(tokens[1], line_count));
            block_info.seqCount += 1;
        }

        if in_block {
            return stopper(
                line_count,
                eAlnSubcode_UnterminatedBlock,
                "The final data block does not end with a conservation line. Each Clustal data block must end with a line that can contain a mix of *.: characters and white space, which shows the degree of conservation for the segment of the alignment in the block.",
            );
        }
        Ok(())
    }
}

impl CAlnScannerClustal {
    /// True also if only the start of the line has these characters: the original returns the position of the
    /// first other one as a `bool`.
    fn s_is_conservation_line(line: &[u8]) -> bool {
        find_first_not_of(line, b":.* \t\r\n", 0) != 0
    }

    fn s_process_clustal_data_line(&mut self, tokens: &[&[u8]], line_num: i32, seq_count: i32, num_seqs: i32, first_block: bool, block_line_length: &mut i32) -> TAlnResult<()> {
        let seq_id = tokens[0];
        let base = &mut self.m_Base;
        if first_block {
            let (id_comparison, existing_info) = base.x_get_existing_seq_id_info(seq_id);
            let line = existing_info.mNumLine.to_string();
            match id_comparison {
                ESeqIdComparison::eIdentical => {
                    return stopper(line_num, eAlnSubcode_UnexpectedSeqId, STR!("Duplicate ID: \"", seq_id, "\" has already appeared in this block, on line ", line, "."));
                }
                ESeqIdComparison::eDifferByCase => {
                    return stopper(
                        line_num,
                        eAlnSubcode_UnexpectedSeqId,
                        STR!("Conflicting IDs: \"", seq_id, "\" differs only in case from \"", &existing_info.mData, "\", which has already appeared in this block, on line ", line, "."),
                    );
                }
                ESeqIdComparison::eDifferentChars => {}
            }
            base.mSeqIds.push(SLineInfo::new(seq_id, line_num));
            base.mSequences.push(Vec::new());
        } else {
            if seq_count >= num_seqs {
                return stopper(line_num, eAlnSubcode_BadSequenceCount, "Inconsistent sequence_IDs in the data blocks. Each data block must contain the same set of sequence_IDs.");
            }
            if seq_id != base.mSeqIds[seq_count as usize].mData {
                let Some(id_pos) = base.mSeqIds.iter().position(|id_info| id_info.mData.eq_ignore_ascii_case(seq_id)) else {
                    return stopper(line_num, eAlnSubcode_BadSequenceCount, format!("Expected {num_seqs} sequences, but finding data for another."));
                };
                let description = if (id_pos as i32) < seq_count {
                    STR!("Duplicate ID: \"", seq_id, "\" has already appeared in this block, on line ", base.mSeqIds[id_pos].mNumLine.to_string(), ".")
                } else {
                    STR!("Sequence_IDs are in different orders in the data blocks in your file. The sequences and sequence_IDs are expected to be in the same order in each block.")
                };
                return stopper(line_num, eAlnSubcode_UnexpectedSeqId, description);
            }
        }

        let current_line_length = tokens[1].len() as i32;
        if seq_count == 0 {
            *block_line_length = current_line_length;
            return Ok(());
        }
        if current_line_length != *block_line_length {
            return stopper(line_num, eAlnSubcode_BadDataCount, bad_char_count_printf(*block_line_length, current_line_length));
        }
        Ok(())
    }
}
