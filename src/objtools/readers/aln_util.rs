//! objtools/readers/aln_util
//!
//! Left out: `ProcessDataLine()` with an offset, which nothing calls.
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{EAlnThrow, TAlnResult, stopper};
use super::alnread::SLineInfo;
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find_first_not_of};
use crate::corelib::{NPOS, string};

pub fn check_id(seq_id: &[u8], ordered_ids: &[SLineInfo], id_count: i32, line_num: i32, first_block: bool) -> TAlnResult<()> {
    let id_count = id_count as usize;
    if ordered_ids.len() > id_count && seq_id == ordered_ids[id_count].mData {
        return Ok(());
    }

    let id_pos = ordered_ids.iter().position(|it| it.mData.eq_ignore_ascii_case(seq_id));
    let it = id_pos.map(|i| &ordered_ids[i]);
    let exact_copy = it.is_some_and(|it| it.mData == seq_id);
    let conflicting = |it: &SLineInfo| {
        STR!("Conflicting IDs: \"", seq_id, "\" differs only in case from \"", &it.mData, "\", which has already appeared in this block, on line ", it.mNumLine.to_string(), ".")
    };

    if first_block {
        if let Some(it) = it {
            let description = if exact_copy {
                STR!("Duplicate ID: \"", seq_id, "\" has already appeared in this block, on line ", it.mNumLine.to_string(), ".")
            } else {
                conflicting(it)
            };
            return stopper(line_num, eAlnSubcode_UnexpectedSeqId, description);
        }
        return Ok(());
    }

    let (Some(id_pos), Some(it)) = (id_pos, it) else {
        return stopper(line_num, eAlnSubcode_BadSequenceCount, "Inconsistent sequence_IDs in the data blocks. Each data block must contain the same set of sequence_IDs.");
    };

    let description = if id_pos < id_count {
        if exact_copy {
            STR!("Duplicate ID: \"", seq_id, " \" has already appeared in this block, on line ", it.mNumLine.to_string(), ".")
        } else {
            conflicting(it)
        }
    } else if id_pos == id_count {
        STR!("Inconsistent ID case: \"", seq_id, "\" differs in case from \"", &it.mData, "\" used to identify this sequence in the first block.")
    } else {
        STR!("Sequence_IDs are in different orders in the data blocks in your file. The sequences and sequence_IDs are expected to be in the same order in each block.")
    };
    stopper(line_num, eAlnSubcode_UnexpectedSeqId, description)
}

/// Returns the id and the rest of the line.
pub fn process_defline(line: &[u8]) -> TAlnResult<(string, string)> {
    if !line.starts_with(b">") {
        return stopper(
            -1,
            eAlnSubcode_IllegalDataLine,
            "Deflines were detected in your file, however some lines are missing the '>' character at the beginning of the line. Each defline must begin with '>'.",
        );
    }

    let data_start = find_first_not_of(line, b" \t", 1);
    if data_start == NPOS {
        return stopper(-1, eAlnSubcode_IllegalDataLine, "Bad defline line: Should not be empty");
    }

    let def_line = &line[data_start..];
    if def_line.starts_with(b"[") {
        return Ok((string::new(), def_line.to_vec()));
    }
    // the original skips the start a second time
    let Some(rest) = def_line.get(data_start..) else {
        return Err(EAlnThrow::Exception(CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec())));
    };
    let (seq_id, info, _) = NStr::split_in_two_flags(rest, b" \t", NStr::fSplit_MergeDelimiters);
    Ok((seq_id.to_vec(), info.to_vec()))
}

/// Returns the id and the data.
pub fn process_data_line(data_line: &[u8]) -> TAlnResult<(string, string)> {
    let tokens = NStr::split_views(data_line, b" \t", NStr::fSplit_MergeDelimiters);
    if tokens.len() < 2 {
        return stopper(-1, eAlnSubcode_IllegalDataLine, "Bad data line: Expected \"<seqId> <data> <offset>\"");
    }
    Ok((tokens[0].to_vec(), tokens[1..].concat()))
}

pub fn strip_blanks(line: &[u8]) -> string {
    NStr::split_views(NStr::truncate_spaces(line), b" \t", NStr::fSplit_MergeDelimiters).concat()
}
