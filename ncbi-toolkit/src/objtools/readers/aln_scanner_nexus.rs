//! objtools/readers/aln_scanner_nexus
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{CAlnErrorReporter, EAlnThrow, TAlnResult, bad_char_count_printf, stopper, with_line};
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, IAlnScanner};
use super::aln_util;
use super::alnread::{CSequenceInfo, SLineInfo};
use crate::STR;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbistr::{NStr, find_first_not_of, find_first_of};
use crate::corelib::{NPOS, string};
use std::sync::Mutex;

type TCommandArgs = Vec<SLineInfo>;

struct SNexusCommand {
    name: string,
    startLineNum: i32,
    args: TCommandArgs,
}

#[derive(Default)]
pub struct CAlnScannerNexus {
    m_Base: CAlnScanner,
    mNumSequences: i32,
    mSequenceSize: i32,
    mMatchChar: u8,
    mMissingChar: u8,
    mGapChar: u8,
    mInBlock: bool,
    mCurrentBlock: string,
    mBlockStartLine: i32,
}

/// `string::erase(first, count)`
fn s_erase(line: &mut string, first: usize, count: usize) -> TAlnResult<()> {
    if first > line.len() {
        return Err(EAlnThrow::Exception(CException::new(file!(), line!(), "out_of_range", 0, b"basic_string".to_vec())));
    }
    let end = first.saturating_add(count).min(line.len());
    line.drain(first..end);
    Ok(())
}

fn s_find_last(s: &[u8], end: usize, pred: impl Fn(&u8) -> bool) -> usize {
    s[..end.min(s.len())].iter().rposition(pred).unwrap_or(NPOS)
}

fn s_is_blank_char(c: &u8) -> bool {
    matches!(c, b' ' | b'\t')
}

impl CAlnScannerNexus {
    /// True, without the `end`, if the arguments of the command have one at their end. No arguments aren't
    /// tested for in the original.
    fn x_unexpected_end_block(&mut self, command: &mut SNexusCommand) -> TAlnResult<bool> {
        let args = &mut command.args;
        let num_args = args.len();
        let Some(last) = args.last_mut() else {
            return Ok(false);
        };
        let last_white_space_pos = s_find_last(&last.mData, NPOS, s_is_blank_char);
        let last_token = if last_white_space_pos == NPOS { &last.mData[..] } else { &last.mData[last_white_space_pos..] };

        if last_token.eq_ignore_ascii_case(b"end") {
            let num_line = last.mNumLine;
            if num_args == 1 && last_white_space_pos == NPOS {
                return stopper(num_line, eAlnSubcode_UnexpectedCommandArgs, STR!("\"", &last.mData, "\" is not a valid argument for the \"", &command.name, "\" command."));
            }

            CAlnErrorReporter::warn(
                num_line,
                eAlnSubcode_UnterminatedCommand,
                b"File format autocorrected to comply with Nexus rules. Unexpected \"end;\". Appending ';' to prior command. No action required.",
            )?;

            if last_white_space_pos == NPOS {
                args.pop();
            } else {
                last.mData = NStr::truncate_spaces(&last.mData[..last_white_space_pos]).to_vec();
            }
            return Ok(true);
        }
        Ok(false)
    }

    fn x_process_command(&mut self, command_tokens: &[SLineInfo]) -> TAlnResult<()> {
        let Some(front) = command_tokens.first() else {
            // a ';' alone, which the original doesn't test for
            return stopper(-1, eAlnSubcode_UnexpectedCommand, "Empty command.");
        };
        let mut args = command_tokens.to_vec();
        let name_end = find_first_of(&front.mData, b" \t[", 0);
        let name = if name_end == NPOS {
            args.remove(0).mData
        } else {
            args[0].mData = NStr::truncate_spaces(&front.mData[name_end..]).to_vec();
            front.mData[..name_end].to_vec()
        };
        let mut command = SNexusCommand { name, startLineNum: front.mNumLine, args };

        let name_lower = command.name.to_ascii_lowercase();
        if name_lower == b"begin" {
            Self::s_strip_nexus_comments_from_command(&mut command.args)?;
            let apply_end = self.x_unexpected_end_block(&mut command)?;
            self.x_begin_block(&command)?;
            if apply_end {
                self.x_end_block(Self::s_last_line(&command))?;
            }
            return Ok(());
        }

        if !self.mInBlock {
            return stopper(command.startLineNum, eAlnSubcode_UnexpectedCommand, STR!("\"", &command.name, "\" command appears outside of block."));
        }

        let block = self.mCurrentBlock.to_ascii_lowercase();
        if block == b"ncbi" {
            return self.x_process_ncbi_block_command(&mut command);
        }

        if name_lower == b"end" {
            if !command.args.is_empty() {
                let description = STR!("\"", &command.name, "\" command terminates a block and does not take any arguments.");
                return stopper(command.startLineNum, eAlnSubcode_UnexpectedCommandArgs, description);
            }
            return self.x_end_block(command.startLineNum);
        }

        if block == b"data" || block == b"characters" {
            return self.x_process_data_block_command(&mut command);
        }
        if block == b"taxa" {
            return self.x_process_taxa_block_command(&mut command);
        }
        Ok(())
    }

    fn s_last_line(command: &SNexusCommand) -> i32 {
        command.args.last().map_or(command.startLineNum, |l| l.mNumLine)
    }

    fn x_process_data_block_command(&mut self, command: &mut SNexusCommand) -> TAlnResult<()> {
        let name_lower = command.name.to_ascii_lowercase();
        Self::s_strip_nexus_comments_from_command(&mut command.args)?;
        let unexpected_end = self.x_unexpected_end_block(command)?;

        match &name_lower[..] {
            b"dimensions" => self.x_process_dimensions(&command.args)?,
            b"format" => self.x_process_format(&command.args),
            b"matrix" => self.x_process_matrix(&command.args)?,
            _ => {}
        }

        if unexpected_end {
            self.x_end_block(Self::s_last_line(command))?;
        }
        Ok(())
    }

    fn x_process_taxa_block_command(&mut self, command: &mut SNexusCommand) -> TAlnResult<()> {
        let name_lower = command.name.to_ascii_lowercase();
        Self::s_strip_nexus_comments_from_command(&mut command.args)?;
        let unexpected_end = self.x_unexpected_end_block(command)?;

        if name_lower == b"dimensions" {
            self.x_process_dimensions(&command.args)?;
        }

        if unexpected_end {
            self.x_end_block(Self::s_last_line(command))?;
        }
        Ok(())
    }

    fn x_process_ncbi_block_command(&mut self, command: &mut SNexusCommand) -> TAlnResult<()> {
        static PREVIOUS_COMMAND: Mutex<&str> = Mutex::new("");
        let mut previous_command = PREVIOUS_COMMAND.lock().unwrap_or_else(|e| e.into_inner());

        let name_lower = command.name.to_ascii_lowercase();
        if name_lower == b"end" {
            if *previous_command != "sequin" {
                CAlnErrorReporter::error(command.startLineNum, eAlnSubcode_UnexpectedCommand, b"Exiting empty \"NCBI\" block. Expected a \"sequin\" command.")?;
            }
            *previous_command = "";
            return self.x_end_block(command.startLineNum);
        }

        let unexpected_end = self.x_unexpected_end_block(command)?;

        if name_lower == b"sequin" {
            self.x_process_sequin(&command.args)?;
            *previous_command = "sequin";
        } else {
            return stopper(
                command.startLineNum,
                eAlnSubcode_UnexpectedCommand,
                STR!("Unexpected \"", &command.name, "\" command inside \"NCBI\" block. The \"NCBI\" block must contain a \"sequin\" command and no other commands."),
            );
        }

        if unexpected_end {
            *previous_command = "";
            self.x_end_block(Self::s_last_line(command))?;
        }
        Ok(())
    }

    fn x_process_sequin(&mut self, args: &TCommandArgs) -> TAlnResult<()> {
        for line_info in args {
            let line_num = line_info.mNumLine;
            let (dummy, def_line) = with_line(aln_util::process_defline(&line_info.mData), line_num)?;
            if !dummy.is_empty() {
                return stopper(
                    line_num,
                    eAlnSubcode_IllegalDefinitionLine,
                    "The definition lines in the Nexus file are not correctly formatted. Definition lines are optional, but if included, must start with \">\" followed by modifiers in square brackets. The sequences have been imported but the information in the definition lines will be ignored.",
                );
            }
            self.m_Base.mDeflines.push(SLineInfo::new(def_line, line_num));
        }
        Ok(())
    }

    fn x_begin_block(&mut self, command: &SNexusCommand) -> TAlnResult<()> {
        let Some(front) = command.args.first() else {
            // not tested for in the original
            return stopper(command.startLineNum, eAlnSubcode_IllegalDataLine, "\"begin\" command without a block name.");
        };
        if self.mInBlock {
            let b = &self.mCurrentBlock;
            let description = STR!(
                "Nested blocks detected. New block \"",
                &front.mData,
                "\" while still in \"",
                b,
                "\" block. \"",
                b,
                "\" block begins on line ",
                self.mBlockStartLine.to_string()
            );
            return stopper(front.mNumLine, eAlnSubcode_IllegalDataLine, description);
        }
        self.mInBlock = true;
        self.mBlockStartLine = front.mNumLine;
        self.mCurrentBlock = front.mData.clone();
        Ok(())
    }

    fn x_end_block(&mut self, line_num: i32) -> TAlnResult<()> {
        if !self.mInBlock {
            return stopper(line_num, eAlnSubcode_IllegalDataLine, "\"end\" command appears outside of block.");
        }
        self.mInBlock = false;
        self.mBlockStartLine = -1;
        self.mCurrentBlock.clear();
        Ok(())
    }

    fn x_process_matrix(&mut self, command: &TCommandArgs) -> TAlnResult<()> {
        let mut data_line_count = 0i32;
        let mut seq_count = 0i32;
        let mut block_line_length = 0i32;
        let mut sequence_char_count = 0i32;
        let mut max_seq_count = 0i32;
        let base = &mut self.m_Base;
        let bad_size = |line_num, expected: i32, actual: i32| {
            stopper(line_num, eAlnSubcode_BadDataCount, format!("The expected number of characters per sequence specified by nChar in the Nexus file is {expected}. The actual number of characters counted for the first sequence is {actual}. The expected number of characters must equal the actual number of characters."))
        };

        #[allow(clippy::explicit_counter_loop)] // as in the original
        for line_info in command {
            let line_num = line_info.mNumLine;
            let tokens = NStr::split_views(&line_info.mData, b" \t", NStr::fSplit_Tokenize);
            if tokens.len() < 2 {
                return stopper(
                    line_num,
                    eAlnSubcode_IllegalDataLine,
                    "Data line does not follow the expected pattern of sequence_ID followed by sequence data. Each data line should conform to the same expected pattern.",
                );
            }

            let seq_id = tokens[0];
            if self.mNumSequences == 0 && base.mSeqIds.first().is_some_and(|id| id.mData == seq_id) {
                self.mNumSequences = base.mSeqIds.len() as i32;
            }

            let in_first_block = self.mNumSequences == 0 || data_line_count < self.mNumSequences;
            seq_count = if in_first_block { data_line_count } else { data_line_count % self.mNumSequences };
            max_seq_count = seq_count.max(max_seq_count);

            aln_util::check_id(seq_id, &base.mSeqIds, seq_count, line_num, in_first_block)?;

            if in_first_block {
                base.mSeqIds.push(SLineInfo::new(seq_id, line_num));
                base.mSequences.push(Vec::new());
            }

            let seq_data = tokens[1..].concat();
            let data_size = seq_data.len() as i32;
            if seq_count == 0 {
                sequence_char_count += data_size;
                if sequence_char_count > self.mSequenceSize {
                    return bad_size(line_num, self.mSequenceSize, sequence_char_count);
                }
                block_line_length = data_size;
            } else if data_size != block_line_length {
                return stopper(line_num, eAlnSubcode_BadDataCount, bad_char_count_printf(block_line_length, data_size));
            }

            base.mSequences[seq_count as usize].push(SLineInfo::new(seq_data, line_num));
            data_line_count += 1;
        }

        if max_seq_count != self.mNumSequences.wrapping_sub(1) {
            let description = format!(
                "The expected number of sequences specified by nTax in the Nexus file is {}. The actual number of sequences encountered is {}. The number of sequences in the file must equal the expected number of sequences.",
                self.mNumSequences,
                max_seq_count + 1
            );
            return stopper(-1, eAlnSubcode_BadSequenceCount, description);
        }
        if seq_count != max_seq_count {
            let description = format!(
                "The final sequence block in the Nexus file is incomplete. It contains data for just {} sequences, but {} sequences are expected.",
                seq_count + 1,
                self.mNumSequences
            );
            return stopper(-1, eAlnSubcode_BadSequenceCount, description);
        }
        if sequence_char_count != self.mSequenceSize {
            return bad_size(-1, self.mSequenceSize, sequence_char_count);
        }
        Ok(())
    }

    fn x_process_dimensions(&mut self, args: &TCommandArgs) -> TAlnResult<()> {
        if self.mCurrentBlock.eq_ignore_ascii_case(b"characters") {
            let (arg, ntax_pos) = Self::x_get_arg_pos(args, b"ntax");
            if ntax_pos != NPOS {
                let mut ntax_sub_str = string::new();
                let mut ntax_line_pos = ntax_pos;
                if ntax_line_pos == 0 && arg != 0 {
                    ntax_sub_str = args[arg - 1].mData.clone();
                    ntax_line_pos += ntax_sub_str.len();
                }

                let mut found_error = true;
                const LIT: &[u8] = b"newtaxa";
                if ntax_line_pos > LIT.len() {
                    ntax_sub_str.extend_from_slice(&args[arg].mData);
                    let end_of_previous_token = s_find_last(&ntax_sub_str, ntax_line_pos, |c| !s_is_blank_char(c));
                    if end_of_previous_token != NPOS
                        && end_of_previous_token >= LIT.len() - 1
                        && ntax_sub_str[end_of_previous_token + 1 - LIT.len()..=end_of_previous_token].eq_ignore_ascii_case(LIT)
                    {
                        found_error = false;
                    }
                }

                if found_error {
                    return stopper(
                        args[arg].mNumLine,
                        eAlnSubcode_UnexpectedCommandArgs,
                        STR!("Invalid command arguments. \"nTax\" must be immediately preceded by \"newtaxa\" in \"", &self.mCurrentBlock, "\" block."),
                    );
                }
            }
        }

        let ntax = Self::x_get_key_val(args, b"ntax");
        if !ntax.mData.is_empty() {
            match NStr::string_to_int(&ntax.mData, 0, 10) {
                Ok(n) => self.mNumSequences = n,
                Err(_) => {
                    let description = STR!("Nexus file has invalid nTax setting: \"", &ntax.mData, "\". nTax must be an integer.");
                    return stopper(ntax.mNumLine, eAlnSubcode_IllegalDataDescription, description);
                }
            }
        }

        let nchar = Self::x_get_key_val(args, b"nchar");
        if !nchar.mData.is_empty() {
            match NStr::string_to_int(&nchar.mData, 0, 10) {
                Ok(n) => self.mSequenceSize = n,
                Err(_) => {
                    let description = STR!("Nexus file has invalid nChar setting: \"", &nchar.mData, "\". nChar must be an integer.");
                    return stopper(nchar.mNumLine, eAlnSubcode_IllegalDataDescription, description);
                }
            }
        }
        Ok(())
    }

    fn x_process_format(&mut self, command: &TCommandArgs) {
        let first = |key: &[u8]| Self::x_get_key_val(command, key).mData.first().copied();
        if let Some(c) = first(b"missing") {
            self.mMissingChar = c;
        }
        if let Some(c) = first(b"gap") {
            self.mGapChar = c;
        }
        if let Some(c) = first(b"matchchar") {
            self.mMatchChar = c;
        }
    }

    /// The value and its line; empty if there is none
    fn x_get_key_val(command: &TCommandArgs, key: &[u8]) -> SLineInfo {
        let mut key_pos = NPOS;
        let mut key_line = 0;
        let mut end_pos = 0;

        for line_info in command {
            let data = &line_info.mData;
            if key_pos == NPOS {
                key_pos = data.windows(key.len()).position(|w| w.eq_ignore_ascii_case(key)).unwrap_or(NPOS);
                if key_pos != NPOS {
                    key_line = line_info.mNumLine;
                    end_pos = find_first_of(data, b" \t=", key_pos);
                }
            }

            if key_pos != NPOS {
                if line_info.mNumLine != key_line {
                    end_pos = 0;
                }
                let val_pos = find_first_not_of(data, b" \t=", end_pos);
                if val_pos != NPOS {
                    end_pos = find_first_of(data, b" \t\n;", val_pos);
                    return SLineInfo::new(&data[val_pos..end_pos.min(data.len())], line_info.mNumLine);
                }
            }
        }
        SLineInfo::new("", -1)
    }

    /// The argument that has the token and its position there, else the number of arguments and `NPOS`
    fn x_get_arg_pos(args: &TCommandArgs, token: &[u8]) -> (usize, usize) {
        for (i, arg) in args.iter().enumerate() {
            if let Some(pos) = arg.mData.windows(token.len()).position(|w| w.eq_ignore_ascii_case(token)) {
                return (i, pos);
            }
        }
        (args.len(), NPOS)
    }

    fn s_find_char_outside_comment(c: u8, line: &[u8], num_unmatched_left_brackets: &mut i32, start_pos: usize) -> usize {
        for (index, &l) in line.iter().enumerate().skip(start_pos) {
            if l == b'[' {
                *num_unmatched_left_brackets += 1;
            } else if l == b']' {
                *num_unmatched_left_brackets -= 1;
            } else if *num_unmatched_left_brackets == 0 && l == c {
                return index;
            }
        }
        NPOS
    }

    fn s_strip_nexus_comments(line: &mut string, num_unmatched_left_brackets: &mut i32) -> TAlnResult<()> {
        if NStr::is_blank(line) {
            return Ok(());
        }

        let mut comment_limits = Vec::new();
        let mut start = 0;
        for (index, &c) in line.iter().enumerate() {
            if c == b'[' {
                *num_unmatched_left_brackets += 1;
                if *num_unmatched_left_brackets == 1 {
                    start = index;
                }
            } else if c == b']' {
                if *num_unmatched_left_brackets == 1 {
                    comment_limits.push((start, index));
                }
                *num_unmatched_left_brackets -= 1;
            }
        }
        if *num_unmatched_left_brackets != 0 {
            comment_limits.push((start, line.len() - 1));
        }
        for &(start, stop) in comment_limits.iter().rev() {
            s_erase(line, start, stop - start + 1)?;
        }
        *line = NStr::truncate_spaces(line).to_vec();
        Ok(())
    }

    fn s_strip_comments_outside_command(line: &mut string, num_unmatched_left_brackets: &mut i32, in_command: &mut bool) -> TAlnResult<()> {
        if NStr::is_blank(line) {
            return Ok(());
        }

        let mut comment_limits = Vec::new();
        let mut start = 0;

        if !*in_command && *num_unmatched_left_brackets == 0 && line[0] != b'[' {
            *in_command = true;
        }

        for (index, &c) in line.iter().enumerate() {
            if *in_command {
                if c == b';' && *num_unmatched_left_brackets == 0 {
                    *in_command = false;
                }
                continue;
            }

            if c == b'[' {
                *num_unmatched_left_brackets += 1;
                if *num_unmatched_left_brackets == 1 {
                    start = index;
                }
            } else if c == b']' {
                *num_unmatched_left_brackets -= 1;
                if *num_unmatched_left_brackets == 0 {
                    comment_limits.push((start, index));
                }
            } else if *num_unmatched_left_brackets == 0 && !matches!(c, b' ' | b'\t'..=b'\r') {
                *in_command = true;
            }
        }

        if *num_unmatched_left_brackets != 0 && !*in_command {
            comment_limits.push((start, line.len() - 1));
        }
        for &(start, stop) in comment_limits.iter().rev() {
            s_erase(line, start, stop - start + 1)?;
        }
        *line = NStr::truncate_spaces(line).to_vec();
        Ok(())
    }

    fn s_strip_nexus_comments_from_command(command: &mut TCommandArgs) -> TAlnResult<()> {
        let mut num_unmatched_left_brackets = 0;
        for arg in command.iter_mut() {
            Self::s_strip_nexus_comments(&mut arg.mData, &mut num_unmatched_left_brackets)?;
        }
        command.retain(|arg| !arg.mData.is_empty());
        Ok(())
    }
}

impl IAlnScanner for CAlnScannerNexus {
    fn base(&mut self) -> &mut CAlnScanner {
        &mut self.m_Base
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        let mut raw_line = string::new();
        let mut line_count = 0;
        let mut command_tokens = TCommandArgs::new();
        let mut num_open_brackets = 0;
        let mut comment_start_line = -1;
        let mut in_command = false;
        let mut first_token = true;

        while i_str.read_line(&mut raw_line, &mut line_count) {
            let mut line = NStr::truncate_spaces(&raw_line).to_vec();

            if line.eq_ignore_ascii_case(b"#nexus") {
                if !first_token {
                    return stopper(line_count, eAlnSubcode_IllegalDataLine, "Unexpected token. \"#NEXUS\" should appear once at the beginnng of the file.");
                }
                first_token = false;
                continue;
            }

            let mut previous_open_brackets = num_open_brackets;
            Self::s_strip_comments_outside_command(&mut line, &mut num_open_brackets, &mut in_command)?;
            if previous_open_brackets == 0 && num_open_brackets > 0 {
                comment_start_line = line_count;
            }
            if line.is_empty() {
                continue;
            }

            let mut command_start = 0;
            loop {
                previous_open_brackets = num_open_brackets;
                let command_end = Self::s_find_char_outside_comment(b';', &line, &mut num_open_brackets, command_start);
                if previous_open_brackets == 0 && num_open_brackets > 0 {
                    comment_start_line = line_count;
                }
                if command_end == NPOS {
                    break;
                }
                let command_substr = NStr::truncate_spaces(&line[command_start..command_end]);
                if !command_substr.is_empty() {
                    command_tokens.push(SLineInfo::new(command_substr, line_count));
                }
                self.x_process_command(&command_tokens)?;
                command_tokens.clear();
                command_start = command_end + 1;
            }

            if command_start < line.len() {
                command_tokens.push(SLineInfo::new(NStr::truncate_spaces(&line[command_start..]), line_count));
            }
        }

        if num_open_brackets > 0 {
            return stopper(
                comment_start_line,
                eAlnSubcode_UnterminatedComment,
                "The beginning of a comment was detected, but it is missing a closing bracket. Add the closing bracket to the end of the comment or correct if it is not a comment.",
            );
        }

        if !command_tokens.is_empty() {
            return stopper(line_count, eAlnSubcode_UnterminatedCommand, "Terminating semicolon missing from command. Commands in a Nexus file must end with a semicolon.");
        }
        Ok(())
    }

    fn x_adjust_sequence_info(&mut self, sequence_info: &mut CSequenceInfo) {
        if self.mGapChar != 0 {
            sequence_info.mBeginningGap = vec![self.mGapChar];
            sequence_info.mMiddleGap = vec![self.mGapChar];
            sequence_info.mEndGap = vec![self.mGapChar];
        }
        if self.mMatchChar != 0 {
            sequence_info.mMatch = vec![self.mMatchChar];
        }
        if self.mMissingChar != 0 {
            sequence_info.mMissing = vec![self.mMissingChar];
        }
    }
}
