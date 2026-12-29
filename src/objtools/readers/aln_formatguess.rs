//! objtools/readers/aln_formatguess
use super::aln_peek_ahead::CPeekAheadStream;
use super::alnread::EAlignFormat;
use crate::corelib::ncbistr::{NStr, find_first_not_of, find_first_of};
use crate::corelib::{NPOS, string};

pub struct CAlnFormatGuesser;

const SAMPLE_SIZE: usize = 10;
const DIGITS: &[u8] = b"0123456789";

impl CAlnFormatGuesser {
    pub fn get_format(i_str: &mut CPeekAheadStream) -> EAlignFormat {
        let mut test_sample = Self::x_init_sample(i_str);
        if test_sample.is_empty() {
            return EAlignFormat::UNKNOWN;
        }
        if Self::x_sample_is_nexus(&test_sample) {
            return EAlignFormat::NEXUS;
        }
        if Self::x_sample_is_clustal(&mut test_sample, i_str) {
            return EAlignFormat::CLUSTAL;
        }
        if Self::x_sample_is_fasta_gap(&test_sample) {
            return EAlignFormat::FASTAGAP;
        }
        if Self::x_sample_is_phylip(&test_sample) {
            return EAlignFormat::PHYLIP;
        }
        if Self::x_sample_is_sequin(&test_sample) {
            return EAlignFormat::SEQUIN;
        }
        if Self::x_sample_is_mult_align(&test_sample) {
            return EAlignFormat::MULTALIN;
        }
        EAlignFormat::UNKNOWN
    }

    fn x_init_sample(i_str: &mut CPeekAheadStream) -> Vec<string> {
        let mut test_sample = Vec::new();
        let mut test_line = string::new();
        for _ in 0..SAMPLE_SIZE {
            if !i_str.peek_line(&mut test_line) {
                break;
            }
            test_sample.push(NStr::truncate_spaces(&test_line).to_vec());
        }
        test_sample
    }

    fn x_sample_is_nexus(sample: &[string]) -> bool {
        sample[0].to_ascii_lowercase().starts_with(b"#nexus")
    }

    /// Adds the lines it looks at to the sample.
    fn x_sample_is_clustal(sample: &mut Vec<string>, i_str: &mut CPeekAheadStream) -> bool {
        const CONSENSUS_CHARS: &[u8] = b" .:*";

        let test_line = sample[0].to_ascii_lowercase();
        if test_line.starts_with(b"clustalw") {
            return true;
        }
        if test_line.starts_with(b"clustal w") {
            return true;
        }

        let mut line_count = 0;
        let mut block_count = 0;
        while block_count < 3 {
            if line_count >= sample.len() {
                let mut line = string::new();
                i_str.peek_line(&mut line);
                sample.push(line);
            }
            if line_count > 0 && sample[line_count].is_empty() {
                let maybe_consensus = &sample[line_count - 1];
                if find_first_of(maybe_consensus, &CONSENSUS_CHARS[1..], 0) == NPOS {
                    return false;
                }
                if find_first_not_of(maybe_consensus, CONSENSUS_CHARS, 0) != NPOS {
                    return false;
                }
                block_count += 1;
            }
            line_count += 1;
        }
        true
    }

    fn x_sample_is_fasta_gap(sample: &[string]) -> bool {
        // also skip leading comments
        sample.iter().find(|s| !s.starts_with(b";")).is_some_and(|s| s.starts_with(b">"))
    }

    fn x_sample_is_phylip(sample: &[string]) -> bool {
        let tokens = NStr::split_views(&sample[0], b" \t", NStr::fSplit_MergeDelimiters);
        tokens.len() == 2 && tokens.iter().all(|t| find_first_not_of(t, DIGITS, 0) == NPOS)
    }

    /// There is a second line, as `x_sample_is_clustal` has added one after an empty first one.
    fn x_sample_is_sequin(sample: &[string]) -> bool {
        if !sample[0].is_empty() {
            return false;
        }
        let tokens = NStr::split_views(&sample[1], b" \t", NStr::fSplit_MergeDelimiters);
        !tokens.is_empty() && tokens.iter().enumerate().all(|(index, t)| NStr::string_to_uint(t, 0, 10).unwrap_or(0) as usize == 10 + 10 * index)
    }

    fn x_sample_is_mult_align(sample: &[string]) -> bool {
        let mut line_index = 0;
        if sample[0].starts_with(b"//") {
            line_index += 1;
        }
        if sample.len() < line_index + 4 {
            return false;
        }

        // expect empty line
        if !sample[line_index].is_empty() {
            return false;
        }

        // expect start and stop offset of the first block
        line_index += 1;
        let tokens = NStr::split_views(&sample[line_index], b" \t", NStr::fSplit_MergeDelimiters);
        if tokens.len() != 2 {
            return false;
        }
        let (Ok(start_offset), Ok(end_offset)) = (NStr::string_to_int(tokens[0], 0, 10), NStr::string_to_int(tokens[1], 0, 10)) else {
            return false;
        };
        if start_offset != 1 {
            return false;
        }
        if end_offset > 50 {
            return false;
        }

        // expect data line of the correct length
        line_index += 1;
        let data_columns = NStr::split_views(&sample[line_index], b" \t", NStr::fSplit_MergeDelimiters);
        if data_columns.len() < 2 {
            return false;
        }
        let data_size = data_columns[1..].iter().map(|s| s.len()).sum::<usize>() as i32;
        data_size == end_offset.wrapping_sub(start_offset).wrapping_add(1)
    }
}
