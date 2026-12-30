//! objtools/readers/aln_scanner: the common parts of the scanners of the formats.
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{TAlnResult, stopper, stopper_id};
use super::aln_peek_ahead::CPeekAheadStream;
use super::alnread::{CSequenceInfo, SAlignmentFile, SLineInfo};
use crate::STR;
use crate::corelib::NPOS;
use crate::corelib::ncbistr::find_first_not_of;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ESeqIdComparison {
    eIdentical,
    eDifferByCase,
    eDifferentChars,
}

/// The base class, which is also the scanner for files of an unknown format
#[derive(Default)]
pub struct CAlnScanner {
    pub mSeqIds: Vec<SLineInfo>,
    pub mSequences: Vec<Vec<SLineInfo>>,
    pub mDeflines: Vec<SLineInfo>,
}

pub fn bad_character(c: u8, pos: usize) -> Vec<u8> {
    STR!("Bad character [", [c], "] found at data position ", (pos as i32).to_string(), ".")
}

/// The virtual functions of `CAlnScanner`
pub trait IAlnScanner {
    fn base(&mut self) -> &mut CAlnScanner;

    fn process_alignment_file(&mut self, sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream, align_info: &mut SAlignmentFile) -> TAlnResult<()> {
        self.x_import_alignment_data(sequence_info, i_str)?;
        self.x_adjust_sequence_info(sequence_info);
        self.x_verify_alignment_data(sequence_info)?;
        self.x_export_alignment_data(align_info);
        Ok(())
    }

    fn x_import_alignment_data(&mut self, sequence_info: &mut CSequenceInfo, i_str: &mut CPeekAheadStream) -> TAlnResult<()>;

    fn x_adjust_sequence_info(&mut self, _sequence_info: &mut CSequenceInfo) {}

    fn x_verify_alignment_data(&mut self, sequence_info: &CSequenceInfo) -> TAlnResult<()> {
        for i in 0..self.base().mSequences.len() {
            let seq_data = self.base().mSequences[i].clone();
            let seq_id = self.base().mSeqIds[i].clone();
            self.x_verify_single_sequence_data(sequence_info, &seq_id, &seq_data)?;
        }
        Ok(())
    }

    fn x_verify_single_sequence_data(&self, sequence_info: &CSequenceInfo, seq_id_info: &SLineInfo, line_infos: &[SLineInfo]) -> TAlnResult<()> {
        #[derive(PartialEq)]
        enum ESeqPart {
            HEAD,
            BODY,
            TAIL,
        }

        let alphabet = &sequence_info.mAlphabet;
        let legal_in_head = STR!(&sequence_info.mBeginningGap, &sequence_info.mMissing);
        let legal_in_body = STR!(alphabet, &sequence_info.mMiddleGap, &sequence_info.mMissing, &sequence_info.mMatch);
        let legal_in_tail = STR!(&sequence_info.mEndGap, &sequence_info.mMissing);

        let mut seq_part = ESeqPart::HEAD;
        for line_info in line_infos {
            if line_info.mData.is_empty() {
                continue;
            }
            let mut seq_data = &line_info.mData[..];
            if seq_part == ESeqPart::HEAD {
                let start_body = find_first_not_of(seq_data, &legal_in_head, 0);
                if start_body == NPOS {
                    continue;
                }
                seq_part = ESeqPart::BODY;
                seq_data = &seq_data[start_body..];
                if !alphabet.contains(&seq_data[0]) {
                    let line_pos = line_info.mData.len() - seq_data.len();
                    return stopper_id(line_info.mNumLine, eAlnSubcode_BadDataChars, bad_character(seq_data[0], line_pos), &seq_id_info.mData);
                }
            }
            if seq_part == ESeqPart::BODY {
                let start_tail = find_first_not_of(seq_data, &legal_in_body, 0);
                if start_tail == NPOS {
                    continue;
                }
                seq_part = ESeqPart::TAIL;
                seq_data = &seq_data[start_tail..];
            }
            if seq_part == ESeqPart::TAIL {
                let start_bad = find_first_not_of(seq_data, &legal_in_tail, 0);
                if start_bad == NPOS {
                    continue;
                }
                let line_pos = line_info.mData.len() - seq_data.len() + start_bad;
                return stopper_id(line_info.mNumLine, eAlnSubcode_BadDataChars, bad_character(seq_data[start_bad], line_pos), &seq_id_info.mData);
            }
        }
        Ok(())
    }

    fn x_export_alignment_data(&mut self, align_info: &mut SAlignmentFile) {
        let base = self.base();
        align_info.mIds.extend(base.mSeqIds.iter().cloned());
        align_info.mDeflines = base.mDeflines.clone();
        align_info.mSequences = base.mSequences.iter().map(|sequence| sequence.iter().flat_map(|part| part.mData.iter().copied()).collect()).collect();
    }
}

impl IAlnScanner for CAlnScanner {
    fn base(&mut self) -> &mut CAlnScanner {
        self
    }

    fn x_import_alignment_data(&mut self, _sequence_info: &mut CSequenceInfo, _i_str: &mut CPeekAheadStream) -> TAlnResult<()> {
        stopper(-1, eAlnSubcode_UnsupportedFileFormat, "Input file format not recognized.")
    }
}

impl CAlnScanner {
    pub fn x_get_existing_seq_id_info(&self, seq_id: &[u8]) -> (ESeqIdComparison, SLineInfo) {
        if let Some(info) = self.mSeqIds.iter().find(|info| info.mData == seq_id) {
            return (ESeqIdComparison::eIdentical, info.clone());
        }
        if let Some(info) = self.mSeqIds.iter().find(|info| info.mData.eq_ignore_ascii_case(seq_id)) {
            return (ESeqIdComparison::eDifferByCase, info.clone());
        }
        (ESeqIdComparison::eDifferentChars, SLineInfo::default())
    }

    pub fn x_seq_id_is_equal_to_info_at(&self, seq_id: &[u8], index: usize) -> bool {
        self.mSeqIds.get(index).is_some_and(|info| info.mData == seq_id)
    }
}
