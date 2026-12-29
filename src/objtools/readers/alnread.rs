//! objtools/readers/alnread, aln_formats: the parts of an alignment file, and the choice of its scanner.
//!
//! Left out: the names of the formats, and the overloads of `ReadAlignmentFile()` that differ only in what they
//! return of the format.
use super::aln_errors::TAlnResult;
use super::aln_formatguess::CAlnFormatGuesser;
use super::aln_peek_ahead::CPeekAheadStream;
use super::aln_scanner::{CAlnScanner, IAlnScanner};
use super::aln_scanner_clustal::CAlnScannerClustal;
use super::aln_scanner_fastagap::CAlnScannerFastaGap;
use super::aln_scanner_multalign::CAlnScannerMultAlign;
use super::aln_scanner_nexus::CAlnScannerNexus;
use super::aln_scanner_phylip::CAlnScannerPhylip;
use super::aln_scanner_sequin::CAlnScannerSequin;
use crate::corelib::ncbistre::CNcbiIstream;
use crate::corelib::string;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum EAlignFormat {
    UNKNOWN,
    NEXUS,
    PHYLIP,
    CLUSTAL,
    FASTAGAP,
    SEQUIN,
    MULTALIN,
}

#[derive(Clone, Default, Debug)]
pub struct SLineInfo {
    pub mData: string,
    pub mNumLine: i32,
}

impl SLineInfo {
    pub fn new(data: impl Into<string>, num_line: i32) -> Self {
        SLineInfo { mData: data.into(), mNumLine: num_line }
    }
}

/// Letters and gap characters of the sequences
#[derive(Clone, Default, Debug)]
pub struct CSequenceInfo {
    pub mAlphabet: string,
    pub mMatch: string,
    pub mMissing: string,
    pub mBeginningGap: string,
    pub mMiddleGap: string,
    pub mEndGap: string,
}

#[derive(Default, Debug)]
pub struct SAlignmentFile {
    pub mIds: Vec<SLineInfo>,
    pub mSequences: Vec<string>,
    pub mDeflines: Vec<SLineInfo>,
}

impl SAlignmentFile {
    pub fn num_deflines(&self) -> usize {
        self.mDeflines.len()
    }
    pub fn num_sequences(&self) -> usize {
        self.mSequences.len()
    }
}

fn get_scanner_for_format(format: EAlignFormat) -> Box<dyn IAlnScanner> {
    match format {
        EAlignFormat::UNKNOWN => Box::new(CAlnScanner::default()),
        EAlignFormat::PHYLIP => Box::new(CAlnScannerPhylip::default()),
        EAlignFormat::FASTAGAP => Box::new(CAlnScannerFastaGap::default()),
        EAlignFormat::CLUSTAL => Box::new(CAlnScannerClustal::default()),
        EAlignFormat::SEQUIN => Box::new(CAlnScannerSequin::default()),
        EAlignFormat::NEXUS => Box::new(CAlnScannerNexus::default()),
        EAlignFormat::MULTALIN => Box::new(CAlnScannerMultAlign::default()),
    }
}

/// `ReadAlignmentFile(istr, gen_local_ids, use_nexus_info, ...)`, which ignores these two
pub fn read_alignment_file(istr: &mut CNcbiIstream, sequence_info: &mut CSequenceInfo, alignment_info: &mut SAlignmentFile) -> TAlnResult<bool> {
    if sequence_info.mAlphabet.is_empty() {
        return Ok(false);
    }
    let mut i_str = CPeekAheadStream::new(istr);
    let format = CAlnFormatGuesser::get_format(&mut i_str);
    get_scanner_for_format(format).process_alignment_file(sequence_info, &mut i_str, alignment_info)?;
    Ok(true)
}
