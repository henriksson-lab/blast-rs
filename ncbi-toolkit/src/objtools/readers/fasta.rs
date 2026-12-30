//! objtools/readers/fasta: `CFastaReader`, for reading (extended) FASTA.
//!
//! The virtual methods that BLAST's readers replace, and those that call them, are in the trait `IFastaReader`; a
//! derived reader has a `CFastaReader` and implements the trait.
//!
//! Left out, as BLAST doesn't use them: sets of aligned sequences, modifiers in the title (`fAddMods`), checks for
//! duplicate ids and bad residues (`fUniqueIDs`, `fValidate`), evidence for gaps from the caller, several masks at
//! once (`SaveMasks`), progress messages, the message listener, and the functions that index a file.
use super::fasta_exception::SBadResiduePositions;
use super::fasta_reader_utils::*;
use super::line_error::ILineError::{self, EProblem};
use super::mod_reader::CTitleParser;
use super::reader_exception::CObjReaderParseException;
use crate::corelib::ncbidiag::{EDiagSev, eDiag_Error, eDiag_Warning, log_post_x};
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::{CTempString, NStr, find, isspace};
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::{NPOS, string};
use crate::objects::seq::seq_gap::{ELinkEvid::*, canonicalize_string};
use crate::objects::*;
use crate::serial::CEnumeratedTypeValues;
use crate::util::format_guess::*;
use crate::util::line_reader::ILineReader;
use crate::{NCBI_THROW2, STR};
use std::collections::BTreeSet;

pub const Objtools_Rd_Fasta: i32 = 1431;

const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

pub type TFlags = i64;

struct SGap {
    /// 0-based, and NOT counting previous gaps
    m_uPos: TSeqPos,
    /// 0: unknown size
    m_uLen: TSeqPos,
    /// `eKnownSize_Yes`
    m_eKnownSize: bool,
    #[allow(dead_code)] // for a message listener, which no program has
    m_uLineNumber: u64,
    m_pGapType: Option<CSeq_gap_EType>,
    m_setOfLinkageEvidence: BTreeSet<CLinkage_evidence_EType>,
}

/// Base class for reading FASTA sequences.
pub struct CFastaReader {
    m_iFlags: CReaderBase::TReaderFlags,
    m_LineReader: Box<dyn ILineReader>,
    m_Flags: TFlags,
    m_CurrentSeq: CBioseq,
    /// `m_CurrentSeq->GetInst().IsSetMol()`
    m_IsSetMol: bool,
    m_CurrentMask: Option<CSeq_loc>,
    /// `SaveMask()` was called for the next sequence
    m_NextMask: bool,
    m_IDGenerator: CSeqIdGenerator,
    m_SeqData: string,
    m_Gaps: Vec<SGap>,
    /// does not count gaps
    m_CurrentPos: TSeqPos,
    m_MaskRangeStart: TSeqPos,
    m_CurrentGapLength: TSeqPos,
    m_TotalGapLength: TSeqPos,
    m_gapNmin: TSeqPos,
    m_gap_Unknown_length: TSeqPos,
    m_CurrentGapChar: u8,
    m_BestID: Option<CSeq_id>,
    m_MaxIDLength: u32,
    m_bModifiedMaxIdLength: bool,
    m_CurrentSeqTitles: Vec<SLineTextAndLoc>,
    m_ignorable: Vec<EProblem>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum EPosType {
    /// for finding the residue in m_SeqData
    eRawPos,
    ePosWithGaps,
}
use EPosType::*;

/// Shorthand for the warning macros, without the unused parts of the message.
macro_rules! FASTA_WARNING {
    ($self:expr, $problem:ident, $msg:expr) => {
        $self.post_warning(eDiag_Warning, 0, $msg.as_ref(), CObjReaderParseException::eFormat, ILineError::$problem)?
    };
}

macro_rules! FASTA_ERROR {
    ($self:expr, $line:expr, $msg:expr, $code:ident) => {
        $self.post_warning(eDiag_Error, $line, $msg.as_ref(), CObjReaderParseException::$code, ILineError::eProblem_GeneralParsingError)?
    };
}

impl CFastaReader {
    /// Assume nucs unless accns indicate otherwise
    pub const fAssumeNuc: TFlags = 1 << 0;
    /// Assume prots unless accns indicate otherwise
    pub const fAssumeProt: TFlags = 1 << 1;
    /// Force specified type regardless of accession
    pub const fForceType: TFlags = 1 << 2;
    /// Generate an ID (whole defline -> title)
    pub const fNoParseID: TFlags = 1 << 3;
    /// Make a delta sequence if gaps found
    pub const fParseGaps: TFlags = 1 << 4;
    /// Just read the first sequence found
    pub const fOneSeq: TFlags = 1 << 5;
    /// Parse the deflines but skip the data
    pub const fNoSeqData: TFlags = 1 << 7;
    /// Reject deflines that lack IDs
    pub const fRequireID: TFlags = 1 << 8;
    /// Don't require a leading defline
    pub const fDLOptional: TFlags = 1 << 9;
    /// Try to identify raw accessions
    pub const fParseRawID: TFlags = 1 << 10;
    /// Skip (rudimentary) body content check
    pub const fSkipCheck: TFlags = 1 << 11;
    /// Don't split out ambiguous sequence regions
    pub const fNoSplit: TFlags = 1 << 12;
    /// Check (alphabetic) residue validity
    pub const fValidate: TFlags = 1 << 13;
    /// Forbid duplicate IDs
    pub const fUniqueIDs: TFlags = 1 << 14;
    /// Assume no typos when guessing sequence type
    pub const fStrictGuess: TFlags = 1 << 15;
    /// Use legacy heuristic for guessing seq. type
    pub const fLaxGuess: TFlags = 1 << 16;
    /// Parse defline mods and add to SeqEntry
    pub const fAddMods: TFlags = 1 << 17;
    /// Parse runs of Ns when splitting data
    pub const fLetterGaps: TFlags = 1 << 18;
    /// Don't save raw deflines in User-objects
    pub const fNoUserObjs: TFlags = 1 << 19;
    /// Don't reencode at all, just parse
    pub const fLeaveAsText: TFlags = 1 << 22;
    /// Just check local IDs' first characters
    pub const fQuickIDCheck: TFlags = 1 << 23;
    /// If Prot, use iupacaa instead of the default ncbieaa.
    pub const fUseIupacaa: TFlags = 1 << 24;
    /// When a hyphen is encountered in seq data, ignore it but warn.
    pub const fHyphensIgnoreAndWarn: TFlags = 1 << 25;
    /// If no residues found do not raise an error
    pub const fDisableNoResidues: TFlags = 1 << 26;
    /// No ranges in seq-ids. Ranges part of seq-id instead.
    pub const fDisableParseRange: TFlags = 1 << 27;
    /// Ignore mods entirely. Incompatible with fAddMods.
    pub const fIgnoreMods: TFlags = 1 << 28;

    pub fn new(reader: Box<dyn ILineReader>, flags: TFlags) -> Self {
        assert!(flags & (Self::fAddMods | Self::fValidate | Self::fUniqueIDs) == 0, "CFastaReader: flag not translated");
        CFastaReader {
            m_iFlags: 0,
            m_LineReader: reader,
            m_Flags: flags,
            m_CurrentSeq: CBioseq::default(),
            m_IsSetMol: false,
            m_CurrentMask: None,
            m_NextMask: false,
            m_IDGenerator: CSeqIdGenerator::new(1, b"", b""),
            m_SeqData: string::new(),
            m_Gaps: Vec::new(),
            m_CurrentPos: 0,
            m_MaskRangeStart: kInvalidSeqPos,
            m_CurrentGapLength: 0,
            m_TotalGapLength: 0,
            m_gapNmin: 0,
            m_gap_Unknown_length: 0,
            m_CurrentGapChar: 0,
            m_BestID: None,
            m_MaxIDLength: u32::MAX,
            m_bModifiedMaxIdLength: false,
            m_CurrentSeqTitles: Vec::new(),
            m_ignorable: Vec::new(),
        }
    }

    /// Indicates (negatively) whether there is any more input.
    pub fn at_eof(&mut self) -> bool {
        self.m_LineReader.at_eof()
    }

    pub fn get_flags(&self) -> TFlags {
        self.m_Flags
    }

    pub fn test_flag(&self, flag: TFlags) -> bool {
        self.m_Flags & flag != 0
    }

    pub fn get_line_reader(&mut self) -> &mut dyn ILineReader {
        &mut *self.m_LineReader
    }

    pub fn line_number(&self) -> u64 {
        self.m_LineReader.get_line_number()
    }

    /// `*++GetLineReader()`
    fn x_next_line(&mut self) -> Result<string, CException> {
        self.m_LineReader.advance();
        self.m_LineReader.check_failure()?;
        Ok(self.m_LineReader.get_current_line().to_vec())
    }

    pub fn set_current_seq(&mut self) -> &mut CBioseq {
        &mut self.m_CurrentSeq
    }

    /// `SetCurrentSeq().SetInst().SetMol(mol)`
    pub fn set_mol(&mut self, mol: CSeq_inst_EMol) {
        self.m_CurrentSeq.inst.mol = mol;
        self.m_IsSetMol = true;
    }

    /// Directs the *following* call to ReadOneSeq to note the locations of lowercase letters. The original returns
    /// the location, which the reader fills in; here `take_mask` returns it after the call.
    pub fn save_mask(&mut self) {
        self.m_NextMask = true;
    }

    pub fn take_mask(&mut self) -> Option<CSeq_loc> {
        self.m_CurrentMask.take()
    }

    pub fn set_id_generator(&mut self, generator: CSeqIdGenerator) {
        self.m_IDGenerator = generator;
    }

    /// If this is set, an exception will be thrown if a Sequence ID exceeds the given length.
    pub fn set_max_id_length(&mut self, max_len: u32) {
        self.m_MaxIDLength = max_len;
        self.m_bModifiedMaxIdLength = true;
    }

    /// In case of gapNmin>0 runs of N (or X) shorter than it aren't gaps; those of `gap_Unknown_length` have unknown
    /// size.
    pub fn set_min_gaps(&mut self, gap_nmin: TSeqPos, gap_unknown_length: TSeqPos) {
        self.m_gapNmin = gap_nmin;
        self.m_gap_Unknown_length = gap_unknown_length;
    }

    pub fn ignore_problem(&mut self, problem: EProblem) {
        self.m_ignorable.push(problem);
    }

    /// ID to use for deltas in FASTA
    pub fn get_best_id(&self) -> Result<&CSeq_id, CException> {
        deref(self.m_BestID.as_ref())
    }

    pub fn get_current_pos(&self, pos_type: EPosType) -> TSeqPos {
        match pos_type {
            ePosWithGaps => self.m_CurrentPos.wrapping_add(self.m_TotalGapLength),
            eRawPos => self.m_CurrentPos,
        }
    }

    /// Writes a warning, or returns the exception for an error.
    fn post_warning(&self, e_severity: EDiagSev, u_line_num: u64, message: &[u8], e_err_code: i32, e_problem: EProblem) -> Result<(), CException> {
        if self.m_ignorable.contains(&e_problem) {
            // this is a problem that should be ignored
            return Ok(());
        }
        if e_severity <= eDiag_Warning {
            log_post_x(Objtools_Rd_Fasta, 1, eDiag_Warning, message);
            return Ok(());
        }
        Err(CException::new(file!(), line!(), "CObjReaderParseException", e_err_code, message.to_vec())
            .code_string(CObjReaderParseException::err_code_string(e_err_code))
            .parse_pos(u_line_num))
    }

    fn x_set_seq_mol(ids: &[CSeq_id]) -> Option<CSeq_inst_EMol> {
        for id in ids {
            let acc_info = id.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
            if acc_info & CSeq_id::fAcc_nuc != 0 {
                return Some(CSeq_inst::eMol_na);
            }
            if acc_info & CSeq_id::fAcc_prot != 0 {
                return Some(CSeq_inst::eMol_aa);
            }
        }
        None
    }

    /// Load defline info into *m_CurrentSeq.
    fn parse_def_line(&mut self, s: CTempString) -> Result<(), CException> {
        let parse_info = SDeflineParseInfo {
            fBaseFlags: self.m_iFlags,
            fFastaFlags: self.m_Flags,
            maxIdLength: if self.m_bModifiedMaxIdLength { self.m_MaxIDLength } else { 0 },
            lineNumber: self.line_number(),
        };
        let mut data = SDeflineData::default();
        CFastaDeflineReader::parse_defline(s, &parse_info, &mut data)?;

        self.m_CurrentSeqTitles = std::mem::take(&mut data.titles);
        if data.ids.is_empty() {
            if self.test_flag(Self::fRequireID) {
                let n = self.line_number();
                FASTA_ERROR!(self, n, format!("CFastaReader: Defline lacks a proper ID around line {n}"), eNoIDs);
            }
        } else if !self.test_flag(Self::fForceType) {
            // Does any ID imply a specific type?
            if let Some(mol) = Self::x_set_seq_mol(&data.ids) {
                self.set_mol(mol);
            }
        }

        self.post_process_ids(data.ids, data.has_range, data.range_start, data.range_end);

        self.m_BestID = find_best_choice(&self.m_CurrentSeq.id, CSeq_id::best_rank_score).cloned();

        if !self.test_flag(Self::fNoUserObjs) {
            // store the raw defline in a User-object for reference
            let user = CUser_object {
                type_: CObject_id::e_Str(b"CFastaReader".to_vec()),
                data: vec![CUser_field {
                    label: CObject_id::e_Str(b"DefLine".to_vec()),
                    num: None,
                    data: CUser_field_C_Data::e_Str(NStr::printable_string(s, 0)),
                }],
                ..Default::default()
            };
            self.x_push_desc(CSeqdesc::e_User(user));
        }
        Ok(())
    }

    fn x_push_desc(&mut self, desc: CSeqdesc) {
        self.m_CurrentSeq.descr.get_or_insert_default().0.push(desc);
    }

    fn post_process_ids(&mut self, defline_ids: Vec<CSeq_id>, has_range: bool, range_start: TSeqPos, range_end: TSeqPos) {
        if defline_ids.is_empty() {
            self.generate_id();
        } else {
            self.m_CurrentSeq.id = defline_ids;
        }

        if has_range {
            // generate a new ID, and record its relation to the given one(s).
            let old_id = find_best_choice(&self.m_CurrentSeq.id, CSeq_id::best_rank_score).cloned().unwrap_or_default();
            self.m_CurrentSeq.id.clear();
            self.generate_id();
            let align = Self::x_create_alignment(old_id, self.m_CurrentSeq.id[0].clone(), range_start, range_end);
            self.m_CurrentSeq.inst.hist.get_or_insert_default().assembly.get_or_insert_default().push(align);
        }
    }

    fn x_create_alignment(old_id: CSeq_id, new_id: CSeq_id, range_start: TSeqPos, range_end: TSeqPos) -> CSeq_align {
        let mut denseg = CDense_seg { numseg: 1, dim: Some(2), ids: vec![new_id, old_id], starts: vec![0, range_start as TSignedSeqPos], ..Default::default() };
        if range_start > range_end {
            // negative strand
            denseg.lens.push(range_start.wrapping_add(1).wrapping_sub(range_end));
            denseg.strands = Some(vec![eNa_strand_plus, eNa_strand_minus]);
        } else {
            denseg.lens.push(range_end.wrapping_add(1).wrapping_sub(range_start));
        }
        CSeq_align { type_: CSeq_align::eType_partial, dim: Some(2), segs: CSeq_align_C_Segs::e_Denseg(denseg), ..Default::default() }
    }

    fn generate_id(&mut self) {
        let id = self.m_IDGenerator.generate_id(true);
        self.m_CurrentSeq.id.push(id);
    }

    /// Load the title into the current sequence.
    fn parse_title(&mut self, line_info: &SLineTextAndLoc) -> Result<(), CException> {
        const kWarnTitleLength: usize = 1000;
        let text = &line_info.m_sLineText;
        if text.len() > kWarnTitleLength {
            FASTA_WARNING!(self, eProblem_TooLong, format!("FASTA-Reader: Title is very long: {} characters (max is {kWarnTitleLength})", text.len()));
        }

        self.create_warnings_for_seq_data_in_title(text)?;
        self.x_apply_mods(text)
    }

    fn x_apply_mods(&mut self, title: CTempString) -> Result<(), CException> {
        if !self.test_flag(Self::fIgnoreMods) && CTitleParser::has_mods(title) {
            FASTA_WARNING!(
                self,
                eProblem_ModifierFoundButNoneExpected,
                "FASTA-Reader: Ignoring FASTA modifier(s) found because the input was not expected to have any."
            );
        }
        let processed_title = NStr::truncate_spaces(title);
        if !processed_title.is_empty() {
            self.x_push_desc(CSeqdesc::e_Title(processed_title.to_vec()));
        }
        Ok(())
    }

    /// Make sure reasonable data line.
    fn check_data_line(&mut self, s: CTempString) -> Result<(), CException> {
        // make sure the first data line has at least SOME resemblance to actual sequence data.
        if self.test_flag(Self::fSkipCheck) || !self.m_SeqData.is_empty() {
            return Ok(());
        }
        let b_ignore_hyphens = self.test_flag(Self::fHyphensIgnoreAndWarn);
        let (mut good, mut bad) = (0usize, 0usize);
        // in case the data has huge sequences all on the first line we do need a cutoff and "70" seems reasonable
        // since it's the default width of CFastaOstream (as of 2017-03-09)
        let len_to_check = s.len().min(70);
        let b_is_nuc = (self.test_flag(Self::fAssumeNuc) && self.test_flag(Self::fForceType)) || (self.m_IsSetMol && self.m_CurrentSeq.is_na());
        let mut ambig_nuc = 0usize;
        for &c in &s[..len_to_check] {
            if c.is_ascii_alphabetic() || c == b'*' {
                good += 1;
                if b_is_nuc && s_ascii_is_ambig_nuc(c) {
                    ambig_nuc += 1;
                }
            } else if c == b'-' {
                if !b_ignore_hyphens {
                    good += 1;
                }
                // if bIgnoreHyphens == true, the warning is given elsewhere
            } else if isspace(c) || c.is_ascii_digit() {
                // treat whitespace and digits as neutral
            } else if c == b';' {
                break; // comment -- ignore rest of line
            } else {
                bad += 1;
            }
        }
        if bad >= good / 3 && (len_to_check > 3 || good == 0 || bad > good) {
            let n = self.line_number();
            FASTA_ERROR!(
                self,
                n,
                format!("CFastaReader: Near line {n}, there's a line that doesn't look like plausible data, but it's not marked as defline or comment."),
                eFormat
            );
        }
        // warn if more than a certain percentage is ambiguous
        const kWarnPercentAmbiguous: usize = 40; // e.g. "40" means "40%"
        let percent_ambig = if good == 0 { 100 } else { (ambig_nuc * 100) / good };
        if len_to_check > 3 && percent_ambig > kWarnPercentAmbiguous {
            FASTA_WARNING!(
                self,
                eProblem_TooManyAmbiguousResidues,
                format!("FASTA-Reader: Start of first data line in seq is about {percent_ambig}% ambiguous nucleotides (shouldn't be over {kWarnPercentAmbiguous}%)")
            );
        }
        Ok(())
    }

    /// The end of `AssembleSeq`: puts the data into the sequence, which has its type now.
    fn x_set_seq_data(&mut self) -> Result<(), CException> {
        let format = if self.m_CurrentSeq.inst.is_aa() {
            if self.test_flag(Self::fUseIupacaa) { CSeq_data_E_Choice::e_Iupacaa } else { CSeq_data_E_Choice::e_Ncbieaa }
        } else {
            CSeq_data_E_Choice::e_Iupacna
        };

        if !self.test_flag(Self::fParseGaps) && self.m_TotalGapLength > 0 {
            // Encode virtual gaps as runs of Ns or Xs
            let gap_char = if self.m_CurrentSeq.inst.is_aa() { b'X' } else { b'N' };
            let mut pos = 0;
            let mut new_data = string::with_capacity(self.get_current_pos(ePosWithGaps) as usize);
            for gap in &self.m_Gaps {
                // since we're not parsing gaps, the mods are lost
                let b_has_specified_gap_type = gap.m_pGapType.is_some_and(|t| t != CSeq_gap::eType_unknown);
                let b_has_specified_link_evid = gap.m_setOfLinkageEvidence.iter().any(|&e| e != CLinkage_evidence::eType_unspecified);
                if b_has_specified_gap_type || b_has_specified_link_evid {
                    FASTA_WARNING!(
                        self,
                        eProblem_ModifierFoundButNoneExpected,
                        "CFastaReader: Gap mods are ignored because gaps are becoming N's or X's in this case."
                    );
                }
                if gap.m_uPos as usize > pos {
                    new_data.extend_from_slice(&self.m_SeqData[pos..gap.m_uPos as usize]);
                    pos = gap.m_uPos as usize;
                }
                new_data.resize(new_data.len() + gap.m_uLen as usize, gap_char);
            }
            if self.m_CurrentPos as usize > pos {
                new_data.extend_from_slice(&self.m_SeqData[pos..self.m_CurrentPos as usize]);
            }
            self.m_SeqData = new_data;
            self.m_Gaps.clear();
            self.m_CurrentPos = self.m_CurrentPos.wrapping_add(self.m_TotalGapLength);
            self.m_TotalGapLength = 0;
            self.m_CurrentGapChar = 0;
        }

        let do_pack = !self.test_flag(Self::fLeaveAsText);
        if self.m_Gaps.is_empty() && self.m_SeqData.is_empty() {
            debug_assert!(self.m_TotalGapLength == 0);
            self.m_CurrentSeq.inst.length = Some(0);
            self.m_CurrentSeq.inst.repr = CSeq_inst::eRepr_virtual;
            // empty sequence triggers warning if seq data was expected
            if !self.test_flag(Self::fDisableNoResidues) && !self.test_flag(Self::fNoSeqData) {
                FASTA_ERROR!(self, self.line_number(), "FASTA-Reader: No residues given", eNoResidues);
            }
        } else if self.m_Gaps.is_empty() && self.test_flag(Self::fNoSplit) {
            let length = self.get_current_pos(eRawPos);
            let mut data = CSeq_data::new(std::mem::take(&mut self.m_SeqData), format)?;
            if do_pack {
                CSeqportUtil::pack(&mut data, length)?;
            }
            let inst = &mut self.m_CurrentSeq.inst;
            inst.length = Some(length);
            inst.repr = CSeq_inst::eRepr_raw;
            inst.seq_data = Some(data);
        } else {
            let mut delta_ext = CDelta_ext::default();
            let length = self.get_current_pos(ePosWithGaps);
            self.m_CurrentSeq.inst.repr = CSeq_inst::eRepr_delta;
            self.m_CurrentSeq.inst.length = Some(length);
            let n = self.m_Gaps.len();
            if n == 0 || self.m_Gaps[0].m_uPos > 0 {
                let end = if n > 0 { self.m_Gaps[0].m_uPos } else { length };
                let chunk = &self.m_SeqData[..self.m_SeqData.len().min(end as usize)];
                delta_ext.add_and_split(chunk, format, chunk.len() as TSeqPos, false, do_pack)?;
            }

            for (i, gap) in self.m_Gaps.iter().enumerate() {
                delta_ext.0.push(if gap.m_uLen == 0 {
                    // totally unknown
                    CDelta_seq::e_Loc(CSeq_loc::e_Null(()))
                } else {
                    // has a nominal length (normally 100)
                    let mut literal = CSeq_literal { length: gap.m_uLen, ..Default::default() };
                    if !gap.m_eKnownSize {
                        literal.fuzz = Some(CInt_fuzz::e_Lim(CInt_fuzz::eLim_unk));
                    }
                    if gap.m_pGapType.is_some() || !gap.m_setOfLinkageEvidence.is_empty() {
                        let mut seq_gap = CSeq_gap { type_: gap.m_pGapType.unwrap_or(CSeq_gap::eType_unknown), ..Default::default() };
                        // linkage
                        if !gap.m_setOfLinkageEvidence.is_empty() {
                            // Linkage always seems to be "linked" when linkage-evidence is set.
                            seq_gap.linkage = Some(CSeq_gap::eLinkage_linked);
                            seq_gap.linkage_evidence = Some(gap.m_setOfLinkageEvidence.iter().map(|&type_| CLinkage_evidence { type_, ..Default::default() }).collect());
                        }
                        literal.seq_data = Some(CSeq_data::e_Gap(seq_gap));
                    }
                    CDelta_seq::e_Literal(literal)
                });
                let next_start = if i == n - 1 { self.m_CurrentPos } else { self.m_Gaps[i + 1].m_uPos };
                if next_start != gap.m_uPos {
                    let chunk = &self.m_SeqData[gap.m_uPos as usize..next_start as usize];
                    delta_ext.add_and_split(chunk, format, chunk.len() as TSeqPos, false, do_pack)?;
                }
            }
            if delta_ext.0.len() == 1 {
                // simplify -- just one piece
                self.m_CurrentSeq.inst.repr = CSeq_inst::eRepr_raw;
                self.m_CurrentSeq.inst.seq_data = Some(match delta_ext.0.pop() {
                    Some(CDelta_seq::e_Literal(CSeq_literal { seq_data: Some(data), .. })) => data,
                    _ => CSeq_data::default(),
                });
            } else {
                self.m_CurrentSeq.inst.ext = Some(CSeq_ext::e_Delta(delta_ext));
            }
        }
        Ok(())
    }

    /// `sRefineNaMol`
    fn x_refine_na_mol(&mut self) -> bool {
        let seq_data = &self.m_SeqData[..self.m_SeqData.len().min(4096)];
        let has_t = seq_data.iter().any(|&c| c == b't' || c == b'T');
        let has_u = seq_data.iter().any(|&c| c == b'u' || c == b'U');

        if has_t && !has_u {
            self.set_mol(CSeq_inst::eMol_dna);
            self.x_push_desc(CSeqdesc::e_Molinfo(CMolInfo { biomol: Some(CMolInfo::eBiomol_genomic), ..Default::default() })); // RW-931
            return true;
        }
        if has_u && !has_t {
            self.set_mol(CSeq_inst::eMol_rna);
            return true;
        }
        false
    }

    /// Returns true if there was a warning
    fn create_warnings_for_seq_data_in_title(&self, s_line_text: CTempString) -> Result<bool, CException> {
        // check for nuc or aa sequences at the end of the title
        const kWarnNumNucCharsAtEnd: usize = 20;
        const kWarnAminoAcidCharsAtEnd: usize = 50;

        let length = s_line_text.len();
        let mut pos_to_check = length - 1;

        if length > kWarnNumNucCharsAtEnd && !self.test_flag(Self::fAssumeProt) {
            // find last non-nuc character, within the last kWarnNumNucCharsAtEnd characters
            let last_pos_to_check_for_nuc = length - kWarnNumNucCharsAtEnd;
            while pos_to_check >= last_pos_to_check_for_nuc {
                if !matches!(s_line_text[pos_to_check], b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') {
                    // found a character which is not an unambiguous nucleotide
                    break;
                }
                pos_to_check -= 1;
            }
            if pos_to_check < last_pos_to_check_for_nuc {
                FASTA_WARNING!(
                    self,
                    eProblem_UnexpectedNucResidues,
                    format!(
                        "FASTA-Reader: Title ends with at least {kWarnNumNucCharsAtEnd} valid nucleotide characters.  Was the sequence accidentally put in the title line?"
                    )
                );
                return Ok(true); // found problem
            }
        }

        if length > kWarnAminoAcidCharsAtEnd && !self.test_flag(Self::fAssumeNuc) {
            // check for aa's at the end of the title. for efficiency, continue where the nuc search left off, since
            // we know that nucs are also valid aa's
            let last_pos_to_check_for_amino_acid = length - kWarnAminoAcidCharsAtEnd;
            while pos_to_check >= last_pos_to_check_for_amino_acid {
                // can't just use "isalpha" in case it includes characters with diacritics
                if !s_line_text[pos_to_check].is_ascii_alphabetic() {
                    break;
                }
                pos_to_check -= 1;
            }
            if pos_to_check < last_pos_to_check_for_amino_acid {
                FASTA_WARNING!(
                    self,
                    eProblem_UnexpectedAminoAcids,
                    format!(
                        "FASTA-Reader: Title ends with at least {kWarnAminoAcidCharsAtEnd} valid amino acid characters.  Was the sequence accidentally put in the title line?"
                    )
                );
                return Ok(true); // found problem
            }
        }
        Ok(false)
    }

    /// `x_NucOrProt`
    fn x_nuc_or_prot(&self) -> &'static str {
        if !self.m_IsSetMol {
            ""
        } else if self.m_CurrentSeq.inst.is_aa() {
            "protein "
        } else {
            "nucleotide "
        }
    }
}

fn s_ascii_is_ambig_nuc(c: u8) -> bool {
    matches!(c.to_ascii_uppercase(), b'U' | b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' | b'N')
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ECharType {
    /// most characters are here: normal residues that aren't gaps
    eCharType_NormalNonGap,
    /// lowercase, which are masked
    eCharType_MaskedNonGap,
    eCharType_Gap,
    eCharType_HyphenToIgnoreAndWarn,
    /// ignore rest of line after a semicolon
    eCharType_Comment,
    /// catch-all for invalid characters
    eCharType_Bad,
}
use ECharType::*;

/// What `CFastaReader` does through its virtual methods.
pub trait IFastaReader: Send {
    fn fasta(&mut self) -> &mut CFastaReader;

    /// Read a single effective sequence, which may turn out to be a segmented set.
    fn read_one_seq(&mut self) -> Result<CSeq_entry, CException> {
        self.fasta_read_one_seq()
    }

    /// `CFastaReader::ReadOneSeq`
    fn fasta_read_one_seq(&mut self) -> Result<CSeq_entry, CException> {
        let r = self.fasta();
        r.m_CurrentSeq = CBioseq::default();
        r.m_IsSetMol = false;
        // m_CurrentSeq->SetInst().SetMol(CSeq_inst::eMol_not_set); if left unset, it is a mandatory field
        r.m_SeqData.clear();
        r.m_Gaps.clear();
        r.m_CurrentPos = 0;
        r.m_BestID = None;
        r.m_MaskRangeStart = kInvalidSeqPos;
        r.m_CurrentMask = std::mem::take(&mut r.m_NextMask).then_some(CSeq_loc::e_Null(()));
        r.m_CurrentGapLength = 0;
        r.m_TotalGapLength = 0;
        r.m_CurrentGapChar = 0;
        r.m_CurrentSeqTitles.clear();

        let mut need_defline = true;
        loop {
            let r = self.fasta();
            if r.at_eof() {
                break;
            }
            let c = r.m_LineReader.peek_char();
            if r.at_eof() {
                let n = r.line_number();
                FASTA_ERROR!(r, n, format!("CFastaReader: Unexpected end-of-file around line {n}"), eEOF);
                break;
            }
            if c == b'>' {
                let mut next_line = r.x_next_line()?;
                if next_line.starts_with(b">?_") {
                    next_line.drain(1..3);
                }
                if next_line.starts_with(b">?") {
                    // This is the start of an assembly gap line, so let normal data processing handle it.
                    r.m_LineReader.unget_line();
                } else if need_defline {
                    r.parse_def_line(&next_line)?;
                    need_defline = false;
                    continue;
                } else {
                    // start of the next sequence
                    r.m_LineReader.unget_line();
                    break;
                }
            }

            let next_line = r.x_next_line()?;
            let mut line = NStr::truncate_spaces(&next_line);
            if line.is_empty() {
                continue; // ignore lines containing only whitespace
            }
            let c = line[0];

            if c == b'!' || c == b'#' || c == b';' {
                // no content, just a comment or blank line
                continue;
            } else if need_defline {
                if r.test_flag(CFastaReader::fDLOptional) {
                    r.parse_def_line(b">")?;
                    need_defline = false;
                } else {
                    let line_num = r.line_number();
                    r.m_LineReader.unget_line();
                    NCBI_THROW2!(
                        CObjReaderParseException,
                        eNoDefline,
                        format!("CFastaReader: Input doesn't start with a defline or comment around line {line_num}"),
                        line_num
                    );
                }
            }

            if !r.test_flag(CFastaReader::fNoSeqData) {
                let strmodified;
                if line.starts_with(b">?_") {
                    strmodified = STR!(">", &line[3..]);
                    line = &strmodified;
                }
                self.parse_data_line(line)?;
            }
        }

        let r = self.fasta();
        if need_defline && r.at_eof() {
            let n = r.line_number();
            FASTA_ERROR!(r, n, format!("CFastaReader: Expected defline around line {n}"), eEOF);
        }

        self.assemble_seq()?;
        Ok(CSeq_entry::e_Seq(std::mem::take(&mut self.fasta().m_CurrentSeq)))
    }

    /// Read multiple sequences (by default, as many as are available in the original.)
    fn read_set(&mut self, mut max_seqs: i32) -> Result<CSeq_entry, CException> {
        let mut entry = Vec::new();
        if self.fasta().test_flag(CFastaReader::fOneSeq) {
            max_seqs = 1;
        }
        let mut i = 0;
        while i < max_seqs && !self.fasta().at_eof() {
            match self.read_one_seq() {
                Ok(entry2) => {
                    if max_seqs == 1 {
                        return Ok(entry2);
                    }
                    entry.push(entry2);
                }
                Err(e) if e.is("CObjReaderParseException", CObjReaderParseException::eEOF) => break,
                Err(e) => return Err(e),
            }
            i += 1;
        }

        match entry.len() {
            0 => Ok(CSeq_entry::default()),
            1 => Ok(entry.pop().unwrap()),
            _ => Ok(CSeq_entry::e_Set(CBioseq_set { seq_set: entry, ..Default::default() }.into())),
        }
    }

    #[inline(always)]
    fn close_gap(&mut self, at_start_of_line: bool) {
        let len = self.fasta().m_CurrentGapLength;
        if len > 0 {
            self.x_close_gap(len, at_start_of_line);
            self.fasta().m_CurrentGapLength = 0;
        }
    }

    #[inline(always)]
    fn open_mask(&mut self) {
        let r = self.fasta();
        if r.m_MaskRangeStart == kInvalidSeqPos && r.m_CurrentMask.is_some() {
            self.x_open_mask();
        }
    }

    #[inline(always)]
    fn close_mask(&mut self) {
        if self.fasta().m_MaskRangeStart != kInvalidSeqPos {
            self.x_close_mask();
        }
    }

    fn x_open_mask(&mut self) {
        self.fasta_x_open_mask();
    }

    /// `CFastaReader::x_OpenMask`
    fn fasta_x_open_mask(&mut self) {
        let r = self.fasta();
        debug_assert!(r.m_MaskRangeStart == kInvalidSeqPos);
        r.m_MaskRangeStart = r.get_current_pos(ePosWithGaps);
    }

    fn x_close_mask(&mut self) {
        self.fasta_x_close_mask();
    }

    /// `CFastaReader::x_CloseMask`
    fn fasta_x_close_mask(&mut self) {
        let r = self.fasta();
        debug_assert!(r.m_MaskRangeStart != kInvalidSeqPos);
        let to = r.get_current_pos(ePosWithGaps).wrapping_sub(1);
        if let (Some(mask), Some(id)) = (&mut r.m_CurrentMask, &r.m_BestID) {
            if !matches!(mask, CSeq_loc::e_Packed_int(_)) {
                *mask = CSeq_loc::e_Packed_int(CPacked_seqint::default());
            }
            let CSeq_loc::e_Packed_int(ints) = mask else { unreachable!() };
            ints.add_interval(id, r.m_MaskRangeStart, to, eNa_strand_plus);
        }
        r.m_MaskRangeStart = kInvalidSeqPos;
    }

    /// Load data into m_SeqData.
    fn parse_data_line(&mut self, s: CTempString) -> Result<(), CException> {
        self.fasta_parse_data_line(s)
    }

    /// `CFastaReader::ParseDataLine`
    fn fasta_parse_data_line(&mut self, s: CTempString) -> Result<(), CException> {
        if s.starts_with(b">?") {
            return self.parse_gap_line(s);
        }

        let r = self.fasta();
        r.check_data_line(s)?;

        // most lines won't have a comment (';') so optimize for that case as much as possible
        let s_len = s.len();
        if r.m_SeqData.capacity() < r.m_SeqData.len() + s_len {
            // ensure exponential capacity growth to avoid quadratic runtime
            let additional = 2 * r.m_SeqData.capacity().max(s_len) - r.m_SeqData.len();
            r.m_SeqData.reserve_exact(additional);
        }

        if r.m_Flags & (CFastaReader::fSkipCheck | CFastaReader::fParseGaps | CFastaReader::fValidate) == CFastaReader::fSkipCheck && r.m_CurrentMask.is_none() {
            // copy everything
            let pos = find(s, b';', 0).min(s_len);
            r.m_SeqData.extend_from_slice(&s[..pos]);
            r.m_CurrentPos += pos as TSeqPos;
            return Ok(());
        }

        // we're treating it as nuc if either a type is set that is nuc, or the flags say so
        let b_is_nuc = if !r.test_flag(CFastaReader::fForceType) && r.m_IsSetMol { r.m_CurrentSeq.is_na() } else { r.test_flag(CFastaReader::fAssumeNuc) };

        r.m_SeqData.resize(r.m_CurrentPos as usize + s_len, 0);

        // these will stay as -1 and empty unless there's an error
        let mut bad_pos_line_num: i64 = -1;
        let mut bad_pos_vec: Vec<TSeqPos> = Vec::new();

        let b_hyphens_ignore_and_warn = r.test_flag(CFastaReader::fHyphensIgnoreAndWarn);
        let b_hyphens_are_gaps = r.test_flag(CFastaReader::fParseGaps) && !b_hyphens_ignore_and_warn;
        let b_allow_letter_gaps = r.test_flag(CFastaReader::fParseGaps) && r.test_flag(CFastaReader::fLetterGaps);

        let mut b_ignorable_hyphen_seen = false;

        let mut pos = 0;
        while pos < s_len {
            let c = s[pos];
            // figure out exactly what to do with the character
            let char_type = match c {
                // uppercase that both alphabets have, except N
                b'A' | b'B' | b'C' | b'D' | b'G' | b'H' | b'K' | b'M' | b'R' | b'S' | b'T' | b'U' | b'V' | b'W' | b'Y' => eCharType_NormalNonGap,
                b'a' | b'b' | b'c' | b'd' | b'g' | b'h' | b'k' | b'm' | b'r' | b's' | b't' | b'u' | b'v' | b'w' | b'y' => eCharType_MaskedNonGap,
                b'E' | b'F' | b'I' | b'J' | b'L' | b'O' | b'P' | b'Q' | b'Z' | b'*' if b_is_nuc => eCharType_Bad,
                b'E' | b'F' | b'I' | b'J' | b'L' | b'O' | b'P' | b'Q' | b'Z' | b'*' => eCharType_NormalNonGap,
                b'e' | b'f' | b'i' | b'j' | b'l' | b'o' | b'p' | b'q' | b'z' if b_is_nuc => eCharType_Bad,
                b'e' | b'f' | b'i' | b'j' | b'l' | b'o' | b'p' | b'q' | b'z' => eCharType_MaskedNonGap,
                b'N' if b_is_nuc && b_allow_letter_gaps => eCharType_Gap,
                b'N' => eCharType_NormalNonGap,
                b'n' if b_is_nuc && b_allow_letter_gaps => eCharType_Gap,
                b'n' => eCharType_MaskedNonGap,
                b'X' | b'x' if b_is_nuc => eCharType_Bad,
                b'X' | b'x' if b_allow_letter_gaps => eCharType_Gap,
                b'X' => eCharType_NormalNonGap,
                b'x' => eCharType_MaskedNonGap,
                b'-' if b_hyphens_are_gaps => eCharType_Gap,
                b'-' if b_hyphens_ignore_and_warn => eCharType_HyphenToIgnoreAndWarn,
                b'-' => eCharType_NormalNonGap,
                b';' => eCharType_Comment,
                b'\t' | b'\n' | 0x0b | 0x0c | b'\r' | b' ' => {
                    pos += 1;
                    continue;
                }
                _ => eCharType_Bad,
            };

            match char_type {
                eCharType_NormalNonGap => {
                    self.close_gap(pos == 0);
                    let r = self.fasta();
                    let p = r.m_CurrentPos as usize;
                    r.m_SeqData[p] = c;
                    self.close_mask();
                    self.fasta().m_CurrentPos += 1;
                }
                eCharType_MaskedNonGap => {
                    self.close_gap(pos == 0);
                    let r = self.fasta();
                    let p = r.m_CurrentPos as usize;
                    r.m_SeqData[p] = c.to_ascii_uppercase();
                    self.open_mask();
                    self.fasta().m_CurrentPos += 1;
                }
                eCharType_Gap => {
                    self.close_mask();
                    let r = self.fasta();
                    // interpret runs of the same gap character as one gap
                    let mut pos2 = pos + 1;
                    while pos2 < s_len && s[pos2] == c {
                        pos2 += 1;
                    }
                    r.m_CurrentGapLength += (pos2 - pos) as TSeqPos;
                    r.m_CurrentGapChar = c.to_ascii_uppercase();
                    pos = pos2 - 1; // `- 1` compensates for the `pos += 1` below
                }
                eCharType_HyphenToIgnoreAndWarn => b_ignorable_hyphen_seen = true,
                eCharType_Comment => {
                    // artificially advance pos to the end to break the pos loop
                    pos = s_len;
                }
                eCharType_Bad => {
                    if bad_pos_line_num < 0 {
                        bad_pos_line_num = self.fasta().line_number() as i64;
                    }
                    bad_pos_vec.push(pos as TSeqPos);
                }
            }
            pos += 1;
        }

        let r = self.fasta();
        r.m_SeqData.truncate(r.m_CurrentPos as usize);

        if b_ignorable_hyphen_seen {
            debug_assert!(b_hyphens_ignore_and_warn);
            FASTA_WARNING!(r, eProblem_IgnoredResidue, format!("CFastaReader: Hyphens are invalid and will be ignored around line {}", r.line_number()));
        }

        // before throwing, be sure that we're in a valid state so that callers can parse multiple lines to get the
        // invalid residues in all of them.
        if !bad_pos_vec.is_empty() {
            let mut warn_strm = STR!("FASTA-Reader: Ignoring invalid ", r.x_nuc_or_prot(), "residues at position(s): ");
            SBadResiduePositions::new(bad_pos_vec, bad_pos_line_num as i32).convert_bad_indexes_to_string(&mut warn_strm, 1000);
            FASTA_WARNING!(r, eProblem_InvalidResidue, warn_strm);
        }
        Ok(())
    }

    fn x_close_gap(&mut self, len: TSeqPos, at_start_of_line: bool) {
        self.fasta_x_close_gap(len, at_start_of_line)
    }

    /// `CFastaReader::x_CloseGap`
    fn fasta_x_close_gap(&mut self, mut len: TSeqPos, at_start_of_line: bool) {
        let r = self.fasta();
        debug_assert!(len > 0 && r.test_flag(CFastaReader::fParseGaps));
        if r.m_CurrentGapLength < r.m_gapNmin {
            // the run of N is too short to be assumed as a gap, put it as is
            let (at, n) = (r.m_CurrentPos as usize, r.m_CurrentGapLength as usize);
            r.m_SeqData.resize(r.m_SeqData.len() + n, b'X');
            let gap_char = r.m_CurrentGapChar;
            r.m_SeqData[at..at + n].fill(gap_char);
            r.m_CurrentPos += r.m_CurrentGapLength;
            return;
        }

        let pos = r.get_current_pos(eRawPos);
        // Special case -- treat a lone hyphen at the end of a line as a gap of unknown length.
        // (do NOT treat a lone 'N' or 'X' as unknown length)
        let mut e_known_size = true;
        if len == r.m_gap_Unknown_length {
            e_known_size = false;
        } else if len == 1 && r.m_CurrentGapChar == b'-' {
            let l = r.m_SeqData.len() as TSeqPos;
            if l == pos || (l == pos + r.m_LineReader.get_current_line().len() as TSeqPos && at_start_of_line) {
                len = 0;
                e_known_size = false;
            }
        }

        let gap = SGap { m_uPos: pos, m_uLen: len, m_eKnownSize: e_known_size, m_uLineNumber: r.line_number(), m_pGapType: None, m_setOfLinkageEvidence: BTreeSet::new() };
        r.m_Gaps.push(gap);
        r.m_TotalGapLength += len;
        r.m_CurrentGapLength = 0;
    }

    /// e.g. ">?unk100"
    fn parse_gap_line(&mut self, line: CTempString) -> Result<(), CException> {
        debug_assert!(line.starts_with(b">?"));

        // just in case there's a gap before this one, even though the user should not do this.
        self.close_gap(false);

        let r = self.fasta();
        // sRemainingLine will hold the part of the line left to parse
        let mut s_remaining_line = NStr::truncate_spaces(&line[2..]);
        let u_pos = r.get_current_pos(eRawPos);

        // check if size is unknown
        let mut e_is_known = true;
        if s_remaining_line.starts_with(b"unk") {
            e_is_known = false;
            s_remaining_line = s_remaining_line[3..].trim_start_matches_space();
        }

        // extract the gap size
        let u_num_digits = s_remaining_line.iter().take_while(|c| c.is_ascii_digit()).count();
        let mut u_gap_size = NStr::string_to_uint(&s_remaining_line[..u_num_digits], 0, 10).unwrap_or(0);
        if u_gap_size == 0 {
            FASTA_WARNING!(r, eProblem_NonPositiveLength, format!("CFastaReader: Bad gap size at line {}", r.line_number()));
            // arbitrarily pick a size
            u_gap_size = 1;
        }
        s_remaining_line = s_remaining_line[u_num_digits..].trim_start_matches_space();

        // extract the raw key-value pairs for the gap
        let mut mod_key_value_multi_map: Vec<(CTempString, CTempString)> = Vec::new();
        while !s_remaining_line.is_empty() {
            let mut u_close_bracket_pos = NPOS;
            let mut u_pos_of_equal_sign = NPOS;
            if s_remaining_line.starts_with(b"[") {
                u_pos_of_equal_sign = find(s_remaining_line, b'=', 1);
            }
            if u_pos_of_equal_sign != NPOS {
                u_close_bracket_pos = find(s_remaining_line, b']', u_pos_of_equal_sign + 1);
            }
            if u_close_bracket_pos == NPOS {
                FASTA_WARNING!(r, eProblem_ParsingModifiers, format!("CFastaReader: Problem parsing gap mods at line {}", r.line_number()));
                break; // give up on mod-parsing
            }

            // extract the key and the value
            let s_key = NStr::truncate_spaces(&s_remaining_line[1..u_pos_of_equal_sign]);
            let s_value = NStr::truncate_spaces(&s_remaining_line[u_pos_of_equal_sign + 1..u_close_bracket_pos]);

            // remember the mod for later
            mod_key_value_multi_map.push((s_key, s_value));

            // prepare for the next loop around
            s_remaining_line = s_remaining_line[u_close_bracket_pos + 1..].trim_start_matches_space();
        }
        mod_key_value_multi_map.sort_by_key(|&(key, _)| key);

        // process the mods
        let mut b_conflicting_gap_types = false;
        let mut p_gap_type: Option<CSeq_gap_EType> = None;
        let mut e_link_evid = eLinkEvid_UnspecifiedOnly;
        let mut set_of_linkage_evidence: BTreeSet<CLinkage_evidence_EType> = BTreeSet::new();
        for &(s_key, s_value) in &mod_key_value_multi_map {
            let canonical_key = canonicalize_string(s_key);
            if canonical_key == b"gap-type" {
                match CSeq_gap::name_to_gap_type_info(s_value) {
                    Some(p_gap_type_info) => {
                        let e_gap_type = p_gap_type_info.m_eType;
                        match p_gap_type {
                            None => {
                                p_gap_type = Some(e_gap_type);
                                e_link_evid = p_gap_type_info.m_eLinkEvid;
                            }
                            // check if differs from existing gap type
                            Some(t) if t != e_gap_type => b_conflicting_gap_types = true,
                            _ => {}
                        }
                    }
                    None => FASTA_WARNING!(r, eProblem_ParsingModifiers, STR!("Unknown gap-type: ", s_value)),
                }
                continue;
            }

            if canonical_key == b"linkage-evidence" {
                // could be semi-colon separated
                for s_link_evid in NStr::split_views(s_value, b";", NStr::fSplit_MergeDelimiters | NStr::fSplit_Truncate) {
                    let name = canonicalize_string(s_link_evid);
                    match CLinkage_evidence_Type_values::VALUES.iter().find(|(n, _)| n.as_bytes() == name) {
                        Some(&(_, value)) => _ = set_of_linkage_evidence.insert(value),
                        None => FASTA_WARNING!(r, eProblem_ParsingModifiers, STR!("Unknown linkage-evidence: ", s_value)),
                    }
                }
                continue;
            }

            // unknown mod.
            FASTA_WARNING!(r, eProblem_UnrecognizedQualifierName, STR!("Unknown gap modifier name(s): ", s_key));
        }

        if b_conflicting_gap_types {
            FASTA_WARNING!(r, eProblem_ContradictoryModifiers, format!("There were conflicting gap-types around line {}", r.line_number()));
        }

        // now validate that the gap type and the linkage-evidence fit
        if p_gap_type.is_none() && !set_of_linkage_evidence.is_empty() {
            p_gap_type = Some(CSeq_gap::eType_unknown);
        }
        let unspecified = CLinkage_evidence::eType_unspecified;
        match e_link_evid {
            // only the "unspecified" linkage-evidence is allowed
            eLinkEvid_UnspecifiedOnly => {
                if set_of_linkage_evidence.is_empty() {
                    if p_gap_type.is_some() {
                        set_of_linkage_evidence.insert(unspecified);
                    }
                } else if set_of_linkage_evidence.iter().any(|&e| e != unspecified) {
                    FASTA_WARNING!(r, eProblem_ExtraModifierFound, "FASTA-Reader: Unknown gap-type can have linkage-evidence of type 'unspecified' only.");
                    set_of_linkage_evidence = BTreeSet::from([unspecified]);
                }
            }
            // no linkage-evidence is allowed
            eLinkEvid_Forbidden => {
                if !set_of_linkage_evidence.is_empty() {
                    FASTA_WARNING!(
                        r,
                        eProblem_ModifierFoundButNoneExpected,
                        "FASTA-Reader: This gap-type cannot have any linkage-evidence specified, so any will be ignored."
                    );
                    set_of_linkage_evidence.clear();
                }
            }
            // any linkage-evidence is allowed, and at least one is required
            eLinkEvid_Required => {
                if set_of_linkage_evidence.is_empty() {
                    set_of_linkage_evidence.insert(unspecified);
                }
                if set_of_linkage_evidence.iter().all(|&e| e == unspecified) {
                    FASTA_WARNING!(r, eProblem_ExpectedModifierMissing, "CFastaReader: This gap-type should have at least one specified linkage-evidence.");
                }
            }
        }

        let gap = SGap {
            m_uPos: u_pos,
            m_uLen: u_gap_size,
            m_eKnownSize: e_is_known,
            m_uLineNumber: r.line_number(),
            m_pGapType: p_gap_type,
            m_setOfLinkageEvidence: set_of_linkage_evidence,
        };
        r.m_TotalGapLength = r.m_TotalGapLength.wrapping_add(gap.m_uLen);
        r.m_Gaps.push(gap);
        Ok(())
    }

    /// Reformat and load data into m_CurrentSeq.
    fn assemble_seq(&mut self) -> Result<(), CException> {
        self.close_gap(false);
        self.close_mask();
        self.assign_mol_type()?;
        let r = self.fasta();
        for title in std::mem::take(&mut r.m_CurrentSeqTitles) {
            r.parse_title(&title)?;
        }
        r.x_set_seq_data()
    }

    /// Determine the current sequence's type (AA or NA).
    fn assign_mol_type(&mut self) -> Result<(), CException> {
        self.fasta_assign_mol_type()
    }

    /// `CFastaReader::AssignMolType`
    fn fasta_assign_mol_type(&mut self) -> Result<(), CException> {
        let r = self.fasta();
        let default_mol = match r.m_Flags & (CFastaReader::fAssumeNuc | CFastaReader::fAssumeProt) {
            CFastaReader::fAssumeNuc => CSeq_inst::eMol_na,
            CFastaReader::fAssumeProt => CSeq_inst::eMol_aa,
            _ => CSeq_inst::eMol_not_set,
        };
        let strictness = match r.m_Flags & (CFastaReader::fStrictGuess | CFastaReader::fLaxGuess) {
            CFastaReader::fStrictGuess => ESTStrictness::eST_Strict,
            CFastaReader::fLaxGuess => ESTStrictness::eST_Lax,
            _ => ESTStrictness::eST_Default,
        };

        if r.test_flag(CFastaReader::fForceType) {
            debug_assert!(default_mol != CSeq_inst::eMol_not_set);
            r.set_mol(default_mol);
            return Ok(());
        }
        if r.m_IsSetMol {
            if r.m_CurrentSeq.inst.mol == CSeq_inst::eMol_na && !r.m_SeqData.is_empty() {
                r.x_refine_na_mol();
            }
            // already found an informative ID
            return Ok(());
        }
        if r.m_SeqData.is_empty() {
            // Nothing else to go on, but that's OK (no sequence to worry about encoding); however, Seq-inst.mol is
            // still mandatory.
            r.set_mol(CSeq_inst::eMol_not_set);
            return Ok(());
        }

        // Do the residue frequencies suggest a specific type?
        let length = r.m_SeqData.len().min(4096);
        match CFormatGuess::sequence_type(&r.m_SeqData[..length], strictness) {
            ESequenceType::eNucleotide => {
                if !r.x_refine_na_mol() {
                    r.set_mol(CSeq_inst::eMol_na);
                }
            }
            ESequenceType::eProtein => r.set_mol(CSeq_inst::eMol_aa),
            _ => {
                if default_mol == CSeq_inst::eMol_not_set {
                    let n = r.line_number();
                    NCBI_THROW2!(
                        CObjReaderParseException,
                        eAmbiguous,
                        format!("CFastaReader: Unable to determine sequence type (is it nucleotide? protein?) around line {n}"),
                        n
                    );
                }
                r.set_mol(default_mol);
            }
        }
        Ok(())
    }
}

impl IFastaReader for CFastaReader {
    fn fasta(&mut self) -> &mut CFastaReader {
        self
    }
}

/// `NStr::TruncateSpacesInPlace(str, eTrunc_Begin)`
trait TruncBegin {
    fn trim_start_matches_space(&self) -> &Self;
}

impl TruncBegin for [u8] {
    fn trim_start_matches_space(&self) -> &[u8] {
        &self[self.iter().take_while(|&&c| isspace(c)).count()..]
    }
}
