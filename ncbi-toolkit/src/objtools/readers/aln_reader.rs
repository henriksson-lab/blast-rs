//! objtools/readers/aln_reader: multiple alignments as sequences and as a `Seq-entry`.
//!
//! Left out: what BLAST doesn't use, which is other validators of ids, the newer overload of `Read()`, the
//! alphabets and gaps of other formats, `CAlnError` with its container (nothing is ever put there), the
//! parts marked as deprecated or redundant, and error listeners (see `aln_errors`).
use super::aln_errors::EAlnSubcode::*;
use super::aln_errors::{CAlnErrorReporter, EAlnThrow, TAlnResult, stopper};
use super::alnread::{CSequenceInfo, SAlignmentFile, SLineInfo, read_alignment_file};
use super::mod_reader::{CModAdder, CModHandler, CTitleParser, TModList, default_mod_error_reporter};
use super::reader_exception::CObjReaderParseException;
use super::seqid_validate::CFastaIdValidate;
use crate::NCBI_THROW2;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::ncbiobj::deref;
use crate::corelib::ncbistr::NStr;
use crate::corelib::ncbistre::CNcbiIstream;
use crate::corelib::ncbiutil::find_best_choice;
use crate::corelib::string;
use crate::objects::*;
use crate::objects::seq::seqport_util::CSeqportUtil;
use crate::util::format_guess::{CFormatGuess, ESTStrictness, ESequenceType};

pub struct CAlnReader<'a> {
    mSequenceInfo: CSequenceInfo,
    m_Ids: Vec<Vec<CSeq_id>>,
    m_Seqs: Vec<string>,
    m_DeflineInfo: Vec<SLineInfo>,
    m_IS: &'a mut CNcbiIstream,
    m_ReadDone: bool,
    m_Dim: i32,
    m_Aln: Option<CSeq_align>,
    m_Entry: Option<CSeq_entry>,
    m_SeqVec: Vec<string>,
    m_MiddleSections: Vec<(TSeqPos, TSeqPos)>,
}

impl<'a> CAlnReader<'a> {
    /// non negotiable due to existing code
    const eAlpha_Protein: &'static [u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz*";

    pub fn new(is: &'a mut CNcbiIstream) -> Self {
        let mut r = CAlnReader {
            mSequenceInfo: CSequenceInfo { mAlphabet: Self::eAlpha_Protein.to_vec(), ..Default::default() },
            m_Ids: Vec::new(),
            m_Seqs: Vec::new(),
            m_DeflineInfo: Vec::new(),
            m_IS: is,
            m_ReadDone: false,
            m_Dim: 0,
            m_Aln: None,
            m_Entry: None,
            m_SeqVec: Vec::new(),
            m_MiddleSections: Vec::new(),
        };
        r.set_all_gap(b".-");
        r
    }

    pub fn set_all_gap(&mut self, value: &[u8]) {
        self.mSequenceInfo.mBeginningGap = value.to_vec();
        self.mSequenceInfo.mMiddleGap = value.to_vec();
        self.mSequenceInfo.mEndGap = value.to_vec();
    }

    /// `SetClustal(eAlpha_Protein)`
    pub fn set_clustal(&mut self) {
        self.mSequenceInfo.mAlphabet = Self::eAlpha_Protein.to_vec();
        self.set_all_gap(b"-");
    }

    pub fn get_seqs(&self) -> &[string] {
        &self.m_Seqs
    }

    /// `Read(bool guess, bool generate_local_ids)`, which ignores the first and gives the second to
    /// functions that ignore it
    pub fn read(&mut self) -> Result<(), CException> {
        let mut alignment_info = SAlignmentFile::default();
        let result = match read_alignment_file(self.m_IS, &mut self.mSequenceInfo, &mut alignment_info) {
            Ok(_) => self.x_verify_alignment_info(&alignment_info),
            Err(e) => Err(e),
        };
        match result {
            Ok(()) => {}
            Err(EAlnThrow::Stopper(show_stopper)) => return CAlnErrorReporter::fatal(&show_stopper),
            Err(EAlnThrow::Exception(e)) => return Err(e),
        }
        self.m_Dim = self.m_Ids.len() as i32;
        self.m_ReadDone = true;
        Ok(())
    }

    fn x_parse_and_validate_seq_ids(&self, seq_id_info: &SLineInfo) -> Result<Vec<CSeq_id>, CException> {
        let id_string = &seq_id_info.mData;
        let mut ids = Vec::new();
        if CSeq_id::parse_ids(&mut ids, id_string, CSeq_id::fParse_AnyLocal | CSeq_id::fParse_RawText).is_err() {
            // report an error and interpret the id string as a local ID
            CAlnErrorReporter::error(seq_id_info.mNumLine, eAlnSubcode_IllegalSequenceId, b"Unable to parse sequence ID string.")?;
            ids.push(CSeq_id::e_Local(CObject_id::e_Str(id_string.clone())));
        }
        CFastaIdValidate::new(0).call(&ids, seq_id_info.mNumLine, &|_severity, _line_num, id_string, _err_code, msg| CAlnErrorReporter::report(msg, id_string))?;
        Ok(ids)
    }

    fn x_verify_alignment_info(&mut self, alignment_info: &SAlignmentFile) -> TAlnResult<()> {
        let num_sequences = alignment_info.num_sequences();
        if num_sequences == 0 {
            return stopper(-1, eAlnSubcode_BadSequenceCount, "No sequence data was detected in alignment file.");
        }
        if num_sequences == 1 {
            return stopper(
                -1,
                eAlnSubcode_BadSequenceCount,
                "Only one sequence was detected in the alignment file. An alignment file must contain more than one sequence.",
            );
        }

        self.m_Seqs = alignment_info.mSequences.clone();
        for seq_id_info in &alignment_info.mIds {
            let ids = self.x_parse_and_validate_seq_ids(seq_id_info)?;
            self.m_Ids.push(ids);
        }

        let num_deflines = alignment_info.num_deflines();
        if num_deflines != 0 {
            if num_deflines == self.m_Ids.len() {
                self.m_DeflineInfo = alignment_info.mDeflines.iter().map(|d| SLineInfo::new(NStr::truncate_spaces(&d.mData), d.mNumLine)).collect();
            } else {
                let description = format!(
                    "Expected {} deflines but finding {num_deflines}. If deflines are used, each sequence must have a corresponding defline. Note that deflines are optional.",
                    self.m_Ids.len()
                );
                CAlnErrorReporter::error(-1, eAlnSubcode_InsufficientDeflineInfo, description.as_bytes())?;
            }
        }
        Ok(())
    }

    fn x_calculate_middle_sections(&mut self) {
        self.m_MiddleSections.clear();
        for seq in &self.m_Seqs {
            let begin_len = seq.iter().position(|c| !self.mSequenceInfo.mBeginningGap.contains(c)).map_or(TSeqPos::MAX, |i| i as TSeqPos);
            let mut end_len: TSeqPos = 0;
            if (begin_len as usize) < seq.len() {
                end_len = seq.iter().rev().take_while(|c| self.mSequenceInfo.mEndGap.contains(c)).count() as TSeqPos;
            }
            self.m_MiddleSections.push((begin_len, (seq.len() as TSeqPos).wrapping_sub(end_len).wrapping_sub(1)));
        }
    }

    fn x_is_gap(&mut self, row: usize, pos: TSeqPos, residue: u8) -> bool {
        if self.m_MiddleSections.is_empty() {
            self.x_calculate_middle_sections();
        }
        let (first, second) = self.m_MiddleSections[row];
        let info = &self.mSequenceInfo;
        let gap = if pos < first {
            &info.mBeginningGap
        } else if pos > second {
            &info.mEndGap
        } else {
            &info.mMiddleGap
        };
        gap.contains(&residue)
    }

    fn generate_id(&self, index: usize) -> Result<CSeq_id, CException> {
        Ok(deref(find_best_choice(&self.m_Ids[index], CSeq_id::best_rank_score))?.clone())
    }

    fn x_calculate_seq_align(&mut self) -> Result<CSeq_align, CException> {
        let dim = self.m_Dim as usize;
        let mut starts: Vec<TSignedSeqPos> = Vec::new();
        let mut lens: Vec<TSeqPos> = Vec::new();
        let ids = (0..dim).map(|i| self.generate_id(i)).collect::<Result<Vec<_>, _>>()?;

        // get the length of the alignment
        let aln_stop = self.m_Seqs.iter().map(|s| s.len()).max().unwrap_or(0) as TSeqPos;

        self.m_SeqVec = vec![string::new(); dim];
        let mut is_gap = vec![true; dim];
        let mut prev_is_gap = vec![true; dim];
        let mut next_start: Vec<TSignedSeqPos> = vec![0; dim];
        let mut prev_aln_pos = 0;
        let mut new_seg = true;
        let mut numseg = 0;

        for aln_pos in 0..aln_stop {
            for row_i in 0..dim {
                if aln_pos as usize >= self.m_Seqs[row_i].len() {
                    if !is_gap[row_i] {
                        is_gap[row_i] = true;
                        new_seg = true;
                    }
                } else {
                    let residue = self.m_Seqs[row_i][aln_pos as usize].to_ascii_uppercase();
                    if !self.x_is_gap(row_i, aln_pos, residue) {
                        if is_gap[row_i] {
                            is_gap[row_i] = false;
                            new_seg = true;
                        }
                        // add to the sequence vector
                        self.m_SeqVec[row_i].push(residue);
                    } else if !is_gap[row_i] {
                        is_gap[row_i] = true;
                        new_seg = true;
                    }
                }
            }

            if new_seg {
                if numseg != 0 {
                    // if not the first seg
                    let prev_len = aln_pos - prev_aln_pos;
                    lens.push(prev_len);
                    for row_i in 0..dim {
                        if !prev_is_gap[row_i] {
                            next_start[row_i] += prev_len as TSignedSeqPos;
                        }
                    }
                }
                for row_i in 0..dim {
                    starts.push(if is_gap[row_i] { -1 } else { next_start[row_i] });
                    prev_is_gap[row_i] = is_gap[row_i];
                }
                prev_aln_pos = aln_pos;
                numseg += 1;
                new_seg = false;
            }
        }
        lens.push(aln_stop - prev_aln_pos);
        debug_assert!(lens.len() as i32 == numseg);

        let ds = CDense_seg { dim: Some(self.m_Dim), numseg, ids, starts, lens, strands: None, scores: None, widths: None };
        Ok(CSeq_align { dim: Some(self.m_Dim), segs: CSeq_align_C_Segs::e_Denseg(ds), ..Default::default() })
    }

    pub fn get_seq_align(&mut self) -> Result<&CSeq_align, CException> {
        if self.m_Aln.is_none() {
            if !self.m_ReadDone {
                NCBI_THROW2!(CObjReaderParseException, eFormat, "CAlnReader::GetSeqAlign(): Seq_align is not available until after Read()", 0);
            }
            self.m_Aln = Some(self.x_calculate_seq_align()?);
        }
        Ok(self.m_Aln.as_ref().unwrap())
    }

    fn x_get_sequence_mol_type(&self, alphabet: &[u8], seq_data: &[u8]) -> Result<CSeq_inst_EMol, CException> {
        let missing_chars = &self.mSequenceInfo.mMissing;
        let seq_chars: string = seq_data.iter().copied().filter(|c| !missing_chars.contains(c)).collect();

        let format_guess = CFormatGuess::sequence_type(&seq_chars, ESTStrictness::eST_Default);
        if format_guess == ESequenceType::eProtein {
            return Ok(CSeq_inst::eMol_aa);
        }
        if format_guess == ESequenceType::eUndefined && alphabet.len() >= 2 * 26 {
            return Ok(CSeq_inst::eMol_aa);
        }

        let has_t = seq_chars.iter().any(|c| matches!(c, b'T' | b't'));
        let has_u = seq_chars.iter().any(|c| matches!(c, b'U' | b'u'));
        if has_t && has_u {
            // sReportError() without a listener
            NCBI_THROW2!(
                CObjReaderParseException,
                eFormat,
                "Invalid Mol Type: U and T cannot appear in the same nucleotide sequence. Reinterpreting as protein.",
                0
            );
        }
        Ok(if has_u { CSeq_inst::eMol_rna } else { CSeq_inst::eMol_dna })
    }

    fn x_get_seq_inst(mol: CSeq_inst_EMol, seq_data: &string) -> Result<CSeq_inst, CException> {
        let data = if mol == CSeq_inst::eMol_aa {
            CSeq_data::e_Iupacaa(CIUPACaa(seq_data.clone()))
        } else {
            let mut data = CSeq_data::e_Iupacna(CIUPACna(seq_data.clone()));
            CSeqportUtil::pack(&mut data, TSeqPos::MAX)?;
            data
        };
        Ok(CSeq_inst { repr: CSeq_inst::eRepr_raw, mol, length: Some(seq_data.len() as TSeqPos), seq_data: Some(data), ..Default::default() })
    }

    /// `GetSeqEntry(fAddMods)`
    pub fn get_seq_entry(&mut self) -> Result<&CSeq_entry, CException> {
        if self.m_Entry.is_none() {
            if !self.m_ReadDone {
                NCBI_THROW2!(CObjReaderParseException, eFormat, "CAlnReader::GetSeqEntry(): Seq_entry is not available until after Read()", 0);
            }
            self.m_Entry = Some(self.x_calculate_seq_entry()?);
        }
        Ok(self.m_Entry.as_ref().unwrap())
    }

    fn x_calculate_seq_entry(&mut self) -> Result<CSeq_entry, CException> {
        let seq_align = self.get_seq_align()?.clone();
        let seq_annot = CSeq_annot { data: CSeq_annot_C_Data::e_Align(vec![seq_align]), ..Default::default() };

        let mut seq_set: Vec<CSeq_entry> = Vec::new();
        for (seq_str, ids) in self.m_SeqVec.iter().zip(&self.m_Ids) {
            // seq-id(s)
            let front = deref(ids.first())?;

            // mol
            let ai = front.identify(CSeq_id::fParse_AnyRaw | CSeq_id::fParse_AnyLocal);
            let mol = if ai & CSeq_id::fAcc_nuc != 0 {
                CSeq_inst::eMol_na
            } else if ai & CSeq_id::fAcc_prot != 0 {
                CSeq_inst::eMol_aa
            } else {
                self.x_get_sequence_mol_type(&self.mSequenceInfo.mAlphabet, seq_str)?
            };

            let inst = Self::x_get_seq_inst(mol, seq_str)?;
            seq_set.push(CSeq_entry::e_Seq(CBioseq { id: ids.clone(), inst, ..Default::default() }));
        }

        for (defline, entry) in self.m_DeflineInfo.iter().zip(&mut seq_set) {
            if let CSeq_entry::e_Seq(bioseq) = entry {
                Self::x_add_mods(defline, bioseq)?;
            }
        }

        Ok(CSeq_entry::e_Set(CBioseq_set { class: Some(CBioseq_set::eClass_pop_set), annot: Some(vec![seq_annot]), seq_set, ..Default::default() }))
    }

    fn x_add_mods(defline_info: &SLineInfo, bioseq: &mut CBioseq) -> Result<(), CException> {
        let defline = &defline_info.mData;
        if NStr::is_blank(defline) {
            return Ok(());
        }
        // Parse the defline string for modifiers
        let (mod_list, mut remainder) = CTitleParser::apply(defline);
        if mod_list.is_empty() && NStr::is_blank(&remainder) {
            return Ok(());
        }

        let mut mod_handler = CModHandler::default();
        let rejected_mods = mod_handler.add_mods(&mod_list, &mut default_mod_error_reporter)?;

        // Apply modifiers to the bioseq
        let skipped_mods = CModAdder::apply(&mod_handler, bioseq, &mut default_mod_error_reporter)?;

        s_append_mods(&rejected_mods, &mut remainder);
        s_append_mods(&skipped_mods, &mut remainder);
        // Add title string
        Self::x_add_title(NStr::truncate_spaces(&remainder), bioseq);
        Ok(())
    }

    fn x_add_title(title: &[u8], bioseq: &mut CBioseq) {
        if NStr::is_blank(title) {
            return;
        }
        bioseq.descr.get_or_insert_with(Default::default).0.push(CSeqdesc::e_Title(title.to_vec()));
    }
}

fn s_append_mods(mods: &TModList, title: &mut string) {
    for m in mods {
        title.extend_from_slice(&[&b" ["[..], m.get_name(), b"=", m.get_value(), b"]"].concat());
    }
}
