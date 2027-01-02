//! objtools/alnmgr/alnvec: access to the actual aligned residues.
//!
//! Left out, as BLAST never calls them: consensus sequences, scores and percent identity of columns,
//! `GetResidue`, `GetColumnVector`, `GetSegSeqString`, and `CAlnVecPrinter`.
use super::alnexception::CAlnException;
use super::alnmap::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::corelib::string;
use crate::objects::CSeq_data_E_Choice as E;
use crate::objects::*;
use crate::objmgr::bioseq_handle::{CBioseq_Handle, EVectorCoding};
use crate::objmgr::scope::CScope;
use crate::objmgr::seq_vector::CSeqVector;
use crate::objmgr::seq_vector_ci::ECaseConversion;
use std::borrow::Cow;
use std::cell::RefCell;
use std::collections::VecDeque;
use std::ops::{Deref, DerefMut};
use std::rc::Rc;

pub type TSeqPosList = VecDeque<TSeqPos>;

pub const kDefaultGenCode: i32 = 1;

/// Where inserts are, if `GetWholeAlnSeqString` shall tell
pub struct SInserts<'l> {
    pub insert_aln_starts: &'l mut TSeqPosList,
    pub insert_starts: &'l mut TSeqPosList,
    pub insert_lens: &'l mut TSeqPosList,
}

/// First and last sequence position on every line of a screen, if `GetWholeAlnSeqString` shall tell
pub struct SScreenCoords<'l> {
    pub scrn_width: u32,
    pub scrn_lefts: &'l mut TSeqPosList,
    pub scrn_rights: &'l mut TSeqPosList,
}

pub struct CAlnVec<'a> {
    m_Map: CAlnMap<'a>,
    m_Scope: CScope,
    m_BioseqHandlesCache: RefCell<Vec<Option<Rc<CBioseq_Handle>>>>,
    m_SeqVectorCache: RefCell<Vec<Option<Rc<CSeqVector>>>>,
    m_GapChar: Option<u8>,
    m_EndChar: Option<u8>,
    m_GenCodes: Vec<i32>,
    m_NaCoding: E,
    m_AaCoding: E,
}

impl<'a> Deref for CAlnVec<'a> {
    type Target = CAlnMap<'a>;
    fn deref(&self) -> &CAlnMap<'a> {
        &self.m_Map
    }
}

impl DerefMut for CAlnVec<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.m_Map
    }
}

impl<'a> CAlnVec<'a> {
    pub fn new(ds: Cow<'a, CDense_seg>, scope: &CScope) -> Self {
        let rows = ds.get_dim() as usize;
        CAlnVec {
            m_Map: CAlnMap::new(ds),
            m_Scope: scope.clone(),
            m_BioseqHandlesCache: RefCell::new(vec![None; rows]),
            m_SeqVectorCache: RefCell::new(vec![None; rows]),
            m_GapChar: None,
            m_EndChar: None,
            m_GenCodes: Vec::new(),
            m_NaCoding: E::e_not_set,
            m_AaCoding: E::e_not_set,
        }
    }

    pub fn get_scope(&self) -> &CScope {
        &self.m_Scope
    }

    pub fn get_bioseq_handle(&self, row: TNumrow) -> Result<Rc<CBioseq_Handle>, CException> {
        if let Some(handle) = &self.m_BioseqHandlesCache.borrow()[row as usize] {
            return Ok(handle.clone());
        }
        match self.m_Scope.get_bioseq_handle(self.get_seq_id(row))? {
            Some(handle) => Ok(self.m_BioseqHandlesCache.borrow_mut()[row as usize].insert(Rc::new(handle)).clone()),
            None => {
                let mut errstr = b"CAlnVec::GetBioseqHandle(): Seq-id cannot be resolved: ".to_vec();
                errstr.extend(self.get_seq_id(row).as_fasta_string());
                NCBI_THROW!(CAlnException, eInvalidSeqId, errstr);
            }
        }
    }

    fn x_get_seq_vector(&self, row: TNumrow) -> Result<Rc<CSeqVector>, CException> {
        // The coding is set at every call, as it can have been changed since the last.
        let wanted = |v: &CSeqVector| {
            let coding = if v.is_nucleotide() {
                self.m_NaCoding
            } else if v.is_protein() {
                self.m_AaCoding
            } else {
                // eMol_other: left as it is
                return v.get_coding();
            };
            match coding {
                E::e_not_set if v.is_protein() => E::e_Iupacaa,
                E::e_not_set => E::e_Iupacna,
                coding => coding,
            }
        };
        if let Some(seq_vec) = &self.m_SeqVectorCache.borrow()[row as usize]
            && seq_vec.get_coding() == wanted(seq_vec) {
                return Ok(seq_vec.clone());
            }
        let h = self.get_bioseq_handle(row)?;
        let strand = if self.is_positive_strand(row) { eNa_strand_plus } else { eNa_strand_minus };
        let mut vec = h.get_seq_vector(EVectorCoding::eCoding_Iupac, strand)?;
        let coding = wanted(&vec);
        vec.set_coding(coding);
        Ok(self.m_SeqVectorCache.borrow_mut()[row as usize].insert(Rc::new(vec)).clone())
    }

    /// `GetSeqString(buffer, row, seq_from, seq_to)`: raw seq string, translated if the row is
    pub fn get_seq_string(&self, buffer: &mut string, row: TNumrow, seq_from: TSeqPos, seq_to: TSeqPos) -> Result<(), CException> {
        let seq_vec = self.x_get_seq_vector(row)?;
        if self.is_positive_strand(row) {
            seq_vec.get_seq_data(seq_from, seq_to.wrapping_add(1), buffer)?;
        } else {
            let size = seq_vec.size();
            seq_vec.get_seq_data(size.wrapping_sub(seq_to).wrapping_sub(1), size.wrapping_sub(seq_from), buffer)?;
        }
        if self.get_width(row) == 3 {
            *buffer = Self::translate_na_to_aa(buffer, self.get_gen_code(row))?;
        }
        Ok(())
    }

    /// Creates a string of the row in the alignment range, with gaps, but without inserts.
    pub fn get_aln_seq_string(&self, buffer: &mut string, row: TNumrow, aln_rng: &TSignedRange) -> Result<(), CException> {
        let mut buff = string::new();
        buffer.clear();

        // get the chunks which are aligned to seq on anchor
        let chunk_vec = self.get_aln_chunks(row, aln_rng, fSkipInserts | fSkipUnalignedGaps)?;

        // for each chunk
        for chunk in chunk_vec.iter() {
            if chunk.get_type() & fSeq != 0 {
                // add the sequence string
                self.get_seq_string(&mut buff, row, chunk.get_range().get_from() as TSeqPos, chunk.get_range().get_to() as TSeqPos)?;
                buffer.extend_from_slice(&buff);
            } else {
                // add appropriate number of gap/end chars
                let n = chunk.get_aln_range().get_length();
                let fill_ch = if chunk.get_type() & (fNoSeqOnLeft | fNoSeqOnRight) != 0 { self.get_end_char() } else { self.get_gap_char(row)? };
                buffer.resize(buffer.len() + n as usize, fill_ch);
            }
        }
        Ok(())
    }

    /// Create a vector of relative mapping positions from the whole row: `GetWholeAlnSeqString(row, buffer)`
    pub fn get_whole_aln_seq_string(&self, row: TNumrow, buffer: &mut string) -> Result<(), CException> {
        self.get_whole_aln_seq_string_ex(row, buffer, None, None)
    }

    /// `GetWholeAlnSeqString` with the lists of inserts and of the sequence coordinates on each screen
    pub fn get_whole_aln_seq_string_ex(&self, row: TNumrow, buffer: &mut string, mut inserts: Option<SInserts>, coords: Option<SScreenCoords>) -> Result<(), CException> {
        let mut aln_pos: TSeqPos = 0;
        let mut scrn_pos: TSeqPos = 0;
        let mut prev_len: TSeqPos = 0;
        let mut ttl_len: TSeqPos = 0;
        let mut scrn_lft_seq_pos: TSignedSeqPos = -1;
        let mut scrn_rgt_seq_pos: TSignedSeqPos = -1;
        let mut prev_aln_pos: TSignedSeqPos = -1;
        let mut prev_start: TSignedSeqPos = -1;

        let anchored = self.is_set_anchor();
        let plus = self.is_positive_strand(row);
        let width = self.get_width(row) as TSeqPos;
        let step = if plus { -1 } else { 1 };

        let mut coords = coords.filter(|c| c.scrn_width != 0);
        let scrn_width = coords.as_ref().map_or(0, |c| c.scrn_width).wrapping_mul(width);

        // allocate space for the row
        buffer.clear();
        buffer.reserve(self.get_aln_stop() as usize + 1);
        let mut buff = string::new();

        let left_seg = self.x_get_seq_left_seg(row)?;
        let right_seg = self.x_get_seq_right_seg(row)?;
        let fill_char = |seg: TNumseg| if seg < left_seg || seg > right_seg { Ok(self.get_end_char()) } else { self.get_gap_char(row) };

        // loop through all segments
        for seg in 0..self.m_NumSegs {
            let seg_len = self.m_DS.lens[seg as usize];
            let start = self.x_start(seg, row);
            let len = seg_len.wrapping_mul(width);

            if anchored && self.x_start(seg, self.m_Anchor) < 0 {
                if start >= 0 {
                    // record the insert if requested
                    if let Some(ins) = &mut inserts {
                        if prev_aln_pos == (aln_pos / width) as TSignedSeqPos
                            && start as TSeqPos == (if plus { (prev_start as TSeqPos).wrapping_add(prev_len) } else { (prev_start as TSeqPos).wrapping_sub(len) })
                        {
                            // consolidate the adjacent inserts
                            ttl_len = ttl_len.wrapping_add(len);
                            ins.insert_lens.pop_back();
                            ins.insert_lens.push_back(ttl_len);
                            if !plus {
                                ins.insert_starts.pop_back();
                                ins.insert_starts.push_back(start as TSeqPos);
                            }
                        } else {
                            prev_aln_pos = (aln_pos / width) as TSignedSeqPos;
                            ttl_len = len;
                            ins.insert_starts.push_back(start as TSeqPos);
                            ins.insert_aln_starts.push_back(prev_aln_pos as TSeqPos);
                            ins.insert_lens.push_back(len);
                        }
                        prev_start = start;
                        prev_len = len;
                    }
                }
                continue;
            }

            // add regular sequence to buffer
            if start >= 0 {
                let stop = start.wrapping_add(len as i32).wrapping_sub(1);
                self.get_seq_string(&mut buff, row, start as TSeqPos, stop as TSeqPos)?;
                let buf_len = (buff.len() as TSeqPos).min(seg_len);
                buffer.extend_from_slice(&buff);
                if buf_len < seg_len {
                    // Not enough chars in the sequence, add gap
                    buffer.resize(buffer.len() + (seg_len - buf_len) as usize, fill_char(seg)?);
                }

                // take care of coords if necessary
                if let Some(c) = &mut coords {
                    let first = if plus { start } else { stop };
                    if scrn_lft_seq_pos < 0 {
                        scrn_lft_seq_pos = first;
                        if scrn_rgt_seq_pos < 0 {
                            scrn_rgt_seq_pos = scrn_lft_seq_pos;
                        }
                    }
                    // previous scrns
                    let nscrns = (aln_pos.wrapping_sub(scrn_pos) / scrn_width) as i32;
                    for i in 0..nscrns {
                        c.scrn_lefts.push_back(scrn_lft_seq_pos as TSeqPos);
                        c.scrn_rights.push_back(scrn_rgt_seq_pos as TSeqPos);
                        if i == 0 {
                            scrn_lft_seq_pos = first;
                        }
                        scrn_pos = scrn_pos.wrapping_add(scrn_width);
                    }
                    if nscrns > 0 {
                        scrn_lft_seq_pos = first;
                    }
                    // current scrns
                    let nscrns = (aln_pos.wrapping_add(len).wrapping_sub(scrn_pos) / scrn_width) as i32;
                    let mut curr_pos = aln_pos;
                    for _ in 0..nscrns {
                        let done = curr_pos.wrapping_sub(scrn_pos);
                        let delta = (if plus { scrn_width.wrapping_sub(done) } else { done.wrapping_sub(scrn_width) }) as i32;

                        c.scrn_lefts.push_back(scrn_lft_seq_pos as TSeqPos);
                        if if plus { scrn_lft_seq_pos < start } else { scrn_lft_seq_pos > stop } {
                            scrn_lft_seq_pos = first + delta;
                            scrn_rgt_seq_pos = scrn_lft_seq_pos + step;
                        } else {
                            scrn_rgt_seq_pos = scrn_lft_seq_pos + step + delta;
                            scrn_lft_seq_pos += delta;
                        }
                        if seg == left_seg && scrn_lft_seq_pos == scrn_rgt_seq_pos {
                            scrn_rgt_seq_pos += step;
                        }
                        c.scrn_rights.push_back(scrn_rgt_seq_pos as TSeqPos);
                        scrn_pos = scrn_pos.wrapping_add(scrn_width);
                        curr_pos = scrn_pos;
                    }
                    if aln_pos.wrapping_add(len) <= scrn_pos {
                        scrn_lft_seq_pos = -1; // reset
                    }
                    scrn_rgt_seq_pos = if plus { stop } else { start };
                }
            } else {
                // add appropriate number of gap/end chars
                buffer.resize(buffer.len() + seg_len as usize, fill_char(seg)?);
            }
            aln_pos = aln_pos.wrapping_add(len);
        }

        // take care of the remaining coords if necessary
        if let Some(c) = &mut coords {
            // previous scrns
            let pos_diff = aln_pos.wrapping_sub(scrn_pos);
            if pos_diff > 0 {
                let mut nscrns = pos_diff / scrn_width;
                if !pos_diff.is_multiple_of(scrn_width) {
                    nscrns += 1;
                }
                for i in 0..nscrns {
                    c.scrn_lefts.push_back(scrn_lft_seq_pos as TSeqPos);
                    c.scrn_rights.push_back(scrn_rgt_seq_pos as TSeqPos);
                    if i == 0 {
                        scrn_lft_seq_pos = scrn_rgt_seq_pos;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn set_na_coding(&mut self, coding: E) {
        self.m_NaCoding = coding;
    }

    pub fn set_aa_coding(&mut self, coding: E) {
        self.m_AaCoding = coding;
    }

    pub fn set_gap_char(&mut self, gap_char: u8) {
        self.m_GapChar = Some(gap_char);
    }

    pub fn get_gap_char(&self, row: TNumrow) -> Result<u8, CException> {
        match self.m_GapChar {
            Some(gap_char) => Ok(gap_char),
            None => self.x_get_seq_vector(row)?.get_gap_char(ECaseConversion::eCaseConversion_none),
        }
    }

    pub fn set_end_char(&mut self, end_char: u8) {
        self.m_EndChar = Some(end_char);
    }

    pub fn get_end_char(&self) -> u8 {
        self.m_EndChar.unwrap_or(b' ')
    }

    /// `SetGenCode(gen_code, row)`: for all rows if row is -1
    pub fn set_gen_code(&mut self, gen_code: i32, row: TNumrow) {
        let rows = self.get_num_rows() as usize;
        if row == -1 {
            self.m_GenCodes = vec![gen_code; rows];
        } else {
            if self.m_GenCodes.is_empty() {
                self.m_GenCodes = vec![kDefaultGenCode; rows];
            }
            self.m_GenCodes[row as usize] = gen_code;
        }
    }

    pub fn get_gen_code(&self, row: TNumrow) -> i32 {
        if self.m_GenCodes.is_empty() { kDefaultGenCode } else { self.m_GenCodes[row as usize] }
    }

    pub fn translate_na_to_aa(na: &[u8], gencode: i32) -> Result<string, CException> {
        if na.len() % 3 != 0 {
            NCBI_THROW!(CAlnException, eTranslateFailure, "CAlnVec::TranslateNAToAA(): NA size expected to be divisible by 3");
        }
        let tbl = CGen_code_table::get_trans_table(gencode)?;
        let mut state = 0;
        Ok(na
            .as_chunks::<3>()
            .0
            .iter()
            .map(|codon| {
                for c in codon {
                    state = CTrans_table::next_codon_state(state, *c);
                }
                tbl.get_codon_residue(state)
            })
            .collect())
    }
}
