//! algo/blast/api/msa_pssm_input: PSSM engine input from a multiple sequence alignment file.
use ncbi_toolkit::serial::CUnassignedMember;
use super::blast_aux::CPSIMsa;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::psi_pssm_input::{s_gap_existence, s_gap_extension};
use super::pssm_input::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, NCBISTDAA_TO_AMINOACID};
use crate::algo::blast::core::blast_filter::kProtMask;
use crate::algo::blast::core::blast_options::{BLAST_DEFAULT_MATRIX, PSIBlastOptions};
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_psi_priv::kQueryIndex;
use crate::algo::blast::core::ncbi_std::{FALSE, TRUE};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbistre::CNcbiIstream;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqport_util::CSeqportUtil;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objtools::readers::aln_reader::CAlnReader;
use ncbi_toolkit::objtools::readers::reader_exception::CObjReaderParseException;
use core::ffi::CStr;
use core::ptr::null;
use std::ffi::CString;

const kGapChar: u8 = b'-';

/// Reads a multiple sequence alignment and gives its data to the PSSM engine. The query is the first
/// sequence of it, the one asked for, or one given.
pub struct CPsiBlastInputClustalW {
    /// Pointer to query sequence
    m_Query: Vec<u8>,
    /// Aligned sequences read from the file
    m_AsciiMsa: Vec<string>,
    /// Structure representing the multiple sequence alignment
    m_Msa: CPSIMsa,
    /// Multiple sequence alignment dimensions
    m_MsaDimensions: PSIMsaDimensions,
    /// Algorithm options
    m_Opts: PSIBlastOptions,
    /// Diagnostics request structure
    m_DiagnosticsRequest: Option<PSIDiagnosticsRequest>,
    /// Underlying matrix to use, empty for the default
    m_MatrixName: CString,
    m_GapExistence: i32,
    m_GapExtension: i32,
    /// Contains the bioseqs in the alignment
    m_SeqEntry: CSeq_entry,
    /// Query as Bioseq
    m_QueryBioseq: Option<CBioseq>,
}

/// The sequences needn't be equally long. The original reads past the end of a shorter one; here it goes on
/// with gaps.
fn s_residue(seq: &[u8], idx: usize) -> u8 {
    seq.get(idx).copied().unwrap_or(kGapChar)
}

fn s_to_ncbistdaa(residue: u8) -> u8 {
    AMINOACID_TO_NCBISTDAA.get(residue.to_ascii_uppercase() as usize).copied().unwrap_or(0)
}

fn s_get_query_sequence_data(bioseq: &CBioseq) -> Result<Vec<u8>, CException> {
    let seq_data = CUnassignedMember::get(&bioseq.inst.seq_data, "CSeq_inst::GetSeq_data()", "NCBI-Sequence::Seq-inst.seq-data")?;
    if let CSeq_data::e_Ncbistdaa(CNCBIstdaa(s)) = seq_data {
        return Ok(s.clone());
    }
    let mut ncbistdaa = CSeq_data::default();
    CSeqportUtil::convert(seq_data, &mut ncbistdaa, CSeq_data_E_Choice::e_Ncbistdaa, 0, 0)?;
    match ncbistdaa {
        CSeq_data::e_Ncbistdaa(CNCBIstdaa(s)) => Ok(s),
        _ => Ok(Vec::new()),
    }
}

/// `CTypeIterator<CBioseq>`
fn s_bioseqs<'a>(entry: &'a CSeq_entry, out: &mut Vec<&'a CBioseq>) {
    match entry {
        CSeq_entry::e_Seq(bioseq) => out.push(bioseq),
        CSeq_entry::e_Set(set) => set.seq_set.iter().for_each(|e| s_bioseqs(e, out)),
        _ => {}
    }
}

impl CPsiBlastInputClustalW {
    /// The original's defaults are no matrix name, diagnostics or query, gap costs 0 (the default ones), and
    /// the first sequence, 0, as the query.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        input_file: &mut CNcbiIstream,
        opts: &PSIBlastOptions,
        matrix_name: Option<&CStr>,
        diags: Option<&PSIDiagnosticsRequest>,
        query: Option<&[u8]>,
        gap_existence: i32,
        gap_extension: i32,
        msa_master_idx: u32,
    ) -> Result<Self, CException> {
        let (ascii_msa, seq_entry) = Self::x_read_ascii_msa(input_file)?;
        let mut r = CPsiBlastInputClustalW {
            m_Query: query.unwrap_or_default().to_vec(),
            m_AsciiMsa: ascii_msa,
            m_Msa: CPSIMsa::default(),
            m_MsaDimensions: PSIMsaDimensions { query_length: query.map_or(0, |q| q.len() as u32), num_seqs: 0 },
            m_Opts: *opts,
            m_DiagnosticsRequest: diags.copied(),
            m_MatrixName: matrix_name.map(CStr::to_owned).unwrap_or_default(),
            m_GapExistence: gap_existence,
            m_GapExtension: gap_extension,
            m_SeqEntry: seq_entry,
            m_QueryBioseq: None,
        };
        r.m_Opts.ignore_unaligned_positions = TRUE;
        // Extract the query and validate that it is in the alignment
        if query.is_none() || msa_master_idx != 0 {
            r.x_extract_query_from_msa(msa_master_idx)?;
        }
        r.x_validate_query_in_msa()?;
        // query is included in m_AsciiMsa, so decrement it by 1
        r.m_MsaDimensions.num_seqs = r.m_AsciiMsa.len() as u32 - 1;
        Ok(r)
    }

    /// Reads a multiple sequence alignment. Other errors of the format than the one below are only noticed
    /// where there is no Seq-entry.
    fn x_read_ascii_msa(input_file: &mut CNcbiIstream) -> Result<(Vec<string>, CSeq_entry), CException> {
        let mut reader = CAlnReader::new(input_file);
        reader.set_clustal();
        match reader.read() {
            Err(e) if e.is_a("CObjReaderParseException") => {
                const TEXT: &[u8] = b"Not all sequences have same length";
                if e.m_err_code == CObjReaderParseException::eFormat && e.get_msg().windows(TEXT.len()).any(|w| w == TEXT) {
                    NCBI_THROW!(
                        CBlastException,
                        eInvalidOptions,
                        "Repeated Seq-IDs detected in multiple sequence alignment file, please ensure all Seq-IDs are unique before proceeding."
                    );
                }
            }
            r => r?,
        }
        let entry = reader.get_seq_entry()?.clone();
        Ok((reader.get_seqs().to_vec(), entry))
    }

    /// Searches the query sequence in the alignment, and swaps it with the first sequence there.
    fn x_validate_query_in_msa(&mut self) -> Result<(), CException> {
        let k_aligment_length = self.m_AsciiMsa[0].len();
        let k_masking_res = NCBISTDAA_TO_AMINOACID[kProtMask as usize] as u8;

        let seq_idx = self.m_AsciiMsa.iter().position(|seq| {
            let mut query_idx = 0;
            for align_idx in 0..k_aligment_length {
                if query_idx >= self.m_Query.len() {
                    break;
                }
                let current_res = s_residue(seq, align_idx);
                if current_res == kGapChar {
                    continue;
                }
                let mut query_res = NCBISTDAA_TO_AMINOACID[self.m_Query[query_idx] as usize] as u8;
                let current_res = current_res.to_ascii_uppercase();
                // Selenocysteines are replaced by X's in query; test for this possibility
                if query_res == k_masking_res && current_res == b'U' {
                    query_res = current_res;
                }
                if query_res != current_res {
                    break; // character mismatch
                }
                query_idx += 1;
            }
            query_idx == self.m_Query.len()
        });

        // If the query was found at position seq_idx, swap it with the first element in the alignment
        let Some(seq_idx) = seq_idx else {
            NCBI_THROW!(CBlastException, eInvalidOptions, "No sequence in the multiple sequence alignment provided matches the query sequence");
        };
        if seq_idx != 0 {
            let front: string = self.m_AsciiMsa[0].clone();
            let found: string = (0..k_aligment_length).map(|i| s_residue(&self.m_AsciiMsa[seq_idx], i)).collect();
            self.m_AsciiMsa[0] = found;
            self.m_AsciiMsa[seq_idx] = front;
        }
        Ok(())
    }

    fn x_extract_query_from_msa(&mut self, msa_master_idx: u32) -> Result<(), CException> {
        let Some(k_query) = self.m_AsciiMsa.get(msa_master_idx as usize) else {
            NCBI_THROW!(CBlastException, eInvalidOptions, format!("Invalid master sequence index, please use a value between 1 and {}", self.m_AsciiMsa.len()));
        };
        self.m_Query = k_query.iter().filter(|&&residue| residue != kGapChar).map(|&residue| s_to_ncbistdaa(residue)).collect();
        self.m_MsaDimensions.query_length = self.m_Query.len() as u32;
        Ok(())
    }

    /// The row of the multiple sequence alignment for one sequence
    #[allow(clippy::mut_from_ref)]
    unsafe fn x_msa_row(&self, seq_index: usize) -> &mut [PSIMsaCell] {
        core::slice::from_raw_parts_mut(*(*self.m_Msa.get()).data.add(seq_index), self.m_Query.len())
    }

    /// Copies query sequence data to multiple alignment data structure
    fn x_copy_query_to_msa(&self) {
        let residues = self.m_AsciiMsa[0].iter().filter(|&&residue| residue != kGapChar);
        for ((cell, letter), residue) in unsafe { self.x_msa_row(kQueryIndex as usize) }.iter_mut().zip(&self.m_Query).zip(residues) {
            cell.letter = *letter;
            // uppercase letters are aligned
            cell.is_aligned = if residue.is_ascii_uppercase() { TRUE } else { FALSE };
        }
    }

    /// Extracts the aligned segments to multiple alignment data structure
    fn x_extract_alignment_data(&self) {
        // index into the multiple sequence alignment structure, query sequence already processed
        for seq_index in kQueryIndex as usize + 1..self.m_AsciiMsa.len() {
            let mut cells = unsafe { self.x_msa_row(seq_index) }.iter_mut();
            for (align_idx, &query_res) in self.m_AsciiMsa[0].iter().enumerate() {
                if query_res == kGapChar {
                    // ignore query gaps
                    continue;
                }
                if let Some(cell) = cells.next() {
                    cell.letter = s_to_ncbistdaa(s_residue(&self.m_AsciiMsa[seq_index], align_idx));
                    cell.is_aligned = TRUE;
                }
            }
        }

        // N-terminal, C-terminal gaps and long gaps are not aligned
        const kGapResidue: u8 = 0;
        const kLongGapLen: usize = 10;
        for seq_index in kQueryIndex as usize + 1..self.m_MsaDimensions.num_seqs as usize + 1 {
            let row = unsafe { self.x_msa_row(seq_index) };
            let query_length = row.len();
            let mut i = 0;
            while i < query_length && row[i].letter == kGapResidue {
                row[i].is_aligned = FALSE;
                i += 1;
            }
            while i < query_length {
                while i < query_length && row[i].letter != kGapResidue {
                    i += 1;
                }
                let mut k = i + 1;
                while k < query_length && row[k].letter == kGapResidue {
                    k += 1;
                }
                if k - i >= kLongGapLen {
                    row[i..k].iter_mut().for_each(|c| c.is_aligned = FALSE);
                }
                i = k;
            }
            for cell in row.iter_mut().rev().take_while(|c| c.letter == kGapResidue) {
                cell.is_aligned = FALSE;
            }
        }
    }

    /// Looks for the sequence of the alignment that is the query.
    fn x_extract_query_for_pssm(&mut self) -> Result<(), CException> {
        let mut bioseqs = Vec::new();
        s_bioseqs(&self.m_SeqEntry, &mut bioseqs);
        for bioseq in bioseqs {
            if bioseq.inst.length.unwrap_or(0) as usize != self.m_Query.len() {
                continue;
            }
            if s_get_query_sequence_data(bioseq)? == self.m_Query {
                self.m_QueryBioseq = Some(bioseq.clone());
                break;
            }
        }
        debug_assert!(self.m_QueryBioseq.is_some());
        Ok(())
    }
}

impl IPssmInput_Base for CPsiBlastInputClustalW {
    fn get_query(&self) -> &[u8] {
        &self.m_Query
    }
    fn get_matrix_name(&self) -> &CStr {
        if self.m_MatrixName.is_empty() { BLAST_DEFAULT_MATRIX } else { &self.m_MatrixName }
    }
    fn get_gap_existence(&self) -> i32 {
        s_gap_existence(self.m_GapExistence)
    }
    fn get_gap_extension(&self) -> i32 {
        s_gap_extension(self.m_GapExtension)
    }
    fn get_query_for_pssm(&self) -> Option<&CBioseq> {
        self.m_QueryBioseq.as_ref()
    }
}

impl IPssmInputData for CPsiBlastInputClustalW {
    fn process(&mut self) -> Result<(), CException> {
        // Create multiple alignment data structure and populate with query sequence
        self.m_Msa.reset(unsafe { psi_msa_new(&self.m_MsaDimensions) });
        if self.m_Msa.get().is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Multiple alignment data structure");
        }
        self.x_copy_query_to_msa();
        self.x_extract_alignment_data();
        self.x_extract_query_for_pssm()
    }
    fn get_data(&self) -> *const PSIMsa {
        self.m_Msa.get()
    }
    fn get_options(&self) -> *const PSIBlastOptions {
        &self.m_Opts
    }
    fn get_diagnostics_request(&self) -> *const PSIDiagnosticsRequest {
        self.m_DiagnosticsRequest.as_ref().map_or(null(), |d| d)
    }
}
