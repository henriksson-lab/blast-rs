//! algo/blast/api/psi_pssm_input: PSSM engine input from PSI-BLAST results and from frequency ratios.
use super::blast_aux::CPSIMsa;
use super::blast_exception::{CBlastException, CBlastSystemException};
use super::psiblast_aux_priv::{CPsiBlastAlignmentProcessor, get_lowest_evalue};
use super::pssm_input::*;
use crate::algo::blast::core::blast_encoding::AMINOACID_TO_NCBISTDAA;
use crate::algo::blast::core::blast_options::PSIBlastOptions;
use crate::algo::blast::core::blast_psi::*;
use crate::algo::blast::core::blast_psi_priv::kQueryIndex;
use crate::algo::blast::core::ncbi_std::TRUE;
use ncbi_toolkit::corelib::ncbidiag::{eDiag_Warning, err_post};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::*;
use ncbi_toolkit::objects::seqalign::*;
use ncbi_toolkit::objects::seqloc::*;
use ncbi_toolkit::objects::TSeqPos;
use ncbi_toolkit::objmgr::bioseq_handle::EVectorCoding;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objmgr::seq_map::kInvalidSeqPos;
use ncbi_toolkit::objmgr::seq_vector::CSeqVector;
use ncbi_toolkit::util::math::matrix::CNcbiMatrix;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::CStr;
use std::ffi::CString;
use std::sync::Arc;

const GAP_IN_ALIGNMENT: i32 = -1;

/// Implementation of the IPssmInputFreqRatios interface for frequency ratios that are known
pub struct CPsiBlastInputFreqRatios {
    /// Query sequence data in ncbistdaa format without sentinel bytes
    m_Query: Vec<u8>,
    /// Name of underlying matrix to use
    m_MatrixName: Option<CString>,
    /// Gap existence paramter used, 0 for the default
    m_GapExistence: i32,
    /// Gap extension paramter used, 0 for the default
    m_GapExtension: i32,
    /// PSSM's frequency ratios
    m_FreqRatios: CNcbiMatrix<f64>,
    /// IMPALA Scale Factor, 0 for the default
    m_ImpalaScaleFactor: f64,
}

impl CPsiBlastInputFreqRatios {
    /// The original's defaults are no matrix name, and 0.
    pub fn new(query: &[u8], freq_ratios: CNcbiMatrix<f64>, matrix_name: Option<&CStr>, gap_existence: i32, gap_extension: i32, impala_scale_factor: f64) -> Self {
        CPsiBlastInputFreqRatios { m_Query: query.to_vec(), m_MatrixName: matrix_name.map(CStr::to_owned), m_GapExistence: gap_existence, m_GapExtension: gap_extension, m_FreqRatios: freq_ratios, m_ImpalaScaleFactor: impala_scale_factor }
    }
}

struct SDefaults;
impl IPssmInput_Base for SDefaults {
    fn get_query(&self) -> &[u8] {
        &[]
    }
}

/// `value`, or the default of the interface if it is 0
pub(super) fn s_gap_existence(value: i32) -> i32 {
    if value != 0 { value } else { SDefaults.get_gap_existence() }
}
pub(super) fn s_gap_extension(value: i32) -> i32 {
    if value != 0 { value } else { SDefaults.get_gap_extension() }
}

impl IPssmInput_Base for CPsiBlastInputFreqRatios {
    fn get_query(&self) -> &[u8] {
        &self.m_Query
    }
    fn get_matrix_name(&self) -> &CStr {
        self.m_MatrixName.as_deref().unwrap_or(SDefaults.get_matrix_name())
    }
    fn get_gap_existence(&self) -> i32 {
        s_gap_existence(self.m_GapExistence)
    }
    fn get_gap_extension(&self) -> i32 {
        s_gap_extension(self.m_GapExtension)
    }
}

impl IPssmInputFreqRatios for CPsiBlastInputFreqRatios {
    /// No processing needed
    fn process(&mut self) -> Result<(), CException> {
        Ok(())
    }
    fn get_data(&self) -> &CNcbiMatrix<f64> {
        &self.m_FreqRatios
    }
    fn get_impala_scale_factor(&self) -> f64 {
        if self.m_ImpalaScaleFactor != 0.0 { self.m_ImpalaScaleFactor } else { crate::algo::blast::core::blast_options::kPSSM_NoImpalaScaling }
    }
}

/// This class is a concrete strategy for IPssmInputData, and it implements the traditional PSI-BLAST
/// algorithm for building a multiple sequence alignment from a list of pairwise alignments using the C++
/// object manager.
pub struct CPsiBlastInputData {
    /// Pointer to query sequence
    m_Query: Vec<u8>,
    /// Title of query
    m_QueryTitle: string,
    /// Scope where to retrieve the sequences in the aligment from
    m_Scope: CScope,
    /// Structure representing the multiple sequence alignment
    m_Msa: CPSIMsa,
    /// Multiple sequence alignment dimensions
    m_MsaDimensions: PSIMsaDimensions,
    /// Pairwise alignment result of a BLAST search
    m_SeqAlignSet: Arc<CSeq_align_set>,
    /// Algorithm options
    m_Opts: PSIBlastOptions,
    /// Diagnostics request structure
    m_DiagnosticsRequest: Option<PSIDiagnosticsRequest>,
    /// Underlying matrix to use, empty for the default
    m_MatrixName: CString,
    m_GapExistence: i32,
    m_GapExtension: i32,
    /// Query as Bioseq
    m_QueryBioseq: Option<CBioseq>,
}

impl CPsiBlastInputData {
    /// Construct a concrete strategy, used to configure the CPssmEngine object. The original's defaults
    /// are no matrix name, gap costs 0 (the default ones), no diagnostics, and no title.
    #[allow(clippy::too_many_arguments)]
    pub fn new(query: &[u8], sset: Arc<CSeq_align_set>, scope: &CScope, opts: &PSIBlastOptions, matrix_name: Option<&CStr>, gap_existence: i32, gap_extension: i32, diags: Option<&PSIDiagnosticsRequest>, query_title: &string) -> Result<Self, CException> {
        if deref(sset.first())?.dim != Some(2) {
            NCBI_THROW!(CBlastException, eNotSupported, "Only 2-dimensional alignments are supported");
        }
        Ok(CPsiBlastInputData {
            m_Query: query.to_vec(),
            m_QueryTitle: query_title.clone(),
            m_Scope: scope.clone(),
            m_Msa: CPSIMsa::default(),
            m_MsaDimensions: PSIMsaDimensions { query_length: query.len() as u32, num_seqs: 0 },
            m_SeqAlignSet: sset,
            m_Opts: *opts,
            m_DiagnosticsRequest: diags.copied(),
            m_MatrixName: matrix_name.map(CStr::to_owned).unwrap_or_default(),
            m_GapExistence: gap_existence,
            m_GapExtension: gap_extension,
            m_QueryBioseq: None,
        })
    }

    /// Populates query_bioseq
    fn x_extract_query_for_pssm(&mut self) -> Result<(), CException> {
        debug_assert!(self.m_QueryBioseq.is_none());
        let aln = deref(self.m_SeqAlignSet.first())?;
        self.m_QueryBioseq = Some(CBioseq {
            id: vec![aln.get_seq_id(0)?.clone()],
            descr: Some(CSeq_descr(vec![CSeqdesc::e_Title(self.m_QueryTitle.clone())])),
            inst: CSeq_inst {
                repr: CSeq_inst::eRepr_raw,
                mol: CSeq_inst::eMol_aa,
                length: Some(self.m_Query.len() as TSeqPos),
                seq_data: Some(CSeq_data::e_Ncbistdaa(CNCBIstdaa(self.m_Query.clone()))),
                ..Default::default()
            },
            ..Default::default()
        });
        Ok(())
    }

    /// Examines the sequence alignment and keeps track of those hits which have an HSP with an e-value
    /// below the inclusion threshold specified in the PSIBlastOptions structure. Returns their number.
    fn x_count_and_select_qualifying_alignments(&self) -> Result<u32, CException> {
        let hit_ids = CPsiBlastAlignmentProcessor::run(&self.m_SeqAlignSet, self.m_Opts.inclusion_ethresh)?;
        Ok(hit_ids.len() as u32)
    }

    fn get_num_aligned_sequences(&self) -> u32 {
        debug_assert!(self.m_MsaDimensions.num_seqs != 0);
        self.m_MsaDimensions.num_seqs
    }

    /// The row of the multiple sequence alignment for one sequence
    #[allow(clippy::mut_from_ref)]
    unsafe fn x_msa_row(&self, msa_index: u32) -> &mut [PSIMsaCell] {
        core::slice::from_raw_parts_mut(*(*self.m_Msa.get()).data.add(msa_index as usize), self.m_Query.len())
    }

    /// Copies query sequence data to multiple alignment data structure
    fn x_copy_query_to_msa(&self, msa_index: u32) {
        debug_assert!(!self.m_Msa.get().is_null());
        for (cell, letter) in unsafe { self.x_msa_row(msa_index) }.iter_mut().zip(&self.m_Query) {
            cell.letter = *letter;
            cell.is_aligned = TRUE;
        }
    }

    /// Iterates over the Dense_segs passed to this class and extracts alignment information to multiple
    /// alignment data structure.
    fn x_extract_alignment_data(&self) -> Result<(), CException> {
        // index into multiple sequence alignment structure, query sequence already processed
        let mut msa_index = kQueryIndex + 1;
        let mut last_sid: Option<&CSeq_id> = None;

        // For each HSP...
        for itr in self.m_SeqAlignSet.iter() {
            let mut bit_score = 0.0;
            let evalue = get_lowest_evalue(itr.score.as_deref().unwrap_or(&[]), Some(&mut bit_score));
            let current_sid = itr.get_seq_id(1)?;

            // Increment msa_index (if appropriate) after all CDense_seg for a given target sequence have been processed.
            if evalue < self.m_Opts.inclusion_ethresh {
                if last_sid.is_some_and(|last_sid| !current_sid.r#match(last_sid)) {
                    msa_index += 1;
                }
                debug_assert!(msa_index < self.get_num_aligned_sequences() + 1);
                let CSeq_align_C_Segs::e_Denseg(seg) = &itr.segs else {
                    NCBI_THROW!(CBlastException, eNotSupported, "Segment type not supported");
                };
                self.x_process_denseg(seg, msa_index)?;
            }
            last_sid = Some(current_sid);
        }
        Ok(())
    }

    /// Iterates over the CDense_seg passed in and extracts alignment information to multiple alignment
    /// data structure. The original's e-value and bit score are for debugging only.
    fn x_process_denseg(&self, denseg: &CDense_seg, msa_index: u32) -> Result<(), CException> {
        debug_assert!(denseg.get_dim() == 2);
        const GAP: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];

        // index into subject sequence buffer
        let mut subj_seq_idx = 0;

        // Get the portion of the subject sequence corresponding to this Dense-seg
        let seq = self.x_get_subject_sequence(denseg)?;

        // if this isn't available, set its corresponding row in the multiple sequence alignment to the
        // query sequence so that it can be purged in PSIPurgeBiasedSegments -- this is a hack, it would be
        // better to have a way to tell the PSSM engine to ignore this sequence
        if seq.is_empty() {
            self.x_copy_query_to_msa(msa_index);
            return Ok(());
        }

        // Iterate over all segments
        let row = unsafe { self.x_msa_row(msa_index) };
        for (starts, length) in denseg.starts.chunks(2).zip(&denseg.lens).take(denseg.numseg as usize) {
            let length = *length as usize;
            let query_offset = starts[0];
            let subject_offset = starts[1];
            if query_offset == GAP_IN_ALIGNMENT {
                // gap in query, just skip residues on subject sequence
                subj_seq_idx += length;
                continue;
            }
            let query_offset = query_offset as usize;
            let cells = row[query_offset..query_offset + length].iter_mut();
            if subject_offset == GAP_IN_ALIGNMENT {
                // gap in subject, initialize appropriately
                for msa_cell in cells.filter(|c| c.is_aligned == 0) {
                    msa_cell.letter = GAP;
                    msa_cell.is_aligned = TRUE;
                }
            } else {
                // Aligned segments without any gaps
                for msa_cell in cells {
                    if msa_cell.is_aligned == 0 {
                        msa_cell.letter = seq[subj_seq_idx];
                        msa_cell.is_aligned = TRUE;
                    }
                    subj_seq_idx += 1;
                }
            }
        }
        Ok(())
    }

    /// Returns a buffer with the subject's sequence data (including gaps) that the alignment covers;
    /// empty if it could not be retrieved
    fn x_get_subject_sequence(&self, ds: &CDense_seg) -> Result<string, CException> {
        debug_assert!(ds.get_dim() == 2);
        let mut subjlen: TSeqPos = 0; // length of the return value
        let mut subj_start = None; // start of subject alignment

        for (starts, length) in ds.starts.chunks(2).zip(&ds.lens).take(ds.numseg as usize) {
            if starts[1] != GAP_IN_ALIGNMENT {
                subj_start.get_or_insert(starts[1] as TSeqPos);
                subjlen += length;
            }
        }
        debug_assert!(subj_start.is_some());
        let subj_start = subj_start.unwrap_or(kInvalidSeqPos);

        let id = deref(ds.ids.last())?;
        let seqloc = CSeq_loc::from_interval(id, subj_start, subj_start.wrapping_add(subjlen).wrapping_sub(1), eNa_strand_unknown);
        let get = || {
            let mut sv = CSeqVector::from_loc(&seqloc, &self.m_Scope, EVectorCoding::eCoding_NotSet, eNa_strand_unknown)?;
            sv.set_coding(CSeq_data_E_Choice::e_Ncbistdaa);
            let mut sequence_data = string::new();
            sv.get_seq_data(0, kInvalidSeqPos, &mut sequence_data)?;
            Ok::<_, CException>(sequence_data)
        };
        Ok(get().unwrap_or_else(|_| {
            err_post(eDiag_Warning, &STR!("Failed to retrieve sequence ", id.as_fasta_string()));
            string::new()
        }))
    }
}

impl IPssmInput_Base for CPsiBlastInputData {
    fn get_query(&self) -> &[u8] {
        &self.m_Query
    }
    fn get_matrix_name(&self) -> &CStr {
        if self.m_MatrixName.is_empty() { SDefaults.get_matrix_name() } else { &self.m_MatrixName }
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

impl IPssmInputData for CPsiBlastInputData {
    /// The work to process the alignment is done here
    fn process(&mut self) -> Result<(), CException> {
        // Update the number of aligned sequences
        self.m_MsaDimensions.num_seqs = self.x_count_and_select_qualifying_alignments()?;

        // Create multiple alignment data structure and populate with query sequence
        self.m_Msa.reset(unsafe { psi_msa_new(&self.m_MsaDimensions) });
        if self.m_Msa.get().is_null() {
            NCBI_THROW!(CBlastSystemException, eOutOfMemory, "Multiple alignment data structure");
        }
        self.x_copy_query_to_msa(kQueryIndex);
        self.x_extract_alignment_data()?;
        self.x_extract_query_for_pssm()
    }
    fn get_data(&self) -> *const PSIMsa {
        self.m_Msa.get()
    }
    fn get_options(&self) -> *const PSIBlastOptions {
        &self.m_Opts
    }
    fn get_diagnostics_request(&self) -> *const PSIDiagnosticsRequest {
        self.m_DiagnosticsRequest.as_ref().map_or(core::ptr::null(), |d| d)
    }
}
