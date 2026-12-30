//! algo/blast/format/data4xmlformat: Implementation of the IBlastXMLReportData interface for the programs.
use super::blastfmtutil::{CBlastFormattingMatrix, cblast_formatting_matrix};
use super::blastxml_format::IBlastXMLReportData;
use crate::algo::blast::api::blast_aux::blast_program_name_from_type;
use crate::algo::blast::api::blast_exception::CBlastException;
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResultSet, CSearchResults};
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::sseqloc::CBlastQueryVector;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_stat::Blast_KarlinBlk;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::*;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::util::tables::raw_scoremat::*;
use ncbi_toolkit::util::tables::*;
use ncbi_toolkit::NCBI_THROW;
use std::ffi::CStr;
use std::sync::Arc;

const kMatrixCols: usize = 28;

/// Initialize the score matrix to be used for formatting. `None` if the program has no matrix, that is for blastn.
pub(super) fn x_fill_score_matrix(matrix_name: Option<&CStr>, program: EBlastProgramType) -> Result<Option<[[i32; kMatrixCols]; kMatrixCols]>, CException> {
    let Some(matrix_name) = matrix_name else { return Ok(None) };
    let packed_matrix = match matrix_name.to_bytes() {
        b"BLOSUM45" => &sm_blosum45::NCBISM_Blosum45,
        b"BLOSUM50" => &sm_blosum50::NCBISM_Blosum50,
        b"BLOSUM62" => &sm_blosum62::NCBISM_Blosum62,
        b"BLOSUM80" => &sm_blosum80::NCBISM_Blosum80,
        b"BLOSUM90" => &sm_blosum90::NCBISM_Blosum90,
        b"PAM30" => &sm_pam30::NCBISM_Pam30,
        b"PAM70" => &sm_pam70::NCBISM_Pam70,
        b"PAM250" => &sm_pam250::NCBISM_Pam250,
        b"IDENTITY" => &sm_identity::NCBISM_Identity,
        _ => {
            let prog_name = blast_program_name_from_type(program);
            if prog_name != b"blastn" && prog_name != b"megablast" {
                NCBI_THROW!(CBlastException, eInvalidArgument, "unsupported score matrix");
            }
            return Ok(None);
        }
    };
    let mut m = Box::new(SNCBIFullScoreMatrix { s: [[0; NCBI_FSM_DIM as usize]; NCBI_FSM_DIM as usize] });
    unsafe { ncbism_unpack(packed_matrix, &mut *m) };
    let mut matrix = [[0; kMatrixCols]; kMatrixCols];
    for i in 0..kMatrixCols {
        matrix[i].copy_from_slice(&m.s[i][..kMatrixCols]);
    }
    Ok(Some(matrix))
}

/// Errors, warnings, and that nothing was found
pub(super) fn s_result_messages(results: &CSearchResults) -> string {
    let mut errors = results.get_error_strings();
    if results.has_warnings() {
        if !errors.is_empty() {
            errors.push(b' ');
        }
        errors.extend_from_slice(&results.get_warning_strings());
    }
    if !results.has_alignments() {
        if !errors.is_empty() {
            errors.push(b' ');
        }
        errors.extend_from_slice(kNoHitsFound.as_ref());
    }
    errors
}

/// The gapped Karlin-Altschul parameters if there are any, else the ungapped ones
pub(super) fn s_karlin_blk(data: &CBlastAncillaryData) -> Option<&Blast_KarlinBlk> {
    unsafe { data.get_gapped_karlin_blk().as_ref().or_else(|| data.get_ungapped_karlin_blk().as_ref()) }
}

pub(super) fn s_c_string(s: Option<&CStr>) -> string {
    s.map_or(string::new(), |s| s.to_bytes().to_vec())
}

/// `GetFilterString`: the options return allocated memory
pub(super) fn s_filter_string(options: &CBlastOptions) -> string {
    unsafe {
        let tmp = options.get_filter_string();
        if tmp.is_null() {
            return string::new();
        }
        let retval = CStr::from_ptr(tmp).to_bytes().to_vec();
        libc::free(tmp.cast());
        retval
    }
}

/// `GetBlastProgramName`
pub(super) fn s_blast_program_name(options: &CBlastOptions) -> string {
    if options.get_program() == eDeltaBlast {
        return b"deltablast".to_vec();
    }
    blast_program_name_from_type(options.get_program_type())
}

/// Data for the report, taken from the results
pub struct CCmdLineBlastXMLReportData<'a> {
    /// query sequences
    m_Queries: CBlastQueryVector,
    /// blast options
    m_Options: &'a CBlastOptions,
    /// name of blast database
    m_DbName: string,
    m_QueryGeneticCode: i32,
    m_DbGeneticCode: i32,
    /// search statistics for each query
    m_AncillaryData: Vec<Option<Arc<CBlastAncillaryData>>>,
    /// blast alignments
    m_Alignments: Vec<Option<Arc<CSeq_align_set>>>,
    /// masks
    m_Masks: TSeqLocInfoVector,
    /// true if no hits found for a query
    m_NoHitsFound: bool,
    /// error messages
    m_Errors: Vec<string>,
    /// the score matrix used in the search
    m_Matrix: [[i32; kMatrixCols]; kMatrixCols],
    /// total number of sequences in all blast databases
    m_NumSequences: i32,
    /// total number of bases/residues in all databases
    m_NumBases: i64,
}

impl<'a> CCmdLineBlastXMLReportData<'a> {
    /// Constructor. `dbname`: name of blast database to search, "" if bl2seq search
    pub fn new(queries: &CBlastQueryVector, results: &CSearchResultSet, opts: &'a CBlastOptions, dbname: &string, db_is_aa: bool, qgencode: i32, dbgencode: i32, is_remote: bool, dbfilt_algorithm: i32) -> Result<Self, CException> {
        let mut dbinformation = Vec::new();
        if !dbname.is_empty() {
            dbinformation = CAlignFormatUtil::get_blast_db_info(dbname, db_is_aa, dbfilt_algorithm, is_remote)?;
        }
        Self::x_init(queries, results, opts, dbname.clone(), &dbinformation, qgencode, dbgencode)
    }

    /// Constructor with the information about the databases
    pub fn from_db_info(queries: &CBlastQueryVector, results: &CSearchResultSet, opts: &'a CBlastOptions, db_info: &[SDbInfo], qgencode: i32, dbgencode: i32) -> Result<Self, CException> {
        debug_assert!(!db_info.is_empty());
        let names: Vec<&[u8]> = db_info.iter().map(|i| &i.name[..]).collect();
        Self::x_init(queries, results, opts, names.join(&b' '), db_info, qgencode, dbgencode)
    }

    fn x_init(queries: &CBlastQueryVector, results: &CSearchResultSet, opts: &'a CBlastOptions, dbname: string, db_info: &[SDbInfo], qgencode: i32, dbgencode: i32) -> Result<Self, CException> {
        debug_assert!(!queries.empty());
        let mut r = CCmdLineBlastXMLReportData {
            m_Queries: CBlastQueryVector::new(),
            m_Options: opts,
            m_DbName: dbname,
            m_QueryGeneticCode: qgencode,
            m_DbGeneticCode: dbgencode,
            m_AncillaryData: Vec::new(),
            m_Alignments: Vec::new(),
            m_Masks: TSeqLocInfoVector::default(),
            m_NoHitsFound: false,
            m_Errors: Vec::new(),
            // Not initialized in the original without a matrix; then nothing uses it.
            m_Matrix: x_fill_score_matrix(opts.get_matrix_name(), opts.get_program_type())?.unwrap_or_default(),
            m_NumSequences: 0,
            m_NumBases: 0,
        };
        for q in queries.iter() {
            r.m_Queries.add_query(q.clone());
        }
        for i in db_info {
            r.m_NumSequences = r.m_NumSequences.wrapping_add(i.number_seqs as i32);
            r.m_NumBases += i.total_length as i64;
        }

        if results.size() == 0 {
            r.m_NoHitsFound = true;
            r.m_Errors = vec![kNoHitsFound.into(); r.m_Queries.size()];
        } else {
            // PSI-BLAST: each iteration has its own results, for the same query
            if opts.get_program() == ePSIBlast && r.m_Queries.size() == 1 {
                for _ in 0..results.size() - 1 {
                    let query = r.m_Queries.get_blast_search_query(0).clone();
                    r.m_Queries.add_query(query);
                }
            }
            for i in 0..r.m_Queries.size() {
                let result = results.at(i);
                r.m_Alignments.push(result.get_seq_align());
                r.m_AncillaryData.push(result.get_ancillary_data().cloned());
                r.m_Masks.push(result.get_masked_query_regions().clone());
                r.m_Errors.push(s_result_messages(result));
            }
        }
        Ok(r)
    }

    fn x_karlin_blk(&self, query_index: usize) -> Option<&Blast_KarlinBlk> {
        if self.m_NoHitsFound {
            return None;
        }
        s_karlin_blk(self.m_AncillaryData.get(query_index)?.as_ref()?)
    }
}

impl IBlastXMLReportData for CCmdLineBlastXMLReportData<'_> {
    fn get_blast_program_name(&self) -> string {
        s_blast_program_name(self.m_Options)
    }
    fn get_blast_task(&self) -> EProgram {
        self.m_Options.get_program()
    }
    fn get_database_name(&self) -> string {
        self.m_DbName.clone()
    }
    fn get_evalue_threshold(&self) -> f64 {
        self.m_Options.get_evalue_threshold()
    }
    fn get_gap_opening_cost(&self) -> i32 {
        self.m_Options.get_gap_opening_cost()
    }
    fn get_gap_extension_cost(&self) -> i32 {
        self.m_Options.get_gap_extension_cost()
    }
    fn get_match_reward(&self) -> i32 {
        self.m_Options.get_match_reward()
    }
    fn get_mismatch_penalty(&self) -> i32 {
        self.m_Options.get_mismatch_penalty()
    }
    fn get_phi_pattern(&self) -> string {
        s_c_string(self.m_Options.get_phi_pattern())
    }
    fn get_filter_string(&self) -> string {
        s_filter_string(self.m_Options)
    }
    fn get_matrix_name(&self) -> string {
        s_c_string(self.m_Options.get_matrix_name())
    }
    fn get_matrix(&self) -> Result<CBlastFormattingMatrix, CException> {
        cblast_formatting_matrix(&self.m_Matrix)
    }
    fn get_num_queries(&self) -> u32 {
        self.m_Queries.size() as u32
    }
    fn get_mask_locations(&self, query_index: usize) -> Option<&TMaskedQueryRegions> {
        if self.m_NoHitsFound {
            return None;
        }
        self.m_Masks.get(query_index)
    }
    fn get_db_num_seqs(&self) -> i32 {
        self.m_NumSequences
    }
    fn get_db_length(&self) -> i64 {
        self.m_NumBases
    }
    fn get_length_adjustment(&self, query_index: usize) -> i32 {
        if self.m_NoHitsFound {
            return 0;
        }
        self.m_AncillaryData.get(query_index).and_then(|a| a.as_ref()).map_or(0, |a| a.get_length_adjustment() as i32)
    }
    fn get_effective_search_space(&self, query_index: usize) -> i64 {
        if self.m_NoHitsFound {
            return 0;
        }
        self.m_AncillaryData.get(query_index).and_then(|a| a.as_ref()).map_or(0, |a| a.get_search_space())
    }
    fn get_lambda(&self, query_index: usize) -> f64 {
        self.x_karlin_blk(query_index).map_or(-1.0, |kbp| kbp.lambda)
    }
    fn get_kappa(&self, query_index: usize) -> f64 {
        self.x_karlin_blk(query_index).map_or(-1.0, |kbp| kbp.k)
    }
    fn get_entropy(&self, query_index: usize) -> f64 {
        self.x_karlin_blk(query_index).map_or(-1.0, |kbp| kbp.h)
    }
    fn get_query(&self, query_index: usize) -> Option<&CSeq_loc> {
        Some(self.m_Queries.get_query_seq_loc(query_index))
    }
    fn get_scope(&self, query_index: usize) -> &CScope {
        self.m_Queries.get_scope(query_index)
    }
    fn get_alignment(&self, query_index: usize) -> Option<&CSeq_align_set> {
        if self.m_NoHitsFound {
            return None;
        }
        self.m_Alignments[query_index].as_deref()
    }
    fn get_gapped_mode(&self) -> bool {
        self.m_Options.get_gapped_mode()
    }
    fn get_master_genetic_code(&self) -> i32 {
        self.m_QueryGeneticCode
    }
    fn get_slave_genetic_code(&self) -> i32 {
        self.m_DbGeneticCode
    }
    fn get_messages(&self) -> &[string] {
        &self.m_Errors
    }
}
