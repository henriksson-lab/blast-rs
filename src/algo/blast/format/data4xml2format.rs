//! algo/blast/format/data4xml2format: Implementation of the IBlastXML2ReportData interface for the programs.
use super::blastfmtutil::{CBlastFormattingMatrix, cblast_formatting_matrix};
use super::blastxml2_format::IBlastXML2ReportData;
use super::data4xmlformat::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::api::blast_options::CBlastOptions;
use crate::algo::blast::api::blast_results::{CBlastAncillaryData, CSearchResults};
use crate::algo::blast::api::blast_seqinfosrc::IBlastSeqInfoSrc;
use crate::algo::blast::api::blast_types::*;
use crate::algo::blast::api::sseqloc::CBlastSearchQuery;
use crate::algo::blast::core::blast_program::{blast_query_is_translated, blast_subject_is_translated};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::ncbiobj::deref;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seq::seqlocinfo::TMaskedQueryRegions;
use ncbi_toolkit::objects::*;
use ncbi_toolkit::objmgr::scope::CScope;
use ncbi_toolkit::objtools::align_format::align_format_util::*;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdbcommon::seq_db_resolve_db_path;
use std::rc::Rc;
use std::sync::Arc;

/// What was searched
pub enum ESubjects<'a> {
    /// Databases
    eDbs(&'a [SDbInfo]),
    /// Sequences, for bl2seq
    eSubjects(&'a dyn IBlastSeqInfoSrc),
}

pub struct CCmdLineBlastXML2ReportData<'a> {
    m_Query: Arc<CBlastSearchQuery>,
    m_Options: &'a CBlastOptions,
    m_Scope: CScope,
    /// name of blast database
    m_DbName: string,
    /// Num of seqs in m_DbName
    m_NumSequences: i64,
    /// Num of bases in m_DbName
    m_NumBases: i64,
    /// taxdb is found
    m_TaxDBFound: bool,
    /// true if bl2seq
    m_isBl2seq: bool,
    /// true if psiblast
    m_isIterative: bool,
    m_AncillaryData: Vec<Option<Arc<CBlastAncillaryData>>>,
    m_Alignments: Vec<Option<Arc<CSeq_align_set>>>,
    m_Errors: Vec<string>,
    m_Matrix: Option<CBlastFormattingMatrix>,
    m_SubjectIds: Vec<string>,
    m_QueryMasks: TMaskedQueryRegions,
}

impl<'a> CCmdLineBlastXML2ReportData<'a> {
    /// The four constructors: `results` has one element, or those of the iterations or subjects.
    pub fn new(query: &Arc<CBlastSearchQuery>, results: &[Rc<CSearchResults>], opts: &'a CBlastOptions, scope: &CScope, subjects: ESubjects) -> Result<Self, CException> {
        let mut r = CCmdLineBlastXML2ReportData {
            m_Query: query.clone(),
            m_Options: opts,
            m_Scope: scope.clone(),
            m_DbName: string::new(),
            m_NumSequences: 0,
            m_NumBases: 0,
            m_TaxDBFound: false,
            m_isBl2seq: false,
            m_isIterative: false,
            m_AncillaryData: Vec::new(),
            m_Alignments: Vec::new(),
            m_Errors: Vec::new(),
            m_Matrix: None,
            m_SubjectIds: Vec::new(),
            m_QueryMasks: TMaskedQueryRegions::default(),
        };
        r.x_init_common()?;
        match subjects {
            ESubjects::eDbs(dbs_info) => r.x_init_db(dbs_info)?,
            ESubjects::eSubjects(subjects_info) => {
                r.m_isBl2seq = true;
                r.x_init_subjects(subjects_info)?;
            }
        }
        r.m_QueryMasks = deref(results.first())?.get_masked_query_regions().clone();
        for result in results {
            r.x_init_results(result);
        }
        Ok(r)
    }

    fn x_init_results(&mut self, results: &CSearchResults) {
        self.m_Alignments.push(results.get_seq_align());
        self.m_AncillaryData.push(results.get_ancillary_data().cloned());
        self.m_Errors.push(s_result_messages(results));
    }

    fn x_init_common(&mut self) -> Result<(), CException> {
        // For blastn with a matrix, the original makes one from memory that isn't initialized; nothing uses it.
        if let Some(matrix) = x_fill_score_matrix(self.m_Options.get_matrix_name().as_deref(), self.m_Options.get_program_type())? {
            self.m_Matrix = Some(cblast_formatting_matrix(&matrix)?);
        }
        // Check to see if tax db info is available
        self.m_TaxDBFound = !seq_db_resolve_db_path(&b"taxdb.bti".to_vec())?.is_empty();
        self.m_isIterative = self.m_Options.is_iterative_search();
        Ok(())
    }

    fn x_init_db(&mut self, dbs_info: &[SDbInfo]) -> Result<(), CException> {
        if dbs_info.is_empty() {
            NCBI_THROW!(CException, eUnknown, "blastxml2: Empty db info");
        }
        for (n, i) in dbs_info.iter().enumerate() {
            if n != 0 {
                self.m_DbName.push(b' ');
            }
            self.m_DbName.extend_from_slice(&i.name);
            self.m_NumSequences += i.number_seqs as i64;
            self.m_NumBases += i.total_length;
        }
        Ok(())
    }

    fn x_init_subjects(&mut self, subjects_info: &dyn IBlastSeqInfoSrc) -> Result<(), CException> {
        let size = subjects_info.size()?;
        if size == 0 {
            NCBI_THROW!(CException, eUnknown, "blastxml2: Empty seq info src");
        }
        for i in 0..size {
            self.m_SubjectIds.push(CAlignFormatUtil::get_seq_id_string(&subjects_info.get_id(i as u32)?, true));
        }
        Ok(())
    }

    fn x_ancillary_data(&self, num: usize) -> Result<&CBlastAncillaryData, CException> {
        let Some(data) = self.m_AncillaryData.get(num) else {
            NCBI_THROW!(CException, eUnknown, "blastxml2: Invalid iteration number");
        };
        Ok(deref(data.as_ref())?)
    }
}

impl IBlastXML2ReportData for CCmdLineBlastXML2ReportData<'_> {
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
        s_c_string(self.m_Options.get_phi_pattern().as_deref())
    }
    fn get_filter_string(&self) -> string {
        s_filter_string(self.m_Options)
    }
    fn get_matrix_name(&self) -> string {
        s_c_string(self.m_Options.get_matrix_name().as_deref())
    }
    fn get_matrix(&self) -> Option<&CBlastFormattingMatrix> {
        self.m_Matrix.as_ref()
    }
    fn get_query_seq_loc(&self) -> &CSeq_loc {
        self.m_Query.get_query_seq_loc()
    }
    fn get_mask_locations(&self) -> &TMaskedQueryRegions {
        &self.m_QueryMasks
    }
    fn get_db_num_seqs(&self) -> i64 {
        self.m_NumSequences
    }
    fn get_db_length(&self) -> i64 {
        self.m_NumBases
    }
    fn get_length_adjustment(&self, num: usize) -> Result<i32, CException> {
        Ok(self.x_ancillary_data(num)?.get_length_adjustment() as i32)
    }
    fn get_effective_search_space(&self, num: usize) -> Result<i64, CException> {
        Ok(self.x_ancillary_data(num)?.get_search_space())
    }
    fn get_lambda(&self, num: usize) -> Result<f64, CException> {
        Ok(s_karlin_blk(self.x_ancillary_data(num)?).map_or(-1.0, |kbp| kbp.lambda))
    }
    fn get_kappa(&self, num: usize) -> Result<f64, CException> {
        Ok(s_karlin_blk(self.x_ancillary_data(num)?).map_or(-1.0, |kbp| kbp.k))
    }
    fn get_entropy(&self, num: usize) -> Result<f64, CException> {
        Ok(s_karlin_blk(self.x_ancillary_data(num)?).map_or(-1.0, |kbp| kbp.h))
    }
    fn get_scope(&self) -> &CScope {
        &self.m_Scope
    }
    fn get_alignment_set(&self, num: usize) -> Result<Option<&CSeq_align_set>, CException> {
        match self.m_Alignments.get(num) {
            Some(alignments) => Ok(alignments.as_deref()),
            None => NCBI_THROW!(CException, eUnknown, "blastxml2: Invalid iteration number"),
        }
    }
    fn get_query_genetic_code(&self) -> i32 {
        if blast_query_is_translated(self.m_Options.get_program_type()) != 0 { self.m_Options.get_query_genetic_code() } else { 0 }
    }
    fn get_db_genetic_code(&self) -> i32 {
        if blast_subject_is_translated(self.m_Options.get_program_type()) != 0 { self.m_Options.get_db_genetic_code() } else { 0 }
    }
    fn get_messages(&self, num: usize) -> string {
        self.m_Errors[num].clone()
    }
    fn get_subject_ids(&self) -> &[string] {
        &self.m_SubjectIds
    }
    fn is_bl2seq(&self) -> bool {
        self.m_isBl2seq
    }
    fn get_num_of_search_results(&self) -> usize {
        self.m_Alignments.len()
    }
    fn can_get_tax_info(&self) -> bool {
        self.m_TaxDBFound
    }
    fn is_gapped_search(&self) -> bool {
        self.m_Options.get_gapped_mode()
    }
    fn get_composition_based_stats(&self) -> i32 {
        self.m_Options.get_composition_based_stats() as i32
    }
    fn get_bl2seq_mode(&self) -> string {
        string::new()
    }
    fn is_iterative_search(&self) -> bool {
        self.m_isIterative
    }
    fn get_entrez_query(&self) -> string {
        string::new()
    }
}
