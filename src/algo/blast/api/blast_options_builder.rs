//! algo/blast/api/blast_options_builder: builds the options of a search from the parameters of the BLAST4 protocol.
use super::blast_aux::{e_program_to_task_name, program_name_to_enum};
use super::blast_exception::CBlastException;
use super::blast_options::EAPILocality;
use super::blast_options_handle::{CBlastOptionsFactory, CBlastOptionsHandle};
use super::blast_types::*;
use super::remote_blast::CRemoteBlastException;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_program::blast_query_is_nucleotide;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::{TGi, TTaxId};
use ncbi_toolkit::util::range::TSeqRange;
use ncbi_toolkit::{NCBI_THROW, STR};
use std::ffi::CString;
use std::sync::Arc;

pub type TMaskList = Vec<CBlast4_mask>;

/// `c_str()`: up to the first zero
fn s_c_str(s: &string) -> CString {
    CString::new(s.split(|&c| c == 0).next().unwrap_or(b"")).unwrap_or_default()
}

/// The numbers are unsigned. The protocol's lists of large numbers have another type, and aren't taken.
fn s_gi_list(int_list: &[i32]) -> Vec<TGi> {
    int_list.iter().map(|&gi| gi as u32 as TGi).collect()
}

/// Class to build CBlastOptionsHandle from blast4 ASN objects.
pub struct CBlastOptionsBuilder {
    /// Program value for blast4 protocol.
    m_Program: string,
    /// Service value for blast4 protocol.
    m_Service: string,
    /// Culling limit.
    m_PerformCulling: bool,
    /// HSP range max.
    m_HspRangeMax: i32,
    m_EntrezQuery: Option<string>,
    m_FirstDbSeq: Option<i32>,
    m_FinalDbSeq: Option<i32>,
    m_GiList: Option<Vec<TGi>>,
    m_NegativeGiList: Option<Vec<TGi>>,
    m_DbFilteringAlgorithmId: Option<i32>,
    m_DbFilteringAlgorithmKey: Option<string>,
    m_SubjectMaskingType: Option<ESubjectMaskingType>,
    m_QueryMasks: Option<TMaskList>,
    /// Whether to ignore query masks, this is part of the CBlastOptionsBuilder's state
    m_IgnoreQueryMasks: bool,
    /// The range restriction applied to the query
    m_QueryRange: TSeqRange,
    m_Locality: EAPILocality,
    m_IgnoreUnsupportedOptions: bool,
    m_ForceMbIndex: bool,
    m_MbIndexName: string,
    m_TaxidList: Option<Vec<TTaxId>>,
    m_NegativeTaxidList: Option<Vec<TTaxId>>,
}

/// Whether a value was given, and the value or else an empty one
macro_rules! OPTIONAL {
    ($($have:ident $get:ident $m:ident: $t:ty;)*) => { impl CBlastOptionsBuilder {
        $(pub fn $have(&self) -> bool {
            self.$m.is_some()
        }
        pub fn $get(&self) -> $t {
            self.$m.clone().unwrap_or_default()
        })*
    } };
}
OPTIONAL! {
    have_entrez_query get_entrez_query m_EntrezQuery: string;
    have_first_db_seq get_first_db_seq m_FirstDbSeq: i32;
    have_final_db_seq get_final_db_seq m_FinalDbSeq: i32;
    have_gi_list get_gi_list m_GiList: Vec<TGi>;
    have_negative_gi_list get_negative_gi_list m_NegativeGiList: Vec<TGi>;
    have_taxid_list get_taxid_list m_TaxidList: Vec<TTaxId>;
    have_negative_taxid_list get_negative_taxid_list m_NegativeTaxidList: Vec<TTaxId>;
    has_db_filtering_algorithm_id get_db_filtering_algorithm_id m_DbFilteringAlgorithmId: i32;
    has_db_filtering_algorithm_key get_db_filtering_algorithm_key m_DbFilteringAlgorithmKey: string;
    has_subject_masking_type get_subject_masking_type m_SubjectMaskingType: ESubjectMaskingType;
    have_query_masks get_query_masks m_QueryMasks: TMaskList;
}

impl CBlastOptionsBuilder {
    /// Construct from Blast4 values of program and service.
    pub fn new(program: &[u8], service: &[u8], locality: EAPILocality, ignore_unsupported_options: bool) -> Self {
        CBlastOptionsBuilder {
            m_Program: program.to_vec(),
            m_Service: service.to_vec(),
            m_PerformCulling: false,
            m_HspRangeMax: 0,
            m_EntrezQuery: None,
            m_FirstDbSeq: None,
            m_FinalDbSeq: None,
            m_GiList: None,
            m_NegativeGiList: None,
            m_DbFilteringAlgorithmId: None,
            m_DbFilteringAlgorithmKey: None,
            m_SubjectMaskingType: None,
            m_QueryMasks: None,
            m_IgnoreQueryMasks: false,
            m_QueryRange: TSeqRange::get_empty(),
            m_Locality: locality,
            m_IgnoreUnsupportedOptions: ignore_unsupported_options,
            m_ForceMbIndex: false,
            m_MbIndexName: string::new(),
            m_TaxidList: None,
            m_NegativeTaxidList: None,
        }
    }

    pub fn get_restricted_query_range(&self) -> TSeqRange {
        self.m_QueryRange
    }

    pub fn set_ignore_unsupported_options(&mut self, ignore: bool) {
        self.m_IgnoreUnsupportedOptions = ignore;
    }

    /// Compute the EProgram value to use for this search.
    pub fn compute_program(program: &[u8], service: &[u8]) -> Result<EProgram, CException> {
        let mut p = &program.to_ascii_lowercase()[..];
        let s = &service.to_ascii_lowercase()[..];
        let mut found = false;
        // a. is there a program for phi?  Should there be?
        // b. what are the other services?
        let mut change: Option<&[u8]> = None;
        match (p, s) {
            (b"blastp", b"rpsblast") => change = Some(b"rpsblast"),
            (b"blastp", b"psi") => change = Some(b"psiblast"),
            (b"blastp", b"delta_blast") => change = Some(b"deltablast"),
            (b"blastp", b"phi" | b"indexed") => found = true,
            (b"blastn", b"megablast") => change = Some(b"megablast"),
            (b"blastn", b"vecscreen") => change = Some(b"vecscreen"),
            (b"blastn", b"sra" | b"wgs" | b"indexed") => found = true,
            (b"tblastn", b"rpsblast") => change = Some(b"rpstblastn"),
            (b"tblastn", b"psi") => change = Some(b"psitblastn"),
            (b"tblastn", b"sra" | b"wgs") => found = true,
            (b"tblastx", _) => found = true,
            (b"blastx", b"rpsblast") => change = Some(b"rpstblastn"),
            _ => {}
        }
        if let Some(name) = change {
            p = name;
            found = true;
        }
        if !found && s != b"plain" && s != b"multi_blast" {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Unsupported combination of program (", program, ") and service (", service, ")."));
        }
        program_name_to_enum(p)
    }

    /// Process a single option, which may be local, or for the builder.
    fn x_process_one_option(&mut self, opts: &CBlastOptionsHandle, p: &CBlast4_parameter) -> Result<(), CException> {
        let v = &p.value;
        let nm = &p.name;
        if nm.is_empty() {
            NCBI_THROW!(CBlastException, eInvalidArgument, "Option has no name.");
        }
        let mut found = true;
        let bo = opts.set_options();
        let m = |opt: EBlastOptIdx| CBlast4Field::get(opt).r#match(p);

        match nm[0] {
            b'B' => {
                if m(eBlastOpt_BestHitScoreEdge) {
                    bo.set_best_hit_score_edge(*v.get_real()?)?
                } else if m(eBlastOpt_BestHitOverhang) {
                    bo.set_best_hit_overhang(*v.get_real()?)?
                } else {
                    found = false
                }
            }
            b'C' => {
                if m(eBlastOpt_CompositionBasedStats) {
                    bo.set_composition_based_stats(*v.get_integer()? as _)?
                } else if m(eBlastOpt_Culling) {
                    self.m_PerformCulling = *v.get_boolean()?
                } else if m(eBlastOpt_CullingLimit) {
                    bo.set_culling_limit(*v.get_integer()?)?
                } else if m(eBlastOpt_CutoffScore) {
                    opts.set_cutoff_score(*v.get_integer()?)?
                } else {
                    found = false
                }
            }
            b'D' => {
                if m(eBlastOpt_DbGeneticCode) {
                    bo.set_db_genetic_code(*v.get_integer()?)?
                } else if m(eBlastOpt_DbLength) {
                    opts.set_db_length(*v.get_big_integer()?)?
                } else if m(eBlastOpt_DustFiltering) {
                    bo.set_dust_filtering(*v.get_boolean()?)?
                } else if m(eBlastOpt_DustFilteringLevel) {
                    bo.set_dust_filtering_level(*v.get_integer()?)?
                } else if m(eBlastOpt_DustFilteringWindow) {
                    bo.set_dust_filtering_window(*v.get_integer()?)?
                } else if m(eBlastOpt_DustFilteringLinker) {
                    bo.set_dust_filtering_linker(*v.get_integer()?)?
                } else if m(eBlastOpt_DbFilteringAlgorithmId) {
                    self.m_DbFilteringAlgorithmId = Some(*v.get_integer()?)
                } else if m(eBlastOpt_DbFilteringAlgorithmKey) {
                    self.m_DbFilteringAlgorithmKey = Some(v.get_string()?.clone())
                } else if m(eBlastOpt_DomainInclusionThreshold) {
                    bo.set_domain_inclusion_threshold(*v.get_real()?)?
                } else {
                    found = false
                }
            }
            b'E' => {
                if m(eBlastOpt_EffectiveSearchSpace) {
                    opts.set_effective_search_space(*v.get_big_integer()?)?
                } else if m(eBlastOpt_EntrezQuery) {
                    self.m_EntrezQuery = Some(v.get_string()?.clone())
                } else if m(eBlastOpt_EvalueThreshold) || nm == b"EvalueThreshold" {
                    match v {
                        CBlast4_value::e_Real(x) => opts.set_evalue_threshold(*x)?,
                        CBlast4_value::e_Cutoff(CBlast4_cutoff::e_E_value(x)) => opts.set_evalue_threshold(*x)?,
                        _ => NCBI_THROW!(CBlastException, eInvalidArgument, "EvalueThreshold has unsupported type."),
                    }
                } else {
                    found = false
                }
            }
            b'F' => {
                if m(eBlastOpt_FilterString) {
                    opts.set_filter_string(Some(&s_c_str(v.get_string()?)), true)?
                } else if m(eBlastOpt_FinalDbSeq) {
                    self.m_FinalDbSeq = Some(*v.get_integer()?)
                } else if m(eBlastOpt_FirstDbSeq) {
                    self.m_FirstDbSeq = Some(*v.get_integer()?)
                } else if m(eBlastOpt_ForceMbIndex) {
                    self.m_ForceMbIndex = *v.get_boolean()?
                } else {
                    found = false
                }
            }
            b'G' => {
                if m(eBlastOpt_GapExtensionCost) {
                    bo.set_gap_extension_cost(*v.get_integer()?)?
                } else if m(eBlastOpt_GapOpeningCost) {
                    bo.set_gap_opening_cost(*v.get_integer()?)?
                } else if m(eBlastOpt_GiList) {
                    self.m_GiList = Some(s_gi_list(v.get_integer_list()?))
                } else if m(eBlastOpt_GapTracebackAlgorithm) {
                    bo.set_gap_traceback_algorithm(*v.get_integer()? as _)?
                } else if m(eBlastOpt_GapTrigger) {
                    bo.set_gap_trigger(*v.get_real()?)?
                } else if m(eBlastOpt_GapXDropoff) {
                    bo.set_gap_x_dropoff(*v.get_real()?)?
                } else if m(eBlastOpt_GapXDropoffFinal) {
                    bo.set_gap_x_dropoff_final(*v.get_real()?)?
                } else if m(eBlastOpt_GapExtnAlgorithm) {
                    bo.set_gap_extn_algorithm(*v.get_integer()? as _)?
                } else {
                    found = false
                }
            }
            b'H' => {
                if m(eBlastOpt_HitlistSize) {
                    opts.set_hitlist_size(*v.get_integer()?)?
                } else if m(eBlastOpt_HspRangeMax) {
                    self.m_HspRangeMax = *v.get_integer()?
                } else {
                    found = false
                }
            }
            b'I' => {
                if m(eBlastOpt_InclusionThreshold) {
                    bo.set_inclusion_threshold(*v.get_real()?)?
                } else if m(eBlastOpt_IgnoreMsaMaster) {
                    bo.set_ignore_msa_master(*v.get_boolean()?)?
                } else {
                    found = false
                }
            }
            b'L' => {
                if m(eBlastOpt_LCaseMask) {
                    if !self.m_IgnoreQueryMasks {
                        self.m_QueryMasks.get_or_insert_default().push(v.get_query_mask()?.clone());
                    }
                } else if m(eBlastOpt_LongestIntronLength) {
                    bo.set_longest_intron_length(*v.get_integer()?)?
                } else {
                    found = false
                }
            }
            b'M' => {
                if m(eBlastOpt_MBTemplateLength) {
                    bo.set_mb_template_length(*v.get_integer()? as u8)?
                } else if m(eBlastOpt_MBTemplateType) {
                    bo.set_mb_template_type(*v.get_integer()? as u8)?
                } else if m(eBlastOpt_MatchReward) {
                    bo.set_match_reward(*v.get_integer()?)?
                } else if m(eBlastOpt_MatrixName) {
                    bo.set_matrix_name(Some(&s_c_str(v.get_string()?)))?
                } else if m(eBlastOpt_MatrixTable) {
                    // This is no longer used.
                } else if m(eBlastOpt_MismatchPenalty) {
                    bo.set_mismatch_penalty(*v.get_integer()?)?
                } else if m(eBlastOpt_MaskAtHash) {
                    bo.set_mask_at_hash(*v.get_boolean()?)?
                } else if m(eBlastOpt_MbIndexName) {
                    self.m_MbIndexName = v.get_string()?.clone()
                } else if m(eBlastOpt_MaxHspsPerSubject) {
                    bo.set_max_hsps_per_subject(*v.get_integer()?)?
                } else {
                    found = false
                }
            }
            b'O' => {
                if m(eBlastOpt_OutOfFrameMode) {
                    bo.set_out_of_frame_mode(*v.get_boolean()?)?
                } else {
                    found = false
                }
            }
            b'N' => {
                if m(eBlastOpt_NegativeGiList) {
                    self.m_NegativeGiList = Some(s_gi_list(v.get_integer_list()?))
                } else if m(eBlastOpt_NegativeTaxidList) {
                    self.m_NegativeTaxidList = Some(v.get_integer_list()?.clone())
                } else {
                    found = false
                }
            }
            b'P' => {
                if m(eBlastOpt_PHIPattern) {
                    if !v.get_string()?.is_empty() {
                        let is_na = unsafe { blast_query_is_nucleotide(bo.get_program_type()) != 0 };
                        bo.set_phi_pattern(Some(&s_c_str(v.get_string()?)), is_na)?
                    }
                } else if m(eBlastOpt_PercentIdentity) {
                    opts.set_percent_identity(*v.get_real()?)?
                } else if m(eBlastOpt_PseudoCount) {
                    bo.set_pseudo_count(*v.get_integer()?)?
                } else {
                    found = false
                }
            }
            b'Q' => {
                if m(eBlastOpt_QueryGeneticCode) {
                    bo.set_query_genetic_code(*v.get_integer()?)?
                } else if m(eBlastOpt_QueryCovHspPerc) {
                    opts.set_query_cov_hsp_perc(*v.get_real()?)?
                } else {
                    found = false
                }
            }
            b'R' => {
                if m(eBlastOpt_RepeatFiltering) {
                    bo.set_repeat_filtering(*v.get_boolean()?)?
                } else if m(eBlastOpt_RepeatFilteringDB) {
                    bo.set_repeat_filtering_db(Some(&s_c_str(v.get_string()?)))?
                } else if m(eBlastOpt_RequiredStart) {
                    {
                        self.m_QueryRange.set_from(*v.get_integer()? as u32);
                    }
                } else if m(eBlastOpt_RequiredEnd) {
                    {
                        self.m_QueryRange.set_to_open(*v.get_integer()? as u32);
                    }
                } else {
                    found = false
                }
            }
            b'S' => {
                if m(eBlastOpt_StrandOption) {
                    bo.set_strand_option(*v.get_strand_type()?)?
                } else if m(eBlastOpt_SegFiltering) {
                    bo.set_seg_filtering(*v.get_boolean()?)?
                } else if m(eBlastOpt_SegFilteringWindow) {
                    bo.set_seg_filtering_window(*v.get_integer()?)?
                } else if m(eBlastOpt_SegFilteringLocut) {
                    bo.set_seg_filtering_locut(*v.get_real()?)?
                } else if m(eBlastOpt_SegFilteringHicut) {
                    bo.set_seg_filtering_hicut(*v.get_real()?)?
                } else if m(eBlastOpt_SumStatisticsMode) {
                    bo.set_sum_statistics_mode(*v.get_boolean()?)?
                } else if m(eBlastOpt_SmithWatermanMode) {
                    bo.set_smith_waterman_mode(*v.get_boolean()?)?
                } else if m(eBlastOpt_SubjectMaskingType) {
                    self.m_SubjectMaskingType = Some(*v.get_integer()? as _)
                } else {
                    found = false
                }
            }
            b'T' => {
                if m(eBlastOpt_TaxidList) {
                    self.m_TaxidList = Some(v.get_integer_list()?.clone())
                } else {
                    found = false
                }
            }
            b'U' => {
                if m(eBlastOpt_GappedMode) {
                    // Notes: (1) this is the inverse of the corresponding blast4 concept
                    // (2) blast4 always returns this option regardless of whether the value matches the default.
                    opts.set_gapped_mode(!*v.get_boolean()?)?
                } else if m(eBlastOpt_UnifiedP) {
                    bo.set_unified_p(*v.get_integer()?)?
                } else if m(eBlastOpt_SubjectBestHit) {
                    bo.set_subject_best_hit()?
                } else {
                    found = false
                }
            }
            b'W' => {
                if m(eBlastOpt_WindowMaskerTaxId) {
                    opts.set_options().set_window_masker_tax_id(*v.get_integer()?)?
                } else if m(eBlastOpt_WindowSize) {
                    opts.set_window_size(*v.get_integer()?)?
                } else if m(eBlastOpt_WordSize) {
                    bo.set_word_size(*v.get_integer()?)?
                } else if m(eBlastOpt_WordThreshold) {
                    bo.set_word_threshold(*v.get_integer()? as f64)?
                } else {
                    found = false
                }
            }
            _ => found = false,
        }

        if !found {
            if self.m_IgnoreUnsupportedOptions {
                return Ok(());
            }
            NCBI_THROW!(CRemoteBlastException, eServiceNotAvailable, STR!("Internal: Error processing option [", nm, "] type [", (v.which() as i32).to_string(), "]."));
        }
        Ok(())
    }

    /// Process all options in blast4 list.
    fn x_process_options(&mut self, opts: &CBlastOptionsHandle, l: Option<&CBlast4_parameters>) -> Result<(), CException> {
        for p in l.into_iter().flat_map(|l| l.iter()) {
            self.x_process_one_option(opts, p)?;
        }
        Ok(())
    }

    /// Apply values directly to BlastOptions object.
    fn x_apply_interactions(&self, boh: &CBlastOptionsHandle) -> Result<(), CException> {
        let bo = boh.set_options();
        if self.m_PerformCulling {
            bo.set_culling_limit(self.m_HspRangeMax)?;
        }
        if self.m_ForceMbIndex {
            bo.set_use_index(true, &self.m_MbIndexName, self.m_ForceMbIndex, false)?;
        }
        Ok(())
    }

    /// Adjust the EProgram based on option values.
    pub fn adjust_program(l: Option<&[CBlast4_parameter]>, program: EProgram, program_string: &[u8]) -> Result<EProgram, CException> {
        let Some(l) = l else {
            return Ok(program);
        };
        // PHI-BLAST pattern trumps all other options
        if l.iter().any(|p| CBlast4Field::get(eBlastOpt_PHIPattern).r#match(p)) {
            return match program {
                ePHIBlastn | eBlastn => Ok(ePHIBlastn),
                ePHIBlastp | eBlastp => Ok(ePHIBlastp),
                _ => NCBI_THROW!(
                    CRemoteBlastException,
                    eServiceNotAvailable,
                    STR!("Incorrect combination of option (", CBlast4Field::get_name_opt(eBlastOpt_PHIPattern), ") and program (", program_string, ")")
                ),
            };
        }
        for p in l {
            let m = |opt: EBlastOptIdx| CBlast4Field::get(opt).r#match(p);
            if m(eBlastOpt_MBTemplateLength) {
                if *p.value.get_integer()? != 0 {
                    return Ok(eDiscMegablast);
                }
            } else if m(eBlastOpt_Web_StepNumber) || m(eBlastOpt_Web_RunPsiBlast) || m(eBlastOpt_PseudoCount) || m(eBlastOpt_IgnoreMsaMaster) {
                // FIXME: should the last option be here?
                return Ok(ePSIBlast);
            }
        }
        Ok(program)
    }

    /// Build and return options as a CBlastOptionsHandle, and the name of the task.
    pub fn get_search_options(
        &mut self,
        aopts: Option<&CBlast4_parameters>,
        popts: Option<&CBlast4_parameters>,
        fopts: Option<&CBlast4_parameters>,
    ) -> Result<(Arc<CBlastOptionsHandle>, string), CException> {
        let mut program = Self::compute_program(&self.m_Program, &self.m_Service)?;
        let all_params: Vec<CBlast4_parameter> = [aopts, popts, fopts].into_iter().flatten().flat_map(|l| l.iter().cloned()).collect();
        program = Self::adjust_program(Some(&all_params), program, &self.m_Program)?;

        // Using eLocal allows more of the options to be returned to the user.
        let cboh = Arc::new(CBlastOptionsFactory::create(program, self.m_Locality)?);
        let task_name = e_program_to_task_name(program).into();

        self.m_IgnoreQueryMasks = false;
        self.x_process_options(&cboh, aopts)?;

        self.m_IgnoreQueryMasks = self.m_QueryMasks.is_some();
        self.x_process_options(&cboh, popts)?;

        self.x_apply_interactions(&cboh)?;
        Ok((cboh, task_name))
    }
}
