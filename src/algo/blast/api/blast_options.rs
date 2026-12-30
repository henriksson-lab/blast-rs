//! algo/blast/api/blast_options (`blast_options.hpp`, `blast_options_cxx.cpp`): the options of a search,
//! and their form for a search on NCBI's servers.
//!
//! The original keeps a local and a remote half and can leave out either. But its constructor turns
//! "remote only" into "both", so the local half is always there; the checks for its absence, and their
//! messages, are left out. Setters fail for options that have no remote form. Setters of local options
//! alone return a `Result` as well, so that all are used the same way.
//! Left out: `DebugDump`; remote values of the types `TSeqLocVector` and `ESeedContainerType`, which nothing sets.
use super::blast_aux::CAutomaticGenCodeSingleton;
use super::blast_exception::CBlastException;
use super::blast_memento_priv::CBlastOptionsMemento;
use super::blast_options_local_priv::CBlastOptionsLocal;
use super::blast_types::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::composition_adjustment::composition_constants::ECompoAdjustModes;
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::blast::*;
use ncbi_toolkit::objects::seqloc::ENa_strand;
use core::cell::{Cell, RefCell, RefMut};
use core::ffi::{CStr, c_char};
use std::sync::Arc;

/// Encapsulates all blast input parameters in the form of the BLAST4 protocol
pub(super) struct CBlastOptionsRemote {
    /// Pointer to the parameters
    m_ReqOpts: RefCell<CBlast4_parameters>,
    m_DefaultsMode: Cell<bool>,
}

/// The end of each `SetValue`: the option has no remote form for a value of this type.
/// `line` is the line of the original.
fn x_throw_option(opt: EBlastOptIdx, v: &str, line: i32) -> Result<(), CException> {
    NCBI_THROW!(CBlastException, eInvalidOptions, format!("err:tried to set option ({opt}) and value ({v}), line ({line})."))
}

/// `%f`
fn s_format_f(v: f64) -> String {
    if v.is_nan() { "nan".into() } else { format!("{v:.6}") }
}

impl CBlastOptionsRemote {
    fn new() -> Self {
        CBlastOptionsRemote { m_ReqOpts: RefCell::default(), m_DefaultsMode: Cell::new(false) }
    }

    /// `SetValue(EBlastOptIdx, const EProgram&)`
    fn set_value_program(&self, opt: EBlastOptIdx, v: EProgram) -> Result<(), CException> {
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            eBlastOpt_Program => Ok(()),
            _ => x_throw_option(opt, &(v as i32).to_string(), 365),
        }
    }

    /// `SetValue(EBlastOptIdx, const int&)`
    fn set_value_int(&self, opt: EBlastOptIdx, v: i32) -> Result<(), CException> {
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            // do nothing, should be specified by the task
            eBlastOpt_LookupTableType => return Ok(()),
            // These are no BLAST4 options.
            eBlastOpt_CutoffScore => return Ok(()),
            eBlastOpt_DbSeqNum | eBlastOpt_DbLength => return Ok(()),
            eBlastOpt_StrandOption => {
                let strand = match v {
                    1 => Some(eBlast4_strand_type_forward_strand),
                    2 => Some(eBlast4_strand_type_reverse_strand),
                    3 => Some(eBlast4_strand_type_both_strands),
                    _ => None,
                };
                // Other values fall through to the integer options, as in the original.
                self.x_set_param(opt, strand.map_or(CBlast4_value::e_Integer(v), CBlast4_value::e_Strand_type));
            }
            // Here the original falls through as well, with the same result: `v < eNumCompoAdjustModes` or not.
            eBlastOpt_CompositionBasedStats
            | eBlastOpt_WordSize
            // Added for rmblastn and the new masklevel option. -RMH-
            | eBlastOpt_MaskLevel
            | eBlastOpt_WindowSize
            | eBlastOpt_GapOpeningCost
            | eBlastOpt_GapExtensionCost
            | eBlastOpt_HitlistSize
            | eBlastOpt_MatchReward
            | eBlastOpt_MismatchPenalty
            | eBlastOpt_WordThreshold
            | eBlastOpt_PseudoCount
            | eBlastOpt_MBTemplateLength
            | eBlastOpt_MBTemplateType
            | eBlastOpt_GapExtnAlgorithm
            | eBlastOpt_GapTracebackAlgorithm
            | eBlastOpt_SegFilteringWindow
            | eBlastOpt_DustFilteringLevel
            | eBlastOpt_DustFilteringWindow
            | eBlastOpt_DustFilteringLinker
            | eBlastOpt_CullingLimit
            | eBlastOpt_LongestIntronLength
            | eBlastOpt_QueryGeneticCode
            | eBlastOpt_DbGeneticCode
            | eBlastOpt_UnifiedP
            | eBlastOpt_WindowMaskerTaxId
            | eBlastOpt_MaxHspsPerSubject => self.x_set_param(opt, CBlast4_value::e_Integer(v)),
            _ => return x_throw_option(opt, &v.to_string(), 538),
        }
        Ok(())
    }

    /// `SetValue(EBlastOptIdx, const double&)`
    fn set_value_double(&self, opt: EBlastOptIdx, v: f64) -> Result<(), CException> {
        // The expect value is recorded even while the defaults are set.
        if opt == eBlastOpt_EvalueThreshold {
            self.x_set_param(opt, CBlast4_value::e_Cutoff(CBlast4_cutoff::e_E_value(v)));
            return Ok(());
        }
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            eBlastOpt_XDropoff => {}
            eBlastOpt_PercentIdentity
            | eBlastOpt_QueryCovHspPerc
            | eBlastOpt_InclusionThreshold
            | eBlastOpt_GapXDropoff
            | eBlastOpt_GapXDropoffFinal
            | eBlastOpt_SegFilteringLocut
            | eBlastOpt_SegFilteringHicut
            | eBlastOpt_GapTrigger
            | eBlastOpt_BestHitScoreEdge
            | eBlastOpt_BestHitOverhang
            | eBlastOpt_DomainInclusionThreshold => self.x_set_param(opt, CBlast4_value::e_Real(v)),
            _ => return x_throw_option(opt, &s_format_f(v), 623),
        }
        Ok(())
    }

    /// `SetValue(EBlastOptIdx, const char*)`
    fn set_value_string(&self, opt: EBlastOptIdx, v: Option<&CStr>) -> Result<(), CException> {
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            eBlastOpt_FilterString
            | eBlastOpt_RepeatFilteringDB
            | eBlastOpt_MatrixName
            | eBlastOpt_WindowMaskerDatabase
            | eBlastOpt_PHIPattern
            | eBlastOpt_MbIndexName => {
                self.x_set_param(opt, CBlast4_value::e_String(v.map_or(string::new(), |x| x.to_bytes().to_vec())));
                Ok(())
            }
            _ => {
                let v = v.map_or(&b"(null)"[..], |x| x.to_bytes());
                x_throw_option(opt, &String::from_utf8_lossy(&v[..v.len().min(20)]), 666)
            }
        }
    }

    /// `SetValue(EBlastOptIdx, const bool&)`
    fn set_value_bool(&self, opt: EBlastOptIdx, v: bool) -> Result<(), CException> {
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            eBlastOpt_GappedMode => self.x_set_param(opt, CBlast4_value::e_Boolean(!v)), // inverted
            // Added for rmblastn and the new masklevel option. -RMH-
            eBlastOpt_ComplexityAdjMode
            | eBlastOpt_OutOfFrameMode
            | eBlastOpt_SegFiltering
            | eBlastOpt_DustFiltering
            | eBlastOpt_RepeatFiltering
            | eBlastOpt_MaskAtHash
            | eBlastOpt_SumStatisticsMode
            | eBlastOpt_SmithWatermanMode
            | eBlastOpt_ForceMbIndex
            | eBlastOpt_IgnoreMsaMaster
            | eBlastOpt_SubjectBestHit => self.x_set_param(opt, CBlast4_value::e_Boolean(v)),
            _ => return x_throw_option(opt, if v { "true" } else { "false" }, 764),
        }
        Ok(())
    }

    /// `SetValue(EBlastOptIdx, const Int8&)`
    fn set_value_int8(&self, opt: EBlastOptIdx, v: i64) -> Result<(), CException> {
        if self.m_DefaultsMode.get() {
            return Ok(());
        }
        match opt {
            eBlastOpt_EffectiveSearchSpace | eBlastOpt_DbLength => {
                self.x_set_param(opt, CBlast4_value::e_Big_integer(v));
                Ok(())
            }
            _ => x_throw_option(opt, &s_format_f(v as f64), 791),
        }
    }

    /// `x_SetParam`, `x_SetOneParam`: records the value under the option's name.
    fn x_set_param(&self, opt: EBlastOptIdx, v: CBlast4_value) {
        self.x_attach_value(CBlast4_parameter { name: CBlast4Field::get(opt).get_name().clone(), value: v });
    }

    /// Replaces the parameter of the same name, or adds it.
    fn x_attach_value(&self, p: CBlast4_parameter) {
        let mut req_opts = self.m_ReqOpts.borrow_mut();
        for iter in req_opts.iter_mut() {
            if iter.name == p.name {
                *iter = p;
                return;
            }
        }
        req_opts.push(p);
    }

    /// `ResetValue`: removes the parameters of this name.
    fn reset_value(&self, opt: EBlastOptIdx) {
        let nm = CBlast4Field::get(opt).get_name();
        self.m_ReqOpts.borrow_mut().retain(|x| &x.name != nm);
    }
}

impl Clone for CBlastOptionsRemote {
    fn clone(&self) -> Self {
        CBlastOptionsRemote { m_ReqOpts: self.m_ReqOpts.clone(), m_DefaultsMode: self.m_DefaultsMode.clone() }
    }
}

/// Enumerates the possible contexts in which objects of this type can be used
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EAPILocality {
    /// To be used for running BLAST locally.
    eLocal,
    /// To be used when running BLAST remotely.
    eRemote,
    /// Both of the above
    eBoth,
}

/// Encapsulates ALL the BLAST algorithm's options. To ensure that the BLAST options are internally
/// consistent for the program and task, use CBlastOptionsFactory.
/// @note This class is just a data container
pub struct CBlastOptions {
    pub(super) m_Local: CBlastOptionsLocal,
    m_Remote: Option<CBlastOptionsRemote>,
    /// Program Name for Blast3
    m_ProgramName: RefCell<string>,
    /// Service Name for Blast3
    m_ServiceName: RefCell<string>,
    m_GenCodeSingletonVar: CAutomaticGenCodeSingleton,
}

unsafe impl Send for CBlastOptions {}
unsafe impl Sync for CBlastOptions {}

macro_rules! OPTIONS {
    ($($get:ident $set:ident $t:ty, $opt:ident $value:ident $(as $cast:ty)?;)*) => { impl CBlastOptions {
        $(pub fn $get(&self) -> $t {
            self.m_Local.$get()
        }
        pub fn $set(&self, x: $t) -> Result<(), CException> {
            self.m_Local.$set(x);
            if let Some(remote) = &self.m_Remote {
                remote.$value($opt, x $(as $cast)?)?;
            }
            Ok(())
        })*
    } };
}

OPTIONS! {
    get_lookup_table_type set_lookup_table_type ELookupTableType, eBlastOpt_LookupTableType set_value_int as i32;
    get_word_size set_word_size i32, eBlastOpt_WordSize set_value_int;
    // Megablast only lookup table options
    get_mb_template_length set_mb_template_length u8, eBlastOpt_MBTemplateLength set_value_int as i32;
    get_mb_template_type set_mb_template_type u8, eBlastOpt_MBTemplateType set_value_int as i32;

    // Query setup options
    get_mask_at_hash set_mask_at_hash bool, eBlastOpt_MaskAtHash set_value_bool;
    get_dust_filtering set_dust_filtering bool, eBlastOpt_DustFiltering set_value_bool;
    get_dust_filtering_level set_dust_filtering_level i32, eBlastOpt_DustFilteringLevel set_value_int;
    get_dust_filtering_window set_dust_filtering_window i32, eBlastOpt_DustFilteringWindow set_value_int;
    get_dust_filtering_linker set_dust_filtering_linker i32, eBlastOpt_DustFilteringLinker set_value_int;
    get_seg_filtering set_seg_filtering bool, eBlastOpt_SegFiltering set_value_bool;
    get_seg_filtering_window set_seg_filtering_window i32, eBlastOpt_SegFilteringWindow set_value_int;
    get_seg_filtering_locut set_seg_filtering_locut f64, eBlastOpt_SegFilteringLocut set_value_double;
    get_seg_filtering_hicut set_seg_filtering_hicut f64, eBlastOpt_SegFilteringHicut set_value_double;
    get_repeat_filtering set_repeat_filtering bool, eBlastOpt_RepeatFiltering set_value_bool;
    get_strand_option set_strand_option ENa_strand, eBlastOpt_StrandOption set_value_int;

    // Initial word options
    get_window_size set_window_size i32, eBlastOpt_WindowSize set_value_int;
    get_x_dropoff set_x_dropoff f64, eBlastOpt_XDropoff set_value_double;

    // Gapped extension options
    get_gap_x_dropoff set_gap_x_dropoff f64, eBlastOpt_GapXDropoff set_value_double;
    get_gap_x_dropoff_final set_gap_x_dropoff_final f64, eBlastOpt_GapXDropoffFinal set_value_double;
    get_gap_trigger set_gap_trigger f64, eBlastOpt_GapTrigger set_value_double;
    get_gap_extn_algorithm set_gap_extn_algorithm EBlastPrelimGapExt, eBlastOpt_GapExtnAlgorithm set_value_int as i32;
    get_gap_traceback_algorithm set_gap_traceback_algorithm EBlastTbackExt, eBlastOpt_GapTracebackAlgorithm set_value_int as i32;
    get_composition_based_stats set_composition_based_stats ECompoAdjustModes, eBlastOpt_CompositionBasedStats set_value_int as i32;
    get_smith_waterman_mode set_smith_waterman_mode bool, eBlastOpt_SmithWatermanMode set_value_bool;
    get_unified_p set_unified_p i32, eBlastOpt_UnifiedP set_value_int;

    // Hit saving options
    get_hitlist_size set_hitlist_size i32, eBlastOpt_HitlistSize set_value_int;
    get_max_num_hsp_per_sequence set_max_num_hsp_per_sequence i32, eBlastOpt_MaxNumHspPerSequence set_value_int;
    get_max_hsps_per_subject set_max_hsps_per_subject i32, eBlastOpt_MaxHspsPerSubject set_value_int;
    get_culling_limit set_culling_limit i32, eBlastOpt_CullingLimit set_value_int;
    get_best_hit_overhang set_best_hit_overhang f64, eBlastOpt_BestHitOverhang set_value_double;
    get_best_hit_score_edge set_best_hit_score_edge f64, eBlastOpt_BestHitScoreEdge set_value_double;
    get_evalue_threshold set_evalue_threshold f64, eBlastOpt_EvalueThreshold set_value_double;
    get_cutoff_score set_cutoff_score i32, eBlastOpt_CutoffScore set_value_int;
    get_percent_identity set_percent_identity f64, eBlastOpt_PercentIdentity set_value_double;
    get_query_cov_hsp_perc set_query_cov_hsp_perc f64, eBlastOpt_QueryCovHspPerc set_value_double;
    get_sum_statistics_mode set_sum_statistics_mode bool, eBlastOpt_SumStatisticsMode set_value_bool;
    get_longest_intron_length set_longest_intron_length i32, eBlastOpt_LongestIntronLength set_value_int;
    get_gapped_mode set_gapped_mode bool, eBlastOpt_GappedMode set_value_bool;
    get_mask_level set_mask_level i32, eBlastOpt_MaskLevel set_value_int;
    get_complexity_adj_mode set_complexity_adj_mode bool, eBlastOpt_ComplexityAdjMode set_value_bool;

    // Scoring options
    get_match_reward set_match_reward i32, eBlastOpt_MatchReward set_value_int;
    get_mismatch_penalty set_mismatch_penalty i32, eBlastOpt_MismatchPenalty set_value_int;
    get_gap_opening_cost set_gap_opening_cost i32, eBlastOpt_GapOpeningCost set_value_int;
    get_gap_extension_cost set_gap_extension_cost i32, eBlastOpt_GapExtensionCost set_value_int;
    get_frame_shift_penalty set_frame_shift_penalty i32, eBlastOpt_FrameShiftPenalty set_value_int;
    get_out_of_frame_mode set_out_of_frame_mode bool, eBlastOpt_OutOfFrameMode set_value_bool;

    // Effective Lengths options
    get_db_length set_db_length i64, eBlastOpt_DbLength set_value_int8;
    get_db_seq_num set_db_seq_num u32, eBlastOpt_DbSeqNum set_value_int as i32;
    get_effective_search_space set_effective_search_space i64, eBlastOpt_EffectiveSearchSpace set_value_int8;

    // PSI-Blast options
    get_inclusion_threshold set_inclusion_threshold f64, eBlastOpt_InclusionThreshold set_value_double;
    get_pseudo_count set_pseudo_count i32, eBlastOpt_PseudoCount set_value_int;
    get_ignore_msa_master set_ignore_msa_master bool, eBlastOpt_IgnoreMsaMaster set_value_bool;
    // DELTA-Blast options
    get_domain_inclusion_threshold set_domain_inclusion_threshold f64, eBlastOpt_DomainInclusionThreshold set_value_double;
}

/// Options that have no remote form, and are only set locally even if there is a remote half.
macro_rules! LOCAL_OPTIONS {
    ($($get:ident $set:ident $t:ty;)*) => { impl CBlastOptions {
        $(pub fn $get(&self) -> $t {
            self.m_Local.$get()
        }
        pub fn $set(&self, x: $t) -> Result<(), CException> {
            self.m_Local.$set(x);
            Ok(())
        })*
    } };
}

LOCAL_OPTIONS! {
    get_lookup_table_stride set_lookup_table_stride u32;
    get_lookup_db_filter set_lookup_db_filter bool;
    get_max_db_word_count set_max_db_word_count u8;
    get_read_quality_filtering set_read_quality_filtering bool;
    get_read_max_fraction_ambiguous set_read_max_fraction_ambiguous f64;
    get_read_min_dimer_entropy set_read_min_dimer_entropy i32;
    get_off_diagonal_range set_off_diagonal_range i32;
    get_max_mismatches set_max_mismatches i32;
    get_mismatch_window set_mismatch_window i32;
    get_chaining set_chaining bool;
    get_min_diag_separation set_min_diag_separation i32;
    get_low_score_perc set_low_score_perc f64;
    get_paired set_paired bool;
}

macro_rules! STRING_OPTIONS {
    ($($get:ident $set:ident $opt:ident;)*) => { impl CBlastOptions {
        $(pub fn $get(&self) -> Option<&CStr> {
            self.m_Local.$get()
        }
        pub fn $set(&self, x: Option<&CStr>) -> Result<(), CException> {
            self.m_Local.$set(x);
            if let Some(remote) = &self.m_Remote {
                remote.set_value_string($opt, x)?;
            }
            Ok(())
        })*
    } };
}

STRING_OPTIONS! {
    get_repeat_filtering_db set_repeat_filtering_db eBlastOpt_RepeatFilteringDB;
    get_matrix_name set_matrix_name eBlastOpt_MatrixName;
}

impl CBlastOptions {
    pub fn new(mut locality: EAPILocality) -> Self {
        // Remote only is not supported.
        if locality == EAPILocality::eRemote {
            locality = EAPILocality::eBoth;
        }
        CBlastOptions {
            m_Local: CBlastOptionsLocal::new(),
            m_Remote: (locality != EAPILocality::eLocal).then(CBlastOptionsRemote::new),
            m_ProgramName: RefCell::default(),
            m_ServiceName: RefCell::default(),
            m_GenCodeSingletonVar: CAutomaticGenCodeSingleton::new(0),
        }
    }

    /// `Clone()`: explicit deep copy of the Blast options object.
    pub fn clone_options(&self) -> Arc<CBlastOptions> {
        Arc::new(CBlastOptions {
            m_Local: self.m_Local.clone(),
            m_Remote: self.m_Remote.clone(),
            m_ProgramName: self.m_ProgramName.clone(),
            m_ServiceName: self.m_ServiceName.clone(),
            m_GenCodeSingletonVar: CAutomaticGenCodeSingleton::new(0),
        })
    }

    /// Return the locality used when the object was created
    pub fn get_locality(&self) -> EAPILocality {
        if self.m_Remote.is_none() { EAPILocality::eLocal } else { EAPILocality::eBoth }
    }

    /// Create a snapshot of the state of this object for internal use of its data structures (BLAST C++ APIs only)
    pub fn create_snapshot(&self) -> CBlastOptionsMemento {
        CBlastOptionsMemento::new(&self.m_Local)
    }

    /// Validate the options contained in this object
    pub fn validate(&self) -> Result<bool, CException> {
        self.m_Local.validate()
    }

    /// Accessors/Mutators for individual options
    pub fn get_program(&self) -> EProgram {
        self.m_Local.get_program()
    }

    pub fn set_program(&self, p: EProgram) -> Result<(), CException> {
        self.m_Local.set_program(p);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_program(eBlastOpt_Program, p)?;
        }
        Ok(())
    }

    /// Returns the CORE BLAST notion of program type
    pub fn get_program_type(&self) -> EBlastProgramType {
        self.m_Local.get_program_type()
    }

    /// Return true for PSI-Blast, PSI-Tblastn and Delta-Blast
    pub fn is_iterative_search(&self) -> bool {
        matches!(self.get_program(), ePSIBlast | ePSITblastn | eDeltaBlast)
    }

    /// Returns threshold
    pub fn get_word_threshold(&self) -> f64 {
        self.m_Local.get_word_threshold()
    }

    /// Sets WordThreshold
    pub fn set_word_threshold(&self, w: f64) -> Result<(), CException> {
        self.m_Local.set_word_threshold(w);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_int(eBlastOpt_WordThreshold, w as i32)?;
        }
        Ok(())
    }

    /// Clears the filtering options
    pub fn clear_filter_options(&self) -> Result<(), CException> {
        self.set_dust_filtering(false)?;
        self.set_seg_filtering(false)?;
        self.set_repeat_filtering(false)?;
        self.set_mask_at_hash(false)?;
        self.set_window_masker_tax_id(0)?;
        self.set_window_masker_database(None)
    }

    /// The caller has to free the string.
    pub fn get_filter_string(&self) -> *mut c_char {
        self.m_Local.get_filter_string()
    }

    /// The original's default is `clear` = true.
    pub fn set_filter_string(&self, f: Option<&CStr>, clear: bool) -> Result<(), CException> {
        // Clear if clear is true or filtering set to FALSE.
        if clear || f.is_some_and(|f| f.to_bytes().eq_ignore_ascii_case(b"F")) {
            self.clear_filter_options()?;
        }
        self.m_Local.set_filter_string(f);

        let Some(remote) = &self.m_Remote else { return Ok(()) };
        // When maintaining this code, please insure the following:
        //
        // 1. This list of items is parallel to the list found below, in the "set" block.
        // 2. Both lists should also correspond to the list of options in names.hpp and names.cpp that
        //    are related to filtering options.
        // 3. Blast4 server code should also support these options.
        let local = &self.m_Local;
        remote.set_value_bool(eBlastOpt_MaskAtHash, local.get_mask_at_hash())?;

        let mut do_dust = false;
        let mut do_seg = false;
        let mut do_rep = false;
        let program_type = self.get_program_type();
        unsafe {
            if blast_query_is_protein(program_type) != 0 || blast_query_is_translated(program_type) != 0 {
                do_seg = local.get_seg_filtering();
                remote.set_value_bool(eBlastOpt_SegFiltering, do_seg)?;
            } else {
                remote.reset_value(eBlastOpt_SegFiltering);
                remote.reset_value(eBlastOpt_SegFilteringWindow);
                remote.reset_value(eBlastOpt_SegFilteringLocut);
                remote.reset_value(eBlastOpt_SegFilteringHicut);
            }
            if blast_query_is_nucleotide(program_type) != 0 && blast_query_is_translated(program_type) == 0 {
                do_dust = local.get_dust_filtering();
                do_rep = local.get_repeat_filtering();
                remote.set_value_bool(eBlastOpt_DustFiltering, do_dust)?;
                remote.set_value_bool(eBlastOpt_RepeatFiltering, do_rep)?;
            } else {
                remote.reset_value(eBlastOpt_DustFiltering);
                remote.reset_value(eBlastOpt_DustFilteringLevel);
                remote.reset_value(eBlastOpt_DustFilteringWindow);
                remote.reset_value(eBlastOpt_DustFilteringLinker);
                remote.reset_value(eBlastOpt_RepeatFiltering);
                remote.reset_value(eBlastOpt_RepeatFilteringDB);
            }
        }
        if do_dust {
            remote.set_value_int(eBlastOpt_DustFilteringLevel, local.get_dust_filtering_level())?;
            remote.set_value_int(eBlastOpt_DustFilteringWindow, local.get_dust_filtering_window())?;
            remote.set_value_int(eBlastOpt_DustFilteringLinker, local.get_dust_filtering_linker())?;
        }
        if do_rep {
            remote.set_value_string(eBlastOpt_RepeatFilteringDB, local.get_repeat_filtering_db())?;
        }
        if do_seg {
            remote.set_value_int(eBlastOpt_SegFilteringWindow, local.get_seg_filtering_window())?;
            remote.set_value_double(eBlastOpt_SegFilteringLocut, local.get_seg_filtering_locut())?;
            remote.set_value_double(eBlastOpt_SegFilteringHicut, local.get_seg_filtering_hicut())?;
        }
        Ok(())
    }

    /// Get the window masker taxid (or 0 if not set).
    pub fn get_window_masker_tax_id(&self) -> i32 {
        self.m_Local.get_window_masker_tax_id()
    }

    /// Enable window masker and select a taxid (or 0 to disable).
    pub fn set_window_masker_tax_id(&self, value: i32) -> Result<(), CException> {
        self.m_Local.set_window_masker_tax_id(value);
        if let Some(remote) = &self.m_Remote {
            if value != 0 {
                remote.set_value_int(eBlastOpt_WindowMaskerTaxId, value)?;
            } else {
                remote.reset_value(eBlastOpt_WindowMaskerTaxId);
            }
        }
        Ok(())
    }

    /// Get the window masker database name (or NULL if not set).
    pub fn get_window_masker_database(&self) -> Option<&CStr> {
        self.m_Local.get_window_masker_database()
    }

    /// Enable window masker and select a database (or NULL to disable).
    pub fn set_window_masker_database(&self, value: Option<&CStr>) -> Result<(), CException> {
        self.m_Local.set_window_masker_database(value);
        if let Some(remote) = &self.m_Remote {
            if value.is_some() {
                remote.set_value_string(eBlastOpt_WindowMaskerDatabase, value)?;
            } else {
                remote.reset_value(eBlastOpt_WindowMaskerDatabase);
            }
        }
        Ok(())
    }

    pub fn get_query_genetic_code(&self) -> i32 {
        self.m_Local.get_query_genetic_code()
    }

    pub fn set_query_genetic_code(&self, gc: i32) -> Result<(), CException> {
        self.m_Local.set_query_genetic_code(gc);
        self.m_GenCodeSingletonVar.add_genetic_code(gc);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_int(eBlastOpt_QueryGeneticCode, gc)?;
        }
        Ok(())
    }

    pub fn get_subject_best_hit(&self) -> bool {
        self.m_Local.get_subject_best_hit()
    }

    pub fn set_subject_best_hit(&self) -> Result<(), CException> {
        self.m_Local.set_subject_best_hit();
        if let Some(remote) = &self.m_Remote {
            remote.set_value_bool(eBlastOpt_SubjectBestHit, true)?;
        }
        Ok(())
    }

    /// Get coefficients (a0, a1) for the cutoff score that depends on query length: a0 + a1 * length
    pub fn get_cutoff_score_coeffs(&self) -> Vec<f64> {
        self.m_Local.get_cutoff_score_coeffs()
    }

    pub fn set_cutoff_score_coeffs(&self, c: &[f64]) -> Result<(), CException> {
        self.m_Local.set_cutoff_score_coeffs(c);
        Ok(())
    }

    pub fn get_max_edit_distance(&self) -> i32 {
        self.m_Local.get_max_edit_distance()
    }

    pub fn set_max_edit_distance(&self, e: i32) -> Result<(), CException> {
        self.m_Local.set_max_edit_distance(e);
        if self.m_Remote.is_some() {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Error: SetMaxEditDistance() not available.");
        }
        Ok(())
    }

    pub fn get_splice_alignments(&self) -> bool {
        self.m_Local.get_splice()
    }

    pub fn set_splice_alignments(&self, s: bool) -> Result<(), CException> {
        self.m_Local.set_splice(s);
        Ok(())
    }

    /// `SetEffectiveSearchSpace(const vector<Int8>&)`
    pub fn set_effective_search_space_vector(&self, eff: &[i64]) -> Result<(), CException> {
        self.m_Local.set_effective_search_space_vector(eff);
        if let Some(remote) = &self.m_Remote {
            debug_assert!(!eff.is_empty());
            // This is the best we can do because remote BLAST only accepts one value for the effective search space
            remote.set_value_int8(eBlastOpt_EffectiveSearchSpace, eff[0])?;
        }
        Ok(())
    }

    pub fn get_db_genetic_code(&self) -> i32 {
        self.m_Local.get_db_genetic_code()
    }

    pub fn set_db_genetic_code(&self, gc: i32) -> Result<(), CException> {
        self.m_Local.set_db_genetic_code(gc);
        self.m_GenCodeSingletonVar.add_genetic_code(gc);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_int(eBlastOpt_DbGeneticCode, gc)?;
        }
        Ok(())
    }

    pub fn get_phi_pattern(&self) -> Option<&CStr> {
        self.m_Local.get_phi_pattern()
    }

    pub fn set_phi_pattern(&self, pattern: Option<&CStr>, is_dna: bool) -> Result<(), CException> {
        self.m_Local.set_phi_pattern(pattern, is_dna);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_string(eBlastOpt_PHIPattern, pattern)?;
        }
        Ok(())
    }

    /// Mark the options as no longer being the defaults of a task.
    pub fn done_defaults(&self) {
        self.set_defaults_mode(false);
    }

    /// This returns a list of parameters for remote searches.
    pub fn get_blast4_algo_opts(&self) -> Option<RefMut<'_, CBlast4_parameters>> {
        self.m_Remote.as_ref().map(|x| x.m_ReqOpts.borrow_mut())
    }

    pub fn get_use_index(&self) -> bool {
        self.m_Local.get_use_index()
    }

    pub fn get_force_index(&self) -> bool {
        self.m_Local.get_force_index()
    }

    pub fn get_is_old_style_mb_index(&self) -> bool {
        self.m_Local.get_is_old_style_mb_index()
    }

    pub fn get_mb_index_loaded(&self) -> bool {
        self.m_Local.get_mb_index_loaded()
    }

    pub fn get_index_name(&self) -> string {
        self.m_Local.get_index_name()
    }

    /// The original's defaults: true, "", false, false.
    pub fn set_use_index(&self, use_index: bool, index_name: &[u8], force_index: bool, old_style_index: bool) -> Result<(), CException> {
        self.m_Local.set_use_index(use_index, index_name, force_index, old_style_index);
        if let Some(remote) = &self.m_Remote {
            remote.set_value_bool(eBlastOpt_ForceMbIndex, force_index)?;
            if !index_name.is_empty() {
                let index_name = [index_name, b"\0"].concat();
                remote.set_value_string(eBlastOpt_MbIndexName, Some(CStr::from_bytes_until_nul(&index_name).unwrap()))?;
            }
        }
        Ok(())
    }

    pub fn set_mb_index_loaded(&self, index_loaded: bool) {
        self.m_Local.set_mb_index_loaded(index_loaded);
    }

    pub fn get_query_opts(&self) -> *mut QuerySetUpOptions {
        self.m_Local.m_QueryOpts.get()
    }

    pub fn get_lut_opts(&self) -> *mut LookupTableOptions {
        self.m_Local.m_LutOpts.get()
    }

    pub fn get_init_word_opts(&self) -> *mut BlastInitialWordOptions {
        self.m_Local.m_InitWordOpts.get()
    }

    pub fn get_extn_opts(&self) -> *mut BlastExtensionOptions {
        self.m_Local.m_ExtnOpts.get()
    }

    pub fn get_hit_save_opts(&self) -> *mut BlastHitSavingOptions {
        self.m_Local.m_HitSaveOpts.get()
    }

    pub fn get_psi_blast_opts(&self) -> *mut PSIBlastOptions {
        self.m_Local.m_PSIBlastOpts.get()
    }

    pub fn get_db_opts(&self) -> *mut BlastDatabaseOptions {
        self.m_Local.m_DbOpts.get()
    }

    pub fn get_scoring_opts(&self) -> *mut BlastScoringOptions {
        self.m_Local.m_ScoringOpts.get()
    }

    pub fn get_eff_len_opts(&self) -> *mut BlastEffectiveLengthsOptions {
        self.m_Local.m_EffLenOpts.get()
    }

    /// Set the program and service name for remote blast.
    pub fn set_remote_program_and_service_blast3(&self, p: &str, s: &str) {
        *self.m_ProgramName.borrow_mut() = p.into();
        *self.m_ServiceName.borrow_mut() = s.into();
    }

    /// Program and service name for remote blast.
    pub fn get_remote_program_and_service_blast3(&self) -> (string, string) {
        debug_assert!(self.m_Remote.is_some());
        (self.m_ProgramName.borrow().clone(), self.m_ServiceName.borrow().clone())
    }

    /// Both names, also of options that have no remote half; for tests.
    #[doc(hidden)]
    pub fn x_remote_names(&self) -> (string, string) {
        (self.m_ProgramName.borrow().clone(), self.m_ServiceName.borrow().clone())
    }

    /// For tests.
    #[doc(hidden)]
    pub fn x_delta_blast_opts(&self) -> *mut PSIBlastOptions {
        self.m_Local.m_DeltaBlastOpts.get()
    }

    /// While in this mode, remote options are not recorded: they are the server's defaults for the task.
    pub fn set_defaults_mode(&self, dmode: bool) {
        if let Some(remote) = &self.m_Remote {
            remote.m_DefaultsMode.set(dmode);
        }
    }

    pub fn get_defaults_mode(&self) -> bool {
        self.m_Remote.as_ref().is_some_and(|x| x.m_DefaultsMode.get())
    }
}

impl PartialEq for CBlastOptions {
    /// Only the local halves are compared.
    fn eq(&self, rhs: &Self) -> bool {
        self.m_Local == rhs.m_Local
    }
}
