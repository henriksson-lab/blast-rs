//! algo/blast/api/blast_options_local_priv: the options of a search that runs in this process.
//!
//! The options live in the structures of the C core. As in the original, one object is shared by the
//! options handle and the search, so all methods take `&self`; setting options while another thread
//! uses them is not allowed. C strings are `Option<&CStr>`; a returned one is valid until the option is set.
//! Left out: `DebugDump`.
use super::blast_aux::*;
use super::blast_exception::CBlastException;
use super::blast_types::*;
use super::core_ref::CCoreRef;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::composition_adjustment::composition_constants::{ECompoAdjustModes, eNoCompositionBasedStats};
use crate::algo::blast::core::blast_message::Blast_Message;
use crate::algo::blast::core::blast_def::eBoth;
use crate::algo::blast::core::blast_filter::{blast_filtering_options_from_string, blast_filtering_options_to_string};
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::hspfilter_besthit::*;
use crate::algo::blast::core::c_array::{CArray, CText, TextRef};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::ENa_strand;
use core::cell::{Cell, RefCell};
use core::ffi::CStr;
use core::ptr::null_mut;

/// Some subject sequences use a value of -1 for "no filtering of this kind".
const kInvalidFilterValue: i32 = -1;

fn s_c_str(s: &Option<CText>) -> Option<&CStr> {
    s.as_deref()
}

/// One of the structures of the options, for changes
macro_rules! OPTS {
    ($o:expr) => {
        // Safety: the structure exists as long as the object it is taken from, and a setter is the only one that uses it then
        unsafe { &mut *$o.get() }
    };
}

/// A member of one of the structures of the options, which always exist
macro_rules! CELL {
    ($o:expr, $f:ident) => {
        // Safety: the structure exists as long as the object it is taken from
        unsafe { s_cell(&*$o, &raw mut (*$o.get()).$f) }
    };
}

/// `p` has to belong to `_owner`.
unsafe fn s_cell<O, T>(_owner: &O, p: *mut T) -> &Cell<T> {
    &*p.cast()
}

/// Encapsulates all blast input parameters
pub struct CBlastOptionsLocal {
    /// Query setup options
    pub(super) m_QueryOpts: CQuerySetUpOptions,
    /// Lookup table options
    pub(super) m_LutOpts: CLookupTableOptions,
    /// Word settings
    pub(super) m_InitWordOpts: CBlastInitialWordOptions,
    /// Hit extension options
    pub(super) m_ExtnOpts: CBlastExtensionOptions,
    /// Hit saving options
    pub(super) m_HitSaveOpts: CBlastHitSavingOptions,
    /// PSI-Blast settings
    pub(super) m_PSIBlastOpts: CPSIBlastOptions,
    /// DELTA-Blast settings
    pub(super) m_DeltaBlastOpts: CPSIBlastOptions,
    /// Blast database settings
    pub(super) m_DbOpts: CBlastDatabaseOptions,
    /// Scoring options
    pub(super) m_ScoringOpts: CBlastScoringOptions,
    /// Effective lengths options
    pub(super) m_EffLenOpts: CBlastEffectiveLengthsOptions,
    /// Blast program
    m_Program: Cell<EProgram>,
    /// Use Megablast database index.
    m_UseMBIndex: Cell<bool>,
    m_ForceMBIndex: Cell<bool>,
    m_OldStyleMBIndex: Cell<bool>,
    m_MBIndexLoaded: Cell<bool>,
    m_MBIndexName: RefCell<string>,
}

unsafe impl Send for CBlastOptionsLocal {}
unsafe impl Sync for CBlastOptionsLocal {}

/// Getter and setter of a field: `get, set, options.field: C++ type [as the type in the structure]`.
macro_rules! FIELDS {
    ($($get:ident $set:ident $o:ident.$f:ident: $t:tt;)*) => { impl CBlastOptionsLocal {
        $(FIELDS! { @one $get $set $o.$f: $t })*
    } };
    (@one $get:ident $set:ident $o:ident.$f:ident: bool) => {
        pub fn $get(&self) -> bool {
            CELL!(&self.$o, $f).get() != 0
        }
        pub fn $set(&self, x: bool) {
            CELL!(&self.$o, $f).set(x as u8)
        }
    };
    (@one $get:ident $set:ident $o:ident.$f:ident: $t:ident) => {
        pub fn $get(&self) -> $t {
            CELL!(&self.$o, $f).get() as $t
        }
        pub fn $set(&self, x: $t) {
            CELL!(&self.$o, $f).set(x as _)
        }
    };
}

FIELDS! {
    get_word_threshold set_word_threshold m_LutOpts.threshold: f64;
    get_lookup_table_stride set_lookup_table_stride m_LutOpts.stride: u32;
    get_mb_template_length set_mb_template_length m_LutOpts.mb_template_length: u8;
    get_mb_template_type set_mb_template_type m_LutOpts.mb_template_type: u8;
    get_lookup_db_filter set_lookup_db_filter m_LutOpts.db_filter: bool;
    get_max_db_word_count set_max_db_word_count m_LutOpts.max_db_word_count: u8;

    get_strand_option set_strand_option m_QueryOpts.strand_option: ENa_strand;
    get_query_genetic_code set_query_genetic_code m_QueryOpts.genetic_code: i32;

    get_window_size set_window_size m_InitWordOpts.window_size: i32;
    get_off_diagonal_range set_off_diagonal_range m_InitWordOpts.scan_range: i32;
    get_x_dropoff set_x_dropoff m_InitWordOpts.x_dropoff: f64;
    get_gap_trigger set_gap_trigger m_InitWordOpts.gap_trigger: f64;

    get_gap_x_dropoff set_gap_x_dropoff m_ExtnOpts.gap_x_dropoff: f64;
    get_gap_x_dropoff_final set_gap_x_dropoff_final m_ExtnOpts.gap_x_dropoff_final: f64;
    get_gap_extn_algorithm set_gap_extn_algorithm m_ExtnOpts.e_prelim_gap_ext: EBlastPrelimGapExt;
    get_gap_traceback_algorithm set_gap_traceback_algorithm m_ExtnOpts.e_tback_ext: EBlastTbackExt;
    get_composition_based_stats set_composition_based_stats m_ExtnOpts.composition_based_stats: ECompoAdjustModes;
    get_unified_p set_unified_p m_ExtnOpts.unified_p: i32;
    get_max_mismatches set_max_mismatches m_ExtnOpts.max_mismatches: i32;
    get_mismatch_window set_mismatch_window m_ExtnOpts.mismatch_window: i32;
    get_chaining set_chaining m_ExtnOpts.chaining: bool;

    get_hitlist_size set_hitlist_size m_HitSaveOpts.hitlist_size: i32;
    get_max_num_hsp_per_sequence set_max_num_hsp_per_sequence m_HitSaveOpts.hsp_num_max: i32;
    get_max_hsps_per_subject set_max_hsps_per_subject m_HitSaveOpts.max_hsps_per_subject: i32;
    get_evalue_threshold set_evalue_threshold m_HitSaveOpts.expect_value: f64;
    get_cutoff_score set_cutoff_score m_HitSaveOpts.cutoff_score: i32;
    get_percent_identity set_percent_identity m_HitSaveOpts.percent_identity: f64;
    get_max_edit_distance set_max_edit_distance m_HitSaveOpts.max_edit_distance: i32;
    get_query_cov_hsp_perc set_query_cov_hsp_perc m_HitSaveOpts.query_cov_hsp_perc: f64;
    get_min_diag_separation set_min_diag_separation m_HitSaveOpts.min_diag_separation: i32;
    get_sum_statistics_mode set_sum_statistics_mode m_HitSaveOpts.do_sum_stats: bool;
    get_longest_intron_length set_longest_intron_length m_HitSaveOpts.longest_intron: i32;
    get_mask_level set_mask_level m_HitSaveOpts.mask_level: i32;
    get_low_score_perc set_low_score_perc m_HitSaveOpts.low_score_perc: f64;
    get_paired set_paired m_HitSaveOpts.paired: bool;
    get_splice set_splice m_HitSaveOpts.splice: bool;

    get_gapped_mode set_gapped_mode m_ScoringOpts.gapped_calculation: bool;
    get_complexity_adj_mode set_complexity_adj_mode m_ScoringOpts.complexity_adjusted_scoring: bool;
    get_match_reward set_match_reward m_ScoringOpts.reward: i32;
    get_mismatch_penalty set_mismatch_penalty m_ScoringOpts.penalty: i32;
    get_gap_opening_cost set_gap_opening_cost m_ScoringOpts.gap_open: i32;
    get_gap_extension_cost set_gap_extension_cost m_ScoringOpts.gap_extend: i32;
    get_frame_shift_penalty set_frame_shift_penalty m_ScoringOpts.shift_pen: i32;
    get_out_of_frame_mode set_out_of_frame_mode m_ScoringOpts.is_ooframe: bool;

    get_db_length set_db_length m_EffLenOpts.db_length: i64;
    get_db_seq_num set_db_seq_num m_EffLenOpts.dbseq_num: u32;
    get_db_genetic_code set_db_genetic_code m_DbOpts.genetic_code: i32;

    get_inclusion_threshold set_inclusion_threshold m_PSIBlastOpts.inclusion_ethresh: f64;
    get_pseudo_count set_pseudo_count m_PSIBlastOpts.pseudo_count: i32;
    get_ignore_msa_master set_ignore_msa_master m_PSIBlastOpts.nsg_compatibility_mode: bool;
    get_domain_inclusion_threshold set_domain_inclusion_threshold m_DeltaBlastOpts.inclusion_ethresh: f64;
}

/// Getter and setter of a value in one of the filtering options, which the setter creates if they are not there.
macro_rules! FILTER_FIELDS {
    ($($get:ident $set:ident $o:ident.$f:ident: $t:ident, $none:expr, $new:ident;)*) => { impl CBlastOptionsLocal {
        $(pub fn $get(&self) -> $t {
            self.x_filtering_options().$o.as_ref().map_or($none as $t, |o| o.$f)
        }
        pub fn $set(&self, x: $t) {
            let o = &mut self.x_set_filtering_options().$o;
            if o.is_none() {
                $new(o);
            }
            if let Some(o) = o {
                o.$f = x;
            }
        })*
    } };
}

FILTER_FIELDS! {
    get_dust_filtering_level set_dust_filtering_level dust_options.level: i32, kInvalidFilterValue, s_dust_options_new;
    get_dust_filtering_window set_dust_filtering_window dust_options.window: i32, kInvalidFilterValue, s_dust_options_new;
    get_dust_filtering_linker set_dust_filtering_linker dust_options.linker: i32, kInvalidFilterValue, s_dust_options_new;
    get_seg_filtering_window set_seg_filtering_window seg_options.window: i32, kInvalidFilterValue, s_seg_options_new;
    get_seg_filtering_locut set_seg_filtering_locut seg_options.locut: f64, kInvalidFilterValue, s_seg_options_new;
    get_seg_filtering_hicut set_seg_filtering_hicut seg_options.hicut: f64, kInvalidFilterValue, s_seg_options_new;
    get_window_masker_tax_id set_window_masker_tax_id window_masker_options.taxid: i32, 0, s_window_masker_options_new;
    get_read_max_fraction_ambiguous set_read_max_fraction_ambiguous read_quality_options.frac_ambig: f64, -1.0, s_read_quality_options_new;
    get_read_min_dimer_entropy set_read_min_dimer_entropy read_quality_options.entropy: i32, -1, s_read_quality_options_new;
}

/// Getter and setter that switch a kind of filtering on, with its defaults, or off.
macro_rules! FILTER_SWITCHES {
    ($($get:ident $set:ident $o:ident, $new:ident;)*) => { impl CBlastOptionsLocal {
        $(pub fn $get(&self) -> bool {
            self.x_filtering_options().$o.is_some()
        }
        pub fn $set(&self, val: bool) {
            let o = &mut self.x_set_filtering_options().$o;
            *o = None; // free previous structure so we provide defaults.
            if !val {
                return; // filtering should be turned off
            }
            $new(o);
        })*
    } };
}

FILTER_SWITCHES! {
    get_dust_filtering set_dust_filtering dust_options, s_dust_options_new;
    get_seg_filtering set_seg_filtering seg_options, s_seg_options_new;
    get_repeat_filtering set_repeat_filtering repeat_filter_options, s_repeat_filter_options_new;
    get_read_quality_filtering set_read_quality_filtering read_quality_options, s_read_quality_options_new;
}

impl CBlastOptionsLocal {
    fn x_filtering_options(&self) -> &SBlastFilterOptions {
        self.x_set_filtering_options()
    }

    fn x_set_filtering_options(&self) -> &mut SBlastFilterOptions {
        OPTS!(self.m_QueryOpts).filtering_options.as_mut().expect("there are filtering options")
    }

    pub fn get_program(&self) -> EProgram {
        self.m_Program.get()
    }

    pub fn set_program(&self, p: EProgram) {
        debug_assert!(p >= eBlastn && p < eBlastProgramMax);
        self.m_Program.set(p);

        let prog_type = e_program_to_e_blast_program_type(p);
        if prog_type == eBlastTypeUndefined {
            return;
        }
        CELL!(&self.m_ScoringOpts, program_number).set(prog_type);
        CELL!(&self.m_LutOpts, program_number).set(prog_type);
        CELL!(&self.m_InitWordOpts, program_number).set(prog_type);
        CELL!(&self.m_ExtnOpts, program_number).set(prog_type);
        CELL!(&self.m_HitSaveOpts, program_number).set(prog_type);
        if blast_subject_is_translated(prog_type) == 0 {
            self.set_db_genetic_code(0);
        }
    }

    pub fn get_matrix_name(&self) -> Option<&CStr> {
        s_c_str(&self.m_ScoringOpts.view()?.get_ref().matrix)
    }

    pub fn set_matrix_name(&self, matrix: Option<&CStr>) {
        if let Some(matrix) = matrix {
            OPTS!(self.m_ScoringOpts).matrix = Some(matrix.into());
        }
    }

    pub fn get_lookup_table_type(&self) -> ELookupTableType {
        CELL!(&self.m_LutOpts, lut_type).get()
    }

    pub fn set_lookup_table_type(&self, r#type: ELookupTableType) {
        CELL!(&self.m_LutOpts, lut_type).set(r#type);
        if r#type == eMBLookupTable {
            CELL!(&self.m_LutOpts, word_size).set(BLAST_WORDSIZE_MEGABLAST);
        }
    }

    pub fn get_word_size(&self) -> i32 {
        CELL!(&self.m_LutOpts, word_size).get()
    }

    pub fn set_word_size(&self, ws: i32) {
        CELL!(&self.m_LutOpts, word_size).set(ws);
        let lut_type = CELL!(&self.m_LutOpts, lut_type);
        if lut_type.get() == eCompressedAaLookupTable && ws <= 4 {
            lut_type.set(eAaLookupTable);
        } else if lut_type.get() == eAaLookupTable && ws > 4 {
            lut_type.set(eCompressedAaLookupTable);
        }
    }

    pub fn get_filter_string(&self) -> Option<CText> {
        let o = OPTS!(self.m_QueryOpts);
        if o.filter_string.is_none() {
            return blast_filtering_options_to_string(o.filtering_options.as_deref());
        }
        o.filter_string.clone()
    }

    pub fn set_filter_string(&self, f: Option<&CStr>) {
        let Some(f) = f else { return };
        let o = OPTS!(self.m_QueryOpts);
        // Free if there is something here already.
        o.filter_string = Some(f.into());

        let mut new_opts = None;
        // Repeat filtering is only allowed for blastn.
        blast_filtering_options_from_string(self.get_program_type(), Some(f.into()), &mut new_opts, None);

        if let Some(old_opts) = o.filtering_options.take() {
            s_blast_filter_options_merge(&mut o.filtering_options, Some(&old_opts), new_opts.as_deref());
        } else {
            o.filtering_options = new_opts;
        }

        let program_type = self.get_program_type();
        if program_type != eBlastTypeBlastn
            && program_type != eBlastTypeMapping
            && let Some(o) = &mut o.filtering_options
        {
            o.repeat_filter_options = None;
        }
    }

    pub fn get_mask_at_hash(&self) -> bool {
        self.x_filtering_options().mask_at_hash != 0
    }

    pub fn set_mask_at_hash(&self, val: bool) {
        self.x_set_filtering_options().mask_at_hash = val as u8;
    }

    pub fn get_repeat_filtering_db(&self) -> Option<&CStr> {
        self.x_filtering_options().repeat_filter_options.as_ref().and_then(|o| s_c_str(&o.database))
    }

    pub fn set_repeat_filtering_db(&self, db: Option<&CStr>) {
        let Some(db) = db else { return };
        s_repeat_filter_options_reset_db(&mut self.x_set_filtering_options().repeat_filter_options, Some(db.into()));
    }

    pub fn get_window_masker_database(&self) -> Option<&CStr> {
        self.x_filtering_options().window_masker_options.as_ref().and_then(|o| s_c_str(&o.database))
    }

    pub fn set_window_masker_database(&self, db: Option<&CStr>) {
        s_window_masker_options_reset_db(&mut self.x_set_filtering_options().window_masker_options, db.map(TextRef::from));
    }

    pub fn get_smith_waterman_mode(&self) -> bool {
        CELL!(&self.m_ExtnOpts, e_tback_ext).get() == eSmithWatermanTbck
    }

    pub fn set_smith_waterman_mode(&self, m: bool) {
        CELL!(&self.m_ExtnOpts, e_tback_ext).set(if m { eSmithWatermanTbck } else { eDynProgTbck });
    }

    fn x_hsp_filt_opt(&self) -> Option<&BlastHSPFilteringOptions> {
        OPTS!(self.m_HitSaveOpts).hsp_filt_opt.as_deref()
    }

    /// The same, which this creates if there is none
    fn x_make_hsp_filt_opt(&self) -> &mut BlastHSPFilteringOptions {
        OPTS!(self.m_HitSaveOpts).hsp_filt_opt.get_or_insert_with(blast_hsp_filtering_options_new)
    }

    pub fn get_culling_limit(&self) -> i32 {
        let culling_limit = CELL!(&self.m_HitSaveOpts, culling_limit).get();
        debug_assert!((culling_limit != 0) == self.x_hsp_filt_opt().is_some_and(|o| o.culling_opts.is_some()));
        culling_limit
    }

    pub fn set_culling_limit(&self, s: i32) {
        if s <= 0 {
            return;
        }
        let opt = self.x_make_hsp_filt_opt();
        if let Some(culling_opts) = &mut opt.culling_opts {
            culling_opts.max_hits = s;
        } else {
            let mut culling = Some(blast_hsp_culling_options_new(s));
            blast_hsp_filtering_options_add_culling(opt, &mut culling, eBoth);
            debug_assert!(culling.is_none());
        }
        CELL!(&self.m_HitSaveOpts, culling_limit).set(s);
    }

    fn x_best_hit(&self) -> Option<&BlastHSPBestHitOptions> {
        self.x_hsp_filt_opt().and_then(|o| o.best_hit.as_deref())
    }

    /// Sets the values that are given; the others have defaults if there were no such options.
    fn x_set_best_hit(&self, overhang: Option<f64>, score_edge: Option<f64>) {
        let opt = self.x_make_hsp_filt_opt();
        if let Some(best_hit) = &mut opt.best_hit {
            best_hit.overhang = overhang.unwrap_or(best_hit.overhang);
            best_hit.score_edge = score_edge.unwrap_or(best_hit.score_edge);
        } else {
            let mut best_hit_opts = Some(blast_hsp_best_hit_options_new(overhang.unwrap_or(kBestHit_OverhangDflt), score_edge.unwrap_or(kBestHit_ScoreEdgeDflt)));
            blast_hsp_filtering_options_add_best_hit(opt, &mut best_hit_opts, eBoth);
            debug_assert!(best_hit_opts.is_none());
        }
    }

    pub fn get_best_hit_score_edge(&self) -> f64 {
        self.x_best_hit().map_or(kBestHit_ScoreEdgeMin, |o| o.score_edge)
    }

    pub fn set_best_hit_score_edge(&self, score_edge: f64) {
        self.x_set_best_hit(None, Some(score_edge));
    }

    pub fn get_best_hit_overhang(&self) -> f64 {
        self.x_best_hit().map_or(kBestHit_OverhangMin, |o| o.overhang)
    }

    pub fn set_best_hit_overhang(&self, overhang: f64) {
        self.x_set_best_hit(Some(overhang), None);
    }

    pub fn set_subject_best_hit(&self) {
        let opt = self.x_make_hsp_filt_opt();
        if opt.subject_besthit_opts.is_none() {
            let is_protein = (blast_program_is_nucleotide(e_program_to_e_blast_program_type(self.m_Program.get())) == 0) as u8;
            let mut besthit = Some(blast_hsp_subject_best_hit_options_new(is_protein));
            blast_hsp_filtering_options_add_subject_best_hit(opt, &mut besthit);
            debug_assert!(besthit.is_none());
        }
    }

    pub fn get_subject_best_hit(&self) -> bool {
        self.x_hsp_filt_opt().is_some_and(|o| o.subject_besthit_opts.is_some())
    }

    pub fn get_cutoff_score_coeffs(&self) -> Vec<f64> {
        CELL!(&self.m_HitSaveOpts, cutoff_score_fun).get().map(|x| x as f64 / 100.0).to_vec()
    }

    pub fn set_cutoff_score_coeffs(&self, c: &[f64]) {
        CELL!(&self.m_HitSaveOpts, cutoff_score_fun).set([(c[0] * 100.0) as i32, (c[1] * 100.0) as i32]);
    }

    pub fn get_effective_search_space(&self) -> i64 {
        self.m_EffLenOpts.view().and_then(|o| o.searchspaces().first().copied()).unwrap_or(0)
    }

    /// The search spaces, at least `num` of them. New ones are 0.
    fn x_searchspaces(&self, num: usize) -> &[Cell<i64>] {
        let o = OPTS!(self.m_EffLenOpts);
        if o.num_searchspaces < num as i32 {
            o.num_searchspaces = num as i32;
            o.searchsp_eff = Some(CArray::new(0, num));
        }
        Cell::from_mut(o.searchsp_eff.as_deref_mut().unwrap_or_default()).as_slice_of_cells()
    }

    pub fn set_effective_search_space(&self, eff: i64) {
        self.x_searchspaces(1).iter().for_each(|x| x.set(eff));
    }

    /// `SetEffectiveSearchSpace(const vector<Int8>&)`
    pub fn set_effective_search_space_vector(&self, eff: &[i64]) {
        if !eff.is_empty() {
            self.x_searchspaces(eff.len()).iter().zip(eff).for_each(|(x, eff)| x.set(*eff));
        }
    }

    pub fn get_phi_pattern(&self) -> Option<&CStr> {
        s_c_str(&self.m_LutOpts.view()?.get_ref().phi_pattern)
    }

    pub fn set_phi_pattern(&self, pattern: Option<&CStr>, is_dna: bool) {
        CELL!(&self.m_LutOpts, lut_type).set(if is_dna { ePhiNaLookupTable } else { ePhiLookupTable });
        OPTS!(self.m_LutOpts).phi_pattern = pattern.map(CText::from);
    }

    pub fn get_use_index(&self) -> bool {
        self.m_UseMBIndex.get()
    }

    pub fn get_force_index(&self) -> bool {
        self.m_ForceMBIndex.get()
    }

    pub fn get_mb_index_loaded(&self) -> bool {
        self.m_MBIndexLoaded.get()
    }

    pub fn get_index_name(&self) -> string {
        self.m_MBIndexName.borrow().clone()
    }

    pub fn set_mb_index_loaded(&self, index_loaded: bool) {
        self.m_MBIndexLoaded.set(index_loaded);
    }

    pub fn get_is_old_style_mb_index(&self) -> bool {
        self.m_OldStyleMBIndex.get()
    }

    pub fn set_use_index(&self, use_index: bool, index_name: &[u8], force_index: bool, old_style_index: bool) {
        self.m_UseMBIndex.set(use_index);
        if use_index {
            self.m_ForceMBIndex.set(force_index);
            *self.m_MBIndexName.borrow_mut() = index_name.to_vec();
            self.m_OldStyleMBIndex.set(old_style_index);
        }
    }

    // ---- blast_options_local_priv.cpp

    /// All structures zeroed, except those whose constructors only set defaults that suit any program.
    pub fn new() -> Self {
        fn s_calloc<T: Default>() -> *mut T {
            Box::into_raw(Box::default())
        }
        fn s_new<T>(f: extern "C-unwind" fn(&mut Option<Box<T>>) -> i16) -> *mut T {
            let mut p = None;
            f(&mut p);
            p.map_or(null_mut(), Box::into_raw)
        }
        // Safety: the structures are new
        CBlastOptionsLocal {
            m_QueryOpts: unsafe { CQuerySetUpOptions::new(s_new(blast_query_set_up_options_new)) },
            m_InitWordOpts: unsafe { CBlastInitialWordOptions::new(s_calloc()) },
            m_LutOpts: unsafe { CLookupTableOptions::new(s_calloc()) },
            m_ExtnOpts: unsafe { CBlastExtensionOptions::new(s_calloc()) },
            m_HitSaveOpts: unsafe { CBlastHitSavingOptions::new(s_calloc()) },
            m_ScoringOpts: unsafe { CBlastScoringOptions::new(s_calloc()) },
            m_EffLenOpts: unsafe { CBlastEffectiveLengthsOptions::new(s_new(blast_effective_lengths_options_new)) },
            m_DbOpts: unsafe { CBlastDatabaseOptions::new(s_new(blast_database_options_new)) },
            m_PSIBlastOpts: unsafe { CPSIBlastOptions::new(s_new(psi_blast_options_new)) },
            m_DeltaBlastOpts: unsafe { CPSIBlastOptions::new(s_new(psi_blast_options_new)) },
            m_Program: Cell::new(eBlastNotSet),
            m_UseMBIndex: Cell::new(false),
            m_ForceMBIndex: Cell::new(false),
            // The original leaves this one unset.
            m_OldStyleMBIndex: Cell::new(false),
            m_MBIndexLoaded: Cell::new(false),
            m_MBIndexName: RefCell::new(string::new()),
        }
    }

    pub fn get_program_type(&self) -> EBlastProgramType {
        e_program_to_e_blast_program_type(self.m_Program.get())
    }

    pub fn validate(&self) -> Result<bool, CException> {
        let mut blmsg = vec![];
        let status = {
            blast_validate_options(
                self.get_program_type(),
                OPTS!(self.m_ExtnOpts),
                OPTS!(self.m_ScoringOpts),
                OPTS!(self.m_LutOpts),
                OPTS!(self.m_InitWordOpts),
                OPTS!(self.m_HitSaveOpts),
                Some(&mut blmsg),
            )
        };
        if status != 0 {
            s_blast_message_to_exception(&blmsg)?;
            return Ok(false);
        }
        let program = self.m_Program.get();
        if self.m_UseMBIndex.get() && (program != eMegablast && program != eBlastn && program != eMapper) {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Database index can be used only with contiguous megablast.");
        }
        // The original doesn't check these, and crashes: without the statistics for gapped alignments, or because the traceback with
        // Smith-Waterman doesn't translate the subjects of a PSSM.
        let (ungapped, smith_waterman, program) = (!self.get_gapped_mode(), self.get_smith_waterman_mode(), self.get_program_type());
        if ungapped && smith_waterman {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Smith-Waterman alignments are not supported with an ungapped search");
        }
        if ungapped && blast_program_is_rps_blast(program) != 0 {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Ungapped searches are not supported with a database of profiles");
        }
        if ungapped && blast_query_is_pssm(program) != 0 {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Ungapped searches are not supported with a PSSM");
        }
        if smith_waterman && program == eBlastTypePsiTblastn {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Smith-Waterman alignments are not supported with a PSSM and translated subjects");
        }
        // Nor this: get_prelim_hitlist_size() doubles the number of hits, and an overflow there ends in a crash or in lost hits.
        let largest_hitlist_size = if self.get_composition_based_stats() != eNoCompositionBasedStats {
            (i32::MAX - 50) / 2
        } else if !ungapped {
            i32::MAX / 2
        } else {
            i32::MAX
        };
        if self.get_hitlist_size() > largest_hitlist_size {
            NCBI_THROW!(CBlastException, eInvalidOptions, format!("The number of hits to save must not be larger than {largest_hitlist_size}"));
        }
        Ok(true)
    }
}

/// `x_DoDeepCopy`. The original does not copy the subject best hit options, only the pointer to them, so that both
/// objects free the same memory. Here they are copied as well. Like the original, it does not copy `m_OldStyleMBIndex` (unset there, false here).
impl Clone for CBlastOptionsLocal {
    fn clone(&self) -> Self {
        // Safety: the structures are new
        CBlastOptionsLocal {
            m_QueryOpts: unsafe { CQuerySetUpOptions::new(s_dup(&self.m_QueryOpts.view())) },
            m_LutOpts: unsafe { CLookupTableOptions::new(s_dup(&self.m_LutOpts.view())) },
            m_InitWordOpts: unsafe { CBlastInitialWordOptions::new(s_dup(&self.m_InitWordOpts.view())) },
            m_ExtnOpts: unsafe { CBlastExtensionOptions::new(s_dup(&self.m_ExtnOpts.view())) },
            m_HitSaveOpts: unsafe { CBlastHitSavingOptions::new(s_dup(&self.m_HitSaveOpts.view())) },
            m_PSIBlastOpts: unsafe { CPSIBlastOptions::new(s_dup(&self.m_PSIBlastOpts.view())) },
            m_DeltaBlastOpts: unsafe { CPSIBlastOptions::new(s_dup(&self.m_DeltaBlastOpts.view())) },
            m_DbOpts: unsafe { CBlastDatabaseOptions::new(s_dup(&self.m_DbOpts.view())) },
            m_ScoringOpts: unsafe { CBlastScoringOptions::new(s_dup(&self.m_ScoringOpts.view())) },
            m_EffLenOpts: unsafe { CBlastEffectiveLengthsOptions::new(s_dup(&self.m_EffLenOpts.view())) },
            m_Program: self.m_Program.clone(),
            m_UseMBIndex: self.m_UseMBIndex.clone(),
            m_ForceMBIndex: self.m_ForceMBIndex.clone(),
            m_OldStyleMBIndex: Cell::new(false),
            m_MBIndexLoaded: self.m_MBIndexLoaded.clone(),
            m_MBIndexName: self.m_MBIndexName.clone(),
        }
    }
}

/// A copy with all that the structure owns, null for null
fn s_dup<T: Clone>(p: &Option<CCoreRef<T>>) -> *mut T {
    p.map_or(null_mut(), |p| Box::into_raw(Box::new(T::clone(p.get_ref()))))
}

/// Convert the module's error message, if there is one, to a CBlastException. The original's default
/// message is never used, because it returns before that if there is no message.
fn s_blast_message_to_exception(blmsg: &[Blast_Message]) -> Result<(), CException> {
    if let Some(msg) = blmsg.first().map(|m| &m.message)
        && !msg.is_empty()
    {
        NCBI_THROW!(CBlastException, eInvalidOptions, msg.to_bytes().to_vec());
    }
    Ok(())
}

/// The original also says that strings differ if only one of them is null.
fn x_query_setup_options_cmp(a: &QuerySetUpOptions, b: &QuerySetUpOptions) -> bool {
    s_c_str(&a.filter_string) == s_c_str(&b.filter_string) && a.strand_option == b.strand_option && a.genetic_code == b.genetic_code
}

fn x_lookup_table_options_cmp(a: &LookupTableOptions, b: &LookupTableOptions) -> bool {
    a.threshold == b.threshold
        && a.lut_type == b.lut_type
        && a.word_size == b.word_size
        && a.mb_template_length == b.mb_template_length
        && a.mb_template_type == b.mb_template_type
        && s_c_str(&a.phi_pattern) == s_c_str(&b.phi_pattern)
}

/// The original compares pointers to the filtering options, which are different if both objects have some.
fn x_blast_hit_saving_options_cmp(a: &BlastHitSavingOptions, b: &BlastHitSavingOptions) -> bool {
    a.hsp_filt_opt.is_none() && a == b
}

fn x_blast_database_options_cmp(a: &BlastDatabaseOptions, b: &BlastDatabaseOptions) -> bool {
    a.genetic_code == b.genetic_code
}

fn x_blast_scoring_options_cmp(a: &BlastScoringOptions, b: &BlastScoringOptions) -> bool {
    s_c_str(&a.matrix) == s_c_str(&b.matrix)
        && s_c_str(&a.matrix_path) == s_c_str(&b.matrix_path)
        && a.reward == b.reward
        && a.penalty == b.penalty
        && a.gapped_calculation == b.gapped_calculation
        && a.complexity_adjusted_scoring == b.complexity_adjusted_scoring
        && a.gap_open == b.gap_open
        && a.gap_extend == b.gap_extend
        && a.is_ooframe == b.is_ooframe
        && a.shift_pen == b.shift_pen
}

/// Like the original, it compares as many bytes of the search spaces as there are search spaces.
fn x_blast_effective_lengths_options_cmp(a: CCoreRef<BlastEffectiveLengthsOptions>, b: CCoreRef<BlastEffectiveLengthsOptions>) -> bool {
    let bytes = |o: CCoreRef<BlastEffectiveLengthsOptions>| -> Vec<u8> { o.searchspaces().iter().flat_map(|x| x.to_ne_bytes()).take(o.num_searchspaces.max(0) as usize).collect() };
    a.db_length == b.db_length && a.dbseq_num == b.dbseq_num && a.num_searchspaces == b.num_searchspaces && bytes(a) == bytes(b)
}

impl PartialEq for CBlastOptionsLocal {
    fn eq(&self, rhs: &Self) -> bool {
        if core::ptr::eq(self, rhs) {
            return true;
        }
        if self.m_Program != rhs.m_Program {
            return false;
        }
        macro_rules! SAME {
            ($cmp:ident, $o:ident) => {
                match (self.$o.view(), rhs.$o.view()) {
                    (Some(a), Some(b)) => $cmp(a.get_ref(), b.get_ref()),
                    (a, b) => a.is_none() && b.is_none(),
                }
            };
            ($o:ident) => {
                match (self.$o.view(), rhs.$o.view()) {
                    (Some(a), Some(b)) => a.get_ref() == b.get_ref(),
                    (a, b) => a.is_none() && b.is_none(),
                }
            };
        }
        SAME!(x_query_setup_options_cmp, m_QueryOpts)
            && SAME!(x_lookup_table_options_cmp, m_LutOpts)
            && SAME!(m_InitWordOpts)
            && SAME!(m_ExtnOpts)
            && SAME!(x_blast_hit_saving_options_cmp, m_HitSaveOpts)
            && SAME!(m_PSIBlastOpts)
            && SAME!(m_DeltaBlastOpts)
            && SAME!(x_blast_database_options_cmp, m_DbOpts)
            && SAME!(x_blast_scoring_options_cmp, m_ScoringOpts)
            && match (self.m_EffLenOpts.view(), rhs.m_EffLenOpts.view()) {
                (Some(a), Some(b)) => x_blast_effective_lengths_options_cmp(a, b),
                (a, b) => a.is_none() && b.is_none(),
            }
    }
}
