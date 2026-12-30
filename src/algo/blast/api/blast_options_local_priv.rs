//! algo/blast/api/blast_options_local_priv: the options of a search that runs in this process.
//!
//! The options live in the structures of the C core. As in the original, one object is shared by the
//! options handle and the search, so all methods take `&self`; setting options while another thread
//! uses them is not allowed. C strings are `Option<&CStr>`; a returned one is valid until the option is set.
//! Left out: `DebugDump`.
use super::blast_aux::*;
use super::blast_exception::CBlastException;
use super::blast_types::*;
use ncbi_toolkit::NCBI_THROW;
use crate::algo::blast::composition_adjustment::composition_constants::ECompoAdjustModes;
use crate::algo::blast::core::blast_def::{eBoth, sfree};
use crate::algo::blast::core::blast_filter::{blast_filtering_options_from_string, blast_filtering_options_to_string};
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_free};
use crate::algo::blast::core::blast_options::*;
use crate::algo::blast::core::blast_program::*;
use crate::algo::blast::core::hspfilter_besthit::*;
use crate::algo::blast::core::ncbi_std::blast_mem_dup;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objects::seqloc::ENa_strand;
use core::cell::{Cell, RefCell};
use core::ffi::{CStr, c_char, c_void};
use core::ptr::null_mut;
use libc::{calloc, malloc, memcmp, strcmp, strdup};

/// Some subject sequences use a value of -1 for "no filtering of this kind".
const kInvalidFilterValue: i32 = -1;

/// A C string that may be null.
fn s_c_str<'a>(p: *const c_char) -> Option<&'a CStr> {
    if p.is_null() { None } else { Some(unsafe { CStr::from_ptr(p) }) }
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
            unsafe { (*self.$o.get()).$f != 0 }
        }
        pub fn $set(&self, x: bool) {
            unsafe { (*self.$o.get()).$f = x as u8 }
        }
    };
    (@one $get:ident $set:ident $o:ident.$f:ident: $t:ident) => {
        pub fn $get(&self) -> $t {
            unsafe { (*self.$o.get()).$f as $t }
        }
        pub fn $set(&self, x: $t) {
            unsafe { (*self.$o.get()).$f = x as _ }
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
            unsafe {
                let o = (*self.x_filtering_options()).$o;
                if o.is_null() {
                    return $none as $t;
                }
                (*o).$f
            }
        }
        pub fn $set(&self, x: $t) {
            unsafe {
                let o = &raw mut (*self.x_filtering_options()).$o;
                if (*o).is_null() {
                    $new(o);
                }
                (**o).$f = x;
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
    ($($get:ident $set:ident $o:ident, $new:ident, $free:ident;)*) => { impl CBlastOptionsLocal {
        $(pub fn $get(&self) -> bool {
            unsafe { !(*self.x_filtering_options()).$o.is_null() }
        }
        pub fn $set(&self, val: bool) {
            unsafe {
                let o = &raw mut (*self.x_filtering_options()).$o;
                if !(*o).is_null() {
                    *o = $free(*o); // free previous structure so we provide defaults.
                }
                if !val {
                    return; // filtering should be turned off
                }
                $new(o);
            }
        })*
    } };
}

FILTER_SWITCHES! {
    get_dust_filtering set_dust_filtering dust_options, s_dust_options_new, s_dust_options_free;
    get_seg_filtering set_seg_filtering seg_options, s_seg_options_new, s_seg_options_free;
    get_repeat_filtering set_repeat_filtering repeat_filter_options, s_repeat_filter_options_new, s_repeat_filter_options_free;
    get_read_quality_filtering set_read_quality_filtering read_quality_options, s_read_quality_options_new, s_read_quality_options_free;
}

impl CBlastOptionsLocal {
    fn x_filtering_options(&self) -> *mut SBlastFilterOptions {
        unsafe { (*self.m_QueryOpts.get()).filtering_options }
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
        unsafe {
            (*self.m_ScoringOpts.get()).program_number = prog_type;
            (*self.m_LutOpts.get()).program_number = prog_type;
            (*self.m_InitWordOpts.get()).program_number = prog_type;
            (*self.m_ExtnOpts.get()).program_number = prog_type;
            (*self.m_HitSaveOpts.get()).program_number = prog_type;
            if blast_subject_is_translated(prog_type) == 0 {
                (*self.m_DbOpts.get()).genetic_code = 0;
            }
        }
    }

    pub fn get_matrix_name(&self) -> Option<&CStr> {
        s_c_str(unsafe { (*self.m_ScoringOpts.get()).matrix })
    }

    pub fn set_matrix_name(&self, matrix: Option<&CStr>) {
        let Some(matrix) = matrix else { return };
        unsafe {
            let o = self.m_ScoringOpts.get();
            let copy = strdup(matrix.as_ptr());
            sfree!((*o).matrix);
            (*o).matrix = copy;
        }
    }

    pub fn get_lookup_table_type(&self) -> ELookupTableType {
        unsafe { (*self.m_LutOpts.get()).lut_type }
    }

    pub fn set_lookup_table_type(&self, r#type: ELookupTableType) {
        unsafe {
            (*self.m_LutOpts.get()).lut_type = r#type;
            if r#type == eMBLookupTable {
                (*self.m_LutOpts.get()).word_size = BLAST_WORDSIZE_MEGABLAST;
            }
        }
    }

    pub fn get_word_size(&self) -> i32 {
        unsafe { (*self.m_LutOpts.get()).word_size }
    }

    pub fn set_word_size(&self, ws: i32) {
        unsafe {
            let o = self.m_LutOpts.get();
            (*o).word_size = ws;
            if (*o).lut_type == eCompressedAaLookupTable && ws <= 4 {
                (*o).lut_type = eAaLookupTable;
            } else if (*o).lut_type == eAaLookupTable && ws > 4 {
                (*o).lut_type = eCompressedAaLookupTable;
            }
        }
    }

    /// The caller has to free the string.
    pub fn get_filter_string(&self) -> *mut c_char {
        unsafe {
            let o = self.m_QueryOpts.get();
            if (*o).filter_string.is_null() {
                return blast_filtering_options_to_string((*o).filtering_options);
            }
            strdup((*o).filter_string)
        }
    }

    pub fn set_filter_string(&self, f: Option<&CStr>) {
        let Some(f) = f else { return };
        unsafe {
            let o = self.m_QueryOpts.get();
            // Free if there is something here already.
            sfree!((*o).filter_string);
            (*o).filter_string = strdup(f.as_ptr());

            let mut new_opts: *mut SBlastFilterOptions = null_mut();
            // Repeat filtering is only allowed for blastn.
            blast_filtering_options_from_string(self.get_program_type(), f.as_ptr(), &mut new_opts, null_mut());

            if !(*o).filtering_options.is_null() {
                let old_opts = (*o).filtering_options;
                (*o).filtering_options = null_mut();
                s_blast_filter_options_merge(&mut (*o).filtering_options, old_opts, new_opts);
                s_blast_filter_options_free(old_opts);
                s_blast_filter_options_free(new_opts);
            } else {
                (*o).filtering_options = new_opts;
            }

            let program_type = self.get_program_type();
            if program_type != eBlastTypeBlastn
                && program_type != eBlastTypeMapping
                && !(*(*o).filtering_options).repeat_filter_options.is_null()
            {
                (*(*o).filtering_options).repeat_filter_options = s_repeat_filter_options_free((*(*o).filtering_options).repeat_filter_options);
            }
        }
    }

    pub fn get_mask_at_hash(&self) -> bool {
        unsafe { (*self.x_filtering_options()).mask_at_hash != 0 }
    }

    pub fn set_mask_at_hash(&self, val: bool) {
        unsafe { (*self.x_filtering_options()).mask_at_hash = val as u8 }
    }

    pub fn get_repeat_filtering_db(&self) -> Option<&CStr> {
        unsafe {
            let o = (*self.x_filtering_options()).repeat_filter_options;
            if o.is_null() {
                return None;
            }
            s_c_str((*o).database)
        }
    }

    pub fn set_repeat_filtering_db(&self, db: Option<&CStr>) {
        let Some(db) = db else { return };
        unsafe { s_repeat_filter_options_reset_db(&mut (*self.x_filtering_options()).repeat_filter_options, db.as_ptr()) };
    }

    pub fn get_window_masker_database(&self) -> Option<&CStr> {
        unsafe {
            let o = (*self.x_filtering_options()).window_masker_options;
            if o.is_null() {
                return None;
            }
            s_c_str((*o).database)
        }
    }

    pub fn set_window_masker_database(&self, db: Option<&CStr>) {
        unsafe {
            let o = &raw mut (*self.x_filtering_options()).window_masker_options;
            if (*o).is_null() {
                s_window_masker_options_new(o);
            }
            s_window_masker_options_reset_db(o, db.map_or(null_mut(), |x| x.as_ptr().cast_mut()));
        }
    }

    pub fn get_smith_waterman_mode(&self) -> bool {
        unsafe { (*self.m_ExtnOpts.get()).e_tback_ext == eSmithWatermanTbck }
    }

    pub fn set_smith_waterman_mode(&self, m: bool) {
        unsafe { (*self.m_ExtnOpts.get()).e_tback_ext = if m { eSmithWatermanTbck } else { eDynProgTbck } }
    }

    pub fn get_culling_limit(&self) -> i32 {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            debug_assert!(
                ((*o).culling_limit != 0 && (*(*(*o).hsp_filt_opt).culling_opts).max_hits == (*o).culling_limit)
                    || ((*o).culling_limit == 0 && ((*o).hsp_filt_opt.is_null() || (*(*o).hsp_filt_opt).culling_opts.is_null()))
            );
            (*o).culling_limit
        }
    }

    pub fn set_culling_limit(&self, s: i32) {
        if s <= 0 {
            return;
        }
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if (*o).hsp_filt_opt.is_null() {
                (*o).hsp_filt_opt = blast_hsp_filtering_options_new();
            }
            if (*(*o).hsp_filt_opt).culling_opts.is_null() {
                let mut culling = blast_hsp_culling_options_new(s);
                blast_hsp_filtering_options_add_culling((*o).hsp_filt_opt, &mut culling, eBoth);
                debug_assert!(culling.is_null());
            } else {
                (*(*(*o).hsp_filt_opt).culling_opts).max_hits = s;
            }
            (*o).culling_limit = s;
        }
    }

    pub fn get_best_hit_score_edge(&self) -> f64 {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if !(*o).hsp_filt_opt.is_null() && !(*(*o).hsp_filt_opt).best_hit.is_null() {
                (*(*(*o).hsp_filt_opt).best_hit).score_edge
            } else {
                kBestHit_ScoreEdgeMin
            }
        }
    }

    pub fn set_best_hit_score_edge(&self, score_edge: f64) {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if (*o).hsp_filt_opt.is_null() {
                (*o).hsp_filt_opt = blast_hsp_filtering_options_new();
            }
            if !(*(*o).hsp_filt_opt).best_hit.is_null() {
                (*(*(*o).hsp_filt_opt).best_hit).score_edge = score_edge;
            } else {
                let mut best_hit_opts = blast_hsp_best_hit_options_new(kBestHit_OverhangDflt, score_edge);
                blast_hsp_filtering_options_add_best_hit((*o).hsp_filt_opt, &mut best_hit_opts, eBoth);
                debug_assert!(best_hit_opts.is_null());
            }
        }
    }

    pub fn get_best_hit_overhang(&self) -> f64 {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if !(*o).hsp_filt_opt.is_null() && !(*(*o).hsp_filt_opt).best_hit.is_null() {
                (*(*(*o).hsp_filt_opt).best_hit).overhang
            } else {
                kBestHit_OverhangMin
            }
        }
    }

    pub fn set_best_hit_overhang(&self, overhang: f64) {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if (*o).hsp_filt_opt.is_null() {
                (*o).hsp_filt_opt = blast_hsp_filtering_options_new();
            }
            if !(*(*o).hsp_filt_opt).best_hit.is_null() {
                (*(*(*o).hsp_filt_opt).best_hit).overhang = overhang;
            } else {
                let mut best_hit_opts = blast_hsp_best_hit_options_new(overhang, kBestHit_ScoreEdgeDflt);
                blast_hsp_filtering_options_add_best_hit((*o).hsp_filt_opt, &mut best_hit_opts, eBoth);
                debug_assert!(best_hit_opts.is_null());
            }
        }
    }

    pub fn set_subject_best_hit(&self) {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            if (*o).hsp_filt_opt.is_null() {
                (*o).hsp_filt_opt = blast_hsp_filtering_options_new();
            }
            if (*(*o).hsp_filt_opt).subject_besthit_opts.is_null() {
                let is_protein = (blast_program_is_nucleotide(e_program_to_e_blast_program_type(self.m_Program.get())) == 0) as u8;
                let mut besthit = blast_hsp_subject_best_hit_options_new(is_protein);
                blast_hsp_filtering_options_add_subject_best_hit((*o).hsp_filt_opt, &mut besthit);
                debug_assert!(besthit.is_null());
            }
        }
    }

    pub fn get_subject_best_hit(&self) -> bool {
        unsafe {
            let o = self.m_HitSaveOpts.get();
            !(*o).hsp_filt_opt.is_null() && !(*(*o).hsp_filt_opt).subject_besthit_opts.is_null()
        }
    }

    pub fn get_cutoff_score_coeffs(&self) -> Vec<f64> {
        let fun = unsafe { (*self.m_HitSaveOpts.get()).cutoff_score_fun };
        vec![fun[0] as f64 / 100.0, fun[1] as f64 / 100.0]
    }

    pub fn set_cutoff_score_coeffs(&self, c: &[f64]) {
        unsafe { (*self.m_HitSaveOpts.get()).cutoff_score_fun = [(c[0] * 100.0) as i32, (c[1] * 100.0) as i32] }
    }

    pub fn get_effective_search_space(&self) -> i64 {
        unsafe {
            let o = self.m_EffLenOpts.get();
            if (*o).num_searchspaces == 0 {
                return 0;
            }
            *(*o).searchsp_eff
        }
    }

    pub fn set_effective_search_space(&self, eff: i64) {
        unsafe {
            let o = self.m_EffLenOpts.get();
            if (*o).num_searchspaces < 1 {
                (*o).num_searchspaces = 1;
                if !(*o).searchsp_eff.is_null() {
                    sfree!((*o).searchsp_eff);
                }
                (*o).searchsp_eff = malloc(size_of::<i64>()).cast();
            }
            for i in 0..(*o).num_searchspaces as usize {
                *(*o).searchsp_eff.add(i) = eff;
            }
        }
    }

    /// `SetEffectiveSearchSpace(const vector<Int8>&)`
    pub fn set_effective_search_space_vector(&self, eff: &[i64]) {
        unsafe {
            let o = self.m_EffLenOpts.get();
            if (*o).num_searchspaces < eff.len() as i32 {
                (*o).num_searchspaces = eff.len() as i32;
                if !(*o).searchsp_eff.is_null() {
                    sfree!((*o).searchsp_eff);
                }
                (*o).searchsp_eff = malloc(size_of_val(eff)).cast();
            }
            core::ptr::copy_nonoverlapping(eff.as_ptr(), (*o).searchsp_eff, eff.len());
        }
    }

    pub fn get_phi_pattern(&self) -> Option<&CStr> {
        s_c_str(unsafe { (*self.m_LutOpts.get()).phi_pattern })
    }

    pub fn set_phi_pattern(&self, pattern: Option<&CStr>, is_dna: bool) {
        unsafe {
            let o = self.m_LutOpts.get();
            (*o).lut_type = if is_dna { ePhiNaLookupTable } else { ePhiLookupTable };
            if let Some(pattern) = pattern {
                (*o).phi_pattern = strdup(pattern.as_ptr());
            } else if !(*o).phi_pattern.is_null() {
                sfree!((*o).phi_pattern);
            }
        }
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
        fn s_calloc<T>() -> *mut T {
            unsafe { calloc(1, size_of::<T>()).cast() }
        }
        fn s_new<T>(f: unsafe extern "C-unwind" fn(*mut *mut T) -> i16) -> *mut T {
            let mut p = null_mut();
            unsafe { f(&mut p) };
            p
        }
        CBlastOptionsLocal {
            m_QueryOpts: CQuerySetUpOptions::new(s_new(blast_query_set_up_options_new)),
            m_InitWordOpts: CBlastInitialWordOptions::new(s_calloc()),
            m_LutOpts: CLookupTableOptions::new(s_calloc()),
            m_ExtnOpts: CBlastExtensionOptions::new(s_calloc()),
            m_HitSaveOpts: CBlastHitSavingOptions::new(s_calloc()),
            m_ScoringOpts: CBlastScoringOptions::new(s_calloc()),
            m_EffLenOpts: CBlastEffectiveLengthsOptions::new(s_new(blast_effective_lengths_options_new)),
            m_DbOpts: CBlastDatabaseOptions::new(s_new(blast_database_options_new)),
            m_PSIBlastOpts: CPSIBlastOptions::new(s_new(psi_blast_options_new)),
            m_DeltaBlastOpts: CPSIBlastOptions::new(s_new(psi_blast_options_new)),
            m_Program: Cell::new(eBlastNotSet),
            m_UseMBIndex: Cell::new(false),
            m_ForceMBIndex: Cell::new(false),
            // The original leaves this one unset.
            m_OldStyleMBIndex: Cell::new(false),
            m_MBIndexLoaded: Cell::new(false),
            m_MBIndexName: RefCell::new(string::new()),
        }
    }

    fn x_copy_c_query_set_up_options(query_opts_src: &CQuerySetUpOptions) -> CQuerySetUpOptions {
        unsafe {
            let src = query_opts_src.get();
            let query_set_up_options_new = s_mem_dup(src);
            if !(*src).filtering_options.is_null() {
                let filt = (*src).filtering_options;
                let blast_filter_options_new = s_mem_dup(filt);
                let new = &mut *blast_filter_options_new;
                new.dust_options = null_mut();
                new.seg_options = null_mut();
                new.repeat_filter_options = null_mut();
                new.window_masker_options = null_mut();
                new.read_quality_options = null_mut();
                if !(*filt).dust_options.is_null() {
                    new.dust_options = s_mem_dup((*filt).dust_options);
                }
                if !(*filt).seg_options.is_null() {
                    new.seg_options = s_mem_dup((*filt).seg_options);
                }
                if !(*filt).repeat_filter_options.is_null() {
                    new.repeat_filter_options = s_mem_dup((*filt).repeat_filter_options);
                    if !(*(*filt).repeat_filter_options).database.is_null() {
                        (*new.repeat_filter_options).database = strdup((*(*filt).repeat_filter_options).database);
                    }
                }
                if !(*filt).window_masker_options.is_null() {
                    new.window_masker_options = s_mem_dup((*filt).window_masker_options);
                    if !(*(*filt).window_masker_options).database.is_null() {
                        (*new.window_masker_options).database = strdup((*(*filt).window_masker_options).database);
                    }
                }
                if !(*filt).read_quality_options.is_null() {
                    new.read_quality_options = s_mem_dup((*filt).read_quality_options);
                }
                (*query_set_up_options_new).filtering_options = blast_filter_options_new;
            }
            if !(*src).filter_string.is_null() {
                (*query_set_up_options_new).filter_string = strdup((*src).filter_string);
            }
            CQuerySetUpOptions::new(query_set_up_options_new)
        }
    }

    fn x_copy_c_lookup_table_options(lut_opts_src: &CLookupTableOptions) -> CLookupTableOptions {
        unsafe {
            let src = lut_opts_src.get();
            let lookup_table_options_new = s_mem_dup(src);
            if !(*src).phi_pattern.is_null() {
                (*lookup_table_options_new).phi_pattern = strdup((*src).phi_pattern);
            }
            CLookupTableOptions::new(lookup_table_options_new)
        }
    }

    fn x_copy_c_blast_initial_word_options(init_word_opts_src: &CBlastInitialWordOptions) -> CBlastInitialWordOptions {
        CBlastInitialWordOptions::new(unsafe { s_mem_dup(init_word_opts_src.get()) })
    }

    fn x_copy_c_blast_extension_options(extn_opts_src: &CBlastExtensionOptions) -> CBlastExtensionOptions {
        CBlastExtensionOptions::new(unsafe { s_mem_dup(extn_opts_src.get()) })
    }

    /// The original does not copy the subject best hit options, only the pointer to them, so that both
    /// objects free the same memory. Here they are copied as well.
    fn x_copy_c_blast_hit_saving_options(hit_save_opts_src: &CBlastHitSavingOptions) -> CBlastHitSavingOptions {
        unsafe {
            let src = hit_save_opts_src.get();
            let blast_hit_saving_options_new = s_mem_dup(src);
            if !(*src).hsp_filt_opt.is_null() {
                let blast_hsp_filtering_options_new = s_mem_dup((*src).hsp_filt_opt);
                let mut blast_hsp_best_hit_options_new = null_mut();
                let mut blast_hsp_culling_options_new = null_mut();
                if !(*(*src).hsp_filt_opt).best_hit.is_null() {
                    blast_hsp_best_hit_options_new = s_mem_dup((*(*src).hsp_filt_opt).best_hit);
                }
                if !(*(*src).hsp_filt_opt).culling_opts.is_null() {
                    blast_hsp_culling_options_new = s_mem_dup((*(*src).hsp_filt_opt).culling_opts);
                }
                if !(*(*src).hsp_filt_opt).subject_besthit_opts.is_null() {
                    (*blast_hsp_filtering_options_new).subject_besthit_opts = s_mem_dup((*(*src).hsp_filt_opt).subject_besthit_opts);
                }
                (*blast_hsp_filtering_options_new).best_hit = blast_hsp_best_hit_options_new;
                (*blast_hsp_filtering_options_new).culling_opts = blast_hsp_culling_options_new;
                (*blast_hit_saving_options_new).hsp_filt_opt = blast_hsp_filtering_options_new;
            }
            CBlastHitSavingOptions::new(blast_hit_saving_options_new)
        }
    }

    fn x_copy_cpsi_blast_options(psi_blast_opts_src: &CPSIBlastOptions) -> CPSIBlastOptions {
        CPSIBlastOptions::new(unsafe { s_mem_dup(psi_blast_opts_src.get()) })
    }

    fn x_copy_c_blast_database_options(db_opts_src: &CBlastDatabaseOptions) -> CBlastDatabaseOptions {
        CBlastDatabaseOptions::new(unsafe { s_mem_dup(db_opts_src.get()) })
    }

    fn x_copy_c_blast_scoring_options(scoring_opts_src: &CBlastScoringOptions) -> CBlastScoringOptions {
        let mut blast_scoring_options_new = null_mut();
        unsafe { blast_scoring_options_dup(&mut blast_scoring_options_new, scoring_opts_src.get()) };
        CBlastScoringOptions::new(blast_scoring_options_new)
    }

    fn x_copy_c_blast_effective_lengths_options(eff_len_opts_src: &CBlastEffectiveLengthsOptions) -> CBlastEffectiveLengthsOptions {
        unsafe {
            let src = eff_len_opts_src.get();
            let new = s_mem_dup(src);
            if (*src).num_searchspaces > 0 && !(*src).searchsp_eff.is_null() {
                (*new).searchsp_eff = blast_mem_dup((*src).searchsp_eff.cast(), (*src).num_searchspaces as usize * size_of::<i64>()).cast();
            }
            CBlastEffectiveLengthsOptions::new(new)
        }
    }

    pub fn get_program_type(&self) -> EBlastProgramType {
        e_program_to_e_blast_program_type(self.m_Program.get())
    }

    pub fn validate(&self) -> Result<bool, CException> {
        let mut blmsg: *mut Blast_Message = null_mut();
        unsafe {
            if blast_validate_options(
                self.get_program_type(),
                self.m_ExtnOpts.get(),
                self.m_ScoringOpts.get(),
                self.m_LutOpts.get(),
                self.m_InitWordOpts.get(),
                self.m_HitSaveOpts.get(),
                &mut blmsg,
            ) != 0
            {
                s_blast_message_to_exception(&mut blmsg)?;
                return Ok(false);
            }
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
        if ungapped && unsafe { blast_program_is_rps_blast(program) } != 0 {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Ungapped searches are not supported with a database of profiles");
        }
        if ungapped && unsafe { blast_query_is_pssm(program) } != 0 {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Ungapped searches are not supported with a PSSM");
        }
        if smith_waterman && program == eBlastTypePsiTblastn {
            NCBI_THROW!(CBlastException, eInvalidOptions, "Smith-Waterman alignments are not supported with a PSSM and translated subjects");
        }
        Ok(true)
    }
}

/// `x_DoDeepCopy`. Like the original, it does not copy `m_OldStyleMBIndex` (unset there, false here).
impl Clone for CBlastOptionsLocal {
    fn clone(&self) -> Self {
        CBlastOptionsLocal {
            m_QueryOpts: Self::x_copy_c_query_set_up_options(&self.m_QueryOpts),
            m_LutOpts: Self::x_copy_c_lookup_table_options(&self.m_LutOpts),
            m_InitWordOpts: Self::x_copy_c_blast_initial_word_options(&self.m_InitWordOpts),
            m_ExtnOpts: Self::x_copy_c_blast_extension_options(&self.m_ExtnOpts),
            m_HitSaveOpts: Self::x_copy_c_blast_hit_saving_options(&self.m_HitSaveOpts),
            m_PSIBlastOpts: Self::x_copy_cpsi_blast_options(&self.m_PSIBlastOpts),
            m_DeltaBlastOpts: Self::x_copy_cpsi_blast_options(&self.m_DeltaBlastOpts),
            m_DbOpts: Self::x_copy_c_blast_database_options(&self.m_DbOpts),
            m_ScoringOpts: Self::x_copy_c_blast_scoring_options(&self.m_ScoringOpts),
            m_EffLenOpts: Self::x_copy_c_blast_effective_lengths_options(&self.m_EffLenOpts),
            m_Program: self.m_Program.clone(),
            m_UseMBIndex: self.m_UseMBIndex.clone(),
            m_ForceMBIndex: self.m_ForceMBIndex.clone(),
            m_OldStyleMBIndex: Cell::new(false),
            m_MBIndexLoaded: self.m_MBIndexLoaded.clone(),
            m_MBIndexName: self.m_MBIndexName.clone(),
        }
    }
}

/// `(T*)BlastMemDup(p, sizeof(T))`
unsafe fn s_mem_dup<T>(p: *const T) -> *mut T {
    blast_mem_dup(p.cast(), size_of::<T>()).cast()
}

/// Convert the module's error message, if there is one, to a CBlastException. The original's default
/// message is never used, because it returns before that if there is no message.
unsafe fn s_blast_message_to_exception(blmsg_ptr: &mut *mut Blast_Message) -> Result<(), CException> {
    if blmsg_ptr.is_null() {
        return Ok(());
    }
    let blmsg = *blmsg_ptr;
    let msg = CStr::from_ptr((*blmsg).message).to_bytes().to_vec();
    *blmsg_ptr = blast_message_free(blmsg);
    if !msg.is_empty() {
        NCBI_THROW!(CBlastException, eInvalidOptions, msg);
    }
    Ok(())
}

unsafe fn x_safe_strcmp(a: *const c_char, b: *const c_char) -> i32 {
    if a != b {
        if !a.is_null() && !b.is_null() {
            return strcmp(a, b);
        } else {
            return 1;
        }
    }
    0
}

unsafe fn x_safe_memcmp(a: *const c_void, b: *const c_void, size: usize) -> i32 {
    if a != b {
        if !a.is_null() && !b.is_null() {
            return memcmp(a, b, size);
        } else {
            return 1;
        }
    }
    0
}

unsafe fn x_query_setup_options_cmp(a: *const QuerySetUpOptions, b: *const QuerySetUpOptions) -> bool {
    if x_safe_strcmp((*a).filter_string, (*b).filter_string) != 0 {
        return false;
    }
    (*a).strand_option == (*b).strand_option && (*a).genetic_code == (*b).genetic_code
}

unsafe fn x_lookup_table_options_cmp(a: *const LookupTableOptions, b: *const LookupTableOptions) -> bool {
    (*a).threshold == (*b).threshold
        && (*a).lut_type == (*b).lut_type
        && (*a).word_size == (*b).word_size
        && (*a).mb_template_length == (*b).mb_template_length
        && (*a).mb_template_type == (*b).mb_template_type
        && x_safe_strcmp((*a).phi_pattern, (*b).phi_pattern) == 0
}

unsafe fn x_blast_database_options_cmp(a: *const BlastDatabaseOptions, b: *const BlastDatabaseOptions) -> bool {
    (*a).genetic_code == (*b).genetic_code
}

unsafe fn x_blast_scoring_options_cmp(a: *const BlastScoringOptions, b: *const BlastScoringOptions) -> bool {
    x_safe_strcmp((*a).matrix, (*b).matrix) == 0
        && x_safe_strcmp((*a).matrix_path, (*b).matrix_path) == 0
        && (*a).reward == (*b).reward
        && (*a).penalty == (*b).penalty
        && (*a).gapped_calculation == (*b).gapped_calculation
        && (*a).complexity_adjusted_scoring == (*b).complexity_adjusted_scoring
        && (*a).gap_open == (*b).gap_open
        && (*a).gap_extend == (*b).gap_extend
        && (*a).is_ooframe == (*b).is_ooframe
        && (*a).shift_pen == (*b).shift_pen
}

/// Like the original, it compares as many bytes of the search spaces as there are search spaces.
unsafe fn x_blast_effective_lengths_options_cmp(a: *const BlastEffectiveLengthsOptions, b: *const BlastEffectiveLengthsOptions) -> bool {
    (*a).db_length == (*b).db_length
        && (*a).dbseq_num == (*b).dbseq_num
        && (*a).num_searchspaces == (*b).num_searchspaces
        && x_safe_memcmp((*a).searchsp_eff.cast(), (*b).searchsp_eff.cast(), (*a).num_searchspaces.min((*b).num_searchspaces) as usize) == 0
}

impl PartialEq for CBlastOptionsLocal {
    fn eq(&self, rhs: &Self) -> bool {
        if core::ptr::eq(self, rhs) {
            return true;
        }
        if self.m_Program != rhs.m_Program {
            return false;
        }
        unsafe fn s_same_bytes<T>(a: *const T, b: *const T) -> bool {
            x_safe_memcmp(a.cast(), b.cast(), size_of::<T>()) == 0
        }
        unsafe {
            x_query_setup_options_cmp(self.m_QueryOpts.get(), rhs.m_QueryOpts.get())
                && x_lookup_table_options_cmp(self.m_LutOpts.get(), rhs.m_LutOpts.get())
                && s_same_bytes(self.m_InitWordOpts.get(), rhs.m_InitWordOpts.get())
                && s_same_bytes(self.m_ExtnOpts.get(), rhs.m_ExtnOpts.get())
                && s_same_bytes(self.m_HitSaveOpts.get(), rhs.m_HitSaveOpts.get())
                && s_same_bytes(self.m_PSIBlastOpts.get(), rhs.m_PSIBlastOpts.get())
                && s_same_bytes(self.m_DeltaBlastOpts.get(), rhs.m_DeltaBlastOpts.get())
                && x_blast_database_options_cmp(self.m_DbOpts.get(), rhs.m_DbOpts.get())
                && x_blast_scoring_options_cmp(self.m_ScoringOpts.get(), rhs.m_ScoringOpts.get())
                && x_blast_effective_lengths_options_cmp(self.m_EffLenOpts.get(), rhs.m_EffLenOpts.get())
        }
    }
}
