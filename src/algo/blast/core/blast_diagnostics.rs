//! Port of `include/algo/blast/core/blast_diagnostics.h` and `src/algo/blast/core/blast_diagnostics.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use libc::{calloc, memcpy};
use crate::algo::blast::core::blast_def::sfree;
use crate::connect::ncbi_core::{MT_LOCK, eMT_Lock, eMT_Unlock, mt_lock_delete, mt_lock_do_internal};

// ===== include/algo/blast/core/blast_diagnostics.h =====

/// Structure holding raw cutoff and gap-x-drop values.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRawCutoffs {
    /// Raw value of the x-dropoff for ungapped
    /// extensions
    pub x_drop_ungapped: i32,
    /// Raw value of the x-dropoff for preliminary gapped
    /// extensions
    pub x_drop_gap: i32,
    /// Raw value of the x-dropoff for gapped
    /// extensions with traceback
    pub x_drop_gap_final: i32,
    /// Minimal raw score for starting gapped extension
    pub ungapped_cutoff: i32,
    /// Cutoff score corresponding to given evalue.
    pub cutoff_score: i32,
}

/// Structure containing hit counts from the ungapped stage of a BLAST
/// search
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastUngappedStats {
    /// Number of successful lookup table hits
    pub lookup_hits: i64,
    /// Number of sequences which had at least one
    /// lookup table hit.
    pub num_seqs_lookup_hits: i32,
    /// Number of initial words found and extended
    pub init_extends: i32,
    /// Number of successful initial extensions,
    /// i.e. number of HSPs saved after ungapped stage.
    pub good_init_extends: i32,
    /// Number of sequences with at least one HSP saved
    /// after ungapped stage.
    pub num_seqs_passed: i32,
}

/// Structure containing hit counts from the gapped stage of a BLAST
/// search
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastGappedStats {
    /// Number of sequences with top HSP
    /// after ungapped extension passing the
    /// e-value threshold.
    pub seqs_ungapped_passed: i32,
    /// Total number of gapped extensions performed.
    pub extensions: i32,
    /// Number of HSPs below the e-value threshold after
    /// gapped extension
    pub good_extensions: i32,
    /// Number of sequences with top HSP passing the
    /// e-value threshold.
    pub num_seqs_passed: i32,
}

/// Return statistics from the BLAST search
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastDiagnostics {
    /// Ungapped extension counts
    pub ungapped_stat: *mut BlastUngappedStats,
    /// Gapped extension counts
    pub gapped_stat: *mut BlastGappedStats,
    /// Various raw values for the cutoffs
    pub cutoffs: *mut BlastRawCutoffs,
    /// Mutex for updating diagnostics data in a
    /// multi-threaded search.
    pub mt_lock: MT_LOCK,
}

pub unsafe extern "C" fn blast_diagnostics_free(
    mut diagnostics: *mut BlastDiagnostics,
) -> *mut BlastDiagnostics {
    if !diagnostics.is_null() {
        sfree!((*diagnostics).ungapped_stat);
        sfree!((*diagnostics).gapped_stat);
        sfree!((*diagnostics).cutoffs);
        if !(*diagnostics).mt_lock.is_null() {
            (*diagnostics).mt_lock = mt_lock_delete((*diagnostics).mt_lock);
        }
        sfree!(diagnostics);
    }
    null_mut()
}

pub unsafe extern "C" fn blast_diagnostics_copy(
    diagnostics: *const BlastDiagnostics,
) -> *mut BlastDiagnostics {
    let mut retval: *mut BlastDiagnostics = null_mut();
    if diagnostics.is_null() {
        return retval;
    }
    retval = blast_diagnostics_init();
    if !(*diagnostics).ungapped_stat.is_null() {
        memcpy(
            (*retval).ungapped_stat.cast(),
            (*diagnostics).ungapped_stat.cast(),
            size_of::<BlastUngappedStats>(),
        );
    } else {
        sfree!((*diagnostics.cast_mut()).ungapped_stat);
    }
    if !(*diagnostics).gapped_stat.is_null() {
        memcpy(
            (*retval).gapped_stat.cast(),
            (*diagnostics).gapped_stat.cast(),
            size_of::<BlastGappedStats>(),
        );
    } else {
        sfree!((*diagnostics.cast_mut()).gapped_stat);
    }
    if !(*diagnostics).cutoffs.is_null() {
        memcpy((*retval).cutoffs.cast(), (*diagnostics).cutoffs.cast(), size_of::<BlastRawCutoffs>());
    } else {
        sfree!((*diagnostics.cast_mut()).cutoffs);
    }
    retval
}

pub unsafe extern "C" fn blast_diagnostics_init() -> *mut BlastDiagnostics {
    let diagnostics: *mut BlastDiagnostics = calloc(1, size_of::<BlastDiagnostics>()).cast();

    (*diagnostics).ungapped_stat = calloc(1, size_of::<BlastUngappedStats>()).cast();
    (*diagnostics).gapped_stat = calloc(1, size_of::<BlastGappedStats>()).cast();
    (*diagnostics).cutoffs = calloc(1, size_of::<BlastRawCutoffs>()).cast();

    diagnostics
}

pub unsafe extern "C" fn blast_diagnostics_init_mt(mt_lock: MT_LOCK) -> *mut BlastDiagnostics {
    let retval: *mut BlastDiagnostics = blast_diagnostics_init();
    (*retval).mt_lock = mt_lock;

    retval
}

/// Fill data in the ungapped hits diagnostics structure
pub unsafe extern "C" fn blast_ungapped_stats_update(
    ungapped_stats: *mut BlastUngappedStats,
    total_hits: i32,
    extended_hits: i32,
    saved_hits: i32,
) {
    if ungapped_stats.is_null() || total_hits == 0 {
        return;
    }

    (*ungapped_stats).lookup_hits += total_hits as i64;
    (*ungapped_stats).num_seqs_lookup_hits += 1;
    (*ungapped_stats).init_extends += extended_hits;
    (*ungapped_stats).good_init_extends += saved_hits;
    if saved_hits > 0 {
        (*ungapped_stats).num_seqs_passed += 1;
    }
}

/// In a multi-threaded run, update global diagnostics data with the data
/// coming from one of the preliminary search threads.
/// @param diag_global Diagnostics for the entire BLAST search [in] [out]
/// @param diag_local Diagnostics from one of the preliminary search threads [in]
pub unsafe extern "C" fn blast_diagnostics_update(
    global: *mut BlastDiagnostics,
    local: *mut BlastDiagnostics,
) {
    if local.is_null() {
        return;
    }

    if !(*global).mt_lock.is_null() {
        if !(*global).mt_lock.is_null() {
            mt_lock_do_internal((*global).mt_lock, eMT_Lock);
        } else {
            -1;
        }
    }

    if !(*global).ungapped_stat.is_null() && !(*local).ungapped_stat.is_null() {
        (*(*global).ungapped_stat).lookup_hits += (*(*local).ungapped_stat).lookup_hits;
        (*(*global).ungapped_stat).num_seqs_lookup_hits += (*(*local).ungapped_stat).num_seqs_lookup_hits;
        (*(*global).ungapped_stat).init_extends += (*(*local).ungapped_stat).init_extends;
        (*(*global).ungapped_stat).good_init_extends += (*(*local).ungapped_stat).good_init_extends;
        (*(*global).ungapped_stat).num_seqs_passed += (*(*local).ungapped_stat).num_seqs_passed;
    }

    if !(*global).gapped_stat.is_null() && !(*local).gapped_stat.is_null() {
        (*(*global).gapped_stat).seqs_ungapped_passed += (*(*local).gapped_stat).seqs_ungapped_passed;
        (*(*global).gapped_stat).extensions += (*(*local).gapped_stat).extensions;
        (*(*global).gapped_stat).good_extensions += (*(*local).gapped_stat).good_extensions;
        (*(*global).gapped_stat).num_seqs_passed += (*(*local).gapped_stat).num_seqs_passed;
    }

    if !(*global).cutoffs.is_null() && !(*local).cutoffs.is_null() {
        (*(*global).cutoffs).x_drop_ungapped = (*(*local).cutoffs).x_drop_ungapped;
        (*(*global).cutoffs).x_drop_gap = (*(*local).cutoffs).x_drop_gap;
        (*(*global).cutoffs).x_drop_gap_final = (*(*local).cutoffs).x_drop_gap_final;
        (*(*global).cutoffs).ungapped_cutoff = (*(*local).cutoffs).ungapped_cutoff;
        (*(*global).cutoffs).cutoff_score = (*(*local).cutoffs).cutoff_score;
    }

    if !(*global).mt_lock.is_null() {
        if !(*global).mt_lock.is_null() {
            mt_lock_do_internal((*global).mt_lock, eMT_Unlock);
        } else {
            -1;
        }
    }
}
