//! Port of `include/algo/blast/core/blast_diagnostics.h` and `src/algo/blast/core/blast_diagnostics.c` (NCBI BLAST+ 2.17.0).

use std::sync::{Mutex, PoisonError};

// ===== include/algo/blast/core/blast_diagnostics.h =====

/// Structure holding raw cutoff and gap-x-drop values.
#[repr(C)]
#[derive(Clone, Copy, Default)]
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
#[derive(Clone, Copy, Default)]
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
#[derive(Clone, Copy, Default)]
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

/// Return statistics from the BLAST search. Several threads share them in a Mutex.
#[derive(Clone, Default)]
pub struct BlastDiagnostics {
    /// Ungapped extension counts
    pub ungapped_stat: BlastUngappedStats,
    /// Gapped extension counts
    pub gapped_stat: BlastGappedStats,
    /// Various raw values for the cutoffs
    pub cutoffs: BlastRawCutoffs,
}

/// Fill data in the ungapped hits diagnostics structure
pub extern "C-unwind" fn blast_ungapped_stats_update(
    ungapped_stats: Option<&mut BlastUngappedStats>,
    total_hits: i32,
    extended_hits: i32,
    saved_hits: i32,
) {
    let Some(ungapped_stats) = ungapped_stats else {
        return;
    };
    if total_hits == 0 {
        return;
    }

    ungapped_stats.lookup_hits += total_hits as i64;
    ungapped_stats.num_seqs_lookup_hits += 1;
    ungapped_stats.init_extends += extended_hits;
    ungapped_stats.good_init_extends += saved_hits;
    if saved_hits > 0 {
        ungapped_stats.num_seqs_passed += 1;
    }
}

/// In a multi-threaded run, update global diagnostics data with the data
/// coming from one of the preliminary search threads.
/// @param diag_global Diagnostics for the entire BLAST search [in] [out]
/// @param diag_local Diagnostics from one of the preliminary search threads [in]
pub fn blast_diagnostics_update(global: &Mutex<BlastDiagnostics>, local: &BlastDiagnostics) {
    let mut global = global.lock().unwrap_or_else(PoisonError::into_inner);

    global.ungapped_stat.lookup_hits += local.ungapped_stat.lookup_hits;
    global.ungapped_stat.num_seqs_lookup_hits += local.ungapped_stat.num_seqs_lookup_hits;
    global.ungapped_stat.init_extends += local.ungapped_stat.init_extends;
    global.ungapped_stat.good_init_extends += local.ungapped_stat.good_init_extends;
    global.ungapped_stat.num_seqs_passed += local.ungapped_stat.num_seqs_passed;

    global.gapped_stat.seqs_ungapped_passed += local.gapped_stat.seqs_ungapped_passed;
    global.gapped_stat.extensions += local.gapped_stat.extensions;
    global.gapped_stat.good_extensions += local.gapped_stat.good_extensions;
    global.gapped_stat.num_seqs_passed += local.gapped_stat.num_seqs_passed;

    global.cutoffs = local.cutoffs;
}
