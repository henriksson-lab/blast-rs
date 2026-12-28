//! Port of `include/algo/blast/core/blast_diagnostics.h` and `src/algo/blast/core/blast_diagnostics.c` (NCBI BLAST+ 2.17.0).

use crate::connect::ncbi_core::MT_LOCK;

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
