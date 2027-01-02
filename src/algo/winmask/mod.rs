//! algo/winmask: masks repeats by the counts of words in a genome, and makes the files with these counts.
//!
//! `seq_masker_score.hpp` is in `seq_masker_score.rs` and `seq_masker_version.hpp` in `seq_masker_version.rs`; the other
//! headers are with their source files.
pub mod seq_masker;
pub mod seq_masker_cache_boost;
pub mod seq_masker_istat;
pub mod seq_masker_istat_ascii;
pub mod seq_masker_istat_bin;
pub mod seq_masker_istat_factory;
pub mod seq_masker_istat_oascii;
pub mod seq_masker_istat_obinary;
pub mod seq_masker_ostat;
pub mod seq_masker_ostat_ascii;
pub mod seq_masker_ostat_bin;
pub mod seq_masker_ostat_factory;
pub mod seq_masker_ostat_opt;
pub mod seq_masker_ostat_opt_ascii;
pub mod seq_masker_ostat_opt_bin;
pub mod seq_masker_score;
pub mod seq_masker_score_mean;
pub mod seq_masker_score_mean_glob;
pub mod seq_masker_score_min;
pub mod seq_masker_uset_array;
pub mod seq_masker_uset_hash;
pub mod seq_masker_uset_simple;
pub mod seq_masker_util;
pub mod seq_masker_version;
pub mod seq_masker_window;
pub mod seq_masker_window_ambig;
pub mod seq_masker_window_pattern;
pub mod seq_masker_window_pattern_ambig;
pub mod win_mask_config;
pub mod win_mask_counts_converter;
pub mod win_mask_dup_table;
pub mod win_mask_gen_counts;
pub mod win_mask_util;
mod words;
