//! algo/winmask: masks repeats by the counts of words in a genome. Only what BLAST's filter calls is here: reading
//! the four formats of count files and the masker without its merge pass, whose classes `blastn` never uses.
pub mod seq_masker;
pub mod seq_masker_cache_boost;
pub mod seq_masker_istat;
pub mod seq_masker_istat_ascii;
pub mod seq_masker_istat_bin;
pub mod seq_masker_istat_factory;
pub mod seq_masker_istat_oascii;
pub mod seq_masker_istat_obinary;
pub mod seq_masker_score_mean;
pub mod seq_masker_uset_array;
pub mod seq_masker_uset_hash;
pub mod seq_masker_uset_simple;
pub mod seq_masker_util;
pub mod seq_masker_window;
