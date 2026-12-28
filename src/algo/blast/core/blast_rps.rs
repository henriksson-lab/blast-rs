//! Port of `include/algo/blast/core/blast_rps.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;

// ===== include/algo/blast/core/blast_rps.h =====

/// RPS blast version number
pub const RPS_MAGIC_NUM: i32 = 0x1e16;

/// Version number for 28-letter alphabet
pub const RPS_MAGIC_NUM_28: i32 = 0x1e17;

/// Intentionally unused words in .loo file
pub const NUM_EXPANSION_WORDS: i32 = 3;

/// header of RPS blast '.loo' file
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSLookupFileHeader {
    /// value should be RPS_MAGIC_NUM
    pub magic_number: i32,
    /// hardwired to 1 at present
    pub num_lookup_tables: i32,
    /// number of hits in the lookup table
    pub num_hits: i32,
    /// backbone cells that contain hits
    pub num_filled_backbone_cells: i32,
    /// number of hits in overflow array
    pub overflow_hits: i32,
    /// empty space in the on-disk format
    pub unused: [i32; NUM_EXPANSION_WORDS as usize],
    /// byte offset of start of backbone
    pub start_of_backbone: i32,
    /// byte offset to end of overflow array
    pub end_of_overflow: i32,
}

/// header of RPS blast '.rps' file
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSProfileHeader {
    /// value should be RPS_MAGIC_NUM
    pub magic_number: i32,
    /// number of PSSMs in the file
    pub num_profiles: i32,
    /// start of an Int4 array that gives the starting
    /// byte offset of each RPS DB sequence. There
    /// are num_profiles+1 entries in the list, and
    /// the last entry effectively contains the length
    /// of all protein sequences combined. Note that
    /// the length of each sequence includes one byte
    /// at the end for an end-of-sequence sentinel
    pub start_offsets: [i32; 1],
}

/// header for RPS blast frequency ratios ('.freq') file
pub const FREQ_RATIO_SCALE: i32 = 1000000000;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSFreqRatiosHeader {
    pub magic_number: i32,
    /// number of PSSMs in the file
    pub num_profiles: i32,
    /// start of an Int4 array that gives the starting
    /// byte offset of each RPS DB sequence. There
    /// are num_profiles+1 entries in the list, and
    /// the last entry effectively contains the length
    /// of all protein sequences combined. Note that
    /// the length of each sequence includes one byte
    /// at the end for an end-of-sequence sentinel
    pub start_offsets: [i32; 1],
}

/// information derived from RPS blast '.aux' file
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSAuxInfo {
    /// score matrix used to derive PSSMs
    pub orig_score_matrix: *mut c_char,
    /// gap open penalty used in deriving PSSMs
    pub gap_open_penalty: i32,
    /// gap extend penalty used in deriving PSSMs
    pub gap_extend_penalty: i32,
    /// ungapped Karlin value for orig_score_matrix
    /// (not used)
    pub ungapped_k: f64,
    /// ungapped Karlin value for orig_score_matrix
    /// (not used)
    pub ungapped_h: f64,
    /// maximum DB sequence length (not used)
    pub max_db_seq_length: i32,
    /// RPS DB search space (not used)
    pub db_length: i32,
    /// the PSSMs are scaled by this amount, and so
    /// all scores and all cutoff values must be
    /// similarly scaled during the search
    pub scale_factor: f64,
    /// one Karlin value for each DB sequence
    pub karlin_k: *mut f64,
}

/// The RPS engine uses this structure to access all of the
///  RPS blast related data (assumed to be collected in an
///  implementation-specific manner).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastRPSInfo {
    /// for '.loo' file
    pub lookup_header: *mut BlastRPSLookupFileHeader,
    /// for '.rps' file
    pub profile_header: *mut BlastRPSProfileHeader,
    /// for '.aux' file
    pub aux_info: BlastRPSAuxInfo,
    /// for '.wcounts' file
    pub freq_header: *mut BlastRPSProfileHeader,
    /// for '.obsr' file
    pub obsr_header: *mut BlastRPSProfileHeader,
    /// for '.freq' file
    pub freq_ratios_header: *mut BlastRPSFreqRatiosHeader,
}
