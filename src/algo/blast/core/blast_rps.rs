//! Port of `include/algo/blast/core/blast_rps.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::c_array::{CArray, Shared};
use crate::algo::blast::core::blast_stat::ScoreRow;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use core::ffi::c_char;
use core::slice::from_raw_parts;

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

impl BlastRPSProfileHeader {
    /// The numbers of each position of all profiles, which follow the offsets. Those of 28 letters are used where they are. A residue that
    /// the older format with 26 letters doesn't have gets the number that follows the row, as in the original.
    ///
    /// # Safety
    /// This is the start of a complete file in memory, which stays there as long as the rows are used. Nobody changes a database in use.
    pub unsafe fn rows(&self, alphabet_size: i32) -> Shared<ScoreRow> {
        // SAFETY: as this function
        unsafe {
            let start_offsets = (&raw const self.start_offsets).cast::<i32>();
            let num_rows = *start_offsets.offset(self.num_profiles as isize) as usize;
            let first = start_offsets.offset(self.num_profiles as isize).add(1);
            if alphabet_size == BLASTAA_SIZE {
                return Shared::lent(first.cast(), num_rows);
            }
            let numbers = from_raw_parts(first, num_rows * alphabet_size as usize);
            let mut rows = CArray::<ScoreRow>::with_defaults(num_rows);
            for (i, row) in rows.iter_mut().enumerate() {
                let at = i * alphabet_size as usize;
                let there = &numbers[at..numbers.len().min(at + BLASTAA_SIZE as usize)];
                row[..there.len()].copy_from_slice(there);
            }
            rows.into()
        }
    }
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
