//! Port of `include/algo/blast/core/blast_rps.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::c_array::{CArray, Shared};
use crate::algo::blast::core::blast_stat::ScoreRow;
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use std::ffi::CString;

// ===== include/algo/blast/core/blast_rps.h =====

/// RPS blast version number
pub const RPS_MAGIC_NUM: i32 = 0x1e16;

/// Version number for 28-letter alphabet
pub const RPS_MAGIC_NUM_28: i32 = 0x1e17;

/// Intentionally unused words in .loo file
pub const NUM_EXPANSION_WORDS: i32 = 3;

/// header of RPS blast '.loo' file
#[repr(C)]
#[derive(Clone, Copy, Default)]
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

impl BlastRPSLookupFileHeader {
    /// The numbers in the order of the file
    pub fn words(&self) -> [i32; 10] {
        let [unused_0, unused_1, unused_2] = self.unused;
        [self.magic_number, self.num_lookup_tables, self.num_hits, self.num_filled_backbone_cells, self.overflow_hits, unused_0, unused_1, unused_2, self.start_of_backbone, self.end_of_overflow]
    }

    /// The header at the start of a file, if that has one
    pub fn of(file: &[i32]) -> Option<Self> {
        let &[magic_number, num_lookup_tables, num_hits, num_filled_backbone_cells, overflow_hits, unused_0, unused_1, unused_2, start_of_backbone, end_of_overflow] =
            file.first_chunk()?;
        let unused = [unused_0, unused_1, unused_2];
        Some(BlastRPSLookupFileHeader { magic_number, num_lookup_tables, num_hits, num_filled_backbone_cells, overflow_hits, unused, start_of_backbone, end_of_overflow })
    }
}

/// An RPS blast '.rps' file, or another one with the same header
#[derive(Clone)]
pub struct BlastRPSProfileHeader {
    /// value should be RPS_MAGIC_NUM
    pub magic_number: i32,
    /// number of PSSMs in the file
    pub num_profiles: i32,
    /// The rest of the file, which starts with an array that gives the starting
    /// byte offset of each RPS DB sequence. There
    /// are num_profiles+1 entries in the list, and
    /// the last entry effectively contains the length
    /// of all protein sequences combined. Note that
    /// the length of each sequence includes one byte
    /// at the end for an end-of-sequence sentinel
    offsets_and_data: Shared<i32>,
}

impl BlastRPSProfileHeader {
    /// `None` if the file has no profiles or is shorter than its header says
    pub fn new(file: Shared<i32>) -> Option<Self> {
        let &[magic_number, num_profiles] = file.first_chunk()?;
        let offsets_and_data = file.after(2);
        if num_profiles <= 0 || offsets_and_data.len() <= num_profiles as usize {
            return None;
        }
        Some(BlastRPSProfileHeader { magic_number, num_profiles, offsets_and_data })
    }

    /// Where each profile starts, and where the last one ends
    pub fn start_offsets(&self) -> &[i32] {
        &self.offsets_and_data[..self.num_profiles as usize + 1]
    }

    /// What follows the offsets
    pub fn data(&self) -> &[i32] {
        &self.offsets_and_data[self.num_profiles as usize + 1..]
    }

    /// The numbers of each position of all profiles, which follow the offsets. Those of 28 letters are used where they are. A residue that
    /// the older format with 26 letters doesn't have gets the number that follows the row, as in the original.
    /// `None` if the file is damaged: not all numbers are there, or the profiles are not one after the other.
    pub fn rows(&self, alphabet_size: i32) -> Option<Shared<ScoreRow>> {
        let start_offsets = self.start_offsets();
        if start_offsets[0] < 0 || !start_offsets.is_sorted() {
            return None;
        }
        let num_rows = start_offsets[self.num_profiles as usize] as usize;
        let numbers = self.offsets_and_data.after(start_offsets.len());
        if alphabet_size == BLASTAA_SIZE {
            let rows = numbers.groups();
            return (rows.len() >= num_rows).then(|| rows.first(num_rows));
        }
        let numbers = numbers.get(..num_rows * alphabet_size as usize)?;
        let mut rows = CArray::<ScoreRow>::with_defaults(num_rows);
        for (i, row) in rows.iter_mut().enumerate() {
            let at = i * alphabet_size as usize;
            let there = &numbers[at..numbers.len().min(at + BLASTAA_SIZE as usize)];
            row[..there.len()].copy_from_slice(there);
        }
        Some(rows.into())
    }
}

/// header for RPS blast frequency ratios ('.freq') file
pub const FREQ_RATIO_SCALE: i32 = 1000000000;

/// The same as in the '.rps' file
pub type BlastRPSFreqRatiosHeader = BlastRPSProfileHeader;

/// information derived from RPS blast '.aux' file
#[derive(Clone, Default)]
pub struct BlastRPSAuxInfo {
    /// score matrix used to derive PSSMs
    pub orig_score_matrix: CString,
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
    pub karlin_k: Vec<f64>,
}

/// The RPS engine uses this structure to access all of the
///  RPS blast related data (assumed to be collected in an
///  implementation-specific manner).
#[derive(Clone, Default)]
pub struct BlastRPSInfo {
    /// for '.loo' file
    pub lookup_header: Shared<i32>,
    /// for '.rps' file
    pub profile_header: Option<BlastRPSProfileHeader>,
    /// for '.aux' file
    pub aux_info: BlastRPSAuxInfo,
    /// for '.wcounts' file
    pub freq_header: Option<BlastRPSProfileHeader>,
    /// for '.obsr' file
    pub obsr_header: Option<BlastRPSProfileHeader>,
    /// for '.freq' file
    pub freq_ratios_header: Option<BlastRPSFreqRatiosHeader>,
}
