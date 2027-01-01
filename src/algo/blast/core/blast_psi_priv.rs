//! Port of `src/algo/blast/core/blast_psi_priv.c` and `src/algo/blast/core/blast_psi_priv.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, malloc};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_get_matrix_background_freq;
use crate::algo::blast::composition_adjustment::nlm_linear_algebra::Nlm_DenseMatrix;
use crate::algo::blast::core::blast_def::{SSeqRange, sfree};
use crate::algo::blast::core::blast_dynarray::SDynamicUint4Array;
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SEQ_CODE, BLASTAA_SIZE};
use crate::algo::blast::core::blast_options::PSIBlastOptions;
use crate::algo::blast::core::blast_posit::{kappa_compact_search_items_new, kappa_impala_scaling, kappa_pos_search_items_new};
use crate::algo::blast::core::blast_psi::{PSICdMsa, PSIDiagnosticsResponse, PSIMsa, PSIMsaDimensions};
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MAX, BLAST_SCORE_MIN, BlastScoreBlk, Blast_ScoreFreq, blast_get_std_alphabet, blast_karlin_blk_ungapped_calc, blast_score_freq_free, blast_score_freq_new};
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::matrix_freq_ratios::_psi_matrix_frequency_ratios_new;
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{Boolean, INT2_MAX, INT2_MIN, MAX, MIN, NCBIMATH_LN2, TRUE};
use ncbi_toolkit::c_compat::{exp, log, pow};

// ===== src/algo/blast/core/blast_psi_priv.h =====

/// Compact version of the PSIMsaCell structure
#[derive(Clone, Copy, Default)]
pub struct _PSIPackedMsaCell {
    /// C bitfields: `letter:7`, `is_aligned:1`.
    bits_letter_is_aligned: u8,
}

impl _PSIPackedMsaCell {
    #[inline(always)]
    pub fn new(letter: u8, is_aligned: bool) -> Self {
        _PSIPackedMsaCell { bits_letter_is_aligned: letter & 0x7f | (is_aligned as u8) << 7 }
    }
    /// Preferred letter at this position, in
    /// ncbistdaa encoding
    #[inline(always)]
    pub fn letter(self) -> u8 {
        self.bits_letter_is_aligned & 0x7f
    }
    /// Is this letter part of the alignment?
    #[inline(always)]
    pub fn is_aligned(self) -> bool {
        self.bits_letter_is_aligned >> 7 != 0
    }
}

/// Compact version of PSIMsa structure
#[derive(Clone)]
pub struct _PSIPackedMsa {
    /// dimensions of the msa
    pub dimensions: PSIMsaDimensions,
    /// actual data, dimensions are
    /// (dimensions.num_seqs+1) by
    /// (dimensions.query_length)
    pub data: Nlm_DenseMatrix<_PSIPackedMsaCell>,
    /// used to indicate whether a
    /// sequence should be used for
    /// further processing by the engine
    /// (length: num_seqs + 1)
    pub use_sequence: Vec<bool>,
}

/// Internal data structure to represent a position in the multiple sequence
/// alignment data structure @sa _PSIMsa
#[derive(Clone, Copy, Default)]
pub struct _PSIMsaCell {
    /// Preferred letter at this position, and
    /// is this letter part of the alignment?
    pub cell: _PSIPackedMsaCell,
    /// Extents of this aligned position
    pub extents: SSeqRange,
}

impl _PSIMsaCell {
    #[inline(always)]
    pub fn letter(&self) -> u8 {
        self.cell.letter()
    }
    #[inline(always)]
    pub fn is_aligned(&self) -> bool {
        self.cell.is_aligned()
    }
}

/// Internal multiple alignment data structure used by the PSSM engine
#[derive(Clone)]
pub struct _PSIMsa {
    /// dimensions of field below
    pub dimensions: PSIMsaDimensions,
    /// multiple sequence alignment
    /// matrix (dimensions: num_seqs + 1
    /// x query_length)
    pub cell: Nlm_DenseMatrix<_PSIMsaCell>,
    /// query sequence (length:
    /// query_length)
    pub query: Vec<u8>,
    /// matrix to keep track of the
    /// raw residue counts at each
    /// position of the multiple sequence
    /// alignment (dimensions:
    /// query_length x alphabet_size)
    pub residue_counts: Nlm_DenseMatrix<u32>,
    /// number of elements in
    /// alphabet
    pub alphabet_size: u32,
    /// number of sequences aligned at
    /// a given position in the multiple
    /// sequence alignment (length:
    /// query_length). Corresponds to
    /// posit.h:posSearch->posCount
    pub num_matching_seqs: Vec<u32>,
}

/// Internal representation of a PSSM in various stages of its creation and its
/// dimensions.
#[derive(Clone)]
pub struct _PSIInternalPssmData {
    /// number of columns (query_length)
    pub ncols: u32,
    /// number of rows (alphabet_size)
    pub nrows: u32,
    /// PSSM (scores)
    pub pssm: Nlm_DenseMatrix<i32>,
    /// scaled PSSM (scores)
    pub scaled_pssm: Nlm_DenseMatrix<i32>,
    /// frequency ratios
    pub freq_ratios: Nlm_DenseMatrix<f64>,
    /// pseudocount constant for each column
    pub pseudocounts: Vec<f64>,
}

/// This structure keeps track of the regions aligned between the query
/// sequence and those that were not purged. It is used when calculating the
/// sequence weights (replaces posExtents in old code)
#[derive(Clone)]
pub struct _PSIAlignedBlock {
    /// Array of size
    /// query_length to keep track of the extents
    /// of each aligned position
    pub pos_extnt: Vec<SSeqRange>,
    /// Array of size
    /// query_length that contains the size of the
    /// intervals in the array above
    pub size: Vec<u32>,
}

/// Internal data structure to keep computed sequence weights
///
/// Some notes on how elements of this structures corresponds to elements
/// of structures defined in posit.h:
///
/// _PSISequenceWeights->match_weights is the same as posSearch->posMatchWeights
/// _PSISequenceWeights->gapless_column_weights is the same as
/// posSearch->posGaplessColumnWeights
/// _PSISequenceWeights->norm_seq_weights is the same as posSearch->posA
/// _PSISequenceWeights->row_sigma is the same as posSearch->posRowSigma
#[derive(Clone)]
pub struct _PSISequenceWeights {
    /// weighted observed residue frequencies (f_i
    /// in 2001 paper). (dimensions: query_length
    /// x BlastScoreBlk's alphabet_size)
    pub match_weights: Nlm_DenseMatrix<f64>,
    /// Stores the normalized sequence weights
    /// (length: num_seqs + 1)
    pub norm_seq_weights: Vec<f64>,
    /// array of length num_seqs + 1
    pub row_sigma: Vec<f64>,
    /// Sigma: number of different characters occurring in matches within a
    /// multi-alignment block - FIXME: why is it a double?
    /// array of length query_length
    pub sigma: Vec<f64>,
    /// standard amino acid probabilities
    pub std_prob: [f64; BLASTAA_SIZE as usize],
    /// This fields is required for important diagnostic output, they are
    /// copied into diagnostics structure
    /// FIXME
    pub gapless_column_weights: Vec<f64>,
    /// For position i, how many positions in its block
    /// have j distinct letters.  Copied from
    /// posit.h:posSearchItems.posDistinctDistrib
    pub pos_distinct_distrib: Nlm_DenseMatrix<i32>,
    /// number of sequences at each position.  Copied from
    /// posit.h:posSearchItems.posNumParticipating
    pub pos_num_participating: Vec<i32>,
    /// Number of independent sequences
    /// per column
    pub independent_observations: Vec<f64>,
}

/// Successful operation
pub const PSI_SUCCESS: i32 = 0;

/// Bad parameter used in function
pub const PSIERR_BADPARAM: i32 = -1;

/// Out of memory
pub const PSIERR_OUTOFMEM: i32 = -2;

/// Sequence weights do not add to 1
pub const PSIERR_BADSEQWEIGHTS: i32 = -3;

/// No frequency ratios were found for the given scoring matrix
pub const PSIERR_NOFREQRATIOS: i32 = -4;

/// Positive average score found when scaling matrix
pub const PSIERR_POSITIVEAVGSCORE: i32 = -5;

/// After purge stage of PSSM creation, no sequences are left
pub const PSIERR_NOALIGNEDSEQS: i32 = -6;

/// GAP residue found in query sequence
pub const PSIERR_GAPINQUERY: i32 = -7;

/// Found an entire column with no participating sequences
pub const PSIERR_UNALIGNEDCOLUMN: i32 = -8;

/// Found an entire column full of GAP residues
pub const PSIERR_COLUMNOFGAPS: i32 = -9;

/// Found flanking gap at start of alignment
pub const PSIERR_STARTINGGAP: i32 = -10;

/// Found flanking gap at end of alignment
pub const PSIERR_ENDINGGAP: i32 = -11;

/// Errors in conserved domain profile
pub const PSIERR_BADPROFILE: i32 = -12;

/// Unknown error
pub const PSIERR_UNKNOWN: i32 = -255;

// ===== src/algo/blast/core/blast_psi_priv.c =====

/// Constants
pub const kPSINearIdentical: f64 = 0.94;

pub const kPSIIdentical: f64 = 1.0;

pub const kQueryIndex: u32 = 0;

pub const kEpsilon: f64 = 0.0001;

pub const kPSIScaleFactor: i32 = 200;

pub const kPositScalingPercent: f64 = 0.05;

pub const kPositScalingNumIterations: u32 = 10;

/// /
pub unsafe extern "C-unwind" fn _psi_allocate_matrix(ncols: u32, nrows: u32, data_type_sz: u32) -> *mut *mut c_void {
    let mut retval: *mut *mut c_void = null_mut();
    let mut i: u32 = 0;

    retval = malloc(size_of::<*mut c_void>() * ncols as usize).cast();
    if retval.is_null() {
        return null_mut();
    }

    i = 0;
    while i < ncols {
        *retval.add(i as usize) = calloc(nrows as usize, data_type_sz as usize);
        if (*retval.add(i as usize)).is_null() {
            retval = _psi_deallocate_matrix(retval, i);
            break;
        }
        i += 1;
    }
    retval
}

pub unsafe extern "C-unwind" fn _psi_deallocate_matrix(
    mut matrix: *mut *mut c_void,
    ncols: u32,
) -> *mut *mut c_void {
    let mut i: u32 = 0;

    if matrix.is_null() {
        return null_mut();
    }

    i = 0;
    while i < ncols {
        sfree!(*matrix.add(i as usize));
        i += 1;
    }
    sfree!(matrix);
    null_mut()
}

/// Copies src matrix into dest matrix, both of which must be matrices of this type with
/// dimensions ncols by nrows
/// @param dest Destination matrix           [out]
/// @param src Source matrix                 [in]
/// @param ncols Number of columns to copy   [in]
/// @param nrows Number of rows to copy      [in]
macro_rules! DEFINE_COPY_MATRIX_FUNCTION {
    ($type:ty, $name:ident) => {
        pub fn $name(dest: &mut Nlm_DenseMatrix<$type>, src: &Nlm_DenseMatrix<$type>, ncols: u32, nrows: u32) {
            for i in 0..ncols as usize {
                dest[i][..nrows as usize].copy_from_slice(&src[i][..nrows as usize]);
            }
        }
    };
}

DEFINE_COPY_MATRIX_FUNCTION!(i32, _psi_copy_matrix_int);
DEFINE_COPY_MATRIX_FUNCTION!(f64, _psi_copy_matrix_double);

/// /
pub fn _psi_packed_msa_new(msa: &PSIMsa) -> _PSIPackedMsa {
    let mut data = Nlm_DenseMatrix::new(msa.dimensions.num_seqs as i32 + 1, msa.dimensions.query_length as i32);
    /* Copy the multiple sequence alignment data */
    for (packed, cell) in data.data_mut().iter_mut().zip(msa.data.data()) {
        debug_assert!((cell.letter as i32) <= BLASTAA_SIZE);
        *packed = _PSIPackedMsaCell::new(cell.letter, cell.is_aligned & 1 != 0);
    }

    /* All sequences are valid candidates for taking part in PSSM construction
     * by default */
    let use_sequence = vec![true; msa.dimensions.num_seqs as usize + 1];

    _PSIPackedMsa { dimensions: msa.dimensions, data, use_sequence }
}

/// Retrieve the number of aligned sequences in the compact multiple sequence
/// alignment
/// @param msa multiple sequence alignment data structure to deallocate [in]
pub fn _psi_packed_msa_get_number_of_aligned_seqs(msa: &_PSIPackedMsa) -> u32 {
    msa.use_sequence.iter().filter(|&&used| used).count() as u32
}

/// Allocates and initializes the internal version of the PSIMsa structure
/// (makes a deep copy) for internal use by the PSSM engine.
/// @param packed_msa compact multiple sequence alignment data structure [in]
/// @param alphabet_size number of elements in the alphabet that makes up the
/// aligned characters in the multiple sequence alignment [in]
pub fn _psi_msa_new(msa: &_PSIPackedMsa, alphabet_size: u32) -> _PSIMsa {
    let query_length = msa.dimensions.query_length;
    let num_seqs = _psi_packed_msa_get_number_of_aligned_seqs(msa);

    /* Copy the multiple sequence alignment data */
    let mut cell = Nlm_DenseMatrix::new(num_seqs as i32 + 1, query_length as i32);
    let used = (0..msa.use_sequence.len()).filter(|&s| msa.use_sequence[s]);
    for (ss, s) in used.enumerate() {
        for (to, &from) in cell[ss].iter_mut().zip(&msa.data[s]) {
            *to = _PSIMsaCell { cell: from, extents: SSeqRange { left: -1, right: query_length as i32 } };
        }
    }

    /* Initialize the query according to convention that first sequence in msa
     * data structure corresponds to the query */
    let query = msa.data[kQueryIndex as usize].iter().map(|cell| cell.letter()).collect();

    let mut retval = _PSIMsa {
        dimensions: PSIMsaDimensions { query_length, num_seqs },
        cell,
        query,
        residue_counts: Nlm_DenseMatrix::new(query_length as i32, alphabet_size as i32),
        alphabet_size,
        num_matching_seqs: vec![0; query_length as usize],
    };

    _psi_update_position_counts(&mut retval);
    retval
}

/// Allocates a new _PSIInternalPssmData structure.
/// @param query_length number of columns for the PSSM [in]
/// @param alphabet_size number of rows for the PSSM [in]
pub fn _psi_internal_pssm_data_new(query_length: u32, alphabet_size: u32) -> _PSIInternalPssmData {
    let (ncols, nrows) = (query_length as i32, alphabet_size as i32);
    _PSIInternalPssmData {
        ncols: query_length,
        nrows: alphabet_size,
        pssm: Nlm_DenseMatrix::new(ncols, nrows),
        scaled_pssm: Nlm_DenseMatrix::new(ncols, nrows),
        freq_ratios: Nlm_DenseMatrix::new(ncols, nrows),
        pseudocounts: vec![0.0; query_length as usize],
    }
}

/// Allocates and initializes the _PSIAlignedBlock structure.
/// @param query_length length of the query sequence of the multiple
/// sequence alignment [in]
pub fn _psi_aligned_block_new(query_length: u32) -> _PSIAlignedBlock {
    /* N.B.: these initial values are deliberate so that the retval->size[i]
     * field is initialized with a value that exceeds query_length in
     * _PSIComputeAlignedRegionLengths and can be used as a sanity check */
    _PSIAlignedBlock {
        pos_extnt: vec![SSeqRange { left: -1, right: query_length as i32 }; query_length as usize],
        size: vec![0; query_length as usize],
    }
}

/// size of alphabet used for pseudocounts calculations
pub const EFFECTIVE_ALPHABET: i32 = 20;

/// Allocates and initializes the _PSISequenceWeights structure.
/// @param dims structure containing the multiple sequence alignment dimensions
/// [in]
/// @param sbp score block structure initialized for the scoring system used
/// with the query sequence [in]
pub fn _psi_sequence_weights_new(dimensions: &PSIMsaDimensions, sbp: &BlastScoreBlk) -> _PSISequenceWeights {
    let query_length = dimensions.query_length as usize;
    let num_seqs = dimensions.num_seqs as usize;
    _PSISequenceWeights {
        match_weights: Nlm_DenseMatrix::new(query_length as i32, sbp.alphabet_size as i32),
        norm_seq_weights: vec![0.0; num_seqs + 1],
        row_sigma: vec![0.0; num_seqs + 1],
        sigma: vec![0.0; query_length],
        std_prob: blast_get_standard_aa_probabilities(),
        gapless_column_weights: vec![0.0; query_length],
        pos_distinct_distrib: Nlm_DenseMatrix::new(1 + query_length as i32, 1 + EFFECTIVE_ALPHABET),
        pos_num_participating: vec![0; 1 + query_length],
        independent_observations: vec![0.0; 1 + query_length],
    }
}

/// Validate that there are no gaps in the query sequence
/// @param msa multiple sequence alignment data structure [in]
/// @return PSIERR_GAPINQUERY if validation fails, else PSI_SUCCESS
pub fn s_psi_validate_no_gaps_in_query(msa: &_PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];

    for (cell, &query) in msa.cell[kQueryIndex as usize].iter().zip(&msa.query) {
        if cell.letter() == k_gap_residue || query == k_gap_residue {
            return PSIERR_GAPINQUERY;
        }
    }
    PSI_SUCCESS
}

/// Validate that there are no flanking gaps in the multiple sequence alignment
/// @param msa multiple sequence alignment data structure [in]
/// @return PSIERR_STARTINGGAP or PSIERR_ENDINGGAP if validation fails,
/// else PSI_SUCCESS
pub fn s_psi_validate_no_flanking_gaps(msa: &_PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];

    /* Look for starting gaps in alignments */
    for s in 0..msa.dimensions.num_seqs as usize + 1 {
        /* find the first aligned residue */
        let first = msa.cell[s].iter().find(|cell| cell.is_aligned());
        if first.is_some_and(|cell| cell.letter() == k_gap_residue) {
            return PSIERR_STARTINGGAP;
        }
    }

    /* Look for ending gaps in alignments */
    for s in 0..msa.dimensions.num_seqs as usize + 1 {
        /* find the last aligned residue */
        let last = msa.cell[s].iter().rfind(|cell| cell.is_aligned());
        if last.is_some_and(|cell| cell.letter() == k_gap_residue) {
            return PSIERR_ENDINGGAP;
        }
    }

    PSI_SUCCESS
}

/// Validate that there are no unaligned columns or columns which only contain
/// gaps in the multiple sequence alignment. Note that this test is a bit
/// redundant with s_PSIValidateNoGapsInQuery(), but it is left in here just in
/// case the query sequence is manually disabled (normally it shouldn't, but we
/// have seen cases where this is done).
/// @param msa multiple sequence alignment data structure [in]
/// @return PSIERR_UNALIGNEDCOLUMN or PSIERR_COLUMNOFGAPS if validation fails,
/// else PSI_SUCCESS
pub fn s_psi_validate_aligned_columns(msa: &_PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];

    for p in 0..msa.dimensions.query_length as usize {
        let mut found_aligned_sequence = false;
        let mut found_non_gap_residue = false;

        for s in kQueryIndex as usize..msa.dimensions.num_seqs as usize + 1 {
            let cell = msa.cell.at(s, p);
            if cell.is_aligned() {
                found_aligned_sequence = true;
                if cell.letter() != k_gap_residue {
                    found_non_gap_residue = true;
                    break;
                }
            }
        }
        if !found_aligned_sequence {
            return PSIERR_UNALIGNEDCOLUMN;
        }
        if !found_non_gap_residue {
            return PSIERR_COLUMNOFGAPS;
        }
    }

    PSI_SUCCESS
}

/// Verify that after purging biased sequences in multiple sequence alignment
/// there are still sequences participating in the multiple sequences alignment
/// @param msa multiple sequence alignment structure [in]
/// @return PSIERR_NOALIGNEDSEQS if validation fails, else PSI_SUCCESS
pub fn s_psi_validate_participating_sequences(msa: &_PSIMsa) -> i32 {
    if msa.dimensions.num_seqs != 0 { PSI_SUCCESS } else { PSIERR_NOALIGNEDSEQS }
}

/// Enable NCBI structure group customization to discard the query sequence,
/// as this really isn't the result of a PSI-BLAST iteration, but rather an
/// artificial consensus sequence of the multiple sequence alignment
/// constructed by them. This should be called after _PSIPurgeBiasedSegments.
pub fn _psi_structure_group_customization(msa: &mut _PSIMsa) {
    for cell in &mut msa.cell[kQueryIndex as usize] {
        cell.cell = _PSIPackedMsaCell::new(0, false);
    }
    _psi_update_position_counts(msa);
}

/// Structure group validation function for multiple sequence alignment
/// structure. Should be called after _PSIStructureGroupCustomization.
/// @param msa multiple sequence alignment data structure [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub fn _psi_validate_msa_structure_group(msa: &_PSIMsa) -> i32 {
    s_psi_validate_participating_sequences(msa)
}

/// Main validation function for multiple sequence alignment structure. Should
/// be called after _PSIPurgeBiasedSegments.
/// @param msa multiple sequence alignment data structure [in]
/// @param ignored_unaligned_positions determines whether the unaligned
/// positions test should be performend or not [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub fn _psi_validate_msa(msa: &_PSIMsa, ignore_unaligned_positions: Boolean) -> i32 {
    let mut retval: i32;

    retval = s_psi_validate_no_flanking_gaps(msa);
    if retval != PSI_SUCCESS {
        return retval;
    }

    if ignore_unaligned_positions == 0 {
        retval = s_psi_validate_aligned_columns(msa);
        if retval != PSI_SUCCESS {
            return retval;
        }
    }

    retval = s_psi_validate_no_gaps_in_query(msa);
    if retval != PSI_SUCCESS {
        return retval;
    }

    s_psi_validate_participating_sequences(msa)
}

/// Validation of multiple alignment of conserved domains structure
/// @param cd_msa multiple alignment of CDs [in]
/// @param alphabet_size alphabet size [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub fn _psi_validate_cd_msa(cd_msa: &PSICdMsa, alphabet_size: u32) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];

    // validate no gaps in query
    if cd_msa.query.contains(&k_gap_residue) {
        return PSIERR_GAPINQUERY;
    }

    // validate profile data
    for cell in cd_msa.msa.data() {
        if cell.is_aligned != 0 {
            let Some(data) = cell.data else {
                return PSIERR_BADPROFILE;
            };
            if data.iobsr < kEpsilon {
                return PSIERR_BADPROFILE;
            }

            let mut sum: f64 = 0.0;
            for &wfreq in &data.wfreqs[..alphabet_size as usize] {
                if wfreq < 0.0 {
                    return PSIERR_BADPROFILE;
                }
                sum += wfreq;
            }
            if (sum - 1.0).abs() > kEpsilon {
                return PSIERR_BADPROFILE;
            }
        }
    }

    PSI_SUCCESS
}

/// PurgeMatches stage of PSSM creation
pub fn _psi_purge_biased_segments(msa: &mut _PSIPackedMsa) -> i32 {
    s_psi_purge_self_hits(msa);
    s_psi_purge_near_identical_alignments(msa);

    PSI_SUCCESS
}

pub fn s_psi_purge_self_hits(msa: &mut _PSIPackedMsa) {
    for s in kQueryIndex + 1..msa.dimensions.num_seqs + 1 {
        s_psi_purge_similar_alignments(msa, kQueryIndex, s, kPSIIdentical);
    }
}

pub fn s_psi_purge_near_identical_alignments(msa: &mut _PSIPackedMsa) {
    let num_seqs = msa.dimensions.num_seqs;
    for i in 1..num_seqs + 1 {
        for j in 1..num_seqs + 1 - i {
            /* N.B.: The order of comparison of sequence pairs is deliberate,
             * tests on real data indicated that this approach allowed more
             * sequences to be purged */
            s_psi_purge_similar_alignments(msa, j, i + j, kPSINearIdentical);
        }
    }
}

/// Counts the number of sequences matching the query per query position
/// (columns of the multiple alignment) as well as the number of residues
/// present in each position of the query.
/// Should be called after multiple alignment data has been purged from biased
/// sequences.
/// @param msa multiple sequence alignment structure [in|out]
pub fn _psi_update_position_counts(msa: &mut _PSIMsa) {
    /* Reset the data in case this function is being called multiple times
     * after the initial counts were done (i.e.: structure group's
     * compatibility mode) */
    msa.num_matching_seqs.fill(0);
    msa.residue_counts.data_mut().fill(0);

    for s in 0..msa.dimensions.num_seqs as usize + 1 {
        for (p, pos) in msa.cell[s].iter().enumerate() {
            if pos.is_aligned() {
                let res = pos.letter() as usize;
                if res >= msa.alphabet_size as usize {
                    continue;
                }
                msa.residue_counts[p][res] += 1;
                msa.num_matching_seqs[p] += 1;
            }
        }
    }
}

/// Defines the states of the finite state machine used in
/// s_PSIPurgeSimilarAlignments. Successor to posit.c's POS_COUNTING and
/// POS_RESTING
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum _EPSIPurgeFsmState {
    eCounting,
    eResting,
}
use _EPSIPurgeFsmState::*;

/// Auxiliary structure to maintain information about two aligned regions
/// between the query and a subject sequence. It is used to store the data
/// manipulated by the finite state machine used in s_PSIPurgeSimilarAlignments.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct _PSIAlignmentTraits {
    /// starting offset of alignment w.r.t. query
    pub start: u32,
    /// length of alignment not including Xs
    pub effective_length: u32,
    /// number of X residues in alignment
    pub n_x_residues: u32,
    /// number of identical residues in alignment
    pub n_identical: u32,
}

/// Resets the traits structure to restart finite state machine
/// @param traits structure to reset [in|out]
/// @param position position in the multiple sequence alignment to which the
/// traits structure is initialized [in]
#[inline]
pub fn _psi_reset_alignment_traits(traits: &mut _PSIAlignmentTraits, position: u32) {
    *traits = _PSIAlignmentTraits { start: position, ..Default::default() };
}

/// Handles neither is aligned event FIXME: document better
#[inline]
pub fn _handle_neither_aligned(
    traits: &mut _PSIAlignmentTraits,
    state: &mut _EPSIPurgeFsmState,
    msa: &mut _PSIPackedMsa,
    seq_index: u32,
    max_percent_identity: f64,
) {
    match *state {
        eCounting => {
            /* Purge aligned region if max_percent_identity is exceeded */
            if traits.effective_length > 0 {
                let percent_identity: f64 = traits.n_identical as f64 / traits.effective_length as f64;
                if percent_identity >= max_percent_identity {
                    let align_stop: u32 = traits.start + traits.effective_length + traits.n_x_residues;
                    let rv: i32 = _psi_purge_aligned_region(msa, seq_index, traits.start, align_stop);
                    debug_assert!(rv == PSI_SUCCESS);
                }
            }

            *state = eResting;
        }
        eResting => { /* No-op */ }
    }
}

/// Handle event when both positions are aligned, using the same residue, but
/// this residue is not X
#[inline]
pub fn _handle_both_aligned_same_residue_no_x(traits: &mut _PSIAlignmentTraits, state: &mut _EPSIPurgeFsmState) {
    match *state {
        eCounting => traits.n_identical += 1,
        eResting => { /* No-op */ }
    }
}

/// Handle the event when either position is aligned and either is X
#[inline]
pub fn _handle_either_aligned_either_x(traits: &mut _PSIAlignmentTraits, state: &mut _EPSIPurgeFsmState) {
    match *state {
        eCounting => traits.n_x_residues += 1,
        eResting => { /* No-op */ }
    }
}

/// Handle the event when either position is aligned and neither is X
#[inline]
pub fn _handle_either_aligned_neither_x(traits: &mut _PSIAlignmentTraits, state: &mut _EPSIPurgeFsmState, position: u32) {
    match *state {
        eCounting => traits.effective_length += 1,
        eResting => {
            _psi_reset_alignment_traits(traits, position);
            traits.effective_length = 1; /* count this residue */
            *state = eCounting;
        }
    }
}

pub fn s_psi_purge_similar_alignments(
    msa: &mut _PSIPackedMsa,
    seq_index1: u32,
    seq_index2: u32,
    max_percent_identity: f64,
) {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut state: _EPSIPurgeFsmState = eCounting; /* initial state of the fsm */
    let mut traits = _PSIAlignmentTraits::default();

    /* Nothing to do if sequences are the same or not selected for further
    processing */
    if seq_index1 == seq_index2
        || !msa.use_sequence[seq_index1 as usize]
        || !msa.use_sequence[seq_index2 as usize]
    {
        return;
    }

    _psi_reset_alignment_traits(&mut traits, 0);

    /* Examine each position of the aligned sequences and use the fsm to
     * determine if a region of the alignment should be purged */
    for p in 0..msa.dimensions.query_length {
        let seq1 = msa.data.at(seq_index1 as usize, p as usize);
        let seq2 = msa.data.at(seq_index2 as usize, p as usize);
        /* Indicates if the position in seq_index1 currently being examined is
         * aligned. In the special case for seq_index1 == kQueryIndex, this
         * variable is set to FALSE to force the other sequence's position to
         * be used to proceed with processing. */
        let k_pos1_aligned = seq_index1 != kQueryIndex && seq1.is_aligned();
        /* Indicates if the position in seq_index2 currently being examined is
         * aligned. */
        let k_pos2_aligned = seq2.is_aligned();

        /* Look for events interesting to the finite state machine */
        /* if neither position is aligned */
        if !k_pos1_aligned && !k_pos2_aligned {
            _handle_neither_aligned(&mut traits, &mut state, msa, seq_index2, max_percent_identity);
        } else {
            /* Define vars for events interesting to the finite state machine */
            let neither_is_x = seq1.letter() != k_x_residue && seq2.letter() != k_x_residue;

            /* Either one of the is aligned*/
            if neither_is_x {
                _handle_either_aligned_neither_x(&mut traits, &mut state, p);
            } else {
                /* either is X */
                _handle_either_aligned_either_x(&mut traits, &mut state);
            }

            if neither_is_x && (k_pos2_aligned && seq1.is_aligned()) && seq1.letter() == seq2.letter() {
                _handle_both_aligned_same_residue_no_x(&mut traits, &mut state);
            }
        }
    }
    _handle_neither_aligned(&mut traits, &mut state, msa, seq_index2, max_percent_identity);
}

/// posComputeExtents in posit.c
pub fn _psi_compute_alignment_blocks(msa: &mut _PSIMsa, aligned_blocks: &mut _PSIAlignedBlock) -> i32 {
    /* no need to compute extents for query sequence */
    for s in kQueryIndex + 1..msa.dimensions.num_seqs + 1 {
        _psi_get_left_extents(msa, s);
        _psi_get_right_extents(msa, s);
        _psi_compute_position_extents(msa, s, aligned_blocks);
    }

    _psi_compute_aligned_region_lengths(msa, aligned_blocks);

    PSI_SUCCESS
}

pub fn _psi_get_left_extents(msa: &mut _PSIMsa, seq_index: u32) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let sequence_position = &mut msa.cell[seq_index as usize];

    if sequence_position[0].is_aligned() && sequence_position[0].letter() != k_gap_residue {
        sequence_position[0].extents.left = 0;
    }

    for curr in 1..sequence_position.len() {
        let prev = sequence_position[curr - 1];
        let position = &mut sequence_position[curr];
        if position.is_aligned() {
            position.extents.left = if prev.is_aligned() { prev.extents.left } else { curr as i32 };
        }
    }
}

pub fn _psi_get_right_extents(msa: &mut _PSIMsa, seq_index: u32) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let sequence_position = &mut msa.cell[seq_index as usize];
    let last = sequence_position.len() - 1;

    if sequence_position[last].is_aligned() && sequence_position[last].letter() != k_gap_residue {
        sequence_position[last].extents.right = last as i32;
    }

    for curr in (0..last).rev() {
        let next = sequence_position[curr + 1];
        let position = &mut sequence_position[curr];
        if position.is_aligned() {
            position.extents.right = if next.is_aligned() { next.extents.right } else { curr as i32 };
        }
    }
}

pub fn _psi_compute_position_extents(msa: &_PSIMsa, seq_index: u32, aligned_blocks: &mut _PSIAlignedBlock) {
    for (extent, position) in aligned_blocks.pos_extnt.iter_mut().zip(&msa.cell[seq_index as usize]) {
        if position.is_aligned() {
            extent.left = MAX(extent.left, position.extents.left);
            extent.right = MIN(extent.right, position.extents.right);
        }
    }
}

pub fn _psi_compute_aligned_region_lengths(msa: &_PSIMsa, aligned_blocks: &mut _PSIAlignedBlock) {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];

    let _PSIAlignedBlock { pos_extnt, size } = aligned_blocks;
    for (size, extent) in size.iter_mut().zip(&*pos_extnt) {
        *size = (extent.right - extent.left + 1) as u32;
        /* Sanity check: if aligned_blocks->pos_extnt[i].{right,left} was
        not modified after initialization, this assertion will fail
        N.B.: This is allowed in the old code, i.e.: the size field will be
        query_length + 2, because of this the assertion below was removed.
        ASSERT(aligned_blocks->size[i] <= msa->dimensions->query_length);
        */
    }

    /* Do not include X's in aligned region lengths */
    for i in 0..msa.query.len() {
        if msa.query[i] == k_x_residue {
            for idx in 0..i {
                if pos_extnt[idx].right as u32 >= i as u32 && msa.query[idx] != k_x_residue {
                    size[idx] = size[idx].wrapping_sub(1);
                }
            }
            for idx in (i + 1..msa.query.len()).rev() {
                if (pos_extnt[idx].left as u32) <= i as u32 && msa.query[idx] != k_x_residue {
                    size[idx] = size[idx].wrapping_sub(1);
                }
            }
        }
    }
}

/// Needs the _PSIAlignedBlock structure calculated in previous stage as well
/// as PSIAlignmentData structure
pub fn _psi_compute_sequence_weights(
    msa: &_PSIMsa,
    aligned_blocks: &_PSIAlignedBlock,
    nsg_compatibility_mode: Boolean,
    seq_weights: &mut _PSISequenceWeights,
) -> i32 {
    /* list of indices of sequences
    which participate in an
    aligned position */
    let mut aligned_seqs: SDynamicUint4Array = vec![];
    /* list of indices of
    sequences for the previous position in
    the query (i.e.: column in MSA). */
    let mut prev_pos_aligned_seqs: SDynamicUint4Array = vec![];
    let mut retval: i32; /* return value */
    let k_expected_num_matching_seqs: u32 = if nsg_compatibility_mode != 0 { 0 } else { 1 };
    let mut last_calc_pos: u32;

    for pos in 0..msa.dimensions.query_length {
        /* ignore positions of no interest */
        if aligned_blocks.size[pos as usize] == 0
            || msa.num_matching_seqs[pos as usize] <= k_expected_num_matching_seqs
        {
            continue;
        }

        prev_pos_aligned_seqs.clone_from(&aligned_seqs);
        _psi_get_aligned_sequences_for_position(msa, pos, &mut aligned_seqs);
        debug_assert!(msa.num_matching_seqs[pos as usize] == aligned_seqs.len() as u32);
        if aligned_seqs.len() as u32 <= k_expected_num_matching_seqs {
            continue;
        }
        last_calc_pos = pos;

        if last_calc_pos != pos.wrapping_sub(1) || aligned_seqs != prev_pos_aligned_seqs {
            seq_weights.norm_seq_weights.fill(0.0);
            seq_weights.row_sigma.fill(0.0);

            _psi_calculate_normalized_sequence_weights(msa, aligned_blocks, pos, &aligned_seqs, seq_weights);
        } else {
            seq_weights.sigma[pos as usize] = seq_weights.sigma[pos as usize - 1];
            seq_weights.pos_distinct_distrib.copy_row(pos as usize - 1, pos as usize);
            /* seq_weights->norm_seq_weights are unchanged from the previous
             * iteration, leaving them ready to be used in
             * _PSICalculateMatchWeights */
        }
        seq_weights.pos_num_participating[pos as usize] = aligned_seqs.len() as i32;

        /* Uses seq_weights->norm_seq_weights to populate match_weights */
        _psi_calculate_match_weights(msa, pos, &aligned_seqs, seq_weights);
    }

    /* Check that the sequence weights add up to 1 in each column */
    retval = _psi_check_sequence_weights(msa, seq_weights, nsg_compatibility_mode);
    if retval != PSI_SUCCESS {
        return retval;
    }
    _psi_spread_gap_weights(msa, seq_weights, nsg_compatibility_mode);
    retval = _psi_check_sequence_weights(msa, seq_weights, nsg_compatibility_mode);

    /* Return seq_weights->match_weigths, should free others? FIXME: need to
     * keep sequence weights for diagnostics for structure group */
    retval
}

/// Main function to calculate CD weights and combine weighted residue counts
/// from matched CDs
/// @param cd_msa multiple alignment of conserved domains data structure [in]
/// @param sbp BLAST score block [in]
/// @param options CDD-related options [in]
/// @param seq_weights data structure with CD frequencies [out]
pub fn _psi_compute_frequencies_from_c_ds(
    cd_msa: &PSICdMsa,
    sbp: &BlastScoreBlk,
    _options: &PSIBlastOptions,
    seq_weights: &mut _PSISequenceWeights,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];

    /* quit of no CDs aligned to the query */
    if cd_msa.dimensions.num_seqs == 0 {
        return PSI_SUCCESS;
    }

    let mut sum_weights: Vec<f64> = vec![0.0; sbp.alphabet_size as usize];

    /* for each position in query */
    for (pos, &query_residue) in cd_msa.query.iter().enumerate() {
        let mut total_observations: f64 = 0.0; /* total number of observations */

        sum_weights.fill(0.0);

        /* for each matching CD */
        for msa_index in 0..cd_msa.dimensions.num_seqs as usize {
            /* disregard CDs not alined to this position */
            let cell = cd_msa.msa.at(msa_index, pos);
            if cell.is_aligned == 0 {
                continue;
            }
            let data = cell.data.expect("_PSIValidateCdMSA checked it");

            /* add number of independent observations */
            total_observations += data.iobsr;

            /* for each residue add weighted residue counts weighted by
            number of independent observations for the CD */
            for (sum_weight, wfreq) in sum_weights.iter_mut().zip(data.wfreqs) {
                *sum_weight += wfreq * data.iobsr;
            }
        }

        /* Include query residue unless it is already observed in a matching
        domain */
        if total_observations > 0.0
            && query_residue != k_x_residue
            && sum_weights[query_residue as usize] == 0.0
        {
            sum_weights[query_residue as usize] = 1.0;
            total_observations += 1.0;
        }

        /* normalize the summed weighted counts */
        if total_observations > 0.0 {
            let mut sum: f64 = 0.0;
            for (match_weight, sum_weight) in seq_weights.match_weights[pos].iter_mut().zip(&sum_weights) {
                *match_weight = sum_weight / total_observations;
                sum += *match_weight;
            }
            debug_assert!((sum - 1.0).abs() < 1e-5);
        }

        /* the procedure that estimates frequency ratios (and adds pseudo
        counts) was developed for estimation of the effective number of
        independent observations from the 2009 paper, where 400 is the
        maximum estimate */
        seq_weights.independent_observations[pos] = MIN(400.0, total_observations);
    }

    PSI_SUCCESS
}

pub fn _psi_calculate_normalized_sequence_weights(
    msa: &_PSIMsa,
    aligned_blocks: &_PSIAlignedBlock,
    position: u32,
    aligned_seqs: &[u32],
    seq_weights: &mut _PSISequenceWeights,
) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    /* extent of the aligned block for requested position */
    let extent = aligned_blocks.pos_extnt[position as usize];

    /* This flag will be true if more than one different type of residue is
     * found in a column in the extent of the alignment that corresponds to
     * the position being examined. (replaces Sigma in old code) */
    let mut distinct_residues_found = false;

    /* Number of different characters occurring in matches within a
     * multi-alignment block including identical columns (replaces
     * intervalSigma in old code)
     * FIXME: alternate description
     * number of distinct residues in all columns in the extent of the
     * alignment corresponding to a position
     */
    let mut sigma: u32 = 0;

    debug_assert!(!aligned_seqs.is_empty());

    for i in extent.left as u32 as usize..=extent.right as u32 as usize {
        /* Keeps track of how many occurrences of each residue are found in a
         * column of the alignment extent corresponding to a query position;
         * there is an element for each value of the 7 bits of a letter */
        let mut residue_counts_for_column: [u32; 128] = [0; 128];

        /* number of distinct residues found in a column of the alignment
         * extent correspoding to a query position */
        let mut num_distinct_residues_for_column: u32 = 0;
        let mut num_local_std_letters: u32 = 0;

        /* Count number of residues in column i of the alignment extent
         * corresponding to position */
        for &k_seq_idx in aligned_seqs {
            let k_residue: u8 = msa.cell.at(k_seq_idx as usize, i).letter();

            if residue_counts_for_column[k_residue as usize] == 0 {
                num_distinct_residues_for_column += 1;
                if k_residue != k_gap_residue && k_residue != k_x_residue {
                    num_local_std_letters += 1;
                }
            }
            residue_counts_for_column[k_residue as usize] += 1;
        }

        sigma += num_distinct_residues_for_column;
        num_local_std_letters = MIN(num_local_std_letters, EFFECTIVE_ALPHABET as u32);
        seq_weights.pos_distinct_distrib[position as usize][num_local_std_letters as usize] += 1;
        if num_distinct_residues_for_column > 1 {
            /* num_distinct_residues_for_column == 1 means that all residues in
             * that column of the alignment extent are the same residue */
            distinct_residues_found = true;
        }

        /* Calculate row_sigma, an intermediate value to calculate the
         * normalized sequence weights */
        for &seq_idx in aligned_seqs {
            let residue: u8 = msa.cell.at(seq_idx as usize, i).letter();

            /* This is a modified version of the Henikoff's idea in
             * "Position-based sequence weights" paper. The modification
             * consists in using the alignment extents. */
            seq_weights.row_sigma[seq_idx as usize] +=
                1.0 / (residue_counts_for_column[residue as usize] * num_distinct_residues_for_column) as f64;
        }
    }

    /* Save sigma for this position */
    seq_weights.sigma[position as usize] = sigma as f64;

    if distinct_residues_found {
        let mut weight_sum: f64 = 0.0;

        for &seq_idx in aligned_seqs {
            seq_weights.norm_seq_weights[seq_idx as usize] =
                seq_weights.row_sigma[seq_idx as usize] / (extent.right - extent.left + 1) as f64;
            weight_sum += seq_weights.norm_seq_weights[seq_idx as usize];
        }

        /* Normalize */
        for &seq_idx in aligned_seqs {
            seq_weights.norm_seq_weights[seq_idx as usize] /= weight_sum;
        }
    } else {
        /* All residues in the extent of this position's alignment are the same
         * residue, therefore we distribute the sequence weight equally among
         * all participating sequences */
        for &seq_idx in aligned_seqs {
            seq_weights.norm_seq_weights[seq_idx as usize] = 1.0 / aligned_seqs.len() as f64;
        }
    }
}

pub fn _psi_calculate_match_weights(
    msa: &_PSIMsa,
    position: u32,
    aligned_seqs: &[u32],
    seq_weights: &mut _PSISequenceWeights,
) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    debug_assert!(!aligned_seqs.is_empty());

    for &seq_idx in aligned_seqs {
        let residue: u8 = msa.cell.at(seq_idx as usize, position as usize).letter();
        let norm_seq_weight = seq_weights.norm_seq_weights[seq_idx as usize];

        seq_weights.match_weights[position as usize][residue as usize] += norm_seq_weight;

        /* Collected for diagnostics information, not used elsewhere */
        if residue != k_gap_residue {
            seq_weights.gapless_column_weights[position as usize] += norm_seq_weight;
        }
    }
}

pub fn _psi_get_aligned_sequences_for_position(
    msa: &_PSIMsa,
    position: u32,
    aligned_sequences: &mut SDynamicUint4Array,
) {
    aligned_sequences.clear(); /* reset the array */
    aligned_sequences
        .extend((0..msa.dimensions.num_seqs + 1).filter(|&i| msa.cell.at(i as usize, position as usize).is_aligned()));
}

pub fn _psi_spread_gap_weights(
    msa: &_PSIMsa,
    seq_weights: &mut _PSISequenceWeights,
    nsg_compatibility_mode: Boolean,
) {
    let k_gap_residue: usize = AMINOACID_TO_NCBISTDAA[b'-' as usize] as usize;
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let k_expected_num_matching_seqs: u32 = if nsg_compatibility_mode != 0 { 0 } else { 1 };

    for pos in 0..msa.dimensions.query_length as usize {
        if msa.num_matching_seqs[pos] <= k_expected_num_matching_seqs
            || msa.cell.at(kQueryIndex as usize, pos).letter() == k_x_residue
        {
            continue;
        }

        /* Disperse method of spreading the gap weights */
        let match_weights = &mut seq_weights.match_weights[pos];
        for res in 0..msa.alphabet_size as usize {
            if seq_weights.std_prob[res] > kEpsilon {
                match_weights[res] += match_weights[k_gap_residue] * seq_weights.std_prob[res];
            }
        }
        match_weights[k_gap_residue] = 0.0;
    }
}

/// The following define enables/disables the _PSICheckSequenceWeights
/// function's abort statement in the case when the sequence weights are not
/// being checked. When this is enabled, abort() will be invoked if none of the
/// sequence weights are checked to be in the proper range. The C toolkit code
/// silently ignores this situation, so it's implemented that way here for
/// backwards compatibility.
pub const SEQUENCE_WEIGHTS_CHECK__ABORT_ON_FAILURE: i32 = 0;

/// Verifies that each column of the match_weights field in the seq_weights
/// structure adds up to 1.
pub fn _psi_check_sequence_weights(
    msa: &_PSIMsa,
    seq_weights: &_PSISequenceWeights,
    nsg_compatibility_mode: Boolean,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let k_expected_num_matching_seqs: u32 = if nsg_compatibility_mode != 0 { 0 } else { 1 };

    for pos in 0..msa.dimensions.query_length as usize {
        let mut running_total: f64 = 0.0;

        if msa.num_matching_seqs[pos] <= k_expected_num_matching_seqs
            || msa.cell.at(kQueryIndex as usize, pos).letter() == k_x_residue
        {
            /* N.B.: the following statement allows for the sequence weights to
             * go unchecked. To allow more strict checking, enable the
             * SEQUENCE_WEIGHTS_CHECK__ABORT_ON_FAILURE #define above */
            continue;
        }

        for match_weight in &seq_weights.match_weights[pos] {
            running_total += match_weight;
        }

        if running_total < 0.99 || running_total > 1.01 {
            return PSIERR_BADSEQWEIGHTS;
        }
    }
    /* This condition should never happen because it means that no sequences
     * were selected to calculate the sequence weights! */
    /* old code didn't check for this... */
    PSI_SUCCESS
}

/// max number of independent observation for pseudocount calculation
pub const MAX_IND_OBSERVATIONS: i32 = 400;

/// effective infinity
pub const PSEUDO_MAX: i32 = 1000000;

/// Compute residue frequencies stage of PSSM creation
///
/// # Safety
/// The matrix of `sbp` and its name have to be set.
pub unsafe fn _psi_compute_freq_ratios(
    msa: &_PSIMsa,
    seq_weights: &mut _PSISequenceWeights,
    sbp: &BlastScoreBlk,
    aligned_blocks: &_PSIAlignedBlock,
    pseudo_count: i32,
    nsg_compatibility_mode: Boolean,
    internal_pssm: &mut _PSIInternalPssmData,
) -> i32 {
    /* Subscripts are indicated as follows: N_i, where i is a subscript of N */
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    /*arbitrary constant to use for columns with
    zero observations in actual data (ZERO_OBS_PSEUDO in posit.c) */
    let k_zero_obs_pseudo: f64 = 30.0;
    let mut expno = [0.0; (MAX_IND_OBSERVATIONS + 1) as usize]; /*table of expectations*/
    let matrix_name = sbp.name.as_deref().unwrap();
    let matrix = sbp.matrix_rows();

    debug_assert!(sbp.alphabet_size as u32 == msa.alphabet_size);

    /* matrix-specific frequency ratios; the original goes on without them */
    let (Some(background_probabilities), Some(freq_ratios)) =
        (blast_get_matrix_background_freq(matrix_name), _psi_matrix_frequency_ratios_new(matrix_name))
    else {
        return PSIERR_NOFREQRATIOS;
    };

    s_initialize_exp_num_observations(&mut expno, background_probabilities);

    for p in 0..msa.dimensions.query_length as usize {
        let mut column_counts: f64 = 0.0; /*column-specific pseudocounts*/
        let mut observations: f64 = 0.0;
        let pseudo_weight: f64; /*multiplier for pseudocounts term*/
        let query_is_x = msa.cell.at(kQueryIndex as usize, p).letter() == k_x_residue;
        if !query_is_x {
            observations =
                s_effective_observations(aligned_blocks, seq_weights, p as i32, msa.dimensions.query_length as i32, &expno);

            // this is done so that effective observations can be reported in
            // diagnostics
            seq_weights.independent_observations[p] = observations;

            if 0 == pseudo_count {
                column_counts = s_column_specific_pseudocounts(seq_weights, p as i32, background_probabilities, observations);
            } else {
                column_counts = pseudo_count as f64;
            }
        }
        if column_counts >= PSEUDO_MAX as f64 {
            pseudo_weight = k_zero_obs_pseudo;
            observations = 0.0;
        } else {
            pseudo_weight = column_counts;
        }

        let match_weights = &seq_weights.match_weights[p];
        let ratios = &mut internal_pssm.freq_ratios[p];
        for r in 0..msa.alphabet_size as usize {
            /* If there is an 'X' in the query sequence at position p
            or the standard probability of residue r is close to 0 */
            if query_is_x || seq_weights.std_prob[r] <= kEpsilon {
                ratios[r] = 0.0;
            } else {
                /* beta( Sum_j(f_j r_ij) ) in formula 2 */
                let mut pseudo: f64 = 0.0;
                /* Renamed to match the formula in the paper */
                let k_beta: f64 = pseudo_weight;

                /* so that it can be saved in diagnostics */
                internal_pssm.pseudocounts[p] = k_beta;

                /* As specified in 2001 paper, underlying matrix frequency
                ratios are used here */
                for ((score, match_weight), ratio) in matrix[r].iter().zip(match_weights).zip(&freq_ratios.data[r]) {
                    if *score != BLAST_SCORE_MIN {
                        pseudo += match_weight * ratio;
                    }
                }
                pseudo *= k_beta;

                let numerator: f64 = observations * match_weights[r] / seq_weights.std_prob[r] + pseudo;

                let denominator: f64 = observations + k_beta;

                if nsg_compatibility_mode != 0 && denominator == 0.0 {
                    return PSIERR_UNKNOWN;
                } else {
                    debug_assert!(denominator != 0.0);
                }
                let q_over_p_estimate: f64 = numerator / denominator;

                /* Note artificial multiplication by standard probability
                 * to normalize */
                ratios[r] = q_over_p_estimate * seq_weights.std_prob[r];
            }
        }
    }

    PSI_SUCCESS
}

/// Main function to compute CD-based PSSM's frequency ratios
/// @param cd_msa multiple alignment of CDs [in]
/// @param seq_weights contains weighted residue frequencies and effective number
/// of observations [in]
/// @param sbp initialized score block data structure [in]
/// @param pseudo_count pseudo count constant [in]
/// @param internal_pssm PSSM [out]
/// @return status
///
/// # Safety
/// The matrix of `sbp` and its name have to be set.
pub unsafe fn _psi_compute_freq_ratios_from_c_ds(
    cd_msa: &PSICdMsa,
    seq_weights: &_PSISequenceWeights,
    sbp: &BlastScoreBlk,
    pseudo_count: i32,
    internal_pssm: &mut _PSIInternalPssmData,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    /*arbitrary constant to use for columns with
    zero observations in actual data (ZERO_OBS_PSEUDO in posit.c) */
    let k_zero_obs_pseudo: f64 = 30.0;
    let matrix_name = sbp.name.as_deref().unwrap();
    let matrix = sbp.matrix_rows();

    if pseudo_count < 0 {
        return PSIERR_BADPARAM;
    }

    /* matrix-specific frequency ratios */
    let Some(freq_ratios) = _psi_matrix_frequency_ratios_new(matrix_name) else {
        return PSIERR_OUTOFMEM;
    };

    let Some(background_probabilities) = blast_get_matrix_background_freq(matrix_name) else {
        return PSIERR_OUTOFMEM;
    };

    for (p, &query_residue) in cd_msa.query.iter().enumerate() {
        let mut column_counts: f64 = 0.0; /*column-specific pseudocounts*/
        let mut observations: f64 = 0.0;
        let pseudo_weight: f64; /*multiplier for pseudocounts term*/

        if query_residue != k_x_residue {
            /* observations will be used as alpha in equation 2 in the 2001
            paper */
            observations = MAX(0.0, seq_weights.independent_observations[p] - 1.0);

            if 0 == pseudo_count {
                column_counts = s_column_specific_pseudocounts(seq_weights, p as i32, background_probabilities, observations);
            } else {
                column_counts = pseudo_count as f64;
            }
        }

        if column_counts >= PSEUDO_MAX as f64 {
            pseudo_weight = k_zero_obs_pseudo;
            observations = 0.0;
        } else {
            pseudo_weight = column_counts;
        }

        let match_weights = &seq_weights.match_weights[p];
        let ratios = &mut internal_pssm.freq_ratios[p];
        for r in 0..sbp.alphabet_size as usize {
            /* If there is an 'X' in the query sequence at position p
            or the standard probability of residue r is close to 0 */
            if query_residue == k_x_residue || seq_weights.std_prob[r] <= kEpsilon {
                ratios[r] = 0.0;
            } else {
                /* beta( Sum_j(f_j r_ij) ) in formula 2 */
                let mut pseudo: f64 = 0.0;
                /* Renamed to match the formula in the paper */
                let k_beta: f64 = pseudo_weight;

                /* As specified in 2001 paper, underlying matrix frequency
                ratios are used here */
                for ((score, match_weight), ratio) in matrix[r].iter().zip(match_weights).zip(&freq_ratios.data[r]) {
                    if *score != BLAST_SCORE_MIN {
                        pseudo += match_weight * ratio;
                    }
                }
                pseudo *= k_beta;

                let numerator: f64 = observations * match_weights[r] / seq_weights.std_prob[r] + pseudo;

                let denominator: f64 = observations + k_beta;

                debug_assert!(denominator != 0.0);

                let q_over_p_estimate: f64 = numerator / denominator;

                /* Note artificial multiplication by standard probability
                 * to normalize */
                ratios[r] = q_over_p_estimate * seq_weights.std_prob[r];
            }
        }
    }

    PSI_SUCCESS
}

/// port of posInitializeInformation
pub fn _psi_calculate_information_content_from_score_matrix(
    score_mat: &[&[i32]],
    std_prob: &[f64; BLASTAA_SIZE as usize],
    query: &[u8],
    lambda: f64,
) -> Vec<f64> {
    query
        .iter()
        .map(|&residue| {
            let mut info_sum: f64 = 0.0;

            for (&score, &std_prob) in score_mat[residue as usize].iter().zip(std_prob) {
                if std_prob > kEpsilon {
                    let exponent: f64 = exp(score as f64 * lambda);
                    let tmp: f64 = std_prob * exponent;
                    info_sum += tmp * log(tmp / std_prob) / NCBIMATH_LN2;
                }
            }
            info_sum
        })
        .collect()
}

/// Calculates the information content from the residue frequencies calculated
/// in stage 5 of the PSSM creation algorithm
/// Corresponds to posit.c:posFreqsToInformation
/// @sa _PSIComputeFreqRatios: stage 5
/// @param freq_ratios matrix of frequency ratios (dimensions: query_length x
/// alphabet_sz) (const) [in]
/// @param std_prob standard residue probabilities [in]
/// @param query_length length of the query [in]
/// @param alphabet_sz length of the alphabet used by the query [in]
/// @return array of length query_length containing the information content per
/// query position
pub fn _psi_calculate_information_content_from_freq_ratios(
    freq_ratios: &Nlm_DenseMatrix<f64>,
    std_prob: &[f64; BLASTAA_SIZE as usize],
    query_length: u32,
    alphabet_sz: u32,
) -> Vec<f64> {
    (0..query_length as usize)
        .map(|p| {
            let mut info_sum: f64 = 0.0;

            for (&freq_ratio, &std_prob) in freq_ratios[p][..alphabet_sz as usize].iter().zip(std_prob) {
                if std_prob > kEpsilon {
                    /* Division compensates for multiplication in
                     * _PSIComputeFreqRatios */
                    let q_over_p_estimate: f64 = freq_ratio / std_prob;
                    if q_over_p_estimate > kEpsilon {
                        info_sum += freq_ratio * log(q_over_p_estimate) / NCBIMATH_LN2;
                    }
                }
            }
            info_sum
        })
        .collect()
}

/// FIXME: Answer questions
/// FIXME: need ideal_labmda, regular scoring matrix, length of query
/// port of posFreqsToMatrix
///
/// # Safety
/// The matrix of `sbp`, its name and the ideal parameters have to be set.
pub unsafe fn _psi_convert_freq_ratios_to_pssm(
    internal_pssm: &mut _PSIInternalPssmData,
    query: &[u8],
    sbp: &BlastScoreBlk,
    std_probs: &[f64; BLASTAA_SIZE as usize],
) -> i32 {
    let k_x_residue: usize = AMINOACID_TO_NCBISTDAA[b'X' as usize] as usize;
    let k_star_residue: usize = AMINOACID_TO_NCBISTDAA[b'*' as usize] as usize;
    let matrix = sbp.matrix_rows();

    let ideal_lambda: f64 = (*sbp.kbp_ideal).lambda;
    /* only needed when there are not
    residue frequencies for a given
    column */
    let freq_ratios = _psi_matrix_frequency_ratios_new(sbp.name.as_deref().unwrap());

    /* Each column is a position in the query */
    for i in 0..internal_pssm.ncols as usize {
        /* True if all frequencies in column i are zero */
        let mut is_unaligned_column = true;
        let k_residue = query[i] as usize;
        let scaled_pssm = &mut internal_pssm.scaled_pssm[i];

        for j in 0..sbp.alphabet_size as usize {
            let mut q_over_p_estimate: f64 = 0.0;

            /* Division compensates for multiplication in
             * _PSIComputeFreqRatios */
            if std_probs[j] > kEpsilon {
                q_over_p_estimate = internal_pssm.freq_ratios[i][j] / std_probs[j];
            }

            if is_unaligned_column && q_over_p_estimate != 0.0 {
                is_unaligned_column = false;
            }

            /* Populate scaled matrix */
            if q_over_p_estimate == 0.0 || std_probs[j] < kEpsilon {
                scaled_pssm[j] = BLAST_SCORE_MIN;
            } else {
                let tmp: f64 = log(q_over_p_estimate) / ideal_lambda;
                scaled_pssm[j] = blast_nint(kPSIScaleFactor as f64 * tmp) as i32;
            }

            if (j == k_x_residue || j == k_star_residue) && matrix[k_residue][k_x_residue] != BLAST_SCORE_MIN {
                scaled_pssm[j] = matrix[k_residue][j] * kPSIScaleFactor;
            }
        }

        if is_unaligned_column {
            let Some(freq_ratios) = &freq_ratios else {
                return PSIERR_NOFREQRATIOS;
            };
            for j in 0..sbp.alphabet_size as usize {
                internal_pssm.pssm[i][j] = matrix[k_residue][j];

                if freq_ratios.data[k_residue][j] != 0.0 {
                    let tmp: f64 = (kPSIScaleFactor * freq_ratios.bit_scale_factor) as f64
                        * log(freq_ratios.data[k_residue][j])
                        / NCBIMATH_LN2;

                    scaled_pssm[j] = blast_nint(tmp) as i32;
                } else {
                    scaled_pssm[j] = BLAST_SCORE_MIN;
                }
            }
        }
    }

    PSI_SUCCESS
}

/// False if a parameter that _psi_update_lambda_k() reads isn't there
///
/// # Safety
/// The arrays of Karlin-Altschul parameters of `sbp` have to be set, with null pointers for those that are missing.
unsafe fn s_has_karlin_blks(sbp: &BlastScoreBlk) -> bool {
    !sbp.kbp_ideal.is_null() && [sbp.kbp_psi, sbp.kbp_gap_std, sbp.kbp_gap_psi].iter().all(|kbp| !kbp.is_null() && !(**kbp).is_null())
}

/// FIXME: change so that only lambda is calculated inside the loop that scales
/// the matrix and kappa is calculated before returning from this function.
/// Scaling factor should be optional argument to accomodate kappa.c's needs?
///
/// # Safety
/// The Karlin-Altschul parameters of `sbp` for PSI-BLAST, and the ideal ones, have to be set.
pub unsafe fn _psi_scale_matrix(
    query: &[u8],
    std_probs: &[f64; BLASTAA_SIZE as usize],
    internal_pssm: &mut _PSIInternalPssmData,
    sbp: &mut BlastScoreBlk,
) -> i32 {
    let mut first_time = true;
    let mut factor: f64;
    let mut factor_low: f64 = 1.0;
    let mut factor_high: f64 = 1.0;
    /* Karlin-Altschul parameter calculated
    from scaled matrix*/
    let mut new_lambda: f64;

    let mut too_high = true;

    /* DELTA-BLAST has a null pointer for an empty query. The original doesn't check the parameters, which are missing
    for a query of X only */
    if query.is_empty() || !s_has_karlin_blks(sbp) {
        return PSIERR_BADPARAM;
    }

    debug_assert!(!(*sbp.kbp_psi.add(0)).is_null());
    debug_assert!(!sbp.kbp_ideal.is_null());

    let _PSIInternalPssmData { pssm, scaled_pssm, .. } = internal_pssm;
    /* ideal value of ungapped lambda for
    underlying scoring matrix */
    let ideal_lambda: f64 = (*sbp.kbp_ideal).lambda;

    let mut scale = |factor: f64, sbp: &mut BlastScoreBlk| -> f64 {
        for (score, &scaled) in pssm.data_mut().iter_mut().zip(scaled_pssm.data()) {
            *score = if scaled != BLAST_SCORE_MIN {
                blast_nint(factor * scaled as f64 / kPSIScaleFactor as f64) as i32
            } else {
                BLAST_SCORE_MIN
            };
        }
        // Safety: that of this function
        unsafe {
            _psi_update_lambda_k(pssm, query, std_probs, sbp);
            (**sbp.kbp_psi.add(0)).lambda
        }
    };

    factor = 1.0;
    loop {
        new_lambda = scale(factor, sbp);

        if new_lambda > ideal_lambda {
            if first_time {
                factor_high = 1.0 + kPositScalingPercent;
                factor = factor_high;
                factor_low = 1.0;
                too_high = true;
                first_time = false;
            } else {
                if !too_high {
                    break;
                }
                factor_high += factor_high - 1.0;
                factor = factor_high;
            }
        } else if new_lambda > 0.0 {
            if first_time {
                factor_high = 1.0;
                factor_low = 1.0 - kPositScalingPercent;
                factor = factor_low;
                too_high = false;
                first_time = false;
            } else {
                if too_high {
                    break;
                }
                factor_low += factor_low - 1.0;
                factor = factor_low;
            }
        } else {
            return PSIERR_POSITIVEAVGSCORE;
        }
    }

    /* Binary search for kPositScalingNumIterations times */
    for _ in 0..kPositScalingNumIterations {
        factor = (factor_high + factor_low) / 2.0;

        new_lambda = scale(factor, sbp);

        if new_lambda > ideal_lambda {
            factor_low = factor;
        } else {
            factor_high = factor;
        }
    }

    PSI_SUCCESS
}

/// Provides a similar function to _PSIScaleMatrix but it performs the scaling
/// as IMPALA did, i.e.: allowing the specification of a scaling factor and when
/// calculating the score probabilities, the query length includes 'X' residues.
/// @todo Ideally all scaling code should be refactored so that it is
/// consolidated, eliminating the need for blast_posit.[hc]. Please note that
/// blast_kappa.c's scalePosMatrix also does something very similar.
/// @todo remove std_probs as it's not used
///
/// # Safety
/// The matrix of `sbp`, its name and the Karlin-Altschul parameters have to be set.
pub unsafe fn _impala_scale_matrix(
    query: &[u8],
    _std_probs: &[f64; BLASTAA_SIZE as usize],
    internal_pssm: &mut _PSIInternalPssmData,
    sbp: &mut BlastScoreBlk,
    scaling_factor: f64,
) -> i32 {
    let (ncols, nrows) = (internal_pssm.ncols, internal_pssm.nrows);
    /* the original has no check here, see _psi_scale_matrix() */
    if query.is_empty() || !s_has_karlin_blks(sbp) {
        return PSIERR_BADPARAM;
    }
    let matrix_name = sbp.name.as_deref().unwrap();
    let Some(mut pos_search) = kappa_pos_search_items_new(
        ncols,
        matrix_name,
        &mut internal_pssm.scaled_pssm,
        internal_pssm.freq_ratios.rows(),
    ) else {
        return PSIERR_NOFREQRATIOS;
    };
    let compact_search = kappa_compact_search_items_new(query, sbp);

    let retval: i32 = kappa_impala_scaling(&mut pos_search, &compact_search, scaling_factor, TRUE, sbp);

    /* Overwrite unscaled PSSM with scaled PSSM */
    _psi_copy_matrix_int(&mut internal_pssm.pssm, &internal_pssm.scaled_pssm, ncols, nrows);

    retval
}

/// Calculates the length of the sequence without including any 'X' residues.
/// used in kappa.c
/// @param seq sequence to examine [in]
/// @param length length of the sequence above [in]
/// @return number of non-X residues in the sequence
pub fn _psi_sequence_length_without_x(seq: &[u8]) -> u32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    seq.iter().filter(|&&residue| residue != k_x_residue).count() as u32
}

/// Compute the probabilities for each score in the PSSM.
/// This is only valid for protein sequences.
/// FIXME: Should this be moved to blast_stat.[hc]?
/// used in kappa.c in notposfillSfp()
/// @param pssm PSSM for which to compute the score probabilities [in]
/// @param query query sequence for the PSSM above in ncbistdaa encoding [in]
/// @param query_length length of the query sequence above [in]
/// @param std_probs array containing the standard background residue
/// probabilities [in]
/// @param sbp score block structure initialized for the scoring system used
/// with the query sequence [in]
/// @return structure containing the score frequencies, or NULL in case of error; the caller owns it
pub fn _psi_compute_score_probabilities(
    pssm: &Nlm_DenseMatrix<i32>,
    query: &[u8],
    std_probs: &[f64; BLASTAA_SIZE as usize],
    sbp: &BlastScoreBlk,
) -> *mut Blast_ScoreFreq {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut aa_alphabet: [u8; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize]; /* ncbistdaa alphabet */
    let mut min_score: i32 = BLAST_SCORE_MAX; /* minimum score in pssm */
    let mut max_score: i32 = BLAST_SCORE_MIN; /* maximum score in pssm */

    debug_assert!(sbp.alphabet_code as i32 == BLASTAA_SEQ_CODE);

    // Safety: the size is that of the array
    let alphabet_size = unsafe { blast_get_std_alphabet(sbp.alphabet_code, aa_alphabet.as_mut_ptr(), BLASTAA_SIZE as u32) };
    if alphabet_size <= 0 {
        return null_mut();
    }
    /* number of elements populated
    in array above */
    let aa_alphabet = &aa_alphabet[..alphabet_size as usize];

    let effective_length: u32 = _psi_sequence_length_without_x(query); /* length of query w/o Xs */

    /* the scores of the letters of the alphabet at all positions but Xs */
    let scores = || {
        (query.iter().enumerate())
            .filter(|&(_, &residue)| residue != k_x_residue)
            .flat_map(|(p, _)| {
                let column = &pssm[p];
                aa_alphabet.iter().map(move |&aa| (aa, column[aa as usize]))
            })
            .filter(|&(_, k_score)| k_score > BLAST_SCORE_MIN && k_score < BLAST_SCORE_MAX)
    };

    /* Get the minimum and maximum scores */
    for (_, k_score) in scores() {
        max_score = MAX(k_score, max_score);
        min_score = MIN(k_score, min_score);
    }
    debug_assert!(min_score != INT2_MAX);
    debug_assert!(max_score != INT2_MIN);

    let score_freqs: *mut Blast_ScoreFreq = unsafe { blast_score_freq_new(min_score, max_score) }; /* score frequencies */
    // Safety: the structure is new, and `sprob0` has an element for each score from `min_score` to `max_score`
    let (freqs, sprob) = unsafe {
        let Some(freqs) = score_freqs.as_mut() else {
            return null_mut();
        };
        let sprob = core::slice::from_raw_parts_mut(freqs.sprob0, (max_score - min_score + 1) as usize);
        (freqs, sprob)
    };

    freqs.obs_min = min_score;
    freqs.obs_max = max_score;
    for (aa, k_score) in scores() {
        /* Increment the weight for the score in position p, residue r */
        sprob[(k_score - min_score) as usize] += std_probs[aa as usize] / effective_length as f64;
    }

    debug_assert!(freqs.score_avg == 0.0);
    for (s, sprob) in (min_score..=max_score).zip(sprob) {
        freqs.score_avg += s as f64 * *sprob;
    }

    score_freqs
}

/// Updates the Karlin-Altschul parameters based on the query sequence and
/// PSSM's score frequencies. Port of blastool.c's updateLambdaK
/// @param pssm PSSM [in]
/// @param query query sequence in ncbistdaa encoding [in]
/// @param query_length length of the query sequence above [in]
/// @param std_probs array containing the standard background residue
/// probabilities [in]
/// @param sbp Score block structure where the calculated lambda and K will be
/// returned [in|out]
///
/// # Safety
/// The Karlin-Altschul parameters of `sbp` have to be set.
pub unsafe fn _psi_update_lambda_k(
    pssm: &Nlm_DenseMatrix<i32>,
    query: &[u8],
    std_probs: &[f64; BLASTAA_SIZE as usize],
    sbp: &mut BlastScoreBlk,
) {
    let score_freqs: *mut Blast_ScoreFreq = _psi_compute_score_probabilities(pssm, query, std_probs, sbp);

    /* Calculate lambda and K */
    blast_karlin_blk_ungapped_calc(*sbp.kbp_psi.add(0), score_freqs);

    debug_assert!(!sbp.kbp_ideal.is_null());
    debug_assert!(!(*sbp.kbp_psi.add(0)).is_null());
    debug_assert!(!(*sbp.kbp_gap_std.add(0)).is_null());
    debug_assert!(!(*sbp.kbp_gap_psi.add(0)).is_null());

    let kbp_gap_psi = &mut **sbp.kbp_gap_psi.add(0);
    kbp_gap_psi.k = (**sbp.kbp_psi.add(0)).k * (**sbp.kbp_gap_std.add(0)).k / (*sbp.kbp_ideal).k;
    kbp_gap_psi.log_k = log(kbp_gap_psi.k);

    blast_score_freq_free(score_freqs);
}

/// Check if we still need this sequence
pub fn s_psi_discard_if_unused(msa: &mut _PSIPackedMsa, seq_index: u32) {
    let contains_aligned_regions = msa.data[seq_index as usize].iter().any(|cell| cell.is_aligned());

    if !contains_aligned_regions {
        msa.use_sequence[seq_index as usize] = false;
    }
}

/// Marks the (start, stop] region corresponding to sequence seq_index in
/// alignment so that it is not further considered for PSSM calculation.
/// Note that the query sequence cannot be purged.
/// @param   msa multiple sequence alignment data  [in|out]
/// @param   seq_index index of the sequence of interested in alignment [in]
/// @param   start start of the region to remove [in]
/// @param   stop stop of the region to remove [in]
/// @return  PSIERR_BADPARAM if no alignment is given, or if seq_index or stop
///          are invalid, PSI_SUCCESS otherwise
pub fn _psi_purge_aligned_region(msa: &mut _PSIPackedMsa, seq_index: u32, start: u32, stop: u32) -> i32 {
    if seq_index == 0 || seq_index > msa.dimensions.num_seqs + 1 || stop > msa.dimensions.query_length {
        return PSIERR_BADPARAM;
    }

    msa.data[seq_index as usize][start as usize..stop as usize].fill(_PSIPackedMsaCell::new(0, false));

    s_psi_discard_if_unused(msa, seq_index);

    PSI_SUCCESS
}

/// /
pub fn _psi_save_diagnostics(
    msa: &_PSIMsa,
    aligned_block: &_PSIAlignedBlock,
    seq_weights: &_PSISequenceWeights,
    internal_pssm: &_PSIInternalPssmData,
    diagnostics: &mut PSIDiagnosticsResponse,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let (query_length, alphabet_size) = (diagnostics.query_length, diagnostics.alphabet_size);

    debug_assert!(msa.dimensions.query_length == query_length);

    if let Some(information_content) = &mut diagnostics.information_content {
        *information_content = _psi_calculate_information_content_from_freq_ratios(
            &internal_pssm.freq_ratios,
            &seq_weights.std_prob,
            query_length,
            alphabet_size,
        );
    }

    if let Some(residue_freqs) = &mut diagnostics.residue_freqs {
        residue_freqs.data_mut().copy_from_slice(msa.residue_counts.data());
    }

    if let Some(weighted_residue_freqs) = &mut diagnostics.weighted_residue_freqs {
        weighted_residue_freqs.data_mut().copy_from_slice(seq_weights.match_weights.data());
    }

    if let Some(frequency_ratios) = &mut diagnostics.frequency_ratios {
        frequency_ratios.data_mut().copy_from_slice(internal_pssm.freq_ratios.data());
    }

    if let Some(gapless_column_weights) = &mut diagnostics.gapless_column_weights {
        for (p, weight) in gapless_column_weights.iter_mut().enumerate() {
            if msa.num_matching_seqs[p] > 1 && msa.cell.at(0, p).letter() != k_x_residue {
                *weight = seq_weights.gapless_column_weights[p] / internal_pssm.pseudocounts[p];

                *weight *= seq_weights.sigma[p] / aligned_block.size[p] as f64 - 1.0;
            } else {
                *weight = 0.0;
            }
        }
    }

    if let Some(sigma) = &mut diagnostics.sigma {
        sigma.copy_from_slice(&seq_weights.sigma);
    }

    if let Some(interval_sizes) = &mut diagnostics.interval_sizes {
        interval_sizes.copy_from_slice(&aligned_block.size);
    }

    if let Some(num_matching_seqs) = &mut diagnostics.num_matching_seqs {
        num_matching_seqs.copy_from_slice(&msa.num_matching_seqs);
    }

    if let Some(independent_observations) = &mut diagnostics.independent_observations {
        independent_observations.copy_from_slice(&seq_weights.independent_observations[..query_length as usize]);
    }
    PSI_SUCCESS
}

/// Collects diagnostic information from the process of creating the CDD-based
/// PSSM
/// @param cd_msa multiple alignment of CDs data structure [in]
/// @param seq_weights sequence weights data structure [in]
/// @param internal_pssm structure containing PSSM's frequency ratios [in]
/// @param diagnostics output parameter [out]
/// @return PSI_SUCCESS
pub fn _psi_save_cd_diagnostics(
    cd_msa: &PSICdMsa,
    seq_weights: &_PSISequenceWeights,
    internal_pssm: &_PSIInternalPssmData,
    diagnostics: &mut PSIDiagnosticsResponse,
) -> i32 {
    let (query_length, alphabet_size) = (diagnostics.query_length, diagnostics.alphabet_size);

    debug_assert!(cd_msa.dimensions.query_length == query_length);

    if let Some(information_content) = &mut diagnostics.information_content {
        *information_content = _psi_calculate_information_content_from_freq_ratios(
            &internal_pssm.freq_ratios,
            &seq_weights.std_prob,
            query_length,
            alphabet_size,
        );
    }

    if let Some(weighted_residue_freqs) = &mut diagnostics.weighted_residue_freqs {
        weighted_residue_freqs.data_mut().copy_from_slice(seq_weights.match_weights.data());
    }

    if let Some(frequency_ratios) = &mut diagnostics.frequency_ratios {
        frequency_ratios.data_mut().copy_from_slice(internal_pssm.freq_ratios.data());
    }

    if let Some(independent_observations) = &mut diagnostics.independent_observations {
        independent_observations.copy_from_slice(&seq_weights.independent_observations[..query_length as usize]);
    }
    PSI_SUCCESS
}

/// Reorders in the same manner as returned by Blast_GetMatrixBackgroundFreq
/// this function is a copy of posit.c:fillColumnProbabilities
pub fn s_fill_column_probabilities(
    probabilities: &mut [f64; EFFECTIVE_ALPHABET as usize],
    pos_search: &_PSISequenceWeights,
    column_number: i32,
) {
    /*standard order of letters according to S. Altschul*/
    const CHAR_ORDER: [usize; EFFECTIVE_ALPHABET as usize] = [
        1,  /*A*/
        16, /*R*/
        13, /*N*/
        4,  /*D*/
        3,  /*C*/
        15, /*Q*/
        5,  /*E*/
        7,  /*G*/
        8,  /*H*/
        9,  /*I*/
        11, /*L*/
        10, /*K*/
        12, /*M*/
        6,  /*F*/
        14, /*P*/
        17, /*S*/
        18, /*T*/
        20, /*W*/
        22, /*Y*/
        19, /*V*/
    ];

    let match_weights = &pos_search.match_weights[column_number as usize];
    *probabilities = CHAR_ORDER.map(|c| match_weights[c]);
}

/// adjust the probabilities by assigning observations weight
/// to initialProbabilities and standardWeight to standardProbabilities
/// copy of posit.c:adjustColumnProbabilities
/// @param initialProbabilities starting probabilities [in]
/// @param probabilitiesToReturn return value [out]
/// @param standardWeight small number of pseudocounts to
/// avoid 0 probabilities [in]
/// @param standardProbabilities  background probabilities [in]
/// @param observations expected number of observations [in]
pub fn s_adjust_column_probabilities(
    initial_probabilities: &[f64; EFFECTIVE_ALPHABET as usize],
    probabilities_to_return: &mut [f64; EFFECTIVE_ALPHABET as usize],
    standard_weight: f64,
    standard_probabilities: &[f64; EFFECTIVE_ALPHABET as usize],
    observations: f64,
) {
    let mut intermediate_sums: [f64; EFFECTIVE_ALPHABET as usize] = [0.0; EFFECTIVE_ALPHABET as usize]; /*weighted sums for each letter*/
    let mut overall_sum: f64 = 0.0; /*overall sum of weightedSums*/

    for c in 0..EFFECTIVE_ALPHABET as usize {
        intermediate_sums[c] = initial_probabilities[c] * observations + standard_probabilities[c] * standard_weight;
        overall_sum += intermediate_sums[c];
    }
    *probabilities_to_return = intermediate_sums.map(|sum| sum / overall_sum);
}

/// compute relative entropy of first distribution to second distribution
/// copy of posit.c:computeRelativeEntropy
pub const kPosEpsilon: f64 = 0.0001;

/// compute relative entropy of first distribution to second distribution
/// A copy of posit.c:computeRelativeEntropy
/// @param newDistribution working set [in]
/// @param backgroundProbabilities standard set [in]
pub fn s_compute_relative_entropy(
    new_distribution: &[f64; EFFECTIVE_ALPHABET as usize],
    background_probabilities: &[f64; EFFECTIVE_ALPHABET as usize],
) -> f64 {
    let mut return_value: f64 = 0.0; /*value to return*/

    for (&new, &background) in new_distribution.iter().zip(background_probabilities) {
        if new > kPosEpsilon {
            return_value += new * log(new / background);
        }
    }
    if return_value < kPosEpsilon {
        return_value = kPosEpsilon;
    }
    return_value
}

/// initialize the expected number of observations
/// use background probabilities for this matrix
/// Calculate exp. # of distinct aa's as a function of independent trials
/// copy of posit.c:initializeExpNumObservations
pub fn s_initialize_exp_num_observations(
    expno: &mut [f64; (MAX_IND_OBSERVATIONS + 1) as usize],
    background_probabilities: &[f64; EFFECTIVE_ALPHABET as usize],
) {
    /*20 - this is how many distinct
    amino acids are expected*/
    let mut weighted_sum: f64;

    expno[0] = 0.0;
    for j in 1..MAX_IND_OBSERVATIONS {
        weighted_sum = 0.0;
        for background in background_probabilities {
            weighted_sum += exp(j as f64 * log(1.0 - background));
        }
        expno[j as usize] = EFFECTIVE_ALPHABET as f64 - weighted_sum;
    }
}

/// copy of posit.c:columnSpecificPseudocounts
pub fn s_column_specific_pseudocounts(
    pos_search: &_PSISequenceWeights,
    column_number: i32,
    background_probabilities: &[f64; EFFECTIVE_ALPHABET as usize],
    observations: f64,
) -> f64 {
    let mut column_probabilities_initial: [f64; EFFECTIVE_ALPHABET as usize] = [0.0; EFFECTIVE_ALPHABET as usize];
    let mut column_probabilities_adjusted: [f64; EFFECTIVE_ALPHABET as usize] = [0.0; EFFECTIVE_ALPHABET as usize];
    let relative_entropy: f64; /*relative entropy of this column to background probs.*/
    let alpha: f64; /*intermediate term*/
    let pseudo_denominator: f64; /*intermediate term*/
    /* Constant values, were #defines in posit.c */
    let k_pseudo_mult: f64 = 500.0; /* Was PSEUDO_MULTIPLIER */
    let k_pseudo_numerator: f64 = 0.0457; /*numerator of entropy-based method, was PSEUDO_NUMERATOR */
    let k_pseudo_exponent: f64 = 0.8; /*exponent of denominator, was PSEUDO_EXPONENT */
    /*small number of pseudocounts to
    avoid 0 probabilities in entropy-based method, was PSEUDO_SMALL_INITIAL */
    let k_pseudo_small_initial: f64 = 5.5;

    s_fill_column_probabilities(&mut column_probabilities_initial, pos_search, column_number);
    s_adjust_column_probabilities(
        &column_probabilities_initial,
        &mut column_probabilities_adjusted,
        k_pseudo_small_initial,
        background_probabilities,
        observations,
    );
    relative_entropy = s_compute_relative_entropy(&column_probabilities_adjusted, background_probabilities);
    pseudo_denominator = pow(relative_entropy, k_pseudo_exponent);
    alpha = k_pseudo_numerator / pseudo_denominator;
    if alpha < 1.0 - kPosEpsilon {
        k_pseudo_mult * alpha / (1.0 - alpha)
    } else {
        PSEUDO_MAX as f64
    }
}

pub fn s_effective_observations(
    align_blk: &_PSIAlignedBlock,
    seq_weights: &_PSISequenceWeights,
    column_number: i32,
    query_length: i32,
    expno: &[f64; (MAX_IND_OBSERVATIONS + 1) as usize],
) -> f64 {
    let mut i: i32;
    let mut k: i32; /*loop indices*/
    let mut indep: f64; /*number of independent observations to return*/
    /*half the number of columns in the interval, rounded
    down*/
    let half_num_columns: i32;
    /*total number of distinct letters in columns
    used*/
    let mut total_distinct_counts: i32;
    let ave_distinct_aa: f64; /*average number of distinct letters in columns used*/
    /*how many of the columns had their
    distinct count totaled so far*/
    let mut columns_accounted_for: i32;

    let extent = align_blk.pos_extnt[column_number as usize];
    if extent.left < 0 {
        return 0.0;
    }
    if extent.right >= query_length {
        return 0.0;
    }

    /*  Calculate the average number of distinct amino acids in the half of the
    columns within the block in question with the most distinct amino acids;
    +2 in the parentheses is for rounding up.*/
    half_num_columns = MAX(1, (extent.right - extent.left + 2) / 2);
    let distinct_distrib = &seq_weights.pos_distinct_distrib[column_number as usize];
    k = EFFECTIVE_ALPHABET;
    columns_accounted_for = 0;
    total_distinct_counts = 0;
    while columns_accounted_for < half_num_columns {
        /* There are no weights for a position with one aligned sequence. The original then reads the memory before
        the row, which leads to a negative average, and so to no observations. */
        if k < 0 {
            return 0.0;
        }
        total_distinct_counts += distinct_distrib[k as usize] * k;
        columns_accounted_for += distinct_distrib[k as usize];
        if columns_accounted_for > half_num_columns {
            total_distinct_counts -= (columns_accounted_for - half_num_columns) * k;
            columns_accounted_for = half_num_columns;
        }
        k -= 1;
    }
    ave_distinct_aa = total_distinct_counts as f64 / columns_accounted_for as f64;

    /*    Then use the following code to calculate the number of
    independent observations corresponding to
    aveDistinctAA.
    */
    i = 1;
    while i < MAX_IND_OBSERVATIONS && expno[i as usize] <= ave_distinct_aa {
        i += 1;
    }
    indep = if i == MAX_IND_OBSERVATIONS {
        i as f64
    } else {
        i as f64 - (expno[i as usize] - ave_distinct_aa) / (expno[i as usize] - expno[i as usize - 1])
    };
    indep = MIN(indep, seq_weights.pos_num_participating[column_number as usize] as f64);
    indep = MAX(0.0, indep - 1.0);
    indep
}
