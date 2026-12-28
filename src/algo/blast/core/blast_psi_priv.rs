//! Port of `src/algo/blast/core/blast_psi_priv.c` and `src/algo/blast/core/blast_psi_priv.h` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::{null, null_mut};
use libc::{abort, calloc, malloc, memcpy, memset};
use crate::algo::blast::composition_adjustment::matrix_frequency_data::blast_get_matrix_background_freq;
use crate::algo::blast::core::blast_def::{SSeqRange, sfree};
use crate::algo::blast::core::blast_dynarray::{SDynamicUint4Array, dynamic_uint4_array_append, dynamic_uint4_array_are_equal, dynamic_uint4_array_copy, dynamic_uint4_array_dup, dynamic_uint4_array_free, dynamic_uint4_array_new_ex};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SEQ_CODE, BLASTAA_SIZE};
use crate::algo::blast::core::blast_options::PSIBlastOptions;
use crate::algo::blast::core::blast_posit::{Kappa_compactSearchItems, Kappa_posSearchItems, kappa_compact_search_items_free, kappa_compact_search_items_new, kappa_impala_scaling, kappa_pos_search_items_free, kappa_pos_search_items_new};
use crate::algo::blast::core::blast_psi::{PSICdMsa, PSIDiagnosticsResponse, PSIMsa, PSIMsaDimensions};
use crate::algo::blast::core::blast_stat::{BLAST_SCORE_MAX, BLAST_SCORE_MIN, BlastScoreBlk, Blast_ScoreFreq, blast_get_std_alphabet, blast_karlin_blk_ungapped_calc, blast_score_freq_free, blast_score_freq_new};
use crate::algo::blast::core::blast_util::blast_get_standard_aa_probabilities;
use crate::algo::blast::core::matrix_freq_ratios::{SFreqRatios, _psi_matrix_frequency_ratios_free, _psi_matrix_frequency_ratios_new};
use crate::algo::blast::core::ncbi_math::blast_nint;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, INT2_MIN, MAX, MIN, NCBIMATH_LN2, TRUE};
use crate::c_compat::{exp, fmuladd, log, pow};

// ===== src/algo/blast/core/blast_psi_priv.h =====

/// Compact version of the PSIMsaCell structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIPackedMsaCell {
    /// C bitfields: `letter:7`, `is_aligned:1`.
    pub bits_letter_is_aligned: u32,
}

impl _PSIPackedMsaCell {
    /// Preferred letter at this position, in
    /// ncbistdaa encoding
    #[inline(always)]
    pub fn letter(&self) -> u32 {
        (self.bits_letter_is_aligned >> 0) & 0x7f
    }
    #[inline(always)]
    pub fn set_letter(&mut self, v: u32) {
        self.bits_letter_is_aligned = (self.bits_letter_is_aligned & !0x7f) | (((v as u32) << 0) & 0x7f);
    }
    /// Is this letter part of the alignment?
    #[inline(always)]
    pub fn is_aligned(&self) -> u32 {
        (self.bits_letter_is_aligned >> 7) & 0x1
    }
    #[inline(always)]
    pub fn set_is_aligned(&mut self, v: u32) {
        self.bits_letter_is_aligned = (self.bits_letter_is_aligned & !0x80) | (((v as u32) << 7) & 0x80);
    }
}

/// Compact version of PSIMsa structure
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIPackedMsa {
    /// dimensions of the msa
    pub dimensions: *mut PSIMsaDimensions,
    /// actual data, dimensions are
    /// (dimensions->num_seqs+1) by
    /// (dimensions->query_length)
    pub data: *mut *mut _PSIPackedMsaCell,
    /// used to indicate whether a
    /// sequence should be used for
    /// further processing by the engine
    /// (length: num_seqs + 1)
    pub use_sequence: *mut Boolean,
}

/// Internal data structure to represent a position in the multiple sequence
/// alignment data structure @sa _PSIMsa
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIMsaCell {
    /// C bitfields: `letter:7`, `is_aligned:1`.
    pub bits_letter_is_aligned: u32,
    /// Extents of this aligned position
    pub extents: SSeqRange,
}

impl _PSIMsaCell {
    /// Preferred letter at this position
    #[inline(always)]
    pub fn letter(&self) -> u32 {
        (self.bits_letter_is_aligned >> 0) & 0x7f
    }
    #[inline(always)]
    pub fn set_letter(&mut self, v: u32) {
        self.bits_letter_is_aligned = (self.bits_letter_is_aligned & !0x7f) | (((v as u32) << 0) & 0x7f);
    }
    /// Is this letter part of the alignment?
    #[inline(always)]
    pub fn is_aligned(&self) -> u32 {
        (self.bits_letter_is_aligned >> 7) & 0x1
    }
    #[inline(always)]
    pub fn set_is_aligned(&mut self, v: u32) {
        self.bits_letter_is_aligned = (self.bits_letter_is_aligned & !0x80) | (((v as u32) << 7) & 0x80);
    }
}

/// Internal multiple alignment data structure used by the PSSM engine
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIMsa {
    /// dimensions of field below
    pub dimensions: *mut PSIMsaDimensions,
    /// multiple sequence alignment
    /// matrix (dimensions: query_length
    /// x num_seqs + 1)
    pub cell: *mut *mut _PSIMsaCell,
    /// query sequence (length:
    /// query_length)
    pub query: *mut u8,
    /// matrix to keep track of the
    /// raw residue counts at each
    /// position of the multiple sequence
    /// alignment (dimensions:
    /// query_length x alphabet_size)
    pub residue_counts: *mut *mut u32,
    /// number of elements in
    /// alphabet
    pub alphabet_size: u32,
    /// number of sequences aligned at
    /// a given position in the multiple
    /// sequence alignment (length:
    /// query_length). Corresponds to
    /// posit.h:posSearch->posCount
    pub num_matching_seqs: *mut u32,
}

/// Internal representation of a PSSM in various stages of its creation and its
/// dimensions.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIInternalPssmData {
    /// number of columns (query_length)
    pub ncols: u32,
    /// number of rows (alphabet_size)
    pub nrows: u32,
    /// PSSM (scores)
    pub pssm: *mut *mut i32,
    /// scaled PSSM (scores)
    pub scaled_pssm: *mut *mut i32,
    /// frequency ratios
    pub freq_ratios: *mut *mut f64,
    /// pseudocount constant for each column
    pub pseudocounts: *mut f64,
}

/// This structure keeps track of the regions aligned between the query
/// sequence and those that were not purged. It is used when calculating the
/// sequence weights (replaces posExtents in old code)
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSIAlignedBlock {
    /// Dynamically allocated array of size
    /// query_length to keep track of the extents
    /// of each aligned position
    pub pos_extnt: *mut SSeqRange,
    /// Dynamically allocated array of size
    /// query_length that contains the size of the
    /// intervals in the array above
    pub size: *mut u32,
}

/// Internal data structure to keep computed sequence weights
#[repr(C)]
#[derive(Clone, Copy)]
pub struct _PSISequenceWeights {
    /// Some notes on how elements of this structures corresponds to elements
    /// of structures defined in posit.h:
    ///
    /// _PSISequenceWeights->match_weights is the same as posSearch->posMatchWeights
    /// _PSISequenceWeights->gapless_column_weights is the same as
    /// posSearch->posGaplessColumnWeights
    /// _PSISequenceWeights->norm_seq_weights is the same as posSearch->posA
    /// _PSISequenceWeights->row_sigma is the same as posSearch->posRowSigma
    /// weighted observed residue frequencies (f_i
    /// in 2001 paper). (dimensions: query_length
    /// x BlastScoreBlk's alphabet_size)
    pub match_weights: *mut *mut f64,
    /// kept for help deallocate the field above
    pub match_weights_size: u32,
    /// Stores the normalized sequence weights
    /// (length: num_seqs + 1)
    pub norm_seq_weights: *mut f64,
    /// array of length num_seqs + 1
    pub row_sigma: *mut f64,
    /// Sigma: number of different characters occurring in matches within a
    /// multi-alignment block - FIXME: why is it a double?
    /// array of length query_length
    pub sigma: *mut f64,
    /// standard amino acid probabilities
    pub std_prob: *mut f64,
    /// This fields is required for important diagnostic output, they are
    /// copied into diagnostics structure
    /// FIXME
    pub gapless_column_weights: *mut f64,
    /// For position i, how many positions in its block
    /// have j distinct letters.  Copied from
    /// posit.h:posSearchItems.posDistinctDistrib
    pub pos_distinct_distrib: *mut *mut i32,
    /// Kept to deallocate field above.
    pub pos_distinct_distrib_size: u32,
    /// number of sequences at each position.  Copied from
    /// posit.h:posSearchItems.posNumParticipating
    pub pos_num_participating: *mut i32,
    /// Number of independent sequences
    /// per column
    pub independent_observations: *mut f64,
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
pub unsafe extern "C" fn _psi_allocate_matrix(ncols: u32, nrows: u32, data_type_sz: u32) -> *mut *mut c_void {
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

pub unsafe extern "C" fn _psi_deallocate_matrix(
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

/// Copies src matrix into dest matrix, both of which must be int matrices with
/// dimensions ncols by nrows
/// @param dest Destination matrix           [out]
/// @param src Source matrix                 [in]
/// @param ncols Number of columns to copy   [in]
/// @param nrows Number of rows to copy      [in]
pub unsafe extern "C" fn _psi_copy_matrix_int(
    dest: *mut *mut i32,
    src: *mut *mut i32,
    ncols: u32,
    nrows: u32,
) {
    let mut i: u32 = 0;

    let mut j: u32 = 0;

    debug_assert!(!dest.is_null());

    debug_assert!(!src.is_null());

    i = 0;
    while i < ncols {
        j = 0;
        while j < nrows {
            *(*dest.add(i as usize)).add(j as usize) = *(*src.add(i as usize)).add(j as usize);
            j += 1;
        }
        i += 1;
    }
}

/// Copies src matrix into dest matrix, both of which must be double matrices
/// with dimensions ncols by nrows
/// @param dest Destination matrix           [out]
/// @param src Source matrix                 [in]
/// @param ncols Number of columns to copy   [in]
/// @param nrows Number of rows to copy      [in]
pub unsafe extern "C" fn _psi_copy_matrix_double(
    dest: *mut *mut f64,
    src: *mut *mut f64,
    ncols: u32,
    nrows: u32,
) {
    let mut i: u32 = 0;
    let mut j: u32 = 0;
    debug_assert!(!dest.is_null());
    debug_assert!(!src.is_null());
    i = 0;
    while i < ncols {
        j = 0;
        while j < nrows {
            *(*dest.add(i as usize)).add(j as usize) = *(*src.add(i as usize)).add(j as usize);
            j += 1;
        }
        i += 1;
    }
}

/// /
pub unsafe extern "C" fn _psi_packed_msa_new(msa: *const PSIMsa) -> *mut _PSIPackedMsa {
    let mut retval: *mut _PSIPackedMsa = null_mut(); /* the return value */
    let mut s: u32 = 0; /* index on sequences */
    let mut p: u32 = 0; /* index on positions */

    if msa.is_null() || (*msa).dimensions.is_null() || (*msa).data.is_null() {
        return null_mut();
    }

    retval = calloc(1, size_of::<_PSIPackedMsa>()).cast();
    if retval.is_null() {
        return _psi_packed_msa_free(retval);
    }

    (*retval).dimensions = malloc(size_of::<PSIMsaDimensions>()).cast();
    if (*retval).dimensions.is_null() {
        return _psi_packed_msa_free(retval);
    }
    memcpy((*retval).dimensions.cast(), (*msa).dimensions.cast(), size_of::<PSIMsaDimensions>());

    (*retval).data = _psi_allocate_matrix(
        (*(*msa).dimensions).num_seqs + 1,
        (*(*msa).dimensions).query_length,
        size_of::<_PSIPackedMsaCell>() as u32,
    )
    .cast();
    if (*retval).data.is_null() {
        return _psi_packed_msa_free(retval);
    }
    /* Copy the multiple sequence alignment data */
    s = 0;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        p = 0;
        while p < (*(*msa).dimensions).query_length {
            debug_assert!(((*(*(*msa).data.add(s as usize)).add(p as usize)).letter as i32) <= BLASTAA_SIZE);
            (*(*(*retval).data.add(s as usize)).add(p as usize))
                .set_letter((*(*(*msa).data.add(s as usize)).add(p as usize)).letter as u32);
            (*(*(*retval).data.add(s as usize)).add(p as usize))
                .set_is_aligned((*(*(*msa).data.add(s as usize)).add(p as usize)).is_aligned as u32);
            p += 1;
        }
        s += 1;
    }

    (*retval).use_sequence =
        malloc(((*(*msa).dimensions).num_seqs + 1) as usize * size_of::<Boolean>()).cast();
    if (*retval).use_sequence.is_null() {
        return _psi_packed_msa_free(retval);
    }
    /* All sequences are valid candidates for taking part in PSSM construction
     * by default */
    s = 0;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        *(*retval).use_sequence.add(s as usize) = TRUE;
        s += 1;
    }

    retval
}

/// Deallocates the _PSIMsa data structure.
/// @param msa multiple sequence alignment data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn _psi_packed_msa_free(mut msa: *mut _PSIPackedMsa) -> *mut _PSIPackedMsa {
    if msa.is_null() {
        return null_mut();
    }

    if !(*msa).data.is_null() && !(*msa).dimensions.is_null() {
        _psi_deallocate_matrix((*msa).data.cast(), (*(*msa).dimensions).num_seqs + 1);
        (*msa).data = null_mut();
    }

    if !(*msa).dimensions.is_null() {
        sfree!((*msa).dimensions);
    }

    if !(*msa).use_sequence.is_null() {
        sfree!((*msa).use_sequence);
    }

    sfree!(msa);

    null_mut()
}

/// Retrieve the number of aligned sequences in the compact multiple sequence
/// alignment
/// @param msa multiple sequence alignment data structure to deallocate [in]
pub unsafe extern "C" fn _psi_packed_msa_get_number_of_aligned_seqs(msa: *const _PSIPackedMsa) -> u32 {
    let mut retval: u32 = 0;
    let mut i: u32 = 0;

    if msa.is_null() {
        return retval;
    }

    i = 0;
    while i < (*(*msa).dimensions).num_seqs + 1 {
        if *(*msa).use_sequence.add(i as usize) != 0 {
            retval += 1;
        }
        i += 1;
    }

    retval
}

/// Allocates and initializes the internal version of the PSIMsa structure
/// (makes a deep copy) for internal use by the PSSM engine.
/// @param packed_msa compact multiple sequence alignment data structure [in]
/// @param alphabet_size number of elements in the alphabet that makes up the
/// aligned characters in the multiple sequence alignment [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C" fn _psi_msa_new(msa: *const _PSIPackedMsa, alphabet_size: u32) -> *mut _PSIMsa {
    let mut retval: *mut _PSIMsa = null_mut(); /* the return value */
    let mut s: u32 = 0; /* index on sequences */
    let mut p: u32 = 0; /* index on positions */

    if msa.is_null() || (*msa).dimensions.is_null() || (*msa).data.is_null() {
        return null_mut();
    }

    retval = calloc(1, size_of::<_PSIMsa>()).cast();
    if retval.is_null() {
        return _psi_msa_free(retval);
    }

    (*retval).alphabet_size = alphabet_size;
    (*retval).dimensions = malloc(size_of::<PSIMsaDimensions>()).cast();
    if (*retval).dimensions.is_null() {
        return _psi_msa_free(retval);
    }
    (*(*retval).dimensions).query_length = (*(*msa).dimensions).query_length;
    (*(*retval).dimensions).num_seqs = _psi_packed_msa_get_number_of_aligned_seqs(msa);

    (*retval).cell = _psi_allocate_matrix(
        (*(*retval).dimensions).num_seqs + 1,
        (*(*retval).dimensions).query_length,
        size_of::<_PSIMsaCell>() as u32,
    )
    .cast();
    if (*retval).cell.is_null() {
        return _psi_msa_free(retval);
    }
    /* Copy the multiple sequence alignment data */
    {
        let mut ss: u32 = 0; /* column index into retval's _PSIMsaCell matrix */
        s = 0;
        while s < (*(*msa).dimensions).num_seqs + 1 {
            if *(*msa).use_sequence.add(s as usize) == 0 {
                s += 1;
                continue;
            }

            p = 0;
            while p < (*(*retval).dimensions).query_length {
                (*(*(*retval).cell.add(ss as usize)).add(p as usize))
                    .set_letter((*(*(*msa).data.add(s as usize)).add(p as usize)).letter());
                (*(*(*retval).cell.add(ss as usize)).add(p as usize))
                    .set_is_aligned((*(*(*msa).data.add(s as usize)).add(p as usize)).is_aligned());
                (*(*(*retval).cell.add(ss as usize)).add(p as usize)).extents.left = -1;
                (*(*(*retval).cell.add(ss as usize)).add(p as usize)).extents.right =
                    (*(*msa).dimensions).query_length as i32;
                p += 1;
            }
            ss += 1;
            s += 1;
        }
    }

    (*retval).query = malloc((*(*retval).dimensions).query_length as usize * size_of::<u8>()).cast();
    if (*retval).query.is_null() {
        return _psi_msa_free(retval);
    }
    /* Initialize the query according to convention that first sequence in msa
     * data structure corresponds to the query */
    p = 0;
    while p < (*(*retval).dimensions).query_length {
        debug_assert!(((*(*(*msa).data.add(kQueryIndex as usize)).add(p as usize)).letter() as i32) <= 250);
        *(*retval).query.add(p as usize) =
            (*(*(*msa).data.add(kQueryIndex as usize)).add(p as usize)).letter() as u8;
        p += 1;
    }

    (*retval).residue_counts =
        _psi_allocate_matrix((*(*retval).dimensions).query_length, alphabet_size, size_of::<u32>() as u32)
            .cast();
    if (*retval).residue_counts.is_null() {
        return _psi_msa_free(retval);
    }

    (*retval).num_matching_seqs =
        calloc((*(*retval).dimensions).query_length as usize, size_of::<u32>()).cast();
    if (*retval).num_matching_seqs.is_null() {
        return _psi_msa_free(retval);
    }

    _psi_update_position_counts(retval);
    retval
}

/// Deallocates the _PSIMsa data structure.
/// @param msa multiple sequence alignment data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn _psi_msa_free(mut msa: *mut _PSIMsa) -> *mut _PSIMsa {
    if msa.is_null() {
        return null_mut();
    }

    if !(*msa).cell.is_null() && !(*msa).dimensions.is_null() {
        _psi_deallocate_matrix((*msa).cell.cast(), (*(*msa).dimensions).num_seqs + 1);
        (*msa).cell = null_mut();
    }

    if !(*msa).query.is_null() {
        sfree!((*msa).query);
    }

    if !(*msa).residue_counts.is_null() && !(*msa).dimensions.is_null() {
        _psi_deallocate_matrix((*msa).residue_counts.cast(), (*(*msa).dimensions).query_length);
        (*msa).residue_counts = null_mut();
    }

    if !(*msa).num_matching_seqs.is_null() {
        sfree!((*msa).num_matching_seqs);
    }

    if !(*msa).dimensions.is_null() {
        sfree!((*msa).dimensions);
    }

    sfree!(msa);

    null_mut()
}

/// Allocates a new _PSIInternalPssmData structure.
/// @param query_length number of columns for the PSSM [in]
/// @param alphabet_size number of rows for the PSSM [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C" fn _psi_internal_pssm_data_new(
    query_length: u32,
    alphabet_size: u32,
) -> *mut _PSIInternalPssmData {
    let mut retval: *mut _PSIInternalPssmData = null_mut();

    retval = calloc(1, size_of::<_PSIInternalPssmData>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).ncols = query_length;
    (*retval).nrows = alphabet_size;

    (*retval).pssm = _psi_allocate_matrix((*retval).ncols, (*retval).nrows, size_of::<i32>() as u32).cast();
    if (*retval).pssm.is_null() {
        return _psi_internal_pssm_data_free(retval);
    }

    (*retval).scaled_pssm =
        _psi_allocate_matrix((*retval).ncols, (*retval).nrows, size_of::<i32>() as u32).cast();
    if (*retval).scaled_pssm.is_null() {
        return _psi_internal_pssm_data_free(retval);
    }

    (*retval).freq_ratios =
        _psi_allocate_matrix((*retval).ncols, (*retval).nrows, size_of::<f64>() as u32).cast();
    if (*retval).freq_ratios.is_null() {
        return _psi_internal_pssm_data_free(retval);
    }

    (*retval).pseudocounts = calloc(query_length as usize, size_of::<f64>()).cast();

    if (*retval).pseudocounts.is_null() {
        return _psi_internal_pssm_data_free(retval);
    }

    retval
}

/// Deallocates the _PSIInternalPssmData structure.
/// @param pssm data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn _psi_internal_pssm_data_free(
    mut pssm_data: *mut _PSIInternalPssmData,
) -> *mut _PSIInternalPssmData {
    if pssm_data.is_null() {
        return null_mut();
    }

    if !(*pssm_data).pssm.is_null() {
        (*pssm_data).pssm = _psi_deallocate_matrix((*pssm_data).pssm.cast(), (*pssm_data).ncols).cast();
    }

    if !(*pssm_data).scaled_pssm.is_null() {
        (*pssm_data).scaled_pssm =
            _psi_deallocate_matrix((*pssm_data).scaled_pssm.cast(), (*pssm_data).ncols).cast();
    }

    if !(*pssm_data).freq_ratios.is_null() {
        (*pssm_data).freq_ratios =
            _psi_deallocate_matrix((*pssm_data).freq_ratios.cast(), (*pssm_data).ncols).cast();
    }

    if !(*pssm_data).pseudocounts.is_null() {
        sfree!((*pssm_data).pseudocounts);
    }

    sfree!(pssm_data);

    null_mut()
}

/// Allocates and initializes the _PSIAlignedBlock structure.
/// @param query_length length of the query sequence of the multiple
/// sequence alignment [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C" fn _psi_aligned_block_new(query_length: u32) -> *mut _PSIAlignedBlock {
    let mut retval: *mut _PSIAlignedBlock = null_mut();
    let mut i: u32 = 0;

    retval = calloc(1, size_of::<_PSIAlignedBlock>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).size = calloc(query_length as usize, size_of::<u32>()).cast();
    if (*retval).size.is_null() {
        return _psi_aligned_block_free(retval);
    }

    (*retval).pos_extnt = malloc(query_length as usize * size_of::<SSeqRange>()).cast();
    if (*retval).pos_extnt.is_null() {
        return _psi_aligned_block_free(retval);
    }

    /* N.B.: these initial values are deliberate so that the retval->size[i]
     * field is initialized with a value that exceeds query_length in
     * _PSIComputeAlignedRegionLengths and can be used as a sanity check */
    i = 0;
    while i < query_length {
        (*(*retval).pos_extnt.add(i as usize)).left = -1;
        (*(*retval).pos_extnt.add(i as usize)).right = query_length as i32;
        i += 1;
    }
    retval
}

/// Deallocates the _PSIAlignedBlock structure.
/// @param aligned_blocks data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn _psi_aligned_block_free(
    mut aligned_blocks: *mut _PSIAlignedBlock,
) -> *mut _PSIAlignedBlock {
    if aligned_blocks.is_null() {
        return null_mut();
    }

    if !(*aligned_blocks).size.is_null() {
        sfree!((*aligned_blocks).size);
    }

    if !(*aligned_blocks).pos_extnt.is_null() {
        sfree!((*aligned_blocks).pos_extnt);
    }

    sfree!(aligned_blocks);
    null_mut()
}

/// size of alphabet used for pseudocounts calculations
pub const EFFECTIVE_ALPHABET: i32 = 20;

/// Allocates and initializes the _PSISequenceWeights structure.
/// @param dims structure containing the multiple sequence alignment dimensions
/// [in]
/// @param sbp score block structure initialized for the scoring system used
/// with the query sequence [in]
/// @return newly allocated structure or NULL in case of memory allocation
/// failure
pub unsafe extern "C" fn _psi_sequence_weights_new(
    dimensions: *const PSIMsaDimensions,
    sbp: *const BlastScoreBlk,
) -> *mut _PSISequenceWeights {
    let mut retval: *mut _PSISequenceWeights = null_mut();

    debug_assert!(!dimensions.is_null());
    debug_assert!(!sbp.is_null());

    retval = calloc(1, size_of::<_PSISequenceWeights>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).row_sigma = calloc(((*dimensions).num_seqs + 1) as usize, size_of::<f64>()).cast();
    if (*retval).row_sigma.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).norm_seq_weights = calloc(((*dimensions).num_seqs + 1) as usize, size_of::<f64>()).cast();
    if (*retval).norm_seq_weights.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).sigma = calloc((*dimensions).query_length as usize, size_of::<f64>()).cast();
    if (*retval).sigma.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).match_weights = _psi_allocate_matrix(
        (*dimensions).query_length,
        (*sbp).alphabet_size as u32,
        size_of::<f64>() as u32,
    )
    .cast();
    (*retval).match_weights_size = (*dimensions).query_length;
    if (*retval).match_weights.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).std_prob = blast_get_standard_aa_probabilities();
    if (*retval).std_prob.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).gapless_column_weights = calloc((*dimensions).query_length as usize, size_of::<f64>()).cast();
    if (*retval).gapless_column_weights.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).pos_distinct_distrib = _psi_allocate_matrix(
        1 + (*dimensions).query_length,
        (1 + EFFECTIVE_ALPHABET) as u32,
        size_of::<i32>() as u32,
    )
    .cast();
    (*retval).pos_distinct_distrib_size = 1 + (*dimensions).query_length;
    if (*retval).pos_distinct_distrib.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).pos_num_participating =
        calloc((1 + (*dimensions).query_length) as usize, size_of::<i32>()).cast();
    if (*retval).pos_num_participating.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    (*retval).independent_observations =
        calloc((1 + (*dimensions).query_length) as usize, size_of::<f64>()).cast();
    if (*retval).independent_observations.is_null() {
        return _psi_sequence_weights_free(retval);
    }

    retval
}

/// Deallocates the _PSISequenceWeights structure.
/// @param seq_weights data structure to deallocate [in]
/// @return NULL
pub unsafe extern "C" fn _psi_sequence_weights_free(
    mut seq_weights: *mut _PSISequenceWeights,
) -> *mut _PSISequenceWeights {
    if seq_weights.is_null() {
        return null_mut();
    }

    if !(*seq_weights).row_sigma.is_null() {
        sfree!((*seq_weights).row_sigma);
    }

    if !(*seq_weights).norm_seq_weights.is_null() {
        sfree!((*seq_weights).norm_seq_weights);
    }

    if !(*seq_weights).sigma.is_null() {
        sfree!((*seq_weights).sigma);
    }

    if !(*seq_weights).match_weights.is_null() {
        _psi_deallocate_matrix((*seq_weights).match_weights.cast(), (*seq_weights).match_weights_size);
    }

    if !(*seq_weights).std_prob.is_null() {
        sfree!((*seq_weights).std_prob);
    }

    if !(*seq_weights).gapless_column_weights.is_null() {
        sfree!((*seq_weights).gapless_column_weights);
    }

    if !(*seq_weights).pos_distinct_distrib.is_null() {
        _psi_deallocate_matrix(
            (*seq_weights).pos_distinct_distrib.cast(),
            (*seq_weights).pos_distinct_distrib_size,
        );
    }

    if !(*seq_weights).pos_num_participating.is_null() {
        sfree!((*seq_weights).pos_num_participating);
    }

    if !(*seq_weights).independent_observations.is_null() {
        sfree!((*seq_weights).independent_observations);
    }

    sfree!(seq_weights);

    null_mut()
}

/// Validate that there are no gaps in the query sequence
/// @param msa multiple sequence alignment data structure [in]
/// @return PSIERR_GAPINQUERY if validation fails, else PSI_SUCCESS
pub unsafe extern "C" fn s_psi_validate_no_gaps_in_query(msa: *const _PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut p: u32 = 0; /* index on positions */
    debug_assert!(!msa.is_null());

    p = 0;
    while p < (*(*msa).dimensions).query_length {
        if (*(*(*msa).cell.add(kQueryIndex as usize)).add(p as usize)).letter() as i32 == k_gap_residue as i32
            || *(*msa).query.add(p as usize) == k_gap_residue
        {
            return PSIERR_GAPINQUERY;
        }
        p += 1;
    }
    PSI_SUCCESS
}

/// Validate that there are no flanking gaps in the multiple sequence alignment
/// @param msa multiple sequence alignment data structure [in]
/// @return PSIERR_STARTINGGAP or PSIERR_ENDINGGAP if validation fails,
/// else PSI_SUCCESS
pub unsafe extern "C" fn s_psi_validate_no_flanking_gaps(msa: *const _PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut s: u32 = 0; /* index on sequences */
    let mut p: i32 = 0; /* index on positions */
    debug_assert!(!msa.is_null());

    /* Look for starting gaps in alignments */
    s = 0;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        /* find the first aligned residue */
        p = 0;
        while p < (*(*msa).dimensions).query_length as i32 {
            if (*(*(*msa).cell.add(s as usize)).offset(p as isize)).is_aligned() != 0 {
                if (*(*(*msa).cell.add(s as usize)).offset(p as isize)).letter() as i32
                    == k_gap_residue as i32
                {
                    return PSIERR_STARTINGGAP;
                } else {
                    break;
                }
            }
            p += 1;
        }
        s += 1;
    }

    /* Look for ending gaps in alignments */
    s = 0;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        /* find the first aligned residue */
        p = ((*(*msa).dimensions).query_length - 1) as i32;
        while p >= 0 {
            if (*(*(*msa).cell.add(s as usize)).offset(p as isize)).is_aligned() != 0 {
                if (*(*(*msa).cell.add(s as usize)).offset(p as isize)).letter() as i32
                    == k_gap_residue as i32
                {
                    return PSIERR_ENDINGGAP;
                } else {
                    break;
                }
            }
            p -= 1;
        }
        s += 1;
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
pub unsafe extern "C" fn s_psi_validate_aligned_columns(msa: *const _PSIMsa) -> i32 {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut s: u32 = 0; /* index on sequences */
    let mut p: u32 = 0; /* index on positions */
    debug_assert!(!msa.is_null());

    p = 0;
    while p < (*(*msa).dimensions).query_length {
        let mut found_aligned_sequence: Boolean = FALSE;
        let mut found_non_gap_residue: Boolean = FALSE;

        s = kQueryIndex;
        while s < (*(*msa).dimensions).num_seqs + 1 {
            if (*(*(*msa).cell.add(s as usize)).add(p as usize)).is_aligned() != 0 {
                found_aligned_sequence = TRUE;
                if (*(*(*msa).cell.add(s as usize)).add(p as usize)).letter() as i32 != k_gap_residue as i32 {
                    found_non_gap_residue = TRUE;
                    break;
                }
            }
            s += 1;
        }
        if found_aligned_sequence == 0 {
            return PSIERR_UNALIGNEDCOLUMN;
        }
        if found_non_gap_residue == 0 {
            return PSIERR_COLUMNOFGAPS;
        }
        p += 1;
    }

    PSI_SUCCESS
}

/// Verify that after purging biased sequences in multiple sequence alignment
/// there are still sequences participating in the multiple sequences alignment
/// @param msa multiple sequence alignment structure [in]
/// @return PSIERR_NOALIGNEDSEQS if validation fails, else PSI_SUCCESS
pub unsafe extern "C" fn s_psi_validate_participating_sequences(msa: *const _PSIMsa) -> i32 {
    debug_assert!(!msa.is_null());
    if (*(*msa).dimensions).num_seqs != 0 { PSI_SUCCESS } else { PSIERR_NOALIGNEDSEQS }
}

/// Enable NCBI structure group customization to discard the query sequence,
/// as this really isn't the result of a PSI-BLAST iteration, but rather an
/// artificial consensus sequence of the multiple sequence alignment
/// constructed by them. This should be called after _PSIPurgeBiasedSegments.
pub unsafe extern "C" fn _psi_structure_group_customization(msa: *mut _PSIMsa) {
    let mut i: u32;
    i = 0;
    while i < (*(*msa).dimensions).query_length {
        (*(*(*msa).cell.add(kQueryIndex as usize)).add(i as usize)).set_letter(0);
        (*(*(*msa).cell.add(kQueryIndex as usize)).add(i as usize)).set_is_aligned(FALSE as u32);
        i += 1;
    }
    _psi_update_position_counts(msa);
}

/// Structure group validation function for multiple sequence alignment
/// structure. Should be called after _PSIStructureGroupCustomization.
/// @param msa multiple sequence alignment data structure [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub unsafe extern "C" fn _psi_validate_msa_structure_group(msa: *const _PSIMsa) -> i32 {
    let mut retval: i32 = PSI_SUCCESS;

    if msa.is_null() {
        return PSIERR_BADPARAM;
    }

    retval = s_psi_validate_participating_sequences(msa);
    if retval != PSI_SUCCESS {
        return retval;
    }

    retval
}

/// Main validation function for multiple sequence alignment structure. Should
/// be called after _PSIPurgeBiasedSegments.
/// @param msa multiple sequence alignment data structure [in]
/// @param ignored_unaligned_positions determines whether the unaligned
/// positions test should be performend or not [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub unsafe extern "C" fn _psi_validate_msa(msa: *const _PSIMsa, ignore_unaligned_positions: Boolean) -> i32 {
    let mut retval: i32 = PSI_SUCCESS;

    if msa.is_null() {
        return PSIERR_BADPARAM;
    }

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

    retval = s_psi_validate_participating_sequences(msa);
    if retval != PSI_SUCCESS {
        return retval;
    }

    retval
}

/// Validation of multiple alignment of conserved domains structure
/// @param cd_msa multiple alignment of CDs [in]
/// @param alphabet_size alphabet size [in]
/// @return One of the errors defined above if validation fails or bad
/// parameter is passed in, else PSI_SUCCESS
pub unsafe extern "C" fn _psi_validate_cd_msa(cd_msa: *const PSICdMsa, alphabet_size: u32) -> i32 {
    let retval: i32 = PSI_SUCCESS;
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut p: u32 = 0; /* index on query position */
    let mut s: u32 = 0; /* index on domains */

    if cd_msa.is_null() || (*cd_msa).dimensions.is_null() {
        return PSIERR_BADPARAM;
    }

    // validate no gaps in query
    p = 0;
    while p < (*(*cd_msa).dimensions).query_length {
        if *(*cd_msa).query.add(p as usize) == k_gap_residue {
            return PSIERR_GAPINQUERY;
        }
        p += 1;
    }

    // validate profile data
    s = 0;
    while s < (*(*cd_msa).dimensions).num_seqs {
        p = 0;
        while p < (*(*cd_msa).dimensions).query_length {
            let mut sum: f64 = 0.0;
            let mut k: u32 = 0;

            if (*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).is_aligned != 0 {
                if (*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).data.is_null() {
                    return PSIERR_BADPROFILE;
                }
                if (*(*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).data).wfreqs.is_null()
                    || (*(*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).data).iobsr < kEpsilon
                {
                    return PSIERR_BADPROFILE;
                }

                k = 0;
                while k < alphabet_size {
                    if *(*(*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).data).wfreqs.add(k as usize)
                        < 0.0
                    {
                        return PSIERR_BADPROFILE;
                    }
                    sum +=
                        *(*(*(*(*cd_msa).msa.add(s as usize)).add(p as usize)).data).wfreqs.add(k as usize);
                    k += 1;
                }
                if (sum - 1.0).abs() > kEpsilon {
                    return PSIERR_BADPROFILE;
                }
            }
            p += 1;
        }
        s += 1;
    }

    retval
}

/// PurgeMatches stage of PSSM creation
pub unsafe extern "C" fn _psi_purge_biased_segments(msa: *mut _PSIPackedMsa) -> i32 {
    if msa.is_null() {
        return PSIERR_BADPARAM;
    }

    s_psi_purge_self_hits(msa);
    s_psi_purge_near_identical_alignments(msa);

    PSI_SUCCESS
}

pub unsafe extern "C" fn s_psi_purge_self_hits(msa: *mut _PSIPackedMsa) {
    let mut s: u32 = 0; /* index on sequences */

    debug_assert!(!msa.is_null());

    s = kQueryIndex + 1;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        s_psi_purge_similar_alignments(msa, kQueryIndex, s, kPSIIdentical);
        s += 1;
    }
}

pub unsafe extern "C" fn s_psi_purge_near_identical_alignments(msa: *mut _PSIPackedMsa) {
    let mut i: u32 = 0;
    let mut j: u32 = 0;

    debug_assert!(!msa.is_null());

    i = 1;
    while i < (*(*msa).dimensions).num_seqs + 1 {
        j = 1;
        while i + j < (*(*msa).dimensions).num_seqs + 1 {
            /* N.B.: The order of comparison of sequence pairs is deliberate,
             * tests on real data indicated that this approach allowed more
             * sequences to be purged */
            s_psi_purge_similar_alignments(msa, j, i + j, kPSINearIdentical);
            j += 1;
        }
        i += 1;
    }
}

/// Counts the number of sequences matching the query per query position
/// (columns of the multiple alignment) as well as the number of residues
/// present in each position of the query.
/// Should be called after multiple alignment data has been purged from biased
/// sequences.
/// @param msa multiple sequence alignment structure [in|out]
pub unsafe extern "C" fn _psi_update_position_counts(msa: *mut _PSIMsa) {
    let mut k_query_length: u32 = 0; /* length of the query sequence */
    let mut k_number_of_seqs: u32 = 0; /* number of aligned sequences + 1 */
    let mut s: u32 = 0; /* index on aligned sequences */
    let mut p: u32 = 0; /* index on positions */

    debug_assert!(!msa.is_null());

    k_query_length = (*(*msa).dimensions).query_length;
    k_number_of_seqs = (*(*msa).dimensions).num_seqs + 1;

    /* Reset the data in case this function is being called multiple times
     * after the initial counts were done (i.e.: structure group's
     * compatibility mode) */
    memset((*msa).num_matching_seqs.cast(), 0, size_of::<u32>() * k_query_length as usize);
    p = 0;
    while p < k_query_length {
        memset(
            (*(*msa).residue_counts.add(p as usize)).cast(),
            0,
            size_of::<u32>() * (*msa).alphabet_size as usize,
        );
        p += 1;
    }

    s = 0;
    while s < k_number_of_seqs {
        let mut pos: *mut _PSIMsaCell = *(*msa).cell.add(s as usize); /* entry in MSA matrix */

        p = 0;
        while p < k_query_length {
            if (*pos).is_aligned() != 0 {
                let res: u8 = (*pos).letter() as u8;
                if res as u32 >= (*msa).alphabet_size {
                    p += 1;
                    pos = pos.add(1);
                    continue;
                }
                *(*(*msa).residue_counts.add(p as usize)).add(res as usize) += 1;
                *(*msa).num_matching_seqs.add(p as usize) += 1;
            }
            p += 1;
            pos = pos.add(1);
        }
        s += 1;
    }
}

/// Defines the states of the finite state machine used in
/// s_PSIPurgeSimilarAlignments. Successor to posit.c's POS_COUNTING and
/// POS_RESTING
pub type _EPSIPurgeFsmState = u32;
pub const eCounting: _EPSIPurgeFsmState = 0;
pub const eResting: _EPSIPurgeFsmState = eCounting + 1;

/// Auxiliary structure to maintain information about two aligned regions
/// between the query and a subject sequence. It is used to store the data
/// manipulated by the finite state machine used in s_PSIPurgeSimilarAlignments.
#[repr(C)]
#[derive(Clone, Copy)]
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
pub unsafe extern "C" fn _psi_reset_alignment_traits(traits: *mut _PSIAlignmentTraits, position: u32) {
    debug_assert!(!traits.is_null());
    memset(traits.cast(), 0, size_of::<_PSIAlignmentTraits>());
    (*traits).start = position;
}

/// Handles neither is aligned event FIXME: document better
#[inline]
pub unsafe extern "C" fn _handle_neither_aligned(
    traits: *mut _PSIAlignmentTraits,
    state: *mut _EPSIPurgeFsmState,
    msa: *mut _PSIPackedMsa,
    seq_index: u32,
    max_percent_identity: f64,
) {
    debug_assert!(!traits.is_null());
    debug_assert!(!state.is_null());

    match *state {
        eCounting => {
            /* Purge aligned region if max_percent_identity is exceeded */
            {
                if (*traits).effective_length > 0 {
                    let percent_identity: f64 =
                        (*traits).n_identical as f64 / (*traits).effective_length as f64;
                    if percent_identity >= max_percent_identity {
                        let align_stop: u32 =
                            (*traits).start + (*traits).effective_length + (*traits).n_x_residues;
                        let mut rv: i32 =
                            _psi_purge_aligned_region(msa, seq_index, (*traits).start, align_stop);
                        debug_assert!(rv == PSI_SUCCESS);
                        rv += 0; /* dummy code to avoid warning in release mode */
                    }
                }
            }

            *state = eResting;
        }
        eResting => { /* No-op */ }
        _ => {
            abort();
        }
    }
}

/// Handle event when both positions are aligned, using the same residue, but
/// this residue is not X
#[inline]
pub unsafe extern "C" fn _handle_both_aligned_same_residue_no_x(
    traits: *mut _PSIAlignmentTraits,
    state: *mut _EPSIPurgeFsmState,
) {
    debug_assert!(!traits.is_null());
    debug_assert!(!state.is_null());

    match *state {
        eCounting => {
            (*traits).n_identical += 1;
        }
        eResting => { /* No-op */ }
        _ => {
            abort();
        }
    }
}

/// Handle the event when either position is aligned and either is X
#[inline]
pub unsafe extern "C" fn _handle_either_aligned_either_x(
    traits: *mut _PSIAlignmentTraits,
    state: *mut _EPSIPurgeFsmState,
) {
    debug_assert!(!traits.is_null());
    debug_assert!(!state.is_null());

    match *state {
        eCounting => {
            (*traits).n_x_residues += 1;
        }
        eResting => { /* No-op */ }
        _ => {
            abort();
        }
    }
}

/// Handle the event when either position is aligned and neither is X
#[inline]
pub unsafe extern "C" fn _handle_either_aligned_neither_x(
    traits: *mut _PSIAlignmentTraits,
    state: *mut _EPSIPurgeFsmState,
    position: u32,
) {
    debug_assert!(!traits.is_null());
    debug_assert!(!state.is_null());

    match *state {
        eCounting => {
            (*traits).effective_length += 1;
        }
        eResting => {
            _psi_reset_alignment_traits(traits, position);
            (*traits).effective_length = 1; /* count this residue */
            *state = eCounting;
        }
        _ => {
            abort();
        }
    }
}

pub unsafe extern "C" fn s_psi_purge_similar_alignments(
    msa: *mut _PSIPackedMsa,
    seq_index1: u32,
    seq_index2: u32,
    max_percent_identity: f64,
) {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut state: _EPSIPurgeFsmState = eCounting; /* initial state of the fsm */
    let mut traits: _PSIAlignmentTraits = core::mem::zeroed();
    let k_query_length: u32 = (*(*msa).dimensions).query_length;
    let mut seq1: *mut _PSIPackedMsaCell = null_mut(); /* array of cells for sequence 1 in MSA */
    let mut seq2: *mut _PSIPackedMsaCell = null_mut(); /* array of cells for sequence 2 in MSA */
    let mut p: u32 = 0; /* position on alignment */

    /* Nothing to do if sequences are the same or not selected for further
    processing */
    if seq_index1 == seq_index2
        || *(*msa).use_sequence.add(seq_index1 as usize) == 0
        || *(*msa).use_sequence.add(seq_index2 as usize) == 0
    {
        return;
    }

    _psi_reset_alignment_traits(&raw mut traits, p);
    seq1 = *(*msa).data.add(seq_index1 as usize);
    seq2 = *(*msa).data.add(seq_index2 as usize);

    /* Examine each position of the aligned sequences and use the fsm to
     * determine if a region of the alignment should be purged */
    p = 0;
    while p < k_query_length {
        /* Indicates if the position in seq_index1 currently being examined is
         * aligned. In the special case for seq_index1 == kQueryIndex, this
         * variable is set to FALSE to force the other sequence's position to
         * be used to proceed with processing. */
        let k_pos1_aligned: Boolean =
            (if seq_index1 == kQueryIndex { FALSE as i32 } else { (*seq1).is_aligned() as i32 }) as Boolean;
        /* Indicates if the position in seq_index2 currently being examined is
         * aligned. */
        let k_pos2_aligned: Boolean = (*seq2).is_aligned() as Boolean;

        /* Look for events interesting to the finite state machine */
        /* if neither position is aligned */
        if k_pos1_aligned == 0 && k_pos2_aligned == 0 {
            _handle_neither_aligned(&raw mut traits, &raw mut state, msa, seq_index2, max_percent_identity);
        } else {
            /* Define vars for events interesting to the finite state machine */
            let neither_is_x: Boolean = ((*seq1).letter() as i32 != k_x_residue as i32
                && (*seq2).letter() as i32 != k_x_residue as i32)
                as Boolean;

            /* Either one of the is aligned*/
            if neither_is_x != 0 {
                _handle_either_aligned_neither_x(&raw mut traits, &raw mut state, p);
            } else {
                /* either is X */
                _handle_either_aligned_either_x(&raw mut traits, &raw mut state);
            }

            if neither_is_x != 0
                && (k_pos2_aligned != 0 && (*seq1).is_aligned() as i32 != 0)
                && (*seq1).letter() as i32 == (*seq2).letter() as i32
            {
                _handle_both_aligned_same_residue_no_x(&raw mut traits, &raw mut state);
            }
        }
        p += 1;
        seq1 = seq1.add(1);
        seq2 = seq2.add(1);
    }
    _handle_neither_aligned(&raw mut traits, &raw mut state, msa, seq_index2, max_percent_identity);
}

/// posComputeExtents in posit.c
pub unsafe extern "C" fn _psi_compute_alignment_blocks(
    msa: *const _PSIMsa,
    aligned_blocks: *mut _PSIAlignedBlock,
) -> i32 {
    let mut s: u32 = 0; /* index on aligned sequences */

    if msa.is_null() || aligned_blocks.is_null() {
        return PSIERR_BADPARAM;
    }

    /* no need to compute extents for query sequence */
    s = kQueryIndex + 1;
    while s < (*(*msa).dimensions).num_seqs + 1 {
        _psi_get_left_extents(msa, s);
        _psi_get_right_extents(msa, s);
        _psi_compute_position_extents(msa, s, aligned_blocks);
        s += 1;
    }

    _psi_compute_aligned_region_lengths(msa, aligned_blocks);

    PSI_SUCCESS
}

pub unsafe extern "C" fn _psi_get_left_extents(msa: *const _PSIMsa, seq_index: u32) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut sequence_position: *mut _PSIMsaCell = null_mut();
    let mut prev: u32 = 0; /* index for the first and previous position */
    let mut curr: u32 = 0; /* index for the current position */

    debug_assert!(!msa.is_null());
    debug_assert!(seq_index < (*(*msa).dimensions).num_seqs + 1);

    sequence_position = *(*msa).cell.add(seq_index as usize);

    if (*sequence_position.add(prev as usize)).is_aligned() as i32 != 0
        && (*sequence_position.add(prev as usize)).letter() as i32 != k_gap_residue as i32
    {
        (*sequence_position.add(prev as usize)).extents.left = prev as i32;
    }

    curr = prev + 1;
    while curr < (*(*msa).dimensions).query_length {
        if (*sequence_position.add(curr as usize)).is_aligned() == 0 {
            curr += 1;
            prev += 1;
            continue;
        }

        if (*sequence_position.add(prev as usize)).is_aligned() != 0 {
            (*sequence_position.add(curr as usize)).extents.left =
                (*sequence_position.add(prev as usize)).extents.left;
        } else {
            (*sequence_position.add(curr as usize)).extents.left = curr as i32;
        }
        curr += 1;
        prev += 1;
    }
}

pub unsafe extern "C" fn _psi_get_right_extents(msa: *const _PSIMsa, seq_index: u32) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut sequence_position: *mut _PSIMsaCell = null_mut();
    let mut last: u32 = 0; /* index for the last position */
    let mut curr: i32 = 0; /* index for the current position */

    debug_assert!(!msa.is_null());
    debug_assert!(seq_index < (*(*msa).dimensions).num_seqs + 1);

    sequence_position = *(*msa).cell.add(seq_index as usize);
    last = (*(*msa).dimensions).query_length - 1;

    if (*sequence_position.add(last as usize)).is_aligned() as i32 != 0
        && (*sequence_position.add(last as usize)).letter() as i32 != k_gap_residue as i32
    {
        (*sequence_position.add(last as usize)).extents.right = last as i32;
    }

    curr = (last - 1) as i32;
    while curr >= 0 {
        if (*sequence_position.offset(curr as isize)).is_aligned() == 0 {
            curr -= 1;
            last -= 1;
            continue;
        }

        if (*sequence_position.add(last as usize)).is_aligned() != 0 {
            (*sequence_position.offset(curr as isize)).extents.right =
                (*sequence_position.add(last as usize)).extents.right;
        } else {
            (*sequence_position.offset(curr as isize)).extents.right = curr;
        }
        curr -= 1;
        last -= 1;
    }
}

pub unsafe extern "C" fn _psi_compute_position_extents(
    msa: *const _PSIMsa,
    seq_index: u32,
    aligned_blocks: *mut _PSIAlignedBlock,
) {
    let mut sequence_position: *mut _PSIMsaCell = null_mut();
    let mut i: u32 = 0;

    debug_assert!(!aligned_blocks.is_null());
    debug_assert!(!msa.is_null());
    debug_assert!(seq_index < (*(*msa).dimensions).num_seqs + 1);

    sequence_position = *(*msa).cell.add(seq_index as usize);

    i = 0;
    while i < (*(*msa).dimensions).query_length {
        if (*sequence_position.add(i as usize)).is_aligned() != 0 {
            (*(*aligned_blocks).pos_extnt.add(i as usize)).left = MAX(
                (*(*aligned_blocks).pos_extnt.add(i as usize)).left,
                (*sequence_position.add(i as usize)).extents.left,
            );
            (*(*aligned_blocks).pos_extnt.add(i as usize)).right = MIN(
                (*(*aligned_blocks).pos_extnt.add(i as usize)).right,
                (*sequence_position.add(i as usize)).extents.right,
            );
        }
        i += 1;
    }
}

pub unsafe extern "C" fn _psi_compute_aligned_region_lengths(
    msa: *const _PSIMsa,
    aligned_blocks: *mut _PSIAlignedBlock,
) {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut k_query_length: u32 = 0; /* length of the query */
    let mut i: u32 = 0;

    debug_assert!(!msa.is_null());
    debug_assert!(!aligned_blocks.is_null());
    k_query_length = (*(*msa).dimensions).query_length;

    i = 0;
    while i < k_query_length {
        *(*aligned_blocks).size.add(i as usize) = ((*(*aligned_blocks).pos_extnt.add(i as usize)).right
            - (*(*aligned_blocks).pos_extnt.add(i as usize)).left
            + 1) as u32;
        /* Sanity check: if aligned_blocks->pos_extnt[i].{right,left} was
        not modified after initialization, this assertion will fail
        N.B.: This is allowed in the old code, i.e.: the size field will be
        query_length + 2, because of this the assertion below was removed.
        ASSERT(aligned_blocks->size[i] <= msa->dimensions->query_length);
        */
        i += 1;
    }

    /* Do not include X's in aligned region lengths */
    i = 0;
    while i < k_query_length {
        if *(*msa).query.add(i as usize) == k_x_residue {
            let mut idx: u32 = 0;
            idx = 0;
            while idx < i {
                if (*(*aligned_blocks).pos_extnt.add(idx as usize)).right as u32 >= i
                    && *(*msa).query.add(idx as usize) != k_x_residue
                {
                    *(*aligned_blocks).size.add(idx as usize) -= 1;
                }
                idx += 1;
            }
            idx = (*(*msa).dimensions).query_length - 1;
            while idx > i {
                if ((*(*aligned_blocks).pos_extnt.add(idx as usize)).left as u32) <= i
                    && *(*msa).query.add(idx as usize) != k_x_residue
                {
                    *(*aligned_blocks).size.add(idx as usize) -= 1;
                }
                idx -= 1;
            }
        }
        i += 1;
    }
}

/// Needs the _PSIAlignedBlock structure calculated in previous stage as well
/// as PSIAlignmentData structure
pub unsafe extern "C" fn _psi_compute_sequence_weights(
    msa: *const _PSIMsa,
    aligned_blocks: *const _PSIAlignedBlock,
    nsg_compatibility_mode: Boolean,
    seq_weights: *mut _PSISequenceWeights,
) -> i32 {
    /* list of indices of sequences
    which participate in an
    aligned position */
    let mut aligned_seqs: *mut SDynamicUint4Array = null_mut();
    /* list of indices of
    sequences for the previous position in
    the query (i.e.: column in MSA). */
    let mut prev_pos_aligned_seqs: *mut SDynamicUint4Array = null_mut();
    let mut k_query_length: u32 = 0; /* length of the query */
    let mut pos: u32 = 0; /* position index */
    let mut retval: i32 = PSI_SUCCESS; /* return value */
    let k_expected_num_matching_seqs: u32 = (if nsg_compatibility_mode != 0 { 0 } else { 1 }) as u32;
    let mut last_calc_pos: u32 = 0;

    if msa.is_null() || aligned_blocks.is_null() || seq_weights.is_null() {
        return PSIERR_BADPARAM;
    }

    aligned_seqs = dynamic_uint4_array_new_ex((*(*msa).dimensions).num_seqs + 1);
    prev_pos_aligned_seqs = dynamic_uint4_array_dup(aligned_seqs);
    if aligned_seqs.is_null() || prev_pos_aligned_seqs.is_null() {
        return PSIERR_OUTOFMEM;
    }
    k_query_length = (*(*msa).dimensions).query_length;

    pos = 0;
    while pos < k_query_length {
        /* ignore positions of no interest */
        if *(*aligned_blocks).size.add(pos as usize) == 0
            || *(*msa).num_matching_seqs.add(pos as usize) <= k_expected_num_matching_seqs
        {
            pos += 1;
            continue;
        }

        dynamic_uint4_array_copy(prev_pos_aligned_seqs, aligned_seqs);
        _psi_get_aligned_sequences_for_position(msa, pos, aligned_seqs);
        debug_assert!(*(*msa).num_matching_seqs.add(pos as usize) == (*aligned_seqs).num_used);
        if (*aligned_seqs).num_used <= k_expected_num_matching_seqs {
            pos += 1;
            continue;
        }
        last_calc_pos = pos;

        if last_calc_pos != pos - 1 || dynamic_uint4_array_are_equal(aligned_seqs, prev_pos_aligned_seqs) == 0
        {
            memset(
                (*seq_weights).norm_seq_weights.cast(),
                0,
                size_of::<f64>() * ((*(*msa).dimensions).num_seqs + 1) as usize,
            );
            memset(
                (*seq_weights).row_sigma.cast(),
                0,
                size_of::<f64>() * ((*(*msa).dimensions).num_seqs + 1) as usize,
            );

            _psi_calculate_normalized_sequence_weights(msa, aligned_blocks, pos, aligned_seqs, seq_weights);
        } else {
            let mut index: i32;
            *(*seq_weights).sigma.add(pos as usize) = *(*seq_weights).sigma.add((pos - 1) as usize);
            index = 0;
            while index <= EFFECTIVE_ALPHABET {
                *(*(*seq_weights).pos_distinct_distrib.add(pos as usize)).offset(index as isize) =
                    *(*(*seq_weights).pos_distinct_distrib.add((pos - 1) as usize)).offset(index as isize);
                index += 1;
            }
            /* seq_weights->norm_seq_weights are unchanged from the previous
             * iteration, leaving them ready to be used in
             * _PSICalculateMatchWeights */
        }
        *(*seq_weights).pos_num_participating.add(pos as usize) = (*aligned_seqs).num_used as i32;

        /* Uses seq_weights->norm_seq_weights to populate match_weights */
        _psi_calculate_match_weights(msa, pos, aligned_seqs, seq_weights);
        pos += 1;
    }

    dynamic_uint4_array_free(aligned_seqs);
    dynamic_uint4_array_free(prev_pos_aligned_seqs);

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

pub unsafe extern "C" fn s_psi_compute_frequencies_from_c_ds_cleanup(mut sum_weights: *mut f64) {
    if !sum_weights.is_null() {
        sfree!(sum_weights);
    }
}

/// Main function to calculate CD weights and combine weighted residue counts
/// from matched CDs
/// @param cd_msa multiple alignment of conserved domains data structure [in]
/// @param sbp BLAST score block [in]
/// @param options CDD-related options [in]
/// @param seq_weights data structure with CD frequencies [out]
pub unsafe extern "C" fn _psi_compute_frequencies_from_c_ds(
    cd_msa: *const PSICdMsa,
    sbp: *mut BlastScoreBlk,
    options: *const PSIBlastOptions,
    seq_weights: *mut _PSISequenceWeights,
) -> i32 {
    let mut k_query_length: u32 = 0; /* length of the query */
    let mut pos: u32 = 0; /* position index */
    let retval: i32 = PSI_SUCCESS; /* return value */
    let mut sum_weights: *mut f64 = null_mut();

    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];

    if cd_msa.is_null() || seq_weights.is_null() || sbp.is_null() || options.is_null() {
        return PSIERR_BADPARAM;
    }

    /* quit of no CDs aligned to the query */
    if (*(*cd_msa).dimensions).num_seqs == 0 {
        return retval;
    }

    sum_weights = malloc((*sbp).alphabet_size as usize * size_of::<f64>()).cast();

    if sum_weights.is_null() {
        s_psi_compute_frequencies_from_c_ds_cleanup(sum_weights);

        return PSIERR_OUTOFMEM;
    }

    k_query_length = (*(*cd_msa).dimensions).query_length;

    /* for each position in query */
    pos = 0;
    while pos < k_query_length {
        let mut total_observations: f64 = 0.0; /* total number of observations */
        let mut msa_index: u32; /* index of aligned CDs in msa */
        let mut residue: u32; /* residue index */
        let query_residue: u32 = *(*cd_msa).query.add(pos as usize) as u32; /* query residue */

        memset(sum_weights.cast(), 0, (*sbp).alphabet_size as usize * size_of::<f64>());

        /* for each matching CD */
        msa_index = 0;
        while msa_index < (*(*cd_msa).dimensions).num_seqs {
            /* disregard CDs not alined to this position */
            if (*(*(*cd_msa).msa.add(msa_index as usize)).add(pos as usize)).is_aligned == 0 {
                msa_index += 1;
                continue;
            }

            debug_assert!(!(*(*(*cd_msa).msa.add(msa_index as usize)).add(pos as usize)).data.is_null());

            /* add number of independent observations */
            total_observations += (*(*(*(*cd_msa).msa.add(msa_index as usize)).add(pos as usize)).data).iobsr;

            /* for each residue add weighted residue counts weighted by
            number of independent observations for the CD */
            residue = 0;
            while residue < (*sbp).alphabet_size as u32 {
                *sum_weights.add(residue as usize) = fmuladd(
                    *(*(*(*(*cd_msa).msa.add(msa_index as usize)).add(pos as usize)).data)
                        .wfreqs
                        .add(residue as usize),
                    (*(*(*(*cd_msa).msa.add(msa_index as usize)).add(pos as usize)).data).iobsr,
                    *sum_weights.add(residue as usize),
                );
                residue += 1;
            }
            msa_index += 1;
        }

        /* Include query residue unless it is already observed in a matching
        domain */
        if total_observations > 0.0
            && query_residue != k_x_residue as u32
            && *sum_weights.add(query_residue as usize) == 0.0
        {
            *sum_weights.add(query_residue as usize) = 1.0;
            total_observations += 1.0;
        }

        /* normalize the summed weighted counts */
        if total_observations > 0.0 {
            let mut sum: f64 = 0.0;
            residue = 0;
            while residue < (*sbp).alphabet_size as u32 {
                *(*(*seq_weights).match_weights.add(pos as usize)).add(residue as usize) =
                    *sum_weights.add(residue as usize) / total_observations;
                sum += *(*(*seq_weights).match_weights.add(pos as usize)).add(residue as usize);
                residue += 1;
            }
            debug_assert!((sum - 1.0).abs() < 1e-5);
        }

        /* the procedure that estimates frequency ratios (and adds pseudo
        counts) was developed for estimation of the effective number of
        independent observations from the 2009 paper, where 400 is the
        maximum estimate */
        *(*seq_weights).independent_observations.add(pos as usize) = MIN(400.0, total_observations);
        pos += 1;
    }

    s_psi_compute_frequencies_from_c_ds_cleanup(sum_weights);

    retval
}

pub unsafe extern "C" fn _psi_calculate_normalized_sequence_weights(
    msa: *const _PSIMsa,
    aligned_blocks: *const _PSIAlignedBlock,
    position: u32,
    aligned_seqs: *const SDynamicUint4Array,
    seq_weights: *mut _PSISequenceWeights,
) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    /* Index into aligned block for requested position */
    let mut i: u32 = 0;

    /* This flag will be true if more than one different type of residue is
     * found in a column in the extent of the alignment that corresponds to
     * the position being examined. (replaces Sigma in old code) */
    let mut distinct_residues_found: Boolean = FALSE;

    /* Number of different characters occurring in matches within a
     * multi-alignment block including identical columns (replaces
     * intervalSigma in old code)
     * FIXME: alternate description
     * number of distinct residues in all columns in the extent of the
     * alignment corresponding to a position
     */
    let mut sigma: u32 = 0;

    /* Index into array of aligned sequences */
    let mut asi: u32 = 0;

    debug_assert!(!msa.is_null());
    debug_assert!(!aligned_blocks.is_null());
    debug_assert!(!seq_weights.is_null());
    debug_assert!(!aligned_seqs.is_null() && (*aligned_seqs).num_used != 0);
    debug_assert!(position < (*(*msa).dimensions).query_length);

    i = (*(*aligned_blocks).pos_extnt.add(position as usize)).left as u32;
    while i <= (*(*aligned_blocks).pos_extnt.add(position as usize)).right as u32 {
        /* Keeps track of how many occurrences of each residue are found in a
         * column of the alignment extent corresponding to a query position */
        let mut residue_counts_for_column: [u32; BLASTAA_SIZE as usize] = [0; 28];

        /* number of distinct residues found in a column of the alignment
         * extent correspoding to a query position */
        let mut num_distinct_residues_for_column: u32 = 0;
        let mut num_local_std_letters: u32 = 0;

        /* Assert that the alignment extents have sane values */
        debug_assert!(i < (*(*msa).dimensions).query_length);

        /* Count number of residues in column i of the alignment extent
         * corresponding to position */
        asi = 0;
        while asi < (*aligned_seqs).num_used {
            let k_seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
            let k_residue: u8 = (*(*(*msa).cell.add(k_seq_idx as usize)).add(i as usize)).letter() as u8;

            if residue_counts_for_column[k_residue as usize] == 0 {
                num_distinct_residues_for_column += 1;
                if k_residue != k_gap_residue && k_residue != k_x_residue {
                    num_local_std_letters += 1;
                }
            }
            residue_counts_for_column[k_residue as usize] += 1;
            asi += 1;
        }

        sigma += num_distinct_residues_for_column;
        num_local_std_letters = MIN(num_local_std_letters, EFFECTIVE_ALPHABET as u32);
        *(*(*seq_weights).pos_distinct_distrib.add(position as usize)).add(num_local_std_letters as usize) +=
            1;
        if num_distinct_residues_for_column > 1 {
            /* num_distinct_residues_for_column == 1 means that all residues in
             * that column of the alignment extent are the same residue */
            distinct_residues_found = TRUE;
        }

        /* Calculate row_sigma, an intermediate value to calculate the
         * normalized sequence weights */
        asi = 0;
        while asi < (*aligned_seqs).num_used {
            let seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
            let residue: u8 = (*(*(*msa).cell.add(seq_idx as usize)).add(i as usize)).letter() as u8;

            /* This is a modified version of the Henikoff's idea in
             * "Position-based sequence weights" paper. The modification
             * consists in using the alignment extents. */
            *(*seq_weights).row_sigma.add(seq_idx as usize) +=
                1.0 / (residue_counts_for_column[residue as usize] * num_distinct_residues_for_column) as f64;
            asi += 1;
        }
        i += 1;
    }

    /* Save sigma for this position */
    *(*seq_weights).sigma.add(position as usize) = sigma as f64;

    if distinct_residues_found != 0 {
        let mut weight_sum: f64 = 0.0;

        asi = 0;
        while asi < (*aligned_seqs).num_used {
            let seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
            *(*seq_weights).norm_seq_weights.add(seq_idx as usize) =
                *(*seq_weights).row_sigma.add(seq_idx as usize)
                    / ((*(*aligned_blocks).pos_extnt.add(position as usize)).right
                        - (*(*aligned_blocks).pos_extnt.add(position as usize)).left
                        + 1) as f64;
            weight_sum += *(*seq_weights).norm_seq_weights.add(seq_idx as usize);
            asi += 1;
        }

        /* Normalize */
        asi = 0;
        while asi < (*aligned_seqs).num_used {
            let seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
            *(*seq_weights).norm_seq_weights.add(seq_idx as usize) /= weight_sum;
            asi += 1;
        }
    } else {
        /* All residues in the extent of this position's alignment are the same
         * residue, therefore we distribute the sequence weight equally among
         * all participating sequences */
        asi = 0;
        while asi < (*aligned_seqs).num_used {
            let seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
            *(*seq_weights).norm_seq_weights.add(seq_idx as usize) = 1.0 / (*aligned_seqs).num_used as f64;
            asi += 1;
        }
    }
}

pub unsafe extern "C" fn _psi_calculate_match_weights(
    msa: *const _PSIMsa,
    position: u32,
    aligned_seqs: *const SDynamicUint4Array,
    seq_weights: *mut _PSISequenceWeights,
) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let mut asi: u32 = 0; /* index into array of aligned sequences */

    debug_assert!(!msa.is_null());
    debug_assert!(!aligned_seqs.is_null() && (*aligned_seqs).num_used != 0);
    debug_assert!(!seq_weights.is_null());

    asi = 0;
    while asi < (*aligned_seqs).num_used {
        let seq_idx: u32 = *(*aligned_seqs).data.add(asi as usize);
        let residue: u8 = (*(*(*msa).cell.add(seq_idx as usize)).add(position as usize)).letter() as u8;

        *(*(*seq_weights).match_weights.add(position as usize)).add(residue as usize) +=
            *(*seq_weights).norm_seq_weights.add(seq_idx as usize);

        /* Collected for diagnostics information, not used elsewhere */
        if residue != k_gap_residue {
            *(*seq_weights).gapless_column_weights.add(position as usize) +=
                *(*seq_weights).norm_seq_weights.add(seq_idx as usize);
        }
        asi += 1;
    }
}

pub unsafe extern "C" fn _psi_get_aligned_sequences_for_position(
    msa: *const _PSIMsa,
    position: u32,
    aligned_sequences: *mut SDynamicUint4Array,
) {
    let mut i: u32 = 0;

    debug_assert!(!msa.is_null());
    debug_assert!(position < (*(*msa).dimensions).query_length);
    debug_assert!(!aligned_sequences.is_null() && (*aligned_sequences).num_allocated != 0);
    (*aligned_sequences).num_used = 0; /* reset the array */

    i = 0;
    while i < (*(*msa).dimensions).num_seqs + 1 {
        if (*(*(*msa).cell.add(i as usize)).add(position as usize)).is_aligned() != 0 {
            dynamic_uint4_array_append(aligned_sequences, i);
        }
        i += 1;
    }
}

pub unsafe extern "C" fn _psi_spread_gap_weights(
    msa: *const _PSIMsa,
    seq_weights: *mut _PSISequenceWeights,
    nsg_compatibility_mode: Boolean,
) {
    let k_gap_residue: u8 = AMINOACID_TO_NCBISTDAA[b'-' as usize];
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut pos: u32 = 0; /* residue position (ie: column number) */
    let mut res: u32 = 0; /* residue */
    let k_expected_num_matching_seqs: u32 = (if nsg_compatibility_mode != 0 { 0 } else { 1 }) as u32;

    debug_assert!(!msa.is_null());
    debug_assert!(!seq_weights.is_null());

    pos = 0;
    while pos < (*(*msa).dimensions).query_length {
        if *(*msa).num_matching_seqs.add(pos as usize) <= k_expected_num_matching_seqs
            || (*(*(*msa).cell.add(kQueryIndex as usize)).add(pos as usize)).letter() as i32
                == k_x_residue as i32
        {
            pos += 1;
            continue;
        }

        /* Disperse method of spreading the gap weights */
        res = 0;
        while res < (*msa).alphabet_size {
            if *(*seq_weights).std_prob.add(res as usize) > kEpsilon {
                *(*(*seq_weights).match_weights.add(pos as usize)).add(res as usize) = fmuladd(
                    *(*(*seq_weights).match_weights.add(pos as usize)).add(k_gap_residue as usize),
                    *(*seq_weights).std_prob.add(res as usize),
                    *(*(*seq_weights).match_weights.add(pos as usize)).add(res as usize),
                );
            }
            res += 1;
        }
        *(*(*seq_weights).match_weights.add(pos as usize)).add(k_gap_residue as usize) = 0.0;
        pos += 1;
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
pub unsafe extern "C" fn _psi_check_sequence_weights(
    msa: *const _PSIMsa,
    seq_weights: *const _PSISequenceWeights,
    nsg_compatibility_mode: Boolean,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut pos: u32 = 0; /* residue position (ie: column number) */
    let k_expected_num_matching_seqs: u32 = (if nsg_compatibility_mode != 0 { 0 } else { 1 }) as u32;
    /* were there any sequences checked? */
    debug_assert!(!msa.is_null());
    debug_assert!(!seq_weights.is_null());

    pos = 0;
    while pos < (*(*msa).dimensions).query_length {
        let mut running_total: f64 = 0.0;
        let mut residue: u32 = 0;

        if *(*msa).num_matching_seqs.add(pos as usize) <= k_expected_num_matching_seqs
            || (*(*(*msa).cell.add(kQueryIndex as usize)).add(pos as usize)).letter() as i32
                == k_x_residue as i32
        {
            /* N.B.: the following statement allows for the sequence weights to
             * go unchecked. To allow more strict checking, enable the
             * SEQUENCE_WEIGHTS_CHECK__ABORT_ON_FAILURE #define above */
            pos += 1;
            continue;
        }

        residue = 0;
        while residue < (*msa).alphabet_size {
            running_total += *(*(*seq_weights).match_weights.add(pos as usize)).add(residue as usize);
            residue += 1;
        }

        if running_total < 0.99 || running_total > 1.01 {
            return PSIERR_BADSEQWEIGHTS;
        }
        pos += 1;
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
pub unsafe extern "C" fn _psi_compute_freq_ratios(
    msa: *const _PSIMsa,
    seq_weights: *const _PSISequenceWeights,
    sbp: *const BlastScoreBlk,
    aligned_blocks: *const _PSIAlignedBlock,
    pseudo_count: i32,
    nsg_compatibility_mode: Boolean,
    internal_pssm: *mut _PSIInternalPssmData,
) -> i32 {
    /* Subscripts are indicated as follows: N_i, where i is a subscript of N */
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut freq_ratios: *mut SFreqRatios = null_mut(); /* matrix-specific frequency ratios */
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */
    /*arbitrary constant to use for columns with
    zero observations in actual data (ZERO_OBS_PSEUDO in posit.c) */
    let k_zero_obs_pseudo: f64 = 30.0;
    let mut expno: [f64; (MAX_IND_OBSERVATIONS + 1) as usize] = [0.0; (MAX_IND_OBSERVATIONS + 1) as usize]; /*table of expectations*/
    let background_probabilities: *const f64 = blast_get_matrix_background_freq((*sbp).name);

    if msa.is_null()
        || seq_weights.is_null()
        || sbp.is_null()
        || aligned_blocks.is_null()
        || internal_pssm.is_null()
    {
        return PSIERR_BADPARAM;
    }
    debug_assert!((*sbp).alphabet_size as u32 == (*msa).alphabet_size);

    freq_ratios = _psi_matrix_frequency_ratios_new((*sbp).name);

    s_initialize_exp_num_observations(&raw mut expno[0], background_probabilities);

    p = 0;
    while p < (*(*msa).dimensions).query_length {
        let mut column_counts: f64 = 0.0; /*column-specific pseudocounts*/
        let mut observations: f64 = 0.0;
        let mut pseudo_weight: f64; /*multiplier for pseudocounts term*/
        if (*(*(*msa).cell.add(kQueryIndex as usize)).add(p as usize)).letter() as i32 != k_x_residue as i32 {
            observations = s_effective_observations(
                aligned_blocks,
                seq_weights,
                p as i32,
                (*(*msa).dimensions).query_length as i32,
                expno.as_mut_ptr(),
            );

            // this is done so that effective observations can be reported in
            // diagnostics
            *(*seq_weights).independent_observations.add(p as usize) = observations;

            if 0 == pseudo_count {
                column_counts = s_column_specific_pseudocounts(
                    seq_weights,
                    p as i32,
                    background_probabilities,
                    observations,
                );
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

        r = 0;
        while r < (*msa).alphabet_size {
            /* If there is an 'X' in the query sequence at position p
            or the standard probability of residue r is close to 0 */
            if (*(*(*msa).cell.add(kQueryIndex as usize)).add(p as usize)).letter() as i32
                == k_x_residue as i32
                || *(*seq_weights).std_prob.add(r as usize) <= kEpsilon
            {
                *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize) = 0.0;
            } else {
                let mut i: u32 = 0; /* loop index */

                /* beta( Sum_j(f_j r_ij) ) in formula 2 */
                let mut pseudo: f64 = 0.0;
                /* Renamed to match the formula in the paper */
                let k_beta: f64 = pseudo_weight;
                let mut numerator: f64 = 0.0; /* intermediate term */
                let mut denominator: f64 = 0.0; /* intermediate term */
                let mut q_over_p_estimate: f64 = 0.0; /* intermediate term */

                /* so that it can be saved in diagnostics */
                *(*internal_pssm).pseudocounts.add(p as usize) = k_beta;

                /* As specified in 2001 paper, underlying matrix frequency
                ratios are used here */
                i = 0;
                while i < (*msa).alphabet_size {
                    if *(*(*(*sbp).matrix).data.add(r as usize)).add(i as usize) != BLAST_SCORE_MIN {
                        pseudo = fmuladd(
                            *(*(*seq_weights).match_weights.add(p as usize)).add(i as usize),
                            *(*(*freq_ratios).data.add(r as usize)).add(i as usize),
                            pseudo,
                        );
                    }
                    i += 1;
                }
                pseudo *= k_beta;

                numerator = observations * *(*(*seq_weights).match_weights.add(p as usize)).add(r as usize)
                    / *(*seq_weights).std_prob.add(r as usize)
                    + pseudo;

                denominator = observations + k_beta;

                if nsg_compatibility_mode != 0 && denominator == 0.0 {
                    return PSIERR_UNKNOWN;
                } else {
                    debug_assert!(denominator != 0.0);
                }
                q_over_p_estimate = numerator / denominator;

                /* Note artificial multiplication by standard probability
                 * to normalize */
                *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize) =
                    q_over_p_estimate * *(*seq_weights).std_prob.add(r as usize);
            }
            r += 1;
        }
        p += 1;
    }

    freq_ratios = _psi_matrix_frequency_ratios_free(freq_ratios);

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
pub unsafe extern "C" fn _psi_compute_freq_ratios_from_c_ds(
    cd_msa: *const PSICdMsa,
    seq_weights: *const _PSISequenceWeights,
    sbp: *const BlastScoreBlk,
    pseudo_count: i32,
    internal_pssm: *mut _PSIInternalPssmData,
) -> i32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut freq_ratios: *mut SFreqRatios = null_mut(); /* matrix-specific frequency ratios */
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */
    /*arbitrary constant to use for columns with
    zero observations in actual data (ZERO_OBS_PSEUDO in posit.c) */
    let k_zero_obs_pseudo: f64 = 30.0;

    let mut background_probabilities: *const f64 = null();

    if cd_msa.is_null()
        || seq_weights.is_null()
        || sbp.is_null()
        || internal_pssm.is_null()
        || pseudo_count < 0
    {
        return PSIERR_BADPARAM;
    }

    freq_ratios = _psi_matrix_frequency_ratios_new((*sbp).name);
    if freq_ratios.is_null() {
        return PSIERR_OUTOFMEM;
    }

    background_probabilities = blast_get_matrix_background_freq((*sbp).name);
    if background_probabilities.is_null() {
        return PSIERR_OUTOFMEM;
    }

    p = 0;
    while p < (*(*cd_msa).dimensions).query_length {
        let mut column_counts: f64 = 0.0; /*column-specific pseudocounts*/
        let mut observations: f64 = 0.0;
        let mut pseudo_weight: f64; /*multiplier for pseudocounts term*/

        if *(*cd_msa).query.add(p as usize) != k_x_residue {
            /* observations will be used as alpha in equation 2 in the 2001
            paper */
            observations = MAX(0.0, *(*seq_weights).independent_observations.add(p as usize) - 1.0);

            if 0 == pseudo_count {
                column_counts = s_column_specific_pseudocounts(
                    seq_weights,
                    p as i32,
                    background_probabilities,
                    observations,
                );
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

        r = 0;
        while r < (*sbp).alphabet_size as u32 {
            /* If there is an 'X' in the query sequence at position p
            or the standard probability of residue r is close to 0 */
            if *(*cd_msa).query.add(p as usize) == k_x_residue
                || *(*seq_weights).std_prob.add(r as usize) <= kEpsilon
            {
                *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize) = 0.0;
            } else {
                let mut i: u32 = 0; /* loop index */

                /* beta( Sum_j(f_j r_ij) ) in formula 2 */
                let mut pseudo: f64 = 0.0;
                /* Renamed to match the formula in the paper */
                let k_beta: f64 = pseudo_weight;
                let mut numerator: f64 = 0.0; /* intermediate term */
                let mut denominator: f64 = 0.0; /* intermediate term */
                let mut q_over_p_estimate: f64 = 0.0; /* intermediate term */

                /* As specified in 2001 paper, underlying matrix frequency
                ratios are used here */
                i = 0;
                while i < (*sbp).alphabet_size as u32 {
                    if *(*(*(*sbp).matrix).data.add(r as usize)).add(i as usize) != BLAST_SCORE_MIN {
                        pseudo = fmuladd(
                            *(*(*seq_weights).match_weights.add(p as usize)).add(i as usize),
                            *(*(*freq_ratios).data.add(r as usize)).add(i as usize),
                            pseudo,
                        );
                    }
                    i += 1;
                }
                pseudo *= k_beta;

                numerator = observations * *(*(*seq_weights).match_weights.add(p as usize)).add(r as usize)
                    / *(*seq_weights).std_prob.add(r as usize)
                    + pseudo;

                denominator = observations + k_beta;

                debug_assert!(denominator != 0.0);

                q_over_p_estimate = numerator / denominator;

                /* Note artificial multiplication by standard probability
                 * to normalize */
                *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize) =
                    q_over_p_estimate * *(*seq_weights).std_prob.add(r as usize);
            }
            r += 1;
        }
        p += 1;
    }

    freq_ratios = _psi_matrix_frequency_ratios_free(freq_ratios);

    PSI_SUCCESS
}

/// port of posInitializeInformation
pub unsafe extern "C" fn _psi_calculate_information_content_from_score_matrix(
    score_mat: *mut *mut i32,
    std_prob: *const f64,
    query: *const u8,
    query_length: u32,
    alphabet_sz: u32,
    lambda: f64,
) -> *mut f64 {
    let mut retval: *mut f64 = null_mut(); /* the return value */
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */

    if std_prob.is_null() || score_mat.is_null() {
        return null_mut();
    }

    retval = calloc(query_length as usize, size_of::<f64>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    p = 0;
    while p < query_length {
        let mut info_sum: f64 = 0.0;

        r = 0;
        while r < alphabet_sz {
            if *std_prob.add(r as usize) > kEpsilon {
                let score: i32 = *(*score_mat.add(*query.add(p as usize) as usize)).add(r as usize);
                let exponent: f64 = exp(score as f64 * lambda);
                let tmp: f64 = *std_prob.add(r as usize) * exponent;
                info_sum += tmp * log(tmp / *std_prob.add(r as usize)) / NCBIMATH_LN2;
            }
            r += 1;
        }
        *retval.add(p as usize) = info_sum;
        p += 1;
    }

    retval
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
/// query position or NULL on error (e.g.: out-of-memory or NULL parameters)
pub unsafe extern "C" fn _psi_calculate_information_content_from_freq_ratios(
    freq_ratios: *mut *mut f64,
    std_prob: *const f64,
    query_length: u32,
    alphabet_sz: u32,
) -> *mut f64 {
    let mut retval: *mut f64 = null_mut(); /* the return value */
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */

    if std_prob.is_null() || freq_ratios.is_null() {
        return null_mut();
    }

    retval = calloc(query_length as usize, size_of::<f64>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    p = 0;
    while p < query_length {
        let mut info_sum: f64 = 0.0;

        r = 0;
        while r < alphabet_sz {
            if *std_prob.add(r as usize) > kEpsilon {
                /* Division compensates for multiplication in
                 * _PSIComputeFreqRatios */
                let q_over_p_estimate: f64 =
                    *(*freq_ratios.add(p as usize)).add(r as usize) / *std_prob.add(r as usize);
                if q_over_p_estimate > kEpsilon {
                    info_sum += *(*freq_ratios.add(p as usize)).add(r as usize) * log(q_over_p_estimate)
                        / NCBIMATH_LN2;
                }
            }
            r += 1;
        }
        *retval.add(p as usize) = info_sum;
        p += 1;
    }

    retval
}

/// FIXME: Answer questions
/// FIXME: need ideal_labmda, regular scoring matrix, length of query
/// port of posFreqsToMatrix
pub unsafe extern "C" fn _psi_convert_freq_ratios_to_pssm(
    internal_pssm: *mut _PSIInternalPssmData,
    query: *const u8,
    sbp: *const BlastScoreBlk,
    std_probs: *const f64,
) -> i32 {
    let k_x_residue: u32 = AMINOACID_TO_NCBISTDAA[b'X' as usize] as u32;
    let k_star_residue: u32 = AMINOACID_TO_NCBISTDAA[b'*' as usize] as u32;
    let mut i: u32 = 0;
    let mut j: u32 = 0;
    /* only needed when there are not
    residue frequencies for a given
    column */
    let mut freq_ratios: *mut SFreqRatios = null_mut();
    let mut ideal_lambda: f64 = 0.0;

    if internal_pssm.is_null() || sbp.is_null() || std_probs.is_null() {
        return PSIERR_BADPARAM;
    }

    ideal_lambda = (*(*sbp).kbp_ideal).lambda;
    freq_ratios = _psi_matrix_frequency_ratios_new((*sbp).name);

    /* Each column is a position in the query */
    i = 0;
    while i < (*internal_pssm).ncols {
        /* True if all frequencies in column i are zero */
        let mut is_unaligned_column: Boolean = TRUE;
        let k_residue: u32 = *query.add(i as usize) as u32;

        j = 0;
        while j < (*sbp).alphabet_size as u32 {
            let mut q_over_p_estimate: f64 = 0.0;

            /* Division compensates for multiplication in
             * _PSIComputeFreqRatios */
            if *std_probs.add(j as usize) > kEpsilon {
                q_over_p_estimate = *(*(*internal_pssm).freq_ratios.add(i as usize)).add(j as usize)
                    / *std_probs.add(j as usize);
            }

            if is_unaligned_column != 0 && q_over_p_estimate != 0.0 {
                is_unaligned_column = FALSE;
            }

            /* Populate scaled matrix */
            if q_over_p_estimate == 0.0 || *std_probs.add(j as usize) < kEpsilon {
                *(*(*internal_pssm).scaled_pssm.add(i as usize)).add(j as usize) = BLAST_SCORE_MIN;
            } else {
                let tmp: f64 = log(q_over_p_estimate) / ideal_lambda;
                *(*(*internal_pssm).scaled_pssm.add(i as usize)).add(j as usize) =
                    blast_nint(kPSIScaleFactor as f64 * tmp) as i32;
            }

            if (j == k_x_residue || j == k_star_residue)
                && *(*(*(*sbp).matrix).data.add(k_residue as usize)).add(k_x_residue as usize)
                    != BLAST_SCORE_MIN
            {
                *(*(*internal_pssm).scaled_pssm.add(i as usize)).add(j as usize) =
                    *(*(*(*sbp).matrix).data.add(k_residue as usize)).add(j as usize) * kPSIScaleFactor;
            }
            j += 1;
        }

        if is_unaligned_column != 0 {
            j = 0;
            while j < (*sbp).alphabet_size as u32 {
                *(*(*internal_pssm).pssm.add(i as usize)).add(j as usize) =
                    *(*(*(*sbp).matrix).data.add(k_residue as usize)).add(j as usize);

                if *(*(*freq_ratios).data.add(k_residue as usize)).add(j as usize) != 0.0 {
                    let tmp: f64 = (kPSIScaleFactor * (*freq_ratios).bit_scale_factor) as f64
                        * log(*(*(*freq_ratios).data.add(k_residue as usize)).add(j as usize))
                        / NCBIMATH_LN2;

                    *(*(*internal_pssm).scaled_pssm.add(i as usize)).add(j as usize) = blast_nint(tmp) as i32;
                } else {
                    *(*(*internal_pssm).scaled_pssm.add(i as usize)).add(j as usize) = BLAST_SCORE_MIN;
                }
                j += 1;
            }
        }
        i += 1;
    }

    freq_ratios = _psi_matrix_frequency_ratios_free(freq_ratios);

    PSI_SUCCESS
}

/// FIXME: change so that only lambda is calculated inside the loop that scales
/// the matrix and kappa is calculated before returning from this function.
/// Scaling factor should be optional argument to accomodate kappa.c's needs?
pub unsafe extern "C" fn _psi_scale_matrix(
    query: *const u8,
    std_probs: *const f64,
    internal_pssm: *mut _PSIInternalPssmData,
    sbp: *mut BlastScoreBlk,
) -> i32 {
    let mut first_time: Boolean = TRUE;
    let mut index: u32 = 0; /* loop index */
    let mut scaled_pssm: *mut *mut i32 = null_mut();
    let mut pssm: *mut *mut i32 = null_mut();
    let mut factor: f64;
    let mut factor_low: f64 = 1.0;
    let mut factor_high: f64 = 1.0;
    /* ideal value of ungapped lambda for
    underlying scoring matrix */
    let mut ideal_lambda: f64 = 0.0;
    /* Karlin-Altschul parameter calculated
    from scaled matrix*/
    let mut new_lambda: f64 = 0.0;

    let mut query_length: u32 = 0;
    let mut too_high: Boolean = TRUE;

    if internal_pssm.is_null() || sbp.is_null() || query.is_null() || std_probs.is_null() {
        return PSIERR_BADPARAM;
    }

    debug_assert!(!(*(*sbp).kbp_psi.add(0)).is_null());
    debug_assert!(!(*sbp).kbp_ideal.is_null());

    scaled_pssm = (*internal_pssm).scaled_pssm;
    pssm = (*internal_pssm).pssm;
    ideal_lambda = (*(*sbp).kbp_ideal).lambda;
    query_length = (*internal_pssm).ncols;

    factor = 1.0;
    loop {
        let mut i: u32 = 0;
        let mut j: u32 = 0;

        i = 0;
        while i < (*internal_pssm).ncols {
            j = 0;
            while j < (*internal_pssm).nrows {
                if *(*scaled_pssm.add(i as usize)).add(j as usize) != BLAST_SCORE_MIN {
                    *(*pssm.add(i as usize)).add(j as usize) = blast_nint(
                        factor * *(*scaled_pssm.add(i as usize)).add(j as usize) as f64
                            / kPSIScaleFactor as f64,
                    ) as i32;
                } else {
                    *(*pssm.add(i as usize)).add(j as usize) = BLAST_SCORE_MIN;
                }
                j += 1;
            }
            i += 1;
        }
        _psi_update_lambda_k(pssm.cast(), query, query_length, std_probs, sbp);

        new_lambda = (**(*sbp).kbp_psi.add(0)).lambda;

        if new_lambda > ideal_lambda {
            if first_time != 0 {
                factor_high = 1.0 + kPositScalingPercent;
                factor = factor_high;
                factor_low = 1.0;
                too_high = TRUE;
                first_time = FALSE;
            } else {
                if too_high == FALSE {
                    break;
                }
                factor_high += factor_high - 1.0;
                factor = factor_high;
            }
        } else if new_lambda > 0.0 {
            if first_time != 0 {
                factor_high = 1.0;
                factor_low = 1.0 - kPositScalingPercent;
                factor = factor_low;
                too_high = FALSE;
                first_time = FALSE;
            } else {
                if too_high == TRUE {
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
    index = 0;
    while index < kPositScalingNumIterations {
        let mut i: u32 = 0;
        let mut j: u32 = 0;

        factor = (factor_high + factor_low) / 2.0;

        i = 0;
        while i < (*internal_pssm).ncols {
            j = 0;
            while j < (*internal_pssm).nrows {
                if *(*scaled_pssm.add(i as usize)).add(j as usize) != BLAST_SCORE_MIN {
                    *(*pssm.add(i as usize)).add(j as usize) = blast_nint(
                        factor * *(*scaled_pssm.add(i as usize)).add(j as usize) as f64
                            / kPSIScaleFactor as f64,
                    ) as i32;
                } else {
                    *(*pssm.add(i as usize)).add(j as usize) = BLAST_SCORE_MIN;
                }
                j += 1;
            }
            i += 1;
        }

        _psi_update_lambda_k(pssm.cast(), query, query_length, std_probs, sbp);

        new_lambda = (**(*sbp).kbp_psi.add(0)).lambda;

        if new_lambda > ideal_lambda {
            factor_low = factor;
        } else {
            factor_high = factor;
        }
        index += 1;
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
pub unsafe extern "C" fn _impala_scale_matrix(
    query: *const u8,
    std_probs: *const f64,
    internal_pssm: *mut _PSIInternalPssmData,
    sbp: *mut BlastScoreBlk,
    scaling_factor: f64,
) -> i32 {
    let mut pos_search: *mut Kappa_posSearchItems = null_mut();
    let mut compact_search: *mut Kappa_compactSearchItems = null_mut();
    let mut retval: i32 = PSI_SUCCESS;

    pos_search = kappa_pos_search_items_new(
        (*internal_pssm).ncols,
        (*sbp).name,
        (*internal_pssm).scaled_pssm,
        (*internal_pssm).freq_ratios,
    );
    compact_search = kappa_compact_search_items_new(query, (*internal_pssm).ncols, sbp);

    retval = kappa_impala_scaling(pos_search, compact_search, scaling_factor, TRUE, sbp);

    /* Overwrite unscaled PSSM with scaled PSSM */
    _psi_copy_matrix_int(
        (*internal_pssm).pssm,
        (*internal_pssm).scaled_pssm,
        (*internal_pssm).ncols,
        (*internal_pssm).nrows,
    );

    pos_search = kappa_pos_search_items_free(pos_search);
    compact_search = kappa_compact_search_items_free(compact_search);

    retval
}

/// Calculates the length of the sequence without including any 'X' residues.
/// used in kappa.c
/// @param seq sequence to examine [in]
/// @param length length of the sequence above [in]
/// @return number of non-X residues in the sequence
pub unsafe extern "C" fn _psi_sequence_length_without_x(seq: *const u8, length: u32) -> u32 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut retval: u32 = 0; /* the return value */
    let mut i: u32 = 0; /* loop index */

    debug_assert!(!seq.is_null());

    i = 0;
    while i < length {
        if *seq.add(i as usize) != k_x_residue {
            retval += 1;
        }
        i += 1;
    }

    retval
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
/// @return structure containing the score frequencies, or NULL in case of error
pub unsafe extern "C" fn _psi_compute_score_probabilities(
    pssm: *mut *const i32,
    query: *const u8,
    query_length: u32,
    std_probs: *const f64,
    sbp: *const BlastScoreBlk,
) -> *mut Blast_ScoreFreq {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut aa_alphabet: [u8; BLASTAA_SIZE as usize] = [0; BLASTAA_SIZE as usize]; /* ncbistdaa alphabet */
    /* number of elements populated
    in array above */
    let mut alphabet_size: u32 = 0;
    let mut effective_length: u32 = 0; /* length of query w/o Xs */
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */
    let mut s: i32 = 0; /* index on scores */
    let mut min_score: i32 = BLAST_SCORE_MAX; /* minimum score in pssm */
    let mut max_score: i32 = BLAST_SCORE_MIN; /* maximum score in pssm */
    let mut score_freqs: *mut Blast_ScoreFreq = null_mut(); /* score frequencies */

    debug_assert!(!pssm.is_null());
    debug_assert!(!query.is_null());
    debug_assert!(!std_probs.is_null());
    debug_assert!(!sbp.is_null());
    debug_assert!((*sbp).alphabet_code as i32 == BLASTAA_SEQ_CODE);

    alphabet_size =
        blast_get_std_alphabet((*sbp).alphabet_code, aa_alphabet.as_mut_ptr(), BLASTAA_SIZE as u32) as u32;
    if alphabet_size <= 0 {
        return null_mut();
    }
    debug_assert!(alphabet_size < BLASTAA_SIZE as u32);

    effective_length = _psi_sequence_length_without_x(query, query_length);

    /* Get the minimum and maximum scores */
    p = 0;
    while p < query_length {
        if *query.add(p as usize) == k_x_residue {
            p += 1;
            continue;
        }
        r = 0;
        while r < alphabet_size {
            let k_score: i32 = *(*pssm.add(p as usize)).add(aa_alphabet[r as usize] as usize);

            if k_score <= BLAST_SCORE_MIN || k_score >= BLAST_SCORE_MAX {
                r += 1;
                continue;
            }
            max_score = MAX(k_score, max_score);
            min_score = MIN(k_score, min_score);
            r += 1;
        }
        p += 1;
    }
    debug_assert!(min_score != INT2_MAX);
    debug_assert!(max_score != INT2_MIN);

    score_freqs = blast_score_freq_new(min_score, max_score);
    if score_freqs.is_null() {
        return null_mut();
    }

    (*score_freqs).obs_min = min_score;
    (*score_freqs).obs_max = max_score;
    p = 0;
    while p < query_length {
        if *query.add(p as usize) == k_x_residue {
            p += 1;
            continue;
        }

        r = 0;
        while r < alphabet_size {
            let k_score: i32 = *(*pssm.add(p as usize)).add(aa_alphabet[r as usize] as usize);

            if k_score <= BLAST_SCORE_MIN || k_score >= BLAST_SCORE_MAX {
                r += 1;
                continue;
            }

            /* Increment the weight for the score in position p, residue r */
            *(*score_freqs).sprob.offset(k_score as isize) +=
                *std_probs.add(aa_alphabet[r as usize] as usize) / effective_length as f64;
            r += 1;
        }
        p += 1;
    }

    debug_assert!((*score_freqs).score_avg == 0.0);
    s = min_score;
    while s <= max_score {
        (*score_freqs).score_avg =
            fmuladd(s as f64, *(*score_freqs).sprob.offset(s as isize), (*score_freqs).score_avg);
        s += 1;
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
pub unsafe extern "C" fn _psi_update_lambda_k(
    pssm: *mut *const i32,
    query: *const u8,
    query_length: u32,
    std_probs: *const f64,
    sbp: *mut BlastScoreBlk,
) {
    let mut score_freqs: *mut Blast_ScoreFreq =
        _psi_compute_score_probabilities(pssm, query, query_length, std_probs, sbp);

    /* Calculate lambda and K */
    blast_karlin_blk_ungapped_calc(*(*sbp).kbp_psi.add(0), score_freqs);

    debug_assert!(!(*sbp).kbp_ideal.is_null());
    debug_assert!(!(*(*sbp).kbp_psi.add(0)).is_null());
    debug_assert!(!(*(*sbp).kbp_gap_std.add(0)).is_null());
    debug_assert!(!(*(*sbp).kbp_gap_psi.add(0)).is_null());

    (**(*sbp).kbp_gap_psi.add(0)).k =
        (**(*sbp).kbp_psi.add(0)).k * (**(*sbp).kbp_gap_std.add(0)).k / (*(*sbp).kbp_ideal).k;
    (**(*sbp).kbp_gap_psi.add(0)).log_k = log((**(*sbp).kbp_gap_psi.add(0)).k);

    score_freqs = blast_score_freq_free(score_freqs);
}

/// Check if we still need this sequence
pub unsafe extern "C" fn s_psi_discard_if_unused(msa: *mut _PSIPackedMsa, seq_index: u32) {
    let mut contains_aligned_regions: Boolean = FALSE;
    let mut i: u32 = 0;

    i = 0;
    while i < (*(*msa).dimensions).query_length {
        if (*(*(*msa).data.add(seq_index as usize)).add(i as usize)).is_aligned() != 0 {
            contains_aligned_regions = TRUE;
            break;
        }
        i += 1;
    }

    if contains_aligned_regions == 0 {
        *(*msa).use_sequence.add(seq_index as usize) = FALSE;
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
pub unsafe extern "C" fn _psi_purge_aligned_region(
    msa: *mut _PSIPackedMsa,
    seq_index: u32,
    start: u32,
    stop: u32,
) -> i32 {
    let mut sequence_position: *mut _PSIPackedMsaCell = null_mut();
    let mut i: u32 = 0;

    if msa.is_null()
        || seq_index == 0
        || seq_index > (*(*msa).dimensions).num_seqs + 1
        || stop > (*(*msa).dimensions).query_length
    {
        return PSIERR_BADPARAM;
    }

    sequence_position = *(*msa).data.add(seq_index as usize);
    i = start;
    while i < stop {
        (*sequence_position.add(i as usize)).set_letter(0);
        (*sequence_position.add(i as usize)).set_is_aligned(FALSE as u32);
        i += 1;
    }

    s_psi_discard_if_unused(msa, seq_index);

    PSI_SUCCESS
}

/// /
pub unsafe extern "C" fn _psi_save_diagnostics(
    msa: *const _PSIMsa,
    aligned_block: *const _PSIAlignedBlock,
    seq_weights: *const _PSISequenceWeights,
    internal_pssm: *const _PSIInternalPssmData,
    diagnostics: *mut PSIDiagnosticsResponse,
) -> i32 {
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];

    if diagnostics.is_null()
        || msa.is_null()
        || aligned_block.is_null()
        || seq_weights.is_null()
        || internal_pssm.is_null()
        || (*internal_pssm).freq_ratios.is_null()
    {
        return PSIERR_BADPARAM;
    }

    debug_assert!((*(*msa).dimensions).query_length == (*diagnostics).query_length);

    if !(*diagnostics).information_content.is_null() {
        let mut info: *mut f64 = _psi_calculate_information_content_from_freq_ratios(
            (*internal_pssm).freq_ratios,
            (*seq_weights).std_prob,
            (*diagnostics).query_length,
            (*diagnostics).alphabet_size,
        );
        if info.is_null() {
            return PSIERR_OUTOFMEM;
        }
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).information_content.add(p as usize) = *info.add(p as usize);
            p += 1;
        }
        sfree!(info);
    }

    if !(*diagnostics).residue_freqs.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            r = 0;
            while r < (*diagnostics).alphabet_size {
                *(*(*diagnostics).residue_freqs.add(p as usize)).add(r as usize) =
                    *(*(*msa).residue_counts.add(p as usize)).add(r as usize);
                r += 1;
            }
            p += 1;
        }
    }

    if !(*diagnostics).weighted_residue_freqs.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            r = 0;
            while r < (*diagnostics).alphabet_size {
                *(*(*diagnostics).weighted_residue_freqs.add(p as usize)).add(r as usize) =
                    *(*(*seq_weights).match_weights.add(p as usize)).add(r as usize);
                r += 1;
            }
            p += 1;
        }
    }

    if !(*diagnostics).frequency_ratios.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            r = 0;
            while r < (*diagnostics).alphabet_size {
                *(*(*diagnostics).frequency_ratios.add(p as usize)).add(r as usize) =
                    *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize);
                r += 1;
            }
            p += 1;
        }
    }

    if !(*diagnostics).gapless_column_weights.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            if *(*msa).num_matching_seqs.add(p as usize) > 1
                && (*(*(*msa).cell.add(0)).add(p as usize)).letter() as i32 != k_x_residue as i32
            {
                *(*diagnostics).gapless_column_weights.add(p as usize) =
                    *(*seq_weights).gapless_column_weights.add(p as usize)
                        / *(*internal_pssm).pseudocounts.add(p as usize);

                *(*diagnostics).gapless_column_weights.add(p as usize) *=
                    *(*seq_weights).sigma.add(p as usize) / *(*aligned_block).size.add(p as usize) as f64
                        - 1.0;
            } else {
                *(*diagnostics).gapless_column_weights.add(p as usize) = 0.0;
            }
            p += 1;
        }
    }

    if !(*diagnostics).sigma.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).sigma.add(p as usize) = *(*seq_weights).sigma.add(p as usize);
            p += 1;
        }
    }

    if !(*diagnostics).interval_sizes.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).interval_sizes.add(p as usize) = *(*aligned_block).size.add(p as usize);
            p += 1;
        }
    }

    if !(*diagnostics).num_matching_seqs.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).num_matching_seqs.add(p as usize) = *(*msa).num_matching_seqs.add(p as usize);
            p += 1;
        }
    }

    if !(*diagnostics).independent_observations.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).independent_observations.add(p as usize) =
                *(*seq_weights).independent_observations.add(p as usize);
            p += 1;
        }
    }
    PSI_SUCCESS
}

/// Collects diagnostic information from the process of creating the CDD-based
/// PSSM
/// @param cd_msa multiple alignment of CDs data structure [in]
/// @param seq_weights sequence weights data structure [in]
/// @param internal_pssm structure containing PSSM's frequency ratios [in]
/// @param diagnostics output parameter [out]
/// @return PSI_SUCCESS on success, PSIERR_OUTOFMEM if memory allocation fails
/// or PSIERR_BADPARAM if any of its arguments is NULL
pub unsafe extern "C" fn _psi_save_cd_diagnostics(
    cd_msa: *const PSICdMsa,
    seq_weights: *const _PSISequenceWeights,
    internal_pssm: *const _PSIInternalPssmData,
    diagnostics: *mut PSIDiagnosticsResponse,
) -> i32 {
    let mut p: u32 = 0; /* index on positions */
    let mut r: u32 = 0; /* index on residues */

    if diagnostics.is_null()
        || cd_msa.is_null()
        || seq_weights.is_null()
        || internal_pssm.is_null()
        || (*internal_pssm).freq_ratios.is_null()
    {
        return PSIERR_BADPARAM;
    }

    debug_assert!((*(*cd_msa).dimensions).query_length == (*diagnostics).query_length);

    if !(*diagnostics).information_content.is_null() {
        let mut info: *mut f64 = _psi_calculate_information_content_from_freq_ratios(
            (*internal_pssm).freq_ratios,
            (*seq_weights).std_prob,
            (*diagnostics).query_length,
            (*diagnostics).alphabet_size,
        );
        if info.is_null() {
            return PSIERR_OUTOFMEM;
        }
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).information_content.add(p as usize) = *info.add(p as usize);
            p += 1;
        }
        sfree!(info);
    }

    if !(*diagnostics).weighted_residue_freqs.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            r = 0;
            while r < (*diagnostics).alphabet_size {
                *(*(*diagnostics).weighted_residue_freqs.add(p as usize)).add(r as usize) =
                    *(*(*seq_weights).match_weights.add(p as usize)).add(r as usize);
                r += 1;
            }
            p += 1;
        }
    }

    if !(*diagnostics).frequency_ratios.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            r = 0;
            while r < (*diagnostics).alphabet_size {
                *(*(*diagnostics).frequency_ratios.add(p as usize)).add(r as usize) =
                    *(*(*internal_pssm).freq_ratios.add(p as usize)).add(r as usize);
                r += 1;
            }
            p += 1;
        }
    }

    if !(*diagnostics).independent_observations.is_null() {
        p = 0;
        while p < (*diagnostics).query_length {
            *(*diagnostics).independent_observations.add(p as usize) =
                *(*seq_weights).independent_observations.add(p as usize);
            p += 1;
        }
    }
    PSI_SUCCESS
}

/// Reorders in the same manner as returned by Blast_GetMatrixBackgroundFreq
/// this function is a copy of posit.c:fillColumnProbabilities
pub unsafe extern "C" fn s_fill_column_probabilities(
    probabilities: *mut f64,
    pos_search: *const _PSISequenceWeights,
    column_number: i32,
) {
    let mut char_order: [i32; EFFECTIVE_ALPHABET as usize] = [0; EFFECTIVE_ALPHABET as usize]; /*standard order of letters according to S. Altschul*/
    let mut c: i32; /*loop index*/

    char_order[0] = 1; /*A*/
    char_order[1] = 16; /*R*/
    char_order[2] = 13; /*N*/
    char_order[3] = 4; /*D*/
    char_order[4] = 3; /*C*/
    char_order[5] = 15; /*Q*/
    char_order[6] = 5; /*E*/
    char_order[7] = 7; /*G*/
    char_order[8] = 8; /*H*/
    char_order[9] = 9; /*I*/
    char_order[10] = 11; /*L*/
    char_order[11] = 10; /*K*/
    char_order[12] = 12; /*M*/
    char_order[13] = 6; /*F*/
    char_order[14] = 14; /*P*/
    char_order[15] = 17; /*S*/
    char_order[16] = 18; /*T*/
    char_order[17] = 20; /*W*/
    char_order[18] = 22; /*Y*/
    char_order[19] = 19; /*V*/

    c = 0;
    while c < EFFECTIVE_ALPHABET {
        *probabilities.offset(c as isize) = *(*(*pos_search).match_weights.offset(column_number as isize))
            .offset(char_order[c as usize] as isize);
        c += 1;
    }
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
pub unsafe extern "C" fn s_adjust_column_probabilities(
    initial_probabilities: *mut f64,
    probabilities_to_return: *mut f64,
    standard_weight: f64,
    standard_probabilities: *const f64,
    observations: f64,
) {
    let mut intermediate_sums: [f64; EFFECTIVE_ALPHABET as usize] = [0.0; EFFECTIVE_ALPHABET as usize]; /*weighted sums for each letter*/
    let mut overall_sum: f64; /*overall sum of weightedSums*/
    let mut c: i32; /*loop index*/

    overall_sum = 0.0;
    c = 0;
    while c < EFFECTIVE_ALPHABET {
        intermediate_sums[c as usize] = fmuladd(
            *initial_probabilities.offset(c as isize),
            observations,
            *standard_probabilities.offset(c as isize) * standard_weight,
        );
        overall_sum += intermediate_sums[c as usize];
        c += 1;
    }
    c = 0;
    while c < EFFECTIVE_ALPHABET {
        *probabilities_to_return.offset(c as isize) = intermediate_sums[c as usize] / overall_sum;
        c += 1;
    }
}

/// compute relative entropy of first distribution to second distribution
/// copy of posit.c:computeRelativeEntropy
pub const kPosEpsilon: f64 = 0.0001;

/// compute relative entropy of first distribution to second distribution
/// A copy of posit.c:computeRelativeEntropy
/// @param newDistribution working set [in]
/// @param backgroundProbabilities standard set [in]
pub unsafe extern "C" fn s_compute_relative_entropy(
    new_distribution: *const f64,
    background_probabilities: *const f64,
) -> f64 {
    let mut c: i32; /*loop index*/
    let mut return_value: f64; /*value to return*/

    return_value = 0.0;
    c = 0;
    while c < EFFECTIVE_ALPHABET {
        if *new_distribution.offset(c as isize) > kPosEpsilon {
            return_value = fmuladd(
                *new_distribution.offset(c as isize),
                log(*new_distribution.offset(c as isize) / *background_probabilities.offset(c as isize)),
                return_value,
            );
        }
        c += 1;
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
pub unsafe extern "C" fn s_initialize_exp_num_observations(
    expno: *mut f64,
    background_probabilities: *const f64,
) {
    let mut j: i32;
    let mut k: i32; /*loop indices*/
    /*20 - this is how many distinct
    amino acids are expected*/
    let mut weighted_sum: f64;

    *expno.add(0) = 0.0;
    j = 1;
    while j < MAX_IND_OBSERVATIONS {
        weighted_sum = 0.0;
        k = 0;
        while k < EFFECTIVE_ALPHABET {
            weighted_sum += exp(j as f64 * log(1.0 - *background_probabilities.offset(k as isize)));
            k += 1;
        }
        *expno.offset(j as isize) = EFFECTIVE_ALPHABET as f64 - weighted_sum;
        j += 1;
    }
}

/// copy of posit.c:columnSpecificPseudocounts
pub unsafe extern "C" fn s_column_specific_pseudocounts(
    pos_search: *const _PSISequenceWeights,
    column_number: i32,
    background_probabilities: *const f64,
    observations: f64,
) -> f64 {
    let mut column_probabilities_initial: [f64; EFFECTIVE_ALPHABET as usize] =
        [0.0; EFFECTIVE_ALPHABET as usize];
    let mut column_probabilities_adjusted: [f64; EFFECTIVE_ALPHABET as usize] =
        [0.0; EFFECTIVE_ALPHABET as usize];
    let mut relative_entropy: f64; /*relative entropy of this column to background probs.*/
    let mut alpha: f64; /*intermediate term*/
    let mut pseudo_denominator: f64; /*intermediate term*/
    let mut return_value: f64;
    /* Constant values, were #defines in posit.c */
    let k_pseudo_mult: f64 = 500.0; /* Was PSEUDO_MULTIPLIER */
    let k_pseudo_numerator: f64 = 0.0457; /*numerator of entropy-based method, was PSEUDO_NUMERATOR */
    let k_pseudo_exponent: f64 = 0.8; /*exponent of denominator, was PSEUDO_EXPONENT */
    /*small number of pseudocounts to
    avoid 0 probabilities in entropy-based method, was PSEUDO_SMALL_INITIAL */
    let k_pseudo_small_initial: f64 = 5.5;

    s_fill_column_probabilities(&raw mut column_probabilities_initial[0], pos_search, column_number);
    s_adjust_column_probabilities(
        &raw mut column_probabilities_initial[0],
        &raw mut column_probabilities_adjusted[0],
        k_pseudo_small_initial,
        background_probabilities,
        observations,
    );
    relative_entropy =
        s_compute_relative_entropy(&raw mut column_probabilities_adjusted[0], background_probabilities);
    pseudo_denominator = pow(relative_entropy, k_pseudo_exponent);
    alpha = k_pseudo_numerator / pseudo_denominator;
    if alpha < 1.0 - kPosEpsilon {
        return_value = k_pseudo_mult * alpha / (1.0 - alpha);
    } else {
        return_value = PSEUDO_MAX as f64;
    }

    return_value
}

pub unsafe extern "C" fn s_effective_observations(
    align_blk: *const _PSIAlignedBlock,
    seq_weights: *const _PSISequenceWeights,
    column_number: i32,
    query_length: i32,
    expno: *const f64,
) -> f64 {
    let mut i: i32;
    let mut k: i32; /*loop indices*/
    let mut indep: f64; /*number of independent observations to return*/
    /*half the number of columns in the interval, rounded
    down*/
    let mut half_num_columns: i32;
    /*total number of distinct letters in columns
    used*/
    let mut total_distinct_counts: i32;
    let mut ave_distinct_aa: f64; /*average number of distinct letters in columns used*/
    /*how many of the columns had their
    distinct count totaled so far*/
    let mut columns_accounted_for: i32;

    if (*(*align_blk).pos_extnt.offset(column_number as isize)).left < 0 {
        return 0.0;
    }
    if (*(*align_blk).pos_extnt.offset(column_number as isize)).right >= query_length {
        return 0.0;
    }

    /*  Calculate the average number of distinct amino acids in the half of the
    columns within the block in question with the most distinct amino acids;
    +2 in the parentheses is for rounding up.*/
    half_num_columns = MAX(
        1,
        ((*(*align_blk).pos_extnt.offset(column_number as isize)).right
            - (*(*align_blk).pos_extnt.offset(column_number as isize)).left
            + 2)
            / 2,
    );
    k = EFFECTIVE_ALPHABET;
    columns_accounted_for = 0;
    total_distinct_counts = 0;
    while columns_accounted_for < half_num_columns {
        debug_assert!(k >= 0);
        total_distinct_counts +=
            *(*(*seq_weights).pos_distinct_distrib.offset(column_number as isize)).offset(k as isize) * k;
        columns_accounted_for +=
            *(*(*seq_weights).pos_distinct_distrib.offset(column_number as isize)).offset(k as isize);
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
    while i < MAX_IND_OBSERVATIONS && *expno.offset(i as isize) <= ave_distinct_aa {
        i += 1;
    }
    indep = if i == MAX_IND_OBSERVATIONS {
        i as f64
    } else {
        i as f64
            - (*expno.offset(i as isize) - ave_distinct_aa)
                / (*expno.offset(i as isize) - *expno.offset((i - 1) as isize))
    };
    indep = MIN(indep, *(*seq_weights).pos_num_participating.offset(column_number as isize) as f64);
    indep = MAX(0.0, indep - 1.0);
    indep
}
