//! Port of `src/algo/blast/core/blast_psi_priv.c` and `src/algo/blast/core/blast_psi_priv.h` (NCBI BLAST+ 2.17.0).

use crate::algo::blast::core::blast_def::SSeqRange;
use crate::algo::blast::core::blast_psi::PSIMsaDimensions;
use crate::algo::blast::core::ncbi_std::Boolean;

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

/// size of alphabet used for pseudocounts calculations
pub const EFFECTIVE_ALPHABET: i32 = 20;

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

/// The following define enables/disables the _PSICheckSequenceWeights
/// function's abort statement in the case when the sequence weights are not
/// being checked. When this is enabled, abort() will be invoked if none of the
/// sequence weights are checked to be in the proper range. The C toolkit code
/// silently ignores this situation, so it's implemented that way here for
/// backwards compatibility.
pub const SEQUENCE_WEIGHTS_CHECK__ABORT_ON_FAILURE: i32 = 0;

/// max number of independent observation for pseudocount calculation
pub const MAX_IND_OBSERVATIONS: i32 = 400;

/// effective infinity
pub const PSEUDO_MAX: i32 = 1000000;

/// compute relative entropy of first distribution to second distribution
/// copy of posit.c:computeRelativeEntropy
pub const kPosEpsilon: f64 = 0.0001;
