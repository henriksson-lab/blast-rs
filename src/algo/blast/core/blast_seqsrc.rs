//! Port of `include/algo/blast/core/blast_seqsrc.h` and `src/algo/blast/core/blast_seqsrc.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_void};
use crate::algo::blast::core::blast_def::BLAST_SequenceBlk;
use crate::algo::blast::core::blast_encoding::EBlastEncoding;
use crate::algo::blast::core::blast_seqsrc_impl::{AdvanceIteratorFnPtr, BlastSeqSrcConstructor, BlastSeqSrcCopier, BlastSeqSrcDestructor, GetBoolFnPtr, GetInt4FnPtr, GetInt8FnPtr, GetSeqBlkFnPtr, GetStrFnPtr, ReleaseSeqBlkFnPtr, ResetChunkIteratorFnPtr, SetInt4FnPtr, SetSeqRangeFnPtr};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_seqsrc.h =====

/// Minimal gap allowed in range list
pub const BLAST_SEQSRC_MINGAP: i32 = 1024;

/// Extension for each new range added
pub const BLAST_SEQSRC_OVERHANG: i32 = 1024;

/// Default minimal sequence length
pub const BLAST_SEQSRC_MINLENGTH: i32 = 10;

/// Structure used as the argument to function SetRanges
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrcSetRangesArg {
    /// Oid in BLAST database, index in an array of sequences, etc [in]
    pub oid: i32,
    /// initial allocation
    pub capacity: i32,
    /// Number of actual ranges contained
    pub num_ranges: i32,
    /// Ranges in sorted order [in]
    pub ranges: *mut i32,
}

/// Structure used as the second argument to functions satisfying the
/// GetSeqBlkFnPtr signature, associated with index-based
/// implementations of the BlastSeqSrc interface. Index-based implementations
/// include BLAST databases or an array/vector of sequences.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrcGetSeqArg {
    /// Oid in BLAST database, index in an array of sequences, etc [in]
    pub oid: i32,
    /// Encoding of sequence, i.e.: eBlastEncodingProtein,
    /// eBlastEncodingNucleotide, etc [in]
    pub encoding: EBlastEncoding,
    /// This option allows the BLAST engine to communicate with the BlastSeqSrc
    /// that the offset ranges for a given OID should be reset and the entire
    /// sequence data should be fetched. The motivation for this option is to
    /// exploit CSeqDB's performance feature that allows to retrieve only
    /// pre-selected portions of the sequence data for the traceback stage.
    /// BlastSeqSrc implementations that do not have this feature can safely
    /// ignore this field.
    /// By default, this should be set to FALSE. [in]
    pub reset_ranges: Boolean,
    /// Check whether an OID is excluded due to overlapping filtering.
    /// The disease is rare, and the test for it is somewhat expensive,
    /// so it is deferred to the traceback stage.
    /// TRUE to enable this test. [in]
    pub check_oid_exclusion: Boolean,
    /// Sequence to return, if NULL, it should allocated by GetSeqBlkFnPtr
    /// (using BlastSeqBlkNew or BlastSetUp_SeqBlkNew), else its contents are
    /// freed (using BlastSequenceBlkClean) and the structure is reused [out]
    pub seq: *mut BLAST_SequenceBlk,
    pub ranges: *mut BlastSeqSrcSetRangesArg,
}

/// Return values from BlastSeqSrcGetSequence
/// Sequence excluded due to filtering
pub const BLAST_SEQSRC_EXCLUDED: i32 = -3;

/// Error while retrieving sequence
pub const BLAST_SEQSRC_ERROR: i32 = -2;

/// No more sequences available
pub const BLAST_SEQSRC_EOF: i32 = -1;

/// Successful sequence retrieval
pub const BLAST_SEQSRC_SUCCESS: i32 = 0;

// ===== src/algo/blast/core/blast_seqsrc.c =====

/// Complete type definition of Blast Sequence Source ADT.
/// The members of this structure should only be accessed by BlastSeqSrc
/// implementations using the _BlastSeqSrcImpl_* functions.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrc {
    /// Constructor
    pub new_fn_ptr: BlastSeqSrcConstructor,
    /// Destructor
    pub delete_fn_ptr: BlastSeqSrcDestructor,
    /// Copier
    pub copy_fn_ptr: BlastSeqSrcCopier,
    /// Functions to set the number of threads in MT mode
    /// Set number of threads
    pub set_number_of_threads: SetInt4FnPtr,
    /// Functions to get information about database as a whole
    /// Get number of sequences in set
    pub get_num_seqs: GetInt4FnPtr,
    /// Number of sequences for statistical purposes.
    pub get_num_seqs_stats: GetInt4FnPtr,
    /// Get length of longest seq in set
    pub get_max_seq_len: GetInt4FnPtr,
    /// Get length of longest seq in set
    pub get_min_seq_len: GetInt4FnPtr,
    /// Get average length of sequences in
    /// the set
    pub get_avg_seq_len: GetInt4FnPtr,
    /// Get tot length of all seqs in set
    pub get_tot_len: GetInt8FnPtr,
    /// Total length of all seqs for statistical purposes.
    pub get_tot_len_stats: GetInt8FnPtr,
    /// Get the name of the database
    pub get_name: GetStrFnPtr,
    /// Find if database is a protein or
    /// nucleotide
    pub get_is_prot: GetBoolFnPtr,
    /// Functions that supports partial sequence fetching
    /// Find if database supports partial fetching
    pub get_supports_partial_fetching: GetBoolFnPtr,
    /// Setting ranges for partial fetching
    pub set_seq_range: SetSeqRangeFnPtr,
    /// Functions that deal with individual sequences
    /// Retrieve individual sequence
    pub get_sequence: GetSeqBlkFnPtr,
    /// Retrieve given sequence length
    pub get_seq_len: GetInt4FnPtr,
    /// Deallocate individual sequence
    /// (if applicable)
    pub release_sequence: ReleaseSeqBlkFnPtr,
    /// Functions to iterate over sequences in the database
    /// Gets next oid from the iterator
    pub iter_next: AdvanceIteratorFnPtr,
    /// Reset the implementation's
    /// chunk "bookmark"
    pub reset_chunk_iterator: ResetChunkIteratorFnPtr,
    /// ADT holding the sequence data
    pub data_structure: *mut c_void,
    /// initialization error string
    pub init_error_str: *mut c_char,
}

pub const kBlastSeqSrcDefaultChunkSize: u32 = 1024;
