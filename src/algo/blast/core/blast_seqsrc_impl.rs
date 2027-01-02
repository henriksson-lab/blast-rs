//! Port of `include/algo/blast/core/blast_seqsrc_impl.h` (NCBI BLAST+ 2.17.0).

use core::any::Any;
use core::ffi::CStr;
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_seqsrc::{BLAST_SEQSRC_MINLENGTH, BlastSeqSrcGetSeqArg, BlastSeqSrcSetRangesArg};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE};

// ===== include/algo/blast/core/blast_seqsrc_impl.h =====

/// What an implementation of a BlastSeqSrc provides. In the original these are function pointers that get
/// the address of the data, and `_BlastSeqSrcImpl_*` functions to set each of them; freeing is `Drop` here.
pub trait BlastSeqSrcImpl: Any {
    /// The data for a copy of the structure, to achieve multi-thread safety. `None` if that fails.
    fn copy(&self) -> Option<Box<dyn BlastSeqSrcImpl>>;

    /* Functions to set the number of threads in MT mode */
    /// Set number of threads
    fn set_number_of_threads(&mut self, _n_threads: i32) {}

    /* Functions to get information about database as a whole */
    /// Get number of sequences in set
    fn get_num_seqs(&self) -> i32;
    /// Number of sequences for statistical purposes.
    fn get_num_seqs_stats(&self) -> i32;
    /// Get length of longest seq in set
    fn get_max_seq_len(&self) -> i32;
    /// Get length of longest seq in set
    fn get_min_seq_len(&self) -> i32 {
        BLAST_SEQSRC_MINLENGTH
    }
    /// Get average length of sequences in the set
    fn get_avg_seq_len(&self) -> i32;
    /// Get tot length of all seqs in set
    fn get_tot_len(&self) -> i64;
    /// Total length of all seqs for statistical purposes.
    fn get_tot_len_stats(&self) -> i64;
    /// Get the name of the database
    fn get_name(&self) -> &CStr;
    /// Find if database is a protein or nucleotide
    fn get_is_prot(&self) -> Boolean;

    /* Functions that supports partial sequence fetching */
    /// Find if database supports partial fetching
    fn get_supports_partial_fetching(&self) -> Boolean {
        FALSE
    }
    /// Setting ranges for partial fetching
    fn set_seq_range(&mut self, _arg: &mut BlastSeqSrcSetRangesArg) {}

    /* Functions that deal with individual sequences */
    /// Retrieve individual sequence. Return value is one of the BLAST_SEQSRC_* defines
    fn get_sequence(&mut self, arg: &mut BlastSeqSrcGetSeqArg) -> i16;
    /// Retrieve given sequence length
    fn get_seq_len(&mut self, oid: i32) -> i32;
    /// Deallocate individual sequence (if applicable)
    fn release_sequence(&mut self, arg: &mut BlastSeqSrcGetSeqArg);

    /* Functions to iterate over sequences in the database */
    /// Gets next oid from the iterator, or BLAST_SEQSRC_EOF if no more sequences are available. This is to be
    /// used in the oid field of the BlastSeqSrcGetSeqArg structure to indicate an index into the BlastSeqSrc
    /// from which the next sequence should be retrieved using BlastSeqSrcGetSequence
    fn iter_next(&mut self, itr: &mut BlastSeqSrcIterator) -> i32;
    /// Reset the implementation's chunk "bookmark"
    fn reset_chunk_iterator(&mut self);
}

/// Defines the type of data contained in the BlastSeqSrcIterator structure
pub type BlastSeqSrcItrType = u32;
/// Data is a list of discontiguous ordinal ids (indices)
pub const eOidList: BlastSeqSrcItrType = 0;
/// Data is a range of contiguous ordinal ids (indices)
pub const eOidRange: BlastSeqSrcItrType = eOidList + 1;

/// Complete type definition of Blast Sequence Source Iterator
#[repr(C)]
pub struct BlastSeqSrcIterator {
    /// Indicates which member to access: oid_list or oid_range
    pub itr_type: BlastSeqSrcItrType,
    /// Array of ordinal ids used when itr_type is eOidList
    pub oid_list: CArray<i32>,
    /// This is a half-closed interval [a,b)
    pub oid_range: [i32; 2],
    /// Keep track of this iterator's current position, implementations use
    /// UINT4_MAX to indicate this is uninitialized/invalid
    pub current_pos: u32,
    /// Size of the chunks to advance over the BlastSeqSrc, also size of
    /// oid_list member, this is provided to reduce mutex contention when
    /// implementing MT-safe iteration
    pub chunk_sz: u32,
}
