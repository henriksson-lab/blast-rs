//! Port of `include/algo/blast/core/blast_seqsrc_impl.h` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_void};
use crate::algo::blast::core::blast_seqsrc::{BlastSeqSrc, BlastSeqSrcGetSeqArg, BlastSeqSrcSetRangesArg};
use crate::algo::blast::core::ncbi_std::Boolean;

// ===== include/algo/blast/core/blast_seqsrc_impl.h =====

/// Function pointer typedef to create a new BlastSeqSrc structure.
/// BlastSeqSrcNew uses this function pointer and the ctor_argument (both
/// obtained from the BlastSeqSrcNewInfo structure) after allocating the
/// BlastSeqSrc structure.
/// Client implementations MUST return a non-NULL BlastSeqSrc (the one that is
/// actually passed in) even if initialization of the BlastSeqSrc
/// implementation fails, case in which only the functionality to retrieve an
/// initialization error message and to deallocate the BlastSeqSrc structure
/// must be defined (C++ implementations must NOT throw exceptions!).
/// If initialization of the BlastSeqSrc implementation succeeds, then this
/// function should initialize all the function pointers and appropriate data
/// fields for the BlastSeqSrc using the _BlastSeqSrcImpl_* functions
/// defined by the macros at the end of this file.
pub type BlastSeqSrcConstructor = Option<unsafe extern "C-unwind" fn(*mut BlastSeqSrc, *mut c_void) -> *mut BlastSeqSrc>;

/// Complete type definition of the structure used to create a new
/// BlastSeqSrc
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrcNewInfo {
    /// User-defined function to initialize
    /// a BlastSeqSrc structure
    pub constructor: BlastSeqSrcConstructor,
    /// Argument to the above function
    pub ctor_argument: *mut c_void,
}

/// Function pointer typedef to deallocate a BlastSeqSrc structure, always
/// returns NULL. This function's implementation should free resources allocated
/// in the BlastSeqSrcConstructor, the BlastSeqSrc structure itself is free'd by
/// BlastSeqSrcFree
pub type BlastSeqSrcDestructor = Option<unsafe extern "C-unwind" fn(*mut BlastSeqSrc) -> *mut BlastSeqSrc>;

/// Function pointer typedef to modify the contents of a BlastSeqSrc
/// structure, copied by BlastSeqSrcCopy, to achieve multi-thread safety.
/// Argument is a pointer to the BlastSeqSrc structure to be modified.
/// Returns the same structure, with modified contents.
pub type BlastSeqSrcCopier = Option<unsafe extern "C-unwind" fn(*mut BlastSeqSrc) -> *mut BlastSeqSrc>;

/// Function pointer typedef to set a 4-byte integer.
pub type SetInt4FnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, i32)>;

/// Function pointer typedef to return a 4-byte integer.
pub type GetInt4FnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> i32>;

/// Function pointer typedef to return a 8-byte integer.
pub type GetInt8FnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> i64>;

/// Function pointer typedef to return a null terminated string, used to return
/// the name of a BlastSeqSrc implementation (e.g.: BLAST database name).
pub type GetStrFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> *const c_char>;

/// Function pointer typedef to return a boolean value, used to return whether
/// a given BlastSeqSrc implementation contains protein or nucleotide sequences
/// (e.g.: BlastSeqSrcGetIsProt).
pub type GetBoolFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut c_void) -> Boolean>;

/// Function pointer typedef to set partial fetching range
pub type SetSeqRangeFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastSeqSrcSetRangesArg)>;

/// Function pointer typedef to retrieve sequences from data structure embedded
/// in the BlastSeqSrc structure. Return value is one of the BLAST_SEQSRC_*
/// defines @sa BlastSeqSrcGetSeqArg
pub type GetSeqBlkFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastSeqSrcGetSeqArg) -> i16>;

/// Function pointer typedef to release sequences obtained from the data
/// structure embedded in the BlastSeqSrc structure.
/// @sa BlastSeqSrcGetSeqArg
pub type ReleaseSeqBlkFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastSeqSrcGetSeqArg)>;

/// Defines the type of data contained in the BlastSeqSrcIterator structure
pub type BlastSeqSrcItrType = u32;
/// Data is a list of discontiguous ordinal ids (indices)
pub const eOidList: BlastSeqSrcItrType = 0;
/// Data is a range of contiguous ordinal ids (indices)
pub const eOidRange: BlastSeqSrcItrType = eOidList + 1;

/// Complete type definition of Blast Sequence Source Iterator
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastSeqSrcIterator {
    /// Indicates which member to access: oid_list or oid_range
    pub itr_type: BlastSeqSrcItrType,
    /// Array of ordinal ids used when itr_type is eOidList
    pub oid_list: *mut i32,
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

/// Function pointer typedef to obtain the next ordinal id to fetch from the
/// BlastSeqSrc structure.
/// Return value is the next ordinal id, or BLAST_SEQSRC_EOF if no more
/// sequences are available. This is to be used in the oid field of the
/// BlastSeqSrcGetSeqArg structure to indicate an index into the BlastSeqSrc
/// from which the next sequence should be retrieved using
/// BlastSeqSrcGetSequence
pub type AdvanceIteratorFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastSeqSrcIterator) -> i32>;

/// Function pointer typedef to obtain the next chunk of ordinal ids for the
/// BLAST engine to search. By calling this function with a give chunk size
/// (stored in the iterator structure), one reduces the number of calls which
/// have to be guarded by a mutex in a multi-threaded environment by examining
/// the BlastSeqSrc structure infrequently, i.e.: not every implementation of
/// the BlastSeqSrc needs to provide this if this does not help in satisfying
/// the MT-safe iteration requirement of the BlastSeqSrc interface.
/// Return value is one of the BLAST_SEQSRC_* defines
pub type GetNextChunkFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void, *mut BlastSeqSrcIterator) -> i16>;

/// Function pointer typedef to reset the internal "bookmark" of the last chunk
/// provided for iteration by the data structure embedded in the BlastSeqSrc
/// structure.
pub type ResetChunkIteratorFnPtr = Option<unsafe extern "C-unwind" fn(*mut c_void)>;
