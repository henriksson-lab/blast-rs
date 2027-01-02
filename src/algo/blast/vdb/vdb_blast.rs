//! `ncbi/vdb-blast.h`, `ncbi/vdb-blast-priv.h` and two functions of `klib`: what BLAST calls in NCBI's library for SRA data
//!
//! That library (<https://github.com/ncbi/ncbi-vdb>) isn't part of BLAST, which links to it as this does. See `build.rs` for how it is found.
use core::ffi::{c_char, c_void};
use core::ptr::NonNull;

pub type VdbBlastStatus = u32;
/// OK
pub const eVdbBlastNoErr: VdbBlastStatus = 0;
/// generic error
pub const eVdbBlastErr: VdbBlastStatus = 1;
/// memory allocation failure
pub const eVdbBlastMemErr: VdbBlastStatus = 2;
/// invalid run accession
pub const eVdbBlastRunErr: VdbBlastStatus = 3;
/// The end of the sequence data has been reached
pub const eVdbBlastEndOfSequence: VdbBlastStatus = 4;
/// the sequence is stored in more than one piece
pub const eVdbBlastChunkedSequence: VdbBlastStatus = 5;
/// when the end of the first repetition of a circular sequence is reached
pub const eVdbBlastCircularSequence: VdbBlastStatus = 6;
/// Request too expensive; see the approximate functions
pub const eVdbBlastTooExpensive: VdbBlastStatus = 7;
/// the read id is filtered out
pub const eVdbBlastInvalidId: VdbBlastStatus = 8;
pub const eVdbBlastNotImplemented: VdbBlastStatus = 9;

macro_rules! VDB_BLAST_DECLARE {
    ($($cls:ident)*) => { $(#[repr(C)] pub struct $cls { _opaque: [u8; 0] })* };
}
VDB_BLAST_DECLARE!(VdbBlastMgr VdbBlastRunSet VdbBlastReferenceSet VdbBlast2naReader VdbBlast4naReader);

/// An object of the library that counts its references
pub trait VdbObject {
    /// Gives up a reference
    unsafe fn release(this: *mut Self);
}
macro_rules! VDB_BLAST_OBJECTS {
    ($($cls:ident $release:ident)*) => { $(impl VdbObject for $cls {
        unsafe fn release(this: *mut Self) {
            $release(this)
        }
    })* };
}
VDB_BLAST_OBJECTS!(
    VdbBlastRunSet VdbBlastRunSetRelease
    VdbBlastReferenceSet VdbBlastReferenceSetRelease
    VdbBlast2naReader VdbBlast2naReaderRelease
    VdbBlast4naReader VdbBlast4naReaderRelease
);

/// A reference to an object of the library
pub struct Handle<T: VdbObject>(NonNull<T>);

impl<T: VdbObject> Handle<T> {
    /// Takes over the reference that a function of the library returned; `None` for null
    pub unsafe fn new(object: *mut T) -> Option<Self> {
        NonNull::new(object).map(Self)
    }

    pub fn get(&self) -> *mut T {
        self.0.as_ptr()
    }
}

impl<T: VdbObject> Drop for Handle<T> {
    fn drop(&mut self) {
        // Safety: this has one reference
        unsafe { T::release(self.0.as_ptr()) }
    }
}

/// Where a read is in a buffer of the library
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Packed2naRead {
    pub read_id: u64,
    /// address of byte containing the first base
    pub starting_byte: *mut c_void,
    /// 0..7
    pub offset_to_first_bit: u32,
    pub length_in_bases: u32,
}

unsafe extern "C" {
    pub fn VdbBlastInit(status: *mut VdbBlastStatus) -> *mut VdbBlastMgr;
    pub fn VdbBlastMgrRelease(this: *mut VdbBlastMgr);
    pub fn VdbBlastMgrIsCSraRun(this: *const VdbBlastMgr, rundesc: *const c_char) -> bool;
    pub fn VdbBlastMgrMakeRunSet(this: *const VdbBlastMgr, status: *mut VdbBlastStatus, min_read_length: u32, protein: bool) -> *mut VdbBlastRunSet;
    pub fn VdbBlastMgrKLogLevelSetWarn(this: *const VdbBlastMgr) -> VdbBlastStatus;
    pub fn VdbBlastMgrKLogHandlerSetStdErr(this: *const VdbBlastMgr) -> VdbBlastStatus;
    pub fn VdbBlastMgrKLogLibHandlerSetStdErr(this: *const VdbBlastMgr) -> VdbBlastStatus;

    pub fn VdbBlastRunSetAddRef(this: *mut VdbBlastRunSet) -> *mut VdbBlastRunSet;
    pub fn VdbBlastRunSetRelease(this: *mut VdbBlastRunSet);
    pub fn VdbBlastRunSetAddRun(this: *mut VdbBlastRunSet, rundesc: *const c_char) -> VdbBlastStatus;
    pub fn VdbBlastRunSetIgnoreReadFilter(this: *mut VdbBlastRunSet, ignore: bool) -> VdbBlastStatus;
    pub fn VdbBlastRunSetGetNumSequences(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus) -> u64;
    pub fn VdbBlastRunSetGetNumSequencesApprox(this: *const VdbBlastRunSet) -> u64;
    pub fn VdbBlastRunSetGetTotalLength(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus) -> u64;
    pub fn VdbBlastRunSetGetTotalLengthApprox(this: *const VdbBlastRunSet) -> u64;
    pub fn VdbBlastRunSetGetMaxSeqLen(this: *const VdbBlastRunSet) -> u64;
    pub fn VdbBlastRunSetGetAvgSeqLen(this: *const VdbBlastRunSet) -> u64;
    pub fn VdbBlastRunSetGetName(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus, name_buffer: *mut c_char, bsize: usize) -> usize;
    pub fn VdbBlastRunSetIsProtein(this: *const VdbBlastRunSet) -> bool;
    pub fn VdbBlastRunSetGetReadName(this: *const VdbBlastRunSet, read_id: u64, name_buffer: *mut c_char, bsize: usize) -> usize;
    pub fn VdbBlastRunSetGetReadId(this: *const VdbBlastRunSet, name_buffer: *const c_char, bsize: usize, read_id: *mut u64) -> VdbBlastStatus;
    pub fn VdbBlastRunSetMakeReferenceSet(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus) -> *mut VdbBlastReferenceSet;
    pub fn VdbBlastRunSetMake2naReader(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus, initial_read_id: u64) -> *mut VdbBlast2naReader;
    pub fn VdbBlastRunSetMake4naReader(this: *const VdbBlastRunSet, status: *mut VdbBlastStatus) -> *mut VdbBlast4naReader;

    pub fn VdbBlastReferenceSetAddRef(this: *mut VdbBlastReferenceSet) -> *mut VdbBlastReferenceSet;
    pub fn VdbBlastReferenceSetRelease(this: *mut VdbBlastReferenceSet);
    pub fn VdbBlastReferenceSetGetNumSequences(this: *const VdbBlastReferenceSet, status: *mut VdbBlastStatus) -> u64;
    pub fn VdbBlastReferenceSetGetTotalLength(this: *const VdbBlastReferenceSet, status: *mut VdbBlastStatus) -> u64;
    pub fn VdbBlastReferenceSetGetReadName(this: *const VdbBlastReferenceSet, read_id: u64, name_buffer: *mut c_char, bsize: usize) -> usize;
    pub fn VdbBlastReferenceSetGetReadId(this: *const VdbBlastReferenceSet, name_buffer: *const c_char, bsize: usize, read_id: *mut u64) -> VdbBlastStatus;
    pub fn VdbBlastReferenceSetGetReadLength(this: *const VdbBlastReferenceSet, read_id: u64, status: *mut VdbBlastStatus) -> u64;
    pub fn VdbBlastReferenceSetMake2naReader(this: *const VdbBlastReferenceSet, status: *mut VdbBlastStatus, initial_read_id: u64) -> *mut VdbBlast2naReader;
    pub fn VdbBlastReferenceSetMake4naReader(this: *const VdbBlastReferenceSet, status: *mut VdbBlastStatus) -> *mut VdbBlast4naReader;

    pub fn VdbBlast2naReaderRelease(this: *mut VdbBlast2naReader);
    pub fn VdbBlast2naReaderRead(this: *const VdbBlast2naReader, status: *mut VdbBlastStatus, read_id: *mut u64, buffer: *mut u8, buffer_size: usize) -> u64;
    pub fn VdbBlast2naReaderData(this: *mut VdbBlast2naReader, status: *mut VdbBlastStatus, buffer: *mut Packed2naRead, buffer_length: u32) -> u32;
    pub fn VdbBlast4naReaderRelease(this: *mut VdbBlast4naReader);
    pub fn VdbBlast4naReaderRead(
        this: *const VdbBlast4naReader, status: *mut VdbBlastStatus, read_id: u64, starting_base: usize, buffer: *mut u8, buffer_length: usize,
    ) -> usize;
    pub fn VdbBlast4naReaderData(this: *const VdbBlast4naReader, status: *mut VdbBlastStatus, read_id: u64, length: *mut usize) -> *const u8;

    /// `klib/writer.h`: a message for a return code
    pub fn RCExplain(rc: u32, buffer: *mut c_char, bsize: usize, num_writ: *mut usize) -> u32;
    /// `klib/ncbi-vdb-version.h`: the version of the library
    pub fn GetPackageVersion() -> *const c_char;
}
