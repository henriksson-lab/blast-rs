//! Safe use of the C core's structures that the C++ side owns: sequences, contexts, masks and genetic codes.
use super::blast_aux::*;
use super::blast_exception::CBlastException;
use super::core_ref::*;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_filter::*;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_setup::{blast_seq_loc_restrict_to_interval, blast_setup_validate};
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::gencode_singleton::*;
use crate::algo::blast::core::ncbi_std::{FALSE, TRUE};
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::TSequenceRanges;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::c_void;
use core::ops::{Deref, DerefMut};
use core::ptr::null_mut;

/// `AutoPtr<Uint1, CDeleter<Uint1> >`: owner of memory allocated with malloc, and its length
pub struct TAutoUint1Ptr {
    m_Ptr: *mut u8,
    m_Length: usize,
}

unsafe impl Send for TAutoUint1Ptr {}
unsafe impl Sync for TAutoUint1Ptr {}

impl TAutoUint1Ptr {
    /// Memory filled with zeros. None if there isn't enough
    pub fn new(length: usize) -> Option<Self> {
        // Safety: any size is allowed
        let m_Ptr: *mut u8 = unsafe { libc::calloc(length, 1) }.cast();
        (!m_Ptr.is_null()).then_some(TAutoUint1Ptr { m_Ptr, m_Length: length })
    }

    /// Gives up the ownership.
    pub fn release(self) -> *mut u8 {
        core::mem::ManuallyDrop::new(self).m_Ptr
    }
}

impl Deref for TAutoUint1Ptr {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        // Safety: this object has the memory, which is initialized
        unsafe { core::slice::from_raw_parts(self.m_Ptr, self.m_Length) }
    }
}

impl DerefMut for TAutoUint1Ptr {
    fn deref_mut(&mut self) -> &mut [u8] {
        // Safety: as above
        unsafe { core::slice::from_raw_parts_mut(self.m_Ptr, self.m_Length) }
    }
}

impl Drop for TAutoUint1Ptr {
    fn drop(&mut self) {
        // Safety: it was allocated with calloc
        unsafe { libc::free(self.m_Ptr.cast()) };
    }
}

/// Owner of a list of `BlastSeqLoc`
pub struct CBlastSeqLoc {
    m_Head: *mut BlastSeqLoc,
    /// The last node, to append in constant time. Null if it has to be searched for
    m_Tail: *mut BlastSeqLoc,
}

unsafe impl Send for CBlastSeqLoc {}
unsafe impl Sync for CBlastSeqLoc {}

impl Default for CBlastSeqLoc {
    fn default() -> Self {
        CBlastSeqLoc { m_Head: null_mut(), m_Tail: null_mut() }
    }
}

// Safety of the functions: the lists come from functions of the core, and only the object uses its list
impl CBlastSeqLoc {
    /// Takes ownership.
    ///
    /// # Safety
    /// The list has to come from the core, and nothing else may free or change it.
    pub fn from_ptr(m_Head: *mut BlastSeqLoc) -> Self {
        CBlastSeqLoc { m_Head, m_Tail: null_mut() }
    }

    /// For functions of the core that only read it
    pub fn get(&self) -> *mut BlastSeqLoc {
        self.m_Head
    }

    pub fn is_empty(&self) -> bool {
        self.m_Head.is_null()
    }

    /// `BlastSeqLocNew()`
    pub fn push(&mut self, from: i32, to: i32) {
        let head = if self.m_Tail.is_null() { &mut self.m_Head } else { &mut self.m_Tail };
        self.m_Tail = unsafe { blast_seq_loc_new(head, from, to) };
    }

    /// `BlastSeqLocAppend()`
    pub fn append(&mut self, other: CBlastSeqLoc) {
        let tail = other.m_Tail;
        let head = if self.m_Tail.is_null() { &mut self.m_Head } else { &mut self.m_Tail };
        unsafe { blast_seq_loc_append(head, other.release()) };
        self.m_Tail = tail;
    }

    pub fn iter(&self) -> impl Iterator<Item = &SSeqRange> {
        core::iter::successors(unsafe { self.m_Head.as_ref() }, |loc| unsafe { loc.next.as_ref() }).map(|loc| unsafe { &*loc.ssr })
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = &mut SSeqRange> {
        let mut loc = self.m_Head;
        core::iter::from_fn(move || {
            let this = unsafe { loc.as_ref() }?;
            loc = this.next;
            Some(unsafe { &mut *this.ssr })
        })
    }

    /// `BlastSeqLocCombine()`
    pub fn combine(&mut self, link_value: i32) {
        self.m_Tail = null_mut();
        unsafe { blast_seq_loc_combine(&mut self.m_Head, link_value) };
    }

    /// `BlastSeqLoc_RestrictToInterval()`
    pub fn restrict_to_interval(&mut self, from: i32, to: i32) {
        self.m_Tail = null_mut();
        unsafe { blast_seq_loc_restrict_to_interval(&mut self.m_Head, from, to) };
    }

    /// Gives up the ownership.
    pub fn release(self) -> *mut BlastSeqLoc {
        core::mem::ManuallyDrop::new(self).m_Head
    }
}

impl Drop for CBlastSeqLoc {
    fn drop(&mut self) {
        unsafe { blast_seq_loc_free(self.m_Head) };
    }
}

impl CBlastMaskLoc {
    /// `BlastMaskLocNew()`
    pub fn with_size(total: i32) -> Self {
        // Safety: it only allocates
        Self::new(unsafe { blast_mask_loc_new(total) })
    }

    /// Sets the masks of a context
    pub fn set(&mut self, index: usize, locs: CBlastSeqLoc) {
        let this = self.view().expect("the structure exists");
        assert!(index < this.total_size.max(0) as usize);
        // Safety: the array has `total_size` elements
        unsafe {
            let to = this.seqloc_array.add(index);
            blast_seq_loc_free(*to);
            *to = locs.release();
        }
    }
}

impl CSBlastProgress {
    /// `SBlastProgressNew()`. `user_data` is for the function that can stop the search.
    pub fn with_user_data(user_data: *mut c_void) -> Self {
        // Safety: it only allocates, and keeps the pointer
        Self::new(unsafe { s_blast_progress_new(user_data) })
    }

    /// One with the same data for another thread or chunk. None if this is empty
    pub fn renew(&self) -> Option<Self> {
        self.view().map(|progress| Self::with_user_data(progress.user_data))
    }
}

impl CBlastQueryInfo {
    /// `BlastQueryInfoNew()`. None if there isn't enough memory
    pub fn with_queries(program: EBlastProgramType, num_queries: i32) -> Option<Self> {
        // Safety: it only allocates
        let r = Self::new(unsafe { blast_query_info_new(program, num_queries) });
        (!r.get().is_null()).then_some(r)
    }
}

// Safety of the functions: that of `CCoreRef::new()`
impl CCoreRef<'_, BlastQueryInfo> {
    /// `BlastQueryInfoGetEffSearchSpace()`
    pub fn eff_search_space(self, program: EBlastProgramType, query_index: i32) -> i64 {
        assert!((0..self.num_queries).contains(&query_index));
        unsafe { blast_query_info_get_eff_search_space(&*self, program, query_index) }
    }

    /// `QueryInfo_GetSeqBufLen()`
    pub fn seq_buf_len(self) -> u32 {
        unsafe { query_info_get_seq_buf_len(&*self) }
    }

    /// `BlastQueryInfoGetQueryLength()`
    pub fn query_length(self, program: EBlastProgramType, query_index: i32) -> i32 {
        assert!((0..self.num_queries).contains(&query_index));
        unsafe { blast_query_info_get_query_length(&*self, program, query_index) }
    }

    /// `BlastSetup_Validate()` without statistics: is there a valid context?
    pub fn is_any_valid(self) -> bool {
        unsafe { blast_setup_validate(&*self, core::ptr::null()) == 0 }
    }
}

impl CBLAST_SequenceBlk {
    /// `BlastSeqBlkNew()`. None if there isn't enough memory
    pub fn with_nothing() -> Option<Self> {
        let r = Self::default();
        // Safety: it only allocates
        (unsafe { blast_seq_blk_new(r.as_ptr()) } >= 0).then_some(r)
    }

    pub fn length(&self) -> i32 {
        self.view().map_or(0, |blk| blk.length)
    }

    /// `BlastSeqBlkSetSequence()`. The sequence starts at the second byte if there are sentinels, but as in the original it's always set to
    /// this byte: the length has to be right for the use of the sequence.
    pub fn set_sequence(&mut self, sequence: TAutoUint1Ptr, seqlen: i32) {
        assert!(sequence.len() as i64 >= seqlen as i64);
        // Safety: the structure frees it
        unsafe { blast_seq_blk_set_sequence(self.get(), sequence.release(), seqlen) };
    }

    /// `BlastSeqBlkSetCompressedSequence()`
    pub fn set_compressed_sequence(&mut self, sequence: TAutoUint1Ptr) {
        // Safety: the structure frees it
        unsafe { blast_seq_blk_set_compressed_sequence(self.get(), sequence.release()) };
    }

    /// Sets the length, and with `BlastSeqBlkSetSeqRanges()` a copy of the masks
    pub fn set_seq_ranges(&mut self, length: i32, ranges: &mut TSequenceRanges, mask_type: ESubjectMaskingType) {
        let num = ranges.size() as u32 + 1;
        // Safety: the array has one more element than the ranges, and its elements have two numbers as `SSeqRange`
        unsafe {
            (*self.get()).length = length;
            blast_seq_blk_set_seq_ranges(self.get(), ranges.get_data().cast(), num, TRUE, mask_type);
        }
    }

    pub fn set_lcase_mask(&mut self, mask: CBlastMaskLoc) {
        // Safety: the structure frees it
        unsafe {
            (*self.get()).lcase_mask = mask.release();
            (*self.get()).lcase_mask_allocated = TRUE;
        }
    }

    /// For subjects, which don't use them
    pub fn set_no_lcase_mask(&mut self) {
        // Safety: the structure exists
        unsafe {
            (*self.get()).lcase_mask = null_mut();
            (*self.get()).lcase_mask_allocated = FALSE;
        }
    }

    pub fn set_subject_strand(&mut self, strand: i16) {
        // Safety: the structure exists
        unsafe { (*self.get()).subject_strand = strand };
    }

    /// Sets the genetic code to one in the singleton, which keeps it.
    pub fn set_gen_code(&mut self, genetic_code_id: u32) {
        // Safety: the structure exists
        unsafe { (*self.get()).gen_code_string = gen_code_singleton_find(genetic_code_id) };
    }
}

/// `GenCodeSingletonFind()`: is this genetic code in the singleton?
pub fn is_gen_code_known(genetic_code_id: u32) -> bool {
    // Safety: it reads the singleton
    unsafe { !gen_code_singleton_find(genetic_code_id).is_null() }
}

/// `GenCodeSingletonAdd()` of the genetic code with this number, or of none if there is no such code
pub fn add_gen_code(genetic_code_id: u32) -> Result<(), CException> {
    let gc_str = find_genetic_code(genetic_code_id as i32)?;
    // Safety: a genetic code has the 64 codons
    unsafe { gen_code_singleton_add(genetic_code_id, gc_str.as_ref().map_or(core::ptr::null(), |x| x.as_ptr())) };
    Ok(())
}

/// `BLAST_GetTranslation()` with a code of the singleton. For negative frames `query_seq` is the other strand; it starts at the first base.
/// `prot_seq` gets the protein with its sentinels.
pub fn get_translation(query_seq: &[u8], frame: i16, prot_seq: &mut [u8], genetic_code_id: u32) -> Result<i32, CException> {
    let used = (query_seq.len() + 1).saturating_sub(frame.unsigned_abs() as usize);
    if frame == 0 || prot_seq.len() < used / CODON_LENGTH as usize + 2 {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Not enough room for a translation");
    }
    // Safety: the sizes were checked. The function adds one to the sequence of the other strand, and uses only one of them.
    unsafe {
        let genetic_code = gen_code_singleton_find(genetic_code_id);
        if genetic_code.is_null() {
            NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Unknown genetic code ", genetic_code_id.to_string()));
        }
        let query_seq_rev = query_seq.as_ptr().wrapping_sub(1);
        Ok(blast_get_translation(query_seq.as_ptr(), query_seq_rev, query_seq.len() as i32, frame, prot_seq.as_mut_ptr(), genetic_code))
    }
}
