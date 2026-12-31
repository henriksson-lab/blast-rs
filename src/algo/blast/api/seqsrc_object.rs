//! A `BlastSeqSrc` of the C core for a Rust object.
//!
//! In the original each source of sequences has C functions that cast the pointer to their data. Here these functions exist once for all types
//! that implement `ISeqSrc`, and the types need no `unsafe`.
use super::blast_aux::{CBLAST_SequenceBlk, CBlastSeqSrcIterator};
use super::core_ref::CCoreRef;
use super::seqsrc_multiseq::s_strdup;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbiexpt::{CException, throw};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::TSequenceRanges;
use core::ffi::{CStr, c_char, c_void};
use core::ops::Deref;
use core::ptr::{NonNull, null_mut};

/// The functions of a source of sequences. Exceptions go through the C core to `catch_thrown` in the C++ code that called it, as in the original.
pub trait ISeqSrc: Sized {
    /// Has it the functions for parts of sequences and for threads?
    const kIsDatabase: bool = false;

    /// The object for another thread
    fn copy(&self) -> Self;
    /// Retrieves the length of the longest sequence.
    fn get_max_length(&self) -> i32;
    /// Retrieves the length of the shortest sequence.
    fn get_min_length(&self) -> i32;
    /// Retrieves the average length of the sequences.
    fn get_avg_length(&self) -> i32;
    /// Retrieves the number of sequences.
    fn get_num_seqs(&self) -> i32;
    /// The number for statistical purposes, zero as there are no alternative statistics
    fn get_num_seqs_stats(&self) -> i32 {
        0
    }
    /// The total length, 0 if this is NOT a database
    fn get_tot_len(&self) -> i64;
    /// The length for statistical purposes, zero as there are no alternative statistics
    fn get_tot_len_stats(&self) -> i64 {
        0
    }
    fn get_name(&self) -> &CStr {
        c""
    }
    /// Answers whether this object is for protein or nucleotide sequences.
    fn get_is_prot(&self) -> bool;
    /// Retrieves the sequence for `args.oid`; the result is one of `BLAST_SEQSRC_*`.
    fn get_sequence(&mut self, args: &mut CSeqSrcArg) -> Result<i32, CException>;
    fn release_sequence(&self, args: &mut CSeqSrcArg);
    /// Retrieves the length of a sequence.
    fn get_seq_len(&self, oid: i32) -> Result<i32, CException>;
    /// Gets the next sequence index, or `BLAST_SEQSRC_EOF`.
    fn iterator_next(&self, itr: &mut CSeqSrcItr) -> Result<i32, CException>;
    fn reset_chunk_iterator(&self) {}

    fn get_supports_partial_fetching(&self) -> bool {
        false
    }
    /// Sets the ranges to fetch, each a begin and an end
    fn set_ranges(&self, _oid: i32, _ranges: &[[i32; 2]]) -> Result<(), CException> {
        Ok(())
    }
    fn set_number_of_threads(&self, _n: i32) -> Result<(), CException> {
        Ok(())
    }
}

/// `BlastSeqSrcGetSeqArg` of a call of the core
pub struct CSeqSrcArg<'a>(&'a mut BlastSeqSrcGetSeqArg);

impl Deref for CSeqSrcArg<'_> {
    type Target = BlastSeqSrcGetSeqArg;
    fn deref(&self) -> &BlastSeqSrcGetSeqArg {
        self.0
    }
}

/// `args.ranges`, each a begin and an end
unsafe fn s_ranges<'a>(ranges: *const BlastSeqSrcSetRangesArg) -> Option<&'a [[i32; 2]]> {
    // Safety: the core has two numbers for each range
    let ranges = ranges.as_ref()?;
    if ranges.num_ranges <= 0 {
        return Some(&[]);
    }
    Some(core::slice::from_raw_parts(ranges.ranges.cast(), ranges.num_ranges as usize))
}

// Safety of the functions: the core gives a structure with valid pointers or null. The memory of a sequence belongs to its structure if
// the structure says so.
impl CSeqSrcArg<'_> {
    /// `BlastSequenceBlkClean()`
    pub fn clean_sequence(&mut self) {
        unsafe { blast_sequence_blk_clean(self.0.seq) };
    }

    pub fn get_ranges(&self) -> Option<&[[i32; 2]]> {
        unsafe { s_ranges(self.0.ranges) }
    }

    pub fn free_ranges(&mut self) {
        self.0.ranges = unsafe { blast_seq_src_set_ranges_arg_free(self.0.ranges) };
    }

    /// `BlastSetUp_SeqBlkNew()`
    ///
    /// # Safety
    /// The sequence has to have the length, after a byte before it if it's allocated. The structure gets the memory if it's `allocated` with
    /// malloc, else it must exist until `release_sequence()`.
    pub unsafe fn set_sequence(&mut self, buffer: *const u8, length: i32, allocated: bool) {
        blast_set_up_seq_blk_new(buffer, length, &mut self.0.seq, allocated as Boolean);
    }

    /// `BlastSeqBlkSetSeqRanges()` without a copy
    ///
    /// # Safety
    /// The ranges must not change or go away before `release_sequence()`.
    pub unsafe fn set_seq_ranges(&mut self, ranges: &mut TSequenceRanges, mask_type: ESubjectMaskingType) -> bool {
        blast_seq_blk_set_seq_ranges(self.0.seq, ranges.get_data().cast(), ranges.size() as u32 + 1, FALSE, mask_type) == 0
    }

    pub fn with_seq<R>(&mut self, f: impl FnOnce(&mut BLAST_SequenceBlk) -> R) -> Option<R> {
        unsafe { self.0.seq.as_mut() }.map(f)
    }

    /// Copies a sequence block, and puts the sequence where the encoding has it.
    pub fn copy_seq_blk(&mut self, seq_blk: &CBLAST_SequenceBlk) {
        unsafe { blast_sequence_blk_copy(&mut self.0.seq, seq_blk.get()) };
        let (encoding, oid) = (self.encoding, self.oid);
        self.with_seq(|seq| {
            // If this is a nucleotide sequence, and it is the traceback stage, we need the uncompressed buffer,
            // stored in the 'sequence_start' pointer. That buffer has an extra sentinel byte for blastn, but no
            // sentinel byte for translated programs.
            if encoding == eBlastEncodingNucleotide {
                seq.sequence = seq.sequence_start.wrapping_add(1);
            } else if encoding == eBlastEncodingNcbi4na {
                seq.sequence = seq.sequence_start;
            }

            // these are not applicable to encode subject masks, instead seq_ranges should be utilized
            debug_assert!(seq.lcase_mask.is_null());
            debug_assert!(seq.lcase_mask_allocated == 0);

            seq.oid = oid;
        });
    }

    /// Deallocates the uncompressed sequence buffer if necessary.
    pub fn free_sequence_start(&mut self) {
        self.with_seq(|seq| {
            if seq.sequence_start_allocated != 0 {
                unsafe { sfree!(seq.sequence_start) };
            }
        });
    }
}

/// `BlastSeqSrcIterator` of a call of the core
pub struct CSeqSrcItr<'a>(&'a mut BlastSeqSrcIterator);

impl Deref for CSeqSrcItr<'_> {
    type Target = BlastSeqSrcIterator;
    fn deref(&self) -> &BlastSeqSrcIterator {
        self.0
    }
}

impl CSeqSrcItr<'_> {
    pub fn set_current_pos(&mut self, current_pos: u32) {
        self.0.current_pos = current_pos;
    }

    pub fn set_itr_type(&mut self, itr_type: BlastSeqSrcItrType) {
        self.0.itr_type = itr_type;
    }

    pub fn set_oid_range(&mut self, oid_range: [i32; 2]) {
        self.0.oid_range = oid_range;
    }

    pub fn set_oid_list(&mut self, oid_list: &[i32]) {
        self.0.itr_type = eOidList;
        let new_sz = oid_list.len() as u32;
        // Safety: the array has room for a chunk, and was allocated with malloc
        unsafe {
            if self.0.chunk_sz < new_sz {
                sfree!(self.0.oid_list);
                self.0.oid_list = libc::malloc(size_of_val(oid_list)).cast();
            }
            core::ptr::copy_nonoverlapping(oid_list.as_ptr(), self.0.oid_list, oid_list.len());
        }
        self.0.chunk_sz = new_sz;
    }

    pub fn get_oid_list(&self) -> &[i32] {
        // Safety: `set_oid_list()` filled the array
        if self.itr_type == eOidList && !self.oid_list.is_null() { unsafe { core::slice::from_raw_parts(self.oid_list, self.chunk_sz as usize) } } else { &[] }
    }

    /// For sources whose indices are 0 up to the number of sequences: mirrors the database iteration interface. Next chunk of indices
    /// retrieval is really just a check that current index has not reached the end.
    pub fn next_index(&mut self, num_seqs: u32) -> i32 {
        if self.current_pos == u32::MAX {
            self.set_current_pos(0);
        }
        if self.current_pos >= num_seqs {
            return BLAST_SEQSRC_EOF;
        }
        self.set_current_pos(self.current_pos + 1);
        self.current_pos as i32 - 1
    }
}

fn s_throw<T>(r: Result<T, CException>) -> T {
    r.unwrap_or_else(|e| throw(e))
}

/// The functions for the core. Safety: it calls them with the object of the `BlastSeqSrc`, with one thread at a time for a copy, and with valid
/// arguments.
struct SFunctions<T>(T);

impl<T: ISeqSrc> SFunctions<T> {
    unsafe fn data<'a>(handle: *mut c_void) -> &'a T {
        &*handle.cast()
    }
    unsafe extern "C-unwind" fn get_max_length(handle: *mut c_void, _: *mut c_void) -> i32 {
        Self::data(handle).get_max_length()
    }
    unsafe extern "C-unwind" fn get_min_length(handle: *mut c_void, _: *mut c_void) -> i32 {
        Self::data(handle).get_min_length()
    }
    unsafe extern "C-unwind" fn get_avg_length(handle: *mut c_void, _: *mut c_void) -> i32 {
        Self::data(handle).get_avg_length()
    }
    unsafe extern "C-unwind" fn get_num_seqs(handle: *mut c_void, _: *mut c_void) -> i32 {
        Self::data(handle).get_num_seqs()
    }
    unsafe extern "C-unwind" fn get_num_seqs_stats(handle: *mut c_void, _: *mut c_void) -> i32 {
        Self::data(handle).get_num_seqs_stats()
    }
    unsafe extern "C-unwind" fn get_tot_len(handle: *mut c_void, _: *mut c_void) -> i64 {
        Self::data(handle).get_tot_len()
    }
    unsafe extern "C-unwind" fn get_tot_len_stats(handle: *mut c_void, _: *mut c_void) -> i64 {
        Self::data(handle).get_tot_len_stats()
    }
    unsafe extern "C-unwind" fn get_name(handle: *mut c_void, _: *mut c_void) -> *const c_char {
        Self::data(handle).get_name().as_ptr()
    }
    unsafe extern "C-unwind" fn get_is_prot(handle: *mut c_void, _: *mut c_void) -> Boolean {
        Self::data(handle).get_is_prot() as Boolean
    }
    unsafe extern "C-unwind" fn get_supports_partial_fetching(handle: *mut c_void, _: *mut c_void) -> Boolean {
        Self::data(handle).get_supports_partial_fetching() as Boolean
    }
    unsafe extern "C-unwind" fn set_ranges(handle: *mut c_void, args: *mut BlastSeqSrcSetRangesArg) {
        if let Some(ranges) = s_ranges(args) {
            s_throw(Self::data(handle).set_ranges((*args).oid, ranges));
        }
    }
    unsafe extern "C-unwind" fn get_sequence(handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) -> i16 {
        match (handle.cast::<T>().as_mut(), args.as_mut()) {
            (Some(data), Some(args)) => s_throw(data.get_sequence(&mut CSeqSrcArg(args))) as i16,
            _ => BLAST_SEQSRC_ERROR as i16,
        }
    }
    unsafe extern "C-unwind" fn release_sequence(handle: *mut c_void, args: *mut BlastSeqSrcGetSeqArg) {
        Self::data(handle).release_sequence(&mut CSeqSrcArg(&mut *args))
    }
    unsafe extern "C-unwind" fn get_seq_len(handle: *mut c_void, args: *mut c_void) -> i32 {
        s_throw(Self::data(handle).get_seq_len(*args.cast()))
    }
    unsafe extern "C-unwind" fn iterator_next(handle: *mut c_void, itr: *mut BlastSeqSrcIterator) -> i32 {
        s_throw(Self::data(handle).iterator_next(&mut CSeqSrcItr(&mut *itr)))
    }
    unsafe extern "C-unwind" fn reset_chunk_iterator(handle: *mut c_void) {
        Self::data(handle).reset_chunk_iterator();
    }
    unsafe extern "C-unwind" fn set_number_of_threads(handle: *mut c_void, n: i32) {
        s_throw(Self::data(handle).set_number_of_threads(n));
    }

    /// Destructor: frees the object
    unsafe extern "C-unwind" fn free(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
        if !seq_src.is_null() {
            drop(Box::from_raw(_blast_seq_src_impl_get_data_structure(seq_src).cast::<T>()));
        }
        null_mut()
    }

    /// Copier: `seq_src` is a copy of the structure, which gets an object of its own.
    unsafe extern "C-unwind" fn copy(seq_src: *mut BlastSeqSrc) -> *mut BlastSeqSrc {
        if !seq_src.is_null() {
            let data = Self::data(_blast_seq_src_impl_get_data_structure(seq_src)).copy();
            _blast_seq_src_impl_set_data_structure(seq_src, Box::into_raw(Box::new(data)).cast());
        }
        seq_src
    }

    /// Constructor. `args` is an `Option` with the object and an error message.
    unsafe extern "C-unwind" fn new(retval: *mut BlastSeqSrc, args: *mut c_void) -> *mut BlastSeqSrc {
        unsafe {
            let (data, error) = (*args.cast::<Option<(T, Option<string>)>>()).take().expect("called once");
            if let Some(error) = error {
                _blast_seq_src_impl_set_init_error_str(retval, s_strdup(&error));
            }
            _blast_seq_src_impl_set_data_structure(retval, Box::into_raw(Box::new(data)).cast());
            _blast_seq_src_impl_set_delete_fn_ptr(retval, Some(Self::free));
            _blast_seq_src_impl_set_copy_fn_ptr(retval, Some(Self::copy));
            _blast_seq_src_impl_set_get_num_seqs(retval, Some(Self::get_num_seqs));
            _blast_seq_src_impl_set_get_num_seqs_stats(retval, Some(Self::get_num_seqs_stats));
            _blast_seq_src_impl_set_get_max_seq_len(retval, Some(Self::get_max_length));
            _blast_seq_src_impl_set_get_min_seq_len(retval, Some(Self::get_min_length));
            _blast_seq_src_impl_set_get_avg_seq_len(retval, Some(Self::get_avg_length));
            _blast_seq_src_impl_set_get_tot_len(retval, Some(Self::get_tot_len));
            _blast_seq_src_impl_set_get_tot_len_stats(retval, Some(Self::get_tot_len_stats));
            _blast_seq_src_impl_set_get_name(retval, Some(Self::get_name));
            _blast_seq_src_impl_set_get_is_prot(retval, Some(Self::get_is_prot));
            _blast_seq_src_impl_set_get_sequence(retval, Some(Self::get_sequence));
            _blast_seq_src_impl_set_get_seq_len(retval, Some(Self::get_seq_len));
            _blast_seq_src_impl_set_iter_next(retval, Some(Self::iterator_next));
            _blast_seq_src_impl_set_reset_chunk_iterator(retval, Some(Self::reset_chunk_iterator));
            _blast_seq_src_impl_set_release_sequence(retval, Some(Self::release_sequence));
            if T::kIsDatabase {
                _blast_seq_src_impl_set_get_supports_partial_fetching(retval, Some(Self::get_supports_partial_fetching));
                _blast_seq_src_impl_set_set_seq_range(retval, Some(Self::set_ranges));
                _blast_seq_src_impl_set_set_number_of_threads(retval, Some(Self::set_number_of_threads));
            }
        }
        retval
    }
}

/// `BlastSeqSrcNew()`. If there is an `error`, the core gives it to its callers and only frees the object.
pub fn seq_src_new<T: ISeqSrc>(data: T, error: Option<string>) -> CSeqSrc {
    let mut args = Some((data, error));
    let bssn_info = BlastSeqSrcNewInfo { constructor: Some(SFunctions::<T>::new), ctor_argument: (&raw mut args).cast() };
    // Safety: the constructor gets the type it expects
    unsafe { CSeqSrc::from_ptr(blast_seq_src_new(&bssn_info)) }.expect("enough memory")
}

/// `CStructWrapper<BlastSeqSrc>`: owner of a source of sequences.
///
/// One thread at a time can use it: it isn't `Sync`. `copy()` makes one for another thread.
pub struct CSeqSrc(NonNull<BlastSeqSrc>);

// Safety of the functions: that of `from_ptr()`
impl CSeqSrc {
    /// Takes ownership. None if the pointer is null.
    ///
    /// # Safety
    /// It has to come from `BlastSeqSrcNew()`, with all functions that the core needs, and nothing else may free it.
    pub unsafe fn from_ptr(p: *mut BlastSeqSrc) -> Option<Self> {
        NonNull::new(p).map(CSeqSrc)
    }

    pub fn get_pointer(&self) -> *mut BlastSeqSrc {
        self.0.as_ptr()
    }

    /// `BlastSeqSrcCopy()`
    pub fn copy(&self) -> Self {
        unsafe { Self::from_ptr(blast_seq_src_copy(self.get_pointer())) }.expect("enough memory")
    }

    /// `BlastSeqSrcGetInitError()`. A source with an error has nothing else.
    pub fn get_init_error(&self) -> Option<string> {
        unsafe {
            let error_str = blast_seq_src_get_init_error(self.get_pointer());
            if error_str.is_null() {
                return None;
            }
            let msg = CStr::from_ptr(error_str).to_bytes().to_vec();
            libc::free(error_str.cast());
            Some(msg)
        }
    }

    /// `BlastSeqSrcGetName()`. Empty if it has none
    pub fn get_name(&self) -> string {
        unsafe {
            let name = blast_seq_src_get_name(self.get_pointer());
            if name.is_null() { string::new() } else { CStr::from_ptr(name).to_bytes().to_vec() }
        }
    }

    pub fn get_is_prot(&self) -> bool {
        unsafe { blast_seq_src_get_is_prot(self.get_pointer()) != 0 }
    }

    pub fn get_num_seqs(&self) -> i32 {
        unsafe { blast_seq_src_get_num_seqs(self.get_pointer()) }
    }

    pub fn get_num_seqs_stats(&self) -> i32 {
        unsafe { blast_seq_src_get_num_seqs_stats(self.get_pointer()) }
    }

    pub fn get_tot_len(&self) -> i64 {
        unsafe { blast_seq_src_get_tot_len(self.get_pointer()) }
    }

    pub fn get_tot_len_stats(&self) -> i64 {
        unsafe { blast_seq_src_get_tot_len_stats(self.get_pointer()) }
    }

    pub fn get_seq_len(&self, mut oid: i32) -> i32 {
        unsafe { blast_seq_src_get_seq_len(self.get_pointer(), (&raw mut oid).cast()) }
    }

    pub fn reset_chunk_iterator(&self) {
        unsafe { blast_seq_src_reset_chunk_iterator(self.get_pointer()) };
    }

    pub fn set_number_of_threads(&self, n_threads: i32) {
        unsafe { blast_seq_src_set_number_of_threads(self.get_pointer(), n_threads) };
    }

    /// `BlastSeqSrcIteratorNewEx()`; 0 is the default size of a chunk.
    pub fn iterator(&self, chunk_sz: u32) -> CSeqSrcIterator<'_> {
        // Safety: it only allocates
        CSeqSrcIterator { m_SeqSrc: self, m_Itr: unsafe { CBlastSeqSrcIterator::new(blast_seq_src_iterator_new_ex(chunk_sz)) } }
    }

    /// To get sequences in an encoding
    pub fn reader(&self, encoding: EBlastEncoding) -> CSeqSrcReader<'_> {
        // Safety: zeros and null pointers are what a new structure has
        let mut seq_arg: BlastSeqSrcGetSeqArg = unsafe { core::mem::zeroed() };
        seq_arg.encoding = encoding;
        CSeqSrcReader { m_SeqSrc: self, m_Arg: seq_arg }
    }
}

impl Drop for CSeqSrc {
    fn drop(&mut self) {
        unsafe { blast_seq_src_free(self.get_pointer()) };
    }
}

/// Goes through the numbers of the sequences.
pub struct CSeqSrcIterator<'a> {
    m_SeqSrc: &'a CSeqSrc,
    m_Itr: CBlastSeqSrcIterator,
}

impl CSeqSrcIterator<'_> {
    /// `BlastSeqSrcIteratorNext()`: the next number, `BLAST_SEQSRC_EOF` or `BLAST_SEQSRC_ERROR`
    pub fn next_oid(&mut self) -> i32 {
        // Safety: both exist
        unsafe { blast_seq_src_iterator_next(self.m_SeqSrc.get_pointer(), self.m_Itr.get()) }
    }
}

/// Reads sequences, one after the other into the same structure.
pub struct CSeqSrcReader<'a> {
    m_SeqSrc: &'a CSeqSrc,
    m_Arg: BlastSeqSrcGetSeqArg,
}

impl CSeqSrcReader<'_> {
    /// `BlastSeqSrcGetSequence()`, and `BlastSeqSrcReleaseSequence()` after `f` is done with it. None if there is no such sequence.
    pub fn with_sequence<R>(&mut self, oid: i32, f: impl FnOnce(CCoreRef<BLAST_SequenceBlk>) -> R) -> Option<R> {
        self.m_Arg.oid = oid;
        // Safety: the source fills the structure, which is only read until the sequence is released
        unsafe {
            if blast_seq_src_get_sequence(self.m_SeqSrc.get_pointer(), &mut self.m_Arg) < 0 {
                return None;
            }
            let r = CCoreRef::new(self.m_Arg.seq).map(f);
            blast_seq_src_release_sequence(self.m_SeqSrc.get_pointer(), &mut self.m_Arg);
            r
        }
    }
}

impl Drop for CSeqSrcReader<'_> {
    fn drop(&mut self) {
        // Safety: this object owns the structure
        unsafe { blast_sequence_blk_free(self.m_Arg.seq) };
    }
}
