//! A `BlastSeqSrc` of the C core for a Rust object.
//!
//! In the original each source of sequences has C functions that cast the pointer to their data. Here these functions exist once for all types
//! that implement `ISeqSrc`, and the types need no `unsafe`.
use super::blast_aux::CBLAST_SequenceBlk;
use super::core_ref::CCoreRef;
use crate::algo::blast::core::c_array::{CArray, CText, ptr};
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_encoding::*;
use crate::algo::blast::core::blast_seqsrc::*;
use crate::algo::blast::core::blast_seqsrc_impl::*;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::ncbi_std::*;
use ncbi_toolkit::corelib::ncbiexpt::{CException, throw};
use ncbi_toolkit::corelib::string;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::TSequenceRanges;
use core::ffi::CStr;
use core::ops::Deref;

/// The functions of a source of sequences. Exceptions go through the C core to `catch_thrown` in the C++ code that called it, as in the original.
pub trait ISeqSrc: Sized {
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
fn s_ranges(ranges: &BlastSeqSrcSetRangesArg) -> &[[i32; 2]] {
    &ranges.ranges.as_chunks().0[..ranges.num_ranges.max(0) as usize]
}

// Safety of the functions: the core gives a structure with valid pointers or null. The memory of a sequence belongs to its structure if
// the structure says so.
impl CSeqSrcArg<'_> {
    /// `BlastSequenceBlkClean()`
    pub fn clean_sequence(&mut self) {
        if let Some(seq) = &mut self.0.seq {
            blast_sequence_blk_clean(seq);
        }
    }

    pub fn get_ranges(&self) -> Option<&[[i32; 2]]> {
        self.0.ranges.as_deref().map(s_ranges)
    }

    pub fn free_ranges(&mut self) {
        self.0.ranges = None;
    }

    /// `BlastSetUp_SeqBlkNew()`
    ///
    /// # Safety
    /// The sequence has to have the length, after a byte before it if it's the structure's. Else it must exist until `release_sequence()`.
    pub unsafe fn set_sequence(&mut self, buffer: SequenceBuffer, length: i32) {
        blast_set_up_seq_blk_new(buffer, length, &mut self.0.seq);
    }

    /// `BlastSeqBlkSetSeqRanges()` without a copy
    ///
    /// # Safety
    /// The ranges must not change or go away before `release_sequence()`.
    pub unsafe fn set_seq_ranges(&mut self, ranges: &mut TSequenceRanges, mask_type: ESubjectMaskingType) -> bool {
        let Some(seq) = &mut self.0.seq else { return false };
        blast_seq_blk_set_seq_ranges(seq, (ranges.get_data().cast::<SSeqRange>()).as_mut(), ranges.size() as u32 + 1, FALSE, mask_type) == 0
    }

    pub fn with_seq<R>(&mut self, f: impl FnOnce(&mut BLAST_SequenceBlk) -> R) -> Option<R> {
        self.0.seq.as_deref_mut().map(f)
    }

    /// Copies a sequence block, and puts the sequence where the encoding has it.
    pub fn copy_seq_blk(&mut self, seq_blk: &CBLAST_SequenceBlk) {
        let seq_blk = seq_blk.view().expect("the structure exists");
        blast_sequence_blk_copy(&mut self.0.seq, &seq_blk);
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
        self.with_seq(|seq| seq.free_sequence_start());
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
        if self.0.oid_list.len() < oid_list.len() {
            self.0.oid_list = CArray::from(oid_list);
        } else {
            self.0.oid_list[..oid_list.len()].copy_from_slice(oid_list);
        }
        self.0.chunk_sz = oid_list.len() as u32;
    }

    pub fn get_oid_list(&self) -> &[i32] {
        if self.itr_type == eOidList { &self.oid_list[..self.chunk_sz as usize] } else { &[] }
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

/// The functions for the core, with an object
struct SFunctions<T>(T);

impl<T: ISeqSrc + 'static> BlastSeqSrcImpl for SFunctions<T> {
    fn copy(&self) -> Option<Box<dyn BlastSeqSrcImpl>> {
        Some(Box::new(SFunctions(self.0.copy())))
    }
    fn set_number_of_threads(&mut self, n_threads: i32) {
        s_throw(self.0.set_number_of_threads(n_threads));
    }
    fn get_num_seqs(&self) -> i32 {
        self.0.get_num_seqs()
    }
    fn get_num_seqs_stats(&self) -> i32 {
        self.0.get_num_seqs_stats()
    }
    fn get_max_seq_len(&self) -> i32 {
        self.0.get_max_length()
    }
    fn get_min_seq_len(&self) -> i32 {
        self.0.get_min_length()
    }
    fn get_avg_seq_len(&self) -> i32 {
        self.0.get_avg_length()
    }
    fn get_tot_len(&self) -> i64 {
        self.0.get_tot_len()
    }
    fn get_tot_len_stats(&self) -> i64 {
        self.0.get_tot_len_stats()
    }
    fn get_name(&self) -> &CStr {
        self.0.get_name()
    }
    fn get_is_prot(&self) -> Boolean {
        self.0.get_is_prot() as Boolean
    }
    fn get_supports_partial_fetching(&self) -> Boolean {
        self.0.get_supports_partial_fetching() as Boolean
    }
    fn set_seq_range(&mut self, arg: &mut BlastSeqSrcSetRangesArg) {
        s_throw(self.0.set_ranges(arg.oid, s_ranges(arg)));
    }
    fn get_sequence(&mut self, arg: &mut BlastSeqSrcGetSeqArg) -> i16 {
        s_throw(self.0.get_sequence(&mut CSeqSrcArg(arg))) as i16
    }
    fn get_seq_len(&mut self, oid: i32) -> i32 {
        s_throw(self.0.get_seq_len(oid))
    }
    fn release_sequence(&mut self, arg: &mut BlastSeqSrcGetSeqArg) {
        self.0.release_sequence(&mut CSeqSrcArg(arg));
    }
    fn iter_next(&mut self, itr: &mut BlastSeqSrcIterator) -> i32 {
        s_throw(self.0.iterator_next(&mut CSeqSrcItr(itr)))
    }
    fn reset_chunk_iterator(&mut self) {
        self.0.reset_chunk_iterator();
    }
}

/// `BlastSeqSrcNew()`. If there is an `error`, the core gives it to its callers and only frees the object.
pub fn seq_src_new<T: ISeqSrc + 'static>(data: T, error: Option<string>) -> CSeqSrc {
    CSeqSrc(BlastSeqSrc::new(Some(Box::new(SFunctions(data))), error.map(|error| CText::from(&error[..]))))
}

/// `CStructWrapper<BlastSeqSrc>`: owner of a source of sequences.
///
/// One thread at a time can use it: it isn't `Sync`. `copy()` makes one for another thread.
pub struct CSeqSrc(Box<BlastSeqSrc>);

impl CSeqSrc {
    pub fn new(seq_src: Box<BlastSeqSrc>) -> Self {
        CSeqSrc(seq_src)
    }

    /// For the core, which only changes what the structure points to
    pub fn get_pointer(&self) -> *mut BlastSeqSrc {
        core::ptr::from_ref(&*self.0).cast_mut()
    }

    /// `BlastSeqSrcCopy()`
    pub fn copy(&self) -> Self {
        // Safety: there is one
        CSeqSrc(unsafe { blast_seq_src_copy(&*self.0) }.expect("there is one"))
    }

    /// `BlastSeqSrcGetInitError()`. A source with an error has nothing else.
    pub fn get_init_error(&self) -> Option<string> {
        self.0.init_error_str.as_ref().map(|error| error.to_bytes().to_vec())
    }

    /// `BlastSeqSrcGetName()`. Empty if it has none
    pub fn get_name(&self) -> string {
        self.0.get().get_name().to_bytes().to_vec()
    }

    pub fn get_is_prot(&self) -> bool {
        self.0.get().get_is_prot() != 0
    }

    pub fn get_num_seqs(&self) -> i32 {
        self.0.get().get_num_seqs()
    }

    pub fn get_num_seqs_stats(&self) -> i32 {
        self.0.get().get_num_seqs_stats()
    }

    pub fn get_tot_len(&self) -> i64 {
        self.0.get().get_tot_len()
    }

    pub fn get_tot_len_stats(&self) -> i64 {
        self.0.get().get_tot_len_stats()
    }

    pub fn get_seq_len(&self, oid: i32) -> i32 {
        unsafe { blast_seq_src_get_seq_len(self.get_pointer(), oid) }
    }

    pub fn reset_chunk_iterator(&self) {
        unsafe { blast_seq_src_reset_chunk_iterator(self.get_pointer()) };
    }

    pub fn set_number_of_threads(&self, n_threads: i32) {
        unsafe { blast_seq_src_set_number_of_threads(self.get_pointer(), n_threads) };
    }

    /// `BlastSeqSrcIteratorNewEx()`; 0 is the default size of a chunk.
    pub fn iterator(&self, chunk_sz: u32) -> CSeqSrcIterator<'_> {
        CSeqSrcIterator { m_SeqSrc: self, m_Itr: blast_seq_src_iterator_new_ex(chunk_sz) }
    }

    /// To get sequences in an encoding
    pub fn reader(&self, encoding: EBlastEncoding) -> CSeqSrcReader<'_> {
        CSeqSrcReader { m_SeqSrc: self, m_Arg: BlastSeqSrcGetSeqArg { encoding, ..Default::default() } }
    }
}

/// Goes through the numbers of the sequences.
pub struct CSeqSrcIterator<'a> {
    m_SeqSrc: &'a CSeqSrc,
    m_Itr: Box<BlastSeqSrcIterator>,
}

impl CSeqSrcIterator<'_> {
    /// `BlastSeqSrcIteratorNext()`: the next number, `BLAST_SEQSRC_EOF` or `BLAST_SEQSRC_ERROR`
    pub fn next_oid(&mut self) -> i32 {
        // Safety: both exist
        unsafe { blast_seq_src_iterator_next(self.m_SeqSrc.get_pointer(), &mut *self.m_Itr) }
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
            let r = CCoreRef::new(ptr(&self.m_Arg.seq)).map(f);
            blast_seq_src_release_sequence(self.m_SeqSrc.get_pointer(), &mut self.m_Arg);
            r
        }
    }
}

