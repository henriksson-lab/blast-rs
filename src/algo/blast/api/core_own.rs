//! Safe use of the C core's structures that the C++ side owns: sequences, contexts, masks and genetic codes.
use super::blast_aux::*;
use super::blast_exception::CBlastException;
use super::core_ref::*;
use crate::algo::blast::core::c_array::CArray;
use crate::algo::blast::core::blast_def::*;
use crate::algo::blast::core::blast_filter::*;
use crate::algo::blast::core::blast_program::EBlastProgramType;
use crate::algo::blast::core::blast_query_info::*;
use crate::algo::blast::core::blast_setup::blast_setup_validate;
use crate::algo::blast::core::blast_util::*;
use crate::algo::blast::core::gencode_singleton::*;
use crate::algo::blast::core::ncbi_std::TRUE;
use ncbi_toolkit::corelib::ncbiexpt::CException;
use ncbi_toolkit::objtools::blast::seqdb_reader::seqdb::TSequenceRanges;
use ncbi_toolkit::{NCBI_THROW, STR};
use core::ffi::c_void;
use core::ptr::null_mut;

/// `AutoPtr<Uint1, CDeleter<Uint1> >`: a buffer for a sequence, and its length
pub type TAutoUint1Ptr = CArray<u8>;

impl CBlastMaskLoc {
    /// `BlastMaskLocNew()`
    pub fn with_size(total: i32) -> Self {
        // Safety: it only allocates
        unsafe { Self::new(Box::into_raw(blast_mask_loc_new(total))) }
    }

    /// Sets the masks of a context
    pub fn set(&mut self, index: usize, locs: CBlastSeqLoc) {
        // Safety: this object owns the structure
        let this = unsafe { self.get().as_mut() }.expect("the structure exists");
        this.locs_mut()[index] = locs.into_list();
    }
}

impl CSBlastProgress {
    /// `SBlastProgressNew()`. `user_data` is for the function that can stop the search.
    pub fn with_user_data(user_data: *mut c_void) -> Self {
        // Safety: it only allocates, and keeps the pointer
        unsafe { Self::new(Box::into_raw(s_blast_progress_new(user_data))) }
    }

    /// One with the same data for another thread or chunk. None if this is empty
    pub fn renew(&self) -> Option<Self> {
        self.view().map(|progress| Self::with_user_data(progress.user_data))
    }
}

impl CBlastQueryInfo {
    /// `BlastQueryInfoNew()`. None if there isn't enough memory
    pub fn with_queries(program: EBlastProgramType, num_queries: i32) -> Option<Self> {
        // Safety: nothing else has it
        blast_query_info_new(program, num_queries).map(|info| unsafe { Self::new(Box::into_raw(info)) })
    }
}

// Safety of the functions: that of `CCoreRef::new()`
impl CCoreRef<'_, BlastQueryInfo> {
    /// `BlastQueryInfoGetEffSearchSpace()`
    pub fn eff_search_space(self, program: EBlastProgramType, query_index: i32) -> i64 {
        assert!((0..self.num_queries).contains(&query_index));
        blast_query_info_get_eff_search_space(&*self, program, query_index)
    }

    /// `QueryInfo_GetSeqBufLen()`
    pub fn seq_buf_len(self) -> u32 {
        query_info_get_seq_buf_len(&*self)
    }

    /// `BlastQueryInfoGetQueryLength()`
    pub fn query_length(self, program: EBlastProgramType, query_index: i32) -> i32 {
        assert!((0..self.num_queries).contains(&query_index));
        blast_query_info_get_query_length(&*self, program, query_index)
    }

    /// `BlastSetup_Validate()` without statistics: is there a valid context?
    pub fn is_any_valid(self) -> bool {
        unsafe { blast_setup_validate(&*self, core::ptr::null()) == 0 }
    }
}

impl CBLAST_SequenceBlk {
    fn x_get(&mut self) -> &mut BLAST_SequenceBlk {
        // Safety: this object owns the structure
        unsafe { self.get().as_mut() }.expect("the structure exists")
    }

    /// `BlastSeqBlkNew()`. None if there isn't enough memory
    pub fn with_nothing() -> Option<Self> {
        let mut blk = None;
        // Safety: nothing else has it
        (blast_seq_blk_new(&mut blk) >= 0).then(|| unsafe { Self::new(blk.map_or(null_mut(), Box::into_raw)) })
    }

    pub fn length(&self) -> i32 {
        self.view().map_or(0, |blk| blk.length)
    }

    /// `BlastSeqBlkSetSequence()`. The sequence starts at the second byte if there are sentinels, but as in the original it's always set to
    /// this byte: the length has to be right for the use of the sequence.
    pub fn set_sequence(&mut self, sequence: TAutoUint1Ptr, seqlen: i32) {
        assert!(sequence.len() as i64 >= seqlen as i64);
        blast_seq_blk_set_sequence(self.x_get(), sequence, seqlen);
    }

    /// `BlastSeqBlkSetCompressedSequence()`
    pub fn set_compressed_sequence(&mut self, sequence: TAutoUint1Ptr) {
        blast_seq_blk_set_compressed_sequence(self.x_get(), sequence);
    }

    /// Sets the length, and with `BlastSeqBlkSetSeqRanges()` a copy of the masks
    pub fn set_seq_ranges(&mut self, length: i32, ranges: &mut TSequenceRanges, mask_type: ESubjectMaskingType) {
        let num = ranges.size() as u32 + 1;
        // Safety: the array has one more element than the ranges, and its elements have two numbers as `SSeqRange`
        unsafe {
            let blk = self.x_get();
            blk.length = length;
            blast_seq_blk_set_seq_ranges(blk, (ranges.get_data().cast::<SSeqRange>()).as_mut(), num, TRUE, mask_type);
        }
    }

    pub fn set_lcase_mask(&mut self, mask: CBlastMaskLoc) {
        let mask = mask.release();
        // Safety: it owned the structure
        self.x_get().own_lcase_mask((!mask.is_null()).then(|| unsafe { Box::from_raw(mask) }));
    }

    /// For subjects, which don't use them
    pub fn set_no_lcase_mask(&mut self) {
        self.x_get().own_lcase_mask(None);
    }

    pub fn set_subject_strand(&mut self, strand: i16) {
        self.x_get().subject_strand = strand;
    }

    /// Sets the genetic code to one in the singleton, which keeps it.
    pub fn set_gen_code(&mut self, genetic_code_id: u32) {
        self.x_get().gen_code_string = gen_code_singleton_find(genetic_code_id).map_or(null_mut(), |s| s.as_ptr().cast_mut());
    }
}

/// `GenCodeSingletonFind()`: is this genetic code in the singleton?
pub fn is_gen_code_known(genetic_code_id: u32) -> bool {
    gen_code_singleton_find(genetic_code_id).is_some()
}

/// `GenCodeSingletonAdd()` of the genetic code with this number, or of none if there is no such code
pub fn add_gen_code(genetic_code_id: u32) -> Result<(), CException> {
    let gc_str = find_genetic_code(genetic_code_id as i32)?;
    gen_code_singleton_add(genetic_code_id, gc_str.as_ref().and_then(|x| x.first_chunk()));
    Ok(())
}

/// `BLAST_GetTranslation()` with a code of the singleton. For negative frames `query_seq` is the other strand; it starts at the first base.
/// `prot_seq` gets the protein with its sentinels.
pub fn get_translation(query_seq: &[u8], frame: i16, prot_seq: &mut [u8], genetic_code_id: u32) -> Result<i32, CException> {
    let used = (query_seq.len() + 1).saturating_sub(frame.unsigned_abs() as usize);
    if frame == 0 || prot_seq.len() < used / CODON_LENGTH as usize + 2 {
        NCBI_THROW!(CBlastException, eInvalidArgument, "Not enough room for a translation");
    }
    let Some(genetic_code) = gen_code_singleton_find(genetic_code_id) else {
        NCBI_THROW!(CBlastException, eInvalidArgument, STR!("Unknown genetic code ", genetic_code_id.to_string()));
    };
    // Safety: the sizes were checked. The function adds one to the sequence of the other strand, and uses only one of them.
    unsafe {
        let query_seq_rev = query_seq.as_ptr().wrapping_sub(1);
        Ok(blast_get_translation(query_seq.as_ptr(), query_seq_rev, query_seq.len() as i32, frame, prot_seq.as_mut_ptr(), genetic_code.as_ptr()))
    }
}
