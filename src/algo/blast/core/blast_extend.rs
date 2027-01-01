//! Port of `include/algo/blast/core/blast_extend.h` and `src/algo/blast/core/blast_extend.c` (NCBI BLAST+ 2.17.0).

use core::ptr::null_mut;
use ncbi_toolkit::c_compat::qsort_array;
use crate::algo::blast::core::c_array::{CArray, Zeros};
use crate::algo::blast::core::blast_def::{BLAST_CMP, BlastOffsetPair, BlastOffsetPair_qs_offsets};
use crate::algo::blast::core::blast_parameters::{BlastInitialWordParameters, eDiagHash};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, TRUE};

// ===== include/algo/blast/core/blast_extend.h =====

/// Number of hash buckets in BLAST_DiagHash
pub const DIAGHASH_NUM_BUCKETS: i32 = 512;

/// Default hash chain length
pub const DIAGHASH_CHAIN_LENGTH: i32 = 256;

/// Structure for keeping last hit information for a diagonal
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct DiagStruct {
    /// C bitfields: `last_hit:31`, `flag:1`.
    pub bits_last_hit_flag: u32,
}

impl DiagStruct {
    /// Offset of the last hit
    #[inline(always)]
    pub fn last_hit(&self) -> i32 {
        ((self.bits_last_hit_flag << 1) as i32) >> 1
    }
    #[inline(always)]
    pub fn set_last_hit(&mut self, v: i32) {
        self.bits_last_hit_flag = (self.bits_last_hit_flag & !0x7fffffff) | (((v as u32) << 0) & 0x7fffffff);
    }
    /// Reset the next extension?
    #[inline(always)]
    pub fn flag(&self) -> u32 {
        (self.bits_last_hit_flag >> 31) & 0x1
    }
    #[inline(always)]
    pub fn set_flag(&mut self, v: u32) {
        self.bits_last_hit_flag = (self.bits_last_hit_flag & !0x80000000) | (((v as u32) << 31) & 0x80000000);
    }
}

/// Structure for keeping last hit information for a diagonal in a hash table, when
/// eRight or eRightAndLeft methods are used for initial hit extension.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct DiagHashCell {
    /// This hit's diagonal
    pub diag: i32,
    /// C bitfields: `level:31`, `hit_saved:1`.
    pub bits_level_hit_saved: u32,
    /// The length of last hit
    pub hit_len: i32,
    /// Offset of next element in the chain
    pub next: u32,
}

impl DiagHashCell {
    /// This hit's offset in the subject sequence
    #[inline(always)]
    pub fn level(&self) -> i32 {
        ((self.bits_level_hit_saved << 1) as i32) >> 1
    }
    #[inline(always)]
    pub fn set_level(&mut self, v: i32) {
        self.bits_level_hit_saved = (self.bits_level_hit_saved & !0x7fffffff) | (((v as u32) << 0) & 0x7fffffff);
    }
    /// Whether or not this hit has been saved
    #[inline(always)]
    pub fn hit_saved(&self) -> u32 {
        (self.bits_level_hit_saved >> 31) & 0x1
    }
    #[inline(always)]
    pub fn set_hit_saved(&mut self, v: u32) {
        self.bits_level_hit_saved = (self.bits_level_hit_saved & !0x80000000) | (((v as u32) << 31) & 0x80000000);
    }
}

/// Structure containing parameters needed for initial word extension.
/// Only one copy of this structure is needed, regardless of how many
/// contexts there are.
#[repr(C)]
#[derive(Default)]
pub struct BLAST_DiagTable {
    /// Array to hold latest hits and their
    /// lengths for all diagonals
    pub hit_level_array: Option<CArray<DiagStruct>>,
    /// Array to hold the lengthof the latest hit
    pub hit_len_array: Option<CArray<u8>>,
    /// Smallest power of 2 longer than query length
    pub diag_array_length: i32,
    /// Used to mask off everything above
    /// min_diag_length (mask = min_diag_length-1).
    pub diag_mask: i32,
    /// "offset" added to query and subject position
    /// so that "last_hit" doesn't have
    /// to be zeroed out every time.
    pub offset: i32,
    /// The "window" size, within which two (or more)
    /// hits must be found in order to be extended.
    pub window: i32,
    /// Used by BlastExtendWordNew to decide whether
    /// or not to prepare the structure for multiple-hit
    /// type searches. If TRUE, multiple hits are not
    /// neccessary, but possible.
    pub multiple_hits: Boolean,
    /// The actual window used if the multiple
    /// hits method was used and a hit was found.
    pub actual_window: i32,
}

// SAFETY: a number
unsafe impl Zeros for DiagStruct {}

impl BLAST_DiagTable {
    /// The latest hits, for the word finders
    #[inline]
    pub fn levels(&self) -> *mut DiagStruct {
        self.hit_level_array.as_ref().map_or(null_mut(), CArray::raw)
    }

    /// The lengths of the latest hits; null if there is no window
    #[inline]
    pub fn lengths(&self) -> *mut u8 {
        self.hit_len_array.as_ref().map_or(null_mut(), CArray::raw)
    }
}

/// Track initial word matches using hashing with chaining. Can be used in blastn.
#[repr(C)]
#[derive(Default)]
pub struct BLAST_DiagHash {
    /// Number of buckets to be used for storing hit offsets
    pub num_buckets: u32,
    /// Number of occupied elements
    pub occupancy: u32,
    /// Total number of elements
    pub capacity: u32,
    /// Array of offsets to heads of chains.
    pub backbone: Option<CArray<u32>>,
    /// Array of data cells.
    pub chain: Option<CArray<DiagHashCell>>,
    /// "offset" added to query and subject position so that "last_hit" doesn't have to be zeroed out every time.
    pub offset: i32,
    /// The "window" size, within which two (or more) hits must be found in order to be extended.
    pub window: i32,
}

impl BLAST_DiagHash {
    /// The heads of the chains, for the word finders
    #[inline]
    pub fn heads(&self) -> *mut u32 {
        self.backbone.as_ref().map_or(null_mut(), CArray::raw)
    }

    /// The cells of the chains, for the word finders
    #[inline]
    pub fn cells(&self) -> *mut DiagHashCell {
        self.chain.as_ref().map_or(null_mut(), CArray::raw)
    }
}

/// Structure for keeping initial word extension information
#[repr(C)]
#[derive(Default)]
pub struct Blast_ExtendWord {
    /// Diagonal array and related parameters
    pub diag_table: Option<Box<BLAST_DiagTable>>,
    /// Hash table and related parameters
    pub hash_table: Option<Box<BLAST_DiagHash>>,
}

/// Minimal size of an array of initial word hits, allocated up front.
pub const MIN_INIT_HITLIST_SIZE: i32 = 100;

/// Structure to hold ungapped alignment information
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct BlastUngappedData {
    /// Start of the ungapped alignment in query
    pub q_start: i32,
    /// Start of the ungapped alignment in subject
    pub s_start: i32,
    /// Length of the ungapped alignment
    pub length: i32,
    /// Score of the ungapped alignment
    pub score: i32,
}

/// Structure to hold the initial HSP information
#[repr(C)]
#[derive(Clone, Default)]
pub struct BlastInitHSP {
    /// Offsets in query and subject, or, in PHI
    /// BLAST, start and end of pattern in subject.
    pub offsets: BlastOffsetPair,
    /// Pointer to a structure holding
    /// ungapped alignment information
    pub ungapped_data: Option<Box<BlastUngappedData>>,
}

impl BlastInitHSP {
    /// The ungapped alignment, where there has to be one
    #[inline]
    pub fn ungapped(&self) -> &BlastUngappedData {
        self.ungapped_data.as_deref().expect("there is an ungapped alignment")
    }

    /// As `ungapped()`
    #[inline]
    pub fn ungapped_mut(&mut self) -> &mut BlastUngappedData {
        self.ungapped_data.as_deref_mut().expect("there is an ungapped alignment")
    }
}

/// Structure to hold all initial HSPs for a given subject sequence
#[repr(C)]
#[derive(Default)]
pub struct BlastInitHitList {
    /// Total number of hits currently saved
    pub total: i32,
    /// Available size of the offsets array
    pub allocated: i32,
    /// Array of offset pairs, possibly with
    /// scores
    pub init_hsp_array: Option<CArray<BlastInitHSP>>,
    /// Can the init_hsp_array be reallocated?
    pub do_not_reallocate: Boolean,
}

impl BlastInitHitList {
    /// The array, for loops over the first `total`
    #[inline]
    pub fn hsps(&self) -> *mut BlastInitHSP {
        self.init_hsp_array.as_ref().map_or(null_mut(), CArray::raw)
    }

    /// The hits that are saved
    #[inline]
    pub fn saved(&mut self) -> &mut [BlastInitHSP] {
        self.init_hsp_array.as_deref_mut().map_or(&mut [], |hsps| &mut hsps[..self.total as usize])
    }
}

/// Allocates memory for the BLAST_DiagTable*. This function also
/// sets many of the parametes such as diag_array_length etc.
/// @param qlen Length of the query [in]
/// @param multiple_hits Specifies whether multiple hits method is used [in]
/// @param window_size The max. distance between two hits that are extended [in]
/// @return The allocated BLAST_DiagTable structure
pub fn s_blast_diag_table_new(qlen: i32, multiple_hits: Boolean, window_size: i32) -> Box<BLAST_DiagTable> {
    let mut diag_array_length: i32;

    diag_array_length = 1;
    /* What power of 2 is just longer than the query? */
    while diag_array_length < qlen + window_size {
        diag_array_length = diag_array_length << 1;
    }
    /* These are used in the word finders to shift and mask
    rather than dividing and taking the remainder. */
    Box::new(BLAST_DiagTable {
        diag_array_length,
        diag_mask: diag_array_length - 1,
        multiple_hits,
        offset: window_size,
        window: window_size,
        ..Default::default()
    })
}

/// Reset the diagonal array structure. Used when offset has wrapped around.
/// @param diag pointer to the diagonal array structure [in]
pub fn s_blast_diag_clear(diag: &mut BLAST_DiagTable) -> i32 {
    diag.offset = diag.window;

    for diag_struct in diag.hit_level_array.as_deref_mut().unwrap_or_default() {
        diag_struct.set_flag(0);
        diag_struct.set_last_hit(-diag.window);
    }
    if let Some(hit_len_array) = &mut diag.hit_len_array {
        hit_len_array.fill(0);
    }
    0
}

/// Description in blast_extend.h
pub unsafe extern "C-unwind" fn blast_extend_word_new(
    query_length: u32,
    word_params: *const BlastInitialWordParameters,
    ewp_ptr: &mut Option<Box<Blast_ExtendWord>>,
) -> i16 {
    let mut ewp = Box::<Blast_ExtendWord>::default();
    let window_size: i32 = (*(*word_params).options).window_size;

    *ewp_ptr = None;

    if (*word_params).container_type == eDiagHash {
        ewp.hash_table = Some(Box::new(BLAST_DiagHash {
            num_buckets: DIAGHASH_NUM_BUCKETS as u32,
            backbone: Some(CArray::with_defaults(DIAGHASH_NUM_BUCKETS as usize)),
            capacity: DIAGHASH_CHAIN_LENGTH as u32,
            chain: Some(CArray::with_defaults(DIAGHASH_CHAIN_LENGTH as usize)),
            occupancy: 1,
            window: window_size,
            offset: window_size,
        }));
    } else {
        /* container_type == eDiagArray */
        let multiple_hits: Boolean = (window_size > 0) as Boolean;

        let mut diag_table = s_blast_diag_table_new(query_length as i32, multiple_hits, window_size);
        /* Allocate the buffer to be used for diagonal array. */
        diag_table.hit_level_array = CArray::zeroed(diag_table.diag_array_length as usize);
        if window_size != 0 {
            diag_table.hit_len_array = CArray::zeroed(diag_table.diag_array_length as usize);
        }
        if diag_table.hit_level_array.is_none() {
            return -1;
        }
        ewp.diag_table = Some(diag_table);
    }
    *ewp_ptr = Some(ewp);

    0
}

/// Update the word extension structure after scanning of each subject sequence
/// @param ewp The structure holding word extension information [in] [out]
/// @param subject_length The length of the subject sequence that has just been
///        processed [in]
pub unsafe extern "C-unwind" fn blast_extend_word_exit(ewp: *mut Blast_ExtendWord, subject_length: i32) -> i16 {
    let Some(ewp) = ewp.as_mut() else {
        return -1;
    };

    if let Some(diag_table) = &mut ewp.diag_table {
        if diag_table.offset >= INT4_MAX / 4 {
            diag_table.offset = diag_table.window;
            s_blast_diag_clear(diag_table);
        } else {
            diag_table.offset += subject_length + diag_table.window;
        }
    } else if let Some(hash_table) = &mut ewp.hash_table {
        if hash_table.offset >= INT4_MAX / 4 {
            hash_table.occupancy = 1;
            hash_table.offset = hash_table.window;
            hash_table.backbone.as_deref_mut().unwrap_or_default().fill(0);
        } else {
            hash_table.offset += subject_length + hash_table.window;
        }
    }
    0
}

pub extern "C-unwind" fn blast_init_hit_list_new() -> Box<BlastInitHitList> {
    Box::new(BlastInitHitList {
        allocated: MIN_INIT_HITLIST_SIZE,
        init_hsp_array: Some(CArray::with_defaults(MIN_INIT_HITLIST_SIZE as usize)),
        ..Default::default()
    })
}

/// Free the ungapped data substructures and reset initial HSP count to 0
pub extern "C-unwind" fn blast_init_hit_list_reset(init_hitlist: &mut BlastInitHitList) {
    for init_hsp in init_hitlist.saved() {
        init_hsp.ungapped_data = None;
    }
    init_hitlist.total = 0;
}

/// empty an init hitlist but do not deallocate the base structure
/// @param hi list of initial hits to clean [in][out]
pub extern "C-unwind" fn s_blast_init_hit_list_clean(hi: &mut BlastInitHitList) {
    blast_init_hit_list_reset(hi);
    hi.init_hsp_array = None;
}

/// Move the contents of a BlastInitHitList structure.
/// @param dst Destination hitlist [in][out]
/// @param src Source hitlist (gets emptied of hits) [in][out]
pub extern "C-unwind" fn blast_init_hit_list_move(dst: &mut BlastInitHitList, src: &mut BlastInitHitList) {
    debug_assert!(dst.do_not_reallocate == 0);

    s_blast_init_hit_list_clean(dst);
    *dst = BlastInitHitList { init_hsp_array: src.init_hsp_array.take(), ..*src };
    src.allocated = 0;
    src.total = src.allocated;
}

/// Callback for sorting an array of initial HSP structures (not pointers to
/// structures!) by score.
pub fn score_compare_match(h1: &BlastInitHSP, h2: &BlastInitHSP) -> i32 {
    let mut result: i32 = 0;

    /* Check if ungapped_data substructures are initialized. If not, move
    those array elements to the end. In reality this should never happen. */
    let (u1, u2) = match (&h1.ungapped_data, &h2.ungapped_data) {
        (None, None) => return 0,
        (None, Some(_)) => return 1,
        (Some(_), None) => return -1,
        (Some(u1), Some(u2)) => (u1, u2),
    };

    if 0 == ({
        result = BLAST_CMP(u2.score, u1.score);
        result
    }) && 0
        == ({
            result = BLAST_CMP(u1.s_start, u2.s_start);
            result
        })
        && 0 == ({
            result = BLAST_CMP(u2.length, u1.length);
            result
        })
        && 0 == ({
            result = BLAST_CMP(u1.q_start, u2.q_start);
            result
        })
    {
        result = BLAST_CMP(u2.length, u1.length);
    }

    result
}

/// Sort array of initial HSPs by score.
/// @param init_hitlist Initial hit list structure to check. [in]
pub unsafe extern "C-unwind" fn blast_init_hit_list_sort_by_score(init_hitlist: *mut BlastInitHitList) {
    qsort_array::<BlastInitHSP>((*init_hitlist).hsps(), (*init_hitlist).total as usize, |a, b| score_compare_match(&*a, &*b));
}

/// Check if array of initial HSPs is sorted by score.
/// @param init_hitlist Initial hit list structure to check. [in]
/// @return TRUE if sorted, FALSE otherwise.
pub extern "C-unwind" fn blast_init_hit_list_is_sorted_by_score(init_hitlist: &mut BlastInitHitList) -> Boolean {
    init_hitlist.saved().windows(2).all(|hsps| score_compare_match(&hsps[0], &hsps[1]) <= 0) as Boolean
}

/// Save the initial hit data into the initial hit list structure.
/// @param init_hitlist the structure holding all the initial hits
///        information [in] [out]
/// @param q_off The query sequence offset [in]
/// @param s_off The subject sequence offset [in]
/// @param ungapped_data The information about the ungapped extension of this
///        hit [in]
pub extern "C-unwind" fn blast_save_initial_hit(
    init_hitlist: &mut BlastInitHitList,
    q_off: i32,
    s_off: i32,
    ungapped_data: Option<Box<BlastUngappedData>>,
) -> Boolean {
    let num: i32;
    let mut num_avail: i32;

    num = init_hitlist.total;
    num_avail = init_hitlist.allocated;

    let match_array = init_hitlist.init_hsp_array.as_mut().expect("its hits weren't given away");
    if num >= num_avail {
        if init_hitlist.do_not_reallocate != 0 {
            return FALSE;
        }
        num_avail *= 2;
        match_array.grow(num_avail as usize);
        init_hitlist.allocated = num_avail;
    }

    match_array[num as usize] = BlastInitHSP {
        offsets: BlastOffsetPair { qs_offsets: BlastOffsetPair_qs_offsets { q_off: q_off as u32, s_off: s_off as u32 } },
        ungapped_data,
    };

    init_hitlist.total += 1;
    TRUE
}

/// Add a new initial (ungapped) HSP to an initial hit list.
/// @param ungapped_hsps Hit list where to save a new HSP [in] [out]
/// @param q_start Starting offset in query [in]
/// @param s_start Starting offset in subject [in]
/// @param q_off Offset in query, where lookup table hit was found. [in]
/// @param s_off Offset in subject, where lookup table hit was found. [in]
/// @param len Length of the ungapped match [in]
/// @param score Score of the ungapped match [in]
pub extern "C-unwind" fn blast_save_init_hsp(
    ungapped_hsps: &mut BlastInitHitList,
    q_start: i32,
    s_start: i32,
    q_off: i32,
    s_off: i32,
    len: i32,
    score: i32,
) {
    let ungapped_data = Box::new(BlastUngappedData { q_start, s_start, length: len, score });

    blast_save_initial_hit(ungapped_hsps, q_off, s_off, Some(ungapped_data));
}
