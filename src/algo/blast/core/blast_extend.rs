//! Port of `include/algo/blast/core/blast_extend.h` and `src/algo/blast/core/blast_extend.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::{calloc, malloc, memmove, memset, realloc};
use ncbi_toolkit::c_compat::qsort_array;
use crate::algo::blast::core::blast_def::{BLAST_CMP, BlastOffsetPair, sfree};
use crate::algo::blast::core::blast_parameters::{BlastInitialWordParameters, eDiagHash};
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT4_MAX, TRUE};

// ===== include/algo/blast/core/blast_extend.h =====

/// Number of hash buckets in BLAST_DiagHash
pub const DIAGHASH_NUM_BUCKETS: i32 = 512;

/// Default hash chain length
pub const DIAGHASH_CHAIN_LENGTH: i32 = 256;

/// Structure for keeping last hit information for a diagonal
#[repr(C)]
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
pub struct BLAST_DiagTable {
    /// Array to hold latest hits and their
    /// lengths for all diagonals
    pub hit_level_array: *mut DiagStruct,
    /// Array to hold the lengthof the latest hit
    pub hit_len_array: *mut u8,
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

/// Track initial word matches using hashing with chaining. Can be used in blastn.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BLAST_DiagHash {
    /// Number of buckets to be used for storing hit offsets
    pub num_buckets: u32,
    /// Number of occupied elements
    pub occupancy: u32,
    /// Total number of elements
    pub capacity: u32,
    /// Array of offsets to heads of chains.
    pub backbone: *mut u32,
    /// Array of data cells.
    pub chain: *mut DiagHashCell,
    /// "offset" added to query and subject position so that "last_hit" doesn't have to be zeroed out every time.
    pub offset: i32,
    /// The "window" size, within which two (or more) hits must be found in order to be extended.
    pub window: i32,
}

/// Structure for keeping initial word extension information
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Blast_ExtendWord {
    /// Diagonal array and related parameters
    pub diag_table: *mut BLAST_DiagTable,
    /// Hash table and related parameters
    pub hash_table: *mut BLAST_DiagHash,
}

/// Minimal size of an array of initial word hits, allocated up front.
pub const MIN_INIT_HITLIST_SIZE: i32 = 100;

/// Structure to hold ungapped alignment information
#[repr(C)]
#[derive(Clone, Copy)]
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
#[derive(Clone, Copy)]
pub struct BlastInitHSP {
    /// Offsets in query and subject, or, in PHI
    /// BLAST, start and end of pattern in subject.
    pub offsets: BlastOffsetPair,
    /// Pointer to a structure holding
    /// ungapped alignment information
    pub ungapped_data: *mut BlastUngappedData,
}

/// Structure to hold all initial HSPs for a given subject sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct BlastInitHitList {
    /// Total number of hits currently saved
    pub total: i32,
    /// Available size of the offsets array
    pub allocated: i32,
    /// Array of offset pairs, possibly with
    /// scores
    pub init_hsp_array: *mut BlastInitHSP,
    /// Can the init_hsp_array be reallocated?
    pub do_not_reallocate: Boolean,
}

/// Allocates memory for the BLAST_DiagTable*. This function also
/// sets many of the parametes such as diag_array_length etc.
/// @param qlen Length of the query [in]
/// @param multiple_hits Specifies whether multiple hits method is used [in]
/// @param window_size The max. distance between two hits that are extended [in]
/// @return The allocated BLAST_DiagTable structure
pub unsafe extern "C-unwind" fn s_blast_diag_table_new(
    qlen: i32,
    multiple_hits: Boolean,
    window_size: i32,
) -> *mut BLAST_DiagTable {
    let diag_table: *mut BLAST_DiagTable;
    let mut diag_array_length: i32;

    diag_table = calloc(1, size_of::<BLAST_DiagTable>()).cast();

    if !diag_table.is_null() {
        diag_array_length = 1;
        /* What power of 2 is just longer than the query? */
        while diag_array_length < qlen + window_size {
            diag_array_length = diag_array_length << 1;
        }
        /* These are used in the word finders to shift and mask
        rather than dividing and taking the remainder. */
        (*diag_table).diag_array_length = diag_array_length;
        (*diag_table).diag_mask = diag_array_length - 1;
        (*diag_table).multiple_hits = multiple_hits;
        (*diag_table).offset = window_size;
        (*diag_table).window = window_size;
    }
    diag_table
}

/// Deallocate memory for the diagonal table structure
/// @param diag_table the object to be freed [in]
/// @return NULL
pub unsafe extern "C-unwind" fn s_blast_diag_table_free(
    mut diag_table: *mut BLAST_DiagTable,
) -> *mut BLAST_DiagTable {
    if !diag_table.is_null() {
        sfree!((*diag_table).hit_level_array);
        sfree!((*diag_table).hit_len_array);
        sfree!(diag_table);
    }
    null_mut()
}

/// Reset the diagonal array structure. Used when offset has wrapped around.
/// @param diag pointer to the diagonal array structure [in]
pub unsafe extern "C-unwind" fn s_blast_diag_clear(diag: *mut BLAST_DiagTable) -> i32 {
    let mut i: i32;
    let n: i32;
    let diag_struct_array: *mut DiagStruct;

    if diag.is_null() {
        return 0;
    }

    n = (*diag).diag_array_length;

    (*diag).offset = (*diag).window;

    diag_struct_array = (*diag).hit_level_array;

    i = 0;
    while i < n {
        (*diag_struct_array.offset(i as isize)).set_flag(0);
        (*diag_struct_array.offset(i as isize)).set_last_hit(-(*diag).window);
        if !(*diag).hit_len_array.is_null() {
            *(*diag).hit_len_array.offset(i as isize) = 0;
        }
        i += 1;
    }
    0
}

/// Description in blast_extend.h
pub unsafe extern "C-unwind" fn blast_extend_word_new(
    query_length: u32,
    word_params: *const BlastInitialWordParameters,
    ewp_ptr: *mut *mut Blast_ExtendWord,
) -> i16 {
    let mut ewp: *mut Blast_ExtendWord;

    ewp = calloc(1, size_of::<Blast_ExtendWord>()).cast();
    *ewp_ptr = ewp;

    if ewp.is_null() {
        return -1;
    }

    if (*word_params).container_type == eDiagHash {
        (*ewp).hash_table = calloc(1, size_of::<BLAST_DiagHash>()).cast();

        (*(*ewp).hash_table).num_buckets = DIAGHASH_NUM_BUCKETS as u32;
        (*(*ewp).hash_table).backbone =
            calloc((*(*ewp).hash_table).num_buckets as usize, size_of::<u32>()).cast();
        (*(*ewp).hash_table).capacity = DIAGHASH_CHAIN_LENGTH as u32;
        (*(*ewp).hash_table).chain =
            calloc((*(*ewp).hash_table).capacity as usize, size_of::<DiagHashCell>()).cast();
        (*(*ewp).hash_table).occupancy = 1;
        (*(*ewp).hash_table).window = (*(*word_params).options).window_size;
        (*(*ewp).hash_table).offset = (*(*word_params).options).window_size;
    } else {
        /* container_type == eDiagArray */
        let multiple_hits: Boolean = ((*(*word_params).options).window_size > 0) as Boolean;
        let diag_table: *mut BLAST_DiagTable;

        diag_table =
            s_blast_diag_table_new(query_length as i32, multiple_hits, (*(*word_params).options).window_size);
        (*ewp).diag_table = diag_table;
        /* Allocate the buffer to be used for diagonal array. */
        (*diag_table).hit_level_array =
            calloc((*diag_table).diag_array_length as usize, size_of::<DiagStruct>()).cast();
        if (*(*word_params).options).window_size != 0 {
            (*diag_table).hit_len_array =
                calloc((*diag_table).diag_array_length as usize, size_of::<u8>()).cast();
        }
        if (*diag_table).hit_level_array.is_null() {
            sfree!(ewp);
            return -1;
        }
    }
    *ewp_ptr = ewp;

    0
}

/// Update the word extension structure after scanning of each subject sequence
/// @param ewp The structure holding word extension information [in] [out]
/// @param subject_length The length of the subject sequence that has just been
///        processed [in]
pub unsafe extern "C-unwind" fn blast_extend_word_exit(ewp: *mut Blast_ExtendWord, subject_length: i32) -> i16 {
    if ewp.is_null() {
        return -1;
    }

    if !(*ewp).diag_table.is_null() {
        if (*(*ewp).diag_table).offset >= INT4_MAX / 4 {
            (*(*ewp).diag_table).offset = (*(*ewp).diag_table).window;
            s_blast_diag_clear((*ewp).diag_table);
        } else {
            (*(*ewp).diag_table).offset += subject_length + (*(*ewp).diag_table).window;
        }
    } else if !(*ewp).hash_table.is_null() {
        if (*(*ewp).hash_table).offset >= INT4_MAX / 4 {
            (*(*ewp).hash_table).occupancy = 1;
            (*(*ewp).hash_table).offset = (*(*ewp).hash_table).window;
            memset(
                (*(*ewp).hash_table).backbone.cast(),
                0,
                (*(*ewp).hash_table).num_buckets as usize * size_of::<i32>(),
            );
        } else {
            (*(*ewp).hash_table).offset += subject_length + (*(*ewp).hash_table).window;
        }
    }
    0
}

/// Deallocate memory for the hash table structure.
/// @param hash_table The hash table structure to free. [in]
/// @return NULL.
pub unsafe extern "C-unwind" fn s_blast_diag_hash_free(mut hash_table: *mut BLAST_DiagHash) -> *mut BLAST_DiagHash {
    if hash_table.is_null() {
        return null_mut();
    }

    sfree!((*hash_table).backbone);
    sfree!((*hash_table).chain);
    sfree!(hash_table);

    null_mut()
}

pub unsafe extern "C-unwind" fn blast_extend_word_free(mut ewp: *mut Blast_ExtendWord) -> *mut Blast_ExtendWord {
    if ewp.is_null() {
        return null_mut();
    }

    s_blast_diag_table_free((*ewp).diag_table);
    s_blast_diag_hash_free((*ewp).hash_table);
    sfree!(ewp);
    null_mut()
}

pub unsafe extern "C-unwind" fn blast_init_hit_list_new() -> *mut BlastInitHitList {
    let init_hitlist: *mut BlastInitHitList = calloc(1, size_of::<BlastInitHitList>()).cast();

    (*init_hitlist).allocated = MIN_INIT_HITLIST_SIZE;

    (*init_hitlist).init_hsp_array =
        malloc(MIN_INIT_HITLIST_SIZE as usize * size_of::<BlastInitHSP>()).cast();

    init_hitlist
}

/// Free the ungapped data substructures and reset initial HSP count to 0
pub unsafe extern "C-unwind" fn blast_init_hit_list_reset(init_hitlist: *mut BlastInitHitList) {
    let mut index: i32;

    index = 0;
    while index < (*init_hitlist).total {
        sfree!((*(*init_hitlist).init_hsp_array.offset(index as isize)).ungapped_data);
        index += 1;
    }
    (*init_hitlist).total = 0;
}

/// empty an init hitlist but do not deallocate the base structure
/// @param hi list of initial hits to clean [in][out]
pub unsafe extern "C-unwind" fn s_blast_init_hit_list_clean(hi: *mut BlastInitHitList) {
    blast_init_hit_list_reset(hi);
    sfree!((*hi).init_hsp_array);
}

/// Move the contents of a BlastInitHitList structure.
/// @param dst Destination hitlist [in][out]
/// @param src Source hitlist (gets emptied of hits) [in][out]
pub unsafe extern "C-unwind" fn blast_init_hit_list_move(dst: *mut BlastInitHitList, src: *mut BlastInitHitList) {
    debug_assert!(!dst.is_null());
    debug_assert!(!src.is_null());
    debug_assert!((*dst).do_not_reallocate == 0);

    s_blast_init_hit_list_clean(dst);
    memmove(dst.cast(), src.cast(), size_of::<BlastInitHitList>());
    (*src).allocated = 0;
    (*src).total = (*src).allocated;
    (*src).init_hsp_array = null_mut();
}

pub unsafe extern "C-unwind" fn blast_init_hit_list_free(
    mut init_hitlist: *mut BlastInitHitList,
) -> *mut BlastInitHitList {
    if init_hitlist.is_null() {
        return null_mut();
    }

    s_blast_init_hit_list_clean(init_hitlist);
    sfree!(init_hitlist);
    null_mut()
}

/// Callback for sorting an array of initial HSP structures (not pointers to
/// structures!) by score.
pub unsafe extern "C" fn score_compare_match(v1: *const c_void, v2: *const c_void) -> i32 {
    let h1: *mut BlastInitHSP;
    let h2: *mut BlastInitHSP;
    let mut result: i32 = 0;

    h1 = v1.cast_mut().cast();
    h2 = v2.cast_mut().cast();

    /* Check if ungapped_data substructures are initialized. If not, move
    those array elements to the end. In reality this should never happen. */
    if (*h1).ungapped_data.is_null() && (*h2).ungapped_data.is_null() {
        return 0;
    } else if (*h1).ungapped_data.is_null() {
        return 1;
    } else if (*h2).ungapped_data.is_null() {
        return -1;
    }

    if 0 == ({
        result = BLAST_CMP((*(*h2).ungapped_data).score, (*(*h1).ungapped_data).score);
        result
    }) && 0
        == ({
            result = BLAST_CMP((*(*h1).ungapped_data).s_start, (*(*h2).ungapped_data).s_start);
            result
        })
        && 0 == ({
            result = BLAST_CMP((*(*h2).ungapped_data).length, (*(*h1).ungapped_data).length);
            result
        })
        && 0 == ({
            result = BLAST_CMP((*(*h1).ungapped_data).q_start, (*(*h2).ungapped_data).q_start);
            result
        })
    {
        result = BLAST_CMP((*(*h2).ungapped_data).length, (*(*h1).ungapped_data).length);
    }

    result
}

/// Sort array of initial HSPs by score.
/// @param init_hitlist Initial hit list structure to check. [in]
pub unsafe extern "C-unwind" fn blast_init_hit_list_sort_by_score(init_hitlist: *mut BlastInitHitList) {
    qsort_array::<BlastInitHSP>((*init_hitlist).init_hsp_array, (*init_hitlist).total as usize, |a, b| score_compare_match(a.cast(), b.cast()));
}

/// Check if array of initial HSPs is sorted by score.
/// @param init_hitlist Initial hit list structure to check. [in]
/// @return TRUE if sorted, FALSE otherwise.
pub unsafe extern "C-unwind" fn blast_init_hit_list_is_sorted_by_score(
    init_hitlist: *mut BlastInitHitList,
) -> Boolean {
    let mut index: i32;
    let init_hsp_array: *mut BlastInitHSP = (*init_hitlist).init_hsp_array;

    index = 0;
    while index < (*init_hitlist).total - 1 {
        if score_compare_match(
            init_hsp_array.offset(index as isize).cast(),
            init_hsp_array.offset((index + 1) as isize).cast(),
        ) > 0
        {
            return FALSE;
        }
        index += 1;
    }
    TRUE
}

/// Save the initial hit data into the initial hit list structure.
/// @param init_hitlist the structure holding all the initial hits
///        information [in] [out]
/// @param q_off The query sequence offset [in]
/// @param s_off The subject sequence offset [in]
/// @param ungapped_data The information about the ungapped extension of this
///        hit [in]
pub unsafe extern "C-unwind" fn blast_save_initial_hit(
    init_hitlist: *mut BlastInitHitList,
    q_off: i32,
    s_off: i32,
    ungapped_data: *mut BlastUngappedData,
) -> Boolean {
    let mut match_array: *mut BlastInitHSP;
    let num: i32;
    let mut num_avail: i32;

    num = (*init_hitlist).total;
    num_avail = (*init_hitlist).allocated;

    match_array = (*init_hitlist).init_hsp_array;
    if num >= num_avail {
        if (*init_hitlist).do_not_reallocate != 0 {
            return FALSE;
        }
        num_avail *= 2;
        match_array = realloc(match_array.cast(), num_avail as usize * size_of::<BlastInitHSP>()).cast();
        if match_array.is_null() {
            (*init_hitlist).do_not_reallocate = TRUE;
            return FALSE;
        } else {
            (*init_hitlist).allocated = num_avail;
            (*init_hitlist).init_hsp_array = match_array;
        }
    }

    (*match_array.offset(num as isize)).offsets.qs_offsets.q_off = q_off as u32;
    (*match_array.offset(num as isize)).offsets.qs_offsets.s_off = s_off as u32;
    (*match_array.offset(num as isize)).ungapped_data = ungapped_data;

    (*init_hitlist).total += 1;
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
pub unsafe extern "C-unwind" fn blast_save_init_hsp(
    ungapped_hsps: *mut BlastInitHitList,
    q_start: i32,
    s_start: i32,
    q_off: i32,
    s_off: i32,
    len: i32,
    score: i32,
) {
    let mut ungapped_data: *mut BlastUngappedData = null_mut();

    ungapped_data = malloc(size_of::<BlastUngappedData>()).cast();

    (*ungapped_data).q_start = q_start;
    (*ungapped_data).s_start = s_start;
    (*ungapped_data).length = len;
    (*ungapped_data).score = score;

    blast_save_initial_hit(ungapped_hsps, q_off, s_off, ungapped_data);
}
