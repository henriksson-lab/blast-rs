//! Port of `src/algo/blast/core/jumper.c` and `src/algo/blast/core/jumper.h` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_long, c_void};
use core::ptr::{null, null_mut};
use libc::{calloc, free, getenv, malloc, memcpy, memset, qsort, realloc};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastOffsetPair, BlastSeqLoc, COMPRESSION_RATIO, SSeqRange, sfree};
use crate::algo::blast::core::blast_gapalign::BlastGapAlignStruct;
use crate::algo::blast::core::blast_hits::{BlastHSP, BlastHSPList, blast_hsp_free, blast_hsp_init, blast_hsp_list_free, blast_hsp_list_new, blast_hsp_list_save_hsp, blast_hsp_mapping_info_new};
use crate::algo::blast::core::blast_hspstream::{BlastHSPStream, blast_hsp_stream_write};
use crate::algo::blast::core::blast_message::BLASTERR_MEMORY;
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaLookupTable, NA_HITS_PER_CELL, blast_na_lookup_table_destruct, blast_na_lookup_table_new};
use crate::algo::blast::core::blast_options::{LookupTableOptions, QuerySetUpOptions, SReadQualityOptions, eMBLookupTable};
use crate::algo::blast::core::blast_parameters::{BlastHitSavingParameters, BlastInitialWordParameters, BlastScoringParameters};
use crate::algo::blast::core::blast_query_info::{BlastContextInfo, BlastQueryInfo, b_search_context_info};
use crate::algo::blast::core::blast_util::NCBI2NA_UNPACK_BASE;
use crate::algo::blast::core::gapinfo::{EGapAlignOpType, GapEditScript, GapPrelimEditBlock, eGapAlignDel, eGapAlignIns, eGapAlignSub, gap_edit_script_delete, gap_edit_script_new, gap_prelim_edit_block_add};
use crate::algo::blast::core::hspfilter_mapper::find_partialy_covered_queries;
use crate::algo::blast::core::lookup_wrap::LookupTableWrap;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, MAX, MIN, TRUE};
use crate::algo::blast::core::spliced_hits::{HSPChain, HSPContainer, hsp_chain_free};
use ncbi_toolkit::c_compat::{log, post_dec, post_inc, pre_inc};
use ncbi_toolkit::connect::ncbi_core::{eMT_Lock, eMT_Unlock, mt_lock_do_internal};

// ===== src/algo/blast/core/jumper.h =====

#[repr(C)]
#[derive(Clone, Copy)]
pub struct JUMP {
    pub dcp: i32,
    pub dcq: i32,
    pub lng: i32,
    pub ok: i32,
}

/// Simple edit script for jumper: represented as integer n:
/// n > 0: n matches
/// n == 0: a single mismatch
/// n < 0: a single insertion or deletion
pub const JUMPER_MISMATCH: i32 = 0;

pub const JUMPER_INSERTION: i32 = -1;

pub const JUMPER_DELETION: i32 = -2;

/// Jumper edit script operation
pub type JumperOpType = i16;

/// Internal alignment edit script
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperPrelimEditBlock {
    pub edit_ops: *mut JumperOpType,
    pub num_ops: i32,
    pub num_allocated: i32,
}

/// Gapped alignment data needed for jumper
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperGapAlign {
    pub left_prelim_block: *mut JumperPrelimEditBlock,
    pub right_prelim_block: *mut JumperPrelimEditBlock,
    /// Table used for matching 4 bases in compressed subject
    /// to 4 bases in uncompressed query
    pub table: *mut u32,
}

/// Single alignment error
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperEdit {
    /// Query position
    pub query_pos: i32,
    /// Query base at this position
    pub query_base: u8,
    /// Subject base at this position
    pub subject_base: u8,
}

/// Alignment edit script for gapped alignment
#[repr(C)]
#[derive(Clone, Copy)]
pub struct JumperEditsBlock {
    pub edits: *mut JumperEdit,
    pub num_edits: i32,
}

pub const SUBJECT_INDEX_WORD_LENGTH: i32 = 4;

/// Index for a chunk of a subject sequence
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectIndex {
    /// Array of lookup tables
    pub lookups: *mut *mut BlastNaLookupTable,
    /// Number of bases covered by each lookup table
    pub width: i32,
    /// Number of lookup tables used
    pub num_lookups: i32,
}

/// Iterator over word locations in subject index
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SubjectIndexIterator {
    pub subject_index: *mut SubjectIndex,
    pub word: i32,
    pub from: i32,
    pub to: i32,
    pub lookup_index: i32,
    pub lookup_pos: *mut i32,
    pub num_words: i32,
    pub word_index: i32,
}

pub const MAPPER_SPLICE_SIGNAL: i32 = 0x80;

pub const MAPPER_EXON: i32 = 0x40;

pub const MAPPER_POLY_A: i32 = 0x20;

pub const MAPPER_ADAPTER: i32 = 0x10;

pub const MAPPER_FLAGS_PAIR_CONVERGENT: i32 = 1;

pub const MAPPER_FLAGS_PAIR_DIVERGENT: i32 = 1 << 1;

pub const MAPPER_FLAGS_PAIR_REARRANGED: i32 = 1 << 2;

pub const MAPPER_FLAGS_PAIR: i32 = MAPPER_FLAGS_PAIR_CONVERGENT | MAPPER_FLAGS_PAIR_DIVERGENT | MAPPER_FLAGS_PAIR_REARRANGED;

/// Structure to save short unaligned subsequences outside an HSP
#[repr(C)]
#[derive(Clone, Copy)]
pub struct SequenceOverhangs {
    /// Length of the left subsequence
    pub left_len: i32,
    /// Length of the right subsequence
    pub right_len: i32,
    /// Left subsequence
    pub left: *mut u8,
    /// Rught subsequence
    pub right: *mut u8,
}

// ===== src/algo/blast/core/jumper.c =====

pub static jumper_default: [JUMP; 15] = [
 JUMP {dcp: 1, dcq: 1, lng: 9, ok: 0},  /* this was added for illumina */
 JUMP {dcp: 1, dcq: 0, lng: 10, ok: 0},    /* insert in 1 */ 
 JUMP {dcp: 0, dcq: 1, lng: 10, ok: 0},    /* deletion in 1 */
 JUMP {dcp: 2, dcq: 0, lng: 10, ok: 0}, 
 JUMP {dcp: 0, dcq: 2, lng: 10, ok: 0}, 
 JUMP {dcp: 3, dcq: 0, lng: 13, ok: 0},
 JUMP {dcp: 0, dcq: 3, lng: 13, ok: 0},
 JUMP {dcp: 2, dcq: 2, lng: 12, ok: 0}, /* try double mismatch */
 JUMP {dcp: 1, dcq: 0, lng: 10, ok: 2},
 JUMP {dcp: 0, dcq: 1, lng: 10, ok: 2},
 JUMP {dcp: 2, dcq: 0, lng: 10, ok: 2}, 
 JUMP {dcp: 0, dcq: 2, lng: 10, ok: 2}, 
 JUMP {dcp: 3, dcq: 0, lng: 13, ok: 2},
 JUMP {dcp: 0, dcq: 3, lng: 13, ok: 2},
/* removed for illumina
 {4, 0, 15, 3},
 {0, 4, 15, 3},
 {5, 0, 15, 3},
 {0, 5, 15, 3},
 {6, 0, 15, 3},
 {0, 6, 15, 3},
 {7, 0, 15, 3},
 {0, 7, 15, 3},
 {8, 0, 15, 3},
 {0, 8, 15, 3},
 {9, 0, 15, 3},
 {0, 9, 15, 3},
 {10, 0, 15, 3},
 {0, 10, 15, 3},
*/
 JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}    /* default is punctual */
];

pub static jumper_edge: [JUMP; 5] = [
    JUMP {dcp: 1, dcq: 0, lng: 6, ok: 0},
    JUMP {dcp: 0, dcq: 1, lng: 6, ok: 0},
    JUMP {dcp: 1, dcq: 0, lng: 2, ok: 0},
    JUMP {dcp: 0, dcq: 1, lng: 2, ok: 0},
    JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}
];

pub static jumper_ungapped: [JUMP; 1] = [
 JUMP {dcp: 1, dcq: 1, lng: 0, ok: 0}    /* default is punctual */
];

pub unsafe extern "C-unwind" fn jumper_prelim_edit_block_new(size: i32) -> *mut JumperPrelimEditBlock {
    let retval: *mut JumperPrelimEditBlock = calloc(1, size_of::<JumperPrelimEditBlock>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).edit_ops = calloc(size as usize, size_of::<JumperOpType>()).cast();
    if (*retval).edit_ops.is_null() {
        free(retval.cast());
        return null_mut();
    }

    (*retval).num_allocated = size;
    retval
}

pub unsafe extern "C-unwind" fn jumper_prelim_edit_block_free(
    block: *mut JumperPrelimEditBlock,
) -> *mut JumperPrelimEditBlock {
    if !block.is_null() {
        if !(*block).edit_ops.is_null() {
            free((*block).edit_ops.cast());
        }

        free(block.cast());
    }

    null_mut()
}

pub unsafe extern "C-unwind" fn jumper_prelim_edit_block_add(
    block: *mut JumperPrelimEditBlock,
    op: JumperOpType,
) -> i32 {
    if (*block).num_ops >= (*block).num_allocated {
        (*block).edit_ops = realloc(
            (*block).edit_ops.cast(),
            (*block).num_allocated as usize * size_of::<JumperOpType>() * 2,
        )
        .cast();

        if (*block).edit_ops.is_null() {
            return -1;
        }
        (*block).num_allocated *= 2;
    }

    if (*block).num_ops > 0 && *(*block).edit_ops.offset(((*block).num_ops - 1) as isize) > 0 && op > 0 {
        *(*block).edit_ops.offset(((*block).num_ops - 1) as isize) =
            (*(*block).edit_ops.offset(((*block).num_ops - 1) as isize) as i32 + op as i32) as i16;
    } else {
        *(*block).edit_ops.offset(post_inc!((*block).num_ops) as isize) = op;
    }

    0
}

pub unsafe extern "C-unwind" fn s_create_table(table: *mut u32) {
    let mut i: i32;
    let mut k: i32;
    i = 0;
    while i < 256 {
        *table.offset(i as isize) = 0;
        k = 0;
        while k < 4 {
            let cell: u32 = (i >> 2 * k & 3) as u32;
            match k {
                0 => {
                    *table.offset(i as isize) += cell << 3 * 8;
                }
                1 => {
                    *table.offset(i as isize) += cell << 2 * 8;
                }
                2 => {
                    *table.offset(i as isize) += cell << 1 * 8;
                }
                3 => {
                    *table.offset(i as isize) += cell;
                }
                _ => {
                    debug_assert!(false);
                }
            }
            k += 1;
        }
        i += 1;
    }
}

pub unsafe extern "C-unwind" fn jumper_gap_align_free(mut jgap_align: *mut JumperGapAlign) -> *mut JumperGapAlign {
    if jgap_align.is_null() {
        return null_mut();
    }

    jumper_prelim_edit_block_free((*jgap_align).left_prelim_block);
    jumper_prelim_edit_block_free((*jgap_align).right_prelim_block);
    if !(*jgap_align).table.is_null() {
        free((*jgap_align).table.cast());
    }
    sfree!(jgap_align);
    null_mut()
}

pub unsafe extern "C-unwind" fn jumper_gap_align_new(size: i32) -> *mut JumperGapAlign {
    let retval: *mut JumperGapAlign = calloc(1, size_of::<JumperGapAlign>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).left_prelim_block = jumper_prelim_edit_block_new(size);
    if (*retval).left_prelim_block.is_null() {
        jumper_gap_align_free(retval);
        return null_mut();
    }

    (*retval).right_prelim_block = jumper_prelim_edit_block_new(size);
    if (*retval).right_prelim_block.is_null() {
        jumper_gap_align_free(retval);
        return null_mut();
    }

    (*retval).table = calloc(256, size_of::<u32>()).cast();
    if (*retval).table.is_null() {
        jumper_gap_align_free(retval);
        return null_mut();
    }
    s_create_table((*retval).table);

    retval
}

/// Reset prelim edit blocks so that they can be used for a new alignment
pub unsafe extern "C-unwind" fn s_reset_jumper_prelim_edit_blocks(
    left: *mut JumperPrelimEditBlock,
    right: *mut JumperPrelimEditBlock,
) {
    if left.is_null() || right.is_null() {
        return;
    }

    (*left).num_ops = 0;
    (*right).num_ops = 0;
}

/// Get query and subject position at the edit_index element of the edit script.
/// The jumper edit script must be going forwadr (from right extension) and
/// query_pos and *subject_pos must be initialized to start positions of
/// the HSP. The resulting positions will be in *query_pos and *subject_pos.
pub unsafe extern "C-unwind" fn s_get_seq_positions(
    edit_script: *mut JumperPrelimEditBlock,
    edit_index: i32,
    query_pos: *mut i32,
    subject_pos: *mut i32,
) -> i32 {
    let mut j: i32;

    debug_assert!(!edit_script.is_null());
    debug_assert!(!query_pos.is_null());
    debug_assert!(!subject_pos.is_null());
    debug_assert!(edit_index < (*edit_script).num_ops);

    if edit_script.is_null() || query_pos.is_null() || subject_pos.is_null() {
        return -1;
    }

    j = 0;
    while j < edit_index {
        debug_assert!(j < (*edit_script).num_ops);

        if *(*edit_script).edit_ops.offset(j as isize) as i32 == JUMPER_MISMATCH {
            *query_pos += 1;
            *subject_pos += 1;
        } else if *(*edit_script).edit_ops.offset(j as isize) as i32 == JUMPER_INSERTION {
            *query_pos += 1;
        } else if *(*edit_script).edit_ops.offset(j as isize) as i32 == JUMPER_DELETION {
            *subject_pos += 1;
        } else {
            *query_pos += *(*edit_script).edit_ops.offset(j as isize) as i32;
            *subject_pos += *(*edit_script).edit_ops.offset(j as isize) as i32;
        }
        j += 1;
    }

    0
}

/// Shift gaps to the right using the forward edit script (right extension).
/// Alignment score and number of matches may improve if input the alignment
/// is not optimal
pub unsafe extern "C-unwind" fn s_shift_gaps_right(
    edit_script: *mut JumperPrelimEditBlock,
    query: *const u8,
    subject: *const u8,
    query_offset: i32,
    subject_offset: i32,
    query_length: i32,
    subject_length: i32,
    score: *mut i32,
    err_score: i32,
    num_identical: *mut i32,
) -> i32 {
    let mut i: i32;
    let mut q_pos: i32;
    let mut s_pos: i32;

    debug_assert!(!score.is_null() && !num_identical.is_null());

    /* iterate over edit script elements */
    i = 0;
    while i < (*edit_script).num_ops {
        /* if insertion or deltion */
        if *(*edit_script).edit_ops.offset(i as isize) < 0 {
            /* find the end of the gap; gap start will be marked with i and
            k will be right after gap end */
            let mut k: i32 = i + 1;
            while k < (*edit_script).num_ops
                && *(*edit_script).edit_ops.offset(k as isize) == *(*edit_script).edit_ops.offset(i as isize)
            {
                k += 1;
            }

            /* iterate over the next script elements and see if any can switch
            sides with the indel */
            while k < (*edit_script).num_ops {
                debug_assert!(*(*edit_script).edit_ops.offset(i as isize) < 0);

                /* if a deletion follows insertion (or the other way around),
                change it into a mismatch, it is one error instead of two */
                if *(*edit_script).edit_ops.offset(k as isize) < 0
                    && *(*edit_script).edit_ops.offset(k as isize)
                        != *(*edit_script).edit_ops.offset(i as isize)
                {
                    let mut j: i32;

                    /* remove one indel */
                    j = k;
                    while j < (*edit_script).num_ops - 1 {
                        *(*edit_script).edit_ops.offset(j as isize) =
                            *(*edit_script).edit_ops.offset((j + 1) as isize);
                        j += 1;
                    }
                    (*edit_script).num_ops -= 1;
                    /* change the leftmost indel to a mismatch */
                    *(*edit_script).edit_ops.offset(i as isize) = JUMPER_MISMATCH as JumperOpType;
                    /* update poiner to the beginning of the gap */
                    i += 1;

                    /* update score */
                    *score -= err_score;

                    /* check if the new mismatch is a match and update
                    scores and identity if it is */
                    q_pos = query_offset;
                    s_pos = subject_offset;
                    s_get_seq_positions(edit_script, i - 1, &raw mut q_pos, &raw mut s_pos);
                    if *query.offset(q_pos as isize) as i32 == UNPACK_BASE(subject, s_pos) {
                        *(*edit_script).edit_ops.offset((i - 1) as isize) = 1;
                        *score += 1;
                        *num_identical += 1;
                    }

                    /* if there a no indels left, search for a new gap */
                    if i >= 0 {
                        break;
                    }
                }

                /* if a mismatch follows an indel, move the mismatch to the
                left; it will result in a different mismatch or a macth,
                so alignment score will not decrease */
                if *(*edit_script).edit_ops.offset(k as isize) as i32 == JUMPER_MISMATCH {
                    /* shift the mismatch to the left by swapping ops */
                    let tmp: JumperOpType = *(*edit_script).edit_ops.offset(i as isize);
                    *(*edit_script).edit_ops.offset(i as isize) = *(*edit_script).edit_ops.offset(k as isize);
                    *(*edit_script).edit_ops.offset(k as isize) = tmp;
                    i += 1;

                    /* check if mismatch did not change to a match and update
                    scores and identity if it did */
                    q_pos = query_offset;
                    s_pos = subject_offset;
                    s_get_seq_positions(edit_script, i - 1, &raw mut q_pos, &raw mut s_pos);
                    if *query.offset(q_pos as isize) as i32 == UNPACK_BASE(subject, s_pos) {
                        *(*edit_script).edit_ops.offset((i - 1) as isize) = 1;
                        *score -= err_score;
                        *score += 1;
                        *num_identical += 1;
                    }
                }

                /* if matches follow an indel, check if bases to the right
                of the indel match bases to the left and move the matches
                if they do */
                if *(*edit_script).edit_ops.offset(k as isize) > 0 {
                    let num_matches: i32 = *(*edit_script).edit_ops.offset(k as isize) as i32;
                    /*j, */
                    let mut b: i32 = 0;

                    q_pos = query_offset;
                    s_pos = subject_offset;
                    s_get_seq_positions(edit_script, i, &raw mut q_pos, &raw mut s_pos);

                    /* find how many bases match */
                    while b < *(*edit_script).edit_ops.offset(k as isize) as i32
                        && *query.offset(q_pos as isize) as i32 == UNPACK_BASE(subject, s_pos)
                    {
                        b += 1;
                        q_pos += 1;
                        s_pos += 1;
                        debug_assert!(q_pos <= query_length);
                        debug_assert!(s_pos <= subject_length);
                    }

                    /* if none, look for a new indel */
                    if b == 0 {
                        break;
                    }

                    /* otherwise shift the gap to the right */
                    debug_assert!(i > 0);
                    /* if there are no matches preceding the indel, add a new
                    script element */
                    if *(*edit_script).edit_ops.offset((i - 1) as isize) <= 0 {
                        let mut j: i32;
                        /* make space */
                        jumper_prelim_edit_block_add(edit_script, JUMPER_MISMATCH as JumperOpType);
                        j = (*edit_script).num_ops - 1;
                        while j > i {
                            *(*edit_script).edit_ops.offset(j as isize) =
                                *(*edit_script).edit_ops.offset((j - 1) as isize);
                            j -= 1;
                        }
                        k += 1;
                        i += 1;
                        /* new matches will be here */
                        *(*edit_script).edit_ops.offset((i - 1) as isize) = 0;
                    }
                    /* move matching bases to the left */
                    *(*edit_script).edit_ops.offset((i - 1) as isize) =
                        (*(*edit_script).edit_ops.offset((i - 1) as isize) as i32 + b) as i16;
                    *(*edit_script).edit_ops.offset(k as isize) =
                        (*(*edit_script).edit_ops.offset(k as isize) as i32 - b) as i16;

                    /* if not all matches were moved, search for a new indel */
                    if b < num_matches {
                        break;
                    } else {
                        /* otherwise remove the script element that held the
                        moved matches */
                        let mut j: i32;
                        debug_assert!(*(*edit_script).edit_ops.offset(k as isize) == 0);
                        j = k;
                        while j < (*edit_script).num_ops - 1 {
                            *(*edit_script).edit_ops.offset(j as isize) =
                                *(*edit_script).edit_ops.offset((j + 1) as isize);
                            j += 1;
                        }
                        (*edit_script).num_ops -= 1;
                        debug_assert!((*edit_script).num_ops > 0);
                        k -= 1;
                    }
                }
                k += 1;
            }

            /* move indel pointer to the end of the indel, to find a new one */
            i = k - 1;
        }
        i += 1;
    }

    0
}

/// Shift gaps to the right and update scores and identities
pub unsafe extern "C-unwind" fn s_shift_gaps(
    gap_align: *mut BlastGapAlignStruct,
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    err_score: i32,
    num_identical: *mut i32,
) -> i32 {
    let mut i: i32;
    let left: *mut JumperPrelimEditBlock = (*(*gap_align).jumper).left_prelim_block;
    let right: *mut JumperPrelimEditBlock = (*(*gap_align).jumper).right_prelim_block;
    let combined: *mut JumperPrelimEditBlock = jumper_prelim_edit_block_new((*right).num_allocated);
    /* create a single forward edit script from the scripts for the left
    and right extensions */
    i = (*left).num_ops - 1;
    while i >= 0 {
        JUMPER_EDIT_BLOCK_ADD(combined, *(*left).edit_ops.offset(i as isize));
        i -= 1;
    }

    i = 0;
    while i < (*right).num_ops {
        JUMPER_EDIT_BLOCK_ADD(combined, *(*right).edit_ops.offset(i as isize));
        i += 1;
    }

    i = 1;
    while i < (*combined).num_ops {
        if *(*combined).edit_ops.offset((i - 1) as isize) > 0 && *(*combined).edit_ops.offset(i as isize) > 0
        {
            let mut k: i32;
            *(*combined).edit_ops.offset((i - 1) as isize) =
                (*(*combined).edit_ops.offset((i - 1) as isize) as i32
                    + *(*combined).edit_ops.offset(i as isize) as i32) as i16;
            k = i + 1;
            while k < (*combined).num_ops {
                *(*combined).edit_ops.offset((k - 1) as isize) = *(*combined).edit_ops.offset(k as isize);
                k += 1;
            }
            (*combined).num_ops -= 1;
        }
        i += 1;
    }

    /* shift gaps */
    s_shift_gaps_right(
        combined,
        query,
        subject,
        (*gap_align).query_start,
        (*gap_align).subject_start,
        query_length,
        subject_length,
        &raw mut (*gap_align).score,
        err_score,
        num_identical,
    );

    /* trim flanking gaps */
    while (*combined).num_ops > 0 && *(*combined).edit_ops.offset(((*combined).num_ops - 1) as isize) < 0 {
        if *(*combined).edit_ops.offset(((*combined).num_ops - 1) as isize) as i32 == JUMPER_DELETION {
            (*gap_align).subject_stop -= 1;
        } else {
            (*gap_align).query_stop -= 1;
        }
        (*combined).num_ops -= 1;
        (*gap_align).score -= err_score;
    }

    /* replace edit scripts with the new ones in gap_align */
    (*left).num_ops = 0;
    jumper_prelim_edit_block_free(right);
    (*(*gap_align).jumper).right_prelim_block = combined;

    0
}

/// trimm the extension so that there is at least -mismatch penalty matches
/// after the last mismatch
pub unsafe extern "C-unwind" fn s_trim_extension(
    jops: *mut JumperPrelimEditBlock,
    margin: i32,
    cp: *mut *const u8,
    cq: *mut i32,
    num_identical: *mut i32,
    is_right_ext: Boolean,
) {
    let mut num_matches: i32 = 0;
    let mut index: i32 = (*jops).num_ops - 1;

    if (*jops).num_ops == 0 || margin == 0 {
        return;
    }

    /* no trimming if mismatches do not cost anything */
    if margin == 0 {
        return;
    }

    /* find number of local matches
    Consequitive match operations are not guaranteed to be combined in the
    preliminary block. This is to facilitate faster extensions */
    while index >= 1 && *(*jops).edit_ops.offset(index as isize) > 0 {
        num_matches += *(*jops).edit_ops.offset(index as isize) as i32;
        index -= 1;
    }

    /* we do not remove the last op; thanks to word hit there will be enough
    matches, but extension starting at word hit edge may not have enugh
    matches */
    while (*jops).num_ops > 1 && num_matches < margin {
        let op: JumperOpType = *(*jops).edit_ops.offset(((*jops).num_ops - 1) as isize);
        match JOP_TO_OP(op) {
            eGapAlignSub => {
                if op > 0 {
                    *cp = (*cp).offset((if is_right_ext != 0 { -(op as i32) } else { op as i32 }) as isize);
                    *cq += if is_right_ext != 0 { -(op as i32) } else { op as i32 };
                    *num_identical -= op as i32;
                } else if is_right_ext != 0 {
                    *cp = (*cp).sub(1);
                    *cq -= 1;
                } else {
                    *cp = (*cp).add(1);
                    *cq += 1;
                }
            }
            eGapAlignIns => {
                if is_right_ext != 0 {
                    *cp = (*cp).sub(1);
                } else {
                    *cp = (*cp).add(1);
                }
            }
            eGapAlignDel => {
                if is_right_ext != 0 {
                    *cq -= 1;
                } else {
                    *cq += 1;
                }
            }
            _ => {
                debug_assert!(false);
            }
        }
        (*jops).num_ops -= 1;

        if index >= (*jops).num_ops {
            num_matches = 0;
            index = (*jops).num_ops - 1;
            while index >= 1 && *(*jops).edit_ops.offset(index as isize) > 0 {
                num_matches += *(*jops).edit_ops.offset(index as isize) as i32;
                index -= 1;
            }
        }
    }
    debug_assert!((*jops).num_ops > 0);
    /* remove the last op (closest to the word match) only if it is different
    than match */
    if (*jops).num_ops == 1 && *(*jops).edit_ops.add(0) <= 0 {
        (*jops).num_ops -= 1;
    }
    debug_assert!((*jops).num_ops == 0 || *(*jops).edit_ops.offset(((*jops).num_ops - 1) as isize) > 0);
}

/// Create BLAST edit script from jumper scripts for left and right extensions
pub unsafe extern "C-unwind" fn jumper_prelim_edit_block_to_gap_edit_script(
    rev_prelim_block: *mut JumperPrelimEditBlock,
    fwd_prelim_block: *mut JumperPrelimEditBlock,
) -> *mut GapEditScript {
    let mut size: i32 = 0;
    let mut i: i32;
    let mut index: i32;
    let retval: *mut GapEditScript;
    let mut last_op: EGapAlignOpType;

    if (*rev_prelim_block).num_ops == 0 && (*fwd_prelim_block).num_ops == 0 {
        return null_mut();
    }

    /* find the size of the resulting edit scrtipt */
    size = 1;
    last_op = (if (*rev_prelim_block).num_ops > 0 {
        JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(((*rev_prelim_block).num_ops - 1) as isize)) as i32
    } else {
        JOP_TO_OP(*(*fwd_prelim_block).edit_ops.add(0)) as i32
    }) as EGapAlignOpType;

    i = (*rev_prelim_block).num_ops - 2;
    while i >= 0 {
        if last_op != JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(i as isize)) {
            size += 1;
            last_op = JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(i as isize));
        }
        i -= 1;
    }
    i = 0;
    while i < (*fwd_prelim_block).num_ops {
        if last_op != JOP_TO_OP(*(*fwd_prelim_block).edit_ops.offset(i as isize)) {
            size += 1;
            last_op = JOP_TO_OP(*(*fwd_prelim_block).edit_ops.offset(i as isize));
        }
        i += 1;
    }

    retval = gap_edit_script_new(size);

    /* rev_prelim_block needs to be reveresed, because left extension edit
    operations are collected backwards */
    index = 0;
    if (*rev_prelim_block).num_ops > 0 {
        i = (*rev_prelim_block).num_ops - 1;
        *(*retval).op_type.offset(index as isize) =
            JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(i as isize));
        *(*retval).num.offset(index as isize) = JOP_TO_NUM(*(*rev_prelim_block).edit_ops.offset(i as isize));
        last_op = *(*retval).op_type.offset(index as isize);
        i -= 1;
        while i >= 0 {
            let current_op: EGapAlignOpType = JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(i as isize));
            if current_op == last_op {
                *(*retval).num.offset(index as isize) +=
                    JOP_TO_NUM(*(*rev_prelim_block).edit_ops.offset(i as isize));
            } else {
                index += 1;
                *(*retval).op_type.offset(index as isize) =
                    JOP_TO_OP(*(*rev_prelim_block).edit_ops.offset(i as isize));
                *(*retval).num.offset(index as isize) =
                    JOP_TO_NUM(*(*rev_prelim_block).edit_ops.offset(i as isize));
                last_op = current_op;
            }
            i -= 1;
        }
    }

    i = 0;
    if index == 0 && *(*retval).num.offset(index as isize) == 0 {
        *(*retval).op_type.offset(index as isize) =
            JOP_TO_OP(*(*fwd_prelim_block).edit_ops.offset(i as isize));
        *(*retval).num.offset(index as isize) = JOP_TO_NUM(*(*fwd_prelim_block).edit_ops.offset(i as isize));
        last_op = *(*retval).op_type.offset(index as isize);
        i += 1;
    }
    while i < (*fwd_prelim_block).num_ops {
        let current_op: EGapAlignOpType = JOP_TO_OP(*(*fwd_prelim_block).edit_ops.offset(i as isize));
        if current_op == last_op {
            *(*retval).num.offset(index as isize) +=
                JOP_TO_NUM(*(*fwd_prelim_block).edit_ops.offset(i as isize));
        } else {
            index += 1;
            *(*retval).op_type.offset(index as isize) =
                JOP_TO_OP(*(*fwd_prelim_block).edit_ops.offset(i as isize));
            *(*retval).num.offset(index as isize) =
                JOP_TO_NUM(*(*fwd_prelim_block).edit_ops.offset(i as isize));
            last_op = current_op;
        }
        i += 1;
    }

    retval
}

/// Compute a score for an extension
pub unsafe extern "C-unwind" fn s_compute_extension_score(
    edit_script: *mut JumperPrelimEditBlock,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
) -> i32 {
    let mut score: i32 = 0;
    let mut i: i32;

    i = 0;
    while i < (*edit_script).num_ops {
        let op: i32 = *(*edit_script).edit_ops.offset(i as isize) as i32;

        /* indel penalty is the same as mismatch penalty
        if (op < 0) {
        continue;
        }
        */
        if op > 0 {
            score += op * match_score;
        } else if op == 0 {
            score += mismatch_score;
        } else {
            score += gap_open_score;
            while i < (*edit_script).num_ops && *(*edit_script).edit_ops.offset(i as isize) as i32 == op {
                score += gap_extend_score;
                i += 1;
            }
            i -= 1;
        }
        i += 1;
    }

    score
}

/// query is one base per byte, subject is 2NA, we assume that initial seed is
/// at byte edge
pub unsafe extern "C-unwind" fn jumper_extend_right_compressed(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    match_score: i32,
    mismatch_score: i32,
    _gap_open_score: i32,
    _gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    num_identical: *mut i32,
    ungapped_ext_len: *mut i32,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmax: *const u8;
    let cpmax4: *const u8;
    let mut cpstop: *const u8 = null();
    let mut cq: i32;
    let mut cq1: i32;
    let cqmax: i32;
    let cqmax4: i32;
    let mut cqstop: i32 = 0;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut is_ungapped: Boolean = TRUE;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query;
    cpmax = cp.offset(query_length as isize);

    /* or assume matches up to byte edge */
    cq = 0;
    cqmax = subject_length;

    cpmax4 = cpmax.sub(4);
    cqmax4 = cqmax - 4;

    /* skip the first pair as it is compared by the left extension */
    cp = cp.add(1);
    cq += 1;

    while cp < cpmax && cq < cqmax && num_mismatches < max_mismatches {
        if cq & 3 == 0 && cp < cpmax4 && cq < cqmax4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.cast::<u32>().read_unaligned() {
                cp = cp.add(4);
                cq += 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.add(1);
            cq += 1;
            new_matches += 1;
            continue;
        }

        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax || *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 += 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                if cp1.offset(i as isize) >= cpmax || i + cq1 >= cqmax {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax {
                        break 'next_jp;
                    }
                    if *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 += 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            *num_identical += new_matches;
            score += new_matches * match_score;
            new_matches = 0;
        }

        /* update recent errors and score */
        if (*jp).dcp == (*jp).dcq {
            score += mismatch_score * (*jp).dcp;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
        }
        /* note that we are not penalizing gaps */
        /* save the length of the ungapped extension */
        if is_ungapped != 0 && (*jp).dcp != (*jp).dcq {
            *ungapped_ext_len = (cp.offset_from(query) as c_long - 1) as i32;
            is_ungapped = FALSE;
        }

        /* update cp and cq */
        cp = cp.offset((*jp).dcp as isize);
        cq += (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset((*jp).lng as isize);
            cq += (*jp).lng;
            trace <<= (*jp).lng;
            *num_identical += (*jp).lng;
            score += (*jp).lng * match_score;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            best_score = score;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        *num_identical += new_matches;
        score += new_matches * match_score;
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
        }
    }

    *query_ext_len = cpstop.offset_from(query) as i32;
    *subject_ext_len = cqstop;

    if is_ungapped != 0 {
        *ungapped_ext_len = *query_ext_len;
    }

    best_score
}

pub unsafe extern "C-unwind" fn jumper_extend_right_compressed_with_traceback(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut JumperPrelimEditBlock,
    num_identical: *mut i32,
    left_extension: Boolean,
    ungapped_ext_len: *mut i32,
    jumper: *mut JUMP,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmax: *const u8;
    let cpmax4: *const u8;
    let mut cq: i32;
    let mut cq1: i32;
    let cqmax: i32;
    let cqmax4: i32;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut is_ungapped: Boolean = TRUE;

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query;
    cpmax = cp.offset(query_length as isize);

    /* or assume matches up to byte edge */
    cq = 0;
    cqmax = subject_length;

    cpmax4 = cpmax.sub(4);
    cqmax4 = cqmax - 4;

    /* skip the first pair as it is compared by the left extension */
    cp = cp.add(1);
    cq += 1;
    if left_extension == 0 {
        new_matches += 1;
    }

    while cp < cpmax && cq < cqmax && num_mismatches < max_mismatches {
        if cq & 3 == 0 && cp < cpmax4 && cq < cqmax4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.cast::<u32>().read_unaligned() {
                cp = cp.add(4);
                cq += 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.add(1);
            cq += 1;
            new_matches += 1;
            continue;
        }

        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax || *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 += 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                if cp1.offset(i as isize) >= cpmax || i + cq1 >= cqmax {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax {
                        break 'next_jp;
                    }
                    if *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 += 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            *num_identical += new_matches;
            new_matches = 0;
        }

        /* update recent errors */
        if (*jp).dcp == (*jp).dcq {
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            i = 0;
            while i < (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_MISMATCH as JumperOpType;
                i += 1;
            }
        } else if (*jp).dcp > (*jp).dcq {
            i = 0;
            while i < (*jp).dcp - (*jp).dcq {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_INSERTION as JumperOpType;
                i += 1;
            }
            if (*jp).dcq != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        } else {
            i = 0;
            while i < (*jp).dcq - (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_DELETION as JumperOpType;
                i += 1;
            }
            if (*jp).dcp != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        }

        /* save the length of the ungapped extension */
        if is_ungapped != 0 && (*jp).dcp != (*jp).dcq {
            *ungapped_ext_len = (cp.offset_from(query) as c_long - 1) as i32;
            is_ungapped = FALSE;
        }

        /* update cp and cq */
        cp = cp.offset((*jp).dcp as isize);
        cq += (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset((*jp).lng as isize);
            cq += (*jp).lng;
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, (*jp).lng as JumperOpType);
            trace <<= (*jp).lng;
            *num_identical += (*jp).lng;
            /* reset number of mismatches (we assume that error window is
            smaller than jp->lng) */
            num_mismatches = 0;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
        *num_identical += new_matches;
    }

    /* find optimal length of the extension */
    s_trim_extension(edit_script, -mismatch_score, &raw mut cp, &raw mut cq, num_identical, TRUE);

    *query_ext_len = cp.offset_from(query) as i32;
    *subject_ext_len = cq;

    if is_ungapped != 0 {
        *ungapped_ext_len = *query_ext_len;
    }

    /* return extension score */
    s_compute_extension_score(edit_script, match_score, mismatch_score, gap_open_score, gap_extend_score)
}

pub unsafe extern "C-unwind" fn jumper_extend_right_compressed_with_traceback_optimal(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    x_drop: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut JumperPrelimEditBlock,
    best_num_identical: *mut i32,
    left_extension: Boolean,
    ungapped_ext_len: *mut i32,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmax: *const u8;
    let cpmax4: *const u8;
    let mut cpstop: *const u8 = null();
    let mut cq: i32;
    let mut cq1: i32;
    let cqmax: i32;
    let cqmax4: i32;
    let mut cqstop: i32 = 0;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut is_ungapped: Boolean = TRUE;
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut num_ops: i32 = 0;
    let mut num_identical: i32 = *best_num_identical;
    /* 0 - no gap, JUMPER_INSERTION, JUMPER_DELETION for open insertion  or
    deletion */
    let mut last_gap_open: i32 = 0;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query;
    cpmax = cp.offset(query_length as isize);
    cp1 = cpmax;

    /* or assume matches up to byte edge */
    cq = 0;
    cqmax = subject_length;

    cpmax4 = cpmax.sub(4);
    cqmax4 = cqmax - 4;

    /* skip the first pair as it is compared by the left extension */
    cp = cp.add(1);
    cq += 1;
    if left_extension == 0 {
        new_matches += 1;
    }

    while cp < cpmax && cq < cqmax && num_mismatches < max_mismatches {
        if cq & 3 == 0 && cp < cpmax4 && cq < cqmax4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.cast::<u32>().read_unaligned() {
                cp = cp.add(4);
                cq += 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.add(1);
            cq += 1;
            new_matches += 1;
            continue;
        }

        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax || *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 += 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;

                if cp1 >= cpmax || i + cq1 >= cqmax {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax {
                        break;
                    }
                    if cq1 >= cqmax {
                        /*cp1 >= cpmax ||*/
                        break 'next_jp;
                    }
                    if *post_inc!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 += 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            num_identical += new_matches;
            score += new_matches * match_score;
            new_matches = 0;
            last_gap_open = 0;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            num_ops = (*edit_script).num_ops;
            best_score = score;
            *best_num_identical = num_identical;
        }

        if best_score - score > x_drop {
            break;
        }

        /* update recent errors */
        if (*jp).dcp == (*jp).dcq {
            score += (*jp).dcp * mismatch_score;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            i = 0;
            while i < (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_MISMATCH as JumperOpType;
                i += 1;
            }
        } else if (*jp).dcp > (*jp).dcq {
            i = 0;
            while i < (*jp).dcp - (*jp).dcq {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_INSERTION as JumperOpType;
                score += gap_extend_score;
                i += 1;
            }
            if last_gap_open != JUMPER_INSERTION {
                score += gap_open_score;
            }
            last_gap_open = JUMPER_INSERTION;
            if (*jp).dcq != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        } else {
            i = 0;
            while i < (*jp).dcq - (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_DELETION as JumperOpType;
                score += gap_extend_score;
                i += 1;
            }
            if last_gap_open != JUMPER_DELETION {
                score += gap_open_score;
            }
            last_gap_open = JUMPER_DELETION;
            if (*jp).dcp != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        }

        /* save the length of the ungapped extension */
        if is_ungapped != 0 && (*jp).dcp != (*jp).dcq {
            *ungapped_ext_len = (cp.offset_from(query) as c_long - 1) as i32;
            is_ungapped = FALSE;
        }

        /* update cp and cq */
        cp = cp.offset((*jp).dcp as isize);
        cq += (*jp).dcq;

        /* we have already checked that these are matches */
        if cp1 < cpmax && (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset((*jp).lng as isize);
            cq += (*jp).lng;
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, (*jp).lng as JumperOpType);
            trace <<= (*jp).lng;
            num_identical += (*jp).lng;
            score += (*jp).lng * match_score;
            last_gap_open = 0;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            num_ops = (*edit_script).num_ops;
            best_score = score;
            *best_num_identical = num_identical;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
        num_identical += new_matches;
        score += new_matches;
    }

    /* update optimal alignment extent */
    if score >= best_score {
        cpstop = cp;
        cqstop = cq;
        num_ops = (*edit_script).num_ops;
        best_score = score;
        *best_num_identical = num_identical;
    }

    *query_ext_len = cpstop.offset_from(query) as i32;
    *subject_ext_len = cqstop;
    (*edit_script).num_ops = num_ops;

    if is_ungapped != 0 {
        *ungapped_ext_len = *query_ext_len;
    }

    best_score
}

pub unsafe extern "C-unwind" fn jumper_extend_right(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut GapPrelimEditBlock,
    left_extension: Boolean,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmax: *const u8;
    let mut cq: i32;
    let mut cq1: i32;
    let cqmax: i32;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut score: i32 = 0;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() || edit_script.is_null() {
        return -1;
    }

    cp = query;
    cpmax = cp.offset(query_length as isize);

    /* or assume matches up to byte edge */
    cq = 0;
    cqmax = subject_length;

    /* skip the first pair as it is compared by the left extension */
    cp = cp.add(1);
    cq += 1;
    if left_extension == 0 {
        new_matches += 1;
    }

    while cp < cpmax && cq < cqmax && num_mismatches < max_mismatches {
        if *cp == *subject.offset(cq as isize) {
            score += match_score;
            cp = cp.add(1);
            cq += 1;
            new_matches += 1;
            continue;
        }

        /* handle ambiguous bases */
        /* this is only for 454
        jp = (cqmax - cq > 80) ? jumper : jumper_edge;
        */
        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax || *post_inc!(cp1) != *subject.offset(cq1 as isize) {
                        break 'next_jp;
                    }
                    cq1 += 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                if cp1.offset(i as isize) >= cpmax || i + cq1 >= cqmax {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax {
                        break 'next_jp;
                    }
                    if *post_inc!(cp1) != *subject.offset(cq1 as isize) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 += 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            gap_prelim_edit_block_add(edit_script, eGapAlignSub, new_matches);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            new_matches = 0;
        }

        /* another stop condition, ensures a positive score *--/
        if (!jp->lng && num_mismatches >= score + mismatch_score) {
        break;
        }
        */
        /* update score */
        if (*jp).dcp == (*jp).dcq {
            score += mismatch_score * (*jp).dcp;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            gap_prelim_edit_block_add(edit_script, eGapAlignSub, (*jp).dcp);
        } else if (*jp).dcp > (*jp).dcq {
            score += gap_open_score + gap_extend_score * ((*jp).dcp - (*jp).dcq);
            gap_prelim_edit_block_add(edit_script, eGapAlignIns, (*jp).dcp - (*jp).dcq);
            debug_assert!((*jp).dcq == 0);
        } else {
            score += gap_open_score + gap_extend_score * ((*jp).dcq - (*jp).dcp);
            gap_prelim_edit_block_add(edit_script, eGapAlignDel, (*jp).dcq - (*jp).dcp);
            debug_assert!((*jp).dcp == 0);
        }

        /* update cp and cq */
        cp = cp.offset((*jp).dcp as isize);
        cq += (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            score += match_score * (*jp).lng;
            cp = cp.offset((*jp).lng as isize);
            cq += (*jp).lng;

            gap_prelim_edit_block_add(edit_script, eGapAlignSub, (*jp).lng);
            trace <<= (*jp).lng;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        gap_prelim_edit_block_add(edit_script, eGapAlignSub, new_matches);
    }

    *query_ext_len = cp.offset_from(query) as i32;
    *subject_ext_len = cq;

    score
}

/// Right extension with traceback
pub unsafe extern "C-unwind" fn jumper_extend_right_with_traceback(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut JumperPrelimEditBlock,
    num_identical: *mut i32,
    left_extension: Boolean,
    ungapped_ext_len: *mut i32,
    jumper: *mut JUMP,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmax: *const u8;
    let mut cq: i32;
    let mut cq1: i32;
    let cqmax: i32;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut is_ungapped: Boolean = TRUE;

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query;
    cpmax = cp.offset(query_length as isize);

    /* or assume matches up to byte edge */
    cq = 0;
    cqmax = subject_length;

    /* skip the first pair as it is compared by the left extension */
    if left_extension != 0 {
        cp = cp.add(1);
        cq += 1;
    }

    while cp < cpmax && cq < cqmax && num_mismatches < max_mismatches {
        if *cp == *subject.offset(cq as isize) {
            cp = cp.add(1);
            cq += 1;
            new_matches += 1;
            continue;
        }

        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax || *post_inc!(cp1) != *subject.offset(cq1 as isize) {
                        break 'next_jp;
                    }
                    cq1 += 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset((*jp).dcp as isize);
                cq1 = cq + (*jp).dcq;
                if cp1.offset(i as isize) >= cpmax || i + cq1 >= cqmax {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 >= cpmax || cq1 >= cqmax {
                        break 'next_jp;
                    }
                    if *post_inc!(cp1) != *subject.offset(cq1 as isize) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 += 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            *num_identical += new_matches;
            new_matches = 0;
        }

        /* update recent errors */
        if (*jp).dcp == (*jp).dcq {
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            i = 0;
            while i < (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_MISMATCH as JumperOpType;
                i += 1;
            }
        } else if (*jp).dcp > (*jp).dcq {
            i = 0;
            while i < (*jp).dcp - (*jp).dcq {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_INSERTION as JumperOpType;
                i += 1;
            }
            if (*jp).dcq != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        } else {
            i = 0;
            while i < (*jp).dcq - (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_DELETION as JumperOpType;
                i += 1;
            }
            if (*jp).dcp != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        }

        /* save the length of the ungapped extension */
        if is_ungapped != 0 && (*jp).dcp != (*jp).dcq {
            *ungapped_ext_len = (cp.offset_from(query) as c_long - 1) as i32;
            is_ungapped = FALSE;
        }

        /* update cp and cq */
        cp = cp.offset((*jp).dcp as isize);
        cq += (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset((*jp).lng as isize);
            cq += (*jp).lng;
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, (*jp).lng as JumperOpType);
            trace <<= (*jp).lng;
            *num_identical += (*jp).lng;
            /* reset number of mismatches (we assume that error window is
            smaller than jp->lng) */
            num_mismatches = 0;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
        *num_identical += new_matches;
    }

    /* find optimal length of the extension */
    s_trim_extension(edit_script, -mismatch_score, &raw mut cp, &raw mut cq, num_identical, TRUE);

    *query_ext_len = cp.offset_from(query) as i32;
    *subject_ext_len = cq;

    if is_ungapped != 0 {
        *ungapped_ext_len = *query_ext_len;
    }

    /* return extension score */
    s_compute_extension_score(edit_script, match_score, mismatch_score, gap_open_score, gap_extend_score)
}

pub unsafe extern "C-unwind" fn jumper_extend_left_compressed(
    query: *const u8,
    subject: *const u8,
    query_offset: i32,
    subject_offset: i32,
    match_score: i32,
    mismatch_score: i32,
    _gap_open_score: i32,
    _gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    num_identical: *mut i32,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmin: *const u8;
    let cpmin4: *const u8;
    let mut cpstop: *const u8 = null();
    let mut cq: i32;
    let mut cq1: i32;
    let cqmin: i32;
    let cqmin4: i32;
    let mut cqstop: i32 = 0;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query.offset(query_offset as isize);
    cpmin = query;

    /* or assume matches up to byte edge */
    cq = subject_offset;
    cqmin = 0;

    cpmin4 = query.add(4);
    cqmin4 = 4;

    while cp >= cpmin && cq >= cqmin && num_mismatches < max_mismatches {
        if cq & 3 == 3 && cp >= cpmin4 && cq >= cqmin4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.sub(3).cast::<u32>().read_unaligned()
            {
                cp = cp.sub(4);
                cq -= 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.sub(1);
            cq -= 1;
            new_matches += 1;
            continue;
        }

        /* handle ambiguous bases */
        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin || *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 -= 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                if cp1.offset(-(i as isize)) < cpmin || cq1 - i < cqmin {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin {
                        break 'next_jp;
                    }
                    if *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 -= 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            *num_identical += new_matches;
            score = new_matches * match_score;
            new_matches = 0;
        }

        /* update recent errors and score */
        if (*jp).dcp == (*jp).dcq {
            score += mismatch_score * (*jp).dcp;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
        }
        /* note that we are not penalizing gaps */
        /* update cp and cq */
        cp = cp.offset(-((*jp).dcp as isize));
        cq -= (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset(-((*jp).lng as isize));
            cq -= (*jp).lng;
            trace <<= (*jp).lng;
            *num_identical += (*jp).lng;
            score += (*jp).lng * match_score;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            best_score = score;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        *num_identical += new_matches;
        score += new_matches * match_score;
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
        }
    }

    *query_ext_len = query.offset(query_offset as isize).offset_from(cpstop) as i32;
    *subject_ext_len = subject_offset - cqstop;

    best_score
}

pub unsafe extern "C-unwind" fn jumper_extend_left_compressed_with_traceback(
    query: *const u8,
    subject: *const u8,
    query_offset: i32,
    subject_offset: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut JumperPrelimEditBlock,
    num_identical: *mut i32,
    jumper: *mut JUMP,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmin: *const u8;
    let cpmin4: *const u8;
    let mut cq: i32;
    let mut cq1: i32;
    let cqmin: i32;
    let cqmin4: i32;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query.offset(query_offset as isize);
    cpmin = query;

    /* or assume matches up to byte edge */
    cq = subject_offset;
    cqmin = 0;

    cpmin4 = query.add(4);
    cqmin4 = 4;

    while cp >= cpmin && cq >= cqmin && num_mismatches < max_mismatches {
        if cq & 3 == 3 && cp >= cpmin4 && cq >= cqmin4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.sub(3).cast::<u32>().read_unaligned()
            {
                cp = cp.sub(4);
                cq -= 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.sub(1);
            cq -= 1;
            new_matches += 1;
            continue;
        }

        /* handle ambiguous bases */
        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin || *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 -= 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                if cp1.offset(-(i as isize)) < cpmin || cq1 - i < cqmin {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin {
                        break 'next_jp;
                    }
                    if *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 -= 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            *num_identical += new_matches;
            new_matches = 0;
        }

        /* update recent errors */
        if (*jp).dcp == (*jp).dcq {
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            i = 0;
            while i < (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_MISMATCH as JumperOpType;
                i += 1;
            }
        } else if (*jp).dcp > (*jp).dcq {
            i = 0;
            while i < (*jp).dcp - (*jp).dcq {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_INSERTION as JumperOpType;
                i += 1;
            }
            if (*jp).dcq != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        } else {
            i = 0;
            while i < (*jp).dcq - (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_DELETION as JumperOpType;
                i += 1;
            }
            if (*jp).dcp != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        }

        /* update cp and cq */
        cp = cp.offset(-((*jp).dcp as isize));
        cq -= (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset(-((*jp).lng as isize));
            cq -= (*jp).lng;
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, (*jp).lng as JumperOpType);
            trace <<= (*jp).lng;
            *num_identical += (*jp).lng;
            /* reset number of mismatches (we assume that error window is
            smaller than jp->lng) */
            num_mismatches = 0;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
        *num_identical += new_matches;
    }

    /* find optimal extension length */
    s_trim_extension(edit_script, -mismatch_score, &raw mut cp, &raw mut cq, num_identical, FALSE);

    *query_ext_len = query.offset(query_offset as isize).offset_from(cp) as i32;
    *subject_ext_len = subject_offset - cq;

    /* return extension score */
    s_compute_extension_score(edit_script, match_score, mismatch_score, gap_open_score, gap_extend_score)
}

pub unsafe extern "C-unwind" fn jumper_extend_left_compressed_with_traceback_optimal(
    query: *const u8,
    subject: *const u8,
    query_offset: i32,
    subject_offset: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    x_drop: i32,
    table: *mut u32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut JumperPrelimEditBlock,
    best_num_identical: *mut i32,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmin: *const u8;
    let cpmin4: *const u8;
    let mut cpstop: *const u8 = null();
    let mut cq: i32;
    let mut cq1: i32;
    let cqmin: i32;
    let cqmin4: i32;
    let mut cqstop: i32 = 0;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let mut score: i32 = 0;
    let mut best_score: i32 = 0;
    let mut num_ops: i32 = 0;
    let mut num_identical: i32 = *best_num_identical;
    /* 0 - no gap, JUMPER_INSERTION, JUMPER_DELETION for open insertion  or
    deletion */
    let mut last_gap_open: i32 = 0;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() {
        return -1;
    }

    cp = query.offset(query_offset as isize);
    cpmin = query;
    cp1 = cpmin;

    /* or assume matches up to byte edge */
    cq = subject_offset;
    cqmin = 0;

    cpmin4 = query.add(4);
    cqmin4 = 4;

    while cp >= cpmin && cq >= cqmin && num_mismatches < max_mismatches {
        if cq & 3 == 3 && cp >= cpmin4 && cq >= cqmin4 {
            if *table.add(*subject.offset((cq / 4) as isize) as usize) == cp.sub(3).cast::<u32>().read_unaligned()
            {
                cp = cp.sub(4);
                cq -= 4;
                new_matches += 4;
                continue;
            }
        }

        if *cp as i32 == UNPACK_BASE(subject, cq) {
            cp = cp.sub(1);
            cq -= 1;
            new_matches += 1;
            continue;
        }

        /* handle ambiguous bases */
        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin || *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        break 'next_jp;
                    }
                    cq1 -= 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;

                if cp1 <= cpmin || cq1 - i < cqmin {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 < cpmin {
                        break;
                    }
                    if cq1 < cqmin {
                        /*cp1 < cpmin ||*/
                        break 'next_jp;
                    }
                    if *post_dec!(cp1) as i32 != UNPACK_BASE(subject, cq1) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 -= 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            num_identical += new_matches;
            score += new_matches * match_score;
            new_matches = 0;
            last_gap_open = 0;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            best_score = score;
            num_ops = (*edit_script).num_ops;
            *best_num_identical = num_identical;
        }

        if best_score - score > x_drop {
            break;
        }

        /* update recent errors */
        if (*jp).dcp == (*jp).dcq {
            score += (*jp).dcp * mismatch_score;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            i = 0;
            while i < (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_MISMATCH as JumperOpType;
                i += 1;
            }
        } else if (*jp).dcp > (*jp).dcq {
            i = 0;
            while i < (*jp).dcp - (*jp).dcq {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_INSERTION as JumperOpType;
                score += gap_extend_score;
                i += 1;
            }
            if last_gap_open != JUMPER_INSERTION {
                score += gap_open_score;
            }
            last_gap_open = JUMPER_INSERTION;
            if (*jp).dcq != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        } else {
            i = 0;
            while i < (*jp).dcq - (*jp).dcp {
                debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
                *(*edit_script).edit_ops.offset(post_inc!((*edit_script).num_ops) as isize) =
                    JUMPER_DELETION as JumperOpType;
                score += gap_extend_score;
                i += 1;
            }
            if last_gap_open != JUMPER_DELETION {
                score += gap_open_score;
            }
            last_gap_open = JUMPER_DELETION;
            if (*jp).dcp != 0 {
                /* either jp->dcp r jp->dcq must be zero or jp->dcp == jp->dcq
                otherwise number of mismatches must be updated here */
                debug_assert!(false);
            }
        }

        /* update cp and cq */
        cp = cp.offset(-((*jp).dcp as isize));
        cq -= (*jp).dcq;

        /* we have already checked that these are matches */
        if cp1 > cpmin && (*jp).ok == 0 && (*jp).lng != 0 {
            cp = cp.offset(-((*jp).lng as isize));
            cq -= (*jp).lng;
            debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
            JUMPER_EDIT_BLOCK_ADD(edit_script, (*jp).lng as JumperOpType);
            trace <<= (*jp).lng;
            num_identical += (*jp).lng;
            score += (*jp).lng * match_score;
            last_gap_open = 0;
        }

        /* update optimal alignment extent */
        if score >= best_score {
            cpstop = cp;
            cqstop = cq;
            best_score = score;
            num_ops = (*edit_script).num_ops;
            *best_num_identical = num_identical;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        debug_assert!((*edit_script).num_ops < (*edit_script).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(edit_script, new_matches as JumperOpType);
        num_identical += new_matches;
        score += new_matches * match_score;
    }

    /* update optimal alignment extent */
    if score >= best_score {
        cpstop = cp;
        cqstop = cq;
        best_score = score;
        num_ops = (*edit_script).num_ops;
        *best_num_identical = num_identical;
    }

    *query_ext_len = query.offset(query_offset as isize).offset_from(cpstop) as i32;
    *subject_ext_len = subject_offset - cqstop;
    (*edit_script).num_ops = num_ops;

    /* return extension score */
    best_score
}

pub unsafe extern "C-unwind" fn jumper_extend_left(
    query: *const u8,
    subject: *const u8,
    query_offset: i32,
    subject_offset: i32,
    match_score: i32,
    mismatch_score: i32,
    gap_open_score: i32,
    gap_extend_score: i32,
    max_mismatches: i32,
    window: i32,
    query_ext_len: *mut i32,
    subject_ext_len: *mut i32,
    edit_script: *mut GapPrelimEditBlock,
) -> i32 {
    let mut cp: *const u8;
    let mut cp1: *const u8;
    let cpmin: *const u8;
    let mut cq: i32;
    let mut cq1: i32;
    let cqmin: i32;
    let mut i: i32;
    let mut n: i32;
    let mut jp: *mut JUMP;
    let mut score: i32 = 0;
    let mut num_mismatches: i32 = 0;
    let mut new_matches: i32 = 0;
    let mut trace: u32 = 0;
    let trace_mask: u32 = ((1i32 << max_mismatches) - 1) as u32;
    let jumper: *mut JUMP = jumper_default.as_ptr().cast_mut();

    if query.is_null() || subject.is_null() || edit_script.is_null() {
        return -1;
    }

    cp = query.offset(query_offset as isize);
    cpmin = query;

    /* or assume matches up to byte edge */
    cq = subject_offset;
    cqmin = 0;

    while cp >= cpmin && cq >= cqmin && num_mismatches < max_mismatches {
        if *cp == *subject.offset(cq as isize) {
            score += match_score;
            cp = cp.sub(1);
            cq -= 1;
            new_matches += 1;
            continue;
        }

        /* handle ambiguous bases */
        jp = jumper;
        jp = jp.sub(1);
        'l2: while !post_inc!(jp).is_null() {
            'next_jp: {
                /* 1, 1, 0, 0 = last always accepted */
                if (*jp).lng == 0 {
                    break 'l2;
                }

                n = 0;
                i = (*jp).ok;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin || *post_dec!(cp1) != *subject.offset(cq1 as isize) {
                        break 'next_jp;
                    }
                    cq1 -= 1;
                }

                n = 0;
                i = (*jp).lng;
                cp1 = cp.offset(-((*jp).dcp as isize));
                cq1 = cq - (*jp).dcq;
                if cp1.offset(-(i as isize)) < cpmin || cq1 - i < cqmin {
                    continue 'l2;
                }
                while post_dec!(i) != 0 {
                    if cp1 < cpmin || cq1 < cqmin {
                        break 'next_jp;
                    }
                    if *post_dec!(cp1) != *subject.offset(cq1 as isize) {
                        if pre_inc!(n) > (*jp).ok {
                            break 'next_jp;
                        }
                    }
                    cq1 -= 1;
                }
                /* current jumper row works */
                break 'l2;
            }
            continue;
        }

        if new_matches != 0 {
            gap_prelim_edit_block_add(edit_script, eGapAlignSub, new_matches);
            if trace != 0 {
                if new_matches < window {
                    trace <<= new_matches;
                } else {
                    trace = 0;
                }
            }
            new_matches = 0;
        }

        /* another stop condition, ensures a positive score *--/
        if (!jp->lng && num_mismatches >= score + mismatch_score) {
        break;
        }
        */
        /* update score */
        if (*jp).dcp == (*jp).dcq {
            score += mismatch_score * (*jp).dcp;
            if trace & trace_mask != 0 {
                num_mismatches += (*jp).dcp;
                trace <<= (*jp).dcp;
                trace |= ((1i32 << (*jp).dcp) - 1) as u32;
            } else {
                num_mismatches = (*jp).dcp;
                trace = ((1i32 << (*jp).dcp) - 1) as u32;
            }
            gap_prelim_edit_block_add(edit_script, eGapAlignSub, (*jp).dcp);
        } else if (*jp).dcp > (*jp).dcq {
            score += gap_open_score + gap_extend_score * ((*jp).dcp - (*jp).dcq);
            gap_prelim_edit_block_add(edit_script, eGapAlignIns, (*jp).dcp - (*jp).dcq);
            debug_assert!((*jp).dcq == 0);
        } else {
            score += gap_open_score + gap_extend_score * ((*jp).dcq - (*jp).dcp);
            gap_prelim_edit_block_add(edit_script, eGapAlignDel, (*jp).dcq - (*jp).dcp);
            debug_assert!((*jp).dcp == 0);
        }

        /* update cp and cq */
        cp = cp.offset(-((*jp).dcp as isize));
        cq -= (*jp).dcq;

        /* we have already checked that these are matches */
        if (*jp).ok == 0 && (*jp).lng != 0 {
            score += match_score * (*jp).lng;
            cp = cp.offset(-((*jp).lng as isize));
            cq -= (*jp).lng;

            gap_prelim_edit_block_add(edit_script, eGapAlignSub, (*jp).lng);
            trace <<= (*jp).lng;
        }
    }

    /* if matches all the way to the end of a sequence */
    if new_matches != 0 {
        gap_prelim_edit_block_add(edit_script, eGapAlignSub, new_matches);
    }

    *query_ext_len = query.offset(query_offset as isize).offset_from(cp) as i32;
    *subject_ext_len = subject_offset - cq;

    score
}

/// Jumper gapped alignment with traceback; 1 base per byte in query, 4 bases
/// per byte in subject
pub unsafe extern "C-unwind" fn jumper_gapped_alignment_compressed_with_traceback(
    query: *const u8,
    subject: *const u8,
    query_length: i32,
    subject_length: i32,
    query_start: i32,
    subject_start: i32,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    num_identical: *mut i32,
    right_ungapped_ext_len: *mut i32,
) -> i32 {
    let mut score_left: i32 = 0;
    let mut score_right: i32 = 0;
    let mut q_ext_len: i32 = 0;
    let mut s_ext_len: i32 = 0;
    let q_length: i32;
    let s_length: i32;
    let offset_adjustment: i32;
    let mut left_ext_done: Boolean = FALSE;
    let k_base_n: u8 = 14;
    let mut i: i32;

    debug_assert!(!(*gap_align).jumper.is_null());

    *num_identical = 0;

    let rev_prelim_block: *mut *mut JumperPrelimEditBlock = &raw mut (*(*gap_align).jumper).left_prelim_block;

    let fwd_prelim_block: *mut *mut JumperPrelimEditBlock =
        &raw mut (*(*gap_align).jumper).right_prelim_block;

    /* reallocate gapped preliminary edit blocks if necessary;
    edit scripts should not be longer than 2 times the length of the shorter
    sequence, so memory reallocation will not be necessary */
    if (*rev_prelim_block).is_null()
        || (*fwd_prelim_block).is_null()
        || (**rev_prelim_block).num_allocated < 2 * MIN(query_length, subject_length)
    {
        jumper_prelim_edit_block_free(*rev_prelim_block);
        *rev_prelim_block = jumper_prelim_edit_block_new(2 * MIN(query_length, subject_length));

        jumper_prelim_edit_block_free(*fwd_prelim_block);
        *fwd_prelim_block = jumper_prelim_edit_block_new(2 * MIN(query_length, subject_length));
    }
    s_reset_jumper_prelim_edit_blocks(*rev_prelim_block, *fwd_prelim_block);

    /* this is currently needed for right extension */
    offset_adjustment = COMPRESSION_RATIO - subject_start % COMPRESSION_RATIO;

    q_length = query_start + offset_adjustment;
    s_length = subject_start + offset_adjustment;

    if query_start > 0 && subject_start > 0 {
        score_left = jumper_extend_left_compressed_with_traceback_optimal(
            query,
            subject,
            q_length,
            s_length,
            (*score_params).reward as i32,
            (*score_params).penalty as i32,
            -(*score_params).gap_open,
            -(*score_params).gap_extend,
            (*gap_align).max_mismatches,
            (*gap_align).mismatch_window,
            (*gap_align).gap_x_dropoff,
            (*(*gap_align).jumper).table,
            &raw mut q_ext_len,
            &raw mut s_ext_len,
            *rev_prelim_block,
            num_identical,
        );

        (*gap_align).query_start = q_length - q_ext_len + 1;
        (*gap_align).subject_start = s_length - s_ext_len + 1;
        left_ext_done = TRUE;
        debug_assert!((*gap_align).query_start >= 0);
        debug_assert!((*gap_align).subject_start >= 0);
    } else {
        (*gap_align).query_start = query_start;
        (*gap_align).subject_start = subject_start;
    }

    if query_start < query_length - 1 && subject_start < subject_length - 1 {
        score_right = jumper_extend_right_compressed_with_traceback_optimal(
            query.offset(q_length as isize),
            subject.offset(((s_length + 3) / 4) as isize),
            query_length - q_length,
            subject_length - s_length,
            (*score_params).reward as i32,
            (*score_params).penalty as i32,
            -(*score_params).gap_open,
            -(*score_params).gap_extend,
            (*gap_align).max_mismatches,
            (*gap_align).mismatch_window,
            (*gap_align).gap_x_dropoff,
            (*(*gap_align).jumper).table,
            &raw mut q_ext_len,
            &raw mut s_ext_len,
            *fwd_prelim_block,
            num_identical,
            left_ext_done,
            right_ungapped_ext_len,
        );

        (*gap_align).query_stop = q_length + q_ext_len;
        (*gap_align).subject_stop = s_length + s_ext_len;
    } else {
        (*gap_align).query_stop = query_start;
        (*gap_align).subject_stop = subject_start;
    }

    (*gap_align).score = score_left + score_right;

    if offset_adjustment != 0 && left_ext_done == 0 {
        debug_assert!((**rev_prelim_block).num_ops < (**rev_prelim_block).num_allocated);
        JUMPER_EDIT_BLOCK_ADD(*rev_prelim_block, offset_adjustment as JumperOpType);

        *num_identical += offset_adjustment;
        (*gap_align).score += offset_adjustment * (*score_params).reward as i32;
    }
    if offset_adjustment != 0 && *right_ungapped_ext_len != 0 {
        *right_ungapped_ext_len += offset_adjustment;
    }

    /* Remove mismatch penalty for Ns. We assume that there are no gaps
    corresponfding to Ns (gaps may happen, but are unlikely). This to
    ensure that an alignment spanning the whole read containing a few Ns
    has a larger score than one covering a part. */
    i = (*gap_align).query_start;
    while i < (*gap_align).query_stop {
        if *query.offset(i as isize) == k_base_n {
            (*gap_align).score -= (*score_params).penalty as i32;
        }
        i += 1;
    }

    0
}

/// Test whether an HSP should be saved
pub unsafe extern "C-unwind" fn jumper_good_align(
    gap_align: *const BlastGapAlignStruct,
    hit_params: *const BlastHitSavingParameters,
    num_identical: i32,
    context_info: *mut BlastContextInfo,
) -> Boolean {
    let align_len: i32;
    let mut cutoff_score: i32;
    let edit_dist: i32;
    let score: i32 = (*gap_align).score;

    align_len = MAX(
        (*gap_align).query_stop - (*gap_align).query_start,
        (*gap_align).subject_stop - (*gap_align).subject_start,
    );

    /* check percent identity */
    if (100.0 * num_identical as f64 / align_len as f64) < (*(*hit_params).options).percent_identity {
        return FALSE;
    }

    /* for spliced alignments thresholds apply to the final spliced
    alignment */
    if (*(*hit_params).options).splice != 0 {
        return TRUE;
    }

    cutoff_score = 0;
    if (*(*hit_params).options).cutoff_score_fun[1] != 0 {
        cutoff_score = ((*(*hit_params).options).cutoff_score_fun[0]
            + (*context_info).query_length * (*(*hit_params).options).cutoff_score_fun[1])
            / 100;
    } else if (*(*hit_params).options).cutoff_score == 0 {
        cutoff_score = get_cutoff_score((*context_info).query_length);
    } else {
        cutoff_score = (*(*hit_params).options).cutoff_score;
    }

    /* for continuous alignments check score threshold here */
    if score < cutoff_score {
        return FALSE;
    }

    edit_dist = align_len - num_identical;
    if edit_dist > (*(*hit_params).options).max_edit_distance {
        return FALSE;
    }

    TRUE
}

pub unsafe extern "C-unwind" fn jumper_edits_block_free(mut block: *mut JumperEditsBlock) -> *mut JumperEditsBlock {
    if block.is_null() {
        return null_mut();
    }

    if !(*block).edits.is_null() {
        sfree!((*block).edits);
    }
    sfree!(block);

    null_mut()
}

pub unsafe extern "C-unwind" fn jumper_edits_block_new(num: i32) -> *mut JumperEditsBlock {
    let retval: *mut JumperEditsBlock = calloc(1, size_of::<JumperEditsBlock>()).cast();

    if retval.is_null() {
        return null_mut();
    }

    (*retval).edits = calloc(num as usize, size_of::<JumperEdit>()).cast();
    if (*retval).edits.is_null() {
        jumper_edits_block_free(retval);
        return null_mut();
    }

    (*retval).num_edits = 0;
    retval
}

pub unsafe extern "C-unwind" fn jumper_edits_block_dup(block: *const JumperEditsBlock) -> *mut JumperEditsBlock {
    let mut retval: *mut JumperEditsBlock = null_mut();

    if block.is_null() {
        return null_mut();
    }

    retval = jumper_edits_block_new((*block).num_edits);
    if !retval.is_null() {
        memcpy(
            (*retval).edits.cast(),
            (*block).edits.cast(),
            (*block).num_edits as usize * size_of::<JumperEdit>(),
        );
        (*retval).num_edits = (*block).num_edits;
    }

    retval
}

pub unsafe extern "C-unwind" fn jumper_find_edits(
    query: *const u8,
    subject: *const u8,
    gap_align: *mut BlastGapAlignStruct,
) -> *mut JumperEditsBlock {
    let k_gap: u8 = 15;
    let mut q_pos: i32 = (*gap_align).query_start;
    let mut s_pos: i32 = (*gap_align).subject_start;

    let left_ext: *mut JumperPrelimEditBlock = (*(*gap_align).jumper).left_prelim_block;
    let right_ext: *mut JumperPrelimEditBlock = (*(*gap_align).jumper).right_prelim_block;

    let mut retval: *mut JumperEditsBlock = null_mut();
    let len: i32 = (*left_ext).num_ops + (*right_ext).num_ops;
    let mut i: i32;
    let mut k: i32;

    retval = jumper_edits_block_new(len);
    if retval.is_null() {
        return null_mut();
    }
    k = 0;
    i = (*left_ext).num_ops - 1;
    while i >= 0 {
        debug_assert!(k < len);

        let edit: *mut JumperEdit = (*retval).edits.offset(k as isize);
        let edit_op: *mut JumperOpType = (*left_ext).edit_ops.offset(i as isize);
        match *edit_op as i32 {
            JUMPER_MISMATCH => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = *query.offset(q_pos as isize);
                (*edit).subject_base = UNPACK_BASE(subject, s_pos) as u8;
                q_pos += 1;
                s_pos += 1;
                k += 1;
            }
            JUMPER_DELETION => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = k_gap;
                (*edit).subject_base = UNPACK_BASE(subject, s_pos) as u8;
                s_pos += 1;
                k += 1;
            }
            JUMPER_INSERTION => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = *query.offset(q_pos as isize);
                (*edit).subject_base = k_gap;
                q_pos += 1;
                k += 1;
            }
            _ => {
                q_pos += *edit_op as i32;
                s_pos += *edit_op as i32;
            }
        }
        i -= 1;
    }

    i = 0;
    while i < (*right_ext).num_ops {
        debug_assert!(k < len);

        let edit: *mut JumperEdit = (*retval).edits.offset(k as isize);
        let edit_op: *mut JumperOpType = (*right_ext).edit_ops.offset(i as isize);
        match *edit_op as i32 {
            JUMPER_MISMATCH => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = *query.offset(q_pos as isize);
                (*edit).subject_base = UNPACK_BASE(subject, s_pos) as u8;
                q_pos += 1;
                s_pos += 1;
                k += 1;
            }
            JUMPER_DELETION => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = k_gap;
                (*edit).subject_base = UNPACK_BASE(subject, s_pos) as u8;
                s_pos += 1;
                k += 1;
            }
            JUMPER_INSERTION => {
                (*edit).query_pos = q_pos;
                (*edit).query_base = *query.offset(q_pos as isize);
                (*edit).subject_base = k_gap;
                q_pos += 1;
                k += 1;
            }
            _ => {
                q_pos += *edit_op as i32;
                s_pos += *edit_op as i32;
            }
        }
        i += 1;
    }

    (*retval).num_edits = k;

    debug_assert!(k <= len);
    debug_assert!(q_pos == (*gap_align).query_stop);
    debug_assert!(s_pos == (*gap_align).subject_stop);

    retval
}

pub unsafe extern "C-unwind" fn jumper_edits_block_combine(
    block_ptr: *mut *mut JumperEditsBlock,
    append_ptr: *mut *mut JumperEditsBlock,
) -> *mut JumperEditsBlock {
    let mut i: i32;
    let mut block: *mut JumperEditsBlock = null_mut();
    let mut append: *mut JumperEditsBlock = null_mut();

    if block_ptr.is_null() || (*block_ptr).is_null() || append_ptr.is_null() {
        return null_mut();
    }

    block = *block_ptr;
    append = *append_ptr;

    if append.is_null() || (*append).num_edits == 0 {
        *append_ptr = jumper_edits_block_free(*append_ptr);
        return block;
    }

    (*block).edits = realloc(
        (*block).edits.cast(),
        ((*block).num_edits + (*append).num_edits) as usize * size_of::<JumperEdit>(),
    )
    .cast();

    if (*block).edits.is_null() {
        return null_mut();
    }
    i = 0;
    while i < (*append).num_edits {
        *(*block).edits.offset(post_inc!((*block).num_edits) as isize) = *(*append).edits.offset(i as isize);
        i += 1;
    }

    *append_ptr = jumper_edits_block_free(*append_ptr);

    block
}

pub unsafe extern "C-unwind" fn gap_edit_script_combine(
    edit_script_ptr: *mut *mut GapEditScript,
    append_ptr: *mut *mut GapEditScript,
) -> *mut GapEditScript {
    let mut i: i32 = 0;
    let mut edit_script: *mut GapEditScript = null_mut();
    let mut append: *mut GapEditScript = null_mut();

    if edit_script_ptr.is_null() || (*edit_script_ptr).is_null() || append_ptr.is_null() {
        return null_mut();
    }

    edit_script = *edit_script_ptr;
    append = *append_ptr;

    if append.is_null() || (*append).size == 0 {
        *append_ptr = gap_edit_script_delete(*append_ptr);
        return edit_script;
    }

    (*edit_script).op_type = realloc(
        (*edit_script).op_type.cast(),
        ((*edit_script).size + (*append).size) as usize * size_of::<EGapAlignOpType>(),
    )
    .cast();
    if (*edit_script).op_type.is_null() {
        return null_mut();
    }
    (*edit_script).num = realloc(
        (*edit_script).num.cast(),
        ((*edit_script).size + (*append).size) as usize * size_of::<i32>(),
    )
    .cast();
    if (*edit_script).num.is_null() {
        return null_mut();
    }

    if *(*edit_script).op_type.offset(((*edit_script).size - 1) as isize) == *(*append).op_type.add(0) {
        *(*edit_script).num.offset(((*edit_script).size - 1) as isize) += *(*append).num.add(0);
        i = 1;
    }
    while i < (*append).size {
        *(*edit_script).op_type.offset((*edit_script).size as isize) = *(*append).op_type.offset(i as isize);
        *(*edit_script).num.offset((*edit_script).size as isize) = *(*append).num.offset(i as isize);
        (*edit_script).size += 1;
        i += 1;
    }

    *append_ptr = gap_edit_script_delete(*append_ptr);

    edit_script
}

pub const NUM_SIGNALS: i32 = 8;

/// Record subject bases pre and post alignment in HSP as possible splice
/// signals and set a flag for recognized signals
pub unsafe extern "C-unwind" fn jumper_find_splice_signals(
    hsp: *mut BlastHSP,
    query_len: i32,
    subject: *const u8,
    subject_len: i32,
) -> i32 {
    if hsp.is_null() || subject.is_null() {
        return -1;
    }

    if (*hsp).query.offset == 0 || (*hsp).subject.offset < 2 {
        (*(*hsp).map_info).left_edge = MAPPER_EXON as u8;
    } else {
        (*(*hsp).map_info).left_edge = (UNPACK_BASE(subject, (*hsp).subject.offset - 2) << 2
            | UNPACK_BASE(subject, (*hsp).subject.offset - 1)) as u8;
    }

    if (*hsp).query.end == query_len || (*hsp).subject.end == subject_len {
        (*(*hsp).map_info).right_edge = MAPPER_EXON as u8;
    } else {
        (*(*hsp).map_info).right_edge = (UNPACK_BASE(subject, (*hsp).subject.end) << 2
            | UNPACK_BASE(subject, (*hsp).subject.end + 1)) as u8;
    }

    0
}

pub unsafe extern "C-unwind" fn sequence_overhangs_free(
    mut overhangs: *mut SequenceOverhangs,
) -> *mut SequenceOverhangs {
    if overhangs.is_null() {
        return null_mut();
    }

    if !(*overhangs).left.is_null() {
        sfree!((*overhangs).left);
    }

    if !(*overhangs).right.is_null() {
        sfree!((*overhangs).right);
    }

    sfree!(overhangs);
    null_mut()
}

pub unsafe extern "C-unwind" fn s_save_subject_overhangs(
    hsp: *mut BlastHSP,
    subject: *mut u8,
    query_len: i32,
) -> i32 {
    let mut overhangs: *mut SequenceOverhangs = null_mut();
    let k_min_overhang_length: i32 = 0;
    let k_max_subject_overhang: i32 = if query_len < 400 { 30 } else { 60 };

    if (*hsp).query.offset < k_min_overhang_length && query_len - (*hsp).query.end < k_min_overhang_length {
        return 0;
    }

    overhangs = calloc(1, size_of::<SequenceOverhangs>()).cast();
    if overhangs.is_null() {
        return -1;
    }

    if (*hsp).query.offset >= k_min_overhang_length {
        let mut i: i32;
        /* at least two subject bases are needed for the search for splice
        signals */
        let mut len: i32 = MIN(MAX((*hsp).query.offset, 2), k_max_subject_overhang);
        let overhang: *mut u8 = calloc(len as usize, size_of::<u8>()).cast();
        if overhang.is_null() {
            sequence_overhangs_free(overhangs);
            return -1;
        }
        if (*hsp).subject.offset < len {
            len = (*hsp).subject.offset;
        }
        i = 0;
        while i < len {
            *overhang.offset(i as isize) = UNPACK_BASE(subject, (*hsp).subject.offset - len + i) as u8;
            i += 1;
        }
        (*overhangs).left = overhang;
        (*overhangs).left_len = len;
    }

    if (*hsp).query.end <= query_len - k_min_overhang_length {
        let mut i: i32;
        let len: i32;
        /* right side overhangs are used to populate SAM MD tag, so we need
        to save a long overhang, unless very few query bases are left and
        we are not expecting to find another local alignment */
        if query_len - (*hsp).query.end + 1 < 6 {
            len = MIN(MAX(query_len - (*hsp).query.end + 1, 2), k_max_subject_overhang);
        } else {
            len = k_max_subject_overhang;
        }
        let overhang: *mut u8 = calloc(len as usize, size_of::<u8>()).cast();
        if overhang.is_null() {
            sequence_overhangs_free(overhangs);
            return -1;
        }
        i = 0;
        while i < len {
            /* hsp->subject.end is an open limit */
            *overhang.offset(i as isize) = UNPACK_BASE(subject, (*hsp).subject.end + i) as u8;
            i += 1;
        }
        (*overhangs).right = overhang;
        (*overhangs).right_len = len;
    }

    (*(*hsp).map_info).subject_overhangs = overhangs;

    0
}

pub unsafe extern "C" fn s_compare_offset_pairs_by_diag_query(a: *const c_void, b: *const c_void) -> i32 {
    let first: *mut BlastOffsetPair = a.cast_mut().cast();
    let second: *mut BlastOffsetPair = b.cast_mut().cast();

    let first_diag: i32 = ((*first).qs_offsets.s_off.wrapping_sub((*first).qs_offsets.q_off)) as i32;
    let second_diag: i32 = ((*second).qs_offsets.s_off.wrapping_sub((*second).qs_offsets.q_off)) as i32;

    if first_diag < second_diag {
        return -1;
    }
    if first_diag > second_diag {
        return 1;
    }

    if (*first).qs_offsets.q_off < (*second).qs_offsets.q_off {
        return -1;
    }
    if (*first).qs_offsets.q_off > (*second).qs_offsets.q_off {
        return 1;
    }

    if (*first).qs_offsets.s_off < (*second).qs_offsets.s_off {
        return -1;
    }
    if (*first).qs_offsets.s_off > (*second).qs_offsets.s_off {
        return 1;
    }

    0
}

/// Create an HSP from a word hit
pub unsafe extern "C-unwind" fn s_create_hsp_for_word_hit(
    q_offset: i32,
    s_offset: i32,
    length: i32,
    context: i32,
    query: *const u8,
    query_info: *const BlastQueryInfo,
    subject: *const BLAST_SequenceBlk,
    query_len: i32,
) -> *mut BlastHSP {
    let mut retval: *mut BlastHSP = null_mut();
    let mut edit_script: *mut GapEditScript = null_mut();
    let status: i16;
    let mut i: i32;
    let mut num_ns: i32 = 0;

    edit_script = gap_edit_script_new(1);
    if edit_script.is_null() {
        return null_mut();
    }

    *(*edit_script).num.add(0) = length;
    *(*edit_script).op_type.add(0) = eGapAlignSub;

    status = blast_hsp_init(
        q_offset,
        q_offset + length,
        s_offset,
        s_offset + length,
        q_offset,
        s_offset,
        context,
        (*(*query_info).contexts.offset(context as isize)).frame as i16,
        (*subject).frame,
        length,
        &raw mut edit_script,
        &raw mut retval,
    );
    if status != 0 {
        if !retval.is_null() {
            blast_hsp_free(retval);
        } else {
            gap_edit_script_delete(edit_script);
        }
        return null_mut();
    }

    (*retval).map_info = blast_hsp_mapping_info_new();
    if (*retval).map_info.is_null() {
        blast_hsp_free(retval);
        return null_mut();
    }

    /* ambiguous bases in query are allowed for extending small word matches,
    so there can be Ns within the word hit */
    i = 0;
    while i < length {
        if *query.offset((q_offset + i) as isize) & 0xfc != 0 {
            num_ns += 1;
        }
        i += 1;
    }

    (*retval).num_ident = length - num_ns;
    (*retval).evalue = 0.0;
    (*(*retval).map_info).edits = jumper_edits_block_new(num_ns);
    if (*(*retval).map_info).edits.is_null() {
        blast_hsp_free(retval);
        return null_mut();
    }

    /* add edits for ambiguous bases */
    i = 0;
    while i < length {
        if *query.offset((q_offset + i) as isize) & 0xfc != 0 {
            let edit: *mut JumperEdit = (*(*(*retval).map_info).edits)
                .edits
                .offset((*(*(*retval).map_info).edits).num_edits as isize);

            debug_assert!((*(*(*retval).map_info).edits).num_edits < num_ns);
            (*edit).query_pos = q_offset + i;
            (*edit).query_base = *query.offset((q_offset + i) as isize);
            (*edit).subject_base = UNPACK_BASE((*subject).sequence, s_offset + i) as u8;
            (*(*(*retval).map_info).edits).num_edits += 1;
        }
        i += 1;
    }

    /* FIXME: This is currently needed because these splice sites are used
    in finding splice signals for overlapping HSPs */
    jumper_find_splice_signals(retval, query_len, (*subject).sequence, (*subject).length);

    s_save_subject_overhangs(retval, (*subject).sequence, query_len);

    retval
}

pub unsafe extern "C-unwind" fn s_create_hsp(
    query_seq: *mut u8,
    query_len: i32,
    context: i32,
    query_info: *mut BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    subject: *mut BLAST_SequenceBlk,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
) -> *mut BlastHSP {
    let mut num_identical: i32 = 0;
    let status: i32;
    let mut new_hsp: *mut BlastHSP = null_mut();

    if getenv(c"MAPPER_NO_GAP_SHIFT".as_ptr()).is_null() {
        s_shift_gaps(
            gap_align,
            query_seq,
            (*subject).sequence,
            query_len,
            (*subject).length,
            (*score_params).penalty as i32,
            &raw mut num_identical,
        );
    }

    (*gap_align).edit_script = jumper_prelim_edit_block_to_gap_edit_script(
        (*(*gap_align).jumper).left_prelim_block,
        (*(*gap_align).jumper).right_prelim_block,
    );

    status = blast_hsp_init(
        (*gap_align).query_start,
        (*gap_align).query_stop,
        (*gap_align).subject_start,
        (*gap_align).subject_stop,
        (*gap_align).query_start,
        (*gap_align).subject_start,
        context,
        (*(*query_info).contexts.offset(context as isize)).frame as i16,
        (*subject).frame,
        (*gap_align).score,
        &raw mut (*gap_align).edit_script,
        &raw mut new_hsp,
    ) as i32;

    if new_hsp.is_null() || status != 0 {
        return null_mut();
    }
    (*new_hsp).map_info = blast_hsp_mapping_info_new();
    if (*new_hsp).map_info.is_null() {
        return null_mut();
    }

    (*new_hsp).num_ident = num_identical;
    (*new_hsp).evalue = 0.0;
    (*(*new_hsp).map_info).edits = jumper_find_edits(query_seq, (*subject).sequence, gap_align);

    if (*(*hit_params).options).splice != 0 {
        /* FIXME: This is currently needed because these splice
        sites are used in finding splice signals for overlapping
        HSPs */
        jumper_find_splice_signals(new_hsp, query_len, (*subject).sequence, (*subject).length);

        s_save_subject_overhangs(new_hsp, (*subject).sequence, query_len);
    }

    new_hsp
}

/// for mapping this may only work if we hash genome and scan reads
pub unsafe extern "C-unwind" fn blast_na_extend_jumper(
    offset_pairs: *mut BlastOffsetPair,
    num_hits: i32,
    _word_params: *const BlastInitialWordParameters,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    lookup_wrap: *mut LookupTableWrap,
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    query_info: *mut BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    hsp_list: *mut BlastHSPList,
    s_range: u32,
    s_index: *mut SubjectIndex,
) -> i32 {
    let mut index: i32 = 0;
    let mut hits_extended: i32 = 0;
    let word_length: i32;
    let lut_word_length: i32;
    let ext_to: i32;
    let mut context: i32;
    let mut status: i32;
    let mut num_identical: i32 = 0;
    /* word matches until this query position will be skipped */
    let mut skip_until: i32 = 0;
    let mut last_diag: i32 = 0;

    if (*lookup_wrap).lut_type == eMBLookupTable {
        let lut: *mut BlastMBLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
    } else {
        let lut: *mut BlastNaLookupTable = (*lookup_wrap).lut.cast();
        word_length = (*lut).word_length;
        lut_word_length = (*lut).lut_word_length;
    }
    ext_to = word_length - lut_word_length;

    /* We trust that the bases of the hit itself are exact matches,
    and look only for exact matches before and after the hit.

    Most of the time, the lookup table width is close to the word size
    so only a few bases need examining. Also, most of the time (for
    random sequences) extensions will fail almost immediately (the
    first base examined will not match about 3/4 of the time). Thus it
    is critical to reduce as much as possible all work that is not the
    actual examination of sequence data */
    /* Sort word hits by diagnal, query, and subject position */
    qsort(
        offset_pairs.cast(),
        num_hits as usize,
        size_of::<BlastOffsetPair>(),
        Some(s_compare_offset_pairs_by_diag_query),
    );

    while index < num_hits {
        let mut s_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.s_off as i32;
        let mut q_offset: i32 = (*offset_pairs.offset(index as isize)).qs_offsets.q_off as i32;
        let query_start: i32;
        /* FIXME: this may need to be Int8 for 10M queries or long reads */
        let diag: i32 = s_offset - q_offset;

        /* skip word hits from already explored part of the diagonal (word
        hits must be sorted by diagonal and query position) */
        if diag == last_diag && q_offset < skip_until {
            index += 1;
            continue;
        }

        /* begin with the left extension; the initialization is slightly
        faster. Point to the first base of the lookup table hit and
        work backwards */
        let mut ext_left: i32 = 0;
        let mut s_off: i32 = s_offset;
        let mut q: *mut u8 = (*query).sequence.offset(q_offset as isize);
        let mut s: *mut u8 = (*subject).sequence.offset((s_off / COMPRESSION_RATIO) as isize);

        while ext_left < MIN(ext_to, s_offset) {
            s_off -= 1;
            q = q.sub(1);
            if s_off % COMPRESSION_RATIO == 3 {
                s = s.sub(1);
            }
            if ((*s as i32) << 2 * (s_off % COMPRESSION_RATIO)) as u8 as i32 >> 6 != *q as i32 {
                break;
            }
            ext_left += 1;
        }

        /* do the right extension if the left extension did not find all
        the bases required. Begin at the first base beyond the lookup
        table hit and move forwards */
        if ext_left < ext_to {
            let mut ext_right: i32 = 0;
            s_off = s_offset + lut_word_length;
            if (s_off + ext_to - ext_left) as u32 > s_range {
                index += 1;
                continue;
            }
            q = (*query).sequence.offset(q_offset as isize).offset(lut_word_length as isize);
            s = (*subject).sequence.offset((s_off / COMPRESSION_RATIO) as isize);

            while ext_right < ext_to - ext_left {
                if ((*s as i32) << 2 * (s_off % COMPRESSION_RATIO)) as u8 as i32 >> 6 != *q as i32 {
                    break;
                }
                s_off += 1;
                q = q.add(1);
                if s_off % COMPRESSION_RATIO == 0 {
                    s = s.add(1);
                }
                ext_right += 1;
            }

            /* check if enough extra matches were found */
            if ext_left + ext_right < ext_to {
                index += 1;
                continue;
            }
        }

        q_offset -= ext_left;
        s_offset -= ext_left;

        /* adjust query offset */
        context = b_search_context_info(q_offset, query_info);
        query_start = (*(*query_info).contexts.offset(context as isize)).query_offset;
        q_offset -= query_start;
        debug_assert!(q_offset >= 0);

        let query_len: i32 = (*(*query_info).contexts.offset(context as isize)).query_length;
        let query_seq: *mut u8 = (*query).sequence.offset(query_start as isize);
        let mut right_ungapped_ext_len: i32 = 0;

        jumper_gapped_alignment_compressed_with_traceback(
            query_seq,
            (*subject).sequence,
            query_len,
            (*subject).length,
            q_offset,
            s_offset,
            gap_align,
            score_params,
            &raw mut num_identical,
            &raw mut right_ungapped_ext_len,
        );

        hits_extended += 1;
        /* Word hits on the same diagonal up to this query position will be
        skipped. right_ungapped_ext_len gives the length of the first
        ungapped segment of the right extension, hence word hits on this
        part of the diagonal will not generate better alignment than the
        one just found. This is assuming that word hits are sorted by
        diagonal and query position. */
        skip_until = q_offset + query_start + right_ungapped_ext_len;
        last_diag = diag;

        if jumper_good_align(
            gap_align,
            hit_params,
            num_identical,
            (*query_info).contexts.offset(context as isize),
        ) != 0
        {
            let mut new_hsp: *mut BlastHSP = core::ptr::null_mut();
            let query_seq: *mut u8 = (*query).sequence.offset(query_start as isize);
            /* minimum length of the unaligned part of the subject to search
            for matching small words */
            let k_min_subject_overhang: i32 = 100;
            /* maximum intron length, i.e. gap between two hsps that can be
            combined */
            let k_max_intron_length: i32 = (*(*hit_params).options).longest_intron;

            /* shift gaps the right */
            /* When several gap positions give the same alignment score,
            gap positions in the alignment are arbitrary. Here we ensure
            that gaps will be at the same postitions for all reads
            that map to the same place in the genome. */
            if getenv(c"MAPPER_NO_GAP_SHIFT".as_ptr()).is_null() {
                s_shift_gaps(
                    gap_align,
                    query_seq,
                    (*subject).sequence,
                    query_len,
                    (*subject).length,
                    (*score_params).penalty as i32,
                    &raw mut num_identical,
                );
            }

            (*gap_align).edit_script = jumper_prelim_edit_block_to_gap_edit_script(
                (*(*gap_align).jumper).left_prelim_block,
                (*(*gap_align).jumper).right_prelim_block,
            );

            status = blast_hsp_init(
                (*gap_align).query_start,
                (*gap_align).query_stop,
                (*gap_align).subject_start,
                (*gap_align).subject_stop,
                q_offset,
                s_offset,
                context,
                (*(*query_info).contexts.offset(context as isize)).frame as i16,
                (*subject).frame,
                (*gap_align).score,
                &raw mut (*gap_align).edit_script,
                &raw mut new_hsp,
            ) as i32;
            if new_hsp.is_null() {
                return -1;
            }
            (*new_hsp).map_info = blast_hsp_mapping_info_new();
            if (*new_hsp).map_info.is_null() {
                return -1;
            }
            (*new_hsp).num_ident = num_identical;
            (*new_hsp).evalue = 0.0;
            (*(*new_hsp).map_info).edits = jumper_find_edits(query_seq, (*subject).sequence, gap_align);

            if (*(*hit_params).options).splice != 0 {
                /* FIXME: This is currently needed because these splice
                sites are used in finding splice signals for overlapping
                HSPs */
                jumper_find_splice_signals(new_hsp, query_len, (*subject).sequence, (*subject).length);

                s_save_subject_overhangs(new_hsp, (*subject).sequence, query_len);
            }

            debug_assert!(!new_hsp.is_null());
            status = blast_hsp_list_save_hsp(hsp_list, new_hsp) as i32;
            if status != 0 {
                break;
            }

            /* If left of right query overhang is shorter than word size, then
            if overhang length is smaller than mismatch penalty,
            first assume the alignment ended with a mismatch and try to
            extend it with perfect matches to the end of the query. If this
            does not succeed, then look for 4-base word matches from
            query overhangs. */
            /* first for the right end of the query */
            if !getenv(c"MAPPER_USE_SMALL_WORDS".as_ptr()).is_null()
                && query_len - (*new_hsp).query.end < 16
                && query_len - (*new_hsp).query.end >= SUBJECT_INDEX_WORD_LENGTH
                && (*subject).length - (*new_hsp).subject.end >= k_min_subject_overhang
            {
                let mut q: i32 = (*new_hsp).query.end;
                let mut round: i32 = 0;
                let found: Boolean = FALSE;
                debug_assert!(!s_index.is_null());

                /* if number of unaligned query bases is smaller than
                mismatch penalty, then try extending the alignment past the
                mismatch to the end of the query */
                if query_len - (*new_hsp).query.end < -((*score_params).penalty as i32) {
                    let mut i: i32;
                    i = 1;
                    while i < query_len - (*new_hsp).query.end {
                        if *query_seq.offset(((*new_hsp).query.end + i) as isize) as i32
                            != UNPACK_BASE((*subject).sequence, (*new_hsp).subject.end + i)
                        {
                            break;
                        }
                        i += 1;
                    }

                    /* if extension succeeded through 4 bases or till the end
                    of thequery, create and save an HSP */
                    if i > 4 || i == query_len - (*new_hsp).query.end {
                        let w_hsp: *mut BlastHSP = s_create_hsp_for_word_hit(
                            (*new_hsp).query.end + 1,
                            (*new_hsp).subject.end + 1,
                            i - 1,
                            context,
                            query_seq,
                            query_info,
                            subject,
                            query_len,
                        );

                        debug_assert!((*w_hsp).query.offset >= 0 && (*w_hsp).query.end <= query_len);
                        status = blast_hsp_list_save_hsp(hsp_list, w_hsp) as i32;
                        if status != 0 {
                            return -1;
                        }
                    }
                }

                while found == 0 && q + SUBJECT_INDEX_WORD_LENGTH <= query_len && round < 2 {
                    let mut word: i32;
                    let from: i32;
                    let mut s_pos: i32;
                    let mut it: *mut SubjectIndexIterator = null_mut();
                    let mut i: i32;

                    /* skip over ambiguous bases */
                    while q + SUBJECT_INDEX_WORD_LENGTH <= query_len {
                        i = 0;
                        while i < SUBJECT_INDEX_WORD_LENGTH {
                            if *query_seq.offset((q + i) as isize) & 0xfc != 0 {
                                q = q + i + 1;
                                break;
                            }
                            i += 1;
                        }

                        if i == SUBJECT_INDEX_WORD_LENGTH {
                            break;
                        }
                    }

                    if q + SUBJECT_INDEX_WORD_LENGTH - 1 >= query_len {
                        break;
                    }

                    /* this is query word */
                    word = (*query_seq.offset(q as isize) as i32) << 6
                        | (*query_seq.offset((q + 1) as isize) as i32) << 4
                        | (*query_seq.offset((q + 2) as isize) as i32) << 2
                        | *query_seq.offset((q + 3) as isize) as i32;
                    i = 4;
                    while i < SUBJECT_INDEX_WORD_LENGTH {
                        word = word << 2 | *query_seq.offset((q + i) as isize) as i32;
                        i += 1;
                    }

                    /* search subject for matching words from this position */
                    from = (*new_hsp).subject.end;

                    /* create subject word iterator and iterate from the end
                    of current HSP through the max intron length or up to
                    the end of subject less query overhang bases (so that
                    we can extend to the end of the query) */
                    it = subject_index_iterator_new(
                        s_index,
                        word,
                        from,
                        MIN(from + k_max_intron_length, (*subject).length - (query_len - q + 1)),
                    );

                    /* for each word match position in the subject */
                    s_pos = subject_index_iterator_next(it);
                    while s_pos >= 0 {
                        let mut qt: i32;
                        let mut st: i32;

                        /* try to extend the hit right to the end of the
                        query accepting only matches */
                        qt = q;
                        st = s_pos;
                        while qt < query_len
                            && st < (*subject).length
                            && (*query_seq.offset(qt as isize) as i32 == UNPACK_BASE((*subject).sequence, st)
                                || *query_seq.offset(qt as isize) & 0xfc != 0)
                        {
                            /* skip over ambiguous bases */
                            qt += 1;
                            st += 1;
                        }

                        /* proceed only if query matches to the end and try
                        extending left as much as possible */
                        if qt == query_len {
                            let mut qf: i32 = q;
                            let mut sf: i32 = s_pos;
                            let mut w_hsp: *mut BlastHSP = null_mut();

                            while qf >= 0
                                && sf >= 0
                                && (*query_seq.offset(qf as isize) as i32
                                    == UNPACK_BASE((*subject).sequence, sf)
                                    || *query_seq.offset(qf as isize) & 0xfc != 0)
                            {
                                qf -= 1;
                                sf -= 1;
                            }
                            qf += 1;
                            sf += 1;
                            debug_assert!(qt - qf == st - sf);

                            if qt - qf < 5 || qf > (*new_hsp).query.end + 1 || qf <= (*new_hsp).query.offset {
                                s_pos = subject_index_iterator_next(it);
                                continue;
                            }

                            /* trim ambiguous bases at the ends of the word
                            match */
                            while qf < qt && *query_seq.offset(qf as isize) & 0xfc != 0 {
                                qf += 1;
                                sf += 1;
                            }

                            while qt > qf && *query_seq.offset((qt - 1) as isize) & 0xfc != 0 {
                                qt -= 1;
                                st -= 1;
                            }

                            if qf >= qt {
                                s_pos = subject_index_iterator_next(it);
                                continue;
                            }

                            /* create HSP */
                            w_hsp = s_create_hsp_for_word_hit(
                                qf,
                                sf,
                                qt - qf,
                                context,
                                query_seq,
                                query_info,
                                subject,
                                query_len,
                            );

                            debug_assert!((*w_hsp).query.offset >= 0 && (*w_hsp).query.end <= query_len);

                            debug_assert!(!w_hsp.is_null());
                            if w_hsp.is_null() {
                                return -1;
                            }

                            /* add HSP to the list */
                            status = blast_hsp_list_save_hsp(hsp_list, w_hsp) as i32;
                            if status != 0 {
                                return -1;
                            }
                        }
                        s_pos = subject_index_iterator_next(it);
                    }
                    it = subject_index_iterator_free(it);
                    q += 1;
                    round += 1;
                }
            }

            if !getenv(c"MAPPER_USE_SMALL_WORDS".as_ptr()).is_null()
                && (*new_hsp).query.offset < 16
                && (*new_hsp).query.offset >= SUBJECT_INDEX_WORD_LENGTH
                && (*new_hsp).subject.offset >= k_min_subject_overhang
            {
                let mut q: i32 = MAX((*new_hsp).query.offset - SUBJECT_INDEX_WORD_LENGTH, 0);
                let mut round: i32 = 0;
                let found: Boolean = FALSE;
                debug_assert!(!s_index.is_null());

                /* if number of unaligned query bases is smaller than
                mismatch penalty, then try extending the alignment past the
                mismatch to beginning of the query */
                if (*new_hsp).query.offset < -((*score_params).penalty as i32) {
                    let mut i: i32;
                    i = 2;
                    while i < (*new_hsp).query.offset - 1 {
                        if *query_seq.offset(((*new_hsp).query.offset - i) as isize) as i32
                            != UNPACK_BASE((*subject).sequence, (*new_hsp).subject.offset - i)
                        {
                            break;
                        }
                        i += 1;
                    }

                    /* if the extension suceeded thrught at least 4 bases or
                    to the beginning of the query, create and save the HSP */
                    if i > 4 || i == (*new_hsp).query.offset - 1 {
                        let w_hsp: *mut BlastHSP = s_create_hsp_for_word_hit(
                            (*new_hsp).query.offset - 1 - i,
                            (*new_hsp).subject.offset - 1 - i,
                            i,
                            context,
                            query_seq,
                            query_info,
                            subject,
                            query_len,
                        );

                        debug_assert!((*w_hsp).query.offset >= 0 && (*w_hsp).query.end <= query_len);
                        status = blast_hsp_list_save_hsp(hsp_list, w_hsp) as i32;
                        if status != 0 {
                            return -1;
                        }
                    }
                }

                while found == 0 && q >= 0 && round < 2 {
                    let mut word: i32;
                    let from: i32;
                    let mut s_pos: i32;
                    let mut it: *mut SubjectIndexIterator = null_mut();
                    let mut i: i32;

                    /* skip over ambiguous bases */
                    while q >= 0 {
                        i = 0;
                        while i < SUBJECT_INDEX_WORD_LENGTH {
                            if *query_seq.offset((q + i) as isize) & 0xfc != 0 {
                                q = q + i - SUBJECT_INDEX_WORD_LENGTH;
                                break;
                            }
                            i += 1;
                        }

                        if i == SUBJECT_INDEX_WORD_LENGTH {
                            break;
                        }
                    }

                    if q < 0 {
                        break;
                    }

                    /* this is query word */
                    word = (*query_seq.offset(q as isize) as i32) << 6
                        | (*query_seq.offset((q + 1) as isize) as i32) << 4
                        | (*query_seq.offset((q + 2) as isize) as i32) << 2
                        | *query_seq.offset((q + 3) as isize) as i32;
                    i = 4;
                    while i < SUBJECT_INDEX_WORD_LENGTH {
                        word = word << 2 | *query_seq.offset((q + i) as isize) as i32;
                        i += 1;
                    }

                    /* search subject for matching words from this position */
                    from = (*new_hsp).subject.offset - SUBJECT_INDEX_WORD_LENGTH;

                    it = subject_index_iterator_new(
                        s_index,
                        word,
                        from,
                        MAX(from - k_max_intron_length, q + 1),
                    );

                    /* for each word match position in the subject */
                    s_pos = subject_index_iterator_prev(it);
                    while s_pos >= 0 {
                        /* try extending left */
                        let mut k: i32 = q;
                        let mut s: i32 = s_pos;
                        while k >= 0
                            && (*query_seq.offset(k as isize) as i32 == UNPACK_BASE((*subject).sequence, s)
                                || *query_seq.offset(k as isize) & 0xfc != 0)
                        {
                            k -= 1;
                            s -= 1;
                        }
                        /* if query matches all the way, then extend right as
                        far as there are matches */
                        if k == -1 {
                            let mut qt: i32 = q;
                            let mut st: i32 = s_pos;
                            let mut w_hsp: *mut BlastHSP = null_mut();

                            k += 1;
                            s += 1;
                            while qt < query_len
                                && st < (*subject).length
                                && (*query_seq.offset(qt as isize) as i32
                                    == UNPACK_BASE((*subject).sequence, st)
                                    || *query_seq.offset(qt as isize) & 0xfc != 0)
                            {
                                /* skip over ambiguous bases */
                                qt += 1;
                                st += 1;
                            }
                            debug_assert!(k - qt == s - st);

                            if qt - k < 5
                                || s >= (*new_hsp).subject.offset
                                || (*new_hsp).query.offset > qt + 1
                            {
                                s_pos = subject_index_iterator_prev(it);
                                continue;
                            }

                            /* trim ambiguous bases at the ends of the word
                            match */
                            while k < qt && *query_seq.offset(k as isize) & 0xfc != 0 {
                                k += 1;
                                s += 1;
                            }

                            while qt > k && *query_seq.offset(qt as isize) & 0xfc != 0 {
                                qt -= 1;
                                st -= 1;
                            }

                            if k >= qt {
                                s_pos = subject_index_iterator_prev(it);
                                continue;
                            }

                            /* create HSP */
                            w_hsp = s_create_hsp_for_word_hit(
                                k,
                                s,
                                qt - k,
                                context,
                                query_seq,
                                query_info,
                                subject,
                                query_len,
                            );

                            debug_assert!((*w_hsp).query.offset >= 0 && (*w_hsp).query.end <= query_len);

                            debug_assert!(!w_hsp.is_null());
                            if w_hsp.is_null() {
                                return -1;
                            }

                            status = blast_hsp_list_save_hsp(hsp_list, w_hsp) as i32;
                            if status != 0 {
                                return -1;
                            }
                        }
                        s_pos = subject_index_iterator_prev(it);
                    }
                    it = subject_index_iterator_free(it);
                    q -= 1;
                    round += 1;
                }
            }
        }
        index += 1;
    }

    hits_extended
}

pub unsafe extern "C-unwind" fn subject_index_free(sindex: *mut SubjectIndex) -> *mut SubjectIndex {
    if sindex.is_null() {
        return null_mut();
    }

    if !(*sindex).lookups.is_null() {
        let mut i: i32;
        i = 0;
        while i < (*sindex).num_lookups {
            if !(*(*sindex).lookups.offset(i as isize)).is_null() {
                blast_na_lookup_table_destruct(*(*sindex).lookups.offset(i as isize));
            }
            i += 1;
        }
        free((*sindex).lookups.cast());
    }

    free(sindex.cast());
    null_mut()
}

pub unsafe extern "C-unwind" fn s_subject_index_new_cleanup(
    sequence: *mut BLAST_SequenceBlk,
    mut seqloc: *mut BlastSeqLoc,
    opt: *mut LookupTableOptions,
    query_opt: *mut QuerySetUpOptions,
    sindex: *mut SubjectIndex,
) {
    if !sequence.is_null() {
        if !(*sequence).sequence.is_null() {
            free((*sequence).sequence.cast());
        }
        free(sequence.cast());
    }

    while !seqloc.is_null() {
        let s: *mut BlastSeqLoc = (*seqloc).next;
        if !(*seqloc).ssr.is_null() {
            free((*seqloc).ssr.cast());
        }
        free(seqloc.cast());
        seqloc = s;
    }

    if !opt.is_null() {
        free(opt.cast());
    }

    if !query_opt.is_null() {
        free(query_opt.cast());
    }

    subject_index_free(sindex);
}

pub unsafe extern "C-unwind" fn subject_index_new(
    subject: *mut BLAST_SequenceBlk,
    width: i32,
    word_size: i32,
) -> *mut SubjectIndex {
    let mut i: i32;
    let mut sequence: *mut BLAST_SequenceBlk = null_mut();
    let mut seqloc: *mut BlastSeqLoc = null_mut();
    let mut ssr: *mut SSeqRange = null_mut();
    let mut opt: *mut LookupTableOptions = null_mut();
    let mut query_opt: *mut QuerySetUpOptions = null_mut();
    let mut retval: *mut SubjectIndex = null_mut();
    let num_lookups: i32 = (*subject).length / width + 1;

    sequence = calloc(1, size_of::<BLAST_SequenceBlk>()).cast();
    if sequence.is_null() {
        return null_mut();
    }

    /* convert subject sequence to blastna */
    (*sequence).sequence = calloc((*subject).length as usize, size_of::<u8>()).cast();
    if (*sequence).sequence.is_null() {
        free(sequence.cast());
        return null_mut();
    }

    i = 0;
    while i < (*subject).length / 4 {
        let mut k: i32;
        k = 0;
        while k < 4 {
            *(*sequence).sequence.offset((4 * i + k) as isize) =
                (*(*subject).sequence.offset(i as isize) as i32 >> 2 * (3 - k) & 3) as u8;
            k += 1;
        }
        i += 1;
    }

    retval = calloc(1, size_of::<SubjectIndex>()).cast();
    if retval.is_null() {
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }

    (*retval).lookups = calloc(num_lookups as usize, size_of::<*mut BlastNaLookupTable>()).cast();
    if (*retval).lookups.is_null() {
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }

    ssr = malloc(size_of::<SSeqRange>()).cast();
    if ssr.is_null() {
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }

    seqloc = calloc(1, size_of::<BlastSeqLoc>()).cast();
    if seqloc.is_null() {
        if !ssr.is_null() {
            free(ssr.cast());
        }
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }

    opt = calloc(1, size_of::<LookupTableOptions>()).cast();
    if opt.is_null() {
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }
    (*opt).word_size = 4;

    query_opt = calloc(1, size_of::<QuerySetUpOptions>()).cast();
    if query_opt.is_null() {
        s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        return null_mut();
    }

    i = 0;
    while i < num_lookups {
        (*ssr).left = width * i;
        (*ssr).right = MIN((*ssr).left + width, (*subject).length - 1);

        (*seqloc).ssr = ssr;

        blast_na_lookup_table_new(
            sequence,
            seqloc,
            (*retval).lookups.offset(i as isize),
            opt,
            query_opt,
            word_size,
        );

        if (*(*retval).lookups.offset(i as isize)).is_null() {
            s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, retval);
        }

        debug_assert!(i < num_lookups);
        i += 1;
    }
    (*retval).num_lookups = i;
    (*retval).width = width;

    s_subject_index_new_cleanup(sequence, seqloc, opt, query_opt, null_mut());

    retval
}

pub unsafe extern "C-unwind" fn subject_index_iterator_free(
    it: *mut SubjectIndexIterator,
) -> *mut SubjectIndexIterator {
    if !it.is_null() {
        free(it.cast());
    }

    null_mut()
}

/// Create an iterator for positions of a given word in subject sequence between
/// positions from and to
pub unsafe extern "C-unwind" fn subject_index_iterator_new(
    s_index: *mut SubjectIndex,
    mut word: i32,
    from: i32,
    to: i32,
) -> *mut SubjectIndexIterator {
    let mut retval: *mut SubjectIndexIterator = null_mut();

    if s_index.is_null() || (*(*s_index).lookups.add(0)).is_null() {
        return null_mut();
    }

    retval = calloc(1, size_of::<SubjectIndexIterator>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    (*retval).subject_index = s_index;
    (*retval).to = to;
    (*retval).lookup_index = from / (*s_index).width;
    debug_assert!((*retval).lookup_index < (*s_index).num_lookups);
    if (*retval).lookup_index >= (*s_index).num_lookups {
        subject_index_iterator_free(retval);
        return null_mut();
    }

    /* find the first word with position at least from */
    while (*retval).lookup_index < (*(*retval).subject_index).num_lookups {
        let lookup: *mut BlastNaLookupTable = *(*s_index).lookups.offset((*retval).lookup_index as isize);
        if lookup.is_null() {
            subject_index_iterator_free(retval);
            return null_mut();
        }

        word = word & (*lookup).mask;
        (*retval).num_words = (*(*lookup).thick_backbone.offset(word as isize)).num_used;
        if (*retval).num_words <= NA_HITS_PER_CELL {
            (*retval).lookup_pos =
                (&raw mut (*(*lookup).thick_backbone.offset(word as isize)).payload.entries).cast();
        } else {
            (*retval).lookup_pos = (*lookup)
                .overflow
                .offset((*(*lookup).thick_backbone.offset(word as isize)).payload.overflow_cursor as isize);
        }

        (*retval).word = word;
        (*retval).word_index = 0;

        while (*retval).word_index < (*retval).num_words
            && *(*retval).lookup_pos.offset((*retval).word_index as isize) < from
        {
            (*retval).word_index += 1;
        }

        if (*retval).word_index >= (*retval).num_words {
            (*retval).lookup_index += 1;
        } else {
            break;
        }
    }

    retval
}

/// Return current position of a word and move iterator to the next position
pub unsafe extern "C-unwind" fn subject_index_iterator_next(it: *mut SubjectIndexIterator) -> i32 {
    let pos: i32;

    if it.is_null() {
        return -1;
    }

    /* if all words in the current lookup table were processed, move to the
    next lookup table */
    if (*it).word_index >= (*it).num_words {
        let mut lookup: *mut BlastNaLookupTable = null_mut();
        (*it).lookup_index += 1;

        /* if no more lookup table return no positon found */
        if (*it).lookup_index >= (*(*it).subject_index).num_lookups {
            return -1;
        }
        lookup = *(*(*it).subject_index).lookups.offset((*it).lookup_index as isize);
        debug_assert!(!lookup.is_null());
        (*it).num_words = (*(*lookup).thick_backbone.offset((*it).word as isize)).num_used;
        if (*it).num_words <= NA_HITS_PER_CELL {
            (*it).lookup_pos =
                (&raw mut (*(*lookup).thick_backbone.offset((*it).word as isize)).payload.entries).cast();
        } else {
            (*it).lookup_pos = (*lookup).overflow.offset(
                (*(*lookup).thick_backbone.offset((*it).word as isize)).payload.overflow_cursor as isize,
            );
        }
        debug_assert!(!(*it).lookup_pos.is_null());
        (*it).word_index = 0;
    }

    if (*it).lookup_pos.is_null() {
        return -1;
    }

    pos = *(*it).lookup_pos.offset((*it).word_index as isize);
    if pos > (*it).to {
        return -1;
    }

    /* move iterator to the next position */
    (*it).word_index += 1;

    pos
}

/// Return current position of a word and move iterator to the previous
/// position
pub unsafe extern "C-unwind" fn subject_index_iterator_prev(it: *mut SubjectIndexIterator) -> i32 {
    let pos: i32;

    if it.is_null() {
        return -1;
    }

    if (*it).word_index < 0 {
        let mut lookup: *mut BlastNaLookupTable = null_mut();
        (*it).lookup_index -= 1;
        if (*it).lookup_index < 0 {
            return -1;
        }
        lookup = *(*(*it).subject_index).lookups.offset((*it).lookup_index as isize);
        debug_assert!(!lookup.is_null());
        (*it).num_words = (*(*lookup).thick_backbone.offset((*it).word as isize)).num_used;
        if (*it).num_words <= NA_HITS_PER_CELL {
            (*it).lookup_pos =
                (&raw mut (*(*lookup).thick_backbone.offset((*it).word as isize)).payload.entries).cast();
        } else {
            (*it).lookup_pos = (*lookup).overflow.offset(
                (*(*lookup).thick_backbone.offset((*it).word as isize)).payload.overflow_cursor as isize,
            );
        }
        debug_assert!(!(*it).lookup_pos.is_null());
        (*it).word_index = (*it).num_words - 1;
    }

    if (*it).lookup_pos.is_null() {
        return -1;
    }

    pos = *(*it).lookup_pos.offset((*it).word_index as isize);
    if pos < (*it).to {
        return -1;
    }

    (*it).word_index -= 1;

    pos
}

pub const MAX_NUM_MATCHES: i32 = 10;

pub unsafe extern "C-unwind" fn do_anchored_scan(
    query_seq: *mut u8,
    query_len: i32,
    query_from: i32,
    context: i32,
    subject: *mut BLAST_SequenceBlk,
    subject_from: i32,
    subject_to: i32,
    query_info: *mut BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    hsp_list: *mut BlastHSPList,
) -> i32 {
    let mut q: i32 = query_from;
    let mut hsp: *mut BlastHSP = null_mut();
    let mut num: i32 = 0;
    let k_max_num_matches: i32 = MAX_NUM_MATCHES;
    #[allow(unused_variables)] // as in the original
    let mut num_extensions: i32 = 0;
    let word_size: i32 = 12;
    let mut big_word_size: i32 = 0;
    let scan_step: i32;

    let mut word: [u32; MAX_NUM_MATCHES as usize] = [0; MAX_NUM_MATCHES as usize];
    let mut query_pos: [i32; MAX_NUM_MATCHES as usize] = [0; MAX_NUM_MATCHES as usize];
    let mut w: u32;
    let mut i: i32;

    let scan_from: i32 = subject_from;
    let scan_to: i32 = MIN(subject_to, (*subject).length - 1);

    let mask: u32 = (1u32 << 2 * word_size) - 1;

    let mut best_score: i32 = 0;
    let mut num_matches: i32 = 0;
    let mut s: *mut u8 = null_mut();
    let mut last_idx: i32 = 0;
    let mut num_bytes: i32 = 0;
    let mut num_words: i32 = 0;

    let is_right: Boolean = (subject_from < subject_to) as Boolean;
    if is_right != 0 {
        big_word_size = MIN(MAX(query_len - query_from - 5, word_size), 24);
        scan_step = big_word_size - word_size + 1;
    } else {
        big_word_size = MIN(MAX(query_from - 5, word_size), 24);
        scan_step = -(big_word_size - word_size + 1);
    }

    if is_right != 0 && (query_len - query_from + 1 < big_word_size || scan_to - subject_from < big_word_size)
        || is_right == 0 && (query_from < big_word_size || subject_from - scan_to < big_word_size)
    {
        return 0;
    }

    if is_right != 0 {
        while q + big_word_size < query_len && num_words < MAX_NUM_MATCHES {
            /* skip over ambiguous bases */
            while q + big_word_size <= query_len {
                i = 0;
                while i < big_word_size {
                    if *query_seq.offset((q + i) as isize) & 0xfc != 0 {
                        q = q + i + 1;
                        break;
                    }
                    i += 1;
                }

                /* success */
                if i == big_word_size {
                    break;
                }

                q += 1;
            }

            /* not enough query left */
            if q + big_word_size - 1 >= query_len {
                break;
            }

            /* this is query word */
            word[num_words as usize] = ((*query_seq.offset(q as isize) as i32) << 6
                | (*query_seq.offset((q + 1) as isize) as i32) << 4
                | (*query_seq.offset((q + 2) as isize) as i32) << 2
                | *query_seq.offset((q + 3) as isize) as i32) as u32;
            i = 4;
            while i < word_size {
                word[num_words as usize] =
                    word[num_words as usize] << 2 | *query_seq.offset((q + i) as isize) as u32;
                i += 1;
            }

            /* do not search for PolyA words */
            if word[num_words as usize] == 0 || word[num_words as usize] == 0xffffff {
                q += 1;
                continue;
            }

            query_pos[num_words as usize] = q;
            num_words += 1;
            q += 1;
        }
    } else {
        q -= big_word_size;
        while q >= 0 && num_words < MAX_NUM_MATCHES {
            /* skip over ambiguous bases */
            while q >= 0 {
                i = 0;
                while i < big_word_size {
                    if *query_seq.offset((q + i) as isize) & 0xfc != 0 {
                        q = q - big_word_size + i;
                        break;
                    }
                    i += 1;
                }

                /* success */
                if i == big_word_size {
                    break;
                }

                q -= 1;
            }

            /* not enough query left */
            if q < 0 {
                break;
            }

            /* this is query word */
            word[num_words as usize] = ((*query_seq.offset(q as isize) as i32) << 6
                | (*query_seq.offset((q + 1) as isize) as i32) << 4
                | (*query_seq.offset((q + 2) as isize) as i32) << 2
                | *query_seq.offset((q + 3) as isize) as i32) as u32;
            i = 4;
            while i < word_size {
                word[num_words as usize] =
                    word[num_words as usize] << 2 | *query_seq.offset((q + i) as isize) as u32;
                i += 1;
            }

            /* do not search for PolyA words */
            if word[num_words as usize] == 0 || word[num_words as usize] == 0xffffff {
                q -= 1;
                continue;
            }

            query_pos[num_words as usize] = q;
            num_words += 1;
            q -= 1;
        }
    }

    if num_words == 0 {
        return 0;
    }

    i = scan_from;
    while scan_from < scan_to && i < scan_to || scan_from > scan_to && i > scan_to {
        let mut local_ungapped_ext: i32 = 0;
        let shift: i32;
        /* subject word */
        let index: u32;

        let q_offset: i32;
        let s_offset: i32;
        let mut num_identical: i32;
        let mut k: i32;

        if num_matches > k_max_num_matches {
            break;
        }

        s = (*subject).sequence.offset((i / COMPRESSION_RATIO) as isize);

        w = ((*s.add(0) as i32) << 16 | (*s.add(1) as i32) << 8 | *s.add(2) as i32) as u32;
        last_idx = 3;
        num_bytes = word_size / COMPRESSION_RATIO;
        debug_assert!(num_bytes < 9);
        while last_idx < num_bytes {
            w = w << 8 | *s.offset(last_idx as isize) as u32;
            last_idx += 1;
        }

        if i % COMPRESSION_RATIO != 0 {
            w = w << 8 | *s.offset(last_idx as isize) as u32;
            shift = 2 * (COMPRESSION_RATIO - i % COMPRESSION_RATIO);
            index = w >> shift & mask;
        } else {
            index = w & mask;
        }

        k = 0;
        while k < num_words {
            if index == word[k as usize] {
                break;
            }
            k += 1;
        }

        if k >= num_words {
            i += scan_step;
            continue;
        }

        q_offset = query_pos[k as usize];
        s_offset = i;

        k = word_size;
        while k < big_word_size {
            if *query_seq.offset((q_offset + k) as isize) as i32
                != UNPACK_BASE((*subject).sequence, s_offset + k)
            {
                break;
            }
            k += 1;
        }
        if k < big_word_size {
            i += scan_step;
            continue;
        }

        num_matches += 1;

        num_extensions += 1;

        num_identical = 0;
        jumper_gapped_alignment_compressed_with_traceback(
            query_seq,
            (*subject).sequence,
            query_len,
            (*subject).length,
            q_offset,
            s_offset,
            gap_align,
            score_params,
            &raw mut num_identical,
            &raw mut local_ungapped_ext,
        );

        if (*gap_align).score <= best_score {
            i += scan_step;
            continue;
        }

        best_score = (*gap_align).score;

        if !hsp.is_null() {
            hsp = blast_hsp_free(hsp);
        }

        hsp = s_create_hsp(
            query_seq,
            query_len,
            context,
            query_info,
            gap_align,
            subject,
            score_params,
            hit_params,
        );

        if (*hsp).score >= query_len - query_from {
            break;
        }
        i += scan_step;
    }

    if !hsp.is_null() {
        blast_hsp_list_save_hsp(hsp_list, hsp);
        num += 1;
    }

    num
}

/// Do a search against a single subject with smaller word size and with no
///  database word frequency filtering, for queries that have partial hits.
///  The subject is scanned only where one expects to find an exon. This is to
///  find smaller and low complexity exons.
///  @param query Concatenated query [in]
///  @param subject Subject sequence [in]
///  @param word_size Minimum word size to use in scanning [in]
///  @param query_info Query information structure [in]
///  @param gap_align Data for gapped alignment [in|out]
///  @param score_params Alignment scoring parameters [in]
///  @param hit_params Hit saving parameters [in]
///  @param hsp_stream Queries will be selected based on hits in hsp_stream and
///  new hits will be written to it [in|out]
///  @return Status
pub unsafe extern "C-unwind" fn do_anchored_search(
    query: *mut BLAST_SequenceBlk,
    subject: *mut BLAST_SequenceBlk,
    word_size: i32,
    query_info: *mut BlastQueryInfo,
    gap_align: *mut BlastGapAlignStruct,
    score_params: *const BlastScoringParameters,
    hit_params: *const BlastHitSavingParameters,
    hsp_stream: *mut BlastHSPStream,
) -> i16 {
    let mut chains: *mut HSPChain = null_mut();
    let mut ch: *mut HSPChain = null_mut();
    let mut hsp_list: *mut BlastHSPList = null_mut();

    if query.is_null()
        || subject.is_null()
        || query_info.is_null()
        || gap_align.is_null()
        || score_params.is_null()
        || hit_params.is_null()
        || hsp_stream.is_null()
    {
        return -1;
    }

    hsp_list = blast_hsp_list_new(MAX((*query_info).num_queries, 100));
    if hsp_list.is_null() {
        return BLASTERR_MEMORY as i16;
    }
    (*hsp_list).oid = (*subject).oid;

    /* Collect HSPs for HSP chains with that cover queries partially */
    if !(*hsp_stream).x_lock.is_null() {
        mt_lock_do_internal((*hsp_stream).x_lock, eMT_Lock);
    }
    chains = find_partialy_covered_queries((*(*hsp_stream).writer).data, (*hsp_list).oid, word_size);
    if !(*hsp_stream).x_lock.is_null() {
        mt_lock_do_internal((*hsp_stream).x_lock, eMT_Unlock);
    }

    /* Search uncovered parts of the queries */
    ch = chains;
    while !ch.is_null() {
        let mut h: *mut HSPContainer = (*ch).hsps;
        let context: i32 = (*(*h).hsp).context;
        let query_seq: *mut u8 = (*query)
            .sequence
            .offset((*(*query_info).contexts.offset(context as isize)).query_offset as isize);
        let query_len: i32 = (*(*query_info).contexts.offset(context as isize)).query_length;
        let mut num: i32 = 0;

        if (*(*h).hsp).query.offset >= 12 {
            num = do_anchored_scan(
                query_seq,
                query_len,
                (*(*h).hsp).query.offset - 1,
                context,
                subject,
                (*(*h).hsp).subject.offset - 1,
                (*(*h).hsp).subject.offset - 1 - (*(*hit_params).options).longest_intron,
                query_info,
                gap_align,
                score_params,
                hit_params,
                hsp_list,
            );
        }

        while !(*h).next.is_null() {
            h = (*h).next;
        }

        if query_len - (*(*h).hsp).query.end > 12 {
            num += do_anchored_scan(
                query_seq,
                query_len,
                (*(*h).hsp).query.end,
                context,
                subject,
                (*(*h).hsp).subject.end,
                (*(*h).hsp).subject.end + (*(*hit_params).options).longest_intron,
                query_info,
                gap_align,
                score_params,
                hit_params,
                hsp_list,
            );
        }

        if num != 0 {
            h = (*ch).hsps;
            while !h.is_null() {
                blast_hsp_list_save_hsp(hsp_list, (*h).hsp);
                (*h).hsp = null_mut();
                h = (*h).next;
            }
        }
        ch = (*ch).next;
    }

    blast_hsp_stream_write(hsp_stream, &raw mut hsp_list);
    hsp_chain_free(chains);
    blast_hsp_list_free(hsp_list);

    0
}

pub const NUM_DIMERS: i32 = 1 << 4;

/// Extract base pos of a compressed sequence
#[inline(always)]
pub unsafe fn UNPACK_BASE(seq: *const u8, pos: i32) -> i32 {
    NCBI2NA_UNPACK_BASE(*seq.offset((pos / 4) as isize) as i32, 3 - (pos & 3))
}

/// Add an operation to a preliminary edit block
#[inline(always)]
pub unsafe fn JUMPER_EDIT_BLOCK_ADD(block: *mut JumperPrelimEditBlock, op: JumperOpType) {
    *(*block).edit_ops.offset((*block).num_ops as isize) = op;
    (*block).num_ops += 1;
}

/// Convert Jumper's preliminary edit script operation to an EGapAlignOpType
#[inline(always)]
pub fn JOP_TO_OP(op: JumperOpType) -> EGapAlignOpType {
    if op >= 0 {
        eGapAlignSub
    } else if op as i32 == JUMPER_INSERTION {
        eGapAlignIns
    } else {
        eGapAlignDel
    }
}

/// Number of bases a Jumper operation covers
#[inline(always)]
pub fn JOP_TO_NUM(op: JumperOpType) -> i32 {
    if op > 0 { op as i32 } else { 1 }
}

/// Compute enrtopy of 2-mers in a BLASTNA sequence
pub unsafe extern "C-unwind" fn s_find_dimer_entropy(sequence: *mut u8, length: i32) -> i32 {
    let mut counts: [i32; NUM_DIMERS as usize] = [0; NUM_DIMERS as usize];
    let mut num: i32 = 0;
    let mut i: i32;
    let mut sum: f64 = 0.0;

    memset(counts.as_mut_ptr().cast(), 0, NUM_DIMERS as usize * size_of::<i32>());
    // count dimers
    i = 0;
    while i < length - 1 {
        let base_1: u8 = *sequence.offset(i as isize);
        let base_2: u8 = *sequence.offset((i + 1) as isize);

        if base_1 & 0xfc == 0 && base_2 & 0xfc == 0 {
            let dimer: i32 = (base_1 as i32) << 2 | base_2 as i32;
            counts[dimer as usize] += 1;
            num += 1;
        }
        i += 1;
    }

    // compute amount of information in the sequence
    i = 0;
    while i < NUM_DIMERS {
        if counts[i as usize] != 0 {
            sum += counts[i as usize] as f64 * log(counts[i as usize] as f64 / num as f64);
        }
        i += 1;
    }

    (-sum * (1.0 / log(16.0)) + 0.5) as i32
}

pub unsafe extern "C-unwind" fn s_mask_sequence(offset: i32, length: i32, seq_locs: *mut *mut BlastSeqLoc) -> i16 {
    let loc: *mut BlastSeqLoc = calloc(1, size_of::<BlastSeqLoc>()).cast();
    if loc.is_null() {
        return BLASTERR_MEMORY as i16;
    }
    (*loc).ssr = calloc(1, size_of::<SSeqRange>()).cast();
    if (*loc).ssr.is_null() {
        free(loc.cast());
        return BLASTERR_MEMORY as i16;
    }
    (*(*loc).ssr).left = offset;
    (*(*loc).ssr).right = offset + length - 1;
    *seq_locs = loc;

    0
}

pub unsafe extern "C-unwind" fn filter_queries_for_mapping(
    sequence: *mut u8,
    length: i32,
    offset: i32,
    options: *const SReadQualityOptions,
    seq_loc: *mut *mut BlastSeqLoc,
) -> i16 {
    let k_max_fraction_of_ambiguous_bases: f64 = (*options).frac_ambig;
    let mut i: i32;
    let mut num: i32 = 0;
    let entropy: i32;
    let mut status: i16 = 0;

    i = 0;
    while i < length {
        if *sequence.offset(i as isize) & 0xfc != 0 {
            num += 1;
        }
        i += 1;
    }

    if num as f64 / length as f64 > k_max_fraction_of_ambiguous_bases {
        status = s_mask_sequence(offset, length, seq_loc);
        return status;
    }

    entropy = s_find_dimer_entropy(sequence, length);
    if entropy <= (*options).entropy {
        status = s_mask_sequence(offset, length, seq_loc);
    }

    status
}

/// Get alignment cutoff score for a given query length. Note that the function
/// assumes that score for match is 1
pub unsafe extern "C-unwind" fn get_cutoff_score(query_length: i32) -> i32 {
    if query_length <= 20 {
        return query_length;
    } else if query_length <= 34 {
        return 20;
    } else if query_length < 200 {
        return (0.6 * query_length as f64) as i32;
    }

    120
}
