//! Port of `include/algo/blast/core/lookup_wrap.h` and `src/algo/blast/core/lookup_wrap.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use core::ptr::null_mut;
use libc::calloc;
use crate::algo::blast::core::blast_aalookup::{BlastAaLookupTable, BlastCompressedAaLookupTable, BlastRPSLookupTable, EBoneType, blast_aa_lookup_finalize, blast_aa_lookup_index_query, blast_aa_lookup_table_destruct, blast_aa_lookup_table_new, blast_compressed_aa_lookup_table_destruct, blast_compressed_aa_lookup_table_new, eBackbone, eSmallbone, rps_lookup_table_destruct, rps_lookup_table_new};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, BlastSeqLoc, sfree};
use crate::algo::blast::core::blast_encoding::BLASTAA_SIZE;
use crate::algo::blast::core::blast_filter::blast_mask_unsupported_aa;
use crate::algo::blast::core::blast_message::{Blast_Message, blast_message_write, eBlastSevError, kBlastMessageNoContext};
use crate::algo::blast::core::blast_nalookup::{BlastMBLookupTable, BlastNaHashLookupTable, BlastNaLookupTable, BlastSmallNaLookupTable, blast_choose_na_lookup_table, blast_mb_lookup_table_destruct, blast_mb_lookup_table_new, blast_na_hash_lookup_table_destruct, blast_na_hash_lookup_table_new, blast_na_lookup_table_destruct, blast_na_lookup_table_new, blast_small_na_lookup_table_destruct, blast_small_na_lookup_table_new};
use crate::algo::blast::core::blast_options::{ELookupTableType, LookupTableOptions, QuerySetUpOptions, eAaLookupTable, eCompressedAaLookupTable, eIndexedMBLookupTable, eMBLookupTable, eMixedMBLookupTable, eNaHashLookupTable, eNaLookupTable, ePhiLookupTable, ePhiNaLookupTable, eRPSLookupTable, eSmallNaLookupTable};
use crate::algo::blast::core::blast_rps::BlastRPSInfo;
use crate::algo::blast::core::blast_seqsrc::BlastSeqSrc;
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, score_matrix};
use crate::algo::blast::core::lookup_util::estimate_num_table_entries;
use crate::algo::blast::core::ncbi_std::{Boolean, FALSE, INT2_MAX, TRUE};
use crate::algo::blast::core::pattern::SPHIPatternSearchBlk;
use crate::algo::blast::core::phi_lookup::sphi_pattern_search_blk_new;

// ===== include/algo/blast/core/lookup_wrap.h =====

/// Wrapper structure for different types of BLAST lookup tables
#[repr(C)]
#[derive(Clone, Copy)]
pub struct LookupTableWrap {
    /// What kind of a lookup table it is?
    pub lut_type: ELookupTableType,
    /// Pointer to the actual lookup table structure
    pub lut: *mut c_void,
    /// function used to retrieve hits
    /// from an indexed database
    pub read_indexed_db: *mut c_void,
    /// function used to check if seeds
    /// for a given oid are present
    pub check_index_oid: *mut c_void,
    /// function used to report that
    /// a thread is done iterating over
    /// the database in preliminary
    /// search
    pub end_search_indication: *mut c_void,
    /// function used to look up an
    /// index->q_off pair
    pub lookup_callback: *mut c_void,
}

/// Function pointer type to check the presence of index->q_off pair
pub type T_Lookup_Callback = Option<unsafe extern "C-unwind" fn(*const LookupTableWrap, i32, i32) -> Boolean>;

/// Default size of offset arrays filled in a single ScanSubject call.
pub const OFFSET_ARRAY_SIZE: i32 = 4096;

/// Create the lookup table for all query words.
/// @param query The query sequence [in]
/// @param lookup_options What kind of lookup table to build? [in]
/// @param query_options options for query setup [in]
/// @param lookup_segments Locations on query to be used for lookup table
///                        construction [in]
/// @param sbp Scoring block containing matrix [in]
/// @param lookup_wrap_ptr The initialized lookup table [out]
/// @param rps_info Structure containing RPS blast setup information [in]
/// @param error_msg message with warning or errors [in|out]
/// @param seqsrc Database sequences [in]
pub unsafe fn lookup_table_wrap_init(
    query: *mut BLAST_SequenceBlk,
    lookup_options: *const LookupTableOptions,
    query_options: *const QuerySetUpOptions,
    lookup_segments: Option<&BlastSeqLoc>,
    sbp: *mut BlastScoreBlk,
    lookup_wrap_ptr: *mut *mut LookupTableWrap,
    rps_info: *const BlastRPSInfo,
    error_msg: Option<&mut Vec<Blast_Message>>,
    seqsrc: *mut BlastSeqSrc,
) -> i16 {
    lookup_table_wrap_init_mt(
        query,
        lookup_options,
        query_options,
        lookup_segments,
        sbp,
        lookup_wrap_ptr,
        rps_info,
        error_msg,
        seqsrc,
        1,
    )
}

/// Create the lookup table for all query words (possibly multithreaded,
/// depends on implementation).
/// @param query The query sequence [in]
/// @param lookup_options What kind of lookup table to build? [in]
/// @param query_options options for query setup [in]
/// @param lookup_segments Locations on query to be used for lookup table
///                        construction [in]
/// @param sbp Scoring block containing matrix [in]
/// @param lookup_wrap_ptr The initialized lookup table [out]
/// @param rps_info Structure containing RPS blast setup information [in]
/// @param error_msg message with warning or errors [in|out]
/// @param seqsrc Database sequences [in]
/// @param num_threads Number of threads to use [in]
pub unsafe fn lookup_table_wrap_init_mt(
    query: *mut BLAST_SequenceBlk,
    lookup_options: *const LookupTableOptions,
    query_options: *const QuerySetUpOptions,
    lookup_segments: Option<&BlastSeqLoc>,
    sbp: *mut BlastScoreBlk,
    lookup_wrap_ptr: *mut *mut LookupTableWrap,
    rps_info: *const BlastRPSInfo,
    mut error_msg: Option<&mut Vec<Blast_Message>>,
    seqsrc: *mut BlastSeqSrc,
    num_threads: u32,
) -> i16 {
    let mut status: i16 = 0;
    let lookup_wrap: *mut LookupTableWrap;
    let bone_type: EBoneType;

    if let Some(error_msg) = error_msg.as_deref_mut() {
        error_msg.clear();
    }

    /* Construct the lookup table. */
    lookup_wrap = calloc(1, size_of::<LookupTableWrap>()).cast();
    *lookup_wrap_ptr = lookup_wrap;
    (*lookup_wrap).lut_type = (*lookup_options).lut_type;

    match (*lookup_options).lut_type {
        eAaLookupTable => {
            {
                let mut matrix: *mut *mut i32 = null_mut();
                let mut has_pssm: Boolean = FALSE;
                if !(*sbp).psi_matrix.is_null() && !(*(*sbp).psi_matrix).pssm.is_null() {
                    matrix = (*(*(*sbp).psi_matrix).pssm).data;
                    has_pssm = TRUE;
                } else {
                    matrix = score_matrix(sbp).rows_ptr();
                }
                blast_aa_lookup_table_new(lookup_options, (&raw mut (*lookup_wrap).lut).cast());
                (*(*lookup_wrap).lut.cast::<BlastAaLookupTable>()).use_pssm = has_pssm;
                blast_aa_lookup_index_query((*lookup_wrap).lut.cast(), matrix, query, lookup_segments, 0);
                /* if query length less than 64k, we can save cache by using small bone */
                bone_type =
                    (if (*query).length >= INT2_MAX * 2 { eBackbone as i32 } else { eSmallbone as i32 })
                        as EBoneType;
                blast_aa_lookup_finalize((*lookup_wrap).lut.cast(), bone_type);
            }
        }
        eCompressedAaLookupTable => {
            /* C ignores the status, and crashes with the unfinished table */
            status = blast_compressed_aa_lookup_table_new(
                query,
                lookup_segments,
                (&raw mut (*lookup_wrap).lut).cast(),
                lookup_options,
                sbp,
            ) as i16;
            if status != 0 {
                blast_message_write(
                    error_msg,
                    eBlastSevError,
                    kBlastMessageNoContext,
                    c"This scoring matrix can't be used with words of 5 letters or more",
                );
            }
        }
        eIndexedMBLookupTable => {
            /* for indexed megablast, lookup table data is initialized
            in the API layer, not here */
            (*lookup_wrap).lut = null_mut();
        }
        eMixedMBLookupTable | eSmallNaLookupTable | eNaLookupTable | eMBLookupTable | eNaHashLookupTable => {
            {
                let mut lut_width: i32 = 0;
                let mut max_q_off: i32 = 0;
                let num_table_entries: i32;

                num_table_entries = estimate_num_table_entries(lookup_segments, &raw mut max_q_off);
                (*lookup_wrap).lut_type = blast_choose_na_lookup_table(
                    lookup_options,
                    num_table_entries,
                    max_q_off,
                    &raw mut lut_width,
                );

                if (*lookup_wrap).lut_type == eMBLookupTable {
                    blast_mb_lookup_table_new(
                        query,
                        lookup_segments,
                        (&raw mut (*lookup_wrap).lut).cast(),
                        lookup_options,
                        query_options,
                        num_table_entries,
                        lut_width,
                        seqsrc,
                    );
                } else if (*lookup_wrap).lut_type == eSmallNaLookupTable {
                    status = blast_small_na_lookup_table_new(
                        query,
                        lookup_segments,
                        (&raw mut (*lookup_wrap).lut).cast(),
                        lookup_options,
                        query_options,
                        lut_width,
                    ) as i16;
                    if status != 0 {
                        (*lookup_wrap).lut_type = eNaLookupTable;
                        status = blast_na_lookup_table_new(
                            query,
                            lookup_segments,
                            (&raw mut (*lookup_wrap).lut).cast(),
                            lookup_options,
                            query_options,
                            lut_width,
                        ) as i16;
                    }
                } else if (*lookup_wrap).lut_type == eNaHashLookupTable {
                    status = blast_na_hash_lookup_table_new(
                        query,
                        lookup_segments,
                        (&raw mut (*lookup_wrap).lut).cast(),
                        lookup_options,
                        query_options,
                        seqsrc,
                        num_threads,
                    ) as i16;
                } else {
                    blast_na_lookup_table_new(
                        query,
                        lookup_segments,
                        (&raw mut (*lookup_wrap).lut).cast(),
                        lookup_options,
                        query_options,
                        lut_width,
                    );
                }
            }
            debug_assert!((*lookup_wrap).lut_type != eMixedMBLookupTable);
        }
        ePhiLookupTable | ePhiNaLookupTable => {
            let k_is_dna: Boolean = ((*lookup_options).lut_type == ePhiNaLookupTable) as Boolean;
            status = sphi_pattern_search_blk_new(
                (*lookup_options).phi_pattern.as_ref().unwrap().as_text(),
                k_is_dna,
                sbp,
                &mut *(&raw mut (*lookup_wrap).lut).cast::<Option<Box<SPHIPatternSearchBlk>>>(),
                error_msg,
            );
        }
        eRPSLookupTable => {
            {
                let lookup: *mut BlastRPSLookupTable;
                let alphabet_size: i32;
                rps_lookup_table_new(rps_info, (&raw mut (*lookup_wrap).lut).cast());

                /* if the alphabet size from the RPS database is too
                small, mask all unsupported query letters */
                lookup = (*lookup_wrap).lut.cast();
                alphabet_size = (*lookup).alphabet_size;
                if alphabet_size < BLASTAA_SIZE {
                    blast_mask_unsupported_aa(query, alphabet_size as u8);
                }
            }
        }
        _ => {}
    } /* end switch */

    status
}

pub unsafe extern "C-unwind" fn lookup_table_wrap_free(mut lookup: *mut LookupTableWrap) -> *mut LookupTableWrap {
    if lookup.is_null() {
        return null_mut();
    }

    match (*lookup).lut_type {
        eMBLookupTable => {
            (*lookup).lut = blast_mb_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eIndexedMBLookupTable | eMixedMBLookupTable => {
            (*lookup).lut = null_mut();
        }
        ePhiLookupTable | ePhiNaLookupTable => {
            drop((*(&raw mut (*lookup).lut).cast::<Option<Box<SPHIPatternSearchBlk>>>()).take());
        }
        eRPSLookupTable => {
            (*lookup).lut = rps_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eSmallNaLookupTable => {
            (*lookup).lut = blast_small_na_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eNaLookupTable => {
            (*lookup).lut = blast_na_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eNaHashLookupTable => {
            (*lookup).lut = blast_na_hash_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eAaLookupTable => {
            (*lookup).lut = blast_aa_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        eCompressedAaLookupTable => {
            (*lookup).lut = blast_compressed_aa_lookup_table_destruct((*lookup).lut.cast()).cast();
        }
        _ => {}
    }

    sfree!(lookup);
    null_mut()
}

/// Determine the size of the offsets arrays to be filled by
/// the ScanSubject function.
pub unsafe extern "C-unwind" fn get_offset_array_size(lookup: *mut LookupTableWrap) -> i32 {
    let offset_array_size: i32;

    match (*lookup).lut_type {
        eMBLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastMBLookupTable>()).longest_chain;
        }
        eAaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastAaLookupTable>()).longest_chain;
        }
        eCompressedAaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastCompressedAaLookupTable>()).longest_chain;
        }
        eSmallNaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastSmallNaLookupTable>()).longest_chain;
        }
        eNaLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastNaLookupTable>()).longest_chain;
        }
        eNaHashLookupTable => {
            offset_array_size =
                OFFSET_ARRAY_SIZE + (*(*lookup).lut.cast::<BlastNaHashLookupTable>()).longest_chain;
        }
        _ => {
            offset_array_size = OFFSET_ARRAY_SIZE;
        }
    }
    offset_array_size
}
