//! Port of `include/algo/blast/core/blast_util.h` and `src/algo/blast/core/blast_util.c` (NCBI BLAST+ 2.17.0).

use core::ffi::{c_char, c_void};
use core::ptr::null_mut;
use ncbi_toolkit::corelib::ncbiexpt::abort;
use libc::{calloc, free, malloc, memcpy, memset, strcasecmp, strdup, toupper};
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, CODON_LENGTH, COMPRESSION_RATIO, ESubjectMaskingType, NUM_FRAMES, NUM_STRANDS, SBlastProgress, SBlastTargetTranslation, SSeqRange, ePrelimSearch, sfree};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SEQ_CODE, BLASTAA_SIZE, EBlastEncoding, NCBI4NA_TO_BLASTNA, eBlastEncodingNcbi2na, eBlastEncodingNcbi4na, eBlastEncodingNucleotide};
use crate::algo::blast::core::blast_filter::blast_mask_loc_free;
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_valid, blast_query_is_nucleotide, blast_query_is_protein, blast_query_is_translated, blast_subject_is_nucleotide, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePhiBlastn, eBlastTypePhiBlastp, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypeUndefined};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, query_info_get_seq_buf_len};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, Blast_ResFreq, blast_res_freq_free, blast_res_freq_new, blast_res_freq_std_comp};
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, INT1_MAX, MIN, NULLB, TRUE, blast_mem_dup};
use ncbi_toolkit::c_compat::{post_inc, pre_dec, pre_inc};

// ===== include/algo/blast/core/blast_util.h =====

/// Bit mask for obtaining a single base from a byte in ncbi2na format
pub const NCBI2NA_MASK: i32 = 0x03;

/// Macro to extract base N from a byte x (N >= 0, N < 4)
#[inline(always)]
pub fn NCBI2NA_UNPACK_BASE(x: i32, n: i32) -> i32 {
    (x >> (2 * n)) & NCBI2NA_MASK
}

/// Maximal unpacked subject sequence length for which full translation is
/// performed up front.
pub const MAX_FULL_TRANSLATION: i32 = 2100;

/// This sentry value is used as a 'fence' around the valid portions
/// of partially decoded sequences.  If an alignment finds this value
/// in a subject sequence, the fence_hit flag should be used to request
/// a refetch of the whole sequence, and the alignment restarted.
/// @note this value is repeated in seqdbgeneral.hpp
pub const FENCE_SENTRY: i32 = 201;

pub unsafe extern "C-unwind" fn _sfree(x: *mut *mut c_void) {
    free(*x);
    *x = core::ptr::null_mut();
}

pub unsafe extern "C-unwind" fn s_seq_range_new(start: i32, stop: i32) -> SSeqRange {
    let mut retval: SSeqRange = core::mem::zeroed();
    retval.left = start;
    retval.right = stop;
    retval
}

pub unsafe extern "C-unwind" fn s_seq_range_array_less_than_or_equal(
    ranges: *const SSeqRange,
    num_ranges: i32,
    target: i32,
) -> i32 {
    let retval: i32 = -1; /* assume failure */
    let mut m: i32 = 0;
    let mut b: i32 = 0;
    let mut e: i32 = 0;

    if ranges.is_null() || num_ranges <= 0 {
        return retval;
    }

    b = 0;
    e = num_ranges;
    while b < e - 1 {
        m = (b + e) / 2;
        if (*ranges.offset(m as isize)).left > target {
            e = m;
        } else {
            b = m;
        }
    }
    /* if the target isn't in the range at index b and there is still more
     * data, return the next element */
    if target > (*ranges.offset(b as isize)).right && b < num_ranges - 1 {
        return b + 1;
    } else {
        return b;
    }
}

/// Auxiliary function to free the BLAST_SequenceBlk::seq_ranges field if
/// applicable
/// @param seq_blk The sequence block structure to manipulate [in|out]
pub unsafe extern "C-unwind" fn s_blast_sequence_blk_free_seq_ranges(seq_blk: *mut BLAST_SequenceBlk) {
    debug_assert!(!seq_blk.is_null());
    if (*seq_blk).seq_ranges_allocated != 0 {
        sfree!((*seq_blk).seq_ranges);
        (*seq_blk).num_seq_ranges = 0;
        (*seq_blk).seq_ranges_allocated = FALSE;
    }
}

/// Allocates memory for *sequence_blk and then populates it.
/// @param buffer start of sequence [in]
/// @param length query sequence length [in]
/// @param seq_blk SequenceBlk to be allocated and filled in [out]
/// @param buffer_allocated Is the buffer allocated? If yes, 'sequence_start' is
///        the start of the sequence, otherwise it is 'sequence'. [in]
/// @deprecated Use BlastSeqBlkNew and BlastSeqBlkSet* functions instead
pub unsafe extern "C-unwind" fn blast_set_up_seq_blk_new(
    buffer: *const u8,
    length: i32,
    seq_blk: *mut *mut BLAST_SequenceBlk,
    buffer_allocated: Boolean,
) -> i16 {
    /* Check if BLAST_SequenceBlk itself needs to be allocated here or not */
    if (*seq_blk).is_null() {
        if blast_seq_blk_new(seq_blk) != 0 {
            return -1;
        }
    }
    debug_assert!(!seq_blk.is_null() && !(*seq_blk).is_null());

    if buffer_allocated != 0 {
        (**seq_blk).sequence_start_allocated = TRUE;
        (**seq_blk).sequence_start = buffer.cast_mut();
        /* The first byte is a sentinel byte. */
        (**seq_blk).sequence = (**seq_blk).sequence_start.add(1);
    } else {
        (**seq_blk).sequence = buffer.cast_mut();
        (**seq_blk).sequence_start = null_mut();
    }

    (**seq_blk).sequence_start_nomask = (**seq_blk).sequence_start;
    (**seq_blk).sequence_nomask = (**seq_blk).sequence;
    (**seq_blk).nomask_allocated = FALSE;

    (**seq_blk).length = length;
    (**seq_blk).bases_offset = 0;

    0
}

/// Allocates a new sequence block structure.
/// @param retval Pointer to where the sequence block structure will be
/// allocated [out]
pub unsafe extern "C-unwind" fn blast_seq_blk_new(retval: *mut *mut BLAST_SequenceBlk) -> i16 {
    if retval.is_null() {
        return -1;
    } else {
        *retval = calloc(1, size_of::<BLAST_SequenceBlk>()).cast();
        if (*retval).is_null() {
            return -1;
        }
    }

    0
}

/// Stores the sequence in the sequence block structure.
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param sequence Actual sequence buffer. The first byte must be a sentinel
/// byte [in]
/// @param seqlen Length of the sequence buffer above [in]
pub unsafe extern "C-unwind" fn blast_seq_blk_set_sequence(
    seq_blk: *mut BLAST_SequenceBlk,
    sequence: *const u8,
    seqlen: i32,
) -> i16 {
    if seq_blk.is_null() {
        return -1;
    }

    (*seq_blk).sequence_start_allocated = TRUE;
    (*seq_blk).sequence_start = sequence.cast_mut();
    (*seq_blk).sequence = sequence.cast_mut().add(1);
    (*seq_blk).sequence_start_nomask = (*seq_blk).sequence_start;
    (*seq_blk).sequence_nomask = (*seq_blk).sequence_start_nomask.add(1);
    (*seq_blk).nomask_allocated = FALSE;
    (*seq_blk).length = seqlen;
    (*seq_blk).oof_sequence = null_mut();

    0
}

/// Stores the compressed nucleotide sequence in the sequence block structure
/// for the subject sequence when BLASTing 2 sequences. This sequence should be
/// encoded in eBlastEncodingNcbi2na and NOT have sentinel bytes (as this
/// encoding doesn't allow them).
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param sequence Actual sequence buffer. [in]
pub unsafe extern "C-unwind" fn blast_seq_blk_set_compressed_sequence(
    seq_blk: *mut BLAST_SequenceBlk,
    sequence: *const u8,
) -> i16 {
    if seq_blk.is_null() {
        return -1;
    }

    (*seq_blk).sequence_allocated = TRUE;
    (*seq_blk).sequence = sequence.cast_mut();
    (*seq_blk).oof_sequence = null_mut();

    0
}

/// Sets the seq_range and related fields appropriately in the
/// BLAST_SequenceBlk structure
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param seq_ranges sequence ranges to copy [in]
/// @param num_seq_ranges number of elements in array above [in]
/// @param copy_seq_ranges set to TRUE if seq_ranges should be copied to the
/// @param mask_type either kSoftDBMask or kHardDBMask [in]
/// BLAST_SequenceBlk and assume its ownership, set to FALSE if the pointer
/// should be copied and the ownership of the seq_ranges remains in the caller's
/// possession.
/// @note this function will free the memory previously allocated to
/// BLAST_SequenceBlk::seq_ranges (if applicable) and overwrite it with the
/// seq_ranges argument. This might invalidate BLAST_SequenceBlk structures that
/// were copied off of this one.
pub unsafe extern "C-unwind" fn blast_seq_blk_set_seq_ranges(
    seq_blk: *mut BLAST_SequenceBlk,
    seq_ranges: *mut SSeqRange,
    num_seq_ranges: u32,
    copy_seq_ranges: Boolean,
    mask_type: ESubjectMaskingType,
) -> i16 {
    let tmp: *mut SSeqRange;

    if seq_blk.is_null() || seq_ranges.is_null() {
        return -1;
    }

    debug_assert!(num_seq_ranges >= 1);

    s_blast_sequence_blk_free_seq_ranges(seq_blk);
    if copy_seq_ranges != 0 {
        // allocate one more space for easy complimentary operations
        (*seq_blk).seq_ranges_allocated = TRUE;
        tmp = calloc(num_seq_ranges as usize, size_of::<SSeqRange>()).cast();
        if tmp.is_null() {
            return -1;
        }
        memcpy(tmp.cast(), seq_ranges.cast(), num_seq_ranges as usize * size_of::<SSeqRange>());
    } else {
        // CSeqDB has allocated one more space before and after seq_range
        (*seq_blk).seq_ranges_allocated = FALSE;
        tmp = seq_ranges;
    }

    // Fill out the boundary of the sequence to compliment the masks
    (*tmp.add(0)).left = 0;
    (*tmp.add((num_seq_ranges - 1) as usize)).right = (*seq_blk).length;
    (*seq_blk).seq_ranges = tmp;
    (*seq_blk).num_seq_ranges = num_seq_ranges;
    (*seq_blk).mask_type = mask_type;
    0
}

/// Deallocate memory only for the sequence in the sequence block
pub unsafe extern "C-unwind" fn blast_sequence_blk_clean(seq_blk: *mut BLAST_SequenceBlk) {
    if seq_blk.is_null() {
        return;
    }

    if (*seq_blk).sequence_allocated != 0 {
        sfree!((*seq_blk).sequence);
        (*seq_blk).sequence_allocated = FALSE;
    }
    if (*seq_blk).sequence_start_allocated != 0 {
        sfree!((*seq_blk).sequence_start);
        (*seq_blk).sequence_start_allocated = FALSE;
    }
    if (*seq_blk).oof_sequence_allocated != 0 {
        sfree!((*seq_blk).oof_sequence);
        (*seq_blk).oof_sequence_allocated = FALSE;
    }
    if (*seq_blk).nomask_allocated != 0 {
        sfree!((*seq_blk).sequence_start_nomask);
        (*seq_blk).nomask_allocated = FALSE;
    }
    s_blast_sequence_blk_free_seq_ranges(seq_blk);
}

pub unsafe extern "C-unwind" fn blast_sequence_blk_free(
    mut seq_blk: *mut BLAST_SequenceBlk,
) -> *mut BLAST_SequenceBlk {
    if seq_blk.is_null() {
        return null_mut();
    }

    blast_sequence_blk_clean(seq_blk);
    if (*seq_blk).lcase_mask_allocated != 0 {
        blast_mask_loc_free((*seq_blk).lcase_mask);
    }
    if !(*seq_blk).compressed_nuc_seq_start.is_null() {
        sfree!((*seq_blk).compressed_nuc_seq_start);
    }
    sfree!(seq_blk);
    null_mut()
}

/// Copies contents of the source sequence block without copying sequence
/// buffers; sets all "field_allocated" booleans to FALSE, to make sure
/// fields are not freed on the call to BlastSequenceBlkFree.
/// @param copy New sequence block [out]
/// @param src Input sequence block [in]
pub unsafe extern "C-unwind" fn blast_sequence_blk_copy(
    copy: *mut *mut BLAST_SequenceBlk,
    src: *mut BLAST_SequenceBlk,
) {
    debug_assert!(!copy.is_null());
    debug_assert!(!src.is_null());

    if !(*copy).is_null() {
        memcpy((*copy).cast(), src.cast(), size_of::<BLAST_SequenceBlk>());
    } else {
        *copy = blast_mem_dup(src.cast(), size_of::<BLAST_SequenceBlk>()).cast();
    }

    (**copy).sequence_allocated = FALSE;
    (**copy).sequence_start_allocated = FALSE;
    (**copy).oof_sequence_allocated = FALSE;
    (**copy).lcase_mask_allocated = FALSE;
    (**copy).seq_ranges_allocated = FALSE;
}

/// Set number for a given program type.  Return is zero on success.
/// @param program string name of program [in]
/// @param number Enumerated value of program [out]
pub unsafe extern "C-unwind" fn blast_program2_number(
    program: *const c_char,
    number: *mut EBlastProgramType,
) -> i16 {
    *number = eBlastTypeUndefined;
    if program.is_null() {
        return 1;
    }

    if strcasecmp(c"blastn".as_ptr(), program) == 0 {
        *number = eBlastTypeBlastn;
    } else if strcasecmp(c"blastp".as_ptr(), program) == 0 {
        *number = eBlastTypeBlastp;
    } else if strcasecmp(c"blastx".as_ptr(), program) == 0 {
        *number = eBlastTypeBlastx;
    } else if strcasecmp(c"tblastn".as_ptr(), program) == 0 {
        *number = eBlastTypeTblastn;
    } else if strcasecmp(c"tblastx".as_ptr(), program) == 0 {
        *number = eBlastTypeTblastx;
    } else if strcasecmp(c"rpsblast".as_ptr(), program) == 0 {
        *number = eBlastTypeRpsBlast;
    } else if strcasecmp(c"rpstblastn".as_ptr(), program) == 0 {
        *number = eBlastTypeRpsTblastn;
    } else if strcasecmp(c"psiblast".as_ptr(), program) == 0 {
        *number = eBlastTypePsiBlast;
    } else if strcasecmp(c"psitblastn".as_ptr(), program) == 0 {
        *number = eBlastTypePsiTblastn;
    } else if strcasecmp(c"phiblastn".as_ptr(), program) == 0 {
        *number = eBlastTypePhiBlastn;
    } else if strcasecmp(c"phiblastp".as_ptr(), program) == 0 {
        *number = eBlastTypePhiBlastp;
    } else if strcasecmp(c"mapper".as_ptr(), program) == 0 {
        *number = eBlastTypeMapping;
    }

    0
}

/// Return string name for program given a number.  Return is zero on success.
/// @param number Enumerated value of program [in]
/// @param program string name of program (memory should be deallocated by called) [out]
pub unsafe extern "C-unwind" fn blast_number2_program(number: EBlastProgramType, program: *mut *mut c_char) -> i16 {
    if program.is_null() {
        return 1;
    }

    match number {
        eBlastTypeBlastn => {
            *program = strdup(c"blastn".as_ptr());
        }
        eBlastTypeBlastp => {
            *program = strdup(c"blastp".as_ptr());
        }
        eBlastTypeBlastx => {
            *program = strdup(c"blastx".as_ptr());
        }
        eBlastTypeTblastn => {
            *program = strdup(c"tblastn".as_ptr());
        }
        eBlastTypeTblastx => {
            *program = strdup(c"tblastx".as_ptr());
        }
        eBlastTypeRpsBlast => {
            *program = strdup(c"rpsblast".as_ptr());
        }
        eBlastTypeRpsTblastn => {
            *program = strdup(c"rpstblastn".as_ptr());
        }
        eBlastTypePsiBlast => {
            *program = strdup(c"psiblast".as_ptr());
        }
        eBlastTypePsiTblastn => {
            *program = strdup(c"psitblastn".as_ptr());
        }
        eBlastTypePhiBlastp => {
            *program = strdup(c"phiblastp".as_ptr());
        }
        eBlastTypePhiBlastn => {
            *program = strdup(c"phiblastn".as_ptr());
        }
        eBlastTypeMapping => {
            *program = strdup(c"mapper".as_ptr());
        }
        _ => {
            *program = strdup(c"unknown".as_ptr());
        }
    }

    0
}

/// Translate 3 nucleotides into an amino acid
/// MUST have 'X' as unknown amino acid
/// @param codon 3 values in ncbi4na code
/// @param codes Geneic code string to use (must be in ncbistdaa encoding!)
/// @return Amino acid in ncbistdaa
pub unsafe extern "C-unwind" fn s_codon_to_aa(codon: *mut u8, codes: *const u8) -> u8 {
    let k_x_residue: u8 = AMINOACID_TO_NCBISTDAA[b'X' as usize];
    let mut aa: u8 = 0;
    let mut taa: u8;
    let mut i: i32;
    let mut j: i32;
    let mut k: i32;
    let mut index0: i32;
    let mut index1: i32;
    let mut index2: i32;
    /* T in ncbi4na */
    /* C */
    /* A */
    static mut mapping: [u8; 4] = [8, 2, 1, 4]; /* G */

    /* Arithmetic should be faster than conditionals (i.e. with &&s.)
    The OR cannot result in anything larger than 15 unless it is a
    FENCE_SENTRY byte or an error, but I poll the individual bytes
    just in case. */
    if *codon.add(0) | *codon.add(1) | *codon.add(2) > 15 {
        if *codon.add(0) as i32 == FENCE_SENTRY
            || *codon.add(1) as i32 == FENCE_SENTRY
            || *codon.add(2) as i32 == FENCE_SENTRY
        {
            return FENCE_SENTRY as u8;
        }
    }

    i = 0;
    while i < 4 {
        if *codon.add(0) & mapping[i as usize] != 0 {
            index0 = i * 16;
            j = 0;
            while j < 4 {
                if *codon.add(1) & mapping[j as usize] != 0 {
                    index1 = index0 + j * 4;
                    k = 0;
                    while k < 4 {
                        if *codon.add(2) & mapping[k as usize] != 0 {
                            index2 = index1 + k;
                            taa = *codes.offset(index2 as isize);
                            if aa == 0 {
                                aa = taa;
                            } else {
                                if taa != aa {
                                    aa = k_x_residue;
                                    break;
                                }
                            }
                        }
                        if aa == k_x_residue {
                            break;
                        }
                        k += 1;
                    }
                }
                if aa == k_x_residue {
                    break;
                }
                j += 1;
            }
        }
        if aa == k_x_residue {
            break;
        }
        i += 1;
    }
    aa
}

/// GetTranslation to get the translation of the nucl. sequence in the
/// appropriate frame and with the appropriate GeneticCode.
/// The function return an allocated char*, the caller must delete this.
/// The first and last spaces of this char* contain NULLB's.
/// @param query_seq Forward strand of the nucleotide sequence [in]
/// @param query_seq_rev Reverse strand of the nucleotide sequence [in]
/// @param nt_length Length of the nucleotide sequence [in]
/// @param frame What frame to translate into? [in]
/// @param buffer Preallocated buffer for the translated sequence [in][out]
/// @param genetic_code Genetic code to use for translation,
///                     in ncbistdaa encoding [in]
/// @return Length of the translated protein sequence.
pub unsafe extern "C-unwind" fn blast_get_translation(
    query_seq: *const u8,
    query_seq_rev: *const u8,
    nt_length: i32,
    frame: i16,
    prot_seq: *mut u8,
    genetic_code: *const u8,
) -> i32 {
    let mut codon: [u8; CODON_LENGTH as usize] = [0; CODON_LENGTH as usize];
    let mut index: i32;
    let mut index_prot: i32;
    let mut residue: u8;
    let nucl_seq: *mut u8;

    nucl_seq = if frame >= 0 { query_seq.cast_mut() } else { query_seq_rev.add(1).cast_mut() };

    /* The first character in the protein is the NULLB sentinel. */
    *prot_seq.add(0) = NULLB as u8;
    index_prot = 1;
    index = ABS(frame as i32) - 1;
    while index < nt_length - 2 {
        codon[0] = *nucl_seq.offset(index as isize);
        codon[1] = *nucl_seq.offset((index + 1) as isize);
        codon[2] = *nucl_seq.offset((index + 2) as isize);
        residue = s_codon_to_aa(codon.as_mut_ptr(), genetic_code);
        if residue <= 250 || residue as i32 == FENCE_SENTRY {
            *prot_seq.offset(index_prot as isize) = residue;
            index_prot += 1;
        }
        index += CODON_LENGTH;
    }
    *prot_seq.offset(index_prot as isize) = NULLB as u8;

    index_prot - 1
}

/// Adds a specialized representation of sequence data to a sequence
/// block. In the specialized representation, the byte at offset i
/// packs together nucleotide bases i to i+3
/// @param seq_blk structure containing sequence data. Data is assumed
///          to be in blastna format [in][out]
pub unsafe extern "C-unwind" fn blast_compress_blastna_sequence(seq_blk: *mut BLAST_SequenceBlk) -> i16 {
    let mut i: i32;
    let mut curr_letter: i32;
    let mut max_start: i32;
    let len: i32 = (*seq_blk).length;
    let old_seq: *mut u8 = (*seq_blk).sequence;
    let new_seq: *mut u8;

    (*seq_blk).compressed_nuc_seq_start = malloc((len + 3) as usize * size_of::<u8>()).cast();
    (*seq_blk).compressed_nuc_seq = (*seq_blk).compressed_nuc_seq_start.add(3);
    new_seq = (*seq_blk).compressed_nuc_seq;

    *new_seq.sub(3) = 0;
    *new_seq.sub(2) = *new_seq.sub(3);
    *new_seq.sub(1) = *new_seq.sub(2);
    *new_seq.offset((len - 1) as isize) = 0;
    *new_seq.offset((len - 2) as isize) = *new_seq.offset((len - 1) as isize);
    *new_seq.offset((len - 3) as isize) = *new_seq.offset((len - 2) as isize);

    /* the first 3 bytes behind new_seq contain right-justified
    versions of the first 3 (or less) bases */
    max_start = MIN(3, len);
    curr_letter = 0;
    i = 0;
    while i < max_start {
        curr_letter = curr_letter << 2 | (*old_seq.offset(i as isize) & 3) as i32;
        *new_seq.offset((i - max_start) as isize) = curr_letter as u8;
        i += 1;
    }

    /* offset i into new_seq points to bases i to i+3
    packed together into one byte */
    while i < len {
        curr_letter = curr_letter << 2 | (*old_seq.offset(i as isize) & 3) as i32;
        *new_seq.offset((i - max_start) as isize) = curr_letter as u8;
        i += 1;
    }

    /* the last 3 bytes contain left-justified versions of
    the last 3 (or less) bases */
    max_start = MIN(3, len);
    i = 0;
    while i < max_start {
        curr_letter = curr_letter << 2;
        *new_seq.offset((len - (max_start - i)) as isize) = curr_letter as u8;
        i += 1;
    }

    0
}

/// Translate a compressed nucleotide sequence without ambiguity codes.
pub unsafe extern "C-unwind" fn blast_translate_compressed_sequence(
    translation: *mut u8,
    length: i32,
    mut nt_seq: *const u8,
    frame: i16,
    mut prot_seq: *mut u8,
) -> i32 {
    let mut state: i32;
    let total_remainder: i16;
    let prot_length: i32;
    let mut byte_value: i32;
    let mut codon: i32 = -1;
    let last_remainder: u8;
    let last_byte: u8;
    let remainder: u8;
    let nt_seq_end: *mut u8;
    let nt_seq_start: *mut u8;
    let prot_seq_start: *mut u8;
    let mut byte_value1: i32;
    let mut byte_value2: i32;
    let mut byte_value3: i32;
    let mut byte_value4: i32;
    let mut byte_value5: i32;

    prot_length = 0;
    if nt_seq.is_null() || prot_seq.is_null() || length - ABS(frame as i32) + 1 < CODON_LENGTH {
        return prot_length;
    }

    *prot_seq = NULLB as u8;
    prot_seq = prot_seq.add(1);

    /* record to determine protein length. */
    prot_seq_start = prot_seq;

    remainder = (length % 4) as u8;

    if frame > 0 {
        nt_seq_end = nt_seq.offset((length / 4) as isize).sub(1).cast_mut();
        last_remainder = ((4 * (length / 4) - frame as i32 + 1) % CODON_LENGTH) as u8;
        total_remainder = (last_remainder as i32 + remainder as i32) as i16;

        state = frame as i32 - 1;
        byte_value = *nt_seq as i32;

        /* If there's lots to do, advance to state 0, then enter fast loop */
        while nt_seq < nt_seq_end.cast_const() {
            'sw2: {
                /* C cases fall through: enter at `case` and run on until a break */
                let case: i32 = match state {
                    0 => 0,
                    3 => 1,
                    2 => 2,
                    1 => 3,
                    _ => 4,
                };
                if case <= 0 {
                    codon = byte_value >> 2;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                }
                if case <= 1 {
                    /* do state = 3 now, break is NOT missing. */
                    codon = (byte_value & 3) << 4;
                    nt_seq = nt_seq.add(1);
                    byte_value = *nt_seq as i32;
                    codon += byte_value >> 4;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    if nt_seq >= nt_seq_end.cast_const() {
                        state = 2;
                        break 'sw2;
                    }
                }
                if case <= 2 {
                    /* Go on to state = 2 if not at end. */
                    codon = (byte_value & 15) << 2;
                    nt_seq = nt_seq.add(1);
                    byte_value = *nt_seq as i32;
                    codon += byte_value >> 6;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    if nt_seq >= nt_seq_end.cast_const() {
                        state = 1;
                        break 'sw2;
                    }
                }
                if case <= 3 {
                    /* Go on to state = 1 if not at end. */
                    codon = byte_value & 63;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    nt_seq = nt_seq.add(1);
                    byte_value = *nt_seq as i32;
                    state = 0;
                }
            } /* end switch */
            /* switch ends at state 0, except when at end */
            /**/
            /* optimized loop: start in state 0. continue til near end */
            while nt_seq < nt_seq_end.sub(10).cast_const() {
                byte_value1 = *pre_inc!(nt_seq) as i32;
                byte_value2 = *pre_inc!(nt_seq) as i32;
                byte_value3 = *pre_inc!(nt_seq) as i32;
                /* case 0: */
                codon = byte_value >> 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);

                /* case 3: */
                codon = (byte_value & 3) << 4;
                codon += byte_value1 >> 4;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);

                byte_value4 = *pre_inc!(nt_seq) as i32;
                /* case 2: */
                codon = (byte_value1 & 15) << 2;

                codon += byte_value2 >> 6;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                /* case 1: */
                codon = byte_value2 & 63;
                byte_value5 = *pre_inc!(nt_seq) as i32;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);

                /* case 0: */
                codon = byte_value3 >> 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                /* case 3: */
                byte_value = *pre_inc!(nt_seq) as i32;
                codon = (byte_value3 & 3) << 4;
                codon += byte_value4 >> 4;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                /* case 2: */
                codon = (byte_value4 & 15) << 2;
                codon += byte_value5 >> 6;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                /* case 1: */
                codon = byte_value5 & 63;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                state = 0;
            } /* end optimized while */
            /**/
        } /* end while */

        if state == 1 {
            /* This doesn't get done above, DON't do the state = 0
            below if this is done. */
            byte_value = *nt_seq as i32;
            codon = byte_value & 63;
            state = 0;
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        } else if state == 0 {
            /* This one doesn't get done above. */
            byte_value = *nt_seq as i32;
            codon = byte_value >> 2;
            state = 3;
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        }

        if total_remainder as i32 >= CODON_LENGTH {
            byte_value = *nt_seq_end as i32;
            last_byte = *nt_seq_end.add(1);
            if state == 0 {
                codon = last_byte as i32 >> 2;
            } else if state == 2 {
                codon = (byte_value & 15) << 2;
                codon += last_byte as i32 >> 6;
            } else if state == 3 {
                codon = (byte_value & 3) << 4;
                codon += last_byte as i32 >> 4;
            }
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        }
    } else {
        nt_seq_start = nt_seq.cast_mut();
        nt_seq = nt_seq.offset((length / 4) as isize);
        state = remainder as i32 + frame as i32;
        /* Do we start in the last byte?  This one has the lowest order
        bits set to represent the remainder, hence the odd coding here. */
        if state >= 0 {
            last_byte = *nt_seq;
            nt_seq = nt_seq.sub(1);
            if state == 0 {
                codon = last_byte as i32 >> 6;
                byte_value = *nt_seq as i32;
                codon += (byte_value & 15) << 2;
                state = 1;
            } else if state == 1 {
                codon = last_byte as i32 >> 4;
                byte_value = *nt_seq as i32;
                codon += (byte_value & 3) << 4;
                state = 2;
            } else if state == 2 {
                codon = last_byte as i32 >> 2;
                state = 3;
            }
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        } else {
            state = 3 + (remainder as i32 + frame as i32 + 1);
            nt_seq = nt_seq.sub(1);
        }

        byte_value = *nt_seq as i32;

        /* If there's lots to do, advance to state 3, then enter fast loop */
        while nt_seq > nt_seq_start.cast_const() {
            'sw5: {
                /* C cases fall through: enter at `case` and run on until a break */
                let case: i32 = match state {
                    3 => 0,
                    0 => 1,
                    1 => 2,
                    2 => 3,
                    _ => 4,
                };
                if case <= 0 {
                    codon = byte_value & 63;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                }
                if case <= 1 {
                    /* do state = 0 now, break is NOT missing. */
                    codon = byte_value >> 6;
                    nt_seq = nt_seq.sub(1);
                    byte_value = *nt_seq as i32;
                    codon += (byte_value & 15) << 2;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    if nt_seq <= nt_seq_start.cast_const() {
                        state = 1;
                        break 'sw5;
                    }
                }
                if case <= 2 {
                    /* Go on to state = 2 if not at end. */
                    codon = byte_value >> 4;
                    nt_seq = nt_seq.sub(1);
                    byte_value = *nt_seq as i32;
                    codon += (byte_value & 3) << 4;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    if nt_seq <= nt_seq_start.cast_const() {
                        state = 2;
                        break 'sw5;
                    }
                }
                if case <= 3 {
                    /* Go on to state = 2 if not at end. */
                    codon = byte_value >> 2;
                    *prot_seq = *translation.offset(codon as isize);
                    prot_seq = prot_seq.add(1);
                    nt_seq = nt_seq.sub(1);
                    byte_value = *nt_seq as i32;
                    state = 3;
                }
            } /* end switch */
            /* switch ends at state 3, except when at end */
            /**/
            /* optimized area: start in state 0. continue til near end */
            while nt_seq > nt_seq_start.add(10).cast_const() {
                byte_value1 = *pre_dec!(nt_seq) as i32;
                byte_value2 = *pre_dec!(nt_seq) as i32;
                byte_value3 = *pre_dec!(nt_seq) as i32;

                codon = byte_value & 63;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                codon = byte_value >> 6;
                codon += (byte_value1 & 15) << 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                byte_value4 = *pre_dec!(nt_seq) as i32;
                codon = byte_value1 >> 4;
                codon += (byte_value2 & 3) << 4;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                codon = byte_value2 >> 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                byte_value5 = *pre_dec!(nt_seq) as i32;

                codon = byte_value3 & 63;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                byte_value = *pre_dec!(nt_seq) as i32;
                codon = byte_value3 >> 6;
                codon += (byte_value4 & 15) << 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                codon = byte_value4 >> 4;
                codon += (byte_value5 & 3) << 4;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
                codon = byte_value5 >> 2;
                *prot_seq = *translation.offset(codon as isize);
                prot_seq = prot_seq.add(1);
            } /* end optimized while */
            /**/
        } /* end while */

        byte_value = *nt_seq as i32;
        if state == 3 {
            codon = byte_value & 63;
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        } else if state == 2 {
            codon = byte_value >> 2;
            *prot_seq = *translation.offset(codon as isize);
            prot_seq = prot_seq.add(1);
        }
    }

    *prot_seq = NULLB as u8;

    prot_seq.offset_from(prot_seq_start) as i32
}

/// Reverse a nucleotide sequence in the ncbi4na encoding
pub unsafe extern "C-unwind" fn get_reverse_nucl_sequence(
    sequence: *const u8,
    length: i32,
    rev_sequence_ptr: *mut *mut u8,
) -> i16 {
    let rev_sequence: *mut u8;
    let mut index: i32;
    /* Conversion table from forward to reverse strand residue in the blastna
    encoding */
    let conversion_table: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

    if rev_sequence_ptr.is_null() {
        return -1;
    }

    rev_sequence = malloc((length + 2) as usize).cast();

    *rev_sequence.offset((length + 1) as isize) = NULLB as u8;
    *rev_sequence.add(0) = *rev_sequence.offset((length + 1) as isize);

    index = 0;
    while index < length {
        if *sequence.offset(index as isize) as i32 == FENCE_SENTRY {
            *rev_sequence.offset((length - index) as isize) = FENCE_SENTRY as u8;
        } else {
            *rev_sequence.offset((length - index) as isize) =
                conversion_table[*sequence.offset(index as isize) as usize];
        }
        index += 1;
    }

    *rev_sequence_ptr = rev_sequence;
    0
}

/// This function translates the context number of a context into the frame of
/// the sequence.
/// @param prog_number Integer corresponding to the BLAST program
/// @param context_number Context number
/// @return Sequence frame: -1,1 for nucleotides, -3,-2,-1,1,2,3 for
/// translations, 0 for proteins and INT1_MAX in case of unsupported program
pub unsafe extern "C-unwind" fn blast_context_to_frame(
    prog_number: EBlastProgramType,
    mut context_number: u32,
) -> i8 {
    let mut frame: i8 = INT1_MAX as i8; /* INT1_MAX is used to indicate error */

    if prog_number == eBlastTypeBlastn || prog_number == eBlastTypeMapping {
        if context_number % NUM_STRANDS as u32 == 0 {
            frame = 1;
        } else {
            frame = -1;
        }
    } else if blast_query_is_protein(prog_number) != 0 || prog_number == eBlastTypePhiBlastn {
        /* Query is an untranslated protein, a pattern, or a PSSM, no frame. */
        frame = 0;
    } else if prog_number == eBlastTypeBlastx
        || prog_number == eBlastTypeTblastx
        || prog_number == eBlastTypeRpsTblastn
    {
        context_number = context_number % NUM_FRAMES as u32;
        match context_number {
            0 => {
                frame = 1;
            }
            1 => {
                frame = 2;
            }
            2 => {
                frame = 3;
            }
            3 => {
                frame = -1;
            }
            4 => {
                frame = -2;
            }
            5 => {
                frame = -3;
            }
            _ => {
                abort();
            }
        }
        /* should never happen */
    }

    frame
}

/// Convert a sequence in ncbi4na or blastna encoding into a packed sequence
/// in ncbi2na encoding. Needed for 2 sequences BLASTn comparison.
/// @param buffer original sequence data (one base per byte) [in]
/// @param length length of the sequence data above [in]
/// @param encoding source encoding of the sequence data above [in]
/// @param packed_seq output buffer containing compressed sequence. Its length
/// will be (length/COMPRESSION_RATIO + 1), caller is responsible for
/// deallocating it [out]
/// @return 0 in case of success, -1 in case of memory allocation failure
pub unsafe extern "C-unwind" fn blast_pack_dna(
    buffer: *const u8,
    length: i32,
    encoding: EBlastEncoding,
    packed_seq: *mut *mut u8,
) -> i16 {
    let new_length: i32 = length / COMPRESSION_RATIO + 1;
    let new_buffer: *mut u8 = malloc(new_length as usize).cast();
    let mut index: i32;
    let mut new_index: i32;
    let mut shift: u8; /* bit shift to pack bases */

    if new_buffer.is_null() {
        return -1;
    }

    index = 0;
    new_index = 0;
    while new_index < new_length - 1 {
        if encoding == eBlastEncodingNucleotide {
            *new_buffer.offset(new_index as isize) =
                ((*buffer.offset(index as isize) as i32 & NCBI2NA_MASK) << 6
                    | (*buffer.offset((index + 1) as isize) as i32 & NCBI2NA_MASK) << 4
                    | (*buffer.offset((index + 2) as isize) as i32 & NCBI2NA_MASK) << 2
                    | *buffer.offset((index + 3) as isize) as i32 & NCBI2NA_MASK) as u8;
        } else {
            *new_buffer.offset(new_index as isize) =
                ((NCBI4NA_TO_BLASTNA[*buffer.offset(index as isize) as usize] as i32 & NCBI2NA_MASK) << 6
                    | (NCBI4NA_TO_BLASTNA[*buffer.offset((index + 1) as isize) as usize] as i32
                        & NCBI2NA_MASK)
                        << 4
                    | (NCBI4NA_TO_BLASTNA[*buffer.offset((index + 2) as isize) as usize] as i32
                        & NCBI2NA_MASK)
                        << 2
                    | NCBI4NA_TO_BLASTNA[*buffer.offset((index + 3) as isize) as usize] as i32 & NCBI2NA_MASK)
                    as u8;
        }
        new_index += 1;
        index += COMPRESSION_RATIO;
    }

    /* Handle the last byte of the compressed sequence.
    Last 2 bits of the last byte tell the number of valid
    packed sequence bases in it. */
    *new_buffer.offset(new_index as isize) = (length % COMPRESSION_RATIO) as u8;

    while index < length {
        match index % COMPRESSION_RATIO {
            0 => {
                shift = 6;
            }
            1 => {
                shift = 4;
            }
            2 => {
                shift = 2;
            }
            _ => {
                abort(); /* should never happen */
            }
        }
        if encoding == eBlastEncodingNucleotide {
            *new_buffer.offset(new_index as isize) |=
                ((*buffer.offset(index as isize) as i32 & NCBI2NA_MASK) << shift) as u8;
        } else {
            *new_buffer.offset(new_index as isize) |= ((NCBI4NA_TO_BLASTNA
                [*buffer.offset(index as isize) as usize]
                as i32
                & NCBI2NA_MASK)
                << shift) as u8;
        }
        index += 1;
    }

    *packed_seq = new_buffer;

    0
}

/// @brief Calculates the length of frame for a translated protein
///
/// @param nucleotide_length Length of the nucleotide sequence translated [in]
/// @param context Index of the translated frame (values: 0 to 5, inclusive)
/// [in]
///
/// @return The requested length, or 0 if the nucleotide length is 0
pub unsafe extern "C-unwind" fn blast_get_translated_protein_length(
    nucleotide_length: usize,
    context: u32,
) -> usize {
    if nucleotide_length == 0 || nucleotide_length <= (context % CODON_LENGTH as u32) as usize {
        return 0;
    }
    (nucleotide_length - (context % CODON_LENGTH as u32) as usize) / CODON_LENGTH as usize
}

/// Initialize the mixed-frame sequence for out-of-frame gapped extension.
/// @param query_blk Sequence block containing the concatenated frames of the
///                  query. The mixed-frame sequence is saved here. [in] [out]
/// @param query_info Query information structure containing offsets into the*
///                   concatenated sequence. [in]
pub unsafe extern "C-unwind" fn blast_create_mixed_frame_dna_translation(
    query_blk: *mut BLAST_SequenceBlk,
    query_info: *const BlastQueryInfo,
) -> i16 {
    let buffer: *mut u8;
    let mut seq: *mut u8 = null_mut();
    let mut index: i32;
    let mut length: [i32; CODON_LENGTH as usize] = [0; CODON_LENGTH as usize];
    let total_length: i32 = query_info_get_seq_buf_len(query_info) as i32;

    /* Allocate 1 extra byte for a final sentinel. */
    buffer = malloc((total_length + 1) as usize).cast();
    if buffer.is_null() {
        return -1;
    }

    index = 0;
    while index <= (*query_info).last_context {
        let mut i: i32;

        if (*(*query_info).contexts.offset(index as isize)).query_length == 0 {
            /* Indicates this context is not searched. */
            index += CODON_LENGTH;
            continue;
        }

        seq = buffer.offset((*(*query_info).contexts.offset(index as isize)).query_offset as isize);

        i = 0;
        while i < CODON_LENGTH {
            *post_inc!(seq) = NULLB as u8;
            length[i as usize] = (*(*query_info).contexts.offset((index + i) as isize)).query_length;
            i += 1;
        }

        i = 0;
        loop {
            let tmp_seq: *mut u8;
            let context: i32 = i % 3;
            let offset: i32 = i / 3;
            if offset >= length[context as usize] {
                /* Once one frame is past its end, we are done */
                break;
            }
            tmp_seq = (*query_blk)
                .sequence
                .offset((*(*query_info).contexts.offset((index + context) as isize)).query_offset as isize);
            *post_inc!(seq) = *tmp_seq.offset(offset as isize);
            i += 1;
        }
        index += CODON_LENGTH;
    }
    /* Add a sentinel null byte at the end. */
    if !seq.is_null() {
        *seq = NULLB as u8;
    }

    /* The mixed-frame protein sequence buffer will be saved in
    'sequence_start' */
    (*query_blk).oof_sequence = buffer;
    (*query_blk).oof_sequence_allocated = TRUE;

    0
}

/// Gets the translation array for a given genetic code.
/// This array is optimized for the NCBI2na alphabet.
/// The reverse complement can also be spcified.
/// @param genetic_code Genetic code string in ncbistdaa encoding [in]
/// @param reverse_complement Get translation table for the reverse strand? [in]
/// @return The translation table.
pub unsafe extern "C-unwind" fn s_blast_get_translation_table(
    genetic_code: *const u8,
    reverse_complement: Boolean,
) -> *mut u8 {
    let mut index1: i16;
    let mut index2: i16;
    let mut index3: i16;
    let mut bp1: i16;
    let mut bp2: i16;
    let mut bp3: i16;
    let mut codon: i16;
    let translation: *mut u8;
    /* The next array translate between the ncbi2na rep's and
    the rep's used by the genetic_code tables.  The rep used by the
    genetic code arrays is in mapping: T=0, C=1, A=2, G=3 */
    /* A in ncbi2na */
    /* C in ncbi2na. */
    /* G in ncbi2na. */
    /* T in ncbi2na. */
    static mut mapping: [u8; 4] = [2, 1, 3, 0];

    if genetic_code.is_null() {
        return null_mut();
    }

    translation = calloc(64, size_of::<u8>()).cast();
    if translation.is_null() {
        return null_mut();
    }

    index1 = 0;
    while index1 < 4 {
        index2 = 0;
        while index2 < 4 {
            index3 = 0;
            while index3 < 4 {
                /* The reverse complement codon is saved in it's orginal
                (non-complement) form AND with the high-order bits reversed
                from the non-complement form, as this is how they appear in
                the sequence.
                */
                if reverse_complement != 0 {
                    bp1 = (3 - index1 as i32) as i16;
                    bp2 = (3 - index2 as i32) as i16;
                    bp3 = (3 - index3 as i32) as i16;
                    codon = (((mapping[bp1 as usize] as i32) << 4)
                        + ((mapping[bp2 as usize] as i32) << 2)
                        + mapping[bp3 as usize] as i32) as i16;
                    *translation
                        .offset((((index3 as i32) << 4) + ((index2 as i32) << 2) + index1 as i32) as isize) =
                        *genetic_code.offset(codon as isize);
                } else {
                    codon = (((mapping[index1 as usize] as i32) << 4)
                        + ((mapping[index2 as usize] as i32) << 2)
                        + mapping[index3 as usize] as i32) as i16;
                    *translation
                        .offset((((index1 as i32) << 4) + ((index2 as i32) << 2) + index3 as i32) as isize) =
                        *genetic_code.offset(codon as isize);
                }
                index3 += 1;
            }
            index2 += 1;
        }
        index1 += 1;
    }
    translation
}

/// Translate nucleotide into 6 frames. All frames are put into a
/// translation buffer, with sentinel NULLB bytes in between.
/// Array of offsets into the translation buffer is also returned.
/// For out-of-frame gapping option, a mixed frame sequence is created.
/// @param nucl_seq The nucleotide sequence [in]
/// @param encoding Sequence encoding: ncbi2na or ncbi4na [in]
/// @param nucl_length Length of the nucleotide sequence [in]
/// @param genetic_code The genetic code to be used for translations,
///                     in ncbistdaa encoding [in]
/// @param translation_buffer_ptr Buffer to hold the frames of the translated
///                               sequence. [out]
/// @param frame_offsets_ptr Offsets into the translation buffer for each
///                          frame. [out]
/// @param mixed_seq_ptr Pointer to buffer for the mixed frame sequence [out]
pub unsafe extern "C-unwind" fn blast_get_all_translations(
    nucl_seq: *const u8,
    encoding: EBlastEncoding,
    nucl_length: i32,
    genetic_code: *const u8,
    translation_buffer_ptr: *mut *mut u8,
    frame_offsets_ptr: *mut *mut u32,
    mixed_seq_ptr: *mut *mut u8,
) -> i16 {
    let mut translation_buffer: *mut u8;
    let mixed_seq: *mut u8;
    let mut translation_table: *mut u8 = null_mut();
    let mut translation_table_rc: *mut u8 = null_mut();
    let mut nucl_seq_rev: *mut u8 = core::ptr::null_mut();
    let mut offset: u32 = 0;
    let mut length: u32;
    let mut context: i32;
    let mut frame_offsets: *mut u32;
    let mut frame: i16;

    let buffer_length: u32 = (2 * (nucl_length + 1) + 2) as u32;

    if encoding != eBlastEncodingNcbi2na && encoding != eBlastEncodingNcbi4na {
        return -1;
    }

    translation_buffer = malloc(buffer_length as usize).cast();
    if translation_buffer.is_null() {
        return -1;
    }

    if encoding == eBlastEncodingNcbi4na {
        /* First produce the reverse strand of the nucleotide sequence */
        get_reverse_nucl_sequence(nucl_seq, nucl_length, &raw mut nucl_seq_rev);
    } else {
        translation_table = s_blast_get_translation_table(genetic_code, FALSE);
        translation_table_rc = s_blast_get_translation_table(genetic_code, TRUE);
    }

    frame_offsets = malloc((NUM_FRAMES + 1) as usize * size_of::<u32>()).cast();

    *frame_offsets.add(0) = 0;

    context = 0;
    while context < NUM_FRAMES {
        frame = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i16;
        if encoding == eBlastEncodingNcbi2na {
            if frame > 0 {
                length = blast_translate_compressed_sequence(
                    translation_table,
                    nucl_length,
                    nucl_seq,
                    frame,
                    translation_buffer.add(offset as usize),
                ) as u32;
            } else {
                length = blast_translate_compressed_sequence(
                    translation_table_rc,
                    nucl_length,
                    nucl_seq,
                    frame,
                    translation_buffer.add(offset as usize),
                ) as u32;
            }
        } else {
            length = blast_get_translation(
                nucl_seq,
                nucl_seq_rev,
                nucl_length,
                frame,
                translation_buffer.add(offset as usize),
                genetic_code,
            ) as u32;
        }

        /* Increment offset by 1 extra byte for the sentinel NULLB
        between frames. */
        offset += length + 1;
        *frame_offsets.offset((context + 1) as isize) = offset;
        context += 1;
    }

    if encoding == eBlastEncodingNcbi4na {
        sfree!(nucl_seq_rev);
    } else {
        free(translation_table.cast());
        sfree!(translation_table_rc);
    }

    /* All frames are ready. For the out-of-frame gapping option, allocate
    and fill buffer with the mixed frame sequence */
    if !mixed_seq_ptr.is_null() {
        let mut seq: *mut u8;
        let mut index: i32;
        let mut i: i32;

        mixed_seq = malloc((2 * nucl_length + 3) as usize).cast();
        *mixed_seq_ptr = mixed_seq;
        seq = mixed_seq;
        index = 0;
        while index < NUM_FRAMES {
            i = 0;
            while i <= nucl_length {
                context = i % CODON_LENGTH;
                offset = (i / CODON_LENGTH) as u32;
                *post_inc!(seq) = *translation_buffer
                    .add((*frame_offsets.offset((index + context) as isize) + offset) as usize);
                i += 1;
            }
            index += CODON_LENGTH;
        }
        *seq = NULLB as u8;
    }
    if !translation_buffer_ptr.is_null() {
        *translation_buffer_ptr = translation_buffer;
    } else {
        sfree!(translation_buffer);
    }

    if !frame_offsets_ptr.is_null() {
        *frame_offsets_ptr = frame_offsets;
    } else {
        sfree!(frame_offsets);
    }

    0
}

/// Get one frame translation - needed when only parts of subject sequences
/// are translated.
/// @param nucl_seq Pointer to start of nucleotide sequence to be translated [in]
/// @param nucl_length Length of nucleotide sequence to be translated [in]
/// @param frame What frame to translate into [in]
/// @param genetic_code What genetic code to use? [in]
/// @param translation_buffer_ptr Pointer to buffer with translated
///                               sequence [out]
/// @param protein_length Length of the translation buffer [out]
/// @param mixed_seq_ptr Pointer to buffer with mixed frame sequence, in case
///                      of out-of-frame gapping; buffer filled only if argument
///                      not NULL. [out]
pub unsafe extern "C-unwind" fn blast_get_partial_translation(
    nucl_seq: *const u8,
    nucl_length: i32,
    frame: i16,
    genetic_code: *const u8,
    translation_buffer_ptr: *mut *mut u8,
    protein_length: *mut i32,
    mixed_seq_ptr: *mut *mut u8,
) -> i32 {
    let mut translation_buffer: *mut u8;
    let mut nucl_seq_rev: *mut u8 = null_mut();
    let mut length: i32;

    if frame < 0 {
        /* First produce the reverse strand of the nucleotide sequence */
        get_reverse_nucl_sequence(nucl_seq, nucl_length, &raw mut nucl_seq_rev);
    }

    if mixed_seq_ptr.is_null() {
        translation_buffer = malloc((nucl_length / CODON_LENGTH + 2) as usize).cast();
        if translation_buffer.is_null() {
            sfree!(nucl_seq_rev);
            return -1;
        }

        length = blast_get_translation(
            nucl_seq,
            nucl_seq_rev,
            nucl_length,
            frame,
            translation_buffer,
            genetic_code,
        );
        if !protein_length.is_null() {
            *protein_length = length;
        }
    } else {
        let mut index: i16;
        let frame_sign: i16 = (if frame < 0 { -1 } else { 1 }) as i16;
        let mut offset: u32 = 0;
        let mut frame_offsets: [u32; CODON_LENGTH as usize] = [0; CODON_LENGTH as usize];
        let mut seq: *mut u8;

        translation_buffer = malloc((nucl_length + 2) as usize).cast();
        if translation_buffer.is_null() {
            sfree!(nucl_seq_rev);
            return -1;
        }

        index = 1;
        while (index as i32) <= CODON_LENGTH {
            length = blast_get_translation(
                nucl_seq,
                nucl_seq_rev,
                nucl_length,
                (frame_sign as i32 * index as i32) as i16,
                translation_buffer.add(offset as usize),
                genetic_code,
            );
            frame_offsets[(index as i32 - 1) as usize] = offset;
            offset += (length + 1) as u32;
            index += 1;
        }

        *mixed_seq_ptr = malloc((nucl_length + 2) as usize).cast();
        if !protein_length.is_null() {
            *protein_length = nucl_length;
        }
        index = 0;
        seq = *mixed_seq_ptr;
        while (index as i32) <= nucl_length {
            *seq = *translation_buffer.add(
                (frame_offsets[(index as i32 % CODON_LENGTH) as usize] + (index as i32 / CODON_LENGTH) as u32)
                    as usize,
            );
            index += 1;
            seq = seq.add(1);
        }
    }

    sfree!(nucl_seq_rev);
    if !translation_buffer_ptr.is_null() {
        *translation_buffer_ptr = translation_buffer;
    } else {
        sfree!(translation_buffer);
    }

    0
}

/// Convert translation frame or strand into a context number suitable for
/// indexing into the BlastQueryInfo::contexts array
/// @param frame Frame (allowed values: 1,2,3,-1,-2,-3, 0) [in]
/// @param program Type of BLAST program [in]
/// @return context number: 0 or 1 for nucleotide query/subjects,
/// a value between 0 and 5 (inclusive) for translated query/subjects, and 0 for
/// protein query/subjects.
pub unsafe extern "C-unwind" fn blast_frame_to_context(frame: i16, program: EBlastProgramType) -> i32 {
    if blast_query_is_translated(program) != 0 || blast_subject_is_translated(program) != 0 {
        debug_assert!(frame >= -3 && frame <= 3 && frame != 0);
        if frame > 0 {
            return frame as i32 - 1;
        } else {
            return 2 - frame as i32;
        }
    } else if blast_query_is_nucleotide(program) != 0 || blast_subject_is_nucleotide(program) != 0 {
        debug_assert!(frame == 1 || frame == -1);
        return if frame == 1 { 0 } else { 1 };
    } else {
        debug_assert!(frame == 0);
        return 0;
    }
}

/// The following binary search routine assumes that array A is filled.
pub unsafe extern "C-unwind" fn b_search_int4(n: i32, a: *mut i32, size: i32) -> i32 {
    let mut m: i32;
    let mut b: i32;
    let mut e: i32;

    b = 0;
    e = size;
    while b < e - 1 {
        m = (b + e) / 2;
        if *a.offset(m as isize) > n {
            e = m;
        } else {
            b = m;
        }
    }
    b
}

/// Free SBlastTargetTranslation
/// @param target_t object to be freed [in]
pub unsafe extern "C-unwind" fn blast_target_translation_free(
    mut target_t: *mut SBlastTargetTranslation,
) -> *mut SBlastTargetTranslation {
    if !target_t.is_null() {
        if !(*target_t).translations.is_null() {
            let mut index: i32;
            index = 0;
            while index < (*target_t).num_frames {
                sfree!(*(*target_t).translations.offset(index as isize));
                index += 1;
            }
            sfree!((*target_t).translations);
        }
        if !(*target_t).range.is_null() {
            sfree!((*target_t).range);
        }
        sfree!(target_t);
    }
    null_mut()
}

/// Sets up structure for target translation.
/// @param subject_blk Target sequence information [in]
/// @param gen_code_string Genetic code translation information [in]
/// @param program_number BLAST program [in]
/// @param is_ooframe Out-of-frame translation if true [in]
/// @param target Structure being set up. [out]
pub unsafe extern "C-unwind" fn blast_target_translation_new(
    subject_blk: *mut BLAST_SequenceBlk,
    gen_code_string: *const u8,
    program_number: EBlastProgramType,
    is_ooframe: Boolean,
    target: *mut *mut SBlastTargetTranslation,
) -> i16 {
    let retval: *mut SBlastTargetTranslation = calloc(1, size_of::<SBlastTargetTranslation>()).cast();
    (*retval).num_frames = NUM_FRAMES;
    let num_frames: i32 = (*retval).num_frames;
    *target = retval;

    (*retval).gen_code_string = gen_code_string;
    (*retval).program_number = program_number;

    /* If target is OOF do translation now, otherwise do it as needed. */
    (*retval).partial = (is_ooframe == 0) as Boolean;

    (*retval).translations = calloc(num_frames as usize, size_of::<*mut u8>()).cast();

    if (*retval).partial == 0 {
        if is_ooframe != 0 {
            blast_get_all_translations(
                (*subject_blk).sequence_start,
                eBlastEncodingNcbi4na,
                (*subject_blk).length,
                gen_code_string,
                null_mut(),
                null_mut(),
                &raw mut (*subject_blk).oof_sequence,
            );
            (*subject_blk).oof_sequence_allocated = TRUE;
        } else {
            let mut context: i32 = 0;
            let mut nucl_seq_rev: *mut u8 = null_mut();

            /* First produce the reverse strand of the nucleotide sequence */
            get_reverse_nucl_sequence(
                (*subject_blk).sequence_start,
                (*subject_blk).length,
                &raw mut nucl_seq_rev,
            );

            context = 0;
            while context < num_frames {
                let frame: i32 = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i32;
                *(*retval).translations.offset(context as isize) =
                    malloc((2 + (*subject_blk).length / 3) as usize * size_of::<u8>()).cast();
                blast_get_translation(
                    (*subject_blk).sequence_start,
                    nucl_seq_rev,
                    (*subject_blk).length,
                    frame as i16,
                    *(*retval).translations.offset(context as isize),
                    gen_code_string,
                );
                context += 1;
            }
            sfree!(nucl_seq_rev);
        }
    } else {
        (*retval).range = calloc((2 * num_frames) as usize, size_of::<i32>()).cast();
        (*retval).subject_blk = subject_blk; /* Get pointer for later translations. */
    }

    0
}

/// Get the standard amino acid probabilities. This is basically a wrapper for
/// BlastScoreBlkNew() and Blast_ResFreqStdComp() from blast_stat.c with a more
/// intention-revealing name :)
/// Caller is responsible for deallocating return value via sfree().
/// @return NULL if there is not enough memory otherwise an array of length
/// BLASTAA_SIZE, where each index corresponds to an amino acid as specified in
/// the NCBIstdaa encoding.
pub unsafe extern "C-unwind" fn blast_get_standard_aa_probabilities() -> *mut f64 {
    let mut standard_probabilities: *mut Blast_ResFreq = null_mut();
    let mut i: u32 = 0;
    let mut retval: *mut f64 = null_mut();

    /* Manually build a BlastScoreBlk, we only need a few fields populated */
    let mut sbp: BlastScoreBlk = core::mem::zeroed();
    memset((&raw mut sbp).cast(), 0, size_of::<BlastScoreBlk>());
    sbp.alphabet_code = BLASTAA_SEQ_CODE as u8;
    sbp.alphabet_size = BLASTAA_SIZE as i16;
    sbp.protein_alphabet = TRUE;

    retval = malloc(sbp.alphabet_size as usize * size_of::<f64>()).cast();
    if retval.is_null() {
        return null_mut();
    }

    standard_probabilities = blast_res_freq_new(&raw mut sbp);
    blast_res_freq_std_comp(&raw mut sbp, standard_probabilities);

    i = 0;
    while i < sbp.alphabet_size as u32 {
        *retval.add(i as usize) = *(*standard_probabilities).prob.add(i as usize);
        i += 1;
    }

    blast_res_freq_free(standard_probabilities);
    retval
}

/// Returns a copy of the input string with all its characters turned to
/// uppercase. Useful for saving score matrix names. Caller is responsible for
/// deallocating return value.
/// @param string string to copy [in]
/// @return newly allocated string in upper case or NULL if string is NULL or
/// out of memory
pub unsafe extern "C-unwind" fn blast_str_to_upper(string: *const c_char) -> *mut c_char {
    let mut retval: *mut c_char = null_mut(); /* the return value */
    let mut p: *mut c_char = null_mut(); /* auxiliary pointer */

    if string.is_null() {
        return null_mut();
    }

    retval = strdup(string);
    if retval.is_null() {
        return null_mut();
    }

    p = retval;
    while *p != NULLB {
        *p = toupper(*p as u8 as i32) as c_char;
        p = p.add(1);
    }
    retval
}

/// Get the number of contexts for a given program. This corresponds to the
/// number of translation frames or strands whenever applicable.
/// @return 0 on unsupported program, non-zero otherwise
pub unsafe extern "C-unwind" fn blast_get_number_of_contexts(p: EBlastProgramType) -> u32 {
    if blast_query_is_translated(p) != 0 {
        return NUM_FRAMES as u32;
    } else if blast_query_is_nucleotide(p) != 0 {
        return NUM_STRANDS as u32;
    } else if blast_program_is_valid(p) != 0 {
        return 1;
    } else {
        return 0;
    }
}

pub unsafe extern "C-unwind" fn s_blast_progress_new(user_data: *mut c_void) -> *mut SBlastProgress {
    let retval: *mut SBlastProgress = calloc(1, size_of::<SBlastProgress>()).cast();
    if retval.is_null() {
        return null_mut();
    }
    (*retval).user_data = user_data;
    retval
}

pub unsafe extern "C-unwind" fn s_blast_progress_free(
    mut progress_info: *mut SBlastProgress,
) -> *mut SBlastProgress {
    if progress_info.is_null() {
        return null_mut();
    }
    sfree!(progress_info);
    null_mut()
}

pub unsafe extern "C-unwind" fn s_blast_progress_reset(progress_info: *mut SBlastProgress) {
    if progress_info.is_null() {
        return;
    }
    (*progress_info).stage = ePrelimSearch;
}
