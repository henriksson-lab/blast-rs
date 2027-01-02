//! Port of `include/algo/blast/core/blast_util.h` and `src/algo/blast/core/blast_util.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_void;
use ncbi_toolkit::corelib::ncbiexpt::abort;
use crate::algo::blast::core::blast_filter::blast_mask_loc_dup;
use crate::algo::blast::core::blast_dynarray::GenCodeString;
use crate::algo::blast::core::blast_def::{BLAST_SequenceBlk, CODON_LENGTH, COMPRESSION_RATIO, ESubjectMaskingType, GENCODE_STRLEN, NUM_FRAMES, NUM_STRANDS, SBlastProgress, SBlastTargetTranslation, SSeqRange, eNone, ePrelimSearch};
use crate::algo::blast::core::blast_encoding::{AMINOACID_TO_NCBISTDAA, BLASTAA_SEQ_CODE, BLASTAA_SIZE, EBlastEncoding, NCBI4NA_TO_BLASTNA, eBlastEncodingNcbi2na, eBlastEncodingNcbi4na, eBlastEncodingNucleotide};
use crate::algo::blast::core::c_array::{CArray, CText, SeqBytes, TextRef};
use crate::algo::blast::core::blast_program::{EBlastProgramType, blast_program_is_valid, blast_query_is_nucleotide, blast_query_is_protein, blast_query_is_translated, blast_subject_is_nucleotide, blast_subject_is_translated, eBlastTypeBlastn, eBlastTypeBlastp, eBlastTypeBlastx, eBlastTypeMapping, eBlastTypePhiBlastn, eBlastTypePhiBlastp, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypeUndefined};
use crate::algo::blast::core::blast_query_info::{BlastQueryInfo, query_info_get_seq_buf_len};
use crate::algo::blast::core::blast_stat::{BlastScoreBlk, blast_res_freq_new, blast_res_freq_std_comp};
use crate::algo::blast::core::ncbi_std::{ABS, Boolean, FALSE, INT1_MAX, MIN, NULLB, TRUE};
use ncbi_toolkit::c_compat::{pre_dec, pre_inc};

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

pub fn s_seq_range_new(start: i32, stop: i32) -> SSeqRange {
    SSeqRange { left: start, right: stop }
}

pub fn s_seq_range_array_less_than_or_equal(ranges: Option<&[SSeqRange]>, target: i32) -> i32 {
    let retval: i32 = -1; /* assume failure */
    let mut m: usize;
    let mut b: usize;
    let mut e: usize;

    let Some(ranges) = ranges.filter(|ranges| !ranges.is_empty()) else {
        return retval;
    };

    b = 0;
    e = ranges.len();
    while b < e - 1 {
        m = (b + e) / 2;
        if ranges[m].left > target {
            e = m;
        } else {
            b = m;
        }
    }
    /* if the target isn't in the range at index b and there is still more
     * data, return the next element */
    if target > ranges[b].right && b < ranges.len() - 1 {
        return b as i32 + 1;
    } else {
        return b as i32;
    }
}

/// Not in the original
impl BLAST_SequenceBlk {
    /// The sequence used for the search
    ///
    /// The sequence has to have a byte for each residue: those of nucleotides from a database are packed.
    pub fn residues(&self) -> &[u8] {
        &self.sequence[..self.length.max(0) as usize]
    }

    /// `length` in a byte for each residue from `sequence_start`
    pub fn residues_from_start(&self) -> &[u8] {
        &self.sequence_start[..self.length.max(0) as usize]
    }

    /// The sequence without masks
    pub fn nomask(&self) -> &SeqBytes {
        self.unmasked.as_ref().unwrap_or(&self.sequence)
    }

    /// Changes the sequence from `sequence` on, and keeps what it was as the one without masks if `masking`
    pub fn change_sequence(&mut self, masking: bool, change: impl FnOnce(&mut [u8])) {
        if masking {
            self.unmasked = Some(self.sequence.clone());
        }
        let whole = if self.sequence_start.is_null() { &self.sequence } else { &self.sequence_start };
        let offset = whole.len() - self.sequence.len();
        let mut changed: CArray<u8> = whole[..].into();
        change(&mut changed[offset..]);
        let changed = SeqBytes::from(changed);
        if self.sequence_start.is_null() {
            self.sequence = changed;
        } else {
            self.set_start(changed, offset);
        }
    }

    /// The array becomes `sequence_start`, and the sequence begins at `offset`.
    pub fn set_start(&mut self, sequence_start: SeqBytes, offset: usize) {
        self.sequence = sequence_start.after(offset);
        self.sequence_start = sequence_start;
    }
}

/// The argument of `BlastSetUp_SeqBlkNew()`
pub enum SequenceBuffer {
    /// The first byte is a sentinel byte.
    Allocated(CArray<u8>),
    /// The sequence itself
    Lent(SeqBytes),
}

/// Allocates memory for *sequence_blk and then populates it.
/// @param buffer start of sequence [in]
/// @param length query sequence length [in]
/// @param seq_blk SequenceBlk to be allocated and filled in [out]
/// @param buffer_allocated Is the buffer allocated? If yes, 'sequence_start' is
///        the start of the sequence, otherwise it is 'sequence'. [in]
/// @deprecated Use BlastSeqBlkNew and BlastSeqBlkSet* functions instead
pub fn blast_set_up_seq_blk_new(
    buffer: SequenceBuffer,
    length: i32,
    seq_blk: &mut Option<Box<BLAST_SequenceBlk>>,
) -> i16 {
    /* Check if BLAST_SequenceBlk itself needs to be allocated here or not */
    if seq_blk.is_none() && blast_seq_blk_new(seq_blk) != 0 {
        return -1;
    }
    let Some(seq_blk) = seq_blk else { return -1 };

    match buffer {
        SequenceBuffer::Allocated(buffer) => {
            /* The first byte is a sentinel byte. */
            seq_blk.set_start(buffer.into(), 1);
        }
        SequenceBuffer::Lent(buffer) => {
            seq_blk.sequence = buffer;
            seq_blk.sequence_start = SeqBytes::default();
        }
    }

    seq_blk.unmasked = None;

    seq_blk.length = length;
    seq_blk.bases_offset = 0;

    0
}

/// Allocates a new sequence block structure.
/// @param retval Pointer to where the sequence block structure will be
/// allocated [out]
pub extern "C-unwind" fn blast_seq_blk_new(retval: &mut Option<Box<BLAST_SequenceBlk>>) -> i16 {
    *retval = Some(Box::default());

    0
}

/// Stores the sequence in the sequence block structure.
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param sequence Actual sequence buffer. The first byte must be a sentinel
/// byte [in]
/// @param seqlen Length of the sequence buffer above [in]
pub extern "C-unwind" fn blast_seq_blk_set_sequence(
    seq_blk: &mut BLAST_SequenceBlk,
    sequence: CArray<u8>,
    seqlen: i32,
) -> i16 {
    seq_blk.set_start(sequence.into(), 1);
    seq_blk.unmasked = None;
    seq_blk.length = seqlen;
    seq_blk.oof_sequence = SeqBytes::default();

    0
}

/// Stores the compressed nucleotide sequence in the sequence block structure
/// for the subject sequence when BLASTing 2 sequences. This sequence should be
/// encoded in eBlastEncodingNcbi2na and NOT have sentinel bytes (as this
/// encoding doesn't allow them).
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param sequence Actual sequence buffer. [in]
pub extern "C-unwind" fn blast_seq_blk_set_compressed_sequence(
    seq_blk: &mut BLAST_SequenceBlk,
    sequence: CArray<u8>,
) -> i16 {
    seq_blk.sequence = sequence.into();
    seq_blk.oof_sequence = SeqBytes::default();

    0
}

/// Sets the seq_range and related fields appropriately in the
/// BLAST_SequenceBlk structure
/// @param seq_blk The sequence block structure to modify [in/out]
/// @param seq_ranges sequence ranges to copy, with a place for one more [in]
/// @param mask_type either kSoftDBMask or kHardDBMask [in]
pub fn blast_seq_blk_set_seq_ranges(
    seq_blk: &mut BLAST_SequenceBlk,
    seq_ranges: Option<&[SSeqRange]>,
    mask_type: ESubjectMaskingType,
) -> i16 {
    let Some(seq_ranges) = seq_ranges else {
        return -1;
    };

    debug_assert!(!seq_ranges.is_empty());

    seq_blk.seq_ranges.clear();
    seq_blk.seq_ranges.extend_from_slice(seq_ranges);

    // Fill out the boundary of the sequence to compliment the masks
    seq_blk.seq_ranges[0].left = 0;
    seq_blk.seq_ranges[seq_ranges.len() - 1].right = seq_blk.length;
    seq_blk.mask_type = mask_type;
    0
}

/// Deallocate memory only for the sequence in the sequence block
pub extern "C-unwind" fn blast_sequence_blk_clean(seq_blk: &mut BLAST_SequenceBlk) {
    seq_blk.sequence = SeqBytes::default();
    seq_blk.sequence_start = SeqBytes::default();
    seq_blk.oof_sequence = SeqBytes::default();
    seq_blk.unmasked = None;
    seq_blk.seq_ranges.clear();
}

/// Copies contents of the source sequence block without copying sequence
/// buffers, which both share then.
/// @param copy New sequence block [out]
/// @param src Input sequence block [in]
pub fn blast_sequence_blk_copy(copy: &mut Option<Box<BLAST_SequenceBlk>>, src: &BLAST_SequenceBlk) {
    **copy.get_or_insert_default() = BLAST_SequenceBlk {
        sequence: src.sequence.clone(),
        sequence_start: src.sequence_start.clone(),
        length: src.length,
        frame: src.frame,
        subject_strand: src.subject_strand,
        oid: src.oid,
        unmasked: src.unmasked.clone(),
        oof_sequence: src.oof_sequence.clone(),
        compressed_nuc_seq: src.compressed_nuc_seq.clone(),
        lcase_mask: src.lcase_mask.as_deref().and_then(|mask| blast_mask_loc_dup(Some(mask))),
        chunk: src.chunk,
        gen_code_string: src.gen_code_string,
        seq_ranges: src.seq_ranges.clone(),
        mask_type: src.mask_type,
        bases_offset: src.bases_offset,
    };
}

/// Set number for a given program type.  Return is zero on success.
/// @param program string name of program [in]
/// @param number Enumerated value of program [out]
pub extern "C-unwind" fn blast_program2_number(program: Option<TextRef>, number: &mut EBlastProgramType) -> i16 {
    *number = eBlastTypeUndefined;
    let Some(program) = program else {
        return 1;
    };

    *number = match &program.get().to_bytes().to_ascii_lowercase()[..] {
        b"blastn" => eBlastTypeBlastn,
        b"blastp" => eBlastTypeBlastp,
        b"blastx" => eBlastTypeBlastx,
        b"tblastn" => eBlastTypeTblastn,
        b"tblastx" => eBlastTypeTblastx,
        b"rpsblast" => eBlastTypeRpsBlast,
        b"rpstblastn" => eBlastTypeRpsTblastn,
        b"psiblast" => eBlastTypePsiBlast,
        b"psitblastn" => eBlastTypePsiTblastn,
        b"phiblastn" => eBlastTypePhiBlastn,
        b"phiblastp" => eBlastTypePhiBlastp,
        b"mapper" => eBlastTypeMapping,
        _ => eBlastTypeUndefined,
    };

    0
}

/// Return string name for program given a number.  Return is zero on success.
/// @param number Enumerated value of program [in]
/// @param program string name of program [out]
pub extern "C-unwind" fn blast_number2_program(number: EBlastProgramType, program: Option<&mut Option<CText>>) -> i16 {
    let Some(program) = program else {
        return 1;
    };

    let name = match number {
        eBlastTypeBlastn => c"blastn",
        eBlastTypeBlastp => c"blastp",
        eBlastTypeBlastx => c"blastx",
        eBlastTypeTblastn => c"tblastn",
        eBlastTypeTblastx => c"tblastx",
        eBlastTypeRpsBlast => c"rpsblast",
        eBlastTypeRpsTblastn => c"rpstblastn",
        eBlastTypePsiBlast => c"psiblast",
        eBlastTypePsiTblastn => c"psitblastn",
        eBlastTypePhiBlastn => c"phiblastn",
        eBlastTypePhiBlastp => c"phiblastp",
        eBlastTypeMapping => c"mapper",
        _ => c"unknown",
    };
    *program = Some(name.into());

    0
}

/// Translate 3 nucleotides into an amino acid
/// MUST have 'X' as unknown amino acid
/// @param codon 3 values in ncbi4na code
/// @param codes Geneic code string to use (must be in ncbistdaa encoding!)
/// @return Amino acid in ncbistdaa
pub fn s_codon_to_aa(codon: &[u8; CODON_LENGTH as usize], codes: &[u8; GENCODE_STRLEN as usize]) -> u8 {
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
    const mapping: [u8; 4] = [8, 2, 1, 4]; /* G */

    /* Arithmetic should be faster than conditionals (i.e. with &&s.)
    The OR cannot result in anything larger than 15 unless it is a
    FENCE_SENTRY byte or an error, but I poll the individual bytes
    just in case. */
    if codon[0] | codon[1] | codon[2] > 15 {
        if codon[0] as i32 == FENCE_SENTRY
            || codon[1] as i32 == FENCE_SENTRY
            || codon[2] as i32 == FENCE_SENTRY
        {
            return FENCE_SENTRY as u8;
        }
    }

    i = 0;
    while i < 4 {
        if codon[0] & mapping[i as usize] != 0 {
            index0 = i * 16;
            j = 0;
            while j < 4 {
                if codon[1] & mapping[j as usize] != 0 {
                    index1 = index0 + j * 4;
                    k = 0;
                    while k < 4 {
                        if codon[2] & mapping[k as usize] != 0 {
                            index2 = index1 + k;
                            taa = codes[index2 as usize];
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
pub fn blast_get_translation(
    query_seq: &[u8],
    query_seq_rev: &[u8],
    nt_length: i32,
    frame: i16,
    prot_seq: &mut [u8],
    genetic_code: &[u8; GENCODE_STRLEN as usize],
) -> i32 {
    let mut index_prot: usize;
    let mut residue: u8;
    let nucl_seq: &[u8];

    nucl_seq = if frame >= 0 { query_seq } else { &query_seq_rev[1..] };

    /* The first character in the protein is the NULLB sentinel. */
    prot_seq[0] = NULLB as u8;
    index_prot = 1;
    let used = &nucl_seq[..nt_length.max(0) as usize];
    let (codons, _) = used.get((ABS(frame as i32) - 1) as usize..).unwrap_or_default().as_chunks();
    for codon in codons {
        residue = s_codon_to_aa(codon, genetic_code);
        if residue <= 250 || residue as i32 == FENCE_SENTRY {
            prot_seq[index_prot] = residue;
            index_prot += 1;
        }
    }
    prot_seq[index_prot] = NULLB as u8;

    index_prot as i32 - 1
}

/// Adds a specialized representation of sequence data to a sequence
/// block. In the specialized representation, the byte at offset i
/// packs together nucleotide bases i to i+3
/// @param seq_blk structure containing sequence data. Data is assumed
///          to be in blastna format [in][out]
pub fn blast_compress_blastna_sequence(seq_blk: &mut BLAST_SequenceBlk) -> i16 {
    let len = seq_blk.length.max(0) as usize;
    let old_seq: &[u8] = seq_blk.residues();
    /* the sequence begins at the fourth byte */
    let mut new_seq: CArray<u8> = CArray::with_defaults(len.max(3) + 3);
    let mut curr_letter: i32 = 0;

    /* the first 3 bytes behind new_seq contain right-justified
    versions of the first 3 (or less) bases */
    /* offset i into new_seq points to bases i to i+3
    packed together into one byte */
    let max_start = MIN(3, len);
    for (i, &base) in old_seq.iter().enumerate() {
        curr_letter = curr_letter << 2 | (base & 3) as i32;
        new_seq[3 + i - max_start] = curr_letter as u8;
    }

    /* the last 3 bytes contain left-justified versions of
    the last 3 (or less) bases */
    for i in 0..max_start {
        curr_letter <<= 2;
        new_seq[3 + len - (max_start - i)] = curr_letter as u8;
    }
    seq_blk.compressed_nuc_seq = SeqBytes::from(new_seq).after(3);

    0
}

/// Translate a compressed nucleotide sequence without ambiguity codes.
pub fn blast_translate_compressed_sequence(
    translation: &[u8; 64],
    length: i32,
    nt_sequence: Option<&[u8]>,
    frame: i16,
    protein: &mut [u8],
) -> i32 {
    let mut state: i32;
    let total_remainder: i16;
    let prot_length: i32;
    let mut byte_value: i32;
    let mut codon: i32 = -1;
    let last_remainder: u8;
    let last_byte: u8;
    let remainder: u8;
    let nt_seq_end: *const u8;
    let nt_seq_start: *const u8;
    let prot_seq_start: *mut u8;
    let mut byte_value1: i32;
    let mut byte_value2: i32;
    let mut byte_value3: i32;
    let mut byte_value4: i32;
    let mut byte_value5: i32;

    prot_length = 0;
    let Some(nt_sequence) = nt_sequence else { return prot_length };
    if length - ABS(frame as i32) + 1 < CODON_LENGTH {
        return prot_length;
    }

    /* SAFETY: it reads the bytes with the bases, and the one before them from a sequence of 3 bases, which then gets one residue too many.
    With the sentinels there is room for what it writes. */
    assert!(nt_sequence.len() >= (length as usize).div_ceil(4) && protein.len() >= ((length - ABS(frame as i32) + 1) / CODON_LENGTH + 2 + (length < 4) as i32) as usize);
    let mut few = [0; 2];
    let mut nt_seq: *const u8 = if length < 4 {
        few[1] = nt_sequence[0];
        few.as_ptr().wrapping_add(1)
    } else {
        nt_sequence.as_ptr()
    };
    let mut prot_seq: *mut u8 = protein.as_mut_ptr();
    unsafe {

    *prot_seq = NULLB as u8;
    prot_seq = prot_seq.add(1);

    /* record to determine protein length. */
    prot_seq_start = prot_seq;

    remainder = (length % 4) as u8;

    if frame > 0 {
        nt_seq_end = nt_seq.offset((length / 4) as isize).sub(1);
        last_remainder = ((4 * (length / 4) - frame as i32 + 1) % CODON_LENGTH) as u8;
        total_remainder = (last_remainder as i32 + remainder as i32) as i16;

        state = frame as i32 - 1;
        byte_value = *nt_seq as i32;

        /* If there's lots to do, advance to state 0, then enter fast loop */
        while nt_seq < nt_seq_end {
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
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                }
                if case <= 1 {
                    /* do state = 3 now, break is NOT missing. */
                    codon = (byte_value & 3) << 4;
                    nt_seq = nt_seq.add(1);
                    byte_value = *nt_seq as i32;
                    codon += byte_value >> 4;
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    if nt_seq >= nt_seq_end {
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
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    if nt_seq >= nt_seq_end {
                        state = 1;
                        break 'sw2;
                    }
                }
                if case <= 3 {
                    /* Go on to state = 1 if not at end. */
                    codon = byte_value & 63;
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    nt_seq = nt_seq.add(1);
                    byte_value = *nt_seq as i32;
                    state = 0;
                }
            } /* end switch */
            /* switch ends at state 0, except when at end */
            /**/
            /* optimized loop: start in state 0. continue til near end */
            while nt_seq < nt_seq_end.sub(10) {
                byte_value1 = *pre_inc!(nt_seq) as i32;
                byte_value2 = *pre_inc!(nt_seq) as i32;
                byte_value3 = *pre_inc!(nt_seq) as i32;
                /* case 0: */
                codon = byte_value >> 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);

                /* case 3: */
                codon = (byte_value & 3) << 4;
                codon += byte_value1 >> 4;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);

                byte_value4 = *pre_inc!(nt_seq) as i32;
                /* case 2: */
                codon = (byte_value1 & 15) << 2;

                codon += byte_value2 >> 6;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                /* case 1: */
                codon = byte_value2 & 63;
                byte_value5 = *pre_inc!(nt_seq) as i32;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);

                /* case 0: */
                codon = byte_value3 >> 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                /* case 3: */
                byte_value = *pre_inc!(nt_seq) as i32;
                codon = (byte_value3 & 3) << 4;
                codon += byte_value4 >> 4;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                /* case 2: */
                codon = (byte_value4 & 15) << 2;
                codon += byte_value5 >> 6;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                /* case 1: */
                codon = byte_value5 & 63;
                *prot_seq = translation[(codon & 63) as usize];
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
            *prot_seq = translation[(codon & 63) as usize];
            prot_seq = prot_seq.add(1);
        } else if state == 0 {
            /* This one doesn't get done above. */
            byte_value = *nt_seq as i32;
            codon = byte_value >> 2;
            state = 3;
            *prot_seq = translation[(codon & 63) as usize];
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
            *prot_seq = translation[(codon & 63) as usize];
            prot_seq = prot_seq.add(1);
        }
    } else {
        nt_seq_start = nt_seq;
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
            *prot_seq = translation[(codon & 63) as usize];
            prot_seq = prot_seq.add(1);
        } else {
            state = 3 + (remainder as i32 + frame as i32 + 1);
            nt_seq = nt_seq.sub(1);
        }

        byte_value = *nt_seq as i32;

        /* If there's lots to do, advance to state 3, then enter fast loop */
        while nt_seq > nt_seq_start {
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
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                }
                if case <= 1 {
                    /* do state = 0 now, break is NOT missing. */
                    codon = byte_value >> 6;
                    nt_seq = nt_seq.sub(1);
                    byte_value = *nt_seq as i32;
                    codon += (byte_value & 15) << 2;
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    if nt_seq <= nt_seq_start {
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
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    if nt_seq <= nt_seq_start {
                        state = 2;
                        break 'sw5;
                    }
                }
                if case <= 3 {
                    /* Go on to state = 2 if not at end. */
                    codon = byte_value >> 2;
                    *prot_seq = translation[(codon & 63) as usize];
                    prot_seq = prot_seq.add(1);
                    nt_seq = nt_seq.sub(1);
                    byte_value = *nt_seq as i32;
                    state = 3;
                }
            } /* end switch */
            /* switch ends at state 3, except when at end */
            /**/
            /* optimized area: start in state 0. continue til near end */
            while nt_seq > nt_seq_start.add(10) {
                byte_value1 = *pre_dec!(nt_seq) as i32;
                byte_value2 = *pre_dec!(nt_seq) as i32;
                byte_value3 = *pre_dec!(nt_seq) as i32;

                codon = byte_value & 63;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                codon = byte_value >> 6;
                codon += (byte_value1 & 15) << 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                byte_value4 = *pre_dec!(nt_seq) as i32;
                codon = byte_value1 >> 4;
                codon += (byte_value2 & 3) << 4;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                codon = byte_value2 >> 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                byte_value5 = *pre_dec!(nt_seq) as i32;

                codon = byte_value3 & 63;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                byte_value = *pre_dec!(nt_seq) as i32;
                codon = byte_value3 >> 6;
                codon += (byte_value4 & 15) << 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                codon = byte_value4 >> 4;
                codon += (byte_value5 & 3) << 4;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
                codon = byte_value5 >> 2;
                *prot_seq = translation[(codon & 63) as usize];
                prot_seq = prot_seq.add(1);
            } /* end optimized while */
            /**/
        } /* end while */

        byte_value = *nt_seq as i32;
        if state == 3 {
            codon = byte_value & 63;
            *prot_seq = translation[(codon & 63) as usize];
            prot_seq = prot_seq.add(1);
        } else if state == 2 {
            codon = byte_value >> 2;
            *prot_seq = translation[(codon & 63) as usize];
            prot_seq = prot_seq.add(1);
        }
    }

    *prot_seq = NULLB as u8;

    prot_seq.offset_from(prot_seq_start) as i32
    }
}

/// Reverse a nucleotide sequence in the ncbi4na encoding
pub fn get_reverse_nucl_sequence(sequence: &[u8]) -> Vec<u8> {
    /* Conversion table from forward to reverse strand residue in the blastna
    encoding */
    let conversion_table: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

    let length = sequence.len();
    let mut rev_sequence = vec![NULLB as u8; length + 2];

    for (reverse, &residue) in rev_sequence[1..=length].iter_mut().rev().zip(sequence) {
        *reverse = if residue as i32 == FENCE_SENTRY { FENCE_SENTRY as u8 } else { conversion_table[residue as usize] };
    }

    rev_sequence
}

/// This function translates the context number of a context into the frame of
/// the sequence.
/// @param prog_number Integer corresponding to the BLAST program
/// @param context_number Context number
/// @return Sequence frame: -1,1 for nucleotides, -3,-2,-1,1,2,3 for
/// translations, 0 for proteins and INT1_MAX in case of unsupported program
pub extern "C-unwind" fn blast_context_to_frame(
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
pub fn blast_pack_dna(buffer: &[u8], encoding: EBlastEncoding) -> CArray<u8> {
    let length = buffer.len();
    let new_length = length / COMPRESSION_RATIO as usize + 1;
    let mut new_buffer = CArray::with_defaults(new_length);
    let base = |index: usize| {
        let residue = if encoding == eBlastEncodingNucleotide {
            buffer[index]
        } else {
            NCBI4NA_TO_BLASTNA[buffer[index] as usize]
        };
        residue & NCBI2NA_MASK as u8
    };

    let mut index = 0;
    for packed in &mut new_buffer[..new_length - 1] {
        *packed = base(index) << 6 | base(index + 1) << 4 | base(index + 2) << 2 | base(index + 3);
        index += COMPRESSION_RATIO as usize;
    }

    /* Handle the last byte of the compressed sequence.
    Last 2 bits of the last byte tell the number of valid
    packed sequence bases in it. */
    let last = &mut new_buffer[new_length - 1];
    *last = (length % COMPRESSION_RATIO as usize) as u8;

    while index < length {
        let shift = match index % COMPRESSION_RATIO as usize {
            0 => 6,
            1 => 4,
            2 => 2,
            _ => abort(), /* should never happen */
        }; /* bit shift to pack bases */
        *last |= base(index) << shift;
        index += 1;
    }

    new_buffer
}

/// @brief Calculates the length of frame for a translated protein
///
/// @param nucleotide_length Length of the nucleotide sequence translated [in]
/// @param context Index of the translated frame (values: 0 to 5, inclusive)
/// [in]
///
/// @return The requested length, or 0 if the nucleotide length is 0
pub extern "C-unwind" fn blast_get_translated_protein_length(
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
pub fn blast_create_mixed_frame_dna_translation(
    query_blk: &mut BLAST_SequenceBlk,
    query_info: &BlastQueryInfo,
) -> i16 {
    /* where in the buffer */
    let mut seq: usize = 0;
    let mut index: i32;
    let mut length: [i32; CODON_LENGTH as usize] = [0; CODON_LENGTH as usize];
    let total_length: i32 = query_info_get_seq_buf_len(query_info) as i32;

    /* Allocate 1 extra byte for a final sentinel. */
    let mut buffer: CArray<u8> = CArray::with_defaults((total_length + 1) as usize);

    index = 0;
    while index <= query_info.last_context() {
        let mut i: i32;

        if query_info.contexts()[index as usize].query_length == 0 {
            /* Indicates this context is not searched. */
            index += CODON_LENGTH;
            continue;
        }

        seq = query_info.contexts()[index as usize].query_offset as usize;

        i = 0;
        while i < CODON_LENGTH {
            buffer[seq] = NULLB as u8;
            seq += 1;
            length[i as usize] = query_info.contexts()[(index + i) as usize].query_length;
            i += 1;
        }

        i = 0;
        loop {
            let context: i32 = i % 3;
            let offset: i32 = i / 3;
            if offset >= length[context as usize] {
                /* Once one frame is past its end, we are done */
                break;
            }
            buffer[seq] = query_blk.sequence[(query_info.contexts()[(index + context) as usize].query_offset + offset) as usize];
            seq += 1;
            i += 1;
        }
        index += CODON_LENGTH;
    }
    /* Add a sentinel null byte at the end. */
    if seq != 0 {
        buffer[seq] = NULLB as u8;
    }

    /* The mixed-frame protein sequence buffer will be saved in
    'sequence_start' */
    query_blk.oof_sequence = buffer.into();

    0
}

/// Gets the translation array for a given genetic code.
/// This array is optimized for the NCBI2na alphabet.
/// The reverse complement can also be spcified.
/// @param genetic_code Genetic code string in ncbistdaa encoding [in]
/// @param reverse_complement Get translation table for the reverse strand? [in]
/// @return The translation table.
pub fn s_blast_get_translation_table(genetic_code: &[u8], reverse_complement: Boolean) -> [u8; 64] {
    let mut translation = [0u8; 64];
    /* The next array translate between the ncbi2na rep's and
    the rep's used by the genetic_code tables.  The rep used by the
    genetic code arrays is in mapping: T=0, C=1, A=2, G=3 */
    /* A in ncbi2na */
    /* C in ncbi2na. */
    /* G in ncbi2na. */
    /* T in ncbi2na. */
    const mapping: [u8; 4] = [2, 1, 3, 0];

    for index1 in 0..4 {
        for index2 in 0..4 {
            for index3 in 0..4 {
                /* The reverse complement codon is saved in it's orginal
                (non-complement) form AND with the high-order bits reversed
                from the non-complement form, as this is how they appear in
                the sequence.
                */
                if reverse_complement != 0 {
                    let (bp1, bp2, bp3) = (3 - index1, 3 - index2, 3 - index3);
                    let codon = (mapping[bp1] << 4) + (mapping[bp2] << 2) + mapping[bp3];
                    translation[(index3 << 4) + (index2 << 2) + index1] = genetic_code[codon as usize];
                } else {
                    let codon = (mapping[index1] << 4) + (mapping[index2] << 2) + mapping[index3];
                    translation[(index1 << 4) + (index2 << 2) + index3] = genetic_code[codon as usize];
                }
            }
        }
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
pub fn blast_get_all_translations(
    nucl_seq: &[u8],
    encoding: EBlastEncoding,
    nucl_length: i32,
    genetic_code: &[u8; GENCODE_STRLEN as usize],
    translation_buffer_ptr: Option<&mut Option<CArray<u8>>>,
    frame_offsets_ptr: Option<&mut Option<CArray<u32>>>,
    mixed_seq_ptr: Option<&mut Option<CArray<u8>>>,
) -> i16 {
    let mut translation_table = [0; 64];
    let mut translation_table_rc = [0; 64];
    let mut nucl_seq_rev: Vec<u8> = vec![];
    let mut offset: u32 = 0;
    let mut length: u32;
    let mut context: i32;
    let mut frame: i16;

    let buffer_length: u32 = (2 * (nucl_length + 1) + 2) as u32;

    if encoding != eBlastEncodingNcbi2na && encoding != eBlastEncodingNcbi4na {
        return -1;
    }

    let mut translation_buffer: CArray<u8> = CArray::with_defaults(buffer_length as usize);

    if encoding == eBlastEncodingNcbi4na {
        /* First produce the reverse strand of the nucleotide sequence */
        nucl_seq_rev = get_reverse_nucl_sequence(&nucl_seq[..nucl_length as usize]);
    } else {
        translation_table = s_blast_get_translation_table(genetic_code, FALSE);
        translation_table_rc = s_blast_get_translation_table(genetic_code, TRUE);
    }

    let mut frame_offsets: CArray<u32> = CArray::with_defaults((NUM_FRAMES + 1) as usize);

    context = 0;
    while context < NUM_FRAMES {
        frame = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i16;
        if encoding == eBlastEncodingNcbi2na {
            if frame > 0 {
                length = blast_translate_compressed_sequence(
                    &translation_table,
                    nucl_length,
                    Some(nucl_seq),
                    frame,
                    &mut translation_buffer[offset as usize..],
                ) as u32;
            } else {
                length = blast_translate_compressed_sequence(
                    &translation_table_rc,
                    nucl_length,
                    Some(nucl_seq),
                    frame,
                    &mut translation_buffer[offset as usize..],
                ) as u32;
            }
        } else {
            length = blast_get_translation(
                nucl_seq,
                &nucl_seq_rev,
                nucl_length,
                frame,
                &mut translation_buffer[offset as usize..],
                genetic_code,
            ) as u32;
        }

        /* Increment offset by 1 extra byte for the sentinel NULLB
        between frames. */
        offset += length + 1;
        frame_offsets[(context + 1) as usize] = offset;
        context += 1;
    }

    /* All frames are ready. For the out-of-frame gapping option, allocate
    and fill buffer with the mixed frame sequence */
    if let Some(mixed_seq_ptr) = mixed_seq_ptr {
        /* where in it */
        let mut seq: usize = 0;
        let mut index: i32;
        let mut i: i32;

        let mixed_seq = mixed_seq_ptr.insert(CArray::with_defaults((2 * nucl_length + 3) as usize));
        index = 0;
        while index < NUM_FRAMES {
            i = 0;
            while i <= nucl_length {
                context = i % CODON_LENGTH;
                offset = (i / CODON_LENGTH) as u32;
                mixed_seq[seq] = translation_buffer[(frame_offsets[(index + context) as usize] + offset) as usize];
                seq += 1;
                i += 1;
            }
            index += CODON_LENGTH;
        }
        mixed_seq[seq] = NULLB as u8;
    }
    if let Some(out) = translation_buffer_ptr {
        *out = Some(translation_buffer);
    }

    if let Some(out) = frame_offsets_ptr {
        *out = Some(frame_offsets);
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
pub fn blast_get_partial_translation(
    nucl_seq: &[u8],
    nucl_length: i32,
    frame: i16,
    genetic_code: &[u8; GENCODE_STRLEN as usize],
    translation_buffer_ptr: Option<&mut Option<CArray<u8>>>,
    protein_length: Option<&mut i32>,
    mixed_seq_ptr: Option<&mut Option<CArray<u8>>>,
) -> i32 {
    let mut translation_buffer: CArray<u8>;
    let mut nucl_seq_rev: Vec<u8> = vec![];
    let mut length: i32;

    if frame < 0 {
        /* First produce the reverse strand of the nucleotide sequence */
        nucl_seq_rev = get_reverse_nucl_sequence(&nucl_seq[..nucl_length as usize]);
    }

    if let Some(mixed_seq_ptr) = mixed_seq_ptr {
        let mut index: i16;
        let frame_sign: i16 = (if frame < 0 { -1 } else { 1 }) as i16;
        let mut offset: u32 = 0;
        let mut frame_offsets: [u32; CODON_LENGTH as usize] = [0; CODON_LENGTH as usize];

        translation_buffer = CArray::with_defaults((nucl_length + 2) as usize);

        index = 1;
        while (index as i32) <= CODON_LENGTH {
            length = blast_get_translation(
                nucl_seq,
                &nucl_seq_rev,
                nucl_length,
                (frame_sign as i32 * index as i32) as i16,
                &mut translation_buffer[offset as usize..],
                genetic_code,
            );
            frame_offsets[(index as i32 - 1) as usize] = offset;
            offset += (length + 1) as u32;
            index += 1;
        }

        let mixed_seq = mixed_seq_ptr.insert(CArray::with_defaults((nucl_length + 2) as usize));
        if let Some(protein_length) = protein_length {
            *protein_length = nucl_length;
        }
        for (index, residue) in mixed_seq[..=nucl_length as usize].iter_mut().enumerate() {
            *residue = translation_buffer[frame_offsets[index % CODON_LENGTH as usize] as usize + index / CODON_LENGTH as usize];
        }
    } else {
        translation_buffer = CArray::with_defaults((nucl_length / CODON_LENGTH + 2) as usize);

        length = blast_get_translation(
            nucl_seq,
            &nucl_seq_rev,
            nucl_length,
            frame,
            &mut translation_buffer,
            genetic_code,
        );
        if let Some(protein_length) = protein_length {
            *protein_length = length;
        }
    }

    if let Some(out) = translation_buffer_ptr {
        *out = Some(translation_buffer);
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
pub extern "C-unwind" fn blast_frame_to_context(frame: i16, program: EBlastProgramType) -> i32 {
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
pub fn b_search_int4(n: i32, a: &[i32]) -> i32 {
    let mut m: usize;
    let mut b: usize;
    let mut e: usize;

    b = 0;
    e = a.len();
    while b + 1 < e {
        m = (b + e) / 2;
        if a[m] > n {
            e = m;
        } else {
            b = m;
        }
    }
    b as i32
}

/// Sets up structure for target translation.
/// @param subject_blk Target sequence information [in]
/// @param gen_code_string Genetic code translation information [in]
/// @param program_number BLAST program [in]
/// @param is_ooframe Out-of-frame translation if true [in]
/// @param target Structure being set up. [out]
pub fn blast_target_translation_new(
    subject_blk: &mut BLAST_SequenceBlk,
    gen_code_string: GenCodeString,
    program_number: EBlastProgramType,
    is_ooframe: Boolean,
    target: &mut Option<Box<SBlastTargetTranslation>>,
) -> i16 {
    let num_frames: i32 = NUM_FRAMES;
    let retval = target.insert(Box::new(SBlastTargetTranslation {
        program_number,
        gen_code_string,
        translations: CArray::with_defaults(num_frames as usize),
        /* If target is OOF do translation now, otherwise do it as needed. */
        partial: (is_ooframe == 0) as Boolean,
        num_frames,
        range: None,
        sequence: SeqBytes::default(),
        subject_length: 0,
    }));

    if retval.partial == 0 {
        if is_ooframe != 0 {
            let mut oof_sequence = None;
            blast_get_all_translations(
                &subject_blk.sequence_start,
                eBlastEncodingNcbi4na,
                subject_blk.length,
                gen_code_string,
                None,
                None,
                Some(&mut oof_sequence),
            );
            if let Some(oof_sequence) = oof_sequence {
                subject_blk.oof_sequence = oof_sequence.into();
            }
        } else {
            /* First produce the reverse strand of the nucleotide sequence */
            let nucl_seq_rev = get_reverse_nucl_sequence(subject_blk.residues_from_start());

            for context in 0..num_frames {
                let frame: i32 = blast_context_to_frame(eBlastTypeBlastx, context as u32) as i32;
                let translation = retval.translations[context as usize]
                    .insert(CArray::with_defaults((2 + subject_blk.length / 3) as usize));
                blast_get_translation(
                    &subject_blk.sequence_start,
                    &nucl_seq_rev,
                    subject_blk.length,
                    frame as i16,
                    translation,
                    gen_code_string,
                );
            }
        }
    } else {
        retval.range = Some(CArray::with_defaults((2 * num_frames) as usize));
        /* Get them for later translations. */
        retval.sequence = subject_blk.sequence.clone();
        retval.subject_length = subject_blk.length;
    }

    0
}

/// Get the standard amino acid probabilities. This is basically a wrapper for
/// BlastScoreBlkNew() and Blast_ResFreqStdComp() from blast_stat.c with a more
/// intention-revealing name :)
/// @return an array of length
/// BLASTAA_SIZE, where each index corresponds to an amino acid as specified in
/// the NCBIstdaa encoding.
pub fn blast_get_standard_aa_probabilities() -> [f64; BLASTAA_SIZE as usize] {
    // Safety: the functions only need the members that are set here
    unsafe {
        /* Manually build a BlastScoreBlk, we only need a few fields populated */
        let mut sbp: BlastScoreBlk = core::mem::zeroed();
        sbp.alphabet_code = BLASTAA_SEQ_CODE as u8;
        sbp.alphabet_size = BLASTAA_SIZE as i16;
        sbp.protein_alphabet = TRUE;

        let mut standard_probabilities = blast_res_freq_new(&sbp);
        blast_res_freq_std_comp(&sbp, &mut standard_probabilities);

        core::array::from_fn(|i| standard_probabilities.prob0[i])
    }
}

/// Returns a copy of the input string with all its characters turned to
/// uppercase. Useful for saving score matrix names. Caller is responsible for
/// deallocating return value.
/// @param string string to copy [in]
/// @return newly allocated string in upper case or NULL if string is NULL or
/// out of memory
pub extern "C-unwind" fn blast_str_to_upper(string: Option<TextRef>) -> Option<CText> {
    string.map(|s| s.get().to_bytes().to_ascii_uppercase()[..].into())
}

/// Get the number of contexts for a given program. This corresponds to the
/// number of translation frames or strands whenever applicable.
/// @return 0 on unsupported program, non-zero otherwise
pub extern "C-unwind" fn blast_get_number_of_contexts(p: EBlastProgramType) -> u32 {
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

pub extern "C-unwind" fn s_blast_progress_new(user_data: *mut c_void) -> Box<SBlastProgress> {
    Box::new(SBlastProgress { stage: eNone, user_data })
}

pub extern "C-unwind" fn s_blast_progress_reset(progress_info: Option<&mut SBlastProgress>) {
    if let Some(progress_info) = progress_info {
        progress_info.stage = ePrelimSearch;
    }
}
