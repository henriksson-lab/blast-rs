//! Port of `include/algo/blast/core/blast_encoding.h` and `src/algo/blast/core/blast_encoding.c` (NCBI BLAST+ 2.17.0).

use core::ffi::c_char;
use crate::algo::blast::core::ncbi_std::NULLB;

// ===== include/algo/blast/core/blast_encoding.h =====

/// Different types of sequence encodings for sequence retrieval from the
/// BLAST database
pub type EBlastEncoding = u32;
/// NCBIstdaa
pub const eBlastEncodingProtein: EBlastEncoding = 0;
/// Special encoding for preliminary
/// stage of BLAST: permutation of NCBI4na.
/// A.k.a.: BLASTNA encoding
pub const eBlastEncodingNucleotide: EBlastEncoding = 1;
/// NCBI4na
pub const eBlastEncodingNcbi4na: EBlastEncoding = 2;
/// NCBI2na
pub const eBlastEncodingNcbi2na: EBlastEncoding = 3;
/// Error value for encoding
pub const eBlastEncodingError: EBlastEncoding = 255;

/// Size of compressed nucleic acid alphabet
pub const BLAST2NA_SIZE: i32 = 4;

/// Size of nucleic acid alphabet
pub const BLASTNA_SIZE: i32 = 16;

/// Size of aminoacid alphabet
pub const BLASTAA_SIZE: i32 = 28;

/// Identifies the blastna alphabet, for use in
/// blast only.
pub const BLASTNA_SEQ_CODE: i32 = 99;

/// == Seq_code_ncbistdaa
pub const BLASTAA_SEQ_CODE: i32 = 11;

/// == Seq_code_ncbi4na
pub const NCBI4NA_SEQ_CODE: i32 = 4;

// ===== src/algo/blast/core/blast_encoding.c =====

pub static NCBI4NA_TO_BLASTNA: [u8; BLASTNA_SIZE as usize] = [
    15,     /* Gap, 0 */
     0,     /* A,   1 */
     1,     /* C,   2 */
     6,     /* M,   3 */
     2,     /* G,   4 */
     4,     /* R,   5 */
     9,     /* S,   6 */
    13,     /* V,   7 */
     3,     /* T,   8 */
     8,     /* W,   9 */
     5,     /* Y,  10 */
    12,     /* H,  11 */
     7,     /* K,  12 */
    11,     /* D,  13 */
    10,     /* B,  14 */
    14      /* N,  15 */
];

pub static BLASTNA_TO_NCBI4NA: [u8; BLASTNA_SIZE as usize] = [
     1,     /* A, 0 */
     2,     /* C, 1 */
     4,     /* G, 2 */
     8,     /* T, 3 */
     5,     /* R, 4 */
    10,     /* Y, 5 */
     3,     /* M, 6 */
    12,     /* K, 7 */
     9,     /* W, 8 */
     6,     /* S, 9 */
    14,     /* B, 10 */
    13,     /* D, 11 */
    11,     /* H, 12 */
     7,     /* V, 13 */
    15,     /* N, 14 */
     0      /* Gap, 15 */
];

pub static BLASTNA_TO_IUPACNA: [c_char; BLASTNA_SIZE as usize] = [
    b'A' as c_char, b'C' as c_char, b'G' as c_char, b'T' as c_char, b'R' as c_char, b'Y' as c_char, b'M' as c_char, b'K' as c_char, 
    b'W' as c_char, b'S' as c_char, b'B' as c_char, b'D' as c_char, b'H' as c_char, b'V' as c_char, b'N' as c_char, b'-' as c_char
];

pub static NCBI4NA_TO_IUPACNA: [c_char; BLASTNA_SIZE as usize] = [
    b'-' as c_char, b'A' as c_char, b'C' as c_char, b'M' as c_char, b'G' as c_char, b'R' as c_char, b'S' as c_char, b'V' as c_char,
    b'T' as c_char, b'W' as c_char, b'Y' as c_char, b'H' as c_char, b'K' as c_char, b'D' as c_char, b'B' as c_char, b'N' as c_char
];

pub static IUPACNA_TO_BLASTNA: [u8; 128] = [
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
15, 0,10, 1,11,15,15, 2,12,15,15, 7,15, 6,14,15,
15,15, 4, 9, 3,15,13, 8,15, 5,15,15,15,15,15,15,
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15];

pub static IUPACNA_TO_NCBI4NA: [u8; 128] = [
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 1,14, 2,13, 0, 0, 4,11, 0, 0,12, 0, 3,15, 0,
 0, 0, 5, 6, 8, 0, 7, 9, 0,10, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

pub static AMINOACID_TO_NCBISTDAA: [u8; 128] = [
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,25, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 1, 2, 3, 4, 5, 6, 7, 8, 9,27,10,11,12,13,26,
14,15,16,17,18,24,19,20,21,22,23, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

pub static NCBISTDAA_TO_AMINOACID: [c_char; BLASTAA_SIZE as usize] = [
b'-' as c_char,b'A' as c_char,b'B' as c_char,b'C' as c_char,b'D' as c_char,b'E' as c_char,b'F' as c_char,b'G' as c_char,b'H' as c_char,b'I' as c_char,b'K' as c_char,b'L' as c_char,b'M' as c_char,
b'N' as c_char,b'P' as c_char,b'Q' as c_char,b'R' as c_char,b'S' as c_char,b'T' as c_char,b'V' as c_char,b'W' as c_char,b'X' as c_char,b'Y' as c_char,b'Z' as c_char,b'U' as c_char,b'*' as c_char,
b'O' as c_char, b'J' as c_char];

pub const kProtSentinel: u8 = NULLB as u8;

pub const kNuclSentinel: u8 = 0xF;
