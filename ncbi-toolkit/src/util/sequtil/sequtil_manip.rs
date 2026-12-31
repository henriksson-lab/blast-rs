//! util/sequtil/sequtil_manip: reverse complement.
//!
//! Left out, as BLAST never calls them: `Reverse`, `Complement`, and the reverse complement in place of
//! packed sequences.
use super::sequtil::CSeqUtil::{self, TCoding};
use super::sequtil_expt::CSeqUtilException;
use super::sequtil_shared::*;
use super::sequtil_tables::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;

pub struct CSeqManip;

fn s_ncbi2na_rev_cmp(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8]) -> usize {
    let offset = ((pos + length - 1) % 4) as usize;
    let begin = (pos / 4) as usize;
    let mut iter = ((pos + length - 1) / 4) as usize;
    if offset != 3 {
        // the last position is unaligned
        let table = C2naRevCmp::get_table(offset);
        let n = (length / 4) as usize;
        for d in &mut dst[..n] {
            *d = table[src[iter] as usize * 2] | table[src[iter - 1] as usize * 2 + 1];
            iter -= 1;
        }
        if length % 4 != 0 {
            dst[n] = table[src[iter] as usize * 2];
            if iter != begin {
                dst[n] |= table[src[iter - 1] as usize * 2 + 1];
            }
            // zero redundent bits
            dst[n] &= 0xFFu8 << ((4 - length % 4) * 2);
        }
    } else {
        // aligned
        let table = C2naRevCmp::get_table3();
        for (d, s) in dst.iter_mut().zip(src[begin..=iter].iter().rev()) {
            *d = table[*s as usize];
        }
        // The original leaves `dst` behind the last byte here and masks what is there: the redundant bits stay.
    }
    length as usize
}

fn s_ncbi2na_expand_rev_cmp(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8]) -> usize {
    let src = &src[pos as usize..pos as usize + length as usize];
    for (d, s) in dst.iter_mut().zip(src.iter().rev()) {
        *d = 3u8.wrapping_sub(*s);
    }
    length as usize
}

fn s_ncbi4na_rev_cmp(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8]) -> usize {
    let begin = (pos / 2) as usize;
    let mut iter = ((pos + length - 1) / 2) as usize;
    if (pos + length - 1) % 2 == 0 {
        let table = C4naRevCmp::get_table0();
        let n = (length / 2) as usize;
        for d in &mut dst[..n] {
            *d = table[src[iter] as usize * 2] | table[src[iter - 1] as usize * 2 + 1];
            iter -= 1;
        }
        if length % 2 != 0 {
            dst[n] = table[src[iter] as usize * 2];
        }
    } else {
        let table = C4naRevCmp::get_table1();
        for (d, s) in dst.iter_mut().zip(src[begin..=iter].iter().rev()) {
            *d = table[*s as usize];
        }
        // For an odd length the original clears half of the byte behind the result, not of the last one.
    }
    length as usize
}

impl CSeqManip {
    /// Reverse complement of `length` residues of `src` from `pos`; `dst` grows if need be.
    pub fn reverse_complement(src: &[u8], src_coding: TCoding, pos: TSeqPos, mut length: TSeqPos, dst: &mut Vec<u8>) -> Result<usize, CException> {
        debug_assert!(src.is_empty() || !out_of_range(pos, src, src_coding));
        if src.is_empty() || length == 0 {
            return Ok(0);
        }
        adjust_length(src, src_coding, pos, &mut length);
        resize_dst(dst, src_coding, length);
        Ok(match src_coding {
            CSeqUtil::e_Iupacna => copy_1_to_1_reverse(src, pos, length, dst, CIupacnaCmp::get_table()),
            CSeqUtil::e_Ncbi2na => s_ncbi2na_rev_cmp(src, pos, length, dst),
            CSeqUtil::e_Ncbi2na_expand => s_ncbi2na_expand_rev_cmp(src, pos, length, dst),
            CSeqUtil::e_Ncbi4na => s_ncbi4na_rev_cmp(src, pos, length, dst),
            CSeqUtil::e_Ncbi8na | CSeqUtil::e_Ncbi4na_expand => copy_1_to_1_reverse(src, pos, length, dst, C8naCmp::get_table()),
            _ => NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "There is no complement for the specified coding."),
        })
    }

    /// `ReverseComplement(src, src_coding, pos, length)`: in place.
    pub fn reverse_complement_in_place(src: &mut [u8], src_coding: TCoding, pos: TSeqPos, mut length: TSeqPos) -> Result<usize, CException> {
        debug_assert!(src.is_empty() || !out_of_range(pos, src, src_coding));
        if src.is_empty() || length == 0 {
            return Ok(0);
        }
        adjust_length(src, src_coding, pos, &mut length);
        Ok({
            match src_coding {
                CSeqUtil::e_Iupacna => revcmp(src, pos, length, CIupacnaCmp::get_table()),
                CSeqUtil::e_Ncbi8na | CSeqUtil::e_Ncbi4na_expand => revcmp(src, pos, length, C8naCmp::get_table()),
                CSeqUtil::e_Ncbi2na | CSeqUtil::e_Ncbi2na_expand | CSeqUtil::e_Ncbi4na => {
                    NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "reverse complement in place of a packed sequence is not ported")
                }
                _ => NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "There is no complement for the specified coding."),
            }
        })
    }
}
