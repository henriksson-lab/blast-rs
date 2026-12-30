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

unsafe fn s_ncbi2na_rev_cmp(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
    let offset = ((pos + length - 1) % 4) as usize;
    let table = C2naRevCmp::get_table(offset);
    let begin = src.add((pos / 4) as usize);
    let mut iter = src.add(((pos + length - 1) / 4 + 1) as usize);
    if offset != 3 {
        // the last position is unaligned
        iter = iter.sub(1);
        for _ in 0..length / 4 {
            *dst = *table.add(*iter as usize * 2) | *table.add(*iter.sub(1) as usize * 2 + 1);
            dst = dst.add(1);
            iter = iter.sub(1);
        }
        if length % 4 != 0 {
            *dst = *table.add(*iter as usize * 2);
            if iter != begin {
                iter = iter.sub(1);
                *dst |= *table.add(*iter as usize * 2 + 1);
            }
        }
    } else {
        // aligned
        while iter != begin {
            iter = iter.sub(1);
            *dst = *table.add(*iter as usize);
            dst = dst.add(1);
        }
        // The original leaves `dst` behind the last byte here and masks what is there; see below.
    }
    // zero redundent bits. In the original this can touch the byte behind the result: without effect on it if the
    // length is a multiple of 4, else (aligned end) the bits stay.
    if offset != 3 && length % 4 != 0 {
        *dst &= 0xFFu8 << ((4 - length % 4) % 4 * 2);
    }
    length as usize
}

unsafe fn s_ncbi2na_expand_rev_cmp(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
    let begin = src.add(pos as usize);
    let mut iter = src.add(pos as usize + length as usize);
    while iter != begin {
        iter = iter.sub(1);
        *dst = 3u8.wrapping_sub(*iter);
        dst = dst.add(1);
    }
    length as usize
}

unsafe fn s_ncbi4na_rev_cmp(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
    let begin = src.add((pos / 2) as usize);
    let mut iter = src.add(((pos + length - 1) / 2 + 1) as usize);
    let offset = ((pos + length - 1) % 2) as usize;
    let table = C4naRevCmp::get_table(offset);
    if offset == 0 {
        iter = iter.sub(1);
        for _ in 0..length / 2 {
            *dst = *table.add(*iter as usize * 2) | *table.add(*iter.sub(1) as usize * 2 + 1);
            iter = iter.sub(1);
            dst = dst.add(1);
        }
        if length % 2 != 0 {
            *dst = *table.add(*iter as usize * 2);
        }
    } else {
        while iter != begin {
            iter = iter.sub(1);
            *dst = *table.add(*iter as usize);
            dst = dst.add(1);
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
        unsafe { Self::reverse_complement_ptr(src.as_ptr(), src_coding, pos, length, dst.as_mut_ptr()) }
    }

    pub unsafe fn reverse_complement_ptr(src: *const u8, src_coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> Result<usize, CException> {
        debug_assert!(!dst.is_null() && !src.is_null());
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
        Ok(unsafe {
            match src_coding {
                CSeqUtil::e_Iupacna => revcmp(src.as_mut_ptr(), pos, length, CIupacnaCmp::get_table()),
                CSeqUtil::e_Ncbi8na | CSeqUtil::e_Ncbi4na_expand => revcmp(src.as_mut_ptr(), pos, length, C8naCmp::get_table()),
                CSeqUtil::e_Ncbi2na | CSeqUtil::e_Ncbi2na_expand | CSeqUtil::e_Ncbi4na => {
                    NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "reverse complement in place of a packed sequence is not ported")
                }
                _ => NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "There is no complement for the specified coding."),
            }
        })
    }
}
