//! util/sequtil/sequtil_convert_imp
//!
//! Where the original looks up a residue as signed `char`, which only matters for bytes that are no residue, it is
//! unsigned here. The small tables are filled up with zeros so that such bytes stay inside.
use super::sequtil::CSeqUtil::{self, TCoding};
use super::sequtil_convert::IPackTarget;
use super::sequtil_expt::CSeqUtilException;
use super::sequtil_shared::*;
use super::sequtil_tables::*;
use crate::NCBI_THROW;
use crate::corelib::ncbiexpt::CException;
use crate::objects::TSeqPos;
use std::ptr::null_mut;

pub struct CSeqConvert_imp;

const fn padded<const N: usize>(t: [u8; N]) -> [u8; 512] {
    let mut r = [0; 512];
    let mut i = 0;
    while i < N {
        r[i] = t[i];
        i += 1;
    }
    r
}

/// `table[*p * n + i]`
macro_rules! T {
    ($table:ident, $p:expr, $n:literal, $i:expr) => {
        *$table.add(*$p as usize * $n + $i)
    };
}

impl CSeqConvert_imp {
    pub fn convert(src: &[u8], src_coding: TCoding, pos: TSeqPos, mut length: TSeqPos, dst: &mut Vec<u8>, dst_coding: TCoding) -> Result<usize, CException> {
        debug_assert!(src.is_empty() || !out_of_range(pos, src, src_coding));
        if src.is_empty() || length == 0 {
            return Ok(0);
        }
        adjust_length(src, src_coding, pos, &mut length);
        resize_dst(dst, dst_coding, length);
        unsafe { Self::convert_ptr(src.as_ptr(), src_coding, pos, length, dst.as_mut_ptr(), dst_coding) }
    }

    pub unsafe fn convert_ptr(src: *const u8, src_coding: TCoding, pos: TSeqPos, length: TSeqPos, dst: *mut u8, dst_coding: TCoding) -> Result<usize, CException> {
        use CSeqUtil::*;
        debug_assert!(!dst.is_null() && !src.is_null());
        debug_assert!(get_coding_type(src_coding).unwrap() == get_coding_type(dst_coding).unwrap());
        if length == 0 {
            return Ok(0);
        }
        // for cases where no conversion is needed call Subseq
        if src_coding == dst_coding {
            return Ok(Self::subseq_ptr(src, src_coding, pos, length, dst));
        }
        Ok(match (src_coding, dst_coding) {
            // --- NA conversions: iupacna -> ...
            (e_Iupacna, e_Ncbi2na) => Self::x_convert_iupacna_to2na(src, pos, length, dst),
            (e_Iupacna, e_Ncbi2na_expand) => convert_1_to_1(src, pos, length, dst, CIupacnaTo2naExpand::get_table()),
            (e_Iupacna, e_Ncbi4na) => Self::x_convert_iupacna_to4na(src, pos, length, dst),
            (e_Iupacna, e_Ncbi4na_expand | e_Ncbi8na) => convert_1_to_1(src, pos, length, dst, CIupacnaTo8na::get_table()),
            // ncbi2na -> ...
            (e_Ncbi2na, e_Iupacna) => convert_1_to_4(src, pos, length, dst, C2naToIupacna::get_table()),
            (e_Ncbi2na, e_Ncbi2na_expand) => Self::x_convert2na_to2na_expand(src, pos, length, dst),
            (e_Ncbi2na, e_Ncbi4na) => Self::x_convert2na_to4na(src, pos, length, dst),
            (e_Ncbi2na, e_Ncbi4na_expand | e_Ncbi8na) => convert_1_to_4(src, pos, length, dst, C2naTo8na::get_table()),
            // ncbi2na_expand -> ...
            (e_Ncbi2na_expand, e_Iupacna) => convert_1_to_1(src, pos, length, dst, C2naExpandToIupacna::get_table()),
            (e_Ncbi2na_expand, e_Ncbi2na) => Self::x_convert2na_expand_to2na(src, pos, length, dst),
            (e_Ncbi2na_expand, e_Ncbi4na) => Self::x_convert2na_expand_to4na(src, pos, length, dst),
            (e_Ncbi2na_expand, e_Ncbi4na_expand | e_Ncbi8na) => Self::x_convert2na_expand_to8na(src, pos, length, dst),
            // ncbi4na -> ...
            (e_Ncbi4na, e_Iupacna) => convert_1_to_2(src, pos, length, dst, C4naToIupacna::get_table()),
            (e_Ncbi4na, e_Ncbi2na) => Self::x_convert4na_to2na(src, pos, length, dst),
            (e_Ncbi4na, e_Ncbi2na_expand) => convert_1_to_2(src, pos, length, dst, C4naTo2naExpand::get_table()),
            (e_Ncbi4na, e_Ncbi4na_expand | e_Ncbi8na) => Self::x_convert4na_to8na(src, pos, length, dst),
            // ncbi8na (ncbi4na_expand) -> ...
            (e_Ncbi8na | e_Ncbi4na_expand, e_Iupacna) => convert_1_to_1(src, pos, length, dst, C8naToIupacna::get_table()),
            (e_Ncbi8na | e_Ncbi4na_expand, e_Ncbi2na) => Self::x_convert8na_to2na(src, pos, length, dst),
            (e_Ncbi8na | e_Ncbi4na_expand, e_Ncbi2na_expand) => Self::x_convert8na_to2na_expand(src, pos, length, dst),
            (e_Ncbi8na | e_Ncbi4na_expand, e_Ncbi4na) => Self::x_convert8na_to4na(src, pos, length, dst),
            (e_Ncbi8na | e_Ncbi4na_expand, e_Ncbi8na | e_Ncbi4na_expand) => Self::subseq_ptr(src, src_coding, pos, length, dst),
            // --- AA conversions: iupacaa -> ...
            (e_Iupacaa, e_Ncbieaa) => Self::subseq_ptr(src, e_Iupacaa, pos, length, dst),
            (e_Iupacaa, e_Ncbistdaa | e_Ncbi8aa) => convert_1_to_1(src, pos, length, dst, CIupacaaToStdaa::get_table()),
            // ncbieaa -> ...
            (e_Ncbieaa, e_Iupacaa) => convert_1_to_1(src, pos, length, dst, CEaaToIupacaa::get_table()),
            (e_Ncbieaa, e_Ncbistdaa | e_Ncbi8aa) => convert_1_to_1(src, pos, length, dst, CEaaToStdaa::get_table()),
            // ncbistdaa (ncbi8aa) -> ...
            (e_Ncbi8aa | e_Ncbistdaa, e_Ncbieaa) => convert_1_to_1(src, pos, length, dst, CStdaaToEaa::get_table()),
            (e_Ncbi8aa | e_Ncbistdaa, e_Iupacaa) => convert_1_to_1(src, pos, length, dst, CStdaaToIupacaa::get_table()),
            (e_Ncbi8aa | e_Ncbistdaa, e_Ncbi8aa | e_Ncbistdaa) => Self::subseq_ptr(src, src_coding, pos, length, dst),
            _ => NCBI_THROW!(CSeqUtilException, eInvalidCoding = "Invalid coding", "Unknown conversion."),
        })
    }

    unsafe fn x_convert_iupacna_to2na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let table = CIupacnaTo2na::get_table();
        let mut src_i = src.add(pos as usize);
        for _ in 0..length / 4 {
            *dst = T!(table, src_i, 4, 0) | T!(table, src_i.add(1), 4, 1) | T!(table, src_i.add(2), 4, 2) | T!(table, src_i.add(3), 4, 3);
            src_i = src_i.add(4);
            dst = dst.add(1);
        }
        // Handle overhang
        if length % 4 != 0 {
            *dst = 0x0;
            for i in 0..(length % 4) as usize {
                *dst |= T!(table, src_i, 4, i);
                src_i = src_i.add(1);
            }
        }
        length as usize
    }

    unsafe fn x_convert_iupacna_to4na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let table = CIupacnaTo4na::get_table();
        let mut src_i = src.add(pos as usize);
        for _ in 0..length / 2 {
            *dst = T!(table, src_i, 2, 0) | T!(table, src_i.add(1), 2, 1);
            src_i = src_i.add(2);
            dst = dst.add(1);
        }
        if length % 2 != 0 {
            *dst = T!(table, src_i, 2, 0);
        }
        length as usize
    }

    unsafe fn x_convert2na_to2na_expand(src: *const u8, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> usize {
        convert_1_to_4(src, pos, length, dst, C2naTo2naExpand::get_table())
    }

    // When converting ncbi2na -> ncbi4na, the result depends on whether the first base is the first half of a byte.
    unsafe fn x_convert2na_to4na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let table = C2naTo4na::get_table(pos % 2 == 0);
        let table2 = table as *const u16;
        let mut iter = src.add((pos / 4) as usize);
        let mut size = length as usize;
        match pos % 4 {
            // --- table 0
            offset @ (2 | 0) => {
                if offset == 2 {
                    *dst = T!(table, iter, 2, 1);
                    if length == 1 {
                        *dst &= 0xf0;
                        return length as usize;
                    }
                    size -= 2;
                    iter = iter.add(1);
                    dst = dst.add(1);
                }
                for _ in 0..size / 4 {
                    (dst as *mut u16).write_unaligned(table2.add(*iter as usize).read_unaligned());
                    dst = dst.add(2);
                    iter = iter.add(1);
                }
                match size % 4 {
                    1 => *dst = T!(table, iter, 2, 0) & 0xf0,
                    2 => *dst = T!(table, iter, 2, 0),
                    3 => {
                        *dst = T!(table, iter, 2, 0);
                        dst = dst.add(1);
                        *dst = T!(table, iter, 2, 1) & 0xf0;
                    }
                    _ => {}
                }
            }
            // --- table 1
            offset => {
                if offset == 3 {
                    if length == 1 {
                        *dst = T!(table, iter, 3, 2);
                        return length as usize;
                    }
                    *dst = T!(table, iter, 3, 2) | T!(table, iter.add(1), 3, 0);
                    dst = dst.add(1);
                    iter = iter.add(1);
                    size -= 2;
                }
                for _ in 0..size / 4 {
                    *dst = T!(table, iter, 3, 1);
                    dst = dst.add(1);
                    *dst = T!(table, iter, 3, 2) | T!(table, iter.add(1), 3, 0);
                    dst = dst.add(1);
                    iter = iter.add(1);
                }
                match size % 4 {
                    1 => *dst = T!(table, iter, 3, 1) & 0xF0,
                    2 => *dst = T!(table, iter, 3, 1),
                    3 => {
                        *dst = T!(table, iter, 3, 1);
                        dst = dst.add(1);
                        *dst = T!(table, iter, 3, 2);
                    }
                    _ => {}
                }
            }
        }
        length as usize
    }

    unsafe fn x_convert2na_expand_to2na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let mut iter = src.add(pos as usize);
        for _ in 0..length / 4 {
            *dst = *iter << 6 | *iter.add(1) << 4 | *iter.add(2) << 2 | *iter.add(3);
            iter = iter.add(4);
            dst = dst.add(1);
        }
        match length % 4 {
            1 => *dst = *iter << 6,
            2 => *dst = *iter << 6 | *iter.add(1) << 4,
            3 => *dst = *iter << 6 | *iter.add(1) << 4 | *iter.add(2) << 2,
            _ => {}
        }
        length as usize
    }

    unsafe fn x_convert2na_expand_to4na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        #[rustfmt::skip]
        static TABLE: [u8; 512] = padded([
            0x10, 0x01, // A
            0x20, 0x02, // C
            0x40, 0x04, // G
            0x80, 0x08, // T
        ]);
        let table = TABLE.as_ptr();
        let mut iter = src.add(pos as usize);
        for _ in 0..length / 2 {
            *dst = T!(table, iter, 2, 0) | T!(table, iter.add(1), 2, 1);
            iter = iter.add(2);
            dst = dst.add(1);
        }
        if length % 2 != 0 {
            *dst = T!(table, iter, 2, 0);
        }
        length as usize
    }

    unsafe fn x_convert2na_expand_to8na(src: *const u8, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> usize {
        static TABLE: [u8; 512] = padded([
            0x01, // A  0 -> 1
            0x02, // C  1 -> 2
            0x04, // G  2 -> 4
            0x08, // T  3 -> 8
        ]);
        convert_1_to_1(src, pos, length, dst, TABLE.as_ptr())
    }

    unsafe fn x_convert4na_to2na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let offset = (pos % 2) as usize;
        let table = C4naTo2na::get_table(offset);
        let overhang = length % 4;
        let mut iter = src.add((pos / 2) as usize);
        if offset == 0 {
            for _ in 0..length / 4 {
                *dst = T!(table, iter, 2, 0) | T!(table, iter.add(1), 2, 1);
                iter = iter.add(2);
                dst = dst.add(1);
            }
            match overhang {
                1 => *dst = T!(table, iter, 2, 0) & 0xC0,
                2 => *dst = T!(table, iter, 2, 0) & 0xF0,
                3 => *dst = T!(table, iter, 2, 0) | T!(table, iter.add(1), 2, 1) & 0xFC,
                _ => {}
            }
        } else {
            for _ in 0..length / 4 {
                *dst = T!(table, iter, 3, 0) | T!(table, iter.add(1), 3, 1) | T!(table, iter.add(2), 3, 2);
                iter = iter.add(2);
                dst = dst.add(1);
            }
            match overhang {
                1 => *dst = T!(table, iter, 3, 0) & 0xC0,
                2 => *dst = T!(table, iter, 3, 0) | T!(table, iter.add(1), 3, 1) & 0xF0,
                3 => *dst = T!(table, iter, 3, 0) | T!(table, iter.add(1), 3, 1) & 0xFC,
                _ => {}
            }
        }
        length as usize
    }

    unsafe fn x_convert4na_to8na(src: *const u8, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> usize {
        convert_1_to_2(src, pos, length, dst, C4naTo8na::get_table())
    }

    unsafe fn x_convert8na_to2na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let table = C8naTo2na::get_table();
        let mut iter = src.add(pos as usize);
        for _ in 0..length / 4 {
            *dst = T!(table, iter, 4, 0) | T!(table, iter.add(1), 4, 1) | T!(table, iter.add(2), 4, 2) | T!(table, iter.add(3), 4, 3);
            iter = iter.add(4);
            dst = dst.add(1);
        }
        if length % 4 != 0 {
            *dst = 0;
            for i in 0..(length % 4) as usize {
                *dst |= T!(table, iter, 4, i);
                iter = iter.add(1);
            }
        }
        length as usize
    }

    unsafe fn x_convert8na_to2na_expand(src: *const u8, pos: TSeqPos, length: TSeqPos, dst: *mut u8) -> usize {
        static TABLE: [u8; 512] = padded([
            0x03, // gap -> T
            0x00, // A -> A
            0x01, // C -> C
            0x01, // M -> C
            0x02, // G -> G
            0x02, // R -> G
            0x01, // S -> C
            0x00, // V -> A
            0x03, // T -> T
            0x03, // W -> T
            0x03, // Y -> T
            0x00, // H -> A
            0x02, // K -> G
            0x02, // D -> G
            0x01, // B -> C
            0x00, // N -> A
        ]);
        convert_1_to_1(src, pos, length, dst, TABLE.as_ptr())
    }

    unsafe fn x_convert8na_to4na(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        let mut iter = src.add(pos as usize);
        for _ in 0..length / 2 {
            *dst = *iter << 4 | *iter.add(1);
            iter = iter.add(2);
            dst = dst.add(1);
        }
        if length % 2 != 0 {
            *dst = *iter << 4 & 0xf0;
        }
        length as usize
    }

    pub fn subseq(src: &[u8], coding: TCoding, pos: TSeqPos, mut length: TSeqPos, dst: &mut Vec<u8>) -> usize {
        debug_assert!(src.is_empty() || !out_of_range(pos, src, coding));
        if src.is_empty() || length == 0 {
            return 0;
        }
        adjust_length(src, coding, pos, &mut length);
        resize_dst(dst, coding, length);
        unsafe { Self::subseq_ptr(src.as_ptr(), coding, pos, length, dst.as_mut_ptr()) }
    }

    pub unsafe fn subseq_ptr(src: *const u8, coding: TCoding, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8) -> usize {
        match coding {
            // Main cases are where src_coding equals dst_coding
            CSeqUtil::e_Ncbi2na => {
                let mut buf = vec![0u8; length as usize];
                Self::x_convert2na_to2na_expand(src, pos, length, buf.as_mut_ptr());
                Self::x_convert2na_expand_to2na(buf.as_ptr(), 0, length, dst)
            }
            CSeqUtil::e_Ncbi4na => {
                let mut buf = vec![0u8; length as usize];
                Self::x_convert4na_to8na(src, pos, length, buf.as_mut_ptr());
                Self::x_convert8na_to4na(buf.as_ptr(), 0, length, dst)
            }
            CSeqUtil::e_Iupacna => convert_1_to_1(src, pos, length, dst, CIupacnaToIupacna::get_table()),
            CSeqUtil::e_Iupacaa | CSeqUtil::e_Ncbieaa => {
                let mut iter = src.add(pos as usize);
                let end = iter.add(length as usize);
                while iter != end {
                    *dst = (*iter).to_ascii_uppercase();
                    iter = iter.add(1);
                    dst = dst.add(1);
                }
                length as usize
            }
            _ => {
                std::ptr::copy(src.add(pos as usize), dst, length as usize);
                length as usize
            }
        }
    }

    pub fn pack(src: &[u8], src_coding: TCoding, dst: &mut Vec<u8>, dst_coding: &mut TCoding, mut length: TSeqPos) -> Result<usize, CException> {
        if src.is_empty() || length == 0 {
            return Ok(0);
        }
        adjust_length(src, src_coding, 0, &mut length);
        // we allocate enough memory for ncbi4na coding
        // if the result will be ncbi2na coding we'll resize (see below)
        resize_dst(dst, CSeqUtil::e_Ncbi4na, length);
        let res = unsafe { Self::pack_ptr(src.as_ptr(), length, src_coding, dst.as_mut_ptr(), dst_coding)? };
        if *dst_coding == CSeqUtil::e_Ncbi2na {
            let mut new_size = res / 4;
            if res % 4 != 0 {
                new_size += 1;
            }
            dst.resize(new_size, 0);
        }
        Ok(res)
    }

    pub unsafe fn pack_ptr(src: *const u8, length: TSeqPos, src_coding: TCoding, dst: *mut u8, dst_coding: &mut TCoding) -> Result<usize, CException> {
        *dst_coding = if Self::x_has_ambig(src, src_coding, length as usize) { CSeqUtil::e_Ncbi4na } else { CSeqUtil::e_Ncbi2na };
        Self::convert_ptr(src, src_coding, 0, length, dst, *dst_coding)
    }

    pub fn pack_target(src: &[u8], src_coding: TCoding, dst: &mut dyn IPackTarget, mut length: TSeqPos) -> Result<usize, CException> {
        if src.is_empty() || length == 0 {
            return Ok(0);
        }
        adjust_length(src, src_coding, 0, &mut length);
        unsafe { Self::pack_target_ptr(src.as_ptr(), length, src_coding, dst) }
    }

    pub unsafe fn pack_target_ptr(src: *const u8, length: TSeqPos, src_coding: TCoding, dst: &mut dyn IPackTarget) -> Result<usize, CException> {
        if length == 0 {
            return Ok(0);
        }
        let gaps_ok = dst.gaps_ok(CSeqUtil::get_coding_type(src_coding)?);
        let best_codings = if gaps_ok { &kBestCodingsWithGaps } else { &kBestCodingsWithoutGaps };
        let mut best_coding: Option<&'static [TCoding; 256]> = None;
        match src_coding {
            CSeqUtil::e_Iupacna => best_coding = Some(&best_codings.iupacna),
            CSeqUtil::e_Ncbi2na_expand => {
                // A bit of a waste, but pretty rare
                return Self::convert_ptr(src, src_coding, 0, length, dst.new_segment(CSeqUtil::e_Ncbi2na, length), CSeqUtil::e_Ncbi2na);
            }
            CSeqUtil::e_Ncbi4na => best_coding = Some(&best_codings.ncbi4na),
            CSeqUtil::e_Ncbi4na_expand | CSeqUtil::e_Ncbi8na => best_coding = Some(&best_codings.ncbi8na),
            CSeqUtil::e_Iupacaa | CSeqUtil::e_Ncbieaa => {
                // no point otherwise
                if gaps_ok {
                    best_coding = Some(&best_codings.ncbieaa);
                }
            }
            CSeqUtil::e_Ncbi8aa | CSeqUtil::e_Ncbistdaa => {
                if gaps_ok {
                    best_coding = Some(&best_codings.ncbi8aa);
                }
            }
            _ => {}
        }
        if let Some(best_coding) = best_coding {
            CPacker::new(src_coding, best_coding, gaps_ok, dst).pack(src, length)
        } else {
            std::ptr::copy_nonoverlapping(src, dst.new_segment(src_coding, length), get_bytes_needed(src_coding, length));
            Ok(length as usize)
        }
    }

    unsafe fn x_has_ambig(src: *const u8, src_coding: TCoding, length: usize) -> bool {
        if length == 0 {
            return false;
        }
        match src_coding {
            CSeqUtil::e_Iupacna => Self::x_has_ambig_iupacna(src, length),
            CSeqUtil::e_Ncbi4na => Self::x_has_ambig_ncbi4na(src, length),
            CSeqUtil::e_Ncbi4na_expand | CSeqUtil::e_Ncbi8na => Self::x_has_ambig_ncbi8na(src, length),
            _ => false,
        }
    }

    unsafe fn x_has_ambig_iupacna(src: *const u8, length: usize) -> bool {
        let not_ambig = CIupacnaAmbig::get_table();
        let end = src.add(length);
        let mut iter = src;
        while iter != end && *not_ambig.add(*iter as usize) {
            iter = iter.add(1);
        }
        iter != end
    }

    unsafe fn x_has_ambig_ncbi4na(src: *const u8, length: usize) -> bool {
        let not_ambig = CNcbi4naAmbig::get_table();
        // a slight optimization, we check for ambiguity 2 bases at a time
        let end = src.add(length / 2);
        let mut iter = src;
        while iter != end && *not_ambig.add(*iter as usize) {
            iter = iter.add(1);
        }
        if iter == end && length % 2 != 0 {
            // as in the original, without a `!`
            return *not_ambig.add(((*iter | 1) & 0xF1) as usize);
        }
        iter != end
    }

    unsafe fn x_has_ambig_ncbi8na(src: *const u8, length: usize) -> bool {
        let not_ambig = CNcbi8naAmbig::get_table();
        let end = src.add(length);
        let mut iter = src;
        while iter != end && *not_ambig.add(*iter as usize) {
            iter = iter.add(1);
        }
        iter != end
    }
}

struct CPacker<'a> {
    m_src_coding: TCoding,
    m_best_coding: &'static [TCoding; 256],
    m_target: &'a mut dyn IPackTarget,
    m_src_density: usize,
    m_gaps_ok: bool,
    m_wide_coding: TCoding,
    m_boundaries: Vec<TSeqPos>,
    m_ending_narrow: SArrangement,
    m_ending_wide: SArrangement,
}

/// never used by best_coding
const kNoCoding: TCoding = CSeqUtil::e_Ncbi2na_expand;
const kBlockSize: usize = 16;

/// Structure for efficiently tracking the codings to use between boundaries; stored as a singly linked list because
/// boundaries accumulate from left to right, and optimal arrangements for a given endpoint will share all but the
/// last few elements.
#[derive(Clone, Copy)]
struct SCodings {
    current: [TCoding; kBlockSize],
    previous: *mut SCodings,
    current_used: usize,
}

impl SCodings {
    fn get_last(&self) -> TCoding {
        self.current[self.current_used - 1]
    }
}

struct SArrangement {
    codings: *mut SCodings,
    /// last common ancestor
    shared_codings: *mut SCodings,
    cost: usize,
}

impl Drop for SArrangement {
    fn drop(&mut self) {
        unsafe { self.reset() }
    }
}

impl SArrangement {
    fn new() -> Self {
        SArrangement { codings: null_mut(), shared_codings: null_mut(), cost: 0 }
    }

    /// `operator=`
    unsafe fn assign(&mut self, arr: *mut SArrangement) {
        let arr = &mut *arr;
        debug_assert!(arr.shared_codings == self.shared_codings);
        if (*self.codings).previous == self.shared_codings {
            // Avoid freeing and reallocating
            debug_assert!((*arr.codings).previous == self.shared_codings);
            (*self.codings).current_used = (*arr.codings).current_used;
            (*self.codings).current = (*arr.codings).current;
        } else {
            self.reset();
            self.codings = Box::into_raw(Box::new(*arr.codings));
            arr.shared_codings = (*self.codings).previous;
            self.shared_codings = arr.shared_codings;
        }
        self.cost = arr.cost;
    }

    unsafe fn reset(&mut self) {
        while !self.codings.is_null() && self.codings != self.shared_codings {
            let previous = (*self.codings).previous;
            drop(Box::from_raw(self.codings));
            self.codings = previous;
        }
    }

    unsafe fn add_coding(&mut self, coding: TCoding) {
        if self.codings.is_null() || (*self.codings).current_used == kBlockSize {
            self.codings = Box::into_raw(Box::new(SCodings { current: [CSeqUtil::e_not_set; kBlockSize], previous: self.codings, current_used: 0 }));
        }
        let c = &mut *self.codings;
        c.current[c.current_used] = coding;
        c.current_used += 1;
    }
}

impl Drop for CPacker<'_> {
    fn drop(&mut self) {
        // Avoid possible double deletion: the narrow arrangement leaves the shared part, the wide one frees it.
        unsafe { self.m_ending_narrow.reset() };
        self.m_ending_narrow.codings = null_mut();
        self.m_ending_wide.shared_codings = null_mut();
    }
}

impl<'a> CPacker<'a> {
    fn new(src_coding: TCoding, best_coding: &'static [TCoding; 256], gaps_ok: bool, dst: &'a mut dyn IPackTarget) -> Self {
        CPacker {
            m_src_coding: src_coding,
            m_best_coding: best_coding,
            m_target: dst,
            m_src_density: get_bases_per_byte(src_coding),
            m_gaps_ok: gaps_ok,
            m_wide_coding: Self::x_get_wide_coding(src_coding),
            m_boundaries: vec![],
            m_ending_narrow: SArrangement::new(),
            m_ending_wide: SArrangement::new(),
        }
    }

    unsafe fn pack(&mut self, src: *const u8, length: TSeqPos) -> Result<usize, CException> {
        let bytes = std::slice::from_raw_parts(src, get_bytes_needed(self.m_src_coding, length));
        let mut prev_type = kNoCoding;
        let mut p = 0;
        while p < bytes.len() {
            let mut residue;
            let mut curr_type;
            loop {
                residue = bytes[p];
                curr_type = self.m_best_coding[residue as usize];
                if curr_type != prev_type {
                    break;
                }
                p += 1;
                if p >= bytes.len() {
                    break;
                }
            }
            if curr_type == CSeqUtil::e_Ncbi4na_expand {
                // mixed; must be ncbi4na
                let type1 = self.m_best_coding[(residue >> 4) as usize * 0x11];
                let type2 = self.m_best_coding[(residue & 0x0F) as usize * 0x11];
                if type1 != prev_type {
                    self.x_add_boundary((p * 2) as TSeqPos, type1);
                }
                self.x_add_boundary((p * 2 + 1) as TSeqPos, type2);
                prev_type = type2;
            } else if p != bytes.len() {
                debug_assert!(curr_type != kNoCoding);
                self.x_add_boundary((p * self.m_src_density) as TSeqPos, curr_type);
                prev_type = curr_type;
            }
            p += 1;
        }
        self.x_add_boundary(length, kNoCoding);
        debug_assert!(self.m_boundaries[0] == 0);

        let best_arrangement = if self.m_ending_narrow.cost < self.m_ending_wide.cost { &self.m_ending_narrow } else { &self.m_ending_wide };
        let n = self.m_boundaries.len() - 1;
        let mut coding_vec = vec![CSeqUtil::e_not_set; n];
        let mut codings = best_arrangement.codings;
        let mut i = 0;
        while i < n {
            debug_assert!(!codings.is_null());
            let c = &*codings;
            let used = c.current_used;
            coding_vec[n - i - used..n - i].copy_from_slice(&c.current[..used]);
            i += used;
            codings = c.previous;
        }
        debug_assert!(codings.is_null());

        let mut result = 0;
        let mut i = 0;
        while i < n {
            let coding = coding_vec[i];
            let start = self.m_boundaries[i];
            while i < n - 1 && coding_vec[i + 1] == coding {
                i += 1; // merge when possible
            }
            let len = self.m_boundaries[i + 1] - start;
            let segment = self.m_target.new_segment(coding, len);
            if coding == CSeqUtil::e_not_set {
                // gap
                debug_assert!(self.m_gaps_ok);
                result += len as usize;
            } else {
                result += CSeqConvert_imp::convert_ptr(src, self.m_src_coding, start, len, segment, coding)?;
            }
            i += 1;
        }
        Ok(result)
    }

    unsafe fn x_add_boundary(&mut self, pos: TSeqPos, new_coding: TCoding) {
        if self.m_boundaries.is_empty() {
            debug_assert!(pos == 0);
            self.m_boundaries.push(pos);
            self.m_ending_narrow.add_coding(new_coding);
            self.m_ending_wide.add_coding(self.m_wide_coding);
            self.m_ending_wide.cost = self.m_target.get_overhead(self.m_wide_coding);
            self.m_ending_narrow.cost = self.m_target.get_overhead(new_coding);
            return;
        }

        let last_length = pos - *self.m_boundaries.last().unwrap();
        debug_assert!(last_length > 0);
        self.m_boundaries.push(pos);

        // Finish the last segment
        let last_narrow = (*self.m_ending_narrow.codings).get_last();
        self.m_ending_narrow.cost += get_bytes_needed(last_narrow, last_length);
        self.m_ending_wide.cost += get_bytes_needed(self.m_wide_coding, last_length);
        if last_narrow == self.m_wide_coding {
            debug_assert!(self.m_ending_narrow.cost == self.m_ending_wide.cost);
        }

        debug_assert!(new_coding != last_narrow);
        if new_coding == kNoCoding {
            return; // done
        }

        // Determine the optimal arrangements ending in the narrowest possible coding and the widest
        let narrow: *mut SArrangement = &mut self.m_ending_narrow;
        let wide: *mut SArrangement = &mut self.m_ending_wide;
        if new_coding != self.m_wide_coding && (*narrow).cost > (*wide).cost {
            (*narrow).assign(wide);
        }
        let alt_wide_cost = (*narrow).cost + self.m_target.get_overhead(self.m_wide_coding);
        (*narrow).cost += self.m_target.get_overhead(new_coding);
        if (*wide).cost > alt_wide_cost {
            (*wide).assign(narrow);
            (*wide).cost = alt_wide_cost;
        } else if new_coding == self.m_wide_coding {
            (*narrow).assign(wide);
        }
        (*narrow).add_coding(new_coding);
        (*wide).add_coding(self.m_wide_coding);
    }

    fn x_get_wide_coding(coding: TCoding) -> TCoding {
        match coding {
            CSeqUtil::e_Iupacna | CSeqUtil::e_Ncbi4na_expand | CSeqUtil::e_Ncbi8na => CSeqUtil::e_Ncbi4na,
            CSeqUtil::e_Ncbi2na_expand => CSeqUtil::e_Ncbi2na,
            _ => coding,
        }
    }
}
