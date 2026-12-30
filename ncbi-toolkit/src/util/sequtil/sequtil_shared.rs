//! util/sequtil/sequtil_shared: loops over a table that several conversions share.
use super::sequtil::CSeqUtil::{self, TCoding};
use crate::objects::TSeqPos;

/// `kInvalidSeqPos`
const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

pub unsafe fn convert_1_to_1(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8, table: *const u8) -> usize {
    let mut iter = src.add(pos as usize);
    let end = src.add(pos as usize + length as usize);
    while iter != end {
        *dst = *table.add(*iter as usize);
        iter = iter.add(1);
        dst = dst.add(1);
    }
    length as usize
}

pub unsafe fn convert_1_to_2(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8, table: *const u8) -> usize {
    let mut size = length as usize;
    let mut iter = src.add((pos / 2) as usize);
    // take care of unaligned position
    if pos % 2 != 0 {
        *dst = *table.add(*iter as usize * 2 + 1);
        dst = dst.add(1);
        iter = iter.add(1);
        size -= 1;
    }
    let mut out_i = dst as *mut u16;
    let table2 = table as *const u16;
    for _ in 0..size / 2 {
        out_i.write_unaligned(table2.add(*iter as usize).read_unaligned());
        out_i = out_i.add(1);
        iter = iter.add(1);
    }
    // take care of overhang
    if size % 2 != 0 {
        let last = out_i as *mut u8;
        *last = *table.add(*iter as usize * 2);
    }
    length as usize
}

pub unsafe fn convert_1_to_4(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8, table: *const u8) -> usize {
    let mut size = length as usize;
    let mut iter = src.add((pos / 4) as usize);
    if pos % 4 != 0 {
        let to = std::cmp::min(4, (pos % 4) as usize + length as usize);
        for i in (pos % 4) as usize..to {
            *dst = *table.add(*iter as usize * 4 + i);
            dst = dst.add(1);
        }
        iter = iter.add(1);
        size -= to - (pos % 4) as usize;
    }
    let mut out_i = dst as *mut u32;
    let table4 = table as *const u32;
    for _ in 0..size / 4 {
        out_i.write_unaligned(table4.add(*iter as usize).read_unaligned());
        out_i = out_i.add(1);
        iter = iter.add(1);
    }
    if size % 4 != 0 {
        let mut last = out_i as *mut u8;
        for i in 0..size % 4 {
            *last = *table.add(*iter as usize * 4 + i);
            last = last.add(1);
        }
    }
    length as usize
}

pub unsafe fn copy_1_to_1_reverse(src: *const u8, pos: TSeqPos, length: TSeqPos, mut dst: *mut u8, table: *const u8) -> usize {
    let begin = src.add(pos as usize);
    let mut iter = src.add(pos as usize + length as usize);
    while iter != begin {
        iter = iter.sub(1);
        *dst = *table.add(*iter as usize);
        dst = dst.add(1);
    }
    length as usize
}

/// Reverse-complements in place; the result is moved to the start of `buf`.
pub unsafe fn revcmp(buf: *mut u8, pos: TSeqPos, length: TSeqPos, table: *const u8) -> usize {
    let mut first = buf.add(pos as usize);
    let mut last = first.add(length as usize).wrapping_sub(1);
    while first <= last {
        let temp = *table.add(*first as usize);
        *first = *table.add(*last as usize);
        *last = temp;
        first = first.add(1);
        last = last.wrapping_sub(1);
    }
    if pos != 0 {
        std::ptr::copy(buf.add(pos as usize), buf, length as usize);
    }
    length as usize
}

pub fn get_bases_per_byte(coding: TCoding) -> usize {
    match coding {
        CSeqUtil::e_Ncbi2na => 4,
        CSeqUtil::e_Ncbi4na => 2,
        _ => 1,
    }
}

pub fn get_bytes_needed(coding: TCoding, length: TSeqPos) -> usize {
    match coding {
        CSeqUtil::e_not_set => 0, // gap
        CSeqUtil::e_Ncbi2na => (length as usize + 3) / 4,
        CSeqUtil::e_Ncbi4na => (length as usize + 1) / 2,
        _ => length as usize,
    }
}

/// Is `pos` outside of `container`?
pub fn out_of_range(pos: TSeqPos, container: &[u8], coding: TCoding) -> bool {
    pos == kInvalidSeqPos || pos as usize > (container.len() * get_bases_per_byte(coding)).wrapping_sub(1)
}

pub fn resize_dst(container: &mut Vec<u8>, coding: TCoding, length: TSeqPos) {
    let new_size = get_bytes_needed(coding, length);
    if container.len() < new_size {
        container.resize(new_size, 0);
    }
}

/// The original adds `pos` and `length` in 32 bits; here the sum can't wrap round.
pub fn adjust_length(container: &[u8], coding: TCoding, pos: TSeqPos, length: &mut TSeqPos) {
    let bases_per_byte = get_bases_per_byte(coding);
    if pos as usize + *length as usize > container.len() * bases_per_byte {
        *length = (container.len() * bases_per_byte).wrapping_sub(pos as usize) as TSeqPos;
    }
}
