//! util/sequtil/sequtil_shared: loops over a table that several conversions share.
use super::sequtil::CSeqUtil::{self, TCoding};
use crate::objects::TSeqPos;

/// `kInvalidSeqPos`
const kInvalidSeqPos: TSeqPos = TSeqPos::MAX;

/// `length` residues of one byte each from `pos`.
fn residues(src: &[u8], pos: TSeqPos, length: TSeqPos) -> &[u8] {
    &src[pos as usize..pos as usize + length as usize]
}

pub fn convert_1_to_1(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8], table: &[u8; 256]) -> usize {
    for (d, s) in dst[..length as usize].iter_mut().zip(residues(src, pos, length)) {
        *d = table[*s as usize];
    }
    length as usize
}

pub fn convert_1_to_2(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8], table: &[u8; 512]) -> usize {
    let mut dst = &mut dst[..length as usize];
    let mut src = &src[(pos / 2) as usize..];
    // take care of unaligned position
    if pos % 2 != 0 && length != 0 {
        dst[0] = table[src[0] as usize * 2 + 1];
        dst = &mut dst[1..];
        src = &src[1..];
    }
    let (table2, _) = table.as_chunks::<2>();
    let (whole, last) = dst.as_chunks_mut::<2>();
    for (d, s) in whole.iter_mut().zip(src) {
        *d = table2[*s as usize];
    }
    // take care of overhang
    if let [last] = last {
        *last = table[src[whole.len()] as usize * 2];
    }
    length as usize
}

pub fn convert_1_to_4(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8], table: &[u8; 1024]) -> usize {
    let mut dst = &mut dst[..length as usize];
    let mut src = &src[(pos / 4) as usize..];
    let (table4, _) = table.as_chunks::<4>();
    let offset = (pos % 4) as usize;
    if offset != 0 && length != 0 {
        let n = (4 - offset).min(length as usize);
        dst[..n].copy_from_slice(&table4[src[0] as usize][offset..offset + n]);
        dst = &mut dst[n..];
        src = &src[1..];
    }
    let (whole, last) = dst.as_chunks_mut::<4>();
    for (d, s) in whole.iter_mut().zip(src) {
        *d = table4[*s as usize];
    }
    if !last.is_empty() {
        last.copy_from_slice(&table4[src[whole.len()] as usize][..last.len()]);
    }
    length as usize
}

pub fn copy_1_to_1_reverse(src: &[u8], pos: TSeqPos, length: TSeqPos, dst: &mut [u8], table: &[u8; 256]) -> usize {
    for (d, s) in dst[..length as usize].iter_mut().zip(residues(src, pos, length).iter().rev()) {
        *d = table[*s as usize];
    }
    length as usize
}

/// Reverse-complements in place; the result is moved to the start of `buf`.
pub fn revcmp(buf: &mut [u8], pos: TSeqPos, length: TSeqPos, table: &[u8; 256]) -> usize {
    let (pos, length) = (pos as usize, length as usize);
    let part = &mut buf[pos..pos + length];
    part.reverse();
    for c in part {
        *c = table[*c as usize];
    }
    if pos != 0 {
        buf.copy_within(pos..pos + length, 0);
    }
    length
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
        CSeqUtil::e_Ncbi2na => (length as usize).div_ceil(4),
        CSeqUtil::e_Ncbi4na => (length as usize).div_ceil(2),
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
