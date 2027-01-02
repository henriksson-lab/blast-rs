//! util/bitset/bmfunc.h: what the deserializer needs for a block of 65536 bits, as plain bits or as the ends of its runs ("GAP").
//
// The original's notice:
//
// BitMagic Library License
//
// Copyright(c) 2002-2019 Anatoliy Kuznetsov(anatoliy_kuznetsov at yahoo.com)
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
// http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.
//
// Rewritten in Rust for blast-rs, with only what BLAST uses.
use std::ops::Range;

pub const set_block_size: usize = 2048;
pub const gap_max_bits: u32 = 65536;
pub type bit_block = [u32; set_block_size];

pub fn new_bit_block() -> Box<bit_block> {
    Box::new([0; set_block_size])
}

pub fn bit_scan_reverse32(value: u32) -> u32 {
    31 - (value | 1).leading_zeros()
}

pub fn set_bit(dest: &mut bit_block, bitpos: u32) {
    let nbit = bitpos & 0xffff;
    dest[(nbit >> 5) as usize] |= 1 << (nbit & 31);
}

pub fn clear_bit(dest: &mut bit_block, bitpos: u32) {
    let nbit = bitpos & 0xffff;
    dest[(nbit >> 5) as usize] &= !(1 << (nbit & 31));
}

pub fn test_bit(block: &bit_block, bitpos: u32) -> bool {
    let nbit = bitpos & 0xffff;
    block[(nbit >> 5) as usize] & (1 << (nbit & 31)) != 0
}

pub fn bit_invert(block: &mut bit_block) {
    for word in block {
        *word = !*word;
    }
}

/// Sets `bitcount` bits from `bitpos`, as far as they are in the block.
pub fn or_bit_block(dest: &mut bit_block, bitpos: u32, bitcount: u32) {
    let end = (bitpos + bitcount).min(gap_max_bits);
    let mut pos = bitpos;
    while pos < end {
        let nbit = pos & 31;
        let n = (32 - nbit).min(end - pos);
        dest[(pos >> 5) as usize] |= (!0 >> (32 - n)) << nbit;
        pos += n;
    }
}

/// The ranges of set bits in a block
pub fn for_each_run(block: &bit_block, mut func: impl FnMut(Range<u32>)) {
    let mut start = None;
    for (i, word) in block.iter().enumerate() {
        let base = i as u32 * 32;
        // nothing changes within the word
        if *word == if start.is_some() { !0 } else { 0 } {
            continue;
        }
        let mut pos = 0;
        while pos < 32 {
            let rest = if start.is_some() { !word >> pos } else { word >> pos };
            if rest == 0 {
                break;
            }
            pos += rest.trailing_zeros();
            start = match start {
                None => Some(base + pos),
                Some(first) => {
                    func(first..base + pos);
                    None
                }
            };
        }
    }
    if let Some(first) = start {
        func(first..gap_max_bits);
    }
}

/// `gap_add_to_bitset`: `buf[0]` has the value of the first run as its lowest bit, `buf[1..=len]` the last bit of each run.
pub fn gap_add_to_bitset(dest: &mut bit_block, buf: &[u16], len: usize) {
    let mut value = buf[0] & 1 != 0;
    let mut start = 0;
    for end in &buf[1..=len] {
        let end = *end as u32 + 1;
        if value && end > start {
            or_bit_block(dest, start, end - start);
        }
        value = !value;
        start = end;
    }
}

/// Restore GAP block using two minimal GAP lens
pub fn gap_restore_mins(buf: &mut [u16], min0: u16, min1: u16) {
    let pend = (buf[0] >> 3) as usize;
    let mut delta_acc = 0u16;
    for (i, end) in buf.iter_mut().enumerate().take(pend).skip(1) {
        let min = if i % 2 == 1 { min0 } else { min1 };
        *end = end.wrapping_add(min).wrapping_add(delta_acc);
        delta_acc = delta_acc.wrapping_add(min);
    }
}

/// Restore array using one minimal delta
pub fn arr_restore_min<T: WrappingAdd>(arr: &mut [T], min0: T) {
    let mut delta_acc = min0;
    for x in &mut arr[1..] {
        *x = x.wrapping(delta_acc);
        delta_acc = delta_acc.wrapping(min0);
    }
}

pub trait WrappingAdd: Copy {
    fn wrapping(self, other: Self) -> Self;
}
impl WrappingAdd for u16 {
    fn wrapping(self, other: Self) -> Self {
        self.wrapping_add(other)
    }
}
impl WrappingAdd for u32 {
    fn wrapping(self, other: Self) -> Self {
        self.wrapping_add(other)
    }
}

/// Restore array using two minimal delta for better BIC compression
pub fn arr_restore_min_w(arr: &mut [u16], mut wlen: usize, min0: u16, wflags: &bit_block) {
    let arr_len = arr.len();
    let mut delta_acc = 0u16;
    let mut min_w_prev = !0u32;
    // process first wave
    for i in 1..wlen {
        arr[i] = arr[i].wrapping_add(min0).wrapping_add(delta_acc);
        delta_acc = delta_acc.wrapping_add(min0);
        min_w_prev = min_w_prev.min(arr[i].wrapping_sub(arr[i - 1]) as u32);
    }
    min_w_prev = min_w_prev.saturating_sub(1);

    // process the rest of the array
    let mut wave = 1;
    let mut i = wlen;
    while i < arr_len {
        if i + wlen > arr_len {
            wlen = arr_len % wlen;
        }
        let w_recalc = test_bit(wflags, wave);
        let mut min_w = !0u32;
        for j in 0..wlen {
            let add = if w_recalc { min_w_prev as u16 } else { min0 };
            arr[i + j] = arr[i + j].wrapping_add(add).wrapping_add(delta_acc);
            delta_acc = delta_acc.wrapping_add(add);
            min_w = min_w.min(arr[i + j].wrapping_sub(arr[i + j - 1]) as u32);
        }
        min_w_prev = if min_w > min0 as u32 { min_w - 1 } else { min0 as u32 };
        wave += 1;
        i += wlen;
    }
}
