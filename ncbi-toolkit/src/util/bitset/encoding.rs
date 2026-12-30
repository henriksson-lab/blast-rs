//! util/bitset/encoding.h: reading of bytes and bits.
//!
//! Only the readers, and of `bit_in` only what the deserializer calls. In contrast to the original, reading beyond the end
//! or writing outside of an array gives zeros or nothing and sets `m_Bad`, which the deserializer reports.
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
use super::bmfunc::*;

const h3f_ex_upper2: u32 = 1 | (1 << 1);
/// array of 1s (otherwise 0s)
pub const h3f_ex_arr_1: u32 = 1 << 4;
/// use gamma code for size
const h3f_use_gamma: u32 = 1 << 3;
/// End-of-Chain
pub const h3f_ex_arr_ex_EOC: u32 = 1 << 5;
/// min0 is zero somehow
const h3f_ex_arr_min0_0: u32 = 1 << 6;
/// min-max range used to encode
const h3f_ex_minmax_v: u32 = 1 << 7;
/// nothing encoded, no-operation
const h3f_ex_noop: u32 = 1 << 7;
/// zero correction
const h3f_ex_gamma_zero_correct: u32 = 1 << 7;
const wcnt_cutoff: u32 = 15;

/// `decoder`, and with `m_Swap` `decoder_little_endian`, which is for the other byte order
pub struct decoder<'a> {
    buf_: &'a [u8],
    m_Swap: bool,
    pub m_Bad: bool,
}

impl<'a> decoder<'a> {
    pub fn new(buf: &'a [u8], swap: bool) -> Self {
        decoder { buf_: buf, m_Swap: swap, m_Bad: false }
    }

    fn get<const N: usize>(&mut self) -> [u8; N] {
        match self.buf_.split_first_chunk() {
            Some((a, rest)) => {
                self.buf_ = rest;
                *a
            }
            None => {
                self.m_Bad = true;
                self.buf_ = &[];
                [0; N]
            }
        }
    }

    pub fn get_8(&mut self) -> u8 {
        self.get::<1>()[0]
    }

    pub fn get_16(&mut self) -> u16 {
        let a = self.get();
        if self.m_Swap { u16::from_be_bytes(a) } else { u16::from_le_bytes(a) }
    }

    pub fn get_24(&mut self) -> u32 {
        let [a, b, c] = self.get();
        u32::from_le_bytes([a, b, c, 0])
    }

    pub fn get_32(&mut self) -> u32 {
        let a = self.get();
        if self.m_Swap { u32::from_be_bytes(a) } else { u32::from_le_bytes(a) }
    }

    pub fn get_48(&mut self) -> u64 {
        let [a, b, c, d, e, f] = self.get();
        u64::from_le_bytes([a, b, c, d, e, f, 0, 0])
    }

    pub fn get_64(&mut self) -> u64 {
        let mut a: [u8; 8] = self.get();
        if self.m_Swap {
            // as in the original, which leaves the first byte where it is
            a[1..].reverse();
        }
        u64::from_le_bytes(a)
    }

    /// `get_16(s, count)`
    pub fn get_16_block(&mut self, s: &mut [u16]) {
        for x in s {
            *x = self.get_16();
        }
    }
}

pub struct bit_in<'d, 'a> {
    pub src_: &'d mut decoder<'a>,
    /// Bits used in the accumulator
    used_bits_: u32,
    /// read bit accumulator
    accum_: u32,
}

impl<'d, 'a> bit_in<'d, 'a> {
    pub fn new(decoder: &'d mut decoder<'a>) -> Self {
        bit_in { src_: decoder, used_bits_: 32, accum_: 0 }
    }

    fn store(&mut self, arr: &mut [u16], i: usize, value: u32) {
        match arr.get_mut(i) {
            Some(x) => *x = value as u16,
            None => self.src_.m_Bad = true,
        }
    }

    pub fn gamma(&mut self) -> u32 {
        let mut acc = self.accum_;
        let mut used = self.used_bits_;
        if used == 32 {
            acc = self.src_.get_32();
            used = 0;
        }
        let mut zero_bits = 0;
        while acc == 0 {
            zero_bits += 32 - used;
            used = 0;
            acc = self.src_.get_32();
            if self.src_.m_Bad {
                return 1;
            }
        }
        let first_bit_idx = acc.trailing_zeros();
        acc >>= first_bit_idx;
        zero_bits += first_bit_idx;
        used += first_bit_idx;
        if used == 32 {
            acc = self.src_.get_32();
            used = 1;
        } else {
            used += 1;
        }
        acc >>= 1;
        if zero_bits > 31 {
            self.src_.m_Bad = true;
            return 1;
        }
        self.accum_ = acc;
        self.used_bits_ = used;
        // the bits below the highest one
        if zero_bits == 0 { 1 } else { self.get_bits(zero_bits) | (1 << zero_bits) }
    }

    pub fn gamma8(&mut self) -> u32 {
        match self.gamma() {
            1 => self.gamma(),
            2 => self.get_bits(8),
            3 => self.delta16(),
            _ => 0,
        }
    }

    pub fn delta16(&mut self) -> u32 {
        match self.gamma() {
            1 => 511 - self.get_bits(8),
            2 => 512 + 255 - self.get_bits(8),
            3 => 512 + 256 + 255 - self.get_bits(8),
            _ => self.get_16_no(),
        }
    }

    pub fn delta16s(&mut self) -> u32 {
        if self.get_bit() != 0 { self.delta16() } else { self.get_bits(8) }
    }

    pub fn get_16_no(&mut self) -> u32 {
        let lo = self.get_bits(8);
        let hi = self.get_bits(8);
        lo | (hi << 8)
    }

    pub fn get_24_no(&mut self) -> u32 {
        let v = self.get_16_no();
        v | (self.get_bits(8) << 16)
    }

    pub fn get_32_no(&mut self) -> u32 {
        let v = self.get_16_no();
        v | (self.get_16_no() << 16)
    }

    /// from 1 to 32 bits
    pub fn get_bits(&mut self, count: u32) -> u32 {
        let maskFF = !0u32;
        let free_bits = 32 - self.used_bits_;
        if count <= free_bits {
            let value = self.accum_ & (maskFF >> (32 - count));
            self.accum_ = self.accum_.checked_shr(count).unwrap_or(0);
            self.used_bits_ += count;
            return value;
        }
        let value = if free_bits == 0 { 0 } else { self.accum_ };
        let acc = self.src_.get_32();
        let used = count - free_bits;
        self.accum_ = acc.checked_shr(used).unwrap_or(0);
        self.used_bits_ = used;
        value | ((acc & (maskFF >> (32 - used))) << free_bits)
    }

    pub fn get_bit(&mut self) -> u32 {
        self.get_bits(1)
    }

    /// The part that all `bic_decode_..._cm()` have in common: the value in the middle
    fn x_bic_decode_value(&mut self, sz: u32, lo: u32, hi: u32) -> u32 {
        let mut val = hi.wrapping_sub(lo).wrapping_sub(sz).wrapping_add(1);
        if val != 0 {
            let logv = bit_scan_reverse32(val.wrapping_add(1));
            let c = ((1u64 << (logv + 1)) as u32).wrapping_sub(val).wrapping_sub(1);
            let half_c = (c >> 1) as i64;
            let half_r = (val >> 1) as i64;
            let lo1 = half_r - half_c - (val.wrapping_add(1) & 1) as i64;
            let hi1 = half_r + half_c + 1;
            val = if logv == 0 { 0 } else { self.get_bits(logv) };
            if val as i64 <= lo1 || val as i64 >= hi1 {
                val = val.wrapping_add(self.get_bit() << logv);
            }
        }
        val.wrapping_add(lo).wrapping_add(sz >> 1)
    }

    /// `bic_decode_u32_cm(&arr[first], sz, lo, hi)`
    pub fn bic_decode_u32_cm(&mut self, arr: &mut [u32], mut first: usize, mut sz: u32, mut lo: u32, hi: u32) {
        loop {
            if self.src_.m_Bad {
                return;
            }
            let val = self.x_bic_decode_value(sz, lo, hi);
            let mid_idx = sz >> 1;
            match arr.get_mut(first + mid_idx as usize) {
                Some(x) => *x = val,
                None => self.src_.m_Bad = true,
            }
            if sz <= 1 {
                return;
            }
            self.bic_decode_u32_cm(arr, first, mid_idx, lo, val.wrapping_sub(1));
            first += mid_idx as usize + 1;
            sz -= mid_idx + 1;
            lo = val.wrapping_add(1);
            if sz == 0 {
                return;
            }
        }
    }

    /// `bic_decode_u16(&arr[first], sz, lo, hi)`
    pub fn bic_decode_u16(&mut self, arr: &mut [u16], mut first: usize, mut sz: u32, mut lo: u16, hi: u16) {
        while sz != 0 && !self.src_.m_Bad {
            let val = self.x_bic_decode_value(sz, lo as u32, hi as u32);
            let mid_idx = sz >> 1;
            self.store(arr, first + mid_idx as usize, val);
            if sz <= 1 {
                return;
            }
            self.bic_decode_u16(arr, first, mid_idx, lo, val.wrapping_sub(1) as u16);
            first += mid_idx as usize + 1;
            sz -= mid_idx + 1;
            lo = val.wrapping_add(1) as u16;
        }
    }

    pub fn bic_decode_u16_bitset(&mut self, block: &mut bit_block, mut sz: u32, mut lo: u16, hi: u16) {
        while sz != 0 && !self.src_.m_Bad {
            let val = self.x_bic_decode_value(sz, lo as u32, hi as u32);
            let mid_idx = sz >> 1;
            set_bit(block, val);
            if sz <= 1 {
                return;
            }
            self.bic_decode_u16_bitset(block, mid_idx, lo, val.wrapping_sub(1) as u16);
            sz -= mid_idx + 1;
            lo = val.wrapping_add(1) as u16;
        }
    }

    /// Returns the flags and the number of values.
    pub fn decode_array(&mut self, arr: &mut [u16], default_sz: u32) -> (u32, u32) {
        let h3_flag = self.get_bits(8);
        if h3_flag & h3f_ex_upper2 == h3f_ex_upper2 {
            if h3_flag & h3f_ex_noop != 0 {
                return (h3_flag, 0);
            }
            // single value
            let value = if h3_flag & h3f_ex_arr_min0_0 != 0 {
                0
            } else if h3_flag & h3f_use_gamma != 0 {
                self.gamma()
            } else {
                self.get_16_no()
            };
            self.store(arr, 0, value);
            return (h3_flag, 1);
        }
        // BIC-DR or gamma
        let sz = if default_sz != 0 {
            default_sz
        } else if h3_flag & h3f_use_gamma != 0 {
            self.gamma8() + 1
        } else {
            self.delta16()
        };
        if sz as usize > arr.len() || sz == 0 {
            self.src_.m_Bad = true;
            return (h3_flag, 0);
        }
        let min0 = if h3_flag & h3f_ex_arr_min0_0 != 0 { 0 } else { self.gamma() as u16 };
        let zero_correct = h3_flag & h3f_ex_gamma_zero_correct != 0;
        if h3_flag & h3f_ex_upper2 == 0 {
            // delta-gamma
            arr[0] = if zero_correct { 0 } else { self.gamma() as u16 };
            for i in 1..sz as usize {
                let delta = self.gamma() as u16;
                arr[i] = arr[i - 1].wrapping_add(delta).wrapping_add(min0);
            }
        } else if h3_flag & (1 << 1) != 0 {
            // gamma decode
            for x in &mut arr[..sz as usize] {
                *x = (self.gamma() as u16).wrapping_sub(zero_correct as u16).wrapping_add(min0);
            }
        } else {
            // BIC-DR decode
            let (mut min_v, mut max_v, mut s, mut first) = (0, 65535, sz, 0);
            if h3_flag & h3f_ex_minmax_v != 0 {
                min_v = self.get_16_no() as u16;
                max_v = self.get_16_no() as u16;
                arr[0] = min_v;
                arr[sz as usize - 1] = max_v;
                if sz == 2 {
                    return (h3_flag, sz);
                }
                min_v = min_v.wrapping_add(1);
                max_v = max_v.wrapping_sub(1);
                s = s.saturating_sub(2);
                first = 1;
            }
            self.bic_decode_u16(arr, first, s, min_v, max_v);
            let use_wdr = self.get_bit();
            if use_wdr != 0 {
                let mut tb_wflags = new_bit_block();
                let win_size = self.gamma();
                let wcnt = self.gamma().wrapping_add(wcnt_cutoff - 1);
                let win_size = win_size.wrapping_add(9).wrapping_mul(2);
                if win_size == 0 || win_size > sz {
                    self.src_.m_Bad = true;
                    return (h3_flag, 0);
                }
                let max_wd = sz / win_size + 1;
                self.bic_decode_u16_bitset(&mut tb_wflags, wcnt, 1, max_wd as u16);
                arr_restore_min_w(&mut arr[..sz as usize], win_size as usize, min0, &tb_wflags);
            } else if min0 != 0 {
                arr_restore_min(&mut arr[..sz as usize], min0);
            }
        }
        (h3_flag, sz)
    }
}
