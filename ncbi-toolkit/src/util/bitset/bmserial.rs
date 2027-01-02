//! util/bitset/bmserial.h: reading of a serialized bit vector.
//!
//! The original keeps the representation of each block, here the blocks become plain bits first, which are then added to the vector.
//! Not here: the writer, reading of a range, and vectors that refer to others (XOR compression), for which the original needs
//! those others as well. Data that ends early or that has impossible sizes is an error here, while the original reads on.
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
use super::bm::bvector;
use super::bmfunc::*;
use super::encoding::*;
use crate::corelib::ncbiexpt::CException;

const BM_HM_RESIZE: u8 = 1 << 1;
const BM_HM_ID_LIST: u8 = 1 << 2;
const BM_HM_NO_BO: u8 = 1 << 3;
const BM_HM_NO_GAPL: u8 = 1 << 4;
const BM_HM_64_BIT: u8 = 1 << 5;

const set_block_end: u8 = 0;
const set_block_1zero: u8 = 1;
const set_block_1one: u8 = 2;
const set_block_8zero: u8 = 3;
const set_block_8one: u8 = 4;
const set_block_16zero: u8 = 5;
const set_block_16one: u8 = 6;
const set_block_32zero: u8 = 7;
const set_block_32one: u8 = 8;
const set_block_azero: u8 = 9;
const set_block_aone: u8 = 10;
const set_block_bit: u8 = 11;
const set_block_gap: u8 = 14;
const set_block_gapbit: u8 = 15;
const set_block_arrbit: u8 = 16;
const set_block_bit_interval: u8 = 17;
const set_block_arrgap: u8 = 18;
const set_block_bit_1bit: u8 = 19;
const set_block_gap_egamma: u8 = 20;
const set_block_arrgap_egamma: u8 = 21;
const set_block_bit_0runs: u8 = 22;
const set_block_arrgap_egamma_inv: u8 = 23;
const set_block_arrgap_inv: u8 = 24;
const set_block_gap_bienc: u8 = 27;
const set_block_arrgap_bienc: u8 = 28;
const set_block_arrgap_bienc_inv: u8 = 29;
const set_block_arrbit_inv: u8 = 30;
const set_block_arr_bienc: u8 = 31;
const set_block_arr_bienc_inv: u8 = 32;
const set_block_bitgap_bienc: u8 = 33;
const set_block_bit_digest0: u8 = 34;
const set_block_gap_bienc_v2: u8 = 43;
const set_block_arrgap_bienc_v2: u8 = 44;
const set_block_arrgap_bienc_inv_v2: u8 = 45;
const set_nb_bookmark16: u8 = 47;
const set_nb_bookmark24: u8 = 48;
const set_nb_bookmark32: u8 = 49;
const set_nb_sync_mark8: u8 = 50;
const set_nb_sync_mark16: u8 = 51;
const set_nb_sync_mark24: u8 = 52;
const set_nb_sync_mark32: u8 = 53;
const set_nb_sync_mark48: u8 = 54;
const set_nb_sync_mark64: u8 = 55;
const set_sblock_bienc: u8 = 56;
const set_block_arr_bienc_8bh: u8 = 57;
const set_block_gap_bienc_v3: u8 = 61;
const set_block_gap_bienc_v3s: u8 = 62;
const set_block_arr_bienc_v3: u8 = 63;
const set_block_arr_bienc_inv_v3: u8 = 64;
const set_block_arr_bienc_v3s: u8 = 65;
const set_block_arr_bienc_inv_v3s: u8 = 66;
const set_block_gap_egamma_v3: u8 = 67;
const set_sblock_bienc_v3: u8 = 68;
const set_sblock_bienc_gaps_v3: u8 = 69;

/// min_v is 1 char, 8-bit (0 - 16-bit)
const h2f_min_v_8bit: u16 = 1 << 1;
/// max_v is 1 char, 8-bit (0 - 16-bit)
const h2f_max_v_8bit: u16 = 1 << 2;
const h3f_min0_skip: u32 = 1 << 3;
const h3f_min0_8bit: u32 = 1 << 4;
const h3f_min1_8bit: u32 = 1 << 5;
const h3f_min1_skip: u32 = 1 << 6;
/// there are exception lists
const h3f_exceptions: u32 = 1 << 7;
const gap_len_cut_off_v3: usize = 4;

/// 16-bit SB index (8-bit by default)
const sblock_flag_sb16: u32 = 1 << 0;
/// 32-bit SB index
const sblock_flag_sb32: u32 = 1 << 1;
const sblock_flag_sbgamma: u32 = sblock_flag_sb16 | sblock_flag_sb32;
const sblock_flag_min16: u32 = 1 << 2;
const sblock_flag_min24: u32 = 1 << 3;
const sblock_flag_len16: u32 = 1 << 4;
const sblock_flag_max16: u32 = 1 << 5;
const sblock_flag_max24: u32 = 1 << 6;
/// DR compression of ints
const sblock_flag_dr_min: u32 = 1 << 7;

const gap_levels: u32 = 4;
const set_sub_array_size: u32 = 256;
const set_total_blocks: u32 = 65536;
const set_sub_total_bits: u32 = set_sub_array_size * gap_max_bits;

/// `throw std::logic_error(err_msg())`
fn throw_err<T>() -> Result<T, CException> {
    Err(CException::new(file!(), line!(), "std::logic_error", 0, b"BM::Invalid serialization format".to_vec()))
}

/// Adds the bits of a serialized vector to `bv`.
pub fn deserialize(bv: &mut bvector, buf: &[u8]) -> Result<(), CException> {
    let little_endian = 1;
    let mut dec = decoder::new(buf, false);
    let header_flag = dec.get_8();
    let swap = header_flag & BM_HM_NO_BO == 0 && dec.get_8() != little_endian;
    deserializer { id_array_: vec![0; gap_max_bits as usize + 1], ex0_arr_: vec![], ex1_arr_: vec![] }.deserialize(bv, decoder::new(buf, swap))
}

struct deserializer {
    /// the ends of runs or the bits of a block
    id_array_: Vec<u16>,
    ex0_arr_: Vec<u16>,
    ex1_arr_: Vec<u16>,
}

/// `len - 2` and the like, where the original gets a very large number
fn minus(len: usize, n: usize) -> Result<u32, CException> {
    match len.checked_sub(n) {
        Some(x) => Ok(x as u32),
        None => throw_err(),
    }
}

fn decode_mins(bin: &mut bit_in, head_v3: u32) -> (u16, u16) {
    let mut get = |skip, bits8| {
        if head_v3 & skip != 0 {
            0
        } else if head_v3 & bits8 != 0 {
            bin.gamma8() as u16
        } else {
            bin.delta16() as u16
        }
    };
    let min0 = get(h3f_min0_skip, h3f_min0_8bit);
    (min0, get(h3f_min1_skip, h3f_min1_8bit))
}

fn decode_min_max(bin: &mut bit_in, gap_head: u16, head_v3: u32) -> (u16, u16) {
    let min_v = if gap_head & h2f_min_v_8bit != 0 { bin.get_bits(8) } else { bin.get_16_no() } as u16;
    let max_v = if gap_head & h2f_max_v_8bit != 0 { (bin.get_bits(8) << 3) | (head_v3 & 0b111) } else { bin.get_16_no() } as u16;
    // tail correction
    (min_v, 65535 - max_v)
}

impl deserializer {
    /// `read_id_list`: the bits that are set
    fn read_id_list(&mut self, decoder: &mut decoder, block_type: u8, blk: &mut bit_block) -> Result<(), CException> {
        let dst_arr = &mut self.id_array_;
        let len;
        match block_type {
            set_block_arrgap | set_block_arrgap_inv => {
                len = decoder.get_16() as usize;
                decoder.get_16_block(&mut dst_arr[..len]);
            }
            set_block_arrgap_egamma | set_block_arrgap_egamma_inv => {
                let mut bin = bit_in::new(decoder);
                len = bin.gamma() as u16 as usize;
                let mut prev = 0u16;
                for (k, dst) in dst_arr[..len].iter_mut().enumerate() {
                    let bit_idx = bin.gamma() as u16;
                    prev = prev.wrapping_add(if k == 0 { bit_idx.wrapping_sub(1) } else { bit_idx });
                    *dst = prev;
                }
            }
            _ => {
                let (min_v, max_v);
                let mut bin;
                if matches!(block_type, set_block_arrgap_bienc | set_block_arrgap_bienc_inv) {
                    min_v = decoder.get_16();
                    max_v = decoder.get_16();
                    bin = bit_in::new(decoder);
                    len = bin.gamma().wrapping_add(4) as u16 as usize;
                } else {
                    let head = decoder.get_16();
                    min_v = if head & 1 != 0 { decoder.get_8() as u16 } else { decoder.get_16() };
                    let delta = if head & (1 << 1) != 0 { decoder.get_8() as u16 } else { decoder.get_16() };
                    max_v = min_v.wrapping_add(delta);
                    len = (head >> 2) as usize;
                    bin = bit_in::new(decoder);
                }
                let rest = minus(len, 2)?;
                dst_arr[0] = min_v;
                dst_arr[len - 1] = max_v;
                bin.bic_decode_u16(dst_arr, 1, rest, min_v, max_v);
            }
        }
        for bit in &dst_arr[..len] {
            set_bit(blk, *bit as u32);
        }
        Ok(())
    }

    fn read_bic_arr(&mut self, dec: &mut decoder, blk: &mut bit_block, block_type: u8) -> Result<(), CException> {
        let (min_v, max_v);
        match block_type {
            set_block_arr_bienc | set_block_arr_bienc_inv => {
                min_v = dec.get_16();
                max_v = dec.get_16();
            }
            set_block_arr_bienc_8bh => {
                min_v = dec.get_8() as u16;
                max_v = 0u16.wrapping_sub(dec.get_8() as u16);
            }
            set_block_arr_bienc_v3 | set_block_arr_bienc_inv_v3 => {
                self.ex0_arr_.resize(gap_max_bits as usize, 0);
                self.ex1_arr_.resize(gap_max_bits as usize, 0);
                let (arr_r, arr_rl) = (&mut self.ex0_arr_, &mut self.ex1_arr_);
                let mut bin = bit_in::new(dec);
                let (h3f, s_cnt) = bin.decode_array(arr_r, 0);
                for s in &arr_r[..s_cnt as usize] {
                    set_bit(blk, *s as u32);
                }
                if h3f & h3f_ex_arr_ex_EOC == 0 {
                    let (_, r_cnt) = bin.decode_array(arr_r, 0);
                    let (h3f, _) = bin.decode_array(arr_rl, r_cnt);
                    // BIC coder used
                    let ends = h3f & 3 == 1;
                    for (r, rl) in arr_r.iter().zip(arr_rl.iter()).take(r_cnt as usize) {
                        let rl = if ends { rl.wrapping_sub(*r) } else { *rl };
                        or_bit_block(blk, *r as u32, rl as u32 + 1);
                    }
                }
                return Ok(());
            }
            _ => {
                // v3s
                let mut bin = bit_in::new(dec);
                let mut arr_len = bin.delta16s() as u16;
                let need_min_max = bin.get_bits(1) != 0;
                let (mut min_v, mut max_v) = (0, 65535);
                if need_min_max {
                    min_v = bin.delta16s() as u16;
                    arr_len = minus(arr_len as usize, 2)? as u16;
                    max_v = 0u16.wrapping_sub(bin.delta16s() as u16);
                    set_bit(blk, min_v as u32);
                    set_bit(blk, max_v as u32);
                    min_v = min_v.wrapping_add(1);
                    max_v = max_v.wrapping_sub(1);
                }
                bin.bic_decode_u16_bitset(blk, arr_len as u32, min_v, max_v);
                return Ok(());
            }
        }
        let arr_len = dec.get_16() as usize;
        let mut bin = bit_in::new(dec);
        set_bit(blk, min_v as u32);
        set_bit(blk, max_v as u32);
        bin.bic_decode_u16_bitset(blk, minus(arr_len, 2)?, min_v, max_v);
        Ok(())
    }

    /// Bits of a whole row of blocks: their number, and that of the row
    fn read_bic_sb_arr(&mut self, dec: &mut decoder, block_type: u8) -> Result<(Vec<u32>, u32), CException> {
        let (sb_idx, len, min_v, max_v, min0);
        let mut bin;
        if block_type == set_sblock_bienc {
            let sb_flag = dec.get_8() as u32;
            sb_idx = if sb_flag & sblock_flag_sb32 != 0 {
                dec.get_32()
            } else if sb_flag & sblock_flag_sb16 != 0 {
                dec.get_16() as u32
            } else {
                dec.get_8() as u32
            };
            len = if sb_flag & sblock_flag_len16 != 0 { dec.get_16() as usize } else { dec.get_8() as usize };
            let mut get = |bits24, bits16| match (sb_flag & bits24 != 0, sb_flag & bits16 != 0) {
                (true, true) => dec.get_32(),
                (true, false) => dec.get_24(),
                (false, true) => dec.get_16() as u32,
                (false, false) => dec.get_8() as u32,
            };
            min_v = get(sblock_flag_min24, sblock_flag_min16);
            max_v = set_sub_total_bits.wrapping_sub(get(sblock_flag_max24, sblock_flag_max16));
            bin = bit_in::new(dec);
            min0 = if sb_flag & sblock_flag_dr_min == 0 {
                0
            } else if bin.get_bit() != 0 {
                bin.gamma()
            } else {
                bin.get_16_no()
            };
        } else {
            bin = bit_in::new(dec);
            let sb_flag = bin.get_bits(8);
            len = if sb_flag & sblock_flag_len16 != 0 { bin.delta16() } else { bin.get_bits(8) } as usize;
            min_v = match (sb_flag & sblock_flag_min24 != 0, sb_flag & sblock_flag_min16 != 0) {
                (true, true) => 0,
                (true, false) => {
                    let j = bin.gamma();
                    j.wrapping_mul(65536).wrapping_add(bin.get_16_no())
                }
                (false, true) => bin.get_16_no(),
                (false, false) => bin.get_bits(8),
            };
            max_v = set_sub_total_bits.wrapping_sub(match (sb_flag & sblock_flag_max24 != 0, sb_flag & sblock_flag_max16 != 0) {
                (true, true) => 0,
                (true, false) => bin.get_24_no(),
                (false, true) => bin.get_16_no(),
                (false, false) => bin.get_bits(8),
            });
            min0 = if sb_flag & sblock_flag_dr_min == 0 {
                0
            } else {
                match bin.gamma() {
                    1 => bin.gamma(),
                    2 => bin.get_bits(8),
                    3 => bin.get_16_no(),
                    _ => 0,
                }
            };
            sb_idx = if sb_flag & sblock_flag_sbgamma == sblock_flag_sbgamma {
                bin.gamma() - 1
            } else if sb_flag & sblock_flag_sb32 != 0 {
                bin.get_32_no()
            } else if sb_flag & sblock_flag_sb16 != 0 {
                bin.get_16_no()
            } else {
                bin.get_bits(8)
            };
        }
        let rest = minus(len, 2)?;
        let mut dst_arr = vec![0; len];
        dst_arr[0] = min_v;
        dst_arr[len - 1] = max_v;
        if block_type == set_sblock_bienc {
            bin.bic_decode_u32_cm(&mut dst_arr, 1, rest, min_v, max_v);
        } else {
            bin.bic_decode_u32_cm(&mut dst_arr, 1, rest, min_v.wrapping_add(1), max_v.wrapping_sub(1));
        }
        if min0 != 0 {
            arr_restore_min(&mut dst_arr, min0);
        }
        Ok((dst_arr, sb_idx))
    }

    fn read_bic_gap(&mut self, dec: &mut decoder, blk: &mut bit_block) -> Result<(), CException> {
        let head = dec.get_8();
        let arr_len = dec.get_16() as usize;
        let min_v = dec.get_16();
        let rest = minus(arr_len, 2)?;
        let id_array = &mut self.id_array_;
        id_array[0] = head as u16;
        id_array[1] = min_v;
        id_array[arr_len] = 65535;
        bit_in::new(dec).bic_decode_u16(id_array, 2, rest, min_v, 65535);
        gap_add_to_bitset(blk, id_array, arr_len);
        Ok(())
    }

    fn read_digest0_block(dec: &mut decoder, block: &mut bit_block) {
        const set_block_digest_wave_size: usize = 32;
        let d0 = dec.get_64();
        for (wave, words) in block.as_chunks_mut::<set_block_digest_wave_size>().0.iter_mut().enumerate() {
            if d0 & (1 << wave) != 0 {
                for word in words {
                    *word |= dec.get_32();
                }
            }
        }
    }

    fn read_0runs_block(dec: &mut decoder, blk: &mut bit_block) -> Result<(), CException> {
        let mut run_type = dec.get_8() != 0;
        let mut j = 0;
        while j < set_block_size {
            let run_length = dec.get_16() as usize;
            if run_type {
                let Some(run) = blk.get_mut(j..j + run_length) else { return throw_err() };
                for word in run {
                    *word = dec.get_32();
                }
            }
            j += run_length;
            run_type = !run_type;
            if dec.m_Bad {
                return throw_err();
            }
        }
        Ok(())
    }

    /// The blocks that `read_gap_block()` reads as the ends of runs
    fn read_gap_block(&mut self, decoder: &mut decoder, block_type: u8, blk: &mut bit_block) -> Result<(), CException> {
        let dst_block = &mut self.id_array_;
        // clears the flags
        let clear = |gap_head: u16| gap_head & !(3 << 1);
        let len;
        match block_type {
            set_block_gap | set_block_gapbit => {
                dst_block[0] = decoder.get_16();
                len = (dst_block[0] >> 3) as usize;
                minus(len, 1)?;
                decoder.get_16_block(&mut dst_block[1..len]);
            }
            set_block_gap_egamma => {
                dst_block[0] = decoder.get_16();
                len = (dst_block[0] >> 3) as usize;
                minus(len, 2)?;
                let mut bin = bit_in::new(decoder);
                let mut gap_sum = (bin.gamma() as u16).wrapping_sub(1);
                dst_block[1] = gap_sum;
                for dst in &mut dst_block[2..len] {
                    gap_sum = gap_sum.wrapping_add(bin.gamma() as u16);
                    *dst = gap_sum;
                }
            }
            set_block_gap_bienc => {
                dst_block[0] = decoder.get_16();
                len = (dst_block[0] >> 3) as usize;
                let min_v = decoder.get_16();
                dst_block[1] = min_v;
                bit_in::new(decoder).bic_decode_u16(dst_block, 2, minus(len, 2)?, min_v, 65535);
            }
            set_block_gap_bienc_v2 | set_block_gap_bienc_v3s => {
                let v2 = block_type == set_block_gap_bienc_v2;
                let (min_v, max_v, gap_head);
                let mut bin;
                if v2 {
                    gap_head = decoder.get_16();
                    min_v = if gap_head & h2f_min_v_8bit != 0 { decoder.get_8() as u16 } else { decoder.get_16() };
                    max_v = 65535 - if gap_head & h2f_max_v_8bit != 0 { decoder.get_8() as u16 } else { decoder.get_16() };
                    bin = bit_in::new(decoder);
                } else {
                    bin = bit_in::new(decoder);
                    gap_head = bin.delta16s() as u16;
                    min_v = if gap_head & h2f_min_v_8bit != 0 { bin.gamma8() } else { bin.get_16_no() } as u16;
                    max_v = 65535 - if gap_head & h2f_max_v_8bit != 0 { bin.gamma8() } else { bin.get_16_no() } as u16;
                }
                len = (gap_head >> 3) as usize;
                let rest = minus(len, 3)?;
                dst_block[0] = clear(gap_head);
                dst_block[1] = min_v;
                bin.bic_decode_u16(dst_block, 2, rest, min_v, max_v);
                dst_block[len - 1] = max_v;
            }
            set_block_gap_bienc_v3 => {
                let mut bin = bit_in::new(decoder);
                let head_v3 = bin.get_bits(8);
                let gap_head = bin.delta16s() as u16;
                len = (gap_head >> 3) as usize;
                dst_block[0] = clear(gap_head);
                minus(len, 1)?;
                if head_v3 & h3f_exceptions != 0 && len < gap_len_cut_off_v3 {
                    if len > 1 {
                        dst_block[1] = bin.delta16s() as u16;
                        for k in 2..len {
                            dst_block[k] = dst_block[k - 1].wrapping_add(bin.delta16s() as u16);
                        }
                    }
                } else {
                    let (min_v, max_v) = decode_min_max(&mut bin, gap_head, head_v3);
                    let rest = minus(len, 3)?;
                    dst_block[1] = min_v;
                    let (min0, min1) = decode_mins(&mut bin, head_v3);
                    bin.bic_decode_u16(dst_block, 2, rest, min_v.wrapping_add(1), max_v);
                    dst_block[len - 1] = max_v.wrapping_add(1);
                    gap_restore_mins(dst_block, min0, min1);
                }
                dst_block[len] = (gap_max_bits - 1) as u16;
                gap_add_to_bitset(blk, dst_block, len);
                if head_v3 & h3f_exceptions != 0 {
                    self.ex0_arr_.resize(gap_max_bits as usize, 0);
                    // one or two lists
                    for _ in 0..2 {
                        let (h3f, ex0_cnt) = bin.decode_array(&mut self.ex0_arr_, 0);
                        for k in &self.ex0_arr_[..ex0_cnt as usize] {
                            if h3f & h3f_ex_arr_1 != 0 {
                                set_bit(blk, *k as u32);
                            } else {
                                clear_bit(blk, *k as u32);
                            }
                        }
                        if h3f & h3f_ex_arr_ex_EOC != 0 {
                            break;
                        }
                    }
                }
                return Ok(());
            }
            _ => {
                // set_block_gap_egamma_v3
                let mut bin = bit_in::new(decoder);
                let n = bin.gamma().wrapping_add(1);
                if n >= gap_max_bits {
                    return throw_err();
                }
                len = n as usize;
                dst_block[0] = bin.get_bit() as u16;
                let use_gamma = bin.get_bit() != 0;
                if use_gamma {
                    dst_block[1] = bin.gamma8() as u16;
                    for i in 2..len {
                        dst_block[i] = dst_block[i - 1].wrapping_add(bin.gamma8() as u16);
                    }
                } else {
                    for dst in &mut dst_block[1..len] {
                        *dst = bin.get_16_no() as u16;
                    }
                }
            }
        }
        dst_block[len] = (gap_max_bits - 1) as u16;
        gap_add_to_bitset(blk, dst_block, len);
        Ok(())
    }

    /// One block of any kind that has its bits
    fn decode_block(&mut self, btype: u8, dec: &mut decoder, blk: &mut bit_block) -> Result<(), CException> {
        match btype {
            set_block_bit => {
                for word in blk.iter_mut() {
                    *word = dec.get_32();
                }
            }
            set_block_bit_1bit => set_bit(blk, dec.get_16() as u32),
            set_block_bit_0runs => Self::read_0runs_block(dec, blk)?,
            set_block_bit_interval => {
                let head_idx = dec.get_16() as usize;
                let tail_idx = dec.get_16() as usize;
                let Some(words) = blk.get_mut(head_idx..=tail_idx) else { return throw_err() };
                for word in words {
                    *word = dec.get_32();
                }
            }
            set_block_arrbit | set_block_arrbit_inv => {
                for _ in 0..dec.get_16() {
                    set_bit(blk, dec.get_16() as u32);
                }
            }
            set_block_gap | set_block_gapbit | set_block_gap_egamma | set_block_gap_bienc | set_block_gap_bienc_v2 | set_block_gap_bienc_v3 | set_block_gap_bienc_v3s | set_block_gap_egamma_v3 => {
                self.read_gap_block(dec, btype, blk)?
            }
            set_block_arrgap | set_block_arrgap_inv | set_block_arrgap_egamma | set_block_arrgap_egamma_inv | set_block_arrgap_bienc | set_block_arrgap_bienc_inv | set_block_arrgap_bienc_v2 | set_block_arrgap_bienc_inv_v2 => {
                self.read_id_list(dec, btype, blk)?
            }
            set_block_arr_bienc | set_block_arr_bienc_8bh | set_block_arr_bienc_v3 | set_block_arr_bienc_v3s | set_block_arr_bienc_inv | set_block_arr_bienc_inv_v3 | set_block_arr_bienc_inv_v3s => {
                self.read_bic_arr(dec, blk, btype)?
            }
            set_block_bitgap_bienc => self.read_bic_gap(dec, blk)?,
            set_block_bit_digest0 => Self::read_digest0_block(dec, blk),
            // unknown block type, one of another vector or of 64 bits
            _ => return throw_err(),
        }
        if matches!(
            btype,
            set_block_arrbit_inv
                | set_block_arrgap_inv
                | set_block_arrgap_egamma_inv
                | set_block_arrgap_bienc_inv
                | set_block_arrgap_bienc_inv_v2
                | set_block_arr_bienc_inv
                | set_block_arr_bienc_inv_v3
                | set_block_arr_bienc_inv_v3s
        ) {
            bit_invert(blk);
        }
        Ok(())
    }

    fn deserialize(&mut self, bv: &mut bvector, mut dec: decoder) -> Result<(), CException> {
        let dec = &mut dec;
        // Reading the serialization header
        let header_flag = dec.get_8();
        if header_flag & BM_HM_NO_BO == 0 {
            dec.get_8();
        }
        if header_flag & BM_HM_64_BIT != 0 {
            // 64-bit address vector cannot read on 32
            return throw_err();
        }
        if header_flag & BM_HM_ID_LIST != 0 {
            // special case: the next comes plain list of integers
            if header_flag & BM_HM_RESIZE != 0 {
                let bv_size = dec.get_32();
                if bv_size > bv.size() {
                    bv.resize(bv_size);
                }
            }
            for _ in 0..dec.get_32() {
                let idx = dec.get_32();
                if dec.m_Bad {
                    return throw_err();
                }
                bv.set(idx);
            }
            return if dec.m_Bad { throw_err() } else { Ok(()) };
        }
        if header_flag & BM_HM_NO_GAPL == 0 {
            // read GAP levels
            for _ in 0..gap_levels {
                dec.get_16();
            }
        }
        if header_flag & BM_HM_RESIZE != 0 {
            let bv_size = dec.get_32();
            if bv_size > bv.size() {
                bv.resize(bv_size);
            }
        }

        let mut bookmark_idx = 0u32;
        let mut nb_i = 0u32;
        let mut blk = new_bit_block();
        while nb_i < set_total_blocks {
            let btype = dec.get_8();
            if dec.m_Bad {
                return throw_err();
            }
            if btype & (1 << 7) != 0 {
                // short zero-run packed here
                nb_i += (btype & !(1 << 7)) as u32;
                continue;
            }
            match btype {
                set_block_azero | set_block_end => nb_i = set_total_blocks,
                set_block_1zero => nb_i += 1,
                set_block_8zero => nb_i = nb_i.saturating_add(dec.get_8() as u32),
                set_block_16zero => nb_i = nb_i.saturating_add(dec.get_16() as u32),
                set_block_32zero => nb_i = nb_i.saturating_add(dec.get_32()),
                set_block_aone => {
                    bv.set_range_no_check(nb_i * gap_max_bits, u32::MAX);
                    nb_i = set_total_blocks;
                }
                set_block_1one => {
                    bv.set_range_no_check(nb_i * gap_max_bits, nb_i * gap_max_bits + (gap_max_bits - 1));
                    nb_i += 1;
                }
                set_block_8one | set_block_16one | set_block_32one => {
                    let full_blocks = match btype {
                        set_block_8one => dec.get_8() as u32,
                        set_block_16one => dec.get_16() as u32,
                        _ => dec.get_32(),
                    };
                    if full_blocks == 0 || full_blocks > set_total_blocks - nb_i {
                        return throw_err();
                    }
                    let from = nb_i * gap_max_bits;
                    bv.set_range_grow(from, from + (full_blocks * gap_max_bits).wrapping_sub(1));
                    nb_i += full_blocks;
                }
                // super-block encodings
                set_sblock_bienc | set_sblock_bienc_v3 => {
                    let (arr, sb) = self.read_bic_sb_arr(dec, btype)?;
                    if dec.m_Bad {
                        return throw_err();
                    }
                    let from = sb.wrapping_mul(set_sub_total_bits);
                    for idx in arr {
                        let idx = from.wrapping_add(idx);
                        bv.set_range_no_check(idx, idx);
                    }
                    nb_i += set_sub_array_size - nb_i % set_sub_array_size;
                }
                set_sblock_bienc_gaps_v3 => nb_i += set_sub_array_size - nb_i % set_sub_array_size,
                // bookmarks and skip jumps
                set_nb_bookmark32 | set_nb_bookmark24 | set_nb_bookmark16 => {
                    bookmark_idx = nb_i;
                    match btype {
                        set_nb_bookmark32 => dec.get_32(),
                        set_nb_bookmark24 => dec.get_24(),
                        _ => dec.get_16() as u32,
                    };
                }
                set_nb_sync_mark8 | set_nb_sync_mark16 | set_nb_sync_mark24 | set_nb_sync_mark32 | set_nb_sync_mark48 | set_nb_sync_mark64 => {
                    let nb_sync = match btype {
                        set_nb_sync_mark8 => dec.get_8() as u32,
                        set_nb_sync_mark16 => dec.get_16() as u32,
                        set_nb_sync_mark24 => dec.get_24(),
                        set_nb_sync_mark32 => dec.get_32(),
                        set_nb_sync_mark48 => dec.get_48() as u32,
                        _ => dec.get_64() as u32,
                    };
                    if nb_i != bookmark_idx.wrapping_add(nb_sync) {
                        return throw_err();
                    }
                }
                _ => {
                    blk.fill(0);
                    self.decode_block(btype, dec, &mut blk)?;
                    if dec.m_Bad {
                        return throw_err();
                    }
                    let base = nb_i * gap_max_bits;
                    for_each_run(&blk, |run| bv.set_range_no_check(base + run.start, base + (run.end - 1)));
                    nb_i += 1;
                }
            }
        }
        if dec.m_Bad {
            return throw_err();
        }
        Ok(())
    }
}
