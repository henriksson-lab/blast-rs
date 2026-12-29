//! algo/winmask/seq_masker_util: helpers for words of bases, two bits each

/// Count the bits with a given value
pub fn bit_count(mask: u32, bit_value: u8) -> u8 {
    if bit_value == 0 {
        bit_count(!mask, 1)
    } else {
        let mut result = 0;
        for i in 0..32 {
            if (1u64 << i) & mask as u64 != 0 {
                result += 1;
            }
        }
        result
    }
}

/// Reverse complement of a unit of `size` bases
#[inline]
pub fn reverse_complement(seq: u32, size: u8) -> u32 {
    let mut result = 0u32;
    for i in 0..size as u32 {
        let letter = !(((seq >> (2 * i)) & 0x3) | !0x3);
        result = (result << 2) | letter;
    }
    result
}

/// Compute a hash code of a unit: the hash key and the rest of the unit. In the original the shift by `roff + k` is
/// undefined if this is 32, which units of 16 bases can have. The processors then don't shift at all, as here, and files
/// with counts depend on it.
#[inline]
pub fn hash_code(unit: u32, k: u8, roff: u8) -> (u32, u8) {
    ((unit >> roff) & ((1u32 << k) - 1), ((unit.wrapping_shr((roff + k) as u32) << roff).wrapping_add(unit & ((1u32 << roff) - 1))) as u8)
}
