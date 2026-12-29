//! algo/winmask/seq_masker_util: helpers for words of bases, two bits each. Left out: `BitCount`.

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

/// Compute a hash code of a unit: the hash key and the rest of the unit
#[inline]
pub fn hash_code(unit: u32, k: u8, roff: u8) -> (u32, u8) {
    ((unit >> roff) & ((1u32 << k) - 1), (((unit as u64 >> (roff + k)) as u32).wrapping_shl(roff as u32).wrapping_add(unit & ((1u32 << roff) - 1))) as u8)
}
