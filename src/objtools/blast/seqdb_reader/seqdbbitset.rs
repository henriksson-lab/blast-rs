//! objtools/blast/seqdb_reader/seqdbbitset: set of OIDs.

type TByte = u8;
const eWordBits: usize = 8;
const eWordShift: usize = 3;
const eWordMask: usize = eWordBits - 1;

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum ESpecialCase {
    /// Normal OID list.
    eNone,
    /// All OIDs are set.
    eAllSet,
    /// All OIDs are clear.
    eAllClear,
}
use ESpecialCase::*;

/// Bit set for the OIDs from `m_start` up to `m_end`. The first OID is the high bit of a byte.
pub struct CSeqDB_BitSet {
    m_start: usize,
    m_end: usize,
    m_special: ESpecialCase,
    m_bits: Vec<TByte>,
}

impl CSeqDB_BitSet {
    /// An empty bit set object.
    pub fn new() -> Self {
        CSeqDB_BitSet { m_start: 0, m_end: 0, m_special: eNone, m_bits: Vec::new() }
    }

    /// The special cases don't store any bits.
    pub fn from_range(start: usize, end: usize, sp: ESpecialCase) -> Self {
        let mut b = CSeqDB_BitSet { m_start: start, m_end: end, m_special: sp, m_bits: Vec::new() };
        if sp == eNone {
            b.x_alloc(end - start);
        }
        b
    }

    /// Bits from memory. What it does not cover is clear.
    pub fn from_bytes(start: usize, end: usize, p: &[TByte]) -> Self {
        let mut b = Self::from_range(start, end, eNone);
        let bytes = b.m_bits.len().min(p.len());
        b.m_bits[..bytes].copy_from_slice(&p[..bytes]);
        b
    }

    fn x_alloc(&mut self, bits: usize) {
        self.m_bits.resize((bits + eWordBits - 1) >> eWordShift, 0);
    }

    pub fn set_bit(&mut self, mut index: usize) {
        debug_assert!(self.m_special == eNone);
        debug_assert!(index >= self.m_start);
        debug_assert!(index < self.m_end);

        index -= self.m_start;

        let vx = index >> eWordShift;
        let wx = index & eWordMask;

        self.m_bits[vx] |= 0x80 >> wx;
    }

    pub fn clear_bit(&mut self, mut index: usize) {
        debug_assert!(self.m_special == eNone);
        debug_assert!(index >= self.m_start);
        debug_assert!(index < self.m_end);

        index -= self.m_start;

        let vx = index >> eWordShift;
        let wx = index & eWordMask;

        self.m_bits[vx] &= !(0x80 >> wx);
    }

    /// Check if a bit is true or find the next bit that is; false if there is none.
    pub fn check_or_find_bit(&self, index: &mut usize) -> bool {
        if *index < self.m_start {
            *index = self.m_start;
        }

        if *index >= self.m_end {
            return false;
        }

        if self.m_special == eAllSet {
            return true;
        }

        if self.m_special == eAllClear {
            return false;
        }

        let nwords = self.m_bits.len();

        let mut ix = *index - self.m_start;
        let mut vx = ix >> eWordShift;
        let vx0 = vx;

        while vx < nwords && self.m_bits[vx] == 0 {
            vx += 1;
        }

        if vx != vx0 {
            ix = vx << eWordShift;
        }

        debug_assert!((ix + self.m_start) >= *index);

        let bitcount = self.m_end - self.m_start;

        while ix < bitcount {
            vx = ix >> eWordShift;
            let wx = ix & eWordMask;

            if self.m_bits[vx] & (0x80 >> wx) != 0 {
                break;
            }

            ix += 1;
        }

        if ix < bitcount {
            *index = ix + self.m_start;
            return true;
        }

        false
    }

    /// Set this to the union of both. If `consume`, `other` may be left with anything.
    pub fn union_with(&mut self, other: &mut CSeqDB_BitSet, consume: bool) {
        if other.m_special == eAllClear {
            // No change.
            return;
        }

        if self.m_special == eAllClear {
            // Result is just `other`.
            self.x_copy(other, consume);
            return;
        }

        if other.m_start >= self.m_start && other.m_end <= self.m_end && self.m_special == eAllSet {
            // This covers all of `other`.
            return;
        }

        if other.m_start <= self.m_start && other.m_end >= self.m_end && other.m_special == eAllSet {
            // `other` covers all of this.
            self.x_copy(other, consume);
            return;
        }

        // Adjust the range; turn the special cases into real bits.
        self.x_normalize(other.m_start, other.m_end);

        match other.m_special {
            eAllSet => self.assign_bit_range(other.m_start, other.m_end, true),
            eNone => self.x_copy_bits(other),
            eAllClear => debug_assert!(false),
        }
    }

    /// Set this to the intersection of both. If `consume`, `other` may be left with anything.
    pub fn intersect_with(&mut self, other: &mut CSeqDB_BitSet, consume: bool) {
        if self.m_special == eAllClear {
            // Already empty.
            return;
        }

        if other.m_special == eAllClear {
            self.x_copy(other, consume);
            return;
        }

        if self.m_special == eAllSet && other.m_special == eAllSet {
            let start = self.m_start.max(other.m_start);
            let end = self.m_end.min(other.m_end);

            if start >= end {
                // The ranges don't intersect.
                self.m_special = eAllClear;
            } else {
                // The resulting range is where they overlap.
                self.m_start = start;
                self.m_end = end;
            }
            return;
        }

        if other.m_special == eAllSet || self.m_special == eAllSet {
            // All-set intersected with a normal bit set: trim the normal one to the range.
            let mut result = CSeqDB_BitSet::new();
            let mut range = CSeqDB_BitSet::new();

            if self.m_special == eAllSet {
                result.x_copy(other, consume);
                range.x_copy(self, true);
            } else {
                self.swap(&mut result);
                range.x_copy(other, consume);
            }

            if result.m_start < range.m_start {
                result.assign_bit_range(result.m_start, range.m_start, false);
            }

            if result.m_end > range.m_end {
                result.assign_bit_range(range.m_end, result.m_end, false);
            }

            self.swap(&mut result);
            return;
        }

        // Two normal sets.
        if self.m_start == other.m_start && self.m_bits.len() == other.m_bits.len() {
            for (dst, src) in self.m_bits.iter_mut().zip(&other.m_bits) {
                *dst &= *src;
            }
            return;
        }

        // Any other combination, bit by bit.
        let mut i = 0;
        while self.check_or_find_bit(&mut i) {
            // The original moves on to the next bit of `other` as well.
            let mut j = i;
            let found = other.check_or_find_bit(&mut j);
            i = j;
            if !found {
                self.clear_bit(i);
            }
            i += 1;
        }
    }

    fn x_copy_bits(&mut self, src: &CSeqDB_BitSet) {
        let mut i = 0;
        while src.check_or_find_bit(&mut i) {
            self.set_bit(i);
            i += 1;
        }
    }

    /// Replace special values and expand the range.
    fn x_normalize(&mut self, start: usize, end: usize) {
        if self.m_start > start || self.m_end < end || self.m_special != eNone {
            let mut dup = CSeqDB_BitSet::from_range(self.m_start.min(start), self.m_end.max(end), eNone);
            self.swap(&mut dup);

            // The original has a switch on m_Special here, which after the swap is always eNone.
            self.x_copy_bits(&dup);
        }
    }

    fn x_copy(&mut self, other: &mut CSeqDB_BitSet, consume: bool) {
        if consume && other.m_special == eNone {
            self.swap(other);
        } else {
            self.m_start = other.m_start;
            self.m_end = other.m_end;
            self.m_special = other.m_special;
            self.m_bits = other.m_bits.clone();
        }
    }

    pub fn get_bit(&self, mut index: usize) -> bool {
        if self.m_special != eNone {
            return self.m_special == eAllSet;
        }

        debug_assert!(index >= self.m_start);
        debug_assert!(index < self.m_end);

        index -= self.m_start;

        let vx = index >> eWordShift;
        let wx = index & eWordMask;

        self.m_bits[vx] & (0x80 >> wx) != 0
    }

    pub fn swap(&mut self, other: &mut CSeqDB_BitSet) {
        std::mem::swap(self, other);
    }

    pub fn assign_bit_range(&mut self, start: usize, end: usize, value: bool) {
        debug_assert!(start >= self.m_start && end <= self.m_end);

        if (start + eWordBits * 3) > end {
            for i in start..end {
                self.assign_bit(i, value);
            }
        } else {
            let mut i = start - self.m_start;
            let e = end - self.m_start;

            while i & eWordMask != 0 {
                self.assign_bit(i + self.m_start, value);
                i += 1;
            }

            let vx = i >> eWordShift;
            let evx = e >> eWordShift;

            self.m_bits[vx..evx].fill(if value { 0xFF } else { 0 });

            // The original goes back to vx here and sets the bits of the range a second time.
            i = evx << eWordShift;

            while i < e {
                self.assign_bit(i + self.m_start, value);
                i += 1;
            }
        }
    }

    pub fn assign_bit(&mut self, i: usize, value: bool) {
        if value {
            self.set_bit(i);
        } else {
            self.clear_bit(i);
        }
    }

    /// If this is a special case, convert it to a normal one.
    pub fn normalize(&mut self) {
        if self.m_special != eNone {
            self.x_normalize(self.m_start, self.m_end);
        }
    }
}
