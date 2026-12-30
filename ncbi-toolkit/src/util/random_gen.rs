//! util/random_gen: CRandom, a lagged Fibonacci random number generator.
//!
//! Left out: the system-dependent generator (`eGetRand_Sys`) and `Randomize()`, which BLAST does not use.

pub type TValue = u32;

const kStateSize: usize = 33;
const kStateOffset: i32 = 12;

pub struct CRandom {
    m_State: [TValue; kStateSize],
    m_RJ: i32,
    m_RK: i32,
    m_Seed: TValue,
}

impl Default for CRandom {
    fn default() -> Self {
        Self::new()
    }
}

impl CRandom {
    /// `CRandom(EGetRandMethod method = eGetRand_LFG)`
    pub fn new() -> Self {
        let mut r = CRandom { m_State: [0; kStateSize], m_RJ: 0, m_RK: 0, m_Seed: 0 };
        r.reset();
        r
    }

    /// `CRandom(TValue seed)`
    pub fn from_seed(seed: TValue) -> Self {
        let mut r = CRandom { m_State: [0; kStateSize], m_RJ: 0, m_RK: 0, m_Seed: 0 };
        r.set_seed(seed);
        r
    }

    /// Reset random number generator to initial startup condition (LFG only)
    pub fn reset(&mut self) {
        static sm_State: [TValue; kStateSize] = [
            0xd53f1852, 0xdfc78b83, 0x4f256096, 0xe643df7,
            0x82c359bf, 0xc7794dfa, 0xd5e9ffaa, 0x2c8cb64a,
            0x2f07b334, 0xad5a7eb5, 0x96dc0cde, 0x6fc24589,
            0xa5853646, 0xe71576e2, 0xdae30df, 0xb09ce711,
            0x5e56ef87, 0x4b4b0082, 0x6f4f340e, 0xc5bb17e8,
            0xd788d765, 0x67498087, 0x9d7aba26, 0x261351d4,
            0x411ee7ea, 0x393a263, 0x2c5a5835, 0xc115fcd8,
            0x25e9132c, 0xd0c6e906, 0xc2bc5b2d, 0x6c065c98,
            0x6e37bd55,
        ];
        for i in 0..kStateSize {
            self.m_State[i] = sm_State[i];
        }
        self.m_RJ = kStateOffset;
        self.m_RK = kStateSize as i32 - 1;
    }

    /// Seed the random number generator with "seed".
    pub fn set_seed(&mut self, seed: TValue) {
        self.m_Seed = seed;
        self.m_State[0] = seed;
        // linear congruential initializer
        for i in 1..kStateSize {
            self.m_State[i] = 1103515245u32.wrapping_mul(self.m_State[i - 1]).wrapping_add(12345);
        }
        self.m_RJ = kStateOffset;
        self.m_RK = kStateSize as i32 - 1;
        for _ in 0..10 * kStateSize {
            self.get_rand();
        }
    }

    pub fn get_seed(&self) -> TValue {
        self.m_Seed
    }

    fn x_get_rand32_bits(&mut self) -> TValue {
        let r = self.m_State[self.m_RK as usize].wrapping_add(self.m_State[self.m_RJ as usize]);
        self.m_RJ -= 1;
        self.m_State[self.m_RK as usize] = r;
        self.m_RK -= 1;
        if self.m_RK < 0 {
            self.m_RK = kStateSize as i32 - 1;
        } else if self.m_RJ < 0 {
            self.m_RJ = kStateSize as i32 - 1;
        }
        r
    }

    /// Get the next random number in the interval [0..GetMax()] (inclusive)
    pub fn get_rand(&mut self) -> TValue {
        self.x_get_rand32_bits() >> 1 // discard the least-random bit
    }

    /// Get random number in the interval [0..0xffffffffffffffff] (inclusive)
    pub fn get_rand_uint8(&mut self) -> u64 {
        let v1 = self.x_get_rand32_bits() as u64;
        (v1 << 32).wrapping_add(self.x_get_rand32_bits() as u64)
    }

    /// Get random number in the interval [0..size-1] (e.g. index in array)
    pub fn get_rand_index(&mut self, size: TValue) -> TValue {
        if size & size.wrapping_sub(1) == 0 {
            // only one bit set - power of 2
            return ((self.x_get_rand32_bits() as u64).wrapping_mul(size as u64) >> 32) as TValue;
        }
        loop {
            let bits = self.x_get_rand32_bits();
            let r = bits % size;
            // 32-bit overflow is intentional
            if bits <= r.wrapping_sub(size) {
                return r;
            }
        }
    }

    pub fn get_rand_index_uint8(&mut self, mut size: u64) -> u64 {
        if size <= u32::MAX as u64 {
            return self.get_rand_index(size as u32) as u64;
        }
        if size & (size - 1) == 0 {
            // only one bit set - power of 2
            // get highest bits
            let mut bits = self.get_rand_uint8();
            loop {
                size <<= 1;
                if size == 0 {
                    return bits;
                }
                bits >>= 1;
            }
        }
        loop {
            let bits = self.get_rand_uint8();
            let r = bits % size;
            // 64-bit overflow is intentional
            if bits <= r.wrapping_sub(size) {
                return r;
            }
        }
    }

    /// `GetRand(min_value, max_value)`: random number in the interval [min_value..max_value] (inclusive)
    pub fn get_rand_range(&mut self, min_value: TValue, max_value: TValue) -> TValue {
        min_value.wrapping_add(self.get_rand_index(max_value.wrapping_sub(min_value).wrapping_add(1)))
    }

    /// The max. value GetRand() returns.
    pub fn get_max() -> TValue {
        0x7fffffff
    }
}
