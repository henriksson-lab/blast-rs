//! Shared by the comparison tests and benchmarks.
#![allow(dead_code)]

/// The original C function behind an oracle symbol, with the port's own type.
#[macro_export]
macro_rules! c_fn {
    ($sym:ident: $t:ty) => {
        unsafe { std::mem::transmute::<*const std::ffi::c_void, $t>(blast_oracle::generated::$sym) }
    };
}

/// xorshift64*: small, fixed seeds, reproducible failures.
pub struct Rng(pub u64);
impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub fn below(&mut self, n: u64) -> u64 { (self.next() >> 16) % n }
    pub fn range(&mut self, a: i32, b: i32) -> i32 { a + self.below((b - a + 1) as u64) as i32 }
    pub fn unit(&mut self) -> f64 { (self.next() >> 11) as f64 / (1u64 << 53) as f64 }
    /// Any sign, any magnitude between 1e-20 and 1e6.
    pub fn real(&mut self) -> f64 {
        let m = 10f64.powf(self.unit() * 26. - 20.);
        if self.next() >> 63 == 0 { m } else { -m }
    }
}

#[track_caller]
pub fn same(c: f64, r: f64, what: impl std::fmt::Debug) {
    assert!(c.to_bits() == r.to_bits() || (c.is_nan() && r.is_nan()), "{what:?}: C {c:e} ({:x}), Rust {r:e} ({:x})", c.to_bits(), r.to_bits());
}
