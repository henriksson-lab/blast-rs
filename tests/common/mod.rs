//! Shared by the comparison tests and benchmarks.
#![allow(dead_code)]
#[macro_use]
pub mod calls;
pub mod blocks;
pub mod gaps;
pub mod hits;
#[macro_use]
pub mod messages;
pub mod profiles;
pub mod search;

/// The original C function behind an oracle symbol, with the port's own type.
#[macro_export]
macro_rules! c_fn {
    ($sym:ident: $t:ty) => {{
        #[allow(unused_unsafe)]
        let f = unsafe { std::mem::transmute::<*const std::ffi::c_void, $t>(blast_oracle::generated::$sym) };
        f
    }};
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

/// Runs both sides. In the traced copy made by tools/trace.py every call must match too.
#[cfg(not(blast_trace))]
#[track_caller]
pub fn traced<T>(_what: &str, c: impl Fn() -> T, r: impl Fn() -> T) -> (T, T) { (c(), r()) }

#[cfg(blast_trace)]
#[track_caller]
pub fn traced<T>(what: &str, c: impl Fn() -> T, r: impl Fn() -> T) -> (T, T) {
    use blast_rs::trace::{LOG, NAMES};
    unsafe {
        let l = &mut *(&raw mut LOG);
        let mut run = |window: std::ops::Range<usize>| {
            l.window = window;
            for i in 0..2 { l.events[i].clear(); l.text[i].clear() }
            l.on = true;
            l.side = 0;
            let a = c();
            l.side = 1;
            let b = r();
            l.on = false;
            (a, b)
        };
        run(0..0); // fills one-time tables on both sides
        let out = run(0..0);
        let l = &mut *(&raw mut LOG);
        // First mismatch of each function, up to the first event where the calls themselves differ.
        let (mut seen, mut at) = (std::collections::BTreeSet::new(), vec![]);
        for i in 0..l.events[0].len().max(l.events[1].len()) {
            let (a, b) = (l.events[0].get(i), l.events[1].get(i));
            if a == b { continue }
            let (a, b) = (a.map(|x| x.0), b.map(|x| x.0));
            if a != b || seen.insert(a) { at.push(i) }
            if a != b || at.len() == 6 { break }
        }
        if !at.is_empty() {
            let mut t = String::new();
            for i in at {
                run(i.saturating_sub(4)..i + 2);
                let l = &*(&raw const LOG);
                let near: Vec<String> = l.text[0].iter().map(|x| x.split(':').next().unwrap().to_string()).collect();
                let here = |s: usize| l.text[s].iter().find(|x| x.starts_with(&format!("{i} "))).cloned().unwrap_or_default();
                let (a, b) = (here(0), here(1));
                let d: Vec<String> = a.split(' ').zip(b.split(' ')).enumerate().filter(|(_, (x, y))| x != y).take(8).map(|(i, (x, y))| format!("   [{i}] C {x}  Rust {y}")).collect();
                t += &format!("DIFF at {i}: {}\n{}\n", near.join(" | "), d.join("\n"));
            }
            panic!("{what}: traces differ, {} events\n{t}", l.events[0].len());
        }
        let mut n = std::collections::BTreeMap::<u32, usize>::new();
        for e in &l.events[0] { if e.0 & 1 == 0 { *n.entry(e.0 >> 1).or_default() += 1 } }
        for (i, k) in &n { println!("TRACED {} {k}", NAMES[*i as usize]) }
        println!("{what}: {} calls of {} functions identical", l.events[0].len() / 2, n.len());
        out
    }
}
