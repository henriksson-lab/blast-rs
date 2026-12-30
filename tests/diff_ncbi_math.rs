//! ncbi_math.c and ncbi_erf.c against the original, bit for bit.
mod common;
use blast_rs::algo::blast::core::{ncbi_erf::*, ncbi_math::*};
use common::{Rng, same};
use std::ffi::{c_long, c_void};

type F1 = unsafe extern "C-unwind" fn(f64) -> f64;
const N: usize = 200_000;

fn reals(seed: u64) -> impl Iterator<Item = f64> {
    let special = [0., -0., 1., -1., 0.5, -0.5, 0.33, -0.33, 0.2, -0.2, 1e-16, -1e-16, 2.2e-16, 1e-300, -1e-300, 1e300, 700., 710., -745.,
        2., 3., 10., 34., 35., 170., 171., -2., -3., -0.1, -0.05, f64::INFINITY, f64::NEG_INFINITY, f64::NAN, f64::MIN_POSITIVE, 5e-324];
    let mut r = Rng(seed);
    special.into_iter().chain((0..N).map(move |i| if i % 2 == 0 { r.real() } else { r.unit() * 40. - 20. }))
}

#[test]
fn one_argument_functions() {
    let all: [(&str, F1, F1); 7] = [
        ("BLAST_Expm1", c_fn!(oracle_ncbi_math__BLAST_Expm1: F1), blast_expm1),
        ("BLAST_Log1p", c_fn!(oracle_ncbi_math__BLAST_Log1p: F1), blast_log1p),
        ("s_LnGamma", c_fn!(oracle_ncbi_math__s_LnGamma: F1), s_ln_gamma),
        ("BLAST_LnFactorial", c_fn!(oracle_ncbi_math__BLAST_LnFactorial: F1), blast_ln_factorial),
        ("BLAST_Erf", c_fn!(oracle_ncbi_erf__BLAST_Erf: F1), blast_erf),
        ("BLAST_ErfC", c_fn!(oracle_ncbi_erf__BLAST_ErfC: F1), blast_erf_c),
        ("BLAST_Expm1", c_fn!(oracle_ncbi_math__BLAST_Expm1: F1), blast_expm1),
    ];
    for (k, (name, c, r)) in all.into_iter().enumerate() {
        for x in reals(k as u64 + 1) {
            unsafe { same(c(x), r(x), (name, x)) };
        }
    }
}

#[test]
fn gamma_family() {
    type D = unsafe extern "C-unwind" fn(i32, *mut f64) -> f64;
    type G = unsafe extern "C-unwind" fn(f64, i32) -> f64;
    let (cd, cg, cp) = (c_fn!(oracle_ncbi_math__s_LogDerivative: D), c_fn!(oracle_ncbi_math__s_GeneralLnGamma: G), c_fn!(oracle_ncbi_math__s_PolyGamma: G));
    let mut r = Rng(77);
    for x in reals(9) {
        for order in -1..=5 {
            let mut u = [x, r.real(), r.real(), r.real(), r.real()];
            unsafe {
                same(cd(order, u.as_mut_ptr()), s_log_derivative(order, u.as_mut_ptr()), ("s_LogDerivative", order, u));
                same(cp(x, order), s_poly_gamma(x, order), ("s_PolyGamma", x, order));
                if (0..=4).contains(&order) {
                    same(cg(x, order), s_general_ln_gamma(x, order), ("s_GeneralLnGamma", x, order));
                }
            }
        }
    }
}

#[test]
fn integer_arguments() {
    type I = unsafe extern "C-unwind" fn(i32) -> f64;
    let (cf, cl) = (c_fn!(oracle_ncbi_math__BLAST_Factorial: I), c_fn!(oracle_ncbi_math__BLAST_LnGammaInt: I));
    for n in (-50..5000).chain([100_000, 10_000_000, i32::MAX - 1]) {
        unsafe {
            same(cf(n), blast_factorial(n), ("BLAST_Factorial", n));
            same(cl(n), blast_ln_gamma_int(n), ("BLAST_LnGammaInt", n));
        }
    }
    let cp = c_fn!(oracle_ncbi_math__BLAST_Powi: unsafe extern "C-unwind" fn(f64, i32) -> f64);
    let cn = c_fn!(oracle_ncbi_math__BLAST_Nint: unsafe extern "C-unwind" fn(f64) -> c_long);
    let mut r = Rng(5);
    for x in reals(6) {
        let n = if r.below(8) == 0 { r.range(-100_000, 100_000) } else { r.range(-40, 40) };
        unsafe { same(cp(x, n), blast_powi(x, n), ("BLAST_Powi", x, n)) };
        if x.abs() < 1e18 {
            unsafe { assert_eq!(cn(x), blast_nint(x), "BLAST_Nint {x}") };
        }
    }
}

#[test]
fn divisors() {
    let cg = c_fn!(oracle_ncbi_math__BLAST_Gcd: unsafe extern "C-unwind" fn(i32, i32) -> i32);
    let c3 = c_fn!(oracle_ncbi_math__BLAST_Gdb3: unsafe extern "C-unwind" fn(*mut i32, *mut i32, *mut i32) -> i32);
    let mut r = Rng(8);
    for _ in 0..N {
        let m = [3, 50, 1_000_000][r.below(3) as usize];
        let v = [r.range(-m, m), r.range(-m, m), r.range(-m, m)];
        let (mut x, mut y) = (v, v);
        unsafe {
            assert_eq!(cg(v[0], v[1]), blast_gcd(v[0], v[1]), "BLAST_Gcd {v:?}");
            let a = c3(&raw mut x[0], &raw mut x[1], &raw mut x[2]);
            let b = blast_gdb3(&raw mut y[0], &raw mut y[1], &raw mut y[2]);
            assert_eq!((a, x), (b, y), "BLAST_Gdb3 {v:?}");
        }
    }
}

/// The integrand, and every point it was evaluated at.
struct Args { kind: u64, a: f64, seen: Vec<u64> }
unsafe extern "C-unwind" fn integrand(x: f64, p: *mut c_void) -> f64 {
    let g = unsafe { &mut *p.cast::<Args>() };
    g.seen.push(x.to_bits());
    match g.kind {
        0 => (g.a * x).exp(),
        1 => (g.a * x).sin() * x,
        2 => 1. / (1. + x * x),
        3 => if x > g.a { f64::INFINITY } else { x },
        _ => x.abs().sqrt(),
    }
}

#[test]
fn romberg() {
    type R = unsafe extern "C-unwind" fn(Option<unsafe extern "C-unwind" fn(f64, *mut c_void) -> f64>, *mut c_void, f64, f64, f64, i32, i32) -> f64;
    let c = c_fn!(oracle_ncbi_math__BLAST_RombergIntegrate: R);
    let mut r = Rng(21);
    let mut gave_up = 0;
    for i in 0..3000 {
        let (kind, a) = (r.below(5), r.unit() * 3. - 1.);
        let (p, q) = (r.unit() * 4. - 2., r.unit() * 4. - 2.);
        // eps of 0 never converges and runs all 20 levels; do that rarely.
        let eps = if i % 1000 == 0 { 0. } else { 10f64.powi(-r.range(1, 10)) };
        let (epsit, itmin) = (r.range(-1, 5), r.range(-1, 12));
        let (mut g, mut h) = (Args { kind, a, seen: vec![] }, Args { kind, a, seen: vec![] });
        let x = unsafe { c(Some(integrand), (&raw mut g).cast(), p, q, eps, epsit, itmin) };
        let y = unsafe { blast_romberg_integrate(Some(integrand), (&raw mut h).cast(), p, q, eps, epsit, itmin) };
        same(x, y, ("BLAST_RombergIntegrate", kind, a, p, q, eps, epsit, itmin));
        assert!(g.seen == h.seen, "different evaluation points");
        gave_up += (x == f64::INFINITY) as i32;
    }
    assert!(gave_up > 0);
}
