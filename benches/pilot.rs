//! Rust against the original C, alternating, on the same input. `cargo bench`.
#[path = "../tests/common/mod.rs"]
mod common;
#[path = "../tests/common/nascan.rs"]
mod nascan;
use blast_rs::algo::blast::core::{blast_def::BlastOffsetPair, blast_nascan::*, gapinfo::*, ncbi_math::*};
use common::{Rng, search::Side, gaps::{Add, Free, New}};
use nascan::{Scan, case};
use std::hint::black_box;
use std::time::Instant;

fn compare(name: &str, mut c: impl FnMut(), mut r: impl FnMut()) {
    let (mut tc, mut tr) = (vec![], vec![]);
    let time = |f: &mut dyn FnMut()| { let t = Instant::now(); f(); t.elapsed().as_secs_f64() };
    let begin = Instant::now();
    while tc.len() < 21 || begin.elapsed().as_secs_f64() < 3. {
        if tc.len() % 2 == 0 { tc.push(time(&mut c)); tr.push(time(&mut r)); } else { tr.push(time(&mut r)); tc.push(time(&mut c)); }
    }
    tc.sort_by(f64::total_cmp);
    tr.sort_by(f64::total_cmp);
    let (a, b) = (tc[tc.len() / 2], tr[tr.len() / 2]);
    println!("{name:44} C {:9.3} ms   Rust {:9.3} ms   Rust/C median {:.3}  best {:.3}", a * 1e3, b * 1e3, b / a, tr[0] / tc[0]);
}

fn main() {
    let c = c_fn!(oracle_blast_nascan__s_BlastSmallNaScanSubject_8_4: Scan);
    for (name, qlen, period, similar) in [("scan 8_4, random subject", 1000, 0, false), ("scan 8_4, similar subject", 1000, 0, true), ("scan 8_4, repetitive query", 1000, 7, true)] {
        let mut k = case(&mut Rng(3), 11, 8, qlen, period, 40_000_000, similar);
        let mut out = vec![unsafe { std::mem::zeroed::<BlastOffsetPair>() }; 4096 + 2 * k.longest_chain as usize];
        let (wrap, table, subject, bases, max_hits) = (&*k.wrap, &*k.ours, &mut k.subject, k.bases, 4096 + k.longest_chain);
        let state = std::cell::RefCell::new((subject, &mut out));
        let ours = || {
            let (subject, out) = &mut *state.borrow_mut();
            let mut range = [0, bases - 8];
            while range[0] <= range[1] {
                black_box(s_blast_small_na_scan_subject_8_4(black_box(table), subject.get(Side::Rust), out, max_hits, &mut range));
            }
        };
        let theirs = || {
            let (subject, out) = &mut *state.borrow_mut();
            let mut range = [0, bases - 8];
            while range[0] <= range[1] {
                black_box(unsafe { black_box(c)(wrap, subject.get(Side::C), out.as_mut_ptr(), max_hits, range.as_mut_ptr()) });
            }
        };
        compare(name, theirs, ours);
    }
    type F1 = unsafe extern "C-unwind" fn(f64) -> f64;
    let mut g = Rng(9);
    let xs: Vec<f64> = (0..300_000).map(|_| g.unit() * 100.).collect();
    let small: Vec<f64> = (0..300_000).map(|_| g.unit() * 0.6 - 0.3).collect();
    let sum = |f: F1, v: &[f64]| { black_box(v.iter().map(|&x| unsafe { f(x) }).sum::<f64>()); };
    let f = c_fn!(oracle_ncbi_math__BLAST_LnFactorial: F1);
    compare("BLAST_LnFactorial", || sum(black_box(f), &xs), || sum(black_box(blast_ln_factorial), &xs));
    let f = c_fn!(oracle_ncbi_math__BLAST_Expm1: F1);
    compare("BLAST_Expm1", || sum(black_box(f), &small), || sum(black_box(blast_expm1), &small));
    let ops: Vec<u32> = (0..2000).map(|_| [3, 3, 0, 6][g.below(4) as usize]).collect();
    let (new, add, free) = black_box((c_fn!(oracle_gapinfo__GapPrelimEditBlockNew: New), c_fn!(oracle_gapinfo__GapPrelimEditBlockAdd: Add), c_fn!(oracle_gapinfo__GapPrelimEditBlockFree: Free)));
    let c = || for _ in 0..500 { unsafe { let b = new(); for &o in &ops { add(b, o, 1) } black_box((*b).num_ops); free(b); } };
    let r = || for _ in 0..500 { let mut b = GapPrelimEditBlock::default(); for &o in &ops { gap_prelim_edit_block_add(&mut b, o, 1) } black_box(b.edit_ops.len()); };
    compare("GapPrelimEditBlockAdd", c, r);
}
