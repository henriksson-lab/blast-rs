//! blast_nascan.c against the original, on lookup tables the original builds.
mod common;
#[path = "common/nascan.rs"]
mod nascan;
use blast_rs::algo::blast::core::{blast_def::BlastOffsetPair, blast_nascan::*};
use common::{Rng, search::Side};
use nascan::{Scan, case};

fn pairs(v: &[BlastOffsetPair]) -> Vec<(u32, u32)> {
    v.iter().map(|p| unsafe { (p.qs_offsets.q_off, p.qs_offsets.s_off) }).collect()
}

#[test]
fn small_na_scan_subject_8_4() {
    let c = c_fn!(oracle_blast_nascan__s_BlastSmallNaScanSubject_8_4: Scan);
    let mut r = Rng(4);
    let (mut entries, mut stopped_early, mut total, mut overflowed) = ([0u32; 8], 0, 0u64, 0);
    for round in 0..150 {
        let (qlen, slen) = (r.range(30, 2000) as usize, r.range(40, 6000) as usize);
        let mut k = case(&mut r, 11, 8, qlen, [0, 0, 7, 3][round % 4], slen, round % 3 != 0);
        overflowed += (k.longest_chain > 1) as i32;
        for _ in 0..40 {
            let start = 4 * r.range(0, (k.bases - 8) / 4);
            let end = r.range(start - 4, k.bases - 8);
            let max_hits = k.longest_chain + if r.below(2) == 0 { 4096 } else { r.range(0, 60) };
            entries[((end - start) / 4 + 1).rem_euclid(8) as usize] += 1;
            let (mut a, mut b) = ([start, end], [start, end]);
            // Room for one full chain beyond max_hits, prefilled so stray writes show.
            let blank = vec![unsafe { std::mem::transmute::<[u32; 2], BlastOffsetPair>([0xdeadbeef; 2]) }; (max_hits + k.longest_chain + 8) as usize];
            let (mut u, mut v) = (blank.clone(), blank);
            loop {      // resume until the range is used up, as the engine does
                let (x, y) = unsafe { (c(&*k.wrap, k.subject.get(Side::C), u.as_mut_ptr(), max_hits, a.as_mut_ptr()), s_blast_small_na_scan_subject_8_4(&*k.wrap, k.subject.get(Side::Rust), v.as_mut_ptr(), max_hits, b.as_mut_ptr())) };
                assert_eq!((x, a), (y, b), "round {round}, start {start}, end {end}, max_hits {max_hits}");
                assert!(pairs(&u) == pairs(&v), "round {round}: different hits");
                total += x as u64;
                if a[0] > a[1] || x == 0 { break; }
                stopped_early += 1;
            }
        }
    }
    println!("{total} hits, entry points {entries:?}, stopped early {stopped_early}, tables with chains {overflowed}");
    assert!(entries.iter().all(|&n| n > 100) && stopped_early > 100 && total > 100_000 && overflowed > 50);
}

#[test]
fn small_na_retrieve_hits() {
    type Get = unsafe extern "C-unwind" fn(*mut BlastOffsetPair, i32, i32, i32, *mut i16) -> i32;
    let c = c_fn!(oracle_blast_nascan__s_BlastSmallNaRetrieveHits: Get);
    let mut r = Rng(12);
    for _ in 0..20_000 {
        let n = r.range(1, 20);
        let mut over: Vec<i16> = (0..60).map(|_| r.range(0, 32767) as i16).collect();
        let at = r.range(2, 30);
        over[(at + n) as usize] = -1;
        let index = if r.below(3) == 0 { r.range(0, 32767) } else { -at };
        let (s_off, total) = (r.range(0, 1 << 30), r.range(0, 10));
        let mut u = vec![unsafe { std::mem::zeroed::<BlastOffsetPair>() }; 40];
        let mut v = u.clone();
        let x = unsafe { c(u.as_mut_ptr(), index, s_off, total, over.as_mut_ptr()) };
        let y = unsafe { s_blast_small_na_retrieve_hits(v.as_mut_ptr(), index, s_off, total, over.as_mut_ptr()) };
        assert_eq!((x, pairs(&u)), (y, pairs(&v)));
    }
}
