//! Random programs, options and sequences: whole searches in C and in Rust must agree.
//! Every case runs in a forked process. Some option combinations crash NCBI's C code; those
//! are counted and passed over. A crash on the Rust side is a failure.
//! FUZZ_FROM and FUZZ_N choose the cases, FUZZ_SHOW=1 prints each.
#![allow(non_upper_case_globals, clippy::missing_transmute_annotations)]
#[macro_use]
mod common;
use blast_rs::algo::blast::core::{blast_def::*, blast_options::*, blast_program::*};
use common::{Rng, search::*};
use std::cell::Cell;
use std::ffi::CStr;

thread_local! { static SEED: Cell<u64> = const { Cell::new(0) }; }
const MATRICES: [(&CStr, &[(i32, i32)]); 8] = [
    (c"BLOSUM62", &[(11, 2), (10, 2), (9, 2), (8, 2), (7, 2), (6, 2), (13, 1), (12, 1), (11, 1), (10, 1), (9, 1)]),
    (c"BLOSUM45", &[(13, 3), (12, 3), (11, 3), (10, 3), (15, 2), (14, 2), (13, 2), (12, 2), (19, 1), (18, 1), (17, 1), (16, 1)]),
    (c"BLOSUM50", &[(13, 3), (12, 3), (11, 3), (10, 3), (9, 3), (16, 2), (15, 2), (14, 2), (13, 2), (12, 2), (19, 1), (18, 1), (17, 1), (16, 1), (15, 1)]),
    (c"BLOSUM80", &[(25, 2), (13, 2), (9, 2), (8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1)]),
    (c"BLOSUM90", &[(9, 2), (8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1)]),
    (c"PAM30", &[(7, 2), (6, 2), (5, 2), (10, 1), (9, 1), (8, 1), (15, 3), (14, 2), (14, 1), (13, 3)]),
    (c"PAM70", &[(8, 2), (7, 2), (6, 2), (11, 1), (10, 1), (9, 1), (12, 3), (11, 2)]),
    (c"PAM250", &[(15, 3), (14, 3), (13, 3), (12, 3), (11, 3), (17, 2), (16, 2), (15, 2), (14, 2), (13, 2), (21, 1), (20, 1), (19, 1), (18, 1), (17, 1)]),
];
fn pick<T: Copy>(g: &mut Rng, v: &[T]) -> T { v[g.below(v.len() as u64) as usize] }
fn odds(g: &mut Rng, one_in: u64) -> bool { g.below(one_in) == 0 }

/// The options of case SEED: the same for both sides, as Rng starts from the seed.
fn options(x: &mut Opts) {
    set_options(x);
    if std::env::var_os("FUZZ_NOFORK").is_some() && x.side == Side::C { unsafe {
        let (e, h, c) = (&*x.ext, &*x.hit, &*x.score);
        println!("composition {} unified {} first stage {} traceback {} chaining {} out-of-frame {} gapped {} gaps {} {} sum {} strand {} most hits {} intron {}", e.composition_based_stats, e.unified_p, e.e_prelim_gap_ext, e.e_tback_ext, e.chaining, c.is_ooframe, c.gapped_calculation, c.gap_open, c.gap_extend, h.do_sum_stats, (*x.qsup).strand_option, h.hsp_num_max, h.longest_intron);
    } }
}
fn set_options(x: &mut Opts) {
    let g = &mut Rng(SEED.get().wrapping_mul(0x9e3779b97f4a7c15) | 1);
    let p = x.program;
    unsafe {
        if p == eBlastTypeMapping {
            x.magicblast();
            let (l, e, h, s) = (&mut *x.lut, &mut *x.ext, &mut *x.hit, &mut *x.score);
            if odds(g, 3) { l.word_size = g.range(16, 28) }
            if odds(g, 4) { l.lut_type = eMBLookupTable; l.db_filter = 0; if odds(g, 2) { l.word_size = g.range(12, 20) } }
            if odds(g, 5) { l.stride = g.range(1, 6) as u32 }
            if odds(g, 5) { l.max_db_word_count = g.range(1, 40) as u8 }
            h.paired = (SEED.get() % 2 == 0) as u8;
            if odds(g, 4) { h.splice = 0; h.longest_intron = pick(g, &[0, 0, 5000]) } else if odds(g, 2) { h.longest_intron = pick(g, &[300, 3000, 100000]) }
            if odds(g, 5) { h.cutoff_score = g.range(20, 60) }
            if odds(g, 6) { h.cutoff_score_fun = [g.range(0, 1000), g.range(10, 60)] }
            if odds(g, 5) { h.max_edit_distance = g.range(1, 12) }
            if odds(g, 5) { h.hitlist_size = g.range(1, 5) }
            if odds(g, 5) { e.max_mismatches = g.range(2, 9); e.mismatch_window = g.range(5, 15) }
            if odds(g, 5) { s.penalty = -g.range(2, 8) as i16; s.gap_extend = g.range(2, 8) }
            if odds(g, 6) { s.gap_open = g.range(1, 6) }
            return
        }
        if p == eBlastTypePhiBlastp {
            x.pattern(pick(g, &[c"G-A-C-[WF]-H", c"G-x(2)-W-x(1,3)-L", c"C-{P}-[HKR]", c"G-A-C-W-H-[KR]-L-Y-[ST]-D-R-C", c"A-C-W-x(5)-D-x(0,8)", c"G-A-x(1,4)-H-x(3,5)-D-x(10,14)-x(20)", c"W-H", c"G-A-C-W-x(9)-x(9)-x(9)-x(9)-x(9)", c"L-Y-[ST]", c"G-A-x(3,30)-D-R", c"[GA]-[AG]-x-W-x(0,2)-K-L-x(2,12)-C-x(5,9)-x(12)", c"<G-A", c"D-R-C>", c"G-Z-Q!", c"x(200)", c"B-X-[Z"]));
        }
        if p == eBlastTypeBlastn {
            match g.below(6) {
                0 | 1 => { x.blastn(); let w = g.range(4, 16); x.lookup(false, 0., w); }
                2 | 3 => { x.megablast(); let w = g.range(12, 32); x.lookup(true, 0., w); }
                _ => { let (w, l, k) = (pick(g, &[11, 12]), pick(g, &[16, 18, 21]), g.range(0, 2)); x.discontiguous(w, l, k); }
            }
            if odds(g, 2) {
                let (r, q) = pick(g, &[(1, -5), (1, -4), (2, -7), (1, -3), (2, -5), (1, -2), (2, -3), (3, -4), (4, -5), (1, -1), (3, -2), (5, -4), (10, -6), (1, -7), (3, -5)]);
                let greedy = (*x.ext).e_prelim_gap_ext == eGreedyScoreOnly;
                let (a, b) = pick(g, &[(0, 0), (5, 2), (2, 2), (1, 2), (0, 2), (4, 4), (8, 6), (12, 8), (3, 3), (25, 10), (6, 4), (2, 1), (0, 4)]);
                x.scores(greedy, q, r, None, a, b);
            }
            if odds(g, 5) { // Greedy traceback needs the memory that only a greedy first stage allocates.
                ((*x.ext).e_prelim_gap_ext, (*x.ext).e_tback_ext) = pick(g, &[(eDynProgScoreOnly, eDynProgTbck), (eGreedyScoreOnly, eDynProgTbck), (eGreedyScoreOnly, eGreedyTbck)]) }
            if odds(g, 6) { (*x.word).window_size = g.range(0, 60); (*x.word).scan_range = pick(g, &[0, 0, 4]) }
            if odds(g, 8) { (*x.score).complexity_adjusted_scoring = 1 }
        } else {
            let (m, gaps) = if odds(g, 2) { MATRICES[0] } else { pick(g, &MATRICES) };
            let (a, b) = if odds(g, 12) { (g.range(1, 20), g.range(1, 4)) } else { pick(g, gaps) };
            if p & 64 == 0 || odds(g, 2) { x.scores(false, 0, 0, Some(m), a, b); }
            let (t, w) = (g.range(9, 22) as f64, pick(g, &[2, 3, 3, 3, 3, 4, 5, 6, 7]));
            if p != eBlastTypePhiBlastp && p & 128 == 0 && odds(g, 2) { x.lookup(false, t, w); if w > 4 { (*x.lut).lut_type = eCompressedAaLookupTable } }
            if odds(g, 3) { (*x.word).window_size = pick(g, &[0, 10, 40, 60, 100]) }
            if p != eBlastTypeTblastx && p != eBlastTypePhiBlastp { if p != eBlastTypePsiTblastn && odds(g, 2) { let c = g.range(0, if p & (64 | 128) != 0 { 1 } else { 3 }); x.composition(c); }
                if odds(g, 6) { (*x.ext).unified_p = 1 } }
            if odds(g, 6) && p != eBlastTypeBlastx && p != eBlastTypePsiTblastn && p != eBlastTypePhiBlastp && p != eBlastTypeTblastx { (*x.ext).e_tback_ext = eSmithWatermanTbck }
            if odds(g, 8) && matches!(p, eBlastTypeBlastx | eBlastTypeTblastn) { (*x.score).is_ooframe = 1; (*x.score).shift_pen = g.range(1, 30); x.composition(0); (*x.ext).e_tback_ext = eDynProgTbck }
            if odds(g, 8) && p & 128 == 0 { (*x.ext).chaining = 1 }            // reads past the cutoffs of RPS searches
        }
        if odds(g, 5) || p == eBlastTypeTblastx { x.ungapped(); }
        // NCBI's rpsblast crashes with sum statistics: BLAST-B005 in UPSTREAM_BUGS.md. FUZZ_RPS_SUM=1 allows them.
        if odds(g, 3) && (p & 128 == 0 || std::env::var_os("FUZZ_RPS_SUM").is_some()) { let (n, i) = (odds(g, 2), pick(g, &[0, 0, 50, 2000])); x.sum_stats(n, i); }
        if odds(g, 2) { let e = pick(g, &[1e-20, 1e-3, 1., 10., 1000.]); let n = pick(g, &[1, 2, 5, 50, 500]); let d = pick(g, &[0, 0, 6, 50]); x.hits(e, n, 0, d); }
        match g.below(8) { 0 => { let n = g.range(1, 6); x.culling(n); } 1 => { x.best_hit(pick(g, &[0.05, 0.1, 0.25]), pick(g, &[0.05, 0.1, 0.25])); } 2 => { x.subject_best_hit(); } _ => {} }
        let h = &mut *x.hit;
        if odds(g, 8) { h.percent_identity = pick(g, &[50., 80., 97.]) }
        if odds(g, 8) { h.min_hit_length = g.range(5, 80) }
        if odds(g, 8) { h.query_cov_hsp_perc = pick(g, &[10., 40., 90.]) }
        if odds(g, 8) { h.max_hsps_per_subject = g.range(1, 4) }
        if odds(g, 8) && (*x.score).gapped_calculation == 0 { h.hsp_num_max = g.range(1, 20) }     // no NCBI program sets it; gapped, C reads freed memory
        if odds(g, 8) { h.cutoff_score = g.range(10, 80) }
        if odds(g, 8) { h.mask_level = pick(g, &[20, 50, 80, 101]) }
        if odds(g, 8) { (*x.word).x_dropoff = pick(g, &[2., 7., 30.]) }
        if odds(g, 8) { (*x.ext).gap_x_dropoff = pick(g, &[5., 15., 60.]); (*x.ext).gap_x_dropoff_final = pick(g, &[15., 60., 100.]) }
        if odds(g, 6) { (*x.eff).db_length = pick(g, &[1000, 1_000_000_000, 5_000_000_000_000]); (*x.eff).dbseq_num = pick(g, &[1, 1000]) }
        if odds(g, 8) { (*x.qsup).strand_option = pick(g, &[1, 2, 3]) }
    }
}
const ADAPTERS: [&str; 3] = ["AGATCGGAAGAGCACACG", "ATGGAATTCTCGGGTGCC", "GATCGGAAGAGCACACGTCT"];
/// A genome with genes: introns with splice signals, repeats, and reads or pairs from it.
fn reads(g: &mut Rng) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let enc = |s: &str| encode(s, false);
    let hard = odds(g, 2);
    let chromosomes = g.range(1, 4);
    let mut db: Vec<Vec<u8>> = vec![];
    let mut genes: Vec<Vec<u8>> = vec![];
    let repeat = random(g, 300, false);
    for _ in 0..chromosomes {
        let n = g.range(500, 3000) as usize;
        let mut c = random(g, n, false);
        for _ in 0..g.range(1, 4) {
            let mut mrna = vec![];
            let exons = g.range(1, 5);
            for e in 0..exons {
                let n = g.range(20, 220) as usize;
                let mut x = random(g, n, false);
                // An adapter in the genome: reads align across it and are trimmed there.
                if hard && odds(g, 3) { let i = g.below(n as u64) as usize; let a = pick(g, &ADAPTERS); x.splice(i..i, enc(a)); }
                c.extend(&x); mrna.extend(&x);
                if e + 1 < exons {
                    let n = pick(g, &[10, 40, 100, 400, 2500]);
                    let (a, b) = pick(g, &[("GT", "AG"), ("GT", "AG"), ("CT", "AC"), ("GC", "AG"), ("AT", "AC"), ("AA", "CC")]);
                    c.extend(enc(a)); c.extend(random(g, n, false)); c.extend(enc(b));
                }
            }
            if odds(g, 2) { c.extend(mutate(g, &repeat, 0.01, 0.002, false)) }
            if odds(g, 6) { let n = g.range(20, 80) as usize; c.extend(vec![pick(g, &[0u8, 3]); n]) }
            let n = g.range(50, 900) as usize;
            c.extend(random(g, n, false));
            if odds(g, 4) { let m = mrna.clone(); c.extend(m) }                      // processed copy
            genes.push(mrna);
        }
        db.push(c);
    }
    genes.push(repeat);
    let adapter = enc("AGATCGGAAGAGCACACGTCTGAACTCCAGTCA");
    let complement = |s: &[u8]| -> Vec<u8> { s.iter().rev().map(|&b| if b < 4 { 3 - b } else { b }).collect() };
    let mut q = vec![];
    let (len, noise) = (pick(g, &[40, 75, 100, 150, 400]), pick(g, &[0., 0.01, 0.03, 0.06]));
    for _ in 0..g.range(5, 40) {
        let k = g.below((genes.len() + db.len()) as u64) as usize;
        let from = if k < genes.len() { &genes[k] } else { &db[k - genes.len()] };
        let insert = g.range(len / 2, 3 * len) as usize;
        let at = g.below(from.len() as u64) as usize;
        let piece = &from[at..(at + insert).min(from.len())];
        let ends = [piece.to_vec(), complement(piece)];
        let flip = odds(g, 2) as usize;
        for m in 0..2 {
            let mut r = mutate(g, &ends[m ^ flip], noise, noise / 8., false);
            if r.len() < len as usize { match g.below(3) { 0 => { r.extend(&adapter) } 1 => { let n = g.range(5, 40) as usize; r.extend(vec![pick(g, &[0u8, 3]); n]) } _ => {} } }
            r.truncate(len as usize);
            if odds(g, 12) { r = random(g, len as usize, false) }
            if odds(g, 15) { let n = r.len() / 2; for b in &mut r[n..] { *b = 14 } }
            if odds(g, 15) { let c = pick(g, &[0u8, 1]); r.iter_mut().for_each(|b| *b = c) }
            // Errors just inside either end, and adapters in the middle of what aligns.
            if hard && r.len() > 30 {
                for _ in 0..g.range(0, 4) {
                    let (n, k) = (r.len(), g.range(1, 14) as usize);
                    let i = if odds(g, 2) { k } else { n - 1 - k };
                    match g.below(3) { 0 => { r.remove(i); } 1 => { let b = g.below(4) as u8; r.insert(i, b) } _ => r[i] = (r[i] + 1) & 3 }
                }
                if odds(g, 5) { let i = g.range(0, r.len() as i32 - 8) as usize; r.truncate(i); let a = pick(g, &ADAPTERS); r.extend(enc(a)); }
                if odds(g, 3) && r.len() > 24 { let n = g.range(4, 25).min(r.len() as i32 - 20) as usize; let i = r.len() - n; let x = random(g, n, false); r[i..].copy_from_slice(&x) }
                if odds(g, 6) { let i = r.len() / 2 + g.below(9) as usize; let n = g.range(1, 12) as usize; if odds(g, 2) { r.drain(i..(i + n).min(r.len())); } else { let x = random(g, n, false); r.splice(i..i, x); } }
            }
            if r.len() < 20 { r = random(g, 30, false) }
            q.push(r);
        }
    }
    (q, db)
}
fn case(seed: u64) -> Spec {
    let g = &mut Rng(seed.wrapping_mul(0x2545f4914f6cdd1d) | 1);
    let p = pick(g, &[eBlastTypeMapping, eBlastTypeMapping, eBlastTypeMapping, eBlastTypeBlastp, eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastn, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast, eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypePhiBlastp]);
    let p = std::env::var("FUZZ_PROGRAM").ok().and_then(|v| v.parse().ok()).unwrap_or(p);
    SEED.set(seed);
    if p == eBlastTypeMapping { let (q, db) = reads(g); return Spec::new(p, q, db, "m F", options) }
    let info = (p != eBlastTypeBlastn && p != eBlastTypeBlastx && p != eBlastTypeTblastx && p != eBlastTypeRpsTblastn, !matches!(p, eBlastTypeBlastn | eBlastTypeTblastn | eBlastTypeTblastx | eBlastTypePsiTblastn));
    let one = p & (64 | 256) != 0;
    let mut q: Vec<Vec<u8>> = vec![];
    let mut proteins = vec![];
    for _ in 0..if one { 1 } else { g.range(1, 4) } {
        let n = pick(g, &[15, 40, 120, 300, 700]);
        let mut a = random(g, n, true);
        if p == eBlastTypePhiBlastp { let k = encode("GACWHKLYTDRC", true); let at = a.len() / 2; a.splice(at..at, k); }
        if odds(g, 3) && a.len() > 60 { let c = random(g, 2, true); for i in 30..55 { a[i] = c[i % 2] } }      // low complexity
        proteins.push(a);
    }
    for a in &proteins { q.push(if info.0 { a.clone() } else { to_dna(g, a) }) }
    if !info.0 && odds(g, 6) { let n = q[0].len() / 3; q[0][n] = 14; q[0][n + 1] = 14 }
    let far = pick(g, &[0.1, 0.3, 0.5, 0.65]);
    let subjects = g.range(1, 40);
    let mut db = vec![];
    for _ in 0..subjects {
        let mut s = vec![];
        let n = g.range(5, 400) as usize;
        s.extend(random(g, n, info.1));
        for _ in 0..g.range(0, 4) {
            let a = &proteins[g.below(proteins.len() as u64) as usize];
            let at = g.below(a.len() as u64 / 2) as usize;
            let end = g.range(at as i32 + 5, a.len() as i32) as usize;
            let far = far * g.unit();
            let m = mutate(g, &a[at..end], far, far / 15., true);
            let mut m = if info.1 { m } else { to_dna(g, &m) };
            if !info.1 && odds(g, 2) { m = m.iter().rev().map(|&b| 3 - b.min(3)).collect() }
            if !info.1 && !info.0 && odds(g, 2) { let k = g.below(q.len() as u64) as usize; m = mutate(g, &q[k], far / 3., 0.01, false); m.iter_mut().for_each(|b| *b = (*b).min(3)) }
            s.extend(m);
            let n = pick(g, &[0, 3, 50, 700]);
            s.extend(random(g, n, info.1));
        }
        db.push(s);
    }
    if p & 128 != 0 { db.retain(|s| s.len() >= 20) ; if db.is_empty() { db.push(random(g, 60, true)) } }
    let mut s = Spec::new(p, q, db, pick(g, &["F", "F", "T", "L", "m L;", "S 10 1.8 2.1;", "m F"]), options);
    s.from = pick(g, &[common::profiles::From::Msa, common::profiles::From::Msa, common::profiles::From::Cdd, common::profiles::From::Ratios]);
    if p & 128 == 0 {
        s.source = match g.below(12) { 0 if !info.1 => Source::Sra(g.range(1, 3) as u8), 1 if !info.1 => Source::Masked(pick(g, &[eSoftSubjMasking, eHardSubjMasking])), 2 if !info.1 && p != eBlastTypeTblastn => Source::Partial, // out-of-frame alignment indexes the matrix with the fence
            3 => Source::Subjects, _ => Source::Plain };
    }
    if odds(g, 4) { s.steps = Steps::Two }
    if odds(g, 8) { let n = s.queries.iter().map(|q| q.len()).min().unwrap() as i32 / if info.0 || p == eBlastTypeBlastn { 1 } else { 3 }; if n > 12 { s.lower = Some((n / 3, 2 * n / 3)) } }
    s
}
/// Fills free heap blocks of the usual sizes with a byte.
unsafe fn scribble(byte: u8) {
    let mut v = vec![];
    for size in (16..1024).step_by(16) { for _ in 0..200 { unsafe { let p = libc::malloc(size); libc::memset(p, byte as i32, size); v.push(p) } } }
    for p in v { unsafe { libc::free(p) } }
}
#[test]
fn random_searches() {
    let var = |n: &str, d: u64| std::env::var(n).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
    let (from, n, show) = (var("FUZZ_FROM", 1), var("FUZZ_N", 60), var("FUZZ_SHOW", 0) != 0);
    let limit = var("FUZZ_SECONDS", 5) as u32;
    if var("FUZZ_NOFORK", 0) != 0 {                          // for a debugger
        let s = case(from);
        let t = std::time::Instant::now();
        let c = search(Side::C, &s);
        let tc = t.elapsed();
        println!("program {} filter {} {:?} {:?}: C {tc:?}", s.program, s.filter, s.source, s.steps);
        let r = search(Side::Rust, &s);
        println!("same: {}, Rust {:?}", c == r, t.elapsed() - tc);
        return
    }
    let (mut same, mut crashed, mut slow, mut hits, mut bad) = (0, vec![], 0, 0, vec![]);
    for seed in from..from + n {
        // The child reports how far it came in shared memory: 1 in C, 2 in Rust, 3 done.
        let at = unsafe { libc::mmap(std::ptr::null_mut(), 4096, libc::PROT_READ | libc::PROT_WRITE, libc::MAP_ANON | libc::MAP_SHARED, -1, 0) } as *mut u32;
        let pid = unsafe { libc::fork() };
        if pid == 0 {
            unsafe {
                libc::alarm(limit);
                let s = case(seed);
                if show { println!("{seed}: program {} filter {} {:?} {:?} {:?}", s.program, s.filter, s.source, s.steps, s.lower) }
                at.write_volatile(1);
                let c = search(Side::C, &s);
                at.write_volatile(2);
                libc::alarm(if cfg!(debug_assertions) { 40 } else { 4 } * limit);                // C was in time, so Rust must be too
                let r = search(Side::Rust, &s);
                at.write_volatile(3);
                *at.add(1) = c.lines().filter(|l| l.contains("score")).count() as u32;
                // Where C prints something else after the free heap was overwritten, it read memory
                // that was never set: such lines have no right answer.
                let again: Vec<String> = if c == r { vec![] } else { [1u8, 0x55].iter().map(|&b| { scribble(b); search(Side::C, &s) }).collect() };
                let first = |t: &str| c.lines().zip(t.lines()).position(|(a, b)| a != b).unwrap_or(c.lines().count().min(t.lines().count()));
                if c != r && again.iter().any(|t| *t != c && first(t) <= first(&r)) {
                    println!("{seed}: C reads unset memory, line {:?}", c.lines().zip(r.lines()).position(|(a, b)| a != b));
                    at.add(2).write_volatile(1);
                } else if c != r {
                    println!("{seed}: program {} filter {} {:?} {:?} {:?} {:?}", s.program, s.filter, s.source, s.steps, s.lower, s.from);
                    for (i, (a, b)) in c.lines().zip(r.lines()).enumerate().filter(|(_, (a, b))| a != b).take(3) { println!("  line {i}\n    C    {}\n    Rust {}", &a[..a.len().min(300)], &b[..b.len().min(300)]) }
                    println!("  C run again differs from C in line {:?}", c.lines().zip(again[1].lines()).position(|(a, b)| a != b));
                    println!("  {} and {} lines", c.lines().count(), r.lines().count());
                    libc::fflush(std::ptr::null_mut());
                    libc::_exit(9);
                }
                libc::exit(0);              // writes coverage data
            }
        }
        let mut st = 0;
        unsafe { libc::waitpid(pid, &mut st, 0) };
        let (phase, k) = unsafe { (at.read_volatile(), at.add(1).read_volatile()) };
        unsafe { libc::munmap(at.cast(), 4096) };
        // Only a signal while C runs is C's; a panic, or a stop before C starts, is this file's fault.
        if st == 0 { same += 1; hits += k } else if phase == 1 && st == libc::SIGALRM { slow += 1 } else if phase == 1 && libc::WIFSIGNALED(st) { crashed.push(seed); if show { println!("{seed}: C stops, status {st}") } } else { println!("{seed}: FAILED, status {st}, phase {phase}"); bad.push(seed) }
    }
    println!("{same} searches agree, {} stop in C {:?}, {slow} too slow in C, {hits} hit lines", crashed.len(), &crashed[..crashed.len().min(40)]);
    assert!(bad.is_empty(), "cases {bad:?}");
    assert!(same * 2 > n, "too few cases run");
}
